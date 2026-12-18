// Reading and writing matrices as text in MATLAB-like notation: [1 2; 3 4], [1+2i, -i; 3e-3 j].
//
// Grammar: optional brackets; rows separated by ';' or newlines; elements separated by
// spaces, tabs or commas (any number of them). An element is a real number, an imaginary
// number (2i, -3.5j, i) or both (2+3i, 3i-2, -1e-3-2.5e2j). There are no spaces inside an
// element: "1 + 2i" is an error rather than silently becoming something else.
#pragma once

#include "error.hpp"
#include "matrix.hpp"

#include <charconv>
#include <cstdio>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

namespace mc {

namespace detail {

inline bool is_unit(char c) { return c == 'i' || c == 'j' || c == 'I' || c == 'J'; }

// Parses one element occupying s[0..len) (no separators inside). offset is for error messages.
inline cplx parse_element(std::string_view s, std::size_t offset) {
    double re = 0, im = 0;
    bool have_re = false, have_im = false;
    std::size_t p = 0;
    while (p < s.size()) {
        const std::size_t start = p;
        double sign = 1;
        if (s[p] == '+' || s[p] == '-') {
            if (s[p] == '-') sign = -1;
            ++p;
        } else if (start != 0) {
            throw parse_error("expected '+' or '-' between the parts of a complex number", offset + p);
        }
        if (p == s.size()) throw parse_error("number expected after sign", offset + p);

        double value = 1;
        bool imaginary = false;
        if (is_unit(s[p]) && (p + 1 == s.size() || s[p + 1] == '+' || s[p + 1] == '-')) {
            imaginary = true; // bare i / j
            ++p;
        } else {
            if (s[p] == '+' || s[p] == '-') throw parse_error("two signs in a row", offset + p);
            const auto res = std::from_chars(s.data() + p, s.data() + s.size(), value);
            if (res.ec == std::errc::invalid_argument) throw parse_error("not a number", offset + p);
            if (res.ec == std::errc::result_out_of_range) throw parse_error("number out of range", offset + p);
            p = static_cast<std::size_t>(res.ptr - s.data());
            if (p < s.size() && is_unit(s[p])) {
                imaginary = true;
                ++p;
            }
        }
        if (p < s.size() && s[p] != '+' && s[p] != '-')
            throw parse_error(std::string("unexpected character '") + s[p] + "'", offset + p);

        if (imaginary) {
            if (have_im) throw parse_error("two imaginary parts in one element", offset + start);
            have_im = true;
            im = sign * value;
        } else {
            if (have_re) throw parse_error("two real parts in one element", offset + start);
            have_re = true;
            re = sign * value;
        }
    }
    return {re, im};
}

} // namespace detail

/// Parses text such as "[1 2; 3 4]" or "[1+2i, -i]". Throws parse_error with the position
/// of the problem. For a real T, elements with an imaginary part are rejected.
template <Scalar T> Matrix<T> parse_matrix(std::string_view text) {
    std::size_t b = 0, e = text.size();
    auto is_space = [](char c) { return c == ' ' || c == '\t' || c == '\r'; };
    while (b < e && (is_space(text[b]) || text[b] == '\n')) ++b;
    while (e > b && (is_space(text[e - 1]) || text[e - 1] == '\n')) --e;
    const bool open = b < e && text[b] == '[';
    const bool close = e > b && text[e - 1] == ']';
    if (open != close) throw parse_error(open ? "missing ']'" : "missing '['", open ? e : b);
    if (open) ++b, --e;

    std::vector<T> values;
    std::size_t cols = 0, rows = 0, in_row = 0;
    auto end_row = [&](std::size_t pos) {
        if (in_row == 0) return; // blank row (e.g. trailing ';' or empty line): ignore
        if (rows == 0) cols = in_row;
        else if (in_row != cols)
            throw parse_error("row " + std::to_string(rows + 1) + " has " + std::to_string(in_row) +
                                  " elements, row 1 has " + std::to_string(cols),
                              pos);
        ++rows;
        in_row = 0;
    };

    std::size_t p = b;
    while (p < e) {
        const char c = text[p];
        if (is_space(c) || c == ',') {
            ++p;
        } else if (c == ';' || c == '\n') {
            end_row(p);
            ++p;
        } else if (c == '[' || c == ']') {
            throw parse_error("unexpected bracket", p);
        } else {
            std::size_t q = p;
            while (q < e && !is_space(text[q]) && text[q] != ',' && text[q] != ';' && text[q] != '\n' &&
                   text[q] != '[' && text[q] != ']')
                ++q;
            const cplx v = detail::parse_element(text.substr(p, q - p), p);
            if constexpr (is_complex_v<T>) {
                values.emplace_back(static_cast<real_t<T>>(v.real()), static_cast<real_t<T>>(v.imag()));
            } else {
                if (v.imag() != 0) throw parse_error("complex value in a real matrix", p);
                values.push_back(static_cast<T>(v.real()));
            }
            ++in_row;
            p = q;
        }
    }
    end_row(e);

    return Matrix<T>(rows, cols, std::move(values));
}

/// Shortest-looking form of a number with up to `digits` significant digits:
/// 3, -0.5, 2+3i, 1-i, -2.5e-07i.
template <Scalar T> std::string format_scalar(const T& x, int digits = 6) {
    auto num = [digits](double v) {
        if (v == 0) v = 0; // turns -0 into 0
        char buf[48];
        std::snprintf(buf, sizeof buf, "%.*g", digits, v);
        return std::string(buf);
    };
    if constexpr (!is_complex_v<T>) {
        return num(static_cast<double>(x));
    } else {
        const double re = static_cast<double>(x.real()), im = static_cast<double>(x.imag());
        if (im == 0) return num(re);
        std::string s = re == 0 ? std::string() : num(re);
        if (im == 1) s += re == 0 ? "i" : "+i";
        else if (im == -1) s += "-i";
        else {
            std::string m = num(im);
            if (re != 0 && m[0] != '-') s += '+';
            s += m + "i";
        }
        return s;
    }
}

/// "[1 2; 3 4]". parse_matrix(to_string(A)) gives A back (to `digits` significant digits).
template <Scalar T> std::string to_string(const Matrix<T>& A, int digits = 6) {
    std::string s = "[";
    for (std::size_t i = 0; i < A.rows(); ++i) {
        if (i) s += "; ";
        for (std::size_t j = 0; j < A.cols(); ++j) {
            if (j) s += ' ';
            s += format_scalar(A(i, j), digits);
        }
    }
    return s + "]";
}

} // namespace mc
