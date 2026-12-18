// CurveFit core, shared by the command-line program and the window: reading and writing
// points, and fitting a polynomial to them.
#pragma once

#include <mcalc/error.hpp>
#include <mcalc/poly.hpp>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <istream>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace curvefit {

struct Point {
    double x, y;
};

/// Reads "x y" pairs, one per line, separated by spaces, tabs, commas or semicolons. Blank lines,
/// lines starting with # and a first line that is not numeric (a header such as "x,y") are
/// skipped. Throws std::runtime_error naming the line for anything else.
inline std::vector<Point> read_points(std::istream& is) {
    std::vector<Point> pts;
    std::string line;
    for (std::size_t lineno = 1; std::getline(is, line); ++lineno) {
        for (char& c : line)
            if (c == ',' || c == ';' || c == '\t' || c == '\r') c = ' ';
        const auto first = line.find_first_not_of(' ');
        if (first == std::string::npos || line[first] == '#') continue;
        double v[2];
        std::size_t n = 0, i = first;
        bool bad = false;
        while (i < line.size() && !bad) {
            while (i < line.size() && line[i] == ' ') ++i;
            if (i >= line.size()) break;
            std::size_t j = line.find(' ', i);
            if (j == std::string::npos) j = line.size();
            double d = 0;
            const char* b = line.data() + i;
            if (*b == '+') ++b; // from_chars does not take a leading '+'
            const auto r = std::from_chars(b, line.data() + j, d);
            if (r.ec != std::errc() || r.ptr != line.data() + j || n == 2 || !std::isfinite(d)) bad = true;
            else v[n++] = d;
            i = j;
        }
        if (bad || n != 2) {
            if (pts.empty() && lineno == 1) continue; // header line
            throw std::runtime_error("line " + std::to_string(lineno) + ": expected two numbers, x and y");
        }
        pts.push_back({v[0], v[1]});
    }
    return pts;
}

inline void write_points(std::ostream& os, const std::vector<Point>& pts) {
    os.precision(17);
    os << "x,y\n";
    for (const auto& p : pts) os << p.x << "," << p.y << "\n";
}

struct Fit {
    std::optional<mc::PolyFit<double>> poly; // empty if the fit failed
    std::vector<double> coeffs;               // lowest power first
    std::string error;                        // why it failed, in plain words
    std::size_t degree = 0;
    double xmax = 1; // largest |x| among the points (at least 1), for clean_coefficients

    explicit operator bool() const { return poly.has_value(); }
    double operator()(double x) const { return (*poly)(x); }
};

/// Fits a polynomial of the given degree by least squares; degree < 0 means "through every
/// point" (degree = number of points - 1).
inline Fit fit(const std::vector<Point>& pts, int degree) {
    Fit f;
    if (pts.empty()) {
        f.error = "add at least one point";
        return f;
    }
    const std::size_t want = degree < 0 ? pts.size() - 1 : static_cast<std::size_t>(degree);
    std::vector<double> x, y;
    for (const auto& p : pts) x.push_back(p.x), y.push_back(p.y);
    std::vector<double> sx = x;
    std::sort(sx.begin(), sx.end());
    std::size_t distinct = sx.empty() ? 0 : 1;
    double dup = 0;
    for (std::size_t k = 1; k < sx.size(); ++k) {
        if (sx[k] != sx[k - 1]) ++distinct;
        else dup = sx[k];
    }
    if (want + 1 > distinct) {
        if (want + 1 <= pts.size()) // enough points, but some share an x
            f.error = "two points have the same x (" + mc::format_scalar(dup) +
                      "), so no curve can pass through both; use a lower degree";
        else
            f.error = "degree " + std::to_string(want) + " needs at least " + std::to_string(want + 1) +
                      " points with different x";
        return f;
    }
    for (double v : x) f.xmax = std::max(f.xmax, std::abs(v));
    try {
        f.poly.emplace(x, y, want);
        f.coeffs = f.poly->coefficients();
        f.degree = want;
    } catch (const mc::error& e) {
        f.poly.reset();
        f.error = e.what();
    }
    return f;
}

/// Coefficients for display: a term whose largest contribution over |x| <= xmax is below 1e-12
/// of the largest term's is rounding noise (a fit of symmetric points gives 4.5e-18 x^3 where
/// the exact answer has no x^3 term) and is set to 0.
inline std::vector<double> clean_coefficients(std::vector<double> c, double xmax) {
    double big = 0;
    for (std::size_t k = 0; k < c.size(); ++k) big = std::max(big, std::abs(c[k]) * std::pow(xmax, double(k)));
    for (std::size_t k = 0; k < c.size(); ++k)
        if (std::abs(c[k]) * std::pow(xmax, double(k)) < 1e-12 * big) c[k] = 0;
    return c;
}

/// When the fitted curve's top terms are 0 (after clean_coefficients), says so in plain words:
/// "the best degree-3 curve has no x^3 term, so it is the same as degree 2". Some point sets do
/// that exactly, e.g. x placed symmetrically around 0 with a lopsided part that is a straight
/// line. Returns "" when every term up to the chosen degree is used.
inline std::string lower_degree_note(const std::vector<double>& cleaned, std::size_t degree) {
    std::size_t used = 0;
    for (std::size_t k = 0; k < cleaned.size(); ++k)
        if (cleaned[k] != 0) used = k;
    if (degree == 0 || used >= degree) return {};
    const std::string d = std::to_string(degree), u = std::to_string(used);
    const std::string missing = used + 1 == degree ? "no x^" + d + " term" : "no terms above x^" + u;
    return "For these points the best degree-" + d + " curve has " + missing + ", so it is the same as degree " +
           u + (used == 0 ? " (a flat line)" : "") + ".";
}

/// "y = 2x^2 - 3x + 1".
inline std::string equation(const std::vector<double>& coeffs, int digits = 6) {
    return "y = " + mc::poly_to_string(coeffs, digits);
}

/// Real roots of the polynomial (where the curve crosses y = 0), sorted.
inline std::vector<double> real_roots(const std::vector<double>& coeffs) {
    std::vector<double> r;
    bool all_zero = std::all_of(coeffs.begin(), coeffs.end(), [](double c) { return c == 0; });
    if (coeffs.empty() || all_zero) return r;
    for (auto z : mc::roots(coeffs))
        if (std::abs(z.imag()) <= 1e-9 * std::max(1.0, std::abs(z.real()))) r.push_back(z.real());
    std::sort(r.begin(), r.end());
    return r;
}

} // namespace curvefit
