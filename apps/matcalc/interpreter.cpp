#include "interpreter.hpp"

#include <mcalc/eigen.hpp>
#include <mcalc/error.hpp>
#include <mcalc/fft.hpp>
#include <mcalc/io.hpp>
#include <mcalc/lu.hpp>
#include <mcalc/poly.hpp>
#include <mcalc/qr.hpp>

#include <algorithm>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <numbers>
#include <span>
#include <sstream>
#include <vector>

namespace matcalc {

namespace {

// --- Tokens ---------------------------------------------------------------------------------

enum class Tok { Num, Ident, Op, End };

struct Token {
    Tok kind;
    std::string text;
    cplx num{};
    std::size_t pos = 0;
    bool space_before = false;
};

bool ident_start(char c) { return std::isalpha(static_cast<unsigned char>(c)) || c == '_'; }
bool ident_char(char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; }

std::vector<Token> tokenize(const std::string& s) {
    std::vector<Token> out;
    std::size_t i = 0;
    while (true) {
        bool space = false;
        while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\r')) ++i, space = true;
        if (i >= s.size() || s[i] == '%' || s[i] == '#') { // end, or a comment
            out.push_back({Tok::End, "", {}, s.size(), space});
            return out;
        }
        const std::size_t start = i;
        const char c = s[i];
        if (std::isdigit(static_cast<unsigned char>(c)) ||
            (c == '.' && i + 1 < s.size() && std::isdigit(static_cast<unsigned char>(s[i + 1])))) {
            while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
            // A '.' belongs to the number unless it starts an element-wise operator (2.*x).
            if (i < s.size() && s[i] == '.' &&
                !(i + 1 < s.size() && (s[i + 1] == '*' || s[i + 1] == '/' || s[i + 1] == '^' || s[i + 1] == '\''))) {
                ++i;
                while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
            }
            if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
                std::size_t k = i + 1;
                if (k < s.size() && (s[k] == '+' || s[k] == '-')) ++k;
                if (k < s.size() && std::isdigit(static_cast<unsigned char>(s[k]))) {
                    i = k;
                    while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
                }
            }
            double v = 0;
            const auto res = std::from_chars(s.data() + start, s.data() + i, v);
            if (res.ec != std::errc() && res.ec != std::errc::result_out_of_range)
                throw CalcError("bad number", start);
            if (res.ec == std::errc::result_out_of_range) v = std::numeric_limits<double>::infinity();
            cplx num(v, 0);
            if (i < s.size() && (s[i] == 'i' || s[i] == 'j') && !(i + 1 < s.size() && ident_char(s[i + 1]))) {
                num = cplx(0, v);
                ++i;
            }
            out.push_back({Tok::Num, s.substr(start, i - start), num, start, space});
            continue;
        }
        if (ident_start(c)) {
            while (i < s.size() && ident_char(s[i])) ++i;
            out.push_back({Tok::Ident, s.substr(start, i - start), {}, start, space});
            continue;
        }
        static const char* two[] = {".*", "./", ".^", ".'", "==", nullptr};
        bool matched = false;
        for (const char** t = two; *t; ++t)
            if (s.compare(i, 2, *t) == 0) {
                out.push_back({Tok::Op, *t, {}, start, space});
                i += 2;
                matched = true;
                break;
            }
        if (matched) continue;
        if (std::string("+-*/\\^'()[],;=:").find(c) != std::string::npos) {
            out.push_back({Tok::Op, std::string(1, c), {}, start, space});
            ++i;
            continue;
        }
        throw CalcError(std::string("unexpected character '") + c + "'", start);
    }
}

// --- Value helpers --------------------------------------------------------------------------

constexpr std::size_t max_elements = 20'000'000; // about 320 MB of complex numbers

bool is_scalar(const Value& v) { return v.rows() == 1 && v.cols() == 1; }
bool is_vector(const Value& v) { return v.rows() == 1 || v.cols() == 1; }
Value scalar(cplx z) { return Value(1, 1, z); }

std::string dims(const Value& v) { return std::to_string(v.rows()) + "x" + std::to_string(v.cols()); }

/// x^y: exact repeated multiplication for whole y (so 2^3 is exactly 8), the real power for
/// real x >= 0 and real y, the complex power otherwise.
cplx cpow(cplx x, cplx y) {
    if (y.imag() == 0 && y.real() == std::floor(y.real()) && std::abs(y.real()) <= 64) {
        long long k = static_cast<long long>(y.real());
        const bool neg = k < 0;
        if (neg) k = -k;
        cplx r = 1, b = x;
        for (; k; k >>= 1, b *= b)
            if (k & 1) r *= b;
        return neg ? cplx(1) / r : r;
    }
    if (x.imag() == 0 && x.real() >= 0 && y.imag() == 0) return std::pow(x.real(), y.real());
    return std::pow(x, y);
}

Value make(std::size_t r, std::size_t c, cplx fill, std::size_t pos) {
    if (r != 0 && c > max_elements / r) throw CalcError("matrix too large", pos);
    return Value(r, c, fill);
}

cplx as_scalar(const Value& v, const char* what, std::size_t pos) {
    if (!is_scalar(v)) throw CalcError(std::string(what) + " must be a single number, not " + dims(v), pos);
    return v(0, 0);
}

double as_real(const Value& v, const char* what, std::size_t pos) {
    const cplx z = as_scalar(v, what, pos);
    if (z.imag() != 0) throw CalcError(std::string(what) + " must be real", pos);
    return z.real();
}

std::size_t as_count(const Value& v, const char* what, std::size_t pos) {
    const double d = as_real(v, what, pos);
    if (!(d >= 0) || d != std::floor(d) || d > 1e15)
        throw CalcError(std::string(what) + " must be a whole number >= 0", pos);
    return static_cast<std::size_t>(d);
}

bool all_real(const Value& v) {
    for (std::size_t i = 0; i < v.rows(); ++i)
        for (std::size_t j = 0; j < v.cols(); ++j)
            if (v(i, j).imag() != 0) return false;
    return true;
}

/// Element by element, with a single number applied to every element (as MATLAB does).
Value elementwise(const Value& a, const Value& b, const std::function<cplx(cplx, cplx)>& f, const char* op,
                  std::size_t pos) {
    if (is_scalar(a) && !is_scalar(b)) {
        Value r = b;
        for (std::size_t i = 0; i < r.rows(); ++i)
            for (std::size_t j = 0; j < r.cols(); ++j) r(i, j) = f(a(0, 0), b(i, j));
        return r;
    }
    if (is_scalar(b)) {
        Value r = a;
        for (std::size_t i = 0; i < r.rows(); ++i)
            for (std::size_t j = 0; j < r.cols(); ++j) r(i, j) = f(a(i, j), b(0, 0));
        return r;
    }
    if (a.rows() != b.rows() || a.cols() != b.cols())
        throw CalcError(std::string("sizes do not match for ") + op + ": " + dims(a) + " and " + dims(b), pos);
    Value r = a;
    for (std::size_t i = 0; i < r.rows(); ++i)
        for (std::size_t j = 0; j < r.cols(); ++j) r(i, j) = f(a(i, j), b(i, j));
    return r;
}

Value map(Value v, const std::function<cplx(cplx)>& f) {
    for (std::size_t i = 0; i < v.rows(); ++i)
        for (std::size_t j = 0; j < v.cols(); ++j) v(i, j) = f(v(i, j));
    return v;
}

Value matmul(const Value& a, const Value& b, std::size_t pos) {
    if (is_scalar(a) || is_scalar(b)) return elementwise(a, b, std::multiplies<cplx>(), "*", pos);
    if (a.cols() != b.rows())
        throw CalcError("inner sizes do not match for *: " + dims(a) + " times " + dims(b), pos);
    return a * b;
}

/// A \ B: solves A X = B (square: LU; otherwise least squares).
Value left_divide(const Value& A, const Value& B, std::size_t pos) {
    if (is_scalar(A)) return elementwise(B, A, std::divides<cplx>(), "\\", pos);
    if (A.rows() != B.rows())
        throw CalcError("A \\ B needs as many rows in B as in A: " + dims(A) + " and " + dims(B), pos);
    if (A.rows() == A.cols()) return mc::solve(A, B);
    mc::QR<cplx> qr(A);
    Value X(A.cols(), B.cols());
    std::vector<cplx> col(B.rows());
    for (std::size_t j = 0; j < B.cols(); ++j) {
        for (std::size_t i = 0; i < B.rows(); ++i) col[i] = B(i, j);
        const auto x = qr.solve(col);
        for (std::size_t i = 0; i < x.size(); ++i) X(i, j) = x[i];
    }
    return X;
}

Value right_divide(const Value& A, const Value& B, std::size_t pos) {
    if (is_scalar(B)) return elementwise(A, B, std::divides<cplx>(), "/", pos);
    if (A.cols() != B.cols())
        throw CalcError("A / B needs as many columns in A as in B: " + dims(A) + " and " + dims(B), pos);
    return mc::adjoint(left_divide(mc::adjoint(B), mc::adjoint(A), pos));
}

Value matrix_power(const Value& A, const Value& p, std::size_t pos) {
    if (is_scalar(A) && is_scalar(p)) return scalar(cpow(A(0, 0), p(0, 0)));
    if (A.rows() != A.cols()) throw CalcError("^ needs a square matrix (use .^ for each element)", pos);
    const cplx e = as_scalar(p, "the power of a matrix", pos);
    if (e.imag() != 0 || e.real() != std::floor(e.real()) || std::abs(e.real()) > 1e15)
        throw CalcError("a matrix can only be raised to a whole power (use .^ for each element)", pos);
    const long long k = static_cast<long long>(e.real());
    if (k >= 0) return mc::power(A, static_cast<unsigned long long>(k));
    return mc::power(mc::inverse(A), static_cast<unsigned long long>(-k));
}

Value hcat(const std::vector<Value>& parts, std::size_t pos) {
    std::size_t rows = 0, cols = 0;
    bool any = false;
    for (const auto& p : parts) {
        if (p.rows() == 0 && p.cols() == 0) continue;
        if (any && p.rows() != rows)
            throw CalcError("elements of a row have different heights (" + std::to_string(rows) + " and " +
                                std::to_string(p.rows()) + ")",
                            pos);
        rows = p.rows(), cols += p.cols(), any = true;
    }
    Value r = make(rows, cols, 0, pos);
    std::size_t c0 = 0;
    for (const auto& p : parts) {
        if (p.rows() == 0 && p.cols() == 0) continue;
        for (std::size_t i = 0; i < p.rows(); ++i)
            for (std::size_t j = 0; j < p.cols(); ++j) r(i, c0 + j) = p(i, j);
        c0 += p.cols();
    }
    return r;
}

Value vcat(const std::vector<Value>& parts, std::size_t pos) {
    std::size_t rows = 0, cols = 0;
    bool any = false;
    for (const auto& p : parts) {
        if (p.rows() == 0 && p.cols() == 0) continue;
        if (any && p.cols() != cols)
            throw CalcError("rows have different lengths (" + std::to_string(cols) + " and " + std::to_string(p.cols()) +
                                ")",
                            pos);
        cols = p.cols(), rows += p.rows(), any = true;
    }
    Value r = make(rows, cols, 0, pos);
    std::size_t r0 = 0;
    for (const auto& p : parts) {
        if (p.rows() == 0 && p.cols() == 0) continue;
        for (std::size_t i = 0; i < p.rows(); ++i)
            for (std::size_t j = 0; j < p.cols(); ++j) r(r0 + i, j) = p(i, j);
        r0 += p.rows();
    }
    return r;
}

/// Elements of a vector, in order (row or column).
std::vector<cplx> elements(const Value& v) {
    std::vector<cplx> e;
    e.reserve(v.rows() * v.cols());
    for (std::size_t j = 0; j < v.cols(); ++j) // column order, as MATLAB
        for (std::size_t i = 0; i < v.rows(); ++i) e.push_back(v(i, j));
    return e;
}
Value row_of(const std::vector<cplx>& e) {
    Value r(1, e.size());
    for (std::size_t k = 0; k < e.size(); ++k) r(0, k) = e[k];
    return r;
}
Value column_of(const std::vector<cplx>& e) {
    Value r(e.size(), 1);
    for (std::size_t k = 0; k < e.size(); ++k) r(k, 0) = e[k];
    return r;
}
std::vector<double> real_elements(const Value& v, const char* what, std::size_t pos) {
    std::vector<double> e;
    for (cplx z : elements(v)) {
        if (z.imag() != 0) throw CalcError(std::string(what) + " must be real", pos);
        e.push_back(z.real());
    }
    return e;
}

// Column-wise reduction for matrices, whole-vector for vectors (MATLAB's sum, prod, ...).
Value reduce(const Value& v, const std::function<cplx(const std::vector<cplx>&)>& f) {
    if (is_vector(v)) return scalar(f(elements(v)));
    Value r(1, v.cols());
    for (std::size_t j = 0; j < v.cols(); ++j) {
        std::vector<cplx> col(v.rows());
        for (std::size_t i = 0; i < v.rows(); ++i) col[i] = v(i, j);
        r(0, j) = f(col);
    }
    return r;
}

// Gauss-Jordan elimination with partial pivoting to reduced row echelon form. If steps is
// given, every row operation is written to it with the matrix after it.
Value rref(Value A, std::ostream* steps, int digits) {
    const std::size_t m = A.rows(), n = A.cols();
    double amax = 0;
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) amax = std::max(amax, std::abs(A(i, j)));
    const double tol = double(std::max(m, n)) * std::numeric_limits<double>::epsilon() * amax;
    int step = 0;
    auto show = [&](const std::string& what) {
        if (!steps) return;
        *steps << "Step " << ++step << ": " << what << "\n" << Interpreter::display("", A, digits);
    };
    auto fmt = [&](cplx z) {
        std::string s = mc::format_scalar(z, digits);
        return z.imag() != 0 && z.real() != 0 ? "(" + s + ")" : s;
    };
    std::size_t row = 0;
    for (std::size_t col = 0; col < n && row < m; ++col) {
        std::size_t p = row;
        for (std::size_t i = row + 1; i < m; ++i)
            if (std::abs(A(i, col)) > std::abs(A(p, col))) p = i;
        if (std::abs(A(p, col)) <= tol) { // no pivot in this column
            for (std::size_t i = row; i < m; ++i) A(i, col) = 0;
            continue;
        }
        if (p != row) {
            A.swap_rows(p, row);
            show("swap R" + std::to_string(row + 1) + " and R" + std::to_string(p + 1));
        }
        const cplx piv = A(row, col);
        if (piv != cplx(1)) {
            for (std::size_t j = 0; j < n; ++j) A(row, j) /= piv;
            A(row, col) = 1;
            show("R" + std::to_string(row + 1) + " = R" + std::to_string(row + 1) + " / " + fmt(piv));
        }
        for (std::size_t i = 0; i < m; ++i) {
            if (i == row || A(i, col) == cplx(0)) continue;
            const cplx f = A(i, col);
            for (std::size_t j = 0; j < n; ++j) A(i, j) -= f * A(row, j);
            A(i, col) = 0;
            std::string fs = fmt(f);
            std::string op = " - ";
            if (f.imag() == 0 && f.real() < 0) op = " + ", fs = fmt(-f);
            show("R" + std::to_string(i + 1) + " = R" + std::to_string(i + 1) + op + (fs == "1" ? "" : fs + " ") + "R" +
                 std::to_string(row + 1));
        }
        ++row;
    }
    return A;
}

// --- Functions ------------------------------------------------------------------------------

struct Builtin {
    std::size_t min_args, max_args;
    std::function<Value(Interpreter&, std::vector<Value>&, std::size_t pos, std::ostream* out)> fn;
    const char* help;
};

Value unary_fn(std::vector<Value>& a, cplx (*f)(cplx)) { return map(a[0], f); }

const std::map<std::string, Builtin>& builtins() {
    using A = std::vector<Value>;
    static const std::map<std::string, Builtin> table = [] {
        std::map<std::string, Builtin> t;
        auto el = [&t](const char* name, cplx (*f)(cplx), const char* help) {
            t[name] = {1, 1, [f](Interpreter&, A& a, std::size_t, std::ostream*) { return unary_fn(a, f); }, help};
        };
        el("abs", [](cplx z) { return cplx(std::abs(z)); }, "size of each element (|z|)");
        el("real", [](cplx z) { return cplx(z.real()); }, "real part");
        el("imag", [](cplx z) { return cplx(z.imag()); }, "imaginary part");
        el("conj", [](cplx z) { return std::conj(z); }, "complex conjugate");
        el("angle", [](cplx z) { return cplx(std::arg(z)); }, "phase angle in radians");
        el("sqrt", [](cplx z) { return std::sqrt(z); }, "square root of each element");
        el("exp", [](cplx z) { return std::exp(z); }, "e^z of each element");
        el("log", [](cplx z) { return std::log(z); }, "natural logarithm");
        el("log10", [](cplx z) { return std::log10(z); }, "base-10 logarithm");
        el("sin", [](cplx z) { return std::sin(z); }, "sine (radians)");
        el("cos", [](cplx z) { return std::cos(z); }, "cosine (radians)");
        el("tan", [](cplx z) { return std::tan(z); }, "tangent (radians)");
        el("asin", [](cplx z) { return std::asin(z); }, "inverse sine");
        el("acos", [](cplx z) { return std::acos(z); }, "inverse cosine");
        el("atan", [](cplx z) { return std::atan(z); }, "inverse tangent");
        el("sinh", [](cplx z) { return std::sinh(z); }, "hyperbolic sine");
        el("cosh", [](cplx z) { return std::cosh(z); }, "hyperbolic cosine");
        el("tanh", [](cplx z) { return std::tanh(z); }, "hyperbolic tangent");
        el("round", [](cplx z) { return cplx(std::round(z.real()), std::round(z.imag())); }, "round to whole numbers");
        el("floor", [](cplx z) { return cplx(std::floor(z.real()), std::floor(z.imag())); }, "round down");
        el("ceil", [](cplx z) { return cplx(std::ceil(z.real()), std::ceil(z.imag())); }, "round up");

        auto square = [](const Value& v, const char* name, std::size_t pos) {
            if (v.rows() != v.cols()) throw CalcError(std::string(name) + " needs a square matrix, not " + dims(v), pos);
        };
        auto sized = [](Interpreter&, A& a, std::size_t pos, cplx fill) {
            const std::size_t r = as_count(a[0], "size", pos);
            const std::size_t c = a.size() > 1 ? as_count(a[1], "size", pos) : r;
            return make(r, c, fill, pos);
        };
        t["zeros"] = {1, 2, [sized](Interpreter& in, A& a, std::size_t p, std::ostream*) { return sized(in, a, p, 0); },
                      "zeros(n) or zeros(rows, cols)"};
        t["ones"] = {1, 2, [sized](Interpreter& in, A& a, std::size_t p, std::ostream*) { return sized(in, a, p, 1); },
                     "ones(n) or ones(rows, cols)"};
        t["eye"] = {1, 2,
                    [sized](Interpreter& in, A& a, std::size_t p, std::ostream*) {
                        Value v = sized(in, a, p, 0);
                        for (std::size_t k = 0; k < std::min(v.rows(), v.cols()); ++k) v(k, k) = 1;
                        return v;
                    },
                    "identity matrix: eye(n) or eye(rows, cols)"};
        t["rand"] = {1, 2,
                     [sized](Interpreter& in, A& a, std::size_t p, std::ostream*) {
                         Value v = sized(in, a, p, 0);
                         std::uniform_real_distribution<double> d(0, 1);
                         return map(v, [&](cplx) { return cplx(d(in.rng())); });
                     },
                     "random numbers between 0 and 1: rand(n) or rand(rows, cols)"};
        t["randn"] = {1, 2,
                      [sized](Interpreter& in, A& a, std::size_t p, std::ostream*) {
                          Value v = sized(in, a, p, 0);
                          std::normal_distribution<double> d(0, 1);
                          return map(v, [&](cplx) { return cplx(d(in.rng())); });
                      },
                      "normally distributed random numbers"};
        t["randc"] = {1, 2,
                      [sized](Interpreter& in, A& a, std::size_t p, std::ostream*) {
                          Value v = sized(in, a, p, 0);
                          std::uniform_real_distribution<double> d(-1, 1);
                          return map(v, [&](cplx) { return cplx(d(in.rng()), d(in.rng())); });
                      },
                      "random complex numbers, both parts between -1 and 1"};

        t["size"] = {1, 1,
                     [](Interpreter&, A& a, std::size_t, std::ostream*) {
                         return row_of({cplx(double(a[0].rows())), cplx(double(a[0].cols()))});
                     },
                     "[rows cols]"};
        t["numel"] = {1, 1,
                      [](Interpreter&, A& a, std::size_t, std::ostream*) {
                          return scalar(double(a[0].rows() * a[0].cols()));
                      },
                      "number of elements"};
        t["det"] = {1, 1,
                    [square](Interpreter&, A& a, std::size_t p, std::ostream*) {
                        square(a[0], "det", p);
                        return scalar(a[0].rows() == 0 ? cplx(1) : mc::det(a[0]));
                    },
                    "determinant"};
        t["inv"] = {1, 1,
                    [square](Interpreter&, A& a, std::size_t p, std::ostream*) {
                        square(a[0], "inv", p);
                        return mc::inverse(a[0]);
                    },
                    "inverse"};
        t["trace"] = {1, 1,
                      [square](Interpreter&, A& a, std::size_t p, std::ostream*) {
                          square(a[0], "trace", p);
                          return scalar(mc::trace(a[0]));
                      },
                      "sum of the diagonal"};
        t["rank"] = {1, 1,
                     [](Interpreter&, A& a, std::size_t, std::ostream*) {
                         return scalar(double(a[0].rows() && a[0].cols() ? mc::rank(a[0]) : 0));
                     },
                     "number of independent rows (or columns)"};
        t["transpose"] = {1, 1,
                          [](Interpreter&, A& a, std::size_t, std::ostream*) { return mc::transpose(a[0]); },
                          "rows become columns (same as A.')"};
        t["norm"] = {1, 2,
                     [](Interpreter&, A& a, std::size_t p, std::ostream*) {
                         const Value& v = a[0];
                         const double kind = a.size() > 1 ? as_real(a[1], "norm type", p) : 2;
                         if (std::isinf(kind)) return scalar(mc::norm_inf(v));
                         if (kind == 1) return scalar(mc::norm_1(v));
                         if (kind != 2) throw CalcError("norm(A, k): k must be 1, 2 or Inf", p);
                         if (is_vector(v) || v.rows() == 0 || v.cols() == 0) return scalar(mc::norm_fro(v));
                         // 2-norm: the largest singular value, sqrt of the largest eigenvalue of A^H A.
                         double best = 0;
                         for (cplx z : mc::eigenvalues(Value(mc::adjoint(v) * v))) best = std::max(best, z.real());
                         return scalar(std::sqrt(best));
                     },
                     "norm(A): 2-norm (largest singular value); norm(A, 1), norm(A, Inf)"};
        t["eig"] = {1, 1,
                    [square](Interpreter&, A& a, std::size_t p, std::ostream*) {
                        square(a[0], "eig", p);
                        return column_of(mc::eigenvalues(a[0]));
                    },
                    "eigenvalues, as a column"};
        t["eigvec"] = {1, 1,
                       [square](Interpreter&, A& a, std::size_t p, std::ostream*) {
                           square(a[0], "eigvec", p);
                           return mc::Eigen<cplx>(a[0]).vectors();
                       },
                       "eigenvectors as columns, in the order eig gives the values"};
        t["diag"] = {1, 1,
                     [](Interpreter&, A& a, std::size_t p, std::ostream*) {
                         const Value& v = a[0];
                         if (is_vector(v)) {
                             const auto e = elements(v);
                             Value r = make(e.size(), e.size(), 0, p);
                             for (std::size_t k = 0; k < e.size(); ++k) r(k, k) = e[k];
                             return r;
                         }
                         Value r(std::min(v.rows(), v.cols()), 1);
                         for (std::size_t k = 0; k < r.rows(); ++k) r(k, 0) = v(k, k);
                         return r;
                     },
                     "diag(v): matrix with v on the diagonal; diag(A): the diagonal of A"};
        t["solve"] = {2, 2,
                      [](Interpreter&, A& a, std::size_t p, std::ostream*) { return left_divide(a[0], a[1], p); },
                      "solve(A, b) = A \\ b"};
        t["rref"] = {1, 1,
                     [](Interpreter& in, A& a, std::size_t, std::ostream*) { return rref(a[0], nullptr, in.digits()); },
                     "reduced row echelon form (Gauss-Jordan elimination)"};
        t["rref_steps"] = {1, 1,
                           [](Interpreter& in, A& a, std::size_t, std::ostream* out) {
                               return rref(a[0], out, in.digits());
                           },
                           "rref, printing every row operation"};

        t["roots"] = {1, 1,
                      [](Interpreter&, A& a, std::size_t p, std::ostream*) {
                          if (!is_vector(a[0])) throw CalcError("roots needs a vector of coefficients", p);
                          auto c = elements(a[0]);
                          std::reverse(c.begin(), c.end()); // highest power first, as MATLAB
                          return column_of(mc::roots<cplx>(std::span<const cplx>(c)));
                      },
                      "roots([1 -3 2]) = roots of x^2 - 3x + 2 (highest power first)"};
        t["polyval"] = {2, 2,
                        [](Interpreter&, A& a, std::size_t p, std::ostream*) {
                            if (!is_vector(a[0])) throw CalcError("polyval needs a vector of coefficients", p);
                            auto c = elements(a[0]);
                            std::reverse(c.begin(), c.end());
                            return map(a[1], [&](cplx x) { return mc::polyval<cplx>(c, x); });
                        },
                        "polyval(p, x): value of polynomial p at each x"};
        t["polyfit"] = {3, 3,
                        [](Interpreter&, A& a, std::size_t p, std::ostream*) {
                            const auto x = real_elements(a[0], "x", p), y = real_elements(a[1], "y", p);
                            const std::size_t n = as_count(a[2], "degree", p);
                            auto c = mc::polyfit<double>(x, y, n);
                            std::vector<cplx> r(c.rbegin(), c.rend());
                            return row_of(r);
                        },
                        "polyfit(x, y, n): least-squares polynomial of degree n (highest power first)"};
        auto fft_cols = [](const Value& v, bool inverse) {
            if (v.rows() == 0 || v.cols() == 0) return v;
            if (is_vector(v)) {
                auto e = elements(v);
                mc::FFT<double> plan(e.size());
                if (inverse) plan.inverse(e);
                else plan.forward(e);
                return v.rows() == 1 ? row_of(e) : column_of(e);
            }
            Value r = v;
            mc::FFT<double> plan(v.rows());
            std::vector<cplx> col(v.rows());
            for (std::size_t j = 0; j < v.cols(); ++j) {
                for (std::size_t i = 0; i < v.rows(); ++i) col[i] = v(i, j);
                if (inverse) plan.inverse(col);
                else plan.forward(col);
                for (std::size_t i = 0; i < v.rows(); ++i) r(i, j) = col[i];
            }
            return r;
        };
        t["fft"] = {1, 1, [fft_cols](Interpreter&, A& a, std::size_t, std::ostream*) { return fft_cols(a[0], false); },
                    "discrete Fourier transform (of each column of a matrix)"};
        t["ifft"] = {1, 1, [fft_cols](Interpreter&, A& a, std::size_t, std::ostream*) { return fft_cols(a[0], true); },
                     "inverse of fft"};

        t["sum"] = {1, 1,
                    [](Interpreter&, A& a, std::size_t, std::ostream*) {
                        return reduce(a[0], [](const std::vector<cplx>& e) {
                            cplx s = 0;
                            for (cplx z : e) s += z;
                            return s;
                        });
                    },
                    "sum of a vector, or of each column"};
        t["prod"] = {1, 1,
                     [](Interpreter&, A& a, std::size_t, std::ostream*) {
                         return reduce(a[0], [](const std::vector<cplx>& e) {
                             cplx s = 1;
                             for (cplx z : e) s *= z;
                             return s;
                         });
                     },
                     "product of a vector, or of each column"};
        t["mean"] = {1, 1,
                     [](Interpreter&, A& a, std::size_t p, std::ostream*) {
                         if (a[0].rows() == 0 || a[0].cols() == 0) throw CalcError("mean of an empty matrix", p);
                         return reduce(a[0], [](const std::vector<cplx>& e) {
                             cplx s = 0;
                             for (cplx z : e) s += z;
                             return s / double(e.size());
                         });
                     },
                     "average of a vector, or of each column"};
        auto pick = [](bool want_max) {
            return [want_max](Interpreter&, A& a, std::size_t p, std::ostream*) {
                if (a[0].rows() == 0 || a[0].cols() == 0) throw CalcError("max/min of an empty matrix", p);
                const bool real = all_real(a[0]);
                return reduce(a[0], [&](const std::vector<cplx>& e) {
                    // Real values compare by value; complex ones by size, as MATLAB.
                    auto key = [&](cplx z) { return real ? z.real() : std::abs(z); };
                    cplx best = e[0];
                    for (cplx z : e)
                        if (want_max ? key(z) > key(best) : key(z) < key(best)) best = z;
                    return best;
                });
            };
        };
        t["max"] = {1, 1, pick(true), "largest element (of each column); complex values by size"};
        t["min"] = {1, 1, pick(false), "smallest element (of each column)"};
        t["linspace"] = {3, 3,
                         [](Interpreter&, A& a, std::size_t p, std::ostream*) {
                             const double x0 = as_real(a[0], "start", p), x1 = as_real(a[1], "end", p);
                             const std::size_t n = as_count(a[2], "count", p);
                             Value r = make(1, n, 0, p);
                             for (std::size_t k = 0; k < n; ++k)
                                 r(0, k) = n == 1 ? x1 : x0 + (x1 - x0) * double(k) / double(n - 1);
                             return r;
                         },
                         "linspace(a, b, n): n evenly spaced numbers from a to b"};
        return t;
    }();
    return table;
}

const std::map<std::string, cplx>& constants() {
    static const std::map<std::string, cplx> c = {
        {"pi", std::numbers::pi},
        {"e", std::numbers::e},
        {"i", cplx(0, 1)},
        {"j", cplx(0, 1)},
        {"Inf", std::numeric_limits<double>::infinity()},
        {"inf", std::numeric_limits<double>::infinity()},
        {"NaN", std::numeric_limits<double>::quiet_NaN()},
        {"nan", std::numeric_limits<double>::quiet_NaN()},
        {"eps", std::numeric_limits<double>::epsilon()},
    };
    return c;
}

// --- Parser ---------------------------------------------------------------------------------

class Parser {
public:
    Parser(Interpreter& in, const std::vector<Token>& t, std::ostream* out) : in_(in), t_(t), out_(out) {}

    std::size_t index() const { return i_; }
    void seek(std::size_t i) { i_ = i; }
    const Token& peek(std::size_t k = 0) const { return t_[std::min(i_ + k, t_.size() - 1)]; }
    bool op(const char* s, std::size_t k = 0) const { return peek(k).kind == Tok::Op && peek(k).text == s; }
    bool at_end() const { return peek().kind == Tok::End; }

    // range := additive [':' additive [':' additive]]
    Value expression() {
        const std::size_t pos = peek().pos;
        Value a = additive();
        if (!op(":")) return a;
        ++i_;
        Value b = additive();
        Value step = scalar(1), last = b;
        if (op(":")) {
            ++i_;
            step = b;
            last = additive();
        }
        const double x0 = as_real(a, "range start", pos), dx = as_real(step, "range step", pos),
                     x1 = as_real(last, "range end", pos);
        if (dx == 0 || !std::isfinite(x0) || !std::isfinite(dx) || !std::isfinite(x1)) return Value(1, 0);
        const double count = std::floor((x1 - x0) / dx + 1e-10);
        if (count < 0) return Value(1, 0);
        if (count + 1 > double(max_elements)) throw CalcError("range too long", pos);
        const std::size_t n = static_cast<std::size_t>(count) + 1;
        Value r(1, n);
        for (std::size_t k = 0; k < n; ++k) r(0, k) = x0 + double(k) * dx;
        return r;
    }

private:
    bool in_brackets() const { return !ctx_.empty() && ctx_.back() == '['; }

    // Inside [ ], "1 -2" is two elements but "1 - 2" and "1-2" are one (MATLAB's rule).
    bool element_break() const {
        return in_brackets() && peek().space_before && !peek(1).space_before;
    }

    Value additive() {
        Value a = multiplicative();
        while ((op("+") || op("-")) && !element_break()) {
            const Token& o = peek();
            ++i_;
            Value b = multiplicative();
            a = elementwise(a, b, o.text == "+" ? std::function<cplx(cplx, cplx)>(std::plus<cplx>())
                                                : std::function<cplx(cplx, cplx)>(std::minus<cplx>()),
                            o.text.c_str(), o.pos);
        }
        return a;
    }

    Value multiplicative() {
        Value a = unary();
        while (op("*") || op("/") || op("\\") || op(".*") || op("./")) {
            const Token o = peek();
            ++i_;
            Value b = unary();
            if (o.text == "*") a = matmul(a, b, o.pos);
            else if (o.text == "/") a = right_divide(a, b, o.pos);
            else if (o.text == "\\") a = left_divide(a, b, o.pos);
            else if (o.text == ".*") a = elementwise(a, b, std::multiplies<cplx>(), ".*", o.pos);
            else a = elementwise(a, b, std::divides<cplx>(), "./", o.pos);
        }
        return a;
    }

    // Unary minus binds looser than ^: -2^2 = -4.
    Value unary() {
        if (op("-")) {
            ++i_;
            return map(unary(), [](cplx z) { return -z; });
        }
        if (op("+")) {
            ++i_;
            return unary();
        }
        return power();
    }

    Value power() {
        Value a = postfix();
        while (op("^") || op(".^")) {
            const Token o = peek();
            ++i_;
            Value b;
            if (op("-") || op("+")) { // 2^-1
                const bool neg = op("-");
                ++i_;
                b = postfix();
                if (neg) b = map(b, [](cplx z) { return -z; });
            } else {
                b = postfix();
            }
            if (o.text == "^") a = matrix_power(a, b, o.pos);
            else a = elementwise(a, b, cpow, ".^", o.pos);
        }
        return a;
    }

    Value postfix() {
        Value a = primary();
        while ((op("'") || op(".'")) && !peek().space_before) {
            a = op("'") ? mc::adjoint(a) : mc::transpose(a);
            ++i_;
        }
        return a;
    }

    struct Index {
        bool all = false;
        Value v;
    };

    std::vector<Index> arguments(bool allow_colon) {
        ++i_; // (
        ctx_.push_back('(');
        std::vector<Index> args;
        if (op(")")) {
            ++i_;
            ctx_.pop_back();
            return args;
        }
        while (true) {
            if (allow_colon && op(":") && (op(",", 1) || op(")", 1))) {
                ++i_;
                args.push_back({true, {}});
            } else {
                args.push_back({false, expression()});
            }
            if (op(",")) {
                ++i_;
                continue;
            }
            if (op(")")) {
                ++i_;
                break;
            }
            throw CalcError(at_end() ? "missing )" : "expected , or ) here", peek().pos);
        }
        ctx_.pop_back();
        return args;
    }

    // 1-based positions from an index value, checked against the size.
    static std::vector<std::size_t> positions(const Index& ix, std::size_t size, std::size_t pos) {
        std::vector<std::size_t> p;
        if (ix.all) {
            for (std::size_t k = 0; k < size; ++k) p.push_back(k);
            return p;
        }
        for (cplx z : elements(ix.v)) {
            const double d = z.real();
            if (z.imag() != 0 || d != std::floor(d) || d < 1)
                throw CalcError("indices must be whole numbers from 1 up", pos);
            if (d > double(size))
                throw CalcError("index " + std::to_string(static_cast<long long>(d)) + " is past the end (size " +
                                    std::to_string(size) + ")",
                                pos);
            p.push_back(static_cast<std::size_t>(d) - 1);
        }
        return p;
    }

    Value index(const Value& a, const std::vector<Index>& args, std::size_t pos) {
        if (args.size() == 1) { // linear, column by column as MATLAB
            const auto p = positions(args[0], a.rows() * a.cols(), pos);
            // Shape: a vector keeps its orientation; for a matrix the result has the index's shape.
            bool as_row = a.rows() == 1;
            if (a.rows() != 1 && a.cols() != 1) as_row = !args[0].all && args[0].v.rows() == 1 && args[0].v.cols() > 1;
            Value r = as_row ? Value(1, p.size()) : Value(p.size(), 1);
            for (std::size_t k = 0; k < p.size(); ++k) {
                const cplx z = a(p[k] % a.rows(), p[k] / a.rows());
                if (as_row) r(0, k) = z;
                else r(k, 0) = z;
            }
            return r;
        }
        if (args.size() != 2) throw CalcError("use A(k) or A(row, column)", pos);
        const auto rs = positions(args[0], a.rows(), pos), cs = positions(args[1], a.cols(), pos);
        Value r(rs.size(), cs.size());
        for (std::size_t i = 0; i < rs.size(); ++i)
            for (std::size_t j = 0; j < cs.size(); ++j) r(i, j) = a(rs[i], cs[j]);
        return r;
    }

    Value primary() {
        const Token tk = peek();
        if (tk.kind == Tok::Num) {
            ++i_;
            return scalar(tk.num);
        }
        if (tk.kind == Tok::Ident) {
            ++i_;
            // In brackets, "f (x)" is two elements; elsewhere a call.
            const bool call = op("(") && !(in_brackets() && peek().space_before);
            if (const Value* v = in_.get(tk.text)) {
                if (!call) return *v;
                const auto args = arguments(true);
                return index(*v, args, tk.pos);
            }
            const auto& fns = builtins();
            if (auto f = fns.find(tk.text); f != fns.end()) {
                std::vector<Value> vals;
                if (call)
                    for (auto& a : arguments(false)) vals.push_back(std::move(a.v));
                if (vals.size() < f->second.min_args || vals.size() > f->second.max_args) {
                    const auto& b = f->second;
                    std::string n = b.min_args == b.max_args ? std::to_string(b.min_args)
                                                             : std::to_string(b.min_args) + " to " +
                                                                   std::to_string(b.max_args);
                    throw CalcError(tk.text + " takes " + n + " argument" + (b.max_args == 1 ? "" : "s") + " (" +
                                        b.help + ")",
                                    tk.pos);
                }
                return f->second.fn(in_, vals, tk.pos, out_);
            }
            if (auto c = constants().find(tk.text); c != constants().end()) {
                if (call) throw CalcError(tk.text + " is a constant, not a function", tk.pos);
                return scalar(c->second);
            }
            throw CalcError("unknown name '" + tk.text + "' (type help for the list)", tk.pos);
        }
        if (op("(")) {
            ++i_;
            ctx_.push_back('(');
            Value v = expression();
            if (!op(")")) throw CalcError(at_end() ? "missing )" : "expected ) here", peek().pos);
            ++i_;
            ctx_.pop_back();
            return v;
        }
        if (op("[")) return matrix_literal();
        if (tk.kind == Tok::End) throw CalcError("expression ends too early", tk.pos);
        throw CalcError("unexpected '" + tk.text + "'", tk.pos);
    }

    Value matrix_literal() {
        const std::size_t pos = peek().pos;
        ++i_; // [
        ctx_.push_back('[');
        std::vector<Value> rows, row;
        bool need_sep = false;
        while (true) {
            const Token& k = peek();
            if (k.kind == Tok::End) throw CalcError("missing ]", pos);
            if (op("]")) {
                ++i_;
                break;
            }
            if (op(";")) {
                ++i_;
                if (!row.empty()) rows.push_back(hcat(row, pos));
                row.clear();
                need_sep = false;
                continue;
            }
            if (op(",")) {
                ++i_;
                need_sep = false;
                continue;
            }
            if (need_sep && !k.space_before) throw CalcError("unexpected '" + k.text + "'", k.pos);
            row.push_back(expression());
            need_sep = true;
        }
        if (!row.empty()) rows.push_back(hcat(row, pos));
        ctx_.pop_back();
        return vcat(rows, pos);
    }

    Interpreter& in_;
    const std::vector<Token>& t_;
    std::ostream* out_;
    std::size_t i_ = 0;
    std::vector<char> ctx_;
};

} // namespace

// --- Interpreter ----------------------------------------------------------------------------

Interpreter::Interpreter() = default;

void Interpreter::set(const std::string& name, Value v) { vars_[name] = std::move(v); }

const Value* Interpreter::get(const std::string& name) const {
    auto it = vars_.find(name);
    return it == vars_.end() ? nullptr : &it->second;
}

Value Interpreter::evaluate(const std::string& expr) {
    const auto toks = tokenize(expr);
    Parser p(*this, toks, nullptr);
    Value v = p.expression();
    if (!p.at_end()) throw CalcError("unexpected '" + p.peek().text + "'", p.peek().pos);
    vars_["ans"] = v;
    return v;
}

std::string Interpreter::display(const std::string& name, const Value& v, int digits) {
    std::ostringstream os;
    const std::string head = name.empty() ? "" : name + " =";
    if (v.rows() == 0 || v.cols() == 0) {
        os << (head.empty() ? "" : head + " ") << "[](" << dims(v) << ")\n";
        return os.str();
    }
    // Parts smaller than 1e-13 of the largest entry are rounding noise (e.g. the imaginary part
    // of a real eigenvalue); show them as 0.
    double big = 0;
    for (std::size_t i = 0; i < v.rows(); ++i)
        for (std::size_t j = 0; j < v.cols(); ++j)
            if (std::isfinite(std::abs(v(i, j)))) big = std::max(big, std::abs(v(i, j)));
    const double noise = 1e-13 * big;
    auto clean = [&](cplx z) {
        double re = z.real(), im = z.imag();
        if (std::abs(re) < noise) re = 0;
        if (std::abs(im) < noise) im = 0;
        return cplx(re, im);
    };
    auto num = [&](double x) {
        if (x == 0) return std::string("0");
        char buf[64];
        std::snprintf(buf, sizeof buf, "%.*g", digits, x);
        return std::string(buf);
    };
    bool complex = false;
    for (std::size_t i = 0; i < v.rows(); ++i)
        for (std::size_t j = 0; j < v.cols(); ++j) complex = complex || clean(v(i, j)).imag() != 0;
    auto cell = [&](cplx z) {
        z = clean(z);
        if (!complex) return num(z.real());
        std::string im = num(std::abs(z.imag()));
        return num(z.real()) + (z.imag() < 0 || (z.imag() == 0 && std::signbit(z.imag())) ? " - " : " + ") + im + "i";
    };
    if (v.rows() == 1 && v.cols() == 1) {
        os << (head.empty() ? "" : head + " ") << cell(v(0, 0)) << "\n";
        return os.str();
    }
    std::vector<std::vector<std::string>> s(v.rows(), std::vector<std::string>(v.cols()));
    std::size_t w = 0; // one width for all columns, as MATLAB
    for (std::size_t i = 0; i < v.rows(); ++i)
        for (std::size_t j = 0; j < v.cols(); ++j) {
            s[i][j] = cell(v(i, j));
            w = std::max(w, s[i][j].size());
        }
    if (!head.empty()) os << head << "\n";
    for (std::size_t i = 0; i < v.rows(); ++i) {
        for (std::size_t j = 0; j < v.cols(); ++j) os << std::string(3 + w - s[i][j].size(), ' ') << s[i][j];
        os << "\n";
    }
    return os.str();
}

const char* Interpreter::help_text() {
    return R"(matcalc: a matrix calculator. Every value is a (complex) matrix; a number is 1x1.

  A = [1 2; 3 4]        rows separated by ;  elements by spaces or ,
  z = 2 - 3i            complex numbers (i or j)
  x = 0:0.5:2           range: start:step:end
  A(2,1)  A(:,1)  A(3)  pick elements (counting from 1; : means all)

Operators
  + - * /  \  ^         matrix arithmetic; A \ b solves A x = b, A ^ 3 = A*A*A
  .* ./ .^              element by element
  A'  A.'               conjugate transpose, plain transpose
  a, b ; c              , shows the result, ; hides it

Old MatrixCalc operations: T -> A'   D -> det(A)   I -> inv(A)   C (Cramer) -> A \ b
                           E -> rref(A) or rref_steps(A)   R -> rank(A)

Commands
  help [function]   vars   clear [name]   format short|long   timing on|off   exit

Functions (help name for details)
)";
}

bool Interpreter::run_command(const std::string& line, std::ostream& out, bool& keep_going) {
    std::istringstream is(line);
    std::string cmd, arg, extra;
    is >> cmd;
    is >> arg;
    is >> extra;
    static const std::vector<std::string> cmds = {"help", "vars", "who", "clear", "format", "timing", "exit", "quit"};
    if (std::find(cmds.begin(), cmds.end(), cmd) == cmds.end()) return false;
    // "clear = 3" or "format(2)" are not commands.
    const auto first = line.find_first_not_of(" \t");
    const auto after = line.find_first_not_of(" \t", first + cmd.size());
    if (after != std::string::npos && (line[after] == '=' || line[after] == '(')) return false;
    if (!extra.empty()) throw CalcError(cmd + ": too many words");
    if (cmd == "exit" || cmd == "quit") {
        keep_going = false;
    } else if (cmd == "help") {
        if (arg.empty()) {
            out << help_text();
            std::string line_out = " ";
            for (const auto& [name, b] : builtins()) {
                (void)b;
                if (line_out.size() + name.size() > 76) out << line_out << "\n", line_out = " ";
                line_out += " " + name;
            }
            out << line_out << "\n  Constants: pi e i j Inf NaN eps, and ans (the last result)\n";
        } else if (auto f = builtins().find(arg); f != builtins().end()) {
            out << "  " << arg << ": " << f->second.help << "\n";
        } else {
            throw CalcError("no help for '" + arg + "'");
        }
    } else if (cmd == "vars" || cmd == "who") {
        if (vars_.empty()) out << "  (no variables)\n";
        for (const auto& [name, v] : vars_) out << "  " << name << "  " << dims(v) << "\n";
    } else if (cmd == "clear") {
        if (arg.empty()) vars_.clear();
        else if (!vars_.erase(arg)) throw CalcError("no variable '" + arg + "'");
    } else if (cmd == "format") {
        if (arg == "long") digits_ = 15;
        else if (arg == "short" || arg.empty()) digits_ = 5;
        else throw CalcError("use format short or format long");
    } else if (cmd == "timing") {
        if (arg == "on") timing_ = true;
        else if (arg == "off") timing_ = false;
        else throw CalcError("use timing on or timing off");
    }
    return true;
}

bool Interpreter::run_line(const std::string& line, std::ostream& out) {
    had_error_ = false;
    bool keep_going = true;
    auto report = [&](const std::string& msg, std::size_t pos) {
        had_error_ = true;
        if (pos != std::string::npos && pos <= line.size()) out << line << "\n" << std::string(pos, ' ') << "^\n";
        out << "error: " << msg << "\n";
    };
    try {
        // A command alone on its line ("help .^" need not be valid input for the tokenizer).
        if (line.find_first_of(",;") == std::string::npos && run_command(line, out, keep_going)) return keep_going;
        const auto toks = tokenize(line);
        Parser p(*this, toks, &out);
        while (!p.at_end()) {
            if (p.op(";") || p.op(",")) { // empty statement
                p.seek(p.index() + 1);
                continue;
            }
            // A command can also be one statement among others, as in MATLAB:
            // "format long, pi" or "x = 2; timing on". Commands never contain ',' or ';'.
            if (p.peek().kind == Tok::Ident) {
                const std::size_t start = p.peek().pos, cut = line.find_first_of(",;", start);
                if (run_command(line.substr(start, cut == std::string::npos ? cut : cut - start), out, keep_going)) {
                    if (!keep_going) return false;
                    while (!p.at_end() && p.peek().pos < cut) p.seek(p.index() + 1);
                    continue; // the separator, if any, is skipped as an empty statement
                }
            }
            std::string name = "ans";
            if (p.peek().kind == Tok::Ident && p.op("=", 1)) {
                name = p.peek().text;
                if (constants().count(name) || builtins().count(name))
                    throw CalcError("'" + name + "' is a built-in name; choose another", p.peek().pos);
                p.seek(p.index() + 2);
            }
            const auto t0 = std::chrono::steady_clock::now();
            Value v = p.expression();
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            bool show = true;
            if (p.op(";")) show = false, p.seek(p.index() + 1);
            else if (p.op(",")) p.seek(p.index() + 1);
            else if (!p.at_end()) throw CalcError("unexpected '" + p.peek().text + "' (missing operator?)", p.peek().pos);
            if (show) out << display(name, v, digits_);
            if (timing_) {
                char buf[64];
                std::snprintf(buf, sizeof buf, "  (%.3f ms)\n", ms);
                out << buf;
            }
            vars_[name] = std::move(v);
        }
    } catch (const CalcError& e) {
        report(e.what(), e.pos);
    } catch (const mc::error& e) {
        report(e.what(), std::string::npos);
    } catch (const std::bad_alloc&) {
        report("out of memory", std::string::npos);
    }
    return keep_going;
}

} // namespace matcalc
