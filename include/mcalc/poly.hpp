// Polynomials, stored lowest power first: c = {c0, c1, c2} means c0 + c1 x + c2 x^2.
//
//   mc::polyval(c, x)              // value at x (Horner's rule)
//   mc::roots(c)                   // all complex roots (eigenvalues of the companion matrix)
//   mc::PolyFit f(x, y, degree)    // least-squares fit; degree = points - 1 interpolates
//   mc::polyfit(x, y, degree)      // the same, returning coefficients
//   mc::poly_to_string(c)          // "2x^2 - 3x + 1"
#pragma once

#include "eigen.hpp"
#include "error.hpp"
#include "io.hpp"
#include "qr.hpp"

#include <cmath>
#include <complex>
#include <span>
#include <string>
#include <vector>

namespace mc {

/// Value of the polynomial at x.
template <Scalar T> T polyval(std::span<const T> c, T x) {
    T v = 0;
    for (std::size_t k = c.size(); k-- > 0;) v = v * x + c[k];
    return v;
}
inline double polyval(const std::vector<double>& c, double x) { return polyval<double>(c, x); }

/// Coefficients of the derivative.
template <Scalar T> std::vector<T> polyder(std::span<const T> c) {
    std::vector<T> d;
    for (std::size_t k = 1; k < c.size(); ++k) d.push_back(c[k] * real_t<T>(k));
    return d;
}

/// All roots, with multiplicity, as eigenvalues of the companion matrix (what MATLAB's roots
/// does). Leading zero coefficients are dropped; zero roots are found exactly. Repeated roots
/// are less accurate (a double root to about half the digits), as for any method.
template <Scalar T> std::vector<std::complex<real_t<T>>> roots(std::span<const T> c) {
    using C = std::complex<real_t<T>>;
    std::size_t deg = c.size();
    while (deg > 0 && c[deg - 1] == T(0)) --deg;
    if (deg == 0) throw error("roots: the zero polynomial has no defined roots");
    --deg; // c[deg] is the leading coefficient
    std::size_t zeros = 0;
    while (zeros < deg && c[zeros] == T(0)) ++zeros;
    const std::size_t m = deg - zeros; // degree after removing the zero roots
    std::vector<C> r(zeros, C(0));
    if (m == 0) return r;
    // Companion matrix of x^m + a_{m-1} x^{m-1} + ... + a_0, a_k = c[zeros+k] / c[deg]:
    // first row -a_{m-1} ... -a_0, ones on the subdiagonal.
    Matrix<T> M(m, m, T(0));
    for (std::size_t j = 0; j < m; ++j) M(0, j) = -c[deg - 1 - j] / c[deg];
    for (std::size_t i = 1; i < m; ++i) M(i, i - 1) = T(1);
    const auto ev = eigenvalues(M);
    r.insert(r.end(), ev.begin(), ev.end());
    return r;
}
inline std::vector<cplx> roots(const std::vector<double>& c) { return roots<double>(std::span<const double>(c)); }

/// Least-squares polynomial fit of the given degree: minimises sum (p(x_i) - y_i)^2. With
/// degree = number of points - 1 the polynomial passes through every point (interpolation).
///
///   mc::PolyFit<double> f(x, y, 3);
///   f(2.5)               // value of the fitted polynomial (accurate)
///   f.coefficients()     // the same polynomial in powers of x, lowest first
///   f.rms_error()        // root-mean-square distance from the points
///
/// Internally x is shifted and scaled to t in [-1, 1], which keeps the fit well conditioned,
/// and values are computed in t. The powers-of-x coefficients are exact in principle but, for
/// points far from x = 0 and a high degree, evaluating them loses digits (the terms grow huge and
/// cancel); use operator() for values and coefficients() for display.
/// Throws if there are fewer distinct x values than degree + 1.
template <std::floating_point R> class PolyFit {
public:
    PolyFit(std::span<const R> x, std::span<const R> y, std::size_t degree) {
        if (x.size() != y.size()) throw dimension_error("polyfit: x and y have different lengths");
        const std::size_t m = x.size(), n = degree + 1;
        if (m < n) throw dimension_error("polyfit: need at least degree + 1 points");
        R lo = x[0], hi = x[0];
        for (R v : x) lo = std::min(lo, v), hi = std::max(hi, v);
        mid_ = (lo + hi) / 2;
        half_ = hi > lo ? (hi - lo) / 2 : R(1);
        Matrix<R> V(m, n);
        for (std::size_t i = 0; i < m; ++i) {
            const R t = (x[i] - mid_) / half_;
            R p = 1;
            for (std::size_t k = 0; k < n; ++k) V(i, k) = p, p *= t;
        }
        QR<R> qr(V);
        if (qr.rank() < n) throw singular_error("polyfit: not enough distinct x values for this degree");
        a_ = qr.solve(y);
        R ss = 0;
        for (std::size_t i = 0; i < m; ++i) ss += (operator()(x[i]) - y[i]) * (operator()(x[i]) - y[i]);
        rms_ = std::sqrt(ss / R(m));
    }
    PolyFit(const std::vector<R>& x, const std::vector<R>& y, std::size_t degree)
        : PolyFit(std::span<const R>(x), std::span<const R>(y), degree) {}

    R operator()(R x) const { return polyval<R>(a_, (x - mid_) / half_); }
    std::size_t degree() const noexcept { return a_.size() - 1; }
    R rms_error() const noexcept { return rms_; }

    /// The fitted polynomial in powers of x, lowest first.
    std::vector<R> coefficients() const {
        // p(x) = sum a_k t^k with t = (x - mid)/half: expand, keeping a running power of t in x.
        std::vector<R> c(a_.size(), R(0)), tk{R(1)};
        for (std::size_t k = 0; k < a_.size(); ++k) {
            for (std::size_t j = 0; j < tk.size(); ++j) c[j] += a_[k] * tk[j];
            std::vector<R> next(tk.size() + 1, R(0)); // tk * (x - mid) / half
            for (std::size_t j = 0; j < tk.size(); ++j) next[j + 1] += tk[j] / half_, next[j] -= tk[j] * mid_ / half_;
            tk = std::move(next);
        }
        return c;
    }

private:
    std::vector<R> a_; // coefficients in t
    R mid_ = 0, half_ = 1, rms_ = 0;
};

/// Shortcut: the fitted polynomial's coefficients in powers of x (see PolyFit).
template <std::floating_point R>
std::vector<R> polyfit(std::span<const R> x, std::span<const R> y, std::size_t degree) {
    return PolyFit<R>(x, y, degree).coefficients();
}
inline std::vector<double> polyfit(const std::vector<double>& x, const std::vector<double>& y,
                                   std::size_t degree) {
    return polyfit<double>(std::span<const double>(x), std::span<const double>(y), degree);
}

/// Readable form, highest power first: {1, -3, 2} gives "2x^2 - 3x + 1". Terms that are exactly
/// zero are left out; `digits` significant digits per coefficient.
template <Scalar T> std::string poly_to_string(std::span<const T> c, int digits = 6, const std::string& var = "x") {
    std::string s;
    for (std::size_t k = c.size(); k-- > 0;) {
        if (c[k] == T(0)) continue;
        std::string coef = format_scalar(c[k], digits);
        bool negative = false;
        if constexpr (!is_complex_v<T>) {
            negative = c[k] < 0;
            if (negative) coef = format_scalar(T(-c[k]), digits);
        } else if (coef.find_first_of("+-", 1) != std::string::npos) {
            coef = "(" + coef + ")";
        }
        if (k > 0 && coef == "1") coef.clear();
        if (s.empty()) s = negative ? "-" : "";
        else s += negative ? " - " : " + ";
        s += coef;
        if (k > 0) s += var;
        if (k > 1) s += "^" + std::to_string(k);
    }
    return s.empty() ? "0" : s;
}
inline std::string poly_to_string(const std::vector<double>& c, int digits = 6) {
    return poly_to_string<double>(std::span<const double>(c), digits);
}

} // namespace mc
