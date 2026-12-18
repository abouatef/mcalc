// Scalar traits and small numeric helpers shared by every part of mcalc.
#pragma once

#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <limits>
#include <type_traits>

namespace mc {

template <class T> struct is_complex : std::false_type {};
template <class R> struct is_complex<std::complex<R>> : std::true_type {};
template <class T> inline constexpr bool is_complex_v = is_complex<T>::value;

template <class T> struct real_of { using type = T; };
template <class R> struct real_of<std::complex<R>> { using type = R; };
/// The real type underlying T: double for both double and std::complex<double>.
template <class T> using real_t = typename real_of<T>::type;

/// Element types mcalc works with: float, double, long double and std::complex of those.
template <class T>
concept Scalar = std::floating_point<real_t<T>> && (std::floating_point<T> || is_complex_v<T>);

using cplx = std::complex<double>;

template <Scalar T> constexpr T conj(const T& x) {
    if constexpr (is_complex_v<T>) return std::conj(x);
    else return x;
}

/// |x|^2 without a square root.
template <Scalar T> constexpr real_t<T> abs2(const T& x) {
    if constexpr (is_complex_v<T>) return x.real() * x.real() + x.imag() * x.imag();
    else return x * x;
}

/// |re| + |im|: the cheap magnitude LAPACK uses to choose pivots.
template <Scalar T> real_t<T> abs1(const T& x) {
    if constexpr (is_complex_v<T>) return std::abs(x.real()) + std::abs(x.imag());
    else return std::abs(x);
}

/// Product without the NaN/Inf recovery path that std::complex operator* takes
/// (it calls __muldc3 and blocks vectorisation). Same result for finite values.
template <Scalar T> constexpr T mul(const T& a, const T& b) {
    if constexpr (is_complex_v<T>)
        return T(a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real());
    else return a * b;
}

template <Scalar T> constexpr real_t<T> epsilon() { return std::numeric_limits<real_t<T>>::epsilon(); }

namespace detail {

/// y[0..n) += a * x[0..n). The hot loop of LU and of the matrix-multiply kernel.
template <Scalar T> inline void axpy(std::size_t n, T a, const T* __restrict x, T* __restrict y) {
    if constexpr (is_complex_v<T>) {
        // std::complex<R> is layout-compatible with R[2], so work on the real arrays:
        // it vectorises far better than complex arithmetic.
        using R = real_t<T>;
        const R ar = a.real(), ai = a.imag();
        const R* xr = reinterpret_cast<const R*>(x);
        R* yr = reinterpret_cast<R*>(y);
        for (std::size_t j = 0; j < n; ++j) {
            const R br = xr[2 * j], bi = xr[2 * j + 1];
            yr[2 * j] += ar * br - ai * bi;
            yr[2 * j + 1] += ar * bi + ai * br;
        }
    } else {
        for (std::size_t j = 0; j < n; ++j) y[j] += a * x[j];
    }
}

} // namespace detail
} // namespace mc
