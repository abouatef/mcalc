// Fast Fourier transform.
//
//   FFT<double> plan(n);   plan.forward(x);   plan.inverse(x);   // complex, in place
//   RealFFT<double> rp(n); auto X = rp.forward(samples);         // real input, n/2+1 bins
//
// A plan precomputes twiddle factors once; reuse it for every transform of the same size.
// Power-of-two sizes use an iterative radix-2 transform. Any other size uses Bluestein's
// algorithm (a chirp convolution done with a power-of-two FFT), so every length is
// O(n log n), primes included.
//
// Conventions: forward X[k] = sum_t x[t] e^{-2 pi i k t / n}, unscaled;
// inverse x[t] = (1/n) sum_k X[k] e^{+2 pi i k t / n}.
#pragma once

#include "error.hpp"
#include "scalar.hpp"

#include <cmath>
#include <complex>
#include <cstdint>
#include <memory>
#include <numbers>
#include <span>
#include <vector>

namespace mc {

template <std::floating_point R = double> class FFT {
public:
    using C = std::complex<R>;

    explicit FFT(std::size_t n) : n_(n) {
        if (n <= 1) return;
        if ((n & (n - 1)) == 0) {
            init_radix2();
        } else {
            init_bluestein();
        }
    }

    std::size_t size() const noexcept { return n_; }

    void forward(std::span<C> x) const {
        check(x.size());
        if (n_ <= 1) return;
        if (bluestein_) bluestein(x);
        else radix2(x);
    }

    void inverse(std::span<C> x) const {
        check(x.size());
        if (n_ <= 1) return;
        // ifft(x) = conj(fft(conj(x))) / n
        for (auto& v : x) v = std::conj(v);
        forward(x);
        const R s = R(1) / R(n_);
        for (auto& v : x) v = C(v.real() * s, -v.imag() * s);
    }

    std::vector<C> forward_copy(std::span<const C> x) const {
        std::vector<C> y(x.begin(), x.end());
        forward(y);
        return y;
    }
    std::vector<C> inverse_copy(std::span<const C> x) const {
        std::vector<C> y(x.begin(), x.end());
        inverse(y);
        return y;
    }

private:
    void check(std::size_t len) const {
        if (len != n_) throw dimension_error("FFT: input length does not match the plan size");
    }

    void init_radix2() {
        log2n_ = 0;
        while ((std::size_t{1} << log2n_) < n_) ++log2n_;
        rev_.resize(n_);
        for (std::size_t i = 0; i < n_; ++i) {
            std::size_t r = 0;
            for (unsigned b = 0; b < log2n_; ++b) r |= ((i >> b) & 1u) << (log2n_ - 1 - b);
            rev_[i] = static_cast<std::uint32_t>(r);
        }
        // Twiddles for each stage stored contiguously: the stage with half-length h uses
        // tw_[h - 1 + j] = e^{-2 pi i j / (2h)}, j < h. n - 1 entries in total.
        tw_.resize(n_ - 1);
        for (std::size_t h = 1; h < n_; h <<= 1)
            for (std::size_t j = 0; j < h; ++j) {
                // Computed directly (not by recurrence) so every twiddle is accurate to rounding.
                const long double a = -std::numbers::pi_v<long double> * static_cast<long double>(j) /
                                      static_cast<long double>(h);
                tw_[h - 1 + j] = C(static_cast<R>(std::cos(a)), static_cast<R>(std::sin(a)));
            }
    }

    void radix2(std::span<C> x) const {
        for (std::size_t i = 0; i < n_; ++i)
            if (i < rev_[i]) std::swap(x[i], x[rev_[i]]);
        for (std::size_t h = 1; h < n_; h <<= 1) {
            const C* w = tw_.data() + (h - 1);
            for (std::size_t s = 0; s < n_; s += 2 * h) {
                C* a = x.data() + s;
                C* b = a + h;
                for (std::size_t j = 0; j < h; ++j) {
                    const C t = mul(b[j], w[j]);
                    b[j] = a[j] - t;
                    a[j] += t;
                }
            }
        }
    }

    void init_bluestein() {
        bluestein_ = true;
        std::size_t m = 1;
        while (m < 2 * n_ - 1) m <<= 1;
        inner_ = std::make_shared<FFT<R>>(m);
        chirp_.resize(n_);
        const std::uint64_t two_n = 2 * static_cast<std::uint64_t>(n_);
        for (std::size_t k = 0; k < n_; ++k) {
            // e^{-i pi k^2 / n}; reduce k^2 mod 2n first so the angle stays small and exact.
            const std::uint64_t k2 = (static_cast<std::uint64_t>(k) * k) % two_n;
            const long double a =
                -std::numbers::pi_v<long double> * static_cast<long double>(k2) / static_cast<long double>(n_);
            chirp_[k] = C(static_cast<R>(std::cos(a)), static_cast<R>(std::sin(a)));
        }
        filter_.assign(m, C(0));
        filter_[0] = std::conj(chirp_[0]);
        for (std::size_t k = 1; k < n_; ++k) filter_[k] = filter_[m - k] = std::conj(chirp_[k]);
        inner_->forward(filter_);
    }

    void bluestein(std::span<C> x) const {
        const std::size_t m = inner_->size();
        std::vector<C> y(m, C(0));
        for (std::size_t k = 0; k < n_; ++k) y[k] = mul(x[k], chirp_[k]);
        inner_->forward(y);
        for (std::size_t k = 0; k < m; ++k) y[k] = mul(y[k], filter_[k]);
        inner_->inverse(y);
        for (std::size_t k = 0; k < n_; ++k) x[k] = mul(y[k], chirp_[k]);
    }

    std::size_t n_ = 0;
    unsigned log2n_ = 0;
    std::vector<std::uint32_t> rev_;
    std::vector<C> tw_;
    bool bluestein_ = false;
    std::shared_ptr<FFT<R>> inner_; // shared so plans are cheap to copy; never modified after construction
    std::vector<C> chirp_, filter_;
};

/// FFT of real samples. Returns the n/2 + 1 non-negative-frequency bins (the rest are
/// their complex conjugates). For even n it runs a complex FFT of half the length, so it
/// is about twice as fast as transforming the samples as complex numbers.
template <std::floating_point R = double> class RealFFT {
public:
    using C = std::complex<R>;

    explicit RealFFT(std::size_t n) : n_(n), half_(n % 2 == 0 ? n / 2 : n), plan_(half_) {
        if (n_ % 2 == 0 && n_ > 0) {
            w_.resize(n_ / 2 + 1);
            for (std::size_t k = 0; k <= n_ / 2; ++k) {
                const long double a = -2 * std::numbers::pi_v<long double> * static_cast<long double>(k) /
                                      static_cast<long double>(n_);
                w_[k] = C(static_cast<R>(std::cos(a)), static_cast<R>(std::sin(a)));
            }
        }
    }

    std::size_t size() const noexcept { return n_; }

    std::vector<C> forward(std::span<const R> x) const {
        if (x.size() != n_) throw dimension_error("RealFFT: input length does not match the plan size");
        if (n_ == 0) return {};
        if (n_ % 2) { // odd length: plain complex transform
            std::vector<C> z(x.begin(), x.end());
            plan_.forward(z);
            z.resize(n_ / 2 + 1);
            return z;
        }
        const std::size_t h = n_ / 2;
        std::vector<C> z(h);
        for (std::size_t t = 0; t < h; ++t) z[t] = C(x[2 * t], x[2 * t + 1]); // even + i*odd samples
        plan_.forward(z);
        std::vector<C> X(h + 1);
        for (std::size_t k = 0; k <= h; ++k) {
            const C zk = z[k % h], zc = std::conj(z[(h - k) % h]);
            const C even = (zk + zc) * R(0.5);
            const C odd = C(0, R(-0.5)) * (zk - zc); // (zk - zc) / 2i
            X[k] = even + mul(w_[k], odd);
        }
        return X;
    }

    /// Inverse of forward(): n/2 + 1 bins back to n real samples.
    std::vector<R> inverse(std::span<const C> X) const {
        if (X.size() != n_ / 2 + 1) throw dimension_error("RealFFT::inverse: expected n/2 + 1 bins");
        if (n_ == 0) return {};
        std::vector<R> x(n_);
        if (n_ % 2) {
            std::vector<C> full(n_);
            for (std::size_t k = 0; k < n_; ++k) full[k] = k <= n_ / 2 ? X[k] : std::conj(X[n_ - k]);
            plan_.inverse(full);
            for (std::size_t t = 0; t < n_; ++t) x[t] = full[t].real();
            return x;
        }
        const std::size_t h = n_ / 2;
        std::vector<C> z(h);
        for (std::size_t k = 0; k < h; ++k) {
            const C xk = X[k], xc = std::conj(X[h - k]);
            const C even = (xk + xc) * R(0.5);
            const C odd = mul((xk - xc) * R(0.5), std::conj(w_[k]));
            z[k] = even + C(-odd.imag(), odd.real()); // even + i*odd
        }
        plan_.inverse(z);
        for (std::size_t t = 0; t < h; ++t) {
            x[2 * t] = z[t].real();
            x[2 * t + 1] = z[t].imag();
        }
        return x;
    }

private:
    std::size_t n_, half_;
    FFT<R> plan_;
    std::vector<C> w_;
};

// One-shot helpers (they build a plan each call; keep a plan when transforming repeatedly).
template <std::floating_point R> std::vector<std::complex<R>> fft(std::span<const std::complex<R>> x) {
    return FFT<R>(x.size()).forward_copy(x);
}
template <std::floating_point R> std::vector<std::complex<R>> ifft(std::span<const std::complex<R>> x) {
    return FFT<R>(x.size()).inverse_copy(x);
}
inline std::vector<cplx> fft(const std::vector<cplx>& x) { return fft<double>(std::span<const cplx>(x)); }
inline std::vector<cplx> ifft(const std::vector<cplx>& x) { return ifft<double>(std::span<const cplx>(x)); }

} // namespace mc
