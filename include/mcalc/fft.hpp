// Fast Fourier transform.
//
//   FFT<double> plan(n);   plan.forward(x);   plan.inverse(x);   // complex, in place
//   RealFFT<double> rp(n); auto X = rp.forward(samples);         // real input, n/2+1 bins
//
// A plan precomputes twiddle factors once; reuse it for every transform of the same size.
// Sizes whose prime factors are all small (2, 3, 5, 7, ... up to 31; e.g. 1000 = 2^3 5^3) use a
// mixed-radix transform: the length is split into factors and each pass does many small DFTs
// of that size (radix 2, 3, 4 and 5 hand-written, larger primes generic). The passes use the
// Stockham layout, which writes each pass in order into a second buffer, so no bit-reversal
// shuffle is needed. Sizes with a larger prime factor use Bluestein's algorithm (a chirp
// convolution done with a mixed-radix FFT), so every length is O(n log n), primes included.
//
// Conventions: forward X[k] = sum_t x[t] e^{-2 pi i k t / n}, unscaled;
// inverse x[t] = (1/n) sum_k X[k] e^{+2 pi i k t / n}.
#pragma once

#include "error.hpp"
#include "scalar.hpp"

#include <cmath>
#include <complex>
#include <array>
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
        if (smooth(n)) init_stockham();
        else init_bluestein();
    }

    /// Largest prime factor handled by the mixed-radix passes; sizes with a larger prime factor
    /// go through Bluestein.
    static constexpr std::size_t max_radix = 31;

    /// True if every prime factor of n is at most max_radix (such sizes are the fastest).
    static bool smooth(std::size_t n) {
        if (n == 0) return false;
        for (std::size_t p = 2; p <= max_radix; ++p)
            while (n % p == 0) n /= p;
        return n == 1;
    }

    std::size_t size() const noexcept { return n_; }

    void forward(std::span<C> x) const {
        check(x.size());
        if (n_ <= 1) return;
        if (bluestein_) bluestein(x);
        else stockham(x);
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

    static C root(std::size_t k, std::size_t m) { // e^{-2 pi i k / m}, accurate to rounding
        const long double a = -2 * std::numbers::pi_v<long double> * static_cast<long double>(k % m) /
                              static_cast<long double>(m);
        return C(static_cast<R>(std::cos(a)), static_cast<R>(std::sin(a)));
    }

    // One pass combines p transforms of length l into transforms of length L = l p; there are
    // r = n / L of them. Transform k's output f is stored at f r + k, so the last pass (r = 1)
    // leaves the result in natural order.
    struct Pass {
        std::size_t p, l, r, tw; // tw: offset of this pass's twiddles W_L^{q a} in tw_
    };

    void init_stockham() {
        std::vector<std::size_t> f;
        std::size_t m = n_;
        while (m % 4 == 0) f.push_back(4), m /= 4;
        for (std::size_t p = 2; p <= max_radix; ++p)
            while (m % p == 0) f.push_back(p), m /= p;
        std::size_t l = 1;
        for (std::size_t p : f) {
            const std::size_t L = l * p;
            passes_.push_back({p, l, n_ / L, tw_.size()});
            for (std::size_t a = 0; a < l; ++a)
                for (std::size_t q = 1; q < p; ++q) tw_.push_back(root(q * a, L));
            if (p > 5 && roots_[p].empty())
                for (std::size_t j = 0; j < p; ++j) roots_[p].push_back(root(j, p));
            l = L;
        }
    }

    void stockham(std::span<C> x) const {
        thread_local std::vector<C> work;
        if (work.size() < n_) work.resize(n_);
        C* src = x.data();
        C* dst = work.data();
        for (const Pass& ps : passes_) {
            switch (ps.p) {
            case 2: pass2(ps, src, dst); break;
            case 3: pass3(ps, src, dst); break;
            case 4: pass4(ps, src, dst); break;
            case 5: pass5(ps, src, dst); break;
            default: pass_generic(ps, src, dst); break;
            }
            std::swap(src, dst);
        }
        if (src != x.data()) std::copy(src, src + n_, x.data());
    }

    // Each pass: for every a < l and k < r, load z_q = src[(a p + q) r + k] W_L^{q a}, do a
    // length-p DFT over q, store output b at dst[(a + l b) r + k].
    static C mul_neg_i(C v) { return C(v.imag(), -v.real()); } // v * (-i)

    void pass2(const Pass& ps, const C* src, C* dst) const {
        const std::size_t l = ps.l, r = ps.r;
        for (std::size_t a = 0; a < l; ++a) {
            const C w1 = tw_[ps.tw + a];
            const C* s = src + 2 * a * r;
            C* d = dst + a * r;
            for (std::size_t k = 0; k < r; ++k) {
                const C z0 = s[k], z1 = mul(s[r + k], w1);
                d[k] = z0 + z1;
                d[l * r + k] = z0 - z1;
            }
        }
    }

    void pass3(const Pass& ps, const C* src, C* dst) const {
        const std::size_t l = ps.l, r = ps.r;
        const R h = R(0.86602540378443864676372317075293618L); // sqrt(3)/2
        for (std::size_t a = 0; a < l; ++a) {
            const C w1 = tw_[ps.tw + 2 * a], w2 = tw_[ps.tw + 2 * a + 1];
            const C* s = src + 3 * a * r;
            C* d = dst + a * r;
            for (std::size_t k = 0; k < r; ++k) {
                const C z0 = s[k], z1 = mul(s[r + k], w1), z2 = mul(s[2 * r + k], w2);
                const C t1 = z1 + z2, t2 = z0 - t1 * R(0.5), t3 = mul_neg_i((z1 - z2) * h);
                d[k] = z0 + t1;
                d[l * r + k] = t2 + t3;
                d[2 * l * r + k] = t2 - t3;
            }
        }
    }

    void pass4(const Pass& ps, const C* src, C* dst) const {
        const std::size_t l = ps.l, r = ps.r;
        for (std::size_t a = 0; a < l; ++a) {
            const C* w = &tw_[ps.tw + 3 * a];
            const C w1 = w[0], w2 = w[1], w3 = w[2];
            const C* s = src + 4 * a * r;
            C* d = dst + a * r;
            for (std::size_t k = 0; k < r; ++k) {
                const C z0 = s[k], z1 = mul(s[r + k], w1), z2 = mul(s[2 * r + k], w2), z3 = mul(s[3 * r + k], w3);
                const C t0 = z0 + z2, t1 = z0 - z2, t2 = z1 + z3, t3 = mul_neg_i(z1 - z3);
                d[k] = t0 + t2;
                d[l * r + k] = t1 + t3;
                d[2 * l * r + k] = t0 - t2;
                d[3 * l * r + k] = t1 - t3;
            }
        }
    }

    void pass5(const Pass& ps, const C* src, C* dst) const {
        const std::size_t l = ps.l, r = ps.r;
        const R c1 = R(0.30901699437494742410229341718281906L);  // cos(2 pi / 5)
        const R c2 = R(-0.80901699437494742410229341718281906L); // cos(4 pi / 5)
        const R s1 = R(0.95105651629515357211643933337938214L);  // sin(2 pi / 5)
        const R s2 = R(0.58778525229247312916870595463907277L);  // sin(4 pi / 5)
        for (std::size_t a = 0; a < l; ++a) {
            const C* w = &tw_[ps.tw + 4 * a];
            const C* s = src + 5 * a * r;
            C* d = dst + a * r;
            for (std::size_t k = 0; k < r; ++k) {
                const C z0 = s[k], z1 = mul(s[r + k], w[0]), z2 = mul(s[2 * r + k], w[1]),
                        z3 = mul(s[3 * r + k], w[2]), z4 = mul(s[4 * r + k], w[3]);
                const C b1 = z1 + z4, b2 = z2 + z3, d1 = z1 - z4, d2 = z2 - z3;
                const C e1 = z0 + b1 * c1 + b2 * c2, e2 = z0 + b1 * c2 + b2 * c1;
                const C f1 = mul_neg_i(d1 * s1 + d2 * s2), f2 = mul_neg_i(d1 * s2 - d2 * s1);
                d[k] = z0 + b1 + b2;
                d[l * r + k] = e1 + f1;
                d[2 * l * r + k] = e2 + f2;
                d[3 * l * r + k] = e2 - f2;
                d[4 * l * r + k] = e1 - f1;
            }
        }
    }

    void pass_generic(const Pass& ps, const C* src, C* dst) const {
        const std::size_t p = ps.p, l = ps.l, r = ps.r;
        const C* rt = roots_[p].data();
        std::array<C, max_radix> z;
        for (std::size_t a = 0; a < l; ++a) {
            const C* w = &tw_[ps.tw + (p - 1) * a];
            const C* s = src + p * a * r;
            C* d = dst + a * r;
            for (std::size_t k = 0; k < r; ++k) {
                z[0] = s[k];
                for (std::size_t q = 1; q < p; ++q) z[q] = mul(s[q * r + k], w[q - 1]);
                for (std::size_t b = 0; b < p; ++b) {
                    C acc = z[0];
                    for (std::size_t q = 1, e = b; q < p; ++q, e = (e + b) % p) acc += mul(z[q], rt[e]);
                    d[b * l * r + k] = acc;
                }
            }
        }
    }

    void init_bluestein() {
        bluestein_ = true;
        std::size_t m = 2 * n_ - 1; // inner size: the next size made of 2s, 3s and 5s
        auto nice = [](std::size_t v) {
            for (std::size_t p : {2, 3, 5})
                while (v % p == 0) v /= p;
            return v == 1;
        };
        while (!nice(m)) ++m;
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
    std::vector<Pass> passes_;
    std::vector<C> tw_;
    std::array<std::vector<C>, max_radix + 1> roots_; // W_p^j for the generic passes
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
