// Eigenvalues and eigenvectors of a general square matrix (real or complex).
//
//   mc::Eigen<double> e(A);          // A real or complex; results are complex
//   e.values()                       // eigenvalues lambda_k
//   e.vectors()                      // column k is an eigenvector: A v_k = lambda_k v_k, |v_k| = 1
//   mc::eigenvalues(A)               // values only (faster)
//
// Method, as in LAPACK (gebal, gehrd, hseqr, trevc):
//  1. Balancing. First, rows and columns that already isolate an eigenvalue (a row or column
//     with no other non-zeros, as in a triangular part) are swapped to the ends, where they need
//     no work. Then the rest is scaled by powers of two so that rows and columns have similar
//     sizes. Neither step changes an eigenvalue, but together they make them much more accurate
//     for badly scaled matrices (and for polynomial companion matrices).
//  2. Reduce to Hessenberg form (zero below the first subdiagonal) with Householder reflections.
//  3. Shifted QR iteration until the matrix is triangular (the Schur form A = Z T Z^H). The
//     eigenvalues are on T's diagonal. Each step uses the Wilkinson shift, the eigenvalue of the
//     trailing 2x2 block closest to its last entry, so convergence is usually quadratic.
//  4. Eigenvectors: back-substitution in T, then multiplied by Z and undo the balancing.
//
// The work is done in complex arithmetic even for real input, so a real matrix's complex
// eigenvalues come out as pairs that are conjugate to rounding accuracy (not bit-exactly).
// Hermitian (or real symmetric) input gets exactly real eigenvalues.
#pragma once

#include "error.hpp"
#include "matrix.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <utility>
#include <vector>

namespace mc {

// GCC's automatic vectorisation of the QR sweep (rows and columns of a few entries, the columns
// strided) makes it slower with AVX2 (-march=native): 9.4 ms instead of 5.1 ms for n = 100.
#if defined(__GNUC__) && !defined(__clang__)
#define MCALC_NO_AUTOVEC __attribute__((optimize("no-tree-vectorize")))
#else
#define MCALC_NO_AUTOVEC
#endif

template <Scalar T> class Eigen {
public:
    using R = real_t<T>;
    using C = std::complex<R>;

    explicit Eigen(const Matrix<T>& A, bool compute_vectors = true) : want_(compute_vectors) {
        if (A.rows() != A.cols()) throw dimension_error("Eigen: matrix is not square");
        n_ = A.rows();
        H_ = Matrix<C>(n_, n_);
        for (std::size_t i = 0; i < n_; ++i)
            for (std::size_t j = 0; j < n_; ++j) H_(i, j) = C(A(i, j));
        for (std::size_t i = 0; i < n_; ++i)
            for (std::size_t j = 0; j < n_; ++j)
                if (!std::isfinite(H_(i, j).real()) || !std::isfinite(H_(i, j).imag()))
                    throw error("Eigen: matrix has an infinite or NaN entry");
        bool hermitian = true;
        for (std::size_t i = 0; i < n_ && hermitian; ++i)
            for (std::size_t j = i; j < n_ && hermitian; ++j) hermitian = H_(i, j) == std::conj(H_(j, i));

        balance();
        if (want_) Z_ = Matrix<C>::identity(n_);
        hessenberg();
        schur();
        values_.resize(n_);
        for (std::size_t k = 0; k < n_; ++k) values_[k] = hermitian ? C(H_(k, k).real(), 0) : H_(k, k);
        if (want_) eigenvectors();
    }

    std::size_t size() const noexcept { return n_; }
    const std::vector<C>& values() const noexcept { return values_; }

    /// Eigenvectors as columns, each scaled to unit length with its largest entry real and
    /// positive. For a defective matrix (a repeated eigenvalue with too few independent
    /// eigenvectors) some columns are nearly parallel: there is no full set to return.
    const Matrix<C>& vectors() const {
        if (!want_) throw error("Eigen: eigenvectors were not computed (compute_vectors = false)");
        return V_;
    }

private:
    void swap_index(std::size_t a, std::size_t b) { // similarity by a transposition
        if (a == b) return;
        H_.swap_rows(a, b);
        H_.swap_cols(a, b);
        swaps_.emplace_back(a, b);
    }

    void balance() {
        scale_.assign(n_, R(1));
        if (n_ == 0) return;
        // Isolate eigenvalues: a row whose only non-zero in columns lo..hi is the diagonal goes to
        // position hi; a column whose only non-zero in rows lo..hi is the diagonal goes to lo.
        std::size_t lo = 0, hi = n_ - 1;
        for (bool found = true; found && hi > lo;) {
            found = false;
            for (std::size_t j = hi + 1; j-- > lo;) {
                bool isolated = true;
                for (std::size_t k = lo; k <= hi && isolated; ++k) isolated = k == j || H_(j, k) == C(0);
                if (isolated) {
                    swap_index(j, hi);
                    --hi;
                    found = true;
                    break;
                }
            }
        }
        for (bool found = true; found && hi > lo;) {
            found = false;
            for (std::size_t j = lo; j <= hi; ++j) {
                bool isolated = true;
                for (std::size_t k = lo; k <= hi && isolated; ++k) isolated = k == j || H_(k, j) == C(0);
                if (isolated) {
                    swap_index(j, lo);
                    ++lo;
                    found = true;
                    break;
                }
            }
        }
        // Scale rows and columns lo..hi (Parlett and Reinsch).
        constexpr R radix = 2, radix2 = radix * radix;
        for (bool done = false; !done;) {
            done = true;
            for (std::size_t i = lo; i <= hi; ++i) {
                R c = 0, r = 0;
                for (std::size_t j = lo; j <= hi; ++j)
                    if (j != i) c += abs1(H_(j, i)), r += abs1(H_(i, j));
                if (c == 0 || r == 0) continue;
                const R s = c + r;
                R f = 1, g = r / radix;
                while (c < g) f *= radix, c *= radix2;
                g = r * radix;
                while (c > g) f /= radix, c /= radix2;
                if ((c + r) / f < R(0.95) * s) {
                    done = false;
                    scale_[i] *= f;
                    for (std::size_t j = 0; j < n_; ++j) H_(i, j) /= f; // D^-1 A D: row / f, column * f
                    for (std::size_t j = 0; j < n_; ++j) H_(j, i) *= f;
                }
            }
        }
    }

    // Householder reduction to upper Hessenberg form. Reflection P = I - 2 u u^H / (u^H u) with
    // u = x + e^{i arg x0} |x| e1, which is Hermitian, so H <- P H P.
    void hessenberg() {
        std::vector<C> u(n_), t(n_);
        for (std::size_t k = 0; k + 2 < n_; ++k) {
            R xnorm2 = 0;
            for (std::size_t i = k + 1; i < n_; ++i) xnorm2 += std::norm(H_(i, k));
            const R xnorm = std::sqrt(xnorm2);
            const C x0 = H_(k + 1, k);
            if (xnorm == 0 || xnorm2 == std::norm(x0)) continue; // already zero below the subdiagonal
            const C phase = std::abs(x0) > 0 ? x0 / std::abs(x0) : C(1);
            for (std::size_t i = k + 1; i < n_; ++i) u[i] = H_(i, k);
            u[k + 1] += phase * xnorm;
            const R beta = R(2) / (2 * xnorm * (xnorm + std::abs(x0))); // 2 / (u^H u)
            // Left: rows k+1.., columns k..
            for (std::size_t j = k; j < n_; ++j) {
                C s = 0;
                for (std::size_t i = k + 1; i < n_; ++i) s += mul(std::conj(u[i]), H_(i, j));
                s *= beta;
                for (std::size_t i = k + 1; i < n_; ++i) H_(i, j) -= mul(u[i], s);
            }
            // Right: all rows, columns k+1..
            for (std::size_t i = 0; i < n_; ++i) {
                C s = 0;
                for (std::size_t j = k + 1; j < n_; ++j) s += mul(H_(i, j), u[j]);
                s *= beta;
                for (std::size_t j = k + 1; j < n_; ++j) H_(i, j) -= mul(s, std::conj(u[j]));
            }
            if (want_)
                for (std::size_t i = 0; i < n_; ++i) {
                    C s = 0;
                    for (std::size_t j = k + 1; j < n_; ++j) s += mul(Z_(i, j), u[j]);
                    s *= beta;
                    for (std::size_t j = k + 1; j < n_; ++j) Z_(i, j) -= mul(s, std::conj(u[j]));
                }
            H_(k + 1, k) = -phase * xnorm;
            for (std::size_t i = k + 2; i < n_; ++i) H_(i, k) = 0;
        }
    }

    // Rotation G = [c s; -conj(s) c] (c real) with G [x; y] = [r; 0].
    static void givens(C x, C y, R& c, C& s) {
        if (y == C(0)) {
            c = 1, s = 0;
            return;
        }
        if (x == C(0)) {
            c = 0, s = std::conj(y) / std::abs(y);
            return;
        }
        const R ax = std::abs(x), r = std::hypot(ax, std::abs(y));
        c = ax / r;
        s = (x / ax) * std::conj(y) / r;
    }

    // Shifted QR iteration (one implicit single-shift step at a time, bulge chasing with
    // rotations) on the active block [lo, hi], deflating converged eigenvalues off the end.
    MCALC_NO_AUTOVEC void schur() {
        if (n_ == 0) return;
        const R eps = epsilon<T>();
        R hnorm = 0;
        for (std::size_t i = 0; i < n_; ++i)
            for (std::size_t j = 0; j < n_; ++j) hnorm = std::max(hnorm, abs1(H_(i, j)));
        const R tiny = std::numeric_limits<R>::min() / eps;
        std::size_t hi = n_ - 1, iter = 0, total = 0;
        while (hi > 0) {
            std::size_t lo = hi;
            for (; lo > 0; --lo) {
                R sd = abs1(H_(lo - 1, lo - 1)) + abs1(H_(lo, lo));
                if (sd == 0) sd = hnorm;
                if (abs1(H_(lo, lo - 1)) <= std::max(eps * sd, tiny)) {
                    H_(lo, lo - 1) = 0;
                    break;
                }
            }
            if (lo == hi) { // H(hi, hi) has converged
                --hi;
                iter = 0;
                continue;
            }
            if (++total > 30 * n_ + 30) throw error("Eigen: QR iteration did not converge");
            ++iter;

            C mu;
            if (iter % 10 == 0) { // exceptional shift, breaks rare cycles
                mu = H_(hi, hi) + C(R(0.75) * abs1(H_(hi, hi - 1)));
            } else { // Wilkinson shift
                const C a = H_(hi - 1, hi - 1), b = H_(hi - 1, hi), c = H_(hi, hi - 1), d = H_(hi, hi);
                const C half = (a - d) * R(0.5);
                const C disc = std::sqrt(half * half + b * c);
                const C m1 = d - c * b / (half + disc), m2 = d - c * b / (half - disc);
                const bool ok1 = std::isfinite(m1.real()) && std::isfinite(m1.imag());
                const bool ok2 = std::isfinite(m2.real()) && std::isfinite(m2.imag());
                if (ok1 && ok2) mu = std::abs(m1 - d) <= std::abs(m2 - d) ? m1 : m2;
                else mu = ok1 ? m1 : ok2 ? m2 : d;
            }

            // Rows are updated from column (k-1) to the end of the matrix (or of the block when
            // only values are wanted); columns from row 0 (or lo) to k+2.
            const std::size_t jend = want_ ? n_ : hi + 1;
            const std::size_t ibeg = want_ ? 0 : lo;
            C x = H_(lo, lo) - mu, y = H_(lo + 1, lo);
            for (std::size_t k = lo; k < hi; ++k) {
                if (k > lo) x = H_(k, k - 1), y = H_(k + 1, k - 1);
                R c;
                C s;
                givens(x, y, c, s);
                for (std::size_t j = (k > lo ? k - 1 : lo); j < jend; ++j) {
                    const C h1 = H_(k, j), h2 = H_(k + 1, j);
                    H_(k, j) = c * h1 + s * h2;
                    H_(k + 1, j) = -std::conj(s) * h1 + c * h2;
                }
                if (k > lo) H_(k + 1, k - 1) = 0;
                const std::size_t iend = std::min(k + 2, hi);
                for (std::size_t i = ibeg; i <= iend; ++i) {
                    const C h1 = H_(i, k), h2 = H_(i, k + 1);
                    H_(i, k) = c * h1 + std::conj(s) * h2;
                    H_(i, k + 1) = -s * h1 + c * h2;
                }
                if (want_)
                    for (std::size_t i = 0; i < n_; ++i) {
                        const C z1 = Z_(i, k), z2 = Z_(i, k + 1);
                        Z_(i, k) = c * z1 + std::conj(s) * z2;
                        Z_(i, k + 1) = -s * z1 + c * z2;
                    }
            }
        }
    }

    // Eigenvectors of the triangular T by back-substitution, then v = P D Z y (P: the swaps of
    // balance(), undone in reverse order).
    void eigenvectors() {
        const R eps = epsilon<T>();
        R tnorm = 0;
        for (std::size_t i = 0; i < n_; ++i)
            for (std::size_t j = i; j < n_; ++j) tnorm = std::max(tnorm, abs1(H_(i, j)));
        const R small = std::max(eps * tnorm, std::numeric_limits<R>::min());
        V_ = Matrix<C>(n_, n_);
        std::vector<C> y(n_), v(n_);
        for (std::size_t k = 0; k < n_; ++k) {
            const C lambda = H_(k, k);
            std::fill(y.begin(), y.end(), C(0));
            y[k] = 1;
            for (std::size_t i = k; i-- > 0;) {
                C s = 0;
                for (std::size_t j = i + 1; j <= k; ++j) s += H_(i, j) * y[j];
                C d = H_(i, i) - lambda;
                if (abs1(d) < small) d = small; // equal eigenvalues: perturb, as LAPACK does
                y[i] = -s / d;
            }
            R vmax = 0;
            std::size_t imax = 0;
            R vnorm2 = 0;
            for (std::size_t i = 0; i < n_; ++i) {
                C s = 0;
                for (std::size_t j = 0; j <= k; ++j) s += Z_(i, j) * y[j];
                v[i] = s * scale_[i];
                vnorm2 += std::norm(v[i]);
            }
            for (std::size_t t = swaps_.size(); t-- > 0;) std::swap(v[swaps_[t].first], v[swaps_[t].second]);
            for (std::size_t i = 0; i < n_; ++i)
                if (std::abs(v[i]) > vmax) vmax = std::abs(v[i]), imax = i;
            const C fix = vmax > 0 ? std::conj(v[imax]) / (vmax * std::sqrt(vnorm2)) : C(1);
            for (std::size_t i = 0; i < n_; ++i) V_(i, k) = v[i] * fix;
        }
    }

    std::size_t n_ = 0;
    bool want_;
    Matrix<C> H_, Z_, V_;
    std::vector<R> scale_;
    std::vector<std::pair<std::size_t, std::size_t>> swaps_;
    std::vector<C> values_;
};

/// Eigenvalues only (skips the eigenvector work).
template <Scalar T> std::vector<std::complex<real_t<T>>> eigenvalues(const Matrix<T>& A) {
    return Eigen<T>(A, false).values();
}

} // namespace mc
