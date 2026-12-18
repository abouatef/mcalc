// LU factorisation with partial pivoting: P A = L U.
//
// Factor once, then solve as many right-hand sides as needed: each solve is O(n^2)
// against O(n^3) for the factorisation. This is the pattern a circuit simulator uses
// (one factorisation per Newton step, or one per frequency point in AC analysis).
//
// The factorisation is blocked like LAPACK's getrf: a narrow panel is factored row by
// row, then the rest of the matrix is updated with one matrix-multiply call, which
// keeps most of the O(n^3) work inside the cache-blocked kernel.
#pragma once

#include "matrix.hpp"

#include <span>
#include <vector>

namespace mc {

template <Scalar T> class LU {
public:
    using R = real_t<T>;

    LU() = default;
    /// Factors A. Pass an rvalue (std::move) to factor in place without a copy.
    explicit LU(Matrix<T> A) { factor(std::move(A)); }

    void factor(Matrix<T> A) {
        if (!A.is_square()) throw dimension_error("LU: matrix is not square");
        lu_ = std::move(A);
        const std::size_t n = lu_.rows();
        piv_.resize(n);
        swaps_ = 0;
        singular_ = false;
        min_pivot_ = n ? std::numeric_limits<R>::infinity() : R(0);
        R scale = 0;
        for (std::size_t k = 0; k < lu_.size(); ++k) scale = std::max(scale, abs1(lu_.data()[k]));
        tol_ = R(n) * epsilon<T>() * scale;

        constexpr std::size_t NB = 48; // panel width
        for (std::size_t k0 = 0; k0 < n; k0 += NB) {
            const std::size_t nb = std::min(NB, n - k0);
            factor_panel(k0, nb);
            const std::size_t j1 = k0 + nb; // first column right of the panel
            if (j1 >= n) break;
            // U12 = L11^-1 A12 (unit lower triangular solve, row operations on contiguous rows)
            for (std::size_t r = k0 + 1; r < j1; ++r)
                for (std::size_t s = k0; s < r; ++s)
                    detail::axpy(n - j1, T(-lu_(r, s)), &lu_(s, j1), &lu_(r, j1));
            // A22 -= L21 U12
            detail::gemm_kernel(n - j1, n - j1, nb, T(-1), &lu_(j1, k0), n, &lu_(k0, j1), n, &lu_(j1, j1), n);
        }
    }

    std::size_t size() const noexcept { return lu_.rows(); }

    /// True when some pivot is at or below n * eps * max|a_ij|: the matrix is singular
    /// to working precision, and solve() / inverse() throw singular_error.
    bool singular() const noexcept { return singular_; }

    /// Smallest |u_kk|. Compare with tolerance() to see how close to singular A is.
    R min_pivot() const noexcept { return min_pivot_; }
    R tolerance() const noexcept { return tol_; }

    T determinant() const {
        T d(swaps_ % 2 ? -1 : 1);
        for (std::size_t i = 0; i < size(); ++i) d = mul(d, lu_(i, i));
        return d;
    }

    /// Solves A x = b in place (b becomes x).
    void solve_inplace(std::span<T> b) const {
        check_solvable(b.size());
        const std::size_t n = size();
        for (std::size_t k = 0; k < n; ++k)
            if (piv_[k] != k) std::swap(b[k], b[piv_[k]]);
        for (std::size_t i = 0; i < n; ++i) { // L y = P b
            const T* l = &lu_(i, 0);
            T s = b[i];
            for (std::size_t j = 0; j < i; ++j) s -= mul(l[j], b[j]);
            b[i] = s;
        }
        for (std::size_t i = n; i-- > 0;) { // U x = y
            const T* u = &lu_(i, 0);
            T s = b[i];
            for (std::size_t j = i + 1; j < n; ++j) s -= mul(u[j], b[j]);
            b[i] = s / u[i];
        }
    }

    std::vector<T> solve(std::span<const T> b) const {
        std::vector<T> x(b.begin(), b.end());
        solve_inplace(x);
        return x;
    }

    /// Solves A X = B for every column of B at once.
    /// Rows are handled in blocks: the contribution of all earlier blocks is subtracted with
    /// one matrix-multiply call, so most of the work runs in the fast kernel.
    Matrix<T> solve(Matrix<T> B) const {
        check_solvable(B.rows());
        const std::size_t n = size(), m = B.cols();
        if (n == 0 || m == 0) return B;
        constexpr std::size_t NB = 64;
        for (std::size_t k = 0; k < n; ++k) B.swap_rows(k, piv_[k]);
        // L Y = P B, top to bottom
        for (std::size_t i0 = 0; i0 < n; i0 += NB) {
            const std::size_t i1 = std::min(n, i0 + NB);
            if (i0 > 0) // B[i0:i1] -= L[i0:i1, 0:i0] * Y[0:i0]
                detail::gemm_kernel(i1 - i0, m, i0, T(-1), &lu_(i0, 0), n, B.data(), m, &B(i0, 0), m);
            for (std::size_t i = i0 + 1; i < i1; ++i)
                for (std::size_t j = i0; j < i; ++j) detail::axpy(m, T(-lu_(i, j)), &B(j, 0), &B(i, 0));
        }
        // U X = Y, bottom to top
        for (std::size_t i1 = n; i1 > 0;) {
            const std::size_t i0 = i1 > NB ? i1 - NB : 0;
            if (i1 < n) // B[i0:i1] -= U[i0:i1, i1:n] * X[i1:n]
                detail::gemm_kernel(i1 - i0, m, n - i1, T(-1), &lu_(i0, i1), n, &B(i1, 0), m, &B(i0, 0), m);
            for (std::size_t i = i1; i-- > i0;) {
                for (std::size_t j = i + 1; j < i1; ++j) detail::axpy(m, T(-lu_(i, j)), &B(j, 0), &B(i, 0));
                const T inv = T(1) / lu_(i, i);
                for (T& x : B.row(i)) x = mul(x, inv);
            }
            i1 = i0;
        }
        return B;
    }

    Matrix<T> inverse() const { return solve(Matrix<T>::identity(size())); }

    /// The packed factors: L below the diagonal (unit diagonal not stored), U on and above.
    const Matrix<T>& packed() const noexcept { return lu_; }
    /// Row k was swapped with row pivots()[k] at step k (LAPACK ipiv convention, 0-based).
    const std::vector<std::size_t>& pivots() const noexcept { return piv_; }

private:
    // Unblocked factorisation of columns k0..k0+nb-1, over all rows below k0.
    // Row swaps are applied to whole rows, so the parts left and right of the panel follow.
    void factor_panel(std::size_t k0, std::size_t nb) {
        const std::size_t n = lu_.rows();
        for (std::size_t k = k0; k < k0 + nb; ++k) {
            std::size_t p = k;
            R best = abs1(lu_(k, k));
            for (std::size_t i = k + 1; i < n; ++i) {
                const R v = abs1(lu_(i, k));
                if (v > best) best = v, p = i;
            }
            piv_[k] = p;
            if (p != k) {
                lu_.swap_rows(k, p);
                ++swaps_;
            }
            const R mag = std::abs(lu_(k, k));
            min_pivot_ = std::min(min_pivot_, mag);
            if (mag <= tol_) singular_ = true;
            if (best == R(0)) continue; // column already zero below the diagonal: L entries are 0
            const T inv = T(1) / lu_(k, k);
            for (std::size_t i = k + 1; i < n; ++i) {
                const T l = mul(lu_(i, k), inv);
                lu_(i, k) = l;
                detail::axpy(k0 + nb - k - 1, T(-l), &lu_(k, k + 1), &lu_(i, k + 1));
            }
        }
    }

    void check_solvable(std::size_t rhs_rows) const {
        if (rhs_rows != size()) throw dimension_error("LU::solve: right-hand side has the wrong length");
        if (singular_) throw singular_error("LU::solve: matrix is singular to working precision");
    }

    Matrix<T> lu_;
    std::vector<std::size_t> piv_;
    std::size_t swaps_ = 0;
    bool singular_ = false;
    R min_pivot_ = 0, tol_ = 0;
};

// One-shot helpers. For repeated solves with the same matrix keep an LU object instead.

template <Scalar T> T det(const Matrix<T>& A) { return LU<T>(A).determinant(); }

template <Scalar T> Matrix<T> inverse(const Matrix<T>& A) { return LU<T>(A).inverse(); }

template <Scalar T> std::vector<T> solve(const Matrix<T>& A, std::span<const T> b) { return LU<T>(A).solve(b); }

template <Scalar T> Matrix<T> solve(const Matrix<T>& A, const Matrix<T>& B) { return LU<T>(A).solve(B); }

/// A / B in the MATLAB sense: X with X B = A, i.e. A * inverse(B), computed as (B^T \ A^T)^T.
template <Scalar T> Matrix<T> right_divide(const Matrix<T>& A, const Matrix<T>& B) {
    if (A.cols() != B.rows()) throw dimension_error("right_divide: column counts differ");
    return transpose(LU<T>(transpose(B)).solve(transpose(A)));
}

} // namespace mc
