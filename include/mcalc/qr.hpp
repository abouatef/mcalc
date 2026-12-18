// Householder QR with column pivoting: A P = Q R.
//
// Used for rank (more reliable than counting zero rows after elimination) and for least
// squares: the best fit of an overdetermined system, e.g. a polynomial through more points
// than its degree allows. Works on any m x n matrix.
#pragma once

#include "matrix.hpp"

#include <numeric>
#include <span>
#include <vector>

namespace mc {

template <Scalar T> class QR {
public:
    using R = real_t<T>;

    explicit QR(Matrix<T> A) : qr_(std::move(A)) {
        const std::size_t m = qr_.rows(), n = qr_.cols(), kmax = std::min(m, n);
        perm_.resize(n);
        std::iota(perm_.begin(), perm_.end(), std::size_t{0});
        tau_.assign(kmax, T(0));

        // Squared norms of the not-yet-reduced part of each column. Kept up to date cheaply
        // and recomputed when cancellation makes the cheap update unreliable.
        std::vector<R> norm2(n, 0), ref(n, 0);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < n; ++j) norm2[j] += abs2(qr_(i, j));
        ref = norm2;

        std::vector<T> w(n);
        for (std::size_t k = 0; k < kmax; ++k) {
            // Bring the column with the largest remaining norm to position k.
            const std::size_t p = static_cast<std::size_t>(
                std::max_element(norm2.begin() + static_cast<std::ptrdiff_t>(k), norm2.end()) - norm2.begin());
            if (p != k) {
                qr_.swap_cols(k, p);
                std::swap(perm_[k], perm_[p]);
                std::swap(norm2[k], norm2[p]);
                std::swap(ref[k], ref[p]);
            }

            // Householder reflector H = I - tau v v^H with v_k = 1 that maps column k to beta e_k.
            const T alpha = qr_(k, k);
            R xnorm2 = 0;
            for (std::size_t i = k + 1; i < m; ++i) xnorm2 += abs2(qr_(i, k));
            T tau(0);
            if (xnorm2 != R(0) || (is_complex_v<T> && std::abs(alpha - T(std::real(alpha))) != R(0))) {
                R beta = std::sqrt(abs2(alpha) + xnorm2);
                if (std::real(alpha) >= R(0)) beta = -beta;
                tau = (T(beta) - alpha) / T(beta);
                const T scale = T(1) / (alpha - T(beta));
                for (std::size_t i = k + 1; i < m; ++i) qr_(i, k) = mul(qr_(i, k), scale);
                qr_(k, k) = T(beta);
            }
            tau_[k] = tau;

            // Apply H^H to the remaining columns: A := A - conj(tau) v (v^H A).
            if (tau != T(0) && k + 1 < n) {
                const std::size_t nc = n - k - 1;
                std::copy(&qr_(k, k + 1), &qr_(k, k + 1) + nc, w.begin()); // v_k = 1
                for (std::size_t i = k + 1; i < m; ++i) detail::axpy(nc, conj(qr_(i, k)), &qr_(i, k + 1), w.data());
                const T ct = conj(tau);
                detail::axpy(nc, T(-ct), w.data(), &qr_(k, k + 1));
                for (std::size_t i = k + 1; i < m; ++i)
                    detail::axpy(nc, T(-mul(ct, qr_(i, k))), w.data(), &qr_(i, k + 1));
            }

            for (std::size_t j = k + 1; j < n; ++j) {
                norm2[j] -= abs2(qr_(k, j));
                if (norm2[j] <= R(1e-6) * ref[j]) { // too much cancellation: recompute
                    R s = 0;
                    for (std::size_t i = k + 1; i < m; ++i) s += abs2(qr_(i, j));
                    norm2[j] = ref[j] = s;
                }
            }
        }
        const R r00 = kmax ? std::abs(qr_(0, 0)) : R(0);
        tol_ = R(std::max(m, n)) * epsilon<T>() * r00;
    }

    std::size_t rows() const noexcept { return qr_.rows(); }
    std::size_t cols() const noexcept { return qr_.cols(); }

    /// Numerical rank: the number of |r_kk| above max(m, n) * eps * |r_00| (or above tol if given).
    std::size_t rank(R tol = R(-1)) const {
        if (tol < R(0)) tol = tol_;
        std::size_t r = 0;
        for (std::size_t k = 0; k < tau_.size(); ++k)
            if (std::abs(qr_(k, k)) > tol) ++r;
        return r;
    }

    /// Least-squares solution of A x = b: minimises |A x - b|. Exact when A is square and
    /// non-singular. If A is rank deficient, returns the basic solution (free unknowns set to 0).
    std::vector<T> solve(std::span<const T> b) const {
        const std::size_t m = rows(), n = cols();
        if (b.size() != m) throw dimension_error("QR::solve: right-hand side has the wrong length");
        std::vector<T> y(b.begin(), b.end());
        apply_qh(y);
        const std::size_t r = rank();
        std::vector<T> z(n, T(0));
        for (std::size_t i = r; i-- > 0;) {
            T s = y[i];
            for (std::size_t j = i + 1; j < r; ++j) s -= mul(qr_(i, j), z[j]);
            z[i] = s / qr_(i, i);
        }
        std::vector<T> x(n, T(0));
        for (std::size_t j = 0; j < n; ++j) x[perm_[j]] = z[j];
        return x;
    }

    /// y := Q^H y (y has rows() entries).
    void apply_qh(std::span<T> y) const {
        const std::size_t m = rows();
        for (std::size_t k = 0; k < tau_.size(); ++k) {
            if (tau_[k] == T(0)) continue;
            T s = y[k];
            for (std::size_t i = k + 1; i < m; ++i) s += mul(conj(qr_(i, k)), y[i]);
            s = mul(conj(tau_[k]), s);
            y[k] -= s;
            for (std::size_t i = k + 1; i < m; ++i) y[i] -= mul(qr_(i, k), s);
        }
    }

    /// R (min(m, n) x n, upper triangular), in pivoted column order.
    Matrix<T> r() const {
        const std::size_t k = tau_.size();
        Matrix<T> Rm(k, cols());
        for (std::size_t i = 0; i < k; ++i)
            for (std::size_t j = i; j < cols(); ++j) Rm(i, j) = qr_(i, j);
        return Rm;
    }

    /// Column j of A P is column permutation()[j] of A.
    const std::vector<std::size_t>& permutation() const noexcept { return perm_; }

private:
    Matrix<T> qr_;
    std::vector<T> tau_;
    std::vector<std::size_t> perm_;
    R tol_ = 0;
};

template <Scalar T> std::size_t rank(const Matrix<T>& A) { return QR<T>(A).rank(); }

/// Least-squares solution of A x = b.
template <Scalar T> std::vector<T> lstsq(const Matrix<T>& A, std::span<const T> b) { return QR<T>(A).solve(b); }

} // namespace mc
