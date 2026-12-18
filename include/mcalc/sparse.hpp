// Sparse matrices: only the non-zero entries are stored.
//
// Circuit equations (modified nodal analysis) give matrices that are almost all zeros: each
// node connects to a few others. Storing and working on only the non-zeros turns an O(n^3)
// solve into something close to O(n) for typical circuits.
//
// Storage is compressed sparse column (CSC): the non-zeros of column j are
//   rowind[colptr[j] .. colptr[j+1]-1]  (row numbers, increasing)
//   values[colptr[j] .. colptr[j+1]-1]  (their values)
//
// Matrices are usually built with SparseBuilder from "stamps": (row, column, value) entries
// that add up when they land on the same position, the way a SPICE device stamps a matrix.
#pragma once

#include "error.hpp"
#include "matrix.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <span>
#include <vector>

namespace mc {

template <Scalar T> class SparseMatrix {
public:
    SparseMatrix() = default;

    /// Takes compressed-column arrays and checks that they are consistent.
    SparseMatrix(std::size_t rows, std::size_t cols, std::vector<std::size_t> colptr,
                 std::vector<std::size_t> rowind, std::vector<T> values)
        : rows_(rows), cols_(cols), colptr_(std::move(colptr)), rowind_(std::move(rowind)),
          values_(std::move(values)) {
        if (colptr_.size() != cols_ + 1 || colptr_[0] != 0 || colptr_.back() != rowind_.size() ||
            values_.size() != rowind_.size())
            throw dimension_error("SparseMatrix: inconsistent compressed-column arrays");
        for (std::size_t j = 0; j < cols_; ++j) {
            if (colptr_[j] > colptr_[j + 1]) throw dimension_error("SparseMatrix: colptr must not decrease");
            for (std::size_t p = colptr_[j]; p < colptr_[j + 1]; ++p)
                if (rowind_[p] >= rows_ || (p > colptr_[j] && rowind_[p] <= rowind_[p - 1]))
                    throw dimension_error("SparseMatrix: row indices out of range or not increasing");
        }
    }

    /// Keeps the entries of a dense matrix with |a_ij| > drop_below.
    static SparseMatrix from_dense(const Matrix<T>& A, real_t<T> drop_below = 0) {
        std::vector<std::size_t> cp(A.cols() + 1, 0), ri;
        std::vector<T> v;
        for (std::size_t j = 0; j < A.cols(); ++j) {
            for (std::size_t i = 0; i < A.rows(); ++i)
                if (std::abs(A(i, j)) > drop_below) {
                    ri.push_back(i);
                    v.push_back(A(i, j));
                }
            cp[j + 1] = ri.size();
        }
        return SparseMatrix(A.rows(), A.cols(), std::move(cp), std::move(ri), std::move(v));
    }

    Matrix<T> to_dense() const {
        Matrix<T> D(rows_, cols_);
        for (std::size_t j = 0; j < cols_; ++j)
            for (std::size_t p = colptr_[j]; p < colptr_[j + 1]; ++p) D(rowind_[p], j) = values_[p];
        return D;
    }

    std::size_t rows() const noexcept { return rows_; }
    std::size_t cols() const noexcept { return cols_; }
    std::size_t nnz() const noexcept { return values_.size(); }
    const std::vector<std::size_t>& colptr() const noexcept { return colptr_; }
    const std::vector<std::size_t>& rowind() const noexcept { return rowind_; }
    std::span<const T> values() const noexcept { return values_; }
    /// Values can be changed in place (the pattern cannot).
    std::span<T> values() noexcept { return values_; }

    /// Same rows, columns and positions of non-zeros.
    bool same_pattern(const SparseMatrix& B) const noexcept {
        return rows_ == B.rows_ && cols_ == B.cols_ && colptr_ == B.colptr_ && rowind_ == B.rowind_;
    }

    /// y = A x
    void matvec(std::span<const T> x, std::span<T> y) const {
        if (x.size() != cols_ || y.size() != rows_) throw dimension_error("SparseMatrix::matvec: size mismatch");
        std::fill(y.begin(), y.end(), T(0));
        for (std::size_t j = 0; j < cols_; ++j)
            for (std::size_t p = colptr_[j]; p < colptr_[j + 1]; ++p) y[rowind_[p]] += mul(values_[p], x[j]);
    }
    std::vector<T> operator*(std::span<const T> x) const {
        std::vector<T> y(rows_);
        matvec(x, y);
        return y;
    }

private:
    std::size_t rows_ = 0, cols_ = 0;
    std::vector<std::size_t> colptr_{0};
    std::vector<std::size_t> rowind_;
    std::vector<T> values_;
};

/// Collects stamps and builds a SparseMatrix; entries at the same position add up.
///
/// Simulator pattern: stamp every device, build() once; then each Newton iteration or time
/// step clear(), stamp the same devices in the same order with new values, and update(A)
/// writes the new values into A without rebuilding the pattern.
template <Scalar T> class SparseBuilder {
public:
    SparseBuilder(std::size_t rows, std::size_t cols) : rows_(rows), cols_(cols) {}

    void add(std::size_t row, std::size_t col, const T& value) {
        if (row >= rows_ || col >= cols_) throw dimension_error("SparseBuilder::add: position out of range");
        r_.push_back(row);
        c_.push_back(col);
        v_.push_back(value);
    }
    /// Forgets the stamped values (keeps the pattern remembered by build()).
    void clear() {
        r_.clear();
        c_.clear();
        v_.clear();
    }
    std::size_t stamps() const noexcept { return v_.size(); }

    SparseMatrix<T> build() {
        // Counting sort by column, then by row within each column.
        const std::size_t k = v_.size();
        std::vector<std::size_t> count(cols_ + 1, 0);
        for (std::size_t c : c_) ++count[c + 1];
        std::partial_sum(count.begin(), count.end(), count.begin());
        std::vector<std::size_t> order(k), next(count.begin(), count.end() - 1);
        for (std::size_t t = 0; t < k; ++t) order[next[c_[t]]++] = t;
        for (std::size_t j = 0; j < cols_; ++j)
            std::stable_sort(order.begin() + static_cast<std::ptrdiff_t>(count[j]),
                             order.begin() + static_cast<std::ptrdiff_t>(count[j + 1]),
                             [&](std::size_t a, std::size_t b) { return r_[a] < r_[b]; });

        std::vector<std::size_t> cp(cols_ + 1, 0), ri;
        std::vector<T> vals;
        slot_.assign(k, 0);
        for (std::size_t j = 0; j < cols_; ++j) {
            for (std::size_t p = count[j]; p < count[j + 1]; ++p) {
                const std::size_t t = order[p];
                if (ri.size() == cp[j] || ri.back() != r_[t]) { // new position in this column
                    ri.push_back(r_[t]);
                    vals.push_back(T(0));
                }
                slot_[t] = ri.size() - 1;
                vals.back() += v_[t];
            }
            cp[j + 1] = ri.size();
        }
        pattern_r_ = r_;
        pattern_c_ = c_;
        return SparseMatrix<T>(rows_, cols_, std::move(cp), std::move(ri), std::move(vals));
    }

    /// Writes the current stamps into A, whose pattern came from the last build(). Returns false
    /// (and leaves A alone) if the stamps are not at the same positions in the same order;
    /// call build() then.
    bool update(SparseMatrix<T>& A) const {
        if (r_ != pattern_r_ || c_ != pattern_c_ || A.rows() != rows_ || A.cols() != cols_) return false;
        auto vals = A.values();
        std::fill(vals.begin(), vals.end(), T(0));
        for (std::size_t t = 0; t < v_.size(); ++t) vals[slot_[t]] += v_[t];
        return true;
    }

private:
    std::size_t rows_, cols_;
    std::vector<std::size_t> r_, c_, slot_, pattern_r_, pattern_c_;
    std::vector<T> v_;
};

/// Elimination order that keeps fill-in low, on the pattern of A + A^T. Result: order[k] is the
/// k-th unknown to eliminate.
///
/// The idea is minimum degree: repeatedly eliminate the unknown connected to the fewest others.
/// Eliminating it connects all its neighbours to each other (that is the fill-in), so starting
/// with the least-connected keeps the factors sparse.
///
/// Done literally, the neighbour lists grow with the fill and the method gets slow on big
/// circuits. This is the approximate minimum degree method (AMD, Amestoy, Davis and Duff), which
/// gives orders of the same quality much faster:
///  - Quotient graph: an eliminated unknown p becomes an "element", one list meaning "all of
///    these are now connected to each other", instead of writing out every new connection.
///  - Approximate degrees: an upper bound on each unknown's connection count that is cheap to
///    update, instead of the exact count.
///  - Supervariables: unknowns that have become indistinguishable (same connections) are merged
///    and eliminated together.
///  - Dense rows (connected to more than about 10 sqrt(n) others, like a supply rail) are set
///    aside and ordered last: they would make every degree update expensive.
template <Scalar T> std::vector<std::size_t> minimum_degree_order(const SparseMatrix<T>& A) {
    if (A.rows() != A.cols()) throw dimension_error("minimum_degree_order: matrix is not square");
    constexpr std::size_t NONE = static_cast<std::size_t>(-1);
    const std::size_t n = A.cols();
    std::vector<std::size_t> order;
    order.reserve(n);

    // Variable-to-variable connections (pattern of A + A^T, no diagonal), sorted, no duplicates.
    std::vector<std::vector<std::size_t>> adj(n);
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t p = A.colptr()[j]; p < A.colptr()[j + 1]; ++p) {
            const std::size_t i = A.rowind()[p];
            if (i != j) {
                adj[i].push_back(j);
                adj[j].push_back(i);
            }
        }
    for (auto& a : adj) {
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
    }

    // Status of each index: a variable (not eliminated yet), an element (eliminated, and its
    // list L[e] still in use) or gone (absorbed element, merged variable, dense row).
    enum : unsigned char { VAR, ELEMENT, GONE };
    std::vector<unsigned char> st(n, VAR);

    const std::size_t dense_limit =
        std::max<std::size_t>(16, static_cast<std::size_t>(10.0 * std::sqrt(static_cast<double>(n))));
    std::vector<std::size_t> dense;
    for (std::size_t v = 0; v < n; ++v)
        if (adj[v].size() > dense_limit) dense.push_back(v), st[v] = GONE;
    if (!dense.empty())
        for (std::size_t v = 0; v < n; ++v) {
            if (st[v] == GONE) std::vector<std::size_t>().swap(adj[v]);
            else std::erase_if(adj[v], [&](std::size_t u) { return st[u] == GONE; });
        }
    const std::size_t nvars = n - dense.size();

    std::vector<std::vector<std::size_t>> E(n), L(n); // elements next to a variable; element lists
    std::vector<std::size_t> nv(n, 1);                 // supervariable size (0 once merged)
    std::vector<std::size_t> deg(n), esize(n, 0), hash(n, 0);
    std::vector<std::size_t> chain_next(n, NONE), chain_last(n); // members of a supervariable
    std::iota(chain_last.begin(), chain_last.end(), std::size_t{0});

    // Variables in buckets by degree (doubly linked lists), so the minimum is found quickly.
    std::vector<std::size_t> head(n + 1, NONE), next(n, NONE), prev(n, NONE);
    std::size_t mindeg = 0;
    auto insert = [&](std::size_t v) {
        const std::size_t d = deg[v];
        next[v] = head[d], prev[v] = NONE;
        if (head[d] != NONE) prev[head[d]] = v;
        head[d] = v;
        mindeg = std::min(mindeg, d);
    };
    auto remove = [&](std::size_t v) {
        if (prev[v] != NONE) next[prev[v]] = next[v];
        else head[deg[v]] = next[v];
        if (next[v] != NONE) prev[next[v]] = prev[v];
    };
    for (std::size_t v = 0; v < n; ++v)
        if (st[v] == VAR) deg[v] = adj[v].size(), insert(v);

    std::vector<std::size_t> mark(n, 0), wmark(n, 0), w(n, 0), Lp;
    std::vector<std::pair<std::size_t, std::size_t>> by_hash;
    std::size_t stamp = 0, wstamp = 0, eliminated = 0;

    while (eliminated < nvars) {
        while (head[mindeg] == NONE) ++mindeg;
        const std::size_t p = head[mindeg];
        remove(p);
        for (std::size_t v = p; v != NONE; v = chain_next[v]) order.push_back(v);
        eliminated += nv[p];

        // The new element: everything p was connected to, directly or through elements.
        // Those elements are absorbed into it.
        ++stamp;
        mark[p] = stamp;
        Lp.clear();
        std::size_t lp_weight = 0;
        auto take = [&](std::size_t v) {
            if (st[v] == VAR && mark[v] != stamp) mark[v] = stamp, Lp.push_back(v), lp_weight += nv[v];
        };
        for (std::size_t e : E[p])
            if (st[e] == ELEMENT) {
                for (std::size_t v : L[e]) take(v);
                st[e] = GONE;
                std::vector<std::size_t>().swap(L[e]);
            }
        for (std::size_t v : adj[p]) take(v);
        std::vector<std::size_t>().swap(adj[p]);
        std::vector<std::size_t>().swap(E[p]);
        st[p] = ELEMENT;
        esize[p] = lp_weight;
        for (std::size_t v : Lp) remove(v);

        // w[e] = weight of element e outside Lp, for every element next to Lp.
        ++wstamp;
        for (std::size_t i : Lp)
            for (std::size_t e : E[i])
                if (st[e] == ELEMENT) {
                    if (wmark[e] != wstamp) wmark[e] = wstamp, w[e] = esize[e];
                    w[e] -= nv[i];
                }

        // New approximate degree of each i in Lp, pruning its lists on the way:
        // |A_i| + |Lp \ i| + sum over its other elements e of |L_e \ Lp|.
        for (std::size_t i : Lp) {
            std::size_t d = 0, h = 0, k = 0;
            auto& Ei = E[i];
            for (std::size_t e : Ei) {
                if (st[e] != ELEMENT) continue;
                if (w[e] == 0) { // L_e inside Lp: e adds nothing new, absorb it
                    st[e] = GONE;
                    std::vector<std::size_t>().swap(L[e]);
                    continue;
                }
                Ei[k++] = e, d += w[e], h += e;
            }
            Ei.resize(k);
            Ei.push_back(p), h += p;
            auto& Ai = adj[i];
            k = 0;
            for (std::size_t v : Ai) // connections now covered by element p are dropped
                if (st[v] == VAR && mark[v] != stamp) Ai[k++] = v, d += nv[v], h += v;
            Ai.resize(k);
            d += lp_weight - nv[i];
            d = std::min(d, deg[i] + lp_weight - nv[i]);
            d = std::min(d, nvars - eliminated - nv[i]);
            deg[i] = d;
            hash[i] = h;
        }

        // Supervariables: variables in Lp with the same elements and the same neighbours are
        // indistinguishable from now on; merge them (candidates found by hash first).
        by_hash.clear();
        for (std::size_t i : Lp) by_hash.emplace_back(hash[i], i);
        std::sort(by_hash.begin(), by_hash.end());
        for (std::size_t a = 0; a < by_hash.size();) {
            std::size_t b = a + 1;
            while (b < by_hash.size() && by_hash[b].first == by_hash[a].first) ++b;
            for (std::size_t x = a; x + 1 < b; ++x) {
                const std::size_t i = by_hash[x].second;
                if (st[i] != VAR) continue;
                ++stamp;
                for (std::size_t e : E[i]) mark[e] = stamp;
                for (std::size_t v : adj[i]) mark[v] = stamp;
                for (std::size_t y = x + 1; y < b; ++y) {
                    const std::size_t j = by_hash[y].second;
                    if (st[j] != VAR || E[j].size() != E[i].size() || adj[j].size() != adj[i].size()) continue;
                    bool same = true;
                    for (std::size_t e : E[j]) same = same && mark[e] == stamp;
                    for (std::size_t v : adj[j]) same = same && mark[v] == stamp;
                    if (!same) continue;
                    deg[i] -= std::min(deg[i], nv[j]);
                    nv[i] += nv[j];
                    nv[j] = 0;
                    st[j] = GONE;
                    chain_next[chain_last[i]] = j;
                    chain_last[i] = chain_last[j];
                    std::vector<std::size_t>().swap(E[j]);
                    std::vector<std::size_t>().swap(adj[j]);
                }
            }
            a = b;
        }

        auto& Le = L[p];
        for (std::size_t i : Lp)
            if (st[i] == VAR) Le.push_back(i), insert(i);
        if (Le.empty()) st[p] = GONE;
    }

    order.insert(order.end(), dense.begin(), dense.end());
    return order;
}

/// Sparse LU factorisation with threshold partial pivoting: P A Q = L U.
///
///   SparseLU<double> lu;
///   lu.factor(A);           // first time: choose the order and pivots, compute L and U
///   lu.solve_inplace(b);
///   ... A's values change, same pattern (next Newton iteration / time step) ...
///   if (!lu.refactor(A)) lu.factor(A);  // refactor reuses everything but the arithmetic
///
/// Column order: minimum degree (Ordering::natural keeps the given order). Pivots: within each
/// column the diagonal entry is kept if it is at least pivot_tolerance times the largest
/// candidate (this preserves the fill-reducing order), otherwise the largest is taken.
/// Each column is computed by a sparse triangular solve that only visits the entries that can
/// become non-zero (the Gilbert-Peierls method, as in KLU and CSparse).
template <Scalar T> class SparseLU {
public:
    using R = real_t<T>;
    enum class Ordering { minimum_degree, natural };

    explicit SparseLU(Ordering ordering = Ordering::minimum_degree, R pivot_tolerance = R(1e-3))
        : ordering_(ordering), tol_(pivot_tolerance) {}

    void factor(const SparseMatrix<T>& A) {
        if (A.rows() != A.cols()) throw dimension_error("SparseLU: matrix is not square");
        const std::size_t n = A.cols();
        if (!(pattern_.same_pattern(A) && q_.size() == n)) { // new pattern: choose the column order
            if (ordering_ == Ordering::minimum_degree) q_ = minimum_degree_order(A);
            else {
                q_.resize(n);
                std::iota(q_.begin(), q_.end(), std::size_t{0});
            }
            pattern_ = A;
        }
        n_ = n;
        const auto& Ap = A.colptr();
        const auto& Ai = A.rowind();
        const auto Ax = A.values();
        Lp_.assign(n + 1, 0);
        Up_.assign(n + 1, 0);
        Li_.clear(), Lx_.clear(), Ui_.clear(), Ux_.clear();
        Li_.reserve(4 * A.nnz() + n), Lx_.reserve(4 * A.nnz() + n);
        Ui_.reserve(4 * A.nnz() + n), Ux_.reserve(4 * A.nnz() + n);
        pinv_.assign(n, NONE);
        x_.assign(n, T(0));
        xi_.assign(2 * n, 0);
        mark_.assign(n, 0);
        stamp_ = 0;

        for (std::size_t k = 0; k < n; ++k) {
            Lp_[k] = Li_.size();
            Up_[k] = Ui_.size();
            const std::size_t col = q_[k];
            const std::size_t top = sparse_lower_solve(Ap, Ai, Ax, col);

            // Pivot choice among rows not used yet; rows already used give U entries.
            std::size_t ipiv = NONE;
            R best = -1;
            for (std::size_t p = top; p < n; ++p) {
                const std::size_t i = xi_[p];
                if (pinv_[i] == NONE) {
                    const R t = std::abs(x_[i]);
                    if (t > best) best = t, ipiv = i;
                } else {
                    Ui_.push_back(pinv_[i]);
                    Ux_.push_back(x_[i]);
                }
            }
            // Only an exactly zero column is refused: circuit matrices legitimately mix values
            // many orders of magnitude apart, so a relative "small" test would reject good ones.
            if (ipiv == NONE || best == R(0))
                throw singular_error("SparseLU: matrix is singular (column " + std::to_string(col) + ")");
            if (pinv_[col] == NONE && std::abs(x_[col]) >= tol_ * best) ipiv = col; // keep the diagonal

            const T pivot = x_[ipiv];
            Ui_.push_back(k); // diagonal of U stored last in its column
            Ux_.push_back(pivot);
            pinv_[ipiv] = k;
            Li_.push_back(ipiv); // unit diagonal of L stored first in its column
            Lx_.push_back(T(1));
            const T inv = T(1) / pivot;
            for (std::size_t p = top; p < n; ++p) {
                const std::size_t i = xi_[p];
                if (pinv_[i] == NONE) {
                    Li_.push_back(i);
                    Lx_.push_back(mul(x_[i], inv));
                }
                x_[i] = T(0);
            }
        }
        Lp_[n] = Li_.size();
        Up_[n] = Ui_.size();
        for (auto& i : Li_) i = pinv_[i]; // L rows in pivot order from now on
        factored_ = true;
    }

    /// min |u_kk| / max |u_kk|: a cheap indication of how close to singular the matrix is
    /// (the same estimate KLU reports). Around machine epsilon (1e-16) or below, expect
    /// answers with few or no correct digits.
    R pivot_ratio() const {
        if (!factored_ || n_ == 0) return R(0);
        R lo = std::numeric_limits<R>::infinity(), hi = 0;
        for (std::size_t j = 0; j < n_; ++j) {
            const R a = std::abs(Ux_[Up_[j + 1] - 1]);
            lo = std::min(lo, a);
            hi = std::max(hi, a);
        }
        return hi > 0 ? lo / hi : R(0);
    }

    /// Recomputes L and U for new values with the same pattern, reusing the order and pivots
    /// of the last factor(): no searching, only arithmetic. Returns false if a reused pivot
    /// became too small to be safe (or the pattern differs); call factor() then.
    bool refactor(const SparseMatrix<T>& A) {
        if (!factored_ || !pattern_.same_pattern(A)) return false;
        const std::size_t n = n_;
        const auto& Ap = A.colptr();
        const auto& Ai = A.rowind();
        const auto Ax = A.values();
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t col = q_[k];
            for (std::size_t p = Ap[col]; p < Ap[col + 1]; ++p) x_[pinv_[Ai[p]]] = Ax[p];
            // U entries are stored in an order where each one's dependencies come first.
            const std::size_t u_end = Up_[k + 1] - 1;
            for (std::size_t p = Up_[k]; p < u_end; ++p) {
                const std::size_t j = Ui_[p];
                const T ujk = x_[j];
                x_[j] = T(0);
                Ux_[p] = ujk;
                for (std::size_t q = Lp_[j] + 1; q < Lp_[j + 1]; ++q) x_[Li_[q]] -= mul(Lx_[q], ujk);
            }
            const T pivot = x_[k];
            x_[k] = T(0);
            R biggest = std::abs(pivot);
            for (std::size_t q = Lp_[k] + 1; q < Lp_[k + 1]; ++q) biggest = std::max(biggest, std::abs(x_[Li_[q]]));
            if (pivot == T(0) || std::abs(pivot) < tol_ * biggest) {
                for (std::size_t q = Lp_[k] + 1; q < Lp_[k + 1]; ++q) x_[Li_[q]] = T(0);
                factored_ = false; // L and U are half updated now
                return false;
            }
            Ux_[u_end] = pivot;
            const T inv = T(1) / pivot;
            for (std::size_t q = Lp_[k] + 1; q < Lp_[k + 1]; ++q) {
                Lx_[q] = mul(x_[Li_[q]], inv);
                x_[Li_[q]] = T(0);
            }
        }
        return true;
    }

    /// Solves A x = b in place (b becomes x).
    void solve_inplace(std::span<T> b) const {
        if (!factored_) throw error("SparseLU::solve: no valid factorisation (call factor)");
        if (b.size() != n_) throw dimension_error("SparseLU::solve: right-hand side has the wrong length");
        std::vector<T>& y = work_;
        y.resize(n_);
        for (std::size_t i = 0; i < n_; ++i) y[pinv_[i]] = b[i];
        for (std::size_t j = 0; j < n_; ++j) // L (unit diagonal)
            for (std::size_t p = Lp_[j] + 1; p < Lp_[j + 1]; ++p) y[Li_[p]] -= mul(Lx_[p], y[j]);
        for (std::size_t j = n_; j-- > 0;) { // U (diagonal last)
            y[j] /= Ux_[Up_[j + 1] - 1];
            for (std::size_t p = Up_[j]; p + 1 < Up_[j + 1]; ++p) y[Ui_[p]] -= mul(Ux_[p], y[j]);
        }
        for (std::size_t k = 0; k < n_; ++k) b[q_[k]] = y[k];
    }

    std::vector<T> solve(std::span<const T> b) const {
        std::vector<T> x(b.begin(), b.end());
        solve_inplace(x);
        return x;
    }

    T determinant() const {
        if (!factored_) throw error("SparseLU::determinant: no valid factorisation");
        T d(permutation_sign(pinv_) * permutation_sign(q_));
        for (std::size_t j = 0; j < n_; ++j) d = mul(d, Ux_[Up_[j + 1] - 1]);
        return d;
    }

    std::size_t size() const noexcept { return n_; }
    /// Stored entries in L and U: compare with the matrix's nnz() to see the fill-in.
    std::size_t nnz_L() const noexcept { return Li_.size(); }
    std::size_t nnz_U() const noexcept { return Ui_.size(); }
    const std::vector<std::size_t>& column_order() const noexcept { return q_; }

private:
    static constexpr std::size_t NONE = static_cast<std::size_t>(-1);

    // x = L \ A(:, col) restricted to the rows that can be non-zero; returns top such that
    // xi_[top..n) lists those rows in an order where each comes after the ones it depends on.
    std::size_t sparse_lower_solve(const std::vector<std::size_t>& Ap, const std::vector<std::size_t>& Ai,
                                   std::span<const T> Ax, std::size_t col) {
        const std::size_t n = n_;
        std::size_t top = n;
        ++stamp_;
        for (std::size_t p = Ap[col]; p < Ap[col + 1]; ++p)
            if (mark_[Ai[p]] != stamp_) top = depth_first(Ai[p], top);
        for (std::size_t p = Ap[col]; p < Ap[col + 1]; ++p) x_[Ai[p]] = Ax[p];
        for (std::size_t px = top; px < n; ++px) {
            const std::size_t j = xi_[px];
            const std::size_t J = pinv_[j];
            if (J == NONE) continue; // row j not pivotal yet: nothing to eliminate with
            const T xj = x_[j];
            for (std::size_t p = Lp_[J] + 1; p < Lp_[J + 1]; ++p) x_[Li_[p]] -= mul(Lx_[p], xj);
        }
        return top;
    }

    // Non-recursive depth-first search from row j through the columns of L built so far.
    // Finished rows are pushed onto xi_[--top]; xi_[n..2n) is the stack of positions.
    std::size_t depth_first(std::size_t j, std::size_t top) {
        const std::size_t n = n_;
        std::size_t* stack = xi_.data();
        std::size_t* pos = xi_.data() + n;
        std::ptrdiff_t head = 0;
        stack[0] = j;
        while (head >= 0) {
            j = stack[head];
            const std::size_t J = pinv_[j];
            if (mark_[j] != stamp_) {
                mark_[j] = stamp_;
                pos[head] = (J == NONE) ? 0 : Lp_[J] + 1;
            }
            bool done = true;
            const std::size_t end = (J == NONE) ? 0 : Lp_[J + 1];
            for (std::size_t p = pos[head]; p < end; ++p) {
                const std::size_t i = Li_[p];
                if (mark_[i] == stamp_) continue;
                pos[head] = p + 1;
                stack[++head] = i;
                done = false;
                break;
            }
            if (done) {
                --head;
                xi_[--top] = j;
            }
        }
        return top;
    }

    static int permutation_sign(const std::vector<std::size_t>& p) {
        std::vector<char> seen(p.size(), 0);
        int sign = 1;
        for (std::size_t i = 0; i < p.size(); ++i) {
            if (seen[i]) continue;
            std::size_t len = 0;
            for (std::size_t j = i; !seen[j]; j = p[j]) seen[j] = 1, ++len;
            if (len % 2 == 0) sign = -sign;
        }
        return sign;
    }

    Ordering ordering_;
    R tol_;
    bool factored_ = false;
    std::size_t n_ = 0;
    SparseMatrix<T> pattern_; // pattern (and values) of the matrix the order was chosen for
    std::vector<std::size_t> q_, pinv_, Lp_, Li_, Up_, Ui_;
    std::vector<T> Lx_, Ux_, x_;
    std::vector<std::size_t> xi_, mark_;
    std::size_t stamp_ = 0;
    mutable std::vector<T> work_;
};

} // namespace mc
