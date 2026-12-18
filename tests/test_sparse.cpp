#include "check.hpp"
#include "util.hpp"

#include <mcalc/lu.hpp>
#include <mcalc/sparse.hpp>

using mc::cplx;
using mc::Matrix;
using mc::SparseBuilder;
using mc::SparseLU;
using mc::SparseMatrix;
using namespace testutil;

// --- a small circuit generator --------------------------------------------------------------
//
// g x g grid of nodes joined by resistors (random conductances 0.5..1.5 S), a 1 V source from
// node 0 to ground, and the far corner tied to ground through 1 S. Unknowns: the g*g node
// voltages, then the source's branch current (its diagonal entry is zero, so pivoting matters).
// For AC (complex T) every node also has a capacitor to ground: admittance j*w*C.
template <class T> struct Grid {
    std::size_t g, n;
    std::vector<T> rhs;
    std::vector<double> cond; // one per resistor, in stamping order

    explicit Grid(std::size_t size) : g(size), n(size * size + 1), rhs(n, T(0)) {
        std::uniform_real_distribution<double> d(0.5, 1.5);
        for (std::size_t r = 0; r < 2 * g * (g - 1); ++r) cond.push_back(d(rng()));
        rhs[n - 1] = T(1); // the 1 V source
    }

    void stamp(SparseBuilder<T>& b, double cap_admittance = 0, double extra_gmin = 0) const {
        auto conductance = [&](std::size_t a, std::size_t c, T y) {
            b.add(a, a, y);
            b.add(c, c, y);
            b.add(a, c, -y);
            b.add(c, a, -y);
        };
        std::size_t r = 0;
        for (std::size_t i = 0; i < g; ++i)
            for (std::size_t j = 0; j < g; ++j) {
                const std::size_t node = i * g + j;
                if (j + 1 < g) conductance(node, node + 1, T(cond[r++]));
                if (i + 1 < g) conductance(node, node + g, T(cond[r++]));
                if constexpr (mc::is_complex_v<T>) {
                    if (cap_admittance != 0) b.add(node, node, T(0, cap_admittance));
                }
                if (extra_gmin != 0) b.add(node, node, T(extra_gmin));
            }
        b.add(g * g - 1, g * g - 1, T(1)); // far corner to ground
        b.add(0, n - 1, T(1));             // voltage source: V(node 0) = 1
        b.add(n - 1, 0, T(1));
    }

    SparseMatrix<T> matrix(double cap_admittance = 0, double extra_gmin = 0) const {
        SparseBuilder<T> b(n, n);
        stamp(b, cap_admittance, extra_gmin);
        return b.build();
    }
};

template <class T> double max_diff(const std::vector<T>& a, const std::vector<T>& b) {
    double d = 0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, double(std::abs(a[i] - b[i])));
    return d;
}

// Random sparse matrix with about `per_col` off-diagonal entries per column. It starts
// column-diagonally dominant (so it is safely non-singular), then every 7th pair of rows is
// swapped so those diagonal positions hold small or no values and rows must be exchanged.
template <class T> SparseMatrix<T> random_sparse(std::size_t n, std::size_t per_col) {
    std::vector<std::size_t> row_of(n);
    for (std::size_t i = 0; i < n; ++i) row_of[i] = i;
    for (std::size_t i = 3; i + 1 < n; i += 7) std::swap(row_of[i], row_of[i + 1]);
    SparseBuilder<T> b(n, n);
    std::uniform_int_distribution<std::size_t> pick(0, n - 1);
    for (std::size_t j = 0; j < n; ++j) {
        b.add(row_of[j], j, T(4) + random_scalar<T>());
        for (std::size_t k = 0; k < per_col; ++k) b.add(row_of[pick(rng())], j, random_scalar<T>() * 0.3);
    }
    return b.build();
}

// --- tests ----------------------------------------------------------------------------------

TEST(sparse_builder_sums_stamps) {
    SparseBuilder<double> b(3, 3);
    b.add(0, 0, 1);
    b.add(2, 1, 5);
    b.add(0, 0, 2); // same position: adds up
    b.add(1, 2, -1);
    auto A = b.build();
    CHECK(A.nnz() == 3);
    CHECK((A.to_dense() == Matrix<double>{{3, 0, 0}, {0, 0, -1}, {0, 5, 0}}));
    // Same stamps, new values: update() writes them in place.
    b.clear();
    b.add(0, 0, 10);
    b.add(2, 1, 20);
    b.add(0, 0, 30);
    b.add(1, 2, 40);
    CHECK(b.update(A));
    CHECK((A.to_dense() == Matrix<double>{{40, 0, 0}, {0, 0, 40}, {0, 20, 0}}));
    // Different positions: update() refuses and leaves A alone.
    b.clear();
    b.add(1, 1, 1);
    CHECK(!b.update(A));
    CHECK(A.to_dense()(0, 0) == 40);
    CHECK_THROWS(b.add(3, 0, 1.0), mc::dimension_error);
}

TEST(sparse_matrix_basics) {
    auto D = random_matrix<double>(6, 4);
    D(2, 1) = 0;
    D(5, 3) = 0;
    auto S = SparseMatrix<double>::from_dense(D);
    CHECK(S.nnz() == 22);
    CHECK(S.to_dense() == D);
    auto x = random_vector<double>(4);
    auto y = S * std::span<const double>(x);
    auto ref = D * x;
    CHECK(max_diff(y, ref) < 1e-14);
    // Inconsistent arrays are rejected.
    CHECK_THROWS((SparseMatrix<double>(2, 2, {0, 1, 2}, {0, 5}, {1.0, 1.0})), mc::dimension_error);
    CHECK_THROWS((SparseMatrix<double>(2, 2, {0, 2, 2}, {1, 0}, {1.0, 1.0})), mc::dimension_error);
}

template <class T> void check_against_dense(std::size_t n, std::size_t per_col) {
    auto A = random_sparse<T>(n, per_col);
    auto b = random_vector<T>(n);
    SparseLU<T> lu;
    lu.factor(A);
    auto x = lu.solve(b);
    auto ref = mc::solve<T>(A.to_dense(), b);
    if (max_diff(x, ref) > 1e-10) check::fail(__FILE__, __LINE__, "solution differs, n = " + std::to_string(n));
    if (n <= 40) {
        const T d1 = lu.determinant(), d2 = mc::det(A.to_dense());
        CHECK_CLOSE(d1, d2, 1e-9 * std::abs(d2));
    }
}
TEST(sparse_matches_dense_real) {
    for (std::size_t n : {1, 2, 5, 17, 40, 100, 300}) check_against_dense<double>(n, 3);
}
TEST(sparse_matches_dense_complex) {
    for (std::size_t n : {1, 3, 30, 150}) check_against_dense<cplx>(n, 2);
}

TEST(sparse_resistor_grid) {
    Grid<double> c(15);
    auto A = c.matrix();
    SparseLU<double> lu;
    lu.factor(A);
    auto x = lu.solve(c.rhs);
    CHECK(max_diff(x, mc::solve<double>(A.to_dense(), c.rhs)) < 1e-12);
    CHECK_CLOSE(x[0], 1.0, 1e-12); // the source sets node 0 to 1 V
    // A resistor network driven by one 1 V source: every node voltage is between 0 and 1 V.
    bool in_range = true;
    for (std::size_t i = 0; i < c.g * c.g; ++i) in_range = in_range && x[i] >= -1e-12 && x[i] <= 1 + 1e-12;
    CHECK(in_range);
    // The source delivers current (it flows out of the source's + terminal: negative here).
    CHECK(x[c.n - 1] < 0);
}

TEST(sparse_ac_grid_complex) {
    Grid<cplx> c(12);
    auto A = c.matrix(/*capacitor admittance at each node*/ 0.3);
    SparseLU<cplx> lu;
    lu.factor(A);
    auto x = lu.solve(c.rhs);
    CHECK(max_diff(x, mc::solve<cplx>(A.to_dense(), c.rhs)) < 1e-12);
    CHECK_CLOSE(x[0], cplx(1), 1e-12);
}

TEST(sparse_ordering_reduces_fill) {
    // "Arrowhead": a full first row and column plus the diagonal. Eliminating unknown 0 first
    // connects everything to everything (n^2 fill); eliminating it last creates none.
    const std::size_t n = 200;
    SparseBuilder<double> b(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        b.add(i, i, 4);
        if (i) b.add(0, i, 1), b.add(i, 0, 1);
    }
    auto A = b.build();
    SparseLU<double> natural(SparseLU<double>::Ordering::natural), smart;
    natural.factor(A);
    smart.factor(A);
    CHECK(natural.nnz_L() + natural.nnz_U() > n * n / 2);
    CHECK(smart.nnz_L() + smart.nnz_U() == A.nnz() + n); // no fill at all (+ n: L and U both store a diagonal)
    auto rhs = random_vector<double>(n);
    CHECK(max_diff(natural.solve(rhs), smart.solve(rhs)) < 1e-12);
    // The grid too: fill with the minimum-degree order is well below the natural order's.
    Grid<double> c(30);
    auto G = c.matrix();
    natural.factor(G);
    smart.factor(G);
    CHECK(smart.nnz_L() + smart.nnz_U() < natural.nnz_L() + natural.nnz_U());
}

// The simulator loop: same circuit, new values each step; refactor() reuses all the setup.
TEST(sparse_refactor_newton_loop) {
    Grid<double> c(20);
    SparseBuilder<double> b(c.n, c.n);
    c.stamp(b);
    auto A = b.build();
    SparseLU<double> lu;
    lu.factor(A);
    for (int step = 0; step < 10; ++step) {
        for (auto& g : c.cond) g *= 1.0 + 0.05 * std::sin(step + g); // "device values changed"
        b.clear();
        c.stamp(b);
        CHECK(b.update(A));
        CHECK(lu.refactor(A));
        auto x = lu.solve(c.rhs);
        SparseLU<double> fresh;
        fresh.factor(A);
        CHECK(max_diff(x, fresh.solve(c.rhs)) < 1e-12);
    }
}

TEST(sparse_refactor_detects_bad_pivot) {
    // Factor with a healthy diagonal, then make it zero: the reused pivot is no longer usable.
    SparseBuilder<double> b(2, 2);
    b.add(0, 0, 1);
    b.add(0, 1, 1);
    b.add(1, 0, 1);
    b.add(1, 1, 2);
    auto A = b.build();
    SparseLU<double> lu;
    lu.factor(A);
    A.values()[0] = 0; // a_00 = 0
    A.values()[3] = 0; // a_11 = 0
    CHECK(!lu.refactor(A));
    CHECK_THROWS(lu.solve(std::vector<double>{1, 1}), mc::error); // half-updated: refuses to solve
    lu.factor(A); // a full factorisation swaps rows and works
    auto x = lu.solve(std::vector<double>{3, 5});
    CHECK_CLOSE(x[0], 5.0, 1e-15);
    CHECK_CLOSE(x[1], 3.0, 1e-15);
    // A different pattern is never refactored.
    Grid<double> c(3);
    CHECK(!lu.refactor(c.matrix()));
}

TEST(sparse_singular) {
    SparseBuilder<double> b(3, 3);
    b.add(0, 0, 1);
    b.add(1, 1, 1);
    b.add(2, 0, 1); // column 2 empty
    SparseLU<double> lu;
    CHECK_THROWS(lu.factor(b.build()), mc::singular_error);
    SparseBuilder<double> b2(2, 2);
    b2.add(0, 0, 1), b2.add(0, 1, 1), b2.add(1, 0, 1), b2.add(1, 1, 1); // two equal rows
    CHECK_THROWS(lu.factor(b2.build()), mc::singular_error);
}

// Real circuits mix very different values: 1 S resistors next to 1e-12 S leakage ("gmin").
// That must factor and solve normally, not be rejected as singular.
TEST(sparse_wide_dynamic_range) {
    Grid<double> c(10);
    for (std::size_t r = 0; r < c.cond.size(); r += 3) c.cond[r] = 1e-12;
    auto A = c.matrix(0, /*gmin*/ 1e-12);
    SparseLU<double> lu;
    lu.factor(A);
    auto x = lu.solve(c.rhs);
    auto r = A * std::span<const double>(x);
    CHECK(max_diff(r, c.rhs) < 1e-10);
    CHECK(lu.pivot_ratio() > 0);
}
