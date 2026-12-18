#include "check.hpp"
#include "util.hpp"

#include <mcalc/lu.hpp>

using mc::cplx;
using mc::LU;
using mc::Matrix;
using namespace testutil;

template <class T> double residual(const Matrix<T>& A, const std::vector<T>& x, const std::vector<T>& b) {
    auto r = A * x;
    double worst = 0;
    for (std::size_t i = 0; i < b.size(); ++i) worst = std::max(worst, double(std::abs(r[i] - b[i])));
    return worst;
}

// Legacy bugs 1 and 2: the determinant changed A, which broke Cramer's rule. The intro
// example [5 7;9 4] C [6;9] printed 2.665, -1.047 instead of 0.9069, 0.2093.
TEST(legacy_cramer_example) {
    Matrix<double> A{{5, 7}, {9, 4}};
    const Matrix<double> A0 = A;
    CHECK_CLOSE(mc::det(A), -43.0, 1e-13);
    CHECK(A == A0);
    auto x = mc::solve<double>(A, std::vector<double>{6, 9});
    CHECK_CLOSE(x[0], 39.0 / 43.0, 1e-14);
    CHECK_CLOSE(x[1], 9.0 / 43.0, 1e-14);
}

TEST(determinant_known_values) {
    CHECK_CLOSE(mc::det(Matrix<cplx>{{1, cplx(2, 1)}, {2, cplx(1, 1)}}), cplx(-3, -1), 1e-14); // legacy example 2
    // Row swaps flip the sign: a permutation matrix with one swap.
    CHECK_CLOSE(mc::det(Matrix<double>{{0, 1, 0}, {1, 0, 0}, {0, 0, 1}}), -1.0, 1e-15);
    CHECK_CLOSE(mc::det(Matrix<double>{{0, 0, 2}, {0, 3, 0}, {4, 0, 0}}), -24.0, 1e-13);
    // Triangular: product of the diagonal.
    CHECK_CLOSE(mc::det(Matrix<double>{{2, 9, 9}, {0, 3, 9}, {0, 0, 4}}), 24.0, 1e-13);
    CHECK_CLOSE(mc::det(Matrix<double>{{7}}), 7.0, 0.0);
    CHECK_CLOSE(mc::det(Matrix<double>()), 1.0, 0.0);
    // det(AB) = det(A) det(B)
    auto A = random_matrix<cplx>(9, 9), B = random_matrix<cplx>(9, 9);
    CHECK_CLOSE(mc::det(A * B), mc::det(A) * mc::det(B), 1e-12 * std::abs(mc::det(A) * mc::det(B)) + 1e-14);
}

TEST(singular_matrices_detected) {
    LU<double> lu(Matrix<double>{{1, 2}, {2, 4}});
    CHECK(lu.singular());
    CHECK_THROWS(lu.solve(std::vector<double>{1, 1}), mc::singular_error);
    CHECK_THROWS(mc::inverse(Matrix<double>(3, 3)), mc::singular_error);
    // Legacy bug 10: singular only up to rounding; the old code returned entries near 1e6.
    LU<double> near(Matrix<double>{{.1, .2, .3}, {.4, .5, .6}, {.7, .8, .9}});
    CHECK(near.singular());
    CHECK(std::abs(near.determinant()) < 1e-15);
    CHECK(!LU<double>(Matrix<double>::identity(4)).singular());
}

// Legacy bug 5: inverting anything over 50x50 overflowed the heap.
template <class T> void check_inverse(std::size_t n) {
    auto A = random_matrix<T>(n, n);
    auto Ainv = mc::inverse(A);
    CHECK(mc::approx_equal(A * Ainv, Matrix<T>::identity(n), 0, 1e-10));
}
TEST(inverse_small_and_large) {
    check_inverse<double>(1);
    check_inverse<double>(2);
    check_inverse<double>(60);
    check_inverse<double>(150);
    check_inverse<double>(300); // several 64-row blocks in the blocked solve
    check_inverse<cplx>(97);
}

TEST(inverse_does_not_change_input) {
    Matrix<double> P{{2, 1}, {1, 3}};
    const Matrix<double> P0 = P;
    auto Pi = mc::inverse(P);
    CHECK(P == P0);
    CHECK(mc::approx_equal(Pi, Matrix<double>{{0.6, -0.2}, {-0.2, 0.4}}, 1e-14));
}

// Sizes on both sides of the panel width (48), so the blocked path and its edges are covered.
template <class T> void check_solve(std::size_t n) {
    auto A = random_matrix<T>(n, n);
    auto b = random_vector<T>(n);
    LU<T> lu(A);
    CHECK(!lu.singular());
    auto x = lu.solve(b);
    CHECK(residual(A, x, b) < 1e-10);
    // Several right-hand sides at once give the same answers.
    auto B = random_matrix<T>(n, 3);
    auto X = lu.solve(B);
    CHECK(mc::approx_equal(A * X, B, 0, 1e-10));
}
TEST(solve_real_many_sizes) {
    for (std::size_t n : {1, 2, 3, 5, 47, 48, 49, 96, 100, 201}) check_solve<double>(n);
}
TEST(solve_complex_many_sizes) {
    for (std::size_t n : {1, 4, 48, 50, 130}) check_solve<cplx>(n);
}

TEST(pivoting_needed) {
    // Zero in the top-left corner: fails without pivoting.
    Matrix<double> A{{0, 1}, {1, 1}};
    auto x = mc::solve<double>(A, std::vector<double>{2, 3});
    CHECK_CLOSE(x[0], 1.0, 1e-15);
    CHECK_CLOSE(x[1], 2.0, 1e-15);
    // Tiny pivot: without pivoting, 1e-20 would be used as the divisor and the answer lost.
    Matrix<double> B{{1e-20, 1}, {1, 1}};
    auto y = mc::solve<double>(B, std::vector<double>{1, 2});
    CHECK_CLOSE(y[0], 1.0, 1e-12);
    CHECK_CLOSE(y[1], 1.0, 1e-12);
}

TEST(factor_once_solve_many) {
    auto A = random_matrix<double>(64, 64);
    LU<double> lu(A);
    for (int k = 0; k < 20; ++k) {
        auto b = random_vector<double>(64);
        std::vector<double> x = b;
        lu.solve_inplace(x);
        CHECK(residual(A, x, b) < 1e-10);
    }
    CHECK_THROWS(lu.solve(std::vector<double>(3)), mc::dimension_error);
    CHECK_THROWS(LU<double>(Matrix<double>(2, 3)), mc::dimension_error);
}

TEST(right_divide) {
    auto A = random_matrix<double>(4, 6), B = random_matrix<double>(6, 6);
    auto X = mc::right_divide(A, B);
    CHECK(mc::approx_equal(X * B, A, 0, 1e-10));
}
