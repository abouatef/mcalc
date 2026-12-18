#include "check.hpp"
#include "util.hpp"

#include <mcalc/lu.hpp>
#include <mcalc/qr.hpp>

using mc::cplx;
using mc::Matrix;
using mc::QR;
using namespace testutil;

// Legacy bug 3: elimination did not move past a zero column, so this came out as 2.
TEST(legacy_rank_zero_column) {
    CHECK(mc::rank(Matrix<double>{{0, 1}, {0, 2}}) == 1);
}

TEST(rank_cases) {
    CHECK(mc::rank(Matrix<double>{{.1, .2, .3}, {.4, .5, .6}, {.7, .8, .9}}) == 2);
    CHECK(mc::rank(Matrix<double>(4, 5)) == 0);
    CHECK(mc::rank(Matrix<double>::identity(7)) == 7);
    CHECK(mc::rank(Matrix<double>{{1, 2, 3}}) == 1);
    CHECK(mc::rank(random_matrix<double>(30, 50)) == 30);
    CHECK(mc::rank(random_matrix<cplx>(40, 25)) == 25);
    // A product through a 3-wide middle has rank 3 however large it is.
    CHECK(mc::rank(random_matrix<double>(60, 3) * random_matrix<double>(3, 45)) == 3);
    CHECK(mc::rank(random_matrix<cplx>(20, 4) * random_matrix<cplx>(4, 20)) == 4);
}

TEST(qr_reconstructs_a) {
    auto A = random_matrix<cplx>(9, 6);
    QR<cplx> qr(A);
    // Q^H (A P) should equal R: apply Q^H column by column.
    const auto& perm = qr.permutation();
    auto R = qr.r();
    for (std::size_t j = 0; j < 6; ++j) {
        std::vector<cplx> col(9);
        for (std::size_t i = 0; i < 9; ++i) col[i] = A(i, perm[j]);
        qr.apply_qh(col);
        for (std::size_t i = 0; i < 9; ++i) CHECK_CLOSE(col[i], i < 6 ? R(i, j) : cplx(0), 1e-13);
    }
    // Pivoting puts the largest diagonal first.
    for (std::size_t k = 1; k < 6; ++k) CHECK(std::abs(R(k, k)) <= std::abs(R(k - 1, k - 1)) + 1e-14);
}

TEST(least_squares_polynomial_fit) {
    // Points exactly on y = 2 - 3x + 0.5x^2: the fit must recover the coefficients.
    const std::size_t m = 25;
    Matrix<double> V(m, 3);
    std::vector<double> y(m);
    for (std::size_t i = 0; i < m; ++i) {
        const double x = -2 + 0.2 * double(i);
        V(i, 0) = 1;
        V(i, 1) = x;
        V(i, 2) = x * x;
        y[i] = 2 - 3 * x + 0.5 * x * x;
    }
    auto c = mc::lstsq<double>(V, y);
    CHECK_CLOSE(c[0], 2.0, 1e-12);
    CHECK_CLOSE(c[1], -3.0, 1e-12);
    CHECK_CLOSE(c[2], 0.5, 1e-12);
}

TEST(least_squares_residual_is_orthogonal) {
    // At the least-squares solution the residual is orthogonal to the columns of A.
    auto A = random_matrix<cplx>(40, 7);
    auto b = random_vector<cplx>(40);
    auto x = mc::lstsq<cplx>(A, b);
    auto r = A * x;
    for (std::size_t i = 0; i < 40; ++i) r[i] -= b[i];
    for (std::size_t j = 0; j < 7; ++j) {
        cplx s = 0;
        for (std::size_t i = 0; i < 40; ++i) s += std::conj(A(i, j)) * r[i];
        CHECK_CLOSE(s, cplx(0), 1e-12);
    }
}

TEST(square_least_squares_equals_lu) {
    auto A = random_matrix<double>(30, 30);
    auto b = random_vector<double>(30);
    auto x1 = mc::lstsq<double>(A, b), x2 = mc::solve<double>(A, b);
    for (std::size_t i = 0; i < 30; ++i) CHECK_CLOSE(x1[i], x2[i], 1e-10);
}
