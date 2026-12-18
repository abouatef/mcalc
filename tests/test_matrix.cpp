#include "check.hpp"
#include "util.hpp"

#include <mcalc/matrix.hpp>

using mc::cplx;
using mc::Matrix;
using namespace testutil;

TEST(construct_and_access) {
    Matrix<double> A{{1, 2, 3}, {4, 5, 6}};
    CHECK(A.rows() == 2 && A.cols() == 3);
    CHECK(A(1, 2) == 6);
    CHECK_THROWS(A.at(2, 0), mc::dimension_error);
    CHECK_THROWS((Matrix<double>{{1, 2}, {3}}), mc::dimension_error);
    CHECK(Matrix<double>::identity(3)(2, 2) == 1 && Matrix<double>::identity(3)(0, 2) == 0);
}

// Legacy bug 1: copies shared storage, so changing a copy changed the original.
TEST(legacy_copy_is_deep) {
    Matrix<double> A{{1, 2}, {3, 4}};
    Matrix<double> B = A;
    B(0, 0) = 99;
    CHECK(A(0, 0) == 1);
    Matrix<double> C;
    C = A;
    C.swap_rows(0, 1);
    CHECK(A(0, 0) == 1 && C(0, 0) == 3);
}

// Legacy bug 7 / size cap: no 100x100 limit, and no leaks (checked by the sanitizer build).
TEST(no_size_limit) {
    Matrix<double> A(300, 250, 1.0);
    CHECK(A.size() == 75000);
    CHECK((A * Matrix<double>(250, 2, 1.0))(299, 1) == 250);
}

// Legacy bug 4: a dimension mismatch crashed (nanf(0)); now it throws.
TEST(legacy_dimension_mismatch_throws) {
    Matrix<double> row{{1, 2}}, col{{1}, {2}};
    CHECK_THROWS(row + col, mc::dimension_error);
    CHECK_THROWS(row - col, mc::dimension_error);
    CHECK_THROWS(row * row, mc::dimension_error);
    CHECK((row * col)(0, 0) == 5);
}

TEST(add_subtract_scale) {
    Matrix<cplx> A{{cplx(1, 1), 2}, {3, cplx(0, -1)}};
    Matrix<cplx> B = A + A;
    CHECK(B(0, 0) == cplx(2, 2));
    CHECK((B - A) == A);
    CHECK((A * cplx(0, 1))(0, 0) == cplx(-1, 1));
    CHECK((-A)(1, 1) == cplx(0, 1));
    CHECK(((A * 2.0) / 2.0) == A);
}

template <class T> void check_multiply_sizes() {
    // Sizes around the register tile (4 rows x 4-16 columns), the cache blocks (k 128,
    // columns 128-512) and empty operands.
    const std::size_t sizes[][3] = {{1, 1, 1},       {3, 5, 2},  {4, 4, 4},  {7, 3, 9},     {8, 8, 16},
                                    {67, 131, 45},   {130, 129, 300},        {0, 3, 2},     {2, 0, 3},
                                    {5, 260, 3},     {9, 257, 600}};
    for (const auto& [m, k, n] : sizes) {
        auto A = random_matrix<T>(m, k), B = random_matrix<T>(k, n);
        CHECK(mc::approx_equal(A * B, naive_multiply(A, B), 1e-12, 1e-12));
    }
}
TEST(multiply_matches_naive_real) { check_multiply_sizes<double>(); }
TEST(multiply_matches_naive_complex) { check_multiply_sizes<cplx>(); }
TEST(multiply_matches_naive_float) {
    for (std::size_t n : {1, 5, 16, 33, 200}) {
        auto A = random_matrix<float>(n, n + 3), B = random_matrix<float>(n + 3, n);
        CHECK(mc::approx_equal(A * B, naive_multiply(A, B), 1e-4f, 1e-4f));
    }
}

TEST(gemm_alpha_beta_and_aliasing) {
    auto A = random_matrix<double>(20, 20), B = random_matrix<double>(20, 20);
    Matrix<double> C = random_matrix<double>(20, 20);
    const Matrix<double> C0 = C;
    mc::gemm(A, B, C, 2.0, 0.5);
    CHECK(mc::approx_equal(C, naive_multiply(A, B) * 2.0 + C0 * 0.5, 1e-12, 1e-12));
    Matrix<double> D = A;
    mc::gemm(D, B, D); // output is also an input
    CHECK(mc::approx_equal(D, naive_multiply(A, B), 1e-12, 1e-12));
}

TEST(matvec) {
    auto A = random_matrix<cplx>(13, 7);
    auto x = random_vector<cplx>(7);
    auto y = A * x;
    auto ref = naive_multiply(A, Matrix<cplx>::column(x));
    for (std::size_t i = 0; i < 13; ++i) CHECK_CLOSE(y[i], ref(i, 0), 1e-13);
}

TEST(transpose_and_adjoint) {
    auto A = random_matrix<cplx>(37, 70);
    auto T = mc::transpose(A);
    auto H = mc::adjoint(A);
    CHECK(T.rows() == 70 && T.cols() == 37);
    bool ok = true;
    for (std::size_t i = 0; i < 37; ++i)
        for (std::size_t j = 0; j < 70; ++j) ok = ok && T(j, i) == A(i, j) && H(j, i) == std::conj(A(i, j));
    CHECK(ok);
    CHECK(mc::transpose(T) == A);
}

TEST(power_by_squaring) {
    Matrix<double> A{{3, 6}, {7, 2}};
    CHECK(mc::power(A, 0) == Matrix<double>::identity(2));
    CHECK(mc::power(A, 1) == A);
    CHECK((mc::power(A, 2) == Matrix<double>{{51, 30}, {35, 46}})); // the legacy intro example
    auto B = random_matrix<cplx>(6, 6) * cplx(0.5);
    Matrix<cplx> ref = Matrix<cplx>::identity(6);
    for (int k = 0; k < 13; ++k) ref = ref * B;
    CHECK(mc::approx_equal(mc::power(B, 13), ref, 1e-10, 1e-12));
    CHECK_THROWS(mc::power(Matrix<double>(2, 3), 2), mc::dimension_error);
}

TEST(norms_and_trace) {
    Matrix<double> A{{1, -2}, {-3, 4}};
    CHECK_CLOSE(mc::norm_fro(A), std::sqrt(30.0), 1e-15);
    CHECK(mc::norm_max(A) == 4);
    CHECK(mc::norm_inf(A) == 7);
    CHECK(mc::norm_1(A) == 6);
    CHECK(mc::trace(A) == 5);
}
