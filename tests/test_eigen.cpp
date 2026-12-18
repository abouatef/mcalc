#include "check.hpp"
#include "util.hpp"

#include <mcalc/eigen.hpp>
#include <mcalc/lu.hpp>
#include <mcalc/poly.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>

using namespace mc;
using namespace testutil;

namespace {

// Sort complex numbers by real part, then imaginary part (to compare sets of eigenvalues).
std::vector<cplx> sorted(std::vector<cplx> v) {
    std::sort(v.begin(), v.end(), [](cplx a, cplx b) {
        if (std::abs(a.real() - b.real()) > 1e-9 * (1 + std::abs(a.real()))) return a.real() < b.real();
        return a.imag() < b.imag();
    });
    return v;
}
double max_diff(const std::vector<cplx>& a, const std::vector<cplx>& b) {
    if (a.size() != b.size()) return 1e300;
    double d = 0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
    return d;
}

// ||A V - V diag(lambda)|| relative to ||A||: small for correct eigenpairs.
template <class T> double eig_residual(const Matrix<T>& A, const Eigen<T>& e) {
    const std::size_t n = A.rows();
    const auto& V = e.vectors();
    double res = 0, anorm = 0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) anorm = std::max(anorm, std::abs(cplx(A(i, j))));
    for (std::size_t k = 0; k < n; ++k)
        for (std::size_t i = 0; i < n; ++i) {
            cplx s = 0;
            for (std::size_t j = 0; j < n; ++j) s += cplx(A(i, j)) * V(j, k);
            res = std::max(res, std::abs(s - e.values()[k] * V(i, k)));
        }
    return res / std::max(anorm, 1e-300);
}

template <class T> void check_random(std::size_t n) {
    auto A = random_matrix<T>(n, n);
    Eigen<T> e(A);
    CHECK(eig_residual(A, e) < 1e-12 * double(n + 1));
    // The eigenvalues add up to the trace and multiply to the determinant.
    cplx sum = 0, prod = 1;
    for (auto v : e.values()) sum += v, prod *= v;
    CHECK(std::abs(sum - cplx(trace(A))) < 1e-11 * double(n + 1));
    if (n <= 30) CHECK(std::abs(prod - cplx(det(A))) < 1e-9 * (1 + std::abs(cplx(det(A)))));
    for (std::size_t k = 0; k < n; ++k) { // unit length
        double s = 0;
        for (std::size_t i = 0; i < n; ++i) s += std::norm(e.vectors()(i, k));
        CHECK_CLOSE(s, 1.0, 1e-12);
    }
    CHECK(max_diff(sorted(eigenvalues(A)), sorted(e.values())) < 1e-10);
}

} // namespace

TEST(eigen_random_real) {
    for (std::size_t n : {1, 2, 3, 5, 10, 31, 64, 100}) check_random<double>(n);
}

TEST(eigen_random_complex) {
    for (std::size_t n : {1, 2, 4, 17, 50}) check_random<cplx>(n);
}

TEST(eigen_known_values) {
    // Rotation by 90 degrees: +i and -i.
    CHECK(max_diff(sorted(eigenvalues(Matrix<double>{{0, -1}, {1, 0}})), {cplx(0, -1), cplx(0, 1)}) < 1e-15);
    // Triangular: the diagonal.
    CHECK(max_diff(sorted(eigenvalues(Matrix<double>{{3, 7, 1}, {0, -2, 5}, {0, 0, 4}})), {-2.0, 3.0, 4.0}) < 1e-14);
    // Zero matrix, and the empty matrix.
    CHECK(max_diff(eigenvalues(Matrix<double>(3, 3, 0.0)), {0.0, 0.0, 0.0}) == 0);
    CHECK(eigenvalues(Matrix<double>(0, 0)).empty());
    // Second-difference matrix tridiag(-1, 2, -1): lambda_k = 2 - 2 cos(k pi / (n + 1)).
    const std::size_t n = 12;
    Matrix<double> T(n, n, 0.0);
    std::vector<cplx> expect;
    for (std::size_t i = 0; i < n; ++i) {
        T(i, i) = 2;
        if (i) T(i, i - 1) = T(i - 1, i) = -1;
        expect.emplace_back(2 - 2 * std::cos(double(i + 1) * std::numbers::pi / double(n + 1)));
    }
    Eigen<double> e(T);
    CHECK(max_diff(sorted(e.values()), sorted(expect)) < 1e-13);
    for (auto v : e.values()) CHECK(v.imag() == 0); // symmetric: exactly real
    CHECK(eig_residual(T, e) < 1e-13);
}

TEST(eigen_hermitian_is_real) {
    auto B = random_matrix<cplx>(8, 8);
    auto H = B + adjoint(B);
    Eigen<cplx> e(H);
    for (auto v : e.values()) CHECK(v.imag() == 0);
    CHECK(eig_residual(H, e) < 1e-12);
}

TEST(eigen_defective_and_repeated) {
    // Jordan block: eigenvalue 1 twice, but only one eigenvector.
    Matrix<double> J{{1, 1}, {0, 1}};
    Eigen<double> e(J);
    CHECK(max_diff(e.values(), {1.0, 1.0}) < 1e-15);
    CHECK(eig_residual(J, e) < 1e-12);
    // Identity: every vector is an eigenvector.
    auto I = Matrix<double>::identity(4);
    Eigen<double> ei(I);
    CHECK(eig_residual(I, ei) < 1e-15);
}

TEST(eigen_badly_scaled) {
    // Without balancing, the small eigenvalue drowns in rounding errors of the large entries.
    Matrix<double> A{{1, 1e10, 0}, {1e-10, 1, 1e-10}, {0, 1e10, 3}};
    Eigen<double> e(A);
    CHECK(eig_residual(A, e) < 1e-12);
    // Diagonal similarity of a known matrix keeps its eigenvalues {1, 2, 3}.
    Matrix<double> B{{1, 1e8, 1e16}, {0, 2, 1e8}, {0, 0, 3}};
    CHECK(max_diff(sorted(eigenvalues(B)), {1.0, 2.0, 3.0}) < 1e-12);
    // Matrices with eigenvalues 1, 2, 3, 4 (M = S diag(1..4) S^-1, small integers), then
    // rescaled as D M D^-1 with D = diag(1, 1e6, 1e12, 1e18): entries from 1e-18 to 1e18, same
    // eigenvalues. Without balancing the errors are about eps * 1e18, far larger than 1.
    Matrix<double> S1{{1, 0, 0, 0}, {1, 1, 0, 0}, {0, 1, 1, 0}, {1, 0, 1, 1}};    // M triangular
    Matrix<double> S2 = S1 * Matrix<double>{{1, 1, 0, 1}, {0, 1, 1, 0}, {0, 0, 1, 1}, {0, 0, 0, 1}}; // M full
    Matrix<double> L{{1, 0, 0, 0}, {0, 2, 0, 0}, {0, 0, 3, 0}, {0, 0, 0, 4}};
    for (const auto& S : {S1, S2}) {
        Matrix<double> M = S * L * inverse(S);
        Matrix<double> W(4, 4);
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j) W(i, j) = M(i, j) * std::pow(1e6, double(i) - double(j));
        Eigen<double> ew(W);
        CHECK(max_diff(sorted(ew.values()), {1.0, 2.0, 3.0, 4.0}) < 1e-12);
        CHECK(eig_residual(W, ew) < 1e-12);
    }
    // Rows and columns that isolate eigenvalues, in scrambled positions: the vectors must come
    // back in the original order.
    Matrix<double> P{{5, 0, 1, 0}, {2, 3, 4, 1}, {0, 0, 7, 0}, {1, 0, 2, 6}};
    Eigen<double> ep(P);
    CHECK(max_diff(sorted(ep.values()), {3.0, 5.0, 6.0, 7.0}) < 1e-14);
    CHECK(eig_residual(P, ep) < 1e-14);
}

TEST(eigen_rejects_bad_input) {
    CHECK_THROWS(Eigen<double>(Matrix<double>(2, 3)), dimension_error);
    CHECK_THROWS(Eigen<double>(Matrix<double>{{1, NAN}, {0, 1}}), mc::error);
    Eigen<double> e(Matrix<double>{{1}}, false);
    CHECK_THROWS(e.vectors(), mc::error);
}

// --- Polynomials ---------------------------------------------------------------------------

TEST(poly_eval_and_derivative) {
    const std::vector<double> c{1, -3, 2}; // 2x^2 - 3x + 1
    CHECK_CLOSE(polyval(c, 2.0), 3.0, 0);
    CHECK_CLOSE(polyval(c, 0.5), 0.0, 0);
    auto d = polyder<double>(c); // 4x - 3
    CHECK(d.size() == 2 && d[0] == -3 && d[1] == 4);
    CHECK(poly_to_string(c) == "2x^2 - 3x + 1");
    CHECK(poly_to_string(std::vector<double>{0, 1}) == "x");
    CHECK(poly_to_string(std::vector<double>{-1, 0, 0, -1}) == "-x^3 - 1");
    CHECK(poly_to_string(std::vector<double>{0}) == "0");
}

TEST(poly_roots) {
    // (x - 1)(x - 2)(x - 3) = x^3 - 6x^2 + 11x - 6
    CHECK(max_diff(sorted(roots(std::vector<double>{-6, 11, -6, 1})), {1.0, 2.0, 3.0}) < 1e-12);
    // x^2 + 1: +-i
    CHECK(max_diff(sorted(roots(std::vector<double>{1, 0, 1})), {cplx(0, -1), cplx(0, 1)}) < 1e-15);
    // Zero roots and leading zeros: x^2 (x - 5) written with an extra 0 at the top.
    CHECK(max_diff(sorted(roots(std::vector<double>{0, 0, -5, 1, 0})), {0.0, 0.0, 5.0}) < 1e-14);
    // Constant: no roots. Zero polynomial: error.
    CHECK(roots(std::vector<double>{4}).empty());
    CHECK_THROWS(roots(std::vector<double>{0, 0}), mc::error);
    // Wide range of root sizes (balancing matters here): 1e-3, 1, 1e3
    std::vector<double> c{-1, 1001.001, -1001.001, 1}; // (x - 1e-3)(x - 1)(x - 1e3)
    auto r = sorted(roots(c));
    CHECK(std::abs(r[0] - 1e-3) < 1e-14 && std::abs(r[1] - 1.0) < 1e-12 && std::abs(r[2] - 1e3) < 1e-9);
    // Complex coefficients: (x - i)(x + 2) = x^2 + (2 - i)x - 2i
    std::vector<cplx> cc{cplx(0, -2), cplx(2, -1), 1};
    CHECK(max_diff(sorted(roots<cplx>(std::span<const cplx>(cc))), {cplx(-2, 0), cplx(0, 1)}) < 1e-14);
}

TEST(polyfit_interpolates_and_fits) {
    // Through 4 points exactly with degree 3.
    std::vector<double> x{-2, 0, 1, 3}, y;
    for (double v : x) y.push_back(0.5 * v * v * v - v + 2);
    auto c = polyfit(x, y, 3);
    CHECK(c.size() == 4);
    CHECK_CLOSE(c[0], 2.0, 1e-12);
    CHECK_CLOSE(c[1], -1.0, 1e-12);
    CHECK(std::abs(c[2]) < 1e-12);
    CHECK_CLOSE(c[3], 0.5, 1e-12);
    // Least-squares line through noisy-but-symmetric points: y = 2x + 1 exactly recovered.
    std::vector<double> lx{0, 1, 2, 3, 4}, ly{1.1, 2.9, 5.1, 6.9, 9.0};
    auto line = polyfit(lx, ly, 1);
    CHECK_CLOSE(line[1], 1.98, 1e-12); // slope by the textbook formula
    CHECK_CLOSE(line[0], 1.04, 1e-12);
    // Degree 12 on points far from zero: PolyFit's own evaluation stays accurate even though the
    // powers-of-x form loses digits there.
    std::vector<double> X, Y;
    for (int i = 0; i <= 12; ++i) X.push_back(100 + i), Y.push_back(std::sin(i));
    PolyFit<double> f(X, Y, 12);
    double worst = 0;
    for (std::size_t i = 0; i < X.size(); ++i) worst = std::max(worst, std::abs(f(X[i]) - Y[i]));
    CHECK(worst < 1e-10);
    CHECK(f.rms_error() < 1e-10);
    CHECK(f.degree() == 12);
    // Least squares: the RMS error is the distance to the best line.
    PolyFit<double> lf(lx, ly, 1);
    double ss = 0;
    for (std::size_t i = 0; i < lx.size(); ++i) ss += std::pow(1.04 + 1.98 * lx[i] - ly[i], 2);
    CHECK_CLOSE(lf.rms_error(), std::sqrt(ss / 5), 1e-12);
    // Two points with the same x cannot be interpolated by a line through both.
    CHECK_THROWS(polyfit(std::vector<double>{1, 1}, std::vector<double>{0, 2}, 1), singular_error);
    CHECK_THROWS(polyfit(std::vector<double>{1, 2}, std::vector<double>{0, 2}, 2), dimension_error);
}
