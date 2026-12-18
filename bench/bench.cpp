// Rough speed check of the core kernels. Build in Release: cmake -B build && cmake --build build
// Run: ./build/bench/mcalc_bench
#include <mcalc/eigen.hpp>
#include <mcalc/fft.hpp>
#include <mcalc/lu.hpp>
#include <mcalc/qr.hpp>
#include <mcalc/sparse.hpp>

#include <chrono>
#include <cstdio>
#include <random>

using mc::cplx;
using mc::Matrix;
using Clock = std::chrono::steady_clock;

template <class T> Matrix<T> random_matrix(std::size_t r, std::size_t c) {
    static std::mt19937_64 g(1);
    std::uniform_real_distribution<double> d(-1, 1);
    Matrix<T> A(r, c);
    for (std::size_t k = 0; k < A.size(); ++k) {
        if constexpr (mc::is_complex_v<T>) A.data()[k] = T(d(g), d(g));
        else A.data()[k] = d(g);
    }
    return A;
}

// Best time of several runs, in seconds.
template <class F> double best_of(int reps, F&& f) {
    double best = 1e300;
    for (int r = 0; r < reps; ++r) {
        auto t0 = Clock::now();
        f();
        best = std::min(best, std::chrono::duration<double>(Clock::now() - t0).count());
    }
    return best;
}

static volatile double sink; // keeps results alive so the work is not optimised away

template <class T> void bench_gemm(std::size_t n, const char* name) {
    auto A = random_matrix<T>(n, n), B = random_matrix<T>(n, n);
    Matrix<T> C;
    double t = best_of(3, [&] { mc::gemm(A, B, C); });
    double flops = (mc::is_complex_v<T> ? 8.0 : 2.0) * double(n) * double(n) * double(n);
    sink = std::abs(C(0, 0));
    std::printf("  multiply %-7s n=%4zu  %8.2f ms  %6.2f GFLOP/s\n", name, n, t * 1e3, flops / t * 1e-9);
}

template <class T> void bench_lu(std::size_t n, const char* name) {
    auto A = random_matrix<T>(n, n);
    mc::LU<T> lu;
    double t = best_of(3, [&] { lu.factor(A); });
    double flops = (mc::is_complex_v<T> ? 8.0 : 2.0) / 3.0 * double(n) * double(n) * double(n);
    std::vector<T> b(n, T(1));
    double ts = best_of(5, [&] { lu.solve_inplace(b); });
    sink = std::abs(b[0]);
    std::printf("  LU       %-7s n=%4zu  %8.2f ms  %6.2f GFLOP/s   solve %7.3f ms\n", name, n, t * 1e3,
                flops / t * 1e-9, ts * 1e3);
}

static void bench_eigen(std::size_t n) {
    auto A = random_matrix<double>(n, n);
    double tv = best_of(3, [&] { sink = std::abs(mc::eigenvalues(A)[0]); });
    double tw = best_of(3, [&] { sink = std::abs(mc::Eigen<double>(A).vectors()(0, 0)); });
    std::printf("  eigen    n=%5zu  values only %8.2f ms   values + vectors %8.2f ms\n", n, tv * 1e3, tw * 1e3);
}

static void bench_fft(std::size_t n) {
    mc::FFT<double> plan(n);
    std::vector<cplx> x(n, cplx(1, 0.5));
    double t = best_of(5, [&] { plan.forward(x); });
    double flops = 5.0 * double(n) * std::log2(double(n)); // conventional FFT flop count
    sink = std::abs(x[0]);
    std::printf("  FFT      n=%8zu %s  %8.3f ms  %6.2f GFLOP/s (5 n log2 n)\n", n,
                mc::FFT<double>::smooth(n) ? "(mixed radix)" : "(Bluestein)  ", t * 1e3, flops / t * 1e-9);
}

// Resistor grid circuit (g x g nodes, 1 V source at a corner): the kind of matrix a
// circuit simulator builds. Returns the matrix; rhs gets the right-hand side.
static mc::SparseMatrix<double> grid_circuit(std::size_t g, std::vector<double>& rhs) {
    const std::size_t n = g * g + 1;
    mc::SparseBuilder<double> b(n, n);
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> d(0.5, 1.5);
    auto res = [&](std::size_t a, std::size_t c) {
        const double y = d(rng);
        b.add(a, a, y), b.add(c, c, y), b.add(a, c, -y), b.add(c, a, -y);
    };
    for (std::size_t i = 0; i < g; ++i)
        for (std::size_t j = 0; j < g; ++j) {
            if (j + 1 < g) res(i * g + j, i * g + j + 1);
            if (i + 1 < g) res(i * g + j, (i + 1) * g + j);
        }
    b.add(g * g - 1, g * g - 1, 1.0);
    b.add(0, n - 1, 1.0), b.add(n - 1, 0, 1.0);
    rhs.assign(n, 0.0);
    rhs[n - 1] = 1;
    return b.build();
}

static void bench_sparse(std::size_t g) {
    std::vector<double> rhs;
    auto A = grid_circuit(g, rhs);
    const std::size_t n = A.rows();
    auto t0 = Clock::now();
    auto order = mc::minimum_degree_order(A);
    const double t_order = std::chrono::duration<double>(Clock::now() - t0).count();
    mc::SparseLU<double> lu;
    double t_factor = best_of(3, [&] { lu.factor(A); }); // order is cached after the first call
    double t_refactor = best_of(3, [&] { lu.refactor(A); });
    std::vector<double> x = rhs;
    double t_solve = best_of(5, [&] { x = rhs; lu.solve_inplace(x); });
    sink = x[0] + double(order[0]);
    std::printf("  grid %4zux%-4zu n=%7zu  nnz=%8zu  fill x%.1f  order %8.1f ms  factor %7.2f ms  refactor %7.2f ms  solve %6.2f ms\n",
                g, g, n, A.nnz(), double(lu.nnz_L() + lu.nnz_U()) / double(A.nnz()), t_order * 1e3, t_factor * 1e3,
                t_refactor * 1e3, t_solve * 1e3);
}

static void bench_dense_vs_sparse(std::size_t g) {
    std::vector<double> rhs;
    auto A = grid_circuit(g, rhs);
    auto D = A.to_dense();
    mc::LU<double> dense;
    double td = best_of(1, [&] { dense.factor(D); });
    mc::SparseLU<double> sparse;
    double ts = best_of(1, [&] { sparse.factor(A); }); // includes choosing the order
    std::printf("  grid %zux%zu (n=%zu): dense LU %.1f ms, sparse LU %.2f ms (incl. ordering): %.0fx faster\n", g, g,
                A.rows(), td * 1e3, ts * 1e3, td / ts);
}

int main() {
    std::printf("Dense matrix multiply\n");
    for (std::size_t n : {64, 256, 512, 1024}) bench_gemm<double>(n, "real");
    for (std::size_t n : {256, 512}) bench_gemm<cplx>(n, "complex");
    std::printf("LU factorisation (+ one solve with the factors)\n");
    for (std::size_t n : {50, 200, 500, 1000, 2000}) bench_lu<double>(n, "real");
    for (std::size_t n : {200, 500}) bench_lu<cplx>(n, "complex");
    std::printf("QR (least squares) 1000x50\n");
    {
        auto A = random_matrix<double>(1000, 50);
        double t = best_of(3, [&] { mc::QR<double> qr(A); sink = std::abs(qr.r()(0, 0)); });
        std::printf("  %8.2f ms\n", t * 1e3);
    }
    std::printf("FFT (complex, plan reused)\n");
    for (std::size_t n : {1024, 65536, 1 << 20, 1000, 10007, 100000}) bench_fft(n);
    std::printf("Eigenvalues (real nonsymmetric)\n");
    for (std::size_t n : {50, 100, 200, 400}) bench_eigen(n);
    std::printf("Sparse LU on resistor-grid circuits (fill = entries in L+U / entries in A)\n");
    for (std::size_t g : {30, 100, 200, 316}) bench_sparse(g);
    std::printf("Dense vs sparse on the same circuit\n");
    for (std::size_t g : {30, 50}) bench_dense_vs_sparse(g);
}
