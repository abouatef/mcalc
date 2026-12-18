// Rough speed check of the core kernels. Build in Release: cmake -B build && cmake --build build
// Run: ./build/bench/mcalc_bench
#include <mcalc/fft.hpp>
#include <mcalc/lu.hpp>
#include <mcalc/qr.hpp>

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

static void bench_fft(std::size_t n) {
    mc::FFT<double> plan(n);
    std::vector<cplx> x(n, cplx(1, 0.5));
    double t = best_of(5, [&] { plan.forward(x); });
    double flops = 5.0 * double(n) * std::log2(double(n)); // conventional FFT flop count
    sink = std::abs(x[0]);
    std::printf("  FFT      n=%8zu %s  %8.3f ms  %6.2f GFLOP/s (5 n log2 n)\n", n,
                (n & (n - 1)) ? "(Bluestein)" : "(radix-2)  ", t * 1e3, flops / t * 1e-9);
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
}
