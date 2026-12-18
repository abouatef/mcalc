#include "check.hpp"
#include "util.hpp"

#include <mcalc/fft.hpp>

#include <numbers>

using mc::cplx;
using namespace testutil;

static std::vector<cplx> naive_dft(const std::vector<cplx>& x) {
    const std::size_t n = x.size();
    std::vector<cplx> X(n);
    for (std::size_t k = 0; k < n; ++k) {
        long double re = 0, im = 0;
        for (std::size_t t = 0; t < n; ++t) {
            const long double a = -2 * std::numbers::pi_v<long double> * static_cast<long double>((k * t) % n) /
                                  static_cast<long double>(n);
            re += x[t].real() * std::cos(a) - x[t].imag() * std::sin(a);
            im += x[t].real() * std::sin(a) + x[t].imag() * std::cos(a);
        }
        X[k] = cplx(double(re), double(im));
    }
    return X;
}

static double max_diff(const std::vector<cplx>& a, const std::vector<cplx>& b) {
    double d = 0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
    return d;
}

// Powers of two (radix 4 and 2), mixed sizes (radix 3, 5 and generic small primes up to 31), and
// sizes with a prime factor above 31 (Bluestein), primes included.
static const std::size_t kSizes[] = {1,  2,  3,   4,   5,   6,   7,   8,   12,  16,   17,  31,  32,  37,   62,  64,
                                     100, 127, 128, 143, 210, 243, 360, 899, 1000, 1009, 1024, 2048, 4096, 10007};

TEST(fft_matches_naive_dft) {
    for (std::size_t n : kSizes) {
        auto x = random_vector<cplx>(n);
        auto X = mc::fft(x);
        if (max_diff(X, naive_dft(x)) > 1e-12 * double(n)) {
            check::fail(__FILE__, __LINE__, "size " + std::to_string(n));
        }
    }
}

TEST(fft_inverse_round_trip) {
    for (std::size_t n : kSizes) {
        auto x = random_vector<cplx>(n);
        CHECK(max_diff(mc::ifft(mc::fft(x)), x) < 1e-13);
    }
    mc::FFT<double> plan(4096); // plan reused for many transforms
    for (int k = 0; k < 5; ++k) {
        auto x = random_vector<cplx>(4096);
        auto y = x;
        plan.forward(y);
        plan.inverse(y);
        CHECK(max_diff(x, y) < 1e-13);
    }
}

TEST(fft_known_signals) {
    // Impulse: flat spectrum.
    std::vector<cplx> d(16, 0.0);
    d[0] = 1;
    for (auto v : mc::fft(d)) CHECK_CLOSE(v, cplx(1), 1e-15);
    // A cosine at bin 3 lands in bins 3 and n-3 with height n/2.
    const std::size_t n = 60;
    std::vector<cplx> c(n);
    for (std::size_t t = 0; t < n; ++t) c[t] = std::cos(2 * std::numbers::pi * 3.0 * double(t) / double(n));
    auto C = mc::fft(c);
    for (std::size_t k = 0; k < n; ++k) CHECK_CLOSE(std::abs(C[k]), (k == 3 || k == n - 3) ? 30.0 : 0.0, 1e-12);
}

TEST(fft_parseval) {
    auto x = random_vector<cplx>(777);
    auto X = mc::fft(x);
    double ex = 0, eX = 0;
    for (auto v : x) ex += std::norm(v);
    for (auto v : X) eX += std::norm(v);
    CHECK_CLOSE(ex, eX / 777.0, 1e-10);
}

TEST(fft_wrong_length_throws) {
    mc::FFT<double> plan(8);
    std::vector<cplx> x(7);
    CHECK_THROWS(plan.forward(x), mc::dimension_error);
}

TEST(real_fft_matches_complex) {
    for (std::size_t n : {1, 2, 3, 4, 6, 9, 10, 64, 100, 101, 1024}) {
        auto x = random_vector<double>(n);
        mc::RealFFT<double> rp(n);
        auto X = rp.forward(x);
        CHECK(X.size() == n / 2 + 1);
        auto full = mc::fft(std::vector<cplx>(x.begin(), x.end()));
        full.resize(n / 2 + 1);
        if (max_diff(X, full) > 1e-12 * double(n)) check::fail(__FILE__, __LINE__, "size " + std::to_string(n));
        auto back = rp.inverse(X);
        double d = 0;
        for (std::size_t t = 0; t < n; ++t) d = std::max(d, std::abs(back[t] - x[t]));
        if (d > 1e-13) check::fail(__FILE__, __LINE__, "round trip, size " + std::to_string(n));
    }
}
