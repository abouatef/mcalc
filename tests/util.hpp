// Helpers shared by the tests.
#pragma once

#include <mcalc/matrix.hpp>

#include <random>

namespace testutil {

inline std::mt19937_64& rng() {
    static std::mt19937_64 g(12345); // fixed seed: failures are reproducible
    return g;
}

template <class T> T random_scalar() {
    std::uniform_real_distribution<double> d(-1, 1);
    if constexpr (mc::is_complex_v<T>) return T(d(rng()), d(rng()));
    else return T(d(rng()));
}

template <class T> mc::Matrix<T> random_matrix(std::size_t r, std::size_t c) {
    mc::Matrix<T> A(r, c);
    for (std::size_t k = 0; k < A.size(); ++k) A.data()[k] = random_scalar<T>();
    return A;
}

template <class T> std::vector<T> random_vector(std::size_t n) {
    std::vector<T> v(n);
    for (auto& x : v) x = random_scalar<T>();
    return v;
}

/// Textbook triple loop, used as the reference for the fast kernels.
template <class T> mc::Matrix<T> naive_multiply(const mc::Matrix<T>& A, const mc::Matrix<T>& B) {
    mc::Matrix<T> C(A.rows(), B.cols());
    for (std::size_t i = 0; i < A.rows(); ++i)
        for (std::size_t j = 0; j < B.cols(); ++j) {
            T s{};
            for (std::size_t k = 0; k < A.cols(); ++k) s += A(i, k) * B(k, j);
            C(i, j) = s;
        }
    return C;
}

} // namespace testutil
