// Dense matrix: row-major, contiguous, value semantics (copies are deep copies).
#pragma once

#include "error.hpp"
#include "scalar.hpp"

#include <algorithm>
#include <cassert>
#include <cstring>
#include <cstddef>
#include <initializer_list>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace mc {

template <Scalar T> class Matrix {
public:
    using value_type = T;
    using size_type = std::size_t;

    Matrix() = default;
    Matrix(size_type rows, size_type cols, const T& value = T{})
        : rows_(rows), cols_(cols), data_(rows * cols, value) {}

    /// Takes ownership of row-major data, which must hold rows * cols values.
    Matrix(size_type rows, size_type cols, std::vector<T> data) : rows_(rows), cols_(cols), data_(std::move(data)) {
        if (data_.size() != rows * cols) throw dimension_error("Matrix: data size does not match rows * cols");
    }

    /// Matrix<double> A{{1, 2}, {3, 4}};
    Matrix(std::initializer_list<std::initializer_list<T>> rows) {
        rows_ = rows.size();
        cols_ = rows_ ? rows.begin()->size() : 0;
        data_.reserve(rows_ * cols_);
        for (const auto& r : rows) {
            if (r.size() != cols_) throw dimension_error("Matrix: rows have different lengths");
            data_.insert(data_.end(), r.begin(), r.end());
        }
    }

    static Matrix identity(size_type n) {
        Matrix I(n, n);
        for (size_type i = 0; i < n; ++i) I(i, i) = T(1);
        return I;
    }

    /// n x 1 column from a vector.
    static Matrix column(std::span<const T> v) {
        Matrix c(v.size(), 1);
        std::copy(v.begin(), v.end(), c.data());
        return c;
    }

    size_type rows() const noexcept { return rows_; }
    size_type cols() const noexcept { return cols_; }
    size_type size() const noexcept { return data_.size(); }
    bool empty() const noexcept { return data_.empty(); }
    bool is_square() const noexcept { return rows_ == cols_; }

    /// Unchecked element access (asserts in debug builds).
    T& operator()(size_type i, size_type j) noexcept {
        assert(i < rows_ && j < cols_);
        return data_[i * cols_ + j];
    }
    const T& operator()(size_type i, size_type j) const noexcept {
        assert(i < rows_ && j < cols_);
        return data_[i * cols_ + j];
    }
    /// Bounds-checked element access.
    T& at(size_type i, size_type j) {
        if (i >= rows_ || j >= cols_) throw dimension_error("Matrix::at: index out of range");
        return data_[i * cols_ + j];
    }
    const T& at(size_type i, size_type j) const {
        if (i >= rows_ || j >= cols_) throw dimension_error("Matrix::at: index out of range");
        return data_[i * cols_ + j];
    }

    T* data() noexcept { return data_.data(); }
    const T* data() const noexcept { return data_.data(); }
    std::span<T> row(size_type i) noexcept { return {data_.data() + i * cols_, cols_}; }
    std::span<const T> row(size_type i) const noexcept { return {data_.data() + i * cols_, cols_}; }

    /// Change the shape; contents become value. Keeps the allocation when it is big enough.
    void assign(size_type rows, size_type cols, const T& value = T{}) {
        rows_ = rows;
        cols_ = cols;
        data_.assign(rows * cols, value);
    }
    void fill(const T& value) { std::fill(data_.begin(), data_.end(), value); }

    void swap_rows(size_type a, size_type b) noexcept {
        if (a != b) std::swap_ranges(row(a).begin(), row(a).end(), row(b).begin());
    }
    void swap_cols(size_type a, size_type b) noexcept {
        if (a == b) return;
        for (size_type i = 0; i < rows_; ++i) std::swap((*this)(i, a), (*this)(i, b));
    }

    Matrix& operator+=(const Matrix& B) {
        require_same_shape(B, "+");
        for (size_type k = 0; k < data_.size(); ++k) data_[k] += B.data_[k];
        return *this;
    }
    Matrix& operator-=(const Matrix& B) {
        require_same_shape(B, "-");
        for (size_type k = 0; k < data_.size(); ++k) data_[k] -= B.data_[k];
        return *this;
    }
    Matrix& operator*=(const T& s) {
        for (auto& x : data_) x = mul(x, s);
        return *this;
    }
    Matrix& operator/=(const T& s) { return *this *= T(1) / s; }

    friend bool operator==(const Matrix& A, const Matrix& B) {
        return A.rows_ == B.rows_ && A.cols_ == B.cols_ && A.data_ == B.data_;
    }

private:
    void require_same_shape(const Matrix& B, const char* op) const {
        if (rows_ != B.rows_ || cols_ != B.cols_)
            throw dimension_error(std::string("operator") + op + ": " + shape() + " and " + B.shape());
    }
    std::string shape() const { return std::to_string(rows_) + "x" + std::to_string(cols_); }

    size_type rows_ = 0, cols_ = 0;
    std::vector<T> data_;
};

template <Scalar T> Matrix<T> operator+(Matrix<T> A, const Matrix<T>& B) { return A += B; }
template <Scalar T> Matrix<T> operator-(Matrix<T> A, const Matrix<T>& B) { return A -= B; }
template <Scalar T> Matrix<T> operator-(Matrix<T> A) { return A *= T(-1); }
// The scalar is not deduced, so a complex matrix can be scaled by a plain double: A * 2.0.
template <Scalar T> Matrix<T> operator*(Matrix<T> A, const std::type_identity_t<T>& s) { return A *= s; }
template <Scalar T> Matrix<T> operator*(const std::type_identity_t<T>& s, Matrix<T> A) { return A *= s; }
template <Scalar T> Matrix<T> operator/(Matrix<T> A, const std::type_identity_t<T>& s) { return A /= s; }

// ---------------------------------------------------------------------------------------------
// Matrix multiply

namespace detail {

#if defined(__GNUC__) || defined(__clang__)
#define MCALC_HAVE_VECTOR_EXT 1
// Width of the vectors the multiply kernel uses: as wide as the target CPU supports.
// (Wider-than-native vectors get split by the compiler and run far slower.)
#if defined(__AVX__)
inline constexpr std::size_t simd_bytes = 32;
#else
inline constexpr std::size_t simd_bytes = 16; // SSE2 on x86-64, NEON on ARM64
#endif

/// C += alpha * A * B for float/double using GCC/Clang vector extensions.
/// Blocked for cache: a KB x JB panel of B is copied into tiles of NR contiguous columns
/// (kept in L2), and a 4 x NR tile of C lives in registers for the whole k loop, so each
/// step costs one load of B and four broadcasts of A for 4 * NR multiply-adds.
template <class T>
void gemm_simd(std::size_t m, std::size_t n, std::size_t k, T alpha, const T* A, std::size_t lda, const T* B,
               std::size_t ldb, T* C, std::size_t ldc) {
    typedef T V __attribute__((vector_size(simd_bytes)));
    constexpr std::size_t VW = simd_bytes / sizeof(T); // elements per vector
    constexpr std::size_t MR = 4, NR = 2 * VW;          // register tile of C: MR x NR
    constexpr std::size_t KB = 128, JB = (256 * 1024) / (KB * sizeof(T));
    auto load = [](const T* p) { V v; std::memcpy(&v, p, sizeof v); return v; };
    auto store = [](T* p, V v) { std::memcpy(p, &v, sizeof v); };

    static thread_local std::vector<T> packed; // reused across calls: no allocation in LU's loop
    if (packed.size() < KB * JB) packed.resize(KB * JB);

    for (std::size_t j0 = 0; j0 < n; j0 += JB) {
        const std::size_t nj = std::min(JB, n - j0), tiles = nj / NR, nj_tiled = tiles * NR;
        for (std::size_t k0 = 0; k0 < k; k0 += KB) {
            const std::size_t nk = std::min(KB, k - k0);
            for (std::size_t t = 0; t < tiles; ++t)
                for (std::size_t p = 0; p < nk; ++p)
                    std::memcpy(&packed[(t * nk + p) * NR], B + (k0 + p) * ldb + j0 + t * NR, NR * sizeof(T));

            std::size_t i = 0;
            for (; i + MR <= m; i += MR) {
                const T* a0 = A + i * lda + k0;
                const T* a1 = a0 + lda;
                const T* a2 = a1 + lda;
                const T* a3 = a2 + lda;
                for (std::size_t t = 0; t < tiles; ++t) {
                    V c00{}, c01{}, c10{}, c11{}, c20{}, c21{}, c30{}, c31{};
                    const T* b = &packed[t * nk * NR];
                    for (std::size_t p = 0; p < nk; ++p, b += NR) {
                        const V b0 = load(b), b1 = load(b + VW);
                        V x = V{} + a0[p];
                        c00 += x * b0; c01 += x * b1;
                        x = V{} + a1[p];
                        c10 += x * b0; c11 += x * b1;
                        x = V{} + a2[p];
                        c20 += x * b0; c21 += x * b1;
                        x = V{} + a3[p];
                        c30 += x * b0; c31 += x * b1;
                    }
                    T* o = C + i * ldc + j0 + t * NR;
                    const V va = V{} + alpha;
                    store(o, load(o) + va * c00); store(o + VW, load(o + VW) + va * c01); o += ldc;
                    store(o, load(o) + va * c10); store(o + VW, load(o + VW) + va * c11); o += ldc;
                    store(o, load(o) + va * c20); store(o + VW, load(o + VW) + va * c21); o += ldc;
                    store(o, load(o) + va * c30); store(o + VW, load(o + VW) + va * c31);
                }
                if (nj_tiled < nj) // columns that do not fill a tile
                    for (std::size_t r = 0; r < MR; ++r)
                        for (std::size_t p = k0; p < k0 + nk; ++p)
                            axpy(nj - nj_tiled, alpha * A[(i + r) * lda + p], B + p * ldb + j0 + nj_tiled,
                                 C + (i + r) * ldc + j0 + nj_tiled);
            }
            for (; i < m; ++i) // rows that do not fill a tile
                for (std::size_t p = k0; p < k0 + nk; ++p)
                    axpy(nj, alpha * A[i * lda + p], B + p * ldb + j0, C + i * ldc + j0);
        }
    }
}
#endif

/// C += alpha * A * B on raw row-major storage with row strides lda, ldb, ldc.
/// A is m x k, B is k x n, C is m x n. C must not overlap A or B.
template <Scalar T>
void gemm_kernel(std::size_t m, std::size_t n, std::size_t k, T alpha, const T* A, std::size_t lda,
                 const T* B, std::size_t ldb, T* C, std::size_t ldc) {
#ifdef MCALC_HAVE_VECTOR_EXT
    if constexpr (std::is_same_v<T, double> || std::is_same_v<T, float>) {
        gemm_simd(m, n, k, alpha, A, lda, B, ldb, C, ldc);
        return;
    }
#endif
    // Portable version (complex types, MSVC): a strip of B stays in L2, four rows of C in L1,
    // and four rows of A are processed together so every load of B is used four times.
    constexpr std::size_t KB = 128;
    constexpr std::size_t JB = std::max<std::size_t>(64, (256 * 1024) / (KB * sizeof(T)));
    for (std::size_t j0 = 0; j0 < n; j0 += JB) {
        const std::size_t nj = std::min(JB, n - j0);
        for (std::size_t k0 = 0; k0 < k; k0 += KB) {
            const std::size_t nk = std::min(KB, k - k0);
            std::size_t i = 0;
            for (; i + 4 <= m; i += 4) {
                T* c0 = C + (i + 0) * ldc + j0;
                T* c1 = C + (i + 1) * ldc + j0;
                T* c2 = C + (i + 2) * ldc + j0;
                T* c3 = C + (i + 3) * ldc + j0;
                for (std::size_t p = k0; p < k0 + nk; ++p) {
                    const T a0 = mul(alpha, A[(i + 0) * lda + p]);
                    const T a1 = mul(alpha, A[(i + 1) * lda + p]);
                    const T a2 = mul(alpha, A[(i + 2) * lda + p]);
                    const T a3 = mul(alpha, A[(i + 3) * lda + p]);
                    const T* b = B + p * ldb + j0;
                    if constexpr (is_complex_v<T>) {
                        using R = real_t<T>;
                        const R* br = reinterpret_cast<const R*>(b);
                        R* r0 = reinterpret_cast<R*>(c0);
                        R* r1 = reinterpret_cast<R*>(c1);
                        R* r2 = reinterpret_cast<R*>(c2);
                        R* r3 = reinterpret_cast<R*>(c3);
                        for (std::size_t j = 0; j < nj; ++j) {
                            const R x = br[2 * j], y = br[2 * j + 1];
                            r0[2 * j] += a0.real() * x - a0.imag() * y; r0[2 * j + 1] += a0.real() * y + a0.imag() * x;
                            r1[2 * j] += a1.real() * x - a1.imag() * y; r1[2 * j + 1] += a1.real() * y + a1.imag() * x;
                            r2[2 * j] += a2.real() * x - a2.imag() * y; r2[2 * j + 1] += a2.real() * y + a2.imag() * x;
                            r3[2 * j] += a3.real() * x - a3.imag() * y; r3[2 * j + 1] += a3.real() * y + a3.imag() * x;
                        }
                    } else {
                        for (std::size_t j = 0; j < nj; ++j) {
                            const T x = b[j];
                            c0[j] += a0 * x;
                            c1[j] += a1 * x;
                            c2[j] += a2 * x;
                            c3[j] += a3 * x;
                        }
                    }
                }
            }
            for (; i < m; ++i) // leftover rows
                for (std::size_t p = k0; p < k0 + nk; ++p)
                    axpy(nj, mul(alpha, A[i * lda + p]), B + p * ldb + j0, C + i * ldc + j0);
        }
    }
}

} // namespace detail

/// C = alpha * A * B + beta * C. C is resized when beta == 0; otherwise it must already be m x n.
/// Reuse C across calls to avoid allocations in inner loops.
template <Scalar T>
void gemm(const Matrix<T>& A, const Matrix<T>& B, Matrix<T>& C, T alpha = T(1), T beta = T(0)) {
    if (A.cols() != B.rows())
        throw dimension_error("multiply: " + std::to_string(A.rows()) + "x" + std::to_string(A.cols()) + " times " +
                              std::to_string(B.rows()) + "x" + std::to_string(B.cols()));
    if (&C == &A || &C == &B) { // output aliases an input: compute into a temporary
        Matrix<T> tmp = (beta == T(0)) ? Matrix<T>() : C;
        gemm(A, B, tmp, alpha, beta);
        C = std::move(tmp);
        return;
    }
    if (beta == T(0)) {
        C.assign(A.rows(), B.cols());
    } else {
        if (C.rows() != A.rows() || C.cols() != B.cols()) throw dimension_error("gemm: C has the wrong shape");
        if (beta != T(1)) C *= beta;
    }
    detail::gemm_kernel(A.rows(), B.cols(), A.cols(), alpha, A.data(), A.cols(), B.data(), B.cols(), C.data(),
                        C.cols());
}

template <Scalar T> Matrix<T> operator*(const Matrix<T>& A, const Matrix<T>& B) {
    Matrix<T> C;
    gemm(A, B, C);
    return C;
}

/// y = A * x
template <Scalar T> void matvec(const Matrix<T>& A, std::span<const T> x, std::span<T> y) {
    if (x.size() != A.cols() || y.size() != A.rows()) throw dimension_error("matvec: size mismatch");
    for (std::size_t i = 0; i < A.rows(); ++i) {
        const T* a = A.data() + i * A.cols();
        T s{};
        for (std::size_t j = 0; j < A.cols(); ++j) s += mul(a[j], x[j]);
        y[i] = s;
    }
}

template <Scalar T> std::vector<T> operator*(const Matrix<T>& A, const std::vector<T>& x) {
    std::vector<T> y(A.rows());
    matvec<T>(A, x, y);
    return y;
}

// ---------------------------------------------------------------------------------------------
// Other operations

/// Transpose, done in 32x32 tiles so both reads and writes stay in cache.
template <Scalar T> Matrix<T> transpose(const Matrix<T>& A) {
    constexpr std::size_t TB = 32;
    Matrix<T> R(A.cols(), A.rows());
    for (std::size_t i0 = 0; i0 < A.rows(); i0 += TB)
        for (std::size_t j0 = 0; j0 < A.cols(); j0 += TB)
            for (std::size_t i = i0; i < std::min(i0 + TB, A.rows()); ++i)
                for (std::size_t j = j0; j < std::min(j0 + TB, A.cols()); ++j) R(j, i) = A(i, j);
    return R;
}

/// Conjugate transpose (equal to transpose for real matrices).
template <Scalar T> Matrix<T> adjoint(const Matrix<T>& A) {
    Matrix<T> R = transpose(A);
    if constexpr (is_complex_v<T>)
        for (std::size_t k = 0; k < R.size(); ++k) R.data()[k] = std::conj(R.data()[k]);
    return R;
}

template <Scalar T> T trace(const Matrix<T>& A) {
    T s{};
    for (std::size_t i = 0; i < std::min(A.rows(), A.cols()); ++i) s += A(i, i);
    return s;
}

/// A^p for a square matrix by repeated squaring: about 2*log2(p) products instead of p.
template <Scalar T> Matrix<T> power(const Matrix<T>& A, unsigned long long p) {
    if (!A.is_square()) throw dimension_error("power: matrix is not square");
    Matrix<T> result = Matrix<T>::identity(A.rows()), base = A, tmp;
    while (p) {
        if (p & 1) {
            gemm(result, base, tmp);
            std::swap(result, tmp);
        }
        p >>= 1;
        if (p) {
            gemm(base, base, tmp);
            std::swap(base, tmp);
        }
    }
    return result;
}

template <Scalar T> real_t<T> norm_fro(const Matrix<T>& A) {
    real_t<T> s = 0;
    for (std::size_t k = 0; k < A.size(); ++k) s += abs2(A.data()[k]);
    return std::sqrt(s);
}

/// Largest |a_ij|.
template <Scalar T> real_t<T> norm_max(const Matrix<T>& A) {
    real_t<T> s = 0;
    for (std::size_t k = 0; k < A.size(); ++k) s = std::max(s, std::abs(A.data()[k]));
    return s;
}

/// Max absolute row sum.
template <Scalar T> real_t<T> norm_inf(const Matrix<T>& A) {
    real_t<T> best = 0;
    for (std::size_t i = 0; i < A.rows(); ++i) {
        real_t<T> s = 0;
        for (const T& x : A.row(i)) s += std::abs(x);
        best = std::max(best, s);
    }
    return best;
}

/// Max absolute column sum.
template <Scalar T> real_t<T> norm_1(const Matrix<T>& A) {
    std::vector<real_t<T>> s(A.cols(), 0);
    for (std::size_t i = 0; i < A.rows(); ++i)
        for (std::size_t j = 0; j < A.cols(); ++j) s[j] += std::abs(A(i, j));
    return s.empty() ? 0 : *std::max_element(s.begin(), s.end());
}

/// Same shape and every |a_ij - b_ij| <= abs_tol + rel_tol * max(|a_ij|, |b_ij|).
template <Scalar T>
bool approx_equal(const Matrix<T>& A, const Matrix<T>& B, real_t<T> rel_tol = 1e3 * epsilon<T>(),
                  real_t<T> abs_tol = 0) {
    if (A.rows() != B.rows() || A.cols() != B.cols()) return false;
    for (std::size_t k = 0; k < A.size(); ++k) {
        const T a = A.data()[k], b = B.data()[k];
        if (std::abs(a - b) > abs_tol + rel_tol * std::max(std::abs(a), std::abs(b))) return false;
    }
    return true;
}

} // namespace mc
