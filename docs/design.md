# Design notes

## Goals

1. Correct first: every bug found in the legacy code has a regression test (`tests/`, names start with `legacy_`).
2. Fast enough to be the numeric core of later projects, a circuit simulator in particular, without
   depending on BLAS/LAPACK or another library.
3. Easy to drop into another project: header-only, C++20, one CMake target `mcalc::mcalc`.

## Choices

**Storage.** `Matrix<T>` is a `std::vector<T>` in row-major order plus the two dimensions. Copies are deep,
moves are free, nothing leaks (rule of zero). No size limit. Every kernel works on a raw pointer and a row
stride, so it can operate on a block of a larger matrix without copying (LU uses this).

**Scalar types.** One template for `float`, `double` and `std::complex` of either: real for DC/transient
analysis, complex for AC analysis. `std::complex` multiplication goes through `mc::mul`, because the
standard operator checks for NaN/Inf and calls `__muldc3`, which also stops vectorisation. Complex loops
work on the underlying real arrays (`std::complex<R>` is guaranteed layout-compatible with `R[2]`).

**Matrix multiply** (`detail::gemm_kernel`). For `float` and `double` with GCC or Clang: a KB x JB panel of B
is copied into contiguous tiles (kept in L2) and a 4 x 2-vector tile of C stays in registers for the whole k
loop. Vector width follows the target: 32 bytes with AVX, 16 otherwise (SSE2, ARM NEON). Wider-than-native
vectors get split up and run about 10x slower, so `-march=native` (`MCALC_NATIVE`) is what unlocks AVX2/FMA.
Plain C++ loops did not work for this: GCC unrolled the tile into scalar code and spilled it to the stack
(measured at 8 GFLOP/s against 34 with vector extensions). Complex types and MSVC use a portable kernel
that streams four rows of C together.

**LU** (`LU<T>`). Partial pivoting (largest |re|+|im| in the column, as LAPACK does), blocked like `getrf`:
a 48-column panel is factored row by row, then the trailing matrix is updated with one `gemm_kernel` call,
so most of the O(n^3) work runs at multiply speed. A pivot at or below `n * eps * max|a_ij|` marks the
matrix singular; `solve` and `inverse` then throw instead of returning garbage. The factors are kept, so
each extra right-hand side costs O(n^2).

**QR** (`QR<T>`). Householder with column pivoting (LAPACK `geqp3` without blocking). Used for rank, which is
more reliable than counting zero rows after elimination, and for least squares (curve fitting).

**FFT** (`FFT<R>`, `RealFFT<R>`). A plan holds precomputed twiddles, each computed directly in `long double`
rather than by recurrence, so errors do not accumulate. Power-of-two sizes: iterative radix-2 with each
stage's twiddles stored contiguously. Other sizes: Bluestein (chirp-z) through a power-of-two FFT, so every
length is O(n log n). Real input of even length runs as a complex FFT of half the length.

**Errors.** Exceptions (`dimension_error`, `singular_error`, `parse_error`). No NaN sentinels and no printing
from the library.

## Next steps

For a circuit simulator, roughly in order of importance:

1. **Sparse LU.** MNA matrices are large and very sparse (a few entries per row), so dense LU is O(n^3) work
   where O(n) to O(n^1.5) is possible. Plan: a compressed-column `SparseMatrix<T>`, a fill-reducing ordering
   (AMD), and a KLU-style factorisation that separates the **symbolic** step (done once per circuit) from the
   **numeric** step, plus a fast **refactor** that reuses the pivot order for every Newton iteration and
   time step. The dense `LU` stays for small blocks and for checking the sparse one in tests.
2. **Matrix stamping helpers** for MNA (add a conductance, a source, a branch) on top of the sparse matrix.
3. **FFT speed**: radix-4 / split-radix stages, and mixed-radix (2, 3, 5) for sizes like 1000 rather than
   Bluestein, which is about 3x slower than a power-of-two size. Large sizes (over about 64k points) are
   limited by memory bandwidth; a Stockham or cache-blocked (six-step) layout would help.
4. **Eigenvalues** (Hessenberg + shifted QR) for pole/zero analysis and for the calculator.
5. **Threads** for large dense multiply and LU (OpenMP over column blocks of the trailing update). Not needed
   for sizes a simulator typically sees.
6. A complex `gemm` with vector extensions (currently at about 30 GFLOP/s through the portable kernel).
