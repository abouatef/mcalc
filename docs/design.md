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

**Sparse LU** (`SparseLU<T>`, `sparse.hpp`). Compressed-column storage. Steps, kept separate so a simulator
pays for each only when needed:
1. *Ordering*, once per circuit (cached while the pattern stays the same): approximate minimum degree (AMD,
   Amestoy–Davis–Duff) on the pattern of A + Aᵀ, which keeps the factors sparse. Eliminated unknowns are
   kept as "elements" (a quotient graph) instead of writing out every fill connection; degrees are cheap
   upper bounds; indistinguishable unknowns are merged; rows with more than about 10√n entries (a supply
   rail) are ordered last. Tests compare its fill with a plain exact minimum degree: on grids AMD is
   slightly better (7,304 vs 7,711 fill entries at 900 nodes), and at 100k nodes it takes 73 ms where the
   first, exact version took 2.8 s.
2. *Factor*: left-looking Gilbert–Peierls (as in KLU and CSparse). Each column is a sparse triangular solve;
   a depth-first search first finds which entries can become non-zero and an order to compute them in.
   Threshold pivoting: the diagonal is kept if it is at least 0.001 times the largest candidate (KLU's
   default), otherwise the largest entry is taken.
3. *Refactor*: same pattern, new values; reuses the order, the pivots and the structure of L and U, so it is
   only arithmetic (about 2x faster than factor). Returns false if a reused pivot became unsafe; the caller
   then runs factor again.
Only an exactly zero pivot counts as singular: circuit matrices legitimately mix values 15 orders of
magnitude apart (1 S next to a 1e-12 S gmin), so a relative "too small" test would reject good circuits.
`pivot_ratio()` gives min/max |pivot| as a cheap warning sign instead.

Measured on resistor grids (n nodes): 10k nodes order + factor in 23 ms, 100k in 0.9 s. Grids are a hard case
for sparse solvers (fill grows like n log n); real circuits are usually sparser.

**Errors.** Exceptions (`dimension_error`, `singular_error`, `parse_error`). No NaN sentinels and no printing
from the library.

## Next steps

For a circuit simulator, roughly in order of importance:

1. **BTF** (block triangular form), which KLU uses to split a circuit matrix into independent blocks that
   are factored separately. Helps circuits with one-way coupling (controlled sources, digital blocks).
2. **Stamping helpers** for MNA (conductance, current source, voltage source with its branch) on top of
   `SparseBuilder`.
3. **FFT speed**: radix-4 / split-radix stages, and mixed-radix (2, 3, 5) for sizes like 1000 rather than
   Bluestein, which is about 3x slower than a power-of-two size. Large sizes (over about 64k points) are
   limited by memory bandwidth; a Stockham or cache-blocked (six-step) layout would help.
4. **Eigenvalues** (Hessenberg + shifted QR) for pole/zero analysis and for the calculator.
5. **Threads** for large dense multiply and LU (OpenMP over column blocks of the trailing update). Not needed
   for sizes a simulator typically sees.
6. A complex `gemm` with vector extensions (currently at about 30 GFLOP/s through the portable kernel).
