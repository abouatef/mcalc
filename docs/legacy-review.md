# Review of the legacy code

Reviewed 2026-12-18. The library was built with g++ 13 using `-fsanitize=address,undefined` and run against small test cases.
Line numbers refer to the files under `legacy/` at tag `legacy`.

## MatrixCalc: confirmed by running

| # | Problem | Where | Result |
|---|---|---|---|
| 1 | Copying a `matrix` (or `vector_m`) does not copy its data. The implicit copy constructor copies the `mat` pointer, so `matrix temp = *this;` and every pass-by-value argument share storage with the original. | `matrix.h` (no copy constructor) | `determinant()` turns `[5 7;9 4]` into `[5 7;0 -8.6]`; `inverse(P)` turns `P` into the identity |
| 2 | Cramer is wrong because of #1: the first determinant changes the matrix before the others are computed. | `matrix.cpp:774` | The intro example `[5 7;9 4] C [6;9]` gives `2.665, -1.047` (correct: `0.9069, 0.2093`) |
| 3 | Rank is wrong when a pivot column is zero all the way down: elimination never moves on to the next column for that row. | `matrix.cpp:939` | `rank([0 1;0 2])` is 2 (correct: 1) |
| 4 | `nanf(0)` passes a null pointer: a crash on glibc. Reached on any dimension mismatch in `+ - *`. | `matrix.cpp:244, 262, 296`, `complex.cpp:282` | SEGV |
| 5 | Inverse of a matrix larger than 50×50 writes past the 100 columns: the side-by-side matrix needs 2n. | `matrix.cpp:1044`, `m_inverse`, `divide` | heap-buffer-overflow |
| 6 | The row and column limits are checked only for rows after the first, and only after elements are written. | `matrix.cpp:1450` | heap-buffer-overflow for a first row longer than 100 |
| 7 | Memory leaks: each `matrix` allocates 80 KB with `new` and there is no destructor; each row operation leaks a `vector_m`. | `matrix.h:23`, `vector_m.h:11` | One 3×3 determinant leaks 92 KB in 115 allocations |
| 8 | Non-integer powers of a complex number are right only for exponents like .5 and .25. | `complex.cpp:73` | `i^2.75` gives `1` |
| 9 | A doubled space adds an empty (zero) element. | `fill()` | `[1  2]` becomes 3 columns |
| 10 | Exact `float ==` everywhere and no pivoting, so nearly singular matrices are not detected. | all elimination loops | inverse of `[.1 .2 .3;.4 .5 .6;.7 .8 .9]` has entries around 10⁶ |

## MatrixCalc: found by reading

- `complex::get_phase` has no return for an unknown format; `matrix::inverse_d` has no `return` at all.
- `vector_m::operator/` loops with `for (n = 0; n, count; n++)`: a comma where `<` was meant.
- `srand` input lets the user ask for more than 100 rows or columns (overflow).
- `cin.sync()` does nothing with libstdc++; `Windows.h`, `conio.h` and `system("pause")` tie it to Windows.
- The same elimination loop is copied about 15 times; errors are reported two ways (print and return 1, or NaN).
- A class named `complex` together with `using namespace std;` in a header.

## CurveFit

- It does not use MatrixCalc's files: `Source.cpp` holds an older copy of `complex`, `vector_m` and `matrix`, with 200×200 arrays on the stack (about 320 KB each). It has the same float-equality, no-pivoting and missing-return bugs (`inverse()` never returns on success).
- It interpolates rather than fits: the curve is drawn with Lagrange in `double`, but the printed equation comes from a separate `float` Vandermonde and Cramer solve, so the two can disagree.
- Stopping with 0 or 1 points reads `coefs.get_element(count - 2)` out of bounds; the Vandermonde fill loops run to `<= count`; more than 200 clicks overflow `nodes[]`; `lines` can be used uninitialised.
- `get_real() != 0 || get_real() != 0`: the second check was meant to be `get_imaginary()`.
- Built against Cay Horstmann's `ccc_*` library (Windows backend only, all rights reserved), which is left out of this repo.
