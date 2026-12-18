# mcalc

A small, fast, dependency-free C++20 library for dense linear algebra and FFTs, meant to be the
numeric core of other projects (a matrix calculator, curve fitting, and later things like a
circuit simulator). Header-only; works with `double`, `float` and `std::complex` of them.

| Header | What |
|---|---|
| `mcalc/matrix.hpp` | `Matrix<T>`: row-major, value semantics. `+ - *`, `gemm` (C = αAB + βC), `matvec`, `transpose`, `adjoint`, `power`, norms |
| `mcalc/lu.hpp` | `LU<T>`: factor once, solve many. `solve`, `inverse`, `determinant`, singularity check. Helpers `det`, `inverse`, `solve`, `right_divide` |
| `mcalc/qr.hpp` | `QR<T>`: Householder QR with column pivoting. `rank`, least-squares `solve`. Helpers `rank`, `lstsq` |
| `mcalc/sparse.hpp` | Sparse matrices for circuit-sized problems: `SparseBuilder` (stamps that add up, fast re-stamping), `SparseMatrix`, `SparseLU` (fill-reducing order, `factor`, fast `refactor` for new values, `solve`) |
| `mcalc/eigen.hpp` | `Eigen<T>`: eigenvalues and eigenvectors of any square matrix (balanced Hessenberg QR). Helper `eigenvalues` |
| `mcalc/poly.hpp` | `polyval`, `polyder`, `roots` (companion matrix), `PolyFit` / `polyfit` (least squares, interpolation), `poly_to_string` |
| `mcalc/fft.hpp` | `FFT<R>` (complex, any length: mixed radix 2-3-4-5-...-31, Bluestein otherwise) and `RealFFT<R>` (real input, half-length trick). Helpers `fft`, `ifft` |
| `mcalc/io.hpp` | `parse_matrix<T>("[1 2+3i; -i 4]")`, `to_string`, `format_scalar` |
| `mcalc/mcalc.hpp` | All of the above |

```cpp
#include <mcalc/lu.hpp>
#include <mcalc/io.hpp>

auto A = mc::parse_matrix<double>("[5 7; 9 4]");
mc::LU<double> lu(A);                                 // factor once ...
auto x = lu.solve(std::vector<double>{6, 9});         // ... solve many times: x = {0.9070, 0.2093}
std::cout << mc::to_string(lu.inverse()) << '\n';
```

Errors are exceptions derived from `mc::error`: `dimension_error`, `singular_error`, `parse_error`
(which carries the position of the problem).

## Programs

**matcalc**, the matrix calculator (rewrite of MatrixCalc), with MATLAB-style input:

```text
>> A = [5 7; 9 4];  x = A \ [6; 9]
x =
   0.90698
    0.2093
>> det([1 2+i; 2 1+i]), eig([0 -1; 1 0]), rank([0 1; 0 2])
>> rref_steps([1 2 3; 4 5 6])      % elimination, printing every row operation
>> roots([1 -3 2]), polyfit(0:4, [1.1 2.9 5.1 6.9 9], 1), fft([1 0 0 0])
```

`help` lists everything. At the prompt, Up and Down go back through earlier lines (kept between
sessions in `~/.matcalc_history`; set `MATCALC_HISTORY` to another file, or to nothing to keep
none), and the line can be edited with the arrows, Home/End and the usual shell keys (Ctrl+A/E,
Ctrl+U/K/W, Ctrl+L, Ctrl+C to drop the line, Ctrl+D to leave). `matcalc script.m` runs a file,
`matcalc -e "line"` one line. The old
one-letter operations map to: T `A'`, D `det(A)`, I `inv(A)`, C `A \ b`, E `rref(A)` or
`rref_steps(A)`, R `rank(A)`.

**curvefit**, polynomial fitting (rewrite of CurveFit). From the command line:

```text
$ curvefit --line apps/curvefit/example.csv
points:  5
degree:  1 (least squares)
y = 1.98x + 1.04
rms error: 0.0848528
```

Without `-d`/`--line` the polynomial passes through every point. **curvefit-gui** is the window:
click to add points, drag to move them, right-click to delete; choose "through every point", a
best fit of any degree, the best straight line, or type a polynomial to plot. It shows the
equation (with a copy button), how far the fit is from the points, and where the curve crosses
zero; points can be edited in a table and loaded from or saved to CSV. It uses
[Dear ImGui](https://github.com/ocornut/imgui) and [ImPlot](https://github.com/epezent/implot),
downloaded when you configure with `-DMCALC_BUILD_GUI=ON`, plus GLFW (on Debian/Ubuntu
`sudo apt install libglfw3-dev`; elsewhere it is downloaded too).

## Build and test

```sh
cmake -S . -B build            # Release by default
cmake --build build -j
ctest --test-dir build         # or ./build/mcalc_tests [name-filter]
./build/mcalc_bench            # speed check
```

Options: `-DMCALC_NATIVE=ON` compiles for this machine's CPU (AVX2/FMA on x86: about 2.5x faster
matrix multiply; the binaries may not run on older CPUs). `-DMCALC_SANITIZE=ON` builds the tests with
AddressSanitizer and UBSan. `-DMCALC_BUILD_GUI=ON` adds curvefit-gui. `-DMCALC_BUILD_APPS=OFF` builds
only the library and its tests.

To use it from another CMake project: `add_subdirectory(mcalc)` (or `FetchContent`), or
`cmake --install build` and then `find_package(mcalc)`; in both cases link `mcalc::mcalc`.

## Performance

One core of a Ryzen 5000U laptop, `-march=native`, g++ 14:

| Operation | Size | Time | Rate |
|---|---|---|---|
| Real matrix multiply | 1024 x 1024 | 61 ms | 35 GFLOP/s |
| Complex matrix multiply | 512 x 512 | 35 ms | 31 GFLOP/s |
| Real LU factorisation | 1000 x 1000 | 25 ms | 27 GFLOP/s |
| Real LU, one solve with the factors | 1000 | 0.8 ms | |
| Sparse LU, resistor-grid circuit (portable build) | 10,000 nodes | 19 ms, + 4 ms to choose the order (re-factor 8 ms, solve 0.6 ms) | |
| Complex FFT, power of two | 65536 | 0.48 ms | |
| Complex FFT, mixed radix | 1000 | 0.006 ms | |
| Complex FFT, prime length (Bluestein) | 10007 | 0.33 ms | |
| Eigenvalues, real nonsymmetric | 100 x 100 | 4.8 ms (11 ms with eigenvectors) | |

How: the multiply kernel keeps a 4 x 8 tile of the result in vector registers and works on cache-sized
packed panels; LU is blocked like LAPACK so most of its work goes through that kernel; complex
arithmetic avoids `std::complex`'s slow NaN-recovery path. See `docs/design.md`.

## Repository

| Path | What |
|---|---|
| `include/mcalc/` | The library |
| `tests/` | Tests, including regression tests for every bug found in the legacy code |
| `apps/matcalc/` | The calculator: interpreter, program, tests |
| `apps/curvefit/` | Curve fitting: shared core, command-line program, window, tests |
| `bench/` | Benchmark |
| `docs/design.md` | Design notes and what comes next |
| `docs/legacy-review.md` | Review of the original code |
| `legacy/` | The original [MatrixCalc](https://github.com/abouatef/MatrixCalc) and [CurveFit](https://github.com/abouatef/CurveFit) (tag `legacy`). Cay Horstmann's `ccc_*` graphics library that CurveFit used is not included (not freely redistributable), so `legacy/curvefit` does not build on its own. |

