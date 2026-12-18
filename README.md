# mcalc

A complex-number matrix library with two programs built on it:

- **matcalc**: a command-line matrix calculator (`+ - * / ^`, transpose, determinant, inverse, Cramer, elimination, rank)
- **curvefit**: click points, get a polynomial through them (or fitted to them)

This repo brings together two of my early C++ projects,
[MatrixCalc](https://github.com/abouatef/MatrixCalc) and [CurveFit](https://github.com/abouatef/CurveFit),
with their history kept. CurveFit carried its own older copy of the matrix code, so the two belong together.

## Layout

| Path | What |
|---|---|
| `legacy/matrixcalc/` | The original calculator, unchanged (Windows, MSVC) |
| `legacy/curvefit/` | The original curve plotter. Cay Horstmann's `ccc_*` textbook graphics library it was built against is **not** included (it is not freely redistributable), so this folder does not build on its own. |
| `docs/legacy-review.md` | Review of the original code: confirmed bugs and what the rewrite should fix |

The tag `legacy` marks the imported, unmodified state.

## Plan

1. `lib/`: one matrix library using `std::complex<double>` and `std::vector` storage (no 100×100 limit, no leaks),
   with a single LU-with-partial-pivoting core that determinant, inverse, solve and rank all use, tolerance-based comparisons, and exceptions for errors.
2. `tests/`: the bugs in `docs/legacy-review.md` become regression tests.
3. `apps/matcalc/`: a portable command-line program with a rewritten parser (scientific notation, any whitespace).
4. `apps/curvefit/`: uses `lib/`; least-squares fit of a chosen degree as well as exact interpolation, with a freely licensed GUI library.
5. CMake build, plus CI with gcc, clang and MSVC, including sanitizers.
