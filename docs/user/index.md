---
title: User guide
ordered_subpage: assembly.md
                 direct-solve.md
                 iterative-solve.md
                 backends.md
                 matrix-classes.md
                 refinement.md
                 matching.md
                 memory.md
                 precision.md
                 amg.md
                 ilutp.md
                 c-api.md
                 performance.md
                 licensing.md
---

## Installation

With [fpm](https://fpm.fortran-lang.org), add fortsparse to `fpm.toml`:

```toml
[dependencies]
fortsparse = { git = "https://github.com/lazy-fortran/fortsparse.git", tag = "v0.1.0" }
```

The fpm build contains the native solvers only. With CMake, the optional
SuperLU, MUMPS, UMFPACK and CUDA backends are available as well:

```cmake
include(FetchContent)
FetchContent_Declare(fortsparse
  GIT_REPOSITORY https://github.com/lazy-fortran/fortsparse.git
  GIT_TAG v0.1.0)
FetchContent_MakeAvailable(fortsparse)
target_link_libraries(my_app PRIVATE fortsparse)
```

Both builds fetch [fortnum](https://github.com/lazy-fortran/fortnum), which
supplies BLAS and LAPACK. Compilers, CMake options and the UMFPACK helper are
described in [building](../developer/building.html).

## First program

The [front page](|url|/index.html) solves a 3 x 3 system. Every program has the
same four steps:

| Step | Call |
| --- | --- |
| Assemble \(A\) from triplets | `csc_from_triplet(n, n, rows, cols, vals, a, status)` |
| Factor | `sparse_factor(solver, a, status)` |
| Solve, any number of times | `sparse_solve(solver, b, x, status)` |
| Release the factors | `sparse_free(solver)` |

Every call with a `status` argument returns `status%code`, which is
`FORTSPARSE_OK` on success, and `status%msg`, which names the failure.
`status_ok(status)` tests the code. Complex systems use `csc_z_t` with the same
calls.

## Pages

| Task | Page |
| --- | --- |
| Build \(A\) from triplets, reuse the pattern | [Assembly](assembly.html) |
| Factor and solve, refactor, derivatives | [Direct solve](direct-solve.html) |
| Conjugate gradients with a preconditioner | [Iterative solve](iterative-solve.html) |
| Choose SuperLU, MUMPS, UMFPACK, native or CUDA | [Backends](backends.html) |
| Native factorization per matrix class | [Matrix classes](matrix-classes.html) |
| Backward error and refinement | [Refinement](refinement.html) |
| Memory caps and low-memory mode | [Memory](memory.html) |
| Single-precision storage | [Precision](precision.html) |
| Algebraic multigrid and smoothers | [AMG](amg.html) |
| Incomplete LU with pivoting | [ILUTP](ilutp.html) |
| Calling from C or C++ | [C API](c-api.html) |
| Recorded timings | [Performance](performance.html) |
| Licences of optional components | [Licensing](licensing.html) |
