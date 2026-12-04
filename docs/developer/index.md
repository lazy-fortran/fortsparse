---
title: Developer guide
ordered_subpage: building.md
                 design.md
                 modules.md
                 verification.md
                 amd-bounded.md
                 symbolic-counts.md
                 lu-solve-accuracy.md
---

## Build and test

CMake is the reference build and covers every backend:

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

fpm builds the native solvers, the tests and the documentation examples:

```sh
fpm test --target test_fortsparse_native_only
fpm run --example first_solve
```

The merge queue runs [.github/ci/check](https://github.com/lazy-fortran/fortsparse/blob/main/.github/ci/check):
`fo test` on the tests a change affects and a CMake build with SuperLU and the
UMFPACK helper. Options and compiler requirements are in
[building](building.html).

## Documentation

This site is built by `fo doc`. It builds and runs the programs in `example/`
with `build/doc-media/` as working directory, writes their output to
`build/doc-media/<name>.txt` and generates the pages from `docs/` and the
doc comments in `src/` with [fdoc](https://github.com/lazy-fortran/fdoc). The
configuration is `[extra.fdoc]` in `fpm.toml`. Pages include example code and
output with fdoc include directives for `example/<name>.f90` and
`build/doc-media/<name>.txt`, and figures written to `build/doc-media/` through
the fdoc media macro.

## Contributing

Rules for changes, tests and licences are in
[CONTRIBUTING.md](https://github.com/lazy-fortran/fortsparse/blob/main/CONTRIBUTING.md).

| Page | Content |
| --- | --- |
| [Building](building.html) | CMake options, BLAS, WebAssembly, compilers, linking |
| [Design](design.html) | backend abstraction, CSC storage, UMFPACK process boundary |
| [Modules](modules.html) | modules and source layout |
| [Verification](verification.html) | what the tests check |
| [Bounded AMD](amd-bounded.html) | AMD in caller workspace under a memory cap |
| [Column counts](symbolic-counts.html) | elimination tree and Cholesky column counts |
| [LU solve accumulation](lu-solve-accuracy.html) | compensated triangular solves |
