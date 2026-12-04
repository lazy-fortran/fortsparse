---
title: Building
---

## CMake

CMake is the primary build, with CTest. It needs Fortran 2018 and C compilers,
CMake 3.22 or newer, and Ninja for the commands below. It fetches
[fortnum](https://github.com/lazy-fortran/fortnum), which provides all BLAS and
LAPACK routines. SuperLU and the SuiteSparse/UMFPACK chain are fetched and built
only when enabled (see below).

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

### Options

All options are set with `-D`.

| Option | Default | Effect |
| --- | --- | --- |
| `FORTSPARSE_BUILD_TESTING` | `ON` for a top-level build | Build the test suite. `-DBUILD_TESTING=OFF` turns it off as well. |
| `FORTSPARSE_ENABLE_SUPERLU` | `OFF` | Build the in-process SuperLU backend. |
| `FORTSPARSE_ENABLE_UMFPACK_IPC` | `OFF` | Provision the separate GPL UMFPACK helper. `OFF` performs no UMFPACK/SuiteSparse search or fetch and installs no helper. The IPC binding remains for an explicitly supplied helper. |
| `FORTSPARSE_USE_SYSTEM_DEPS` | `OFF` | Find SuperLU and UMFPACK with `find_package` instead of fetching them. |
| `FORTSPARSE_ENABLE_MUMPS` | `OFF` | Build the in-process MUMPS backend. See [backends](../user/backends.html#mumps). |
| `FORTSPARSE_ENABLE_METIS` | `OFF` | Link METIS as the reference of the built-in nested dissection, which `test_fortsparse_nd` then compares against it. |
| `FORTSPARSE_ENABLE_NATIVE_CUDA` | `OFF` | Build the native CUDA kernels. |
| `FORTSPARSE_ENABLE_OPENMP` | `ON` | Thread the CSC matrix-vector product with OpenMP. |
| `FORTSPARSE_BUILD_FREEFEM_PLUGIN` | `OFF` | Build the optional FreeFem SDK module ([plugin README](https://github.com/lazy-fortran/fortsparse/blob/main/plugins/freefem/README.md)). Requires native-only core linkage and AMD. |
| `FORTSPARSE_BUILD_BENCHMARKS` | `OFF` | Build the benchmark drivers under `bench/`. |
| `FORTSPARSE_INSTALL_HELPER` | `ON` | Install the UMFPACK helper to `bin/`. |
| `FORTSPARSE_TEST_OOM` | `OFF` | Register `test_fortsparse_superlu_status_oom` (label `oom`), which forces a SuperLU allocation failure under `ulimit -v 250000`. Run with `ctest -L oom`. The working limit depends on the toolchain. |

With `FORTSPARSE_ENABLE_UMFPACK_IPC=ON` the helper is built whenever the
SuiteSparse chain is available (fetched, or found with
`FORTSPARSE_USE_SYSTEM_DEPS`).

### BLAS/LAPACK selection

fortsparse needs no system BLAS or LAPACK. Its dense kernels call fortnum,
and the fetched SuperLU and UMFPACK link fortnum's `fortnum_lapack77`, which
provides the BLAS and LAPACK routines under their standard names. A prebuilt
system solver (`FORTSPARSE_USE_SYSTEM_DEPS`, MUMPS) may bring its own BLAS:
check `ldd` on the final executable and avoid mixing implementations.

If a prebuilt MUMPS brings a pthread OpenBLAS, set `OPENBLAS_NUM_THREADS=1`
and control sparse parallelism with `OMP_NUM_THREADS` to avoid nested thread
teams.

### Native-only build

A build without any external sparse solver or ordering needs no library
besides fortnum, which CMake fetches:

```sh
cmake -S . -B build-native -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build-native --target test_fortsparse_native_only -j 2
ctest --test-dir build-native -R '^test_fortsparse_native_only$' --output-on-failure
```

SuiteSparse AMD and CUDA can be enabled on top of this when available.

## WebAssembly

The native solvers build for WebAssembly (wasm32) with LFortran and emscripten
through the CMake toolchain file `tools/wasm/emscripten-lfortran.cmake`.
`tools/wasm/test_wasm.sh [BUILD_DIR] [CTEST_ARGUMENT ...]` configures, builds
and runs the tests under node. It needs LFortran built with `WITH_TARGET_WASM`
(`LFORTRAN`, default `lfortran` on `PATH`), the emscripten SDK (`EMSDK_PATH`)
and node (`NODE`). LFortran's `main` lacks fixes this needs. The
[lazy-fortran fork](https://github.com/lazy-fortran/lfortran) carries them and
lists them in its `FORK.md`. A browser has no processes, threads or C solver
libraries, so the build has the native solvers only, without SuperLU, the
UMFPACK helper, SuiteSparse AMD and OpenMP. Dense kernels come from fortnum, which
builds for WebAssembly as well. With `-DFORTSPARSE_WASM_ENVIRONMENT=shell` or
`web` the test programs are single files for a JavaScript shell such as
JavaScriptCore's `jsc` or for a browser page. Test timeouts are ten times the
native ones, since each test starts node.

## Compiler limitations

Use a compiler that passes the retained-factor ownership and self-assignment
probe. CMake runs it during configuration, and fpm users run
`fpm test --target test_fortsparse_compiler_self_assignment`.
Support depends on this behavioral check, rather than a compiler version floor.
On an unsafe compiler, a runtime guard stops defined self-assignment.

Select GNU Fortran explicitly on macOS if CMake otherwise chooses LLVM Flang.
the UMFPACK interprocess tests are not supported by that Flang configuration.
Homebrew GNU Fortran 16.1 on Apple arm64 has miscompiled bounds-checked
supernodal updates. Use a Linux build for those runtime-check tests. See
[matrix classes](../user/matrix-classes.html) for factor-ownership restrictions
and any additional compiler-specific exclusions.

The first execution after linking can include macOS executable scanning. A
timeout there needs a repeated run before it is attributed to solver cost.
Linux-only tests and reference benchmarks are not built on macOS.

## fpm

`fpm.toml` builds the native CPU library on fortnum's dense kernels and
fetches fortnum. It does not build SuperLU, MUMPS, SuiteSparse AMD or the UMFPACK
helper (the built-in AMD and nested-dissection orderings are included), so
`FORTSPARSE_BACKEND_AUTO` also selects the native backend. An explicitly requested
backend that is not configured returns `FORTSPARSE_BACKEND_UNAVAILABLE`.

```sh
fpm build
fpm test --target test_fortsparse_compiler_self_assignment
fpm test --target test_fortsparse_native_only
```

The SuperLU test programs report a skip when SuperLU is absent. Standalone C
test programs live under `cmake/tests`, because fpm treats C sources under
`test/` as shared support objects.

## Using fortsparse from a CMake project

```cmake
include(FetchContent)
FetchContent_Declare(fortsparse
  GIT_REPOSITORY https://github.com/lazy-fortran/fortsparse.git
  GIT_TAG main)
FetchContent_MakeAvailable(fortsparse)

target_link_libraries(my_app PRIVATE fortsparse)
```

fortsparse's tests are not part of the consumer's build. To run them there,
pass `-DFORTSPARSE_BUILD_TESTING=ON` and call `include(CTest)` in the consumer.
fortsparse itself does not include CTest in a consumer, but the fetched SuperLU
does. Leave `FORTSPARSE_ENABLE_SUPERLU` off or set `FORTSPARSE_USE_SYSTEM_DEPS=ON`
to keep `BUILD_TESTING` out of the consumer's cache.

The UMFPACK backend starts its helper process and looks for the binary next to
the running executable. Either install `my_app` to the standard `bin/`
directory (with `FORTSPARSE_INSTALL_HELPER=ON` the helper is installed there
too), or call

```cmake
fortsparse_colocate_helper(my_app ${CMAKE_INSTALL_PREFIX})
```

which copies the helper next to `my_app` after each build and installs it to the
optional directory argument. It is a no-op when no helper is built. The
environment variable `FORTSPARSE_UMFPACK_HELPER=<path>` names the helper
explicitly when neither layout applies.

## Source layout

- `src/`: library modules (kinds, status, CSC types, backend abstraction and
  solver, SuperLU backend in `src/superlu/`, UMFPACK IPC client in `src/ipc/`,
  native solvers in `src/native/`), with MIT C shims beside their Fortran modules.
- `include/`: C headers for the IPC protocol and the native C API.
- `backends/mumps/`: optional MUMPS binding, outside `src/` so fpm does not
  compile it.
- `helper/`: the standalone GPL UMFPACK helper.
- `test/`, `bench/`, `cmake/`, `docs/`.
