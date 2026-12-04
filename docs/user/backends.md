---
title: Backends
---

Set `solver%backend_id` before `sparse_factor`. All other calls stay the same.

```fortran
solver%backend_id = FORTSPARSE_BACKEND_MUMPS
solver%options%symmetry = FORTSPARSE_SYM_SPD
solver%options%nthreads = 8          ! 0: OMP_NUM_THREADS
call sparse_factor(solver, a, status)
```

| `backend_id` | Backend | Build |
| --- | --- | --- |
| `FORTSPARSE_BACKEND_NATIVE` (default) | factorizations of this library | always |
| `FORTSPARSE_BACKEND_NATIVE_REFERENCE` | serial simplicial native factorization, for comparisons | always |
| `FORTSPARSE_BACKEND_AUTO` | chosen per factorization, see below | always |
| `FORTSPARSE_BACKEND_SUPERLU` | SuperLU (BSD), in process | CMake `FORTSPARSE_ENABLE_SUPERLU` |
| `FORTSPARSE_BACKEND_SUPERLU_ILU` | SuperLU incomplete LU, real only | CMake `FORTSPARSE_ENABLE_SUPERLU` |
| `FORTSPARSE_BACKEND_MUMPS` | MUMPS (CeCILL-C), in process | CMake `FORTSPARSE_ENABLE_MUMPS` |
| `FORTSPARSE_BACKEND_UMFPACK_IPC` | UMFPACK (GPL) in a separate helper process | CMake `FORTSPARSE_ENABLE_UMFPACK_IPC` |

A backend that was not built returns `FORTSPARSE_BACKEND_UNAVAILABLE`. The fpm
build has the native backends only. Licences are listed in
[licensing](licensing.html).

## Automatic selection

`FORTSPARSE_BACKEND_AUTO` takes MUMPS for \(\mathrm{nnz} \ge 40000\) stored
entries and SuperLU below, based on the [recorded timings](performance.html).
`sparse_auto_backend(nnz, is_complex)` returns the choice.

- MUMPS is taken only when built, for complex matrices only with ZMUMPS, and
  in an MPI build only after the application has initialised MPI.
- Without MUMPS, AUTO takes SuperLU, and without SuperLU the native backend.
- `sparse_refactor` keeps the backend of the first factorization.

## Native

The native backend needs only fortnum. It factors every
[matrix class](matrix-classes.html) with built-in AMD and nested-dissection
orderings, OpenMP, [refinement](refinement.html), [memory caps](memory.html)
and [single-precision storage](precision.html).

For real SPD matrices with a CMake build with `FORTSPARSE_ENABLE_NATIVE_CUDA=ON`,
`solver%options%device = 0` factors on CUDA device 0. Factors stay on the
device and the solves reuse them. The default `device = -1` is the CPU. A
device request in a CPU-only build returns `FORTSPARSE_BACKEND_UNAVAILABLE`.
Device statistics count the library's own allocations and accept a device
memory cap. Driver-internal pools are not counted.

## SuperLU

SuperLU factors the full matrix for every symmetry hint.

| `symmetry` | Ordering | Pivoting |
| --- | --- | --- |
| `FORTSPARSE_SYM_GENERAL` | COLAMD | partial |
| `_SPD`, `_INDEFINITE`, `_HERMITIAN` | minimum degree on \(A + A^T\) | diagonal threshold 0.001 |

The hints are not checked. `FORTSPARSE_BACKEND_SUPERLU_ILU` is an equilibrated
real incomplete LU (drop tolerance \(10^{-4}\), fill factor 10) used as an
approximate inverse. AUTO never takes it, and it rejects complex matrices,
refinement and derivatives with `FORTSPARSE_BACKEND_UNAVAILABLE`.

## MUMPS

MUMPS runs a multifrontal factorization with AMD or METIS ordering, threaded by
OpenMP over the elimination tree and by BLAS inside the fronts.

```fortran
solver%backend_id = FORTSPARSE_BACKEND_MUMPS
solver%refine = .true.                          ! refinement against A
solver%options%symmetry = FORTSPARSE_SYM_SPD    ! or _INDEFINITE, _GENERAL
call sparse_factor(solver, a, status)
call sparse_solve_block(solver, b, x, status)   ! b(n, nrhs)
call sparse_factor_stats(solver, stats, status) ! fill, memory, flops, times
```

- The default ordering is AMD. It switches to METIS nested dissection when the
  AMD estimate exceeds 3000 elimination flops per entry.
  `FORTSPARSE_ORDER_AMD` and `FORTSPARSE_ORDER_ND` force one.
- Tree parallelism is off below \(n = 5000\), where it costs about 1 ms per
  factorization.
- An indefinite matrix declared `FORTSPARSE_SYM_SPD` returns
  `FORTSPARSE_SINGULAR`. Sizes are limited to 32-bit MUMPS integers.
- MUMPS has process-global state. All MUMPS calls share one lock, so separate
  solvers in separate threads run one at a time. Use `options%nthreads` for
  parallel speed-up.
- An MPI build shares the application's MPI. Initialise MPI before factoring
  and free every solver before finalising it.

Complex `csc_z_t` systems use ZMUMPS:

| `symmetry` | Complex matrix | Factorization |
| --- | --- | --- |
| `FORTSPARSE_SYM_GENERAL` | any | LU |
| `FORTSPARSE_SYM_HERMITIAN` | \(A = A^H\), indefinite | LU of the expanded matrix |
| `FORTSPARSE_SYM_SPD` | Hermitian positive definite | LU of the expanded matrix |
| `FORTSPARSE_SYM_INDEFINITE` | \(A = A^T\) | \(L D L^T\) of the lower triangle |

For the Hermitian hints the lower triangle is read and the diagonal is taken as
real. MUMPS has no Hermitian factorization, so these cost a general LU.

A MUMPS without MPI, with OpenMP and METIS, built with the `scivision/mumps`
CMake wrapper:

```sh
cmake -S mumps-cmake -B build-mumps -DMUMPS_parallel=OFF -DMUMPS_scalapack=OFF \
      -DMUMPS_openmp=ON -DMUMPS_metis=ON -DCMAKE_INSTALL_PREFIX=$PREFIX
cmake --build build-mumps && cmake --install build-mumps
cmake -S fortsparse -B build -DFORTSPARSE_ENABLE_MUMPS=ON \
      -DFORTSPARSE_USE_SYSTEM_DEPS=ON -DCMAKE_PREFIX_PATH=$PREFIX
```

Add `-DBUILD_DOUBLE=ON -DBUILD_COMPLEX16=ON -DBUILD_SINGLE=OFF
-DBUILD_COMPLEX=OFF` for complex matrices. An OpenMP-threaded BLAS (the
OpenBLAS `openmp` variant) keeps BLAS serial inside the parallel tree and is 2
to 6 times faster than reference BLAS on large systems.

## UMFPACK

UMFPACK runs in a separate GPL helper process reached over shared memory and
named semaphores ([design](../developer/design.html)).

| Option | Effect |
| --- | --- |
| `options%pivot_tolerance` | negative for the UMFPACK defaults, a value in \([0, 1]\) for the ordinary and symmetric pivot threshold |
| `options%memory_budget_bytes` | positive: reject a larger UMFPACK peak estimate with `FORTSPARSE_RESOURCE_LIMIT` before numeric factorization |

The budget checks UMFPACK's estimate. It is not an allocation cap and excludes
the caller's matrices, the shared-memory mapping and runtime overhead.
`sparse_factor_stats` reports `symbolic_peak_bytes`, `estimated_peak_bytes`,
`numeric_peak_bytes`, `ipc_bytes` and `numeric_started`, also after a
rejection. Unknown values are \(-1\).
