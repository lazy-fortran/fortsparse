---
title: Memory
---

The native solvers count the bytes of every array they own and can refuse to
exceed a cap before allocating.

```fortran
type(sparse_memory_plan_t) :: plan

solver%options%symmetry = FORTSPARSE_SYM_SPD
solver%options%memory_policy = FORTSPARSE_MEMORY_LOW
solver%options%host_memory_limit_bytes = 128_i8*1024_i8*1024_i8
call sparse_analyze(solver, a, plan, status, nrhs=8)   ! layout without factoring
if (status_ok(status)) call sparse_factor(solver, a, status)
```

| Option | Meaning | Default |
| --- | --- | --- |
| `host_memory_limit_bytes` | cap on host arrays owned by this solver | 0, unlimited |
| `device_memory_limit_bytes` | cap on CUDA allocations owned by this solver | 0, unlimited |
| `memory_policy` | `FORTSPARSE_MEMORY_AUTO` or `FORTSPARSE_MEMORY_LOW` (compact, RAM-only schedule) | `AUTO` |

A refused allocation returns `FORTSPARSE_RESOURCE_LIMIT`, and statistics give
the required and available bytes. An operating-system allocation failure
returns `FORTSPARSE_OUT_OF_MEMORY`. Either leaves the solver unfactored, and a
new `sparse_factor` with another cap recovers it. Each solver has its own cap.
The cap counts array payload. Allocator overhead, stacks, runtime libraries,
caller arrays and process resident memory (RSS) are not included, so a job
needs separate headroom.

## Supported paths

| Path | Host cap and `MEMORY_LOW` |
| --- | --- |
| Real SPD Cholesky, natural order or AMD | yes, simplicial or blocked, threads reduced to fit (`budget_reduced_threads`) |
| Real and complex LU, natural order or AMD | yes |
| Complex HPD, real and complex \(L D L^T\), \(L D L^H\) | yes, with the scalar factorizations |
| Supernodal LU | yes, every analysis phase charged |
| Nested dissection | no, refused before ordering |
| Multifrontal \(L D L^T\), uncapped AMD | peak reported as unknown (\(-1\)) |
| CUDA | device cap only, see below |
| SuperLU, MUMPS, UMFPACK | no (UMFPACK has an estimate check, see [backends](backends.html#umfpack)) |

Under a cap, AMD runs in caller workspace with accounted memory
([bounded AMD](../developer/amd-bounded.html)). Raw-array factorization charges a
temporary CSC copy of \(4(n_{\mathrm{col}} + 1 + \mathrm{nnz}) + v\,\mathrm{nnz}\)
bytes, \(v\) = 8 real or 16 complex, until the call returns.
[ILUTP](ilutp.html) caps its own arrays in the same way.

## Plans

`sparse_analyze` returns a `sparse_memory_plan_t` for compact real SPD layouts:
natural order with `MEMORY_LOW` or `NATIVE_REFERENCE`, and AMD with
`MEMORY_LOW`. It runs the production ordering, counts the fill and keeps any
existing factors. Its categories are factor payload, other persistent payload
and transient workspace. `peak_host_bytes` is their peak simultaneous sum.

With \(n\) columns, \(m\) stored entries of \(A\) and \(L\) structural entries
of the Cholesky factor, 4-byte indices and real values:

| Layout | Bytes |
| --- | --- |
| natural order, unrefined | \(12L + 4m + 36n + 8\) |
| AMD with `MEMORY_LOW`, unrefined | \(12L + 20m + 48n + 12\) |
| refinement, added | \(4(n + 1 + m) + 8(m + 2n)\) |
| refinement of LU, HPD and \(L D L^T\), added | \(4(n + 1 + m) + v(m + 2n) + 8n\) |

The plan already contains the refinement term when `solver%refine` is set. A
plan is `MEMORY_PLAN_EXACT_LAYOUT` for a fresh factorization and
`MEMORY_PLAN_BOUND` when the new layout must fit beside retained factors. It
checks structure, not positive definiteness. Blocked, nested-dissection, CUDA
and pivoting-dependent layouts have no plan.

## CUDA

The native real SPD CUDA path accepts `device_memory_limit_bytes` with
`memory_policy = FORTSPARSE_MEMORY_AUTO` and no host cap. Every explicit device
allocation of the solver is reserved against the cap before the CUDA call:
factor and update arena, cuBLAS workspace, maps, task metadata and panels.

| Statistic | Meaning |
| --- | --- |
| `device_bytes` | current device payload |
| `device_peak_bytes` | high-water mark |
| `device_budget_required_bytes`, `device_budget_available_bytes` | refused increment and remaining quota |

CUDA context, cuBLAS internals and driver pools are not counted. A host cap or
`MEMORY_LOW` with CUDA returns an error.

## Copies

`sparse_copy` and `dst = src` charge the copied native factors to the
destination's cap. The copy is built before the destination's old factors are
released, so call `sparse_destroy(dst)` first when that overlap matters.

## Sizing a job

Add the solver peak to everything else live at the same time: assembly arrays,
the input CSC (\(4(n + 1) + 12m\) bytes real), right-hand sides and solutions
(\(8 n r\) bytes for \(r\) real columns), other solvers and runtime overhead.
Check the prediction against the measured peak of a complete representative
job, and use the scheduler's memory limit for a hard job cap.
