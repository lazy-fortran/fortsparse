---
title: Precision
---

Two interfaces store data in lower precision and refine in double precision.
Both use precision kinds and policies of
[fortnum](https://github.com/lazy-fortran/fortnum) (`fortnum_precision`).

## LU with single-precision factor storage

`mixed_lu_t` (real) and `mixed_lu_z_t` (complex) factor in double precision
with the native threshold-pivoted LU and may then store \(L\) and \(U\) in
single precision. Solves refine against the original matrix in double
precision.

```fortran
use fortsparse
use fortnum_precision, only: FP32
type(mixed_lu_t) :: factor
type(mixed_solve_report_t) :: report

call factor%factor(a, status, storage=FP32)
call factor%solve(b, x, report, status)       ! report%storage: FP32 or FP64
call factor%free()
```

- Storage stays double when the estimated reciprocal condition number is at
  most \(100\,\varepsilon_{32}\) or the factors leave the single-precision
  range. `report%storage` gives the choice.
- A solve takes at most ten corrections to a normwise backward error of
  \(32\,\varepsilon_{64}\). Stagnation or non-finite values return
  `FORTSPARSE_SINGULAR` with `report%converged = .false.`. Refactor with double
  storage after such a failure.
- `report` carries normwise and componentwise backward errors, the number of
  corrections and a reciprocal condition estimate (five Hager steps). Neither
  bounds the forward error.

| Call | Effect |
| --- | --- |
| `factor%factor(a, status, storage, column_order, device, memory_limit_bytes)` | factor with an optional column permutation and host cap. `device = -1` (CPU) only |
| `factor%solve(b, x, report, status, operation)` | refined solve with \(A\), \(A^T\) or \(A^H\) |
| `factor%solve_block(b, x, reports, statuses, operation)` | one report per column |
| `factor%apply(rhs, status, operation)` | unrefined approximate inverse, as a preconditioner |
| `factor%bytes()` | retained array payload |
| `mixed_factor_batch(contexts, matrices, statuses, storage)` | independent systems in parallel |
| `mixed_solve_batch(contexts, offsets, b, x, reports, statuses)` | packed right-hand sides with one-based offsets |
| `block_jacobi_apply(contexts, offsets, b, x, statuses)` | block-diagonal preconditioner from factored blocks |

A context must not be used by two callers at once.

## CSR operator with reduced storage and GMRES refinement

`precision_csr_t` in module `fortsparse_precision_csr` stores a real CSR
matrix in a storage format of `fortnum_precision` and multiplies in single or
double precision.

| Call | Effect |
| --- | --- |
| `%store(n, row, column, values, storage, ok)` | store one-based CSR values in format `storage` |
| `%matvec(x, y, compute, ok)` | \(y = A x\), double-precision vectors, arithmetic `compute` |
| `%bytes()` | value and index payload |
| `csr_gmres_ir(a, b, x, policy, tolerance, max_steps, inner_iterations, restart, info, steps, residual)` | iterative refinement with flexible GMRES corrections |

`csr_gmres_ir` needs the matrix stored in double precision. Each outer step
computes the residual with it and solves the correction with restarted
flexible GMRES on a rounded copy whose format follows the policy's
preconditioning stage, to a relative residual of 5%. The Krylov basis stays in
double precision. Single-precision arithmetic needs entries representable in
single precision. Status codes are those of fortnum.
