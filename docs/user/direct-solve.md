---
title: Direct solve
---

A `sparse_solver_t` factors \(A\) once and keeps the factors for any number
of solves. This program factors the 5-point Laplacian on a \(60 \times 60\)
grid with three fill-reducing orderings, solves one and two right-hand sides
and refactors after the values change:

```fortran
{!example/direct_solve.f90!}
```

```text
{!build/doc-media/direct_solve.txt!}
```

\(\mathrm{nnz}(L)\) is the number of entries of the Cholesky factor. Approximate
minimum degree (AMD) and nested dissection (ND) store about a quarter of what
the natural order stores.

## Matrix class

`solver%options%symmetry` selects the factorization:

| `symmetry` | Matrix | Native factorization |
| --- | --- | --- |
| `FORTSPARSE_SYM_GENERAL` (default) | any square | LU with row pivoting |
| `FORTSPARSE_SYM_SPD` | symmetric or Hermitian positive definite | Cholesky \(L L^T\) or \(L L^H\) |
| `FORTSPARSE_SYM_INDEFINITE` | real symmetric, complex symmetric | pivoted \(L D L^T\) |
| `FORTSPARSE_SYM_HERMITIAN` | complex Hermitian indefinite | pivoted \(L D L^H\) |

Pass both triangles, or for a real symmetric matrix set `solver%options%triangle` to
`FORTSPARSE_TRIANGLE_LOWER` or `FORTSPARSE_TRIANGLE_UPPER` to pass one. A
nonpositive pivot under `FORTSPARSE_SYM_SPD` returns
`FORTSPARSE_NOT_POSITIVE_DEFINITE`. Details per class are in
[matrix classes](matrix-classes.html).

## Solver calls

| Call | Effect |
| --- | --- |
| `sparse_factor(solver, a, status)` | order, analyse and factor |
| `sparse_solve(solver, b, x, status)` | \(x = A^{-1} b\) |
| `sparse_solve_block(solver, b, x, status)` | all columns of `b(n, nrhs)` |
| `sparse_solve_op(solver, b, x, op, status)` | \(A^{-1}\), \(A^{-T}\) or \(A^{-H}\) for `op` = `FORTSPARSE_OP_NORMAL`, `_TRANSPOSE`, `_ADJOINT` |
| `sparse_refactor(solver, a, status)` | new values, same pattern: reuses the ordering and analysis |
| `sparse_factor_stats(solver, stats, status)` | factor entries, memory, threads, backward error |
| `sparse_solve_once(a, b, x, status)` | factor, solve and free in one call |
| `sparse_free(solver)` | release the factors, keep the backend |
| `sparse_destroy(solver)` | release the backend as well |

`solver%options%ordering` is `FORTSPARSE_ORDER_DEFAULT`, `_AMD`, `_ND` or
`_NATURAL`. Assignment `dst = src` copies a factored solver, after which both
are independent.

## Derivatives of the solution

For \(A x = b\) with \(A\) and \(b\) depending on parameters, the tangent and
adjoint of \(x\) follow from the retained factors:

\[
A \dot{x} = \dot{b} - \dot{A} x, \qquad
A^T \bar{b} = \bar{x}, \qquad
\bar{A}_{ij} = -\bar{b}_i x_j .
\]

```fortran
call sparse_solve_jvp(solver, a_dot, x, b_dot, x_dot, status)

call csc_transpose(a, at, status)
call sparse_factor(solver_t, at, status)
call sparse_solve_vjp(solver_t, a, x, x_bar, b_bar, a_values_bar, status)
```

`a_dot` has the pattern of `a`. `a_values_bar` holds \(\bar{A}_{ij}\) for the
stored entries of `a`. The calls differentiate the solve, not the assembly of
\(A\). The real calls work with every direct backend. Complex matrices use the
same calls with \(A^H \bar{b} = \bar{x}\) and \(\bar{A}_{ij} = -\bar{b}_i \overline{x_j}\).
