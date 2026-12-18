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

## Differentiable solve on the GPU

With `FORTSPARSE_ENABLE_NATIVE_CUDA`, `include/fortsparse_spd_solve_op.h`
gives the real SPD solve on CUDA device memory as an operation in the form
of [fortad](https://github.com/lazy-fortran/fortad)'s `fortad.op.v2`. JAX,
PyTorch and NVIDIA Warp then call it through fortad's Python package without
copies to the host. \(A\) is its lower triangle in zero-based CSC form, so
the stored value \(v_k\) of an off-diagonal entry \((i, j)\) is both
\(A_{ij}\) and \(A_{ji}\):

\[
\dot{x} = A^{-1}(\dot{b} - \dot{A} x), \qquad
\bar{b} = A^{-1}\bar{x}, \qquad
\bar{v}_k = -(\bar{b}_i x_j + \bar{b}_j x_i)\ (i \ne j), \quad
\bar{v}_k = -\bar{b}_i x_i\ (i = j).
\]

The ordering and analysis of the pattern are done once, on the host, in a
plan. Each call scatters the values on the device, factors and solves:

The CUDA build makes the loadable library `libfortsparse_spd_solve_op.so`.
With `-DFORTSPARSE_XLA_FFI_INCLUDE_DIR=$(python -c 'import jax.ffi;
print(jax.ffi.include_dir())')` it also holds the XLA FFI handlers through
which JAX calls the operation:

```python
import ctypes, fortad, fortad.jax, fortad.warp
path = "libfortsparse_spd_solve_op.so"
lib = ctypes.CDLL(path)
plan = ctypes.c_int64()
lib.fortsparse_spd_plan_create(n, nnz, col_ptr_ptr, row_idx_ptr, 0,
                               ctypes.byref(plan), message, 256)
op = fortad.load(path).op("fortsparse_spd_solve")
x = fortad.warp.function(op)(values, b, plan=plan.value)   # wp.array on cuda:0
g = jax.grad(lambda v: jnp.sum(w*fortad.jax.function(op)(v, b, plan=plan.value)))(v)
lib.fortsparse_spd_plan_destroy(plan.value)
```

A call is ordered after the work on the caller's stream and returns once
the factorization has finished, since a nonpositive pivot is its status 3.
Wrong extents or arrays on another device give 1, CUDA failures 5. One plan serves one call at a time. Repeated calls give the same
bits.

## Plain-argument solve for C, Python and fortad

`fortsparse_csc_solve` and its derivatives take plain arrays instead of
fortsparse types, a square \(A\) in 1-based CSC form:

```fortran
use fortsparse_csc_rule, only: fortsparse_csc_solve, &
    fortsparse_csc_solve_tangent, fortsparse_csc_solve_adjoint
info = 0
call fortsparse_csc_solve(n, nnz, col_ptr, row_idx, val, b, x, info)
call fortsparse_csc_solve_tangent(n, nnz, col_ptr, row_idx, val, x, val_d, b_d, x_d, info)
call fortsparse_csc_solve_adjoint(n, nnz, col_ptr, row_idx, val, x, x_b, val_b, b_b, info)
```

Each call factors \(A\) and keeps no state. The adjoint adds \(\bar{b}\) and
the stored \(\bar{A}_{ij}\) to `b_b` and `val_b`, and its transposed solve
reuses the factors of \(A\). `info` is the status, Go style: the caller sets
it to 0, a call entered with a failure returns at once, and a failing call
sets the fortad code 1 (invalid matrix), 3 (singular) or 5 (internal) and
NaN outputs. The routines are external, so code generated by
[fortad](https://github.com/lazy-fortran/fortad) can call them through this
call rule:

```text
fortsparse_csc_solve:in,in,in,in,in,in,out,inout:call fortsparse_csc_solve_tangent($1, $2, $3, $4, $5, $7, $5d, $6d, $7d, $8)|call fortsparse_csc_solve_adjoint($1, $2, $3, $4, $5, $7, $7b, $5b, $6b, $8)
```

The intents name what each argument is to the call, so fortad can also
differentiate the call inside a loop, for example a solve in every time step.
With it, `fortad op` turns a subroutine that assembles \(A\) and calls
`fortsparse_csc_solve` into an operation that JAX, PyTorch and NVIDIA Warp
differentiate through the solve's equations, not through the factorization.
