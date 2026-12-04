---
title: AMG
---

Smoothed-aggregation algebraic multigrid (AMG) for symmetric positive definite
(SPD) matrices in compressed sparse row (CSR) storage, used as a
preconditioner. [Iterative solve](iterative-solve.html) shows it inside
conjugate gradients.

```fortran
use fortsparse, only: csr_t, amg_params_t, amg_handle_t, fortsparse_status_t, &
    amg_setup, amg_apply, amg_destroy
type(amg_params_t) :: params
type(amg_handle_t) :: handle
type(fortsparse_status_t) :: info

call amg_setup(a, params, handle, info)   ! a: type(csr_t)
call amg_apply(handle, r, z, info)        ! z = M^{-1} r, one cycle from zero
call amg_destroy(handle)
```

`amg_setup_csr(n, row_ptr, columns, values, params, handle, info)` takes raw
CSR arrays. The matrix is one-based with both triangles, strictly increasing
columns per row and a positive stored diagonal. Setup checks storage, finite
values, symmetry and the diagonal. It does not prove that \(A\) is SPD, and a
singular Neumann problem needs constraints first. A handle owns its workspace,
so concurrent applications need separate handles.

## Hierarchy

| Step | Rule | Parameter (default) |
| --- | --- | --- |
| Strong edge | \(\lvert a_{ij}\rvert / \sqrt{a_{ii} a_{jj}} \ge \theta\) | `strength_threshold` (0.02) |
| Aggregates | greedy seeds over strong neighbours, leftovers attached | |
| Tentative prolongator \(T\) | orthonormalised near-nullspace modes \(B\) per aggregate | `near_nullspace(n, k)` (constant vector) |
| Prolongator | \(P = (I - \omega D^{-1} A) T\), \(\omega = \omega_0 / \max_i \sum_j \lvert a_{ij}\rvert / a_{ii}\) | `prolongator_damping` \(\omega_0\) (4/3) |
| Coarse operator | \(A_c = P^T A P\), symmetrised | |
| Stop | 64 rows, 20 levels or no reduction | `coarse_size`, `max_levels` |
| Coarsest solve | native \(L D L^T\) | |

The cycle is a V-cycle (`cycle = 1`) or W-cycle (`cycle = 2`) with the same
smoother before and after the coarse correction, so it is symmetric and fits
PCG. The smoother defaults to two Chebyshev steps on the interval
\([\lambda_{\max}/20, \lambda_{\max}]\) (`smoother`, `smoothing_steps`,
`chebyshev_ratio`). `memory_limit_bytes` other than zero returns
`FORTSPARSE_RESOURCE_LIMIT`, because a capped hierarchy is not implemented.

## Smoothers

```fortran
call smoother_setup(a, SMOOTHER_CHEBYSHEV, smoother, info, degree, ratio)
call smoother_apply(a, smoother, b, x, info)   ! updates x
call smoother_destroy(smoother)
```

| Method | Update |
| --- | --- |
| `SMOOTHER_L1_JACOBI` | \(x \leftarrow x + D_1^{-1}(b - A x)\), \(D_1 = \mathrm{diag}(\sum_j \lvert a_{ij}\rvert)\) |
| `SMOOTHER_CHEBYSHEV` | Chebyshev polynomial in \(D^{-1} A\) on \([\lambda/\mathrm{ratio}, \lambda]\), \(\lambda\) a Gershgorin bound |

The matrix must not change between setup and apply.

Convergence and timing on Poisson-type model problems are recorded in
[bench/AMG_RESULTS.md](https://github.com/lazy-fortran/fortsparse/blob/main/bench/AMG_RESULTS.md).
