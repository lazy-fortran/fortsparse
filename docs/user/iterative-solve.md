---
title: Iterative solve
---

`pcg_solve` runs preconditioned conjugate gradients (PCG) on a symmetric
positive definite (SPD) matrix in compressed sparse row (CSR) storage. This
program compares three preconditioners on the 5-point Laplacian of a
\(40 \times 40\) grid and plots the relative residual
\(\lVert b - A x_k \rVert_2 / \lVert b \rVert_2\) after \(k\) iterations:

```fortran
{!example/iterative_solve.f90!}
```

```text
{!build/doc-media/iterative_solve.txt!}
```

![PCG convergence for three preconditioners](|media|/iterative_convergence.png)

## Parameters and results

| `pcg_params_t` component | Meaning | Default |
| --- | --- | --- |
| `preconditioner` | `PCG_NONE`, `PCG_JACOBI`, `PCG_IC0`, `PCG_AMG`, `PCG_AMS` | `PCG_JACOBI` |
| `rtol` | stop when \(\lVert b - A x \rVert_2 \le \mathrm{rtol}\,\lVert b \rVert_2\) | \(10^{-8}\) |
| `max_iterations` | iteration limit | 1000 |
| `amg` | [AMG](amg.html) parameters for `PCG_AMG` | |

`x` holds the initial guess on entry. `info%code` is

| Code | Condition |
| --- | --- |
| `FORTSPARSE_OK` | tolerance reached |
| `FORTSPARSE_NOT_CONVERGED` | iteration limit reached |
| `FORTSPARSE_NOT_POSITIVE_DEFINITE` | \(p^T A p \le 0\) or \(r^T z \le 0\), for example a singular system with \(b\) outside the range of \(A\) |

A positive semidefinite \(A\) is allowed when \(b\) lies in its range. The
null-space component of \(x\) is then that of the initial guess. IC(0) is the
incomplete Cholesky factorization on the pattern of the lower triangle. A
nonpositive pivot restarts it with the diagonal scaled by \(1 + s\), with
\(s\) doubling from \(10^{-3}\) (Manteuffel 1980).
`pcg_setup_csr(n, row_ptr, columns, values, params, handle, info)` takes raw
CSR arrays.

## H(curl) problems

For \(A = C^T M_2 C + \beta M\), a curl-curl operator with optional mass term,
`pcg_setup_ams(a, g, pi, params, handle, info, mass)` sets up the
auxiliary-space Maxwell solver (AMS, Hiptmair and Xu 2007, Kolev and
Vassilevski 2009). Its inputs are the discrete gradient \(G\)
(\(n_1 \times n_0\)) and the nodal interpolation \(\Pi\)
(\(n_1 \times 3 n_0\), \(x\), \(y\), \(z\) blocks). Each cycle smooths with
l1-Jacobi on \(A\) and corrects in the spaces of \(G\) and \(\Pi\) with AMG.
With `mass` \(= M\) and `params%ams%beta` \(= \beta\) the nodal blocks are the
vector Laplacians \(G^T M G + \beta\, \Pi_d^T M \Pi_d\). Without `mass` they are
\(\Pi_d^T A \Pi_d\), on which AMG converges more slowly.

Iterations to \(10^{-8}\) on spline curl-curl matrices (degree 2, two Fourier
modes, three refinement levels, \(n\) = 740 / 1980 / 6260 on the torus and
660 / 1700 / 5220 on the ring torus):

| Case | Preconditioner | \(A + 10^{-2} M\) | \(A\), \(b = A x\) |
| --- | --- | --- | --- |
| torus | Jacobi | 593 / 963 / 1528 | 59 / 81 / 116 |
| torus | IC(0) | 249 / 394 / 624 | 21 / 28 / 43 |
| torus | AMS with `mass` | 19 / 22 / 26 | 16 / 17 / 21 |
| ring torus | Jacobi | 653 / 1093 / 1960 | 107 / 160 / 230 |
| ring torus | IC(0) | 154 / 369 / 728 | 21 / 42 / 71 |
| ring torus | AMS with `mass` | 36 / 41 / 47 | 24 / 27 / 30 |

AMS used the multiplicative cycle (`AMS_MULTIPLICATIVE`) with two smoothing
sweeps. `ams_setup_csr` and `ams_apply` give the preconditioner alone.

## Other preconditioners

[ILUTP](ilutp.html) is an incomplete LU factorization for nonsymmetric
matrices, for use with a Krylov method such as GMRES.
