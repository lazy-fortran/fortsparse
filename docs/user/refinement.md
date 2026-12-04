---
title: Refinement
---

With `solver%refine = .true.` set before `sparse_factor` or `sparse_refactor`,
the native CPU solvers keep a copy of \(A\) and refine every solution against
it. This covers real SPD Cholesky, real and complex LU, complex HPD Cholesky
and the real and complex \(L D L^T\) and \(L D L^H\) factors.

```fortran
solver%refine = .true.
call sparse_factor(solver, a, status)
call sparse_solve(solver, b, x, status)
call sparse_factor_stats(solver, stats, status)
print *, stats%refinement_steps, stats%backward_error
```

## Criterion

For \(\mathrm{op}(A) \in \{A, A^T, A^H\}\), residual \(r = b - \mathrm{op}(A)
x\) and machine epsilon \(\varepsilon\), a solution is accepted when the
normwise backward error

\[
\eta = \frac{\lVert r \rVert_\infty}{\lVert \mathrm{op}(A) \rVert_\infty \lVert x \rVert_\infty + \lVert b \rVert_\infty} \le 32\,\varepsilon .
\]

At most three corrections \(x \leftarrow x + \mathrm{op}(A)^{-1} r\) use the
retained factors. Except for real SPD, each iterate also gets the componentwise
(Oettli-Prager) backward error

\[
\omega = \max_i \frac{\lvert r_i \rvert}{(\lvert \mathrm{op}(A) \rvert \lvert x \rvert + \lvert b \rvert)_i},
\]

with the safeguard of LAPACK `xGERFS` for tiny denominators. Corrections
continue while \(\eta > 32\varepsilon\), or while \(\omega > \varepsilon\) and
\(\omega\) at least halved in the last step. Acceptance uses \(\eta\) alone.

A solution that misses the criterion after three corrections, or has
non-finite entries, returns `FORTSPARSE_SINGULAR` with a refinement message.
This does not prove that \(A\) is singular. Refinement controls the backward
error. It gives no forward-error bound.

| Statistic | Meaning |
| --- | --- |
| `refinement_steps` | corrections of the last solve, maximum over a block |
| `backward_error` | final \(\eta\), maximum over a block |
| `componentwise_backward_error` | final \(\omega\), not for real SPD |

\(-1\) means unavailable, for example without refinement.

## Memory

Refinement retains the canonical CSC copy of \(A\) and two vectors of length
\(n\), for 4-byte indices

\[
4 (n + 1 + \mathrm{nnz}) + v (\mathrm{nnz} + 2n) \text{ bytes}, \qquad v = 8 \text{ (real) or } 16 \text{ (complex)},
\]

plus \(8n\) bytes for \(\omega\) except for real SPD. This amount is reserved
against the host cap before factorization, so factor growth cannot take it.
Solves allocate nothing. Changes to the caller's matrix after factorization do
not affect the check.

Real SPD refinement uses natural order or explicit AMD on the simplicial and
blocked Cholesky. `FORTSPARSE_ORDER_DEFAULT` selects natural order when
refinement is on. Nested dissection and CUDA return
`FORTSPARSE_BACKEND_UNAVAILABLE`.

With refinement, the default LU pivot threshold is 0.01 instead of 1.0
([LU pivoting](matrix-classes.html#lu-pivoting)).
