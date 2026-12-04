---
title: LU solve accumulation
---

The triangular solves of the native general LU sum their updates with Kahan
compensation. For a component with running value \(s\), correction \(c\) and
incoming update \(t\), each update is

\[
\begin{aligned}
y &= t - c, \\
s' &= s + y, \\
c &= (s' - s) - y, \\
s &= s' ,
\end{aligned}
\tag{1}
\]

evaluated in this order in floating point. A finished component uses
\(s - c\) for its division or scatter. Complex values are compensated per
real and imaginary part. Normal, transpose and adjoint solves use the same
stages. Factorization, pivoting and refinement are unchanged.

The stages are generated from `gen/gen_lu.f90` and
`gen/lu_compensated_schedule.f90.inc` with FortSym, each addition, subtraction
and product separately and without common-subexpression elimination.
Simplifying (1) over the reals would give \(c = 0\) and remove the
compensation, so the generated code is compiled without reassociation and
floating-point contraction.

Each factorization reserves one correction vector, \(8n\) bytes real or
\(16n\) complex, charged to the host cap. Solves allocate nothing.

The regression test solves an arrow matrix with 64 unit contributions and one
of \(10^{16}\), whose small first solution component the uncompensated
scatter lost, for real and complex normal, transpose and adjoint block solves.
