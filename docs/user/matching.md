---
title: Structural matching
---

```fortran
solver%options%structural_matching = .true.
call sparse_factor(solver, a, status)   ! native general LU, real or complex
```

A maximum-cardinality bipartite matching between columns and rows of \(A\),
ignoring stored zeros, gives each column a preferred pivot row. LU then
prefers that row, which helps matrices with zeros on the diagonal. The usual
pivot threshold still applies, so a matched row is not accepted on structure
alone. The values of \(A\) are not changed, and all solves and derivatives
refer to the original \(A x = b\).

| Input | Result |
| --- | --- |
| perfect matching exists | factorization with the matched row preference |
| no perfect matching (Hall's condition fails) | `FORTSPARSE_SINGULAR` |
| non-finite or non-canonical | `FORTSPARSE_INVALID_MATRIX` |
| other matrix class, device or external backend | `FORTSPARSE_BACKEND_UNAVAILABLE` |

A perfect matching does not prove numerical nonsingularity.

The algorithm is Hopcroft-Karp (SIAM J. Comput. 2(4), 1973,
[doi:10.1137/0202019](https://doi.org/10.1137/0202019)) with an iterative
depth-first search, deterministic in column order. With AMD or ND the ordering
is computed on the matched graph \(P A\). Every factorization and refactor
recomputes the matching, because a value that became zero can invalidate it.

Memory for 4-byte indices: \(28 n\) bytes during analysis, plus \(4\,\mathrm{nnz}\)
bytes with AMD or ND, and \(4 n\) bytes during numerical factorization. All are
charged to the host cap.

The supernodal LU uses a weighted matching instead
([supernodal LU](matrix-classes.html#supernodal-lu)).
