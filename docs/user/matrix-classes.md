---
title: Matrix classes
---

`FORTSPARSE_BACKEND_NATIVE` chooses the factorization from the value type and
`solver%options%symmetry`:

| Class | `symmetry` | Factorization | Under a host cap, `FORTSPARSE_MEMORY_LOW` or `NATIVE_REFERENCE` |
| --- | --- | --- | --- |
| Real SPD | `SYM_SPD` | supernodal Cholesky, OpenMP | simplicial Cholesky |
| Real general | `SYM_GENERAL` | row-scaled threshold-pivoted LU, serial, or [supernodal LU](#supernodal-lu) on request | same |
| Complex general | `SYM_GENERAL` | as real general | same |
| Complex Hermitian positive definite (HPD) | `SYM_SPD` | supernodal Cholesky of the real embedding | simplicial complex Cholesky |
| Real symmetric indefinite | `SYM_INDEFINITE` or `SYM_HERMITIAN` | [multifrontal \(L D L^T\)](#multifrontal-ldlt) | [scalar \(L D L^T\)](#scalar-ldlt) |
| Complex Hermitian indefinite | `SYM_HERMITIAN` | multifrontal \(L D L^T\) of the real embedding | scalar \(L D L^H\) |
| Complex symmetric, \(A = A^T\) | `SYM_INDEFINITE` | scalar \(L D L^T\) | same |

The real embedding of a complex Hermitian \(A = A_r + i A_i\) is

\[
E = \begin{pmatrix} A_r & -A_i \\ A_i & A_r \end{pmatrix}
\]

with interleaved unknowns. Every eigenvalue of \(A\) appears twice in \(E\), so
the reported inertia is half that of \(E\). Statistics name these families
`HPD_EMBEDDED` and `LDLH_EMBEDDED`.

Symmetric and Hermitian classes require exact symmetry of the stored values
and return `FORTSPARSE_INVALID_MATRIX` otherwise.
[Symmetric normalization](#symmetric-normalization) makes a nearly symmetric
matrix exactly symmetric.

## Orderings

| `ordering` | Result |
| --- | --- |
| `FORTSPARSE_ORDER_DEFAULT` | AMD for \(n \ge 4096\) with an entry more than 12 positions from the diagonal, natural order otherwise or when the pattern fills its own envelope (dense bands, block-tridiagonal) |
| `FORTSPARSE_ORDER_AMD` | approximate minimum degree on \(A + A^T\) |
| `FORTSPARSE_ORDER_ND` | nested dissection on \(A + A^T\) |
| `FORTSPARSE_ORDER_NATURAL` | input order |

The multifrontal \(L D L^T\) orders `DEFAULT` with AMD. `NATIVE_REFERENCE`
keeps natural order and rejects explicit orderings.
`ordering_used` in the statistics reports the ordering applied.

AMD is a port of SuiteSparse AMD (Amestoy, Davis and Duff 1996) and returns
the permutations of `amd_order`. Nested dissection is a port of METIS 5.2.1
`METIS_NodeND` with default options and seed 0, including the random numbers,
sorts and priority queue of GKlib with glibc `rand`. It returns the orderings
of METIS on Linux on every platform, in the same run time to a few percent on
grid and random graphs of \(10^3\) to \(2 \times 10^5\) vertices. Neither needs
an external library.

AMD under a host cap or `MEMORY_LOW` runs in caller workspace with accounted
memory ([bounded AMD](../developer/amd-bounded.html)). Nested dissection is not
accounted: it reports an unknown peak (\(-1\)) and fails before ordering under a
host cap or `MEMORY_LOW`.

## Multifrontal LDLT

The real symmetric indefinite factorization \(P^T A P = L D L^T\) is
multifrontal (Duff and Reid 1983). Each supernode owns a dense front of its
fully summed variables, including those delayed by its children, and the rows
of its structure. Children's contribution blocks are added into the parent
front. \(A\) is first scaled to \(S A S\) with powers of two that bring every
column maximum to about one, because the pivot test compares entries of
different rows. The scaling is exact and keeps the inertia. With \(u = 0.01\), a fully summed variable \(k\) is accepted

- as a 1 x 1 pivot if \(\lvert a_{kk}\rvert \ge u \max_i \lvert a_{ik}\rvert\)
  over the remaining rows of the front, or
- as a 2 x 2 pivot with the largest fully summed entry \(r\) of its column if
  \(u\, \lvert P^{-1}\rvert\, (\max_i \lvert a_{ik}\rvert, \max_i \lvert a_{ir}\rvert)^T \le (1, 1)^T\).

Variables that fail move to the parent front as delayed pivots. At a root the
unrestricted Bunch-Kaufman choice is taken, so a pivot always exists. Pivots
are sought in windows of 32 columns, and the rest of the front is updated by
BLAS-3 after each window.

A variable whose diagonal fails the pivot test is paired with its largest
unmatched neighbour before ordering, and the pair is one vertex of the ordered
graph (compressed ordering, Duff and Pralet 2005). A saddle-point constraint
row thus meets its partner in the same front. Fundamental supernodes are
amalgamated with the CHOLMOD rules. `sparse_refactor` with the same pattern
reuses ordering and symbolic structure and chooses pivots afresh.

Statistics report `native_factor_family = 'LDLT_MULTIFRONT'`, `factor_nnz`,
`symbolic_nnz`, `block_pivot_swaps` (2 x 2 pivots) and the retained factor as
`host_current_bytes`. The AMD and BLAS workspaces are not accounted, so
`host_peak_bytes` is unknown and no strict cap applies.

## Scalar LDLT

Under a host cap, `MEMORY_LOW` or `NATIVE_REFERENCE`, symmetric indefinite
matrices use a sparse Bunch-Kaufman elimination with fully accounted memory.
With \(u = 0.1\), vertex \(k\) is a 1 x 1 pivot if
\(\lvert a_{kk}\rvert \ge u \max_i \lvert a_{ik}\rvert\), or a 2 x 2 pivot with
its elimination-tree parent \(p\) if every multiplier stays below \(1/u\).
Otherwise \(k\) is delayed to just after \(p\). A vertex that returns before any
elimination takes the unrestricted Bunch-Kaufman pivot. Natural order uses
unrestricted Bunch-Kaufman with position swaps. OpenMP workers merge disjoint
Schur rows (`ldlt_active_threads`) with a charged workspace of
\(4n + 12 n \cdot \mathrm{threads}\) bytes.

## LU pivoting

`options%pivot_tolerance` \(\tau \in [0, 1]\) keeps the preferred (diagonal or
matched) row while its row-scaled magnitude is at least \(\tau\) times the
column maximum. A negative value selects 1.0 (largest row after scaling)
without refinement and 0.01 with `solver%refine = .true.`. Statistics report
the value used as `effective_pivot_tolerance`. A refactor chooses pivots anew.

With \(\tau = 0.01\) and refinement, 18 general Harwell-Boeing matrices with
natural and AMD orderings reached componentwise backward errors of at most
\(4.5 \times 10^{-16}\), except `fs_760_3` with AMD at \(1.4\)-\(2 \times
10^{-12}\). Without refinement a threshold below 1 can lose normwise accuracy
(`gre_1107` with AMD: \(3.6 \times 10^{-16}\) to \(1.7 \times 10^{-14}\)), so
the unrefined default stays 1.0.

[Structural matching](matching.html) supplies a nonzero preferred diagonal
for general LU without changing \(A\).

## Supernodal LU

`options%lu_method = FORTSPARSE_LU_SUPERNODAL` selects a static-structure
supernodal LU for real or complex general matrices on the CPU. The default is
`FORTSPARSE_LU_SCALAR`, and `FORTSPARSE_LU_AUTO` currently behaves as
`SCALAR`. Statistics report `native_factor_family = 'LU_SUPERNODAL'` or
`'LU_SUPERNODAL_Z'`.

| Phase | Method |
| --- | --- |
| Analysis | maximum-product matching with dual scaling, AMD or ND on the matched symmetrized pattern (ND by default without a cap), postorder, supernode partition. A real matrix whose symmetric part is definite by diagonal dominance keeps its diagonal instead of the matching |
| Factor | left-looking panels, partial pivoting within each supernode diagonal block, pivots below `pivot_perturbation` \(\cdot \lVert \tilde{A} \rVert_\infty\) (default \(10^{-13}\)) replaced by that threshold with the pivot's sign |
| Threads | one OpenMP task per elimination-subtree group, one thread below \(10^6\) flops, reduced under a host cap, one under `MEMORY_LOW` |
| Check | non-finite entries, more than \(\max(0, n/1000)\) perturbed pivots or growth above \(1/(64\sqrt{\varepsilon})\) fall back to scalar LU. With `verify_factor` (default) or after perturbations, one solve is refined against \(A\) to backward error \(32\varepsilon\), or the factorization falls back |
| Refactor | same pattern reuses matching, scaling, order and panels |

A drift \(S = -S^T\) of any sign with weak diffusion \(T\), \(A = \pm(T + S)\), is
such a matrix. Its LU grows like \(S^T T^{-1} S\) without exchanges, while a
matching on the entries of \(S\) can grow exponentially with the grid. The
diagonal is kept when \(2|a_{jj}| \ge \sum_{i \ne j} |a_{ij} + a_{ji}|\) in every
column and \(|a_{ij}|/\sqrt{|a_{ii} a_{jj}|}\) stays below the growth limit of the
check. `MEMORY_LOW` and a host cap always use the matching.

A fallback returns `FORTSPARSE_OK` with `lu_fallback = .true.` and the reason
in `lu_fallback_reason`. Statistics report `perturbed_pivots`,
`block_pivot_swaps`, `pivot_growth`, `min_pivot` and `scaling_log10_range`.
Symmetric classes, `NATIVE_REFERENCE` and devices are not supported. BLAS
calls inside tasks use the BLAS library's threading. With an OpenMP BLAS of
another runtime set `OMP_NUM_THREADS=1` or `OPENBLAS_NUM_THREADS=1` for the
BLAS to avoid oversubscription.

## Sylvester inertia

```fortran
call sparse_inertia(solver, n_negative, n_zero, n_positive, reliability, status)
```

returns the inertia of the last native symmetric or Hermitian factorization
from its pivots: the sign of each 1 x 1 pivot and of both eigenvalues of each
2 x 2 block. By Sylvester's law this is the inertia of the matrix that was
factored. For a pencil \(K - \sigma M\) with SPD \(M\), `n_negative` counts the
generalized eigenvalues below \(\sigma\). A same-pattern `sparse_refactor`
reuses the analysis across shifts.

| `reliability` | Condition |
| --- | --- |
| `FORTSPARSE_INERTIA_RELIABLE` | every nonzero pivot eigenvalue exceeds \(n \varepsilon g_k\), \(g_k\) the largest input or Schur-complement entry of its row |
| `FORTSPARSE_INERTIA_UNCERTAIN` | some do not, counted in `inertia_uncertain` |
| `FORTSPARSE_INERTIA_SINGULAR` | an exactly zero pivot column, factorization returns `FORTSPARSE_SINGULAR` |
| `FORTSPARSE_INERTIA_UNAVAILABLE` | LU, complex symmetric \(L D L^T\) and external backends |

The threshold is a backward-error heuristic. A reliable count belongs to the
factored floating-point matrix and equals that of \(A\) when the eigenvalues of
\(A\) are farther from zero than the backward error. Cholesky reports
\((0, 0, n)\).

## Transpose and adjoint solves

```fortran
call sparse_solve_op(solver, b, x, FORTSPARSE_OP_TRANSPOSE, status)
call sparse_solve_block_op(solver, b, x, FORTSPARSE_OP_ADJOINT, status)
```

The retained factors solve with \(A\), \(A^T\) or \(A^H\). SuperLU, MUMPS and
UMFPACK support these operations as well. `sparse_solve_vjp(...,
use_primal_factors = .true.)` uses them for the adjoint instead of a separate
factorization of \(A^T\).

## Symmetric normalization

```fortran
call csc_normalize_symmetric_raw(n, col_ptr, row_idx, values, rtol, &
    max_entry_correction, status)
```

copies the lower triangle into the upper one when every pair of reflected
entries differs by at most `rtol` \(\cdot \max \lvert a_{ij} \rvert\). It checks
the storage and every reflected entry first and changes nothing on rejection.
`max_entry_correction` bounds the largest change. A tolerance does not show
that the underlying operator is self-adjoint.

## Copying a solver

`sparse_copy(dst, src, status)` and the assignment `dst = src` copy native
CPU factors into storage owned by `dst`, after which both can be solved,
refactored or freed independently. The copy is charged to `dst`'s host memory
limit. Factors of SuperLU, UMFPACK, MUMPS and CUDA are not copied: `dst` is left
unfactored with `FORTSPARSE_NOT_FACTORED`. Assignment cannot return a status,
so use `sparse_copy` when the outcome matters. A derived type containing a
`sparse_solver_t` component must copy that component explicitly, because
intrinsic assignment of the container can alias the factors.

Self-assignment `a = a` is safe only with a compiler that passes
`test_fortsparse_compiler_self_assignment`. GNU Fortran 11 to 15.3 fail it:
they finalize a copy of the backend after the assignment, which would release
C handles that the live solver still holds. GNU Fortran 16.2, LLVM Flang 23,
Intel ifx and NVIDIA nvfortran 26.11 pass. On a failing compiler a runtime
guard in the assignment stops the program at `a = a`.
