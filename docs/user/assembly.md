---
title: Assembly
---

`csc_from_triplet` builds a compressed sparse column (CSC) matrix from
coordinate triplets \((i_k, j_k, v_k)\). Indices are one-based. Entries with
the same \((i, j)\) are summed, so element contributions can be passed as they
are generated. This program assembles the graph Laplacian of an
\(8 \times 8\) grid plus the identity from 2 x 2 edge blocks:

```fortran
{!example/assembly.f90!}
```

```text
{!build/doc-media/assembly.txt!}
```

![Stored entries of the assembled matrix](|media|/assembly_pattern.png)

Rows of the Laplacian sum to zero, so \(A \mathbf{1} = \mathbf{1}\) checks that
the duplicates were summed.

## Storage

`csc_t` holds real and `csc_z_t` complex double-precision values:

| Component | Size | Content |
| --- | --- | --- |
| `nrow`, `ncol`, `nnz` | | dimensions and number of stored entries |
| `col_ptr` | `ncol + 1` | entries of column \(j\) are `col_ptr(j):col_ptr(j+1)-1` |
| `row_idx` | `nnz` | row indices, increasing within each column |
| `val` | `nnz` | values |

Symmetric and Hermitian solvers expect both triangles unless
`solver%options%triangle` names one (see [direct solve](direct-solve.html#matrix-class)).

## Repeated assembly

When the coordinates stay fixed and only the values change, build a
`csc_triplet_plan_t` once with `csc_triplet_plan_build` and call
`csc_triplet_plan_apply` with values in the original triplet order. The plan
keeps the summation order of each duplicate. Rebuild it when the dimensions,
the coordinates or their order change.

## Other operations

| Call | Result |
| --- | --- |
| `csc_matvec(a, x)` | \(A x\) |
| `csc_transpose(a, at, status)` | \(A^T\) |
| `csc_conjugate_transpose(a, ah, status)` | \(A^H\) |
| `csc_matmul(a, b, c, status)` | \(A B\) |
| `csc_is_valid(a)` | structural check of a hand-built matrix |

Iterative solvers and AMG take compressed sparse row (CSR) storage, `csr_t`,
with the same conventions per row (see [iterative solve](iterative-solve.html)).
