---
title: Bounded AMD
---

Under a positive host cap or `MEMORY_LOW`, and whenever `DEFAULT` selects AMD,
the native factors order with `fsparse_native_amd_bounded`. It runs the
project-owned AMD port (`src/native/fortsparse_amd.f90`, permutations equal to
SuiteSparse `amd_order`) in a caller-owned arena and allocates nothing.
It serves general LU, real SPD and complex HPD Cholesky and the symmetric
indefinite factors.

## Workspace

For canonical one-based CSC let \(K\) be the number of stored off-diagonal
entries and \(m\) the number of directed off-diagonal entries of the
structural union \(A + A^T\). A size query counts \(m\) without allocating in
\(O(K \log d_{\max})\). The caller then provides 32-bit arrays:

| Arrays | Entries |
| --- | --- |
| AMD vectors | \(7n\) |
| adjacency and compression space | \(\ell\) |
| permutation and inverse | \(2n\) |

so the arena takes \(4(7n + \ell)\) bytes and the outputs \(8n\) bytes, with

\[
\ell = \begin{cases} m + \lfloor m/5 \rfloor + n & \text{default (elbow room of SuiteSparse)} \\ m + n & \texttt{MEMORY\_LOW} \end{cases}
\]

Arena and outputs are charged before allocation, together with old factors,
user vectors and the refinement reservation. For general LU the arena and the
inverse are released after ordering, and the \(4n\) permutation stays charged
through the factorization. A same-pattern refactor reuses the order without
calling AMD.

## Real SPD

With \(n\) columns, \(m\) stored entries and \(L\) structural factor entries
(32-bit indices, 64-bit values):

| Lifetime | Bytes |
| --- | ---: |
| permutation and inverse, retained | \(8n\) |
| AMD arena, temporary | as above |
| original and ordered CSC, source map | \(20m + 8n + 8\) |
| permutation cursor, temporary | \(4n\) |
| elimination tree, pointers, counts and work vectors | \(32n + 4\) |
| row indices of \(L\), temporary | \(4L\) |
| values of \(L\) | \(8L\) |
| column-count scratch for \(n \ge 4096\), temporary | \(4(5n + 2 + (n + 1)(\lfloor \log_2 n \rfloor + 1)) + 8(n + 1)\) |

The compact factorization retains \(12L + 20m + 48n + 12\) bytes before
refinement and user vectors. Refinement adds \(12m + 20n + 4\) bytes, reserved
before ordering. The blocked factorization charges its panels while the
analysis arrays are live and releases \(4L + 24n + 4\) and then \(12m\) bytes
after setup. Nested dissection and CUDA are not supported on this path.

## Tests

- The graph passed to AMD is compared with a dense Boolean \(A + A^T\) for
  asymmetric, diagonal-only, empty and isolated-vertex patterns.
- `test_native_order_amd_reference` compares permutations with SuiteSparse
  `amd_order` where it is installed.
- Allocation tracing compares the reported payload with the actual
  allocations, injects a failure at every allocation and checks caps at the
  exact size and one byte below.
- Real and complex manufactured solutions with normal, transpose and adjoint
  solves and eight right-hand sides cover refusal, recovery, reuse and
  refinement.
