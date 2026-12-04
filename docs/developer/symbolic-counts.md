---
title: Column counts
---

`native_symbolic_counts(n, col_ptr, row_idx, parent, count, status)` computes
the elimination tree and the off-diagonal column counts of the Cholesky factor
\(L\) of a symmetric pattern without forming the filled pattern. The input is
a canonical one-based full symmetric CSC pattern in the chosen order. Roots
have `parent = 0`, every other parent has a larger index, and counts exclude
the diagonal.

## Method

For column \(j\) let \(S_j = \{ i < j : a_{ij} \ne 0 \}\). Every \(i \in S_j\)
is a descendant of \(j\) in the elimination tree, and row \(j\) of \(L\) has an
entry in column \(v\) exactly for the vertices \(v \ne j\) on the union of tree
paths from \(S_j\) to \(j\). With \(S_j = \{s_1, \dots, s_r\}\) sorted by depth-first
preorder and \(\mathrm{lca}\) the lowest common ancestor, set

\[
\delta = \sum_{k=1}^{r} e_{s_k} - \sum_{k=1}^{r-1} e_{\mathrm{lca}(s_k, s_{k+1})} - [r > 0]\, e_j
\tag{1}
\]

and sum \(\delta\) over each subtree. A descendant \(v\) of \(j\) whose subtree
contains \(q > 0\) of the \(s_k\) contains exactly \(q - 1\) of the adjacent
LCAs, because its subtree is one preorder interval:

\[
\sum_{u \in T(v)} \delta_u = q - (q - 1) = 1 .
\tag{2}
\]

A subtree without any \(s_k\) sums to 0, and at \(j\) and its ancestors the
subtraction at \(j\) cancels the net 1. Summing (1) over all \(j\) and
accumulating from children to parents in increasing index order gives the
column counts.

## Cost

Iterative depth-first search, heapsort of each \(S_j\), binary-lifting LCA and
64-bit differences take \(O(\mathrm{nnz}(A) \log n + n \log n)\) time and
\(O(n \log n)\) temporary storage, independent of \(\mathrm{nnz}(L)\). The
backend uses it for reordered matrices with at least 4096 columns.

## Test

`test_native_symbolic_counts` compares parents and counts with dense Boolean
elimination for all graphs up to five vertices and for paths, cliques, stars,
ladders, disconnected blocks and random graphs in several orders:

```sh
cmake -S test-cmake/native_symbolic -B build/symbolic-check -G Ninja \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_Fortran_FLAGS='-Wall -Wextra -fcheck=all -fbacktrace'
cmake --build build/symbolic-check -j 2
ctest --test-dir build/symbolic-check -R '^test_native_symbolic_counts$' \
  --output-on-failure
```
