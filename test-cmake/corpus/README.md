# SuiteSparse Matrix Collection corpus

`corpus.tsv` lists real matrices of order 479 to 5005 from the
[SuiteSparse Matrix Collection](https://sparse.tamu.edu) with the SHA256 of
each extracted `.mtx` file. Ten are unsymmetric with a pattern far from
symmetric (zero diagonals, pivoting needed). Six are symmetric and not positive
definite: KKT and saddle-point systems, CFD and a power network.
`GHS_indef/laser` is singular, and SuperLU and UMFPACK refuse it as well.
MUMPS factors it and solves the consistent system $A x = b$.
The matrices stay out of the repository:

```sh
test-cmake/corpus/fetch_corpus.sh /path/to/corpus
cmake -S . -B build -DFORTSPARSE_CORPUS_DIR=/path/to/corpus
cmake --build build
ctest --test-dir build -L corpus
```

For each matrix, `test_fortsparse_corpus` solves $A x = b$ with
$b = A x_\mathrm{true}$ and iterative refinement and requires the normwise
backward error of the native solver

$$\eta = \frac{\lVert A x - b\rVert_\infty}{\lVert A\rVert_\infty \lVert x\rVert_\infty + \lVert b\rVert_\infty} \le 64\,\varepsilon .$$

It prints $\eta$ of the built external backends (SuperLU, UMFPACK, MUMPS)
next to it. For a symmetric
matrix it compares the inertia of the native $L D L^T$ factor with the signs
of the eigenvalues from LAPACK `DSYEV`. Eigenvalues within
$10\, n\, \varepsilon \lVert A\rVert_F$ of zero leave the comparison open. A
matrix marked `singular` must give `FORTSPARSE_SINGULAR` and an inertia that
is not reported as reliable.
