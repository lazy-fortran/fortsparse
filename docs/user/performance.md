---
title: Performance
---

Wall time of `sparse_solve_once` (factor, one solve, free) for SuperLU and
MUMPS on finite-element matrices. The last column is one solve with retained
factors. These measurements set the `FORTSPARSE_BACKEND_AUTO` threshold of
40000 stored entries.

| Kind | Matrix |
| --- | --- |
| `p1`, `p2`, `p3` | 2D Lagrange stiffness of degree 1, 2, 3, SPD |
| `hcurl` | complex edge plus nodal unknowns, indefinite |
| `blk3` | degree 2, three coupled fields, nonsymmetric (LU) |
| `ideal` | as `blk3`, symmetric indefinite (\(L D L^T\)) |
| `tet1`, `tet3` | 3D linear tetrahedra, one field (SPD) and three fields (LU) |

Columns give the backend, threads (thr) and BLAS. Reference BLAS where no BLAS
is named.

| Kind | n | nnz | SuperLU | MUMPS 1 thr | MUMPS 8 thr | SuperLU, OpenBLAS | MUMPS 8 thr, OpenBLAS | solve SuperLU / MUMPS 8 thr |
| --- | --: | --: | --: | --: | --: | --: | --: | --: |
| p1 | 49 | 289 | 0.0636 ms | 0.0829 ms | 0.0955 ms | 0.0884 ms | 0.0983 ms | 0.001 / 0.0138 ms |
| p1 | 441 | 2921 | 0.459 ms | 0.503 ms | 0.522 ms | 0.502 ms | 0.558 ms | 0.0126 / 0.0758 ms |
| p1 | 3721 | 25561 | 6.18 ms | 4.78 ms | 4.66 ms | 6.08 ms | 4.32 ms | 0.153 / 0.546 ms |
| p1 | 40401 | 281201 | 170 ms | 98.8 ms | 75.6 ms | 129 ms | 45.9 ms | 5.12 / 3.76 ms |
| p1 | 361201 | 2523601 | 4.62 s | 2.08 s | 1.49 s | 2.99 s | 389 ms | 138 / 37.4 ms |
| p2 | 81 | 801 | 0.0862 ms | 0.123 ms | 0.138 ms | 0.112 ms | 0.172 ms | 0.00217 / 0.0186 ms |
| p2 | 625 | 6817 | 0.751 ms | 0.787 ms | 0.843 ms | 0.816 ms | 0.78 ms | 0.0197 / 0.107 ms |
| p2 | 6561 | 74241 | 12.5 ms | 10.2 ms | 12.8 ms | 12.7 ms | 9.68 ms | 0.334 / 0.768 ms |
| p2 | 58081 | 664321 | 283 ms | 250 ms | 165 ms | 205 ms | 66.4 ms | 7.83 / 5.88 ms |
| p3 | 100 | 1468 | 0.103 ms | 0.139 ms | 0.137 ms | 0.129 ms | 0.151 ms | 0.00301 / 0.019 ms |
| p3 | 625 | 10033 | 0.718 ms | 0.786 ms | 0.918 ms | 0.75 ms | 0.887 ms | 0.0239 / 0.104 ms |
| p3 | 5776 | 96376 | 11.2 ms | 9.83 ms | 11.2 ms | 10.1 ms | 11.8 ms | 0.432 / 0.541 ms |
| p3 | 58081 | 981601 | 270 ms | 257 ms | 182 ms | 190 ms | 74.4 ms | 9.98 / 8.32 ms |
| hcurl | 81 | 801 | 0.152 ms | 0.213 ms | 0.238 ms | 0.15 ms | 0.183 ms | 0.00459 / 0.0179 ms |
| hcurl | 625 | 6817 | 1.48 ms | 1.48 ms | 1.73 ms | 1.7 ms | 1.44 ms | 0.0386 / 0.153 ms |
| hcurl | 6561 | 74241 | 52 ms | 28.9 ms | 25.2 ms | 37.5 ms | 18.3 ms | 2.19 / 1.1 ms |
| hcurl | 58081 | 664321 | 2.29 s | 654 ms | 464 ms | 1.39 s | 160 ms | 26.8 / 12.1 ms |
| blk3 | 147 | 4167 | 0.187 ms | 0.338 ms | 0.4 ms | 0.209 ms | 0.369 ms | 0.00486 / 0.0226 ms |
| blk3 | 867 | 27657 | 1.96 ms | 2.45 ms | 2.72 ms | 2.14 ms | 2.42 ms | 0.0469 / 0.133 ms |
| blk3 | 7803 | 262359 | 57.7 ms | 47.1 ms | 43.3 ms | 46.5 ms | 26 ms | 2.05 / 0.879 ms |
| blk3 | 59643 | 2038689 | 2.28 s | 962 ms | 571 ms | 1.43 s | 212 ms | 64.8 / 11.4 ms |
| ideal | 147 | 4167 | 0.212 ms | 0.347 ms | 0.355 ms | 0.205 ms | 0.419 ms | 0.00626 / 0.0268 ms |
| ideal | 867 | 27657 | 1.98 ms | 2.38 ms | 2.49 ms | 2.02 ms | 2.43 ms | 0.0463 / 0.144 ms |
| ideal | 7803 | 262359 | 34.3 ms | 42.3 ms | 34.7 ms | 26.8 ms | 19.2 ms | 0.96 / 0.897 ms |
| ideal | 59643 | 2038689 | 735 ms | 689 ms | 487 ms | 454 ms | 133 ms | 22.8 / 10.1 ms |
| tet1 | 125 | 1333 | 0.176 ms | 0.187 ms | 0.192 ms | 0.151 ms | 0.231 ms | 0.00573 / 0.0246 ms |
| tet1 | 1000 | 12718 | 4.41 ms | 3.63 ms | 3.8 ms | 4.02 ms | 2.58 ms | 0.0674 / 0.234 ms |
| tet1 | 3375 | 45403 | 47 ms | 37.2 ms | 43.7 ms | 28.8 ms | 24.5 ms | 0.556 / 0.901 ms |
| tet1 | 9261 | 128581 | 409 ms | 193 ms | 165 ms | 188 ms | 71.1 ms | 2.91 / 1.91 ms |
| tet1 | 29791 | 424171 | 5.45 s | 1.56 s | 1.2 s | 2.59 s | 277 ms | 21.7 / 10.5 ms |
| tet3 | 192 | 5598 | 0.484 ms | 0.509 ms | 0.669 ms | 0.458 ms | 0.581 ms | 0.0107 / 0.0336 ms |
| tet3 | 1536 | 56142 | 19.8 ms | 19.6 ms | 19.8 ms | 13.4 ms | 7.98 ms | 0.256 / 0.388 ms |
| tet3 | 5184 | 203454 | 253 ms | 196 ms | 144 ms | 140 ms | 41.1 ms | 3.01 / 1.72 ms |
| tet3 | 12288 | 499374 | 1.7 s | 985 ms | 755 ms | 898 ms | 123 ms | 9.22 / 6.71 ms |

| Result | Value |
| --- | --- |
| SuperLU faster | below about \(3 \times 10^4\) entries, solves 3 to 15 times faster |
| MUMPS as fast or faster | from about \(5 \times 10^4\) entries |
| MUMPS 8 threads with OpenBLAS | 2.5 to 9 times faster than SuperLU from \(10^5\) entries |

Machine: AMD Ryzen 9 5950X with other load, MUMPS 5.9.1 (OpenMP, METIS), serial
SuperLU 7.0.1. Driver: `bench_fortsparse_backends <kind>
<size> <threads> <superlu|mumps|auto>`, built with `FORTSPARSE_ENABLE_MUMPS=ON`
and `FORTSPARSE_BUILD_BENCHMARKS=ON`. Further records are in
[bench/](https://github.com/lazy-fortran/fortsparse/tree/main/bench).
