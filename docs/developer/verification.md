---
title: Verification
---

| Path | Independent checks in the test suite |
| --- | --- |
| Real and complex solves | known small systems, manufactured Poisson systems, residuals against the original matrix |
| Retained factors | repeated right-hand sides, refactorization, context copies, destruction |
| Native positive definite factors | real Cholesky and complex Hermitian systems, invalid input, nonpositive pivots |
| Native general and indefinite factors | known solutions, transpose and adjoint solves, pivoting, inertia |
| Solve derivatives | central finite differences and adjoint pairings, real and complex |
| Memory caps | solver-owned allocation counters, planned layouts, refusal before exceeding a cap |
| External backends | solve, status and interprocess round trips, when built |

A test that needs an optional backend does not run without it. The CUDA path
covers real SPD matrices only. Unsupported classes, devices and backends return
a status. Distributed factorization, multiple GPUs and out-of-core factors are
not implemented. The tests do not cover the accuracy, memory or speed of a
particular application, which need checks with its own matrix and right-hand
side.
