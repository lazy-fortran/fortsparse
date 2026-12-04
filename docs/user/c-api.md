---
title: C API
---

`include/fortsparse_native.h` exposes the native general LU to C and C++.

```c
#include "fortsparse_native.h"

/* A = [4 1; 1 3] in zero-based CSC */
int32_t colptr[] = {0, 2, 4}, rowind[] = {0, 1, 0, 1};
double values[] = {4.0, 1.0, 1.0, 3.0}, b[] = {1.0, 2.0}, x[2];
void *h = NULL;
char message[256];

fs_native_create(0, &h);                       /* 0 real, 1 complex */
if (fs_native_factor_d(h, 2, 4, colptr, rowind, values) != 0 ||
    fs_native_solve_d(h, 0, 2, 1, b, x) != 0)  /* op 0, 1 right-hand side */
    fs_native_last_error(h, message, sizeof message);
fs_native_free(&h);
```

Return values are the status codes of `fortsparse_status`, 0 on success.

## Calls

| Function | Effect |
| --- | --- |
| `fs_native_create(kind, &h)`, `fs_native_free(&h)` | create and release a context. Free clears `h` and may be repeated |
| `fs_native_factor_d/z(h, n, nnz, colptr, rowind, values)` | factor |
| `fs_native_refactor_d/z(...)` | refactor, reusing the analysis for an unchanged pattern |
| `fs_native_solve_d/z(h, op, n, nrhs, b, x)` | solve with \(A\), \(A^T\), \(A^H\) for `op` = 0, 1, 2. `b` and `x` are column-major `n * nrhs` and may alias |
| `fs_native_set_refine(h, 1)` | [refinement](refinement.html) from the next factorization |
| `fs_native_set_ordering(h, order)` | `FS_NATIVE_ORDER_DEFAULT` (0), `_AMD` (1), `_ND` (2), `_NATURAL` (3) |
| `fs_native_ordering_available(order)` | 0 available, 3 unavailable, 2 invalid |
| `fs_native_set_memory(h, host_limit, device_limit, policy)` | host cap in bytes, `FS_NATIVE_MEMORY_AUTO` (0) or `_LOW` (1) |
| `fs_native_get_memory_stats(h, &stats)` | current and peak payload, limits, failed-phase bytes |
| `fs_native_last_error(h, message, capacity)` | message of the last failure |

## Rules

- CSC is zero-based and square with 32-bit indices, sorted unique row indices
  per column and finite values. Arrays are read only during the call.
- A failed factorization invalidates the old factors. A failed solve leaves
  factors and output unchanged.
- A setter that changes ordering, refinement or memory policy invalidates the
  factors. An invalid request changes nothing.
- The host cap covers the conversion to one-based storage,
  \(4(n + 1) + (4 + v)\,\mathrm{nnz}\) bytes with \(v\) = 8 real or 16 complex,
  the factors, refinement and solve staging of \(v\, n\, \mathrm{nrhs}\) bytes.
  A refusal returns 8, an operating-system allocation failure 6. Nested
  dissection is refused under a cap or `_LOW`.
- Complex values are C99 `double _Complex` or C++ `std::complex<double>`,
  passed by pointer only.
- Separate contexts may run concurrently. One context may not.

The API covers the CPU only and no external backend.

## Build and test

```sh
cmake -S . -B build-c-api -G Ninja -DCMAKE_BUILD_TYPE=Debug
cmake --build build-c-api --target test_native_c_api test_native_cxx_api -j2
ctest --test-dir build-c-api -R '^test_native_c(xx)?_api$' --output-on-failure
```
