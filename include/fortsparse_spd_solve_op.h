#ifndef FORTSPARSE_SPD_SOLVE_OP_H
#define FORTSPARSE_SPD_SOLVE_OP_H
/* Differentiable sparse SPD solve x = A^-1 b on CUDA device memory, with the
 * C entry points of a fortad operation (fortad.op.v2, device cuda). Built
 * with FORTSPARSE_ENABLE_NATIVE_CUDA. See docs/user/direct-solve.md. */
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

/* Plan of the lower triangle of A in zero-based CSC (row >= column, sorted
 * unique rows, every diagonal entry present) on CUDA device `device`. */
int fortsparse_spd_plan_create(int64_t n, int64_t nnz, const int32_t col_ptr[],
                               const int32_t row_idx[], int device, int64_t *plan,
                               char *message, size_t capacity);
int fortsparse_spd_plan_destroy(int64_t plan);

/* ints = {plan, n, nnz}; inputs = {values, b}; outputs = {x}; all device
 * pointers; work is ordered on `stream` (a cudaStream_t, NULL: default). */
int fortsparse_spd_solve_value(const int64_t ints[], void *inputs[], void *outputs[],
                               void *stream, char *message, size_t capacity);
int fortsparse_spd_solve_jvp(const int64_t ints[], void *inputs[], void *input_tangents[],
                             void *outputs[], void *output_tangents[], void *stream,
                             char *message, size_t capacity);
int fortsparse_spd_solve_vjp(const int64_t ints[], void *inputs[],
                             void *output_cotangents[], void *input_cotangents[],
                             void *stream, char *message, size_t capacity);
int fortsparse_spd_solve_describe(char *buffer, size_t capacity, size_t *required);

#ifdef __cplusplus
}
#endif
#endif
