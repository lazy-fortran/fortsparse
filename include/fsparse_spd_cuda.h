#ifndef FSPARSE_SPD_CUDA_H
#define FSPARSE_SPD_CUDA_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

/* Single-device, single-stream retained arena; offsets count doubles.
 * Calls enqueue work; synchronize before reusing host upload/download memory.
 * Return 0 on success, -1 for invalid arguments, positive CUDA codes, or
 * 1000 + cuBLAS status. Device pivot info is 0 or a one-based failed pivot.
 * Layout is column-major. Overlapping operands are unsupported.
 */
int fsparse_spd_cuda_create(void **context, int device, size_t capacity);
/* Setup-only thin path: create without a cuBLAS handle/workspace. Explicit
 * BLAS operations require prepare_blas before begin_factor; they never allocate
 * it implicitly. Existing create retains its eager preparation semantics. */
int fsparse_spd_cuda_create_deferred(void **context, int device, size_t capacity);
/* Explicit cudaMalloc request payload only; CUDA/cuBLAS internals, driver
 * pools, allocation rounding and all host memory are excluded. Zero limit is
 * unlimited. -2 means payload cap refusal; -3 means byte-count overflow.
 * Peak is successful live allocation high-water (including plan replacement).
 * required/available describe the latest refused allocation increment.
 * On create failure, context is null and report.current_bytes is zero after
 * cleanup; report retains the successful peak and refusal diagnostics. */
typedef struct fsparse_spd_cuda_memory {
    int64_t current_bytes, peak_bytes, required_bytes, available_bytes;
} fsparse_spd_cuda_memory;
int fsparse_spd_cuda_create_deferred_limited(void **context, int device,
    size_t capacity, size_t limit, fsparse_spd_cuda_memory *report);
int fsparse_spd_cuda_memory_stats(void *context, fsparse_spd_cuda_memory *report);
int fsparse_spd_cuda_prepare_blas(void *context);
int fsparse_spd_cuda_destroy(void *context);
int fsparse_spd_cuda_upload(void *context, size_t offset,
                            const double *source, size_t count);
int fsparse_spd_cuda_download(void *context, size_t offset,
                              double *destination, size_t count);
int fsparse_spd_cuda_synchronize(void *context);
int fsparse_spd_cuda_panel_factor(void *context, size_t offset, int n, int lda);
/* Width 0..8 lower panel plus its trailing solve in one cooperative block.
 * rows>=width, lda>=max(1,rows); upper entries and padding are preserved. */
int fsparse_spd_cuda_front_factor(void *context, size_t offset,
                                  int width, int rows, int lda);
int fsparse_spd_cuda_factor_info(void *context, int *info);
/* Setup only: retain compact integer row/column maps on the device. */
int fsparse_spd_cuda_set_maps(void *context, const int *maps, size_t count);
/* Begin a whole factorization; pivot failure then survives every panel until
 * factor_info synchronizes and ends this batch. */
int fsparse_spd_cuda_begin_factor(void *context);
int fsparse_spd_cuda_scatter_update(void *context, size_t update_offset,
                                    int m, int n, size_t destination_offset,
                                    int destination_rows, int destination_columns,
                                    size_t row_map_offset, size_t column_map_offset);
/* Fused C(mapped rows, mapped columns) -= left right^T for source i >= j.
 * Maps are one-based; absent/out-of-range entries are skipped. Positive row
 * and column entries must be unique, as in the analyzed sparse update plan.
 * No product scratch is required. */
int fsparse_spd_cuda_schur_scatter(void *context, size_t left_offset, int ldl,
                                   size_t right_offset, int ldr, int m, int n, int k,
                                   size_t destination_offset, int destination_rows,
                                   int destination_columns, size_t row_map_offset,
                                   size_t column_map_offset);
/* Setup-only plan for thin (0 <= k <= 8) updates. Batch pointers are
 * zero-based task offsets, length batch_count+1. In each batch, nonempty
 * destinations must be ordered, disjoint full panel slices; all operand
 * reads must precede the first destination. Unique maps have the same
 * contract as schur_scatter. These conditions make one source panel safe
 * without atomics; batches remain stream ordered. set_maps invalidates this
 * plan. Empty batches/tasks enqueue no work. No factor-time allocation. */
typedef struct fsparse_spd_cuda_schur_task {
    size_t left_offset, right_offset, destination_offset;
    size_t row_map_offset, column_map_offset;
    int ldl, ldr, m, n, k, destination_rows, destination_columns;
} fsparse_spd_cuda_schur_task;
int fsparse_spd_cuda_set_schur_batches(void *context,
    const fsparse_spd_cuda_schur_task *tasks, size_t task_count,
    const size_t *batch_ptr, size_t batch_count);
int fsparse_spd_cuda_schur_batch(void *context, size_t batch);
/* Setup-only DAG schedule. Panels have stable zero-based IDs, disjoint ordered
 * storage, and levels in [0,level_count). Every update references a thin source
 * and a destination in a strictly later level. Maps retain schur_scatter's unique
 * positive-entry contract. Level updates use FP64 atomic addition: independent
 * source contributions may accumulate in hardware-dependent order. No hot
 * allocation; set_maps invalidates both plans. Failed factors are discarded. */
typedef struct fsparse_spd_cuda_level_panel {
    size_t offset;
    int width, rows, lda, level;
} fsparse_spd_cuda_level_panel;
typedef struct fsparse_spd_cuda_level_task {
    fsparse_spd_cuda_schur_task task;
    size_t source, destination;
} fsparse_spd_cuda_level_task;
int fsparse_spd_cuda_set_levels(void *context,
    const fsparse_spd_cuda_level_panel *panels, size_t panel_count,
    const fsparse_spd_cuda_level_task *tasks, size_t task_count, size_t level_count);
int fsparse_spd_cuda_factor_level(void *context, size_t level);
int fsparse_spd_cuda_update_level(void *context, size_t level);
/* Setup-only all-panel triangular solve plan. Stable input panel IDs partition
 * n columns; tail_rows concatenates each panel's rows after its width, one-based,
 * strictly sorted and owned by later levels. Width<=128. Replacing a plan
 * invalidates factor readiness. Preserve factor_info success before solving. */
int fsparse_spd_cuda_set_solve_plan(void *context, int n,
    const fsparse_spd_cuda_level_panel *panels, size_t panel_count,
    const int *tail_rows, size_t row_count, size_t level_count);
/* In-place arena RHS, ld>=n, nrhs=0..8. Must not overlap factor storage.
 * Forward atomic scatter and reverse gather execute on the retained stream.
 * No hot allocation; caller synchronizes before consuming host downloads. */
int fsparse_spd_cuda_solve(void *context, size_t rhs_offset, int ld, int nrhs);
/* Retained host context and launch metadata, separate from device bytes. */
size_t fsparse_spd_cuda_host_plan_bytes(void *context);
int fsparse_spd_cuda_panel_solve(void *context, size_t l_offset, int n, int ldl,
                                 size_t b_offset, int m, int ldb);
int fsparse_spd_cuda_schur_update(void *context, size_t c_offset, int ldc,
                                  size_t left_offset, int ldl,
                                  size_t right_offset, int ldr,
                                  int m, int n, int k);
/* Overwrite scratch C := -left right^T; retained scratch need not be zero. */
int fsparse_spd_cuda_schur_product(void *context, size_t c_offset, int ldc,
                                   size_t left_offset, int ldl,
                                   size_t right_offset, int ldr,
                                   int m, int n, int k);
size_t fsparse_spd_cuda_allocated_bytes(void *context);
/* Numeric arena [0, numeric_count) := 0, then arena[positions[k]] = values[k]
   for k < count. values and positions are device memory. */
int fsparse_spd_cuda_load_device_values(void *context, size_t numeric_count,
                                        const double *values, const int64_t *positions,
                                        size_t count);
/* arena[offset + i + j n] = b[perm[i] + j ldb] and back, for the zero-based
   permutation perm (new to old) in device memory; b and x are device memory. */
int fsparse_spd_cuda_gather_rhs(void *context, size_t offset, int n, int nrhs,
                                const int *perm, const double *b, int ldb);
int fsparse_spd_cuda_scatter_rhs(void *context, size_t offset, int n, int nrhs,
                                 const int *perm, double *x, int ldx);
/* Order the context stream after the work queued so far on the CUDA stream
   `stream`, or `stream` after the context stream. Neither call blocks. */
int fsparse_spd_cuda_wait_for(void *context, void *stream);
int fsparse_spd_cuda_release_to(void *context, void *stream);

#ifdef __cplusplus
}
#endif
#endif
