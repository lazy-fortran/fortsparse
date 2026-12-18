// Device memory and the two sparse products of the differentiable CUDA SPD
// solve in fortsparse_spd_solve_op. Every function returns 0 or a CUDA
// error code; kernels are queued on the given stream.
#include <cuda_runtime.h>
#include <stdint.h>

namespace {
unsigned grid_for(int64_t count)
{
    const int64_t blocks = (count + 255) / 256;
    return unsigned(blocks < 4096 ? (blocks > 0 ? blocks : 1) : 4096);
}

// r[i] = db[i] - sum over the symmetric row i of dv[entry] x[col]. One thread
// per row sums in the stored order, so the result does not depend on timing.
__global__ void residual(int n, const int64_t *row_ptr, const int64_t *entry,
                         const int *col, const double *dv, const double *x,
                         const double *db, double *r)
{
    for (int64_t i = blockIdx.x * int64_t(blockDim.x) + threadIdx.x; i < n;
         i += int64_t(gridDim.x) * blockDim.x) {
        double sum = 0.0;
        for (int64_t p = row_ptr[i]; p < row_ptr[i + 1]; ++p) sum += dv[entry[p]] * x[col[p]];
        r[i] = db[i] - sum;
    }
}

// Adjoint of the stored lower entry (i, j), which is both A_ij and A_ji.
__global__ void value_adjoint(int64_t nnz, const int *rows, const int *cols,
                              const double *bbar, const double *x, double *vbar)
{
    for (int64_t k = blockIdx.x * int64_t(blockDim.x) + threadIdx.x; k < nnz;
         k += int64_t(gridDim.x) * blockDim.x) {
        const int i = rows[k], j = cols[k];
        vbar[k] = i == j ? -bbar[i] * x[i] : -(bbar[i] * x[j] + bbar[j] * x[i]);
    }
}
}  // namespace

extern "C" int fsparse_op_alloc(void **pointer, size_t bytes, int device)
{
    *pointer = nullptr;
    int result = cudaSetDevice(device);
    if (result || bytes == 0) return result;
    return cudaMalloc(pointer, bytes);
}

extern "C" int fsparse_op_free(void *pointer)
{
    return pointer ? cudaFree(pointer) : 0;
}

extern "C" int fsparse_op_upload(void *destination, const void *source, size_t bytes)
{
    return bytes ? cudaMemcpy(destination, source, bytes, cudaMemcpyHostToDevice) : 0;
}

extern "C" int fsparse_op_alloc_async(void **pointer, size_t bytes, void *stream)
{
    *pointer = nullptr;
    return bytes ? cudaMallocAsync(pointer, bytes, static_cast<cudaStream_t>(stream)) : 0;
}

extern "C" int fsparse_op_free_async(void *pointer, void *stream)
{
    return pointer ? cudaFreeAsync(pointer, static_cast<cudaStream_t>(stream)) : 0;
}

// The device of `pointer`, or -1 for memory that is not device memory.
extern "C" int fsparse_op_pointer_device(const void *pointer, int *device)
{
    cudaPointerAttributes attributes;
    *device = -1;
    int result = cudaPointerGetAttributes(&attributes, pointer);
    if (result) {
        cudaGetLastError();
        return 0;
    }
    if (attributes.type == cudaMemoryTypeDevice || attributes.type == cudaMemoryTypeManaged)
        *device = attributes.device;
    return 0;
}

extern "C" int fsparse_op_residual(int n, const int64_t *row_ptr, const int64_t *entry,
                                   const int *col, const double *dv, const double *x,
                                   const double *db, double *r, void *stream)
{
    if (n <= 0) return 0;
    residual<<<grid_for(n), 256, 0, static_cast<cudaStream_t>(stream)>>>(
        n, row_ptr, entry, col, dv, x, db, r);
    return cudaGetLastError();
}

extern "C" int fsparse_op_value_adjoint(int64_t nnz, const int *rows, const int *cols,
                                        const double *bbar, const double *x, double *vbar,
                                        void *stream)
{
    if (nnz <= 0) return 0;
    value_adjoint<<<grid_for(nnz), 256, 0, static_cast<cudaStream_t>(stream)>>>(
        nnz, rows, cols, bbar, x, vbar);
    return cudaGetLastError();
}
