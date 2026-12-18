// XLA FFI handlers of fortsparse_spd_solve, so that JAX calls the CUDA SPD
// solve through fortad.jax on device buffers and XLA's stream. Built with
// FORTSPARSE_XLA_FFI_INCLUDE_DIR set to jax.ffi.include_dir().
#include "fortsparse_spd_solve_op.h"
#include "xla/ffi/api/ffi.h"
#include <cuda_runtime.h>

namespace ffi = xla::ffi;

namespace {
ffi::Error addresses(const ffi::RemainingArgs &args, size_t first, size_t count, void **out)
{
    for (size_t k = 0; k < count; ++k) {
        auto buffer = args.get<ffi::AnyBuffer>(first + k);
        if (buffer.has_error()) return buffer.error();
        out[k] = buffer->untyped_data();
    }
    return ffi::Error::Success();
}

ffi::Error results(ffi::RemainingRets &rets, size_t count, void **out, size_t *bytes)
{
    for (size_t k = 0; k < count; ++k) {
        auto buffer = rets.get<ffi::AnyBuffer>(k);
        if (buffer.has_error()) return buffer.error();
        out[k] = (*buffer)->untyped_data();
        bytes[k] = (*buffer)->size_bytes();
    }
    return ffi::Error::Success();
}

// The error of a nonzero status, or with nan_on_error results of NaN.
ffi::Error finish(int status, const char *message, int64_t nan_on_error, void **out,
                  const size_t *bytes, size_t count, cudaStream_t stream)
{
    if (status == 0) return ffi::Error::Success();
    if (nan_on_error) {
        // All bits set is a quiet NaN in binary64.
        for (size_t k = 0; k < count; ++k)
            if (cudaMemsetAsync(out[k], 0xff, bytes[k], stream) != cudaSuccess)
                return ffi::Error::Internal(message);
        return ffi::Error::Success();
    }
    if (status == 1) return ffi::Error::InvalidArgument(message);
    return ffi::Error::Internal(message);
}

ffi::Error value(cudaStream_t stream, ffi::Span<const int64_t> ints, int64_t nan_on_error,
                 ffi::RemainingArgs args, ffi::RemainingRets rets)
{
    void *in[2], *out[1];
    size_t bytes[1];
    ffi::Error error = addresses(args, 0, 2, in);
    if (error.failure()) return error;
    error = results(rets, 1, out, bytes);
    if (error.failure()) return error;
    char message[256] = "";
    const int status = fortsparse_spd_solve_value(ints.begin(), in, out, stream, message,
                                                  sizeof message);
    return finish(status, message, nan_on_error, out, bytes, 1, stream);
}

ffi::Error jvp(cudaStream_t stream, ffi::Span<const int64_t> ints, int64_t nan_on_error,
               ffi::RemainingArgs args, ffi::RemainingRets rets)
{
    void *in[2], *tangents[2], *out[2];
    size_t bytes[2];
    ffi::Error error = addresses(args, 0, 2, in);
    if (error.failure()) return error;
    error = addresses(args, 2, 2, tangents);
    if (error.failure()) return error;
    error = results(rets, 2, out, bytes);
    if (error.failure()) return error;
    char message[256] = "";
    const int status = fortsparse_spd_solve_jvp(ints.begin(), in, tangents, out, out + 1,
                                                stream, message, sizeof message);
    return finish(status, message, nan_on_error, out, bytes, 2, stream);
}

ffi::Error vjp(cudaStream_t stream, ffi::Span<const int64_t> ints, int64_t nan_on_error,
               ffi::RemainingArgs args, ffi::RemainingRets rets)
{
    void *in[2], *cotangents[1], *out[2];
    size_t bytes[2];
    ffi::Error error = addresses(args, 0, 2, in);
    if (error.failure()) return error;
    error = addresses(args, 2, 1, cotangents);
    if (error.failure()) return error;
    error = results(rets, 2, out, bytes);
    if (error.failure()) return error;
    char message[256] = "";
    const int status = fortsparse_spd_solve_vjp(ints.begin(), in, cotangents, out, stream,
                                                message, sizeof message);
    return finish(status, message, nan_on_error, out, bytes, 2, stream);
}
}  // namespace

#define FORTSPARSE_FFI_BINDING                                                   \
    ffi::Ffi::Bind()                                                             \
        .Ctx<ffi::PlatformStream<cudaStream_t>>()                                \
        .Attr<ffi::Span<const int64_t>>("ints")                                  \
        .Attr<int64_t>("nan_on_error")                                           \
        .RemainingArgs()                                                         \
        .RemainingRets()

XLA_FFI_DEFINE_HANDLER_SYMBOL(fortsparse_spd_solve_value_ffi, value, FORTSPARSE_FFI_BINDING);
XLA_FFI_DEFINE_HANDLER_SYMBOL(fortsparse_spd_solve_jvp_ffi, jvp, FORTSPARSE_FFI_BINDING);
XLA_FFI_DEFINE_HANDLER_SYMBOL(fortsparse_spd_solve_vjp_ffi, vjp, FORTSPARSE_FFI_BINDING);
