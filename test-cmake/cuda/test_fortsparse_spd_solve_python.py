"""The CUDA SPD solve from JAX through fortad.jax and its XLA FFI handlers,
and from Warp through fortad.warp when Warp is installed, against a dense
NumPy solve of the same matrix: the 5-point Laplacian on a 30 x 30 grid with
a diagonal of at least 4.1, given by its lower triangle.

usage: test_fortsparse_spd_solve_python.py LIBRARY
Exits 77 (skipped) without fortad or JAX with a CUDA device.
"""
import ctypes
import sys

import numpy as np

try:
    import jax
    import jax.numpy as jnp
    import fortad
    import fortad.jax
    jax.config.update("jax_enable_x64", True)
    gpu = jax.devices("cuda")[0]
except Exception as error:  # noqa: BLE001 - any missing piece skips the test
    print("skipped:", error)
    sys.exit(77)

library = sys.argv[1]
dll = ctypes.CDLL(library)
m = 30
n = m*m
col_ptr, rows, vals = [0], [], []
for j in range(n):
    x, y = j % m, j // m
    rows.append(j)
    vals.append(4.6 + 0.5*np.sin(0.3*j))
    if x + 1 < m:
        rows.append(j + 1)
        vals.append(-1.0)
    if y + 1 < m:
        rows.append(j + m)
        vals.append(-1.0)
    col_ptr.append(len(rows))
col_ptr = np.array(col_ptr, np.int32)
rows = np.array(rows, np.int32)
vals = np.array(vals)
cols = np.repeat(np.arange(n), np.diff(col_ptr))
dense = np.zeros((n, n))
dense[rows, cols] = vals
dense[cols, rows] = vals

dll.fortsparse_spd_plan_create.argtypes = [
    ctypes.c_int64, ctypes.c_int64, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int,
    ctypes.POINTER(ctypes.c_int64), ctypes.c_char_p, ctypes.c_size_t]
dll.fortsparse_spd_plan_destroy.argtypes = [ctypes.c_int64]
plan = ctypes.c_int64()
message = ctypes.create_string_buffer(256)
if dll.fortsparse_spd_plan_create(n, len(vals), col_ptr.ctypes.data, rows.ctypes.data,
                                  gpu.id, ctypes.byref(plan), message, 256):
    sys.exit(f"plan: {message.value.decode()}")

b = np.cos(0.1*np.arange(n))
w = 0.5 - np.cos(0.23*np.arange(n))
x = np.linalg.solve(dense, b)
b_bar = np.linalg.solve(dense, w)
v_bar = np.where(rows == cols, -b_bar[rows]*x[cols],
                 -(b_bar[rows]*x[cols] + b_bar[cols]*x[rows]))
failures = []


def check(name, got, want, tol=1e-12):
    error = np.max(np.abs(np.asarray(got) - want))/np.max(np.abs(want))
    print(f"{name}: largest relative error {error:.2e}")
    if not error < tol:
        failures.append(name)


op = fortad.load(library).op("fortsparse_spd_solve")
solve = fortad.jax.function(op)
values, rhs = jax.device_put(jnp.asarray(vals), gpu), jax.device_put(jnp.asarray(b), gpu)
weights = jax.device_put(jnp.asarray(w), gpu)
got = jax.jit(lambda v, r: solve(v, r, plan=plan.value))(values, rhs)
check("jax x", got, x)
loss = jax.jit(jax.grad(lambda v, r: jnp.sum(weights*solve(v, r, plan=plan.value)),
                        argnums=(0, 1)))
g_values, g_rhs = loss(values, rhs)
check("jax b_bar", g_rhs, b_bar)
check("jax v_bar", g_values, v_bar)
again = loss(values, rhs)
if not (np.array_equal(again[0], g_values) and np.array_equal(again[1], g_rhs)):
    failures.append("jax gradient repeatable")

try:
    import warp as wp
    import fortad.warp
except ImportError:
    wp = None
if wp is not None:
    wp.init()
    device = f"cuda:{gpu.id}"
    vw = wp.array(vals, dtype=wp.float64, device=device, requires_grad=True)
    bw = wp.array(b, dtype=wp.float64, device=device, requires_grad=True)
    tape = wp.Tape()
    with tape:
        xw = fortad.warp.function(op)(vw, bw, plan=plan.value)
    tape.backward(grads={xw: wp.array(w, dtype=wp.float64, device=device)})
    check("warp x", xw.numpy(), x)
    check("warp b_bar", bw.grad.numpy(), b_bar)
    check("warp v_bar", vw.grad.numpy(), v_bar)

dll.fortsparse_spd_plan_destroy(plan.value)
if failures:
    sys.exit("FAIL: " + ", ".join(failures))
print("test_fortsparse_spd_solve_python: passed")
