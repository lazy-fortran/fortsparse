# Changelog

## Unreleased
- The supernodal LU collects the symmetrized pattern, clears the panels, assembles the matrix and builds the
  assembly map with its thread team. The elimination order, the structure and the assembled values are the same.
  On a matrix of an edge plasma (n = 54 114, 1.6e7 entries, factor with 3e8) a new pattern takes 7.2 to 7.6 s,
  before 7.8 to 8.3 s, and an old one 3.3 to 3.7 s, before 3.9 to 4.4 s (32 cores of an EPYC).
- A factor too small for the team solve no longer allocates work arrays for its plan.
- With `verify_perturbed = .false.`, for a factor that only preconditions a Krylov solve, the supernodal LU no longer
  falls back to the serial scalar LU after more than n/1000 perturbed pivots. A resistive-MHD matrix with n = 39 354
  and 125 perturbed pivots factors within seconds, before in minutes.
- The symmetric scaling of the multifrontal LDL^T stops when it has converged. Rounding moved a column with the
  maximum 1 to and fro, so every factorization made all 20 sweeps, and each sweep rewrote the matrix. A
  block-tridiagonal Hermitian matrix with 1.7e8 real entries factors in 7.2 s, before 9.3 s (4 threads, Apple M3
  Ultra).
- The AMD ordering of a symmetric matrix checks the symmetry of the pattern in
  one pass instead of a search per entry. On a block-tridiagonal
  pattern with 2e8 entries the ordering takes 1.9 s, before 4.0 s (Apple M3
  Ultra).
- The multifrontal LDL^T scales the matrix symmetrically by powers of two. On
  an ideal-MHD stiffness matrix with unknowns of different size (n = 28 512
  real) the largest front falls from 2 640 to 686 rows, because no pivot is
  delayed any more. A run with twice as many unknowns takes 15 s, before 4 min.
- The factorization of a complex Hermitian matrix with more than 5.4e8 entries
  returns `FORTSPARSE_INDEX_OVERFLOW`. Its real embedding has four times the
  entries, the 32-bit count wrapped around and the copy wrote past the arrays.
- The supernodal LU keeps the diagonal pivots of a real matrix whose symmetric
  part is definite by diagonal dominance, such as drift with weak collisions.
  Its row matching gave growth 1e60 and a failed or serial fallback on such a
  matrix (n = 355 391), which now factors in 1.6 s on an Apple M3 Ultra.
- The CUDA build makes `libfortsparse_spd_solve_op.so`, which Python loads
  through fortad. With `FORTSPARSE_XLA_FFI_INCLUDE_DIR` it holds the XLA FFI
  handlers of the CUDA SPD solve, so `fortad.jax` runs it under `jit` and
  `grad`.
- The CUDA SPD factorization and solve add no floating-point value
  atomically, so a repeated factorization or solve gives the same bits. Thin
  updates of a level run in rounds with one source per destination panel; the
  forward solve writes tail products to per-panel slots that a gather sums in
  panel order. A 2D Laplacian factor and solve takes 3 % (n = 90 000) to 10 %
  (n = 10 000) longer on an RTX 5060 Ti.
- `include/fortsparse_spd_solve_op.h`: the real SPD solve on CUDA device
  memory as a differentiable fortad operation (`fortad.op.v2`), for JAX,
  PyTorch and NVIDIA Warp without host copies. A plan holds the ordering and
  analysis of the lower-triangle pattern; each call factors on the device.
- The native supernodal LU no longer keeps an assembly map after its first
  factorization: the map (`4(n+1)+12 nnz` bytes, 19 % of a retained factor on
  a coupled-MHD Jacobian) is built by the first `sparse_refactor` of the same
  analysis, so a factor-once caller saves it at no cost in time. Delayed
  pivots rebuild the layout from the factored matrix and no longer need it.
- A symmetric matrix can be passed as one triangle: `options%triangle =
  FORTSPARSE_TRIANGLE_LOWER` or `_UPPER` (LAPACK's uplo; the other triangle is
  not read) with an SPD, INDEFINITE or HERMITIAN hint, real matrices. The
  triangle is expanded to an exactly symmetric full matrix, so the bitwise
  symmetry the native LDL^T demanded of full storage no longer applies, and
  `sparse_refactor` keeps the ordering and symbolic analysis of the expansion.
  `sparse_inertia` reports the inertia of such factors.
- Real symmetric indefinite matrices on the native CPU backend are factored by
  a multifrontal LDL^T with threshold 1x1/2x2 and delayed pivots and a
  pair-compressed AMD order; complex Hermitian and HPD matrices use it, or the
  supernodal Cholesky, through their real embedding. The scalar factors remain
  for host caps, LOW_MEMORY and NATIVE_REFERENCE.
- Removed `options%ldlt_blocked` and `options%ldlt_supernodal` and the
  `ldlt_blocked_panels` statistic.
- Nested-dissection ordering (`FORTSPARSE_ORDER_ND`) is built in, also under
  fpm: a Fortran port of METIS 5.2.1 `METIS_NodeND` that returns METIS's
  orderings at METIS's speed. `FORTSPARSE_ENABLE_METIS` is now off by default
  and links METIS only as the test reference.

## 0.1.0 (2026-11-14)
- Retained sparse real and complex factorizations behind a common backend API.
- Native CPU factorization, optional external backends and CUDA support for
  selected positive-definite systems.
- Implicit solve derivatives, memory controls and preconditioners.
- See [verification](docs/developer/verification.md) for tested paths and limitations.
