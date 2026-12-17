# Contributing to FortSparse

Start with [building and linking](docs/developer/building.md), the
[module overview](docs/developer/modules.md) and [verification](docs/developer/verification.md).
Keep each change focused and preserve existing matrix-class, ownership and
status-code contracts. A numerical change needs an analytical or independent
behavioral test in the existing `test/` tree.

CMake is the primary build and test authority:

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

The fpm build has the native CPU solvers on fortnum's BLAS and LAPACK. Use `fpm test --target NAME`
for affected tests. See [the build guide](docs/developer/building.md) for optional
backends, system dependencies and compiler limitations. Run the configured
checks for every affected backend; a successful native-only build does not
verify an external backend.

The library is MIT licensed. Never add GPL source or headers to `src/`, or
link UMFPACK or another GPL solver into the `fortsparse` target. UMFPACK stays
in the separate helper under `helper/`, reached through interprocess
communication. Verify the link boundary when changing backend dependencies;
see [licensing](docs/user/licensing.md).

Each backend implements factor, solve and free operations for its advertised
real and complex matrix classes. Map native errors to the public status codes,
including singular matrices and unavailable backends. Tests cover known
solutions, original-matrix residuals, retained-factor reuse and error paths.
Solve derivatives are checked with central differences and adjoint identities.
Do not weaken these checks or silently fall back from an explicit backend.

Use explicit imports and argument intents, allocatable ownership and the
existing four-space, 88-column style. Put reusable numerical mathematics in
`gen/` and regenerate its CPU/CUDA outputs; do not hand-edit generated code.
Handwritten code owns graph structure, schedules, allocation and backend
orchestration. Keep `.and.` and `.or.` expressions independent of
short-circuit evaluation.

Submit a focused pull request on GitHub. It lands through the merge queue as
one squashed commit once the checks of `.github/ci/check` pass.

## Errors and derivatives

- Code that a solve or an operation can reach never calls `stop` or
  `error stop`. A failure travels back as a status, Go style: the last dummy
  argument is the status, the caller checks it right after the call and
  returns at once, so the first failure is the one reported.
- Operations called from C or Python report the fortad codes: 0 success,
  1 invalid input, 2 not converged, 3 singular, 4 derivative unavailable,
  5 internal.
- A failed value is never differentiated. Where the value exists but its
  derivative does not, for example at a kink, the code is 4. A derivative is
  never returned as a silent zero or NaN.
- Error estimates and residual norms are outputs, not statuses.
- The plain-argument routines for fortad call rules (`fortsparse_csc_solve`
  and its derivatives) add into adjoint outputs and report through their
  status argument, mapping fortsparse statuses to the codes above.
