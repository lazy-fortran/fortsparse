# fortsparse

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24223525.svg)](https://doi.org/10.5281/zenodo.24223525)

Sparse linear solvers for Fortran: LU, Cholesky and LDLᵀ factorizations behind
one interface with interchangeable backends (native, SuperLU, MUMPS, UMFPACK,
CUDA), and conjugate gradients with AMG, IC(0) and ILUTP preconditioners.

**Documentation: <https://lazy-fortran.github.io/fortsparse/>**

## Installation

```toml
[dependencies]
fortsparse = { git = "https://github.com/lazy-fortran/fortsparse.git", tag = "v0.1.0" }
```

CMake builds with the optional backends are described in the
[user guide](https://lazy-fortran.github.io/fortsparse/page/user/index.html).

## Example

```fortran
program first_solve
    use fortsparse, only: dp, csc_t, sparse_solver_t, fortsparse_status_t, &
        csc_from_triplet, sparse_factor, sparse_solve, sparse_free, status_ok, &
        FORTSPARSE_SYM_SPD
    implicit none
    type(csc_t) :: a
    type(sparse_solver_t) :: solver
    type(fortsparse_status_t) :: status
    real(dp) :: x(3)

    ! A = [4 1 0; 1 3 1; 0 1 2] from (row, column, value) triplets
    call csc_from_triplet(3, 3, [1, 2, 1, 2, 3, 2, 3], [1, 1, 2, 2, 2, 3, 3], &
        [4.0_dp, 1.0_dp, 1.0_dp, 3.0_dp, 1.0_dp, 1.0_dp, 2.0_dp], a, status)
    if (.not. status_ok(status)) error stop "invalid matrix"

    solver%options%symmetry = FORTSPARSE_SYM_SPD
    call sparse_factor(solver, a, status)
    if (.not. status_ok(status)) error stop "factorization failed"
    call sparse_solve(solver, [6.0_dp, 10.0_dp, 8.0_dp], x, status)
    if (.not. status_ok(status)) error stop "solve failed"
    print '(a, 3f8.4)', "x =", x
    call sparse_free(solver)
end program first_solve
```

```text
x =  1.0000  2.0000  3.0000
```

The program is [example/first_solve.f90](example/first_solve.f90). Run it with
`fpm run --example first_solve`.

## Citation and licence

Cite the Zenodo record [doi:10.5281/zenodo.24223525](https://doi.org/10.5281/zenodo.24223525)
or [CITATION.cff](CITATION.cff). fortsparse is MIT licensed ([LICENSE](LICENSE)).
The optional UMFPACK helper is GPL and MUMPS is CeCILL-C
([licensing](https://lazy-fortran.github.io/fortsparse/page/user/licensing.html)).
Changes follow [CONTRIBUTING.md](CONTRIBUTING.md).
