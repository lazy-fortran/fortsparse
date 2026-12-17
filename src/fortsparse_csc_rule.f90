!> A real sparse solve with plain arguments, and its exact derivatives, for
!> callers that pass arrays rather than fortsparse types: C, Python and
!> fortad call rules.
!>
!> A is n x n in compressed-sparse-column form: col_ptr(n + 1), row_idx(nnz)
!> and val(nnz), 1-based. Each routine factors A, which keeps the routines
!> free of state. The derivatives are those of the equations A x = b, not of
!> the factorization:
!>
!>     tangent:  A x_d = b_d - A_d x          (one more solve)
!>     adjoint:  A^T lambda = x_b,  b_b += lambda,
!>               val_b(k) -= lambda(row_idx(k)) x(column of k)
!>
!> The adjoint adds to b_b and val_b, as fortad's call rules require. On a
!> singular or invalid matrix every output is NaN.
!>
!> The fortad rule for a call fortsparse_csc_solve(n, nnz, col_ptr, row_idx,
!> val, b, x), arguments $1 to $7:
!>
!>     fortsparse_csc_solve:7:call fortsparse_csc_solve_tangent($1, $2, $3, $4,
!>     $5, $7, $5d, $6d, $7d)|call fortsparse_csc_solve_adjoint($1, $2, $3,
!>     $4, $5, $7, $7b, $5b, $6b)

module fortsparse_csc_rule
    !! Explicit interfaces of the external routines below, for Fortran callers.
    use fortsparse, only: dp
    implicit none
    private
    public :: fortsparse_csc_solve, fortsparse_csc_solve_tangent, &
        fortsparse_csc_solve_adjoint

    interface
        subroutine fortsparse_csc_solve(n, nnz, col_ptr, row_idx, val, b, x)
            import :: dp
            integer, intent(in) :: n, nnz, col_ptr(n + 1), row_idx(nnz)
            real(dp), intent(in) :: val(nnz), b(n)
            real(dp), intent(out) :: x(n)
        end subroutine fortsparse_csc_solve
        subroutine fortsparse_csc_solve_tangent(n, nnz, col_ptr, row_idx, val, x, &
            val_d, b_d, x_d)
            import :: dp
            integer, intent(in) :: n, nnz, col_ptr(n + 1), row_idx(nnz)
            real(dp), intent(in) :: val(nnz), x(n), val_d(nnz), b_d(n)
            real(dp), intent(out) :: x_d(n)
        end subroutine fortsparse_csc_solve_tangent
        subroutine fortsparse_csc_solve_adjoint(n, nnz, col_ptr, row_idx, val, x, &
            x_b, val_b, b_b)
            import :: dp
            integer, intent(in) :: n, nnz, col_ptr(n + 1), row_idx(nnz)
            real(dp), intent(in) :: val(nnz), x(n), x_b(n)
            real(dp), intent(inout) :: val_b(nnz), b_b(n)
        end subroutine fortsparse_csc_solve_adjoint
    end interface
end module fortsparse_csc_rule

module fortsparse_csc_rule_support
    !! The CSC matrix of plain arrays, for the routines below.
    use fortsparse, only: dp, csc_t
    implicit none
    private
    public :: csc_from_arrays

contains

    subroutine csc_from_arrays(n, nnz, col_ptr, row_idx, val, A)
        integer, intent(in) :: n, nnz, col_ptr(n + 1), row_idx(nnz)
        real(dp), intent(in) :: val(nnz)
        type(csc_t), intent(out) :: A

        A%nrow = n
        A%ncol = n
        A%nnz = nnz
        A%col_ptr = col_ptr
        A%row_idx = row_idx
        A%val = val
    end subroutine csc_from_arrays
end module fortsparse_csc_rule_support

subroutine fortsparse_csc_solve(n, nnz, col_ptr, row_idx, val, b, x)
    use fortsparse, only: dp, csc_t, sparse_solver_t, sparse_factor, sparse_solve, &
        sparse_destroy, fortsparse_status_t, status_ok
    use fortsparse_csc_rule_support, only: csc_from_arrays
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    integer, intent(in) :: n, nnz, col_ptr(n + 1), row_idx(nnz)
    real(dp), intent(in) :: val(nnz), b(n)
    real(dp), intent(out) :: x(n)
    type(csc_t) :: A
    type(sparse_solver_t) :: solver
    type(fortsparse_status_t) :: status

    call csc_from_arrays(n, nnz, col_ptr, row_idx, val, A)
    call sparse_factor(solver, A, status)
    if (status_ok(status)) call sparse_solve(solver, b, x, status)
    if (.not. status_ok(status)) x = ieee_value(x, ieee_quiet_nan)
    call sparse_destroy(solver)
end subroutine fortsparse_csc_solve

subroutine fortsparse_csc_solve_tangent(n, nnz, col_ptr, row_idx, val, x, val_d, b_d, x_d)
    use fortsparse, only: dp, csc_t, sparse_solver_t, sparse_factor, &
        sparse_solve_jvp, sparse_destroy, fortsparse_status_t, status_ok
    use fortsparse_csc_rule_support, only: csc_from_arrays
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    integer, intent(in) :: n, nnz, col_ptr(n + 1), row_idx(nnz)
    real(dp), intent(in) :: val(nnz), x(n), val_d(nnz), b_d(n)
    real(dp), intent(out) :: x_d(n)
    type(csc_t) :: A, A_d
    type(sparse_solver_t) :: solver
    type(fortsparse_status_t) :: status

    call csc_from_arrays(n, nnz, col_ptr, row_idx, val, A)
    call csc_from_arrays(n, nnz, col_ptr, row_idx, val_d, A_d)
    call sparse_factor(solver, A, status)
    if (status_ok(status)) call sparse_solve_jvp(solver, A_d, x, b_d, x_d, status)
    if (.not. status_ok(status)) x_d = ieee_value(x_d, ieee_quiet_nan)
    call sparse_destroy(solver)
end subroutine fortsparse_csc_solve_tangent

subroutine fortsparse_csc_solve_adjoint(n, nnz, col_ptr, row_idx, val, x, x_b, val_b, b_b)
    use fortsparse, only: dp, csc_t, sparse_solver_t, sparse_factor, &
        sparse_solve_vjp, sparse_destroy, fortsparse_status_t, status_ok
    use fortsparse_csc_rule_support, only: csc_from_arrays
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    integer, intent(in) :: n, nnz, col_ptr(n + 1), row_idx(nnz)
    real(dp), intent(in) :: val(nnz), x(n), x_b(n)
    real(dp), intent(inout) :: val_b(nnz), b_b(n)
    real(dp) :: lambda(n), val_increment(nnz)
    type(csc_t) :: A
    type(sparse_solver_t) :: solver
    type(fortsparse_status_t) :: status

    call csc_from_arrays(n, nnz, col_ptr, row_idx, val, A)
    call sparse_factor(solver, A, status)
    ! The transposed solve reuses the factors of A.
    if (status_ok(status)) call sparse_solve_vjp(solver, A, x, x_b, lambda, &
        val_increment, status, use_primal_factors=.true.)
    if (status_ok(status)) then
        b_b = b_b + lambda
        val_b = val_b + val_increment
    else
        b_b = ieee_value(b_b, ieee_quiet_nan)
        val_b = ieee_value(val_b, ieee_quiet_nan)
    end if
    call sparse_destroy(solver)
end subroutine fortsparse_csc_solve_adjoint
