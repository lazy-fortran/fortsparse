program test_fortsparse_csc_rule
    !! The plain-argument solve and its derivatives on a non-symmetric
    !! tridiagonal 50 x 50 matrix: the solve against its residual, the
    !! tangent against central differences, the adjoint identity
    !! <x_b, x_d> = <b_b, b_d> + <val_b, val_d>, the adjoint adding to its
    !! outputs, status 3 with NaN outputs for a singular matrix, and that a
    !! call entered with a failure keeps it.
    use, intrinsic :: iso_fortran_env, only: error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use fortsparse, only: dp
    use fortsparse_csc_rule, only: fortsparse_csc_solve, fortsparse_csc_solve_tangent, &
        fortsparse_csc_solve_adjoint
    implicit none

    integer, parameter :: n = 50
    integer :: col_ptr(n + 1), nnz, i, j, k, failures, info
    integer, allocatable :: row_idx(:)
    real(dp), allocatable :: val(:), val_d(:), val_b(:), val_plus(:), val_minus(:)
    real(dp) :: b(n), b_d(n), x(n), x_d(n), x_b(n), b_b(n), r(n)
    real(dp) :: x_plus(n), x_minus(n), lhs, rhs, h

    failures = 0
    ! Column j holds rows j-1, j, j+1: diagonal 4, below 1 + 0.1 j, above -1.
    nnz = 3*n - 2
    allocate (row_idx(nnz), val(nnz), val_d(nnz), val_b(nnz), val_plus(nnz), &
        val_minus(nnz))
    k = 0
    col_ptr(1) = 1
    do j = 1, n
        do i = max(1, j - 1), min(n, j + 1)
            k = k + 1
            row_idx(k) = i
            if (i == j) then
                val(k) = 4.0_dp
            else if (i > j) then
                val(k) = 1.0_dp + 0.1_dp*j
            else
                val(k) = -1.0_dp
            end if
            val_d(k) = sin(0.3_dp*k)
        end do
        col_ptr(j + 1) = k + 1
    end do
    do i = 1, n
        b(i) = cos(0.2_dp*i)
        b_d(i) = 0.5_dp - 0.01_dp*i
        x_b(i) = 1.0_dp + sin(0.1_dp*i)
    end do

    info = 0

    call fortsparse_csc_solve(n, nnz, col_ptr, row_idx, val, b, x, info)
    r = -b
    do j = 1, n
        do k = col_ptr(j), col_ptr(j + 1) - 1
            r(row_idx(k)) = r(row_idx(k)) + val(k)*x(j)
        end do
    end do
    call check(maxval(abs(r)) <= 1.0e-13_dp, "solve residual")

    info = 0

    call fortsparse_csc_solve_tangent(n, nnz, col_ptr, row_idx, val, x, val_d, b_d, x_d, info)
    h = 1.0e-6_dp
    val_plus = val + h*val_d
    val_minus = val - h*val_d
    info = 0
    call fortsparse_csc_solve(n, nnz, col_ptr, row_idx, val_plus, b + h*b_d, x_plus, info)
    info = 0
    call fortsparse_csc_solve(n, nnz, col_ptr, row_idx, val_minus, b - h*b_d, x_minus, info)
    call check(maxval(abs(x_d - (x_plus - x_minus)/(2*h))) <= 1.0e-8_dp, &
        "tangent against central differences")

    b_b = 0.0_dp
    val_b = 0.0_dp
    info = 0
    call fortsparse_csc_solve_adjoint(n, nnz, col_ptr, row_idx, val, x, x_b, val_b, b_b, info)
    lhs = dot_product(x_b, x_d)
    rhs = dot_product(b_b, b_d) + dot_product(val_b, val_d)
    call check(abs(lhs - rhs) <= 1.0e-12_dp*abs(lhs), "adjoint identity")
    info = 0
    call fortsparse_csc_solve_adjoint(n, nnz, col_ptr, row_idx, val, x, x_b, val_b, b_b, info)
    call check(abs(dot_product(b_b, b_d) + dot_product(val_b, val_d) - 2*rhs) <= &
        1.0e-12_dp*abs(rhs), "adjoint adds to its outputs")

    val = 0.0_dp
    info = 0
    call fortsparse_csc_solve(n, nnz, col_ptr, row_idx, val, b, x, info)
    call check(info == 3 .and. all(ieee_is_nan(x)), "singular matrix gives status 3 and NaN")
    info = 2
    val = 1.0_dp
    call fortsparse_csc_solve(n, nnz, col_ptr, row_idx, val, b, x, info)
    call check(info == 2 .and. all(ieee_is_nan(x)), "an earlier failure is kept")

    if (failures > 0) error stop 1
    print '(a)', "test_fortsparse_csc_rule: all checks passed"

contains

    subroutine check(condition, what)
        logical, intent(in) :: condition
        character(*), intent(in) :: what
        if (.not. condition) then
            write (error_unit, '(a)') "FAIL: "//what
            failures = failures + 1
        end if
    end subroutine check
end program test_fortsparse_csc_rule
