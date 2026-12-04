program direct_solve
    use fortsparse, only: dp, csc_t, sparse_solver_t, sparse_factor_stats_t, &
        fortsparse_status_t, csc_from_triplet, csc_matvec, sparse_factor, &
        sparse_refactor, sparse_solve, sparse_solve_block, sparse_factor_stats, &
        sparse_free, status_ok, FORTSPARSE_SYM_SPD, FORTSPARSE_ORDER_NATURAL, &
        FORTSPARSE_ORDER_AMD, FORTSPARSE_ORDER_ND
    implicit none
    integer, parameter :: m = 60, n = m*m
    integer, parameter :: orders(3) = [FORTSPARSE_ORDER_NATURAL, &
        FORTSPARSE_ORDER_AMD, FORTSPARSE_ORDER_ND]
    character(len=7), parameter :: names(3) = ["natural", "AMD    ", "ND     "]
    type(csc_t) :: a
    type(sparse_solver_t) :: solver
    type(sparse_factor_stats_t) :: stats
    type(fortsparse_status_t) :: status
    real(dp) :: x(n), b(n), bb(n, 2), xx(n, 2)
    integer :: k

    call poisson_2d(m, 0.0_dp, a)
    print '(a, i0, a, i0)', "5-point Laplacian on a 60 x 60 grid: n = ", n, &
        ", nnz(A) = ", a%nnz

    ! Fill of the Cholesky factor for three fill-reducing orderings
    print '(a)', "ordering  nnz(L)"
    do k = 1, size(orders)
        solver%options%symmetry = FORTSPARSE_SYM_SPD
        solver%options%ordering = orders(k)
        call sparse_factor(solver, a, status)
        call check("factor")
        call sparse_factor_stats(solver, stats, status)
        print '(a8, i8)', names(k), stats%factor_nnz
        call sparse_free(solver)
    end do

    ! Factor once, solve one and two right-hand sides
    solver%options%symmetry = FORTSPARSE_SYM_SPD
    call sparse_factor(solver, a, status)
    call check("factor")
    b = 1.0_dp
    call sparse_solve(solver, b, x, status)
    call check("solve")
    print '(a, es9.2)', "relative residual           ", residual(a, x, b)
    bb(:, 1) = b
    bb(:, 2) = [(real(k, dp)/n, k = 1, n)]
    call sparse_solve_block(solver, bb, xx, status)
    call check("block solve")
    print '(a, 2es10.2)', "block residuals            ", &
        residual(a, xx(:, 1), bb(:, 1)), residual(a, xx(:, 2), bb(:, 2))

    ! New values on the same pattern: reuse ordering and symbolic analysis
    call poisson_2d(m, 1.0_dp, a)
    call sparse_refactor(solver, a, status)
    call check("refactor")
    call sparse_solve(solver, b, x, status)
    print '(a, es9.2)', "relative residual, shifted  ", residual(a, x, b)
    call sparse_free(solver)

contains

    ! A = L + shift I with the 5-point Laplacian L on an m x m grid
    subroutine poisson_2d(m, shift, a)
        integer, intent(in) :: m
        real(dp), intent(in) :: shift
        type(csc_t), intent(out) :: a
        integer, parameter :: di(5) = [0, -1, 1, 0, 0], dj(5) = [0, 0, 0, -1, 1]
        integer :: rows(5*m*m), cols(5*m*m), i, j, s, t
        real(dp) :: vals(5*m*m)
        t = 0
        do j = 1, m
            do i = 1, m
                do s = 1, 5
                    if (min(i + di(s), j + dj(s)) < 1 .or. &
                        max(i + di(s), j + dj(s)) > m) cycle
                    t = t + 1
                    rows(t) = i + (j - 1)*m
                    cols(t) = i + di(s) + (j + dj(s) - 1)*m
                    vals(t) = merge(4.0_dp + shift, -1.0_dp, s == 1)
                end do
            end do
        end do
        call csc_from_triplet(m*m, m*m, rows(:t), cols(:t), vals(:t), a, status)
        call check("assembly")
    end subroutine poisson_2d

    real(dp) function residual(a, x, b)
        type(csc_t), intent(in) :: a
        real(dp), intent(in) :: x(:), b(:)
        residual = norm2(b - csc_matvec(a, x))/norm2(b)
    end function residual

    subroutine check(step)
        character(len=*), intent(in) :: step
        if (.not. status_ok(status)) then
            print '(3a)', step, ": ", trim(status%msg)
            error stop
        end if
    end subroutine check

end program direct_solve
