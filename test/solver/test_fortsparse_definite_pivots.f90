!> Supernodal LU of drift with weak collisions on a grid: centred drift in a
!> periodic angle, skew and of either sign, and diffusion of size nu across it.
!> A + A^T is definite, so LU needs no exchanges. The rings are odd: a row
!> matching on the drift entries shifts every row of a ring by one, and
!> max|U|/max|A| reached 2e23 at nu = 3e-5.
program test_fortsparse_definite_pivots
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsparse, only: csc_t, csc_from_triplet, sparse_solver_t, sparse_factor, &
        sparse_refactor, sparse_solve, sparse_destroy, sparse_factor_stats, &
        sparse_factor_stats_t, fortsparse_status_t, FORTSPARSE_OK, &
        FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_LU_SUPERNODAL
    implicit none
    integer, parameter :: levels = 48, ring = 351, n = levels*ring
    type(sparse_solver_t) :: solver
    integer :: failures
    failures = 0
    solver%backend_id = FORTSPARSE_BACKEND_NATIVE
    solver%options%lu_method = FORTSPARSE_LU_SUPERNODAL
    call drift(3.0e-5_dp, 1.0_dp, .true.)
    ! New values under the retained analysis: the other sign of the matrix, and
    ! a diagonal too weak to pivot on, which needs the matching.
    call drift(3.0e-5_dp, -1.0_dp, .false.)
    call drift(1.0e-12_dp, 1.0_dp, .false.)
    call sparse_destroy(solver)
    if (failures > 0) error stop 'test_fortsparse_definite_pivots failed'
    print '(a)', 'All definite pivot tests passed!'
contains
    subroutine drift(nu, sgn, first)
        real(dp), intent(in) :: nu, sgn
        logical, intent(in) :: first
        type(csc_t) :: a
        type(sparse_factor_stats_t) :: stats
        type(fortsparse_status_t) :: st, sts
        integer :: rows(8*n), cols(8*n)
        real(dp) :: vals(8*n), x(n), b(n), size_b(n), rate, face, error
        integer :: l, i, j, k, nt, here, next, above
        nt = 0
        do l = 1, levels
            ! The drift reverses inside the grid, where collisions decide.
            rate = (real(l, dp)-0.37_dp*levels)/levels
            face = nu*levels*real(l, dp)
            do i = 1, ring
                here = (l-1)*ring+i
                next = (l-1)*ring+modulo(i, ring)+1
                rows(nt+1:nt+3) = [here, next, here]
                cols(nt+1:nt+3) = [next, here, here]
                vals(nt+1:nt+3) = sgn*[rate/2, -rate/2, -face]
                nt = nt+3
                if (l == levels) cycle
                above = here+ring
                rows(nt+1:nt+3) = [above, here, above]
                cols(nt+1:nt+3) = [above, above, here]
                vals(nt+1:nt+3) = sgn*[-face, face, face]
                nt = nt+3
            end do
        end do
        call csc_from_triplet(n, n, rows(:nt), cols(:nt), vals(:nt), a, st)
        b = [(sin(0.7_dp*i)+0.2_dp, i=1, n)]
        if (first) then
            call sparse_factor(solver, a, st)
        else
            call sparse_refactor(solver, a, st)
        end if
        x = 0.0_dp
        if (st%code == FORTSPARSE_OK) call sparse_solve(solver, b, x, st)
        call sparse_factor_stats(solver, stats, sts)
        size_b = abs(b)
        do j = 1, n
            do k = a%col_ptr(j), a%col_ptr(j+1)-1
                i = a%row_idx(k)
                b(i) = b(i)-a%val(k)*x(j)
                size_b(i) = size_b(i)+abs(a%val(k)*x(j))
            end do
        end do
        error = maxval(abs(b)/size_b)
        print '(a,2es9.1,i3,l2,1x,a,2es9.1)', &
            'nu, sign, status, fallback, growth, backward error', nu, sgn, st%code, &
            stats%lu_fallback, trim(stats%lu_fallback_reason), stats%pivot_growth, error
        if (st%code /= FORTSPARSE_OK .or. stats%lu_fallback) failures = failures+1
        ! Growth times rounding bounds the componentwise backward error.
        if (.not. error < 64*epsilon(1.0_dp)*max(1.0_dp, stats%pivot_growth)) &
            failures = failures+1
    end subroutine drift
end program test_fortsparse_definite_pivots
