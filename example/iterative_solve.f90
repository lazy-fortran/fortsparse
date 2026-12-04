program iterative_solve
    use fortsparse, only: dp, csr_t, pcg_params_t, pcg_handle_t, fortsparse_status_t, &
        pcg_setup, pcg_solve, pcg_destroy, status_ok, PCG_JACOBI, PCG_IC0, PCG_AMG
    use fortplot, only: wp, figure, plot, xlabel, ylabel, title, legend, &
        set_yscale, savefig
    implicit none
    integer, parameter :: m = 40, n = m*m, max_steps = 300
    integer, parameter :: kinds(3) = [PCG_JACOBI, PCG_IC0, PCG_AMG]
    character(len=6), parameter :: names(3) = ["Jacobi", "IC(0) ", "AMG   "]
    character(len=*), parameter :: styles(3) = ["-o", "-s", "-^"]
    type(csr_t) :: a
    type(pcg_params_t) :: params
    type(pcg_handle_t) :: handle
    type(fortsparse_status_t) :: info
    real(dp) :: b(n), x(n), history(0:max_steps)
    integer :: k, p, used, last

    call poisson_2d(m, a)
    b = 1.0_dp
    call figure(figsize=[6.0_wp, 4.0_wp])
    print '(a)', "preconditioner  iterations  ||b - A x|| / ||b||"
    do p = 1, size(kinds)
        params%preconditioner = kinds(p)
        params%rtol = 1.0e-8_dp
        call pcg_setup(a, params, handle, info)
        if (.not. status_ok(info)) error stop "setup failed"

        ! Residual after k steps: restart from zero with a limit of k steps.
        history(0) = 1.0_dp
        last = max_steps
        do k = 1, max_steps
            params%max_iterations = k
            x = 0.0_dp
            call pcg_solve(handle, params, b, x, info, used, history(k))
            if (status_ok(info)) then
                last = k
                exit
            end if
        end do
        print '(a14, i12, es20.2)', names(p), last, history(last)
        call plot([(real(k, wp), k = 0, last)], real(history(:last), wp), &
            label=trim(names(p)), linestyle=styles(p), markersize=3.0_wp)
        call pcg_destroy(handle)
    end do
    call set_yscale("log")
    call xlabel("PCG iteration")
    call ylabel("relative residual")
    call title("5-point Laplacian, 40 x 40 grid")
    call legend(loc="upper right")
    call savefig("iterative_convergence.png")

contains

    ! 5-point Laplacian on an m x m grid in CSR, columns increasing per row
    subroutine poisson_2d(m, a)
        integer, intent(in) :: m
        type(csr_t), intent(out) :: a
        integer, parameter :: di(5) = [0, -1, 0, 1, 0], dj(5) = [-1, 0, 0, 0, 1]
        integer :: i, j, s, t
        a%nrow = m*m
        a%ncol = m*m
        allocate (a%row_ptr(m*m + 1), a%col(5*m*m), a%val(5*m*m))
        t = 0
        a%row_ptr(1) = 1
        do j = 1, m
            do i = 1, m
                do s = 1, 5
                    if (min(i + di(s), j + dj(s)) < 1 .or. &
                        max(i + di(s), j + dj(s)) > m) cycle
                    t = t + 1
                    a%col(t) = i + di(s) + (j + dj(s) - 1)*m
                    a%val(t) = merge(4.0_dp, -1.0_dp, s == 3)
                end do
                a%row_ptr(i + (j - 1)*m + 1) = t + 1
            end do
        end do
        a%col = a%col(:t)
        a%val = a%val(:t)
    end subroutine poisson_2d

end program iterative_solve
