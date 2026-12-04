program assembly
    use fortsparse, only: dp, csc_t, csc_triplet_plan_t, fortsparse_status_t, &
        csc_from_triplet, csc_triplet_plan_build, csc_triplet_plan_apply, &
        csc_matvec, status_ok
    use fortplot, only: wp, figure, plot, xlabel, ylabel, title, xlim, ylim, &
        set_xticks, set_yticks, savefig
    implicit none
    integer, parameter :: m = 8, n = m*m
    integer, allocatable :: rows(:), cols(:)
    real(dp), allocatable :: vals(:)
    type(csc_t) :: a
    type(csc_triplet_plan_t) :: plan
    type(fortsparse_status_t) :: status
    integer :: k

    ! Graph Laplacian of an m x m grid plus the identity: every grid edge
    ! (p, q) adds the 2 x 2 block [1 -1; -1 1], every node adds 1.
    call edge_triplets()
    call csc_from_triplet(n, n, rows, cols, vals, a, status)
    if (.not. status_ok(status)) error stop "invalid matrix"
    print '(a, i0, a, i0)', "n = ", a%nrow, ", triplets = ", size(vals)
    print '(a, i0, a)', "nnz = ", a%nnz, " (duplicates summed)"
    print '(a, f6.2)', "max row sum = ", maxval(csc_matvec(a, [(1.0_dp, k = 1, n)]))

    ! Same coordinates, new values: reuse the pattern.
    call csc_triplet_plan_build(n, n, rows, cols, plan, status)
    call csc_triplet_plan_apply(plan, 2.0_dp*vals, a, status)
    if (.not. status_ok(status)) error stop "plan apply failed"
    print '(a, f6.2)', "max row sum after rescaling = ", &
        maxval(csc_matvec(a, [(1.0_dp, k = 1, n)]))

    call spy(a, "assembly_pattern.png")

contains

    subroutine edge_triplets()
        integer :: i, j, p
        allocate (rows(0), cols(0), vals(0))
        do j = 1, m
            do i = 1, m
                p = i + (j - 1)*m
                rows = [rows, p]
                cols = [cols, p]
                vals = [vals, 1.0_dp]
                if (i < m) call add_edge(p, p + 1)
                if (j < m) call add_edge(p, p + m)
            end do
        end do
    end subroutine edge_triplets

    subroutine add_edge(p, q)
        integer, intent(in) :: p, q
        rows = [rows, p, q, p, q]
        cols = [cols, p, q, q, p]
        vals = [vals, 1.0_dp, 1.0_dp, -1.0_dp, -1.0_dp]
    end subroutine add_edge

    subroutine spy(a, file)
        type(csc_t), intent(in) :: a
        character(len=*), intent(in) :: file
        real(wp), allocatable :: x(:), y(:)
        real(wp), parameter :: ticks(5) = [1, 16, 32, 48, 64]
        character(len=2), parameter :: labels(5) = ["1 ", "16", "32", "48", "64"]
        integer :: j, k
        allocate (x(a%nnz), y(a%nnz))
        do j = 1, a%ncol
            do k = a%col_ptr(j), a%col_ptr(j + 1) - 1
                x(k) = j
                y(k) = -a%row_idx(k)
            end do
        end do
        call figure(figsize=[5.0_wp, 5.0_wp])
        call plot(x, y, linestyle="none", marker="s", markersize=3.0_wp)
        call xlim(0.0_wp, real(a%ncol + 1, wp))
        call ylim(-real(a%nrow + 1, wp), 0.0_wp)
        call set_xticks(ticks, labels)
        call set_yticks(-ticks, labels)
        call xlabel("column")
        call ylabel("row")
        call title("Stored entries of A (row down, column right)")
        call savefig(file)
    end subroutine spy

end program assembly
