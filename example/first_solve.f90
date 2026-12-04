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
