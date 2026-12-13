!> One SuiteSparse Matrix Collection matrix (test-cmake/corpus/README.md):
!> scaled backward error of the native solve against the bound, the same
!> error of every built external backend for comparison, and for symmetric
!> matrices the native LDL^T inertia against dense eigenvalues from LAPACK
!> DSYEV, an independent oracle. A matrix marked singular, which the
!> external backends refuse as well, must give FORTSPARSE_SINGULAR and an
!> inertia that is not reported as reliable.
!>
!> Usage: test_fortsparse_corpus MATRIX.mtx [singular]
program test_fortsparse_corpus
    use fortsparse
#ifdef FORTSPARSE_CORPUS_MPI
    use fs_test_mpi, only: test_mpi_init, test_mpi_finalize
#endif
    implicit none
    ! Normwise backward error bound after iterative refinement, in units of eps.
    real(dp), parameter :: eta_bound = 64.0_dp
    integer, parameter :: externals(3) = [FORTSPARSE_BACKEND_SUPERLU, &
        FORTSPARSE_BACKEND_UMFPACK_IPC, FORTSPARSE_BACKEND_MUMPS]
    character(*), parameter :: external_names(3) = ['SuperLU', 'UMFPACK', 'MUMPS  ']
    character(4096) :: path
    type(csc_t) :: a
    type(fortsparse_status_t) :: status
    real(dp), allocatable :: x_true(:), b(:)
    character(16) :: expect
    logical :: symmetric, ok, native_ok, singular
    real(dp) :: eta
    integer :: i, k

#ifdef FORTSPARSE_CORPUS_MPI
    call test_mpi_init()
#endif
    if (command_argument_count() < 1) error stop 'usage: test_fortsparse_corpus MATRIX.mtx [singular]'
    call get_command_argument(1, path)
    expect = ''
    if (command_argument_count() > 1) call get_command_argument(2, expect)
    singular = expect == 'singular'
    call read_matrix_market(trim(path), a, symmetric)
    allocate (x_true(a%ncol))
    x_true = [(1 + 0.5_dp*sin(real(i, dp)), i=1, a%ncol)]
    b = csc_matvec(a, x_true)
    print '(a, i0, a, i0, a, l1)', 'n = ', a%nrow, ', nnz = ', a%nnz, ', symmetric = ', symmetric

    call solve(FORTSPARSE_BACKEND_NATIVE, eta, native_ok)
    if (singular) native_ok = status%code == FORTSPARSE_SINGULAR
    print '(a, es10.3, a)', 'native    eta/eps = ', eta/epsilon(1.0_dp), merge('     ', ' FAIL', native_ok)
    do k = 1, size(externals)
        call solve(externals(k), eta, ok)
        if (eta >= 0) print '(a, a8, a, es10.3)', 'reference ', external_names(k), ' eta/eps = ', &
            eta/epsilon(1.0_dp)
    end do
    if (symmetric) call check_inertia()
#ifdef FORTSPARSE_CORPUS_MPI
    call test_mpi_finalize()
#endif
    if (.not. native_ok) error stop 1

contains

    !> Factor, solve with refinement and return eta; eta = -1 for a backend
    !> that is not built. ok is false for a failed factor or an eta above bound.
    subroutine solve(backend, eta, ok)
        integer, intent(in) :: backend
        real(dp), intent(out) :: eta
        logical, intent(out) :: ok
        type(sparse_solver_t) :: solver
        real(dp), allocatable :: x(:)
        eta = -1
        ok = .false.
        solver%backend_id = backend
        solver%refine = .true.
        solver%options%symmetry = merge(FORTSPARSE_SYM_INDEFINITE, FORTSPARSE_SYM_GENERAL, symmetric)
        call sparse_factor(solver, a, status)
        if (status%code == FORTSPARSE_BACKEND_UNAVAILABLE) return
        if (.not. status_ok(status)) then
            print '(a, i0, 2a)', 'factor status ', status%code, ': ', trim(status%msg)
            eta = huge(eta)
            return
        end if
        allocate (x(a%ncol))
        call sparse_solve(solver, b, x, status)
        call sparse_free(solver)
        if (.not. status_ok(status)) then
            print '(a, i0, 2a)', 'solve status ', status%code, ': ', trim(status%msg)
            eta = huge(eta)
            return
        end if
        eta = backward_error(x)
        ok = eta <= eta_bound*epsilon(1.0_dp)
    end subroutine solve

    !> |A x - b|_inf / (|A|_inf |x|_inf + |b|_inf)
    real(dp) function backward_error(x) result(eta)
        real(dp), intent(in) :: x(:)
        real(dp) :: rows(a%nrow)
        integer :: j, p
        rows = 0
        do j = 1, a%ncol
            do p = a%col_ptr(j), a%col_ptr(j + 1) - 1
                rows(a%row_idx(p)) = rows(a%row_idx(p)) + abs(a%val(p))
            end do
        end do
        eta = maxval(abs(csc_matvec(a, x) - b))/(maxval(rows)*maxval(abs(x)) + maxval(abs(b)))
    end function backward_error

    !> Native LDL^T inertia against the signs of the DSYEV eigenvalues. An
    !> eigenvalue within 10 n eps |A|_F of zero leaves the sign undecided; then
    !> only the counts are printed.
    subroutine check_inertia()
        type(sparse_solver_t) :: solver
        real(dp), allocatable :: dense(:, :), w(:), work(:)
        real(dp) :: tau, query(1)
        integer(i8) :: neg, zero, pos
        integer :: reliability, info, j, p, n
        external :: dsyev
        n = a%nrow
        solver%backend_id = FORTSPARSE_BACKEND_NATIVE
        solver%options%symmetry = FORTSPARSE_SYM_INDEFINITE
        call sparse_factor(solver, a, status)
        call sparse_inertia(solver, neg, zero, pos, reliability, status)
        call sparse_free(solver)
        if (.not. status_ok(status)) then
            print '(2a)', 'native inertia unavailable: ', trim(status%msg)
            error stop 1
        end if
        if (singular .and. reliability == FORTSPARSE_INERTIA_RELIABLE) then
            print '(a)', 'FAIL: inertia of a singular matrix reported as reliable'
            error stop 1
        end if
        allocate (dense(n, n), w(n))
        dense = 0
        do j = 1, n
            do p = a%col_ptr(j), a%col_ptr(j + 1) - 1
                dense(a%row_idx(p), j) = a%val(p)
            end do
        end do
        tau = 10*n*epsilon(1.0_dp)*norm2(dense)
        call dsyev('N', 'U', n, dense, n, w, query, -1, info)
        allocate (work(int(query(1))))
        call dsyev('N', 'U', n, dense, n, w, work, size(work), info)
        if (info /= 0) error stop 'dsyev failed'
        print '(a, 3(i0, 1x), a, i0)', 'native inertia (-, 0, +) = ', neg, zero, pos, &
            ' reliability ', reliability
        print '(a, 3(i0, 1x), a, i0)', 'dsyev  inertia (-, 0, +) = ', count(w < -tau), &
            count(abs(w) <= tau), count(w > tau), ' undecided ', count(abs(w) <= tau)
        if (count(abs(w) <= tau) > 0) return
        if (neg /= count(w < -tau) .or. pos /= count(w > tau) .or. zero /= 0) then
            print '(a)', 'FAIL: inertia differs from the eigenvalue signs'
            error stop 1
        end if
    end subroutine check_inertia

    !> Real coordinate Matrix Market, general or symmetric (lower triangle
    !> stored, expanded to both triangles).
    subroutine read_matrix_market(file, a, symmetric)
        character(*), intent(in) :: file
        type(csc_t), intent(out) :: a
        logical, intent(out) :: symmetric
        character(1024) :: line
        integer :: unit, m, n, nz, k, e
        integer, allocatable :: rows(:), cols(:)
        real(dp), allocatable :: vals(:)
        open (newunit=unit, file=file, status='old', action='read')
        read (unit, '(a)') line
        if (index(line, 'coordinate') == 0 .or. index(line, ' real') == 0) &
            error stop 'expected a real coordinate Matrix Market file'
        symmetric = index(line, 'symmetric') > 0
        do
            read (unit, '(a)') line
            if (line(1:1) /= '%') exit
        end do
        read (line, *) m, n, nz
        allocate (rows(2*nz), cols(2*nz), vals(2*nz))
        e = 0
        do k = 1, nz
            e = e + 1
            read (unit, *) rows(e), cols(e), vals(e)
            if (symmetric .and. rows(e) /= cols(e)) then
                rows(e + 1) = cols(e)
                cols(e + 1) = rows(e)
                vals(e + 1) = vals(e)
                e = e + 1
            end if
        end do
        close (unit)
        call csc_from_triplet(m, n, rows(:e), cols(:e), vals(:e), a, status)
        if (.not. status_ok(status)) error stop 'invalid matrix'
    end subroutine read_matrix_market

end program test_fortsparse_corpus
