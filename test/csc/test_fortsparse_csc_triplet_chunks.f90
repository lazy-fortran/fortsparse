program test_fortsparse_csc_triplet_chunks
    ! Triplets compressed slice by slice and summed must give the matrix of a
    ! single compression: the path csc_from_triplet takes for more than 2**30
    ! triplets, here with slices of 1 to 3000 triplets of a 3000-triplet set.
    ! Duplicates of one (row, col) fall into different slices.
    use fortsparse_kinds, only: dp
    use fortsparse_csc, only: csc_t, csc_from_triplet, csc_from_triplet_chunked
    use fortsparse_status, only: fortsparse_status_t, status_ok
    implicit none
    integer, parameter :: nrow = 37, ncol = 23, ntrip = 3000
    integer, parameter :: chunks(*) = [1, 2, 7, 999, 2999, 3000, 5000]
    integer :: rows(ntrip), cols(ntrip), k, nseed
    real(dp) :: vals(ntrip), u(ntrip)
    type(csc_t) :: A, B
    type(fortsparse_status_t) :: status

    call random_seed(size=nseed)
    call random_seed(put=[(17 + k, k = 1, nseed)])
    call random_number(u)
    rows = 1 + int(u*nrow)
    call random_number(u)
    cols = 1 + int(u*ncol)
    call random_number(vals)
    vals = vals - 0.5_dp
    call csc_from_triplet(nrow, ncol, rows, cols, vals, A, status)
    if (.not. status_ok(status)) error stop 'single compression'
    if (A%nnz >= ntrip) error stop 'no duplicates in the triplet set'
    do k = 1, size(chunks)
        call csc_from_triplet_chunked(nrow, ncol, rows, cols, vals, chunks(k), B, &
            status)
        if (.not. status_ok(status)) error stop 'chunked compression'
        if (B%nnz /= A%nnz .or. size(B%row_idx) /= A%nnz) then
            print *, 'chunk', chunks(k), 'nnz', B%nnz, 'expected', A%nnz
            error stop 1
        end if
        if (any(B%col_ptr /= A%col_ptr) .or. any(B%row_idx /= A%row_idx)) then
            print *, 'chunk', chunks(k), 'pattern differs'
            error stop 1
        end if
        if (maxval(abs(B%val - A%val)) > 1.0e-13_dp) then
            print *, 'chunk', chunks(k), 'values differ by', maxval(abs(B%val - A%val))
            error stop 1
        end if
    end do
    call csc_from_triplet_chunked(nrow, ncol, rows, cols, vals, 0, B, status)
    if (status_ok(status)) error stop 'chunk 0 accepted'
    print '(a)', 'chunked triplet compression matches the single compression'
    call large()
contains
    subroutine large()
        ! Enough triplets for several threads. Duplicates are summed in the order of
        ! the input, so the values equal those of a dense matrix bit by bit.
        integer, parameter :: n = 100000
        integer :: r(n), c(n), i, j
        real(dp) :: v(n), x(n), dense(nrow, ncol)
        call random_number(x); r = 1 + int(x*nrow)
        call random_number(x); c = 1 + int(x*ncol)
        call random_number(x); v = x - 0.5_dp
        call csc_from_triplet(nrow, ncol, r, c, v, A, status)
        if (.not. status_ok(status)) error stop 'large compression'
        if (A%nnz /= nrow*ncol) error stop 'large set does not fill the matrix'
        dense = 0
        do i = 1, n
            dense(r(i), c(i)) = dense(r(i), c(i)) + v(i)
        end do
        do j = 1, ncol
            do i = A%col_ptr(j), A%col_ptr(j + 1) - 1
                if (abs(A%val(i) - dense(A%row_idx(i), j)) > 0) error stop 'order of the sum'
            end do
        end do
        print '(a)', 'large triplet set matches the dense sum'
    end subroutine large
end program
