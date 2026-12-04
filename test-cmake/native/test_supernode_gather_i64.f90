program test_supernode_gather_i64
    ! Row union of columns whose entries lie beyond position huge(int32) of a
    ! column structure, as in the symmetrized pattern of the supernodal LU
    ! once A + A^T has more than huge(int32) entries. Column 1 fills
    ! positions 1..huge(int32) and is not gathered, so its pages stay
    ! untouched and the test needs only the address space of 8.6 GB. The
    ! elimination tree of a tridiagonal pattern checks the 64-bit pointer
    ! specific of the symbolic counts.
    use, intrinsic :: iso_fortran_env, only: int32, int64
    use fortsparse_native_supernode_schedule, only: supernode_gather_rows
    use fortsparse_native_symbolic, only: native_symbolic_counts
    use fortsparse_status, only: fortsparse_status_t, status_ok
    implicit none
    integer(int32), parameter :: n = 8
    integer(int64), parameter :: base = huge(0_int32)
    integer(int32), parameter :: expected(*) = [2, 3, 5, 6, 7, 8]
    integer(int32), allocatable :: rows(:)
    integer(int64) :: ptr(n + 1)
    integer(int32) :: mark(n), rowlist(n), q, j, parent(n), count(n)
    integer(int64) :: tptr(n + 1)
    integer(int32) :: trows(3*n - 2)
    type(fortsparse_status_t) :: status

    allocate (rows(base + 8_int64))
    ptr = base + 9_int64
    ptr(1:3) = [1_int64, base + 1_int64, base + 5_int64]
    rows(base + 1:base + 8) = [1, 2, 5, 7, 3, 5, 6, 8]
    mark = 0
    q = 0
    call supernode_gather_rows(2, 3, ptr, rows, 1, mark, rowlist, q)
    if (q /= size(expected)) then
        print *, 'row count', q, 'expected', size(expected)
        error stop 1
    end if
    if (any(rowlist(1:q) /= expected)) then
        print *, 'rows', rowlist(1:q), 'expected', expected
        error stop 1
    end if

    tptr(1) = 1
    do j = 1, n
        q = int(tptr(j))
        if (j > 1) then
            trows(q) = j - 1
            q = q + 1
        end if
        trows(q) = j
        if (j < n) trows(q + 1) = j + 1
        tptr(j + 1) = tptr(j) + merge(1, 0, j > 1) + 1 + merge(1, 0, j < n)
    end do
    call native_symbolic_counts(n, tptr, trows, parent, count, status)
    if (.not. status_ok(status)) error stop 'symbolic counts status'
    if (any(parent /= [(j + 1, j = 1, n - 1), 0])) error stop 'elimination tree'
    if (any(count /= [(1, j = 1, n - 1), 0])) error stop 'column counts'
end program
