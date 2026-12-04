program test_amd_aat_count
    ! The A+A^T entry count of a pattern whose nnz fits 32-bit indices while
    ! the count does not: the strictly lower triangle of order n, with
    ! n (n - 1) > huge(int32) and n (n - 1)/2 < huge(int32). The 32-bit
    ! ordering sizes its graph from this count and routes larger graphs to
    ! the 64-bit ordering.
    use, intrinsic :: iso_c_binding, only: c_int
    use, intrinsic :: iso_fortran_env, only: int32, int64
    use fortsparse_amd_i32, only: amd_aat
    implicit none
    integer(int32), parameter :: n = 46342
    integer(c_int), allocatable :: ptr(:), row(:)
    integer(int32), allocatable :: len(:), tp(:)
    integer(int64) :: count, p
    integer(int32) :: j, i

    if (int(n, int64)*(n - 1) <= huge(0_int32)) error stop 'count within int32'
    allocate (ptr(n + 1), row(int(n, int64)*(n - 1)/2), len(n), tp(n))
    p = 0
    ptr(1) = 1
    do j = 1, n
        do i = j + 1, n
            p = p + 1
            row(p) = i
        end do
        ptr(j + 1) = int(p + 1, c_int)
    end do
    count = amd_aat(n, ptr, row, len, tp)
    if (count /= int(n, int64)*(n - 1)) then
        print *, 'A+A^T count', count, 'expected', int(n, int64)*(n - 1)
        error stop 1
    end if
    if (len(1) /= n - 1 .or. len(n) /= n - 1) error stop 'column counts'
end program
