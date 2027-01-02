module fortsparse_csc_sum
    !! Repeated assembly of a real CSC matrix entry by entry into a pattern that
    !! only grows. The entries may come in any order and be different ones every time;
    !! those that the pattern lacks are kept aside and join it in finish. A matrix
    !! assembled again costs one search per entry, no sorting, and keeps its pattern,
    !! so that a factorization of it can keep its analysis.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsparse_kinds, only: dp
    use fortsparse_status, only: fortsparse_status_t, status_set, FORTSPARSE_OK, &
        FORTSPARSE_INVALID_MATRIX
    use fortsparse_csc, only: csc_t, csc_from_triplet
    !$ use omp_lib, only: omp_get_thread_num, omp_get_max_threads
    implicit none
    private

    !> Places that every thread remembers, a power of two.
    integer, parameter :: REMEMBERED = 2**15

    !> What one thread remembers and could not place.
    type :: hand_t
        integer :: top = 0
        integer, allocatable :: row(:), col(:)
        real(dp), allocatable :: value(:)
        !> Row, column and place of the entries found last.
        integer, allocatable :: known(:, :)
    end type hand_t

    type, public :: csc_sum_t
        !> The matrix, complete after finish. Entries added before are zero if nothing was
        !> added to them since start.
        type(csc_t) :: a
        !> Row that takes the entries of row i, 0 for none of them. Absent: every row its own.
        integer, allocatable :: into(:)
        !> The last finish had to extend the pattern.
        logical :: grown = .false.
        type(hand_t), allocatable, private :: hand(:)
    contains
        procedure :: start => sum_start
        procedure :: add => sum_add
        procedure :: finish => sum_finish
        procedure :: add_column => sum_add_column
    end type csc_sum_t
contains

    !> Zero matrix, in the pattern so far if the shape is the same. Not inside a parallel
    !> region. The rows of into, if any, are set after it.
    subroutine sum_start(self, nrow, ncol)
        class(csc_sum_t), intent(inout) :: self
        integer, intent(in) :: nrow, ncol
        integer :: threads, t, k
        threads = 1
        !$ threads = omp_get_max_threads()
        if (allocated(self%into)) deallocate(self%into)
        if (.not. allocated(self%a%col_ptr) .or. self%a%nrow /= nrow .or. &
            self%a%ncol /= ncol) then
            if (allocated(self%hand)) deallocate(self%hand)
            self%a%nrow = nrow
            self%a%ncol = ncol
            self%a%nnz = 0
            self%a%col_ptr = [(1, k=1, ncol+1)]
            self%a%row_idx = [integer ::]
            self%a%val = [real(dp) ::]
        end if
        if (allocated(self%hand)) then
            if (size(self%hand) < threads) deallocate(self%hand)
        end if
        if (.not. allocated(self%hand)) allocate(self%hand(threads))
        do t = 1, threads
            self%hand(t)%top = 0
        end do
        !$omp parallel do schedule(static)
        do k = 1, self%a%nnz
            self%a%val(k) = 0.0_dp
        end do
    end subroutine sum_start

    !> Adds value to the entry (row, col). Threads of one parallel region may
    !> add at the same time if none adds to a column of another.
    subroutine sum_add(self, row, col, value)
        class(csc_sum_t), intent(inout) :: self
        integer, intent(in) :: row, col
        real(dp), intent(in) :: value
        integer :: i, lo, hi, mid, slot, me
        i = row
        if (allocated(self%into)) i = self%into(row)
        if (i == 0) return
        me = 1
        !$ me = omp_get_thread_num()+1
        associate (hand => self%hand(me))
            if (.not. allocated(hand%known)) allocate(hand%known(3, 0:REMEMBERED-1), source=0)
            slot = int(iand(i+2654435_int64*col, REMEMBERED-1_int64))
            if (hand%known(1, slot) == i .and. hand%known(2, slot) == col) then
                lo = hand%known(3, slot)
            else
                lo = self%a%col_ptr(col)
                hi = self%a%col_ptr(col+1)
                ! First row that is not below i.
                do while (lo < hi)
                    mid = (lo+hi)/2
                    if (self%a%row_idx(mid) < i) then
                        lo = mid+1
                    else
                        hi = mid
                    end if
                end do
                if (lo < self%a%col_ptr(col+1)) then
                    if (self%a%row_idx(lo) /= i) lo = 0
                else
                    lo = 0
                end if
                if (lo == 0) then
                    call keep(hand, i, col, value)
                    return
                end if
                hand%known(:, slot) = [i, col, lo]
            end if
        end associate
        self%a%val(lo) = self%a%val(lo)+value
    end subroutine sum_add

    !> Adds the column work(1:nrow) whose rows(:top), each of them once, may be nonzero, and
    !> clears them. The first matrix keeps their zeros too. The rows are not sent through into. For a caller that is the only one to
    !> add to this column.
    subroutine sum_add_column(self, col, work, rows, top)
        class(csc_sum_t), intent(inout) :: self
        integer, intent(in) :: col, rows(:), top
        real(dp), intent(inout) :: work(:)
        integer :: k, me
        do k = self%a%col_ptr(col), self%a%col_ptr(col+1)-1
            self%a%val(k) = self%a%val(k)+work(self%a%row_idx(k))
            work(self%a%row_idx(k)) = 0.0_dp
        end do
        me = 1
        !$ me = omp_get_thread_num()+1
        do k = 1, top
            if (self%a%nnz > 0 .and. .not. abs(work(rows(k))) > 0.0_dp) cycle
            call keep(self%hand(me), rows(k), col, work(rows(k)))
            work(rows(k)) = 0.0_dp
        end do
    end subroutine sum_add_column

    subroutine keep(hand, row, col, value)
        type(hand_t), intent(inout) :: hand
        integer, intent(in) :: row, col
        real(dp), intent(in) :: value
        integer, allocatable :: more(:)
        real(dp), allocatable :: longer(:)
        integer :: room
        if (.not. allocated(hand%row)) allocate(hand%row(1024), hand%col(1024), &
            hand%value(1024))
        room = size(hand%row)
        if (hand%top == room) then
            allocate(more(2*room))
            more(:room) = hand%row
            call move_alloc(more, hand%row)
            allocate(more(2*room))
            more(:room) = hand%col
            call move_alloc(more, hand%col)
            allocate(longer(2*room))
            longer(:room) = hand%value
            call move_alloc(longer, hand%value)
        end if
        hand%top = hand%top+1
        hand%row(hand%top) = row
        hand%col(hand%top) = col
        hand%value(hand%top) = value
    end subroutine keep

    !> Joins the entries kept aside to the pattern. More may be added afterwards, up to the next
    !> finish. Not inside a parallel region.
    subroutine sum_finish(self, status)
        class(csc_sum_t), intent(inout) :: self
        type(fortsparse_status_t), intent(out) :: status
        type(csc_t) :: both
        integer, allocatable :: row(:), col(:)
        real(dp), allocatable :: value(:)
        integer :: t, j, top
        call status_set(status, FORTSPARSE_INVALID_MATRIX, 'csc_sum: finish before start')
        if (.not. allocated(self%hand)) return
        call status_set(status, FORTSPARSE_OK, '')
        top = sum(self%hand%top)
        self%grown = top > 0
        if (top == 0) return
        allocate(row(self%a%nnz+top), col(self%a%nnz+top), value(self%a%nnz+top))
        do j = 1, self%a%ncol
            col(self%a%col_ptr(j):self%a%col_ptr(j+1)-1) = j
        end do
        row(:self%a%nnz) = self%a%row_idx
        value(:self%a%nnz) = self%a%val
        top = self%a%nnz
        do t = 1, size(self%hand)
            associate (h => self%hand(t))
                if (allocated(h%known)) h%known = 0
                if (h%top == 0) cycle
                row(top+1:top+h%top) = h%row(:h%top)
                col(top+1:top+h%top) = h%col(:h%top)
                value(top+1:top+h%top) = h%value(:h%top)
                top = top+h%top
                h%top = 0
                deallocate(h%row, h%col, h%value)
            end associate
        end do
        call csc_from_triplet(self%a%nrow, self%a%ncol, row, col, value, both, status)
        if (status%code == FORTSPARSE_OK) self%a = both
    end subroutine sum_finish
end module fortsparse_csc_sum
