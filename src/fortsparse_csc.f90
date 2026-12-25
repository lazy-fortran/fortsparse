module fortsparse_csc
    !! Compressed sparse column (CSC) matrices with one-based indices, their
    !! assembly from coordinate triplets and basic operations.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_positive_inf
    use fortsparse_kinds, only: dp, i8
    use fortsparse_status, only: fortsparse_status_t, status_set, &
        FORTSPARSE_OK, FORTSPARSE_INVALID_MATRIX, FORTSPARSE_INDEX_OVERFLOW
    !$ use omp_lib, only: omp_get_thread_num, omp_get_max_threads, omp_get_num_threads
    implicit none
    private

    !> Matrices with fewer stored entries than this are multiplied serially.
    integer, parameter :: MATVEC_MIN_NNZ = 20000
    integer, parameter :: TRIPLET_MIN_NNZ = 20000
    !> Real triplet slice compressed with 32-bit positions; longer inputs are
    !> compressed slice by slice and summed.
    integer, parameter :: TRIPLET_CHUNK = 2**30
    !> Upper bound on the team size used by the matvec.
    integer, parameter :: MAXT = 512

    !> Compressed-sparse-column matrix, real double values.
    !> Indices are 1-based Fortran indices: col_ptr has size ncol+1,
    !> row_idx and val have size nnz, row_idx values lie in [1, nrow].
    type, public :: csc_t
        integer               :: nrow = 0
        integer               :: ncol = 0
        integer               :: nnz  = 0
        integer,  allocatable :: col_ptr(:)
        integer,  allocatable :: row_idx(:)
        real(dp), allocatable :: val(:)
    end type csc_t

    !> Compressed-sparse-column matrix, complex double values.
    type, public :: csc_z_t
        integer                  :: nrow = 0
        integer                  :: ncol = 0
        integer                  :: nnz  = 0
        integer,     allocatable :: col_ptr(:)
        integer,     allocatable :: row_idx(:)
        complex(dp), allocatable :: val(:)
    end type csc_z_t

    !> Coordinates and reduction order for repeated real triplet assemblies.
    type, public :: csc_triplet_plan_t
        private
        integer :: nrow = 0
        integer, allocatable :: col_ptr(:), row_idx(:)
        integer, allocatable :: order(:), group_start(:)
    end type csc_triplet_plan_t

    public :: csc_normalize_symmetric_raw
    public :: csc_from_triplet, csc_from_triplet_chunked
    public :: csc_triplet_plan_build, csc_triplet_plan_apply
    public :: csc_is_valid
    public :: csc_matvec
    public :: csc_matmul
    public :: csc_transpose
    public :: csc_conjugate_transpose

    interface csc_matmul
        module procedure csc_matmul_real
    end interface csc_matmul

    interface csc_transpose
        module procedure csc_transpose_real
    end interface csc_transpose

    !> Sparse matrix-vector product y = A x for real and complex matrices.
    interface csc_matvec
        module procedure csc_matvec_real
        module procedure csc_matvec_complex
    end interface csc_matvec

    !> COO -> CSC. Sums duplicate (row, col) entries and sorts row indices
    !> ascending within each column. Real and complex value arrays dispatch
    !> through this generic name.
    interface csc_from_triplet
        module procedure csc_from_triplet_real
        module procedure csc_from_triplet_complex
    end interface csc_from_triplet

    !> Structural validity check covering both real and complex matrices.
    interface csc_is_valid
        module procedure csc_is_valid_real
        module procedure csc_is_valid_complex
    end interface csc_is_valid

contains

    subroutine csc_normalize_symmetric_raw(n, col_ptr, row_idx, values, rtol, &
                                           max_entry_correction, status)
        ! Explicit caller-owned projection, never an implicit factor tolerance.
        ! Full, sorted, unique square CSC is checked before the first store.
        integer, intent(in) :: n, col_ptr(:), row_idx(:)
        real(dp), intent(inout) :: values(:)
        real(dp), intent(in) :: rtol
        real(dp), intent(out) :: max_entry_correction
        type(fortsparse_status_t), intent(out) :: status
        integer :: nz, column, entry, row, previous, reflected
        real(dp) :: scale, tolerance, correction
        max_entry_correction = 0.0_dp
        call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                        'symmetric normalization: invalid tolerance or CSC')
        if (.not. ieee_is_finite(rtol)) return
        if (rtol < 0.0_dp .or. rtol > 1.0_dp .or. n < 0) return
        if (n == huge(n) .or. size(values) == huge(n)) then
            call status_set(status, FORTSPARSE_INDEX_OVERFLOW, &
                            'symmetric normalization: pointer extent overflow')
            return
        end if
        nz = size(values)
        if (size(col_ptr) /= n + 1 .or. size(row_idx) /= nz) return
        if (col_ptr(1) /= 1 .or. col_ptr(n + 1) /= nz + 1) return
        ! Validate every pointer before using any pointer as an array bound.
        do column = 1, n
            if (col_ptr(column) < 1 .or. col_ptr(column) > nz + 1) return
            if (col_ptr(column + 1) < col_ptr(column)) return
        end do
        scale = 0.0_dp
        do column = 1, n
            previous = 0
            do entry = col_ptr(column), col_ptr(column + 1) - 1
                row = row_idx(entry)
                if (row <= previous .or. row > n) return
                if (.not. ieee_is_finite(values(entry))) return
                previous = row
                scale = max(scale, abs(values(entry)))
            end do
        end do
        tolerance = rtol*scale
        do column = 1, n
            do entry = col_ptr(column), col_ptr(column + 1) - 1
                row = row_idx(entry)
                if (row == column) cycle
                reflected = find_entry(column, row)
                if (reflected == 0) return
                correction = difference_bound(values(entry), values(reflected))
                max_entry_correction = max(max_entry_correction, correction)
            end do
        end do
        call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                        'symmetric normalization: asymmetry exceeds tolerance')
        if (max_entry_correction > tolerance) return
        ! Only lower entries are sources, so a store never changes a later source.
        do column = 1, n
            do entry = col_ptr(column), col_ptr(column + 1) - 1
                row = row_idx(entry)
                if (row <= column) cycle
                reflected = find_entry(column, row)
                values(reflected) = values(entry)
            end do
        end do
        call status_set(status, FORTSPARSE_OK, '')
    contains
        integer function find_entry(wanted_row, wanted_column) result(found)
            integer, intent(in) :: wanted_row, wanted_column
            integer :: lo, hi, mid
            found = 0
            lo = col_ptr(wanted_column)
            hi = col_ptr(wanted_column + 1) - 1
            do while (lo <= hi)
                mid = lo + (hi - lo)/2
                if (row_idx(mid) == wanted_row) then
                    found = mid
                    return
                else if (row_idx(mid) < wanted_row) then
                    lo = mid + 1
                else
                    hi = mid - 1
                end if
            end do
        end function find_entry

        real(dp) function difference_bound(a, b) result(bound)
            ! Outward one-ulp bound on subtraction of finite binary64 inputs.
            ! Opposite signs may have an unrepresentable difference; create its
            ! diagnostic infinity without performing an overflowing operation.
            real(dp), intent(in) :: a, b
            real(dp) :: aa, bb, delta
            logical :: opposite
            if (a == b) then
                bound = 0.0_dp
                return
            end if
            aa = abs(a)
            bb = abs(b)
            opposite = (a > 0.0_dp .and. b < 0.0_dp) .or. &
                       (a < 0.0_dp .and. b > 0.0_dp)
            if (opposite) then
                if (aa > huge(a) - bb) then
                    bound = ieee_value(a, ieee_positive_inf)
                    return
                end if
            end if
            delta = abs(a - b)
            if (delta == huge(a)) then
                bound = delta
                if (opposite) bound = ieee_value(a, ieee_positive_inf)
            else
                bound = nearest(delta, 1.0_dp)
            end if
        end function difference_bound
    end subroutine csc_normalize_symmetric_raw

    subroutine csc_conjugate_transpose(A, adjoint_A, status)
        type(csc_z_t), intent(in) :: A
        type(csc_z_t), intent(out) :: adjoint_A
        type(fortsparse_status_t), intent(out) :: status

        integer, allocatable :: counts(:), next(:)
        integer :: column, entry, position, row

        if (.not. csc_is_valid_complex(A)) then
            call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                "csc_conjugate_transpose: invalid input matrix")
            return
        end if
        adjoint_A%nrow = A%ncol
        adjoint_A%ncol = A%nrow
        adjoint_A%nnz = A%nnz
        allocate ( &
            adjoint_A%col_ptr(adjoint_A%ncol + 1), &
            adjoint_A%row_idx(A%nnz), adjoint_A%val(A%nnz), &
            counts(A%nrow), next(A%nrow))
        counts = 0
        do entry = 1, A%nnz
            counts(A%row_idx(entry)) = counts(A%row_idx(entry)) + 1
        end do
        adjoint_A%col_ptr(1) = 1
        do column = 1, adjoint_A%ncol
            adjoint_A%col_ptr(column + 1) = &
                adjoint_A%col_ptr(column) + counts(column)
        end do
        next = adjoint_A%col_ptr(:adjoint_A%ncol)
        do column = 1, A%ncol
            do entry = A%col_ptr(column), A%col_ptr(column + 1) - 1
                row = A%row_idx(entry)
                position = next(row)
                adjoint_A%row_idx(position) = column
                adjoint_A%val(position) = conjg(A%val(entry))
                next(row) = position + 1
            end do
        end do
        call status_set(status, FORTSPARSE_OK, "")
    end subroutine csc_conjugate_transpose

    subroutine csc_transpose_real(A, transpose_A, status)
        type(csc_t), intent(in) :: A
        type(csc_t), intent(out) :: transpose_A
        type(fortsparse_status_t), intent(out) :: status

        integer, allocatable :: counts(:), next(:)
        integer :: column, entry, position, row

        if (.not. csc_is_valid_real(A)) then
            call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                "csc_transpose: invalid input matrix")
            return
        end if
        transpose_A%nrow = A%ncol
        transpose_A%ncol = A%nrow
        transpose_A%nnz = A%nnz
        allocate( &
            transpose_A%col_ptr(transpose_A%ncol + 1), &
            transpose_A%row_idx(A%nnz), transpose_A%val(A%nnz), &
            counts(A%nrow), next(A%nrow))
        counts = 0
        do entry = 1, A%nnz
            counts(A%row_idx(entry)) = counts(A%row_idx(entry)) + 1
        end do
        transpose_A%col_ptr(1) = 1
        do column = 1, transpose_A%ncol
            transpose_A%col_ptr(column + 1) = &
                transpose_A%col_ptr(column) + counts(column)
        end do
        next = transpose_A%col_ptr(:transpose_A%ncol)
        do column = 1, A%ncol
            do entry = A%col_ptr(column), A%col_ptr(column + 1) - 1
                row = A%row_idx(entry)
                position = next(row)
                transpose_A%row_idx(position) = column
                transpose_A%val(position) = A%val(entry)
                next(row) = position + 1
            end do
        end do
        call status_set(status, FORTSPARSE_OK, "")
    end subroutine csc_transpose_real

    subroutine csc_matmul_real(A, B, C, status)
        type(csc_t), intent(in) :: A, B
        type(csc_t), intent(out) :: C
        type(fortsparse_status_t), intent(out) :: status

        integer, allocatable :: marker(:), row_list(:)
        real(dp), allocatable :: workspace(:)
        integer :: b_entry, column, entry, list_count, position, row

        if (.not. csc_is_valid_real(A) .or. &
            .not. csc_is_valid_real(B) .or. A%ncol /= B%nrow) then
            call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                "csc_matmul: invalid or incompatible input matrices")
            return
        end if
        C%nrow = A%nrow
        C%ncol = B%ncol
        C%nnz = 0
        allocate(C%col_ptr(C%ncol + 1))
        allocate(C%row_idx(max(1, A%nnz + B%nnz)))
        allocate(C%val(size(C%row_idx)))
        allocate(marker(A%nrow), row_list(A%nrow), workspace(A%nrow))
        marker = 0
        workspace = 0.0_dp
        C%col_ptr(1) = 1
        do column = 1, B%ncol
            list_count = 0
            do b_entry = B%col_ptr(column), B%col_ptr(column + 1) - 1
                do entry = A%col_ptr(B%row_idx(b_entry)), &
                        A%col_ptr(B%row_idx(b_entry) + 1) - 1
                    row = A%row_idx(entry)
                    if (marker(row) /= column) then
                        marker(row) = column
                        list_count = list_count + 1
                        row_list(list_count) = row
                        workspace(row) = 0.0_dp
                    end if
                    workspace(row) = workspace(row) + &
                        A%val(entry)*B%val(b_entry)
                end do
            end do
            call sort_integer_prefix(row_list, list_count)
            do position = 1, list_count
                row = row_list(position)
                if (workspace(row) == 0.0_dp) cycle
                call ensure_real_capacity(C, C%nnz + 1)
                C%nnz = C%nnz + 1
                C%row_idx(C%nnz) = row
                C%val(C%nnz) = workspace(row)
            end do
            C%col_ptr(column + 1) = C%nnz + 1
        end do
        call shrink_real(C, C%nnz)
        call status_set(status, FORTSPARSE_OK, "")
    end subroutine csc_matmul_real

    subroutine ensure_real_capacity(A, required)
        type(csc_t), intent(inout) :: A
        integer, intent(in) :: required

        integer, allocatable :: rows(:)
        real(dp), allocatable :: values(:)
        integer :: capacity

        if (required <= size(A%row_idx)) return
        capacity = max(required, 2*size(A%row_idx))
        allocate(rows(capacity), values(capacity))
        if (A%nnz > 0) then
            rows(:A%nnz) = A%row_idx(:A%nnz)
            values(:A%nnz) = A%val(:A%nnz)
        end if
        call move_alloc(rows, A%row_idx)
        call move_alloc(values, A%val)
    end subroutine ensure_real_capacity

    pure subroutine sort_integer_prefix(values, count)
        integer, intent(inout) :: values(:)
        integer, intent(in) :: count

        integer :: current, index, position

        do index = 2, count
            current = values(index)
            position = index - 1
            do while (position >= 1)
                if (values(position) <= current) exit
                values(position + 1) = values(position)
                position = position - 1
            end do
            values(position + 1) = current
        end do
    end subroutine sort_integer_prefix

    !> Build a real CSC matrix from coordinate triplets. The triplet count may
    !> exceed huge(0); the distinct entries may not.
    subroutine csc_from_triplet_real(nrow, ncol, rows, cols, vals, A, status)
        integer,                   intent(in)  :: nrow, ncol
        integer,                   intent(in)  :: rows(:), cols(:)
        real(dp),                  intent(in)  :: vals(:)
        type(csc_t),               intent(out) :: A
        type(fortsparse_status_t), intent(out) :: status

        call validate_triplet(nrow, ncol, rows, cols, size(vals, kind=i8), status)
        if (status%code /= FORTSPARSE_OK) return
        call triplet_chunks_real(nrow, ncol, rows, cols, vals, TRIPLET_CHUNK, A, status)
    end subroutine csc_from_triplet_real

    !> csc_from_triplet for real values, compressing at most chunk triplets at
    !> a time (csc_from_triplet uses 2**30). Exposed to test the summation of
    !> slices on small inputs.
    subroutine csc_from_triplet_chunked(nrow, ncol, rows, cols, vals, chunk, A, status)
        integer,                   intent(in)  :: nrow, ncol, chunk
        integer,                   intent(in)  :: rows(:), cols(:)
        real(dp),                  intent(in)  :: vals(:)
        type(csc_t),               intent(out) :: A
        type(fortsparse_status_t), intent(out) :: status

        call validate_triplet(nrow, ncol, rows, cols, size(vals, kind=i8), status)
        if (status%code /= FORTSPARSE_OK) return
        call status_set(status, FORTSPARSE_INVALID_MATRIX, &
            "csc_from_triplet: chunk must be positive")
        if (chunk < 1) return
        call triplet_chunks_real(nrow, ncol, rows, cols, vals, chunk, A, status)
    end subroutine csc_from_triplet_chunked

    subroutine triplet_chunks_real(nrow, ncol, rows, cols, vals, chunk, A, status)
        integer,                   intent(in)  :: nrow, ncol, chunk
        integer,                   intent(in)  :: rows(:), cols(:)
        real(dp),                  intent(in)  :: vals(:)
        type(csc_t),               intent(out) :: A
        type(fortsparse_status_t), intent(out) :: status
        type(csc_t) :: B
        integer(i8) :: lo, hi, ntrip

        ntrip = size(rows, kind=i8)
        hi = min(ntrip, int(chunk, i8))
        call triplet_slice_real(nrow, ncol, rows(1:hi), cols(1:hi), vals(1:hi), A)
        lo = hi + 1
        do while (lo <= ntrip)
            hi = min(ntrip, lo + chunk - 1)
            call triplet_slice_real(nrow, ncol, rows(lo:hi), cols(lo:hi), &
                vals(lo:hi), B)
            call csc_accumulate_real(A, B, status)
            if (status%code /= FORTSPARSE_OK) return
            lo = hi + 1
        end do
        call status_set(status, FORTSPARSE_OK, "")
    end subroutine triplet_chunks_real

    !> Validated triplets with fewer than huge(0) entries to CSC.
    subroutine triplet_slice_real(nrow, ncol, rows, cols, vals, A)
        integer,     intent(in)  :: nrow, ncol, rows(:), cols(:)
        real(dp),    intent(in)  :: vals(:)
        type(csc_t), intent(out) :: A
        integer, allocatable :: perm(:)
        integer              :: ntrip, nnz

        ntrip = size(rows)
        call column_order(ncol, rows, cols, ntrip, perm)
        A%nrow = nrow
        A%ncol = ncol
        allocate (A%col_ptr(ncol + 1))
        allocate (A%row_idx(ntrip))
        allocate (A%val(ntrip))
        call compress_real(rows, cols, vals, perm, ncol, A%col_ptr, &
            A%row_idx, A%val, nnz)
        A%nnz = nnz
        call shrink_real(A, nnz)
    end subroutine triplet_slice_real

    !> A = A + B for compressed matrices of one shape, merging the sorted
    !> columns. B is released.
    subroutine csc_accumulate_real(A, B, status)
        type(csc_t),               intent(inout) :: A, B
        type(fortsparse_status_t), intent(out)   :: status
        integer,  allocatable :: ptr(:), row(:)
        real(dp), allocatable :: val(:)
        integer(i8) :: total
        integer :: j, p, q, pend, qend, k

        total = 0_i8
        do j = 1, A%ncol
            p = A%col_ptr(j)
            q = B%col_ptr(j)
            pend = A%col_ptr(j + 1)
            qend = B%col_ptr(j + 1)
            do while (p < pend .or. q < qend)
                total = total + 1_i8
                if (q >= qend) then
                    p = p + 1
                else if (p >= pend) then
                    q = q + 1
                else if (A%row_idx(p) < B%row_idx(q)) then
                    p = p + 1
                else if (B%row_idx(q) < A%row_idx(p)) then
                    q = q + 1
                else
                    p = p + 1
                    q = q + 1
                end if
            end do
        end do
        if (total >= int(huge(0), i8)) then
            call status_set(status, FORTSPARSE_INDEX_OVERFLOW, &
                "csc_from_triplet: more than huge(0) distinct entries")
            return
        end if
        allocate (ptr(A%ncol + 1), row(total), val(total))
        k = 0
        ptr(1) = 1
        do j = 1, A%ncol
            p = A%col_ptr(j)
            q = B%col_ptr(j)
            pend = A%col_ptr(j + 1)
            qend = B%col_ptr(j + 1)
            do while (p < pend .or. q < qend)
                k = k + 1
                if (q >= qend) then
                    row(k) = A%row_idx(p)
                    val(k) = A%val(p)
                    p = p + 1
                else if (p >= pend) then
                    row(k) = B%row_idx(q)
                    val(k) = B%val(q)
                    q = q + 1
                else if (A%row_idx(p) < B%row_idx(q)) then
                    row(k) = A%row_idx(p)
                    val(k) = A%val(p)
                    p = p + 1
                else if (B%row_idx(q) < A%row_idx(p)) then
                    row(k) = B%row_idx(q)
                    val(k) = B%val(q)
                    q = q + 1
                else
                    row(k) = A%row_idx(p)
                    val(k) = A%val(p) + B%val(q)
                    p = p + 1
                    q = q + 1
                end if
            end do
            ptr(j + 1) = k + 1
        end do
        deallocate (B%col_ptr, B%row_idx, B%val)
        call move_alloc(ptr, A%col_ptr)
        call move_alloc(row, A%row_idx)
        call move_alloc(val, A%val)
        A%nnz = k
        call status_set(status, FORTSPARSE_OK, "")
    end subroutine csc_accumulate_real

    subroutine csc_triplet_plan_build(nrow, ncol, rows, cols, plan, status)
        integer, intent(in) :: nrow, ncol, rows(:), cols(:)
        type(csc_triplet_plan_t), intent(out) :: plan
        type(fortsparse_status_t), intent(out) :: status
        integer :: ntrip, k, p, row, col, prev_row, prev_col, nnz

        if (nrow == huge(nrow) .or. ncol == huge(ncol) .or. &
            size(rows, kind=i8) >= huge(ntrip) .or. &
            size(cols, kind=i8) >= huge(ntrip)) then
            call status_set(status, FORTSPARSE_INDEX_OVERFLOW, &
                "csc triplet plan: index capacity exceeded")
            return
        end if
        ntrip = size(rows)
        call validate_triplet(nrow, ncol, rows, cols, int(ntrip, i8), status)
        if (status%code /= FORTSPARSE_OK) return

        call column_order(ncol, rows, cols, ntrip, plan%order)
        nnz = 0
        prev_row = 0
        prev_col = 0
        do k = 1, ntrip
            p = plan%order(k)
            row = rows(p)
            col = cols(p)
            if (row == prev_row .and. col == prev_col) cycle
            nnz = nnz + 1
            prev_row = row
            prev_col = col
        end do

        plan%nrow = nrow
        allocate (plan%col_ptr(ncol + 1), plan%row_idx(nnz), &
                  plan%group_start(nnz + 1))
        nnz = 0
        prev_row = 0
        prev_col = 0
        plan%col_ptr(1) = 1
        do k = 1, ntrip
            p = plan%order(k)
            row = rows(p)
            col = cols(p)
            if (row == prev_row .and. col == prev_col) cycle
            call close_columns(plan%col_ptr, prev_col, col, nnz)
            nnz = nnz + 1
            plan%row_idx(nnz) = row
            plan%group_start(nnz) = k
            prev_row = row
            prev_col = col
        end do
        call finish_columns(plan%col_ptr, prev_col, ncol, nnz)
        plan%group_start(nnz + 1) = ntrip + 1
    end subroutine csc_triplet_plan_build

    subroutine csc_triplet_plan_apply(plan, vals, A, status)
        type(csc_triplet_plan_t), intent(in) :: plan
        real(dp), intent(in) :: vals(:)
        type(csc_t), intent(out) :: A
        type(fortsparse_status_t), intent(out) :: status
        integer :: i, k, first
        real(dp) :: total

        if (.not. allocated(plan%order)) then
            call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                "csc triplet plan: build a plan before applying it")
            return
        end if
        if (size(vals, kind=i8) /= size(plan%order)) then
            call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                "csc triplet plan: value count differs from the plan")
            return
        end if

        A%nrow = plan%nrow
        A%ncol = size(plan%col_ptr) - 1
        A%nnz = size(plan%row_idx)
        A%col_ptr = plan%col_ptr
        A%row_idx = plan%row_idx
        allocate (A%val(A%nnz))
        ! Keep the original sum order within each coefficient.
        !$omp parallel do default(none) shared(plan, vals, A) &
        !$omp private(i, k, first, total) schedule(static) &
        !$omp if(A%nnz >= TRIPLET_MIN_NNZ)
        do i = 1, A%nnz
            first = plan%group_start(i)
            total = vals(plan%order(first))
            do k = first + 1, plan%group_start(i + 1) - 1
                total = total + vals(plan%order(k))
            end do
            A%val(i) = total
        end do
        !$omp end parallel do
        call status_set(status, FORTSPARSE_OK, "")
    end subroutine csc_triplet_plan_apply

    !> Build a complex CSC matrix from coordinate triplets.
    subroutine csc_from_triplet_complex(nrow, ncol, rows, cols, vals, A, status)
        integer,                   intent(in)  :: nrow, ncol
        integer,                   intent(in)  :: rows(:), cols(:)
        complex(dp),               intent(in)  :: vals(:)
        type(csc_z_t),             intent(out) :: A
        type(fortsparse_status_t), intent(out) :: status

        integer, allocatable :: perm(:)
        integer              :: ntrip, nnz

        call validate_triplet(nrow, ncol, rows, cols, size(vals, kind=i8), status)
        if (status%code /= FORTSPARSE_OK) return
        if (size(rows, kind=i8) >= int(huge(ntrip), i8)) then
            call status_set(status, FORTSPARSE_INDEX_OVERFLOW, &
                "csc_from_triplet: complex triplets need fewer than huge(0) entries")
            return
        end if

        ntrip = size(rows)
        call column_order(ncol, rows, cols, ntrip, perm)
        A%nrow = nrow
        A%ncol = ncol
        allocate (A%col_ptr(ncol + 1))
        allocate (A%row_idx(ntrip))
        allocate (A%val(ntrip))
        call compress_complex(rows, cols, vals, perm, ncol, A%col_ptr, &
            A%row_idx, A%val, nnz)
        A%nnz = nnz
        call shrink_complex(A, nnz)
        call status_set(status, FORTSPARSE_OK, "")
    end subroutine csc_from_triplet_complex

    !> Reject malformed triplet input before any allocation.
    subroutine validate_triplet(nrow, ncol, rows, cols, nval, status)
        integer,                   intent(in)  :: nrow, ncol
        integer(i8),               intent(in)  :: nval
        integer,                   intent(in)  :: rows(:), cols(:)
        type(fortsparse_status_t), intent(out) :: status
        integer(i8)                            :: k

        if (nrow < 1 .or. ncol < 1) then
            call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                "csc_from_triplet: nrow and ncol must be positive")
            return
        end if
        if (size(rows, kind=i8) /= size(cols, kind=i8) .or. &
            size(rows, kind=i8) /= nval) then
            call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                "csc_from_triplet: rows, cols, vals length mismatch")
            return
        end if
        do k = 1, size(rows, kind=i8)
            if (rows(k) < 1 .or. rows(k) > nrow) then
                call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                    "csc_from_triplet: row index out of range")
                return
            end if
            if (cols(k) < 1 .or. cols(k) > ncol) then
                call status_set(status, FORTSPARSE_INVALID_MATRIX, &
                    "csc_from_triplet: col index out of range")
                return
            end if
        end do
        call status_set(status, FORTSPARSE_OK, "")
    end subroutine validate_triplet

    !> Permutation ordering triplets by (col, row) ascending. Two stable
    !> counting passes (minor key rows first, major key cols second) leave the
    !> entries ordered by (col, row).
    subroutine column_order(ncol, rows, cols, ntrip, perm)
        integer,              intent(in)  :: ncol, ntrip
        integer,              intent(in)  :: rows(:), cols(:)
        integer, allocatable, intent(out) :: perm(:)

        integer, allocatable :: tmp(:)
        integer              :: maxrow

        allocate (perm(ntrip))
        allocate (tmp(ntrip))
        call iota(perm)
        maxrow = 0
        if (ntrip > 0) maxrow = maxval(rows)
        call counting_sort(perm, tmp, rows, maxrow)
        call counting_sort(perm, tmp, cols, ncol)
    end subroutine column_order

    !> Stable counting sort of perm by key(perm(:)); keys lie in [1, nkey].
    !> Each thread counts and places one block of perm. A key's blocks follow
    !> each other, so the order does not depend on the number of threads.
    subroutine counting_sort(perm, tmp, key, nkey)
        !$ use omp_lib, only: omp_get_max_threads
        integer, intent(inout) :: perm(:)
        integer, intent(inout) :: tmp(:)
        integer, intent(in)    :: key(:)
        integer, intent(in)    :: nkey

        integer, allocatable :: count(:, :)
        integer              :: i, k, n, b, nblock, pos, next

        n = size(perm)
        if (n == 0) return
        nblock = 1
        ! The counts of all blocks stay below a quarter of the entries.
        !$ if (n >= TRIPLET_MIN_NNZ) nblock = max(1, min(omp_get_max_threads(), n/4/nkey))
        allocate (count(nkey, nblock))
        !$omp parallel do default(shared) private(b, i, k) num_threads(nblock)
        do b = 1, nblock
            count(:, b) = 0
            do i = block_end(b - 1) + 1, block_end(b)
                k = key(perm(i))
                count(k, b) = count(k, b) + 1
            end do
        end do
        !$omp end parallel do
        pos = 0
        do k = 1, nkey
            do b = 1, nblock
                next = pos + count(k, b)
                count(k, b) = pos
                pos = next
            end do
        end do
        !$omp parallel default(shared) private(b, i, k) num_threads(nblock)
        !$omp do
        do b = 1, nblock
            do i = block_end(b - 1) + 1, block_end(b)
                k = key(perm(i))
                count(k, b) = count(k, b) + 1
                tmp(count(k, b)) = perm(i)
            end do
        end do
        !$omp end do
        !$omp do
        do i = 1, n
            perm(i) = tmp(i)
        end do
        !$omp end do
        !$omp end parallel
    contains
        pure integer function block_end(b)
            integer, intent(in) :: b
            block_end = int(int(n, i8)*b/nblock)
        end function block_end
    end subroutine counting_sort

    !> Compress sorted real triplets, summing duplicate (row, col) pairs.
    subroutine compress_real(rows, cols, vals, perm, ncol, col_ptr, &
            row_idx, val, nnz)
        integer,  intent(in)  :: rows(:), cols(:), perm(:), ncol
        real(dp), intent(in)  :: vals(:)
        integer,  intent(out) :: col_ptr(:), row_idx(:)
        real(dp), intent(out) :: val(:)
        integer,  intent(out) :: nnz

        integer :: i, p, r, c, prev_r, prev_c

        nnz = 0
        col_ptr(1) = 1
        prev_r = 0
        prev_c = 0
        do i = 1, size(perm)
            p = perm(i)
            r = rows(p)
            c = cols(p)
            if (nnz > 0 .and. c == prev_c) then
                if (r == prev_r) then
                    val(nnz) = val(nnz) + vals(p)
                    cycle
                end if
            end if
            call close_columns(col_ptr, prev_c, c, nnz)
            nnz = nnz + 1
            row_idx(nnz) = r
            val(nnz) = vals(p)
            prev_r = r
            prev_c = c
        end do
        call finish_columns(col_ptr, prev_c, ncol, nnz)
    end subroutine compress_real

    !> Compress sorted complex triplets, summing duplicate (row, col) pairs.
    subroutine compress_complex(rows, cols, vals, perm, ncol, col_ptr, &
            row_idx, val, nnz)
        integer,     intent(in)  :: rows(:), cols(:), perm(:), ncol
        complex(dp), intent(in)  :: vals(:)
        integer,     intent(out) :: col_ptr(:), row_idx(:)
        complex(dp), intent(out) :: val(:)
        integer,     intent(out) :: nnz

        integer :: i, p, r, c, prev_r, prev_c

        nnz = 0
        col_ptr(1) = 1
        prev_r = 0
        prev_c = 0
        do i = 1, size(perm)
            p = perm(i)
            r = rows(p)
            c = cols(p)
            if (nnz > 0 .and. c == prev_c) then
                if (r == prev_r) then
                    val(nnz) = val(nnz) + vals(p)
                    cycle
                end if
            end if
            call close_columns(col_ptr, prev_c, c, nnz)
            nnz = nnz + 1
            row_idx(nnz) = r
            val(nnz) = vals(p)
            prev_r = r
            prev_c = c
        end do
        call finish_columns(col_ptr, prev_c, ncol, nnz)
    end subroutine compress_complex

    !> Set col_ptr starts for every column opened between prev_c and c.
    subroutine close_columns(col_ptr, prev_c, c, nnz)
        integer, intent(inout) :: col_ptr(:)
        integer, intent(in)    :: prev_c, c, nnz
        integer                :: j

        do j = prev_c + 1, c
            col_ptr(j) = nnz + 1
        end do
    end subroutine close_columns

    !> Close every remaining column up to ncol with the final pointer.
    subroutine finish_columns(col_ptr, prev_c, ncol, nnz)
        integer, intent(inout) :: col_ptr(:)
        integer, intent(in)    :: prev_c, ncol, nnz
        integer                :: j

        do j = prev_c + 1, ncol + 1
            col_ptr(j) = nnz + 1
        end do
    end subroutine finish_columns

    !> Trim a real matrix's storage arrays to the deduplicated length.
    subroutine shrink_real(A, nnz)
        type(csc_t), intent(inout) :: A
        integer,     intent(in)    :: nnz

        integer,  allocatable :: ri(:)
        real(dp), allocatable :: vv(:)

        if (nnz == size(A%row_idx)) return
        allocate (ri(nnz))
        allocate (vv(nnz))
        ri = A%row_idx(1:nnz)
        vv = A%val(1:nnz)
        call move_alloc(ri, A%row_idx)
        call move_alloc(vv, A%val)
    end subroutine shrink_real

    !> Trim a complex matrix's storage arrays to the deduplicated length.
    subroutine shrink_complex(A, nnz)
        type(csc_z_t), intent(inout) :: A
        integer,       intent(in)    :: nnz

        integer,     allocatable :: ri(:)
        complex(dp), allocatable :: vv(:)

        if (nnz == size(A%row_idx)) return
        allocate (ri(nnz))
        allocate (vv(nnz))
        ri = A%row_idx(1:nnz)
        vv = A%val(1:nnz)
        call move_alloc(ri, A%row_idx)
        call move_alloc(vv, A%val)
    end subroutine shrink_complex

    !> Fill perm with 1, 2, ..., n.
    pure subroutine iota(perm)
        integer, intent(out) :: perm(:)
        integer              :: i

        do i = 1, size(perm)
            perm(i) = i
        end do
    end subroutine iota

    !> Sparse matvec y = A x for a real CSC matrix. Columns are split into
    !> nnz-balanced chunks, one per thread; each thread accumulates into a
    !> private copy of y and the copies are summed row-parallel. Results differ
    !> from the serial sum by summation-order roundoff only. Small matrices run
    !> serially (threading cost exceeds the work).
    function csc_matvec_real(A, x) result(y)
        type(csc_t), intent(in) :: A
        real(dp), intent(in) :: x(:)
        real(dp) :: y(A%nrow)
        real(dp), allocatable :: yp(:, :)
        integer :: j, p, i, t, nt, nta, jlo, jhi, nrow, rlo, rhi
        integer :: rmin(MAXT), rmax(MAXT)

        nrow = A%nrow
        y = 0.0_dp
        nt = min(matvec_thread_count(A%nnz), MAXT)
        if (nt <= 1) then
            do j = 1, A%ncol
                do p = A%col_ptr(j), A%col_ptr(j + 1) - 1
                    y(A%row_idx(p)) = y(A%row_idx(p)) + A%val(p)*x(j)
                end do
            end do
            return
        end if
        allocate (yp(nrow, nt))
        !$omp parallel num_threads(nt) default(shared) &
        !$omp private(t, nta, j, p, i, jlo, jhi, rlo, rhi)
        t = 1
        nta = 1
        !$ t = omp_get_thread_num() + 1
        !$ nta = omp_get_num_threads()
        call column_chunk(A%col_ptr, A%ncol, A%nnz, t, nta, jlo, jhi)
        rlo = nrow + 1
        rhi = 0
        do p = A%col_ptr(jlo), A%col_ptr(max(jlo, jhi + 1)) - 1
            rlo = min(rlo, A%row_idx(p))
            rhi = max(rhi, A%row_idx(p))
        end do
        rmin(t) = rlo
        rmax(t) = rhi
        yp(rlo:rhi, t) = 0.0_dp
        do j = jlo, jhi
            do p = A%col_ptr(j), A%col_ptr(j + 1) - 1
                yp(A%row_idx(p), t) = yp(A%row_idx(p), t) + A%val(p)*x(j)
            end do
        end do
        !$omp barrier
        !$omp do schedule(static)
        do i = 1, nrow
            y(i) = 0.0_dp
            do j = 1, nta
                if (i >= rmin(j) .and. i <= rmax(j)) y(i) = y(i) + yp(i, j)
            end do
        end do
        !$omp end do
        !$omp end parallel
    end function csc_matvec_real

    !> Sparse matvec y = A x for a complex CSC matrix; see csc_matvec_real.
    function csc_matvec_complex(A, x) result(y)
        type(csc_z_t), intent(in) :: A
        complex(dp), intent(in) :: x(:)
        complex(dp) :: y(A%nrow)
        complex(dp), allocatable :: yp(:, :)
        integer :: j, p, i, t, nt, nta, jlo, jhi, nrow, rlo, rhi
        integer :: rmin(MAXT), rmax(MAXT)

        nrow = A%nrow
        y = (0.0_dp, 0.0_dp)
        nt = min(matvec_thread_count(A%nnz), MAXT)
        if (nt <= 1) then
            do j = 1, A%ncol
                do p = A%col_ptr(j), A%col_ptr(j + 1) - 1
                    y(A%row_idx(p)) = y(A%row_idx(p)) + A%val(p)*x(j)
                end do
            end do
            return
        end if
        allocate (yp(nrow, nt))
        !$omp parallel num_threads(nt) default(shared) &
        !$omp private(t, nta, j, p, i, jlo, jhi, rlo, rhi)
        t = 1
        nta = 1
        !$ t = omp_get_thread_num() + 1
        !$ nta = omp_get_num_threads()
        call column_chunk(A%col_ptr, A%ncol, A%nnz, t, nta, jlo, jhi)
        rlo = nrow + 1
        rhi = 0
        do p = A%col_ptr(jlo), A%col_ptr(max(jlo, jhi + 1)) - 1
            rlo = min(rlo, A%row_idx(p))
            rhi = max(rhi, A%row_idx(p))
        end do
        rmin(t) = rlo
        rmax(t) = rhi
        yp(rlo:rhi, t) = (0.0_dp, 0.0_dp)
        do j = jlo, jhi
            do p = A%col_ptr(j), A%col_ptr(j + 1) - 1
                yp(A%row_idx(p), t) = yp(A%row_idx(p), t) + A%val(p)*x(j)
            end do
        end do
        !$omp barrier
        !$omp do schedule(static)
        do i = 1, nrow
            y(i) = 0.0_dp
            do j = 1, nta
                if (i >= rmin(j) .and. i <= rmax(j)) y(i) = y(i) + yp(i, j)
            end do
        end do
        !$omp end do
        !$omp end parallel
    end function csc_matvec_complex

    !> Threads used for a matvec with nnz stored entries: serial below
    !> MATVEC_MIN_NNZ, else the OpenMP team size (one thread per
    !> MATVEC_MIN_NNZ/4 entries at most).
    function matvec_thread_count(nnz) result(nt)
        integer, intent(in) :: nnz
        integer             :: nt

        nt = 1
        !$ nt = min(omp_get_max_threads(), max(1, nnz/(MATVEC_MIN_NNZ/4)))
        if (nnz < MATVEC_MIN_NNZ) nt = 1
    end function matvec_thread_count

    !> Columns jlo:jhi of chunk t of nt, balanced by stored entries (bisection
    !> on col_ptr). Empty chunks give jlo > jhi.
    subroutine column_chunk(col_ptr, ncol, nnz, t, nt, jlo, jhi)
        integer, intent(in)  :: col_ptr(:), ncol, nnz, t, nt
        integer, intent(out) :: jlo, jhi

        jlo = first_column_at(col_ptr, ncol, int((int(t - 1, 8)*nnz)/nt) + 1)
        jhi = first_column_at(col_ptr, ncol, int((int(t, 8)*nnz)/nt) + 1) - 1
        if (t == nt) jhi = ncol
    end subroutine column_chunk

    !> Smallest column j in [1, ncol+1] whose entries reach position target
    !> (ncol+1 if none).
    pure function first_column_at(col_ptr, ncol, target) result(j)
        integer, intent(in) :: col_ptr(:), ncol, target
        integer             :: j, lo, hi, mid

        lo = 1
        hi = ncol + 1
        do while (lo < hi)
            mid = (lo + hi)/2
            if (col_ptr(mid + 1) > col_ptr(1) + target - 1) then
                hi = mid
            else
                lo = mid + 1
            end if
        end do
        j = lo
    end function first_column_at

    !> Structural validity for a real CSC matrix.
    pure logical function csc_is_valid_real(A) result(ok)
        type(csc_t), intent(in) :: A
        ok = csc_structure_ok(A%nrow, A%ncol, A%nnz, A%col_ptr, A%row_idx)
    end function csc_is_valid_real

    !> Structural validity for a complex CSC matrix.
    pure logical function csc_is_valid_complex(A) result(ok)
        type(csc_z_t), intent(in) :: A
        ok = csc_structure_ok(A%nrow, A%ncol, A%nnz, A%col_ptr, A%row_idx)
    end function csc_is_valid_complex

    !> Shared structure check: col_ptr monotone with the canonical endpoints
    !> and every row index inside [1, nrow].
    pure logical function csc_structure_ok(nrow, ncol, nnz, col_ptr, row_idx) &
            result(ok)
        integer, intent(in) :: nrow, ncol, nnz
        integer, intent(in) :: col_ptr(:), row_idx(:)
        integer             :: j

        ok = .false.
        if (nrow < 1 .or. ncol < 1 .or. nnz < 0) return
        if (size(col_ptr) /= ncol + 1) return
        if (size(row_idx) /= nnz) return
        if (col_ptr(1) /= 1) return
        if (col_ptr(ncol + 1) /= nnz + 1) return
        do j = 1, ncol
            if (col_ptr(j + 1) < col_ptr(j)) return
        end do
        do j = 1, nnz
            if (row_idx(j) < 1 .or. row_idx(j) > nrow) return
        end do
        ok = .true.
    end function csc_structure_ok

end module fortsparse_csc
