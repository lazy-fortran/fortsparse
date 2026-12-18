module fortsparse_spd_solve_op
    !! The sparse SPD solve x = A^-1 b on CUDA device memory, differentiable,
    !! with the C entry points of a fortad operation (fortad.op.v2, device
    !! cuda), so that JAX, PyTorch and NVIDIA Warp call and differentiate it
    !! through fortad's Python package without copies to the host.
    !!
    !! A is given by its lower triangle in zero-based CSC form: row >= column,
    !! sorted unique rows per column, every diagonal entry present. The stored
    !! value v_k of an off-diagonal entry (i, j) is both A_ij and A_ji. The
    !! ordering and the analysis of the pattern are done once, on the host:
    !!
    !!     int fortsparse_spd_plan_create(int64_t n, int64_t nnz,
    !!         const int32_t col_ptr[], const int32_t row_idx[], int device,
    !!         int64_t *plan, char *message, size_t capacity);
    !!     int fortsparse_spd_plan_destroy(int64_t plan);
    !!
    !! The operation `fortsparse_spd_solve` takes the plan as its first integer
    !! argument, the values (nnz) and b (n) as inputs and x (n) as output. A
    !! call factors on the device and solves:
    !!
    !!     x = A^-1 b
    !!     dx = A^-1 (db - dA x)                                  (JVP)
    !!     b_bar = A^-1 x_bar,  v_bar_k = -(b_bar_i x_j + b_bar_j x_i), i /= j,
    !!                          v_bar_k = -b_bar_i x_i,              i == j  (VJP)
    !!
    !! Work is ordered after the work queued so far on the caller's stream, and
    !! later work on that stream after it. The call returns after the
    !! factorization has finished, because a nonpositive pivot is reported as
    !! the status: 3 (singular). Invalid extents or a foreign device give 1,
    !! CUDA failures 5. One plan serves one call at a time.
#ifdef FORTSPARSE_HAVE_NATIVE_CUDA
    use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_int, c_int32_t, &
        c_int64_t, c_size_t, c_char, c_null_char, c_associated, c_f_pointer, c_loc, &
        c_sizeof
    use fortsparse_kinds, only: dp, i8
    use fortsparse_csc, only: csc_t
    use fortsparse_solver, only: sparse_solver_t, sparse_factor, sparse_destroy, &
        FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_SYM_SPD
    use fortsparse_native, only: native_backend_t
    use fortsparse_status, only: fortsparse_status_t, FORTSPARSE_OK, &
        FORTSPARSE_NOT_POSITIVE_DEFINITE
    implicit none
    private

    integer(c_int64_t), parameter :: MAGIC = int(z'6673706473706c6e', c_int64_t)
    integer(c_int), parameter :: OK = 0, INVALID = 1, SINGULAR = 3, INTERNAL = 5

    type :: plan_t
        integer(c_int64_t) :: magic = 0
        type(sparse_solver_t) :: solver
        integer :: n = 0, nnz = 0, device = -1
        ! Device arrays: arena offsets of the values, zero-based permutation
        ! (new to old), the entries' rows and columns, and the rows of the
        ! symmetric matrix as (entry, column) lists.
        type(c_ptr) :: positions = c_null_ptr, perm = c_null_ptr
        type(c_ptr) :: rows = c_null_ptr, cols = c_null_ptr
        type(c_ptr) :: sym_ptr = c_null_ptr, sym_entry = c_null_ptr, sym_col = c_null_ptr
    end type plan_t

    interface
        integer(c_int) function op_alloc(pointer, bytes, device) &
            bind(C, name='fsparse_op_alloc')
            import :: c_ptr, c_int, c_size_t
            type(c_ptr), intent(out) :: pointer
            integer(c_size_t), value :: bytes
            integer(c_int), value :: device
        end function op_alloc
        integer(c_int) function op_free(pointer) bind(C, name='fsparse_op_free')
            import :: c_ptr, c_int
            type(c_ptr), value :: pointer
        end function op_free
        integer(c_int) function op_upload(destination, source, bytes) &
            bind(C, name='fsparse_op_upload')
            import :: c_ptr, c_int, c_size_t
            type(c_ptr), value :: destination, source
            integer(c_size_t), value :: bytes
        end function op_upload
        integer(c_int) function op_alloc_async(pointer, bytes, stream) &
            bind(C, name='fsparse_op_alloc_async')
            import :: c_ptr, c_int, c_size_t
            type(c_ptr), intent(out) :: pointer
            integer(c_size_t), value :: bytes
            type(c_ptr), value :: stream
        end function op_alloc_async
        integer(c_int) function op_free_async(pointer, stream) &
            bind(C, name='fsparse_op_free_async')
            import :: c_ptr, c_int
            type(c_ptr), value :: pointer, stream
        end function op_free_async
        integer(c_int) function op_pointer_device(pointer, device) &
            bind(C, name='fsparse_op_pointer_device')
            import :: c_ptr, c_int
            type(c_ptr), value :: pointer
            integer(c_int), intent(out) :: device
        end function op_pointer_device
        integer(c_int) function op_residual(n, row_ptr, entry, col, dv, x, db, r, stream) &
            bind(C, name='fsparse_op_residual')
            import :: c_ptr, c_int
            integer(c_int), value :: n
            type(c_ptr), value :: row_ptr, entry, col, dv, x, db, r, stream
        end function op_residual
        integer(c_int) function op_value_adjoint(nnz, rows, cols, bbar, x, vbar, stream) &
            bind(C, name='fsparse_op_value_adjoint')
            import :: c_ptr, c_int, c_int64_t
            integer(c_int64_t), value :: nnz
            type(c_ptr), value :: rows, cols, bbar, x, vbar, stream
        end function op_value_adjoint
    end interface

contains

    integer(c_int) function plan_create(n, nnz, col_ptr, row_idx, device, handle, message, &
            capacity) result(code) bind(C, name='fortsparse_spd_plan_create')
        integer(c_int64_t), value :: n, nnz
        integer(c_int32_t), intent(in) :: col_ptr(*), row_idx(*)
        integer(c_int), value :: device
        integer(c_int64_t), intent(out) :: handle
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(plan_t), pointer :: plan
        type(csc_t) :: full
        type(fortsparse_status_t) :: status
        integer, allocatable :: rows(:), cols(:), prow(:), pcol(:), fill(:)
        integer(c_int32_t), allocatable, target :: rows0(:), cols0(:), perm0(:), sym_col(:)
        integer(c_int64_t), allocatable, target :: positions(:), sym_ptr(:), sym_entry(:)
        integer :: j, k, p, r, c, nn

        handle = 0
        code = INVALID
        if (n < 1 .or. nnz < n .or. n > huge(1) .or. nnz > huge(1) .or. device < 0) then
            call put(message, capacity, 'fortsparse_spd_plan_create: need n >= 1, '// &
                'nnz >= n and a device >= 0')
            return
        end if
        nn = int(n)
        if (col_ptr(1) /= 0 .or. col_ptr(nn+1) /= nnz) then
            call put(message, capacity, 'fortsparse_spd_plan_create: col_ptr must run '// &
                'from 0 to nnz')
            return
        end if
        allocate (rows(nnz), cols(nnz))
        do j = 1, nn
            if (col_ptr(j+1) <= col_ptr(j)) then
                call put(message, capacity, 'fortsparse_spd_plan_create: column without '// &
                    'its diagonal entry')
                return
            end if
            do p = col_ptr(j)+1, col_ptr(j+1)
                rows(p) = row_idx(p)+1
                cols(p) = j
                if (rows(p) > nn .or. (p == col_ptr(j)+1 .and. rows(p) /= j) .or. &
                    (p > col_ptr(j)+1 .and. rows(p) <= rows(max(1, p-1)))) then
                    call put(message, capacity, 'fortsparse_spd_plan_create: rows of each '// &
                        'column must start at the diagonal and ascend')
                    return
                end if
            end do
        end do

        ! The symmetric pattern with A = I analyses the structure once.
        call symmetric_identity(nn, int(nnz), rows, cols, full)
        allocate (plan)
        plan%n = nn
        plan%nnz = int(nnz)
        plan%device = device
        plan%solver%backend_id = FORTSPARSE_BACKEND_NATIVE
        plan%solver%options%symmetry = FORTSPARSE_SYM_SPD
        plan%solver%options%device = device
        call sparse_factor(plan%solver, full, status)
        if (status%code /= FORTSPARSE_OK) then
            call put(message, capacity, 'fortsparse_spd_plan_create: '//trim(status%msg))
            call destroy(plan)
            code = INTERNAL
            return
        end if

        allocate (prow(nnz), pcol(nnz), positions(nnz), perm0(nn))
        code = INTERNAL
        select type (native => plan%solver%backend)
        type is (native_backend_t)
            if (allocated(native%perm)) then
                perm0 = native%perm-1
                prow = native%inverse(rows)
                pcol = native%inverse(cols)
            else
                perm0 = [(k-1, k = 1, nn)]
                prow = rows
                pcol = cols
            end if
            call native%panels%device_positions(max(prow, pcol), min(prow, pcol), &
                positions, status)
        class default
            call put(message, capacity, 'fortsparse_spd_plan_create: no native backend')
            call destroy(plan)
            return
        end select
        if (status%code /= FORTSPARSE_OK) then
            call put(message, capacity, 'fortsparse_spd_plan_create: '//trim(status%msg))
            call destroy(plan)
            return
        end if

        ! Rows of the symmetric matrix, each entry in stored order.
        allocate (sym_ptr(nn+1), fill(nn), sym_entry(2*nnz-nn), sym_col(2*nnz-nn))
        fill = 0
        do k = 1, int(nnz)
            fill(rows(k)) = fill(rows(k))+1
            if (rows(k) /= cols(k)) fill(cols(k)) = fill(cols(k))+1
        end do
        sym_ptr(1) = 0
        do r = 1, nn
            sym_ptr(r+1) = sym_ptr(r)+fill(r)
        end do
        fill = 0
        do k = 1, int(nnz)
            r = rows(k)
            c = cols(k)
            sym_entry(sym_ptr(r)+fill(r)+1) = k-1
            sym_col(sym_ptr(r)+fill(r)+1) = c-1
            fill(r) = fill(r)+1
            if (r /= c) then
                sym_entry(sym_ptr(c)+fill(c)+1) = k-1
                sym_col(sym_ptr(c)+fill(c)+1) = r-1
                fill(c) = fill(c)+1
            end if
        end do
        rows0 = rows-1
        cols0 = cols-1

        code = device_copy(plan%positions, c_loc(positions), nnz*8, device)
        if (code == 0) code = device_copy(plan%perm, c_loc(perm0), n*4, device)
        if (code == 0) code = device_copy(plan%rows, c_loc(rows0), nnz*4, device)
        if (code == 0) code = device_copy(plan%cols, c_loc(cols0), nnz*4, device)
        if (code == 0) code = device_copy(plan%sym_ptr, c_loc(sym_ptr), (n+1)*8, device)
        if (code == 0) code = device_copy(plan%sym_entry, c_loc(sym_entry), &
            size(sym_entry, kind=c_int64_t)*8, device)
        if (code == 0) code = device_copy(plan%sym_col, c_loc(sym_col), &
            size(sym_col, kind=c_int64_t)*4, device)
        if (code /= 0) then
            call put(message, capacity, 'fortsparse_spd_plan_create: device copy failed')
            call destroy(plan)
            code = INTERNAL
            return
        end if
        plan%magic = MAGIC
        handle = transfer(c_loc(plan), handle)
        code = OK
    end function plan_create

    integer(c_int) function plan_destroy(handle) result(code) &
            bind(C, name='fortsparse_spd_plan_destroy')
        integer(c_int64_t), value :: handle
        type(plan_t), pointer :: plan

        code = OK
        if (handle == 0) return
        call c_f_pointer(transfer(handle, c_null_ptr), plan)
        code = INVALID
        if (plan%magic /= MAGIC) return
        call destroy(plan)
        code = OK
    end function plan_destroy

    integer(c_int) function solve_value(ints, inputs, outputs, stream, message, capacity) &
            result(code) bind(C, name='fortsparse_spd_solve_value')
        integer(c_int64_t), intent(in) :: ints(3)
        type(c_ptr), intent(in) :: inputs(2), outputs(1)
        type(c_ptr), value :: stream
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(plan_t), pointer :: plan

        code = bound(ints, inputs(1), plan, message, capacity)
        if (code /= OK) return
        code = factored(plan, inputs(1), stream, message, capacity)
        if (code /= OK) return
        code = solved(plan, inputs(2), outputs(1), stream, message, capacity)
    end function solve_value

    integer(c_int) function solve_jvp(ints, inputs, tangents, outputs, output_tangents, &
            stream, message, capacity) result(code) bind(C, name='fortsparse_spd_solve_jvp')
        integer(c_int64_t), intent(in) :: ints(3)
        type(c_ptr), intent(in) :: inputs(2), tangents(2), outputs(1), output_tangents(1)
        type(c_ptr), value :: stream
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(plan_t), pointer :: plan
        type(c_ptr) :: r
        integer(c_int) :: freed

        code = bound(ints, inputs(1), plan, message, capacity)
        if (code /= OK) return
        code = cuda(op_alloc_async(r, int(plan%n, c_size_t)*8, stream), message, capacity)
        if (code /= OK) return
        code = factored(plan, inputs(1), stream, message, capacity)
        if (code == OK) code = solved(plan, inputs(2), outputs(1), stream, message, capacity)
        ! r = db - dA x on the caller's stream, then dx = A^-1 r.
        if (code == OK) code = cuda(op_residual(int(plan%n, c_int), plan%sym_ptr, &
            plan%sym_entry, plan%sym_col, tangents(1), outputs(1), tangents(2), r, stream), &
            message, capacity)
        if (code == OK) code = solved(plan, r, output_tangents(1), stream, message, capacity)
        freed = cuda(op_free_async(r, stream), message, capacity)
        if (code == OK) code = freed
    end function solve_jvp

    integer(c_int) function solve_vjp(ints, inputs, cotangents, adjoints, stream, message, &
            capacity) result(code) bind(C, name='fortsparse_spd_solve_vjp')
        integer(c_int64_t), intent(in) :: ints(3)
        type(c_ptr), intent(in) :: inputs(2), cotangents(1), adjoints(2)
        type(c_ptr), value :: stream
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(plan_t), pointer :: plan
        type(c_ptr) :: x
        integer(c_int) :: freed

        code = bound(ints, inputs(1), plan, message, capacity)
        if (code /= OK) return
        code = cuda(op_alloc_async(x, int(plan%n, c_size_t)*8, stream), message, capacity)
        if (code /= OK) return
        code = factored(plan, inputs(1), stream, message, capacity)
        if (code == OK) code = solved(plan, inputs(2), x, stream, message, capacity)
        ! A is symmetric: b_bar = A^-1 x_bar with the same factors.
        if (code == OK) code = solved(plan, cotangents(1), adjoints(2), stream, message, &
            capacity)
        if (code == OK) code = cuda(op_value_adjoint(int(plan%nnz, c_int64_t), plan%rows, &
            plan%cols, adjoints(2), x, adjoints(1), stream), message, capacity)
        freed = cuda(op_free_async(x, stream), message, capacity)
        if (code == OK) code = freed
    end function solve_vjp

    integer(c_int) function solve_describe(buffer, capacity, required) result(code) &
            bind(C, name='fortsparse_spd_solve_describe')
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(len=*), parameter :: nl = achar(10)
        character(len=*), parameter :: text = 'fortad.op.v2'//nl//'op fortsparse_spd_solve'// &
            nl//'version 1'//nl//'device cuda'//nl//'int plan'//nl//'int n'//nl// &
            'int nnz'//nl//'in values real64 nnz'//nl//'in b real64 n'//nl// &
            'out x real64 n'//nl//'end'//nl
        integer :: k

        required = len(text)+1
        code = 1
        if (capacity < required) return
        do k = 1, len(text)
            buffer(k) = text(k:k)
        end do
        buffer(len(text)+1) = c_null_char
        code = OK
    end function solve_describe

    integer(c_int) function bound(ints, values, plan, message, capacity) result(code)
        ! The plan of ints(1) if the extents and the device of `values` fit.
        integer(c_int64_t), intent(in) :: ints(3)
        type(c_ptr), intent(in) :: values
        type(plan_t), pointer, intent(out) :: plan
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        integer(c_int) :: device, ignored

        code = INVALID
        nullify (plan)
        if (ints(1) == 0) then
            call put(message, capacity, 'fortsparse_spd_solve: plan is 0')
            return
        end if
        call c_f_pointer(transfer(ints(1), c_null_ptr), plan)
        if (plan%magic /= MAGIC) then
            call put(message, capacity, 'fortsparse_spd_solve: not a live plan')
            return
        end if
        if (ints(2) /= plan%n .or. ints(3) /= plan%nnz) then
            call put(message, capacity, 'fortsparse_spd_solve: n and nnz differ from '// &
                'the plan''s')
            return
        end if
        ignored = op_pointer_device(values, device)
        if (device /= plan%device) then
            call put(message, capacity, 'fortsparse_spd_solve: arrays are not on the '// &
                'plan''s CUDA device')
            return
        end if
        code = OK
    end function bound

    integer(c_int) function factored(plan, values, stream, message, capacity) result(code)
        type(plan_t), intent(inout) :: plan
        type(c_ptr), intent(in) :: values, stream
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(fortsparse_status_t) :: status

        code = INTERNAL
        select type (native => plan%solver%backend)
        type is (native_backend_t)
            call native%panels%device_wait_for(stream, status)
            if (status%code == FORTSPARSE_OK) call native%panels%factor_device(values, &
                plan%positions, int(plan%nnz, i8), status)
        class default
            call put(message, capacity, 'fortsparse_spd_solve: no native backend')
            return
        end select
        if (status%code == FORTSPARSE_OK) then
            code = OK
            return
        end if
        if (status%code == FORTSPARSE_NOT_POSITIVE_DEFINITE) code = SINGULAR
        call put(message, capacity, 'fortsparse_spd_solve: '//trim(status%msg))
    end function factored

    integer(c_int) function solved(plan, b, x, stream, message, capacity) result(code)
        ! x = A^-1 b, ordered before later work on `stream`.
        type(plan_t), intent(inout) :: plan
        type(c_ptr), intent(in) :: b, x, stream
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(fortsparse_status_t) :: status

        code = INTERNAL
        select type (native => plan%solver%backend)
        type is (native_backend_t)
            call native%panels%device_wait_for(stream, status)
            if (status%code == FORTSPARSE_OK) &
                call native%panels%solve_device(plan%perm, b, plan%n, x, plan%n, 1, status)
            if (status%code == FORTSPARSE_OK) call native%panels%device_release_to(stream, status)
        class default
            return
        end select
        if (status%code == FORTSPARSE_OK) then
            code = OK
        else
            call put(message, capacity, 'fortsparse_spd_solve: '//trim(status%msg))
        end if
    end function solved

    subroutine symmetric_identity(n, nnz, rows, cols, a)
        ! The one-based CSC of the symmetric pattern of the lower entries,
        ! with the values of the identity.
        integer, intent(in) :: n, nnz, rows(:), cols(:)
        type(csc_t), intent(out) :: a
        integer, allocatable :: fill(:)
        integer :: k, j, p

        allocate (fill(n))
        fill = 0
        do k = 1, nnz
            fill(cols(k)) = fill(cols(k))+1
            if (rows(k) /= cols(k)) fill(rows(k)) = fill(rows(k))+1
        end do
        a%nrow = n
        a%ncol = n
        a%nnz = 2*nnz-n
        allocate (a%col_ptr(n+1), a%row_idx(a%nnz), a%val(a%nnz))
        a%col_ptr(1) = 1
        do j = 1, n
            a%col_ptr(j+1) = a%col_ptr(j)+fill(j)
        end do
        ! Upper entries of column j (rows < j) come first, by ascending row,
        ! then the stored lower entries of column j.
        fill = 0
        do k = 1, nnz
            if (rows(k) == cols(k)) cycle
            j = rows(k)
            p = a%col_ptr(j)+fill(j)
            a%row_idx(p) = cols(k)
            fill(j) = fill(j)+1
        end do
        do k = 1, nnz
            j = cols(k)
            p = a%col_ptr(j)+fill(j)
            a%row_idx(p) = rows(k)
            fill(j) = fill(j)+1
        end do
        a%val = 0.0_dp
        do j = 1, n
            do p = a%col_ptr(j), a%col_ptr(j+1)-1
                if (a%row_idx(p) == j) a%val(p) = 1.0_dp
            end do
        end do
    end subroutine symmetric_identity

    integer(c_int) function device_copy(destination, source, bytes, device) result(code)
        type(c_ptr), intent(inout) :: destination
        type(c_ptr), intent(in) :: source
        integer(c_int64_t), intent(in) :: bytes
        integer, intent(in) :: device

        code = op_alloc(destination, int(bytes, c_size_t), int(device, c_int))
        if (code == 0) code = op_upload(destination, source, int(bytes, c_size_t))
    end function device_copy

    subroutine destroy(plan)
        type(plan_t), pointer, intent(inout) :: plan
        integer(c_int) :: ignored

        plan%magic = 0
        ignored = op_free(plan%positions)
        ignored = op_free(plan%perm)
        ignored = op_free(plan%rows)
        ignored = op_free(plan%cols)
        ignored = op_free(plan%sym_ptr)
        ignored = op_free(plan%sym_entry)
        ignored = op_free(plan%sym_col)
        call sparse_destroy(plan%solver)
        deallocate (plan)
    end subroutine destroy

    integer(c_int) function cuda(error, message, capacity) result(code)
        integer(c_int), intent(in) :: error
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        character(len=16) :: text

        code = OK
        if (error == 0) return
        write (text, '(i0)') error
        call put(message, capacity, 'fortsparse_spd_solve: CUDA error '//trim(text))
        code = INTERNAL
    end function cuda

    subroutine put(message, capacity, text)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        character(len=*), intent(in) :: text
        integer :: k, n

        if (capacity == 0) return
        n = min(len(text), int(capacity)-1)
        do k = 1, n
            message(k) = text(k:k)
        end do
        message(n+1) = c_null_char
    end subroutine put
#endif
end module fortsparse_spd_solve_op
