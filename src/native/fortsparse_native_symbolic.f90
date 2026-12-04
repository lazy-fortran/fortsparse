module fortsparse_native_symbolic
    ! Graph topology only; no numerical values or generated arithmetic leaves.
    use fortsparse_kinds, only: i8
    use fortsparse_status, only: fortsparse_status_t, status_set, &
        FORTSPARSE_OK, FORTSPARSE_INVALID_MATRIX, FORTSPARSE_OUT_OF_MEMORY, &
        FORTSPARSE_INTERNAL_ERROR
    implicit none
    private
    public :: native_symbolic_counts, native_symbolic_workspace_bytes

    interface native_symbolic_counts
        module procedure native_symbolic_counts_i32, native_symbolic_counts_i64
    end interface native_symbolic_counts

contains

    pure integer function symbolic_levels(n) result(levels)
        integer, intent(in) :: n
        integer :: span
        levels = 0
        span = n
        do while (span > 1)
            levels = levels + 1
            span = span/2
        end do
    end function symbolic_levels

    pure integer(i8) function native_symbolic_workspace_bytes(n) result(bytes)
        ! Actual temporary array payload below; no caller arrays or RSS overhead.
        integer, intent(in) :: n
        integer(i8) :: columns
        bytes = 0_i8
        if (n <= 0) return
        columns = int(n, i8)
        bytes = 4_i8*(5_i8*columns + 2_i8 + &
            (columns + 1_i8)*(symbolic_levels(n) + 1_i8)) + &
            8_i8*(columns + 1_i8)
    end function native_symbolic_workspace_bytes

    subroutine native_symbolic_counts_i32(n, col_ptr, row_idx, parent, count, status)
        ! Caller owns canonical, sorted, symmetric, one-based CSC validation.
        ! parent is the elimination forest (zero roots); count excludes L's
        ! diagonal. All temporary storage is released on return.
        integer, intent(in) :: n, col_ptr(:), row_idx(:)
        include 'fortsparse_native_symbolic_counts.inc'
    end subroutine native_symbolic_counts_i32

    subroutine native_symbolic_counts_i64(n, col_ptr, row_idx, parent, count, status)
        ! 64-bit column pointers for patterns with more than huge(0) entries.
        integer, intent(in) :: n, row_idx(:)
        integer(i8), intent(in) :: col_ptr(:)
        include 'fortsparse_native_symbolic_counts.inc'
    end subroutine native_symbolic_counts_i64

    integer function lowest_common_ancestor(first, second, depth, up, levels) &
            result(common)
        integer, intent(in) :: first, second, depth(0:), up(0:, 0:), levels
        integer :: a, b, difference, level

        a = first
        b = second
        if (depth(a) < depth(b)) then
            a = second
            b = first
        end if
        difference = depth(a) - depth(b)
        do level = 0, levels
            if (btest(difference, level)) a = up(a, level)
        end do
        if (a == b) then
            common = a
            return
        end if
        do level = levels, 0, -1
            if (up(a, level) /= up(b, level)) then
                a = up(a, level)
                b = up(b, level)
            end if
        end do
        common = up(a, 0)
    end function lowest_common_ancestor

    subroutine sort_preorder(vertices, number, preorder)
        ! In-place heapsort; no allocation, recursion or quadratic worst case.
        integer, intent(inout) :: vertices(:)
        integer, intent(in) :: number, preorder(:)
        integer :: first, last, temporary

        do first = number/2, 1, -1
            call sift(first, number)
        end do
        do last = number, 2, -1
            temporary = vertices(1)
            vertices(1) = vertices(last)
            vertices(last) = temporary
            call sift(1, last - 1)
        end do

    contains

        subroutine sift(first, last)
            integer, intent(in) :: first, last
            integer :: root, child, value

            root = first
            value = vertices(root)
            do while (root <= last/2)
                child = 2*root
                if (child < last) then
                    if (preorder(vertices(child)) < &
                        preorder(vertices(child + 1))) child = child + 1
                end if
                if (preorder(value) >= preorder(vertices(child))) exit
                vertices(root) = vertices(child)
                root = child
            end do
            vertices(root) = value
        end subroutine sift
    end subroutine sort_preorder
end module fortsparse_native_symbolic
