! Body of native_symbolic_counts for the pointer kind of col_ptr; included by
! the 32-bit and 64-bit specifics in fortsparse_native_symbolic.
        integer, intent(out) :: parent(:), count(:)
        type(fortsparse_status_t), intent(out) :: status
        integer, allocatable :: ancestor(:), sibling(:), preorder(:), depth(:)
        integer, allocatable :: up(:, :), starts(:)
        integer(i8), allocatable :: delta(:)
        integer(kind(col_ptr)) :: p
        integer :: levels, ierr, j, i, previous, level, top, clock
        integer :: child, number, common

        call status_set(status, FORTSPARSE_INVALID_MATRIX, &
            'native symbolic: incompatible array extents')
        if (n < 0 .or. n == huge(n)) return
        if (size(col_ptr) /= n + 1) return
        if (size(parent) /= n .or. size(count) /= n) return
        if (col_ptr(1) /= 1) return
        if (col_ptr(n + 1) < 1) return
        if (size(row_idx, kind=i8) /= col_ptr(n + 1) - 1) return
        parent = 0
        count = 0
        if (n == 0) then
            call status_set(status, FORTSPARSE_OK, '')
            return
        end if
        levels = symbolic_levels(n)
        allocate (ancestor(0:n), sibling(n), preorder(n), depth(0:n), &
            up(0:n, 0:levels), starts(n), delta(0:n), stat=ierr)
        if (ierr /= 0) then
            call status_set(status, FORTSPARSE_OUT_OF_MEMORY, &
                'native symbolic: setup allocation failed')
            return
        end if

        ! Standard upper-triangle elimination tree with ancestor compression.
        ancestor = 0
        do j = 1, n
            do p = col_ptr(j), col_ptr(j + 1) - 1
                i = row_idx(p)
                if (i >= j) exit
                do while (i /= 0)
                    if (i >= j) exit
                    previous = ancestor(i)
                    ancestor(i) = j
                    if (previous == 0) parent(i) = j
                    i = previous
                end do
            end do
        end do

        ! Reuse ancestor as child-list heads. Iterative DFS handles deep trees.
        ancestor = 0
        do i = 1, n
            sibling(i) = ancestor(parent(i))
            ancestor(parent(i)) = i
        end do
        top = 0
        child = ancestor(0)
        do while (child /= 0)
            top = top + 1
            starts(top) = child
            child = sibling(child)
        end do
        clock = 0
        do while (top > 0)
            i = starts(top)
            top = top - 1
            clock = clock + 1
            preorder(i) = clock
            child = ancestor(i)
            do while (child /= 0)
                top = top + 1
                starts(top) = child
                child = sibling(child)
            end do
        end do

        ! Parent indices strictly increase. Row zero is valid sentinel padding
        ! for all lifting levels; no indexed expression needs short circuiting.
        depth = 0
        up = 0
        do i = n, 1, -1
            depth(i) = depth(parent(i)) + 1
            up(i, 0) = parent(i)
        end do
        do level = 1, levels
            do i = 1, n
                up(i, level) = up(up(i, level - 1), level - 1)
            end do
        end do

        ! Each column contributes one unit along the union of paths from its
        ! upper neighbors to j, excluding j. Adjacent DFS LCAs remove overlap.
        delta = 0_i8
        do j = 1, n
            number = 0
            do p = col_ptr(j), col_ptr(j + 1) - 1
                i = row_idx(p)
                if (i >= j) exit
                number = number + 1
                starts(number) = i
                delta(i) = delta(i) + 1_i8
            end do
            if (number == 0) cycle
            call sort_preorder(starts, number, preorder)
            do p = 2, number
                common = lowest_common_ancestor(starts(p - 1), starts(p), &
                    depth, up, levels)
                delta(common) = delta(common) - 1_i8
            end do
            delta(j) = delta(j) - 1_i8
        end do
        do i = 1, n
            if (delta(i) < 0_i8 .or. delta(i) > int(n - i, i8)) then
                call status_set(status, FORTSPARSE_INTERNAL_ERROR, &
                    'native symbolic: inconsistent path-union count')
                return
            end if
            count(i) = int(delta(i))
            delta(parent(i)) = delta(parent(i)) + delta(i)
        end do
        call status_set(status, FORTSPARSE_OK, '')
