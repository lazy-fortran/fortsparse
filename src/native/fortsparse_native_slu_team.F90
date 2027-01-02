submodule (fortsparse_native_slu) fortsparse_native_slu_team
    ! Normal solves with real factors by a team of threads. The elimination tree
    ! is cut into branches, subtrees that one thread walks alone, and the top
    ! above them, whose wide panels the team shares row by row (forward) and
    ! column by column (backward). A branch collects what it takes from the
    ! unknowns of the top in the column carry of its thread. The result differs
    ! from the serial solve only by the order of these sums.
    implicit none
    ! Panels below TEAM_PANEL entries are not shared: waking the team costs more.
    integer(i8), parameter :: TEAM_PANEL = 20000_i8
    integer, parameter :: BRANCHES_PER_THREAD = 8
contains
    module subroutine build_team(self)
        class(slu_factor_t), intent(inout) :: self
        ! Automatic arrays would allocate also for factors without a team.
        integer, allocatable :: parent(:), size1(:), owner(:)
        integer(i8), allocatable :: work(:)
        integer(i8) :: limit
        integer :: s, m, w, threads, branches, tops
        logical, allocatable :: top(:)
        call free_team(self)
        threads = self%requested_threads
        !$ if (threads < 1) threads = omp_get_max_threads()
        ! The columns of carry stay well below the factors they help to read.
        threads = int(min(int(threads, i8), self%factor_nnz/(4_i8*max(self%n, 1))))
        if (self%factor_nnz < self%team_min_nnz .or. threads < 2) return
        allocate(parent(self%node_count), size1(self%node_count), owner(self%n), &
            work(self%node_count), top(self%node_count))
        do s = 1, self%node_count
            owner(self%panels(s)%first:self%panels(s)%first+self%panels(s)%width-1) = s
        end do
        parent = 0
        size1 = 1
        do s = 1, self%node_count
            m = self%panels(s)%m
            w = self%panels(s)%width
            work(s) = int(m, i8)*w
        end do
        limit = sum(work)/(BRANCHES_PER_THREAD*threads)
        do s = 1, self%node_count
            if (self%panels(s)%m == self%panels(s)%width) cycle
            parent(s) = owner(self%panels(s)%rows(self%panels(s)%width+1))
            work(parent(s)) = work(parent(s))+work(s)
            size1(parent(s)) = size1(parent(s))+size1(s)
        end do
        top = work > limit
        branches = 0
        tops = count(top)
        do s = 1, self%node_count
            if (top(s)) cycle
            if (parent(s) /= 0) then
                if (.not. top(parent(s))) cycle
            end if
            branches = branches+1
        end do
        allocate(self%branch_first(branches), self%branch_last(branches), self%tops(tops))
        branches = 0
        do s = 1, self%node_count
            if (top(s)) cycle
            if (parent(s) /= 0) then
                if (.not. top(parent(s))) cycle
            end if
            branches = branches+1
            self%branch_last(branches) = s
            self%branch_first(branches) = s-size1(s)+1
        end do
        self%tops = pack([(s, s = 1, self%node_count)], top)
        ! The nodes of a branch are consecutive in a postorder. Each of them is
        ! then in exactly one branch or in the top.
        if (sum(self%branch_last-self%branch_first+1)+tops /= self%node_count .or. &
            any(self%branch_first(2:) <= self%branch_last(:max(branches-1, 0)))) then
            call free_team(self)
            return
        end if
        allocate(self%carry(self%n, threads))
        self%team = threads
    end subroutine build_team

    module subroutine free_team(self)
        class(slu_factor_t), intent(inout) :: self
        self%team = 0
        if (allocated(self%branch_first)) deallocate(self%branch_first)
        if (allocated(self%branch_last)) deallocate(self%branch_last)
        if (allocated(self%tops)) deallocate(self%tops)
        if (allocated(self%carry)) deallocate(self%carry)
    end subroutine free_team

    module subroutine team_normal(self)
        ! solve_work := M^-1 solve_work.
        class(slu_factor_t), intent(inout) :: self
        integer :: me, b, s, t, k, j, m, w, first, inner, last, team, lo, hi
        integer(i8) :: l0
        real(dp) :: value
        !$omp parallel num_threads(self%team) default(shared) private(me, b, s, t, k, &
        !$omp j, m, w, first, inner, last, team, lo, hi, l0, value)
        me = 1
        team = 1
        !$ me = omp_get_thread_num()+1
        !$ team = omp_get_num_threads()
        do k = 1, size(self%tops)
            associate (p => self%panels(self%tops(k)))
                self%carry(p%first:p%first+p%width-1, me) = 0.0_dp
            end associate
        end do
        !$omp do schedule(dynamic, 1)
        do b = size(self%branch_last), 1, -1
            last = self%panels(self%branch_last(b))%first+ &
                self%panels(self%branch_last(b))%width-1
            do s = self%branch_first(b), self%branch_last(b)
                m = self%panels(s)%m
                w = self%panels(s)%width
                first = self%panels(s)%first
                l0 = self%panels(s)%offset_l
                call slu_apply_swaps(self%solve_work(first), self%pivots(first), w, .false.)
                call slu_block_lower(self%values(l0+1), m, w, self%solve_work(first))
                inner = w
                do while (inner < m)
                    if (self%panels(s)%rows(inner+1) > last) exit
                    inner = inner+1
                end do
                do j = 1, w
                    value = self%solve_work(first+j-1)
                    if (inner > w) call spd_scatter_update(self%solve_work, &
                        self%panels(s)%rows(w+1:), &
                        self%values(l0+int(j-1, i8)*m+w+1), inner-w, value)
                    if (m > inner) call spd_scatter_update(self%carry(:, me), &
                        self%panels(s)%rows(inner+1:), &
                        self%values(l0+int(j-1, i8)*m+inner+1), m-inner, value)
                end do
            end do
        end do
        !$omp end do
        !$omp do schedule(static)
        do k = 1, size(self%tops)
            first = self%panels(self%tops(k))%first
            last = first+self%panels(self%tops(k))%width-1
            do t = 1, team
                self%solve_work(first:last) = self%solve_work(first:last)+ &
                    self%carry(first:last, t)
            end do
        end do
        !$omp end do
        do k = 1, size(self%tops)
            s = self%tops(k)
            m = self%panels(s)%m
            w = self%panels(s)%width
            first = self%panels(s)%first
            l0 = self%panels(s)%offset_l
            !$omp single
            call slu_apply_swaps(self%solve_work(first), self%pivots(first), w, .false.)
            call slu_block_lower(self%values(l0+1), m, w, self%solve_work(first))
            if (int(m-w, i8)*w < TEAM_PANEL) call take(self, s, w+1, m)
            !$omp end single
            if (int(m-w, i8)*w < TEAM_PANEL) cycle
            lo = w+1+int(int(m-w, i8)*(me-1)/team)
            hi = w+int(int(m-w, i8)*me/team)
            call take(self, s, lo, hi)
            !$omp barrier
        end do
        do k = size(self%tops), 1, -1
            s = self%tops(k)
            m = self%panels(s)%m
            w = self%panels(s)%width
            first = self%panels(s)%first
            l0 = self%panels(s)%offset_l
            if (int(m-w, i8)*w >= TEAM_PANEL) then
                call give(self, s, 1+(w*(me-1))/team, (w*me)/team)
                !$omp barrier
            end if
            !$omp single
            if (m > w .and. int(m-w, i8)*w < TEAM_PANEL) call give(self, s, 1, w)
            call slu_block_upper(self%values(l0+1), m, w, self%solve_work(first))
            !$omp end single
        end do
        !$omp do schedule(dynamic, 1)
        do b = size(self%branch_last), 1, -1
            do s = self%branch_last(b), self%branch_first(b), -1
                m = self%panels(s)%m
                w = self%panels(s)%width
                first = self%panels(s)%first
                l0 = self%panels(s)%offset_l
                if (m > w) call give(self, s, 1, w)
                call slu_block_upper(self%values(l0+1), m, w, self%solve_work(first))
            end do
        end do
        !$omp end do
        !$omp end parallel
    end subroutine team_normal

    ! Rows i0..i1 of the panel s less L21 times its block.
    subroutine take(self, s, i0, i1)
        class(slu_factor_t), intent(inout) :: self
        integer, intent(in) :: s, i0, i1
        integer :: c
        if (i1 < i0) return
        associate (p => self%panels(s))
            do c = 1, p%width
                call spd_scatter_update(self%solve_work, p%rows(i0:), &
                    self%values(p%offset_l+int(c-1, i8)*p%m+i0), i1-i0+1, &
                    self%solve_work(p%first+c-1))
            end do
        end associate
    end subroutine take

    ! Columns c0..c1 of the block of s less U12 times the later unknowns.
    subroutine give(self, s, c0, c1)
        class(slu_factor_t), intent(inout) :: self
        integer, intent(in) :: s, c0, c1
        integer :: c
        real(dp) :: value
        associate (p => self%panels(s))
            do c = c0, c1
                value = self%solve_work(p%first+c-1)
                call spd_gather_update(value, p%rows(p%width+1:), &
                    self%values(p%offset_u+int(c-1, i8)*(p%m-p%width)+1), &
                    self%solve_work, p%m-p%width)
                self%solve_work(p%first+c-1) = value
            end do
        end associate
    end subroutine give
end submodule fortsparse_native_slu_team
