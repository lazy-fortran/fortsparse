submodule (fortsparse_native_slu) fortsparse_native_slu_team
    ! Normal solves with real factors by a team of threads. The elimination tree
    ! is cut into branches, subtrees that one thread walks alone, and the top
    ! above them, whose wide panels the team shares column by column. Shared rows
    ! would give each thread many short pieces of memory. What a thread takes
    ! from unknowns that others change as well stays in its column of carry until
    ! they are solved. The result differs from the serial solve only by the order
    ! of these sums.
    use fortnum_blas12, only: fortnum_dgemv
    implicit none
    ! Panels below TEAM_PANEL entries are not shared: waking the team costs more.
    integer(i8), parameter :: TEAM_PANEL = 20000_i8
    integer, parameter :: BRANCHES_PER_THREAD = 8
    ! Unknowns of a wide diagonal block that one thread solves at once.
    integer, parameter :: TEAM_BLOCK = 128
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
        ! Below the unknowns each thread has room for the rows of one panel.
        allocate(self%carry(self%n+maxval(self%panels%m-self%panels%width), threads))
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
        integer :: me, b, s, t, k, j, m, w, first, inner, last, team
        integer(i8) :: l0
        real(dp) :: value
        !$omp parallel num_threads(self%team) default(shared) private(me, b, s, t, k, &
        !$omp j, m, w, first, inner, last, team, l0, value)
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
        do k = 1, size(self%tops)
            s = self%tops(k)
            m = self%panels(s)%m
            w = self%panels(s)%width
            first = self%panels(s)%first
            l0 = self%panels(s)%offset_l
            call collect(self, first+(w*(me-1))/team, first+(w*me)/team-1, team)
            !$omp barrier
            !$omp single
            call slu_apply_swaps(self%solve_work(first), self%pivots(first), w, .false.)
            !$omp end single
            do j = 1, w, TEAM_BLOCK
                last = min(j+TEAM_BLOCK-1, w)
                if (j > 1) then
                    call add_columns(self, s, j, last, 1+((j-1)*(me-1))/team, &
                        ((j-1)*me)/team, me)
                    !$omp barrier
                end if
                !$omp single
                if (j > 1) call collect(self, first+j-1, first+last-1, team)
                call slu_block_lower(self%values(l0+int(j-1, i8)*m+j), m, last-j+1, &
                    self%solve_work(first+j-1))
                !$omp end single
            end do
            if (int(m-w, i8)*w < TEAM_PANEL) then
                !$omp single
                if (m > w) call take(self, s, 1, w, me, .false.)
                !$omp end single
            else
                call take(self, s, 1+(w*(me-1))/team, (w*me)/team, me, .true.)
                !$omp barrier
            end if
        end do
        do k = size(self%tops), 1, -1
            s = self%tops(k)
            m = self%panels(s)%m
            w = self%panels(s)%width
            first = self%panels(s)%first
            l0 = self%panels(s)%offset_l
            if (int(m-w, i8)*w >= TEAM_PANEL) then
                call give(self, s, 1+(w*(me-1))/team, (w*me)/team, me)
                !$omp barrier
            end if
            do j = 1+TEAM_BLOCK*((w-1)/TEAM_BLOCK), 1, -TEAM_BLOCK
                last = min(j+TEAM_BLOCK-1, w)
                if (last < w) then
                    call add_columns(self, s, j, last, last+1+((w-last)*(me-1))/team, &
                        last+((w-last)*me)/team, me)
                    !$omp barrier
                end if
                !$omp single
                if (last < w) then
                    call collect(self, first+j-1, first+last-1, team)
                else if (m > w .and. int(m-w, i8)*w < TEAM_PANEL) then
                    call give(self, s, 1, w, me)
                end if
                call slu_block_upper(self%values(l0+int(j-1, i8)*m+j), m, last-j+1, &
                    self%solve_work(first+j-1))
                !$omp end single
            end do
        end do
        !$omp do schedule(dynamic, 1)
        do b = size(self%branch_last), 1, -1
            do s = self%branch_last(b), self%branch_first(b), -1
                m = self%panels(s)%m
                w = self%panels(s)%width
                first = self%panels(s)%first
                l0 = self%panels(s)%offset_l
                if (m > w) call give(self, s, 1, w, me)
                call slu_block_upper(self%values(l0+1), m, w, self%solve_work(first))
            end do
        end do
        !$omp end do
        !$omp end parallel
    end subroutine team_normal

    ! Unknowns i0..i1 with what the team kept for them, which is zero afterwards.
    subroutine collect(self, i0, i1, team)
        class(slu_factor_t), intent(inout) :: self
        integer, intent(in) :: i0, i1, team
        integer :: t
        do t = 1, team
            self%solve_work(i0:i1) = self%solve_work(i0:i1)+self%carry(i0:i1, t)
            self%carry(i0:i1, t) = 0.0_dp
        end do
    end subroutine collect

    ! The thread me keeps rows i0..i1 of the diagonal block of s less its
    ! columns c0..c1 times their unknowns. Sharing the columns, not the rows,
    ! leaves every thread long pieces of memory.
    subroutine add_columns(self, s, i0, i1, c0, c1, me)
        class(slu_factor_t), intent(inout) :: self
        integer, intent(in) :: s, i0, i1, c0, c1, me
        associate (p => self%panels(s))
            call fortnum_dgemv('N', i1-i0+1, c1-c0+1, -1.0_dp, &
                self%values(p%offset_l+int(c0-1, i8)*p%m+i0), p%m, &
                self%solve_work(p%first+c0-1), 1, 1.0_dp, &
                self%carry(p%first+i0-1, me), 1)
        end associate
    end subroutine add_columns

    ! Columns c0..c1 of L21 of the panel s times their unknowns, subtracted from
    ! the later unknowns or, while others do the same, kept by the thread me.
    subroutine take(self, s, c0, c1, me, keep)
        class(slu_factor_t), intent(inout) :: self
        integer, intent(in) :: s, c0, c1, me
        logical, intent(in) :: keep
        integer :: i, below
        if (c1 < c0) return
        associate (p => self%panels(s), n => self%n)
            below = p%m-p%width
            call fortnum_dgemv('N', below, c1-c0+1, -1.0_dp, &
                self%values(p%offset_l+int(c0-1, i8)*p%m+p%width+1), p%m, &
                self%solve_work(p%first+c0-1), 1, 0.0_dp, self%carry(n+1, me), 1)
            if (keep) then
                !$omp simd
                do i = 1, below
                    self%carry(p%rows(p%width+i), me) = &
                        self%carry(p%rows(p%width+i), me)+self%carry(n+i, me)
                end do
            else
                !$omp simd
                do i = 1, below
                    self%solve_work(p%rows(p%width+i)) = &
                        self%solve_work(p%rows(p%width+i))+self%carry(n+i, me)
                end do
            end if
        end associate
    end subroutine take

    ! Unknowns c0..c1 of the block of s less U12 times the later unknowns.
    subroutine give(self, s, c0, c1, me)
        class(slu_factor_t), intent(inout) :: self
        integer, intent(in) :: s, c0, c1, me
        integer :: i, below
        if (c1 < c0) return
        associate (p => self%panels(s), n => self%n)
            below = p%m-p%width
            !$omp simd
            do i = 1, below
                self%carry(n+i, me) = self%solve_work(p%rows(p%width+i))
            end do
            call fortnum_dgemv('T', below, c1-c0+1, -1.0_dp, &
                self%values(p%offset_u+int(c0-1, i8)*below+1), below, &
                self%carry(n+1, me), 1, 1.0_dp, self%solve_work(p%first+c0-1), 1)
        end associate
    end subroutine give
end submodule fortsparse_native_slu_team
