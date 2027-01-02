program test_fortsparse_csc_sum
    ! Rounds of random entries into one csc_sum_t against a dense sum formed here. Every
    ! round leaves out some entries of the one before and brings new ones, so that a stale
    ! value, a lost new entry or a wrong place shows. Values are small integers: the sums
    ! are exact in any order.
    use fortsparse_kinds, only: dp, i8
    use fortsparse, only: csc_sum_t, fortsparse_status_t, status_ok
    !$ use omp_lib, only: omp_get_thread_num, omp_get_num_threads
    implicit none
    integer, parameter :: nrow = 400, ncol = 300, entries = 60000
    type(csc_sum_t) :: total
    type(fortsparse_status_t) :: status
    real(dp) :: dense(nrow, ncol), work(nrow)
    integer :: row(entries), col(entries), into(nrow), list(nrow)
    real(dp) :: value(entries)
    integer :: seed, round, k, held, j, top

    call total%finish(status)
    if (status_ok(status)) error stop 'finish before start'
    seed = 11
    into = [(k, k=1, nrow)]
    into(7) = 0
    into(9) = 300
    do round = 1, 6
        ! The entries of rounds 5 and 6 are the same.
        if (round == 6) seed = held
        if (round == 5) held = seed
        do k = 1, entries
            row(k) = 1+draw(nrow)
            col(k) = 1+mod(row(k)+draw(20*min(round, 5)), ncol)
            value(k) = draw(9)-4
        end do
        call total%start(nrow, ncol)
        if (round > 2) total%into = into
        dense = 0
        do k = 1, entries
            j = row(k)
            if (round > 2) j = into(j)
            if (j > 0) dense(j, col(k)) = dense(j, col(k))+value(k)
        end do
        !$omp parallel private(k)
        do k = 1, entries
            if (mod(col(k), threads()) == me()) call total%add(row(k), col(k), value(k))
        end do
        !$omp end parallel
        call total%finish(status)
        if (.not. status_ok(status)) error stop 'finish'
        if (round == 6 .and. total%grown) error stop 'the same entries extend the pattern'
        if (round == 2 .and. .not. total%grown) error stop 'new entries do not'
        ! More entries after a finish, a whole column at once and one alone.
        work = 0
        top = 0
        do k = 1, nrow, 1+round
            top = top+1
            list(top) = k
            work(k) = k
            dense(k, 5) = dense(k, 5)+k
        end do
        call total%add_column(5, work, list, top)
        if (any(abs(work) > 0)) error stop 'column is not cleared'
        call total%add(3, 11, 2.0_dp)
        dense(3, 11) = dense(3, 11)+2
        call total%finish(status)
        if (.not. status_ok(status)) error stop 'second finish'
        call compare()
    end do
    print '(a,i0,a)', 'csc_sum: ', total%a%nnz, ' entries after 6 rounds verified'
contains
    integer function me()
        me = 0
        !$ me = omp_get_thread_num()
    end function me

    integer function threads()
        threads = 1
        !$ threads = omp_get_num_threads()
    end function threads

    integer function draw(n)
        integer, intent(in) :: n
        seed = int(modulo(1103515245_i8*seed+12345_i8, 2147483648_i8))
        draw = int(int(seed, i8)*n/2147483648_i8)
    end function draw

    subroutine compare()
        integer :: c, p, last
        real(dp) :: got(nrow, ncol)
        got = 0
        do c = 1, ncol
            last = 0
            do p = total%a%col_ptr(c), total%a%col_ptr(c+1)-1
                if (total%a%row_idx(p) <= last) error stop 'rows out of order'
                last = total%a%row_idx(p)
                got(last, c) = total%a%val(p)
            end do
        end do
        if (any(abs(got-dense) > 0)) error stop 'csc_sum differs from the dense sum'
    end subroutine compare
end program test_fortsparse_csc_sum
