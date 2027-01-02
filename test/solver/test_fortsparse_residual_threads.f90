program test_fortsparse_residual_threads
    ! Residuals and backward errors on eight threads against sums in real128 over
    ! the entries, and against one thread to the last bit, for A, A^T and A^H with
    ! rows in ascending and in scrambled order.
    use fortsparse, only: dp
    use fortsparse_native_residual, only: native_residual_error
    !$ use omp_lib, only: omp_set_num_threads
    implicit none
    integer, parameter :: qp = selected_real_kind(30), n = 1500, per_column = 300
    integer, allocatable :: rows(:), ascending(:)
    integer :: ptr(n + 1), j, k, operation, seed
    complex(dp), allocatable :: a(:)
    complex(dp) :: x(n), b(n)
    real(dp), allocatable :: real_a(:)
    allocate (ascending(n*per_column), a(n*per_column))
    seed = 17
    ptr = [(1 + per_column*(j - 1), j = 1, n + 1)]
    do j = 1, n
        ! Gaps of 1 to 5 rows, from a first row that moves with the column
        k = ptr(j)
        ascending(k) = 1 + modulo(7*j, 90)
        do k = ptr(j) + 1, ptr(j + 1) - 1
            ascending(k) = ascending(k - 1) + 1 + int(3.7_dp*uniform())
        end do
    end do
    if (maxval(ascending) > n) error stop 'rows of the test'
    do k = 1, size(a)
        a(k) = cmplx(uniform() - 0.5_dp, uniform() - 0.5_dp, dp)*10.0_dp**(8*uniform() - 4)
    end do
    do j = 1, n
        x(j) = cmplx(uniform() - 0.5_dp, uniform() - 0.5_dp, dp)
        b(j) = cmplx(uniform() - 0.5_dp, uniform() - 0.5_dp, dp)
    end do
    real_a = real(a, dp)
    rows = ascending
    do operation = 0, 2
        call compare()
    end do
    do j = 1, n
        rows(ptr(j):ptr(j + 1) - 1) = cshift(ascending(ptr(j):ptr(j + 1) - 1), modulo(j, per_column))
    end do
    call compare_scrambled()
    print '(a)', 'threaded residuals passed'
contains
    real(dp) function uniform()
        seed = modulo(16807*modulo(seed, 127773) - 2836*(seed/127773), 2147483647)
        uniform = real(seed, dp)/2147483647.0_dp
    end function uniform

    subroutine compare_scrambled()
        operation = 0
        call compare()
    end subroutine compare_scrambled

    subroutine compare()
        complex(dp) :: r(n), serial(n)
        real(dp) :: real_r(n), real_serial(n), d(n), d_serial(n), e, w, e_serial, w_serial
        complex(qp) :: exact(n), entry
        real(qp) :: real_exact(n), sizes(n), real_sizes(n)
        integer :: from, to, i
        exact = b; real_exact = real(b, dp); sizes = abs(exact); real_sizes = abs(real_exact)
        do i = 1, n
            do k = ptr(i), ptr(i + 1) - 1
                to = merge(rows(k), i, operation == 0); from = merge(i, rows(k), operation == 0)
                entry = a(k)
                if (operation == 2) entry = conjg(entry)
                exact(to) = exact(to) - entry*x(from)
                sizes(to) = sizes(to) + abs(entry)*abs(cmplx(x(from), kind=qp))
                real_exact(to) = real_exact(to) - real(a(k), qp)*real(x(from), qp)
                real_sizes(to) = real_sizes(to) + abs(real(a(k), qp)*real(x(from), qp))
            end do
        end do
        !$ call omp_set_num_threads(1)
        call native_residual_error(ptr, rows, a, b, x, operation, 1.0_dp, serial, e_serial, &
            d_serial, w_serial)
        !$ call omp_set_num_threads(8)
        call native_residual_error(ptr, rows, a, b, x, operation, 1.0_dp, r, e, d, w)
        call check(maxval(abs(cmplx(r, kind=qp) - exact)/sizes), maxval(abs(d - sizes)/sizes), &
            abs(w - maxval(abs(exact)/sizes)), 'complex')
        if (any(r /= serial) .or. any(d /= d_serial) .or. e /= e_serial .or. w /= w_serial) &
            error stop 'complex residual depends on the threads'
        !$ call omp_set_num_threads(1)
        call native_residual_error(ptr, rows, real_a, real(b, dp), real(x, dp), operation, &
            1.0_dp, real_serial, e_serial, d_serial, w_serial)
        !$ call omp_set_num_threads(8)
        call native_residual_error(ptr, rows, real_a, real(b, dp), real(x, dp), operation, &
            1.0_dp, real_r, e, d, w)
        call check(maxval(abs(real_r - real_exact)/real_sizes), &
            maxval(abs(d - real_sizes)/real_sizes), abs(w - maxval(abs(real_exact)/real_sizes)), 'real')
        if (any(real_r /= real_serial) .or. any(d /= d_serial) .or. e /= e_serial &
            .or. w /= w_serial) error stop 'real residual depends on the threads'
    end subroutine compare

    subroutine check(r, d, w, label)
        ! A sum of m products has a relative error below (m + 2) eps of its
        ! sizes, twice that for complex products. No row has more than n entries.
        real(qp), intent(in) :: r, d, w
        character(*), intent(in) :: label
        real(qp), parameter :: bound = 2*(n + 3)*epsilon(1.0_dp)
        print '(a,i2,3es10.2)', label, operation, real(r, dp), real(d, dp), real(w, dp)
        if (.not. max(r, d, w) <= bound) error stop 'residual against real128'
    end subroutine check
end program test_fortsparse_residual_threads
