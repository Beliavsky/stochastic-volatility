! Tests of the intraday reader and of realized GARCH. The SV models with
! realized variances are tested in test_general.
program test_realized
    use kind_mod, only: dp
    use sv_rng
    use intraday
    use realized_garch
    implicit none
    integer :: nfail = 0
    call test_calendar()
    call test_bars()
    call test_garch()
    if (nfail > 0) error stop "realized variance tests FAILED"
    print '(a)', "all realized variance tests passed"

contains

    subroutine check(label, got, want, tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: got, want, tol
        logical :: ok
        ok = abs(got - want) <= tol
        if (.not. ok) nfail = nfail + 1
        print '(a4,1x,a,t52,3g15.6)', merge("ok  ", "FAIL", ok), label, got, want, tol
    end subroutine check

    subroutine test_calendar()
        ! Daylight saving began on 12 March 2023, 10 March 2024 and 9 March 2025,
        ! and ended on 5 November 2023, 3 November 2024 and 1 November 2026.
        integer, parameter :: d(3,12) = reshape([2023,3,11, 2023,3,12, 2024,3,9, 2024,3,10, &
            2025,3,8, 2025,3,9, 2023,11,4, 2023,11,5, 2024,11,2, 2024,11,3, 2026,10,31, 2026,11,1], [3, 12])
        integer, parameter :: h(12) = [-5, -4, -5, -4, -5, -4, -4, -5, -4, -5, -4, -5]
        integer :: k, bad
        bad = 0
        do k = 1, 12
            if (ny_offset(d(1,k), d(2,k), d(3,k)) /= h(k)) bad = bad + 1
        end do
        call check("wrong daylight saving dates", real(bad, dp), 0.0_dp, 0.0_dp)
        call check("28 March 2023 was a Tuesday", real(mod(day_number(2023, 3, 28), 7), dp), 2.0_dp, 0.0_dp)
    end subroutine test_calendar

    subroutine test_bars()
        ! A winter day, with a bar missing and trades outside regular hours, and
        ! a shortened summer day.
        character(len=*), parameter :: file = "test_bars_tmp.csv"
        type(day_bars), allocatable :: d(:)
        real(dp) :: p, q, rv
        integer :: u, m, t
        open (newunit=u, file=file, status="replace", action="write")
        write (u, '(a)') "ts_event,symbol,open,high,low,close,volume"
        call bar(u, 8, 28 + 60*6, 50.0_dp, 50.0_dp)                ! 14:28 UTC, 9:28
        do m = 0, 389
            if (m == 100) cycle
            p = 100 + mod(m, 2)
            q = 100 + mod(m + 1, 2)
            call bar(u, 8, 14*60 + 30 + m, p, q)
        end do
        call bar(u, 8, 21*60, 70.0_dp, 70.0_dp)                    ! 16:00
        do m = 0, 209
            call bar(u, 7, 13*60 + 30 + m, 200.0_dp + m, 201.0_dp + m)
        end do
        call bar(u, 7, 13*60 + 30 + 220, 900.0_dp, 900.0_dp)       ! after the early close
        close (u)
        call read_minute_bars(file, d)
        open (newunit=u, file=file, status="old")
        close (u, status="delete")
        call check("days read", real(size(d), dp), 2.0_dp, 0.0_dp)
        if (size(d) /= 2) return
        call check("winter day: bars", real(d(1)%nbar, dp), 389.0_dp, 0.0_dp)
        call check("winter day: open", d(1)%open, 100.0_dp, 1.0e-9_dp)
        call check("winter day: high", d(1)%high, 101.0_dp, 1.0e-9_dp)
        call check("winter day: close", d(1)%close, 100.0_dp, 1.0e-9_dp)
        ! every minute moves by log(1.01), but the missing minute and the one
        ! after it show no change
        rv = 388*(100*log(1.01_dp))**2
        call check("winter day: one-minute variance", realized_variance(d(1), 1), rv, 1.0e-8_dp)
        call check("shortened day: minutes", real(d(2)%nmin, dp), 210.0_dp, 0.0_dp)
        call check("shortened day: close", d(2)%close, 410.0_dp, 1.0e-9_dp)
        rv = 0.0_dp
        do t = 1, 7
            rv = rv + (100*log((200.0_dp + 30*t)/(170.0_dp + 30*t)))**2
        end do
        call check("shortened day: 30-minute variance", realized_variance(d(2), 30), rv, 1.0e-8_dp)
    end subroutine test_bars

    subroutine bar(u, month, minute, o, c)
        ! month 8 stands for the first day, 5 December; 7 for 3 July 2024
        integer, intent(in) :: u, month, minute
        real(dp), intent(in) :: o, c
        write (u, '(a,i2.2,a,i2.2,a,4(",",f0.2),a)') merge("2023-12-05 ", "2024-07-03 ", month == 8), &
            minute/60, ":", mod(minute, 60), ":00+00:00,SPY", o, max(o, c), min(o, c), c, ",10"
    end subroutine bar

    subroutine test_garch()
        ! Recover the parameters, and compare multi-day variances with simulation.
        integer, parameter :: n = 6000, np = 400000
        type(rgfit) :: f, g
        type(rng_state) :: rng
        real(dp) :: y(n), x(n), v(20), s(20), lh, z, xx
        integer :: t, i, k
        call rng_init(rng, 12)
        f = rgfit(omega=0.3_dp, beta=0.4_dp, gamma=0.45_dp, xi=-0.6_dp, phi=1.1_dp, tau1=-0.15_dp, &
            tau2=0.06_dp, su=0.42_dp)
        lh = 0.0_dp
        do t = -200, n
            z = rnorm(rng)
            xx = f%xi + f%phi*lh + f%tau1*z + f%tau2*(z*z - 1) + f%su*rnorm(rng)
            if (t > 0) then
                y(t) = exp(0.5_dp*lh)*z
                x(t) = xx
            end if
            lh = f%omega + f%beta*lh + f%gamma*xx
        end do
        call rg_fit(y, x, .false., .false., g)
        call check("realized GARCH: converged", merge(1.0_dp, 0.0_dp, g%converged), 1.0_dp, 0.0_dp)
        call check("realized GARCH: persistence", g%beta + g%phi*g%gamma, 0.895_dp, 0.025_dp)
        call check("realized GARCH: gamma", g%gamma, f%gamma, 0.04_dp)
        call check("realized GARCH: phi", g%phi, f%phi, 0.08_dp)
        call check("realized GARCH: xi", g%xi, f%xi, 0.08_dp)
        call check("realized GARCH: tau1", g%tau1, f%tau1, 0.02_dp)
        call check("realized GARCH: tau2", g%tau2, f%tau2, 0.015_dp)
        call check("realized GARCH: su", g%su, f%su, 0.015_dp)
        g%lh1 = f%lh1
        call check("realized GARCH: fit beats the truth", min(g%loglik - rg_loglik(y, x, f), 0.0_dp), 0.0_dp, 0.5_dp)
        call rg_variances_ahead(f, 0.8_dp, v)
        s = 0.0_dp
        do i = 1, np
            lh = 0.8_dp
            do k = 1, 20
                s(k) = s(k) + exp(lh)/np
                z = rnorm(rng)
                xx = f%xi + f%phi*lh + f%tau1*z + f%tau2*(z*z - 1) + f%su*rnorm(rng)
                lh = f%omega + f%beta*lh + f%gamma*xx
            end do
        end do
        call check("realized GARCH: variance 5 days ahead", v(5), s(5), 0.006_dp*s(5))
        call check("realized GARCH: variance 20 days ahead", v(20), s(20), 0.008_dp*s(20))
    end subroutine test_garch

end program test_realized
