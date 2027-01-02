! Tests of the futures reader and of the factor model: joint-distribution tests
! of whole chains, and recovery of known loadings and covariances.
! Any argument runs only the quick tests of the reader.
program test_factor
    use kind_mod, only: dp
    use sv_rng
    use sv_general, only: gsv_model, gsv_prior, gsv_simulate, tail_t
    use sv_diagnostics, only: inefficiency
    use futures
    use factor_sv
    use dlm_cholesky, only: dlm_scores, dlm_cov
    use cov_forecast, only: mvt_logpdf, min_var_weights
    implicit none
    integer :: nfail = 0
    call test_rolls()
    call test_dlm()
    call test_filter()
    call test_filter_tails()
    if (command_argument_count() == 0) then
        call geweke("one factor", 1, .false.)
        call geweke("two factors", 2, .false.)
        call geweke("two factors, t errors", 2, .true.)
        call test_recovery()
    end if
    if (nfail > 0) error stop "factor model tests FAILED"
    print '(a)', "all factor model tests passed"

contains

    subroutine check(label, got, want, tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: got, want, tol
        logical :: ok
        ok = abs(got - want) <= tol
        if (.not. ok) nfail = nfail + 1
        print '(a4,1x,a,t52,3g15.6)', merge("ok  ", "FAIL", ok), label, got, want, tol
    end subroutine check

    subroutine test_rolls()
        ! Two contracts of one root, with prices 10 apart. Volume moves to the
        ! second on day 3, so day 4 has the first return from it.
        character(len=*), parameter :: f1 = "TESTH23.txt", f2 = "TESTM23.txt", f3 = "futures_test.csv"
        real(dp), parameter :: p1(5) = [100.0_dp, 101.0_dp, 103.0_dp, 102.0_dp, 105.0_dp]
        type(futures_root) :: r(1)
        integer, allocatable :: dates(:), d2(:)
        integer :: held(5), unit, d
        real(dp) :: y(5,1), x(nslot,5,1)
        real(dp), allocatable :: y2(:,:), v2(:,:,:)
        logical :: ok(5)
        call write_contract(f1, p1, [9, 9, 2, 1, 1])
        call write_contract(f2, p1 + 10.0_dp, [1, 2, 9, 9, 9])
        call read_contracts(".", "TEST", 2023, 2023, r(1))
        call trading_days(r, dates)
        call check("futures: days", real(size(dates), dp), 5.0_dp, 0.0_dp)
        call held_contracts(r(1), dates, held)
        call check("futures: wrong contracts held", real(count(held /= [0, 1, 1, 2, 2]), dp), 0.0_dp, 0.0_dp)
        call day_returns(r(1), dates, held, y(:,1), x(:,:,1), ok)
        call check("futures: return before the roll", y(3,1), 100*log(103.0_dp/101.0_dp), 1.0e-9_dp)
        call check("futures: return after the roll", y(4,1), 100*log(112.0_dp/113.0_dp), 1.0e-9_dp)
        call check("futures: session returns add up", sum(x(:,4,1)), 100*log(112.0_dp/111.0_dp), 1.0e-9_dp)
        ok(1) = .false.
        call write_daily(f3, ["TEST    "], dates, y, x, ok)
        call read_daily(f3, ["TEST    "], d2, y2, v2)
        call check("futures: days written and read", real(size(d2), dp), 4.0_dp, 0.0_dp)
        call check("futures: return written and read", y2(3,1), y(4,1), 1.0e-6_dp)
        call check("futures: variance written and read", v2(1,1,3), sum(x(:,4,1)**2), 1.0e-6_dp)
        do d = 1, 3
            open (newunit=unit, file=merge(f1//"     ", merge(f2//"     ", f3, d == 2), d == 1))
            close (unit, status="delete")
        end do
    end subroutine test_rolls

    subroutine test_dlm()
        ! Without discounting, the scores add up to the log marginal likelihood
        ! of a regression with a normal inverse gamma prior.
        integer, parameter :: n = 50
        type(rng_state) :: rng
        real(dp) :: y(n), x(n,1), score(n), prec, f
        integer :: i
        call rng_init(rng, 5)
        do i = 1, n
            x(i,1) = rnorm(rng)
            y(i) = 0.7_dp*x(i,1) + 0.5_dp*rnorm(rng)
        end do
        prec = 1.0_dp + sum(x**2)
        f = log_gamma(0.5_dp*(5 + n)) - log_gamma(2.5_dp) + 2.5_dp*log(5.0_dp) - 0.5_dp*n*log(acos(-1.0_dp)) &
            - 0.5_dp*log(prec) - 0.5_dp*(5 + n)*log(5.0_dp + sum(y**2) - sum(x(:,1)*y)**2/prec)
        call dlm_scores(y, x, 1.0_dp, 1.0_dp, score)
        call check("discount filter: marginal likelihood", sum(score), f, 1.0e-8_dp)
    end subroutine test_dlm

    subroutine test_filter()
        ! Constant volatilities: the filter must give the normal density with
        ! the known covariance matrix. Then the covariances of dlm_cov, whose
        ! coefficients settle at known values without discounting.
        integer, parameter :: n = 4000, p = 3, q = 2
        type(rng_state) :: rng
        type(fsv_params) :: d
        real(dp) :: y(n,p), h(p,p,n), sc(n), c(p,p), f(q), w(p), s
        integer :: t, i
        call rng_init(rng, 23)
        d%b = reshape([1.0_dp, 0.5_dp, -0.4_dp, 0.3_dp, 1.0_dp, 0.8_dp], [p, q])
        allocate(d%e(nfpar,p), d%f(nfpar,q))
        d%e = spread([-1.0_dp, 0.5_dp, 1.0e-6_dp, 0.0_dp, 0.0_dp], 2, p)
        d%f = spread([0.2_dp, 0.5_dp, 1.0e-6_dp, -0.5_dp, 0.0_dp], 2, q)
        c = exp(0.2_dp)*matmul(d%b, transpose(d%b))
        do i = 1, p
            c(i,i) = c(i,i) + exp(-1.0_dp)
        end do
        do t = 1, n
            do i = 1, q
                f(i) = exp(0.1_dp)*rnorm(rng)
            end do
            do i = 1, p
                y(t,i) = sum(d%b(i,:)*f) + exp(-0.5_dp)*rnorm(rng)
            end do
        end do
        call fsv_filter(rng, d, y(:20,:), 50, h(:,:,:20), sc(:20))
        s = 0.0_dp
        do t = 1, 20
            s = s + mvt_logpdf(y(t,:), c, 1.0e7_dp)
        end do
        call check("factor filter: log density", sum(sc(:20)), s, 1.0e-2_dp)
        call check("factor filter: covariances", maxval(abs(h(:,:,20) - c)), 0.0_dp, 1.0e-4_dp)
        call dlm_cov(y, [2, 3, 1], 1.0_dp, 0.9995_dp, h, sc)
        call check("discount filter: covariances", maxval(abs(h(:,:,n) - c)), 0.0_dp, 0.2_dp)
        call check("discount filter: symmetric", maxval(abs(h(:,:,n) - transpose(h(:,:,n)))), 0.0_dp, 1.0e-12_dp)
        w = min_var_weights(c)
        s = sum(w*matmul(c, w))
        call check("minimum variance: first-order condition", maxval(abs(matmul(c, w) - s)), 0.0_dp, 1.0e-10_dp)
    end subroutine test_filter

    subroutine test_filter_tails()
        ! With persistent volatility, leverage and t errors, portfolio returns
        ! scaled by the forecast covariances must have unit variance, and wrong
        ! parameters must score lower.
        integer, parameter :: n = 3000, p = 3, q = 1
        type(rng_state) :: rng
        type(fsv_params) :: d, bad
        real(dp) :: y(n,p), h(p,p,n), sc(n), sb(n), lv(p+q), z, par(nfpar,p+q), x(p+q), r(n), w(p)
        integer :: t, k
        call rng_init(rng, 29)
        d%b = reshape([1.0_dp, 0.7_dp, -0.5_dp], [p, q])
        allocate(d%e(nfpar,p), d%f(nfpar,q))
        d%e = spread([-1.0_dp, 0.95_dp, 0.25_dp, 0.0_dp, 8.0_dp], 2, p)
        d%f = spread([0.0_dp, 0.95_dp, 0.3_dp, -0.7_dp, 8.0_dp], 2, q)
        par(:,:p) = d%e
        par(:,p+1:) = d%f
        lv = par(1,:)
        do t = 1, n
            do k = 1, p + q
                z = rnorm(rng)
                x(k) = exp(0.5_dp*lv(k))*z*sqrt(0.5_dp*par(5,k)/rgamma(rng, 0.5_dp*par(5,k)))
                lv(k) = par(1,k) + par(2,k)*(lv(k) - par(1,k)) + par(3,k)*(par(4,k)*z &
                    + sqrt(1.0_dp - par(4,k)**2)*rnorm(rng))
            end do
            y(t,:) = x(:p) + d%b(:,1)*x(p+1)
        end do
        call fsv_filter(rng, d, y, 2000, h, sc)
        do t = 1, n
            w = min_var_weights(h(:,:,t))
            r(t) = sum(w*y(t,:))**2/sum(w*matmul(h(:,:,t), w))
        end do
        call check("factor filter: scaled portfolio variance", sum(r)/n, 1.0_dp, 0.12_dp)
        bad = d
        bad%f(4,1) = 0.7_dp
        call fsv_filter(rng, bad, y, 2000, h, sb)
        print '(a,f8.1)', "     log score lost with the wrong sign of leverage:", sum(sc) - sum(sb)
        if (sum(sc) < sum(sb) + 5.0_dp) nfail = nfail + 1
    end subroutine test_filter_tails

    subroutine write_contract(file, p, vol)
        ! Each session opens 1 below its close p and gets there at 12:00. There
        ! is no bar at 10:00, and there are bars outside the session.
        character(len=*), intent(in) :: file
        real(dp), intent(in) :: p(:)
        integer, intent(in) :: vol(:)
        integer :: unit, d, k
        real(dp) :: c
        open (newunit=unit, file=file, status="replace", action="write")
        do d = 1, size(p)
            write (unit, '(a,i2.2,a)') "03/", d, "/2023,09:15,50,50,50,50,1000"
            do k = 0, 25
                if (k == 2) cycle
                c = merge(p(d), p(d) - 1.0_dp, k >= 10)
                write (unit, '(a,i2.2,a,i2.2,a,i2.2,4(a,f0.4),a,i0)') "03/", d, "/2023,", (570 + 15*k)/60, ":", &
                    mod(570 + 15*k, 60), ",", p(d) - 1.0_dp, ",", p(d), ",", p(d) - 1.0_dp, ",", c, ",", vol(d)
            end do
            write (unit, '(a,i2.2,a)') "03/", d, "/2023,16:00,50,50,50,50,1000"
        end do
        close (unit)
    end subroutine write_contract

    subroutine geweke(label, q, tails)
        character(len=*), intent(in) :: label
        integer, intent(in) :: q
        logical, intent(in) :: tails
        integer, parameter :: p = 3, n = 6, m = 200000, nf = 14
        character(len=8), parameter :: nm(nf) = ["b(3,1)  ", "b(1,q)  ", "b(3,1)^2", "mu e1   ", "mu f1   ", &
            "phi f1  ", "lsig f1 ", "rho f1  ", "h e1    ", "h f1    ", "f1      ", "f1*b    ", "|f1|    ", "tails   "]
        real(dp), allocatable :: a(:,:), b(:,:)
        real(dp) :: y(n,p), z(nf), s1, s2
        type(rng_state) :: rng
        type(fsv_model) :: md
        type(fsv_prior) :: pr
        type(fsv_options) :: opt
        type(fsv_chain) :: ch
        integer :: i, j
        logical :: ok
        md%anchor = [(i, i=1, q)]
        if (tails) then
            md%e%tail = tail_t
            md%f%tail = tail_t
        end if
        pr%f = gsv_prior(mu_mean=0.2_dp, mu_var=0.5_dp, phi_a=[6.0_dp, 5.0_dp], phi_b=[3.0_dp, 5.0_dp], &
            sig_dof=12.0_dp, sig_ss=1.2_dp, rho_a=[2.0_dp, 4.0_dp], nu_a=16.0_dp, nu_b=1.6_dp)
        pr%e = pr%f
        pr%e%mu_mean = -0.5_dp
        pr%b_mean = 0.4_dp
        pr%b_var = 0.3_dp
        allocate(a(m,nf), b(m,nf))
        call rng_init(rng, 91)
        do i = 1, p
            do j = 1, n
                y(j,i) = rnorm(rng)
            end do
        end do
        call fsv_init(ch, md, y, opt)
        do i = 1, m
            call fsv_simulate_prior(rng, md, pr, n, ch)
            a(i,:) = f(ch, q)
        end do
        ch%adapting = .false.
        ch%sc = 0.5_dp
        do i = 1, p
            call fix(ch%e(i)%adapting, ch%e(i)%block_len, ch%e(i)%th_mean, ch%e(i)%th_cov)
        end do
        do i = 1, q
            call fix(ch%f(i)%adapting, ch%f(i)%block_len, ch%f(i)%th_mean, ch%f(i)%th_cov)
        end do
        do i = 1, m
            call fsv_simulate_y(rng, md, ch, y)
            call fsv_sweep(rng, md, y, opt, pr, ch)
            b(i,:) = f(ch, q)
        end do
        z = 0.0_dp
        do j = 1, nf
            s1 = sum((a(:,j) - sum(a(:,j))/m)**2)/m
            s2 = sum((b(:,j) - sum(b(:,j))/m)**2)/m
            if (s1 > 1.0e-20_dp .and. s2 > 1.0e-20_dp) then
                s2 = s2*inefficiency(b(:,j))
                z(j) = (sum(b(:,j)) - sum(a(:,j)))/m/sqrt((s1 + s2)/m)
            end if
        end do
        ok = all(abs(z) < 4.0_dp)
        if (.not. ok) nfail = nfail + 1
        print '(/,a4,1x,2a)', merge("ok  ", "FAIL", ok), "Geweke: ", label
        print '(5x,14a9)', nm
        print '(5x,14f9.2)', z
    end subroutine geweke

    subroutine fix(adapting, block_len, th_mean, th_cov)
        logical, intent(out) :: adapting
        integer, intent(out) :: block_len
        real(dp), intent(out) :: th_mean(:), th_cov(:,:)
        integer :: i
        adapting = .false.
        block_len = 3
        th_mean = 0.0_dp
        th_mean(1) = 0.8_dp
        th_mean(2) = log(0.1_dp)
        th_cov = 0.0_dp
        do i = 1, size(th_mean)
            th_cov(i,i) = 0.5_dp
        end do
    end subroutine fix

    pure function f(ch, q) result(r)
        type(fsv_chain), intent(in) :: ch
        integer, intent(in) :: q
        real(dp) :: r(14), x
        x = ch%x(2,1)/(1.0_dp + abs(ch%x(2,1)))
        r = [ch%b(3,1), ch%b(1,q), ch%b(3,1)**2, ch%e(1)%p%mu, ch%f(1)%p%mu, &
            ch%f(1)%p%phi(1), log(ch%f(1)%p%sigma(1)), ch%f(1)%p%rho(1), &
            ch%e(1)%p%mu + ch%e(1)%a(3,1), ch%f(1)%p%mu + ch%f(1)%a(3,1), x, x*ch%b(3,1), abs(x), &
            log(ch%e(1)%lam(1)) + log(ch%f(1)%lam(2))]
    end function f

    subroutine test_recovery()
        ! Five series, two factors whose covariance contributions for series 1
        ! and 2 have opposite signs, so their correlation changes sign.
        integer, parameter :: n = 2000, p = 5, q = 2
        real(dp), parameter :: b0(p,q) = reshape([1.0_dp, -0.5_dp, 0.8_dp, 0.3_dp, 0.0_dp, &
            0.6_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.8_dp], [p, q])
        type(rng_state) :: rng
        type(fsv_model) :: md
        type(fsv_prior) :: pr
        type(fsv_options) :: opt
        type(fsv_chain) :: ch
        type(fsv_result) :: res
        real(dp) :: y(n,p), dum(n), c(p,p), r0(n), r1(n), m, s, worst
        integer :: i, j, t
        call rng_init(rng, 17)
        md%anchor = [1, 2]
        y = 1.0_dp
        y(1,:) = 0.5_dp
        call fsv_init(ch, md, y, opt)
        ch%b = b0
        call rng_init(rng, 18)
        do i = 1, p
            ch%e(i)%p%mu = -1.0_dp; ch%e(i)%p%phi(1) = 0.95_dp; ch%e(i)%p%sigma(1) = 0.2_dp
            call gsv_simulate(rng, md%e, ch%e(i)%p, dum, ch%e(i)%a, ch%e(i)%g, ch%e(i)%lam)
        end do
        do j = 1, q
            ch%f(j)%p%mu = 0.0_dp; ch%f(j)%p%phi(1) = 0.97_dp; ch%f(j)%p%sigma(1) = 0.3_dp
            ch%f(j)%p%rho(1) = merge(-0.6_dp, 0.0_dp, j == 1)
            call gsv_simulate(rng, md%f, ch%f(j)%p, ch%x(:,j), ch%f(j)%a, ch%f(j)%g, ch%f(j)%lam)
        end do
        call fsv_simulate_y(rng, md, ch, y)
        do t = 1, n
            c = fsv_cov(ch, t)
            r0(t) = c(1,2)/sqrt(c(1,1)*c(2,2))
        end do
        opt%nburn = 1500
        opt%nkeep = 3000
        call fsv_fit(rng, md, y, opt, pr, res)
        print '(/,a)', "Recovery: loadings, true, mean and sd"
        worst = 0.0_dp
        do j = 1, q
            do i = 1, p
                m = sum(res%b(:,i,j))/opt%nkeep
                s = sqrt(sum((res%b(:,i,j) - m)**2)/opt%nkeep)
                print '(2i4,3f9.3)', i, j, b0(i,j), m, s
                if (i /= md%anchor(j)) worst = max(worst, abs(m - b0(i,j))/s)
            end do
        end do
        call check("largest error of a loading, in sd", worst, 0.0_dp, 3.5_dp)
        m = sum(res%f(:,4,1))/opt%nkeep
        call check("leverage of the first factor", m, -0.6_dp, 0.2_dp)
        r1 = res%cov(1,2,:)/sqrt(res%cov(1,1,:)*res%cov(2,2,:))
        print '(a,2f8.3)', "true correlation of series 1 and 2, range", minval(r0), maxval(r0)
        r0 = r0 - sum(r0)/n
        r1 = r1 - sum(r1)/n
        call check("fit of the path of the correlation", sum(r0*r1)/sqrt(sum(r0**2)*sum(r1**2)), 1.0_dp, 0.3_dp)
    end subroutine test_recovery

end program test_factor
