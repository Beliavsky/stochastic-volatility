! Forecast code: the GARCH family against garch-bfgs likelihoods and simulated
! moments, and the SV forecasts against the grid likelihood and simulation.
program test_forecast
    use kind_mod, only: dp
    use sv_rng
    use sv_types
    use sv_simulate_mod
    use sv_filter, only: grid_loglik
    use sv_forecast
    use garch_family
    use distributions_mod, only: pdf_fs_skewt
    implicit none
    integer :: nfail = 0
    type(rng_state) :: rng
    call rng_init(rng, 8)
    call test_std()
    call test_family()
    call test_sv()
    if (nfail > 0) error stop "forecast tests FAILED"
    print '(a)', "all forecast tests passed"
contains
    subroutine check(label, got, want, tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: got, want, tol
        logical :: ok
        ok = abs(got - want) <= tol
        if (.not. ok) nfail = nfail + 1
        print '(a4,1x,a,t52,3g15.6)', merge("ok  ", "FAIL", ok), label, got, want, tol
    end subroutine check

    subroutine test_std()
        real(dp) :: z, f, c, m(0:2), worst, gap
        real(dp), parameter :: nu = 7.0_dp, xi = 0.85_dp, h = 0.001_dp
        integer :: i
        type(gfit) :: g
        real(dp) :: y(20000), hh
        ! t(5): 1% point 3.36493, scaled to unit variance
        call check("t(5) 1% quantile", std_ppf(0.01_dp, 5.0_dp, 1.0_dp), -3.364930_dp*sqrt(0.6_dp), 1.0e-5_dp)
        call check("t(10) cdf at its 95% point", std_cdf(1.812461_dp*sqrt(0.8_dp), 10.0_dp, 1.0_dp), 0.95_dp, 1.0e-6_dp)
        ! skewed t: density against garch-bfgs, moments, and cdf against the density
        m = 0; c = 0; worst = 0; gap = 0
        do i = -200000, 60000
            z = i*h
            f = exp(std_logpdf(z, nu, xi))
            if (abs(z) < 20) worst = max(worst, abs(f/pdf_fs_skewt(z, nu, xi) - 1))
            m = m + h*f*[1.0_dp, z, z**2]
            c = c + h*f
            if (mod(i, 1000) == 0 .and. abs(z) < 8) &
                gap = max(gap, abs(c - 0.5_dp*h*f - std_cdf(z, nu, xi)))
        end do
        call check("skewed t density, two codes", worst, 0.0_dp, 1.0e-9_dp)
        call check("skewed t total probability", m(0), 1.0_dp, 1.0e-5_dp)
        call check("skewed t mean", m(1), 0.0_dp, 1.0e-4_dp)
        call check("skewed t variance", m(2), 1.0_dp, 1.0e-3_dp)
        call check("skewed t cdf", gap, 0.0_dp, 1.0e-5_dp)
        call check("skewed t quantile", std_cdf(std_ppf(0.01_dp, nu, xi), nu, xi), 0.01_dp, 1.0e-9_dp)
        ! recover the shape of simulated NAGARCH errors
        g = gfit(family=fam_nagarch, omega=0.05_dp, alpha=0.05_dp, beta=0.85_dp, asym=1.0_dp)
        hh = g%omega/(1 - family_persistence(g))
        do i = 1, size(y)
            y(i) = sqrt(hh)*std_ppf(runif(rng), nu, xi)
            hh = next_h(g, hh, y(i))
        end do
        call family_fit(y, fam_nagarch, .true., g, skew=.true.)
        call check("skewed t fit, nu", g%nu, nu, 1.2_dp)
        call check("skewed t fit, xi", g%xi, xi, 0.04_dp)
        call check("skewed t fit, theta", g%asym, 1.0_dp, 0.25_dp)
    end subroutine test_std

    subroutine test_family()
        ! Simulate each model, compare the two likelihood codes at the optimum,
        ! recover the parameters, and check the 20-day variance recursion.
        integer, parameter :: n = 20000
        real(dp) :: y(n), h, z, s, per, hu, want
        real(dp), allocatable :: hv(:)
        type(gfit) :: g, f
        integer :: k, t, i, j, m
        do k = 1, 6
            g = gfit(family=(k + 1)/2, omega=0.05_dp, alpha=0.05_dp, beta=0.85_dp)
            if (g%family == fam_gjr) g%asym = 0.1_dp
            if (g%family == fam_nagarch) g%asym = 1.0_dp
            if (mod(k, 2) == 0) g%nu = 8.0_dp
            per = family_persistence(g)
            hu = g%omega/(1 - per)
            h = hu
            do t = 1, n
                call step(g, h, z)
                y(t) = z
            end do
            call family_fit(y, g%family, g%nu > 0, f)
            call check("likelihood, two codes", family_loglik(y, f), f%loglik, 1.0e-6_dp*abs(f%loglik))
            call check("beta", f%beta, g%beta, 0.04_dp)
            call check("asymmetry", f%asym, g%asym, 0.30_dp*g%asym + 1.0e-12_dp)
            if (g%nu > 0) call check("nu", f%nu, g%nu, 1.5_dp)
            m = 100000
            s = 0
            do i = 1, m
                h = 3*hu
                do j = 1, 20
                    call step(g, h, z)
                    s = s + z**2/m
                end do
            end do
            want = 0
            do j = 0, 19
                want = want + hu + per**j*2*hu
            end do
            call check("20-day variance", s, want, 0.02_dp*want)
            allocate(hv(n))
            call family_variances(y, g, hv)
            call check("variance recursion", hv(n), last_h(g, y), 1.0e-8_dp)
            deallocate(hv)
        end do
    end subroutine test_family

    subroutine step(g, h, y)
        ! Draw y with variance h, then advance h.
        type(gfit), intent(in) :: g
        real(dp), intent(inout) :: h
        real(dp), intent(out) :: y
        y = rnorm(rng)
        if (g%nu > 0) y = y/sqrt(2*rgamma(rng, 0.5_dp*g%nu)/(g%nu - 2))
        y = y*sqrt(h)
        h = next_h(g, h, y)
    end subroutine step

    pure real(dp) function next_h(g, h, y)
        type(gfit), intent(in) :: g
        real(dp), intent(in) :: h, y
        if (g%family == fam_nagarch) then
            next_h = g%omega + g%alpha*(y - g%asym*sqrt(h))**2 + g%beta*h
        else
            next_h = g%omega + (g%alpha + merge(g%asym, 0.0_dp, y < 0))*y**2 + g%beta*h
        end if
    end function next_h

    pure real(dp) function last_h(g, y) result(h)
        type(gfit), intent(in) :: g
        real(dp), intent(in) :: y(:)
        integer :: t
        h = g%omega/(1 - family_persistence(g))
        do t = 1, size(y) - 1
            h = next_h(g, h, y(t))
        end do
    end function last_h

    subroutine test_sv()
        integer, parameter :: n = 400, npath = 400000, nrep = 25
        real(dp) :: y(n), x(0:n), lam(n), ll, u, s(3), yy(20), xx(0:20), ll20(20), tail
        type(sv_params) :: p
        type(forecast) :: f(n), g(1)
        real(dp) :: v(3), q
        integer :: k, i, j
        do k = 1, 6
            p = sv_params(mu=0.0_dp, phi=0.95_dp, sigma=0.25_dp)
            if (k > 2) p%rho = -0.7_dp
            p%next_day = k > 4
            if (mod(k, 2) == 0) p%nu = 8.0_dp
            call simulate_sv(rng, p, y, x, lam)
            call sv_forecasts(rng, y, p, 20000, 1, f)
            call grid_loglik(y, p, ll)
            call check("sum of log predictive densities", sum(f%logf), ll, 0.5_dp)
            u = sum(f%u)/n
            call check("mean forecast probability", u, 0.5_dp, 4.5_dp/sqrt(12.0_dp*n))
            call check("5% quantile exceedances", count(y < f%q(2))/real(n, dp), 0.05_dp, &
                4.5_dp*sqrt(0.05_dp*0.95_dp/n))
            ! day 1 has no past: compare with simulated paths, averaging the
            ! particle noise over repeats
            v = 0
            q = 0
            do i = 1, nrep
                call sv_forecasts(rng, y(1:1), p, 20000, 1, g)
                v = v + g(1)%v/nrep
                q = q + g(1)%q(1)/nrep
            end do
            s = 0
            tail = 0
            do i = 1, npath
                call simulate_sv(rng, p, yy, xx, ll20)
                do j = 1, 3
                    s(j) = s(j) + sum(yy(:horizons(j))**2)/npath
                end do
                if (yy(1) < q) tail = tail + 1.0_dp/npath
            end do
            call check("1-day variance", v(1), s(1), 0.015_dp*s(1))
            call check("5-day variance", v(2), s(2), 0.015_dp*s(2))
            call check("20-day variance", v(3), s(3), 0.015_dp*s(3))
            call check("1% quantile", tail, 0.01_dp, 0.001_dp)
        end do
    end subroutine test_sv
end program test_forecast
