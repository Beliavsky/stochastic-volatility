! Deterministic checks and checks of single draws against exact answers.
program test_components
    use kind_mod, only: dp
    use sv_rng
    use sv_types
    use sv_params_draw
    use sv_mixture
    use sv_filter
    use sv_diagnostics, only: normal_ppf, ljung_box, inefficiency
    use sv_simulate_mod
    use sv_compare
    use statsmodels_simulation_smoother
    implicit none
    integer :: nfail = 0
    type(mixture) :: tab
    type(rng_state) :: rng
    real(dp), parameter :: pi = acos(-1.0_dp)

    call rng_init(rng, 20261228)
    call test_variates()
    call test_mixture_constants()
    call test_lambda()
    call test_smoother()
    call test_collapsed()
    call test_likelihood()
    call test_misc()
    if (nfail > 0) then
        print '(i0,a)', nfail, " component checks FAILED"
        error stop 1
    end if
    print '(a)', "all component checks passed"

contains

    subroutine check(label, got, want, tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: got, want, tol
        logical :: ok
        ok = abs(got - want) <= tol
        if (.not. ok) nfail = nfail + 1
        print '(a4,1x,a,t48,3g15.6)', merge("ok  ", "FAIL", ok), label, got, want, tol
    end subroutine check

    subroutine test_variates()
        integer, parameter :: m = 200000
        real(dp) :: a(m), b(m)
        type(rng_state) :: r1, r2
        integer :: i
        do i = 1, m
            a(i) = rnorm(rng)
        end do
        call check("normal mean", sum(a)/m, 0.0_dp, 4.5_dp/sqrt(real(m, dp)))
        call check("normal 2nd moment", sum(a**2)/m, 1.0_dp, 4.5_dp*sqrt(2.0_dp/m))
        call check("normal 4th moment", sum(a**4)/m, 3.0_dp, 4.5_dp*sqrt(96.0_dp/m))
        do i = 1, m
            a(i) = rgamma(rng, 0.7_dp)
        end do
        call check("gamma(0.7) mean", sum(a)/m, 0.7_dp, 4.5_dp*sqrt(0.7_dp/m))
        do i = 1, m
            a(i) = rgamma(rng, 50.0_dp)
        end do
        call check("gamma(50) mean", sum(a)/m, 50.0_dp, 4.5_dp*sqrt(50.0_dp/m))
        call rng_init(r1, 1)
        call rng_init(r2, 2)
        do i = 1, m
            a(i) = runif(r1)
            b(i) = runif(r2)
        end do
        call check("streams uncorrelated", 12.0_dp*sum((a - 0.5_dp)*(b - 0.5_dp))/m, 0.0_dp, &
            4.5_dp/sqrt(real(m, dp)))
    end subroutine test_variates

    subroutine test_mixture_constants()
        real(dp) :: m, z, f, r, r1, r2
        integer :: k, i
        do k = 1, 2
            tab = mix_ksc()
            if (k == 2) tab = mix_ocsn()
            m = sum(tab%q*tab%m)
            call check("mixture weights", sum(tab%q), 1.0_dp, 1.0e-12_dp)
            call check("mixture mean", m, -1.2704_dp, 2.0e-4_dp)
            call check("mixture variance", sum(tab%q*(tab%v + tab%m**2)) - m**2, 0.5_dp*pi**2, 2.0e-3_dp)
            ! sd of log(exact/mixture) under the exact log chi-square density
            r1 = 0; r2 = 0
            do i = -28000, 4000
                z = i*0.001_dp
                f = exp(0.5_dp*z - 0.5_dp*exp(z))/sqrt(2*pi)*0.001_dp
                r = log(f/0.001_dp) - log(sum(tab%q/sqrt(2*pi*tab%v)*exp(-0.5_dp*(z - tab%m)**2/tab%v)))
                r1 = r1 + f*r
                r2 = r2 + f*r**2
            end do
            call check("sd of log density ratio", sqrt(r2 - r1**2), 0.0_dp, merge(0.09_dp, 0.015_dp, k == 1))
        end do
        tab = mix_ksc()
    end subroutine test_mixture_constants

    subroutine test_lambda()
        ! Exact lambda draws and the integrated density against brute force.
        integer, parameter :: m = 200000, ng = 200001
        real(dp) :: e(4), v(4), rho(4), nu(4), s, tot, mean, m2, lt, lam, f, w
        integer :: i, k
        e = [-2.5_dp, 3.0_dp, 0.3_dp, -5.0_dp]
        v = [-2.0_dp, 1.5_dp, 0.1_dp, 2.5_dp]
        rho = [-0.5_dp, -0.6_dp, -0.8_dp, -0.3_dp]
        nu = [10.0_dp, 5.0_dp, 30.0_dp, 8.0_dp]
        do k = 1, 4
            tot = 0.0_dp; mean = 0.0_dp; m2 = 0.0_dp
            do i = 1, ng
                lt = -8.0_dp + 20.0_dp*(i - 1)/(ng - 1)
                lam = exp(lt)
                f = 0.5_dp*nu(k)*log(0.5_dp*nu(k)) - log_gamma(0.5_dp*nu(k)) - 0.5_dp*nu(k)*lt &
                    - 0.5_dp*nu(k)/lam - 0.5_dp*(e(k)/sqrt(lam) - rho(k)*v(k))**2/(1 - rho(k)**2) &
                    - 0.5_dp*log(2*pi*lam*(1 - rho(k)**2))
                w = exp(f)*20.0_dp/(ng - 1)
                tot = tot + w
                mean = mean + w/lam
                m2 = m2 + w/lam**2
            end do
            mean = mean/tot
            m2 = m2/tot - mean**2
            call check("density with lambda integrated out", log_dens_t_given_v(e(k), v(k), rho(k), &
                nu(k)), log(tot), 1.0e-5_dp)
            s = 0.0_dp
            do i = 1, m
                s = s + 1.0_dp/draw_lambda(rng, e(k), v(k), rho(k), nu(k))
            end do
            call check("mean of 1/lambda draws", s/m, mean, 4.5_dp*sqrt(m2/m))
        end do
    end subroutine test_lambda

    subroutine test_smoother()
        ! Scalar state draws against the fstatsmodels Kalman smoother.
        integer, parameter :: n = 40, m = 40000
        real(dp) :: y(n), x(0:n), lam(n), ystar(n), xd(n), s1(n), s2(n), logk, zero(n)
        real(dp) :: obs(n,1), z(1,1,1), tr(1,1,1), q(1,1,1), h(1,1,n), a0(1), p0(1,1), c(1,1), d(1,n)
        type(sv_params) :: p
        type(simulation_smoother_results) :: r
        integer :: s(n), i, t
        p%mu = 0.4_dp; p%phi = 0.9_dp; p%sigma = 0.4_dp
        call simulate_sv(rng, p, y, x, lam)
        ystar = log(y**2 + 0.001_dp)
        call draw_indicators(rng, tab, ystar, sign(1.0_dp, y), x(1:n), p%mu, p%phi, 0.0_dp, &
            p%sigma**2, s, logk)
        zero = 0
        obs(:,1) = ystar
        z = 1; tr = p%phi; q = p%sigma**2
        a0 = p%mu; p0 = p%sigma**2/(1 - p%phi**2); c = p%mu*(1 - p%phi)
        do t = 1, n
            h(1,1,t) = tab%v(s(t))
            d(1,t) = tab%m(s(t))
        end do
        r = simulation_smoother(obs, z, tr, q, h, a0, p0, c, d)
        if (r%status /= 0) error stop "simulation_smoother failed"
        s1 = 0; s2 = 0
        do i = 1, m
            call draw_states(rng, tab, ystar, s, zero, zero, p%mu, p%phi, 0.0_dp, p%sigma**2, xd)
            s1 = s1 + xd/m
            s2 = s2 + xd**2/m
        end do
        call check("smoothed means, largest z-score", &
            maxval(abs(s1 - r%smoothed_state(1,:))/sqrt((s2 - s1**2)/m)), 0.0_dp, 4.5_dp)
        ! variance: compare with draws from the fstatsmodels simulator
        lam = 0; xd = 0
        do i = 1, 4000
            r = simulation_smoother(obs, z, tr, q, h, a0, p0, c, d)
            lam = lam + (r%simulated_state(1,:) - r%smoothed_state(1,:))**2/4000
        end do
        call check("smoothed variances, mean ratio", sum((s2 - s1**2)/lam)/n, 1.0_dp, 0.03_dp)
    end subroutine test_smoother

    subroutine test_collapsed()
        ! Collapsed likelihood against direct integration over mu, using the
        ! dense normal density of ystar.
        integer, parameter :: n = 6, ng = 4001
        real(dp) :: ystar(n), cov(n,n), l(n,n), z(n), r(n), ll, mh, mv, mu, lp, tot, m1, sg, phi
        real(dp) :: gam(n), kap(n), a(n), b(n), psi, om
        integer :: s(n), i, j, k, lev
        type(sv_prior) :: pr
        pr%level_var = 3.0_dp
        pr%mu_mean = 0.5_dp
        phi = 0.9_dp; sg = 0.3_dp
        ystar = [0.1_dp, -1.0_dp, 0.7_dp, -4.0_dp, 0.2_dp, 1.1_dp]
        s = [5, 6, 4, 2, 7, 5]
        do i = 1, n
            do j = 1, n
                cov(i,j) = sg**2/(1 - phi**2)*phi**abs(i - j)
            end do
            cov(i,i) = cov(i,i) + tab%v(s(i))
        end do
        gam = 0; kap = 0
        l = 0
        do j = 1, n
            l(j,j) = sqrt(cov(j,j) - sum(l(j,1:j-1)**2))
            do i = j + 1, n
                l(i,j) = (cov(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
            end do
        end do
        tot = 0; m1 = 0
        do k = 1, ng
            mu = -12.0_dp + 25.0_dp*(k - 1)/(ng - 1)
            r = ystar - tab%m(s) - mu
            lp = -0.5_dp*(mu - 0.5_dp)**2/3 - 0.5_dp*log(2*pi*3) - 0.5_dp*n*log(2*pi)
            do i = 1, n
                z(i) = (r(i) - sum(l(i,1:i-1)*z(1:i-1)))/l(i,i)
                lp = lp - log(l(i,i)) - 0.5_dp*z(i)**2
            end do
            tot = tot + exp(lp)*25.0_dp/(ng - 1)
            m1 = m1 + mu*exp(lp)*25.0_dp/(ng - 1)
        end do
        call collapsed_loglik(tab, ystar, s, gam, kap, phi, 0.0_dp, sg**2, pr, ll, mh, mv)
        call check("collapsed log-likelihood", ll, log(tot), 1.0e-8_dp)
        call check("collapsed mean of mu", mh, m1/tot, 1.0e-8_dp)

        ! with leverage: the joint normal of (x, ystar) given mu, eliminating x
        ! by integrating its quadratic form (a tridiagonal precision matrix)
        psi = -0.2_dp; om = 0.05_dp
        call leverage_terms(tab, ystar, [1.0_dp, -1.0_dp, -1.0_dp, 1.0_dp, 1.0_dp, -1.0_dp], s, gam, kap)
        tot = 0; m1 = 0
        do lev = 1, ng
            mu = -12.0_dp + 25.0_dp*(lev - 1)/(ng - 1)
            cov = 0; b = 0
            cov(1,1) = (1 - phi**2)/(om + psi**2)
            lp = -0.5_dp*(mu - 0.5_dp)**2/3 - 0.5_dp*log(2*pi*3) + 0.5_dp*log(cov(1,1)) &
                - 0.5_dp*(n - 1)*log(om) - 0.5_dp*n*log(2*pi) - 0.5_dp*sum(log(tab%v(s)))
            do i = 1, n
                cov(i,i) = cov(i,i) + 1/tab%v(s(i))
                b(i) = b(i) + (ystar(i) - tab%m(s(i)) - mu)/tab%v(s(i))
                lp = lp - 0.5_dp*(ystar(i) - tab%m(s(i)) - mu)**2/tab%v(s(i))
                if (i == n) exit
                ! x(i+1) - f*x(i) - a(i), deviations from mu
                a(i) = psi*(gam(i) - kap(i)*mu)
                r(i) = phi - psi*kap(i)
                cov(i,i) = cov(i,i) + r(i)**2/om
                cov(i+1,i+1) = cov(i+1,i+1) + 1/om
                cov(i,i+1) = -r(i)/om
                cov(i+1,i) = -r(i)/om
                b(i+1) = b(i+1) + a(i)/om
                b(i) = b(i) - r(i)*a(i)/om
                lp = lp - 0.5_dp*a(i)**2/om
            end do
            l = 0
            do j = 1, n
                l(j,j) = sqrt(cov(j,j) - sum(l(j,1:j-1)**2))
                do i = j + 1, n
                    l(i,j) = (cov(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
                end do
            end do
            do i = 1, n
                z(i) = (b(i) - sum(l(i,1:i-1)*z(1:i-1)))/l(i,i)
                lp = lp - log(l(i,i)) + 0.5_dp*z(i)**2
            end do
            tot = tot + exp(lp)*25.0_dp/(ng - 1)
            m1 = m1 + mu*exp(lp)*25.0_dp/(ng - 1)
        end do
        call collapsed_loglik(tab, ystar, s, gam, kap, phi, psi, om, pr, ll, mh, mv)
        call check("collapsed log-likelihood, leverage", ll, log(tot), 1.0e-8_dp)
        call check("collapsed mean of mu, leverage", mh, m1/tot, 1.0e-8_dp)
    end subroutine test_collapsed

    subroutine test_likelihood()
        ! Grid likelihood: refinement, and agreement with the particle filter.
        integer, parameter :: n = 200
        real(dp) :: y(n), x(0:n), lam(n), vol(n), vg(n), u(n), u2(n), l1, l2, lp, a, se
        type(sv_params) :: p
        integer :: k, i, nr
        do k = 1, 6
            p%next_day = k > 4
            p%mu = 0.2_dp; p%phi = 0.95_dp; p%sigma = 0.26_dp
            p%rho = merge(-0.6_dp, 0.0_dp, k >= 3)
            p%nu = merge(8.0_dp, 0.0_dp, mod(k, 2) == 0)
            call simulate_sv(rng, p, y, x, lam)
            call grid_loglik(y, p, l1, vg)
            call grid_loglik(y, p, l2, pts_per_sigma=4.0_dp)
            call check("grid likelihood refinement", l1, l2, 1.0e-4_dp)
            ! particle estimates: the likelihood itself is unbiased
            nr = 20
            a = 0; se = 0
            do i = 1, nr
                call particle_filter(rng, y, p, 4000, lp, vol, u, u2, ksc_update=(k == 1))
                a = a + (lp - l1)/nr
                se = se + (lp - l1)**2/nr
            end do
            se = sqrt(max(se - a**2, 0.0_dp)/(nr - 1))
            call check("particle minus grid log-likelihood", a, 0.0_dp, 4.5_dp*se + 0.05_dp)
            call check("filtered volatility, mean gap", sum(vol - vg)/n, 0.0_dp, 0.01_dp)
        end do
    end subroutine test_likelihood

    subroutine test_misc()
        real(dp) :: x(100000), q, pv, th(4), y(1500), ll, ll2
        logical :: conv
        integer :: i
        call check("normal quantile", normal_ppf(0.975_dp), 1.959963984540054_dp, 1.0e-9_dp)
        call check("normal quantile, tail", normal_ppf(1.0e-6_dp), -4.753424308822899_dp, 1.0e-6_dp)
        x(1) = 0
        do i = 2, size(x)
            x(i) = 0.8_dp*x(i-1) + rnorm(rng)
        end do
        call check("inefficiency of AR(1), phi 0.8", inefficiency(x), 9.0_dp, 1.0_dp)
        do i = 1, size(x)
            x(i) = rnorm(rng)
        end do
        call ljung_box(x(1:5000), 30, q, pv)
        call check("Ljung-Box p-value in range", pv, 0.5_dp, 0.4999_dp)
        call simulate_garch(rng, [0.05_dp, 0.08_dp, 0.87_dp, 7.0_dp], y)
        call garch_fit_ml(y, .true., th, ll, conv)
        call check("t-GARCH likelihood, two codes", garch_loglik(y, th), ll, 1.0e-6_dp*abs(ll))
        call garch_fit_ml(y, .false., th, ll2, conv)
        call check("GARCH likelihood, two codes", garch_loglik(y, th), ll2, 1.0e-6_dp*abs(ll2))
    end subroutine test_misc

end program test_components
