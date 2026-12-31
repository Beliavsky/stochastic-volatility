! Tests of the Omori et al. extensions: Geweke joint-distribution tests of whole
! chains, agreement with the simpler code where the models overlap, forecasts
! against simulation, and the spread of the log weights reported in the paper.
program test_general
    use kind_mod, only: dp
    use sv_rng
    use sv_general
    use sv_forecast, only: forecast, horizons, sv_forecasts
    use sv_types
    use sv_mcmc, only: sv_fit
    use sv_compare, only: sv_log_marglik
    use sv_filter, only: grid_loglik
    use sv_mixture, only: mixture, mix_ocsn, mix_noncentral, leverage_terms, collapsed_loglik
    use sv_diagnostics, only: inefficiency
    implicit none
    integer :: nfail = 0
    ! any argument: only the tests with realized variances
    if (command_argument_count() == 0) call main_tests()
    call test_realized()
    call geweke("realized variance, no leverage", gsv_model(leverage=.false., rv=rv_plain))
    call geweke("realized variance with bias, no leverage", gsv_model(leverage=.false., rv=rv_bias))
    call geweke("realized variance with bias, leverage, t errors", gsv_model(tail=tail_t, rv=rv_bias))
    call geweke("realized variance with bias, two components, log-normal", gsv_model(nc=2, tail=tail_ln, rv=rv_bias))
    if (nfail > 0) error stop "general model tests FAILED"
    print '(a)', "all general model tests passed"

contains

    subroutine main_tests()
        call test_kalman()
        call test_noncentral()
        call test_filter()
        call test_marglik()
        call test_weights()
        call test_long()
        call test_in_mean()
        call geweke("one component, no leverage", gsv_model(nc=1, leverage=.false.))
        call geweke("one component, t errors", gsv_model(nc=1, tail=tail_t))
        call geweke("one component, log-normal errors", gsv_model(nc=1, tail=tail_ln))
        call geweke("two components", gsv_model(nc=2))
        call geweke("two components, t errors", gsv_model(nc=2, tail=tail_t))
        call geweke("two components, log-normal errors", gsv_model(nc=2, tail=tail_ln))
        call geweke("constant mean, t errors", gsv_model(nc=1, tail=tail_t, mean=mean_const))
        call geweke("volatility in mean, no leverage", gsv_model(nc=1, leverage=.false., mean=mean_vol))
        call geweke("volatility in mean, leverage", gsv_model(nc=1, mean=mean_vol))
        call geweke("volatility in mean, two components", gsv_model(nc=2, mean=mean_vol))
    end subroutine main_tests

    subroutine check(label, got, want, tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: got, want, tol
        logical :: ok
        ok = abs(got - want) <= tol
        if (.not. ok) nfail = nfail + 1
        print '(a4,1x,a,t52,3g15.6)', merge("ok  ", "FAIL", ok), label, got, want, tol
    end subroutine check

    subroutine test_kalman()
        ! One component: the same likelihood as collapsed_loglik.
        integer, parameter :: n = 50
        real(dp) :: ystar(n), sgn(n), gam(n), kap(n), l1, l2, m1, m2, v1, v2
        integer :: s(n), t
        type(rng_state) :: rng
        type(mixture) :: tab
        type(gsv_params) :: p
        type(gsv_prior) :: pr
        type(sv_prior) :: old
        call rng_init(rng, 1)
        tab = mix_ocsn()
        do t = 1, n
            ystar(t) = -1.0_dp + 2*rnorm(rng)
            sgn(t) = sign(1.0_dp, rnorm(rng))
            s(t) = 1 + int(10*runif(rng))
        end do
        p%phi(1) = 0.93_dp; p%sigma(1) = 0.3_dp; p%rho(1) = -0.6_dp
        old%level_var = pr%mu_var
        call leverage_terms(tab, ystar, sgn, s, gam, kap)
        call collapsed_loglik(tab, ystar, s, gam, kap, p%phi(1), p%rho(1)*p%sigma(1), &
            p%sigma(1)**2*(1 - p%rho(1)**2), old, l1, m1, v1)
        call gsv_kalman(gsv_model(), p, tab, ystar, sgn, s, pr, .true., l2, m2, v2)
        call check("collapsed likelihood, two codes", l2, l1, 1.0e-8_dp)
        call check("mean of mu", m2, m1, 1.0e-8_dp)
        call check("variance of mu", v2, v1, 1.0e-8_dp)
    end subroutine test_kalman

    subroutine test_noncentral()
        ! The mixture against the exact density of log((beta + e)**2), as in
        ! figures 1 and 2 of Hiraki, Chib and Omori.
        real(dp), parameter :: beta(3) = [0.3_dp, 0.5_dp, 0.7_dp]
        type(mixture) :: tab
        real(dp) :: u, x, exact, approx, err
        integer :: i, k
        character(len=40) :: label
        do k = 1, 3
            tab = mix_noncentral(beta(k))
            err = 0.0_dp
            do i = 1, 4000
                u = -30.0_dp + 0.01_dp*(i - 0.5_dp)
                if (u > 6.0_dp) exit
                x = exp(0.5_dp*u)
                exact = 0.5_dp*x*(exp(-0.5_dp*(x - beta(k))**2) + exp(-0.5_dp*(x + beta(k))**2)) &
                    /sqrt(2*acos(-1.0_dp))
                approx = sum(tab%q/sqrt(2*acos(-1.0_dp)*tab%v)*exp(-0.5_dp*(u - tab%m)**2/tab%v))
                err = err + abs(exact - approx)*0.01_dp
            end do
            write (label, '(a,f4.1)') "noncentral mixture, L1 error, beta", beta(k)
            call check(label, err, 0.0_dp, 0.02_dp)
        end do
    end subroutine test_noncentral

    subroutine test_in_mean()
        ! The simulations of section 4 of that paper (phi .97, mu 0, sigma .3,
        ! n = 1000), and one with leverage.
        integer, parameter :: n = 1000
        real(dp), parameter :: beta(4) = [0.3_dp, 0.5_dp, 0.7_dp, 0.6_dp]
        real(dp) :: y(n), a(n,1), g(n), lam(n), sd, m
        type(rng_state) :: rng
        type(gsv_model) :: md
        type(gsv_params) :: p
        type(gsv_prior) :: pr
        type(gsv_result) :: res
        character(len=40) :: label
        integer :: k
        md%mean = mean_vol
        do k = 1, 4
            call rng_init(rng, 70 + k)
            md%leverage = k == 4
            p = gsv_params(mu=0.0_dp, phi=[0.97_dp, 0.0_dp], sigma=[0.3_dp, 1.0_dp], &
                rho=[merge(-0.5_dp, 0.0_dp, k == 4), 0.0_dp], mean=beta(k))
            call gsv_simulate(rng, md, p, y, a, g, lam)
            call gsv_fit(rng, md, y, gsv_options(nkeep=10000), pr, res)
            m = sum(res%draws(:,9))/10000
            sd = sqrt(sum((res%draws(:,9) - m)**2)/10000)
            print '(a,5f8.3,a,2f7.1,a,2f6.3)', "     mu, phi, sigma, rho, sd(b)", sum(res%draws(:,1:4), dim=1)/10000, sd, &
                "  ineff phi, b", inefficiency(res%draws(:,2)), inefficiency(res%draws(:,9)), &
                "  accept", res%accept_mh, res%accept_block
            write (label, '(a,f4.1,a)') "volatility in mean, b", beta(k), merge(", leverage", "          ", k == 4)
            call check(label, m, beta(k), 3.5_dp*sd)
            if (k < 4) call check("posterior sd of b, paper 0.033-0.037", sd, 0.035_dp, 0.005_dp)
        end do
    end subroutine test_in_mean

    subroutine test_filter()
        ! Likelihood against the grid (one component), and first-day forecasts
        ! against simulation (all models).
        integer, parameter :: n = 300, npath = 400000, nrep = 25
        type(gsv_model) :: md
        type(gsv_params) :: p
        type(sv_params) :: q
        type(rng_state) :: rng
        type(forecast) :: f(1)
        real(dp) :: y(n), a(n,2), g(n), lam(n), ll, lg, l(20), s(3), v(3), tail, qq
        real(dp) :: yy(20), aa(20,2), gg(20), ll20(20), dum
        integer :: k, i, j
        call rng_init(rng, 2)
        do k = 1, 8
            md%nc = merge(1, 2, k <= 3)
            md%tail = mod(k - 1, 3)
            if (k > 6) md = gsv_model(nc=9-k, tail=merge(tail_t, tail_none, k == 8), &
                mean=merge(mean_const, mean_vol, k == 8))
            p = gsv_params(mu=0.1_dp, phi=[0.95_dp, 0.4_dp], sigma=[0.2_dp, 0.4_dp], rho=[-0.5_dp, -0.4_dp])
            if (md%tail == tail_t) p%tail = 8.0_dp
            if (md%tail == tail_ln) p%tail = 0.3_dp
            if (k > 6) p%mean = 0.4_dp
            if (k <= 2) then
                call gsv_simulate(rng, md, p, y, a(:,1:1), g, lam)
                q = sv_params(0.1_dp, 0.95_dp, 0.2_dp, -0.5_dp, p%tail, .true.)
                call grid_loglik(y, q, lg)
                do i = 1, 20
                    call gsv_filter(rng, md, y, p, 4000, l(i))
                end do
                ll = maxval(l) + log(sum(exp(l - maxval(l)))/20)
                call check("particle against grid log-likelihood", ll, lg, 0.15_dp)
            end if
            v = 0; qq = 0
            do i = 1, nrep
                call gsv_filter(rng, md, y(1:1), p, 20000, dum, f, 1)
                v = v + f(1)%v/nrep
                qq = qq + f(1)%q(1)/nrep
            end do
            s = 0; tail = 0
            do i = 1, npath
                call gsv_simulate(rng, md, p, yy, aa(:,1:md%nc), gg, ll20)
                if (yy(1) < qq) tail = tail + 1.0_dp/npath
                ! the variance forecasts leave out the mean
                if (md%mean == mean_const) yy = yy - p%mean
                if (md%mean == mean_vol) yy = yy - p%mean*exp(0.5_dp*(p%mu + sum(aa(:,1:md%nc), dim=2)))
                do j = 1, 3
                    s(j) = s(j) + sum(yy(:horizons(j))**2)/npath
                end do
            end do
            call check("1-day variance", v(1), s(1), 0.02_dp*s(1))
            call check("5-day variance", v(2), s(2), 0.015_dp*s(2))
            call check("20-day variance", v(3), s(3), 0.015_dp*s(3))
            call check("1% quantile", tail, 0.01_dp, 0.001_dp)
        end do
    end subroutine test_filter

    subroutine test_marglik()
        ! Basic model: importance sampling against the method in sv_compare.
        integer, parameter :: n = 500
        real(dp) :: y(n), a(n,1), g(n), lam(n), lml, se, ess, ll, old
        type(rng_state) :: rng
        type(gsv_model) :: md
        type(gsv_params) :: p
        type(gsv_prior) :: pr
        type(gsv_result) :: res
        type(sv_options) :: opt
        type(sv_result) :: r1
        type(sv_params) :: q
        md%leverage = .false.
        pr%mu_var = 10.0_dp            ! prior_ksc has the same prior otherwise
        p%phi(1) = 0.95_dp; p%sigma(1) = 0.25_dp
        call rng_init(rng, 3)
        call gsv_simulate(rng, md, p, y, a, g, lam)
        call gsv_fit(rng, md, y, gsv_options(nkeep=20000), pr, res)
        call gsv_marglik(rng, y, res, pr, 500, 3000, lml, se, ess)
        opt%mix10 = .true.
        opt%nkeep = 50000
        call sv_fit(rng, y, opt, prior_ksc(), r1)
        call sv_log_marglik(y, r1, prior_ksc(), q, ll, old)
        print '(a,f8.3,a,f7.1)', "     importance sampling s.e.", se, "  effective points", ess
        call check("log marginal likelihood, two methods", lml, old, 0.12_dp + 3*se)
    end subroutine test_marglik

    subroutine test_weights()
        ! Section 3: sd of the log weights for n = 1000. The paper reports 0.05 with
        ! rho = 0. With leverage it depends on the sample: 0.41 and 0.83 there, with
        ! posterior means of rho of -0.47 and -0.71. The weights collapse as rho
        ! nears -1, so the case of -0.9 (1.73 in the paper) is only printed.
        integer, parameter :: n = 1000
        real(dp), parameter :: rho(4) = [0.0_dp, -0.3_dp, -0.6_dp, -0.9_dp]
        real(dp), parameter :: paper(4) = [0.05_dp, 0.41_dp, 0.83_dp, huge(1.0_dp)]
        real(dp) :: y(n), a(n,1), g(n), lam(n), sd
        type(rng_state) :: rng
        type(gsv_model) :: md
        type(gsv_params) :: p, m
        type(gsv_prior) :: pr
        type(gsv_result) :: res
        integer :: k
        character(len=30) :: label
        do k = 1, 4
            call rng_init(rng, 40 + k)
            md%leverage = k > 1
            p = gsv_params(mu=2*log(0.65_dp), phi=[0.97_dp, 0.0_dp], sigma=[0.15_dp, 1.0_dp], rho=[rho(k), 0.0_dp])
            call gsv_simulate(rng, md, p, y, a, g, lam)
            call gsv_fit(rng, md, y, gsv_options(nkeep=5000, exact_mh=.false.), pr, res)
            sd = sqrt(sum((res%logw - sum(res%logw)/5000)**2)/5000)
            m = gsv_posterior_mean(res)
            print '(a,4f8.3)', "     posterior means of phi, sigma, rho, beta", m%phi(1), m%sigma(1), &
                m%rho(1), exp(0.5_dp*m%mu)
            write (label, '(a,f5.1)') "sd of log weights, rho", rho(k)
            if (k == 1) then
                call check(label, sd, paper(1), 0.02_dp)
            else if (k < 4) then
                call check(label, sd, 0.0_dp, 1.3_dp*paper(k))
            else
                print '(5x,a,f10.3)', label, sd
            end if
        end do
    end subroutine test_weights

    subroutine test_long()
        ! With t errors a chain once left burn-in in a state it never escaped.
        ! That needs a long sample, so the tests with n = 8 cannot show it.
        integer, parameter :: n = 4000
        real(dp) :: y(n), a(n,2), g(n), lam(n)
        type(rng_state) :: rng
        type(gsv_params) :: p
        type(gsv_result) :: res
        type(gsv_prior) :: pr
        call rng_init(rng, 60)
        p = gsv_params(mu=-0.3_dp, phi=[0.99_dp, 0.5_dp], sigma=[0.11_dp, 0.3_dp], rho=[-0.55_dp, -0.6_dp], tail=15.0_dp)
        call gsv_simulate(rng, gsv_model(nc=2, tail=tail_t), p, y, a, g, lam)
        call gsv_fit(rng, gsv_model(nc=2, tail=tail_t), y, gsv_options(nburn=3000, nkeep=2000), pr, res)
        p = gsv_posterior_mean(res)
        print '(a,11f8.3)', "     long sample, posterior means", p
        call check("long sample: correction acceptance", res%accept_mh, 0.515_dp, 0.485_dp)
        call check("long sample: nu", p%tail, 16.0_dp, 7.0_dp)
    end subroutine test_long

    subroutine test_realized()
        ! The Kalman filter with realized variances against the joint normal
        ! density, then simulations like the paper's estimates for RV1.
        integer, parameter :: n = 6, m = 1500
        real(dp) :: ys(n), sgn(n), x(n), c(2*n,2*n), e(2*n), l(2*n,2*n), ll, lk, d, h0
        real(dp) :: y(m), a(m,1), g(m), lam(m), xx(m), sd, mn, lml, se, ess, lml0, truth(5), l1(20), lc
        integer, parameter :: par(5) = [1, 2, 3, 10, 11]
        character(len=6), parameter :: nam(5) = ["mu    ", "phi   ", "sigma ", "xi    ", "su    "]
        integer :: s(n), t, j, i
        type(mixture) :: tab
        type(rng_state) :: rng
        type(gsv_params) :: p
        type(gsv_prior) :: pr
        type(gsv_model) :: md
        type(gsv_result) :: res
        call rng_init(rng, 91)
        tab = mix_ocsn()
        md = gsv_model(leverage=.false., rv=rv_bias)
        p = gsv_params(mu=0.2_dp, phi=[0.9_dp, 0.0_dp], sigma=[0.3_dp, 1.0_dp], xi=-0.7_dp, su=0.4_dp)
        do t = 1, n
            ys(t) = rnorm(rng); x(t) = rnorm(rng) - 0.5_dp; s(t) = 1 + int(10*runif(rng)); sgn(t) = 1.0_dp
        end do
        c = 0.0_dp
        do t = 1, n
            do j = 1, n
                h0 = p%sigma(1)**2/(1 - p%phi(1)**2)*p%phi(1)**abs(t - j)
                c(t,j) = h0; c(n+t,j) = h0; c(t,n+j) = h0; c(n+t,n+j) = h0
            end do
            e(t) = ys(t) - tab%m(s(t)) - p%mu
            e(n+t) = x(t) - p%xi - p%mu
        end do
        do t = 1, n
            c(t,t) = c(t,t) + tab%v(s(t))
            c(n+t,n+t) = c(n+t,n+t) + p%su**2
        end do
        l = 0.0_dp
        ll = -n*log(2*acos(-1.0_dp))
        do j = 1, 2*n
            l(j,j) = sqrt(c(j,j) - sum(l(j,1:j-1)**2))
            do i = j + 1, 2*n
                l(i,j) = (c(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
            end do
            d = (e(j) - sum(l(j,1:j-1)*e(1:j-1)))/l(j,j)
            e(j) = d
            ll = ll - 0.5_dp*d*d - log(l(j,j))
        end do
        call gsv_kalman(md, p, tab, ys, sgn, s, pr, .false., lk, x=x)
        call check("Kalman filter with realized variances", lk, ll, 1.0e-8_dp)

        p = gsv_params(mu=0.23_dp, phi=[0.953_dp, 0.0_dp], sigma=[0.158_dp, 1.0_dp], xi=-1.23_dp, su=0.307_dp)
        call gsv_simulate(rng, md, p, y, a, g, lam)
        call gsv_simulate_x(rng, p, a, g, xx)
        call gsv_fit(rng, md, y, gsv_options(nkeep=10000), pr, res, xx)
        truth = [0.23_dp, 0.953_dp, 0.158_dp, -1.23_dp, 0.307_dp]
        do j = 1, 5
            mn = sum(res%draws(:,par(j)))/10000
            sd = sqrt(sum((res%draws(:,par(j)) - mn)**2)/10000)
            call check("realized variance, simulated: "//nam(j), mn, truth(j), 3.5_dp*sd)
            print '(a,f8.4,a,f7.1)', "     posterior sd", sd, "  ineff", inefficiency(res%draws(:,par(j)))
        end do
        ! With xi known to be zero the filter's likelihood of (y, x) can be had
        ! from the returns alone when su is large: x is then independent noise.
        p%su = 50.0_dp
        do i = 1, 20
            call gsv_filter(rng, md, y(:300), p, 4000, l1(i), x=xx(:300))
        end do
        lk = maxval(l1) + log(sum(exp(l1 - maxval(l1)))/20)
        md%rv = rv_none
        do i = 1, 20
            call gsv_filter(rng, md, y(:300), p, 4000, l1(i))
        end do
        lc = maxval(l1) + log(sum(exp(l1 - maxval(l1)))/20)
        do t = 1, 300
            lc = lc - 0.5_dp*log(2*acos(-1.0_dp)) - log(50.0_dp) - 0.5_dp*((xx(t) - p%xi - p%mu)/50.0_dp)**2
        end do
        call check("filter likelihood, uninformative realized variance", lk, lc, 0.15_dp)
        ! marginal likelihoods must find the bias, and agree across seeds
        md%rv = rv_bias
        call gsv_marglik(rng, y, res, pr, 200, 3000, lml, se, ess, xx)
        print '(a,f10.2,f7.3,f7.1)', "     with bias:    marginal likelihood, s.e., points", lml, se, ess
        md%rv = rv_plain
        call gsv_fit(rng, md, y, gsv_options(nkeep=10000), pr, res, xx)
        call gsv_marglik(rng, y, res, pr, 200, 3000, lml0, se, ess, xx)
        print '(a,f10.2,f7.3,f7.1)', "     without bias: marginal likelihood, s.e., points", lml0, se, ess
        call check("evidence for the bias (paper: about 1100)", merge(1.0_dp, 0.0_dp, lml > lml0 + 50), 1.0_dp, 0.0_dp)
    end subroutine test_realized

    subroutine geweke(label, md)
        character(len=*), intent(in) :: label
        type(gsv_model), intent(in) :: md
        integer, parameter :: n = 8, m = 300000, nf = 16
        character(len=8), parameter :: nm(nf) = ["mu      ", "phi1    ", "log sig1", "rho1    ", &
            "phi2    ", "log sig2", "rho2    ", "tail    ", "h(n)    ", "h(n)**2 ", "g,loglam", "mean    ", "mean*h  ", &
            "xi      ", "log su  ", "xi*h    "]
        real(dp), allocatable :: a(:,:), b(:,:)
        real(dp) :: y(n), x(n,md%nc), rv(n), g(n), lam(n), z(nf), s1, s2
        type(rng_state) :: rng
        type(gsv_params) :: p
        type(gsv_prior) :: pr
        type(gsv_options) :: opt
        type(gsv_chain) :: ch
        integer :: i, j
        logical :: ok
        pr = gsv_prior(mu_mean=0.2_dp, mu_var=0.5_dp, phi_a=[6.0_dp, 5.0_dp], phi_b=[3.0_dp, 5.0_dp], &
            sig_dof=12.0_dp, sig_ss=1.2_dp, rho_a=[2.0_dp, 4.0_dp], nu_a=16.0_dp, nu_b=1.6_dp, &
            tau_a=4.0_dp, tau_b=10.0_dp, b_mean=0.3_dp, b_var=0.3_dp, &
            xi_mean=-0.5_dp, xi_var=0.4_dp, su_dof=10.0_dp, su_ss=2.0_dp)
        allocate(a(m,nf), b(m,nf))
        call rng_init(rng, 78)
        do i = 1, m
            call gsv_simulate_prior(rng, md, pr, p)
            call gsv_simulate(rng, md, p, y, x, g, lam)
            a(i,:) = f(p, x, g, lam)
        end do
        rv = 0.0_dp
        call gsv_init(ch, md, y, opt, rv)
        ch%p = p
        ch%a = x
        ch%g = g
        ch%lam = lam
        if (md%mean == mean_vol) ch%tab = mix_noncentral(p%mean)
        ch%adapting = .false.
        ch%block_len = 3
        ch%th_mean = 0.0_dp
        ch%th_mean(1) = 0.8_dp
        ch%th_mean(2) = log(0.1_dp)
        ch%th_cov = 0.0_dp
        do i = 1, size(ch%th_mean)
            ch%th_cov(i,i) = 0.5_dp
        end do
        if (md%nc == 2) ch%th_mean(merge(5, 4, md%leverage)) = log(0.1_dp)
        do i = 1, m
            call gsv_simulate_y(rng, md, ch%p, ch%a, ch%g, ch%lam, y)
            if (md%rv /= rv_none) call gsv_simulate_x(rng, ch%p, ch%a, ch%g, ch%x)
            call gsv_sweep(rng, md, y, opt, pr, ch)
            b(i,:) = f(ch%p, ch%a, ch%g, ch%lam)
        end do
        z = 0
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
        print '(/,a4,1x,2a,2(a,f6.3))', merge("ok  ", "FAIL", ok), "Geweke: ", label, &
            "  theta step", real(ch%nth_acc, dp)/ch%nth, "  correction", real(ch%nmh_acc, dp)/ch%nmh
        print '(5x,16a9)', nm
        print '(5x,16f9.2)', z
    end subroutine geweke

    pure function f(p, x, g, lam) result(r)
        type(gsv_params), intent(in) :: p
        real(dp), intent(in) :: x(:,:), g(:), lam(:)
        real(dp) :: r(16), h
        integer :: n
        n = size(g)
        h = p%mu + sum(x(n,:))
        r = [p%mu, p%phi(1), log(p%sigma(1)), p%rho(1), p%phi(2), log(p%sigma(2)), p%rho(2), p%tail, &
            h, h**2, g(1) + log(lam(1)), p%mean, p%mean*h, &
            p%xi, log(p%su), p%xi*h]
    end function f

end program test_general
