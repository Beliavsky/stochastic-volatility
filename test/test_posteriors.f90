! The four samplers of the basic model must agree on the same data and prior:
! the mixture samplers after reweighting to the exact posterior. A numerical
! posterior on a grid of parameters provides an answer free of MCMC error.
program test_posteriors
    use kind_mod, only: dp
    use sv_rng
    use sv_types
    use sv_mcmc
    use sv_simulate_mod
    use sv_diagnostics
    use sv_filter, only: grid_loglik
    use sv_compare, only: sv_log_marglik
    implicit none
    integer, parameter :: n = 500, ng(3) = [17, 25, 21]
    real(dp) :: y(n), x(0:n), lam(n), means(3), z(3), lo(3), hi(3), th(3), lp, wsum, w, ll, lml, dv
    real(dp), allocatable :: lpg(:,:,:)
    type(rng_state) :: rng
    type(sv_params) :: p, pm
    type(sv_prior) :: prior
    type(sv_options) :: opt
    type(sv_result) :: res(5)
    character(len=10) :: arg
    integer :: seed
    type(draw_summary) :: s
    integer :: m, i, j, k, nfail
    nfail = 0
    seed = 5
    call get_command_argument(1, arg)
    if (arg /= "") read (arg, *) seed
    prior = prior_ksc()
    p%mu = -0.5_dp; p%phi = 0.95_dp; p%sigma = 0.26_dp
    call rng_init(rng, 5)
    call simulate_sv(rng, p, y, x, lam)
    call rng_init(rng, seed, 1)
    do m = 1, 5
        opt%method = min(m, 4)
        opt%mix10 = m == 5
        opt%nburn = 5000
        opt%nkeep = merge(200000, 100000, m <= 2)
        call sv_fit(rng, y, opt, prior, res(m))
    end do

    ! numerical posterior over (mu, atanh(phi), log(sigma2))
    do j = 1, 3
        associate (d => res(4)%draws(:,j))
            select case (j)
            case (1); s = summarize(d, res(4)%logw)
            case (2); s = summarize(atanh(d), res(4)%logw)
            case (3); s = summarize(2*log(d), res(4)%logw)
            end select
        end associate
        lo(j) = s%mean - merge(6.0_dp, 5.0_dp, j == 1)*s%sd
        hi(j) = s%mean + merge(6.0_dp, 5.0_dp, j == 1)*s%sd
    end do
    allocate(lpg(ng(1), ng(2), ng(3)))
    do k = 1, ng(3)
        do j = 1, ng(2)
            do i = 1, ng(1)
                th = lo + (hi - lo)*([i, j, k] - 1)/(ng - 1)
                p%mu = th(1); p%phi = tanh(th(2)); p%sigma = exp(0.5_dp*th(3))
                call grid_loglik(y, p, lp, pts_per_sigma=1.6_dp)
                lpg(i,j,k) = lp + log_prior_basic(prior, p) + log(1 - p%phi**2) + th(3)
            end do
        end do
    end do
    dv = product((hi - lo)/(ng - 1))
    lp = maxval(lpg)
    means = 0; wsum = 0
    do k = 1, ng(3)
        do j = 1, ng(2)
            do i = 1, ng(1)
                th = lo + (hi - lo)*([i, j, k] - 1)/(ng - 1)
                w = exp(lpg(i,j,k) - lp)
                wsum = wsum + w
                means = means + w*[th(1), tanh(th(2)), exp(0.5_dp*th(3))]
            end do
        end do
    end do
    means = means/wsum
    print '(a,3f10.5)', "numerical posterior means (mu, phi, sigma):", means

    do m = 1, 5
        print '(/,a,2(a,f7.3),a,f7.4,a,f9.1)', trim(method_names(min(m, 4)))//merge(" (10)", "     ", m == 5), "  theta acceptance", &
            res(m)%accept_theta, "  accept/reject", res(m)%accept_ar, "  repeats", &
            res(m)%repeat_x, "  weight ESS", effective_size(res(m)%logw)
        call print_summary(res(m))
        do j = 1, 3
            s = summarize(res(m)%draws(:,j), res(m)%logw)
            ! allow for the error of the parameter grid, 1% of a posterior sd
            z(j) = (s%mean - means(j))/sqrt(s%mcse**2 + (0.01_dp*s%sd)**2)
        end do
        print '(a,3f8.2)', "  z-scores against numerical posterior:", z
        if (any(abs(z) > 4.0_dp)) nfail = nfail + 1
        print '(a,f8.4)', "  largest gap in smoothed log variance:", &
            maxval(abs(res(m)%x_mean - res(1)%x_mean))
        if (maxval(abs(res(m)%x_mean - res(1)%x_mean)) > 0.1_dp) nfail = nfail + 1
    end do

    call sv_log_marglik(y, res(4), prior, pm, ll, lml)
    print '(/,a,2f12.4)', "log marginal likelihood, KSC method and numerical:", lml, &
        lp + log(wsum*dv)
    if (abs(lml - lp - log(wsum*dv)) > 0.1_dp) nfail = nfail + 1
    if (nfail > 0) error stop "posterior comparison FAILED"
    print '(a)', "all posterior comparisons passed"
end program test_posteriors
