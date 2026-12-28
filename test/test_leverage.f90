! Next-day leverage: the JPR sampler (exact) against the mixture samplers with
! weights, on data with a strong leverage effect. The marginal likelihoods from
! two samplers must agree, and must favour the timing that made the data.
program test_leverage
    use kind_mod, only: dp
    use sv_rng
    use sv_types
    use sv_mcmc
    use sv_simulate_mod
    use sv_diagnostics
    use sv_compare, only: sv_log_marglik
    implicit none
    integer, parameter :: n = 500
    real(dp) :: y(n), x(0:n), lam(n), z(4), ll, ml(4), gap
    type(rng_state) :: rng
    type(sv_params) :: p, q
    type(sv_prior) :: prior
    type(sv_options) :: opt
    type(sv_result) :: res(4), same
    type(draw_summary) :: a, b
    integer :: m, j, nfail
    nfail = 0
    prior = prior_ksc()
    p = sv_params(mu=-0.3_dp, phi=0.95_dp, sigma=0.3_dp, rho=-0.7_dp, next_day=.true.)
    call rng_init(rng, 31)
    call simulate_sv(rng, p, y, x, lam)
    opt%leverage = .true.
    opt%next_day = .true.
    opt%mix10 = .true.
    opt%nburn = 5000
    opt%nfore = 5
    do m = 1, 4                ! the last is integration with exact_mh
        opt%method = min(m + 1, 4)
        opt%exact_mh = m == 4
        opt%nkeep = merge(200000, 100000, m == 1)
        call sv_fit(rng, y, opt, prior, res(m))
        call sv_log_marglik(y, res(m), prior, q, ll, ml(m))
        print '(/,a,2(a,f7.3),a,f7.4,a,f9.1,a,i0,a,f10.3)', trim(method_names(min(m+1, 4)))//merge(" (exact)", "        ", m == 4), &
            "  theta step", res(m)%accept_theta, "  accept/reject", res(m)%accept_ar, &
            "  repeats", res(m)%repeat_x, "  weight ESS", effective_size(res(m)%logw), &
            " of ", res(m)%nkeep, "  log marg.lik", ml(m)
        if (m == 4) print '(a,f7.3)', "  Metropolis correction accepted", res(m)%accept_mh
        call print_summary(res(m))
        if (m == 1) cycle
        do j = 1, 4
            a = summarize(res(1)%draws(:,j), res(1)%logw)
            b = summarize(res(m)%draws(:,j), res(m)%logw)
            z(j) = (a%mean - b%mean)/sqrt(a%mcse**2 + b%mcse**2)
        end do
        gap = maxval(abs(res(m)%x_mean - res(1)%x_mean))
        print '(a,4f8.2,a,f8.4,a,2f8.4)', "  z-scores against JPR:", z, "   largest gap in x:", gap, &
            "   forecasts:", res(m)%fore_var(1), res(1)%fore_var(1)
        if (any(abs(z) > 4.0_dp) .or. gap > 0.1_dp) nfail = nfail + 1
        if (abs(res(m)%fore_var(1)/res(1)%fore_var(1) - 1.0_dp) > 0.03_dp) nfail = nfail + 1
        if (abs(ml(m) - ml(1)) > 0.25_dp) nfail = nfail + 1
    end do
    opt%next_day = .false.
    opt%exact_mh = .false.
    opt%method = method_jpr
    opt%nkeep = 50000
    call sv_fit(rng, y, opt, prior, same)
    call sv_log_marglik(y, same, prior, q, ll, gap)
    print '(/,a,f10.3)', "log marginal likelihood with same-day timing", gap
    if (gap > ml(1) - 2.0_dp) nfail = nfail + 1
    if (nfail > 0) error stop "leverage comparison FAILED"
    print '(a)', "all leverage comparisons passed"
end program test_leverage
