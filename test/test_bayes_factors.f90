! The JPR 2004 Bayes factors against ratios of marginal likelihoods, on data
! with weak leverage and moderately fat tails, where both should work.
program test_bayes_factors
    use kind_mod, only: dp
    use sv_rng
    use sv_types
    use sv_mcmc
    use sv_simulate_mod
    use sv_compare
    implicit none
    integer, parameter :: n = 400
    real(dp) :: y(n), x(0:n), lam(n), ll, ml(4), bf, se
    type(rng_state) :: rng
    type(sv_params) :: p, q
    type(sv_prior) :: prior, prior2
    type(sv_options) :: opt
    type(sv_result) :: res
    integer :: nfail
    nfail = 0
    prior = prior_jpr()
    prior%sig_dof = 5.0_dp
    prior%sig_ss = 0.2_dp
    p = sv_params(mu=0.0_dp, phi=0.95_dp, sigma=0.3_dp, rho=-0.25_dp, nu=10.0_dp)
    call rng_init(rng, 99)
    call simulate_sv(rng, p, y, x, lam)
    opt%method = method_jpr
    opt%nburn = 5000
    opt%nkeep = 100000
    ! the model restricted to psi = 0 has one more prior degree of freedom
    prior2 = prior
    prior2%sig_dof = prior%sig_dof + 1.0_dp
    call sv_fit(rng, y, opt, prior2, res)
    call sv_log_marglik(y, res, prior2, q, ll, ml(1))
    call sv_fit(rng, y, opt, prior, res)
    call sv_log_marglik(y, res, prior, q, ll, ml(2))
    opt%leverage = .true.
    call sv_fit(rng, y, opt, prior, res)
    call sv_log_marglik(y, res, prior, q, ll, ml(3))
    call log_bf_no_leverage(res, prior, bf, se)
    call compare("no leverage over leverage", bf, se, ml(1) - ml(3))
    opt%leverage = .false.
    opt%fat_tails = .true.
    call sv_fit(rng, y, opt, prior, res)
    call sv_log_marglik(y, res, prior, q, ll, ml(4))
    call log_bf_no_fat(res, bf, se)
    call compare("normal over t errors", bf, se, ml(2) - ml(4))
    if (nfail > 0) error stop "Bayes factor comparison FAILED"
    print '(a)', "all Bayes factor comparisons passed"
contains
    subroutine compare(label, a, s, b)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: a, s, b
        logical :: ok
        ok = abs(a - b) < 0.35_dp + 3*s
        if (.not. ok) nfail = nfail + 1
        print '(a4,1x,a28,a,f8.3,a,f6.3,a,f8.3)', merge("ok  ", "FAIL", ok), label, &
            "  JPR 2004:", a, " (s.e.", s, ")  marginal likelihoods:", b
    end subroutine compare
end program test_bayes_factors
