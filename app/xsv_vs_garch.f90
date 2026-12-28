! Compare the basic SV model with GARCH(1,1) and t-GARCH(1,1), following
! KSC 1998 sections 4 and 5.
!
! Usage: xsv_vs_garch [file] [column] [nret] [nsim]
!   nret  use the last nret returns, 0 for all      (default 1000)
!   nsim  simulated series for the LR tests         (default 0; KSC use 99)
program xsv_vs_garch
    use kind_mod,       only: dp
    use sv_rng,         only: rng_state, rng_init
    use sv_types
    use sv_mcmc,        only: sv_fit
    use sv_data,        only: read_returns
    use sv_filter,      only: particle_filter, grid_loglik
    use sv_diagnostics, only: print_summary, print_residual_tests, normal_ppf, summarize, &
                              draw_summary
    use sv_compare
    use sv_simulate_mod, only: simulate_sv
    implicit none
    character(len=200) :: file, column, arg
    integer :: nret, nsim, n, i, j
    integer, allocatable :: dates(:)
    real(dp), allocatable :: y(:), ys(:), x(:), lam(:), vol(:), u(:), u2(:)
    real(dp) :: ybar, th(4,2), lg(2), ls, lp, lml, lmg(2), pm(4), acc, lr(2), lrs(2), t0(4), l0
    type(rng_state) :: rng
    type(sv_params) :: p, pfit
    type(sv_options) :: opt
    type(sv_result) :: res
    logical :: conv
    integer :: rank_sv(2), rank_g(2)

    file = "SPY.csv"; column = "SPY.Adjusted"; nret = 1000; nsim = 0
    call get_command_argument(1, arg); if (arg /= "") file = arg
    call get_command_argument(2, arg); if (arg /= "") column = arg
    call get_command_argument(3, arg); if (arg /= "") read (arg, *) nret
    call get_command_argument(4, arg); if (arg /= "") read (arg, *) nsim
    call read_returns(trim(file), trim(column), nret, dates, y, ybar)
    n = size(y)
    allocate(ys(n), x(0:n), lam(n), vol(n), u(n), u2(n))
    print '(a,i0,a,i0,a,i0)', "returns: ", n, " from ", dates(1), " to ", dates(n)
    call rng_init(rng, 4321)

    opt%method = method_integration
    opt%mix10 = .true.
    opt%nburn = 4000
    opt%nkeep = 40000
    call sv_fit(rng, y, opt, prior_ksc(), res)
    print '(/,a)', "SV, integration sampler"
    call print_summary(res)
    call sv_log_marglik(y, res, prior_ksc(), p, l0, lml)
    call posterior_mean(res, pfit)
    call grid_loglik(y, pfit, ls)
    call particle_filter(rng, y, pfit, 5000, lp, vol, u, u2, ksc_update=.true.)

    do i = 1, 2
        call garch_fit_ml(y, i == 2, th(:,i), lg(i), conv)
        if (.not. conv) print '(a)', "warning: GARCH fit did not converge"
        call garch_log_marglik(rng, y, i == 2, 40000, lmg(i), pm, acc)
    end do
    print '(/,a)', "GARCH maximum likelihood: omega, alpha, beta, nu"
    print '(a10,4f10.5)', "GARCH", th(:,1), "t-GARCH", th(:,2)

    print '(/,a10,3a14)', "model", "log-lik", "2(SV - model)", "log marg.lik"
    print '(a10,f14.2,14x,f14.2)', "SV", ls, lml
    lr = 2*(ls - lg)
    print '(a10,3f14.2)', "GARCH", lg(1), lr(1), lmg(1), "t-GARCH", lg(2), lr(2), lmg(2)
    print '(a,f12.2)', "SV log-likelihood by particle filter (5000 particles):", lp
    print '(a)', "The SV likelihood is at the posterior mean, the GARCH ones at their maxima."

    print '(/,a14,2a8,2a19,a19)', "residuals", "skew", "ex.kurt", "Ljung-Box(30)", &
        "LB(30) squares", "Jarque-Bera"
    call print_residual_tests("SV (y)", normal_ppf(u))
    call print_residual_tests("SV (y**2)", normal_ppf(u2))
    call print_residual_tests("GARCH", garch_residuals(y, th(:,1)))
    call print_residual_tests("t-GARCH *", garch_residuals(y, th(:,2)))
    print '(a)', "* not mapped to normal, so excess kurtosis is expected. p-values in parentheses."

    if (nsim > 0) then
        opt%nburn = 1000
        opt%nkeep = 3000
        rank_sv = 1
        rank_g = 1
        do i = 1, nsim
            call simulate_sv(rng, pfit, ys, x, lam)
            call lr_stats(lrs)
            rank_sv = rank_sv + merge(1, 0, lrs < lr)
            do j = 1, 2
                call simulate_garch(rng, th(:,j), ys)
                call lr_stats(lrs)
                if (lrs(j) < lr(j)) rank_g(j) = rank_g(j) + 1
            end do
        end do
        print '(/,a,i0,a)', "Rank of the observed LR statistic among ", nsim + 1, " (1 = smallest)"
        print '(a14,2a12)', "simulated from", "SV", "the GARCH"
        print '(a14,2i12)', "vs GARCH", rank_sv(1), rank_g(1), "vs t-GARCH", rank_sv(2), rank_g(2)
        print '(a)', "A rank near either end is evidence against the simulated model."
        print '(a)', "In the t-GARCH row the simulated GARCH is the t-GARCH."
    end if

contains

    subroutine posterior_mean(r, q)
        type(sv_result), intent(in) :: r
        type(sv_params), intent(out) :: q
        type(draw_summary) :: s(3)
        integer :: m
        do m = 1, 3
            s(m) = summarize(r%draws(:,m), r%logw)
        end do
        q%mu = s(1)%mean
        q%phi = s(2)%mean
        q%sigma = s(3)%mean
    end subroutine posterior_mean

    subroutine lr_stats(stat)
        ! LR statistics for the series ys, all models re-estimated.
        real(dp), intent(out) :: stat(2)
        type(sv_params) :: q
        real(dp) :: l1, l2
        integer :: m
        call sv_fit(rng, ys, opt, prior_ksc(), res)
        call posterior_mean(res, q)
        call grid_loglik(ys, q, l1)
        do m = 1, 2
            call garch_fit_ml(ys, m == 2, t0, l2, conv)
            stat(m) = 2*(l1 - l2)
        end do
    end subroutine lr_stats

end program xsv_vs_garch
