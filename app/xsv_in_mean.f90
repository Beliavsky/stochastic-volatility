! Stochastic volatility in mean (Hiraki, Chib and Omori, 2024) on a price series:
! is the mean of returns zero, constant, or proportional to volatility? Returns
! are not demeaned. Next-day leverage; priors of Omori et al. (2004), b ~ N(0,1).
!
! Usage: xsv_in_mean [file] [column] [nret] [nkeep] [npoints] [nparticles]
! with arguments and defaults as xsv_general.
program xsv_in_mean
    use kind_mod,       only: dp
    use sv_rng,         only: rng_state, rng_init
    use sv_data,        only: read_returns
    use sv_general
    use sv_diagnostics, only: summarize, draw_summary
    implicit none
    integer, parameter :: nm = 8
    character(len=22), parameter :: label(nm) = [character(len=22) :: "SV, zero mean", &
        "SV, constant", "SVM", "SVL, zero mean", "SVL, constant", "SVML", "SP, constant", "SP, in mean"]
    type(gsv_model) :: md(nm)
    character(len=200) :: file, column, arg
    integer :: nret, nkeep, npt, npart, i, j, n
    integer, allocatable :: dates(:)
    real(dp), allocatable :: y(:)
    real(dp) :: ybar, ll(nm), lml(nm), se(nm), ess(nm), l1, l2
    integer(kind=8) :: c0, c1, rate
    type(rng_state) :: rng
    type(gsv_result) :: res
    type(gsv_prior) :: pr
    type(gsv_options) :: opt
    type(draw_summary) :: s

    file = "SPY.csv"; column = "SPY.Adjusted"; nret = 1000; nkeep = 20000; npt = 400; npart = 5000
    call get_command_argument(1, arg); if (arg /= "") file = arg
    call get_command_argument(2, arg); if (arg /= "") column = arg
    call get_command_argument(3, arg); if (arg /= "") read (arg, *) nret
    call get_command_argument(4, arg); if (arg /= "") read (arg, *) nkeep
    call get_command_argument(5, arg); if (arg /= "") read (arg, *) npt
    call get_command_argument(6, arg); if (arg /= "") read (arg, *) npart
    call read_returns(trim(file), trim(column), nret, dates, y, ybar)
    n = size(y)
    print '(a,i0,a,i0,a,i0)', "returns: ", n, " from ", dates(1), " to ", dates(n)
    y = y + ybar
    do i = 1, 6
        md(i) = gsv_model(leverage=i > 3, mean=mod(i - 1, 3))
    end do
    md(7) = gsv_model(nc=2, mean=mean_const)
    md(8) = gsv_model(nc=2, mean=mean_vol)
    opt%nkeep = nkeep
    opt%nburn = max(3000, nkeep/5)
    do i = 1, nm
        call rng_init(rng, 55, i)
        call system_clock(c0, rate)
        call gsv_fit(rng, md(i), y, opt, pr, res)
        call gsv_filter(rng, md(i), y, gsv_posterior_mean(res), 10*npart, l1)
        call gsv_filter(rng, md(i), y, gsv_posterior_mean(res), 10*npart, l2)
        ll(i) = 0.5_dp*(l1 + l2)
        call gsv_marglik(rng, y, res, pr, npt, npart, lml(i), se(i), ess(i))
        call system_clock(c1)
        print '(/,a,f8.1,a,3(a,f6.3))', trim(label(i)), real(c1 - c0, dp)/rate, " s", &
            "   parameter step", res%accept_theta, "  correction", res%accept_mh, "  blocks", res%accept_block
        print '(a9,6a10)', "", "mean", "sd", "5%", "50%", "95%", "ineff"
        do j = 1, npar
            if (maxval(res%draws(:,j)) == minval(res%draws(:,j))) cycle
            s = summarize(res%draws(:,j), res%logw)
            print '(a9,5f10.4,f10.1)', par_names(j)//"   ", s%mean, s%sd, s%q05, s%q50, s%q95, s%ineff
        end do
        print '(a,f12.2,a,f6.2)', "log marginal likelihood", lml(i), "   s.e.", se(i)
    end do
    print '(/,a22,2a14,a8,a12)', "model", "log-lik", "log marg.lik", "s.e.", "eff.points"
    do i = 1, nm
        print '(a22,2f14.2,f8.2,f12.1)', label(i), ll(i), lml(i), se(i), ess(i)
    end do
    print '(a)', "Log-likelihood at the posterior mean. Distrust a marginal likelihood with few effective points."
end program xsv_in_mean
