! Fit stochastic volatility models to daily returns from a price file.
!
! Usage: xsv_fit [file] [column] [nret] [nkeep] [models]
!   file    csv with dates in the first column      (default SPY.csv)
!   column  price column                            (default SPY.Adjusted)
!   nret    use the last nret returns, 0 for all    (default 2000)
!   nkeep   draws kept per fit                      (default 20000)
!   models  basic, extended, nextday or all         (default all)
!           extended has same-day leverage (JPR 2004), nextday next-day leverage
! Writes the smoothed volatilities to sv_volatility.csv.
program xsv_fit
    use kind_mod,       only: dp
    use sv_rng,         only: rng_state, rng_init
    use sv_types
    use sv_mcmc,        only: sv_fit
    use sv_diagnostics, only: print_summary, effective_size
    use sv_compare,     only: log_bf_no_fat, log_bf_no_leverage, sv_log_marglik
    use sv_data,        only: read_returns
    use bfgs_mod,       only: bfgs_minimize
    use sv_mod,         only: sv_set_data, sv_set_types, sv_np, sv_obj, sv_transform, &
                              sv_sym_inv_transform, sv_lev_inv_transform, sv_t_inv_transform, &
                              sv_lev_t_inv_transform, model_names, sv_offset
    implicit none
    character(len=200) :: file, column, arg, models
    real(dp), allocatable :: y(:), vols(:,:)
    integer, allocatable :: dates(:)
    character(len=14), allocatable :: heads(:)
    integer :: nret, nkeep, n, t, k, unit
    type(rng_state) :: rng
    type(sv_options) :: opt
    type(sv_result) :: res
    real(dp) :: ybar, lbf, se, lbf_ff, lbf_c

    file = "SPY.csv"; column = "SPY.Adjusted"; nret = 2000; nkeep = 20000; models = "all"
    call get_command_argument(1, arg); if (arg /= "") file = arg
    call get_command_argument(2, arg); if (arg /= "") column = arg
    call get_command_argument(3, arg); if (arg /= "") read (arg, *) nret
    call get_command_argument(4, arg); if (arg /= "") read (arg, *) nkeep
    call get_command_argument(5, arg); if (arg /= "") models = arg

    call read_returns(trim(file), trim(column), nret, dates, y, ybar)
    n = size(y)
    allocate(vols(n, 11), heads(11))
    k = 0
    print '(a,i0,a,i0,a,i0)', "returns: ", n, " from ", dates(1), " to ", dates(n)
    print '(a,f8.4,a,f8.4,a,i0)', "percent; mean ", ybar, "  sd ", sqrt(sum(y**2)/n), &
        "  equal to zero before demeaning: ", count(abs(y + ybar) < 1.0e-12_dp)
    call quasi_ml()

    opt%nkeep = nkeep
    opt%nfore = 20
    opt%mix10 = .true.
    call rng_init(rng, 1234)
    if (models == "basic" .or. models == "all") then
        print '(/,a)', "=== basic model, KSC priors, 10-component mixture ==="
        do t = 1, 4
            opt%method = t
            opt%nburn = max(2000, nkeep/5)
            call fit(prior_ksc(), trim(method_names(t)))
        end do
    end if
    if (models == "extended" .or. models == "all") then
        print '(/,a)', "=== JPR 2004 models, JPR priors ==="
        opt%method = method_jpr
        opt%nburn = max(5000, nkeep/5)
        call fit(prior_jpr(), "JPR basic")
        opt%fat_tails = .true.
        call fit(prior_jpr(), "JPR t")
        call log_bf_no_fat(res, lbf, se)
        print '(a,f9.2,a,f6.2,a)', "  log Bayes factor, normal over t errors:", lbf, "  (s.e.", se, ")"
        opt%fat_tails = .false.
        opt%leverage = .true.
        call fit(prior_jpr(), "JPR lev")
        call log_bf_no_leverage(res, prior_jpr(), lbf_c, se)
        print '(a,f9.2,a,f6.2,a)', "  log Bayes factor, no leverage over leverage:", lbf_c, "  (s.e.", se, ")"
        opt%fat_tails = .true.
        call fit(prior_jpr(), "JPR lev+t")
        call log_bf_no_leverage(res, prior_jpr(), lbf_ff, se)
        print '(a,f9.2,a,f6.2,a)', "  log Bayes factor, t over leverage + t:", lbf_ff, "  (s.e.", se, ")"
        call log_bf_no_fat(res, lbf_c, se)
        print '(a,f9.2,a,f6.2,a)', "  log Bayes factor, leverage over leverage + t:", lbf_c, "  (s.e.", se, ")"
        print '(a,f9.2)', "  log Bayes factor, basic over leverage + t:", lbf + lbf_ff
        print '(/,a)', "Notes: a Bayes factor above with s.e. near 1 is dominated by a few draws and is not"
        print '(a)', "usable; compare the log marginal likelihoods instead. With same-day leverage, mu, beta and"
        print '(a)', "long-horizon volatility depend heavily on the mean removed from the returns (README)."
    end if

    if (models == "nextday" .or. models == "all") then
        print '(/,a)', "=== next-day leverage, JPR priors ==="
        opt%leverage = .true.
        opt%next_day = .true.
        opt%fat_tails = .false.
        opt%nburn = max(5000, nkeep/5)
        opt%method = method_integration
        opt%exact_mh = .true.
        call fit(prior_jpr(), "next integ")
        opt%exact_mh = .false.
        opt%method = method_jpr
        call fit(prior_jpr(), "next JPR")
        opt%fat_tails = .true.
        call fit(prior_jpr(), "next JPR+t")
    end if

    open (newunit=unit, file="sv_volatility.csv", status="replace", action="write")
    write (unit, '(*(a,:,","))') "date", "return", (trim(heads(t)), t = 1, k)
    do t = 1, n
        write (unit, '(i0,*(",",f0.5))') dates(t), y(t) + ybar, vols(t, 1:k)
    end do
    close (unit)
    print '(/,a)', "annualised smoothed volatilities (percent) written to sv_volatility.csv"

contains

    subroutine fit(prior, label)
        type(sv_prior), intent(in) :: prior
        character(len=*), intent(in) :: label
        integer(kind=8) :: c0, c1, rate
        type(sv_params) :: pm
        real(dp) :: ll, lml
        call system_clock(c0, rate)
        call sv_fit(rng, y, opt, prior, res)
        call system_clock(c1)
        print '(/,2a,f8.1,a)', label, ":", real(c1 - c0, dp)/rate, " s"
        call print_summary(res)
        if (opt%method <= method_jpr) then
            print '(a,f6.3,a,f7.4,a,f6.3,a,f6.3)', "  accept/reject rate", res%accept_ar, &
                "  repeats", res%repeat_x, "  phi step", res%accept_theta, "  nu step", res%accept_nu
        else
            print '(a,f6.3,a,f9.1,a,i0)', "  theta step", res%accept_theta, &
                "  weight ESS", effective_size(res%logw), " of ", res%nkeep
            if (opt%exact_mh) print '(a,f6.3)', "  Metropolis correction accepted", res%accept_mh
        end if
        print '(a,3f8.2)', "  annualised volatility forecast, 1, 5, 20 days:", &
            sqrt(252*res%fore_var([1, 5, 20]))
        if (opt%method == method_jpr .or. opt%method == method_integration) then
            call sv_log_marglik(y, res, prior, pm, ll, lml)
            print '(2(a,f11.2))', "  log-likelihood at posterior mean", ll, "   log marginal likelihood", lml
        end if
        k = k + 1
        ! sd of the return given x, so that t and normal models are comparable
        vols(:,k) = sqrt(252.0_dp)*res%vol_mean
        if (opt%fat_tails) vols(:,k) = vols(:,k) &
            *sum(sqrt(res%draws(:,5)/(res%draws(:,5) - 2)))/res%nkeep
        heads(k) = label
    end subroutine fit

    subroutine quasi_ml()
        ! sv.f90 from garch-bfgs, for comparison.
        real(dp) :: p(5), f, mu, phi, sig, rho, nu, s2
        integer :: ip, id, np, it
        logical :: conv
        sv_offset = 0.001_dp
        call sv_set_data(y, n)
        s2 = sum(y**2)/n
        print '(/,a)', "Quasi-maximum likelihood (garch-bfgs sv.f90). Its rho is for next-day timing,"
        print '(a)', "not the same-day JPR models. Its t has unit variance, so mu of t models differs in meaning."
        print '(a10,5a10,a11)', "model", "mu", "phi", "sigma", "rho", "nu", "converged"
        do ip = 1, 2
            do id = 1, 2
                call sv_set_types(ip, id)
                np = sv_np()
                select case (10*ip + id)
                case (11); call sv_sym_inv_transform(log(s2), 0.97_dp, 0.2_dp, p(1:3))
                case (12); call sv_t_inv_transform(log(s2), 0.97_dp, 0.2_dp, 8.0_dp, p(1:4))
                case (21); call sv_lev_inv_transform(log(s2), 0.97_dp, 0.2_dp, -0.3_dp, p(1:4))
                case (22); call sv_lev_t_inv_transform(log(s2), 0.97_dp, 0.2_dp, -0.3_dp, 8.0_dp, p)
                end select
                call bfgs_minimize(sv_obj, p(1:np), np, 500, 1.0e-5_dp, f, it, conv)
                call sv_transform(p(1:np), mu, phi, sig, rho, nu)
                print '(a10,5f10.4,l8)', model_names(ip, id), mu, phi, sig, rho, nu, conv
            end do
        end do
    end subroutine quasi_ml

end program xsv_fit
