! Daily returns and realized variances together (Takahashi, Omori and Watanabe,
! 2009): their SV, SV-RV (no bias) and SV-RVC (with bias xi), then SV-RVC with
! next-day leverage and with t errors.
!
! Usage: xsv_realized [file] [prefix] [rv column] [nkeep] [npoints] [nparticles]
!   file       from xrealized                          (default SPY_rv.csv)
!   prefix     of the column names                     (default SPY)
!   rv column  RV1, RV5, RV10 or RV30                  (default RV1)
!   nkeep      draws after burn-in                     (default 20000)
!   npoints, nparticles  for the marginal likelihoods  (default 400, 5000)
! The marginal likelihoods of the models with realized variances are for both
! series, so they cannot be compared with those for the returns alone.
program xsv_realized
    use kind_mod,       only: dp
    use csv_mod,        only: read_price_csv
    use sv_rng,         only: rng_state, rng_init
    use sv_general
    use sv_diagnostics, only: summarize, draw_summary
    implicit none
    integer, parameter :: nm = 6
    character(len=26), parameter :: label(nm) = [character(len=26) :: "SV", "SV, leverage", &
        "SV-RV", "SV-RVC", "SV-RVC, leverage", "SV-RVC, leverage, t"]
    type(gsv_model) :: md(nm)
    character(len=200) :: file, prefix, col, arg
    integer :: nkeep, npt, npart, i, j, n
    integer, allocatable :: dates(:)
    real(dp), allocatable :: v(:,:), y(:), x(:)
    character(len=32), allocatable :: cols(:)
    character(len=40) :: want(2)
    real(dp) :: lml(nm), se(nm), ess(nm)
    integer(kind=8) :: c0, c1, rate
    type(rng_state) :: rng
    type(gsv_result) :: res
    type(gsv_prior) :: pr
    type(gsv_options) :: opt
    type(draw_summary) :: s

    file = "SPY_rv.csv"; prefix = "SPY"; col = "RV1"; nkeep = 20000; npt = 400; npart = 5000
    call get_command_argument(1, arg); if (arg /= "") file = arg
    call get_command_argument(2, arg); if (arg /= "") prefix = arg
    call get_command_argument(3, arg); if (arg /= "") col = arg
    call get_command_argument(4, arg); if (arg /= "") read (arg, *) nkeep
    call get_command_argument(5, arg); if (arg /= "") read (arg, *) npt
    call get_command_argument(6, arg); if (arg /= "") read (arg, *) npart
    ! not a constructor in the call: gfortran 16.2 then corrupts the heap
    want(1) = trim(prefix)//".Close"
    want(2) = trim(prefix)//"."//trim(col)
    call read_price_csv(trim(file), dates, cols, v, selected_cols=want)
    n = size(v, 1) - 1
    y = 100.0_dp*log(v(2:,1)/v(:n,1))
    y = y - sum(y)/n
    x = log(v(2:,2))
    print '(a,i0,a,i0,a,i0,2a)', "returns: ", n, " from ", dates(2), " to ", dates(n+1), "; ", trim(col)
    print '(a,f8.4)', "minus log of the Hansen-Lunde scaling factor (compare xi):", -log(sum(y**2)/sum(exp(x)))
    md = gsv_model(leverage=.false.)
    md(2)%leverage = .true.
    md(3)%rv = rv_plain
    md(4:)%rv = rv_bias
    md(5:)%leverage = .true.
    md(6)%tail = tail_t
    opt%nkeep = nkeep
    opt%nburn = max(3000, nkeep/5)
    do i = 1, nm
        call rng_init(rng, 57, i)
        call system_clock(c0, rate)
        call gsv_fit(rng, md(i), y, opt, pr, res, x)
        call gsv_marglik(rng, y, res, pr, npt, npart, lml(i), se(i), ess(i), x)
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
    print '(/,a26,a14,a8,a12,a)', "model", "log marg.lik", "s.e.", "eff.points", "  data"
    do i = 1, nm
        print '(a26,f14.2,f8.2,f12.1,2a)', label(i), lml(i), se(i), ess(i), "  returns", &
            merge(" and RV", "       ", md(i)%rv /= rv_none)
    end do
end program xsv_realized
