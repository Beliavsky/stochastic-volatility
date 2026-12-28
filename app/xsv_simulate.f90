! Sampling experiment in the style of JPR 2004 Table 1: the full model with
! phi 0.95, sigma 0.26, nu 10, rho -0.6 and alpha -0.368 for decimal returns.
!
! Usage: xsv_simulate [nrep] [nobs] [nkeep] [variant]     (defaults 20 1000 10000)
!   variant  literal: the equations as printed; nextday: next-day leverage
program xsv_simulate
    use kind_mod, only: dp
    use sv_rng,   only: rng_state, rng_init
    use sv_types
    use sv_mcmc,  only: sv_fit
    use sv_simulate_mod, only: simulate_sv
    implicit none
    character(len=20) :: arg
    integer :: nrep, nobs, nkeep, i, j
    real(dp), allocatable :: y(:), x(:), lam(:), est(:,:)
    real(dp) :: true(5), m
    character(len=6), parameter :: nm(5) = ["mu    ", "phi   ", "sigma ", "rho   ", "nu    "]
    type(rng_state) :: rng
    type(sv_params) :: p
    type(sv_options) :: opt
    type(sv_result) :: res
    nrep = 20; nobs = 1000; nkeep = 10000
    call get_command_argument(1, arg); if (arg /= "") read (arg, *) nrep
    call get_command_argument(2, arg); if (arg /= "") read (arg, *) nobs
    call get_command_argument(3, arg); if (arg /= "") read (arg, *) nkeep
    call get_command_argument(4, arg); opt%literal_jpr04 = arg == "literal"
    opt%next_day = arg == "nextday"
    p%next_day = opt%next_day
    allocate(y(nobs), x(0:nobs), lam(nobs), est(nrep,5))
    p%phi = 0.95_dp
    p%sigma = 0.26_dp
    p%rho = -0.6_dp
    p%nu = 10.0_dp
    p%mu = -0.368_dp/(1 - p%phi) + 2*log(100.0_dp)   ! percent returns
    true = [p%mu, p%phi, p%sigma, p%rho, p%nu]
    opt%method = method_jpr
    opt%fat_tails = .true.
    opt%leverage = .true.
    opt%nburn = max(3000, nkeep/5)
    opt%nkeep = nkeep
    call rng_init(rng, 2004)
    do i = 1, nrep
        call simulate_sv(rng, p, y, x, lam)
        call sv_fit(rng, y, opt, prior_jpr(), res)
        est(i,:) = [(sum(res%draws(:,j))/nkeep, j = 1, 5)]
    end do
    print '(i0,a,i0,a,i0,a)', nrep, " series of ", nobs, " returns, ", nkeep, " draws each"
    print '(a8,4a10)', "param", "true", "average", "RMSE", "s.e.(avg)"
    do j = 1, 5
        m = sum(est(:,j))/nrep
        print '(a8,4f10.4)', nm(j), true(j), m, sqrt(sum((est(:,j) - true(j))**2)/nrep), &
            sqrt(sum((est(:,j) - m)**2)/(nrep*max(nrep - 1, 1)))
    end do
end program xsv_simulate
