! Geweke (2004) joint-distribution test of the exact samplers. Alternating
! "simulate y given everything" with "one MCMC sweep given y" must leave the
! prior invariant, so functionals of the chain are compared with prior draws.
program test_geweke
    use kind_mod, only: dp
    use sv_rng
    use sv_types
    use sv_mcmc
    use sv_simulate_mod
    use sv_diagnostics, only: inefficiency
    implicit none
    integer, parameter :: n = 8, m = 400000, nf = 9
    type(sv_prior) :: prior
    type(sv_options) :: opt
    logical :: ok, allok
    character(len=20) :: arg
    logical :: literal

    call get_command_argument(1, arg)
    literal = arg == "literal"      ! show what the printed equations do

    ! proper, fairly tight priors so that the chain visits everything
    prior%sig_dof = 12.0_dp
    prior%sig_ss = 1.2_dp
    prior%phi_a = 6.0_dp
    prior%phi_b = 3.0_dp
    prior%level_var = 0.5_dp
    prior%nu_min = 3
    prior%nu_max = 12
    allok = .true.

    opt%method = method_single
    call run("KSC single-move, basic"); allok = allok .and. ok
    opt%fat_tails = .true.
    call run("KSC single-move, t errors"); allok = allok .and. ok
    opt%method = method_jpr
    opt%fat_tails = .false.
    call run("JPR, basic"); allok = allok .and. ok
    ! mu = alpha/(1-phi): mu**2 has a finite variance only if phi_b > 4
    prior%level_is_alpha = .true.
    prior%phi_b = 9.0_dp
    call run("JPR, basic, prior on alpha"); allok = allok .and. ok
    prior%level_is_alpha = .false.
    prior%phi_b = 3.0_dp
    opt%leverage = .true.
    opt%literal_jpr04 = literal
    call run("JPR, leverage"); allok = allok .and. ok
    opt%fat_tails = .true.
    call run("JPR, leverage and t errors"); allok = allok .and. ok
    if (literal) stop
    opt%next_day = .true.
    opt%fat_tails = .false.
    call run("JPR, next-day leverage"); allok = allok .and. ok
    opt%fat_tails = .true.
    call run("JPR, next-day leverage and t errors"); allok = allok .and. ok
    opt%fat_tails = .false.
    opt%method = method_integration
    opt%exact_mh = .true.
    opt%mix10 = .true.
    call run("integration with Metropolis correction, next-day leverage"); allok = allok .and. ok
    opt%leverage = .false.
    call run("integration with Metropolis correction, basic"); allok = allok .and. ok
    if (.not. allok) error stop "Geweke test FAILED"
    print '(a)', "all Geweke tests passed"

contains

    subroutine run(label)
        character(len=*), intent(in) :: label
        character(len=9), parameter :: nm(nf) = ["mu       ", "phi      ", "log sig  ", &
            "rho      ", "nu       ", "mu**2    ", "x(n)     ", "x(n)**2  ", "log lam  "]
        real(dp), allocatable :: a(:,:), b(:,:)
        real(dp) :: y(n), x(0:n), lam(n), z(nf), s1, s2
        type(rng_state) :: rng
        type(sv_params) :: p
        type(sv_chain) :: ch
        integer :: i, j
        allocate(a(m,nf), b(m,nf))
        call rng_init(rng, 77)
        do i = 1, m
            call simulate_prior(rng, prior, opt%leverage, opt%fat_tails, p)
            call simulate_sv(rng, p, y, x, lam)
            a(i,:) = f(p, x, lam)
        end do
        y = 1.0_dp
        call simulate_prior(rng, prior, opt%leverage, opt%fat_tails, p)
        p%next_day = opt%next_day
        call simulate_sv(rng, p, y, x, lam)
        call chain_init(ch, y, opt, prior)
        ch%p = p
        ! a fixed proposal of about the width of the prior (integration sampler)
        ch%adapting = .false.
        ch%th_mean = [0.4_dp, log(0.1_dp), 0.0_dp]
        ch%th_cov = reshape([0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.4_dp], [3, 3])
        ch%x = x
        ch%lam = lam
        do i = 1, m
            ! only the JPR sampler updates x(0); refresh it for simulating y
            if (opt%method /= method_jpr) ch%x(0) = p%mu
            call simulate_y_given_x(rng, ch%p, ch%x, ch%lam, y)
            call chain_sweep(rng, y, opt, prior, ch)
            b(i,:) = f(ch%p, ch%x, ch%lam)
        end do
        ok = .true.
        do j = 1, nf
            z(j) = 0.0_dp
            s1 = sum((a(:,j) - sum(a(:,j))/m)**2)/m
            s2 = sum((b(:,j) - sum(b(:,j))/m)**2)/m*inefficiency(b(:,j))
            if (s1 > 0.0_dp) z(j) = (sum(b(:,j)) - sum(a(:,j)))/m/sqrt((s1 + s2)/m)
        end do
        ok = all(abs(z) < 4.0_dp)
        print '(/,a4,1x,a)', merge("ok  ", "FAIL", ok), label
        print '(5x,9a9)', nm
        print '(5x,9f9.2)', z
    end subroutine run

    pure function f(p, x, lam) result(r)
        type(sv_params), intent(in) :: p
        real(dp), intent(in) :: x(0:), lam(:)
        real(dp) :: r(nf)
        r = [p%mu, p%phi, log(p%sigma), p%rho, p%nu, p%mu**2, x(n), x(n)**2, log(lam(1))]
    end function f

end program test_geweke
