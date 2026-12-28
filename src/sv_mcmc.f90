! Drivers: one full sweep of each sampler, and sv_fit to run a chain.
module sv_mcmc
    use kind_mod,       only: dp
    use sv_rng,         only: rng_state, runif, rnorm, rstudent, rgamma
    use sv_types,       only: sv_params, sv_prior, sv_options, sv_result, method_single, &
                              method_jpr, method_mixture, method_integration
    use sv_params_draw, only: draw_sigma2, draw_phi, draw_mu, draw_psi_omega, draw_lambda, &
                              draw_nu_marginal, draw_nu_t, log_dens_t_given_v
    use sv_single,      only: sweep_ksc, sweep_jpr, sweep_jpr_next
    use sv_mixture,     only: mixture, mix_ksc, mix_ocsn, leverage_terms, draw_indicators, &
                              draw_states, log_post_theta
    implicit none
    private
    public :: sv_chain, chain_init, chain_sweep, sv_fit

    type :: sv_chain
        ! Complete state of a chain. x(0) is used by the JPR sampler only.
        type(sv_params) :: p
        real(dp), allocatable :: x(:)       ! (0:n)
        real(dp), allocatable :: lam(:)     ! (n)
        integer, allocatable :: s(:)        ! mixture indicators
        type(mixture) :: tab                ! mixture in use
        real(dp) :: logw = 0.0_dp           ! log weight of the current state
        real(dp) :: log_psi0 = 0.0_dp
        ! proposal for th = (atanh(phi), log(omega), psi/sqrt(omega)); the last
        ! only with leverage. Integration sampler.
        logical :: adapting = .true.
        real(dp) :: th_mean(3) = 0.0_dp, th_cov(3,3) = 0.0_dp, th_n = 0.0_dp
        ! counters
        integer :: ntry = 0, nrep = 0, nx = 0, nth = 0, nth_acc = 0, nnu = 0, nnu_acc = 0
        integer :: nmh = 0, nmh_acc = 0
    end type sv_chain

contains

    subroutine chain_init(ch, y, opt, prior)
        type(sv_chain), intent(out) :: ch
        real(dp), intent(in) :: y(:)
        type(sv_options), intent(in) :: opt
        type(sv_prior), intent(in) :: prior
        integer :: n, t, i, j
        n = size(y)
        if (n < 3) error stop "sv_fit: need at least 3 observations"
        if (opt%fat_tails .and. opt%method >= method_mixture) &
            error stop "sv_fit: fat tails need the single-move or JPR sampler"
        if (opt%leverage .and. opt%method == method_single) &
            error stop "sv_fit: leverage is not available in the single-move sampler"
        if (opt%leverage .and. .not. opt%next_day .and. opt%method /= method_jpr) &
            error stop "sv_fit: same-day leverage needs the JPR sampler"
        if (opt%exact_mh .and. opt%method /= method_integration) &
            error stop "sv_fit: exact_mh is for the integration sampler"
        if (opt%leverage .and. opt%next_day .and. opt%literal_jpr04) &
            error stop "sv_fit: literal_jpr04 is for same-day leverage"
        if (opt%use_start) then
            ch%p = opt%start
        else
            ch%p%mu = log(sum(y**2)/n + opt%offset)
        end if
        if (.not. opt%leverage) ch%p%rho = 0.0_dp
        ch%p%next_day = opt%leverage .and. opt%next_day
        if (.not. opt%fat_tails) ch%p%nu = 0.0_dp
        if (opt%fat_tails .and. ch%p%nu <= 0.0_dp) ch%p%nu = 0.5_dp*(prior%nu_min + prior%nu_max)
        if (opt%fat_tails) ch%p%nu = real(nint(ch%p%nu), dp)
        allocate(ch%x(0:n), ch%lam(n), ch%s(n))
        ch%lam = 1.0_dp
        ch%s = 5
        ch%tab = mix_ksc()
        if (opt%mix10) ch%tab = mix_ocsn()
        ! start x at the log of a local average of squared returns
        do t = 1, n
            i = max(1, t - 10)
            j = min(n, t + 10)
            ch%x(t) = log(0.5_dp*sum(y(i:j)**2)/(j - i + 1) + 0.5_dp*exp(ch%p%mu))
        end do
        ch%x(0) = ch%x(1)
        ch%th_mean = theta(ch%p)
        ch%th_cov(1,1) = 0.02_dp
        ch%th_cov(2,2) = 0.05_dp
        ch%th_cov(3,3) = 0.02_dp
    end subroutine chain_init

    pure function theta(p) result(th)
        type(sv_params), intent(in) :: p
        real(dp) :: th(3), r
        r = 1.0_dp - p%rho**2
        th = [atanh(p%phi), 2.0_dp*log(p%sigma) + log(r), p%rho/sqrt(r)]
    end function theta

    subroutine chain_sweep(rng, y, opt, prior, ch)
        ! One sweep, leaving the posterior invariant.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        type(sv_options), intent(in) :: opt
        type(sv_prior), intent(in) :: prior
        type(sv_chain), intent(inout) :: ch
        select case (opt%method)
        case (method_single)
            call sweep_exact(rng, y, opt, prior, ch, .false.)
        case (method_jpr)
            call sweep_exact(rng, y, opt, prior, ch, .true.)
        case (method_mixture)
            call sweep_mix(rng, y, opt, prior, ch, .false.)
        case (method_integration)
            call sweep_mix(rng, y, opt, prior, ch, .true.)
        case default
            error stop "chain_sweep: unknown method"
        end select
    end subroutine chain_sweep

    subroutine sweep_exact(rng, y, opt, prior, ch, jpr)
        ! Single-move samplers for the exact likelihood.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        type(sv_options), intent(in) :: opt
        type(sv_prior), intent(in) :: prior
        type(sv_chain), intent(inout) :: ch
        logical, intent(in) :: jpr
        real(dp) :: w(size(y)), z(size(y)), off(0:size(y))
        real(dp) :: psi, omega, sigma2
        logical :: acc, lit, next
        integer :: n, i0
        n = size(y)
        next = ch%p%next_day
        i0 = merge(0, 1, jpr .and. .not. next)   ! x(i0) is the stationary state
        lit = opt%literal_jpr04
        w = y/sqrt(ch%lam)
        sigma2 = ch%p%sigma**2
        psi = ch%p%rho*ch%p%sigma
        omega = sigma2 - psi**2
        ch%nx = ch%nx + n
        if (next) then
            call sweep_jpr_next(rng, w, ch%p%mu, ch%p%phi, psi, omega, ch%x(1:n), ch%ntry, ch%nrep)
        else if (jpr) then
            call sweep_jpr(rng, w, ch%p%mu, ch%p%phi, psi, omega, ch%x, ch%ntry, ch%nrep)
        else
            call sweep_ksc(rng, w, ch%p%mu, ch%p%phi, sigma2, ch%x(1:n), ch%ntry)
        end if

        off = 0.0_dp
        if (opt%leverage) then
            z = w*exp(-0.5_dp*ch%x(1:n))
            if (next) then
                call draw_psi_omega(rng, ch%x(1:n), z(1:n-1), ch%p%mu, ch%p%phi, prior, psi, &
                    omega, .false., ch%log_psi0)
                off(2:n) = psi*z(1:n-1)
            else
                call draw_psi_omega(rng, ch%x, z, ch%p%mu, ch%p%phi, prior, psi, omega, lit, &
                    ch%log_psi0)
                off(1:n) = psi*z
            end if
            sigma2 = omega + psi**2
        else
            call draw_sigma2(rng, ch%x(i0:n), ch%p%mu, ch%p%phi, prior, sigma2)
            omega = sigma2
        end if
        call draw_phi(rng, ch%x(i0:n), off(i0:n), ch%p%mu, omega, sigma2, prior, ch%p%phi, acc, lit)
        ch%nth = ch%nth + 1
        if (acc) ch%nth_acc = ch%nth_acc + 1
        call draw_mu(rng, ch%x(i0:n), off(i0:n), ch%p%phi, omega, sigma2, prior, ch%p%mu)
        ch%p%sigma = sqrt(sigma2)
        ch%p%rho = psi/ch%p%sigma
        if (opt%fat_tails) call draw_tails(rng, y, prior, ch, lit)
    end subroutine sweep_exact

    subroutine draw_tails(rng, y, prior, ch, literal)
        ! nu with lambda integrated out, then lambda exactly given nu.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        type(sv_prior), intent(in) :: prior
        type(sv_chain), intent(inout) :: ch
        logical, intent(in) :: literal    ! ignore rho, as JPR 2004 eqs 6 and 7
        real(dp) :: e(size(y)), v(size(y)), rho(size(y))
        logical :: acc
        integer :: t, n
        n = size(y)
        call innovations(ch, v, rho)
        if (literal) rho = 0.0_dp
        e = y*exp(-0.5_dp*ch%x(1:n))
        ch%nnu = ch%nnu + 1
        if (all(rho == 0.0_dp)) then
            call draw_nu_t(rng, e, prior, ch%p%nu)
            ch%nnu_acc = ch%nnu_acc + 1
        else
            call draw_nu_marginal(rng, e, v, rho, prior, ch%p%nu, acc)
            if (acc) ch%nnu_acc = ch%nnu_acc + 1
        end if
        do t = 1, n
            ch%lam(t) = draw_lambda(rng, e(t), v(t), rho(t), ch%p%nu)
        end do
    end subroutine draw_tails

    pure subroutine innovations(ch, v, rho)
        ! Standardised innovation of x correlated with each return, and the
        ! correlation: zero for the last return with next-day leverage.
        type(sv_chain), intent(in) :: ch
        real(dp), intent(out) :: v(:), rho(:)
        integer :: n
        n = size(v)
        rho = ch%p%rho
        v = 0.0_dp
        if (ch%p%next_day) then
            v(1:n-1) = (ch%x(2:n) - ch%p%mu - ch%p%phi*(ch%x(1:n-1) - ch%p%mu))/ch%p%sigma
            rho(n) = 0.0_dp
        else if (ch%p%rho /= 0.0_dp) then
            v = (ch%x(1:n) - ch%p%mu - ch%p%phi*(ch%x(0:n-1) - ch%p%mu))/ch%p%sigma
        end if
    end subroutine innovations

    subroutine sweep_mix(rng, y, opt, prior, ch, integrate)
        ! Offset-mixture samplers. logw refers to the state on exit.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        type(sv_options), intent(in) :: opt
        type(sv_prior), intent(in) :: prior
        type(sv_chain), intent(inout) :: ch
        logical, intent(in) :: integrate
        real(dp), dimension(size(y)) :: ystar, off, sgn, gam, kap, z, x_old
        real(dp) :: sigma2, omega, psi, mu_hat, mu_var, logk, dum, logw_old
        type(sv_params) :: p_old
        logical :: acc
        integer :: n
        n = size(y)
        ystar = log(y**2 + opt%offset)
        sgn = sign(1.0_dp, y)
        if (opt%exact_mh) then
            ! Given s, the integration sampler's update of (x, parameters) is
            ! reversible for the mixture model, so accepting it with probability
            ! w_new/w_old makes the chain exact. s is drawn afresh each time.
            psi = ch%p%rho*ch%p%sigma
            omega = ch%p%sigma**2 - psi**2
            call refresh()
            p_old = ch%p
            x_old = ch%x(1:n)
            logw_old = ch%logw
        end if
        gam = 0.0_dp
        kap = 0.0_dp
        if (opt%leverage) call leverage_terms(ch%tab, ystar, sgn, ch%s, gam, kap)
        if (integrate) call step_theta(rng, ystar, gam, kap, opt%leverage, prior, ch, mu_hat, mu_var)
        sigma2 = ch%p%sigma**2
        psi = ch%p%rho*ch%p%sigma
        omega = sigma2 - psi**2
        if (integrate) ch%p%mu = mu_hat + sqrt(mu_var)*rnorm(rng)
        call draw_states(rng, ch%tab, ystar, ch%s, gam, kap, ch%p%mu, ch%p%phi, psi, omega, ch%x(1:n))
        if (.not. integrate) then
            off = 0.0_dp
            if (opt%leverage) then
                z = gam - kap*ch%x(1:n)
                call draw_psi_omega(rng, ch%x(1:n), z(1:n-1), ch%p%mu, ch%p%phi, prior, psi, &
                    omega, .false., dum)
                sigma2 = omega + psi**2
                off(2:n) = psi*z(1:n-1)
            else
                call draw_sigma2(rng, ch%x(1:n), ch%p%mu, ch%p%phi, prior, sigma2)
                omega = sigma2
            end if
            call draw_phi(rng, ch%x(1:n), off, ch%p%mu, omega, sigma2, prior, ch%p%phi, acc, .false.)
            ch%nth = ch%nth + 1
            if (acc) ch%nth_acc = ch%nth_acc + 1
            call draw_mu(rng, ch%x(1:n), off, ch%p%phi, omega, sigma2, prior, ch%p%mu)
            ch%p%sigma = sqrt(sigma2)
            ch%p%rho = psi/ch%p%sigma
        end if
        call refresh()
        if (opt%exact_mh) then
            ch%nmh = ch%nmh + 1
            if (log(runif(rng)) < ch%logw - logw_old) then
                ch%nmh_acc = ch%nmh_acc + 1
            else
                ch%p = p_old
                ch%x(1:n) = x_old
                ch%logw = logw_old
            end if
        end if
    contains
        subroutine refresh()
            ! New indicators, and the log weight of the current state.
            call draw_indicators(rng, ch%tab, ystar, sgn, ch%x(1:n), ch%p%mu, ch%p%phi, psi, &
                omega, ch%s, logk)
            z = y*exp(-0.5_dp*ch%x(1:n))
            ch%logw = -0.5_dp*sum(ch%x(1:n) + z**2) - 0.5_dp*n*log(2.0_dp*acos(-1.0_dp)) - logk
            if (psi /= 0.0_dp) ch%logw = ch%logw &
                - 0.5_dp*(n - 1)*log(2.0_dp*acos(-1.0_dp)*omega) &
                - 0.5_dp*sum((ch%x(2:n) - ch%p%mu - ch%p%phi*(ch%x(1:n-1) - ch%p%mu) &
                - psi*z(1:n-1))**2)/omega
        end subroutine refresh
    end subroutine sweep_mix

    subroutine step_theta(rng, ystar, gam, kap, leverage, prior, ch, mu_hat, mu_var)
        ! Metropolis step for (phi, sigma), and rho with leverage, with x and mu
        ! integrated out. While adapting: random walk scaled by the running
        ! covariance. Afterwards the proposal is frozen: an independence t(5)
        ! with twice the covariance (KSC use a normal) mixed with the random walk.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: ystar(:), gam(:), kap(:)
        logical, intent(in) :: leverage
        type(sv_prior), intent(in) :: prior
        type(sv_chain), intent(inout) :: ch
        real(dp), intent(out) :: mu_hat, mu_var
        real(dp) :: th(3), prop(3), l(3,3), e(3), lp, lp_new, m_new, v_new, d(3), g, ratio
        logical :: walk
        integer :: i, j, k
        k = merge(3, 2, leverage)
        th = theta(ch%p)
        l = 0.0_dp
        do j = 1, 3
            l(j,j) = sqrt(max(ch%th_cov(j,j) - sum(l(j,1:j-1)**2), 1.0e-8_dp))
            do i = j + 1, 3
                l(i,j) = (ch%th_cov(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
            end do
        end do
        call log_post_theta(ch%tab, ystar, ch%s, gam, kap, th(1:k), prior, lp, mu_hat, mu_var)
        walk = ch%adapting
        if (.not. walk) walk = runif(rng) < 0.25_dp
        e = 0.0_dp
        do i = 1, k
            e(i) = rnorm(rng)
        end do
        ratio = 0.0_dp
        if (walk) then
            prop = th + 1.2_dp*matmul(l, e)
        else
            g = sqrt(2.0_dp)/sqrt(2.0_dp*rgamma(rng, 2.5_dp)/5.0_dp)
            prop = ch%th_mean + g*matmul(l, e)
            ratio = log_q(th) - log_q(prop)
        end if
        call log_post_theta(ch%tab, ystar, ch%s, gam, kap, prop(1:k), prior, lp_new, m_new, v_new)
        ch%nth = ch%nth + 1
        if (log(runif(rng)) < lp_new - lp + ratio) then
            th = prop
            mu_hat = m_new
            mu_var = v_new
            ch%nth_acc = ch%nth_acc + 1
            ch%p%phi = tanh(th(1))
            if (leverage) then
                ch%p%sigma = exp(0.5_dp*th(2))*sqrt(1.0_dp + th(3)**2)
                ch%p%rho = th(3)/sqrt(1.0_dp + th(3)**2)
            else
                ch%p%sigma = exp(0.5_dp*th(2))
            end if
        end if
        if (ch%adapting) then
            ch%th_n = ch%th_n + 1.0_dp
            g = max(1.0_dp/(ch%th_n + 20.0_dp), 0.002_dp)
            d = 0.0_dp
            d(1:k) = th(1:k) - ch%th_mean(1:k)
            ch%th_mean = ch%th_mean + g*d
            do i = 1, k
                ch%th_cov(1:k,i) = (1.0_dp - g)*(ch%th_cov(1:k,i) + g*d(1:k)*d(i))
            end do
        end if
    contains
        pure real(dp) function log_q(t) result(f)
            ! Independence proposal: t(5) with scale matrix 2*th_cov.
            real(dp), intent(in) :: t(3)
            real(dp) :: u(3)
            integer :: r
            u = 0.0_dp
            do r = 1, k
                u(r) = (t(r) - ch%th_mean(r) - sum(l(r,1:r-1)*u(1:r-1)))/l(r,r)
            end do
            f = -0.5_dp*(5 + k)*log(1.0_dp + 0.5_dp*sum(u**2)/5.0_dp)
        end function log_q
    end subroutine step_theta

    subroutine sv_fit(rng, y, opt, prior, res)
        ! Run a chain on demeaned percentage returns y.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        type(sv_options), intent(in) :: opt
        type(sv_prior), intent(in) :: prior
        type(sv_result), intent(out) :: res
        type(sv_chain) :: ch
        real(dp) :: wt, wsum, wref, xf, vf, tvar, e, d
        real(dp), allocatable :: x2(:), v(:), rho(:)
        integer :: i, k, n, t
        n = size(y)
        call chain_init(ch, y, opt, prior)
        do i = 1, opt%nburn
            call chain_sweep(rng, y, opt, prior, ch)
        end do
        ch%adapting = .false.
        ch%ntry = 0; ch%nrep = 0; ch%nx = 0; ch%nth = 0
        ch%nth_acc = 0; ch%nnu = 0; ch%nnu_acc = 0
        ch%nmh = 0; ch%nmh_acc = 0

        res%n = n
        res%nkeep = opt%nkeep
        res%next_day = ch%p%next_day
        allocate(res%draws(opt%nkeep, 5), res%logw(opt%nkeep))
        allocate(res%x_mean(n), res%x_sd(n), res%vol_mean(n), res%lam_mean(n), x2(n), v(n), rho(n))
        allocate(res%fore_vol(opt%nfore), res%fore_var(opt%nfore))
        allocate(res%log_ratio_fat(merge(opt%nkeep, 0, opt%fat_tails)))
        allocate(res%log_psi0(merge(opt%nkeep, 0, opt%leverage .and. opt%method == method_jpr)))
        res%x_mean = 0.0_dp; x2 = 0.0_dp; res%vol_mean = 0.0_dp; res%lam_mean = 0.0_dp
        res%fore_vol = 0.0_dp; res%fore_var = 0.0_dp
        wsum = 0.0_dp
        wref = 0.0_dp

        do i = 1, opt%nkeep
            call chain_sweep(rng, y, opt, prior, ch)
            res%draws(i,:) = [ch%p%mu, ch%p%phi, ch%p%sigma, ch%p%rho, ch%p%nu]
            res%logw(i) = ch%logw
            if (opt%exact_mh) res%logw(i) = 0.0_dp
            if (i == 1) wref = res%logw(1)
            wt = exp(min(res%logw(i) - wref, 600.0_dp))
            wsum = wsum + wt
            res%x_mean = res%x_mean + wt*ch%x(1:n)
            x2 = x2 + wt*ch%x(1:n)**2
            res%vol_mean = res%vol_mean + wt*exp(0.5_dp*ch%x(1:n))
            res%lam_mean = res%lam_mean + wt*ch%lam
            if (size(res%log_psi0) > 0) res%log_psi0(i) = ch%log_psi0
            if (opt%fat_tails) then
                ! JPR 2004 eq 21; with leverage, conditional on v
                call innovations(ch, v, rho)
                d = 0.0_dp
                do t = 1, n
                    e = y(t)*exp(-0.5_dp*ch%x(t))
                    d = d - 0.5_dp*log(2.0_dp*acos(-1.0_dp)*(1.0_dp - rho(t)**2)) &
                        - 0.5_dp*(e - rho(t)*v(t))**2/(1.0_dp - rho(t)**2) &
                        - log_dens_t_given_v(e, v(t), rho(t), ch%p%nu)
                end do
                res%log_ratio_fat(i) = d
            end if
            tvar = 1.0_dp
            if (opt%fat_tails) tvar = ch%p%nu/(ch%p%nu - 2.0_dp)
            xf = ch%x(n)
            do k = 1, opt%nfore
                e = rnorm(rng)
                ! with next-day leverage the last return is informative about x(n+1)
                if (k == 1 .and. ch%p%next_day) e = ch%p%rho*y(n)*exp(-0.5_dp*xf) &
                    /sqrt(ch%lam(n)) + sqrt(1.0_dp - ch%p%rho**2)*e
                xf = ch%p%mu + ch%p%phi*(xf - ch%p%mu) + ch%p%sigma*e
                vf = exp(xf)*tvar
                res%fore_vol(k) = res%fore_vol(k) + wt*sqrt(vf)
                res%fore_var(k) = res%fore_var(k) + wt*vf
            end do
        end do
        res%x_mean = res%x_mean/wsum
        res%x_sd = sqrt(max(x2/wsum - res%x_mean**2, 0.0_dp))
        res%vol_mean = res%vol_mean/wsum
        res%lam_mean = res%lam_mean/wsum
        res%fore_vol = res%fore_vol/wsum
        res%fore_var = res%fore_var/wsum
        if (ch%nth > 0) res%accept_theta = real(ch%nth_acc, dp)/ch%nth
        if (ch%ntry > 0) res%accept_ar = real(ch%nx, dp)/ch%ntry
        if (ch%nx > 0) res%repeat_x = real(ch%nrep, dp)/ch%nx
        if (ch%nmh > 0) res%accept_mh = real(ch%nmh_acc, dp)/ch%nmh
        if (ch%nnu > 0) res%accept_nu = real(ch%nnu_acc, dp)/ch%nnu
    end subroutine sv_fit

end module sv_mcmc
