! Extensions of the leverage model in Omori, Chib, Shephard and Nakajima (2004
! working paper; 2007), section 5, all with next-day leverage:
!
!   y_t = exp(h_t/2)*sqrt(lambda_t)*z_t
!   h_t = mu + a_1t + ... + g_t
!   a_i,t+1 = phi_i*a_it + sigma_i*v_i,t+1,   corr(z_t, v_i,t+1) = rho_i
!
! with one or two independent components (superposition, phi_2 < phi_1), and
! either lambda = 1 or one of two heavy-tailed errors:
!   tail_ln  g_t ~ N(-tau2/2, tau2), a normal log-normal; g is part of the state
!   tail_t   lambda_t ~ nu/chi2(nu), an ordinary t; g = 0
!
! Given mixture indicators the model is linear and Gaussian, so parameters are
! drawn with mu and the states integrated out. The paper corrects for the
! mixture by weights; here each sweep is by default corrected by a Metropolis
! step, which makes the draws exact (see exact_mh in sv_types). On long samples
! that step alone can reject for thousands of sweeps, so it is followed by two
! others that are exact too: states redrawn in blocks of days, each with its own
! correction (step_blocks), and parameters given the states (step_centred).
!
! The mean of y_t is zero, a constant b (mean_const), or b*exp(h_t/2) (mean_vol).
! The last is the stochastic volatility in mean model of Hiraki, Chib and Omori
! (2024), whose mixture for the log of a noncentral chi-square is used. As in the
! paper it is for normal errors only.
!
! A daily realized variance RV_t may be observed as well (Takahashi, Omori and
! Watanabe, 2009):
!   log(RV_t) = xi + h_t + u_t,   u_t ~ N(0, su**2)
! with xi = 0 (rv_plain, their SV-RV) or estimated (rv_bias, their SV-RVC). xi is
! negative if RV leaves out part of the day and positive with microstructure
! noise. The equation is linear in the state, so it is one more observation for
! the Kalman filter and needs no approximation. They have no leverage, normal
! errors, and sample the states by the method of Shephard and Pitt.
module sv_general
    use kind_mod,       only: dp
    use sv_rng,         only: rng_state, runif, rnorm, rgamma, rbeta, rinvgamma
    use sv_mixture,     only: mixture, mix_ocsn, mix_noncentral
    use sv_params_draw, only: log_dens_t, log_dens_t_given_v, draw_lambda
    use sv_forecast,    only: forecast, horizons, nhor, var_levels, nlev
    implicit none
    private
    public :: gsv_model, gsv_params, gsv_prior, gsv_options, gsv_result, gsv_chain
    public :: tail_none, tail_t, tail_ln, mean_none, mean_const, mean_vol, npar, par_names
    public :: gsv_fit, gsv_init, gsv_sweep, gsv_filter, gsv_marglik, gsv_kalman
    public :: rv_none, rv_plain, rv_bias, gsv_simulate_x
    public :: gsv_simulate, gsv_simulate_y, gsv_simulate_prior, gsv_posterior_mean, params_from, shock_mean

    integer, parameter :: tail_none = 0, tail_t = 1, tail_ln = 2
    integer, parameter :: mean_none = 0, mean_const = 1, mean_vol = 2
    integer, parameter :: rv_none = 0, rv_plain = 1, rv_bias = 2
    integer, parameter :: npar = 11
    character(len=6), parameter :: par_names(npar) = &
        ["mu    ", "phi1  ", "sigma1", "rho1  ", "phi2  ", "sigma2", "rho2  ", "tail  ", "mean  ", "xi    ", "su    "]
    real(dp), parameter :: log_2pi = 1.837877066409345484_dp
    integer, parameter :: mth = 7                ! most elements of theta
    integer, parameter :: mq = mth + 5           ! with mu, b, log(nu), xi, log(su**2)

    type :: gsv_model
        integer :: nc = 1                        ! 1 or 2 volatility components
        logical :: leverage = .true.
        integer :: tail = tail_none
        integer :: mean = mean_none
        integer :: rv = rv_none                  ! realized variance
    end type gsv_model

    type :: gsv_params
        real(dp) :: mu = 0.0_dp
        real(dp) :: phi(2) = [0.95_dp, 0.5_dp], sigma(2) = [0.2_dp, 0.2_dp], rho(2) = 0.0_dp
        real(dp) :: tail = 0.0_dp                ! nu, or tau2
        real(dp) :: mean = 0.0_dp                ! b
        real(dp) :: xi = 0.0_dp, su = 1.0_dp     ! bias and noise of log(RV)
    end type gsv_params

    type :: gsv_prior
        ! The defaults are those of the paper. Constraints phi2 < phi1 and
        ! rho1**2 + rho2**2 < 1 truncate the product of these densities.
        real(dp) :: mu_mean = 0.0_dp, mu_var = 1.0_dp
        real(dp) :: phi_a(2) = [20.0_dp, 10.0_dp], phi_b(2) = [1.5_dp, 10.0_dp]  ! (1+phi)/2 ~ Beta
        real(dp) :: sig_dof = 5.0_dp, sig_ss = 0.05_dp     ! sigma**2 ~ IG(dof/2, ss/2)
        real(dp) :: rho_a(2) = [1.0_dp, 10.0_dp]           ! (1+rho)/2 ~ Beta(a, a)
        real(dp) :: nu_a = 16.0_dp, nu_b = 0.8_dp          ! nu ~ Gamma(a, rate b), nu > 2
        real(dp) :: tau_a = 1.0_dp, tau_b = 1.0_dp         ! tau2 ~ Gamma(a, rate b)
        real(dp) :: b_mean = 0.0_dp, b_var = 1.0_dp        ! b ~ N
        real(dp) :: xi_mean = 0.0_dp, xi_var = 1.0_dp      ! xi ~ N; my choice, as is su
        real(dp) :: su_dof = 5.0_dp, su_ss = 0.3_dp        ! su**2 ~ IG(dof/2, ss/2)
    end type gsv_prior

    type :: gsv_options
        integer :: nburn = 3000, nkeep = 10000
        real(dp) :: offset = 0.0001_dp           ! section 3 of the paper
        logical :: exact_mh = .true.             ! .false.: weights, as in the paper
        logical :: use_start = .false.
        type(gsv_params) :: start
    end type gsv_options

    type :: gsv_result
        type(gsv_model) :: model
        real(dp), allocatable :: draws(:,:)      ! (nkeep, npar), order of par_names
        real(dp), allocatable :: logw(:)         ! log weights; zero with exact_mh
        real(dp), allocatable :: x_mean(:)       ! smoothed mu + components
        real(dp), allocatable :: a1_mean(:)      ! smoothed first component
        real(dp) :: accept_theta = 0.0_dp, accept_mh = 1.0_dp, accept_nu = 1.0_dp
        real(dp) :: accept_block = 1.0_dp
    end type gsv_result

    type :: gsv_chain
        type(gsv_params) :: p
        real(dp), allocatable :: a(:,:), g(:), lam(:)
        real(dp), allocatable :: x(:)            ! log(RV); not allocated without it
        integer, allocatable :: s(:)
        type(mixture) :: tab
        real(dp) :: logw = 0.0_dp
        logical :: adapting = .true., correct = .true.
        real(dp) :: th_mean(mth) = 0.0_dp, th_cov(mth,mth) = 0.0_dp, th_n = 0.0_dp
        integer :: block_len = 100               ! mean days per block
        real(dp) :: sc(mth+1) = 0.2_dp           ! step sizes of step_centred
        real(dp) :: sc_xi = 0.1_dp               ! and of step_rv
        integer :: nblk = 0, nblk_acc = 0
        integer :: nth = 0, nth_acc = 0, nmh = 0, nmh_acc = 0, nnu = 0, nnu_acc = 0
    end type gsv_chain

    type :: kstore
        ! Filter output needed to draw the states backwards.
        real(dp), allocatable :: af(:,:), pf(:,:,:), a1(:,:), p1(:,:,:), t(:,:,:)
    end type kstore

contains

    ! ------------------------------------------------------------ parameters

    pure integer function ntheta(md) result(k)
        type(gsv_model), intent(in) :: md
        k = md%nc*merge(3, 2, md%leverage) + merge(1, 0, md%tail == tail_ln)
    end function ntheta

    pure subroutine to_theta(md, p, th)
        ! Unconstrained parameters, those of section 5.2 of the paper.
        type(gsv_model), intent(in) :: md
        type(gsv_params), intent(in) :: p
        real(dp), intent(out) :: th(mth)
        real(dp) :: r
        integer :: k
        th = 0.0_dp
        th(1) = 2.0_dp*atanh(p%phi(1))
        th(2) = 2.0_dp*log(p%sigma(1))
        k = 2
        if (md%leverage) then
            th(3) = 2.0_dp*atanh(p%rho(1))
            k = 3
        end if
        if (md%nc == 2) then
            th(k+1) = log((1.0_dp + p%phi(2))/(p%phi(1) - p%phi(2)))
            th(k+2) = 2.0_dp*log(p%sigma(2))
            k = k + 2
            if (md%leverage) then
                r = sqrt(1.0_dp - p%rho(1)**2)
                th(k+1) = 2.0_dp*atanh(p%rho(2)/r)
                k = k + 1
            end if
        end if
        if (md%tail == tail_ln) th(k+1) = log(p%tail)
    end subroutine to_theta

    pure subroutine from_theta(md, th, p, log_jac, ok)
        ! mu, and nu for t errors, are left as they are. log_jac is for the
        ! density of (phi, sigma**2, rho, tau2).
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: th(mth)
        type(gsv_params), intent(inout) :: p
        real(dp), intent(out) :: log_jac
        logical, intent(out) :: ok
        real(dp) :: l, r
        integer :: k
        log_jac = 0.0_dp
        ok = all(abs(th) < 30.0_dp)
        if (.not. ok) return
        p%phi(1) = tanh(0.5_dp*th(1))
        p%sigma(1) = exp(0.5_dp*th(2))
        log_jac = log(0.5_dp*(1.0_dp - p%phi(1)**2)) + th(2)
        k = 2
        if (md%leverage) then
            p%rho(1) = tanh(0.5_dp*th(3))
            log_jac = log_jac + log(0.5_dp*(1.0_dp - p%rho(1)**2))
            k = 3
        end if
        if (md%nc == 2) then
            l = 1.0_dp/(1.0_dp + exp(-th(k+1)))
            p%phi(2) = -1.0_dp + (1.0_dp + p%phi(1))*l
            p%sigma(2) = exp(0.5_dp*th(k+2))
            log_jac = log_jac + log((1.0_dp + p%phi(1))*l*(1.0_dp - l)) + th(k+2)
            k = k + 2
            if (md%leverage) then
                r = sqrt(1.0_dp - p%rho(1)**2)
                p%rho(2) = r*tanh(0.5_dp*th(k+1))
                log_jac = log_jac + log(0.5_dp*r*(1.0_dp - tanh(0.5_dp*th(k+1))**2))
                k = k + 1
            end if
        end if
        if (md%tail == tail_ln) then
            p%tail = exp(th(k+1))
            log_jac = log_jac + th(k+1)
        end if
        ok = 1.0_dp - abs(p%phi(1)) > 1.0e-9_dp .and. sum(p%rho**2) < 1.0_dp - 1.0e-9_dp
        if (md%nc == 2) ok = ok .and. 1.0_dp - abs(p%phi(2)) > 1.0e-9_dp
    end subroutine from_theta

    pure real(dp) function log_beta_pm(x, a, b) result(f)
        ! Log density of x when (1+x)/2 ~ Beta(a, b).
        real(dp), intent(in) :: x, a, b
        f = (a - 1.0_dp)*log(0.5_dp*(1.0_dp + x)) + (b - 1.0_dp)*log(0.5_dp*(1.0_dp - x)) &
            + log_gamma(a + b) - log_gamma(a) - log_gamma(b) - log(2.0_dp)
    end function log_beta_pm

    pure real(dp) function log_prior(md, pr, p) result(f)
        ! Log prior of everything but mu, in (phi, sigma**2, rho, nu or tau2),
        ! without the constant due to the constraints (log_truncation).
        type(gsv_model), intent(in) :: md
        type(gsv_prior), intent(in) :: pr
        type(gsv_params), intent(in) :: p
        real(dp) :: a, b, s2
        integer :: i
        f = 0.0_dp
        a = 0.5_dp*pr%sig_dof
        b = 0.5_dp*pr%sig_ss
        do i = 1, md%nc
            s2 = p%sigma(i)**2
            f = f + log_beta_pm(p%phi(i), pr%phi_a(i), pr%phi_b(i)) &
                + a*log(b) - log_gamma(a) - (a + 1.0_dp)*log(s2) - b/s2
            if (md%leverage) f = f + log_beta_pm(p%rho(i), pr%rho_a(i), pr%rho_a(i))
        end do
        if (md%tail == tail_t) f = f + log_gam(p%tail, pr%nu_a, pr%nu_b)
        if (md%tail == tail_ln) f = f + log_gam(p%tail, pr%tau_a, pr%tau_b)
    end function log_prior

    pure real(dp) function log_gam(x, a, b) result(f)
        real(dp), intent(in) :: x, a, b
        f = a*log(b) - log_gamma(a) + (a - 1.0_dp)*log(x) - b*x
    end function log_gam

    pure real(dp) function log_truncation(md, pr) result(f)
        ! Minus the log probability that a draw meets the constraints. nu > 2 is
        ! ignored: its prior probability is 1 to about seven digits.
        type(gsv_model), intent(in) :: md
        type(gsv_prior), intent(in) :: pr
        integer, parameter :: m = 4000
        real(dp) :: c, p1, p2, x
        integer :: i
        f = 0.0_dp
        if (md%nc == 1) return
        c = 0.0_dp
        p1 = 0.0_dp
        p2 = 0.0_dp
        do i = 1, m
            x = -1.0_dp + (2*i - 1.0_dp)/m
            c = c + 0.5_dp*exp(log_beta_pm(x, pr%phi_a(2), pr%phi_b(2)))*2.0_dp/m
            p1 = p1 + c*exp(log_beta_pm(x, pr%phi_a(1), pr%phi_b(1)))*2.0_dp/m
            c = c + 0.5_dp*exp(log_beta_pm(x, pr%phi_a(2), pr%phi_b(2)))*2.0_dp/m
        end do
        f = -log(p1)
        if (.not. md%leverage) return
        ! Pr(|rho1| < sqrt(1 - rho2**2)), by the same rule
        do i = 1, m
            x = -1.0_dp + (2*i - 1.0_dp)/m
            p2 = p2 + sym_prob(sqrt(1.0_dp - x*x), pr%rho_a(1)) &
                *exp(log_beta_pm(x, pr%rho_a(2), pr%rho_a(2)))*2.0_dp/m
        end do
        f = f - log(p2)
    end function log_truncation

    pure real(dp) function sym_prob(r, a) result(p)
        ! Pr(|x| < r), (1+x)/2 ~ Beta(a, a).
        real(dp), intent(in) :: r, a
        integer, parameter :: m = 400
        integer :: i
        if (a == 1.0_dp) then
            p = r
            return
        end if
        p = 0.0_dp
        do i = 1, m
            p = p + 2.0_dp*r/m*exp(log_beta_pm(r*(i - 0.5_dp)/m, a, a))
        end do
    end function sym_prob

    pure function params_from(d) result(p)
        real(dp), intent(in) :: d(npar)
        type(gsv_params) :: p
        p%mu = d(1)
        p%phi = d([2, 5])
        p%sigma = d([3, 6])
        p%rho = d([4, 7])
        p%tail = d(8)
        p%mean = d(9)
        p%xi = d(10)
        p%su = d(11)
    end function params_from

    pure function gsv_posterior_mean(res) result(p)
        type(gsv_result), intent(in) :: res
        type(gsv_params) :: p
        real(dp) :: w(size(res%logw)), m(npar)
        integer :: j
        w = exp(res%logw - maxval(res%logw))
        w = w/sum(w)
        do j = 1, npar
            m(j) = sum(w*res%draws(:,j))
        end do
        p = params_from(m)
    end function gsv_posterior_mean

    ! ------------------------------------------------------------ simulation

    subroutine gsv_simulate_prior(rng, md, pr, p)
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        type(gsv_prior), intent(in) :: pr
        type(gsv_params), intent(out) :: p
        integer :: i
        p%mu = pr%mu_mean + sqrt(pr%mu_var)*rnorm(rng)
        if (md%mean /= mean_none) p%mean = pr%b_mean + sqrt(pr%b_var)*rnorm(rng)
        do
            do i = 1, md%nc
                p%phi(i) = 2.0_dp*rbeta(rng, pr%phi_a(i), pr%phi_b(i)) - 1.0_dp
            end do
            if (md%nc == 1 .or. p%phi(2) < p%phi(1)) exit
        end do
        do i = 1, md%nc
            p%sigma(i) = sqrt(rinvgamma(rng, 0.5_dp*pr%sig_dof, 0.5_dp*pr%sig_ss))
        end do
        if (md%leverage) then
            do
                do i = 1, md%nc
                    p%rho(i) = 2.0_dp*rbeta(rng, pr%rho_a(i), pr%rho_a(i)) - 1.0_dp
                end do
                if (sum(p%rho**2) < 1.0_dp) exit
            end do
        end if
        if (md%tail == tail_t) then
            do
                p%tail = rgamma(rng, pr%nu_a)/pr%nu_b
                if (p%tail > 2.0_dp) exit
            end do
        end if
        if (md%tail == tail_ln) p%tail = rgamma(rng, pr%tau_a)/pr%tau_b
        if (md%rv == rv_bias) p%xi = pr%xi_mean + sqrt(pr%xi_var)*rnorm(rng)
        if (md%rv /= rv_none) p%su = sqrt(rinvgamma(rng, 0.5_dp*pr%su_dof, 0.5_dp*pr%su_ss))
    end subroutine gsv_simulate_prior

    subroutine gsv_simulate_x(rng, p, a, g, x)
        ! log(RV) given the states.
        type(rng_state), intent(inout) :: rng
        type(gsv_params), intent(in) :: p
        real(dp), intent(in) :: a(:,:), g(:)
        real(dp), intent(out) :: x(:)
        integer :: t
        do t = 1, size(x)
            x(t) = p%xi + p%mu + sum(a(t,:)) + g(t) + p%su*rnorm(rng)
        end do
    end subroutine gsv_simulate_x

    subroutine gsv_simulate(rng, md, p, y, a, g, lam)
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        type(gsv_params), intent(in) :: p
        real(dp), intent(out) :: y(:), a(:,:), g(:), lam(:)
        integer :: t, i
        a = 0.0_dp
        g = 0.0_dp
        lam = 1.0_dp
        do i = 1, md%nc
            a(1,i) = p%sigma(i)/sqrt(1.0_dp - p%phi(i)**2)*rnorm(rng)
            do t = 2, size(y)
                a(t,i) = p%phi(i)*a(t-1,i) + p%sigma(i)*rnorm(rng)
            end do
        end do
        do t = 1, size(y)
            if (md%tail == tail_ln) g(t) = -0.5_dp*p%tail + sqrt(p%tail)*rnorm(rng)
            if (md%tail == tail_t) lam(t) = 0.5_dp*p%tail/rgamma(rng, 0.5_dp*p%tail)
        end do
        call gsv_simulate_y(rng, md, p, a, g, lam, y)
    end subroutine gsv_simulate

    subroutine gsv_simulate_y(rng, md, p, a, g, lam, y)
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        type(gsv_params), intent(in) :: p
        real(dp), intent(in) :: a(:,:), g(:), lam(:)
        real(dp), intent(out) :: y(:)
        real(dp) :: v(size(y)), r(size(y))
        integer :: t
        call shock_mean(md, p, a, v, r)
        do t = 1, size(y)
            y(t) = exp(0.5_dp*(p%mu + sum(a(t,:)) + g(t)))*sqrt(lam(t)) &
                *(vol_mean(md, p) + v(t) + sqrt(1.0_dp - r(t))*rnorm(rng))
        end do
        if (md%mean == mean_const) y = y + p%mean
    end subroutine gsv_simulate_y

    pure real(dp) function vol_mean(md, p) result(b)
        ! The mean of y in units of its standard deviation, for mean_vol.
        type(gsv_model), intent(in) :: md
        type(gsv_params), intent(in) :: p
        b = 0.0_dp
        if (md%mean == mean_vol) b = p%mean
    end function vol_mean

    pure subroutine shock_mean(md, p, a, v, r)
        ! Given the components, z(t) ~ N(v(t), 1 - r(t)).
        type(gsv_model), intent(in) :: md
        type(gsv_params), intent(in) :: p
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: v(:), r(:)
        integer :: i, n
        n = size(v)
        v = 0.0_dp
        r = 0.0_dp
        if (.not. md%leverage) return
        r(:n-1) = sum(p%rho(:md%nc)**2)
        do i = 1, md%nc
            v(:n-1) = v(:n-1) + p%rho(i)*(a(2:n,i) - p%phi(i)*a(:n-1,i))/p%sigma(i)
        end do
    end subroutine shock_mean

    ! ------------------------------------------------------------ the sampler

    subroutine gsv_init(ch, md, y, opt, x)
        type(gsv_chain), intent(out) :: ch
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:)
        type(gsv_options), intent(in) :: opt
        real(dp), intent(in), optional :: x(:)      ! log(RV), if md%rv /= rv_none
        integer :: n, t, i, j
        n = size(y)
        if (md%rv /= rv_none) then
            if (.not. present(x)) error stop "gsv_init: needs realized variances"
            if (size(x) /= n) error stop "gsv_init: returns and realized variances differ in number"
            ch%x = x
        end if
        if (md%nc < 1 .or. md%nc > 2) error stop "gsv_init: one or two components"
        if (md%tail == tail_t .and. .not. opt%exact_mh) &
            error stop "gsv_init: t errors need exact_mh"
        if (md%mean /= mean_none .and. .not. opt%exact_mh) &
            error stop "gsv_init: a nonzero mean needs exact_mh"
        if (md%mean == mean_vol .and. md%tail /= tail_none) &
            error stop "gsv_init: volatility in mean needs normal errors"
        if (opt%use_start) then
            ch%p = opt%start
        else
            ch%p%mu = log(sum(y**2)/n + opt%offset)
            if (md%leverage) ch%p%rho(1) = -0.3_dp
            if (md%tail == tail_t) ch%p%tail = 15.0_dp
            if (md%tail == tail_ln) ch%p%tail = 0.2_dp
            if (md%mean == mean_const) ch%p%mean = sum(y)/n
            if (md%mean == mean_vol) ch%p%mean = sum(y)/sqrt(n*sum(y**2))
            if (md%rv /= rv_none) then
                if (md%rv == rv_plain) ch%p%mu = sum(x)/n
                if (md%rv == rv_bias) ch%p%xi = sum(x)/n - ch%p%mu
                ch%p%su = 0.4_dp
            end if
        end if
        if (md%nc == 1) ch%p%rho(2) = 0.0_dp
        allocate(ch%a(n, md%nc), ch%g(n), ch%lam(n), ch%s(n))
        ch%a = 0.0_dp
        ch%g = 0.0_dp
        ch%lam = 1.0_dp
        ch%s = 5
        do t = 1, n
            i = max(1, t - 10)
            j = min(n, t + 10)
            ch%a(t,1) = log(0.5_dp*sum(y(i:j)**2)/(j - i + 1) + 0.5_dp*exp(ch%p%mu)) - ch%p%mu
        end do
        if (md%rv /= rv_none) ch%a(:,1) = x - ch%p%xi - ch%p%mu
        ch%tab = mix_ocsn()
        if (md%mean == mean_vol) ch%tab = mix_noncentral(ch%p%mean)
        ch%correct = opt%exact_mh
        call to_theta(md, ch%p, ch%th_mean)
        do i = 1, mth
            ch%th_cov(i,i) = 0.05_dp
        end do
    end subroutine gsv_init

    subroutine gsv_sweep(rng, md, y, opt, pr, ch)
        ! One sweep. With ch%correct it leaves the exact posterior invariant.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:)
        type(gsv_options), intent(in) :: opt
        type(gsv_prior), intent(in) :: pr
        type(gsv_chain), intent(inout) :: ch
        real(dp) :: w(size(y)), ystar(size(y)), sgn(size(y)), a_old(size(y),md%nc), g_old(size(y))
        real(dp) :: logw_old, dum
        type(gsv_params) :: p_old
        type(kstore) :: st
        ! as for the t errors below, b waits until the correction is on
        if (md%mean /= mean_none .and. ch%correct) call draw_mean(rng, md, y, pr, ch)
        w = y
        if (md%mean == mean_const) w = y - ch%p%mean
        w = w/sqrt(ch%lam)
        ystar = log(w**2 + opt%offset)
        sgn = sign(1.0_dp, w)
        call draw_s(rng, md, w, ystar, sgn, ch)
        p_old = ch%p
        a_old = ch%a
        g_old = ch%g
        logw_old = ch%logw
        call step_theta(rng, md, ystar, sgn, pr, ch)
        call gsv_kalman(md, ch%p, ch%tab, ystar, sgn, ch%s, pr, .false., dum, st=st, x=ch%x)
        call draw_states(rng, md, st, ch, 1, size(y))
        call weigh(md, w, ystar, sgn, ch)
        ch%nmh = ch%nmh + 1
        if (.not. ch%correct .or. log(runif(rng)) < ch%logw - logw_old) then
            ch%nmh_acc = ch%nmh_acc + 1
        else
            ch%p = p_old
            ch%a = a_old
            ch%g = g_old
            ch%logw = logw_old
        end if
        if (ch%correct) then
            call step_blocks(rng, md, w, ystar, sgn, pr, ch)
            call step_centred(rng, md, w, pr, ch)
        end if
        if (md%rv /= rv_none) call step_rv(rng, md, w, pr, ch)
        ! Without the correction, alternating draws from the mixture and exact
        ! models drift on long samples to states the corrected chain cannot leave.
        if (md%tail == tail_t .and. ch%correct) call draw_t(rng, md, y, pr, ch)
    end subroutine gsv_sweep

    subroutine step_rv(rng, md, w, pr, ch)
        ! xi and su given the states. xi and mu trade off slowly that way, so with
        ! the correction on there are also moves that shift mu, and so every h,
        ! one way and xi the other: only the density of the returns changes.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: w(:)
        type(gsv_prior), intent(in) :: pr
        type(gsv_chain), intent(inout) :: ch
        real(dp), dimension(size(w)) :: e, z, v, r
        real(dp) :: prec, m, d, ratio, b
        integer :: n, i
        logical :: acc
        n = size(w)
        e = ch%x - ch%p%mu - sum(ch%a, dim=2) - ch%g
        if (md%rv == rv_bias) then
            prec = 1.0_dp/pr%xi_var + n/ch%p%su**2
            m = pr%xi_mean/pr%xi_var + sum(e)/ch%p%su**2
            ch%p%xi = m/prec + rnorm(rng)/sqrt(prec)
        end if
        ch%p%su = sqrt(rinvgamma(rng, 0.5_dp*(pr%su_dof + n), &
            0.5_dp*(pr%su_ss + sum((e - ch%p%xi)**2))))
        if (md%rv /= rv_bias .or. .not. ch%correct) return
        call shock_mean(md, ch%p, ch%a, v, r)
        b = vol_mean(md, ch%p)
        z = w*exp(-0.5_dp*(ch%p%mu + sum(ch%a, dim=2) + ch%g))
        do i = 1, 3
            d = ch%sc_xi*rnorm(rng)
            ratio = -0.5_dp*n*d - 0.5_dp*sum(((exp(-0.5_dp*d)*z - b - v)**2 - (z - b - v)**2)/(1.0_dp - r)) &
                - 0.5_dp*((ch%p%mu + d - pr%mu_mean)**2 - (ch%p%mu - pr%mu_mean)**2)/pr%mu_var &
                - 0.5_dp*((ch%p%xi - d - pr%xi_mean)**2 - (ch%p%xi - pr%xi_mean)**2)/pr%xi_var
            acc = log(runif(rng)) < ratio
            if (acc) then
                ch%p%mu = ch%p%mu + d
                ch%p%xi = ch%p%xi - d
                z = exp(-0.5_dp*d)*z
            end if
            if (ch%adapting) ch%sc_xi = &
                min(ch%sc_xi*exp(0.05_dp*(merge(1.0_dp, 0.0_dp, acc) - 0.4_dp)), 5.0_dp)
        end do
    end subroutine step_rv

    subroutine draw_mean(rng, md, y, pr, ch)
        ! b given everything else is normal.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:)
        type(gsv_prior), intent(in) :: pr
        type(gsv_chain), intent(inout) :: ch
        real(dp) :: v(size(y)), r(size(y)), s, x, prec, m
        integer :: t
        call shock_mean(md, ch%p, ch%a, v, r)
        prec = 1.0_dp/pr%b_var
        m = pr%b_mean/pr%b_var
        do t = 1, size(y)
            ! y/s = b*x + z,  z ~ N(v, 1-r)
            s = exp(0.5_dp*(ch%p%mu + sum(ch%a(t,:)) + ch%g(t)))*sqrt(ch%lam(t))
            x = 1.0_dp
            if (md%mean == mean_const) x = 1.0_dp/s
            prec = prec + x*x/(1.0_dp - r(t))
            m = m + x*(y(t)/s - v(t))/(1.0_dp - r(t))
        end do
        ch%p%mean = m/prec + rnorm(rng)/sqrt(prec)
        if (md%mean == mean_vol) ch%tab = mix_noncentral(ch%p%mean)
    end subroutine draw_mean

    subroutine mix_terms(md, p, a, k, l)
        ! With w the return shock implied by a mixture component, the density of
        ! the innovations of a given w is proportional to exp(-k*w**2/2 + l*w).
        type(gsv_model), intent(in) :: md
        type(gsv_params), intent(in) :: p
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: k(:), l(:)
        real(dp) :: v(size(k)), r(size(k))
        call shock_mean(md, p, a, v, r)
        k = r/(1.0_dp - r)
        l = v/(1.0_dp - r)
    end subroutine mix_terms

    subroutine draw_s(rng, md, w, ystar, sgn, ch)
        ! Indicators given everything, and the log weight of the state.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: w(:), ystar(:), sgn(:)
        type(gsv_chain), intent(inout) :: ch
        call weigh(md, w, ystar, sgn, ch, rng)
    end subroutine draw_s

    subroutine weigh(md, w, ystar, sgn, ch, rng)
        ! logw: exact over mixture density of (y, innovations) given the states.
        ! With rng present, draw the indicators too.
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: w(:), ystar(:), sgn(:)
        type(gsv_chain), intent(inout) :: ch
        type(rng_state), intent(inout), optional :: rng
        real(dp) :: k(size(w)), l(size(w)), h, r, z, tot, u, mx, b
        real(dp), dimension(size(ch%tab%q)) :: c, hiv, m, e, q, zj
        integer :: t, j
        call mix_terms(md, ch%p, ch%a, k, l)
        b = vol_mean(md, ch%p)
        c = log(ch%tab%q) - 0.5_dp*log(ch%tab%v) - 0.5_dp*log_2pi
        hiv = 0.5_dp/ch%tab%v
        m = ch%tab%m
        e = exp(0.5_dp*m + 0.125_dp*ch%tab%v)
        ch%logw = 0.0_dp
        do t = 1, size(w)
            h = ch%p%mu + sum(ch%a(t,:)) + ch%g(t)
            r = ystar(t) - h
            zj = sgn(t)*e*(1.0_dp + 0.5_dp*(r - m)) - b
            q = c - hiv*(r - m)**2 - 0.5_dp*k(t)*zj**2 + l(t)*zj
            mx = maxval(q)
            q = exp(q - mx)
            tot = sum(q)
            z = w(t)*exp(-0.5_dp*h) - b
            ch%logw = ch%logw - 0.5_dp*(log_2pi + h + (1.0_dp + k(t))*z*z) + l(t)*z &
                - mx - log(tot)
            if (present(rng)) then
                u = runif(rng)*tot
                do j = 1, size(q) - 1
                    u = u - q(j)
                    if (u <= 0.0_dp) exit
                end do
                ch%s(t) = j
            end if
        end do
    end subroutine weigh

    subroutine gsv_kalman(md, p, tab, ystar, sgn, s, pr, with_mu, loglik, mu_hat, mu_var, st, &
            lo, hi, x0, x)
        ! Kalman filter of the mixture model given s. The state is the
        ! components, then mu if with_mu, then g for normal log-normal errors.
        ! With lo, hi and x0: days lo to hi only, given the state x0 on day lo-1
        ! (not used if lo = 1); loglik is then not meaningful. x is log(RV).
        type(gsv_model), intent(in) :: md
        type(gsv_params), intent(in) :: p
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), sgn(:)
        integer, intent(in) :: s(:)
        type(gsv_prior), intent(in) :: pr
        logical, intent(in) :: with_mu
        real(dp), intent(out) :: loglik
        real(dp), intent(out), optional :: mu_hat, mu_var
        type(kstore), intent(out), optional :: st
        integer, intent(in), optional :: lo, hi
        real(dp), intent(in), optional :: x0(:), x(:)
        real(dp) :: a(4), pp(4,4), af(4), pf(4,4), tt(4,4), q(4,4), con(4), ph(4), tp(4,4)
        real(dp) :: f, v, yp, c, e(size(tab%q)), rs(2)
        integer :: d, nc, im, ig, t, i, j, k, n, t0, t1
        nc = md%nc
        n = size(ystar)
        t0 = 1
        t1 = n
        if (present(lo)) then
            t0 = max(lo - 1, 1)
            t1 = hi
        end if
        d = nc
        im = 0
        ig = 0
        if (with_mu) then
            d = d + 1
            im = d
        end if
        if (md%tail == tail_ln) then
            d = d + 1
            ig = d
        end if
        rs = 0.0_dp
        if (md%leverage) rs = p%rho*p%sigma
        a = 0.0_dp
        pp = 0.0_dp
        q = 0.0_dp
        do i = 1, nc
            pp(i,i) = p%sigma(i)**2/(1.0_dp - p%phi(i)**2)
            do j = 1, nc
                q(i,j) = -rs(i)*rs(j)
            end do
            q(i,i) = q(i,i) + p%sigma(i)**2
        end do
        if (im > 0) then
            a(im) = pr%mu_mean
            pp(im,im) = pr%mu_var
        end if
        if (ig > 0) then
            a(ig) = -0.5_dp*p%tail
            pp(ig,ig) = p%tail
            q(ig,ig) = p%tail
        end if
        e = exp(0.5_dp*tab%m + 0.125_dp*tab%v)
        if (present(st)) allocate(st%af(d,t0:t1), st%pf(d,d,t0:t1), &
            st%a1(d,t0:t1), st%p1(d,d,t0:t1), st%t(d,d,t0:t1))
        loglik = -0.5_dp*n*log_2pi
        if (present(x)) loglik = 2.0_dp*loglik
        do t = t0, t1
            k = s(t)
            yp = ystar(t) - tab%m(k)
            if (.not. with_mu) yp = yp - p%mu
            do i = 1, d
                ph(i) = sum(pp(1:d,i))
            end do
            f = sum(ph(1:d)) + tab%v(k)
            v = yp - sum(a(1:d))
            loglik = loglik - 0.5_dp*(log(f) + v*v/f)
            do j = 1, d
                af(j) = a(j) + ph(j)*v/f
                do i = 1, d
                    pf(i,j) = pp(i,j) - ph(i)*ph(j)/f
                end do
            end do
            if (present(x)) then
                do i = 1, d
                    ph(i) = sum(pf(1:d,i))
                end do
                f = sum(ph(1:d)) + p%su**2
                v = x(t) - p%xi - sum(af(1:d))
                if (.not. with_mu) v = v - p%mu
                loglik = loglik - 0.5_dp*(log(f) + v*v/f)
                do j = 1, d
                    af(j) = af(j) + ph(j)*v/f
                    do i = 1, d
                        pf(i,j) = pf(i,j) - ph(i)*ph(j)/f
                    end do
                end do
            end if
            if (present(lo)) then
                if (t < lo) then
                    af(1:d) = x0(1:d)
                    pf(1:d,1:d) = 0.0_dp
                end if
            end if
            ! next state: the shock z is taken as c*(1 + (yp - state sum)/2) - b
            c = sgn(t)*e(k)
            tt = 0.0_dp
            con = 0.0_dp
            do i = 1, nc
                tt(i,1:d) = -0.5_dp*rs(i)*c
                tt(i,i) = tt(i,i) + p%phi(i)
                con(i) = rs(i)*(c*(1.0_dp + 0.5_dp*yp) - vol_mean(md, p))
            end do
            if (im > 0) tt(im,im) = 1.0_dp
            if (ig > 0) con(ig) = -0.5_dp*p%tail
            do i = 1, d
                a(i) = con(i) + sum(tt(i,1:d)*af(1:d))
                do j = 1, d
                    tp(i,j) = sum(tt(i,1:d)*pf(1:d,j))
                end do
            end do
            do i = 1, d
                do j = 1, i
                    pp(i,j) = q(i,j) + sum(tp(i,1:d)*tt(j,1:d))
                    pp(j,i) = pp(i,j)
                end do
            end do
            if (present(st)) then
                st%af(:,t) = af(1:d)
                st%pf(:,:,t) = pf(1:d,1:d)
                st%a1(:,t) = a(1:d)
                st%p1(:,:,t) = pp(1:d,1:d)
                st%t(:,:,t) = tt(1:d,1:d)
            end if
        end do
        if (present(mu_hat)) mu_hat = af(im)
        if (present(mu_var)) mu_var = pf(im,im)
    end subroutine gsv_kalman

    subroutine draw_states(rng, md, st, ch, lo, hi)
        ! Components and g for days hi to lo backwards in time, given mu and the
        ! components on day hi+1.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        type(kstore), intent(in) :: st
        type(gsv_chain), intent(inout) :: ch
        integer, intent(in) :: lo, hi
        real(dp) :: x(4), m(4), c(4,4), g(4,2), b(4,2), inv(2,2), det, r(2)
        integer :: d, nc, n, t, i, j
        nc = md%nc
        d = size(st%af, 1)
        n = size(ch%g)
        do t = hi, lo, -1
            m(1:d) = st%af(:,t)
            c(1:d,1:d) = st%pf(:,:,t)
            if (t < n) then
                if (nc == 1) then
                    inv(1,1) = 1.0_dp/st%p1(1,1,t)
                else
                    det = st%p1(1,1,t)*st%p1(2,2,t) - st%p1(1,2,t)**2
                    inv(1,1) = st%p1(2,2,t)/det
                    inv(2,2) = st%p1(1,1,t)/det
                    inv(1,2) = -st%p1(1,2,t)/det
                    inv(2,1) = inv(1,2)
                end if
                do i = 1, d
                    do j = 1, nc
                        b(i,j) = sum(st%pf(i,:,t)*st%t(j,:,t))
                    end do
                end do
                r(1:nc) = ch%a(t+1,:) - st%a1(1:nc,t)
                do i = 1, d
                    do j = 1, nc
                        g(i,j) = sum(b(i,1:nc)*inv(1:nc,j))
                    end do
                    m(i) = m(i) + sum(g(i,1:nc)*r(1:nc))
                end do
                do i = 1, d
                    do j = 1, d
                        c(i,j) = c(i,j) - sum(g(i,1:nc)*b(j,1:nc))
                    end do
                end do
            end if
            call rmvn(m, c, x)
            ch%a(t,:) = x(1:nc)
            if (d > nc) ch%g(t) = x(d)
        end do
    contains
        subroutine rmvn(m, c, x)
            real(dp), intent(in) :: m(4), c(4,4)
            real(dp), intent(out) :: x(4)
            real(dp) :: l(4,4), e(4)
            integer :: i, j
            do j = 1, d
                e(j) = rnorm(rng)
                l(j,j) = sqrt(max(c(j,j) - sum(l(j,1:j-1)**2), 1.0e-14_dp))
                do i = j + 1, d
                    l(i,j) = (c(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
                end do
            end do
            do i = 1, d
                x(i) = m(i) + sum(l(i,1:i)*e(1:i))
            end do
        end subroutine rmvn
    end subroutine draw_states

    subroutine step_blocks(rng, md, w, ystar, sgn, pr, ch)
        ! The indicators s were drawn given the states, so any block of states
        ! can be drawn from the mixture model given s and the rest, and accepted
        ! by the change in weight of the days it affects.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: w(:), ystar(:), sgn(:)
        type(gsv_prior), intent(in) :: pr
        type(gsv_chain), intent(inout) :: ch
        type(gsv_chain) :: loc
        type(kstore) :: st
        real(dp) :: old, new, dum, x0(4)
        real(dp), allocatable :: a_old(:,:), g_old(:)
        integer :: n, lo, hi, l0, nc
        n = size(w)
        nc = md%nc
        loc%p = ch%p
        loc%tab = ch%tab
        lo = 1
        hi = 1 + int(runif(rng)*ch%block_len)      ! a random first boundary
        do while (lo <= n)
            hi = min(hi, n)
            l0 = max(lo - 1, 1)
            x0 = 0.0_dp
            x0(1:nc) = ch%a(l0,:)
            if (md%tail == tail_ln) x0(nc+1) = ch%g(l0)
            old = local_weight()
            a_old = ch%a(lo:hi,:)
            g_old = ch%g(lo:hi)
            call gsv_kalman(md, ch%p, ch%tab, ystar, sgn, ch%s, pr, .false., dum, &
                st=st, lo=lo, hi=hi, x0=x0, x=ch%x)
            call draw_states(rng, md, st, ch, lo, hi)
            new = local_weight()
            ch%nblk = ch%nblk + 1
            if (log(runif(rng)) < new - old) then
                ch%nblk_acc = ch%nblk_acc + 1
            else
                ch%a(lo:hi,:) = a_old
                ch%g(lo:hi) = g_old
            end if
            lo = hi + 1
            hi = hi + max(1, ch%block_len/2 + int(runif(rng)*ch%block_len))
        end do
    contains
        real(dp) function local_weight() result(f)
            ! Days l0 to hi+1. weigh treats the last of these as the last day of
            ! the sample. That is right if hi = n; otherwise the states of day
            ! hi+1 are fixed and its term cancels.
            integer :: l1
            l1 = min(hi + 1, n)
            loc%a = ch%a(l0:l1,:)
            loc%g = ch%g(l0:l1)
            call weigh(md, w(l0:l1), ystar(l0:l1), sgn(l0:l1), loc)
            f = loc%logw
        end function local_weight
    end subroutine step_blocks

    subroutine step_centred(rng, md, w, pr, ch)
        ! Random walk steps, one parameter at a time, given the log variances h
        ! and the exact model. A change in mu is offset in the first component.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: w(:)
        type(gsv_prior), intent(in) :: pr
        type(gsv_chain), intent(inout) :: ch
        real(dp) :: z(size(w)), a(size(w),md%nc), th(mth), new(mth), lp, lp_new, d
        type(gsv_params) :: q
        integer :: t, j, k
        logical :: acc
        k = ntheta(md)
        do t = 1, size(w)
            z(t) = w(t)*exp(-0.5_dp*(ch%p%mu + sum(ch%a(t,:)) + ch%g(t))) - vol_mean(md, ch%p)
        end do
        call to_theta(md, ch%p, th)
        a = ch%a
        q = ch%p
        lp = target(th, q)
        do j = 1, k + 1
            q = ch%p
            new = th
            d = ch%sc(j)*rnorm(rng)
            if (j <= k) then
                new(j) = th(j) + d
            else
                q%mu = q%mu + d
                a(:,1) = ch%a(:,1) - d
            end if
            lp_new = target(new, q)
            acc = log(runif(rng)) < lp_new - lp
            if (acc) then
                lp = lp_new
                th = new
                ch%p = q
                ch%a(:,1) = a(:,1)
            else
                a(:,1) = ch%a(:,1)
            end if
            if (ch%adapting) ch%sc(j) = &
                min(ch%sc(j)*exp(0.05_dp*(merge(1.0_dp, 0.0_dp, acc) - 0.4_dp)), 5.0_dp)
        end do
    contains
        real(dp) function target(t, q) result(f)
            real(dp), intent(in) :: t(mth)
            type(gsv_params), intent(inout) :: q
            real(dp) :: v(size(w)), r(size(w)), jac, s2
            integer :: i, n
            logical :: ok
            n = size(w)
            f = -huge(1.0_dp)
            call from_theta(md, t, q, jac, ok)
            if (.not. ok) return
            f = log_prior(md, pr, q) + jac - 0.5_dp*(q%mu - pr%mu_mean)**2/pr%mu_var
            do i = 1, md%nc
                s2 = q%sigma(i)**2
                f = f - 0.5_dp*n*log(s2) + 0.5_dp*log(1.0_dp - q%phi(i)**2) &
                    - 0.5_dp*((1.0_dp - q%phi(i)**2)*a(1,i)**2 &
                    + sum((a(2:n,i) - q%phi(i)*a(:n-1,i))**2))/s2
            end do
            call shock_mean(md, q, a, v, r)
            f = f - 0.5_dp*(n - 1)*log(1.0_dp - r(1)) &
                - 0.5_dp*sum((z(:n-1) - v(:n-1))**2)/(1.0_dp - r(1))
            if (md%tail == tail_ln) f = f - 0.5_dp*n*log(q%tail) &
                - 0.5_dp*sum((ch%g + 0.5_dp*q%tail)**2)/q%tail
        end function target
    end subroutine step_centred

    subroutine step_theta(rng, md, ystar, sgn, pr, ch)
        ! Metropolis step for the parameters with mu and the states integrated
        ! out, then a draw of mu. See step_theta in sv_mcmc; the paper uses a
        ! Laplace approximation as its proposal.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: ystar(:), sgn(:)
        type(gsv_prior), intent(in) :: pr
        type(gsv_chain), intent(inout) :: ch
        real(dp) :: th(mth), prop(mth), l(mth,mth), e(mth), d(mth)
        real(dp) :: lp, lp_new, mh, mv, mh_new, mv_new, g, ratio
        type(gsv_params) :: q
        logical :: walk
        integer :: i, k
        k = ntheta(md)
        call to_theta(md, ch%p, th)
        q = ch%p
        call target(th, q, lp, mh, mv)
        call factor(ch%th_cov, k, l)
        walk = ch%adapting
        if (.not. walk) walk = runif(rng) < 0.5_dp
        e = 0.0_dp
        do i = 1, k
            e(i) = rnorm(rng)
        end do
        ratio = 0.0_dp
        if (walk) then
            prop = th + 1.7_dp/sqrt(real(k, dp))*matmul(l, e)
        else
            g = sqrt(1.5_dp)/sqrt(2.0_dp*rgamma(rng, 2.5_dp)/5.0_dp)
            prop = ch%th_mean + g*matmul(l, e)
            ratio = log_t5(th - ch%th_mean, l, k, 1.5_dp) - log_t5(prop - ch%th_mean, l, k, 1.5_dp)
        end if
        q = ch%p
        call target(prop, q, lp_new, mh_new, mv_new)
        ch%nth = ch%nth + 1
        if (log(runif(rng)) < lp_new - lp + ratio) then
            ch%nth_acc = ch%nth_acc + 1
            ch%p = q
            th = prop
            mh = mh_new
            mv = mv_new
        end if
        ch%p%mu = mh + sqrt(mv)*rnorm(rng)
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
        subroutine target(t, q, f, mh, mv)
            real(dp), intent(in) :: t(mth)
            type(gsv_params), intent(inout) :: q
            real(dp), intent(out) :: f, mh, mv
            real(dp) :: jac
            logical :: ok
            f = -huge(1.0_dp)
            mh = 0.0_dp
            mv = 1.0_dp
            call from_theta(md, t, q, jac, ok)
            if (.not. ok) return
            call gsv_kalman(md, q, ch%tab, ystar, sgn, ch%s, pr, .true., f, mh, mv, x=ch%x)
            f = f + log_prior(md, pr, q) + jac
        end subroutine target
    end subroutine step_theta

    pure subroutine factor(c, k, l)
        ! Cholesky factor, with a floor on the pivots.
        real(dp), intent(in) :: c(:,:)
        integer, intent(in) :: k
        real(dp), intent(out) :: l(:,:)
        integer :: i, j
        l = 0.0_dp
        do j = 1, k
            l(j,j) = sqrt(max(c(j,j) - sum(l(j,1:j-1)**2), 1.0e-8_dp))
            do i = j + 1, k
                l(i,j) = (c(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
            end do
        end do
    end subroutine factor

    pure real(dp) function log_t5(d, l, k, scale) result(f)
        ! Log density at d of a k-variate t(5) with scale matrix scale*l*l'.
        real(dp), intent(in) :: d(:), l(:,:), scale
        integer, intent(in) :: k
        real(dp) :: u(k)
        integer :: i
        f = log_gamma(0.5_dp*(5 + k)) - log_gamma(2.5_dp) - 0.5_dp*k*log(5.0_dp*acos(-1.0_dp)*scale)
        do i = 1, k
            u(i) = (d(i) - sum(l(i,1:i-1)*u(1:i-1)))/l(i,i)
            f = f - log(l(i,i))
        end do
        f = f - 0.5_dp*(5 + k)*log(1.0_dp + sum(u**2)/(5.0_dp*scale))
    end function log_t5

    subroutine draw_t(rng, md, y, pr, ch)
        ! nu by a random walk with lambda integrated out, then lambda exactly.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:)
        type(gsv_prior), intent(in) :: pr
        type(gsv_chain), intent(inout) :: ch
        real(dp) :: e(size(y)), v(size(y)), r(size(y)), new, d
        integer :: t
        ! z(t) ~ N(v, 1-r) is the case rho = sqrt(r) of log_dens_t_given_v
        call shock_mean(md, ch%p, ch%a, v, r)
        r = sqrt(r)
        where (r > 0.0_dp) v = v/r
        do t = 1, size(y)
            e(t) = y(t)
            if (md%mean == mean_const) e(t) = y(t) - ch%p%mean
            e(t) = e(t)*exp(-0.5_dp*(ch%p%mu + sum(ch%a(t,:))))
        end do
        new = ch%p%tail*exp(0.25_dp*rnorm(rng))
        ch%nnu = ch%nnu + 1
        if (new > 2.0_dp .and. new < 200.0_dp) then
            d = log_gam(new, pr%nu_a, pr%nu_b) - log_gam(ch%p%tail, pr%nu_a, pr%nu_b) &
                + log(new/ch%p%tail)
            do t = 1, size(y)
                d = d + log_dens_t_given_v(e(t), v(t), r(t), new) &
                    - log_dens_t_given_v(e(t), v(t), r(t), ch%p%tail)
            end do
            if (log(runif(rng)) < d) then
                ch%p%tail = new
                ch%nnu_acc = ch%nnu_acc + 1
            end if
        end if
        do t = 1, size(y)
            ch%lam(t) = draw_lambda(rng, e(t), v(t), r(t), ch%p%tail)
        end do
    end subroutine draw_t

    subroutine gsv_fit(rng, md, y, opt, pr, res, x)
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:)
        type(gsv_options), intent(in) :: opt
        type(gsv_prior), intent(in) :: pr
        type(gsv_result), intent(out) :: res
        real(dp), intent(in), optional :: x(:)      ! log(RV), if md%rv /= rv_none
        type(gsv_chain) :: ch
        real(dp) :: wt, wsum, wref
        integer :: i
        call gsv_init(ch, md, y, opt, x)
        ch%correct = .false.          ! find the right region first
        do i = 1, opt%nburn
            if (i > opt%nburn/3) ch%correct = opt%exact_mh
            call gsv_sweep(rng, md, y, opt, pr, ch)
        end do
        ch%adapting = .false.
        ch%nblk = 0; ch%nblk_acc = 0
        ch%nth = 0; ch%nth_acc = 0; ch%nmh = 0; ch%nmh_acc = 0; ch%nnu = 0; ch%nnu_acc = 0
        res%model = md
        allocate(res%draws(opt%nkeep, npar), res%logw(opt%nkeep), res%x_mean(size(y)), &
            res%a1_mean(size(y)))
        res%x_mean = 0.0_dp
        res%a1_mean = 0.0_dp
        wsum = 0.0_dp
        wref = 0.0_dp
        do i = 1, opt%nkeep
            call gsv_sweep(rng, md, y, opt, pr, ch)
            res%draws(i,:) = [ch%p%mu, ch%p%phi(1), ch%p%sigma(1), ch%p%rho(1), &
                ch%p%phi(2), ch%p%sigma(2), ch%p%rho(2), ch%p%tail, ch%p%mean, &
                ch%p%xi, ch%p%su]
            if (md%nc == 1) res%draws(i,5:7) = 0.0_dp
            res%logw(i) = merge(0.0_dp, ch%logw, opt%exact_mh)
            if (i == 1) wref = res%logw(1)
            wt = exp(min(res%logw(i) - wref, 600.0_dp))
            wsum = wsum + wt
            res%x_mean = res%x_mean + wt*(ch%p%mu + sum(ch%a, dim=2))
            res%a1_mean = res%a1_mean + wt*ch%a(:,1)
        end do
        res%x_mean = res%x_mean/wsum
        res%a1_mean = res%a1_mean/wsum
        res%accept_theta = real(ch%nth_acc, dp)/ch%nth
        if (ch%nblk > 0) res%accept_block = real(ch%nblk_acc, dp)/ch%nblk
        res%accept_mh = real(ch%nmh_acc, dp)/ch%nmh
        if (ch%nnu > 0) res%accept_nu = real(ch%nnu_acc, dp)/ch%nnu
    end subroutine gsv_fit

    ! ------------------------------------------------------------ filtering

    subroutine gsv_filter(rng, md, y, p, m, loglik, f, t0, x)
        ! Particle filter (section 2.5). f holds forecasts for days t0..size(y)
        ! made one day earlier, as sv_forecasts gives for the simpler models. The
        ! variances are those of the shocks, without the mean. With realized
        ! variances loglik is that of both series, but f has forecasts of y alone.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:)
        type(gsv_params), intent(in) :: p
        integer, intent(in) :: m
        real(dp), intent(out) :: loglik
        integer, intent(in), optional :: t0
        type(forecast), intent(out), optional :: f(:)    ! f(1) is day t0
        real(dp), intent(in), optional :: x(:)           ! log(RV), if md%rv /= rv_none
        real(dp) :: a(m,2), an(m,2), z(m), scl(m), w(m), h(m), e(2), rho(2), r2, kap
        real(dp) :: tvar, tcon, wmax, tot, c, d, u, lam, vt(horizons(nhor)), ph(2), s2, lo, hi
        integer :: t, i, j, k, l, nc, i0
        logical :: want
        real(dp) :: b, yt
        nc = md%nc
        if (md%rv /= rv_none .and. .not. present(x)) error stop "gsv_filter: needs realized variances"
        b = vol_mean(md, p)
        rho = 0.0_dp
        if (md%leverage) rho(1:nc) = p%rho(1:nc)
        r2 = sum(rho**2)
        kap = 0.5_dp
        if (r2 > 1.0e-8_dp) kap = (1.0_dp - sqrt(1.0_dp - r2))/r2
        tvar = 1.0_dp
        if (md%tail == tail_t) tvar = p%tail/(p%tail - 2.0_dp)
        tcon = 0.0_dp
        if (md%tail == tail_t) tcon = log_dens_t(0.0_dp, p%tail)
        i0 = size(y) + 1
        if (present(f)) i0 = t0
        a = 0.0_dp
        an = 0.0_dp
        z = 0.0_dp
        do j = 1, nc
            do i = 1, m
                a(i,j) = p%sigma(j)/sqrt(1.0_dp - p%phi(j)**2)*rnorm(rng)
            end do
        end do
        loglik = 0.0_dp
        do t = 1, size(y)
            yt = y(t)
            if (md%mean == mean_const) yt = y(t) - p%mean
            do i = 1, m
                if (t == 1) then
                    an(i,:) = a(i,:)
                else
                    ! innovations given z: mean rho*z, covariance I - rho*rho'
                    do j = 1, nc
                        e(j) = rnorm(rng)
                    end do
                    d = z(i) - kap*sum(rho(1:nc)*e(1:nc))
                    do j = 1, nc
                        an(i,j) = p%phi(j)*a(i,j) + p%sigma(j)*(e(j) + rho(j)*d)
                    end do
                end if
                h(i) = p%mu + sum(an(i,1:nc))
                scl(i) = exp(0.5_dp*h(i))
                if (md%tail == tail_ln) scl(i) = scl(i)*exp(-0.25_dp*p%tail &
                    + 0.5_dp*sqrt(p%tail)*rnorm(rng))
                d = yt/scl(i) - b
                if (md%tail == tail_t) then
                    w(i) = tcon - 0.5_dp*(p%tail + 1.0_dp)*log(1.0_dp + d*d/p%tail) - log(scl(i))
                else
                    w(i) = -0.5_dp*(log_2pi + d*d) - log(scl(i))
                end if
            end do
            want = t >= i0
            if (want) call forecasts(f(t-i0+1))
            wmax = maxval(w)
            if (want) f(t-i0+1)%logf = wmax + log(sum(exp(w - wmax))/m)
            if (md%rv /= rv_none) then
                ! scl holds exp(h/2), with g if there is one
                w = w - 0.5_dp*(log_2pi + ((x(t) - p%xi - 2.0_dp*log(scl))/p%su)**2) - log(p%su)
                wmax = maxval(w)
            end if
            w = exp(w - wmax)
            tot = sum(w)
            loglik = loglik + wmax + log(tot/m)
            c = w(1)
            j = 1
            u = runif(rng)
            do i = 1, m
                d = (i - 1 + u)*tot/m
                do while (c < d .and. j < m)
                    j = j + 1
                    c = c + w(j)
                end do
                a(i,:) = an(j,:)
                z(i) = yt/scl(j) - b
                if (md%tail == tail_t) then
                    lam = rinvgamma(rng, 0.5_dp*(p%tail + 1.0_dp), 0.5_dp*(p%tail + z(i)**2))
                    z(i) = z(i)/sqrt(lam)
                end if
            end do
        end do
    contains
        subroutine forecasts(o)
            type(forecast), intent(inout) :: o
            real(dp) :: ss(m)
            ph = 1.0_dp
            vt(1) = sum(exp(h))/m*tvar
            do k = 2, size(vt)
                ph = ph*p%phi
                s2 = 0.0_dp
                ss = 0.0_dp
                do l = 1, nc
                    s2 = s2 + p%sigma(l)**2*(1.0_dp - ph(l)**2)/(1.0_dp - p%phi(l)**2)
                    ss = ss + ph(l)*an(:,l)
                end do
                vt(k) = exp(p%mu + 0.5_dp*s2)*sum(exp(ss))/m*tvar
            end do
            do k = 1, nhor
                o%v(k) = sum(vt(1:horizons(k)))
            end do
            ! a t draw is a normal with random scale: simulate the scale once
            ss = scl
            if (md%tail == tail_t) then
                do k = 1, m
                    ss(k) = scl(k)*sqrt(0.5_dp*p%tail/rgamma(rng, 0.5_dp*p%tail))
                end do
            end if
            o%u = 0.5_dp*sum(erfc(-(yt/ss - b)/sqrt(2.0_dp)))/m
            do l = 1, nlev
                lo = -30.0_dp*sqrt(vt(1))
                hi = 0.0_dp
                do k = 1, 24
                    c = 0.5_dp*(lo + hi)
                    if (0.5_dp*sum(erfc(-(c/ss - b)/sqrt(2.0_dp)))/m < var_levels(l)) then
                        lo = c
                    else
                        hi = c
                    end if
                end do
                o%q(l) = c
                if (md%mean == mean_const) o%q(l) = c + p%mean
            end do
        end subroutine forecasts
    end subroutine gsv_filter

    subroutine gsv_marglik(rng, y, res, pr, ndraw, m, logml, se, ess, x)
        ! Marginal likelihood by importance sampling from a t(5) fitted to the
        ! draws. The particle filter's likelihood estimate is unbiased, so its
        ! noise adds to the standard error but causes no bias. ndraw points, m
        ! particles. The paper uses the method of Chib (1995).
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        type(gsv_result), intent(in) :: res
        type(gsv_prior), intent(in) :: pr
        integer, intent(in) :: ndraw, m
        real(dp), intent(out) :: logml, se      ! se of the log
        real(dp), intent(out) :: ess            ! effective number of points
        real(dp), intent(in), optional :: x(:)  ! log(RV): logml is then for both series
        real(dp) :: q(size(res%logw),mq), w(size(res%logw)), mean(mq), cov(mq,mq), l(mq,mq)
        real(dp) :: th1(mq), e(mq), lr(ndraw), ll, jac, g, th(mth), tr
        type(gsv_params) :: p
        logical :: ok
        integer :: i, j, k, n, nt, kb, kn, kx, ks
        n = size(res%logw)
        nt = ntheta(res%model)
        k = nt + 1
        if (res%model%mean /= mean_none) k = k + 1
        kb = k
        if (res%model%tail == tail_t) k = k + 1
        kn = k
        if (res%model%rv == rv_bias) k = k + 1
        kx = k
        if (res%model%rv /= rv_none) k = k + 1
        ks = k
        q = 0.0_dp
        do i = 1, n
            p = params_from(res%draws(i,:))
            call to_theta(res%model, p, th)
            q(i,1:nt) = th(1:nt)
            q(i,nt+1) = p%mu
            if (res%model%mean /= mean_none) q(i,kb) = p%mean
            if (res%model%tail == tail_t) q(i,kn) = log(p%tail)
            if (res%model%rv == rv_bias) q(i,kx) = p%xi
            if (res%model%rv /= rv_none) q(i,ks) = 2.0_dp*log(p%su)
        end do
        w = exp(res%logw - maxval(res%logw))
        w = w/sum(w)
        do j = 1, mq
            mean(j) = sum(w*q(:,j))
        end do
        do j = 1, mq
            do i = 1, mq
                cov(i,j) = sum(w*(q(:,i) - mean(i))*(q(:,j) - mean(j)))
            end do
        end do
        call factor(cov, k, l)
        tr = log_truncation(res%model, pr)
        do i = 1, ndraw
            e = 0.0_dp
            do j = 1, k
                e(j) = rnorm(rng)
            end do
            g = 1.0_dp/sqrt(2.0_dp*rgamma(rng, 2.5_dp)/5.0_dp)
            th1 = mean + g*matmul(l, e)
            lr(i) = -huge(1.0_dp)
            p = gsv_params()
            th = 0.0_dp
            th(1:nt) = th1(1:nt)
            p%mu = th1(nt+1)
            if (res%model%mean /= mean_none) p%mean = th1(kb)
            if (res%model%tail == tail_t) p%tail = exp(th1(kn))
            if (res%model%rv == rv_bias) p%xi = th1(kx)
            if (res%model%rv /= rv_none) p%su = exp(0.5_dp*th1(ks))
            call from_theta(res%model, th, p, jac, ok)
            if (res%model%tail == tail_t) then
                ok = ok .and. p%tail > 2.0_dp
                jac = jac + th1(kn)
            end if
            if (.not. ok) cycle
            call gsv_filter(rng, res%model, y, p, m, ll, x=x)
            lr(i) = ll + log_prior(res%model, pr, p) + tr + jac &
                - 0.5_dp*(log_2pi + log(pr%mu_var) + (p%mu - pr%mu_mean)**2/pr%mu_var) &
                - log_t5(th1(1:k) - mean(1:k), l, k, 1.0_dp)
            if (res%model%mean /= mean_none) lr(i) = lr(i) &
                - 0.5_dp*(log_2pi + log(pr%b_var) + (p%mean - pr%b_mean)**2/pr%b_var)
            if (res%model%rv == rv_bias) lr(i) = lr(i) &
                - 0.5_dp*(log_2pi + log(pr%xi_var) + (p%xi - pr%xi_mean)**2/pr%xi_var)
            ! the inverse gamma prior of su**2, times su**2 for its log
            if (res%model%rv /= rv_none) lr(i) = lr(i) + 0.5_dp*pr%su_dof*(log(0.5_dp*pr%su_ss) &
                - 2.0_dp*log(p%su)) - log_gamma(0.5_dp*pr%su_dof) - 0.5_dp*pr%su_ss/p%su**2
        end do
        g = maxval(lr)
        lr = exp(max(lr - g, -700.0_dp))
        logml = g + log(sum(lr)/ndraw)
        lr = lr/(sum(lr)/ndraw)
        se = sqrt(sum((lr - 1.0_dp)**2)/(real(ndraw, dp)*(ndraw - 1)))
        ess = real(ndraw, dp)**2/sum(lr**2)
    end subroutine gsv_marglik

end module sv_general
