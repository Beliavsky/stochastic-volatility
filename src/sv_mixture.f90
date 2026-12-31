! KSC 1998 offset-mixture machinery for ystar = log(y**2 + c) = x + e, with
! e a normal mixture given the indicators s: the 7 components of KSC, or the
! 10 of Omori, Chib, Shephard and Nakajima (2007), which are closer to the
! log chi-square density and so give much more even weights.
!
! Next-day leverage follows Omori et al. Given s, exp(e/2) is replaced by its
! least-squares line exp(m/2)*(a + b*(e - m)), a = exp(v/8), b = a/2, so that
!   z(t) ~ gam(t) - kap(t)*x(t)
! and the transition x(t+1) = mu + phi*(x(t) - mu) + psi*z(t) + noise(omega)
! is linear in the states. psi = 0 gives the basic model.
module sv_mixture
    use kind_mod, only: dp
    use sv_rng,   only: rng_state, runif, rnorm
    use sv_types, only: sv_prior, mu_prior_prec, mu_prior_mean, log_prior_phi
    implicit none
    private
    public :: mixture, mix_ksc, mix_ocsn, mix_noncentral
    public :: leverage_terms, draw_indicators, draw_states, collapsed_loglik, log_post_theta

    type :: mixture
        real(dp), allocatable :: q(:), m(:), v(:)   ! weights, means, variances
    end type mixture

    ! KSC Table 4. The means already include the -1.2704 shift.
    real(dp), parameter :: mix_q(7) = [0.00730_dp, 0.10556_dp, 0.00002_dp, &
        0.04395_dp, 0.34001_dp, 0.24566_dp, 0.25750_dp]
    real(dp), parameter :: mix_m(7) = [-10.12999_dp, -3.97281_dp, -8.56686_dp, &
        2.77786_dp, 0.61942_dp, 1.79518_dp, -1.08819_dp] - 1.2704_dp
    real(dp), parameter :: mix_v(7) = [5.79596_dp, 2.61369_dp, 5.17950_dp, &
        0.16735_dp, 0.64009_dp, 0.34023_dp, 1.26261_dp]
    real(dp), parameter :: log_2pi = 1.837877066409345484_dp

contains

    pure function mix_ksc() result(tab)
        type(mixture) :: tab
        tab%q = mix_q
        tab%m = mix_m
        tab%v = mix_v
    end function mix_ksc

    pure function mix_ocsn() result(tab)
        type(mixture) :: tab
        tab%q = [0.00609_dp, 0.04775_dp, 0.13057_dp, 0.20674_dp, 0.22715_dp, &
            0.18842_dp, 0.12047_dp, 0.05591_dp, 0.01575_dp, 0.00115_dp]
        tab%m = [1.92677_dp, 1.34744_dp, 0.73504_dp, 0.02266_dp, -0.85173_dp, &
            -1.97278_dp, -3.46788_dp, -5.55246_dp, -8.68384_dp, -14.65000_dp]
        tab%v = [0.11265_dp, 0.17788_dp, 0.26768_dp, 0.40611_dp, 0.62699_dp, &
            0.98583_dp, 1.57469_dp, 2.54498_dp, 4.16591_dp, 7.33342_dp]
    end function mix_ocsn

    pure subroutine leverage_terms(tab, ystar, sgn, s, gam, kap)
        ! sgn is the sign of y.
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), sgn(:)
        integer, intent(in) :: s(:)
        real(dp), intent(out) :: gam(:), kap(:)
        real(dp) :: c(size(tab%q))
        integer :: t
        c = exp(0.5_dp*tab%m + 0.125_dp*tab%v)
        do t = 1, size(s)
            kap(t) = 0.5_dp*sgn(t)*c(s(t))
            gam(t) = sgn(t)*c(s(t)) + kap(t)*(ystar(t) - tab%m(s(t)))
        end do
    end subroutine leverage_terms

    subroutine draw_indicators(rng, tab, ystar, sgn, x, mu, phi, psi, omega, s, logk)
        ! s given (ystar, x), and logk = log k(ystar | x) with s summed out.
        ! With leverage (psi /= 0) the terms include the density of x(t+1).
        type(rng_state), intent(inout) :: rng
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), sgn(:), x(:), mu, phi, psi, omega
        integer, intent(out) :: s(:)
        real(dp), intent(out) :: logk
        real(dp), dimension(size(tab%q)) :: c, p, hiv, m, z
        real(dp) :: r, u, tot, d
        integer :: t, k, n
        n = size(x)
        c = log(tab%q) - 0.5_dp*log(tab%v)
        hiv = 0.5_dp/tab%v
        m = tab%m
        z = exp(0.5_dp*tab%m + 0.125_dp*tab%v)
        logk = -0.5_dp*log_2pi*n
        if (psi /= 0.0_dp) logk = logk - 0.5_dp*(n - 1)*(log_2pi + log(omega))
        do t = 1, n
            r = ystar(t) - x(t)
            p = c - hiv*(r - m)**2
            if (psi /= 0.0_dp .and. t < n) then
                d = x(t+1) - mu - phi*(x(t) - mu)
                p = p - 0.5_dp*(d - psi*sgn(t)*z*(1.0_dp + 0.5_dp*(r - m)))**2/omega
            end if
            tot = maxval(p)
            p = exp(p - tot)
            logk = logk + tot
            tot = sum(p)
            logk = logk + log(tot)
            u = runif(rng)*tot
            do k = 1, size(c) - 1
                u = u - p(k)
                if (u <= 0.0_dp) exit
            end do
            s(t) = k
        end do
    end subroutine draw_indicators

    subroutine draw_states(rng, tab, ystar, s, gam, kap, mu, phi, psi, omega, x)
        ! All of x at once: forward filter, backward sampling.
        type(rng_state), intent(inout) :: rng
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), gam(:), kap(:), mu, phi, psi, omega
        integer, intent(in) :: s(:)
        real(dp), intent(out) :: x(:)
        real(dp) :: af(size(x)), pf(size(x)), a, p, g, d, f
        integer :: t, n
        n = size(x)
        a = 0.0_dp                              ! x is held as a deviation from mu
        p = (omega + psi**2)/(1.0_dp - phi**2)
        do t = 1, n
            g = p/(p + tab%v(s(t)))
            af(t) = a + g*(ystar(t) - tab%m(s(t)) - mu - a)
            pf(t) = p*(1.0_dp - g)
            f = phi - psi*kap(t)
            a = f*af(t) + psi*(gam(t) - kap(t)*mu)
            p = f**2*pf(t) + omega
        end do
        d = af(n) + sqrt(pf(n))*rnorm(rng)
        x(n) = mu + d
        do t = n - 1, 1, -1
            f = phi - psi*kap(t)
            p = f**2*pf(t) + omega
            g = f*pf(t)/p
            d = af(t) + g*(d - f*af(t) - psi*(gam(t) - kap(t)*mu)) &
                + sqrt(pf(t)*omega/p)*rnorm(rng)
            x(t) = mu + d
        end do
    end subroutine draw_states

    subroutine collapsed_loglik(tab, ystar, s, gam, kap, phi, psi, omega, prior, loglik, &
                                mu_hat, mu_var)
        ! Augmented Kalman filter (KSC appendix eq 24): log density of ystar
        ! given s with x and mu integrated out, and the moments of mu | ystar, s.
        ! For a flat prior the constant is that of a unit density for mu.
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), gam(:), kap(:), phi, psi, omega
        integer, intent(in) :: s(:)
        type(sv_prior), intent(in) :: prior
        real(dp), intent(out) :: loglik, mu_hat, mu_var
        real(dp) :: a, b, p, f, k, v, va, prec, num, prec0, m0, ft
        integer :: t
        prec0 = mu_prior_prec(prior, phi)
        m0 = mu_prior_mean(prior)
        prec = prec0
        num = prec0*m0
        loglik = -0.5_dp*log_2pi*size(ystar)
        if (prec0 > 0.0_dp) then
            loglik = loglik + 0.5_dp*log(prec0) - 0.5_dp*prec0*m0**2
        else
            loglik = loglik + 0.5_dp*log_2pi
        end if
        a = 0.0_dp                    ! state filtered from ystar - m
        b = 0.0_dp                    ! minus the derivative of the state in mu
        p = (omega + psi**2)/(1.0_dp - phi**2)
        do t = 1, size(ystar)
            f = p + tab%v(s(t))
            v = ystar(t) - tab%m(s(t)) - a
            va = 1.0_dp - b
            loglik = loglik - 0.5_dp*(log(f) + v*v/f)
            prec = prec + va*va/f
            num = num + va*v/f
            k = p/f
            ft = phi - psi*kap(t)
            a = ft*(a + k*v) + psi*gam(t)
            b = ft*(b + k*va) + psi*kap(t)
            p = ft**2*p*(1.0_dp - k) + omega
        end do
        mu_hat = num/prec
        mu_var = 1.0_dp/prec
        loglik = loglik - 0.5_dp*log(prec) + 0.5_dp*num*mu_hat
    end subroutine collapsed_loglik

    subroutine log_post_theta(tab, ystar, s, gam, kap, th, prior, lp, mu_hat, mu_var)
        ! Log posterior density of th = (atanh(phi), log(omega)) given s, and
        ! with leverage a third element psi/sqrt(omega) ~ N(0, 1/psi_p0).
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), gam(:), kap(:), th(:)
        integer, intent(in) :: s(:)
        type(sv_prior), intent(in) :: prior
        real(dp), intent(out) :: lp, mu_hat, mu_var
        real(dp) :: phi, omega, psi
        phi = tanh(th(1))
        omega = exp(th(2))
        psi = 0.0_dp
        if (size(th) > 2) psi = th(3)*sqrt(omega)
        mu_hat = 0.0_dp
        mu_var = 1.0_dp
        lp = -huge(1.0_dp)
        if (1.0_dp - abs(phi) < 1.0e-9_dp .or. omega < 1.0e-12_dp .or. omega > 1.0e4_dp) return
        call collapsed_loglik(tab, ystar, s, gam, kap, phi, psi, omega, prior, lp, mu_hat, mu_var)
        ! priors plus the Jacobians (1-phi**2) and omega
        lp = lp + log_prior_phi(prior, phi) + log(1.0_dp - phi**2) &
            - 0.5_dp*prior%sig_dof*th(2) - 0.5_dp*prior%sig_ss/omega
        if (size(th) > 2) lp = lp - 0.5_dp*prior%psi_p0*th(3)**2
    end subroutine log_post_theta

    pure function mix_noncentral(beta, jmax) result(tab)
        ! Normal mixture for log((beta + e)**2), e ~ N(0,1), the log of a
        ! noncentral chi-square: Hiraki, Chib and Omori (2024), eq 9-10. Terms
        ! 0..jmax (default 2) of the series in beta**2, each times mix_ocsn.
        real(dp), intent(in) :: beta
        integer, intent(in), optional :: jmax
        type(mixture) :: tab, base
        integer :: i, j, k, jm, n
        jm = 2
        if (present(jmax)) jm = jmax
        base = mix_ocsn()
        n = size(base%q)
        allocate(tab%q(n*(jm+1)), tab%m(n*(jm+1)), tab%v(n*(jm+1)))
        do j = 0, jm
            do i = 1, n
                k = i + n*j
                tab%m(k) = base%m(i) + j*base%v(i)
                tab%v(k) = base%v(i)
                tab%q(k) = base%q(i)*(0.25_dp*beta**2)**j*exp(j*base%m(i) + 0.5_dp*j*j*base%v(i) &
                    + log_gamma(0.5_dp) - log_gamma(j + 1.0_dp) - log_gamma(j + 0.5_dp))
            end do
        end do
        tab%q = max(tab%q/sum(tab%q), tiny(1.0_dp))
    end function mix_noncentral

end module sv_mixture
