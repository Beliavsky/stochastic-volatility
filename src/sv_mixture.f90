! KSC 1998 offset-mixture machinery for ystar = log(y**2 + c) = x + e, with
! e a normal mixture given the indicators s: the 7 components of KSC, or the
! 10 of Omori, Chib, Shephard and Nakajima (2007), which are closer to the
! log chi-square density and so give much more even weights.
module sv_mixture
    use kind_mod, only: dp
    use sv_rng,   only: rng_state, runif, rnorm
    use sv_types, only: sv_prior, mu_prior_prec, mu_prior_mean, log_prior_phi
    implicit none
    private
    public :: mixture, mix_ksc, mix_ocsn
    public :: draw_indicators, draw_states, collapsed_loglik, log_post_theta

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

    subroutine draw_indicators(rng, tab, ystar, x, s, logk)
        ! s given (ystar, x), and logk = log k(ystar | x) with s summed out.
        type(rng_state), intent(inout) :: rng
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), x(:)
        integer, intent(out) :: s(:)
        real(dp), intent(out) :: logk
        real(dp), dimension(size(tab%q)) :: c, p, hiv, m
        real(dp) :: r, u, tot
        integer :: t, k
        c = tab%q/sqrt(tab%v)
        hiv = 0.5_dp/tab%v
        m = tab%m
        logk = -0.5_dp*log_2pi*size(x)
        do t = 1, size(x)
            r = ystar(t) - x(t)
            p = c*exp(-hiv*(r - m)**2)
            tot = sum(p)
            if (tot <= tiny(1.0_dp)) then   ! far left tail
                p = log(c) - hiv*(r - m)**2
                tot = maxval(p)
                p = exp(p - tot)
                logk = logk + tot
                tot = sum(p)
            end if
            logk = logk + log(tot)
            u = runif(rng)*tot
            do k = 1, size(c) - 1
                u = u - p(k)
                if (u <= 0.0_dp) exit
            end do
            s(t) = k
        end do
    end subroutine draw_indicators

    subroutine draw_states(rng, tab, ystar, s, mu, phi, sigma2, x)
        ! All of x at once: forward filter, backward sampling.
        type(rng_state), intent(inout) :: rng
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), mu, phi, sigma2
        integer, intent(in) :: s(:)
        real(dp), intent(out) :: x(:)
        real(dp) :: af(size(x)), pf(size(x)), a, p, g, d
        integer :: t, n
        n = size(x)
        a = 0.0_dp                              ! x is held as a deviation from mu
        p = sigma2/(1.0_dp - phi**2)
        do t = 1, n
            g = p/(p + tab%v(s(t)))
            af(t) = a + g*(ystar(t) - tab%m(s(t)) - mu - a)
            pf(t) = p*(1.0_dp - g)
            a = phi*af(t)
            p = phi**2*pf(t) + sigma2
        end do
        d = af(n) + sqrt(pf(n))*rnorm(rng)
        x(n) = mu + d
        do t = n - 1, 1, -1
            g = phi*pf(t)/(phi**2*pf(t) + sigma2)
            d = af(t) + g*(d - phi*af(t)) + sqrt(pf(t)*sigma2/(phi**2*pf(t) + sigma2))*rnorm(rng)
            x(t) = mu + d
        end do
    end subroutine draw_states

    subroutine collapsed_loglik(tab, ystar, s, phi, sigma2, prior, loglik, mu_hat, mu_var)
        ! Augmented Kalman filter (KSC appendix eq 24): log density of ystar
        ! given s with x and mu integrated out, and the moments of mu | ystar, s.
        ! For a flat prior the constant is that of a unit density for mu.
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), phi, sigma2
        integer, intent(in) :: s(:)
        type(sv_prior), intent(in) :: prior
        real(dp), intent(out) :: loglik, mu_hat, mu_var
        real(dp) :: a, b, p, f, k, v, va, prec, num, prec0, m0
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
        b = 0.0_dp                    ! state filtered from a column of ones
        p = sigma2/(1.0_dp - phi**2)
        do t = 1, size(ystar)
            f = p + tab%v(s(t))
            v = ystar(t) - tab%m(s(t)) - a
            va = 1.0_dp - b
            loglik = loglik - 0.5_dp*(log(f) + v*v/f)
            prec = prec + va*va/f
            num = num + va*v/f
            k = p/f
            a = phi*(a + k*v)
            b = phi*(b + k*va)
            p = phi**2*p*(1.0_dp - k) + sigma2
        end do
        mu_hat = num/prec
        mu_var = 1.0_dp/prec
        loglik = loglik - 0.5_dp*log(prec) + 0.5_dp*num*mu_hat
    end subroutine collapsed_loglik

    subroutine log_post_theta(tab, ystar, s, th, prior, lp, mu_hat, mu_var)
        ! Log posterior density of th = (atanh(phi), log(sigma2)) given s.
        type(mixture), intent(in) :: tab
        real(dp), intent(in) :: ystar(:), th(2)
        integer, intent(in) :: s(:)
        type(sv_prior), intent(in) :: prior
        real(dp), intent(out) :: lp, mu_hat, mu_var
        real(dp) :: phi, sigma2
        phi = tanh(th(1))
        sigma2 = exp(th(2))
        mu_hat = 0.0_dp
        mu_var = 1.0_dp
        lp = -huge(1.0_dp)
        if (1.0_dp - abs(phi) < 1.0e-9_dp .or. sigma2 < 1.0e-12_dp .or. sigma2 > 1.0e4_dp) return
        call collapsed_loglik(tab, ystar, s, phi, sigma2, prior, lp, mu_hat, mu_var)
        ! priors plus the Jacobians (1-phi**2) and sigma2
        lp = lp + log_prior_phi(prior, phi) + log(1.0_dp - phi**2) &
            - 0.5_dp*prior%sig_dof*th(2) - 0.5_dp*prior%sig_ss/sigma2
    end subroutine log_post_theta

end module sv_mixture
