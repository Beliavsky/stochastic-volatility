! Conditional draws of the parameters given the log variances x.
!
! x(1) is always the stationary initial state; off(t) is the known part of
! the innovation of x(t), psi*z(t) with leverage and zero without.
! omega is the innovation variance given off, and sigma2 = omega + psi**2.
module sv_params_draw
    use kind_mod, only: dp
    use sv_rng,   only: rng_state, runif, rnorm, rgamma, rinvgamma
    use sv_types, only: sv_prior, log_prior_phi, mu_prior_prec, mu_prior_mean
    implicit none
    private
    public :: draw_sigma2, draw_phi, draw_mu, draw_psi_omega
    public :: draw_lambda, draw_nu_marginal, draw_nu_t, log_dens_t, log_dens_t_given_v

contains

    subroutine draw_sigma2(rng, x, mu, phi, prior, sigma2)
        ! KSC eq 4.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: x(:), mu, phi
        type(sv_prior), intent(in) :: prior
        real(dp), intent(out) :: sigma2
        real(dp) :: ss
        integer :: t, n
        n = size(x)
        ss = (x(1) - mu)**2*(1.0_dp - phi**2)
        do t = 2, n
            ss = ss + (x(t) - mu - phi*(x(t-1) - mu))**2
        end do
        sigma2 = rinvgamma(rng, 0.5_dp*(n + prior%sig_dof), 0.5_dp*(prior%sig_ss + ss))
    end subroutine draw_sigma2

    subroutine draw_phi(rng, x, off, mu, omega, sigma2, prior, phi, accepted, literal)
        ! KSC section 2.2: normal proposal from the regression, then a
        ! Metropolis step for the prior and the stationary initial state.
        ! literal omits the initial state, as JPR 2004 do.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: x(:), off(:), mu, omega, sigma2
        type(sv_prior), intent(in) :: prior
        real(dp), intent(inout) :: phi
        logical, intent(out) :: accepted
        logical, intent(in) :: literal
        real(dp) :: sxx, sxy, prop
        integer :: t
        sxx = 0.0_dp
        sxy = 0.0_dp
        do t = 2, size(x)
            sxx = sxx + (x(t-1) - mu)**2
            sxy = sxy + (x(t-1) - mu)*(x(t) - mu - off(t))
        end do
        prop = sxy/sxx + sqrt(omega/sxx)*rnorm(rng)
        accepted = .false.
        if (abs(prop) >= 1.0_dp) return
        if (log(runif(rng)) < g(prop) - g(phi)) then
            phi = prop
            accepted = .true.
        end if
    contains
        real(dp) function g(p)
            real(dp), intent(in) :: p
            real(dp) :: prec
            g = log_prior_phi(prior, p)
            prec = mu_prior_prec(prior, p)
            if (prec > 0.0_dp) g = g + 0.5_dp*log(prec) &
                - 0.5_dp*prec*(mu - mu_prior_mean(prior))**2
            if (.not. literal) g = g + 0.5_dp*log(1.0_dp - p**2) &
                - 0.5_dp*(x(1) - mu)**2*(1.0_dp - p**2)/sigma2
        end function g
    end subroutine draw_phi

    subroutine draw_mu(rng, x, off, phi, omega, sigma2, prior, mu)
        ! KSC eq 7, extended to a normal prior and to leverage.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: x(:), off(:), phi, omega, sigma2
        type(sv_prior), intent(in) :: prior
        real(dp), intent(out) :: mu
        real(dp) :: prec, num
        integer :: t, n
        n = size(x)
        num = 0.0_dp
        do t = 2, n
            num = num + x(t) - phi*x(t-1) - off(t)
        end do
        prec = mu_prior_prec(prior, phi)
        num = num*(1.0_dp - phi)/omega + (1.0_dp - phi**2)/sigma2*x(1) &
            + prec*mu_prior_mean(prior)
        prec = prec + (1.0_dp - phi**2)/sigma2 + (n - 1)*(1.0_dp - phi)**2/omega
        mu = num/prec + rnorm(rng)/sqrt(prec)
    end subroutine draw_mu

    subroutine draw_psi_omega(rng, x, z, mu, phi, prior, psi, omega, literal, log_psi0)
        ! JPR 2004 eq 13 with x(0:n), z(1:n): regression of the innovations of
        ! x on z. The default uses the exact conjugate posterior and a
        ! Metropolis step for x(0); literal uses eq 13 as printed.
        ! log_psi0 is the log conditional density of psi at zero with omega
        ! integrated out (it ignores the small x(0) term).
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: x(0:), z(:), mu, phi
        type(sv_prior), intent(in) :: prior
        real(dp), intent(inout) :: psi, omega
        logical, intent(in) :: literal
        real(dp), intent(out) :: log_psi0
        real(dp) :: a11, a12, a22, u, psi_hat, psi_til, dof, ss, om, ps, s_old, s_new, q
        integer :: t, n
        n = size(z)
        a11 = 0.0_dp
        a12 = 0.0_dp
        a22 = 0.0_dp
        do t = 1, n
            u = x(t) - mu - phi*(x(t-1) - mu)
            a11 = a11 + z(t)**2
            a12 = a12 + z(t)*u
            a22 = a22 + u**2
        end do
        psi_hat = a12/a11
        psi_til = a12/(a11 + prior%psi_p0)
        ss = prior%sig_ss + a22 - a12*psi_hat
        if (literal) then
            dof = prior%sig_dof + n - 1
        else
            dof = prior%sig_dof + n
            ss = ss + prior%psi_p0*a11/(prior%psi_p0 + a11)*psi_hat**2
        end if
        log_psi0 = log_t_dens(0.0_dp, dof, psi_til, sqrt(ss/(dof*(a11 + prior%psi_p0))))
        om = rinvgamma(rng, 0.5_dp*dof, 0.5_dp*ss)
        ps = psi_til + sqrt(om/(a11 + prior%psi_p0))*rnorm(rng)
        if (.not. literal) then
            s_old = omega + psi**2
            s_new = om + ps**2
            q = (x(0) - mu)**2*(1.0_dp - phi**2)
            if (log(runif(rng)) >= -0.5_dp*(log(s_new/s_old) + q/s_new - q/s_old)) return
        end if
        omega = om
        psi = ps
    end subroutine draw_psi_omega

    pure real(dp) function log_t_dens(x, dof, loc, scl) result(f)
        ! Log density of a location-scale Student t.
        real(dp), intent(in) :: x, dof, loc, scl
        f = log_gamma(0.5_dp*(dof + 1.0_dp)) - log_gamma(0.5_dp*dof) &
            - 0.5_dp*log(dof*acos(-1.0_dp)) - log(scl) &
            - 0.5_dp*(dof + 1.0_dp)*log(1.0_dp + ((x - loc)/scl)**2/dof)
    end function log_t_dens

    pure real(dp) function log_dens_t(e, nu) result(f)
        ! Log density of an ordinary t(nu) at e = y*exp(-x/2).
        real(dp), intent(in) :: e, nu
        f = log_t_dens(e, nu, 0.0_dp, 1.0_dp)
    end function log_dens_t

    real(dp) function draw_lambda(rng, e, v, rho, nu) result(lam)
        ! Exact draw of lambda given e = sqrt(lambda)*z, z|v ~ N(rho*v,1-rho**2).
        ! With s = lambda**(-1/2) the density is s**nu*exp(-a*s**2 + b*s). Its
        ! log has second derivative below -2a, so a normal with variance
        ! 1/(2a) at the mode dominates it. At rho = 0 this is JPR 2004 eq 6.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: e, v, rho, nu
        real(dp) :: a, b, s, m, r
        if (rho == 0.0_dp) then
            lam = rinvgamma(rng, 0.5_dp*(nu + 1.0_dp), 0.5_dp*(nu + e*e))
            return
        end if
        r = 1.0_dp - rho**2
        a = 0.5_dp*(nu + e*e/r)
        b = e*rho*v/r
        m = s_mode(a, b, nu)
        do
            s = m + rnorm(rng)/sqrt(2.0_dp*a)
            if (s <= 0.0_dp) cycle
            if (log(runif(rng)) < nu*log(s/m) - a*(s*s - m*m) + b*(s - m) &
                + a*(s - m)**2) exit
        end do
        lam = 1.0_dp/s**2
    end function draw_lambda

    pure real(dp) function s_mode(a, b, k) result(m)
        ! Mode of s**k*exp(-a*s**2 + b*s), avoiding cancellation when b < 0.
        real(dp), intent(in) :: a, b, k
        real(dp) :: d
        d = sqrt(b*b + 8.0_dp*a*k)
        if (b >= 0.0_dp) then
            m = (b + d)/(4.0_dp*a)
        else
            m = 2.0_dp*k/(d - b)
        end if
    end function s_mode

    pure real(dp) function log_dens_t_given_v(e, v, rho, nu) result(f)
        ! Log density of e = sqrt(lambda)*z given v with lambda integrated out,
        ! by the trapezoidal rule in log(s) around the mode.
        real(dp), intent(in) :: e, v, rho, nu
        real(dp) :: a, b, r, m, h, tot, s, fm
        integer :: k
        if (rho == 0.0_dp) then
            f = log_dens_t(e, nu)
            return
        end if
        r = 1.0_dp - rho**2
        a = 0.5_dp*(nu + e*e/r)
        b = e*rho*v/r
        m = s_mode(a, b, nu + 1.0_dp)
        h = 0.5_dp/sqrt(2.0_dp*a*m*m + nu + 1.0_dp)
        fm = -a*m*m + b*m
        tot = 0.0_dp
        do k = -20, 14
            s = m*exp(k*h)
            tot = tot + exp((nu + 1.0_dp)*k*h - a*s*s + b*s - fm)
        end do
        f = log(2.0_dp*h*tot) + fm + (nu + 1.0_dp)*log(m) &
            + 0.5_dp*nu*log(0.5_dp*nu) - log_gamma(0.5_dp*nu) &
            - 0.5_dp*log(2.0_dp*acos(-1.0_dp)*r) - 0.5_dp*(rho*v)**2/r
    end function log_dens_t_given_v

    subroutine draw_nu_t(rng, e, prior, nu)
        ! JPR 2004 eq 7: direct draw from the discrete posterior, lambda out.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: e(:)
        type(sv_prior), intent(in) :: prior
        real(dp), intent(out) :: nu
        real(dp) :: lp(prior%nu_min:prior%nu_max), u, c, e2(size(e))
        integer :: k
        e2 = e**2
        do k = prior%nu_min, prior%nu_max
            u = real(k, dp)
            lp(k) = size(e)*(log_gamma(0.5_dp*(u + 1.0_dp)) - log_gamma(0.5_dp*u) &
                - 0.5_dp*log(u)) - 0.5_dp*(u + 1.0_dp)*sum(log(1.0_dp + e2/u))
        end do
        lp = exp(lp - maxval(lp))
        u = runif(rng)*sum(lp)
        c = 0.0_dp
        do k = prior%nu_min, prior%nu_max
            c = c + lp(k)
            if (u <= c) exit
        end do
        nu = real(min(k, prior%nu_max), dp)
    end subroutine draw_nu_t

    subroutine draw_nu_marginal(rng, e, v, rho, prior, nu, accepted)
        ! Random-walk Metropolis for nu with lambda integrated out, given v.
        ! rho(t) is zero where e(t) has no correlated innovation in the sample.
        ! lambda must be redrawn exactly straight afterwards.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: e(:), v(:), rho(:)
        type(sv_prior), intent(in) :: prior
        real(dp), intent(inout) :: nu
        logical, intent(out) :: accepted
        real(dp) :: prop, d
        integer :: t, step
        accepted = .false.
        step = 1 + int(6.0_dp*runif(rng))
        if (runif(rng) < 0.5_dp) step = -step
        prop = nu + step
        if (prop < prior%nu_min .or. prop > prior%nu_max) return
        d = 0.0_dp
        do t = 1, size(e)
            d = d + log_dens_t_given_v(e(t), v(t), rho(t), prop) &
                - log_dens_t_given_v(e(t), v(t), rho(t), nu)
        end do
        if (log(runif(rng)) < d) then
            nu = prop
            accepted = .true.
        end if
    end subroutine draw_nu_marginal

end module sv_params_draw
