! Filtering and likelihood evaluation with known parameters.
module sv_filter
    use kind_mod,       only: dp
    use sv_rng,         only: rng_state, runif, rnorm, rgamma
    use sv_types,       only: sv_params
    use sv_single,      only: tangent_point
    use sv_params_draw, only: log_dens_t, log_dens_t_given_v
    implicit none
    private
    public :: particle_filter, grid_loglik

    real(dp), parameter :: half_log_2pi = 0.918938533204672742_dp

contains

    subroutine particle_filter(rng, y, p, m, loglik, vol, u, u2, ksc_update)
        ! Particle filter with m particles.
        !   loglik   sum of log one-step-ahead densities (KSC eq 17)
        !   vol(t)   E[exp(x_t/2) | y_1..y_t]
        !   u(t)     Pr(Y_t <= y_t | past);   u2(t)  Pr(Y_t**2 <= y_t**2 | past), eq 16
        ! ksc_update (basic model only) uses the accept/reject update of KSC
        ! section 4.1; otherwise particles are resampled systematically.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        type(sv_params), intent(in) :: p
        integer, intent(in) :: m
        real(dp), intent(out) :: loglik
        real(dp), intent(out) :: vol(:), u(:), u2(:)
        logical, intent(in), optional :: ksc_update
        real(dp) :: x(m), xn(m), w(m), v, lam, loc, scl, wmax, tot, c, hb, eh, d
        integer :: t, i, j
        logical :: ksc
        ksc = .false.
        if (present(ksc_update)) ksc = ksc_update
        if (ksc .and. (p%rho /= 0.0_dp .or. p%nu > 0.0_dp)) &
            error stop "particle_filter: KSC update is for the basic model"
        do i = 1, m
            x(i) = p%mu + p%sigma/sqrt(1.0_dp - p%phi**2)*rnorm(rng)
        end do
        loglik = 0.0_dp
        do t = 1, size(y)
            u(t) = 0.0_dp
            u2(t) = 0.0_dp
            do i = 1, m
                v = rnorm(rng)
                xn(i) = p%mu + p%phi*(x(i) - p%mu) + p%sigma*v
                lam = 1.0_dp
                if (p%nu > 0.0_dp) lam = 0.5_dp*p%nu/rgamma(rng, 0.5_dp*p%nu)
                scl = exp(0.5_dp*xn(i))*sqrt(lam)
                loc = scl*p%rho*v
                scl = scl*sqrt(1.0_dp - p%rho**2)
                d = (y(t) - loc)/scl
                w(i) = -0.5_dp*d*d - log(scl)
                u(t) = u(t) + cdf(d)
                u2(t) = u2(t) + cdf((abs(y(t)) - loc)/scl) - cdf((-abs(y(t)) - loc)/scl)
            end do
            u(t) = u(t)/m
            u2(t) = u2(t)/m
            wmax = maxval(w)
            w = exp(w - wmax)
            tot = sum(w)
            loglik = loglik + wmax + log(tot/m) - half_log_2pi
            if (ksc) then
                xn = p%mu + p%phi*(x - p%mu)
                ! KSC expand at the mean of xn; see tangent_point for why not
                hb = sum(xn)/m
                hb = tangent_point(hb, p%sigma**2 + sum((xn - hb)**2)/m, y(t)**2)
                eh = exp(-hb)
                d = 0.5_dp*p%sigma**2*(y(t)**2*eh - 1.0_dp)
                w = ((xn + d)**2 - xn**2)/(2.0_dp*p%sigma**2)
                w = exp(w - maxval(w))
                do i = 2, m
                    w(i) = w(i) + w(i-1)
                end do
                do i = 1, m
                    do
                        j = locate(w, runif(rng)*w(m))
                        x(i) = xn(j) + d + p%sigma*rnorm(rng)
                        if (log(runif(rng)) <= -0.5_dp*y(t)**2* &
                            (exp(-x(i)) - eh*(1.0_dp + hb - x(i)))) exit
                    end do
                end do
                vol(t) = sum(exp(0.5_dp*x))/m
            else
                vol(t) = sum(w*exp(0.5_dp*xn))/tot
                c = w(1)
                j = 1
                v = runif(rng)
                do i = 1, m
                    d = (i - 1 + v)*tot/m
                    do while (c < d .and. j < m)
                        j = j + 1
                        c = c + w(j)
                    end do
                    x(i) = xn(j)
                end do
            end if
        end do
    end subroutine particle_filter

    pure real(dp) function cdf(z)
        real(dp), intent(in) :: z
        cdf = 0.5_dp*erfc(-z/sqrt(2.0_dp))
    end function cdf

    pure integer function locate(c, u) result(j)
        ! Smallest j with c(j) >= u, c increasing.
        real(dp), intent(in) :: c(:), u
        integer :: lo, hi, mid
        lo = 1
        hi = size(c)
        do while (lo < hi)
            mid = (lo + hi)/2
            if (c(mid) >= u) then
                hi = mid
            else
                lo = mid + 1
            end if
        end do
        j = lo
    end function locate

    subroutine grid_loglik(y, p, loglik, vol, pts_per_sigma)
        ! Log-likelihood by numerical integration over x on an even grid: no
        ! simulation noise. Transitions beyond 8 sigma are dropped.
        real(dp), intent(in) :: y(:)
        type(sv_params), intent(in) :: p
        real(dp), intent(out) :: loglik
        real(dp), intent(out), optional :: vol(:)       ! filtered E[exp(x/2)]
        real(dp), intent(in), optional :: pts_per_sigma ! default 2.5
        real(dp), allocatable :: x(:), f(:), g(:), eh(:), ld(:)
        real(dp) :: h, sd, half, ctr, r, v, e, tot, wmax, dens
        integer :: ng, i, j, t, j1, j2
        h = p%sigma/2.5_dp
        if (present(pts_per_sigma)) h = p%sigma/pts_per_sigma
        sd = p%sigma/sqrt(1.0_dp - p%phi**2)
        half = 7.0_dp*sd + 2.0_dp*p%sigma
        ng = 2*ceiling(half/h) + 1
        allocate(x(ng), f(ng), g(ng), eh(ng), ld(ng))
        x = [(p%mu + (i - (ng + 1)/2)*h, i = 1, ng)]
        eh = exp(-0.5_dp*x)
        f = exp(-0.5_dp*((x - p%mu)/sd)**2)
        f = f/sum(f)
        r = 1.0_dp - p%rho**2
        loglik = 0.0_dp
        do t = 1, size(y)
            if (p%rho == 0.0_dp) then
                do j = 1, ng
                    e = y(t)*eh(j)
                    if (p%nu > 0.0_dp) then
                        ld(j) = log_dens_t(e, p%nu) - 0.5_dp*x(j)
                    else
                        ld(j) = -0.5_dp*e*e - half_log_2pi - 0.5_dp*x(j)
                    end if
                end do
                wmax = maxval(ld)
                ld = exp(ld - wmax)
            else
                wmax = 0.0_dp
            end if
            g = 0.0_dp
            do i = 1, ng
                if (f(i) < 1.0e-18_dp) cycle
                ctr = p%mu + p%phi*(x(i) - p%mu)
                j1 = max(1, ceiling((ctr - 8.0_dp*p%sigma - x(1))/h) + 1)
                j2 = min(ng, floor((ctr + 8.0_dp*p%sigma - x(1))/h) + 1)
                do j = j1, j2
                    v = (x(j) - ctr)/p%sigma
                    dens = f(i)*exp(-0.5_dp*v*v)
                    if (p%rho /= 0.0_dp) then
                        e = y(t)*eh(j)
                        if (p%nu > 0.0_dp) then
                            dens = dens*exp(log_dens_t_given_v(e, v, p%rho, p%nu) - 0.5_dp*x(j))
                        else
                            dens = dens*exp(-0.5_dp*(e - p%rho*v)**2/r - half_log_2pi &
                                - 0.5_dp*x(j))/sqrt(r)
                        end if
                    end if
                    g(j) = g(j) + dens
                end do
            end do
            if (p%rho == 0.0_dp) g = g*ld
            g = g*h/p%sigma*exp(-half_log_2pi)
            tot = sum(g)
            loglik = loglik + log(tot) + wmax
            f = g/tot
            if (present(vol)) vol(t) = sum(f/eh)
        end do
    end subroutine grid_loglik

end module sv_filter
