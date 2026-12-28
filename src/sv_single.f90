! One-at-a-time draws of the log variances.
module sv_single
    use kind_mod, only: dp
    use sv_rng,   only: rng_state, runif, rnorm, rgamma
    implicit none
    private
    public :: sweep_ksc, sweep_jpr, sweep_jpr_next, tangent_point

contains

    subroutine sweep_ksc(rng, w, mu, phi, sigma2, x, ntry)
        ! KSC 1998 eq 3: exact accept/reject draws. x(1) is stationary and
        ! w(t) = y(t)/sqrt(lambda(t)). ntry accumulates the proposals made.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: w(:), mu, phi, sigma2
        real(dp), intent(inout) :: x(:)
        integer, intent(inout) :: ntry
        real(dp) :: hs, hb, v2, mt, prop, y2, eh
        integer :: t, n
        n = size(x)
        do t = 1, n
            if (t == 1) then
                hs = mu + phi*(x(2) - mu)
                v2 = sigma2
            else if (t == n) then
                hs = mu + phi*(x(n-1) - mu)
                v2 = sigma2
            else
                hs = mu + phi*(x(t-1) - mu + x(t+1) - mu)/(1.0_dp + phi**2)
                v2 = sigma2/(1.0_dp + phi**2)
            end if
            y2 = w(t)**2
            hb = tangent_point(hs, v2, y2)
            eh = exp(-hb)
            mt = hs + 0.5_dp*v2*(y2*eh - 1.0_dp)
            do
                ntry = ntry + 1
                prop = mt + sqrt(v2)*rnorm(rng)
                ! log(f*/g*) = -y2/2*(exp(-x) - exp(-hb)*(1 + hb - x))
                if (log(runif(rng)) <= -0.5_dp*y2*(exp(-prop) - eh*(1.0_dp + hb - prop))) exit
            end do
            x(t) = prop
        end do
    end subroutine sweep_ksc

    pure real(dp) function tangent_point(hs, v2, y2) result(hb)
        ! Point at which exp(-x) is bounded by its tangent. KSC use the prior
        ! mean hs, but then the acceptance rate collapses after a large return.
        ! Any point gives an exact sampler; this one solves
        !   hb = hs + v2/2*(y2*exp(-hb) - 1),
        ! which centres the proposal on the tangent point.
        real(dp), intent(in) :: hs, v2, y2
        real(dp) :: a, g
        integer :: k
        hb = hs
        a = 0.5_dp*v2*y2*exp(-hs)
        if (a < 0.02_dp) return
        hb = hs + log(1.0_dp + a) - 0.5_dp*v2
        do k = 1, 3
            g = 0.5_dp*v2*y2*exp(-hb)
            hb = hb - (hb - hs + 0.5_dp*v2 - g)/(1.0_dp + g)
        end do
    end function tangent_point

    subroutine sweep_jpr(rng, w, mu, phi, psi, omega, x, ntry, nrep)
        ! JPR accept/reject Metropolis: the 1994 sampler when psi = 0, else
        ! 2004 eqs 14-17. x(0) is the stationary initial state.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: w(:), mu, phi, psi, omega
        real(dp), intent(inout) :: x(0:)
        integer, intent(inout) :: ntry, nrep
        real(dp) :: m, s2, prec, z, cross
        integer :: t, n
        n = size(w)

        ! x(0) given x(1) and z(1)
        z = w(1)*exp(-0.5_dp*x(1))
        prec = (1.0_dp - phi**2)/(omega + psi**2) + phi**2/omega
        x(0) = mu + phi*(x(1) - mu - psi*z)/(omega*prec) + rnorm(rng)/sqrt(prec)

        do t = 1, n
            if (t < n) then
                z = w(t+1)*exp(-0.5_dp*x(t+1))
                m = mu + phi*(x(t-1) - mu + x(t+1) - mu - psi*z)/(1.0_dp + phi**2)
                s2 = omega/(1.0_dp + phi**2)
            else
                m = mu + phi*(x(t-1) - mu)
                s2 = omega
            end if
            cross = psi*w(t)/omega
            call draw_site(rng, m, s2, 0.5_dp*w(t)**2*(1.0_dp + psi**2/omega), &
                -cross*(mu + phi*(x(t-1) - mu)), cross, x(t), ntry, nrep)
        end do
    end subroutine sweep_jpr

    subroutine sweep_jpr_next(rng, w, mu, phi, psi, omega, x, ntry, nrep)
        ! The same method for next-day leverage,
        !   x(t+1) = mu + phi*(x(t) - mu) + psi*z(t) + sqrt(omega)*noise,
        ! with x(1) stationary and z(t) = w(t)*exp(-x(t)/2).
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: w(:), mu, phi, psi, omega
        real(dp), intent(inout) :: x(:)
        integer, intent(inout) :: ntry, nrep
        real(dp) :: prec, num, q2, g0, g1
        integer :: t, n
        n = size(w)
        do t = 1, n
            if (t == 1) then
                prec = (1.0_dp - phi**2)/(omega + psi**2)
                num = 0.0_dp
            else
                prec = 1.0_dp/omega
                num = (phi*(x(t-1) - mu) + psi*w(t-1)*exp(-0.5_dp*x(t-1)))/omega
            end if
            q2 = 0.5_dp*w(t)**2
            g0 = 0.0_dp
            g1 = 0.0_dp
            if (t < n) then
                prec = prec + phi**2/omega
                num = num + phi*(x(t+1) - mu)/omega
                q2 = q2*(1.0_dp + psi**2/omega)
                g0 = psi*w(t)/omega*(x(t+1) - mu + phi*mu)
                g1 = -phi*psi*w(t)/omega
            end if
            call draw_site(rng, mu + num/prec, 1.0_dp/prec, q2, g0, g1, x(t), ntry, nrep)
        end do
    end subroutine sweep_jpr_next

    subroutine draw_site(rng, m, s2, q2, g0, g1, x, ntry, nrep)
        ! Accept/reject Metropolis update of x with log density
        !   -x/2 - q2*exp(-x) - (x-m)**2/(2*s2) + (g0 + g1*x)*exp(-x/2),
        ! using an inverse-gamma blanket for h = exp(x).
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: m, s2, q2, g0, g1
        real(dp), intent(inout) :: x
        integer, intent(inout) :: ntry, nrep
        real(dp) :: a, shp, rate, hm, h1, h2, rt, xm, logc, xp, r_new, r_old
        logical :: cross
        cross = g0 /= 0.0_dp .or. g1 /= 0.0_dp
        ! inverse gamma matching the mean and variance of the log-normal part
        a = 2.0_dp + 1.0_dp/(exp(s2) - 1.0_dp)
        shp = a + 0.5_dp
        rate = (a - 1.0_dp)*exp(m + 0.5_dp*s2) + q2
        if (cross) then
            ! the last term is replaced by a linear function of 1/h near the mode
            hm = rate/(shp + 1.0_dp)
            h1 = hm*(1.0_dp - 0.5_dp/sqrt(shp))
            h2 = hm*(1.0_dp + 0.5_dp/sqrt(shp))
            rt = rate - ((g0 + g1*log(h1))/sqrt(h1) - (g0 + g1*log(h2))/sqrt(h2)) &
                /(1.0_dp/h1 - 1.0_dp/h2)
            if (rt > 0.1_dp*rate) rate = rt
        end if
        ! c = 1.1*p/q at the mode of q (JPR 2004)
        xm = log(rate/(shp + 1.0_dp))
        logc = log_pq(xm) + log(1.1_dp)
        do
            ntry = ntry + 1
            xp = log(rate/rgamma(rng, shp))
            r_new = log_pq(xp) - logc
            if (log(runif(rng)) < r_new) exit
        end do
        r_old = log_pq(x) - logc
        ! f = min(p, c*q), so p/f = max(1, p/(c*q))
        if (r_old > 0.0_dp) then
            if (log(runif(rng)) >= max(0.0_dp, r_new) - r_old) then
                nrep = nrep + 1
                return
            end if
        end if
        x = xp
    contains
        pure real(dp) function log_pq(xx) result(f)
            ! Log of target over blanket, as densities of h, up to a constant.
            real(dp), intent(in) :: xx
            f = (shp - 0.5_dp)*xx + (rate - q2)*exp(-xx) - 0.5_dp*(xx - m)**2/s2
            if (cross) f = f + (g0 + g1*xx)*exp(-0.5_dp*xx)
        end function log_pq
    end subroutine draw_site

end module sv_single
