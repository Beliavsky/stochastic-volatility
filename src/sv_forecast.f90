! One-day-ahead densities and multi-day variance forecasts of the SV models with
! known parameters, by particle filter.
module sv_forecast
    use kind_mod, only: dp
    use sv_rng,   only: rng_state, runif, rnorm, rgamma
    use sv_types, only: sv_params
    implicit none
    private
    public :: forecast, sv_forecasts, horizons, nhor, var_levels, nlev

    integer, parameter :: nhor = 3, horizons(nhor) = [1, 5, 20]
    integer, parameter :: nlev = 2
    real(dp), parameter :: var_levels(nlev) = [0.01_dp, 0.05_dp]

    type :: forecast
        ! Everything here for day t uses data up to day t-1, except that logf and
        ! u evaluate the predictive density and distribution at y(t).
        real(dp) :: logf = 0.0_dp, u = 0.0_dp
        real(dp) :: q(nlev) = 0.0_dp      ! quantiles at var_levels
        real(dp) :: v(nhor) = 0.0_dp      ! variance summed over days t..t+h-1
    end type forecast

contains

    subroutine sv_forecasts(rng, y, p, m, t0, f)
        ! Forecasts for days t0..size(y); the filter starts at y(1).
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        type(sv_params), intent(in) :: p
        integer, intent(in) :: m, t0
        type(forecast), intent(out) :: f(t0:)
        real(dp) :: x(m), xn(m), w(m), z(m), zn(m), loc(m), scl(m)
        real(dp) :: v, lam, d, wmax, tot, c, tvar, s2, ph, a, b, vt(horizons(nhor)), tail(m)
        integer :: t, i, j, k, l
        real(dp) :: r2
        r2 = p%rho**2
        tvar = 1.0_dp
        if (p%nu > 0.0_dp) tvar = p%nu/(p%nu - 2.0_dp)
        z = 0.0_dp
        do i = 1, m
            x(i) = p%mu + p%sigma/sqrt(1.0_dp - p%phi**2)*rnorm(rng)
        end do
        do t = 1, size(y)
            do i = 1, m
                v = rnorm(rng)
                if (p%next_day .and. t > 1) v = p%rho*z(i) + sqrt(1.0_dp - r2)*v
                xn(i) = p%mu + p%phi*(x(i) - p%mu) + p%sigma*v
                lam = 1.0_dp
                if (p%nu > 0.0_dp) lam = 0.5_dp*p%nu/rgamma(rng, 0.5_dp*p%nu)
                scl(i) = exp(0.5_dp*xn(i))*sqrt(lam)
                zn(i) = y(t)/scl(i)
                loc(i) = 0.0_dp
                tail(i) = 1.0_dp                 ! E[z**2 | v]
                if (.not. p%next_day) then
                    loc(i) = scl(i)*p%rho*v
                    scl(i) = scl(i)*sqrt(1.0_dp - r2)
                    tail(i) = 1.0_dp - r2 + r2*v*v
                end if
                d = (y(t) - loc(i))/scl(i)
                w(i) = -0.5_dp*d*d - log(scl(i))
            end do
            if (t >= t0) then
                ! second moments: exact given each particle's x(t)
                vt(1) = sum(exp(xn)*tail)/m*tvar
                ph = 1.0_dp
                do k = 2, size(vt)
                    ph = ph*p%phi
                    s2 = p%sigma**2*(1.0_dp - ph**2)/(1.0_dp - p%phi**2)
                    vt(k) = exp(p%mu + 0.5_dp*s2)*sum(exp(ph*(xn - p%mu)))/m*tvar
                    ! with same-day leverage the last shock also moves z
                    if (.not. p%next_day) vt(k) = vt(k)*(1.0_dp + r2*p%sigma**2)
                end do
                do k = 1, nhor
                    f(t)%v(k) = sum(vt(1:horizons(k)))
                end do
                f(t)%u = mixcdf(y(t))
                do l = 1, nlev
                    a = -30.0_dp*sqrt(vt(1))
                    b = 0.0_dp
                    do k = 1, 24
                        c = 0.5_dp*(a + b)
                        if (mixcdf(c) < var_levels(l)) then
                            a = c
                        else
                            b = c
                        end if
                    end do
                    f(t)%q(l) = c
                end do
            end if
            wmax = maxval(w)
            w = exp(w - wmax)
            tot = sum(w)
            if (t >= t0) f(t)%logf = wmax + log(tot/m) - 0.918938533204672742_dp
            ! systematic resampling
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
                z(i) = zn(j)
            end do
        end do
    contains
        real(dp) function mixcdf(q)
            real(dp), intent(in) :: q
            mixcdf = 0.5_dp*sum(erfc((loc - q)/(scl*sqrt(2.0_dp))))/m
        end function mixcdf
    end subroutine sv_forecasts

end module sv_forecast
