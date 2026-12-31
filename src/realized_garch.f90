! The log-linear realized GARCH(1,1) of Hansen, Huang and Shek (2012), the
! benchmark that sees the same realized variances as the SV models:
!
!   y_t = sqrt(h_t)*z_t
!   log h_t = omega + beta*log h_{t-1} + gamma*x_{t-1},     x = log(RV)
!   x_t = xi + phi*log h_t + tau1*z_t + tau2*(z_t**2 - 1) + u_t,  u_t ~ N(0, su**2)
!
! z has mean zero and unit variance: normal, t, or skewed t as in garch_family.
! Maximum likelihood for both series. Not thread-safe: the data are module
! variables.
module realized_garch
    use kind_mod,     only: dp
    use bfgs_mod,     only: bfgs_minimize_fd
    use garch_family, only: std_logpdf
    implicit none
    private
    public :: rgfit, rg_fit, rg_logvar, rg_loglik, rg_variances_ahead

    type :: rgfit
        real(dp) :: omega = 0.0_dp, beta = 0.0_dp, gamma = 0.0_dp
        real(dp) :: xi = 0.0_dp, phi = 1.0_dp, tau1 = 0.0_dp, tau2 = 0.0_dp, su = 1.0_dp
        real(dp) :: nu = 0.0_dp                 ! 0 means normal errors
        real(dp) :: skew = 1.0_dp               ! below 1 is a longer left tail
        real(dp) :: lh1 = 0.0_dp                ! log h on the first day
        real(dp) :: loglik = 0.0_dp, loglik_y = 0.0_dp      ! both series, returns only
        logical :: converged = .false.
    end type rgfit

    real(dp), allocatable :: yy(:), xx(:)
    real(dp) :: xbar = 0.0_dp

contains

    subroutine rg_fit(y, x, tdist, skew, f)
        real(dp), intent(in) :: y(:), x(:)      ! demeaned percentage returns, log(RV)
        logical, intent(in) :: tdist, skew      ! skew needs tdist
        type(rgfit), intent(out) :: f
        real(dp), parameter :: per0(3) = [0.95_dp, 0.90_dp, 0.98_dp], g0(3) = [0.4_dp, 0.25_dp, 0.6_dp]
        real(dp) :: p(10), fo, best, ly
        type(rgfit) :: g
        integer :: k, n, np, it
        logical :: conv
        if (skew .and. .not. tdist) error stop "rg_fit: skewed errors need tdist"
        n = size(y)
        yy = y
        xx = x
        xbar = sum(x)/n
        np = 8
        if (tdist) np = 9
        if (skew) np = 10
        best = huge(1.0_dp)
        do k = 1, 3
            p = [log(sum(y**2)/n), log(per0(k)/(1.0_dp - per0(k))), g0(k), 1.0_dp, -0.1_dp, &
                0.1_dp, log(0.4_dp), xbar - log(sum(y**2)/n), log(8.0_dp/90.0_dp), 0.0_dp]
            call bfgs_minimize_fd(obj, p(1:8), 8, 500, 1.0e-5_dp, fo, it, conv)
            if (np > 8) call bfgs_minimize_fd(obj, p(1:np), np, 500, 1.0e-5_dp, fo, it, conv)
            if (fo < best) then
                best = fo
                g = unpack_p(p(1:np))
                g%converged = conv
            end if
        end do
        g%loglik = rg_loglik(y, x, g, ly)
        g%loglik_y = ly
        f = g
    end subroutine rg_fit

    pure function unpack_p(p) result(f)
        ! p: mean of log h, logit of the persistence beta + phi*gamma, gamma, phi,
        ! tau1, tau2, log su, and the difference between the means of x and log h.
        real(dp), intent(in) :: p(:)
        type(rgfit) :: f
        real(dp) :: per
        per = 1.0_dp/(1.0_dp + exp(-p(2)))
        f%gamma = p(3)
        f%phi = p(4)
        f%beta = per - f%phi*f%gamma
        f%tau1 = p(5)
        f%tau2 = p(6)
        f%su = exp(p(7))
        f%xi = p(1) + p(8) - f%phi*p(1)
        f%omega = p(1)*(1.0_dp - f%beta) - f%gamma*(p(1) + p(8))
        f%lh1 = p(1)
        if (size(p) > 8) f%nu = 2.0_dp + 98.0_dp/(1.0_dp + exp(-p(9)))
        if (size(p) > 9) f%skew = exp(p(10))
    end function unpack_p

    subroutine obj(p, np, f)
        integer, intent(in) :: np
        real(dp), intent(in) :: p(np)
        real(dp), intent(out) :: f
        f = 1.0e10_dp
        if (any(abs(p) > 50.0_dp)) return
        f = -rg_loglik(yy, xx, unpack_p(p))/size(yy)
        if (.not. abs(f) < 1.0e10_dp) f = 1.0e10_dp
    end subroutine obj

    pure subroutine rg_logvar(x, f, lh)
        ! lh(t) is the log variance of y(t) given data up to day t-1.
        real(dp), intent(in) :: x(:)
        type(rgfit), intent(in) :: f
        real(dp), intent(out) :: lh(:)
        integer :: t
        lh(1) = f%lh1
        do t = 2, size(x)
            lh(t) = f%omega + f%beta*lh(t-1) + f%gamma*x(t-1)
        end do
    end subroutine rg_logvar

    function rg_loglik(y, x, f, ly) result(l)
        real(dp), intent(in) :: y(:), x(:)
        type(rgfit), intent(in) :: f
        real(dp) :: l
        real(dp), intent(out), optional :: ly
        real(dp) :: lh(size(y)), z, u, s
        integer :: t
        call rg_logvar(x, f, lh)
        l = 0.0_dp
        s = 0.0_dp
        do t = 1, size(y)
            z = y(t)*exp(-0.5_dp*lh(t))
            u = x(t) - f%xi - f%phi*lh(t) - f%tau1*z - f%tau2*(z*z - 1.0_dp)
            s = s + std_logpdf(z, f%nu, f%skew) - 0.5_dp*lh(t)
            l = l - 0.918938533204672742_dp - log(f%su) - 0.5_dp*(u/f%su)**2
        end do
        l = l + s
        if (present(ly)) ly = s
    end function rg_loglik

    pure subroutine rg_variances_ahead(f, lh, v)
        ! v(k), k = 1.. : expected variance k-1 days after a day with log
        ! variance lh. log h is an AR(1) with shocks gamma*(tau1*z + tau2*(z**2-1)
        ! + u). For t errors and tau2 > 0 the expectation of exp(z**2) is
        ! infinite, so z is cut off at 8 standard deviations.
        type(rgfit), intent(in) :: f
        real(dp), intent(in) :: lh
        real(dp), intent(out) :: v(:)
        integer, parameter :: m = 1600
        real(dp) :: per, m0, c, lm, z, w, s0, s1
        integer :: k, i
        per = f%beta + f%phi*f%gamma
        m0 = (f%omega + f%gamma*f%xi)/(1.0_dp - per)
        lm = 0.0_dp
        c = f%gamma
        v(1) = exp(lh)
        do k = 2, size(v)
            s0 = 0.0_dp
            s1 = 0.0_dp
            do i = 1, m
                z = -8.0_dp + 16.0_dp*(i - 0.5_dp)/m
                w = exp(std_logpdf(z, f%nu, f%skew))
                s0 = s0 + w
                s1 = s1 + w*exp(c*(f%tau1*z + f%tau2*(z*z - 1.0_dp)))
            end do
            lm = lm + log(s1/s0) + 0.5_dp*(c*f%su)**2
            c = c*per
            v(k) = exp(m0 + per**(k-1)*(lh - m0) + lm)
        end do
    end subroutine rg_variances_ahead

end module realized_garch
