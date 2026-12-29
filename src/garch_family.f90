! GARCH, GJR and NAGARCH (1,1) with normal, t or skewed t errors, for the
! forecast comparison. Normal versions minimise the objectives of garch-bfgs;
! the t versions reuse its parameter transforms with a t likelihood. The skewed
! t is that of Fernandez and Steel, as in garch-bfgs. All errors have mean zero
! and unit variance. GJR has no skewed version: its persistence would change.
!
!   garch    h(t+1) = omega + alpha*y**2 + beta*h
!   gjr      h(t+1) = omega + (alpha + gamma*[y<0])*y**2 + beta*h
!   nagarch  h(t+1) = omega + alpha*(y - theta*sqrt(h))**2 + beta*h
!
! Not thread-safe: the data are module variables, as in garch-bfgs.
module garch_family
    use kind_mod,       only: dp
    use bfgs_mod,       only: bfgs_minimize, bfgs_minimize_fd
    use garch_mod,      only: garch_set_data, garch_obj, garch_transform, garch_inv_transform
    use gjr_mod,        only: gjr_set_data, gjr_obj, gjr_transform, gjr_inv_transform
    use nagarch_mod,    only: nagarch_set_data, nagarch_obj, nagarch_transform, &
                              nagarch_inv_transform
    use sv_params_draw, only: log_dens_t
    use sv_diagnostics, only: normal_ppf
    implicit none
    private
    public :: gfit, fam_garch, fam_gjr, fam_nagarch, family_fit, family_variances
    public :: family_loglik, family_persistence, std_logpdf, std_cdf, std_ppf

    integer, parameter :: fam_garch = 1, fam_gjr = 2, fam_nagarch = 3

    type :: gfit
        integer :: family = fam_garch
        real(dp) :: omega = 0.0_dp, alpha = 0.0_dp, beta = 0.0_dp
        real(dp) :: asym = 0.0_dp     ! gamma (gjr) or theta (nagarch)
        real(dp) :: nu = 0.0_dp       ! 0 means normal errors
        real(dp) :: xi = 1.0_dp       ! skewness; below 1 is a longer left tail
        real(dp) :: loglik = 0.0_dp
        logical :: converged = .false.
    end type gfit

    real(dp), allocatable :: obs(:)
    integer :: obs_family = fam_garch

contains

    subroutine family_fit(y, family, tdist, f, skew)
        ! Maximum likelihood on demeaned percentage returns, several starts.
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: family
        logical, intent(in) :: tdist
        type(gfit), intent(out) :: f
        logical, intent(in), optional :: skew     ! needs tdist
        real(dp), parameter :: a0(3) = [0.05_dp, 0.10_dp, 0.03_dp]
        real(dp), parameter :: b0(3) = [0.90_dp, 0.80_dp, 0.93_dp]
        real(dp) :: p(6), best, fo, s2
        type(gfit) :: g
        integer :: k, n, np, nq, it
        logical :: conv
        n = size(y)
        s2 = sum(y**2)/n
        np = merge(3, 4, family == fam_garch)
        nq = merge(np + 1, np, tdist)
        if (present(skew)) then
            if (skew .and. (.not. tdist .or. family == fam_gjr)) error stop "family_fit: no such skewed model"
            if (skew) nq = np + 2
        end if
        obs = y
        obs_family = family
        best = huge(1.0_dp)
        do k = 1, 3
            p = 0.0_dp
            select case (family)
            case (fam_garch)
                call garch_set_data(y, n)
                call garch_inv_transform(s2*(1 - a0(k) - b0(k)), a0(k), b0(k), p(1:3))
                call bfgs_minimize(garch_obj, p(1:3), 3, 500, 1.0e-6_dp, fo, it, conv)
            case (fam_gjr)
                call gjr_set_data(y, n)
                call gjr_inv_transform(s2*(1 - a0(k) - b0(k)), 0.4_dp*a0(k), 1.2_dp*a0(k), b0(k), p(1:4))
                call bfgs_minimize(gjr_obj, p(1:4), 4, 500, 1.0e-6_dp, fo, it, conv)
            case (fam_nagarch)
                call nagarch_set_data(y, n)
                call nagarch_inv_transform(s2*(1 - a0(k) - b0(k)), 0.5_dp*a0(k), b0(k), 1.0_dp, p(1:4))
                call bfgs_minimize(nagarch_obj, p(1:4), 4, 500, 1.0e-6_dp, fo, it, conv)
            end select
            if (tdist) then
                p(np+1) = log(6.0_dp/92.0_dp)
                call bfgs_minimize_fd(t_obj, p(1:nq), nq, 500, 1.0e-5_dp, fo, it, conv)
            end if
            if (fo < best) then
                best = fo
                g = unpack_p(p(1:nq))
                g%converged = conv
                g%loglik = -n*fo
            end if
        end do
        f = g
    end subroutine family_fit

    function unpack_p(p) result(f)
        real(dp), intent(in) :: p(:)
        type(gfit) :: f
        integer :: np
        f%family = obs_family
        np = merge(3, 4, obs_family == fam_garch)
        select case (obs_family)
        case (fam_garch);   call garch_transform(p(1:3), f%omega, f%alpha, f%beta)
        case (fam_gjr);     call gjr_transform(p(1:4), f%omega, f%alpha, f%asym, f%beta)
        case (fam_nagarch); call nagarch_transform(p(1:4), f%omega, f%alpha, f%beta, f%asym)
        end select
        ! nu in (2,100), the transform of garch_t.f90
        if (size(p) > np) f%nu = 2.0_dp + 98.0_dp/(1.0_dp + exp(-p(np+1)))
        if (size(p) > np + 1) f%xi = exp(p(np+2))
    end function unpack_p

    subroutine t_obj(p, np, f)
        integer, intent(in) :: np
        real(dp), intent(in) :: p(np)
        real(dp), intent(out) :: f
        f = -family_loglik(obs, unpack_p(p))/size(obs)
        if (.not. f < huge(1.0_dp)) f = 1.0e10_dp
    end subroutine t_obj

    pure real(dp) function family_persistence(f) result(r)
        type(gfit), intent(in) :: f
        select case (f%family)
        case (fam_gjr);     r = f%alpha + 0.5_dp*f%asym + f%beta
        case (fam_nagarch); r = f%alpha*(1.0_dp + f%asym**2) + f%beta
        case default;       r = f%alpha + f%beta
        end select
    end function family_persistence

    pure subroutine family_variances(y, f, h)
        ! h(t) is the variance of y(t) given y(1:t-1).
        real(dp), intent(in) :: y(:)
        type(gfit), intent(in) :: f
        real(dp), intent(out) :: h(:)
        real(dp) :: q
        integer :: t
        h(1) = f%omega/(1.0_dp - family_persistence(f))
        do t = 2, size(y)
            select case (f%family)
            case (fam_gjr)
                q = f%alpha*y(t-1)**2
                if (y(t-1) < 0.0_dp) q = q + f%asym*y(t-1)**2
            case (fam_nagarch)
                q = f%alpha*(y(t-1) - f%asym*sqrt(h(t-1)))**2
            case default
                q = f%alpha*y(t-1)**2
            end select
            h(t) = f%omega + q + f%beta*h(t-1)
        end do
    end subroutine family_variances

    real(dp) function family_loglik(y, f) result(l)
        real(dp), intent(in) :: y(:)
        type(gfit), intent(in) :: f
        real(dp) :: h(size(y))
        integer :: t
        call family_variances(y, f, h)
        l = 0.0_dp
        do t = 1, size(y)
            l = l + std_logpdf(y(t)/sqrt(h(t)), f%nu, f%xi) - 0.5_dp*log(h(t))
        end do
    end function family_loglik

    ! Unit-variance normal (nu = 0) or t, skewed when xi /= 1: with g the symmetric
    ! density, w = m + s*z has density 2/(xi + 1/xi)*g(w/xi) for w > 0 and
    ! 2/(xi + 1/xi)*g(w*xi) for w < 0.

    pure subroutine skew_moments(nu, xi, m, s)
        ! Mean and standard deviation of w.
        real(dp), intent(in) :: nu, xi
        real(dp), intent(out) :: m, s
        real(dp) :: m1
        m1 = sqrt(2.0_dp/acos(-1.0_dp))
        if (nu > 2.0_dp) m1 = 2.0_dp*sqrt((nu - 2.0_dp)/acos(-1.0_dp))/(nu - 1.0_dp) &
            *exp(log_gamma(0.5_dp*(nu + 1.0_dp)) - log_gamma(0.5_dp*nu))
        m = m1*(xi - 1.0_dp/xi)
        s = sqrt((1.0_dp - m1**2)*(xi**2 + 1.0_dp/xi**2) + 2.0_dp*m1**2 - 1.0_dp)
    end subroutine skew_moments

    pure real(dp) function std_logpdf(z, nu, xi) result(f)
        real(dp), intent(in) :: z, nu, xi
        real(dp) :: m, s, w
        if (xi == 1.0_dp) then
            f = sym_logpdf(z, nu)
            return
        end if
        call skew_moments(nu, xi, m, s)
        w = m + s*z
        f = log(2.0_dp*s/(xi + 1.0_dp/xi)) + sym_logpdf(merge(w/xi, w*xi, w > 0.0_dp), nu)
    end function std_logpdf

    pure real(dp) function std_cdf(z, nu, xi) result(p)
        real(dp), intent(in) :: z, nu, xi
        real(dp) :: m, s, w
        if (xi == 1.0_dp) then
            p = sym_cdf(z, nu)
            return
        end if
        call skew_moments(nu, xi, m, s)
        w = m + s*z
        if (w < 0.0_dp) then
            p = 2.0_dp/(1.0_dp + xi**2)*sym_cdf(w*xi, nu)
        else
            p = 1.0_dp - 2.0_dp*xi**2/(1.0_dp + xi**2)*sym_cdf(-w/xi, nu)
        end if
    end function std_cdf

    pure real(dp) function sym_logpdf(z, nu) result(f)
        real(dp), intent(in) :: z, nu
        real(dp) :: c
        if (nu > 2.0_dp) then
            c = sqrt(nu/(nu - 2.0_dp))
            f = log_dens_t(z*c, nu) + log(c)
        else
            f = -0.5_dp*z*z - 0.918938533204672742_dp
        end if
    end function sym_logpdf

    pure real(dp) function sym_cdf(z, nu) result(p)
        real(dp), intent(in) :: z, nu
        integer, parameter :: m = 200
        real(dp) :: a, h, s, c
        integer :: k
        if (nu <= 2.0_dp) then
            p = 0.5_dp*erfc(-z/sqrt(2.0_dp))
            return
        end if
        ! with x = sqrt(nu)*tan(a) the density of a is c*cos(a)**(nu-1);
        ! integrate it from -pi/2 to -|a| by Simpson's rule
        a = -atan(abs(z)*sqrt(nu/(nu - 2.0_dp))/sqrt(nu))
        c = exp(log_gamma(0.5_dp*(nu + 1.0_dp)) - log_gamma(0.5_dp*nu))/sqrt(acos(-1.0_dp))
        h = (a + 0.5_dp*acos(-1.0_dp))/m
        s = max(cos(a), 0.0_dp)**(nu - 1.0_dp)
        do k = 1, m - 1
            s = s + merge(4.0_dp, 2.0_dp, mod(k, 2) == 1)*sin(k*h)**(nu - 1.0_dp)
        end do
        p = c*s*h/3.0_dp
        if (z > 0.0_dp) p = 1.0_dp - p
    end function sym_cdf

    pure real(dp) function std_ppf(p, nu, xi) result(z)
        real(dp), intent(in) :: p, nu, xi
        real(dp) :: a, b
        integer :: k
        if (nu <= 2.0_dp .and. xi == 1.0_dp) then
            z = normal_ppf(p)
            return
        end if
        a = -50.0_dp
        b = 50.0_dp
        do k = 1, 60
            z = 0.5_dp*(a + b)
            if (std_cdf(z, nu, xi) < p) then
                a = z
            else
                b = z
            end if
        end do
    end function std_ppf

end module garch_family
