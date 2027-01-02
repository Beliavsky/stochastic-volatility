! Day-ahead forecasts of covariance matrices by simple methods, to compare with
! the models of factor_sv and dlm_cholesky. In all of them h(:,:,t) uses the days
! before t only, apart from parameters the caller has estimated.
module cov_forecast
    use kind_mod,     only: dp
    use garch_family, only: gfit, fam_gjr, family_fit, family_variances
    implicit none
    private
    public :: cov_static, cov_rolling, cov_realized, dcc_fit, cov_dcc, dccfit
    public :: mvt_logpdf, cholesky, spd_solve, min_var_weights

    type :: dccfit
        type(gfit), allocatable :: g(:)
        real(dp), allocatable :: qbar(:,:)
        real(dp) :: a = 0.0_dp, b = 0.0_dp
    end type dccfit

contains

    subroutine cov_static(y, h)
        ! All earlier days, with an identity matrix worth 10 days.
        real(dp), intent(in) :: y(:,:)           ! (n,p), mean zero
        real(dp), intent(out) :: h(:,:,:)
        real(dp) :: s(size(y,2),size(y,2))
        integer :: t
        s = 10.0_dp*eye(size(y, 2))
        do t = 1, size(y, 1)
            h(:,:,t) = s/(t + 9)
            s = s + outer(y(t,:))
        end do
    end subroutine cov_static

    subroutine cov_rolling(y, m, h)
        ! The last m days; cov_static until there are m.
        real(dp), intent(in) :: y(:,:)
        integer, intent(in) :: m
        real(dp), intent(out) :: h(:,:,:)
        real(dp) :: s(size(y,2),size(y,2))
        integer :: t
        call cov_static(y, h)
        s = 0.0_dp
        do t = 1, size(y, 1)
            if (t > m) h(:,:,t) = s/m
            s = s + outer(y(t,:))
            if (t > m) s = s - outer(y(t-m,:))
        end do
    end subroutine cov_rolling

    subroutine cov_realized(y, v, lambda, h)
        ! Exponentially weighted realized covariances, each series scaled so that
        ! its average realized variance so far matches that of its returns.
        real(dp), intent(in) :: y(:,:), v(:,:,:), lambda
        real(dp), intent(out) :: h(:,:,:)
        real(dp) :: s(size(y,2),size(y,2)), d(size(y,2)), sy(size(y,2)), sv(size(y,2))
        integer :: t, i, j, p
        p = size(y, 2)
        s = eye(p)
        sy = 10.0_dp
        sv = 10.0_dp
        do t = 1, size(y, 1)
            d = sqrt(sy/sv)
            do j = 1, p
                h(:,j,t) = d*d(j)*s(:,j)
            end do
            s = lambda*s + (1.0_dp - lambda)*v(:,:,t)
            sy = sy + y(t,:)**2
            sv = sv + [(v(i,i,t), i=1, p)]
        end do
    end subroutine cov_realized

    subroutine dcc_fit(y, f)
        ! Engle's (2002) two steps: GJR with t errors for each series, then
        ! the correlation parameters by Gaussian likelihood on a grid that is
        ! refined three times.
        real(dp), intent(in) :: y(:,:)
        type(dccfit), intent(out) :: f
        real(dp) :: z(size(y,1),size(y,2)), h(size(y,1)), best, l, a0, b0, da, db, a, b
        integer :: i, j, k, p, n
        n = size(y, 1)
        p = size(y, 2)
        allocate(f%g(p), f%qbar(p,p))
        do i = 1, p
            call family_fit(y(:,i), fam_gjr, .true., f%g(i))
            call family_variances(y(:,i), f%g(i), h)
            z(:,i) = y(:,i)/sqrt(h)
        end do
        f%qbar = matmul(transpose(z), z)/n
        best = -huge(best)
        a0 = 0.05_dp
        b0 = 0.90_dp
        da = 0.01_dp
        db = 0.02_dp
        do k = 1, 4
            do i = -5, 5
                do j = -5, 5
                    a = a0 + i*da
                    b = b0 + j*db
                    if (a < 0.0_dp .or. b < 0.0_dp .or. a + b > 0.9995_dp) cycle
                    l = dcc_loglik(z, f%qbar, a, b)
                    if (l > best) then
                        best = l
                        f%a = a
                        f%b = b
                    end if
                end do
            end do
            a0 = f%a
            b0 = f%b
            da = 0.35_dp*da
            db = 0.35_dp*db
        end do
    end subroutine dcc_fit

    real(dp) function dcc_loglik(z, qbar, a, b) result(l)
        real(dp), intent(in) :: z(:,:), qbar(:,:), a, b
        real(dp), dimension(size(z,2),size(z,2)) :: q, c
        real(dp) :: ld, qf
        integer :: t
        q = qbar
        l = 0.0_dp
        do t = 1, size(z, 1)
            call cholesky(to_corr(q), c, ld)
            qf = sum(solve_lower(c, z(t,:))**2)
            l = l - 0.5_dp*(ld + qf)
            q = (1.0_dp - a - b)*qbar + a*outer(z(t,:)) + b*q
        end do
    end function dcc_loglik

    subroutine cov_dcc(y, f, h)
        real(dp), intent(in) :: y(:,:)
        type(dccfit), intent(in) :: f
        real(dp), intent(out) :: h(:,:,:)
        real(dp) :: q(size(y,2),size(y,2)), v(size(y,1),size(y,2)), z(size(y,2)), s(size(y,2))
        integer :: t, i, p
        p = size(y, 2)
        do i = 1, p
            call family_variances(y(:,i), f%g(i), v(:,i))
        end do
        q = f%qbar
        do t = 1, size(y, 1)
            s = sqrt(v(t,:))
            h(:,:,t) = to_corr(q)
            do i = 1, p
                h(:,i,t) = h(:,i,t)*s*s(i)
            end do
            z = y(t,:)/s
            q = (1.0_dp - f%a - f%b)*f%qbar + f%a*outer(z) + f%b*q
        end do
    end subroutine cov_dcc

    pure function eye(p) result(a)
        integer, intent(in) :: p
        real(dp) :: a(p,p)
        integer :: i
        a = 0.0_dp
        do i = 1, p
            a(i,i) = 1.0_dp
        end do
    end function eye

    pure function outer(x) result(a)
        real(dp), intent(in) :: x(:)
        real(dp) :: a(size(x),size(x))
        integer :: j
        do j = 1, size(x)
            a(:,j) = x*x(j)
        end do
    end function outer

    pure function to_corr(q) result(r)
        real(dp), intent(in) :: q(:,:)
        real(dp) :: r(size(q,1),size(q,1)), d(size(q,1))
        integer :: i
        do i = 1, size(d)
            d(i) = 1.0_dp/sqrt(q(i,i))
        end do
        do i = 1, size(d)
            r(:,i) = q(:,i)*d*d(i)
        end do
    end function to_corr

    pure subroutine cholesky(a, l, logdet)
        ! a = l*l', from the lower triangle of a.
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: l(:,:), logdet
        integer :: i, j
        real(dp) :: d
        l = 0.0_dp
        logdet = 0.0_dp
        do j = 1, size(a, 1)
            d = a(j,j) - sum(l(j,1:j-1)**2)
            if (d <= 0.0_dp) error stop "cholesky: matrix is not positive definite"
            l(j,j) = sqrt(d)
            logdet = logdet + log(d)
            do i = j + 1, size(a, 1)
                l(i,j) = (a(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
            end do
        end do
    end subroutine cholesky

    pure function solve_lower(l, b) result(x)
        real(dp), intent(in) :: l(:,:), b(:)
        real(dp) :: x(size(b))
        integer :: i
        do i = 1, size(b)
            x(i) = (b(i) - sum(l(i,1:i-1)*x(1:i-1)))/l(i,i)
        end do
    end function solve_lower

    pure function spd_solve(a, b) result(x)
        real(dp), intent(in) :: a(:,:), b(:)
        real(dp) :: x(size(b)), l(size(b),size(b)), ld
        integer :: i, n
        n = size(b)
        call cholesky(a, l, ld)
        x = solve_lower(l, b)
        do i = n, 1, -1
            x(i) = (x(i) - sum(l(i+1:n,i)*x(i+1:n)))/l(i,i)
        end do
    end function spd_solve

    pure real(dp) function mvt_logpdf(y, h, nu) result(f)
        ! Multivariate t with mean zero and covariance matrix h; nu > 2.
        real(dp), intent(in) :: y(:), h(:,:), nu
        real(dp) :: l(size(y),size(y)), ld, q
        integer :: p
        p = size(y)
        call cholesky(h, l, ld)
        q = sum(solve_lower(l, y)**2)/(nu - 2.0_dp)
        f = log_gamma(0.5_dp*(nu + p)) - log_gamma(0.5_dp*nu) &
            - 0.5_dp*p*log((nu - 2.0_dp)*acos(-1.0_dp)) - 0.5_dp*ld - 0.5_dp*(nu + p)*log(1.0_dp + q)
    end function mvt_logpdf

    pure function min_var_weights(h) result(w)
        ! Weights that add up to 1, short positions allowed.
        real(dp), intent(in) :: h(:,:)
        real(dp) :: w(size(h,1)), one(size(h,1))
        one = 1.0_dp
        w = spd_solve(h, one)
        w = w/sum(w)
    end function min_var_weights

end module cov_forecast
