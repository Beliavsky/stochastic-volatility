! Regressions with drifting coefficients and variance, filtered in closed form
! with discount factors (West and Harrison, Bayesian Forecasting and Dynamic
! Models, 1997, ch. 4 and 10):
!
!   y_t = x_t'b_t + e_t,  b_t a random walk,  e_t ~ N(0, 1/precision_t)
!
! With discount delta the variance of b grows by 1/delta each day, and with
! beta the variance estimate has a memory of about 1/(1-beta) days. delta = 1 is
! a constant b. Day-ahead forecasts are Student t, so no simulation is needed.
!
! If series i is regressed on a set of others, and each on those before it in
! some order, the joint log predictive density of the day is the sum of those of
! the regressions. It depends on the order only through the sets.
module dlm_cholesky
    use kind_mod, only: dp
    implicit none
    private
    public :: dlm_scores

contains

    pure subroutine dlm_scores(y, x, delta, beta, score)
        ! score(t): log density of y(t) forecast on day t-1, given x(t,:).
        ! Prior: b ~ N(0,I) and a variance of 1 worth 5 days, so the series
        ! should have variances near one.
        real(dp), intent(in) :: y(:), x(:,:)         ! (n), (n,k); k may be 0
        real(dp), intent(in) :: delta, beta
        real(dp), intent(out) :: score(:)
        real(dp), parameter :: n0 = 5.0_dp, pi = acos(-1.0_dp)
        real(dp) :: m(size(x,2)), c(size(x,2),size(x,2)), a(size(x,2))
        real(dp) :: nu, s, q, e, s1
        integer :: t, i, k
        k = size(x, 2)
        m = 0.0_dp
        c = 0.0_dp
        do i = 1, k
            c(i,i) = 1.0_dp
        end do
        nu = n0
        s = 1.0_dp
        do t = 1, size(y)
            ! forecast: c is the variance of b, s the estimate of that of e
            c = c/delta
            nu = beta*nu
            a = matmul(c, x(t,:))
            q = sum(a*x(t,:)) + s
            e = y(t) - sum(m*x(t,:))
            score(t) = log_gamma(0.5_dp*(nu + 1.0_dp)) - log_gamma(0.5_dp*nu) &
                - 0.5_dp*log(nu*pi*q) - 0.5_dp*(nu + 1.0_dp)*log(1.0_dp + e*e/(nu*q))
            ! update
            s1 = s + s/(nu + 1.0_dp)*(e*e/q - 1.0_dp)
            m = m + a*e/q
            do i = 1, k
                c(:,i) = s1/s*(c(:,i) - a*a(i)/q)
            end do
            nu = nu + 1.0_dp
            s = s1
        end do
    end subroutine dlm_scores

end module dlm_cholesky
