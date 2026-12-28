! Summaries of MCMC output and tests of standardised residuals.
module sv_diagnostics
    use kind_mod,  only: dp
    use stats_mod, only: autocorr, skewness, excess_kurtosis
    use sv_types,  only: sv_result
    implicit none
    private
    public :: inefficiency, draw_summary, summarize, print_summary, effective_size
    public :: normal_ppf, ljung_box, print_residual_tests, sort_index

    type :: draw_summary
        real(dp) :: mean = 0.0_dp, sd = 0.0_dp, mcse = 0.0_dp, ineff = 0.0_dp
        real(dp) :: q05 = 0.0_dp, q50 = 0.0_dp, q95 = 0.0_dp
    end type draw_summary

contains

    real(dp) function inefficiency(x) result(r)
        ! KSC 1998: 1 + 2B/(B-1)*sum K(i/B)*acf(i), Parzen kernel. The bandwidth
        ! is doubled until it is ten times the estimate (or n/4).
        real(dp), intent(in) :: x(:)
        real(dp), allocatable :: acf(:)
        real(dp) :: z, k
        integer :: b, i, n
        n = size(x)
        r = 1.0_dp
        if (n < 40) return
        if (maxval(x) - minval(x) <= 0.0_dp) return
        b = min(50, n/4)
        do
            if (allocated(acf)) deallocate(acf)
            allocate(acf(b))
            call autocorr(x, acf)
            r = 0.0_dp
            do i = 1, b
                z = real(i, dp)/b
                if (z <= 0.5_dp) then
                    k = 1.0_dp - 6.0_dp*z**2 + 6.0_dp*z**3
                else
                    k = 2.0_dp*(1.0_dp - z)**3
                end if
                r = r + k*acf(i)
            end do
            r = 1.0_dp + 2.0_dp*b/(b - 1.0_dp)*r
            if (b >= 10.0_dp*r .or. b >= n/4) exit
            b = min(2*b, n/4)
        end do
        r = max(r, 0.01_dp)
    end function inefficiency

    pure function norm_weights(logw) result(w)
        real(dp), intent(in) :: logw(:)
        real(dp) :: w(size(logw))
        w = exp(logw - maxval(logw))
        w = w/sum(w)
    end function norm_weights

    pure real(dp) function effective_size(logw) result(e)
        ! Kish effective size of the importance weights (serial correlation
        ! is not counted here).
        real(dp), intent(in) :: logw(:)
        e = 1.0_dp/sum(norm_weights(logw)**2)
    end function effective_size

    function summarize(x, logw) result(s)
        ! Weighted posterior summary. ineff is n*mcse**2/sd**2, so it includes
        ! both serial correlation and the loss from unequal weights.
        real(dp), intent(in) :: x(:), logw(:)
        type(draw_summary) :: s
        real(dp) :: w(size(x)), u(size(x)), c
        integer :: idx(size(x)), i, n
        n = size(x)
        w = norm_weights(logw)
        s%mean = sum(w*x)
        s%sd = sqrt(sum(w*(x - s%mean)**2))
        u = n*w*(x - s%mean)
        s%mcse = sqrt(inefficiency(u)*sum(u**2)/real(n, dp)**2)
        if (s%sd > 0.0_dp) s%ineff = n*(s%mcse/s%sd)**2
        call sort_index(x, idx)
        c = 0.0_dp
        s%q05 = x(idx(n)); s%q50 = s%q05; s%q95 = s%q05
        do i = n, 1, -1
            c = c + w(idx(i))
            if (c <= 0.05_dp) s%q95 = x(idx(i))
            if (c <= 0.5_dp) s%q50 = x(idx(i))
            if (c <= 0.95_dp) s%q05 = x(idx(i))
        end do
    end function summarize

    subroutine print_summary(res)
        ! Table of posterior summaries.
        type(sv_result), intent(in) :: res
        character(len=6), parameter :: nm(5) = ["mu    ", "phi   ", "sigma ", "rho   ", "nu    "]
        type(draw_summary) :: s
        integer :: j
        write (*, '(a8,7a10)') "param", "mean", "sd", "5%", "50%", "95%", "MC s.e.", "ineff"
        do j = 1, 5
            if (maxval(abs(res%draws(:,j))) <= 0.0_dp) cycle
            s = summarize(res%draws(:,j), res%logw)
            write (*, '(a8,5f10.4,f10.5,f10.1)') trim(nm(j)), s%mean, s%sd, s%q05, s%q50, &
                s%q95, s%mcse, s%ineff
        end do
        s = summarize(exp(0.5_dp*res%draws(:,1)), res%logw)
        write (*, '(a8,5f10.4,f10.5,f10.1)') "beta", s%mean, s%sd, s%q05, s%q50, &
            s%q95, s%mcse, s%ineff
    end subroutine print_summary

    pure subroutine sort_index(x, idx)
        ! Heap sort: x(idx) is increasing.
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: idx(:)
        integer :: n, i, j, l, ir, it
        n = size(x)
        idx = [(i, i = 1, n)]
        if (n < 2) return
        l = n/2 + 1
        ir = n
        do
            if (l > 1) then
                l = l - 1
                it = idx(l)
            else
                it = idx(ir)
                idx(ir) = idx(1)
                ir = ir - 1
                if (ir == 1) then
                    idx(1) = it
                    return
                end if
            end if
            i = l
            j = 2*l
            do while (j <= ir)
                if (j < ir) then
                    if (x(idx(j)) < x(idx(j+1))) j = j + 1
                end if
                if (x(it) >= x(idx(j))) exit
                idx(i) = idx(j)
                i = j
                j = 2*j
            end do
            idx(i) = it
        end do
    end subroutine sort_index

    elemental real(dp) function normal_ppf(p) result(x)
        ! Acklam approximation with one Newton step, from fstatsmodels copula.f90.
        real(dp), intent(in) :: p
        real(dp), parameter :: a(6) = [-39.69683028665376_dp, 220.9460984245205_dp, &
            -275.9285104469687_dp, 138.3577518672690_dp, -30.66479806614716_dp, 2.506628277459239_dp]
        real(dp), parameter :: b(5) = [-54.47609879822406_dp, 161.5858368580409_dp, &
            -155.6989798598866_dp, 66.80131188771972_dp, -13.28068155288572_dp]
        real(dp), parameter :: c(6) = [-0.007784894002430293_dp, -0.3223964580411365_dp, &
            -2.400758277161838_dp, -2.549732539343734_dp, 4.374664141464968_dp, 2.938163982698783_dp]
        real(dp), parameter :: d(4) = [0.007784695709041462_dp, 0.3224671290700398_dp, &
            2.445134137142996_dp, 3.754408661907416_dp]
        real(dp) :: q, r, pp
        pp = min(max(p, 1.0e-15_dp), 1.0_dp - 1.0e-15_dp)
        if (pp < 0.02425_dp .or. pp > 0.97575_dp) then
            q = sqrt(-2.0_dp*log(min(pp, 1.0_dp - pp)))
            x = (((((c(1)*q + c(2))*q + c(3))*q + c(4))*q + c(5))*q + c(6)) &
                /((((d(1)*q + d(2))*q + d(3))*q + d(4))*q + 1.0_dp)
            if (pp > 0.5_dp) x = -x
        else
            q = pp - 0.5_dp
            r = q*q
            x = (((((a(1)*r + a(2))*r + a(3))*r + a(4))*r + a(5))*r + a(6))*q &
                /(((((b(1)*r + b(2))*r + b(3))*r + b(4))*r + b(5))*r + 1.0_dp)
        end if
        x = x - (0.5_dp*erfc(-x/sqrt(2.0_dp)) - pp)*sqrt(2.0_dp*acos(-1.0_dp))*exp(0.5_dp*x*x)
    end function normal_ppf

    subroutine ljung_box(x, lags, q, pval)
        ! Ljung-Box statistic; lags must be even (closed-form chi-square tail).
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: lags
        real(dp), intent(out) :: q, pval
        real(dp) :: acf(lags), term
        integer :: k, n
        if (mod(lags, 2) /= 0) error stop "ljung_box: lags must be even"
        n = size(x)
        call autocorr(x, acf)
        q = 0.0_dp
        do k = 1, lags
            q = q + acf(k)**2/(n - k)
        end do
        q = q*real(n, dp)*(n + 2.0_dp)
        term = exp(-0.5_dp*q)
        pval = term
        do k = 1, lags/2 - 1
            term = term*0.5_dp*q/k
            pval = pval + term
        end do
    end subroutine ljung_box

    subroutine print_residual_tests(label, z)
        ! Tests on residuals that should be iid N(0,1).
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: z(:)
        real(dp) :: q, pq, q2, pq2, sk, ku, jb
        call ljung_box(z, 30, q, pq)
        call ljung_box(z**2, 30, q2, pq2)
        sk = skewness(z)
        ku = excess_kurtosis(z)
        jb = size(z)/6.0_dp*(sk**2 + 0.25_dp*ku**2)
        write (*, '(a14,2f8.3,2(f10.2,a,f6.4,a),f10.2,a,f6.4,a)') label, sk, ku, &
            q, " (", pq, ")", q2, " (", pq2, ")", jb, " (", exp(-0.5_dp*jb), ")"
    end subroutine print_residual_tests

end module sv_diagnostics
