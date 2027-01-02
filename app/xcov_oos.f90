! Out-of-sample comparison of day-ahead covariance forecasts for several series.
!
! Usage: xcov_oos [factor draws] [file] [series] [last training date] [refits] [anchors]
!   factor draws  kept per fit of the factor model; 0 leaves it out (default 0)
!   file          from xfutures                  (default futures_daily.csv)
!   series        in the order of the Cholesky filter
!                                                (default ES,TY,GC,CL,EU,JY,HG)
!   last training date                           (default 20171231)
!   refits        of DCC and the factor model, evenly spaced over the test days
!                                                (default 4)
!   anchors       of the factor model            (default ES,TY,GC)
! Models:
!   static    covariance of all earlier days
!   rolling   of the last m days
!   realized  exponentially weighted realized covariances, scaled to the returns
!   dcc       GJR variances with t errors and dynamic conditional correlations
!   filter    drifting Cholesky regressions, src/dlm_cholesky.f90
!   filter-av the same averaged over 200 random orders
!   factor    factor stochastic volatility with t errors
! Tuning constants, and the degrees of freedom of the multivariate t used to
! score the first four, have the best log score on the training days. Nothing
! else uses the test days ahead of time. Series are divided by their standard
! deviations in training, so the portfolios are of positions of equal risk.
program xcov_oos
    use kind_mod,     only: dp
    use sv_rng,       only: rng_state, rng_init, runif
    use sv_general,   only: tail_t
    use futures,      only: read_daily
    use dlm_cholesky, only: dlm_cov
    use factor_sv
    use cov_forecast
    implicit none
    integer, parameter :: skip = 250, mm = 7, nav = 200
    character(len=10) :: label(mm)
    character(len=300) :: file, arg
    character(len=8), allocatable :: names(:), anchors(:)
    integer, allocatable :: dates(:), start(:), order(:)
    real(dp), allocatable :: y(:,:), v(:,:,:), h(:,:,:,:), sc(:,:), w(:,:,:), g(:,:,:), s1(:), avg(:), mx(:)
    integer :: last, nrefit, ndraw, p, n, n1, nm, i, j, k, t, id, ib
    real(dp) :: m, s, best, tr, nu, d0, b0
    real(dp), parameter :: gd(5) = [0.995_dp, 0.99_dp, 0.985_dp, 0.98_dp, 0.97_dp]
    real(dp), parameter :: gb(4) = [0.96_dp, 0.94_dp, 0.92_dp, 0.90_dp]
    integer, parameter :: gm(5) = [40, 60, 90, 125, 250]
    real(dp), parameter :: gl(8) = [0.5_dp, 0.6_dp, 0.7_dp, 0.8_dp, 0.85_dp, 0.9_dp, 0.94_dp, 0.97_dp]
    type(rng_state) :: rng

    ndraw = 0; file = "futures_daily.csv"; last = 20171231; nrefit = 4
    call get_command_argument(1, arg); if (arg /= "") read (arg, *) ndraw
    call get_command_argument(2, arg); if (arg /= "") file = arg
    call get_command_argument(3, arg); if (arg == "") arg = "ES,TY,GC,CL,EU,JY,HG"
    call split(arg, names)
    call get_command_argument(4, arg); if (arg /= "") read (arg, *) last
    call get_command_argument(5, arg); if (arg /= "") read (arg, *) nrefit
    call get_command_argument(6, arg); if (arg == "") arg = "ES,TY,GC"
    call split(arg, anchors)
    call read_daily(trim(file), names, dates, y, v)
    n = size(y, 1)
    p = size(y, 2)
    n1 = count(dates <= last)
    if (n1 <= skip .or. n1 >= n) error stop "xcov_oos: no training or no test days"
    do i = 1, p
        m = sum(y(:n1,i))/n1
        s = sqrt(sum((y(:n1,i) - m)**2)/n1)
        y(:,i) = (y(:,i) - m)/s
        v(i,:,:) = v(i,:,:)/s
        v(:,i,:) = v(:,i,:)/s
    end do
    allocate(start(nrefit+1))
    start = [(n1 + 1 + ((i - 1)*(n - n1))/nrefit, i=1, nrefit+1)]
    allocate(h(p,p,n,mm), sc(n,mm), g(p,p,n), s1(n), avg(n), mx(n), order(p))
    print '(i0,a,i0,a,i0,a,i0,a)', n1 - skip, " training days to ", dates(n1), ", ", n - n1, " test days to ", dates(n), "."
    call rng_init(rng, 4711)
    nm = 6

    label(1) = "static"
    call cov_static(y, h(:,:,:,1))
    call score_t(1)

    label(2) = "rolling"
    best = -huge(best)
    do i = 1, size(gm)
        call cov_rolling(y, gm(i), g)
        call best_nu(g, nu, tr)
        if (tr > best) then
            best = tr
            k = gm(i)
            h(:,:,:,2) = g
        end if
    end do
    call score_t(2)
    print '(a,i0,a)', "rolling: ", k, " days"

    label(3) = "realized"
    best = -huge(best)
    do i = 1, size(gl)
        call cov_realized(y, v, gl(i), g)
        call best_nu(g, nu, tr)
        if (tr > best) then
            best = tr
            s = gl(i)
            h(:,:,:,3) = g
        end if
    end do
    call score_t(3)
    print '(a,f5.2)', "realized: lambda", s

    label(4) = "dcc"
    call run_dcc()
    call score_t(4)

    label(5) = "filter"
    best = -huge(best)
    do id = 1, size(gd)
        do ib = 1, size(gb)
            call dlm_cov(y, [(i, i=1, p)], gd(id), gb(ib), g, s1)
            if (sum(s1(skip+1:n1)) > best) then
                best = sum(s1(skip+1:n1))
                d0 = gd(id)
                b0 = gb(ib)
                h(:,:,:,5) = g
                sc(:,5) = s1
            end if
        end do
    end do
    print '(2(a,f6.3))', "filter: delta", d0, ", beta", b0

    label(6) = "filter-av"
    h(:,:,:,6) = 0.0_dp
    avg = 0.0_dp
    mx = sc(:,5)
    do k = 1, nav
        order = [(i, i=1, p)]
        do i = p, 2, -1
            j = 1 + int(runif(rng)*i)
            t = order(i); order(i) = order(j); order(j) = t
        end do
        call dlm_cov(y, order, d0, b0, g, s1)
        h(:,:,:,6) = h(:,:,:,6) + g/nav
        avg = avg + exp(min(s1 - mx, 600.0_dp))/nav
    end do
    sc(:,6) = mx + log(avg)

    if (ndraw > 0) then
        label(7) = "factor"
        nm = 7
        call run_factor()
    end if
    call report()

contains

    subroutine split(s, x)
        character(len=*), intent(in) :: s
        character(len=8), allocatable, intent(out) :: x(:)
        integer :: k, m
        m = 1
        do k = 1, len_trim(s)
            if (s(k:k) == ",") m = m + 1
        end do
        allocate(x(m))
        read (s, *) x
    end subroutine split

    subroutine best_nu(h, nu, tr)
        ! Degrees of freedom with the best log score in training, and that score.
        real(dp), intent(in) :: h(:,:,:)
        real(dp), intent(out) :: nu, tr
        real(dp), parameter :: gn(9) = [4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp, 8.0_dp, 10.0_dp, 13.0_dp, 20.0_dp, 50.0_dp]
        real(dp) :: f
        integer :: i, t
        tr = -huge(tr)
        do i = 1, size(gn)
            f = 0.0_dp
            do t = skip + 1, n1
                f = f + mvt_logpdf(y(t,:), h(:,:,t), gn(i))
            end do
            if (f > tr) then
                tr = f
                nu = gn(i)
            end if
        end do
    end subroutine best_nu

    subroutine score_t(k)
        integer, intent(in) :: k
        real(dp) :: nu, tr
        integer :: t
        call best_nu(h(:,:,:,k), nu, tr)
        do t = 1, n
            sc(t,k) = mvt_logpdf(y(t,:), h(:,:,t,k), nu)
        end do
    end subroutine score_t

    subroutine run_dcc()
        type(dccfit) :: f
        integer :: r
        do r = 1, nrefit
            call dcc_fit(y(:start(r)-1,:), f)
            call cov_dcc(y, f, g)
            if (r == 1) h(:,:,:start(1)-1,4) = g(:,:,:start(1)-1)
            h(:,:,start(r):start(r+1)-1,4) = g(:,:,start(r):start(r+1)-1)
            print '(a,i0,2(a,f7.4))', "dcc: fit to ", dates(start(r)-1), ", a", f%a, ", b", f%b
        end do
    end subroutine run_dcc

    subroutine run_factor()
        type(fsv_model) :: md
        type(fsv_prior) :: pr
        type(fsv_options) :: opt
        type(fsv_result) :: res
        type(fsv_params) :: d
        integer :: r, j, e
        allocate(md%anchor(size(anchors)))
        do j = 1, size(anchors)
            md%anchor(j) = findloc(names == anchors(j), .true., dim=1)
        end do
        md%e%tail = tail_t
        md%f%tail = tail_t
        opt%nkeep = ndraw
        opt%nburn = max(1500, ndraw/3)
        do r = 1, nrefit
            e = start(r+1) - 1
            call fsv_fit(rng, md, y(:start(r)-1,:), opt, pr, res)
            d = fsv_posterior_mean(res)
            call fsv_filter(rng, d, y(:e,:), 20000, g(:,:,:e), s1(:e))
            if (r == 1) then
                h(:,:,:start(1)-1,7) = g(:,:,:start(1)-1)
                sc(:start(1)-1,7) = s1(:start(1)-1)
            end if
            h(:,:,start(r):e,7) = g(:,:,start(r):e)
            sc(start(r):e,7) = s1(start(r):e)
            print '(a,i0,a,f6.3)', "factor: fit to ", dates(start(r)-1), ", lowest block acceptance", res%accept_block
        end do
    end subroutine run_factor

    real(dp) function tstat(d) result(r)
        ! With Newey-West variance, 5 lags.
        real(dp), intent(in) :: d(:)
        real(dp) :: e(size(d)), s
        integer :: k, n
        n = size(d)
        e = d - sum(d)/n
        s = sum(e**2)
        do k = 1, 5
            s = s + 2.0_dp*(1.0_dp - k/6.0_dp)*sum(e(k+1:)*e(:n-k))
        end do
        r = merge(sum(d)/sqrt(s), 0.0_dp, s > 0.0_dp)
    end function tstat

    subroutine report()
        integer, parameter :: ref = 5, ncut = 4
        integer, parameter :: cut(ncut+1) = [0, 20200101, 20220101, 20230701, 99999999]
        real(dp) :: r(n,0:mm), q(n,mm), c(n), sd, gv(n,mm), x(ncut), sm, dg
        integer :: k, t, i, a, b
        allocate(w(p,n,0:mm))
        w(:,:,0) = 1.0_dp/p
        do t = n1 + 1, n
            r(t,0) = sum(w(:,t,0)*y(t,:))
            do k = 1, nm
                w(:,t,k) = min_var_weights(h(:,:,t,k))
                r(t,k) = sum(w(:,t,k)*y(t,:))
                gv(t,k) = sum(w(:,t,k)*matmul(h(:,:,t,k), w(:,t,k)))
                q(t,k) = -2.0_dp*mvt_logpdf(y(t,:), h(:,:,t,k), 1.0e7_dp) - p*log(2.0_dp*acos(-1.0_dp))
            end do
        end do
        a = n1 + 1
        print '(/,a)', "Test days. Differences are from the filter; t statistics in parentheses."
        print '(a)', "Log score: higher is better. QLIKE (log|H| + y'*inv(H)*y) and portfolio risk: lower is better."
        print '(a10,2a18,a30,2a10)', "model", "log score", "QLIKE/day", "min. variance: sd %/yr", "sd/fcst", "turnover"
        c = 0.0_dp
        do k = 0, nm
            sd = sqrt(252.0_dp*sum(r(a:,k)**2)/(n - n1))
            sm = sum(abs(w(:,a+1:,k) - w(:,a:n-1,k)))/(n - n1 - 1)
            dg = tstat(r(a:,k)**2 - r(a:,ref)**2)
            if (k == 0) then
                print '(a10,36x,f21.2,a,f6.1,a)', "equal", sd, " (", dg, ")"
            else
                print '(a10,2(f10.3,a,f5.1,a),f21.2,a,f6.1,a,2f10.2)', label(k), &
                    sum(sc(a:,k) - sc(a:,ref)), " (", tstat(sc(a:,k) - sc(a:,ref)), ")", &
                    sum(q(a:,k) - q(a:,ref))/(n - n1), " (", tstat(q(a:,k) - q(a:,ref)), ")", &
                    sd, " (", dg, ")", sqrt(sum(r(a:,k)**2/gv(a:,k))/(n - n1)), sm
            end if
        end do
        print '(/,a)', "Log score by period, difference from the filter"
        print '(a10,4a12)', "model", "2018-19", "2020-21", "2022-Jun 23", "Jul 23-"
        do k = 1, nm
            do i = 1, ncut
                x(i) = sum(sc(a:,k) - sc(a:,ref), mask=dates(a:) >= cut(i) .and. dates(a:) < cut(i+1))
            end do
            print '(a10,4f12.1)', label(k), x
        end do
        print '(/,4a)', "Average forecast correlation of ", trim(names(1)), " and ", trim(names(2))
        print '(a10,4a12)', "model", "2018-19", "2020-21", "2022-Jun 23", "Jul 23-"
        do k = 1, nm
            c = h(1,2,:,k)/sqrt(h(1,1,:,k)*h(2,2,:,k))
            do i = 1, ncut
                b = count(dates(a:) >= cut(i) .and. dates(a:) < cut(i+1))
                x(i) = sum(c(a:), mask=dates(a:) >= cut(i) .and. dates(a:) < cut(i+1))/max(b, 1)
            end do
            print '(a10,4f12.2)', label(k), x
        end do
        do i = 1, ncut
            x(i) = sum(y(a:,1)*y(a:,2), mask=dates(a:) >= cut(i) .and. dates(a:) < cut(i+1)) &
                /sqrt(sum(y(a:,1)**2, mask=dates(a:) >= cut(i) .and. dates(a:) < cut(i+1)) &
                *sum(y(a:,2)**2, mask=dates(a:) >= cut(i) .and. dates(a:) < cut(i+1)))
        end do
        print '(a10,4f12.2)', "returns", x
    end subroutine report

end program xcov_oos
