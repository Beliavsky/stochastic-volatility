! Out-of-sample comparison of SV and GARCH models on daily returns.
!
! Usage: xsv_oos run model [file] [prefix] [ntrain] [nrefit] [rv column]
!        xsv_oos summary [file] [prefix] [benchmark]
!   model    garch gjr nagarch, sv svsame svnext, each optionally with _t;
!            also garch_st and nagarch_st, with skewed t errors, and the models of
!            sv_general: svnext_ln, svsp, svsp_t (two components, next-day leverage).
!            With realized variances: svrv (Takahashi, Omori and Watanabe), svrvl
!            and svrvl_t (with next-day leverage), rgarch, rgarch_t and rgarch_st
!   file     csv of daily open, high, low, close, adjusted  (default SPY.csv).
!            Close is used if there is no Adjusted column, as from xrealized
!   prefix   of the column names                            (default SPY)
!   ntrain   returns before the first forecast              (default 2000)
!   nrefit   days between refits                            (default 250)
!   rv column of the realized variances                     (default RV1)
!   benchmark for the tests of equal accuracy               (default nagarch_t)
!
! Each refit uses all returns before it, and removes their mean. Between
! refits the parameters are fixed (posterior means for SV, maximum likelihood
! for GARCH) and the volatility is updated daily. "run" writes oos_<model>.csv,
! so models can be run at the same time; "summary" reads whatever is there.
program xsv_oos
    use kind_mod,       only: dp
    use csv_mod,        only: read_price_csv
    use sv_rng,         only: rng_state, rng_init
    use sv_types
    use sv_mcmc,        only: sv_fit
    use sv_forecast
    use garch_family
    use sv_general
    use realized_garch
    implicit none
    character(len=12), parameter :: names(23) = [character(len=12) :: "garch", "garch_t", "gjr", &
        "gjr_t", "nagarch", "nagarch_t", "sv", "sv_t", "svsame", "svsame_t", "svnext", "svnext_t", &
        "garch_st", "nagarch_st", "svnext_ln", "svsp", "svsp_t", &
        "svrv", "svrvl", "svrvl_t", "rgarch", "rgarch_t", "rgarch_st"]
    character(len=200) :: rvcol
    character(len=200) :: mode, file, prefix, model, arg
    integer :: ntrain, nrefit, narg
    integer, allocatable :: dates(:)
    real(dp), allocatable :: r(:), rv(:), x(:)

    call get_command_argument(1, mode)
    narg = 2
    model = ""
    if (mode == "run") then
        call get_command_argument(2, model)
        narg = 3
    end if
    file = "SPY.csv"; prefix = "SPY"; ntrain = 2000; nrefit = 250; rvcol = "RV1"
    call get_command_argument(narg, arg); if (arg /= "") file = arg
    call get_command_argument(narg + 1, arg); if (arg /= "") prefix = arg
    if (mode == "run") call get_command_argument(7, arg); if (mode == "run" .and. arg /= "") rvcol = arg
    call read_data()
    select case (mode)
    case ("run")
        call get_command_argument(5, arg); if (arg /= "") read (arg, *) ntrain
        call get_command_argument(6, arg); if (arg /= "") read (arg, *) nrefit
        if (.not. any(names == model)) error stop "unknown model"
        call run()
    case ("summary")
        model = "nagarch_t"
        call get_command_argument(4, arg); if (arg /= "") model = arg
        call summary()
    case default
        error stop "usage: xsv_oos run model ... or xsv_oos summary ..."
    end select

contains

    subroutine read_data()
        ! r: log returns in percent; rv: overnight return squared plus the
        ! realized variance of the trading day if the file has it, otherwise the
        ! Garman-Klass variance; x: log realized variance.
        integer, allocatable :: d(:)
        character(len=32), allocatable :: cols(:)
        real(dp), allocatable :: v(:,:)
        character(len=40) :: want(6)
        real(dp) :: oc, on
        integer :: t, n, nw, unit
        character(len=1024) :: head
        nw = 5
        want(:5) = [character(len=40) :: trim(prefix)//".Open", trim(prefix)//".High", &
            trim(prefix)//".Low", trim(prefix)//".Close", trim(prefix)//".Adjusted"]
        open (newunit=unit, file=trim(file), status="old", action="read")
        read (unit, '(a)') head
        close (unit)
        if (index(head, ".Adjusted") == 0) want(5) = want(4)
        if (index(head, "."//trim(rvcol)) > 0) nw = 6
        want(6) = trim(prefix)//"."//trim(rvcol)
        call read_price_csv(trim(file), d, cols, v, selected_cols=want(:nw))
        n = size(v, 1) - 1
        dates = d(2:)
        allocate(r(n), rv(n))
        do t = 1, n
            r(t) = 100.0_dp*log(v(t+1,5)/v(t,5))
            oc = 100.0_dp*log(v(t+1,4)/v(t+1,1))
            on = r(t) - oc
            rv(t) = on**2 + 0.5_dp*(100.0_dp*log(v(t+1,2)/v(t+1,3)))**2 &
                - (2.0_dp*log(2.0_dp) - 1.0_dp)*oc**2
            if (nw == 6) rv(t) = on**2 + v(t+1,6)
        end do
        if (nw == 6) x = log(v(2:,6))
    end subroutine read_data

    subroutine run()
        type(forecast), allocatable :: f(:)
        type(gfit) :: g
        type(sv_params) :: p
        type(rng_state) :: rng
        real(dp), allocatable :: y(:), h(:), mean(:)
        real(dp) :: per, hu, s
        integer :: n, t0, t1, t, k, j, i0, unit, fam
        logical :: tdist, sv, skew, gen, rg
        type(gsv_params) :: gp
        type(gsv_model) :: md
        type(rgfit) :: q
        real(dp) :: ahead(horizons(nhor))
        n = size(r)
        allocate(f(n), mean(n))
        skew = index(model, "_st") > 0
        tdist = index(model, "_t") > 0 .or. skew
        sv = model(1:2) == "sv"
        gen = any(model == [character(len=12) :: "svnext_ln", "svsp", "svsp_t", "svrv", "svrvl", "svrvl_t"])
        rg = model(1:6) == "rgarch"
        if (model(1:4) == "svrv") then
            md%rv = rv_bias
            md%leverage = model(1:5) == "svrvl"
        end if
        if ((rg .or. md%rv /= rv_none) .and. .not. allocated(x)) error stop "no realized variances in the file"
        if (model(1:4) == "svsp") md%nc = 2
        if (tdist) md%tail = tail_t
        if (model == "svnext_ln") md%tail = tail_ln
        gp%mu = -999.0_dp
        fam = fam_garch
        if (model(1:3) == "gjr") fam = fam_gjr
        if (model(1:7) == "nagarch") fam = fam_nagarch
        call rng_init(rng, 2026, findloc(names, trim(model), dim=1))
        p%mu = -999.0_dp
        do t0 = ntrain + 1, n, nrefit
            t1 = min(n, t0 + nrefit - 1)
            mean(t0:t1) = sum(r(:t0-1))/(t0 - 1)
            y = r(:t1) - mean(t0)
            if (gen) then
                i0 = max(1, t0 - 500)
                if (md%rv /= rv_none) then
                    call fit_general(rng, md, y(:t0-1), gp, x(:t0-1))
                    call gsv_filter(rng, md, y(i0:t1), gp, 20000, s, f(t0:t1), t0 - i0 + 1, x(i0:t1))
                else
                    call fit_general(rng, md, y(:t0-1), gp)
                    call gsv_filter(rng, md, y(i0:t1), gp, 20000, s, f(t0:t1), t0 - i0 + 1)
                end if
                print '(a,i9,11f9.4)', trim(model), dates(t0), gp
            else if (sv) then
                call fit_sv(rng, y(:t0-1), tdist, p)
                i0 = max(1, t0 - 500)            ! long enough to forget the start
                call sv_forecasts(rng, y(i0:t1), p, 20000, t0 - i0 + 1, f(t0:t1))
                print '(a,i9,5f9.4)', trim(model), dates(t0), p%mu, p%phi, p%sigma, p%rho, p%nu
            else if (rg) then
                call rg_fit(y(:t0-1), x(:t0-1), tdist, skew, q)
                h = y
                call rg_logvar(x(:t1), q, h)
                do t = t0, t1
                    f(t)%logf = std_logpdf(y(t)*exp(-0.5_dp*h(t)), q%nu, q%skew) - 0.5_dp*h(t)
                    f(t)%u = std_cdf(y(t)*exp(-0.5_dp*h(t)), q%nu, q%skew)
                    call rg_variances_ahead(q, h(t), ahead)
                    do k = 1, nhor
                        f(t)%v(k) = sum(ahead(:horizons(k)))
                    end do
                    do k = 1, nlev
                        f(t)%q(k) = exp(0.5_dp*h(t))*std_ppf(var_levels(k), q%nu, q%skew)
                    end do
                end do
                print '(a,i9,10f9.4,l3)', trim(model), dates(t0), q%omega, q%beta, q%gamma, q%xi, &
                    q%phi, q%tau1, q%tau2, q%su, q%nu, q%skew, q%converged
            else
                call family_fit(y(:t0-1), fam, tdist, g, skew)
                h = y
                call family_variances(y, g, h)
                per = family_persistence(g)
                hu = g%omega/(1.0_dp - per)
                do t = t0, t1
                    f(t)%logf = std_logpdf(y(t)/sqrt(h(t)), g%nu, g%xi) - 0.5_dp*log(h(t))
                    f(t)%u = std_cdf(y(t)/sqrt(h(t)), g%nu, g%xi)
                    do k = 1, nhor
                        s = 0.0_dp
                        do j = 0, horizons(k) - 1
                            s = s + hu + per**j*(h(t) - hu)
                        end do
                        f(t)%v(k) = s
                    end do
                end do
                do k = 1, nlev
                    f(t0:t1)%q(k) = sqrt(h(t0:t1))*std_ppf(var_levels(k), g%nu, g%xi)
                end do
                print '(a,i9,6f9.4,l3)', trim(model), dates(t0), g%omega, g%alpha, g%beta, &
                    g%asym, g%nu, g%xi, g%converged
            end if
        end do
        open (newunit=unit, file="oos_"//trim(model)//".csv", status="replace", action="write")
        write (unit, '(a)') "date,y,logf,u,q01,q05,v1,v5,v20"
        do t = ntrain + 1, n
            write (unit, '(i0,8(",",es16.8))') dates(t), r(t) - mean(t), f(t)%logf, f(t)%u, f(t)%q, f(t)%v
        end do
        close (unit)
    end subroutine run

    subroutine fit_general(rng, md, y, p, x)
        ! As fit_sv, for the models of sv_general with the priors of that paper.
        type(rng_state), intent(inout) :: rng
        type(gsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:)
        type(gsv_params), intent(inout) :: p
        real(dp), intent(in), optional :: x(:)
        type(gsv_options) :: opt
        type(gsv_result) :: res
        type(gsv_prior) :: pr
        opt%use_start = p%mu > -900.0_dp
        opt%nburn = merge(1500, 4000, opt%use_start)
        opt%start = p
        opt%nkeep = 10000
        call gsv_fit(rng, md, y, opt, pr, res, x)
        p = gsv_posterior_mean(res)
        if (res%accept_block < 0.1_dp) print '(a,f7.4)', "WARNING: chain may be stuck, blocks accepted", res%accept_block
    end subroutine fit_general

    subroutine fit_sv(rng, y, tdist, p)
        ! Posterior means; p starts the chain if it holds an earlier fit.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        logical, intent(in) :: tdist
        type(sv_params), intent(inout) :: p
        type(sv_options) :: opt
        type(sv_result) :: res
        real(dp) :: w(6000), m(5)
        integer :: j
        opt%fat_tails = tdist
        opt%leverage = model(1:5) == "svsam" .or. model(1:5) == "svnex"
        opt%next_day = model(1:5) == "svnex"
        opt%method = merge(method_jpr, method_integration, opt%leverage .or. tdist)
        opt%mix10 = .true.
        opt%use_start = p%mu > -900.0_dp
        opt%nburn = merge(1000, 4000, opt%use_start)
        opt%start = p
        opt%nkeep = size(w)
        call sv_fit(rng, y, opt, prior_jpr(), res)
        w = exp(res%logw - maxval(res%logw))
        w = w/sum(w)
        do j = 1, 5
            m(j) = sum(w*res%draws(:,j))
        end do
        p = sv_params(m(1), m(2), m(3), m(4), m(5), opt%next_day)
    end subroutine fit_sv

    subroutine summary()
        integer, parameter :: nper = 4
        integer :: cut(nper+1) = [0, 20080101, 20110101, 20200101, 99999999]
        character(len=9) :: pname(nper) = ["2001-2007", "2008-2010", "2011-2019", "2020-2022"]
        real(dp), allocatable :: a(:,:,:), px(:,:), ls(:,:), ql(:,:,:), tick(:,:,:), y(:)
        integer, allocatable :: d(:), id(:)
        real(dp) :: c, hit(nlev), pv(nlev), ks
        integer :: i, k, n, nm, b, t, io, unit, i0, l, hz
        logical :: ex
        character(len=300) :: line
        allocate(id(0))
        do i = 1, size(names)
            inquire (file="oos_"//trim(names(i))//".csv", exist=ex)
            if (ex) id = [id, i]
        end do
        nm = size(id)
        if (nm == 0) error stop "summary: no oos_*.csv files here"
        do i = 1, nm
            open (newunit=unit, file="oos_"//trim(names(id(i)))//".csv", status="old", action="read")
            read (unit, '(a)') line
            n = 0
            do
                read (unit, '(a)', iostat=io) line
                if (io /= 0) exit
                n = n + 1
            end do
            if (i == 1) allocate(a(n,8,nm), d(n), y(n))
            if (n /= size(d)) error stop "summary: files cover different days"
            rewind (unit)
            read (unit, '(a)') line
            do t = 1, n
                read (unit, *) d(t), a(t,:,i)
            end do
            close (unit)
            if (maxval(abs(a(:,1,i) - a(:,1,1))) > 1.0e-6_dp) error stop "summary: returns differ"
        end do
        n = size(d)
        y = a(:,1,1)
        if (d(1) >= 20080101) then
            ! those periods suit SPY.csv; for other samples, quarters of it
            do k = 1, nper
                cut(k) = d(1 + (k - 1)*n/nper)
                write (pname(k), '(a,i6)') "to ", d(k*n/nper)/100
            end do
        end if
        i0 = findloc(dates, d(1), dim=1)
        b = findloc(names(id), trim(model), dim=1)
        if (b == 0) error stop "summary: benchmark has not been run"
        ! realised variance over each horizon, on the scale of squared returns
        allocate(px(n,nhor), ls(n,nm), ql(n,nhor+1,nm), tick(n,nlev,nm))
        c = sum(y**2)/sum(rv(i0:i0+n-1))
        do k = 1, nhor
            do t = 1, n - horizons(k) + 1
                px(t,k) = c*sum(rv(i0+t-1:i0+t+horizons(k)-2))
            end do
        end do
        do i = 1, nm
            ls(:,i) = a(:,2,i)
            do k = 1, nhor
                hz = n - horizons(k) + 1
                ql(:hz,k,i) = px(:hz,k)/a(:hz,5+k,i) - log(px(:hz,k)/a(:hz,5+k,i)) - 1.0_dp
            end do
            ql(:,nhor+1,i) = y**2/a(:,6,i) + log(a(:,6,i))
            do l = 1, nlev
                tick(:,l,i) = (var_levels(l) - merge(1.0_dp, 0.0_dp, y < a(:,3+l,i)))*(y - a(:,3+l,i))
            end do
        end do

        print '(i0,a,i0,a,i0,2a)', n, " one-day forecasts, ", d(1), " to ", d(n), "; benchmark ", trim(model)
        print '(a,f6.3)', merge("scale applied to the realized variance:   ", &
            "scale applied to the range-based variance:", allocated(x)), c
        print '(/,a)', "Log score: total log predictive density minus the benchmark's (higher is better)"
        print '(a12,a10,a8,4a11)', "model", "total", "t-stat", pname
        do i = 1, nm
            print '(a12,f10.1,f8.2,4f11.1)', names(id(i)), sum(ls(:,i) - ls(:,b)), &
                tstat(ls(:,i) - ls(:,b), 20), &
                (sum(ls(:,i) - ls(:,b), mask=d >= cut(k) .and. d < cut(k+1)), k = 1, nper)
        end do
        print '(/,a)', "Variance forecasts: mean QLIKE loss (lower is better; t < 0 beats the benchmark)"
        print '(a12,4(a10,a8))', "model", "1 day", "t", "5 days", "t", "20 days", "t", "1d, y**2", "t"
        do i = 1, nm
            print '(a12,4(f10.4,f8.2))', names(id(i)), (sum(ql(:n-hh(k)+1,k,i))/(n - hh(k) + 1), &
                tstat(ql(:n-hh(k)+1,k,i) - ql(:n-hh(k)+1,k,b), max(20, 2*hh(k))), k = 1, nhor + 1)
        end do
        print '(/,a)', "Value at risk: % of days below it, p-value for correct coverage, tick loss x 1000;"
        print '(a)', "KS is the Kolmogorov-Smirnov distance of the forecast probabilities from uniform"
        print '(a12,2(a9,a8,a9,a7),a8)', "model", "1% VaR", "p", "loss", "t", "5% VaR", "p", "loss", "t", "KS"
        do i = 1, nm
            do l = 1, nlev
                hit(l) = count(y < a(:,3+l,i))/real(n, dp)
                pv(l) = kupiec(count(y < a(:,3+l,i)), n, var_levels(l))
            end do
            ks = ksdist(a(:,3,i))
            print '(a12,2(f9.2,f8.3,f9.2,f7.2),f8.4)', names(id(i)), (100*hit(l), pv(l), &
                1000*sum(tick(:,l,i))/n, tstat(tick(:,l,i) - tick(:,l,b), 20), l = 1, nlev), ks
        end do
        print '(a,f7.4)', "KS 5% critical value:", 1.358_dp/sqrt(real(n, dp))
    end subroutine summary

    pure integer function hh(k)
        integer, intent(in) :: k
        hh = 1
        if (k <= nhor) hh = horizons(k)
    end function hh

    pure real(dp) function tstat(x, lag) result(t)
        ! t-statistic of the mean with Newey-West variance (Diebold-Mariano).
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: lag
        real(dp) :: m, s, e(size(x))
        integer :: k, n
        n = size(x)
        m = sum(x)/n
        e = x - m
        s = sum(e**2)
        do k = 1, lag
            s = s + 2.0_dp*(1.0_dp - k/(lag + 1.0_dp))*sum(e(k+1:)*e(:n-k))
        end do
        t = 0.0_dp
        if (s > 0.0_dp) t = m*n/sqrt(s)
    end function tstat

    pure real(dp) function kupiec(k, n, p) result(pv)
        ! Likelihood-ratio test of the exceedance rate, chi-square(1).
        integer, intent(in) :: k, n
        real(dp), intent(in) :: p
        real(dp) :: q, lr
        q = real(k, dp)/n
        lr = -2.0_dp*(k*log(p) + (n - k)*log(1.0_dp - p))
        if (k > 0) lr = lr + 2.0_dp*k*log(q)
        if (k < n) lr = lr + 2.0_dp*(n - k)*log(1.0_dp - q)
        pv = erfc(sqrt(max(lr, 0.0_dp)/2.0_dp))
    end function kupiec

    pure real(dp) function ksdist(u) result(d)
        real(dp), intent(in) :: u(:)
        integer, parameter :: m = 2000
        integer :: c(0:m), i, k
        c = 0
        do i = 1, size(u)
            k = min(m, max(1, ceiling(u(i)*m)))
            c(k) = c(k) + 1
        end do
        d = 0.0_dp
        do i = 1, m
            c(i) = c(i) + c(i-1)
            d = max(d, abs(real(c(i), dp)/size(u) - real(i, dp)/m))
        end do
    end function ksdist

end program xsv_oos
