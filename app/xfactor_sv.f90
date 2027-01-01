! Fit the factor stochastic volatility model of src/factor_sv.f90 to the daily
! returns of futures from xfutures.
!
! Usage: xfactor_sv [anchors] [errors] [nkeep] [seed] [file] [series] [output]
!   anchors  the series with loading 1 on each factor  (default ES,TY)
!   errors   normal or t                               (default t)
!   nkeep    draws after a burn-in of a third of that  (default 10000)
!   seed                                               (default 1)
!   file     from xfutures                             (default futures_daily.csv)
!   series   in the file                     (default ES,TY,GC,CL,HG,EU,JY)
!   output   daily volatilities and correlations, smoothed (default none)
! Each series is demeaned and divided by its standard deviation.
program xfactor_sv
    use kind_mod,       only: dp
    use sv_rng,         only: rng_state, rng_init
    use sv_general,     only: tail_t
    use futures,        only: read_daily
    use sv_diagnostics, only: summarize, draw_summary
    use factor_sv
    implicit none
    character(len=300) :: file, out, arg
    character(len=8) :: errors
    character(len=8), allocatable :: names(:), anchors(:)
    integer, allocatable :: dates(:)
    real(dp), allocatable :: y(:,:), v(:,:,:), sd(:), share(:,:)
    integer :: nkeep, seed, p, q, n, i, j, t, unit
    integer(kind=8) :: c0, c1, rate
    type(rng_state) :: rng
    type(fsv_model) :: md
    type(fsv_prior) :: pr
    type(fsv_options) :: opt
    type(fsv_result) :: res

    nkeep = 10000; seed = 1; file = "futures_daily.csv"; out = ""; errors = "t"
    call get_command_argument(1, arg); if (arg == "") arg = "ES,TY"
    call split(arg, anchors)
    call get_command_argument(2, arg); if (arg /= "") errors = arg
    call get_command_argument(3, arg); if (arg /= "") read (arg, *) nkeep
    call get_command_argument(4, arg); if (arg /= "") read (arg, *) seed
    call get_command_argument(5, arg); if (arg /= "") file = arg
    call get_command_argument(6, arg); if (arg == "") arg = "ES,TY,GC,CL,HG,EU,JY"
    call split(arg, names)
    call get_command_argument(7, arg); if (arg /= "") out = arg
    call read_daily(trim(file), names, dates, y, v)
    n = size(y, 1)
    p = size(y, 2)
    q = size(anchors)
    allocate(sd(p), md%anchor(q), share(p,q))
    do i = 1, p
        y(:,i) = y(:,i) - sum(y(:,i))/n
        sd(i) = sqrt(sum(y(:,i)**2)/n)
        y(:,i) = y(:,i)/sd(i)
    end do
    do j = 1, q
        md%anchor(j) = findloc(names == anchors(j), .true., dim=1)
    end do
    if (errors == "t") then
        md%e%tail = tail_t
        md%f%tail = tail_t
    else if (errors /= "normal") then
        error stop "xfactor_sv: errors must be normal or t"
    end if
    opt%nkeep = nkeep
    opt%nburn = max(1500, nkeep/3)
    call rng_init(rng, 311, seed)
    call system_clock(c0, rate)
    call fsv_fit(rng, md, y, opt, pr, res)
    call system_clock(c1)
    print '(i0,a,i0,a,i0,a,i0,3a,f8.1,a,f6.3)', n, " days from ", dates(1), " to ", dates(n), "; ", q, " factors, ", &
        trim(errors), " errors;", real(c1 - c0, dp)/rate, " s; lowest block acceptance", res%accept_block

    print '(/,a)', "Loadings of standardized returns: mean (sd) inefficiency"
    print '(8x,*(a26))', anchors
    do i = 1, p
        write (*, '(a8)', advance="no") names(i)
        do j = 1, q
            call cell(res%b(:,i,j))
        end do
        print '(a)', ""
    end do
    print '(/,a)', "Volatility of factors, then of what is specific to each series: mean (sd) inefficiency"
    print '(8x,5(a26))', fpar_names
    do j = 1, q
        call row("f "//anchors(j)(1:6), res%f(:,:,j))
    end do
    do i = 1, p
        call row(names(i), res%e(:,:,i))
    end do

    share = 0.0_dp
    do j = 1, q
        do i = 1, p
            share(i,j) = sum(res%b(:,i,j)**2)/nkeep*sum(res%vf(:,j)/res%cov(i,i,:))/n
        end do
    end do
    print '(/,a)', "Share of variance from each factor, averaged over days"
    print '(8x,*(a8))', anchors
    do i = 1, p
        print '(a8,*(f8.2))', names(i), share(i,:)
    end do
    call by_year()
    call pairs()
    if (out /= "") call write_paths()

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

    subroutine cell(d)
        real(dp), intent(in) :: d(:)
        type(draw_summary) :: s
        if (maxval(d) == minval(d)) then
            write (*, '(f11.3,15x)', advance="no") d(1)
        else
            s = summarize(d, 0.0_dp*d)
            write (*, '(f11.3,a,f5.3,a,f7.1,a)', advance="no") s%mean, " (", s%sd, ")", s%ineff, " "
        end if
    end subroutine cell

    subroutine row(label, d)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: d(:,:)
        integer :: k
        write (*, '(a8)', advance="no") label
        do k = 1, nfpar
            call cell(d(:,k))
        end do
        print '(a)', ""
    end subroutine row

    pure real(dp) function corr(a, b) result(r)
        ! of returns with mean zero
        real(dp), intent(in) :: a(:), b(:)
        r = sum(a*b)/sqrt(sum(a**2)*sum(b**2))
    end function corr

    subroutine by_year()
        ! The first two series: average smoothed correlation against that of
        ! the returns and of the realized covariances.
        integer :: yr, k1, k2
        real(dp) :: c(3)
        if (p < 2) return
        print '(/,5a)', "Correlation of ", trim(names(1)), " and ", trim(names(2)), " by year"
        print '(a6,4a10)', "year", "days", "model", "returns", "realized"
        do yr = dates(1)/10000, dates(n)/10000
            k1 = findloc(dates/10000, yr, dim=1)
            k2 = findloc(dates/10000, yr, dim=1, back=.true.)
            if (k1 == 0) cycle
            c(1) = sum(res%cov(1,2,k1:k2))/sqrt(sum(res%cov(1,1,k1:k2))*sum(res%cov(2,2,k1:k2)))
            c(2) = corr(y(k1:k2,1), y(k1:k2,2))
            c(3) = sum(v(1,2,k1:k2))/sqrt(sum(v(1,1,k1:k2))*sum(v(2,2,k1:k2)))
            print '(i6,i10,3f10.2)', yr, k2 - k1 + 1, c
        end do
    end subroutine by_year

    subroutine pairs()
        ! Does the model have the covariances of the whole sample?
        real(dp) :: c(p,p), worst
        integer :: a, b
        do a = 1, p
            do b = 1, p
                c(a,b) = sum(res%cov(a,b,:))/n
            end do
        end do
        print '(/,a)', "Average covariance of standardized returns: model below the diagonal, sample above"
        print '(8x,*(a8))', names
        worst = 0.0_dp
        do a = 1, p
            write (*, '(a8)', advance="no") names(a)
            do b = 1, p
                if (b <= a) write (*, '(f8.2)', advance="no") c(a,b)
                if (b > a) write (*, '(f8.2)', advance="no") sum(y(:,a)*y(:,b))/n
                if (b > a) worst = max(worst, abs(c(a,b) - sum(y(:,a)*y(:,b))/n))
            end do
            print '(a)', ""
        end do
        print '(a,f6.2)', "largest difference off the diagonal", worst
    end subroutine pairs

    subroutine write_paths()
        integer :: a, b
        open (newunit=unit, file=trim(out), status="replace", action="write")
        write (unit, '(a)', advance="no") "date"
        do a = 1, p
            write (unit, '(2a)', advance="no") ",vol.", trim(names(a))
        end do
        do a = 2, p
            do b = 1, a - 1
                write (unit, '(4a)', advance="no") ",cor.", trim(names(a)), ".", trim(names(b))
            end do
        end do
        write (unit, '(a)') ""
        do t = 1, n
            write (unit, '(i0)', advance="no") dates(t)
            do a = 1, p
                write (unit, '(a,f0.5)', advance="no") ",", sd(a)*sqrt(res%cov(a,a,t))
            end do
            do a = 2, p
                do b = 1, a - 1
                    write (unit, '(a,f8.5)', advance="no") ",", res%cov(a,b,t)/sqrt(res%cov(a,a,t)*res%cov(b,b,t))
                end do
            end do
            write (unit, '(a)') ""
        end do
        close (unit)
    end subroutine write_paths

end program xfactor_sv
