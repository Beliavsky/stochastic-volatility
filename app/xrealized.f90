! Daily prices and realized variances from one-minute bars (see src/intraday.f90
! for the format).
!
! Usage: xrealized bars.csv [output] [prefix]
!   output   default SPY_rv.csv
!   prefix   of the column names, default SPY
! The columns are Open, High, Low, Close, then RV1, RV5, RV10 and RV30: sums of
! squared returns in percent over 1, 5, 10 and 30 minutes, open to close. Prices
! are not adjusted for dividends.
program xrealized
    use kind_mod, only: dp
    use intraday
    implicit none
    integer, parameter :: step(4) = [1, 5, 10, 30]
    character(len=5), parameter :: names(8) = [character(len=5) :: "Open", "High", "Low", "Close", &
        "RV1", "RV5", "RV10", "RV30"]
    character(len=300) :: file, out, prefix
    type(day_bars), allocatable :: d(:)
    real(dp), allocatable :: rv(:,:), lx(:,:), r(:), on(:)
    real(dp) :: m, s, ac(3)
    integer, parameter :: lag(3) = [1, 5, 20]
    integer :: unit, t, k, n, j

    call get_command_argument(1, file)
    if (file == "") error stop "usage: xrealized bars.csv [output] [prefix]"
    out = "SPY_rv.csv"; prefix = "SPY"
    if (command_argument_count() > 1) call get_command_argument(2, out)
    if (command_argument_count() > 2) call get_command_argument(3, prefix)
    call read_minute_bars(trim(file), d)
    n = size(d)
    if (n < 30) error stop "xrealized: too few days"
    allocate(rv(n,4))
    do t = 1, n
        do k = 1, 4
            rv(t,k) = realized_variance(d(t), step(k))
        end do
    end do
    if (any(rv <= 0.0_dp)) error stop "xrealized: a day without price changes"
    open (newunit=unit, file=trim(out), status="replace", action="write")
    write (unit, '(a)', advance="no") "date"
    do k = 1, 8
        write (unit, '(4a)', advance="no") ",", trim(prefix), ".", trim(names(k))
    end do
    write (unit, '(a)') ""
    do t = 1, n
        write (unit, '(i4.4,a,i2.2,a,i2.2,4(",",f0.4),4(",",f0.6))') d(t)%date/10000, "-", &
            mod(d(t)%date/100, 100), "-", mod(d(t)%date, 100), d(t)%open, d(t)%high, d(t)%low, d(t)%close, rv(t,:)
    end do
    close (unit)

    print '(i0,a,i0,a,i0,a,i0,2a)', n, " days, ", d(1)%date, " to ", d(n)%date, ", ", &
        count(d%nmin < 390), " shortened; written to ", trim(out)
    print '(a,i0)', "minutes without a bar: ", sum(d%nmin - d%nbar)
    r = 100.0_dp*log(d(2:)%close/d(:n-1)%close)
    on = 100.0_dp*log(d(2:)%open/d(:n-1)%close)
    print '(a,3f9.4)', "mean squared return: close to close, overnight, open to close", &
        sum(r**2)/(n - 1), sum(on**2)/(n - 1), sum((r - on)**2)/(n - 1)
    lx = log(rv)
    print '(/,a10,3a10,a24)', "minutes", "mean RV", "mean log", "sd log", "autocorr. 1, 5, 20 days"
    do k = 1, 4
        m = sum(lx(:,k))/n
        s = sum((lx(:,k) - m)**2)
        do j = 1, 3
            ac(j) = sum((lx(1+lag(j):,k) - m)*(lx(:n-lag(j),k) - m))/s
        end do
        print '(i10,3f10.4,3f8.3)', step(k), sum(rv(:,k))/n, m, sqrt(s/n), ac
    end do
end program xrealized
