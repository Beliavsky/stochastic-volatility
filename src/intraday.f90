! Daily realized variances from one-minute bars of a US stock or fund.
!
! The file has a header line and lines such as
!   2023-03-28 13:30:00+00:00,SPY,395.92,395.99,395.82,395.85,955
! that is start of the bar in UTC, symbol, open, high, low, close, volume, in
! order of time. Only regular trading hours, 9:30 to 16:00 New York time, are
! used; on shortened days, trading ends at 13:00.
module intraday
    use kind_mod, only: dp
    implicit none
    private
    public :: day_bars, read_minute_bars, realized_variance, ny_offset, day_number

    integer, parameter :: full_day = 390, half_day = 210     ! minutes

    type :: day_bars
        integer :: date = 0                   ! yyyymmdd
        integer :: nmin = full_day            ! length of the session
        integer :: nbar = 0                   ! bars present in the session
        real(dp) :: open = 0.0_dp, high = 0.0_dp, low = 0.0_dp, close = 0.0_dp
        real(dp) :: p(0:full_day) = 0.0_dp    ! price at each minute; p(0) is the open
    end type day_bars

contains

    subroutine read_minute_bars(file, days)
        character(len=*), intent(in) :: file
        type(day_bars), allocatable, intent(out) :: days(:)
        type(day_bars), allocatable :: tmp(:)
        character(len=200) :: line
        real(dp) :: b(4,0:full_day-1), v(4)
        logical :: have(0:full_day-1)
        integer :: unit, io, n, date, cur, m, last, c1, c2, k
        open (newunit=unit, file=file, status="old", action="read", iostat=io)
        if (io /= 0) error stop "read_minute_bars: cannot open the file"
        read (unit, '(a)', iostat=io) line
        if (io /= 0) error stop "read_minute_bars: empty file"
        allocate(tmp(100))
        n = 0
        cur = 0
        last = -1
        have = .false.
        do
            read (unit, '(a)', iostat=io) line
            if (io /= 0 .or. line == "") exit
            c1 = index(line, ",")
            if (line(20:25) /= "+00:00" .or. c1 /= 26) error stop "read_minute_bars: times must be in UTC, +00:00"
            call new_york(line(1:19), date, m)
            if (m < 0 .or. m >= full_day) cycle
            c2 = c1 + index(line(c1+1:), ",")
            read (line(c2+1:), *, iostat=io) v
            if (io /= 0) error stop "read_minute_bars: cannot read a price"
            if (.not. (v(3) > 0.0_dp .and. v(3) <= min(v(1), v(4)) .and. v(2) >= max(v(1), v(4)))) &
                error stop "read_minute_bars: inconsistent open, high, low, close"
            if (date /= cur) then
                if (date < cur) error stop "read_minute_bars: bars are not in order"
                if (cur > 0) call finish()
                cur = date
                last = -1
                have = .false.
            end if
            if (m <= last) error stop "read_minute_bars: bars are repeated or not in order"
            last = m
            have(m) = .true.
            b(:,m) = v
        end do
        close (unit)
        if (cur > 0) call finish()
        days = tmp(:n)
    contains
        subroutine finish()
            type(day_bars) :: d
            d%date = cur
            ! after an early close there are only a few late trades
            if (count(have(half_day:)) < 60) d%nmin = half_day
            d%nbar = count(have(:d%nmin-1))
            if (d%nbar < d%nmin/2) then
                print '(a,i0,a,i0,a)', "skipping ", cur, ": only ", d%nbar, " bars"
                return
            end if
            k = findloc(have, .true., dim=1) - 1
            d%open = b(1,k)
            d%p(0:k) = d%open
            do k = k, d%nmin - 1
                d%p(k+1) = d%p(k)             ! no trade: the last price
                if (have(k)) d%p(k+1) = b(4,k)
            end do
            d%close = d%p(d%nmin)
            d%high = maxval(b(2,:d%nmin-1), mask=have(:d%nmin-1))
            d%low = minval(b(3,:d%nmin-1), mask=have(:d%nmin-1))
            if (n == size(tmp)) tmp = [tmp, tmp]
            n = n + 1
            tmp(n) = d
        end subroutine finish
    end subroutine read_minute_bars

    pure real(dp) function realized_variance(d, step) result(rv)
        ! Sum of squared returns in percent over intervals of step minutes from
        ! open to close. step must divide the 210 and 390 minutes of a session.
        type(day_bars), intent(in) :: d
        integer, intent(in) :: step
        integer :: k
        if (mod(half_day, step) /= 0 .or. mod(full_day, step) /= 0) &
            error stop "realized_variance: step must divide 30"
        rv = 0.0_dp
        do k = step, d%nmin, step
            rv = rv + (100.0_dp*log(d%p(k)/d%p(k-step)))**2
        end do
    end function realized_variance

    subroutine new_york(s, date, m)
        ! From yyyy-mm-dd hh:mm:ss UTC to the date in New York and the minutes
        ! after 9:30. Regular hours fall on the same date in both places.
        character(len=19), intent(in) :: s
        integer, intent(out) :: date, m
        integer :: y, mo, d, h, mi, io
        read (s, '(i4,4(1x,i2))', iostat=io) y, mo, d, h, mi
        if (io /= 0) error stop "read_minute_bars: cannot read a time"
        date = 10000*y + 100*mo + d
        m = 60*(h + ny_offset(y, mo, d)) + mi - 570
    end subroutine new_york

    pure integer function ny_offset(y, mo, d) result(h)
        ! New York minus UTC in hours during the trading day: daylight saving
        ! from the second Sunday of March to the first of November (since 2007).
        integer, intent(in) :: y, mo, d
        integer :: k
        h = -5
        if (y < 2007) error stop "ny_offset: dates before 2007 have other rules"
        select case (mo)
        case (4:10)
            h = -4
        case (3)
            k = 8 + mod(7 - mod(day_number(y, 3, 8), 7), 7)
            if (d >= k) h = -4
        case (11)
            k = 1 + mod(7 - mod(day_number(y, 11, 1), 7), 7)
            if (d < k) h = -4
        end select
    end function ny_offset

    pure integer function day_number(y, mo, d) result(n)
        ! Days since a Sunday, in the Gregorian calendar: mod(n, 7) = 0 on Sundays.
        integer, intent(in) :: y, mo, d
        integer :: a, yy, mm
        a = (14 - mo)/12
        yy = y + 4800 - a
        mm = mo + 12*a - 3
        n = d + (153*mm + 2)/5 + 365*yy + yy/4 - yy/100 + yy/400 - 32045 + 1
    end function day_number

end module intraday
