! Daily returns and realized covariances of futures from files of 15-minute bars,
! one file per contract, named root, month letter, two-digit year: ESZ24.txt.
! The files have no header and lines such as
!   09/27/2009,18:00,66.15,66.49,66.15,66.39,397
! that is start of the bar in New York time, open, high, low, close, volume, in
! order of time. Only the 26 bars from 9:30 to 16:00 are used.
!
! Contracts are joined without the false returns of continuous files: the
! return from one day to the next is always that of a single contract, the one
! with the most volume on the first day, and it never goes back to an earlier
! expiry.
module futures
    use kind_mod, only: dp
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    private
    public :: nslot, futures_root, read_contracts, trading_days, held_contracts
    public :: day_returns, write_daily, read_daily

    integer, parameter :: nslot = 26, min_bars = 20
    integer, parameter :: max_live = 4                ! nearest expiries considered
    character(len=12), parameter :: months = "FGHJKMNQUVXZ"

    type :: contract
        integer, allocatable :: date(:)               ! yyyymmdd
        integer, allocatable :: nbar(:)
        real(dp), allocatable :: p(:,:)               ! (0:nslot, day); p(0) is the open
        real(dp), allocatable :: vol(:)
    end type contract

    type :: futures_root
        character(len=8) :: name = ""
        type(contract), allocatable :: c(:)           ! in order of expiry
    end type futures_root

contains

    subroutine read_contracts(dir, root, y1, y2, r)
        ! All contracts that expire in the years y1 to y2.
        character(len=*), intent(in) :: dir, root
        integer, intent(in) :: y1, y2
        type(futures_root), intent(out) :: r
        type(contract), allocatable :: tmp(:)
        character(len=400) :: file
        integer :: y, m, n
        logical :: there
        allocate(tmp(12*(y2 - y1 + 1)))
        r%name = root
        n = 0
        do y = y1, y2
            do m = 1, 12
                write (file, '(4a,i2.2,a)') trim(dir), "/", trim(root), months(m:m), mod(y, 100), ".txt"
                inquire (file=trim(file), exist=there)
                if (.not. there) cycle
                call read_contract(trim(file), tmp(n+1))
                if (size(tmp(n+1)%date) > 0) n = n + 1
            end do
        end do
        if (n == 0) then
            print '(4a)', "no contracts of ", trim(root), " in ", trim(dir)
            error stop "read_contracts"
        end if
        allocate(r%c(n))
        do m = 1, n
            r%c(m) = tmp(m)
        end do
    end subroutine read_contracts

    subroutine read_contract(file, c)
        character(len=*), intent(in) :: file
        type(contract), intent(out) :: c
        character(len=120) :: line
        integer, allocatable :: date(:), nbar(:)
        real(dp), allocatable :: p(:,:), vol(:)
        real(dp) :: v(5)
        integer :: unit, io, n, mo, d, y, h, mi, k, cur, last
        open (newunit=unit, file=file, status="old", action="read", iostat=io)
        if (io /= 0) error stop "read_contract: cannot open the file"
        allocate(date(200), nbar(200), p(0:nslot,200), vol(200))
        n = 0
        last = 0
        do
            read (unit, '(a)', iostat=io) line
            if (io /= 0 .or. line == "") exit
            read (line, '(i2,1x,i2,1x,i4,1x,i2,1x,i2)', iostat=io) mo, d, y, h, mi
            if (io /= 0) error stop "read_contract: cannot read a time"
            if (mod(mi, 15) /= 0) error stop "read_contract: not 15-minute bars"
            k = 60*h + mi - 570
            if (k < 0 .or. k >= 15*nslot) cycle
            k = k/15 + 1
            read (line(18:), *, iostat=io) v
            if (io /= 0) error stop "read_contract: cannot read a price"
            cur = 10000*y + 100*mo + d
            if (n == 0) then
                call new_day()
            else if (cur < date(n)) then
                error stop "read_contract: bars are not in order"
            else if (cur > date(n)) then
                call new_day()
            end if
            if (k <= last) error stop "read_contract: bars are repeated or not in order"
            if (nbar(n) == 0) p(0:k-1,n) = v(1)
            p(k:,n) = v(4)                     ! kept by later slots without trades
            nbar(n) = nbar(n) + 1
            vol(n) = vol(n) + v(5)
            last = k
        end do
        close (unit)
        c%date = date(:n)
        c%nbar = nbar(:n)
        c%vol = vol(:n)
        allocate(c%p(0:nslot,n))
        c%p(:,:) = p(:,:n)
    contains
        subroutine new_day()
            real(dp), allocatable :: q(:,:)
            if (n == size(date)) then
                date = [date, date]
                nbar = [nbar, nbar]
                vol = [vol, vol]
                allocate(q(0:nslot,2*n))
                q(:,:n) = p(:,:n)
                call move_alloc(q, p)
            end if
            n = n + 1
            date(n) = cur
            nbar(n) = 0
            vol(n) = 0.0_dp
            last = 0
        end subroutine new_day
    end subroutine read_contract

    pure integer function find_day(c, date) result(k)
        ! 0 if there is no such day.
        type(contract), intent(in) :: c
        integer, intent(in) :: date
        integer :: lo, hi
        lo = 1
        hi = size(c%date)
        do while (lo <= hi)
            k = (lo + hi)/2
            if (c%date(k) == date) return
            if (c%date(k) < date) then
                lo = k + 1
            else
                hi = k - 1
            end if
        end do
        k = 0
    end function find_day

    subroutine trading_days(r, dates)
        ! Days on which every root has a contract with at least 20 bars. That
        ! leaves out shortened days; the next return then covers both days.
        type(futures_root), intent(in) :: r(:)
        integer, allocatable, intent(out) :: dates(:)
        integer, parameter :: d0 = 19900101, d1 = 20491231
        integer, allocatable :: cnt(:)
        logical, allocatable :: has(:)
        integer :: i, j, k
        allocate(cnt(d0:d1), has(d0:d1))
        cnt = 0
        do i = 1, size(r)
            has = .false.
            do j = 1, size(r(i)%c)
                do k = 1, size(r(i)%c(j)%date)
                    if (r(i)%c(j)%nbar(k) >= min_bars) has(r(i)%c(j)%date(k)) = .true.
                end do
            end do
            where (has) cnt = cnt + 1
        end do
        allocate(dates(count(cnt == size(r))))
        k = 0
        do i = d0, d1
            if (cnt(i) == size(r)) then
                k = k + 1
                dates(k) = i
            end if
        end do
    end subroutine trading_days

    subroutine held_contracts(r, dates, held)
        ! held(t) is the contract whose return runs from dates(t-1) to dates(t),
        ! chosen by volume on dates(t-1); held(1) = 0.
        type(futures_root), intent(in) :: r
        integer, intent(in) :: dates(:)
        integer, intent(out) :: held(:)
        integer :: t, i, k, cur, best, live
        real(dp) :: v
        held = 0
        cur = 1
        do t = 1, size(dates) - 1
            best = 0
            v = 0.0_dp
            live = 0
            do i = 1, size(r%c)
                if (r%c(i)%date(size(r%c(i)%date)) <= dates(t)) cycle      ! expired
                live = live + 1
                if (live > max_live) exit
                if (i < cur) cycle
                k = find_day(r%c(i), dates(t))
                if (k == 0) cycle
                if (r%c(i)%vol(k) > v) then
                    v = r%c(i)%vol(k)
                    best = i
                end if
            end do
            if (best > 0) cur = best
            held(t+1) = cur
        end do
    end subroutine held_contracts

    subroutine day_returns(r, dates, held, y, x, ok)
        ! y(t): percentage log return from 16:00 on dates(t-1) to 16:00 on
        ! dates(t). x(:,t): the returns of the 26 bars of dates(t), from the same
        ! contract. ok(t) is false if that contract lacks a price for either.
        type(futures_root), intent(in) :: r
        integer, intent(in) :: dates(:), held(:)
        real(dp), intent(out) :: y(:), x(:,:)
        logical, intent(out) :: ok(:)
        integer :: t, k0, k1
        y = ieee_value(1.0_dp, ieee_quiet_nan)
        x = ieee_value(1.0_dp, ieee_quiet_nan)
        ok = .false.
        do t = 2, size(dates)
            if (held(t) == 0) cycle
            associate (c => r%c(held(t)))
                k0 = find_day(c, dates(t-1))
                k1 = find_day(c, dates(t))
                if (k0 == 0 .or. k1 == 0) cycle
                if (min(c%p(nslot,k0), minval(c%p(:,k1))) <= 0.0_dp) cycle
                y(t) = 100.0_dp*log(c%p(nslot,k1)/c%p(nslot,k0))
                x(:,t) = 100.0_dp*log(c%p(1:nslot,k1)/c%p(0:nslot-1,k1))
                ok(t) = .true.
            end associate
        end do
    end subroutine day_returns

    subroutine write_daily(file, names, dates, y, x, ok)
        ! date, the returns R.name, then the realized variances and covariances
        ! V.name.name of the session, in percent squared.
        character(len=*), intent(in) :: file, names(:)
        integer, intent(in) :: dates(:)
        real(dp), intent(in) :: y(:,:), x(:,:,:)      ! (day, series), (slot, day, series)
        logical, intent(in) :: ok(:)
        integer :: unit, t, i, j, p
        p = size(names)
        open (newunit=unit, file=file, status="replace", action="write")
        write (unit, '(a)', advance="no") "date"
        do i = 1, p
            write (unit, '(2a)', advance="no") ",R.", trim(names(i))
        end do
        do i = 1, p
            do j = 1, i
                write (unit, '(4a)', advance="no") ",V.", trim(names(i)), ".", trim(names(j))
            end do
        end do
        write (unit, '(a)') ""
        do t = 1, size(dates)
            if (.not. ok(t)) cycle
            write (unit, '(i0)', advance="no") dates(t)
            do i = 1, p
                write (unit, '(a,es14.7)', advance="no") ",", y(t,i)
            end do
            do i = 1, p
                do j = 1, i
                    write (unit, '(a,es14.7)', advance="no") ",", sum(x(:,t,i)*x(:,t,j))
                end do
            end do
            write (unit, '(a)') ""
        end do
        close (unit)
    end subroutine write_daily

    subroutine read_daily(file, names, dates, y, v)
        ! The returns y(day, series) and realized covariances v(series, series,
        ! day) of the series in names, from a file of write_daily.
        character(len=*), intent(in) :: file, names(:)
        integer, allocatable, intent(out) :: dates(:)
        real(dp), allocatable, intent(out) :: y(:,:), v(:,:,:)
        character(len=8000) :: line
        character(len=20), allocatable :: col(:)
        real(dp), allocatable :: row(:)
        integer :: unit, io, n, nc, i, j, t, p
        integer :: iy(size(names)), iv(size(names),size(names))
        p = size(names)
        open (newunit=unit, file=file, status="old", action="read", iostat=io)
        if (io /= 0) error stop "read_daily: cannot open the file"
        read (unit, '(a)') line
        nc = 1
        do i = 1, len_trim(line)
            if (line(i:i) == ",") nc = nc + 1
        end do
        allocate(col(nc), row(nc))
        read (line, *) col
        do i = 1, p
            iy(i) = find("R."//trim(names(i)))
            if (iy(i) == 0) error stop "read_daily: a series is not in the file"
            do j = 1, p
                iv(i,j) = max(find("V."//trim(names(i))//"."//trim(names(j))), &
                    find("V."//trim(names(j))//"."//trim(names(i))))
                if (iv(i,j) == 0) error stop "read_daily: a covariance is not in the file"
            end do
        end do
        n = 0
        do
            read (unit, '(a)', iostat=io) line
            if (io /= 0 .or. line == "") exit
            n = n + 1
        end do
        allocate(dates(n), y(n,p), v(p,p,n))
        rewind (unit)
        read (unit, '(a)') line
        do t = 1, n
            read (unit, *) row
            dates(t) = nint(row(1))
            y(t,:) = row(iy)
            do j = 1, p
                v(:,j,t) = row(iv(:,j))
            end do
        end do
        close (unit)
    contains
        integer function find(s) result(k)
            character(len=*), intent(in) :: s
            do k = nc, 1, -1
                if (col(k) == s) return
            end do
        end function find
    end subroutine read_daily

end module futures
