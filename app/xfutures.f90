! Daily returns and realized covariances of futures from 15-minute bars of
! individual contracts (see src/futures.f90 for the format and the rolls).
!
! Usage: xfutures directory [output] [first year] [last year] [roots]
!   output     default futures_daily.csv
!   years      of expiry of the contracts read, default 2009 to 2026
!   roots      separated by commas, default ES,TY,GC,CL,HG,EU,JY
! Returns are from 16:00 to 16:00 New York time, realized covariances from 9:30
! to 16:00. Bars from a vendor are usually licensed, and so is what is made from
! them: .gitignore has futures_*.csv.
program xfutures
    use kind_mod, only: dp
    use futures
    implicit none
    character(len=300) :: dir, out, arg
    character(len=8), allocatable :: names(:)
    type(futures_root), allocatable :: r(:)
    integer, allocatable :: dates(:), held(:,:)
    real(dp), allocatable :: y(:,:), x(:,:,:), rv(:), z(:)
    logical, allocatable :: ok(:,:), good(:)
    integer :: y1, y2, p, i, n
    real(dp) :: m, s

    call get_command_argument(1, dir)
    if (dir == "") error stop "usage: xfutures directory [output] [first year] [last year] [roots]"
    out = "futures_daily.csv"; y1 = 2009; y2 = 2026
    call get_command_argument(2, arg); if (arg /= "") out = arg
    call get_command_argument(3, arg); if (arg /= "") read (arg, *) y1
    call get_command_argument(4, arg); if (arg /= "") read (arg, *) y2
    call get_command_argument(5, arg); if (arg == "") arg = "ES,TY,GC,CL,HG,EU,JY"
    p = 1
    do i = 1, len_trim(arg)
        if (arg(i:i) == ",") p = p + 1
    end do
    allocate(names(p), r(p))
    read (arg, *) names
    do i = 1, p
        call read_contracts(trim(dir), trim(names(i)), y1, y2, r(i))
    end do
    call trading_days(r, dates)
    n = size(dates)
    if (n < 30) error stop "xfutures: too few days"
    allocate(held(n,p), y(n,p), x(nslot,n,p), ok(n,p))
    do i = 1, p
        call held_contracts(r(i), dates, held(:,i))
        call day_returns(r(i), dates, held(:,i), y(:,i), x(:,:,i), ok(:,i))
    end do
    good = all(ok, dim=2)
    call write_daily(trim(out), names, dates, y, x, good)
    print '(i0,a,i0,a,i0,a,i0,a)', count(good), " returns from ", dates(findloc(good, .true., dim=1)), " to ", &
        dates(findloc(good, .true., dim=1, back=.true.)), "; ", count(.not. good(2:)), " left out for a missing price"
    print '(/,a)', "Percentage returns; RV is the realized variance from 9:30 to 16:00."
    print '(a8,2a10,3a10,2a13)', "", "contracts", "rolls", "mean/yr", "sd", "largest", "RV/variance", "days RV = 0"
    do i = 1, p
        z = pack(y(:,i), good)
        rv = pack(sum(x(:,:,i)**2, dim=1), good)
        m = sum(z)/size(z)
        s = sqrt(sum((z - m)**2)/(size(z) - 1))
        print '(a8,2i10,3f10.3,f13.3,i13)', names(i), size(r(i)%c), count(held(3:,i) /= held(2:n-1,i)), &
            252.0_dp*m, s, maxval(abs(z)), sum(rv)/size(rv)/s**2, count(rv <= 0.0_dp)
    end do
end program xfutures
