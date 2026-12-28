! Returns from a csv file of prices.
module sv_data
    use kind_mod, only: dp
    use csv_mod,  only: read_price_csv
    implicit none
    private
    public :: read_returns

contains

    subroutine read_returns(file, column, nret, dates, y, ybar)
        ! Demeaned log returns in percent (KSC 1998 eq 8), the last nret of
        ! them, or all if nret <= 0. dates(t) is the date of return y(t).
        character(len=*), intent(in) :: file, column
        integer, intent(in) :: nret
        integer, allocatable, intent(out) :: dates(:)
        real(dp), allocatable, intent(out) :: y(:)
        real(dp), intent(out) :: ybar     ! mean that was removed
        integer, allocatable :: d(:)
        character(len=32), allocatable :: cols(:)
        real(dp), allocatable :: v(:,:)
        integer :: n, m
        call read_price_csv(file, d, cols, v, selected_cols=[column])
        n = size(v, 1)
        if (n < 4) error stop "read_returns: too few prices"
        if (any(.not. v(:,1) > 0.0_dp)) error stop "read_returns: missing or nonpositive prices"
        if (any(d(2:) <= d(:n-1))) error stop "read_returns: dates are not increasing"
        m = n - 1
        if (nret > 0) m = min(m, nret)
        y = 100.0_dp*log(v(n-m+1:n, 1)/v(n-m:n-1, 1))
        dates = d(n-m+1:n)
        ybar = sum(y)/m
        y = y - ybar
    end subroutine read_returns

end module sv_data
