! In which order should series enter a Cholesky model with drifting coefficients,
! and do drifting coefficients help? All orders are scored by their day-ahead
! predictive densities, with the filter of src/dlm_cholesky.f90.
!
! Usage: xorder [file] [series] [last training date] [days not scored]
!   file     from xfutures                       (default futures_daily.csv)
!   series   at most 8          (default ES,TY,GC,CL,EU,JY,HG); the order given is
!            also reported by itself
!   last training date, yyyymmdd                 (default 20171231)
!   days not scored at the start                 (default 250)
! Discount factors and orders are chosen on the training days only, and then
! scored on the later days. Means and standard deviations are of the former.
program xorder
    use kind_mod,     only: dp
    use futures,      only: read_daily
    use dlm_cholesky, only: dlm_scores
    implicit none
    integer, parameter :: nd = 9, nb = 4, ntop = 10
    real(dp), parameter :: delta(nd) = [1.0_dp, 0.998_dp, 0.995_dp, 0.99_dp, 0.98_dp, 0.97_dp, 0.96_dp, 0.95_dp, 0.93_dp]
    real(dp), parameter :: beta(nb) = [0.96_dp, 0.94_dp, 0.92_dp, 0.90_dp]
    character(len=300) :: file, arg
    character(len=8), allocatable :: names(:)
    integer, allocatable :: dates(:), perm(:,:), idx(:)
    real(dp), allocatable :: y(:,:), v(:,:,:), sc(:,:,:), tot(:,:,:), tr(:), te(:), a(:), b(:), avg(:)
    integer :: last, skip, p, n, n1, i, k, id, ib, nperm, best(2)
    real(dp) :: m, s, top

    file = "futures_daily.csv"; last = 20171231; skip = 250
    call get_command_argument(1, arg); if (arg /= "") file = arg
    call get_command_argument(2, arg); if (arg == "") arg = "ES,TY,GC,CL,EU,JY,HG"
    p = 1
    do i = 1, len_trim(arg)
        if (arg(i:i) == ",") p = p + 1
    end do
    if (p < 2 .or. p > 8) error stop "xorder: two to eight series"
    allocate(names(p))
    read (arg, *) names
    call get_command_argument(3, arg); if (arg /= "") read (arg, *) last
    call get_command_argument(4, arg); if (arg /= "") read (arg, *) skip
    call read_daily(trim(file), names, dates, y, v)
    n = size(dates)
    n1 = count(dates <= last)
    if (n1 <= skip .or. n1 >= n) error stop "xorder: no training or no test days"
    do i = 1, p
        m = sum(y(:n1,i))/n1
        s = sqrt(sum((y(:n1,i) - m)**2)/n1)
        y(:,i) = (y(:,i) - m)/s
    end do
    call permutations(p, perm)            ! the first is the order given
    nperm = size(perm, 2)
    allocate(sc(n,0:2**p-1,p), tr(nperm), te(nperm))
    print '(i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)', nperm, " orders of ", p, " series; ", n1 - skip, " training days to ", &
        dates(n1), ", ", n - n1, " test days to ", dates(n), ". Higher scores are better."

    print '(/,a)', "Log scores by discount factors: delta for coefficients (1 = constant), beta for variances"
    print '(2a7,a12,3a9,a14,2a9)', "delta", "beta", "train best", "median", "worst", "given", "test: chosen", "median", "given"
    best = 0
    top = -huge(top)
    do id = 1, nd
        do ib = 1, nb
            call score_orders(delta(id), beta(ib))
            k = maxloc(tr, dim=1)
            print '(2f7.3,f12.1,3f9.1,f14.1,2f9.1)', delta(id), beta(ib), tr(k), median(tr), minval(tr), tr(1), &
                te(k), median(te), te(1)
            if (median(tr) > top) then
                top = median(tr)
                best = [id, ib]
            end if
        end do
    end do

    ! the median order, so that the choice does not rest on one lucky order
    call score_orders(delta(best(1)), beta(best(2)))
    call sort_down(tr, idx)
    print '(/,2(a,f6.3))', "Best for the median order in training: delta", delta(best(1)), ", beta", beta(best(2))
    print '(a6,3a10,2x,a)', "rank", "train", "test", "test rank", "order"
    do i = 1, nperm
        if (i > ntop .and. i <= nperm - 3 .and. idx(i) /= 1) cycle
        k = idx(i)
        print '(i6,2f10.1,i10,2x,a,*(a4))', i, tr(k), te(k), 1 + count(te > te(k)), merge("given ", "      ", k == 1), &
            (names(perm(ib,k)), ib=1, p)
    end do
    print '(a,f6.3)', "correlation of training and test scores over orders", &
        corr(tr, te)
    allocate(a(n-n1), b(n-n1), avg(n-n1))
    avg = mixture(idx(:ntop))
    a = daily(idx(1))
    print '(/,a)', "Test days: difference of log score, and t statistic"
    call compare("training best - given", a, daily(1))
    call compare("average of best 10 - given", avg, daily(1))
    call compare("average of best 10 - training best", avg, a)
    call compare("average of all - given", mixture([(i, i=1, nperm)]), daily(1))
    b = daily(1)
    call score_orders(1.0_dp, beta(best(2)))
    call compare("given: drifting - constant", b, daily(1))

contains

    subroutine score_orders(d, be)
        ! Every regression of i on a set of others, then every order.
        real(dp), intent(in) :: d, be
        integer :: i, set, j
        integer, allocatable :: w(:)
        do i = 1, p
            do set = 0, 2**p - 1
                if (btest(set, i - 1)) cycle
                w = pack([(j, j=1, p)], [(btest(set, j-1), j=1, p)])
                call dlm_scores(y(:,i), y(:,w), d, be, sc(:,set,i))
            end do
        end do
        if (.not. allocated(tot)) allocate(tot(0:2**p-1,p,2))
        do i = 1, p
            do set = 0, 2**p - 1
                if (btest(set, i - 1)) cycle
                tot(set,i,1) = sum(sc(skip+1:n1,set,i))
                tot(set,i,2) = sum(sc(n1+1:,set,i))
            end do
        end do
        do j = 1, nperm
            tr(j) = 0.0_dp
            te(j) = 0.0_dp
            set = 0
            do i = 1, p
                tr(j) = tr(j) + tot(set,perm(i,j),1)
                te(j) = te(j) + tot(set,perm(i,j),2)
                set = ibset(set, perm(i,j) - 1)
            end do
        end do
    end subroutine score_orders

    function daily(k) result(f)
        ! Joint log scores of the test days for order k.
        integer, intent(in) :: k
        real(dp) :: f(n-n1)
        integer :: i, set
        f = 0.0_dp
        set = 0
        do i = 1, p
            f = f + sc(n1+1:,set,perm(i,k))
            set = ibset(set, perm(i,k) - 1)
        end do
    end function daily

    function mixture(w) result(f)
        ! Log of the average density over the orders w.
        integer, intent(in) :: w(:)
        real(dp) :: f(n-n1), g(n-n1), mx(n-n1)
        integer :: i
        mx = daily(w(1))
        f = 0.0_dp
        do i = 1, size(w)
            g = daily(w(i))
            f = f + exp(min(g - mx, 600.0_dp))
        end do
        f = mx + log(f/size(w))
    end function mixture

    subroutine compare(label, f, g)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: f(:), g(:)
        real(dp) :: d(size(f)), m
        d = f - g
        m = sum(d)/size(d)
        print '(a40,f9.1,f8.2)', label, sum(d), m/sqrt(sum((d - m)**2)/(real(size(d), dp)*(size(d) - 1)))
    end subroutine compare

    subroutine permutations(p, q)
        ! In lexicographic order.
        integer, intent(in) :: p
        integer, allocatable, intent(out) :: q(:,:)
        integer :: c(p), i, j, k, m, t
        m = product([(i, i=1, p)])
        allocate(q(p,m))
        c = [(i, i=1, p)]
        do k = 1, m
            q(:,k) = c
            do i = p - 1, 1, -1
                if (c(i) < c(i+1)) exit
            end do
            if (i == 0) exit
            do j = p, i + 1, -1
                if (c(j) > c(i)) exit
            end do
            t = c(i); c(i) = c(j); c(j) = t
            c(i+1:) = c(p:i+1:-1)
        end do
    end subroutine permutations

    subroutine sort_down(x, idx)
        use sv_diagnostics, only: sort_index
        real(dp), intent(in) :: x(:)
        integer, allocatable, intent(out) :: idx(:)
        allocate(idx(size(x)))
        call sort_index(-x, idx)
    end subroutine sort_down

    real(dp) function median(x) result(m)
        real(dp), intent(in) :: x(:)
        integer, allocatable :: w(:)
        call sort_down(x, w)
        m = x(w((size(x) + 1)/2))
    end function median

    pure real(dp) function corr(a, b) result(r)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: u(size(a)), w(size(a))
        u = a - sum(a)/size(a)
        w = b - sum(b)/size(b)
        r = sum(u*w)/sqrt(sum(u**2)*sum(w**2))
    end function corr

end program xorder
