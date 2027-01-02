! A factor stochastic volatility model for several series of returns, after
! Yamauchi and Omori (2021) without their realized measures:
!
!   y_t = B*f_t + e_t,   p series, q factors
!   f_jt and e_it are independent univariate stochastic volatility processes of
!   sv_general: the factors with next-day leverage, the e without, and either
!   with normal or t errors.
!
! Given the factors and B the series separate, so each sweep applies gsv_sweep to
! each e_i and f_j, then draws the factors and the rows of B, which are normal.
!
! Differences from the paper:
! - B is not lower triangular with a unit diagonal. That form makes the
!   covariance of the first two series a constant times one variance, so it
!   could never change sign. Here factor j only has loading 1 on one series, its
!   anchor, and all other loadings are free. What tells the factors apart is that
!   their variances move differently. The labels can still switch in principle;
!   compare runs from different seeds.
! - The factors have mean zero and no autoregression. Demean the returns.
! - Each sweep also moves the scale of each factor: f_j times c and the free
!   loadings of column j divided by c.
module factor_sv
    use kind_mod,   only: dp
    use sv_rng,     only: rng_state, runif, rnorm, rgamma
    use sv_general, only: gsv_model, gsv_params, gsv_prior, gsv_options, gsv_chain, gsv_init, gsv_sweep, &
        gsv_simulate, gsv_simulate_y, gsv_simulate_prior, shock_mean, tail_none, tail_t
    implicit none
    private
    public :: fsv_model, fsv_prior, fsv_options, fsv_chain, fsv_result
    public :: fsv_params, fsv_posterior_mean, fsv_filter
    public :: fsv_init, fsv_sweep, fsv_fit, fsv_cov, fsv_simulate_prior, fsv_simulate_y, nfpar, fpar_names

    integer, parameter :: nfpar = 5
    character(len=6), parameter :: fpar_names(nfpar) = ["mu    ", "phi   ", "sigma ", "rho   ", "nu    "]

    type :: fsv_model
        integer, allocatable :: anchor(:)        ! the series with loading 1, for each factor
        type(gsv_model) :: f = gsv_model(leverage=.true.)
        type(gsv_model) :: e = gsv_model(leverage=.false.)
    end type fsv_model

    type :: fsv_prior
        ! For returns with a variance near one.
        type(gsv_prior) :: f = gsv_prior(mu_mean=-1.0_dp, mu_var=4.0_dp)
        type(gsv_prior) :: e = gsv_prior(mu_mean=-1.0_dp, mu_var=4.0_dp)
        real(dp) :: b_mean = 0.0_dp, b_var = 1.0_dp
    end type fsv_prior

    type :: fsv_options
        integer :: nburn = 3000, nkeep = 10000
        integer :: nscale = 3                    ! scale moves per sweep
        type(gsv_options) :: sv
    end type fsv_options

    type :: fsv_chain
        type(gsv_chain), allocatable :: e(:), f(:)
        real(dp), allocatable :: b(:,:)          ! (p,q)
        real(dp), allocatable :: x(:,:)          ! the factors (n,q)
        real(dp), allocatable :: sc(:)           ! step sizes of the scale moves
        logical :: adapting = .true.
    end type fsv_chain

    type :: fsv_params
        real(dp), allocatable :: b(:,:)          ! (p,q)
        real(dp), allocatable :: e(:,:), f(:,:)  ! (nfpar,p), (nfpar,q); nu = 0 is normal
    end type fsv_params

    type :: fsv_result
        type(fsv_model) :: model
        real(dp), allocatable :: b(:,:,:)        ! draws (nkeep,p,q)
        real(dp), allocatable :: e(:,:,:)        ! draws (nkeep,nfpar,p)
        real(dp), allocatable :: f(:,:,:)        ! draws (nkeep,nfpar,q)
        real(dp), allocatable :: cov(:,:,:)      ! posterior mean covariance (p,p,n)
        real(dp), allocatable :: x(:,:)          ! posterior mean factors (n,q)
        real(dp), allocatable :: vf(:,:)         ! posterior mean factor variances (n,q)
        real(dp) :: accept_block = 1.0_dp        ! the lowest of the series
    end type fsv_result

contains

    subroutine check_model(md, p)
        type(fsv_model), intent(in) :: md
        integer, intent(in) :: p
        integer :: j, q
        if (.not. allocated(md%anchor)) error stop "factor_sv: needs the anchors"
        q = size(md%anchor)
        if (q < 1 .or. q >= p) error stop "factor_sv: needs fewer factors than series"
        do j = 1, q
            if (md%anchor(j) < 1 .or. md%anchor(j) > p .or. count(md%anchor == md%anchor(j)) > 1) &
                error stop "factor_sv: bad anchors"
        end do
        if (md%e%leverage .or. any([md%e%nc, md%f%nc] /= 1) .or. any([md%e%mean, md%f%mean, &
            md%e%rv, md%f%rv] /= 0) .or. any([md%e%tail, md%f%tail] /= tail_none .and. &
            [md%e%tail, md%f%tail] /= tail_t)) error stop "factor_sv: not available in this model"
    end subroutine check_model

    subroutine fsv_init(ch, md, y, opt)
        type(fsv_chain), intent(out) :: ch
        type(fsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:,:)           ! (n,p)
        type(fsv_options), intent(in) :: opt
        integer :: i, j, p, q
        p = size(y, 2)
        call check_model(md, p)
        q = size(md%anchor)
        allocate(ch%e(p), ch%f(q), ch%b(p,q), ch%x(size(y,1),q), ch%sc(q))
        ch%sc = 0.05_dp
        ! half of each anchor to its factor, simple regressions for the rest
        do j = 1, q
            ch%x(:,j) = 0.7_dp*y(:,md%anchor(j))
            do i = 1, p
                ch%b(i,j) = sum(y(:,i)*ch%x(:,j))/sum(ch%x(:,j)**2)/q
            end do
            ch%b(md%anchor(j),j) = 1.0_dp
        end do
        do j = 1, q
            call gsv_init(ch%f(j), md%f, ch%x(:,j), opt%sv)
        end do
        do i = 1, p
            call gsv_init(ch%e(i), md%e, y(:,i) - matmul(ch%x, ch%b(i,:)), opt%sv)
        end do
    end subroutine fsv_init

    subroutine fsv_sweep(rng, md, y, opt, pr, ch)
        type(rng_state), intent(inout) :: rng
        type(fsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:,:)
        type(fsv_options), intent(in) :: opt
        type(fsv_prior), intent(in) :: pr
        type(fsv_chain), intent(inout) :: ch
        integer :: i, j
        do i = 1, size(ch%e)
            call gsv_sweep(rng, md%e, y(:,i) - matmul(ch%x, ch%b(i,:)), opt%sv, pr%e, ch%e(i))
        end do
        do j = 1, size(ch%f)
            call gsv_sweep(rng, md%f, ch%x(:,j), opt%sv, pr%f, ch%f(j))
        end do
        call draw_factors(rng, md, y, ch)
        call draw_loadings(rng, md, y, pr, ch)
        do i = 1, opt%nscale
            call move_scale(rng, md, y, pr, ch)
        end do
    end subroutine fsv_sweep

    pure function scale2(c) result(s)
        ! Variances of the returns of one univariate chain, given the states.
        type(gsv_chain), intent(in) :: c
        real(dp) :: s(size(c%g))
        s = exp(c%p%mu + c%a(:,1) + c%g)*c%lam
    end function scale2

    subroutine draw_factors(rng, md, y, ch)
        ! The factors of each day are normal given B and the volatilities. With
        ! leverage their mean depends on the next day's volatility shock.
        type(rng_state), intent(inout) :: rng
        type(fsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:,:)
        type(fsv_chain), intent(inout) :: ch
        real(dp) :: se(size(y,1),size(y,2))
        real(dp), dimension(size(y,1),size(ch%f)) :: m, d
        real(dp) :: v(size(y,1)), r(size(y,1)), s(size(y,1))
        real(dp) :: prec(size(ch%f),size(ch%f)), c(size(ch%f))
        integer :: t, i, j, k, q
        q = size(ch%f)
        do i = 1, size(ch%e)
            se(:,i) = scale2(ch%e(i))
        end do
        do j = 1, q
            call shock_mean(md%f, ch%f(j)%p, ch%f(j)%a, v, r)
            s = scale2(ch%f(j))
            m(:,j) = sqrt(s)*v
            d(:,j) = s*(1.0_dp - r)
        end do
        do t = 1, size(y, 1)
            do j = 1, q
                do k = 1, j
                    prec(j,k) = sum(ch%b(:,j)*ch%b(:,k)/se(t,:))
                end do
                prec(j,j) = prec(j,j) + 1.0_dp/d(t,j)
                c(j) = m(t,j)/d(t,j) + sum(ch%b(:,j)*y(t,:)/se(t,:))
            end do
            call rnorm_prec(rng, prec, c, ch%x(t,:))
        end do
    end subroutine draw_factors

    subroutine draw_loadings(rng, md, y, pr, ch)
        ! Row by row: a regression with known variances.
        type(rng_state), intent(inout) :: rng
        type(fsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:,:)
        type(fsv_prior), intent(in) :: pr
        type(fsv_chain), intent(inout) :: ch
        real(dp) :: w(size(y,1)), r(size(y,1))
        real(dp), allocatable :: prec(:,:), c(:), z(:)
        integer, allocatable :: free(:)
        integer :: i, j, k, q, nf
        q = size(ch%f)
        do i = 1, size(ch%e)
            free = pack([(j, j=1, q)], md%anchor /= i)
            nf = size(free)
            if (nf == 0) cycle
            r = y(:,i)
            do j = 1, q
                if (md%anchor(j) == i) r = r - ch%x(:,j)
            end do
            w = 1.0_dp/scale2(ch%e(i))
            allocate(prec(nf,nf), c(nf), z(nf))
            do j = 1, nf
                do k = 1, j
                    prec(j,k) = sum(w*ch%x(:,free(j))*ch%x(:,free(k)))
                end do
                prec(j,j) = prec(j,j) + 1.0_dp/pr%b_var
                c(j) = sum(w*ch%x(:,free(j))*r) + pr%b_mean/pr%b_var
            end do
            call rnorm_prec(rng, prec, c, z)
            ch%b(i,free) = z
            deallocate(prec, c, z)
        end do
    end subroutine draw_loadings

    subroutine move_scale(rng, md, y, pr, ch)
        ! f_j -> exp(d)*f_j, mu_j -> mu_j + 2d, free loadings -> exp(-d) times.
        ! Only the anchor's residuals and the priors change. The Jacobian of the
        ! factors cancels with their density, that of the loadings stays.
        type(rng_state), intent(inout) :: rng
        type(fsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:,:)
        type(fsv_prior), intent(in) :: pr
        type(fsv_chain), intent(inout) :: ch
        real(dp) :: r(size(y,1)), w(size(y,1)), d, lr, mu, bj(size(ch%e))
        integer :: j, i, p
        logical :: acc
        p = size(ch%e)
        do j = 1, size(ch%f)
            i = md%anchor(j)
            d = ch%sc(j)*rnorm(rng)
            r = y(:,i) - matmul(ch%x, ch%b(i,:))
            w = 1.0_dp/scale2(ch%e(i))
            mu = ch%f(j)%p%mu
            bj = exp(-d)*ch%b(:,j)
            bj(i) = 1.0_dp
            lr = -0.5_dp*sum(w*((r - (exp(d) - 1.0_dp)*ch%x(:,j))**2 - r**2)) &
                - 0.5_dp*((mu + 2.0_dp*d - pr%f%mu_mean)**2 - (mu - pr%f%mu_mean)**2)/pr%f%mu_var &
                - 0.5_dp*sum((bj - pr%b_mean)**2 - (ch%b(:,j) - pr%b_mean)**2)/pr%b_var - (p - 1)*d
            acc = log(runif(rng)) < lr
            if (acc) then
                ch%x(:,j) = exp(d)*ch%x(:,j)
                ch%f(j)%p%mu = mu + 2.0_dp*d
                ch%b(:,j) = bj
            end if
            if (ch%adapting) ch%sc(j) = &
                min(ch%sc(j)*exp(0.05_dp*(merge(1.0_dp, 0.0_dp, acc) - 0.4_dp)), 2.0_dp)
        end do
    end subroutine move_scale

    subroutine rnorm_prec(rng, a, c, x)
        ! x ~ N(a**(-1)*c, a**(-1)); only the lower triangle of a is used.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: a(:,:), c(:)
        real(dp), intent(out) :: x(:)
        real(dp) :: l(size(c),size(c))
        integer :: i, j, n
        n = size(c)
        do j = 1, n
            l(j,j) = sqrt(a(j,j) - sum(l(j,1:j-1)**2))
            do i = j + 1, n
                l(i,j) = (a(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
            end do
        end do
        do i = 1, n
            x(i) = (c(i) - sum(l(i,1:i-1)*x(1:i-1)))/l(i,i)
        end do
        do i = 1, n
            x(i) = x(i) + rnorm(rng)
        end do
        do i = n, 1, -1
            x(i) = (x(i) - sum(l(i+1:n,i)*x(i+1:n)))/l(i,i)
        end do
    end subroutine rnorm_prec

    pure function fsv_cov(ch, t) result(c)
        ! Covariance matrix of the returns of day t given its log variances.
        type(fsv_chain), intent(in) :: ch
        integer, intent(in) :: t
        real(dp) :: c(size(ch%e),size(ch%e))
        integer :: i, j, k
        c = 0.0_dp
        do j = 1, size(ch%f)
            do k = 1, size(ch%e)
                c(:,k) = c(:,k) + day_var(ch%f(j), t)*ch%b(:,j)*ch%b(k,j)
            end do
        end do
        do i = 1, size(ch%e)
            c(i,i) = c(i,i) + day_var(ch%e(i), t)
        end do
    end function fsv_cov

    pure real(dp) function day_var(c, t) result(v)
        type(gsv_chain), intent(in) :: c
        integer, intent(in) :: t
        v = exp(c%p%mu + c%a(t,1) + c%g(t))
        if (c%p%tail > 0.0_dp) v = v*c%p%tail/(c%p%tail - 2.0_dp)      ! t errors
    end function day_var

    subroutine fsv_fit(rng, md, y, opt, pr, res)
        type(rng_state), intent(inout) :: rng
        type(fsv_model), intent(in) :: md
        real(dp), intent(in) :: y(:,:)           ! (n,p), demeaned, variances near one
        type(fsv_options), intent(in) :: opt
        type(fsv_prior), intent(in) :: pr
        type(fsv_result), intent(out) :: res
        type(fsv_chain) :: ch
        integer :: i, j, t, n, p, q
        n = size(y, 1)
        p = size(y, 2)
        call fsv_init(ch, md, y, opt)
        q = size(md%anchor)
        ch%e%correct = .false.        ! find the right region first, as gsv_fit does
        ch%f%correct = .false.
        do i = 1, opt%nburn
            if (i > opt%nburn/3) then
                ch%e%correct = .true.
                ch%f%correct = .true.
            end if
            call fsv_sweep(rng, md, y, opt, pr, ch)
        end do
        ch%adapting = .false.
        ch%e%adapting = .false.
        ch%f%adapting = .false.
        ch%e%nblk = 0; ch%e%nblk_acc = 0
        ch%f%nblk = 0; ch%f%nblk_acc = 0
        res%model = md
        allocate(res%b(opt%nkeep,p,q), res%e(opt%nkeep,nfpar,p), res%f(opt%nkeep,nfpar,q))
        allocate(res%cov(p,p,n), res%x(n,q), res%vf(n,q))
        res%cov = 0.0_dp
        res%x = 0.0_dp
        res%vf = 0.0_dp
        do i = 1, opt%nkeep
            call fsv_sweep(rng, md, y, opt, pr, ch)
            res%b(i,:,:) = ch%b
            do j = 1, p
                res%e(i,:,j) = pars(ch%e(j)%p)
            end do
            do j = 1, q
                res%f(i,:,j) = pars(ch%f(j)%p)
                do t = 1, n
                    res%vf(t,j) = res%vf(t,j) + day_var(ch%f(j), t)/opt%nkeep
                end do
            end do
            do t = 1, n
                res%cov(:,:,t) = res%cov(:,:,t) + fsv_cov(ch, t)/opt%nkeep
            end do
            res%x = res%x + ch%x/opt%nkeep
        end do
        res%accept_block = min(minval(real(ch%e%nblk_acc, dp)/max(ch%e%nblk, 1)), &
            minval(real(ch%f%nblk_acc, dp)/max(ch%f%nblk, 1)))
    end subroutine fsv_fit

    pure function pars(p) result(d)
        type(gsv_params), intent(in) :: p
        real(dp) :: d(nfpar)
        d = [p%mu, p%phi(1), p%sigma(1), p%rho(1), p%tail]
    end function pars

    pure function fsv_posterior_mean(res) result(d)
        type(fsv_result), intent(in) :: res
        type(fsv_params) :: d
        d%b = sum(res%b, dim=1)/size(res%b, 1)
        d%e = sum(res%e, dim=1)/size(res%e, 1)
        d%f = sum(res%f, dim=1)/size(res%f, 1)
    end function fsv_posterior_mean

    subroutine fsv_filter(rng, d, y, m, h, score)
        ! Particle filter with m particles and fixed parameters. The particles
        ! are the log variances and the lambdas of the t errors; the factors are
        ! integrated out of the density of the returns, then drawn, because the
        ! next variances depend on them through the leverage.
        ! h(:,:,t): covariance matrix forecast on day t-1; score(t): log density.
        type(rng_state), intent(inout) :: rng
        type(fsv_params), intent(in) :: d
        real(dp), intent(in) :: y(:,:)           ! (n,p)
        integer, intent(in) :: m
        real(dp), intent(out) :: h(:,:,:), score(:)
        real(dp), dimension(size(d%b,1)+size(d%b,2),m) :: lv, new, s2
        real(dp), dimension(size(d%b,1)+size(d%b,2)) :: vm, inf
        real(dp) :: par(nfpar,size(d%b,1)+size(d%b,2)), w(m), mx, u, cum, tot, f(size(d%b,2)), z
        integer :: t, i, j, k, a, p, q
        p = size(d%b, 1)
        q = size(d%b, 2)
        par(:,1:p) = d%e
        par(:,p+1:) = d%f
        do k = 1, p + q
            inf(k) = 1.0_dp
            if (par(5,k) > 0.0_dp) inf(k) = par(5,k)/(par(5,k) - 2.0_dp)
            do a = 1, m
                lv(k,a) = par(1,k) + par(3,k)/sqrt(1.0_dp - par(2,k)**2)*rnorm(rng)
            end do
        end do
        do t = 1, size(y, 1)
            vm = 0.0_dp
            do a = 1, m
                s2(:,a) = exp(lv(:,a))
                vm = vm + s2(:,a)*inf/m
                do k = 1, p + q
                    if (par(5,k) > 0.0_dp) s2(k,a) = s2(k,a)*0.5_dp*par(5,k)/rgamma(rng, 0.5_dp*par(5,k))
                end do
                w(a) = log_density(y(t,:), s2(:,a))
            end do
            h(:,:,t) = 0.0_dp
            do j = 1, q
                do i = 1, p
                    h(:,i,t) = h(:,i,t) + vm(p+j)*d%b(:,j)*d%b(i,j)
                end do
            end do
            do i = 1, p
                h(i,i,t) = h(i,i,t) + vm(i)
            end do
            mx = maxval(w)
            w = exp(w - mx)
            tot = sum(w)
            score(t) = mx + log(tot/m)
            ! systematic resampling, then the factors and the next variances
            u = runif(rng)
            a = 1
            cum = w(1)
            do i = 1, m
                do while (cum*m < (i - 1 + u)*tot .and. a < m)
                    a = a + 1
                    cum = cum + w(a)
                end do
                call draw_f(y(t,:), s2(:,a), f)
                do k = 1, p + q
                    z = rnorm(rng)
                    if (k > p) z = par(4,k)*f(k-p)/sqrt(s2(k,a)) + sqrt(1.0_dp - par(4,k)**2)*z
                    new(k,i) = par(1,k) + par(2,k)*(lv(k,a) - par(1,k)) + par(3,k)*z
                end do
            end do
            lv = new
        end do
    contains
        subroutine precision_of_f(yt, s, prec, c)
            ! given the returns and the variances
            real(dp), intent(in) :: yt(:), s(:)
            real(dp), intent(out) :: prec(:,:), c(:)
            integer :: j, k
            do j = 1, q
                do k = 1, j
                    prec(j,k) = sum(d%b(:,j)*d%b(:,k)/s(:p))
                end do
                prec(j,j) = prec(j,j) + 1.0_dp/s(p+j)
                c(j) = sum(d%b(:,j)*yt/s(:p))
            end do
        end subroutine precision_of_f

        real(dp) function log_density(yt, s) result(g)
            ! N(0, B*diag(s(p+1:))*B' + diag(s(:p)))
            real(dp), intent(in) :: yt(:), s(:)
            real(dp) :: l(q,q), prec(q,q), c(q), x(q)
            integer :: i, j
            call precision_of_f(yt, s, prec, c)
            g = -0.5_dp*(p*log(2.0_dp*acos(-1.0_dp)) + sum(log(s)) + sum(yt**2/s(:p)))
            do j = 1, q
                l(j,j) = sqrt(prec(j,j) - sum(l(j,1:j-1)**2))
                do i = j + 1, q
                    l(i,j) = (prec(i,j) - sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
                end do
                x(j) = (c(j) - sum(l(j,1:j-1)*x(1:j-1)))/l(j,j)
                g = g - log(l(j,j)) + 0.5_dp*x(j)**2
            end do
        end function log_density

        subroutine draw_f(yt, s, x)
            real(dp), intent(in) :: yt(:), s(:)
            real(dp), intent(out) :: x(:)
            real(dp) :: prec(q,q), c(q)
            call precision_of_f(yt, s, prec, c)
            call rnorm_prec(rng, prec, c, x)
        end subroutine draw_f
    end subroutine fsv_filter

    subroutine fsv_simulate_prior(rng, md, pr, n, ch)
        ! Parameters, volatilities and factors for n days. ch must be from
        ! fsv_init with data of this size.
        type(rng_state), intent(inout) :: rng
        type(fsv_model), intent(in) :: md
        type(fsv_prior), intent(in) :: pr
        integer, intent(in) :: n
        type(fsv_chain), intent(inout) :: ch
        real(dp) :: dum(n)
        integer :: i, j
        do i = 1, size(ch%e)
            call gsv_simulate_prior(rng, md%e, pr%e, ch%e(i)%p)
            call gsv_simulate(rng, md%e, ch%e(i)%p, dum, ch%e(i)%a, ch%e(i)%g, ch%e(i)%lam)
            do j = 1, size(ch%f)
                ch%b(i,j) = pr%b_mean + sqrt(pr%b_var)*rnorm(rng)
                if (md%anchor(j) == i) ch%b(i,j) = 1.0_dp
            end do
        end do
        do j = 1, size(ch%f)
            call gsv_simulate_prior(rng, md%f, pr%f, ch%f(j)%p)
            call gsv_simulate(rng, md%f, ch%f(j)%p, ch%x(:,j), ch%f(j)%a, ch%f(j)%g, ch%f(j)%lam)
        end do
    end subroutine fsv_simulate_prior

    subroutine fsv_simulate_y(rng, md, ch, y)
        ! Returns given everything in the chain.
        type(rng_state), intent(inout) :: rng
        type(fsv_model), intent(in) :: md
        type(fsv_chain), intent(in) :: ch
        real(dp), intent(out) :: y(:,:)
        integer :: i
        do i = 1, size(ch%e)
            call gsv_simulate_y(rng, md%e, ch%e(i)%p, ch%e(i)%a, ch%e(i)%g, ch%e(i)%lam, y(:,i))
            y(:,i) = y(:,i) + matmul(ch%x, ch%b(i,:))
        end do
    end subroutine fsv_simulate_y

end module factor_sv
