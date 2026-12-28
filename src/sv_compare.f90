! Model comparison: GARCH fits, marginal likelihoods and Bayes factors.
module sv_compare
    use kind_mod,       only: dp
    use bfgs_mod,       only: bfgs_minimize
    use garch_mod,      only: garch_set_data, garch_obj, garch_transform, garch_inv_transform
    use garch_t_mod,    only: garch_t_set_data, garch_t_obj, garch_t_transform, &
                              garch_t_inv_transform
    use linalg_mod,     only: chol_factor, chol_logdet
    use sv_rng,         only: rng_state, runif, rnorm, rgamma
    use sv_types,       only: sv_params, sv_prior, sv_result, log_prior_basic, log_prior_phi, prior_ksc
    use sv_filter,      only: grid_loglik
    use sv_params_draw, only: log_dens_t
    implicit none
    private
    public :: garch_fit_ml, garch_loglik, simulate_garch, garch_log_marglik
    public :: sv_log_marglik, log_kde_at, log_mean_exp, log_bf_no_fat, log_bf_no_leverage
    public :: garch_residuals

contains

    subroutine garch_fit_ml(y, tdist, th, loglik, converged)
        ! Maximum likelihood GARCH(1,1), th = (omega, alpha, beta, nu), started
        ! at the unconditional variance as in KSC footnote 8. Not thread-safe:
        ! the garch-bfgs modules hold the data.
        real(dp), intent(in) :: y(:)
        logical, intent(in) :: tdist
        real(dp), intent(out) :: th(4), loglik
        logical, intent(out) :: converged
        real(dp), parameter :: a0(3) = [0.05_dp, 0.10_dp, 0.03_dp]
        real(dp), parameter :: b0(3) = [0.90_dp, 0.80_dp, 0.96_dp]
        real(dp) :: p(4), f, best, s2, t(4)
        logical :: conv
        integer :: k, it, n
        n = size(y)
        s2 = sum(y**2)/n
        best = huge(1.0_dp)
        converged = .false.
        th = 0.0_dp
        do k = 1, 3
            t = [s2*(1.0_dp - a0(k) - b0(k)), a0(k), b0(k), 8.0_dp]
            if (tdist) then
                call garch_t_set_data(y, n)
                call garch_t_inv_transform(t(1), t(2), t(3), t(4), p)
                call bfgs_minimize(garch_t_obj, p, 4, 500, 1.0e-6_dp, f, it, conv)
                call garch_t_transform(p, t(1), t(2), t(3), t(4))
            else
                call garch_set_data(y, n)
                call garch_inv_transform(t(1), t(2), t(3), p(1:3))
                call bfgs_minimize(garch_obj, p(1:3), 3, 500, 1.0e-6_dp, f, it, conv)
                call garch_transform(p(1:3), t(1), t(2), t(3))
                t(4) = 0.0_dp
            end if
            if (f < best) then
                best = f
                th = t
                converged = conv
            end if
        end do
        loglik = -n*best
    end subroutine garch_fit_ml

    pure subroutine garch_variances(y, th, h)
        real(dp), intent(in) :: y(:), th(4)
        real(dp), intent(out) :: h(:)
        integer :: t
        h(1) = th(1)/(1.0_dp - th(2) - th(3))
        do t = 2, size(y)
            h(t) = th(1) + th(2)*y(t-1)**2 + th(3)*h(t-1)
        end do
    end subroutine garch_variances

    pure real(dp) function garch_loglik(y, th) result(l)
        ! th(4) = 0 means normal errors; otherwise a unit-variance t.
        real(dp), intent(in) :: y(:), th(4)
        real(dp) :: h(size(y)), c
        integer :: t
        call garch_variances(y, th, h)
        l = 0.0_dp
        if (th(4) > 2.0_dp) then
            c = th(4)/(th(4) - 2.0_dp)
            do t = 1, size(y)
                l = l + log_dens_t(y(t)*sqrt(c/h(t)), th(4)) + 0.5_dp*log(c/h(t))
            end do
        else
            l = -0.5_dp*sum(log(2.0_dp*acos(-1.0_dp)*h) + y**2/h)
        end if
    end function garch_loglik

    pure function garch_residuals(y, th) result(z)
        real(dp), intent(in) :: y(:), th(4)
        real(dp) :: z(size(y)), h(size(y))
        call garch_variances(y, th, h)
        z = y/sqrt(h)
    end function garch_residuals

    subroutine simulate_garch(rng, th, y)
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: th(4)
        real(dp), intent(out) :: y(:)
        real(dp) :: h, z
        integer :: t
        h = th(1)/(1.0_dp - th(2) - th(3))
        do t = -200, size(y)
            z = rnorm(rng)
            if (th(4) > 2.0_dp) z = z/sqrt(2.0_dp*rgamma(rng, 0.5_dp*th(4))/(th(4) - 2.0_dp))
            z = z*sqrt(h)
            if (t >= 1) y(t) = z
            h = th(1) + th(2)*z**2 + th(3)*h
        end do
    end subroutine simulate_garch

    pure real(dp) function log_mean_exp(a) result(f)
        real(dp), intent(in) :: a(:)
        real(dp) :: m
        m = maxval(a)
        f = m + log(sum(exp(a - m))/size(a))
    end function log_mean_exp

    subroutine log_kde_at(d, logw, pt, f)
        ! Log of a weighted Gaussian kernel estimate of the density of the rows
        ! of d at pt, with bandwidth matrix proportional to their covariance.
        real(dp), intent(in) :: d(:,:), logw(:), pt(:)
        real(dp), intent(out) :: f
        real(dp) :: w(size(logw)), m(size(pt)), c(size(pt),size(pt)), l(size(pt),size(pt))
        real(dp) :: z(size(pt)), h, tot
        integer :: i, j, k, n, q
        logical :: ok
        n = size(d, 1)
        q = size(pt)
        w = exp(logw - maxval(logw))
        w = w/sum(w)
        do j = 1, q
            m(j) = sum(w*d(:,j))
        end do
        do j = 1, q
            do k = 1, q
                c(j,k) = sum(w*(d(:,j) - m(j))*(d(:,k) - m(k)))
            end do
        end do
        h = (4.0_dp/((q + 2.0_dp)*n))**(1.0_dp/(q + 4.0_dp))
        c = c*h**2
        call chol_factor(c, q, l, ok)
        if (.not. ok) error stop "log_kde_at: singular covariance"
        tot = 0.0_dp
        do i = 1, n
            do j = 1, q
                z(j) = (pt(j) - d(i,j) - dot_product(l(j,1:j-1), z(1:j-1)))/l(j,j)
            end do
            tot = tot + w(i)*exp(-0.5_dp*sum(z**2))
        end do
        f = log(tot) - 0.5_dp*q*log(2.0_dp*acos(-1.0_dp))
        do j = 1, q
            f = f - log(l(j,j))
        end do
    end subroutine log_kde_at

    subroutine sv_log_marglik(y, res, prior, p, loglik, logml)
        ! KSC section 5.3: likelihood (on a grid rather than by particle filter)
        ! times prior over posterior, at the posterior mean. Extended here to
        ! leverage and t errors. The kernel estimate is made in (mu, atanh(phi),
        ! log(omega)) and, with leverage, psi = rho*sigma. nu is discrete: it is
        ! set to its mode, and the kernel estimate uses the draws with that nu.
        real(dp), intent(in) :: y(:)
        type(sv_result), intent(in) :: res
        type(sv_prior), intent(in) :: prior
        type(sv_params), intent(out) :: p     ! point of evaluation
        real(dp), intent(out) :: loglik, logml
        real(dp), allocatable :: d(:,:), lw(:), w(:), pt(:)
        real(dp) :: lpost, pnu, om, psi
        type(sv_params) :: q
        logical :: lev, fat, use(res%nkeep)
        integer :: k, j, nd, nu, cnt, best
        if (prior%level_var <= 0.0_dp) error stop "sv_log_marglik: needs a proper prior on mu"
        lev = maxval(abs(res%draws(:,4))) > 0.0_dp
        fat = maxval(res%draws(:,5)) > 0.0_dp
        use = .true.
        pnu = 1.0_dp
        nu = 0
        if (fat) then
            best = -1
            do k = prior%nu_min, prior%nu_max
                cnt = count(nint(res%draws(:,5)) == k)
                if (cnt > best) then
                    best = cnt
                    nu = k
                end if
            end do
            use = nint(res%draws(:,5)) == nu
            pnu = real(best, dp)/res%nkeep
        end if
        nd = count(use)
        k = merge(4, 3, lev)
        allocate(d(nd,k), pt(k))
        lw = pack(res%logw, use)
        d(:,1) = pack(res%draws(:,1), use)
        d(:,2) = atanh(pack(res%draws(:,2), use))
        d(:,3) = pack(2.0_dp*log(res%draws(:,3)) + log(1.0_dp - res%draws(:,4)**2), use)
        if (lev) d(:,4) = pack(res%draws(:,3)*res%draws(:,4), use)
        w = exp(lw - maxval(lw))
        w = w/sum(w)
        do j = 1, k
            pt(j) = sum(w*d(:,j))
        end do
        om = exp(pt(3))
        psi = 0.0_dp
        if (lev) psi = pt(4)
        p%mu = pt(1)
        p%phi = tanh(pt(2))
        p%sigma = sqrt(om + psi**2)
        p%rho = psi/p%sigma
        p%nu = real(nu, dp)
        p%next_day = res%next_day
        call grid_loglik(y, p, loglik)
        call log_kde_at(d, lw, pt, lpost)
        q = p
        q%sigma = sqrt(om)      ! the inverse-gamma prior is for omega
        logml = loglik + log_prior_basic(prior, q) + log(1.0_dp - p%phi**2) + pt(3) - lpost
        if (lev) logml = logml + 0.5_dp*log(prior%psi_p0/(2.0_dp*acos(-1.0_dp)*om)) &
            - 0.5_dp*prior%psi_p0*psi**2/om
        if (fat) logml = logml - log(real(prior%nu_max - prior%nu_min + 1, dp)) - log(pnu)
    end subroutine sv_log_marglik

    subroutine garch_log_marglik(rng, y, tdist, ndraw, logml, post_mean, accept)
        ! Marginal likelihood of GARCH(1,1) under the KSC section 5.3 priors:
        ! persistence as phi, beta/(alpha+beta) ~ Beta(45,2), nu-2 ~ chi2(10).
        ! KSC give the unconditional variance a diffuse prior without details;
        ! here its log is N(0,10), like mu in the SV model, so that it is proper.
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: y(:)
        logical, intent(in) :: tdist
        integer, intent(in) :: ndraw
        real(dp), intent(out) :: logml, post_mean(4), accept
        type(sv_prior) :: pr
        real(dp), allocatable :: d(:,:)
        real(dp) :: q(4), prop(4), th(4), ll, lp, lpn, m(4), c(4,4), l(4,4), e(4), g, dd(4), lk
        logical :: conv, ok
        integer :: k, i, j, nb, acc
        pr = prior_ksc()
        k = merge(4, 3, tdist)
        nb = max(ndraw/4, 2000)
        allocate(d(ndraw, k))
        call garch_fit_ml(y, tdist, th, ll, conv)
        th(2) = max(th(2), 0.005_dp)
        th(3) = max(th(3), 0.05_dp)
        g = th(2) + th(3)
        if (g > 0.997_dp) then
            th(2:3) = th(2:3)*0.997_dp/g
            th(1) = 0.003_dp*sum(y**2)/size(y)
        end if
        q = 0.0_dp
        q(1) = log(th(1)/(1.0_dp - th(2) - th(3)))
        q(2) = logit(th(2) + th(3))
        q(3) = logit(th(3)/(th(2) + th(3)))
        if (tdist) q(4) = log(th(4) - 2.0_dp)
        m = q
        c = 0.0_dp
        do i = 1, 4
            c(i,i) = 0.05_dp
        end do
        acc = 0
        post_mean = 0.0_dp
        lp = target(q)
        do i = 1, nb + ndraw
            if (i <= nb) then
                call chol_factor(c, 4, l, ok)
                if (.not. ok) error stop "garch_log_marglik: singular proposal"
            end if
            do j = 1, 4
                e(j) = rnorm(rng)
            end do
            prop = q
            do j = 1, k
                prop(j) = q(j) + 2.38_dp/sqrt(real(k, dp))*dot_product(l(j,1:j), e(1:j))
            end do
            lpn = target(prop)
            if (log(runif(rng)) < lpn - lp) then
                q = prop
                lp = lpn
                if (i > nb) acc = acc + 1
            end if
            if (i <= nb) then
                g = max(1.0_dp/(i + 50.0_dp), 0.001_dp)
                dd = q - m
                m = m + g*dd
                do j = 1, 4
                    c(:,j) = (1.0_dp - g)*(c(:,j) + g*dd*dd(j))
                    c(j,j) = max(c(j,j), 1.0e-8_dp)
                end do
            else
                d(i-nb,:) = q(1:k)
                post_mean = post_mean + from_q(q)/ndraw
            end if
        end do
        accept = real(acc, dp)/ndraw
        q = 0.0_dp
        do j = 1, k
            q(j) = sum(d(:,j))/ndraw
        end do
        call log_kde_at(d, spread(0.0_dp, 1, ndraw), q(1:k), lk)
        logml = target(q) - lk
    contains
        pure real(dp) function logit(x)
            real(dp), intent(in) :: x
            logit = log(x/(1.0_dp - x))
        end function logit
        pure function from_q(x) result(t)
            real(dp), intent(in) :: x(4)
            real(dp) :: t(4), r, b
            r = 1.0_dp/(1.0_dp + exp(-x(2)))
            b = 1.0_dp/(1.0_dp + exp(-x(3)))
            t = [exp(x(1))*(1.0_dp - r), r*(1.0_dp - b), r*b, 0.0_dp]
            if (tdist) t(4) = 2.0_dp + exp(x(4))
        end function from_q
        real(dp) function target(x) result(f)
            ! Log likelihood + log prior of x (normalised).
            real(dp), intent(in) :: x(4)
            real(dp) :: t(4), r, b, w
            f = -huge(1.0_dp)
            if (any(abs(x) > 30.0_dp)) return
            t = from_q(x)
            r = 1.0_dp/(1.0_dp + exp(-x(2)))
            b = 1.0_dp/(1.0_dp + exp(-x(3)))
            if (1.0_dp - r < 1.0e-10_dp .or. 1.0_dp - b < 1.0e-10_dp) return
            f = garch_loglik(y, t) - x(1)**2/20.0_dp - 0.5_dp*log(20.0_dp*acos(-1.0_dp))
            f = f + log_prior_phi(pr, r) + log(r*(1.0_dp - r))
            f = f + 45.0_dp*log(b) + 2.0_dp*log(1.0_dp - b) + log_gamma(47.0_dp) &
                - log_gamma(45.0_dp) - log_gamma(2.0_dp)
            if (tdist) then
                w = exp(x(4))
                f = f + 5.0_dp*x(4) - 0.5_dp*w - 5.0_dp*log(2.0_dp) - log_gamma(5.0_dp)
            end if
        end function target
    end subroutine garch_log_marglik

    subroutine batch_log_mean(a, f, se)
        ! log mean exp(a), with a standard error from 20 batches.
        real(dp), intent(in) :: a(:)
        real(dp), intent(out) :: f, se
        integer, parameter :: nb = 20
        real(dp) :: r(nb)
        integer :: k, m
        f = log_mean_exp(a)
        m = size(a)/nb
        do k = 1, nb
            r(k) = exp(log_mean_exp(a((k-1)*m+1:k*m)) - f)
        end do
        se = sqrt(sum((r - sum(r)/nb)**2)/(nb*(nb - 1.0_dp)))
    end subroutine batch_log_mean

    subroutine log_bf_no_fat(res, lbf, se)
        ! JPR 2004 eq 21: log Bayes factor of normal errors over t errors, from
        ! the run with t errors. se is the relative standard error of the factor.
        type(sv_result), intent(in) :: res
        real(dp), intent(out) :: lbf, se
        call batch_log_mean(res%log_ratio_fat, lbf, se)
    end subroutine log_bf_no_fat

    subroutine log_bf_no_leverage(res, prior, lbf, se)
        ! Savage-Dickey log Bayes factor of rho = 0 over the leverage model.
        ! The restricted model it refers to has omega | psi=0 as its prior for
        ! sigma2, i.e. one more degree of freedom than prior%sig_dof.
        type(sv_result), intent(in) :: res
        type(sv_prior), intent(in) :: prior
        real(dp), intent(out) :: lbf, se
        if (size(res%log_psi0) == 0) error stop "log_bf_no_leverage: needs a JPR leverage fit"
        call batch_log_mean(res%log_psi0, lbf, se)
        lbf = lbf - (log_dens_t(0.0_dp, prior%sig_dof) &
            - 0.5_dp*log(prior%sig_ss/(prior%sig_dof*prior%psi_p0)))
    end subroutine log_bf_no_leverage

end module sv_compare
