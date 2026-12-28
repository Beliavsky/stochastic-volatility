! Simulation of the models in sv_types.
module sv_simulate_mod
    use kind_mod, only: dp
    use sv_rng,   only: rng_state, rnorm, rgamma, runif, rbeta, rinvgamma
    use sv_types, only: sv_params, sv_prior, mu_prior_mean
    implicit none
    private
    public :: simulate_sv, simulate_y_given_x, simulate_prior

contains

    subroutine simulate_sv(rng, p, y, x, lam)
        ! x is dimensioned (0:n) in the caller.
        type(rng_state), intent(inout) :: rng
        type(sv_params), intent(in) :: p
        real(dp), intent(out) :: y(:)
        real(dp), intent(out) :: x(0:), lam(:)
        integer :: t
        x(0) = p%mu + p%sigma/sqrt(1.0_dp - p%phi**2)*rnorm(rng)
        do t = 1, size(y)
            x(t) = p%mu + p%phi*(x(t-1) - p%mu) + p%sigma*rnorm(rng)
            lam(t) = 1.0_dp
            if (p%nu > 0.0_dp) lam(t) = 0.5_dp*p%nu/rgamma(rng, 0.5_dp*p%nu)
        end do
        call simulate_y_given_x(rng, p, x, lam, y)
    end subroutine simulate_sv

    subroutine simulate_y_given_x(rng, p, x, lam, y)
        type(rng_state), intent(inout) :: rng
        type(sv_params), intent(in) :: p
        real(dp), intent(in) :: x(0:), lam(:)
        real(dp), intent(out) :: y(:)
        real(dp) :: v, rho
        integer :: t, k, n
        n = size(y)
        k = merge(1, 0, p%next_day)      ! y(t) goes with the innovation of x(t+k)
        do t = 1, n
            v = 0.0_dp
            rho = 0.0_dp
            if (t + k <= n) then
                rho = p%rho
                v = (x(t+k) - p%mu - p%phi*(x(t+k-1) - p%mu))/p%sigma
            end if
            y(t) = exp(0.5_dp*x(t))*sqrt(lam(t))*(rho*v + sqrt(1.0_dp - rho**2)*rnorm(rng))
        end do
    end subroutine simulate_y_given_x

    subroutine simulate_prior(rng, prior, leverage, fat_tails, p)
        ! Draw the parameters from the prior (which must be proper).
        type(rng_state), intent(inout) :: rng
        type(sv_prior), intent(in) :: prior
        logical, intent(in) :: leverage, fat_tails
        type(sv_params), intent(out) :: p
        real(dp) :: om, psi
        if (prior%level_var <= 0.0_dp) error stop "simulate_prior: flat prior"
        do
            if (prior%phi_is_beta) then
                p%phi = 2.0_dp*rbeta(rng, prior%phi_a, prior%phi_b) - 1.0_dp
            else
                p%phi = prior%phi_mean + sqrt(prior%phi_var)*rnorm(rng)
            end if
            if (abs(p%phi) < 1.0_dp) exit
        end do
        p%mu = mu_prior_mean(prior) + sqrt(prior%level_var)*rnorm(rng)
        if (prior%level_is_alpha) p%mu = p%mu/(1.0_dp - p%phi)
        om = rinvgamma(rng, 0.5_dp*prior%sig_dof, 0.5_dp*prior%sig_ss)
        psi = 0.0_dp
        if (leverage) psi = sqrt(om/prior%psi_p0)*rnorm(rng)
        p%sigma = sqrt(om + psi**2)
        p%rho = psi/p%sigma
        p%nu = 0.0_dp
        if (fat_tails) p%nu = prior%nu_min &
            + int(runif(rng)*(prior%nu_max - prior%nu_min + 1))
    end subroutine simulate_prior

end module sv_simulate_mod
