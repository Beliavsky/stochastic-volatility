! Parameters, priors, options and results.
!
! Model, t = 1..n, with x_t the log variance:
!   y_t = exp(x_t/2)*sqrt(lambda_t)*z_t
!   x_t = mu + phi*(x_{t-1} - mu) + sigma*v_t,   x_0 stationary
!   corr(z_t, v_t) = rho             (JPR 2004 timing: same t), or
!   corr(z_t, v_{t+1}) = rho         (next_day: today's return, tomorrow's volatility)
!   lambda_t ~ nu/chi2(nu), or 1 when errors are normal
! JPR write alpha = mu*(1-phi) and delta = phi. KSC report beta = exp(mu/2).
module sv_types
    use kind_mod, only: dp
    implicit none
    private
    public :: sv_params, sv_prior, sv_options, sv_result, prior_ksc, prior_jpr
    public :: log_prior_phi, mu_prior_prec, mu_prior_mean, log_prior_basic
    public :: method_single, method_jpr, method_mixture, method_integration, method_names

    integer, parameter :: method_single = 1       ! KSC 1998, section 2
    integer, parameter :: method_jpr = 2          ! JPR 1994 and 2004
    integer, parameter :: method_mixture = 3      ! KSC 1998, section 3.2
    integer, parameter :: method_integration = 4  ! KSC 1998, section 3.3
    character(len=12), parameter :: method_names(4) = &
        ["single-move ", "JPR         ", "mixture     ", "integration "]

    type :: sv_params
        real(dp) :: mu = 0.0_dp
        real(dp) :: phi = 0.95_dp
        real(dp) :: sigma = 0.2_dp
        real(dp) :: rho = 0.0_dp
        real(dp) :: nu = 0.0_dp       ! 0 means normal errors
        logical :: next_day = .false. ! timing of rho; see above
    end type sv_params

    type :: sv_prior
        ! sigma**2 (Omega when there is leverage) ~ IG(sig_dof/2, sig_ss/2)
        real(dp) :: sig_dof = 5.0_dp, sig_ss = 0.05_dp
        ! phi: (1+phi)/2 ~ Beta(phi_a,phi_b), or N(phi_mean,phi_var) on (-1,1)
        logical :: phi_is_beta = .true.
        real(dp) :: phi_a = 20.0_dp, phi_b = 1.5_dp
        real(dp) :: phi_mean = 0.0_dp, phi_var = 10.0_dp
        ! level_var is the prior variance of mu (mean mu_mean), or of
        ! alpha = mu*(1-phi) (mean zero); level_var <= 0 is a flat prior on mu
        logical :: level_is_alpha = .false.
        real(dp) :: level_var = 10.0_dp, mu_mean = 0.0_dp
        real(dp) :: psi_p0 = 2.0_dp    ! psi | Omega ~ N(0, Omega/psi_p0)
        integer :: nu_min = 3, nu_max = 40   ! nu uniform on these integers
    end type sv_prior

    type :: sv_options
        integer :: method = method_integration
        logical :: fat_tails = .false.
        logical :: leverage = .false.
        logical :: next_day = .false.      ! leverage timing: corr(z_t, v_{t+1})
        integer :: nburn = 2000
        integer :: nkeep = 10000
        integer :: nfore = 0               ! forecast horizon
        real(dp) :: offset = 0.001_dp      ! c in log(y**2 + c)
        logical :: mix10 = .false.         ! 10-component mixture instead of KSC's 7
        logical :: exact_mh = .false.      ! integration sampler: correct each sweep by a
                                           ! Metropolis step instead of by weights
        logical :: literal_jpr04 = .false. ! use JPR 2004 eqs 6, 7, 13 as printed
        logical :: use_start = .false.
        type(sv_params) :: start
    end type sv_options

    type :: sv_result
        integer :: n = 0, nkeep = 0
        logical :: next_day = .false.
        real(dp), allocatable :: draws(:,:)   ! (nkeep,5): mu, phi, sigma, rho, nu
        real(dp), allocatable :: logw(:)      ! log weights to the exact posterior
        real(dp), allocatable :: x_mean(:), x_sd(:)  ! smoothed log variance
        real(dp), allocatable :: vol_mean(:)  ! E[exp(x/2) | y]
        real(dp), allocatable :: lam_mean(:)  ! E[lambda | y]; ones if normal
        real(dp), allocatable :: fore_vol(:)  ! E[sd of y(n+k) given x(n+k) | y]
        real(dp), allocatable :: fore_var(:)  ! E[variance of y(n+k) | y]
        real(dp), allocatable :: log_ratio_fat(:) ! log p(y|normal) - log p(y|t)
        real(dp), allocatable :: log_psi0(:)  ! log p(psi=0 | rest), JPR sampler only
        real(dp) :: accept_theta = 1.0_dp     ! Metropolis step for phi (and sigma)
        real(dp) :: accept_ar = 1.0_dp        ! accept/reject step for x
        real(dp) :: repeat_x = 0.0_dp         ! Metropolis repeats for x
        real(dp) :: accept_nu = 1.0_dp
        real(dp) :: accept_mh = 1.0_dp        ! exact_mh correction
    end type sv_result

contains

    pure function prior_ksc() result(p)
        ! KSC 1998; mu ~ N(0,10) as in their footnote 4 (flat: level_var = 0).
        type(sv_prior) :: p
        p = sv_prior()
    end function prior_ksc

    pure function prior_jpr() result(p)
        ! JPR 2004, section 2.1.2.
        type(sv_prior) :: p
        p%sig_dof = 1.0_dp
        p%sig_ss = 0.005_dp
        p%phi_is_beta = .false.
        p%phi_mean = 0.0_dp
        p%phi_var = 10.0_dp
        p%level_is_alpha = .true.
        p%level_var = 100.0_dp
    end function prior_jpr

    pure real(dp) function log_prior_phi(prior, phi) result(f)
        ! Normalised log prior density of phi on (-1,1).
        type(sv_prior), intent(in) :: prior
        real(dp), intent(in) :: phi
        real(dp) :: s
        if (abs(phi) >= 1.0_dp) then
            f = -huge(1.0_dp)
        else if (prior%phi_is_beta) then
            f = (prior%phi_a - 1.0_dp)*log(0.5_dp*(1.0_dp + phi)) &
                + (prior%phi_b - 1.0_dp)*log(0.5_dp*(1.0_dp - phi)) - log(2.0_dp) &
                + log_gamma(prior%phi_a + prior%phi_b) - log_gamma(prior%phi_a) &
                - log_gamma(prior%phi_b)
        else
            s = sqrt(2.0_dp*prior%phi_var)
            f = -((phi - prior%phi_mean)/s)**2 - log(0.5_dp*s*sqrt(acos(-1.0_dp))) &
                - log(erf((1.0_dp - prior%phi_mean)/s) - erf((-1.0_dp - prior%phi_mean)/s))
        end if
    end function log_prior_phi

    pure real(dp) function mu_prior_prec(prior, phi) result(p)
        ! Prior precision of mu given phi; zero for a flat prior.
        type(sv_prior), intent(in) :: prior
        real(dp), intent(in) :: phi
        p = 0.0_dp
        if (prior%level_var <= 0.0_dp) return
        p = 1.0_dp/prior%level_var
        if (prior%level_is_alpha) p = p*(1.0_dp - phi)**2
    end function mu_prior_prec

    pure real(dp) function mu_prior_mean(prior) result(m)
        type(sv_prior), intent(in) :: prior
        m = merge(0.0_dp, prior%mu_mean, prior%level_is_alpha)
    end function mu_prior_mean

    pure real(dp) function log_prior_basic(prior, p) result(f)
        ! Log prior density of (mu, phi, sigma**2) for the basic model.
        type(sv_prior), intent(in) :: prior
        type(sv_params), intent(in) :: p
        real(dp) :: prec, a, b, s2
        a = 0.5_dp*prior%sig_dof
        b = 0.5_dp*prior%sig_ss
        s2 = p%sigma**2
        f = log_prior_phi(prior, p%phi) + a*log(b) - log_gamma(a) &
            - (a + 1.0_dp)*log(s2) - b/s2
        prec = mu_prior_prec(prior, p%phi)
        if (prec > 0.0_dp) f = f + 0.5_dp*log(prec/(2.0_dp*acos(-1.0_dp))) &
            - 0.5_dp*prec*(p%mu - mu_prior_mean(prior))**2
    end function log_prior_basic

end module sv_types
