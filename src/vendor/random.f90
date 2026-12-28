! Trimmed copy of random.f90 from garch-bfgs: only the normal, gamma and
! standardised-t routines, so that distributions.f90 is not needed.
! Uses the global RANDOM_NUMBER stream; the MCMC code uses sv_rng instead.
module random_mod
    use kind_mod,       only: dp
    use math_const_mod, only: two_pi
    implicit none
    private
    public :: random_normal, random_gamma, random_t_std
    interface random_normal
        module procedure random_normal_0, random_normal_1, random_normal_2
    end interface
    interface random_gamma
        module procedure random_gamma_0, random_gamma_1, random_gamma_2
    end interface
    interface random_t_std
        module procedure random_t_std_0, random_t_std_1, random_t_std_2
    end interface
contains
    function random_normal_0() result(z)
        ! One N(0,1) draw via Box-Muller.
        real(dp) :: z
        real(dp) :: u1, u2
        do
            call random_number(u1)
            if (u1 > 0.0_dp) exit
        end do
        call random_number(u2)
        z = sqrt(-2.0_dp * log(u1)) * cos(two_pi * u2)
    end function random_normal_0

    function random_normal_1(n) result(z)
        ! n N(0,1) draws via vectorised Box-Muller.
        integer, intent(in) :: n   ! number of draws
        real(dp) :: z(n), u1(n), u2(n)
        call random_number(u1)
        where (u1 == 0.0_dp) u1 = tiny(1.0_dp)
        call random_number(u2)
        z = sqrt(-2.0_dp * log(u1)) * cos(two_pi * u2)
    end function random_normal_1

    function random_normal_2(n, m) result(z)
        ! n×m array of N(0,1) draws via vectorised Box-Muller.
        integer, intent(in) :: n   ! number of rows
        integer, intent(in) :: m   ! number of columns
        real(dp) :: z(n, m), u1(n, m), u2(n, m)
        call random_number(u1)
        where (u1 == 0.0_dp) u1 = tiny(1.0_dp)
        call random_number(u2)
        z = sqrt(-2.0_dp * log(u1)) * cos(two_pi * u2)
    end function random_normal_2

    ! ── Gamma ─────────────────────────────────────────────────────────────────

    recursive function random_gamma_0(a) result(x)
        ! One Gamma(a,1) draw via Marsaglia-Tsang. Works for all a > 0.
        real(dp), intent(in) :: a   ! shape parameter
        real(dp) :: x
        real(dp) :: d, c, z, v, u
        if (a < 1.0_dp) then
            ! Gamma(a) = Gamma(a+1) * U^(1/a)
            x = random_gamma_0(a + 1.0_dp)
            call random_number(u)
            x = x * u**(1.0_dp / a)
            return
        end if
        d = a - 1.0_dp / 3.0_dp
        c = 1.0_dp / sqrt(9.0_dp * d)
        do
            z = random_normal_0()
            v = (1.0_dp + c*z)**3
            if (v > 0.0_dp) then
                call random_number(u)
                if (log(u) < 0.5_dp*z**2 + d*(1.0_dp - v + log(v))) then
                    x = d * v
                    return
                end if
            end if
        end do
    end function random_gamma_0

    function random_gamma_1(a, n) result(x)
        ! n Gamma(a,1) draws.
        real(dp), intent(in) :: a   ! shape parameter
        integer,  intent(in) :: n   ! number of draws
        real(dp) :: x(n)
        integer  :: i
        do i = 1, n
            x(i) = random_gamma_0(a)
        end do
    end function random_gamma_1

    function random_gamma_2(a, n, m) result(x)
        ! n×m array of Gamma(a,1) draws.
        real(dp), intent(in) :: a   ! shape parameter
        integer,  intent(in) :: n   ! number of rows
        integer,  intent(in) :: m   ! number of columns
        real(dp) :: x(n, m)
        integer  :: i, j
        do j = 1, m
            do i = 1, n
                x(i, j) = random_gamma_0(a)
            end do
        end do
    end function random_gamma_2

    ! ── Student-t ─────────────────────────────────────────────────────────────

    function random_t_std_0(nu) result(z)
        ! One draw from standardised t(nu): mean 0, variance 1. Requires nu > 2.
        real(dp), intent(in) :: nu   ! degrees of freedom (> 2)
        real(dp) :: z
        real(dp) :: g
        g = random_gamma_0(0.5_dp * nu)
        z = random_normal_0() / sqrt(2.0_dp * g / nu) * sqrt((nu - 2.0_dp) / nu)
    end function random_t_std_0

    function random_t_std_1(nu, n) result(z)
        ! n draws from standardised t(nu).
        real(dp), intent(in) :: nu   ! degrees of freedom (> 2)
        integer,  intent(in) :: n    ! number of draws
        real(dp) :: z(n)
        integer  :: i
        do i = 1, n
            z(i) = random_t_std_0(nu)
        end do
    end function random_t_std_1

    function random_t_std_2(nu, n, m) result(z)
        ! n×m array of draws from standardised t(nu).
        real(dp), intent(in) :: nu   ! degrees of freedom (> 2)
        integer,  intent(in) :: n    ! number of rows
        integer,  intent(in) :: m    ! number of columns
        real(dp) :: z(n, m)
        integer  :: i, j
        do j = 1, m
            do i = 1, n
                z(i, j) = random_t_std_0(nu)
            end do
        end do
    end function random_t_std_2
end module random_mod
