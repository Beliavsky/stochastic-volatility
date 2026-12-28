! Random variates driven by an explicit generator state, so chains are
! reproducible and may run in parallel. Uniforms come from scifort.
module sv_rng
    use, intrinsic :: iso_fortran_env, only: int64
    use kind_mod,       only: dp
    use scifort_random, only: rng_state, rng_uniform, rng_set_state
    implicit none
    private
    public :: rng_state, rng_init, runif, rnorm, rgamma, rinvgamma, rbeta, rstudent

contains

    subroutine rng_init(rng, seed, stream)
        ! Seed a generator. Seed and stream are hashed (SplitMix64), so nearby
        ! seeds do not give correlated starting states.
        type(rng_state), intent(out) :: rng
        integer, intent(in) :: seed
        integer, intent(in), optional :: stream   ! e.g. chain number
        integer(int64), parameter :: gold = -7046029254386353131_int64
        integer(int64), parameter :: c1 = -4658895280553007687_int64
        integer(int64), parameter :: c2 = -7723592293110705685_int64
        integer(int64) :: s, z, vals(6)
        integer :: i, status
        s = int(seed, int64)
        if (present(stream)) s = ieor(s, ishft(int(stream, int64), 32))
        do i = 1, 6
            s = wrap_add(s, gold)
            z = s
            z = wrap_mul(ieor(z, ishft(z, -30)), c1)
            z = wrap_mul(ieor(z, ishft(z, -27)), c2)
            z = ieor(z, ishft(z, -31))
            vals(i) = 1_int64 + modulo(z, 4294944000_int64)
        end do
        call rng_set_state(rng, vals, status)
        if (status /= 0) error stop "rng_init: invalid state"
    end subroutine rng_init

    pure integer(int64) function wrap_add(a, b) result(c)
        ! a + b modulo 2**64 without signed overflow.
        integer(int64), intent(in) :: a, b
        integer(int64), parameter :: mask = 4294967295_int64
        integer(int64) :: lo, hi
        lo = iand(a, mask) + iand(b, mask)
        hi = iand(ishft(a, -32) + ishft(b, -32) + ishft(lo, -32), mask)
        c = ior(ishft(hi, 32), iand(lo, mask))
    end function wrap_add

    pure integer(int64) function wrap_mul(a, b) result(c)
        ! a * b modulo 2**64, by shift and add.
        integer(int64), intent(in) :: a, b
        integer :: i
        c = 0_int64
        do i = 0, 63
            if (btest(b, i)) c = wrap_add(c, ishft(a, i))
        end do
    end function wrap_mul

    real(dp) function runif(rng) result(u)
        ! Uniform on the open interval (0,1).
        type(rng_state), intent(inout) :: rng
        u = rng_uniform(rng)
    end function runif

    real(dp) function rnorm(rng) result(z)
        ! Standard normal, Marsaglia polar method.
        type(rng_state), intent(inout) :: rng
        real(dp) :: a, b, s
        do
            a = 2.0_dp*rng_uniform(rng) - 1.0_dp
            b = 2.0_dp*rng_uniform(rng) - 1.0_dp
            s = a*a + b*b
            if (s < 1.0_dp .and. s > 0.0_dp) exit
        end do
        z = a*sqrt(-2.0_dp*log(s)/s)
    end function rnorm

    recursive real(dp) function rgamma(rng, a) result(x)
        ! Gamma(a,1), Marsaglia-Tsang (as random_gamma in garch-bfgs).
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: a
        real(dp) :: d, c, z, v
        if (a < 1.0_dp) then
            x = rgamma(rng, a + 1.0_dp)
            x = x*runif(rng)**(1.0_dp/a)
            return
        end if
        d = a - 1.0_dp/3.0_dp
        c = 1.0_dp/sqrt(9.0_dp*d)
        do
            z = rnorm(rng)
            v = (1.0_dp + c*z)**3
            if (v <= 0.0_dp) cycle
            if (log(runif(rng)) < 0.5_dp*z*z + d*(1.0_dp - v + log(v))) exit
        end do
        x = d*v
    end function rgamma

    real(dp) function rinvgamma(rng, a, b) result(x)
        ! Inverse gamma with density proportional to x**(-a-1)*exp(-b/x).
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: a, b
        x = b/rgamma(rng, a)
    end function rinvgamma

    real(dp) function rbeta(rng, a, b) result(x)
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: a, b
        real(dp) :: g1, g2
        g1 = rgamma(rng, a)
        g2 = rgamma(rng, b)
        x = g1/(g1 + g2)
    end function rbeta

    real(dp) function rstudent(rng, nu) result(x)
        ! Ordinary Student t (variance nu/(nu-2)).
        type(rng_state), intent(inout) :: rng
        real(dp), intent(in) :: nu
        x = rnorm(rng)
        x = x/sqrt(2.0_dp*rgamma(rng, 0.5_dp*nu)/nu)
    end function rstudent

end module sv_rng
