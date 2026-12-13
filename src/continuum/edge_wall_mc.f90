!> Monte Carlo test ions between absorbing walls (docs/edge-wall-loads.md).
!>
!> Guiding centres in a uniform field B e_z carry the speed x = v/v_t and the
!> pitch xi; lengths are in v_t/nuhat, times in 1/nuhat, energies in T. A
!> marker is born at a uniform z in (-l, l) with a Maxwellian velocity,
!> streams exactly over a step and then receives the Ito collision kicks of
!> the test-particle operator (milca_edge_test_ion_leaves, Euler-Maruyama,
!> pitch reflected at -/+1, speed at 0), until it crosses z = -/+ l. The
!> step is dt_factor times the shortest of 1, 1/nu_D and x^2/k, so the
!> scheme is first order in dt_factor. Exit time and energy estimate the
!> steady loss time N/(2 l S) and the energy per lost particle.
!>
!> The sheath sample draws the electrons that enter a floating sheath from a
!> Maxwellian at its entrance and returns the transmitted fraction and the
!> energy per transmitted electron.
module milca_edge_wall_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_split, rng_uniform, rng_normal
    use fortnum_status, only: fortnum_status_t
    use milca_edge_test_ion_leaves, only: test_ion_mc, test_ion_mc_series
    implicit none
    private
    public :: wall_mc_t, wall_mc_slab, wall_mc_trace, wall_mc_marker_rng, wall_mc_sheath, &
        wall_mc_rates, wall_mc_kick

    integer, parameter, public :: WALL_MC_OK = 0, WALL_MC_BAD_INPUT = 1
    ! Markers abandoned after this many steps count as a failure.
    integer(int64), parameter :: max_steps = 100000000_int64

    type :: wall_mc_t
        ! means and standard errors of the exit time [1/nuhat] and the exit
        ! energy [T]; markers that hit the step limit
        real(dp) :: tau = 0, tau_se = 0, energy = 0, energy_se = 0
        integer :: markers = 0, stuck = 0
    end type
contains

    !> Generator of marker m of the run with the given seed.
    subroutine wall_mc_marker_rng(seed, m, g)
        integer(int64), intent(in) :: seed
        integer, intent(in) :: m
        type(rng_t), intent(out) :: g
        type(rng_t) :: root
        type(fortnum_status_t) :: st
        call rng_seed(root, seed, st)
        call rng_split(root, int(m, int64), g, st)
    end subroutine wall_mc_marker_rng

    !> Slab of half length l [v_t/nuhat]; rinv = v_ta/v_tb of the pair.
    subroutine wall_mc_slab(l, rinv, markers, dt_factor, seed, res, status)
        real(dp), intent(in) :: l, rinv, dt_factor
        integer, intent(in) :: markers
        integer(int64), intent(in) :: seed
        type(wall_mc_t), intent(out) :: res
        integer, intent(out) :: status
        real(dp) :: t, e, s(4)
        type(rng_t) :: g
        logical :: ok
        integer :: m, stuck
        status = WALL_MC_BAD_INPUT
        if (.not. (l > 0 .and. rinv > 0 .and. dt_factor > 0) .or. markers < 2) return
        s = 0
        stuck = 0
        !$omp parallel do schedule(dynamic, 64) private(g, t, e, ok) reduction(+:s, stuck)
        do m = 1, markers
            call wall_mc_marker_rng(seed, m, g)
            call wall_mc_trace(l, rinv, dt_factor, g, t, e, ok)
            if (.not. ok) then
                stuck = stuck + 1
                cycle
            end if
            s = s + [t, t**2, e, e**2]
        end do
        !$omp end parallel do
        res%markers = markers - stuck
        res%stuck = stuck
        call mean_se(s(1:2), res%markers, res%tau, res%tau_se)
        call mean_se(s(3:4), res%markers, res%energy, res%energy_se)
        status = WALL_MC_OK
    end subroutine wall_mc_slab

    !> One marker from birth to the wall: exit time t and energy e.
    subroutine wall_mc_trace(l, rinv, dt_factor, g, t, e, ok)
        real(dp), intent(in) :: l, rinv, dt_factor
        type(rng_t), intent(inout) :: g
        real(dp), intent(out) :: t, e
        logical, intent(out) :: ok
        real(dp) :: z, x, xi, u(3), nud, k, a, dt, vz
        integer(int64) :: step
        call rng_uniform(g, z)
        z = l*(2*z - 1)
        do step = 1, 3
            call rng_normal(g, u(step))
        end do
        u = u/sqrt(2.0_dp)
        x = norm2(u)
        xi = u(3)/x
        t = 0
        ok = .false.
        do step = 1, max_steps
            call wall_mc_rates(x, rinv, nud, k, a)
            dt = dt_factor*min(1.0_dp, 1/nud, x**2/k)
            vz = x*xi
            if (abs(z + vz*dt) >= l) then
                t = t + (sign(l, vz) - z)/vz
                e = x**2
                ok = .true.
                return
            end if
            z = z + vz*dt
            t = t + dt
            call wall_mc_kick(nud, k, a, dt, g, x, xi)
        end do
        e = 0
    end subroutine wall_mc_trace

    !> Electrons of temperature 1 entering a sheath of drop phi [T_e]:
    !> transmitted fraction and energy per transmitted electron at the
    !> entrance, with standard errors.
    subroutine wall_mc_sheath(phi, markers, seed, fraction, fraction_se, energy, energy_se)
        real(dp), intent(in) :: phi
        integer, intent(in) :: markers
        integer(int64), intent(in) :: seed
        real(dp), intent(out) :: fraction, fraction_se, energy, energy_se
        type(rng_t) :: g
        real(dp) :: s(3), un, en, r(2)
        integer :: m
        s = 0
        !$omp parallel do schedule(static) private(g, un, en, r) reduction(+:s)
        do m = 1, markers
            call wall_mc_marker_rng(seed, m, g)
            ! flux-weighted normal energy m v_n^2/2 = -ln(u) T, two transverse
            ! Gaussian components of variance T/m
            call rng_uniform(g, un)
            un = -log(1 - un)
            if (un <= phi) cycle
            call rng_normal(g, r(1))
            call rng_normal(g, r(2))
            en = un + (r(1)**2 + r(2)**2)/2
            s = s + [1.0_dp, en, en**2]
        end do
        !$omp end parallel do
        fraction = s(1)/markers
        fraction_se = sqrt(fraction*(1 - fraction)/markers)
        call mean_se(s(2:3), nint(s(1)), energy, energy_se)
    end subroutine wall_mc_sheath

    !> Ito coefficients at speed x: pitch rate nud, speed diffusion k and
    !> drift a, per nuhat.
    pure subroutine wall_mc_rates(x, rinv, nud, k, a)
        real(dp), intent(in) :: x, rinv
        real(dp), intent(out) :: nud, k, a
        if (rinv*x < 1) then
            call test_ion_mc_series(x, rinv, nud, k, a)
        else
            call test_ion_mc(x, rinv, nud, k, a)
        end if
    end subroutine wall_mc_rates

    !> One Euler-Maruyama collision kick of speed x and pitch xi over dt
    !> [1/nuhat], pitch reflected at -/+1 and speed at 0.
    subroutine wall_mc_kick(nud, k, a, dt, g, x, xi)
        real(dp), intent(in) :: nud, k, a, dt
        type(rng_t), intent(inout) :: g
        real(dp), intent(inout) :: x, xi
        real(dp) :: r1, r2
        call rng_normal(g, r1)
        call rng_normal(g, r2)
        xi = xi - nud*xi*dt + sqrt(max(nud*(1 - xi**2)*dt, 0.0_dp))*r1
        if (xi > 1) xi = 2 - xi
        if (xi < -1) xi = -2 - xi
        x = abs(x + a*dt + sqrt(2*k*dt)*r2)
    end subroutine wall_mc_kick

    subroutine mean_se(s, n, mean, se)
        real(dp), intent(in) :: s(2)
        integer, intent(in) :: n
        real(dp), intent(out) :: mean, se
        mean = s(1)/n
        se = sqrt(max(s(2)/n - mean**2, 0.0_dp)/(n - 1))
    end subroutine mean_se
end module milca_edge_wall_mc
