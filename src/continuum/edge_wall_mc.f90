!> Monte Carlo test ions between absorbing walls (docs/edge-wall-loads.md).
!>
!> Guiding centres in a uniform field B e_z, lengths in v_t/nuhat, times in
!> 1/nuhat, energies in T. A marker is born at a uniform z in (-l, l) with a
!> Maxwellian velocity, streams exactly over a step and then receives the
!> collision kicks of milca_edge_test_collisions, until it crosses z = -/+ l.
!> The step is dt_factor times the shortest of 1 and the times in which the
!> direction and the speed change, so the scheme is first order in
!> dt_factor. Exit time and energy estimate the
!> steady loss time N/(2 l S) and the energy per lost particle.
!>
!> The sheath sample draws the electrons that enter a floating sheath from a
!> Maxwellian at its entrance and returns the transmitted fraction and the
!> energy per transmitted electron.
module milca_edge_wall_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_uniform, rng_normal
    use milca_edge_impurity_mc, only: wall_mc_marker_rng => marker_rng
    use milca_edge_test_collisions, only: landau_rates, landau_kick, landau_step
    implicit none
    private
    public :: wall_mc_t, wall_mc_slab, wall_mc_trace, wall_mc_marker_rng, wall_mc_sheath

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

    !> Slab of half length l [v_t/nuhat]; rinv = v_ta/v_tb of the pair.
    subroutine wall_mc_slab(l, rinv, markers, dt_factor, seed, res, status, phi)
        real(dp), intent(in) :: l, rinv, dt_factor
        integer, intent(in) :: markers
        integer(int64), intent(in) :: seed
        type(wall_mc_t), intent(out) :: res
        integer, intent(out) :: status
        real(dp), intent(in), optional :: phi !! drop of the sheath over T, see wall_mc_trace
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
            call wall_mc_trace(l, rinv, dt_factor, g, t, e, ok, phi)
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

    !> One marker from birth to the wall: exit time t and energy e. A sheath phi returns the
    !> particles with less energy than phi T along the field.
    subroutine wall_mc_trace(l, rinv, dt_factor, g, t, e, ok, phi)
        real(dp), intent(in) :: l, rinv, dt_factor
        type(rng_t), intent(inout) :: g
        real(dp), intent(out) :: t, e
        logical, intent(out) :: ok
        real(dp), intent(in), optional :: phi
        real(dp) :: z, u(3), speed, drag, par, perp, dt, barrier
        integer(int64) :: step
        call rng_uniform(g, z)
        z = l*(2*z - 1)
        do step = 1, 3
            call rng_normal(g, u(step))
        end do
        u = u/sqrt(2.0_dp)
        t = 0
        ok = .false.
        barrier = 0
        if (present(phi)) barrier = phi
        do step = 1, max_steps
            speed = norm2(u)
            ! units v_t = nuhat = 1, so that gam = 1
            call landau_rates(speed, 1/rinv, 1/rinv**2, 1.0_dp, drag, par, perp)
            dt = dt_factor*min(1.0_dp, landau_step(speed, par, perp))
            z = z + u(3)*dt
            t = t + dt
            if (abs(z) >= l .and. u(3)**2 < barrier) then
                ! The time step is shorter than a passage only with many collisions.
                do while (abs(z) > l)
                    z = sign(2*l, z) - z
                    u(3) = -u(3)
                end do
            else if (abs(z) >= l) then
                t = t + (sign(l, u(3)) - z)/u(3)
                e = speed**2
                ok = .true.
                return
            end if
            call landau_kick([0.0_dp, 0.0_dp, 0.0_dp], drag, par, perp, dt, g, u)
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

    subroutine mean_se(s, n, mean, se)
        real(dp), intent(in) :: s(2)
        integer, intent(in) :: n
        real(dp), intent(out) :: mean, se
        mean = s(1)/n
        se = sqrt(max(s(2)/n - mean**2, 0.0_dp)/(n - 1))
    end subroutine mean_se
end module milca_edge_wall_mc
