module test_torus_chart
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    private
    public :: torus_t
    real(dp), parameter, public :: a = 0.6_dp, r0 = 1.8_dp, b0 = 2
    !> Concentric circles, which need not be an equilibrium here
    type, extends(flux_equilibrium_t) :: torus_t
    contains
        procedure :: evaluate => torus_point
    end type torus_t
contains
    subroutine torus_point(self, rho, theta, zeta, point)
        class(torus_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: big, r
        r = a*rho; big = r0 + r*cos(theta)
        ! Left-handed as the chart of VMEC
        point%x = [big*cos(zeta), big*sin(zeta), r*sin(theta)]
        point%xu(:, 1) = a*[cos(theta)*cos(zeta), cos(theta)*sin(zeta), sin(theta)]
        point%xu(:, 2) = r*[-sin(theta)*cos(zeta), -sin(theta)*sin(zeta), cos(theta)]
        point%xu(:, 3) = big*[-sin(zeta), cos(zeta), 0.0_dp]
        point%psi1 = -b0*a**2*rho
        point%iota = 0.8_dp - 0.5_dp*rho**2
    end subroutine torus_point
end module test_torus_chart

program test_plasma_evolution
    ! Profiles and current of a torus in time (docs/profile-evolution.md): while the heating and the current
    ! rise, the energy of the poloidal field changes by V I at the edge less the heat that the electric field
    ! leaves in the plasma, and temperature and current converge in second order in the time step.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use test_torus_chart, only: torus_t, r0
    use milca_plasma_evolution
    use milca_profile_case, only: profile_case_t, profile_case_build
    use milca_profile_evolution, only: profile_begin, profile_blend
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: profile_input_t, profile_state_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi, duration = 0.4_dp
    real(dp) :: defect(3), found(3, 3), unused(3), change(3)
    integer :: k
    do k = 1, 3
        call run(25*2**k, 20*2**k, defect(k), unused)
        call run(50, 10*2**k, change(k), found(:, k))
    end do
    print '(a, 3es11.3)', 'energy of the field against V I less the ohmic heat, 50, 100, 200 cells ', defect
    if (abs(defect(3)) > 6.0e-4_dp .or. any(abs(defect(2:)) > 0.4_dp*abs(defect(:2)))) error stop 'energy'
    change = (found(:, 2) - found(:, 1))/(found(:, 3) - found(:, 2))
    print '(a, 3f8.3)', 'change of central T_e, iota and loop voltage, 20 to 40 over 40 to 80 steps ', change
    print '(a, 3es11.3)', 'their last relative change ', found(:, 3)/found(:, 2) - 1
    if (any(change(:2) < 3 .or. change(:2) > 5.5_dp) .or. change(3) < 2.2_dp) error stop 'order in time'
contains
    subroutine run(cells, steps, defect, found)
        integer, intent(in) :: cells, steps
        real(dp), intent(out) :: defect, found(3)
        type(torus_t) :: eq
        type(profile_case_t) :: case
        type(profile_geometry_t) :: g
        type(profile_input_t) :: full, weak, before, now
        type(profile_state_t) :: state
        type(plasma_current_t) :: flow
        character(:), allocatable :: message
        real(dp) :: ampere, work, start, last, t, dt
        integer :: status, k
        case%density = [4.0e19_dp, -2.0e19_dp, (0.0_dp, k=3, 10)]; case%power_e = 2.0e6_dp; case%power_i = 1.0e6_dp
        case%model%zeff = 1.6_dp; case%model%impurity_charge = 6
        call profile_case_build(case, cells, g, full, message, eq, 1, 1.0_dp)
        if (message /= '') error stop 'build'
        weak = full; weak%heat_e = 0.3_dp*full%heat_e; weak%heat_i = 0.3_dp*full%heat_i
        call profile_begin(g, full, 100 + 1400*(1 - g%rho**2), 100 + 900*(1 - g%rho**2), state)
        ampere = 0.8e6_dp
        call plasma_current_begin(eq, 1, 1.0_dp, cells, [(0.0_dp, k=0, cells)], .true., 0.0_dp, flow, ampere, status)
        if (status /= 0) error stop 'current'
        call plasma_current_set(flow, case, g, weak, state%u, 0.0_dp)
        ! The profiles first leave their start, which the steps do not resolve
        dt = duration/steps; now = weak
        do k = 1, steps
            call plasma_step(flow, case, g, now, now, dt, ampere, 0.0_dp, state)
        end do
        start = energy(flow); work = 0; last = flow%edge_voltage*flow%current - flow%ohmic
        do k = 1, steps
            t = k/real(steps, dp); before = now
            now = profile_blend(weak, full, t)
            call plasma_step(flow, case, g, before, now, dt, ampere*(1 + 0.25_dp*t**2), 0.0_dp, state)
            if (state%status /= 0) error stop 'step'
            work = work + dt*last/2; last = flow%edge_voltage*flow%current - flow%ohmic
            work = work + dt*last/2
        end do
        defect = (energy(flow) - start)/work - 1
        found = [state%u(1, 0), 1/g%q(1), flow%edge_voltage]
    end subroutine run

    real(dp) function energy(flow)
        type(plasma_current_t), intent(in) :: flow
        energy = plasma_inductance(flow, r0)*mu0*r0*flow%current**2/4
    end function energy
end program test_plasma_evolution
