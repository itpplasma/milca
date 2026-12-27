!> Radial transport of a trace impurity (docs/impurity-transport.md):
!!   zero_flux    collisional tungsten without source: n_z ~ n_i^Z T^(-Z/2) on a surface of a
!!                tokamak, independent of the electric field;
!!   operators    the same tokamak on one angle (tabulated responses) and on two (surface_transport),
!!                with the classical flux;
!!   convection   given D and V against exp(integral of V/D) and signs of the flow;
!!   confinement  cylinder: a^2/(j_01^2 D) without convection, a^2/(4 D) with V = -2 D r/a^2, where
!!                the slowest decay is the Laguerre polynomial L_1.
program test_impurity_transport
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_moment, only: moment_collisions_t
    use milca_impurity_transport, only: impurity_surface_t, impurity_surface, impurity_circle, &
        impurity_pair, &
        impurity_coefficients, impurity_flow_t, impurity_flow, impurity_density, &
        impurity_confinement, IMPURITY_OK
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    implicit none
    type(profile_geometry_t) :: g
    character(16) :: which
    integer :: st
    call geometry_ellipse(6.0_dp, 1.5_dp, 1.0_dp, 3.0_dp, [0.8_dp], 200, 1.0_dp, g)
    call get_command_argument(1, which)
    select case (which)
    case ('zero_flux'); call zero_flux()
    case ('operators'); call operators()
    case ('convection'); call convection()
    case ('confinement'); call confinement()
    case default; error stop 'unknown case'
    end select
contains
    subroutine zero_flux()
        type(impurity_surface_t) :: surface
        type(moment_collisions_t) :: pair
        real(dp) :: d, v, d_field, v_field, want
        real(dp), parameter :: charge = 40, dln_n = -0.7_dp, dln_t = -1.8_dp
        call impurity_pair(2.014_dp, 183.84_dp, pair, st)
        if (st == IMPURITY_OK) call impurity_circle(g, 100, 0.125_dp, surface, st)
        if (st /= IMPURITY_OK) error stop 'surface'
        call impurity_coefficients(surface, pair, 1.0_dp, 1e21_dp, 1e3_dp, dln_n, dln_t, 0.0_dp, &
            charge, 1e13_dp, d, v, st)
        if (st /= IMPURITY_OK) error stop 'coefficients'
        want = charge*(dln_n - dln_t/2)
        print '(a, 2f9.3)', 'gradient without flux and its limit ', v/d, want
        ! Finite mean free path, mass ratio and order 1/Z of the own temperature gradient, relative
        ! to the parts that cancel
        if (abs(v/d - want) > 0.03_dp*charge*(abs(dln_n) + abs(dln_t)/2)) error stop 'zero flux'
        call impurity_coefficients(surface, pair, 1.0_dp, 1e21_dp, 1e3_dp, dln_n, dln_t, 5e3_dp, &
            charge, 1e13_dp, d_field, v_field, st)
        print '(a, es10.2)', 'shift by the electric field over Z e E_r/T ', &
            (v_field/d_field - v/d)/(charge*5e3_dp/1e3_dp)
        if (abs(v_field/d_field - v/d) > 1e-3_dp*charge*5e3_dp/1e3_dp) error stop 'electric field'
    end subroutine zero_flux

    subroutine operators()
        type(impurity_surface_t) :: one, two
        type(moment_collisions_t) :: pair
        integer, parameter :: points = 15
        real(dp), parameter :: q = 1.25_dp, kappa = 1/(6*q), psi_r = 2.7_dp, classical = 0.3_dp
        real(dp) :: b(points, 1), d(2), v(2), pi
        integer :: k
        pi = acos(-1.0_dp)
        b(:, 1) = [(1/(1 + 0.15_dp*cos(2*pi*(k - 1)/points)), k=1, points)]
        call impurity_pair(2.014_dp, 183.84_dp, pair, st)
        if (st == IMPURITY_OK) call impurity_surface(b, 1, q, 0.0_dp, kappa, psi_r, classical, 24, &
            one, st)
        if (st == IMPURITY_OK) call impurity_surface(spread(b(:, 1), 2, 3), 1, q, 0.0_dp, kappa, &
            psi_r, classical, 24, two, st)
        if (st == IMPURITY_OK) call impurity_coefficients(one, pair, 1.0_dp, 1e20_dp, 8e3_dp, &
            -1.0_dp, -2.0_dp, 0.0_dp, 50.0_dp, 1e14_dp, d(1), v(1), st)
        if (st == IMPURITY_OK) call impurity_coefficients(two, pair, 1.0_dp, 1e20_dp, 8e3_dp, &
            -1.0_dp, -2.0_dp, 0.0_dp, 50.0_dp, 1e14_dp, d(2), v(2), st)
        if (st /= IMPURITY_OK) error stop 'coefficients'
        print '(a, 4es12.4)', 'D and V of both operators ', d, v
        ! Pitch-angle scattering alone in the degrees above 1, relative to the parts of V that cancel
        if (abs(d(1)/d(2) - 1) > 0.05_dp) error stop 'diffusion'
        if (abs(v(1) - v(2)) > 0.05_dp*50*d(2)) error stop 'speed'
    end subroutine operators

    function given(d, slope) result(flow)
        ! D [m^2/s] and V = slope r [m/s]
        real(dp), intent(in) :: d, slope
        type(impurity_flow_t) :: flow
        real(dp) :: none(g%n)
        none = 0
        flow = impurity_flow(g, none, none, spread(d, 1, g%n), slope*g%radius)
    end function given

    subroutine convection()
        real(dp) :: n(0:g%n)
        n = impurity_density(g, given(0.5_dp, -0.4_dp))
        print '(a, 2f10.5)', 'peaking by an inward speed ', n(0), exp(0.4_dp*1.5_dp**2/(2*0.5_dp))
        if (abs(n(0)/exp(0.4_dp*1.5_dp**2/(2*0.5_dp)) - 1) > 1e-4_dp) error stop 'peaking'
    end subroutine convection

    subroutine confinement()
        real(dp) :: time
        real(dp), parameter :: d = 0.5_dp, a = 1.5_dp, zero = 2.404825557695773_dp
        call impurity_confinement(g, given(d, 0.0_dp), time, st)
        print '(a, 2f10.5)', 'diffusion ', time, a**2/(zero**2*d)
        if (st /= IMPURITY_OK) error stop 'decay'
        ! Second order in the 200 cells
        if (abs(time*zero**2*d/a**2 - 1) > 1e-4_dp) error stop 'diffusion'
        call impurity_confinement(g, given(d, -2*d/a**2), time, st)
        print '(a, 2f10.5)', 'with inward speed ', time, a**2/(4*d)
        if (abs(time*4*d/a**2 - 1) > 1e-4_dp) error stop 'convection'
    end subroutine confinement
end program test_impurity_transport
