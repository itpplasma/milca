module milca_pulse_length
    !! Poloidal flux and length of an inductive tokamak pulse (docs/power-plant.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_mu0
    use milca_plant_leaves, only: pulse_flux, pulse_flux_vjp
    use milca_bootstrap_leaves, only: bootstrap_conductivity
    use milca_plasma_closure_leaves, only: spitzer_conductivity
    use milca_profile_geometry, only: geometry_ellipse, profile_geometry_t
    use milca_coulomb_logarithm, only: coulomb_electron
    implicit none
    private
    public :: plasma_pulse_t, pulse_length, loop_voltage

    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Flux [Wb] that the ramp of the current takes, part of it from the vertical field, flux left for
    !! the flat top, its length [s], external inductance [H]. Derivatives of the length in major radius, inverse
    !! aspect ratio, elongation, current [A], inductance l_i, Ejima's coefficient, beta_p, flux swing, voltage
    type :: plasma_pulse_t
        real(dp) :: ramp = 0, vertical = 0, left = 0, length = 0, inductance = 0
        real(dp) :: slope(9) = 0
    end type plasma_pulse_t
contains
    !> swing is the flux of the solenoid, lost what breakdown, heating and the end of the pulse take
    !! [Wb], voltage that of the flat top [V]
    pure subroutine pulse_length(r, eps, kappa, current, li, ejima, beta_p, swing, lost, voltage, p)
        real(dp), intent(in) :: r, eps, kappa, current, li, ejima, beta_p, swing, lost, voltage
        type(plasma_pulse_t), intent(out) :: p
        real(dp) :: unused(2)
        call pulse_flux(r, eps, kappa, current, li, ejima, beta_p, coil_mu0, pi, p%inductance, p%ramp, p%vertical)
        p%left = swing + p%vertical - p%ramp - lost
        p%length = p%left/voltage
        call pulse_flux_vjp(r, eps, kappa, current, li, ejima, beta_p, coil_mu0, pi, 0.0_dp, -1/voltage, &
            1/voltage, p%slope(1), p%slope(2), p%slope(3), p%slope(4), p%slope(5), p%slope(6), p%slope(7), &
            unused(1), unused(2))
        p%slope(8:9) = [1/voltage, -p%length/voltage]
    end subroutine pulse_length

    !> Voltage [V] that drives the current [A] through an elliptic plasma at rest: T_e [eV], n_e
    !! [m^-3] on the axis, with the value edge at the boundary and (1 - x^2)^peaking between, conductivity
    !! with trapped electrons of the circular tokamak. The voltage is the same on all surfaces.
    pure real(dp) function loop_voltage(r, a, kappa, current, temperature, density, peaking, edge, zeff, q_edge) &
        result(voltage)
        real(dp), intent(in) :: r, a, kappa, current, temperature, density, peaking(2), edge(2), zeff, q_edge
        integer, parameter :: n = 400
        type(profile_geometry_t) :: plasma
        real(dp) :: x, t, ne, lnl, sigma, ratio, conductance, nue
        integer :: k
        call geometry_ellipse(r, a, kappa, 1.0_dp, [1.0_dp], n, 1.0_dp, plasma)
        conductance = 0
        do k = 1, n
            x = plasma%rho(k)
            t = edge(1) + (temperature - edge(1))*max(1 - x**2, 0.0_dp)**peaking(1)
            ne = edge(2) + (density - edge(2))*max(1 - x**2, 0.0_dp)**peaking(2)
            call coulomb_electron(ne, t, lnl)
            ! Collisionality (A13) of docs/bootstrap-current.md, safety factor from 1 to q_edge
            nue = 6.921e-18_dp*(1 + (q_edge - 1)*x**2)*r*ne*zeff*lnl/(t**2*(a*x/r)**1.5_dp)
            call bootstrap_conductivity(plasma%trapped(k), nue, zeff, sqrt(zeff - 1), ratio)
            call spitzer_conductivity(t, zeff, lnl, sigma)
            conductance = conductance + sigma*ratio*2*x/merge(n, 2*n, k < n)
        end do
        voltage = 2*r*current/(a**2*kappa*conductance)
    end function loop_voltage
end module milca_pulse_length
