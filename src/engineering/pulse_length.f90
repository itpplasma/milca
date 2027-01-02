module milca_pulse_length
    !! Poloidal flux and length of an inductive tokamak pulse (docs/power-plant.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_mu0
    use milca_plant_leaves, only: pulse_flux, pulse_flux_vjp, pulse_profile, pulse_profile_vjp, pulse_voltage, &
        pulse_voltage_vjp, pulse_collisionality, pulse_collisionality_vjp
    use milca_bootstrap_leaves, only: bootstrap_conductivity, bootstrap_conductivity_vjp, &
        bootstrap_circular_trapped, bootstrap_circular_trapped_vjp
    use milca_plasma_closure_leaves, only: spitzer_conductivity, spitzer_conductivity_vjp
    use milca_coulomb_logarithm, only: coulomb_electron
    implicit none
    private
    public :: plasma_pulse_t, pulse_length, loop_plasma_t, loop_voltage

    real(dp), parameter :: pi = acos(-1.0_dp)

    !> The formula of the conductivity lies 1 to 3 % above drift kinetics (docs/verification-chain.md)
    real(dp), parameter :: conductivity_error = 0.03_dp

    !> Flux [Wb] that the ramp of the current takes, part of it from the vertical field, flux left for
    !! the flat top, its length [s], external inductance [H]. Derivatives of the length in major radius, inverse
    !! aspect ratio, elongation, current [A], inductance l_i, Ejima's coefficient, beta_p, flux swing, voltage
    type :: plasma_pulse_t
        real(dp) :: ramp = 0, vertical = 0, left = 0, length = 0, inductance = 0
        real(dp) :: slope(9) = 0
    end type plasma_pulse_t

    !> Radii [m], elongation, current [A]. T_e [eV] and n_e [m^-3] on the axis, with the value edge at the
    !! boundary and (1 - x^2)^peaking between. Effective charge, safety factor at the edge. Derivatives of the
    !! voltage have the same type
    type :: loop_plasma_t
        real(dp) :: r = 0, a = 0, kappa = 0, current = 0, temperature = 0, density = 0, peaking(2) = 0, &
            edge(2) = 0, zeff = 0, q_edge = 0
    end type loop_plasma_t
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

    !> Voltage [V] that drives the current [A] through the elliptic plasma at rest, the same on all
    !! surfaces. status: 1 invalid input, 4 no slope in zeff at zeff = 1, where the voltage grows like
    !! sqrt(zeff - 1). error: relative, of the model and of the sum over the surfaces
    pure subroutine loop_voltage(plasma, voltage, status, slope, error)
        type(loop_plasma_t), intent(in) :: plasma
        real(dp), intent(out) :: voltage
        integer, intent(out) :: status
        type(loop_plasma_t), intent(out), optional :: slope
        real(dp), intent(out), optional :: error
        integer, parameter :: n = 400
        type(loop_plasma_t) :: g
        real(dp) :: x, l, t, ne, lnl, sigma, ratio, mean, nue, eps, ft, root, weight, every_second, bent, &
            gsigma, gratio, gft, gnue, gz, groot, gt, gn, glnl, gr, ga, gq, unused, change(2)
        integer :: k
        voltage = 0
        if (present(slope)) slope = loop_plasma_t()
        if (present(error)) error = 0
        status = 1
        associate (p => plasma)
            if (.not. (p%r > p%a .and. min(p%a, p%kappa, p%temperature, p%density, minval(p%edge)) > 0 .and. &
                minval(p%peaking) > 0 .and. p%zeff >= 1 .and. p%q_edge >= 1)) return
            status = 0
            mean = 0; every_second = 0; bent = 0; root = sqrt(p%zeff - 1)
            g = loop_plasma_t()
            do k = 1, n
                x = real(k, dp)/n; eps = p%a*x/p%r
                weight = 2*x/merge(n, 2*n, k < n)
                ! The profile vanishes at the boundary with any exponent
                l = log(max(1 - x**2, tiny(1.0_dp)))
                call pulse_profile(l, p%temperature, p%edge(1), p%peaking(1), t)
                call pulse_profile(l, p%density, p%edge(2), p%peaking(2), ne)
                call coulomb_electron(ne, t, lnl)
                call pulse_collisionality(x, p%r, p%a, ne, t, p%zeff, p%q_edge, lnl, nue)
                call bootstrap_circular_trapped(eps, ft)
                call bootstrap_conductivity(ft, nue, p%zeff, root, ratio)
                call spitzer_conductivity(t, p%zeff, lnl, sigma)
                mean = mean + weight*sigma*ratio
                if (mod(k, 2) == 0) every_second = every_second + 2*weight*sigma*ratio
                bent = bent + weight*sigma*ratio*(1/sqrt(1 - eps**2) - 1)
                if (.not. present(slope)) cycle
                gsigma = weight*ratio; gratio = weight*sigma
                call spitzer_conductivity_vjp(t, p%zeff, lnl, gsigma, gt, gz, glnl)
                g%zeff = g%zeff + gz
                call bootstrap_conductivity_vjp(ft, nue, p%zeff, root, gratio, gft, gnue, gz, groot)
                g%zeff = g%zeff + gz
                if (root > 0) g%zeff = g%zeff + groot/(2*root)
                call bootstrap_circular_trapped_vjp(eps, gft, unused)
                g%a = g%a + unused*x/p%r; g%r = g%r - unused*eps/p%r
                call pulse_collisionality_vjp(x, p%r, p%a, ne, t, p%zeff, p%q_edge, lnl, gnue, unused, gr, ga, &
                    gn, change(1), gz, gq, change(2))
                g%r = g%r + gr; g%a = g%a + ga; g%zeff = g%zeff + gz; g%q_edge = g%q_edge + gq
                gt = gt + change(1); glnl = glnl + change(2)
                call coulomb_electron(ne, t, unused, 1.0_dp, 0.0_dp, change(1))
                call coulomb_electron(ne, t, unused, 0.0_dp, 1.0_dp, change(2))
                gn = gn + glnl*change(1); gt = gt + glnl*change(2)
                call pulse_profile_vjp(l, p%temperature, p%edge(1), p%peaking(1), gt, unused, gr, ga, gq)
                g%temperature = g%temperature + gr; g%edge(1) = g%edge(1) + ga; g%peaking(1) = g%peaking(1) + gq
                call pulse_profile_vjp(l, p%density, p%edge(2), p%peaking(2), gn, unused, gr, ga, gq)
                g%density = g%density + gr; g%edge(2) = g%edge(2) + ga; g%peaking(2) = g%peaking(2) + gq
            end do
            call pulse_voltage(p%r, p%a, p%kappa, p%current, mean, voltage)
            if (present(error)) error = norm2([conductivity_error, bent/mean, every_second/mean - 1])
            if (.not. present(slope)) return
            call pulse_voltage_vjp(p%r, p%a, p%kappa, p%current, mean, 1.0_dp, gr, ga, slope%kappa, slope%current, &
                unused)
            slope%r = gr + unused*g%r; slope%a = ga + unused*g%a
            slope%temperature = unused*g%temperature; slope%density = unused*g%density
            slope%peaking = unused*g%peaking; slope%edge = unused*g%edge
            slope%zeff = unused*g%zeff; slope%q_edge = unused*g%q_edge
            if (.not. root > 0) then
                slope%zeff = 0
                status = 4
            end if
        end associate
    end subroutine loop_voltage
end module milca_pulse_length
