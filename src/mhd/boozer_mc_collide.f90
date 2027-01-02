!> Collisions of a fast ion between two parts of its orbit (docs/markers.md, "Collisions"): the
!> Landau operator on Maxwellian electrons or ions at rest, for the speed of the ion and its part
!> along the field. The card does the same with the same generated leaves (boozer_mc_gpu.cu).
module milca_boozer_mc_collide
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_orbit_leaves, only: orbit_turn, orbit_kick
    use milca_edge_impurity_background, only: epsilon0_si
    use milca_edge_impurity_leaves, only: impurity_landau_rate
    use milca_edge_test_collisions, only: coulomb_encounter, landau_rates
    use milca_plasma_mc, only: mc_plasma_t
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: collide_rates, collide_step
    real(dp), parameter, public :: collide_electron_mass = 9.1093837015e-31_dp
    !> A slower ion is given this speed [m/s] to have a direction
    real(dp), parameter, public :: collide_slowest = 1e-3_dp
contains

    !> Drag [m/s^2] and variances per time [m^2/s^3] along and across the velocity of an ion of the
    !> mass [kg], charge number and speed in the electrons (part 1) or ions (2) of a plasma of the
    !> electron density [m^-3] and the temperature [J] of this part. nu [1/s] is the rate at which
    !> they change the velocity.
    pure subroutine collide_rates(plasma, part, mass, charge, density, temperature, speed, drag, &
            par, perp, nu)
        type(mc_plasma_t), intent(in) :: plasma
        integer, intent(in) :: part
        real(dp), intent(in) :: mass, charge, density, temperature, speed
        real(dp), intent(out) :: drag, par, perp, nu
        real(dp) :: debye, logarithm, slope, gam, vt, mb, qb, nb, d(3)
        integer :: k
        drag = 0; par = 0; perp = 0
        debye = sqrt(qe**2*density*(1 + sum(plasma%share*plasma%charge**2))/(epsilon0_si*temperature))
        logarithm = plasma%coulomb_log; slope = 0
        do k = merge(0, 1, part == 1), merge(0, size(plasma%mass), part == 1)
            if (k == 0) then
                mb = collide_electron_mass; qb = qe; nb = density
            else
                mb = plasma%mass(k); qb = plasma%charge(k)*qe; nb = plasma%share(k)*density
            end if
            vt = sqrt(2*temperature/mb)
            if (.not. plasma%coulomb_log > 0) call coulomb_encounter(charge*qe, qb, mass, mb, speed, &
                vt, debye, logarithm, slope)
            call impurity_landau_rate(charge*qe, qb, logarithm, nb, epsilon0_si, mass, gam)
            call landau_rates(speed, vt, mass/mb, gam, d(1), d(2), d(3), slope/logarithm)
            drag = drag + d(1); par = par + d(2); perp = perp + d(3)
        end do
        ! an ion colder than the plasma is heated over the thermal speed
        nu = abs(drag)/max(speed, sqrt(temperature/mass)) + (par + 2*perp)/max(speed**2, 3*temperature/mass)
    end subroutine collide_rates

    !> Speed and its part along the field after the time h, for three standard normal numbers.
    pure subroutine collide_step(drag, par, perp, h, n, speed, along)
        real(dp), intent(in) :: drag, par, perp, h, n(3)
        real(dp), intent(inout) :: speed, along
        real(dp) :: across, v(2)
        across = sqrt(max(speed**2 - along**2, 0.0_dp))
        ! Small deflections turn the velocity and keep the speed. The straight step across it would
        ! add the square of the angle to the energy.
        if (perp*h < 0.1_dp*speed**2) then
            call orbit_turn(speed, along, across, drag, par, perp, h, n(1), n(2), n(3), v(1), v(2))
        else
            call orbit_kick(speed, along, across, drag, par, perp, h, n(1), n(2), n(3), v(1), v(2))
        end if
        speed = max(abs(v(1)), collide_slowest); along = v(2)
    end subroutine collide_step
end module milca_boozer_mc_collide
