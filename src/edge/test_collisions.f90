!> Collisions of a test particle with a Maxwellian species: Landau operator
!> as drag and random kicks of the velocity (docs/wall-loads.md, Eqs. 1, 2).
module milca_edge_test_collisions
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t, rng_normal
    use milca_edge_impurity_leaves, only: impurity_landau_coefficients, &
        impurity_landau_coefficients_series, impurity_landau_variances, &
        impurity_coulomb_logarithm
    use milca_edge_orbit, only: orbit_frame
    implicit none
    private
    public :: landau_rates, landau_kick, landau_step, coulomb_encounter
    real(dp), parameter :: epsilon0 = 8.8541878128e-12_dp, hbar = 1.054571817e-34_dp
contains

    !> Coulomb logarithm of a particle of the charge qa [C], the mass ma [kg]
    !> and the speed [m/s] in a Maxwellian species of the thermal speed vt, for
    !> the inverse Debye length k [1/m], and its derivative in the speed: the
    !> larger of the classical and the quantum distance of closest approach.
    !> At least one.
    pure subroutine coulomb_encounter(qa, qb, ma, mb, speed, vt, k, value, slope)
        real(dp), intent(in) :: qa, qb, ma, mb, speed, vt, k
        real(dp), intent(out) :: value, slope
        real(dp) :: quantum, d_quantum
        call impurity_coulomb_logarithm(qa, qb, ma, mb, speed, vt, k, epsilon0, hbar, value, &
            slope, quantum, d_quantum)
        if (quantum < value) then
            value = quantum; slope = d_quantum
        end if
        if (value < 1) then
            value = 1; slope = 0
        end if
    end subroutine coulomb_encounter

    !> Drag [m/s^2] along the velocity relative to the species, and variances
    !> per time [m^2/s^3] along it (par) and in each direction across it
    !> (perp), for the thermal speed vt = sqrt(2 T/m) of the species, the mass
    !> of the particle over its mass and
    !> gam = Z^2 Z_b^2 e^4 n_b ln(Lambda)/(4 pi eps0^2 m^2). growth [s/m] is the
    !> derivative of ln(gam) in the speed.
    pure subroutine landau_rates(speed, vt, mass_ratio, gam, drag, par, perp, growth)
        real(dp), intent(in) :: speed, vt, mass_ratio, gam
        real(dp), intent(in), optional :: growth
        real(dp), intent(out) :: drag, par, perp
        real(dp) :: x, a_n, d_par, d_perp
        x = max(speed/vt, 1e-8_dp)
        if (x < 0.5_dp) then
            call impurity_landau_coefficients_series(x, mass_ratio, a_n, d_par, d_perp)
        else
            call impurity_landau_coefficients(x, mass_ratio, a_n, d_par, d_perp)
        end if
        call impurity_landau_variances(gam, a_n, d_par, d_perp, vt, drag, par, perp)
        if (present(growth)) drag = drag + par/2*growth
    end subroutine landau_rates

    !> Time in which the direction or the speed changes by order one.
    pure real(dp) function landau_step(speed, par, perp) result(h)
        real(dp), intent(in) :: speed, par, perp
        h = speed**2/max(perp, par/2)
    end function landau_step

    !> Kick of the velocity u relative to the species in the time h, with a
    !> further acceleration push.
    subroutine landau_kick(push, drag, par, perp, h, g, u)
        real(dp), intent(in) :: push(3), drag, par, perp, h
        type(rng_t), intent(inout) :: g
        real(dp), intent(inout) :: u(3)
        real(dp) :: speed, uh(3), e1(3), e2(3), n(3), angle
        integer :: k
        speed = norm2(u)
        uh = [0.0_dp, 0.0_dp, 1.0_dp]
        if (speed > 0) uh = u/speed
        call orbit_frame(uh, e1, e2)
        do k = 1, 3
            call rng_normal(g, n(k))
        end do
        ! Small deflections turn the velocity and keep the speed. The straight
        ! step across it would add the square of the angle to the energy.
        if (perp*h < 0.1_dp*speed**2) then
            e1 = sqrt(perp*h)/speed*(n(2)*e1 + n(3)*e2)
            angle = norm2(e1)
            u = push*h + (speed + (drag + perp/speed)*h + sqrt(par*h)*n(1)) &
                *(cos(angle)*uh + sin(angle)/max(angle, tiny(1.0_dp))*e1)
        else
            u = u + (push + drag*uh)*h + sqrt(par*h)*n(1)*uh + sqrt(perp*h)*(n(2)*e1 + n(3)*e2)
        end if
    end subroutine landau_kick
end module milca_edge_test_collisions
