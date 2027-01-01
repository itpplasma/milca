module milca_neutron_shield
    !! Breeding of tritium, heating and fast neutrons at the coils behind a blanket and a shield
    !! (docs/shield.md). Everything is per neutron of 14.08 MeV that arrives at the first wall.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_plant_leaves, only: breeding, breeding_vjp, attenuation, attenuation_vjp
    use milca_shield_table, only: breeding_fit, multiplication_fit, decay_fit
    implicit none
    private
    public :: neutron_shield_t, neutron_shield, tritium_burned, blanket_names, shield_names

    character(16), parameter :: blanket_names(3) = [character(16) :: 'lead_lithium', 'ceramic', 'flibe']
    character(16), parameter :: shield_names(3) = [character(16) :: 'steel_water', 'carbide_water', 'titanium_hydride']
    real(dp), parameter :: elementary = 1.602176634e-19_dp, neutron_energy = 14.08e6_dp*elementary
    !> Thicknesses [cm] of the Monte Carlo runs, lowest attenuation of the fits
    real(dp), parameter :: range_blanket(2) = [20.0_dp, 120.0_dp], range_shield(2) = [15.0_dp, 80.0_dp], &
        lowest(3) = [1.0e-6_dp, 1.0e-5_dp, 1.0e-6_dp]

    !> Tritons per neutron, heat over neutron power, and at the coil for the given wall load: heat
    !! per volume at its front [W/m^3], heat per area of the first wall [W/m^2], flux of neutrons above
    !! 0.1 MeV [1/m^2/s]. Logarithmic slopes of the last three in the thicknesses [1/m], slopes of the
    !! breeding in thickness [1/m] and coverage. Relative errors, .false. outside of the fitted range.
    type :: neutron_shield_t
        real(dp) :: tritium = 0, multiplication = 0, front = 0, coil = 0, flux = 0
        real(dp) :: dtritium(2) = 0, slope(2, 3) = 0
        real(dp) :: tritium_error = 0, multiplication_error = 0, error(3) = 0
        logical :: inside = .false.
    end type neutron_shield_t
contains
    !> Blanket and shield with the thicknesses [m], share of the neutrons whose first wall has a
    !! blanket, load of the wall [W/m^2] in front of the coil
    pure subroutine neutron_shield(blanket, shield, thickness, coverage, load, n, status)
        character(*), intent(in) :: blanket, shield
        real(dp), intent(in) :: thickness(2), coverage, load
        type(neutron_shield_t), intent(out) :: n
        integer, intent(out) :: status
        real(dp) :: b, s, q(3), scale(3), beyond, unused(6)
        integer :: i, k, j
        i = findloc(blanket_names, blanket, dim=1); j = findloc(shield_names, shield, dim=1)
        status = 1
        if (i == 0 .or. j == 0 .or. .not. (min(thickness(1), thickness(2), load) >= 0 .and. thickness(1) > 0 &
            .and. coverage > 0 .and. coverage <= 1)) return
        status = 0
        b = 100*thickness(1); s = 100*thickness(2)
        associate (c => breeding_fit(:, i), m => multiplication_fit(:, i))
            call breeding(b, coverage, c(1), c(2), c(3), c(4), c(5), c(6), n%tritium)
            call breeding_vjp(b, coverage, c(1), c(2), c(3), c(4), c(5), c(6), 1.0_dp, n%dtritium(1), n%dtritium(2), &
                unused(1), unused(2), unused(3), unused(4), unused(5), unused(6))
            n%dtritium(1) = 100*n%dtritium(1)
            n%multiplication = m(1) + m(2)*exp(-b/m(3))
            ! Real blankets have ribs and gaps: 5 %. Neutrons without a blanket: set to the largest deviation in the
            ! torus, 7.6 % with 22 % of them
            n%tritium_error = norm2([c(7)/c(1), 0.05_dp, 0.35_dp*(1 - coverage)])
            n%multiplication_error = hypot(m(4)/m(1), 0.03_dp)
        end associate
        ! Distance outside of the range in lengths of attenuation
        beyond = (max(range_blanket(1) - b, b - range_blanket(2), 0.0_dp) &
            + max(range_shield(1) - s, s - range_shield(2), 0.0_dp))/8
        ! MeV/cm, MeV and 1 per neutron to W/m^3, W/m^2 and 1/m^2/s
        scale = load*[100/14.08_dp, 1/14.08_dp, 1/neutron_energy]
        do k = 1, 3
            associate (c => decay_fit(:, k, j, i))
                call attenuation(b, s, c(1), c(2), c(3), c(4), c(5), c(6), q(k))
                call attenuation_vjp(b, s, c(1), c(2), c(3), c(4), c(5), c(6), 100/q(k), n%slope(1, k), &
                    n%slope(2, k), unused(1), unused(2), unused(3), unused(4), unused(5), unused(6))
                ! Homogeneous layers, flat wall, nuclear data
                n%error(k) = exp(norm2([c(7), 0.3_dp, beyond])) - 1
            end associate
        end do
        n%front = scale(1)*q(1); n%coil = scale(2)*q(2); n%flux = scale(3)*q(3)
        n%inside = beyond <= 0 .and. all(q > lowest)
    end subroutine neutron_shield

    !> Tritium [kg] that D-T reactions with the given power [W] burn in the time [s]
    pure real(dp) function tritium_burned(power, time) result(mass)
        real(dp), intent(in) :: power, time
        mass = power*time/(17.589e6_dp*elementary)*3.01605_dp*1.66053906892e-27_dp
    end function tritium_burned
end module milca_neutron_shield
