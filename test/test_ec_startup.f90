module ec_startup_cases
    ! Cyclotron waves at the breakdown (docs/cyclotron-start-up.md): the energy of single electrons
    ! against their relativistic orbit without averages and against a published calculation, and
    ! the optical depth of a thin plasma against its limits.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ec_startup
    use milca_ec_waves, only: EC_REST_ENERGY, EC_O_MODE, EC_X_MODE
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), light = 299792458.0_dp
contains
    subroutine require(value, expected, tolerance, name)
        real(dp), intent(in) :: value, expected, tolerance
        character(*), intent(in) :: name
        print '(a, 2es16.8, a, es9.2)', name//':', value, expected, '  tolerance', tolerance
        if (.not. abs(value - expected) <= tolerance) error stop 'ec_startup: FAIL'
    end subroutine require

    subroutine sweep(harmonic, strength, mismatch, gains)
        ! Electrons at several phases and speeds. They cross in 600 to 800 periods of the strength,
        ! and their parallel energy is far above the ponderomotive barrier
        integer, intent(in) :: harmonic
        real(dp), intent(in) :: strength, mismatch
        real(dp), intent(out) :: gains(:)
        integer :: i
        !$omp parallel do schedule(dynamic)
        do i = 1, size(gains)
            call startup_orbit(harmonic, strength, mismatch, 300.0_dp, 4.0e-3_dp*(1 + 0.02_dp*i), &
                2*pi*i/size(gains), gains(i), perp=merge(2.0e-3_dp, 1.0e-5_dp, harmonic > 1))
        end do
        !$omp end parallel do
    end subroutine sweep

    subroutine check_published()
        ! Gwak et al., Nucl. Fusion 65 (2025) 056038, figure 3, case (a): 170 GHz, 1 MW, radius
        ! 0.1 m, X2 across the field, electrons of 0.03 eV. Markers of the orbits read to 4 eV and
        ! the end of the window to 0.03e-4
        real(dp), parameter :: mismatch(3) = [0.5e-4_dp, 0.75e-4_dp, 1.0e-4_dp]
        real(dp), parameter :: gain(3) = [52.0_dp, 78.0_dp, 103.0_dp] ! eV
        real(dp) :: strength
        integer :: i
        strength = startup_strength(1.0e6_dp, 0.1_dp, 170.0e9_dp)
        call require(startup_window(2, strength), 1.2e-4_dp, 0.03e-4_dp, 'window')
        do i = 1, 3
            call require(EC_REST_ENERGY*startup_gain(2, strength, mismatch(i)), gain(i), 4.0_dp, 'gain')
        end do
    end subroutine check_published

    subroutine check_orbit()
        ! An electron keeps nothing or the predicted energy. The spread of the orbits comes from the
        ! finite time in the beam and is of the order of the strength times this energy
        real(dp), parameter :: strength(2) = [1.0e-5_dp, 1.0e-3_dp], part(2) = [0.6_dp, 0.9_dp]
        real(dp) :: gains(12), mismatch, expected, mean
        integer :: n, i, caught
        do n = 1, 2
            do i = 1, 2
                mismatch = part(i)*startup_window(n, strength(n))
                expected = startup_gain(n, strength(n), mismatch)
                call sweep(n, strength(n), mismatch, gains)
                caught = count(gains > expected/2)
                mean = sum(gains, mask=gains > expected/2)/max(caught, 1)
                print '(a, i2, f5.1, i4, 12f7.3)', 'harmonic, part of the window, caught, gain', n, &
                    part(i), caught, gains/expected
                call require(mean/expected, 1.0_dp, 0.05_dp, 'kept energy')
                if (caught < size(gains)) call require(maxval(abs(gains), mask=gains < expected/2) &
                    /expected, 0.0_dp, 0.1_dp, 'others')
            end do
        end do
    end subroutine check_orbit

    subroutine check_window()
        ! Above the window and for a field below the resonance nothing is kept
        real(dp), parameter :: strength(2) = [1.0e-5_dp, 1.0e-3_dp]
        real(dp) :: gains(6), w
        integer :: n
        do n = 1, 2
            w = startup_window(n, strength(n))
            call sweep(n, strength(n), 1.1_dp*w, gains)
            call require(maxval(abs(gains))/w, 0.0_dp, 0.05_dp, 'above the window')
            call sweep(n, strength(n), -0.6_dp*w, gains)
            call require(maxval(abs(gains))/w, 0.0_dp, 0.1_dp, 'below the resonance')
        end do
    end subroutine check_window

    subroutine check_third()
        ! The third harmonic does not take along an electron at rest. At the same strength it gains
        ! less than a hundredth of what the second one gives
        real(dp), parameter :: strength = 1.0e-3_dp
        real(dp) :: gains(6)
        integer :: i
        do i = -1, 1
            call sweep(3, strength, 0.5_dp*i*strength, gains)
            call require(maxval(abs(gains))/(2*strength), 0.0_dp, 0.01_dp, 'third harmonic')
        end do
    end subroutine check_third

    subroutine check_depth()
        ! tau_O1 = pi/2 k R X sqrt(1 - X)/mu, tau_X2 = 2 pi k R X/mu, tau_O2 = 2 pi k R X (1 -
        ! X)^(3/2)/mu^2 for low temperature, at any X of the O mode and for X << 1 of the X mode. Two
        ! temperatures remove the correction that is linear in them, the next order is its square
        real(dp), parameter :: f = 140.0e9_dp, major = 5.5_dp, temperature = 20.0_dp
        real(dp) :: density, x, mu, k, tau(3, 2), expected(3)
        integer :: i
        density = 1.0e17_dp
        x = density*1.602176634e-19_dp/(8.8541878188e-12_dp*EC_REST_ENERGY/light**2*(2*pi*f)**2)
        k = 2*pi*f/light
        do i = 1, 2
            mu = EC_REST_ENERGY/(i*temperature)
            expected = k*major*x/mu*[pi/2*sqrt(1 - x), 2*pi, 1.0_dp]
            tau(:, i) = [startup_depth(EC_O_MODE, 1, f, density, i*temperature, major), &
                startup_depth(EC_X_MODE, 2, f, density, i*temperature, major), 0.0_dp]/expected
            ! O2 at 200 times the density and 4 times the temperature: at the start its rate of
            ! 1e-13 is next to the rounding of N^2
            tau(3, i) = startup_depth(EC_O_MODE, 2, f, 200*density, 4*i*temperature, major) &
                /(2*pi*k*major*200*x*(1 - 200*x)**1.5_dp/(mu/4)**2)
        end do
        print '(a, 6f12.8)', 'O1, X2, O2 over their limits at two temperatures', tau
        call require(2*tau(1, 1) - tau(1, 2), 1.0_dp, 1.0e-5_dp, 'O1')
        call require(2*tau(2, 1) - tau(2, 2), 1.0_dp, 1.0e-5_dp + 3*x, 'X2')
        call require(2*tau(3, 1) - tau(3, 2), 1.0_dp, 1.0e-4_dp, 'O2')
        ! X3 falls with the square of the temperature
        tau(1, :) = [(startup_depth(EC_X_MODE, 3, f, 200*density, 4*i*temperature, major)/i**2, i=1, 2)]
        call require(tau(1, 2)/tau(1, 1), 1.0_dp, 0.01_dp, 'X3')
        ! X2 is cut off from X = 1/2 on, also above the upper hybrid density X = 3/4
        do i = 1, 2
            tau(2, i) = startup_depth(EC_X_MODE, 2, f, density/x*(0.35_dp + 0.25_dp*i), 500.0_dp, major)
        end do
        call require(maxval(tau(2, :)), 0.0_dp, 0.0_dp, 'X2 behind its cut-off')
    end subroutine check_depth
end module ec_startup_cases

program test_ec_startup
    use ec_startup_cases
    implicit none
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('published'); call check_published()
    case ('orbit'); call check_orbit()
    case ('window'); call check_window()
    case ('third'); call check_third()
    case ('depth'); call check_depth()
    case default; error stop 'test_ec_startup: unknown case'
    end select
    print '(a)', 'ec_startup '//trim(name)//': PASS'
end program test_ec_startup
