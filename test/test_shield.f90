module shield_cases
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_neutron_shield
    implicit none
contains
    subroutine check(ok, text)
        logical, intent(in) :: ok
        character(*), intent(in) :: text
        if (ok) return
        print '(a)', 'FAIL '//text
        error stop 1
    end subroutine check

    !> Breeding in an elliptic torus by OpenMC (benchmarks/engineering/shield_torus.csv): closed, and with
    !! a divertor without blanket that receives 22 % of the neutrons. Nothing is fitted to these runs
    subroutine torus
        real(dp), parameter :: openmc(4, 3) = reshape([1.2174_dp, 1.4092_dp, 0.78299_dp, 0.90208_dp, &
            1.3667_dp, 1.442_dp, 0.97321_dp, 1.0281_dp, 1.0788_dp, 1.0975_dp, 0.81512_dp, 0.82909_dp], [4, 3])
        type(neutron_shield_t) :: n
        real(dp) :: deviation(4), simple
        integer :: i, k, status
        do i = 1, 3
            do k = 1, 4
                call neutron_shield(trim(blanket_names(i)), 'steel_water', [merge(0.5_dp, 0.8_dp, mod(k, 2) == 1), &
                    0.3_dp], merge(1.0_dp, 0.78049_dp, k < 3), 1.0e6_dp, n, status)
                call check(status == 0, 'status')
                deviation(k) = n%tritium/openmc(k, i) - 1
                ! Breeding in proportion to the coverage is 3 to 21 % too high
                if (k > 2) then
                    call check(abs(deviation(k)) < n%tritium_error, 'error that was set to cover these runs')
                    simple = 0.78049_dp*openmc(k - 2, i)/openmc(k, i) - 1
                    if (i < 3) call check(abs(deviation(k)) < abs(simple), 'better than the share of the wall')
                end if
            end do
            print '(a, 4f9.4)', blanket_names(i), deviation
            call check(all(abs(deviation(1:2)) < 0.03_dp), 'closed blanket')
            call check(all(abs(deviation(3:4)) < 0.08_dp), 'blanket with a divertor')
        end do
    end subroutine torus

    !> Points of the cylinder (shield.csv) with units worked out by hand: 1 MW/m^2 are
    !! 4.433e17 neutrons/m^2/s. Blanket 50 cm, shield 45 cm: front of the coil at 2.2 + 0.025 + 0.95 m
    subroutine points
        type(neutron_shield_t) :: n
        integer :: status
        real(dp) :: front, flux
        call neutron_shield('ceramic', 'steel_water', [0.5_dp, 0.45_dp], 1.0_dp, 1.0e6_dp, n, status)
        call check(status == 0 .and. n%inside, 'status')
        ! MeV per neutron in 5 cm, without the spreading of the cylinder
        front = 0.0019119_dp/14.08_dp*1.0e6_dp/0.05_dp*(3.175_dp + 0.025_dp)/2.2_dp
        flux = 1.0e6_dp/(14.08e6_dp*1.602176634e-19_dp)*0.00048441_dp*(3.175_dp + 0.005_dp)/2.2_dp
        print '(a, 2es12.4)', 'heat [W/m^3]', n%front, front, 'flux [1/m^2/s]', n%flux, flux
        ! Largest residual of these fits, 11 %
        call check(abs(log(n%front/front)) < 0.11_dp, 'heat')
        call check(abs(log(n%flux/flux)) < 0.11_dp, 'flux')
    end subroutine points

    subroutine slopes
        type(neutron_shield_t) :: n, up, down
        real(dp) :: h, x(2), dx(2)
        integer :: i, j, k, status
        h = 1e-5_dp
        do i = 1, 3
            do j = 1, 3
                x = [0.55_dp, 0.4_dp]
                call neutron_shield(trim(blanket_names(i)), trim(shield_names(j)), x, 0.85_dp, 2.0e6_dp, n, status)
                do k = 1, 2
                    dx = 0; dx(k) = h
                    call neutron_shield(trim(blanket_names(i)), trim(shield_names(j)), x + dx, 0.85_dp, 2.0e6_dp, up, status)
                    call neutron_shield(trim(blanket_names(i)), trim(shield_names(j)), x - dx, 0.85_dp, 2.0e6_dp, down, status)
                    call check(all(abs(n%slope(k, :)/(log([up%front, up%coil, up%flux]/[down%front, down%coil, down%flux]) &
                        /(2*h)) - 1) < 1e-6_dp), 'slopes at the coil')
                    call check(all(n%slope(k, :) < 0), 'sign of a slope')
                    if (k == 1) call check(abs(n%dtritium(1)/((up%tritium - down%tritium)/(2*h)) - 1) < 1e-6_dp, &
                        'slope of the breeding in the thickness')
                end do
                call neutron_shield(trim(blanket_names(i)), trim(shield_names(j)), x, 0.85_dp + h, 2.0e6_dp, up, status)
                call neutron_shield(trim(blanket_names(i)), trim(shield_names(j)), x, 0.85_dp - h, 2.0e6_dp, down, status)
                call check(abs(n%dtritium(2)/((up%tritium - down%tritium)/(2*h)) - 1) < 1e-6_dp, 'slope in the coverage')
            end do
        end do
        call neutron_shield('ceramic', 'steel_water', [0.5_dp, 1.2_dp], 1.0_dp, 1.0e6_dp, n, status)
        call check(.not. n%inside .and. n%error(1) > 10, 'far outside of the range')
        call neutron_shield('water', 'steel_water', [0.5_dp, 0.4_dp], 1.0_dp, 1.0e6_dp, n, status)
        call check(status /= 0, 'unknown blanket')
    end subroutine slopes

    !> 1 GW of D-T fusion power burns 56.1 kg of tritium in a year of 365.25 days
    subroutine units
        real(dp) :: mass
        mass = tritium_burned(1.0e9_dp, 3.15576e7_dp)
        print '(a, f9.4)', 'tritium [kg]', mass
        ! 1 GW a/17.589 MeV = 1.11983e28 reactions, 3.01605 g/mol
        call check(abs(mass/(1.11983e28_dp/6.02214076e23_dp*3.01605e-3_dp) - 1) < 1e-5_dp, 'tritium burned')
    end subroutine units
end module shield_cases

program test_shield
    use shield_cases
    implicit none
    character(16) :: which
    call get_command_argument(1, which)
    select case (which)
    case ('torus'); call torus
    case ('points'); call points
    case ('slopes'); call slopes
    case ('units'); call units
    case default; error stop 'case'
    end select
end program test_shield
