program test_bundle_run
    !! Integrals, the input of nested_equilibrium and the results of milca_bundle against the exact
    !! equilibrium of Solov'ev and a published table of reactivities, and the verdicts of a comparison
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gfile, only: gfile_t, gfile_write, gfile_read, gfile_convert
    use milca_bundle
    use milca_bundle_run, only: bundle_run_all, nested_input
    use milca_bundle_results
    use milca_bundle_difference, only: bundle_difference
    use milca_power_ledger
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi, charge = 1.602176634e-19_dp
    !> psi = slope*((R^2 - R0^2)^2/4 + shape^2 R^2 Z^2), the boundary at width
    real(dp), parameter :: r0 = 6.2_dp, shape2 = 0.346_dp, width = 11.0_dp, b0 = 5.3_dp
    real(dp), parameter :: slope = b0/(2*r0**2*sqrt(shape2)*2.2_dp), p_edge = 1.0e4_dp
    real(dp), parameter :: inner = sqrt(0.99_dp)*width !! last surface of the charts
    logical :: failed = .false.
    call thermal()
    call uniform()
    call nested()
    call round_trip()
    call verdicts()
    call differences()
    if (failed) error stop 1
contains
    subroutine check(name, value, reference, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, reference, limit
        print '(a44, 2es15.7, 2es10.2)', name, value, reference, value - reference, limit
        failed = failed .or. .not. abs(value - reference) <= limit
    end subroutine check

    subroutine require(name, condition)
        character(*), intent(in) :: name
        logical, intent(in) :: condition
        if (.not. condition) print '(a)', 'FAILED '//name
        failed = failed .or. .not. condition
    end subroutine require

    real(dp) function q_exact(s) result(q)
        !! Field line integral on the surface s. Equal steps converge exponentially
        real(dp), intent(in) :: s
        integer :: j
        q = sum([((r0**2 + 2*s*cos(2*pi*j/256))**(-1.5_dp), j=1, 256)])/256
        q = q*b0*r0/(2*slope*sqrt(shape2))
    end function q_exact

    real(dp) function pressure(s) result(p)
        real(dp), intent(in) :: s
        p = p_edge + 2*slope*(1 + shape2)/mu0*slope*(width**2 - s**2)
    end function pressure

    subroutine integrals(volume, energy, flux)
        !! Inside of the last surface of the charts: volume, 3/2 of the integral of the pressure and
        !! toroidal flux. Area element s/(shape R^2) ds dtheta, midpoint rule in s
        real(dp), intent(out) :: volume, energy, flux
        integer, parameter :: m = 4000, n = 64
        real(dp) :: s, ring
        integer :: i, j
        volume = 0; energy = 0; flux = 0
        do i = 1, m
            s = inner*(i - 0.5_dp)/m
            ring = sum([(1/sqrt(r0**2 + 2*s*cos(2*pi*j/n)), j=1, n)])*2*pi*2*pi/n*s/sqrt(shape2)*inner/m
            volume = volume + ring; energy = energy + 1.5_dp*pressure(s)*ring
            flux = flux + 2*pi*q_exact(s)*2*slope*s*inner/m
        end do
    end subroutine integrals

    function plasma(cocos, current, field, n) result(g)
        integer, intent(in) :: cocos, current, field, n
        type(gfile_t) :: g
        integer :: i, j
        real(dp) :: r, z, s
        ! Written in COCOS 1 and turned by the conversion that test_plasma_bundle checks
        g%header = 'exact'; g%cocos = 1
        g%r_min = 3.6_dp; g%r_max = 8.2_dp; g%z_min = -3.8_dp; g%z_max = 3.8_dp
        g%r_centre = r0; g%axis = [r0, 0.0_dp]; g%b_centre = field*b0
        g%psi_edge = current*slope*width**2
        allocate (g%f(n), g%p(n), g%ff(n), g%pp(n), g%q(n), g%psi(n, n), g%boundary(2, 400), &
            g%limiter(2, 0))
        g%f = field*b0*r0; g%ff = 0; g%pp = -2*current*slope*(1 + shape2)/mu0
        do i = 1, n
            s = width*sqrt((i - 1.0_dp)/(n - 1))
            g%q(i) = current*field*q_exact(s); g%p(i) = pressure(s)
            r = g%r_min + (g%r_max - g%r_min)*(i - 1)/(n - 1)
            do j = 1, n
                z = g%z_min + (g%z_max - g%z_min)*(j - 1)/(n - 1)
                g%psi(i, j) = current*slope*((r**2 - r0**2)**2/4 + shape2*r**2*z**2)
            end do
        end do
        do i = 1, 400
            r = sqrt(r0**2 + 2*width*cos(2*pi*i/400))
            g%boundary(:, i) = [r, width*sin(2*pi*i/400)/(r*sqrt(shape2))]
        end do
        ! The current only has to have its sign here
        g%current = current*1.24e7_dp
        call gfile_convert(g, cocos)
    end function plasma

    function bundle(g, n) result(b)
        !! Deuterium and tritium in equal parts
        type(gfile_t), intent(in) :: g
        integer, intent(in) :: n
        type(bundle_t) :: b
        integer :: k
        call bundle_start(b)
        b%device = 'tokamak'; b%format = 'eqdsk'; b%cocos = g%cocos; b%title = 'exact'
        allocate (b%gfile, source=g)
        b%rho = [((k - 1.0_dp)/(n - 1), k=1, n)]
        b%density = 0*b%rho + 1.0e20_dp; b%temperature = 0*b%rho + 1.0e4_dp
        deallocate (b%ions); allocate (b%ions(2))
        b%ions%name = [character(16) :: 'D', 'T']; b%ions%a = [2, 3]; b%ions%z = 1
        do k = 1, 2
            b%ions(k)%density = b%density/2; b%ions(k)%temperature = b%temperature
        end do
    end function bundle

    real(dp) function found(r, name) result(value)
        type(results_t), intent(in) :: r
        character(*), intent(in) :: name
        integer :: k
        value = huge(1.0_dp)
        do k = 1, size(r%values)
            if (r%values(k)%name == name) value = r%values(k)%value
        end do
    end function found

    subroutine thermal()
        !! Energy of a plasma whose profiles give the pressure of the equilibrium
        type(bundle_t) :: b
        type(results_t) :: r
        character(:), allocatable :: message
        real(dp) :: volume, energy, flux, s(1001), radius(1001), part
        integer :: k, j
        b = bundle(plasma(17, -1, 1, 129), 401)
        ! Radius of the toroidal flux of each surface, trapezoidal rule
        radius(1) = 0; s(1) = 0
        do k = 2, 1001
            s(k) = width*(k - 1)/1000.0_dp
            radius(k) = radius(k - 1) + (q_exact(s(k))*s(k) + q_exact(s(k - 1))*s(k - 1))/2
        end do
        radius = sqrt(radius/radius(1001))
        do k = 1, 401
            j = min(count(radius <= b%rho(k)), 1000)
            part = s(j) + (b%rho(k) - radius(j))/(radius(j + 1) - radius(j))*(s(j + 1) - s(j))
            b%temperature(k) = pressure(part)/(2*1.0e20_dp*charge)
        end do
        b%ions(1)%temperature = b%temperature; b%ions(2)%temperature = b%temperature
        b%temperature_error = 0.1_dp*b%temperature; b%density_error = 0.05_dp*b%density
        call bundle_run_all(b, '.', '/nowhere', r, message)
        call require('account: '//message, message == '')
        call integrals(volume, energy, flux)
        ! Cubic splines of the flux on 129 points. The programs get 41 nodes, whose straight lines
        ! are wrong by h^2/8 p''/p = 1.6e-4
        call check('volume [m^3]', found(r, 'volume'), volume, 1.0e-4_dp*volume)
        call check('thermal energy [MJ]', found(r, 'thermal energy'), energy*1.0e-6_dp, &
            3.0e-4_dp*energy*1.0e-6_dp)
        do k = 1, size(r%values)
            if (r%values(k)%name == 'thermal energy') call check('its error from the input', &
                r%values(k)%input/r%values(k)%value, sqrt(0.1_dp**2 + 0.05_dp**2), 1.0e-6_dp)
        end do
        ! The first ion, a quarter of the pressure, states errors of its own. It no longer follows the
        ! temperature error of the electrons
        b%ions(1)%density_error = 0.08_dp*b%ions(1)%density
        b%ions(1)%temperature_error = 0.3_dp*b%ions(1)%temperature
        call bundle_run_all(b, '.', '/nowhere', r, message)
        do k = 1, size(r%values)
            if (r%values(k)%name == 'thermal energy') call check('its error with one of a single ion', &
                r%values(k)%input/r%values(k)%value, sqrt(0.05_dp**2 + (0.1_dp*0.75_dp)**2 &
                + (0.08_dp/4)**2 + (0.3_dp/4)**2), 1.0e-6_dp)
        end do
        call require('programs that are missing', count(r%models%state == 'failed') == 1 .and. &
            r%models(2)%name == 'nested_equilibrium')
    end subroutine thermal

    subroutine uniform()
        !! Reactivity 1.136e-16 cm^3/s at 10 keV: table VIII of Bosch and Hale, Nucl. Fusion 32,
        !! 611 (1992), four digits. Radiation of hydrogen at low temperature: 5.35e-37 n^2 T^(1/2)
        !! W/m^3 with T in keV, J. Wesson, Tokamaks. Collisions between electrons add less than 1 % at
        !! 1 keV
        type(bundle_t) :: b
        type(results_t) :: r
        character(:), allocatable :: message
        real(dp) :: volume, unused(2)
        b = bundle(plasma(3, 1, 1, 129), 11)
        call bundle_run_all(b, '.', '/nowhere', r, message)
        call integrals(volume, unused(1), unused(2))
        call check('fusion power [MW]', found(r, 'fusion power of D-T'), 0.25e40_dp*1.136e-22_dp* &
            17.59_dp*charge*volume, 6.0e-4_dp*found(r, 'fusion power of D-T'))
        b%temperature = 1000; b%ions(1)%temperature = 1000; b%ions(2)%temperature = 1000
        call bundle_run_all(b, '.', '/nowhere', r, message)
        call check('bremsstrahlung [MW]', found(r, 'bremsstrahlung'), 5.35e3_dp*volume*1.0e-6_dp, &
            0.01_dp*found(r, 'bremsstrahlung'))
        associate (l => r%ledger)
            call check('energy in the ledger', l%value(W_THERMAL), found(r, 'thermal energy'), 0.0_dp)
        end associate
    end subroutine uniform

    subroutine nested()
        !! Toroidal flux, iota and pressure for nested_equilibrium with both signs of current and
        !! field. iota is positive if the field turns counter-clockwise in (R, Z), so that it is
        !! negative for a current along the field
        integer, parameter :: most = 1024
        type(gfile_t) :: g
        character(:), allocatable :: message
        character(16) :: iota_type, pressure_type
        character(64) :: wout_file
        real(dp) :: phiedge, rbc(-1:1, 0:32), rbs(-1:1, 0:32), zbc(-1:1, 0:32), zbs(-1:1, 0:32), &
            profile_knots(most), iota_values(most), iota_slopes(most), pressure_values(most), &
            pressure_slopes(most), volume, energy, flux, s, worst(3), part, tolerance
        integer :: nfp, mpol, ntor, n_knots, max_iterations, radial_elements, map_mpol, io, current, &
            field, k, j, m
        namelist /nested_input/ nfp, mpol, ntor, phiedge, rbc, rbs, zbc, zbs, n_knots, profile_knots, &
            iota_type, pressure_type, iota_values, iota_slopes, pressure_values, pressure_slopes, &
            max_iterations, radial_elements, map_mpol, tolerance, wout_file
        call integrals(volume, energy, flux)
        do current = -1, 1, 2
            do field = -1, 1, 2
                g = plasma(12, current, field, 129)
                call nested_input_file(g, message)
                call require('input of nested_equilibrium: '//message, message == '')
                rbc = 0; rbs = 0; zbc = 0; zbs = 0
                open (newunit=io, file='exact.nml', status='old', action='read')
                read (io, nml=nested_input)
                close (io)
                worst = 0
                do k = 1, n_knots
                    ! The surface with this toroidal flux by bisection of its integral
                    s = surface_of(profile_knots(k)*flux)
                    worst(1) = max(worst(1), abs(iota_values(k)*q_exact(s) + current*field))
                    worst(2) = max(worst(2), abs(pressure_values(k) - pressure(s))/pressure(0.0_dp))
                end do
                do j = 1, 64
                    part = 0; s = 0
                    do m = 0, mpol
                        part = part + rbc(0, m)*cos(2*pi*m*j/64) + rbs(0, m)*sin(2*pi*m*j/64)
                        s = s + zbc(0, m)*cos(2*pi*m*j/64) + zbs(0, m)*sin(2*pi*m*j/64)
                    end do
                    worst(3) = max(worst(3), abs(sqrt((part**2 - r0**2)**2/4 + shape2*part**2*s**2) &
                        /inner - 1))
                end do
                ! The midpoint rule of surface_of is wrong by 2e-5 of the flux
                call check('toroidal flux [Wb]', phiedge, flux, 1.0e-4_dp*flux)
                call check('iota, both signs', worst(1), 0.0_dp, 2.0e-4_dp)
                call check('pressure', worst(2), 0.0_dp, 2.0e-4_dp)
                call check('boundary', worst(3), 0.0_dp, 2.0e-4_dp)
            end do
        end do
    end subroutine nested

    subroutine nested_input_file(g, message)
        !! The name of the procedure is that of the namelist
        type(gfile_t), intent(in) :: g
        character(:), allocatable, intent(out) :: message
        call nested_input(g, 'exact.nml', 'wout_exact.nc', message)
    end subroutine nested_input_file

    real(dp) function surface_of(flux) result(s)
        real(dp), intent(in) :: flux
        real(dp) :: low, high, sum_, x
        integer :: i, k
        low = 0; high = width
        do i = 1, 50
            s = (low + high)/2
            sum_ = 0
            do k = 1, 100
                x = s*(k - 0.5_dp)/100
                sum_ = sum_ + 2*pi*q_exact(x)*2*slope*x*s/100
            end do
            if (sum_ < flux) then
                low = s
            else
                high = s
            end if
        end do
    end function surface_of

    function sample() result(r)
        type(results_t) :: r
        r%title = "A plasma's title"; r%code = 'MILCA'; r%time = 2
        r%models = [model_t('one', 'beam', 'done', '', 1.5_dp), model_t('two', '', 'failed', &
            'exit 1, it''s broken', 0.0_dp)]
        r%values = [value_t('one', 'beam', 'power', 'MW', 2.0_dp, 0.001_dp, 0.3_dp, 0.0_dp), &
            value_t('one', 'beam', 'current', 'MA', -1/3.0_dp, 0.1_dp), &
            value_t('two', '', 'load', 'MW/m^2', 1.0_dp, 0.05_dp, 0.0_dp, 0.05_dp)]
        r%curves = [curve_t('one', 'beam', 'heat', 'W', [0.0_dp, 0.5_dp, 1.0_dp], [1.0_dp, -2/3.0_dp, -1.0_dp])]
        call r%ledger%set(W_THERMAL, 1/3.0_dp); r%has_ledger = .true.
    end function sample

    subroutine round_trip()
        type(results_t) :: a, b
        character(:), allocatable :: message
        a = sample()
        call results_write('.', a, message)
        call results_read('.', b, message)
        call require('read results: '//message, message == '')
        if (failed) return
        call require('texts', b%title == a%title .and. all(b%models%reason == a%models%reason) .and. &
            all(b%values%name == a%values%name) .and. all(b%values%unit == a%values%unit))
        call require('numbers', all(.not. abs(b%values%value - a%values%value) > 0) .and. &
            all(abs(b%values%numerical - a%values%numerical) <= 1.0e-4_dp*abs(a%values%numerical)) .and. &
            b%values(2)%input < 0 .and. .not. abs(b%values(3)%input) > 0)
        ! Nine digits
        call check('curve', maxval(abs(b%curves(1)%y - a%curves(1)%y)), 0.0_dp, 1.0e-8_dp)
        call check('ledger', b%ledger%value(W_THERMAL), a%ledger%value(W_THERMAL), 0.0_dp)
    end subroutine round_trip

    subroutine verdicts()
        !! Within errors of 1 %, within larger errors, outside of them, and without an error
        type(results_t) :: a, b
        a = sample(); b = a; b%code = 'another'
        b%values(1)%value = 2.0019_dp ! 0.095 % within 0.1 %
        b%values(2)%value = -0.33_dp ! the errors from input and model are not known
        b%values(3)%value = 1.19_dp ! 19 % of the first within 20 % of errors
        call expect(a, b, .true., [character(40) :: '| power | MW | 2.0000 | 2.0019', &
            'undecided, an error is not known', 'load', '1, undecided 2, different 0'], 'power', '| agree |')
        b%values(1)%value = 2.0021_dp ! 0.105 % outside
        call expect(a, b, .true., [character(40) :: '0, undecided 2, different 1'], 'power', '| DIFFER |')
        ! With different inputs the error of 15 % from each of them counts
        call expect(a, b, .false., [character(40) :: '0, undecided 3, different 0'], 'power', '| undecided |')
        b%values(3)%value = 1.3_dp
        call expect(a, b, .true., [character(40) :: 'different 2'], 'load', '| DIFFER |')
        ! 13 % within 17 %. The same code has the same model, which leaves 9 %
        b%values(3)%value = 1.15_dp
        call expect(a, b, .true., [character(40) :: 'different 1'], 'load', '| undecided |')
        b%code = a%code
        call expect(a, b, .true., [character(40) :: 'different 2'], 'load', '| DIFFER |')
        b%values(3)%unit = 'kW/m^2'
        call expect(a, b, .true., [character(40) :: 'different 1'], 'load', 'units differ')
    end subroutine verdicts

    subroutine differences()
        !! Each part of the input that a model uses, changed by 1 % in the second bundle only
        type(bundle_t) :: a, b
        a = bundle(plasma(3, 1, 1, 33), 11)
        deallocate (a%sources, a%beams, a%launchers, a%antennas)
        allocate (a%sources(1), a%beams(1), a%launchers(1), a%antennas(1))
        a%sources(1)%name = 'ohmic'; a%sources(1)%ions = 0*a%rho + 1.0e5_dp
        a%beams(1)%name = 'one'; a%beams(1)%power = 1.0e6_dp
        a%launchers(1)%name = 'two'; a%launchers(1)%mode = 'O'; a%launchers(1)%power = 1.0e6_dp
        a%antennas(1)%name = 'three'; a%antennas(1)%power = 1.0e6_dp
        a%ions(1)%fast = 0*a%rho + 1.0e18_dp
        call differ(a, a, 'stated input', .true.)
        b = a; b%gfile%p = 1.01_dp*b%gfile%p; call differ(a, b, 'pressure of the equilibrium', .false.)
        b = a; b%density(5) = 1.01_dp*b%density(5); call differ(a, b, 'electron density', .false.)
        b = a; b%ions(2)%temperature = 1.01_dp*b%ions(2)%temperature
        call differ(a, b, 'temperature of T', .false.)
        ! Without a list the charge is that of the nucleus
        b = a; b%ions(2)%charge = 0*b%rho + 0.99_dp; call differ(a, b, 'charge of T', .false.)
        b = a; deallocate (b%ions(1)%fast); call differ(a, b, 'fast D', .false.)
        b = a; b%sources(1)%ions = 1.01e5_dp + 0*b%rho; call differ(a, b, 'source ohmic, to ions', .false.)
        b = a; b%beams(1)%power = 1.01e6_dp; call differ(a, b, 'beam one, power', .false.)
        b = a; b%launchers(1)%toroidal_angle = 0.01_dp
        call differ(a, b, 'launcher two, place and direction', .false.)
        b = a; b%antennas(1)%power = 1.01e6_dp; call differ(a, b, 'power of the antennas', .false.)
    end subroutine differences

    subroutine differ(a, b, name, equal)
        type(bundle_t), intent(in) :: a, b
        character(*), intent(in) :: name
        logical, intent(in) :: equal
        character(256) :: line
        integer :: io, status, lines
        logical :: same, named
        open (newunit=io, file='difference.md', status='replace', action='readwrite')
        call bundle_difference(io, a, b, same)
        rewind (io)
        lines = 0; named = .false.
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            if (line(1:1) == '|') lines = lines + 1
            named = named .or. index(line, '| '//name//' |') == 1
        end do
        close (io)
        ! Two lines are the head of the table
        call require('difference of '//name, named .and. lines == 3 .and. (same .eqv. equal))
    end subroutine differ

    subroutine expect(a, b, same, texts, name, verdict)
        type(results_t), intent(in) :: a, b
        logical, intent(in) :: same
        character(*), intent(in) :: texts(:), name, verdict
        character(512) :: line
        logical :: there(size(texts)), right
        integer :: io, status, k
        open (newunit=io, file='comparison.md', status='replace', action='readwrite')
        call results_compare(io, a, b, same)
        rewind (io)
        there = .false.; right = .false.
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            do k = 1, size(texts)
                there(k) = there(k) .or. index(line, trim(texts(k))) > 0
            end do
            right = right .or. index(line, '| '//name//' |') > 0 .and. index(line, trim(verdict)) > 0
        end do
        close (io)
        call require('comparison of '//name//', '//verdict, all(there) .and. right)
    end subroutine expect
end program test_bundle_run
