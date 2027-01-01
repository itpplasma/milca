module ec_pass_cases
    ! Reflection, polarisation and power balance of docs/electron-cyclotron-waves.md, passes
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_targets, only: mesh_add_triangles, mesh_finalize
    use milca_neutron_load, only: neutron_wall_t, neutron_wall_offset, neutron_wall_grid
    use milca_profile_geometry, only: shell_volumes
    use milca_ec_waves, only: ec_wave_t, ec_polarisation, EC_O_MODE, EC_X_MODE, EC_REST_ENERGY
    use milca_ec_deposition, only: ec_flux_medium_t, ec_flux_medium, ec_beam_t, ec_result_t, &
        ec_heat, EC_PARAMETERS
    use milca_ec_passes
    use ec_test_media
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), light = 299792458.0_dp
    real(dp), parameter :: frequency = 100.0e9_dp, charge = 1.602176634e-19_dp
    real(dp), parameter :: mass = EC_REST_ENERGY*charge/light**2
    real(dp), parameter :: resonant = 2*pi*frequency*mass/charge
    real(dp), parameter :: critical = 8.8541878188e-12_dp*mass*(2*pi*frequency/charge)**2
    type(tube_t), target :: tube
    type(ec_flux_medium_t), target :: medium
    type(ec_wall_t), target :: wall
contains
    subroutine require(value, expected, tolerance, text)
        real(dp), intent(in) :: value, expected, tolerance
        character(*), intent(in) :: text
        print '(a, 2es16.8, a, es9.2)', text//': ', value, expected, '  tolerance', tolerance
        if (.not. abs(value - expected) <= tolerance) error stop 'failed'
    end subroutine require

    subroutine check_polarisation()
        ! The field solves the wave equation at low density with the electrons driven by
        ! v + i v x Y = E. A mirror keeps the mode at normal incidence and with B across the
        ! mirror, and with B in the mirror and in the plane of incidence the share (1 - k^2)^2/(1
        ! + k^2)^2 of the O mode is left.
        real(dp), parameter :: x = 1.0e-6_dp
        real(dp), parameter :: n(3) = [0.0_dp, 0.0_dp, 1.0_dp]
        real(dp) :: d(3), y(3), after(3), left, k, c, s, field
        complex(dp) :: e(3), o(3), v(3), r(3), m(3, 3)
        integer :: i, j, mode
        do i = 1, 5
            field = 0.2_dp + 0.37_dp*i
            y = field*[0.48_dp, 0.6_dp, 0.64_dp]
            d = [sin(0.7_dp*i)*cos(1.1_dp*i), sin(0.7_dp*i)*sin(1.1_dp*i), cos(0.7_dp*i)]
            do mode = 1, 2
                e = ec_polarisation(mode, d, y)
                call require(abs(sum(d*e)), 0.0_dp, 1.0e-14_dp, 'across the wave')
                call require(norm2(abs(e)), 1.0_dp, 1.0e-14_dp, 'norm')
                ! (1 - N^2) E_across = X v_across, so v across d is along E
                m = 0
                do j = 1, 3
                    m(j, j) = 1
                end do
                m(1, 2) = (0, 1)*y(3); m(2, 1) = -(0, 1)*y(3); m(3, 1) = (0, 1)*y(2)
                m(1, 3) = -(0, 1)*y(2); m(2, 3) = (0, 1)*y(1); m(3, 2) = -(0, 1)*y(1)
                v = solve(m, e)
                v = v - d*sum(d*v)
                r = v - e*dot_product(e, v)
                call require(norm2(abs(r))/norm2(abs(v)), 0.0_dp, 1.0e-13_dp, 'wave equation')
                ! The O mode is the one with the larger index below the resonance
                if (mode == 1) o = v
                if (mode == 1) left = real(dot_product(e, v))
            end do
            call require(sign(1.0_dp, (real(dot_product(e, v)) - left)*(1 - field)), 1.0_dp, &
                0.0_dp, 'order of the modes')
            ! Normal incidence
            call ec_reflect(ec_polarisation(1, n, y), n, n, (0.0_dp, 0.0_dp), e, left)
            call require(abs(dot_product(ec_polarisation(1, -n, y), e)), 1.0_dp, 1.0e-14_dp, &
                'normal incidence')
            call require(left, 1.0_dp, 1.0e-14_dp, 'ideal mirror')
            ! B across the mirror, then in the mirror
            c = d(3); s = sqrt(1 - c**2)
            after = d - 2*n*c
            call ec_reflect(ec_polarisation(2, d, field*n), d, n, (0.0_dp, 0.0_dp), e, left)
            call require(abs(dot_product(ec_polarisation(2, after, field*n), e)), 1.0_dp, &
                1.0e-14_dp, 'field across the mirror')
            d = [s, 0.0_dp, c]; after = [s, 0.0_dp, -c]; y = [field, 0.0_dp, 0.0_dp]
            k = s/(field*c**2/2 + sqrt(field**2*c**4/4 + s**2))
            call ec_reflect(ec_polarisation(1, d, y), d, n, (0.0_dp, 0.0_dp), e, left)
            call require(abs(dot_product(ec_polarisation(1, after, y), e))**2, &
                ((1 - k**2)/(1 + k**2))**2, 1.0e-13_dp, 'field in the mirror')
        end do
    end subroutine check_polarisation

    function solve(a, b) result(x)
        complex(dp), intent(in) :: a(3, 3), b(3)
        complex(dp) :: x(3), m(3, 4)
        integer :: i, j
        m(:, :3) = a; m(:, 4) = b
        do i = 1, 3
            m(i, :) = m(i, :)/m(i, i)
            do j = 1, 3
                if (j /= i) m(j, :) = m(j, :) - m(j, i)*m(i, :)
            end do
        end do
        x = m(:, 4)
    end function solve

    subroutine check_metal()
        ! Against Fresnel's formulas of a metal with n^2 = i/(omega epsilon_0 rho), from which the
        ! surface impedance 1/n differs by 1/(2 |n|^2), and the absorption 16 Re(zeta)/3 of
        ! isotropic waves. Graphite at 100 GHz.
        real(dp), parameter :: resistivity = 1.0e-5_dp, d(3) = [0.8_dp, 0.0_dp, -0.6_dp]
        complex(dp) :: index, rs, rp, e(3), q, zeta
        real(dp) :: left
        index = sqrt((0, 1)/(2*pi*frequency*8.8541878188e-12_dp*resistivity))
        zeta = 1/index
        q = sqrt(index**2 - 0.64_dp)
        rs = (0.6_dp - q)/(0.6_dp + q); rp = (q - 0.6_dp*index**2)/(q + 0.6_dp*index**2)
        call ec_reflect([(0.0_dp, 0.0_dp), (1.0_dp, 0.0_dp), (0.0_dp, 0.0_dp)], d, &
            [0.0_dp, 0.0_dp, 1.0_dp], zeta, e, left)
        call require((1 - left)/(1 - abs(rs)**2), 1.0_dp, 1/abs(index)**2, 'field along the metal')
        call ec_reflect([(0.6_dp, 0.0_dp), (0.0_dp, 0.0_dp), (0.8_dp, 0.0_dp)], d, &
            [0.0_dp, 0.0_dp, 1.0_dp], zeta, e, left)
        call require((1 - left)/(1 - abs(rp)**2), 1.0_dp, 1/abs(index)**2, 'field across')
        wall%resistivity = resistivity
        ! 1 - |r_p|^2 = 4 c Re(zeta)/|c + zeta|^2 gives the next order -3/2 Re(zeta) ln(1/|zeta|)
        call require(ec_wall_absorption(wall, frequency)/(16*real(zeta)/3), &
            1 - 1.5_dp*real(zeta)*log(1/abs(zeta)), abs(zeta), 'isotropic waves')
        call require(real(zeta), sqrt(pi*frequency*1.25663706e-6_dp*resistivity)/376.730313_dp, &
            1.0e-9_dp, 'impedance')
        wall%loss = 0.25_dp; wall%resistivity = 0
        call require(ec_wall_absorption(wall, frequency), 0.25_dp, 1.0e-8_dp, 'ports')
    end subroutine check_metal

    subroutine plasma(helix, density, temperature, field)
        ! Density and temperature n0 (1 - s)^2 and T0, field at the major radius, both over critical
        ! and resonant
        real(dp), intent(in) :: helix, density, temperature, field
        real(dp) :: s(21)
        integer :: i, status
        s = [(i/20.0_dp, i=0, 20)]
        tube%helix = helix
        call ec_flux_medium(tube, field*resonant/(2*tube%flux/tube%minor**2), &
            merge(1, tube%n, helix == 0), s, density*critical*(1 - s)**2, &
            temperature*(1 - 0.9_dp*s), medium, status)
        if (status /= 0) error stop 'medium'
    end subroutine plasma

    subroutine offset(distance, nt, nz)
        real(dp), intent(in) :: distance
        integer, intent(in) :: nt, nz
        type(neutron_wall_t) :: around
        real(dp), allocatable :: points(:, :, :), shift(:, :, :)
        call neutron_wall_offset(tube, medium%nfp, distance, nt, nz, points, shift)
        call neutron_wall_grid(points, medium%nfp, around, reduce=.false.)
        wall%mesh = around%mesh
    end subroutine offset

    subroutine box(low, high)
        ! Walls across x at low and high
        real(dp), intent(in) :: low, high
        real(dp) :: t(3, 3, 4)
        integer :: i
        do i = 0, 1
            t(1, :, 2*i + 1:2*i + 2) = merge(low, high, i == 0)
            t(2:3, 1, 2*i + 1) = [-2.0_dp, -2.3_dp]; t(2:3, 2, 2*i + 1) = [2.5_dp, -2.3_dp]
            t(2:3, 3, 2*i + 1) = [2.5_dp, 2.0_dp]
            t(2:3, 1, 2*i + 2) = [-2.0_dp, -2.3_dp]; t(2:3, 2, 2*i + 2) = [2.5_dp, 2.0_dp]
            t(2:3, 3, 2*i + 2) = [-2.0_dp, 2.0_dp]
        end do
        call mesh_add_triangles(wall%mesh, 1, t, spread(0, 1, 4))
        call mesh_finalize(wall%mesh, 8)
    end subroutine box

    type(ec_beam_t) function radial(mode) result(beam)
        integer, intent(in) :: mode
        beam%wave = ec_wave_t(frequency, mode, 1.0e-8_dp)
        beam%position = [6.3_dp, 0.0_dp, 0.0_dp]; beam%direction = [-1.0_dp, 0.0_dp, 0.0_dp]
    end function radial

    subroutine check_bounces()
        ! A ray along the major radius in the midplane returns on itself with the same optical depth
        ! and mode, so that the passes are a geometric series
        type(ec_passes_t) :: many
        type(ec_result_t) :: one
        type(ec_beam_t) :: beam
        real(dp), parameter :: edges(3) = [0.0_dp, 0.5_dp, 1.0_dp]
        integer, parameter :: passes = 6
        real(dp) :: a, rest, r
        integer :: k
        call plasma(0.0_dp, 0.3_dp, 60.0_dp, 1.0_dp)
        call box(4.9_dp, 6.4_dp)
        wall%loss = 0.05_dp; wall%resistivity = 1.0e-4_dp
        beam = radial(EC_O_MODE)
        call ec_heat(medium, beam, edges, one)
        a = one%absorbed
        if (a < 0.1_dp .or. a > 0.9_dp) error stop 'no partial absorption'
        r = (1 - a)*0.95_dp*reflected()
        call ec_multipass(medium, beam, wall, edges, passes, 0.0_dp, many)
        rest = 1
        do k = 1, passes
            call require(many%absorbed(k), a*rest, 1.0e-6_dp, 'absorbed in a pass')
            call require(many%wall(k), rest*(1 - a) - rest*r, 1.0e-6_dp, 'lost at the wall')
            rest = rest*r
        end do
        call require(many%left, rest, 1.0e-6_dp, 'left')
        call require(sum(many%power), a*(1 - rest)/(1 - r), 1.0e-6_dp, 'in the shells')
    contains
        real(dp) function reflected()
            complex(dp) :: z
            z = (1, -1)*sqrt(pi*frequency*1.25663706e-6_dp*wall%resistivity)/376.730313_dp
            reflected = abs((z - 1)/(z + 1))**2
        end function reflected
    end subroutine check_bounces

    type(ec_beam_t) function oblique(mode) result(beam)
        integer, intent(in) :: mode
        beam%wave = ec_wave_t(frequency, mode, 1.0e-8_dp)
        beam%position = [6.55_dp, 0.0_dp, 0.05_dp]
        beam%direction = [-0.9_dp, 0.4_dp, 0.1_dp]/norm2([0.9_dp, 0.4_dp, 0.1_dp])
    end function oblique

    subroutine check_conservation()
        ! In a helical tube both modes mix at every reflection, and the power is found again
        type(ec_passes_t) :: r
        type(ec_beam_t) :: beam
        real(dp) :: edges(21), first
        integer :: i, mode
        edges = [(i/20.0_dp, i=0, 20)]
        call plasma(0.4_dp, 0.3_dp, 1500.0_dp, 0.5_dp)
        call offset(0.12_dp, 48, 32)
        wall%loss = 0.02_dp; wall%resistivity = 1.0e-5_dp
        do mode = 1, 2
            beam = oblique(mode)
            beam%radius = 0.02_dp; beam%rings = 2; beam%spokes = 4
            call ec_multipass(medium, beam, wall, edges, 5, 1.0e-4_dp, r, purity=0.9_dp)
            print '(a, 5f9.5)', 'absorbed', r%absorbed
            print '(a, 5f9.5)', 'wall    ', r%wall
            print '(a, 2f9.5)', 'left, hybrid', r%left, r%hybrid
            call require(sum(r%absorbed) + sum(r%wall) + r%left + r%hybrid, 1.0_dp, 1.0e-12_dp, &
                'power')
            call require(sum(r%power), sum(r%absorbed), 1.0e-12_dp, 'shells')
            first = r%absorbed(1)
            ! A polarising mirror after a pure launch leaves no second mode, which the other
            ! absorption of both modes at the second harmonic shows
            wall%keep_mode = .true.
            call ec_multipass(medium, beam, wall, edges, 5, 1.0e-4_dp, r)
            print '(a, 5f9.5)', 'kept mode', r%absorbed
            wall%keep_mode = .false.
            call require(sum(r%absorbed) + sum(r%wall) + r%left + r%hybrid, 1.0_dp, 1.0e-12_dp, &
                'power with kept mode')
        end do
    end subroutine check_conservation

    subroutine check_derivative()
        ! Derivatives through three passes against differences of whole runs
        type(ec_passes_t) :: r, up, down
        type(ec_beam_t) :: beam, moved
        type(ec_flux_medium_t), target :: other
        real(dp) :: edges(2), h, change(4), e(3)
        integer :: k
        edges = [0.0_dp, 1.0_dp]
        call plasma(0.4_dp, 0.3_dp, 1500.0_dp, 0.5_dp)
        call offset(0.12_dp, 48, 32)
        wall%loss = 0.02_dp; wall%resistivity = 1.0e-5_dp
        beam = oblique(EC_O_MODE); beam%wave%tolerance = 1.0e-10_dp
        call ec_multipass(medium, beam, wall, edges, 3, 0.0_dp, r, gradient=.true.)
        do k = 1, EC_PARAMETERS
            h = 1.0e-5_dp
            call run(h, up); call run(-h, down)
            change = (values(up) - values(down))/(2*h)
            print '(a, i3, 8es13.5)', 'parameter', k, change, r%derivative(:, k)
            if (any(abs(change - r%derivative(:, k)) > 1.0e-4_dp*(1 + abs(change)))) &
                error stop 'derivative'
        end do
    contains
        subroutine run(s, out)
            real(dp), intent(in) :: s
            type(ec_passes_t), intent(out) :: out
            moved = beam; other = medium
            e = 0
            if (k <= 6) e(1 + mod(k - 1, 3)) = s
            if (k <= 3) moved%position = beam%position + e
            if (k > 3 .and. k <= 6) moved%direction = turned(beam%direction, e)
            if (k == 7) moved%wave%frequency = beam%wave%frequency*exp(s)
            if (k == 8) call scaled(1, exp(s))
            if (k == 9) call scaled(2, exp(s))
            if (k == 10) other%field = medium%field*exp(s)
            call ec_multipass(other, moved, wall, edges, 3, 0.0_dp, out)
        end subroutine run

        subroutine scaled(column, factor)
            integer, intent(in) :: column
            real(dp), intent(in) :: factor
            other%profiles%y(:, column) = factor*other%profiles%y(:, column)
            other%profiles%slope(:, column) = factor*other%profiles%slope(:, column)
        end subroutine scaled

        function turned(d, w) result(v)
            real(dp), intent(in) :: d(3), w(3)
            real(dp) :: v(3)
            v = d + [w(2)*d(3) - w(3)*d(2), w(3)*d(1) - w(1)*d(3), w(1)*d(2) - w(2)*d(1)]
            v = v/norm2(v)
        end function turned

        function values(p) result(v)
            type(ec_passes_t), intent(in) :: p
            real(dp) :: v(4)
            v(1) = sum(p%absorbed); v(2) = v(1)*p%mean
            v(3) = v(1)*(p%width**2 + p%mean**2); v(4) = p%left
        end function values
    end subroutine check_derivative

    subroutine check_background()
        ! Cauchy: isotropic rays through a body without refraction have the mean length 4 V/S. A
        ! tube that bends counts a ray once per entry, which the theorem does as well.
        type(ec_background_t) :: b
        real(dp) :: edges(2), volume(1)
        edges = [0.0_dp, 1.0_dp]
        call plasma(0.4_dp, 0.0_dp, 1000.0_dp, 0.5_dp)
        call offset(0.12_dp, 24, 16)
        wall%loss = 0.1_dp
        call ec_background(medium, ec_wave_t(frequency), wall, edges, 20000, b)
        volume = shell_volumes(tube, tube%n, edges)
        print '(a, 3f10.5)', 'area, volume', b%plasma_area, volume
        call require(b%path/(4*volume(1)/b%plasma_area), 1.0_dp, 5.0e-3_dp, 'mean length')
        call require(b%plasma, 0.0_dp, 0.0_dp, 'no absorption in vacuum')
        ! From the side of the high field the X mode reaches the upper hybrid layer. An ideal wall
        ! leaves all power to the plasma and this layer, and the shells hold what is absorbed
        call plasma(0.0_dp, 0.3_dp, 60.0_dp, 1.0_dp)
        wall%loss = 0
        call ec_background(medium, ec_wave_t(frequency), wall, edges, 400, b)
        print '(a, 2f10.5)', 'plasma, upper hybrid layer', b%plasma, b%hybrid
        if (b%hybrid < 0.01_dp) error stop 'no wave reaches the upper hybrid layer'
        call require(b%plasma + b%hybrid, 1.0_dp, 1.0e-12_dp, 'ideal wall')
        ! The optical depth along a ray may fall by the absolute error of a step, 1e-8
        call require(sum(b%power), b%plasma, 1.0e-8_dp, 'shells of the background')
    end subroutine check_background

    subroutine check_diffuse()
        ! Waves that a rough wall scatters many times are the isotropic background
        type(ec_passes_t) :: r
        type(ec_background_t) :: b
        type(ec_beam_t) :: beam
        real(dp) :: edges(2), share
        edges = [0.0_dp, 1.0_dp]
        call plasma(0.0_dp, 0.2_dp, 150.0_dp, 0.5_dp)
        call offset(0.12_dp, 24, 80)
        wall%loss = 0.05_dp; wall%diffuse = .true.
        beam = oblique(EC_O_MODE); beam%wave%tolerance = 1.0e-5_dp
        beam%position(1) = 6.1_dp; beam%radius = 0.02_dp; beam%rings = 5; beam%spokes = 24
        call ec_multipass(medium, beam, wall, edges, 40, 0.0_dp, r)
        call ec_background(medium, beam%wave, wall, edges, 1000, b)
        ! Without the first three passes, which remember the beam
        share = sum(r%absorbed(4:) )/(sum(r%absorbed(4:)) + sum(r%wall(4:)))
        print '(a, 5f9.5)', 'crossing, wall, left', b%crossing, b%crossing_error, b%wall, r%left
        call require(share, b%plasma, 0.03_dp, 'share of the plasma')
    end subroutine check_diffuse
end module ec_pass_cases

program test_ec_passes
    use ec_pass_cases
    implicit none
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('polarisation'); call check_polarisation()
    case ('metal'); call check_metal()
    case ('bounces'); call check_bounces()
    case ('conservation'); call check_conservation()
    case ('derivative'); call check_derivative()
    case ('background'); call check_background()
    case ('diffuse'); call check_diffuse()
    case default; error stop 'unknown case'
    end select
    print '(3a)', 'ec_passes ', trim(name), ': PASS'
end program test_ec_passes
