program test_plasma_bundle
    !! Plasma bundles against an exact solution of the Grad-Shafranov equation (L. S. Solov'ev,
    !! Sov. Phys. JETP 26, 400 (1968)), whose current, safety factor and signs are known, and
    !! damaged bundles, each of which has to be refused with a message that names the error.
    !! test_plasma_bundle example DIRECTORY writes the tokamak of examples/bundle.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_set_from_polylines
    use milca_gfile
    use milca_bundle_run, only: bundle_run_all
    use milca_bundle_results, only: results_t
    use milca_bundle
    use milca_bundle_imas
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi, charge = 1.602176634e-19_dp
    !> psi = slope*((R^2 - R0^2)^2/4 + shape^2 R^2 Z^2) per radian, boundary at width
    real(dp), parameter :: r0 = 6.2_dp, shape2 = 0.346_dp, width = 11.0_dp, b0 = 5.3_dp
    real(dp), parameter :: slope = b0/(2*r0**2*sqrt(shape2)*2.2_dp), p_edge = 1.0e4_dp
    !> Table I of Sauter and Medvedev typed from the paper: sigma_Bp, sigma_RphiZ,
    !! sigma_rhothetaphi of COCOS 1 to 8
    integer, parameter :: table(3, 8) = reshape([1, 1, 1, 1, -1, 1, -1, 1, -1, -1, -1, -1, &
        1, 1, -1, 1, -1, -1, -1, 1, 1, -1, -1, 1], [3, 8])
    logical :: failed = .false.
    character(256) :: argument
    real(dp) :: worst
    character(:), allocatable :: good, file !! the text of a bundle and a damaged one
    call get_command_argument(1, argument)
    if (argument == 'example') then
        call get_command_argument(2, argument)
        call write_example(trim(argument))
        stop
    end if
    call conventions()
    call wrong_conventions()
    call ampere()
    call radius()
    call text_round_trip()
    call file_round_trip()
    call imas_round_trip()
    call damaged()
    call meshes()
    call vmec_files()
    call imas_solid_parts()
    call imas_surfaces()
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

    real(dp) function current_exact() result(total)
        !! Integral of Delta* psi/(mu0 R) over the cross section, whose area element is
        !! s/(shape R^2) ds dtheta with R^2 = R0^2 + 2 s cos(theta). Gauss in s, equal steps in theta
        real(dp), parameter :: node(3) = [-sqrt(0.6_dp), 0.0_dp, sqrt(0.6_dp)], &
            weight(3) = [5, 8, 5]/18.0_dp
        integer, parameter :: m = 40, n = 128
        real(dp) :: s
        integer :: i, j, k
        total = 0
        do i = 1, m
            do k = 1, 3
                s = width*(i - 0.5_dp + node(k)/2)/m
                do j = 1, n
                    total = total + weight(k)*s/sqrt(r0**2 + 2*s*cos(2*pi*j/n))*width/m*2*pi/n
                end do
            end do
        end do
        total = total*2*slope*(1 + shape2)/(sqrt(shape2)*mu0)
    end function current_exact

    real(dp) function q_exact(s) result(q)
        real(dp), intent(in) :: s
        integer :: j
        q = 0
        do j = 1, 128
            q = q + (r0**2 + 2*s*cos(2*pi*j/128))**(-1.5_dp)/128
        end do
        q = q*b0*r0/(2*slope*sqrt(shape2))
    end function q_exact

    function plasma(cocos, current, field, n) result(g)
        !! The exact solution with the signs of current and field seen from above (+1
        !! counter-clockwise) in the convention cocos by Eqs. (14), (16), (20), (22), (23) of the paper
        integer, intent(in) :: cocos, current, field, n
        type(gfile_t) :: g
        integer :: signs(3), ip, bt, i, j
        real(dp) :: r, z, unit, s
        signs = table(:, mod(cocos, 10))
        ip = signs(2)*current; bt = signs(2)*field
        unit = ip*signs(1)*merge(2*pi, 1.0_dp, cocos > 10)
        g%header = 'exact'; g%cocos = cocos
        g%r_min = 3.6_dp; g%r_max = 8.2_dp; g%z_min = -3.8_dp; g%z_max = 3.8_dp
        g%r_centre = r0; g%axis = [r0, 0.0_dp]; g%b_centre = bt*b0; g%current = ip*current_exact()
        g%psi_axis = 0; g%psi_edge = unit*slope*width**2
        allocate (g%f(n), g%p(n), g%ff(n), g%pp(n), g%q(n), g%psi(n, n), g%boundary(2, 3*n), &
            g%limiter(2, 0))
        g%f = bt*b0*r0; g%ff = 0
        g%pp = -2*slope*(1 + shape2)/mu0/unit
        do i = 1, n
            s = width*sqrt((i - 1.0_dp)/(n - 1))
            g%q(i) = signs(3)*ip*bt*q_exact(s)
            g%p(i) = p_edge + 2*slope*(1 + shape2)/mu0*slope*(width**2 - s**2)
            r = g%r_min + (g%r_max - g%r_min)*(i - 1)/(n - 1)
            do j = 1, n
                z = g%z_min + (g%z_max - g%z_min)*(j - 1)/(n - 1)
                g%psi(i, j) = unit*slope*((r**2 - r0**2)**2/4 + shape2*r**2*z**2)
            end do
        end do
        do i = 1, 3*n
            r = sqrt(r0**2 + 2*width*cos(2*pi*i/(3*n)))
            g%boundary(:, i) = [r, width*sin(2*pi*i/(3*n))/(r*sqrt(shape2))]
        end do
    end function plasma

    real(dp) function distance(a, b)
        !! Largest relative difference of two files
        type(gfile_t), intent(in) :: a, b
        distance = max(maxval(abs(a%psi - b%psi))/maxval(abs(b%psi)), maxval(abs(a%f - b%f))/b0/r0, &
            maxval(abs(a%q - b%q))/maxval(abs(b%q)), maxval(abs(a%pp - b%pp))/maxval(abs(b%pp)), &
            maxval(abs(a%p - b%p))/maxval(b%p), abs(a%current/b%current - 1), &
            abs(a%b_centre/b%b_centre - 1), abs(a%psi_edge - b%psi_edge)/abs(b%psi_edge), &
            maxval(abs(a%boundary - b%boundary)), abs(a%r_centre/b%r_centre - 1), &
            maxval(abs(a%axis - b%axis))/b%r_centre, maxval(abs([a%r_min - b%r_min, &
            a%r_max - b%r_max, a%z_min - b%z_min, a%z_max - b%z_max]))/b%r_max)
    end function distance

    subroutine conventions()
        !! Every convention with both signs of current and field, converted into every other one
        type(gfile_t) :: g, h
        character(:), allocatable :: message, note
        real(dp) :: ratio
        integer :: from, to, current, field, cases
        worst = 0; cases = 0
        do from = 1, 8
            call cocos_signs(from, to, current, field, cases)
            call require('signs of cocos '//integer_text(from), all([to, current, field] == &
                table(:, from)) .and. cases == 0)
        end do
        cases = 0
        do from = 1, 18
            if (.not. cocos_known(from)) cycle
            do current = -1, 1, 2
                do field = -1, 1, 2
                    g = plasma(from, current, field, 33)
                    call gfile_check(g, message, note, ratio)
                    call require('accept cocos '//integer_text(from)//': '//message//note, &
                        message == '' .and. note == '')
                    do to = 1, 18
                        if (.not. cocos_known(to)) cycle
                        h = g
                        call gfile_convert(h, to)
                        worst = max(worst, distance(h, plasma(to, current, field, 33)))
                        cases = cases + 1
                    end do
                end do
            end do
        end do
        call require('1024 conversions', cases == 1024)
        ! A few roundings of each number
        call check('conversion of conventions', worst, 0.0_dp, 20*epsilon(1.0_dp))
    end subroutine conventions

    subroutine wrong_conventions()
        !! A stated convention with the other direction of the flux or the other unit is refused.
        !! A wrong direction of theta only shows in the sign of q and a wrong direction of phi not
        !! at all, because the file turns with it
        type(gfile_t) :: g
        character(:), allocatable :: message, note
        real(dp) :: ratio
        integer :: from, stated
        logical :: flux, turn, theta
        do from = 1, 18
            if (.not. cocos_known(from)) cycle
            g = plasma(from, 1, -1, 33)
            do stated = 1, 18
                if (.not. cocos_known(stated)) cycle
                g%cocos = stated
                flux = table(1, mod(stated, 10)) /= table(1, mod(from, 10))
                theta = table(3, mod(stated, 10)) /= table(3, mod(from, 10))
                turn = (stated > 10) .neqv. (from > 10)
                call gfile_check(g, message, note, ratio)
                call require(integer_text(from)//' stated as '//integer_text(stated)//': '//message// &
                    note, (message /= '') .eqv. (flux .or. turn))
                if (.not. (flux .or. turn)) call require('theta of '//integer_text(from)// &
                    ' stated as '//integer_text(stated), (note /= '') .eqv. theta)
                if (turn .and. .not. flux) call require('advice for '//integer_text(from), &
                    index(message, 'Use cocos = '//integer_text(stated + merge(-10, 10, stated > 10))) > 0)
            end do
        end do
    end subroutine wrong_conventions

    subroutine ampere()
        !! The current from the field at the boundary converges with the square of the grid
        type(gfile_t) :: g
        character(:), allocatable :: message, note
        real(dp) :: ratio(3)
        integer :: k
        do k = 1, 3
            g = plasma(17, 1, 1, 2**(k + 5) + 1)
            call gfile_check(g, message, note, ratio(k))
        end do
        print '(a, 3f12.8)', 'current at the boundary over the exact one', ratio
        ! The difference of the two finer grids is three times the error of the finest one
        call check('current from the boundary', ratio(3), 1.0_dp, abs(ratio(2) - ratio(3)))
        call require('second order', abs(ratio(2) - ratio(3)) < 0.4_dp*abs(ratio(1) - ratio(2)))
        ! A flux that is constant outside of the boundary, as codes with a fixed boundary write it
        where (abs(g%psi) > abs(g%psi_edge)) g%psi = g%psi_edge
        call gfile_check(g, message, note, ratio(1))
        call check('flux constant outside', ratio(1), ratio(3), 1.0e-3_dp)
    end subroutine ampere

    subroutine radius()
        !! Toroidal flux: integral of q with respect to the poloidal flux
        type(gfile_t) :: g
        real(dp), allocatable :: rho(:)
        real(dp) :: flux(2), s, step
        integer :: i, k
        g = plasma(5, -1, 1, 65)
        rho = gfile_radius(g)
        flux = 0
        do k = 1, 2
            step = width/k**0.5_dp/400
            do i = 1, 400
                s = (i - 0.5_dp)*step
                flux(k) = flux(k) + q_exact(s)*2*s*step
            end do
        end do
        ! Midpoint rule with 400 steps
        call check('toroidal flux at half of the poloidal', rho(33), sqrt(flux(2)/flux(1)), 1.0e-6_dp)
    end subroutine radius

    subroutine example(b, g)
        !! A plasma with everything a bundle holds. Its temperature follows from the pressure
        type(bundle_t), intent(out) :: b
        type(gfile_t), intent(in) :: g
        real(dp), parameter :: share(4) = [0.44_dp, 0.44_dp, 0.04_dp, 0.01_dp]
        real(dp), allocatable :: rho(:), particles(:)
        integer :: k, j, n
        n = 21
        call bundle_start(b)
        b%device = 'tokamak'; b%title = 'Exact equilibrium with everything a bundle holds, no real machine'
        b%licence = 'MIT'; b%source = "Solov'ev solution, written by test/test_plasma_bundle.f90"
        b%time = 1.5_dp
        b%equilibrium = 'equilibrium.eqdsk'; b%format = 'eqdsk'; b%cocos = g%cocos
        allocate (b%gfile, source=g)
        b%rho = [((k - 1.0_dp)/(n - 1), k=1, n)]
        b%density = 1.0e20_dp*(0.5_dp + 0.6_dp*(1 - b%rho**2))
        b%density_error = 0.03_dp*b%density
        b%zeff = 0*b%rho + (share(1) + share(2) + 4*share(3) + 16*share(4))
        rho = gfile_radius(g)
        particles = b%density*(1 + sum(share))
        b%temperature = b%rho
        do k = 1, n
            j = min(max(count(rho <= b%rho(k)), 1), size(rho) - 1)
            b%temperature(k) = (g%p(j) + (b%rho(k) - rho(j))/(rho(j + 1) - rho(j))* &
                (g%p(j + 1) - g%p(j)))/(particles(k)*charge)
        end do
        b%temperature_error = 0.05_dp*b%temperature
        b%potential = -2.0e4_dp*(1 - b%rho**2)
        deallocate (b%ions, b%sources, b%beams, b%launchers, b%antennas, b%walls)
        allocate (b%ions(4), b%sources(1), b%beams(1), b%launchers(1), b%antennas(1), b%walls(1))
        b%ions%name = [character(16) :: 'D', 'T', 'He', 'Be']
        b%ions%a = [2.014_dp, 3.016_dp, 4.0026_dp, 9.0122_dp]; b%ions%z = [1, 1, 2, 4]
        do k = 1, 4
            b%ions(k)%density = share(k)*b%density; b%ions(k)%temperature = b%temperature
            b%ions(k)%rotation = 1.0e4_dp*(1 - b%rho**2)
        end do
        b%sources(1)%name = 'ohmic'
        b%sources(1)%electrons = 1.0e3_dp*(1 - b%rho**2)
        b%beams(1) = beam_t('tangential', a=2.0_dp, energy=5.0e5_dp, power=2.0e7_dp, &
            position=[9.5_dp, 0.3_dp, 0.2_dp], toroidal_angle=0.55_dp, poloidal_angle=-0.02_dp, &
            radius=0.2_dp, power_error=0.02_dp)
        b%launchers(1) = launcher_t('equatorial', 'O', 1.7e11_dp, 1.0e7_dp, [9.2_dp, 0.1_dp, 0.6_dp], &
            0.35_dp, -0.05_dp, 0.05_dp, 4.0_dp, 0.02_dp, 0.003_dp)
        b%antennas(1) = antenna_t('port', 5.3e7_dp, 5.0e6_dp, 0.05_dp)
        b%walls(1)%name = 'first wall'; b%walls(1)%format = 'polygon'
        ! Ampere's law for 18 coils around the plasma
        b%coils = 'coils.tokamak'; b%coil_currents = [2*pi*b0*r0/(mu0*18)]
        b%walls(1)%outline = reshape([3.9_dp, -3.6_dp, 3.9_dp, 3.6_dp, 6.0_dp, 4.2_dp, 8.1_dp, &
            1.5_dp, 8.1_dp, -1.5_dp, 6.0_dp, -4.2_dp], [2, 6])
    end subroutine example

    subroutine write_coils(path, size)
        !! Eighteen rectangles in the format of MAKEGRID, current 1, counter-clockwise field
        character(*), intent(in) :: path
        real(dp), intent(in) :: size
        real(dp), parameter :: r(5) = [2.5_dp, 2.5_dp, 11.0_dp, 11.0_dp, 2.5_dp], &
            z(5) = [-6.0_dp, 6.0_dp, 6.0_dp, -6.0_dp, -6.0_dp]
        integer :: io, k, j
        open (newunit=io, file=path, status='replace', action='write')
        write (io, '(a)') 'periods 1', 'begin filament', 'mirror NUL'
        do k = 1, 18
            do j = 1, 4
                write (io, '(4es19.10)') size*r(j)*[cos(2*pi*k/18), sin(2*pi*k/18)], size*z(j), 1.0_dp
            end do
            write (io, '(4es19.10, a)') size*r(5)*[cos(2*pi*k/18), sin(2*pi*k/18)], size*z(5), 0.0_dp, &
                ' 1 TF'
        end do
        write (io, '(a)') 'end'
        close (io)
    end subroutine write_coils

    subroutine write_example(directory)
        character(*), intent(in) :: directory
        type(bundle_t) :: b
        character(:), allocatable :: message
        call example(b, plasma(1, 1, 1, 65))
        call write_coils(directory//'/coils.tokamak', 1.0_dp)
        call gfile_write(directory//'/equilibrium.eqdsk', b%gfile, message)
        if (message == '') call bundle_write(directory//'/bundle.nml', b, message)
        if (message /= '') then
            print '(a)', message
            error stop 1
        end if
    end subroutine write_example

    subroutine compare(name, a, b, limit)
        !! Every number of two bundles, relative to the largest of its list
        character(*), intent(in) :: name
        type(bundle_t), intent(in) :: a, b
        real(dp), intent(in) :: limit
        integer :: k
        worst = 0
        call require(name//': numbers of parts', size(a%ions) == size(b%ions) .and. size(a%sources) == &
            size(b%sources) .and. size(a%beams) == size(b%beams) .and. size(a%launchers) == &
            size(b%launchers) .and. size(a%antennas) == size(b%antennas) .and. size(a%walls) == &
            size(b%walls))
        if (failed) return
        call part('rho', a%rho, b%rho); call part('density', a%density, b%density)
        call part('temperature', a%temperature, b%temperature)
        call part('density error', a%density_error, b%density_error)
        call part('temperature error', a%temperature_error, b%temperature_error)
        call part('zeff', a%zeff, b%zeff); call part('potential', a%potential, b%potential)
        call part('time', [a%time], [b%time])
        do k = 1, size(a%ions)
            call require(name//': name of ion', a%ions(k)%name == b%ions(k)%name)
            call part('ion', [a%ions(k)%a, a%ions(k)%z], [b%ions(k)%a, b%ions(k)%z])
            call part('ion density', a%ions(k)%density, b%ions(k)%density)
            call part('ion temperature', a%ions(k)%temperature, b%ions(k)%temperature)
            call part('ion rotation', a%ions(k)%rotation, b%ions(k)%rotation)
        end do
        call part('source', a%sources(1)%electrons, b%sources(1)%electrons)
        associate (u => a%beams(1), v => b%beams(1))
            call part('beam', [u%a, u%z], [v%a, v%z]); call part('beam energy', [u%energy], [v%energy])
            call part('beam power', [u%power], [v%power]); call part('shares', u%shares, v%shares)
            call part('beam position', u%position, v%position)
            call part('beam angles', [u%toroidal_angle, u%poloidal_angle], &
                [v%toroidal_angle, v%poloidal_angle])
            call part('beam size', [u%radius, u%focus], [v%radius, v%focus])
            call part('beam error', [u%power_error], [v%power_error])
        end associate
        associate (u => a%launchers(1), v => b%launchers(1))
            call require(name//': mode', u%mode == v%mode)
            call part('launcher', [u%frequency], [v%frequency]); call part('power', [u%power], [v%power])
            call part('launcher position', u%position, v%position)
            call part('launcher angles', [u%toroidal_angle, u%poloidal_angle], &
                [v%toroidal_angle, v%poloidal_angle])
            call part('launcher size', [u%radius, u%focus], [v%radius, v%focus])
            call part('launcher errors', [u%power_error, u%angle_error], [v%power_error, v%angle_error])
        end associate
        associate (u => a%antennas(1), v => b%antennas(1))
            call part('antenna', [u%frequency, u%power], [v%frequency, v%power])
            call part('antenna error', [u%power_error], [v%power_error])
        end associate
        call part('wall', reshape(a%walls(1)%outline, [size(a%walls(1)%outline)]), &
            reshape(b%walls(1)%outline, [size(b%walls(1)%outline)]))
        call check(name, worst, 0.0_dp, limit)
    end subroutine compare

    subroutine part(what, x, y)
        !! An array that is not allocated is not present
        character(*), intent(in) :: what
        real(dp), intent(in), optional :: x(:), y(:)
        real(dp) :: error
        call require(what//' is there', present(x) .eqv. present(y))
        if (.not. (present(x) .and. present(y))) return
        call require('length of '//what, size(x) == size(y))
        if (size(x) /= size(y)) return
        error = maxval(abs(x - y))/max(maxval(abs(y)), tiny(1.0_dp))
        if (error > 1.0e-14_dp) print '(2a, es10.2)', what, ' differs by', error
        worst = max(worst, error)
    end subroutine part

    subroutine text_round_trip()
        !! Seventeen digits keep every bit
        type(bundle_t) :: a, b
        character(:), allocatable :: message
        call write_example('.')
        call bundle_read('bundle.nml', b, message)
        call require('read the example: '//message, message == '')
        call require('no note on the example', size(b%notes) == 0)
        call example(a, plasma(1, 1, 1, 65))
        call compare('text', b, a, 0.0_dp)
        call require('title', b%title == a%title .and. b%source == a%source)
        ! The ending of a directory
        call bundle_read('.', b, message)
        call require('read the directory: '//message, message == '')
    end subroutine text_round_trip

    subroutine file_round_trip()
        !! A file holds ten digits, so that each number is right to 5e-10 of itself
        type(gfile_t) :: a, b
        character(:), allocatable :: message
        a = plasma(14, -1, 1, 65)
        call gfile_write('round.eqdsk', a, message)
        call gfile_read('round.eqdsk', 14, b, message)
        call require('read the file: '//message, message == '')
        call check('G-EQDSK', distance(b, a), 0.0_dp, 5.0e-10_dp*8)
        call gfile_write('again.eqdsk', b, message)
        call gfile_read('again.eqdsk', 14, a, message)
        call check('G-EQDSK once more', distance(b, a), 0.0_dp, 10*epsilon(1.0_dp))
    end subroutine file_round_trip

    subroutine imas_round_trip()
        !! The angles pass through sines and their inverse, everything else is copied or multiplied
        !! by 2 pi
        type(bundle_t) :: a, b
        type(gfile_t) :: g
        character(:), allocatable :: message
        integer :: current, field
        do current = -1, 1, 2
            do field = -1, 1, 2
                g = plasma(7, current, field, 65)
                call example(a, g)
                a%density_error = 0.02_dp*a%density
                a%ions(1)%fast = 0.02_dp*a%ions(1)%density
                a%ions(1)%density = 0.98_dp*a%ions(1)%density
                call bundle_check(a, message)
                call require('check before the export: '//message, message == '')
                call imas_write('round.nc', a, message)
                call require('write IMAS: '//message, message == '')
                call bundle_start(b)
                call imas_read('round.nc', time=a%time, given=0, self=b, message=message)
                call require('read IMAS: '//message, message == '')
                if (message /= '') return
                b%device = 'tokamak'
                call bundle_check(b, message)
                call require('check IMAS: '//message, message == '')
                call compare('IMAS', b, a, 1.0e-14_dp)
                call require('fast ions', maxval(abs(b%ions(1)%fast/a%ions(1)%fast - 1)) < 1.0e-15_dp)
                call gfile_convert(b%gfile, 7)
                ! IMAS has no grid of the flux of its own for psi_edge - psi_axis
                call check('equilibrium of IMAS', distance(b%gfile, g), 0.0_dp, 1.0e-13_dp)
            end do
        end do
    end subroutine imas_round_trip

    subroutine imas_solid_parts()
        !! Coils with unlike numbers of points and two meshes of unlike size pass through IMAS and
        !! through files of MAKEGRID and STL. In IMAS the points of the coils are cylindrical
        type(bundle_t) :: a, b, c
        character(:), allocatable :: message
        real(dp) :: lines(3, 7)
        integer :: k, status
        call write_example('.')
        call write_mesh('wall.stl', 1.0_dp, 1, .false., .true., 0)
        call write_mesh('part.stl', 1.0_dp, 40, .false., .true., 0)
        call read_text(good//new_line('a')//"&wall name = 'mesh' file = 'wall.stl' /"//new_line('a')// &
            "&wall name = 'a part/2' file = 'part.stl' /"//new_line('a'), a, message)
        call require('bundle with meshes: '//message, message == '')
        if (message /= '') return
        lines = reshape([7.0_dp, 0.0_dp, 5.0_dp, 0.0_dp, 7.0_dp, 5.0_dp, -7.0_dp, 0.0_dp, 5.0_dp, &
            1.0_dp, 1.0_dp, 0.0_dp, 2.0_dp, 1.0_dp, 0.0_dp, 2.0_dp, 2.0_dp, 0.1_dp, 1.0_dp, 2.0_dp, 0.0_dp], [3, 7])
        call coil_set_from_polylines(a%coil_set, [3, 4], lines, [character(8) :: 'top', 'saddle 1'], status)
        a%ampere_turns = [1.0e3_dp/3, -2.5e5_dp]
        call imas_write('solid.nc', a, message)
        call require('write coils and meshes: '//message, message == '')
        call bundle_start(b)
        call imas_read('solid.nc', given=0, self=b, message=message)
        call require('read coils and meshes: '//message, message == '')
        if (message /= '') return
        call same_parts('IMAS', b, a, 4*epsilon(1.0_dp))
        call bundle_keep_parts(b, '.', message)
        call require('write the files: '//message, message == '')
        ! The corners of the first mesh are those of a single-precision file, the coils any number
        b%walls(3)%mesh = b%walls(3)%mesh/3
        b%walls(3)%box = reshape([minval(minval(b%walls(3)%mesh, 3), 2), maxval(maxval(b%walls(3)%mesh, 3), 2)], [3, 2])
        b%walls(3)%file = ''
        call bundle_keep_parts(b, '.', message)
        b%device = 'tokamak'; b%cocos = 1; b%equilibrium = ''
        deallocate (b%gfile)
        call bundle_write('solid.nml', b, message)
        call require('write the bundle: '//message, message == '')
        call bundle_read('solid.nml', c, message)
        call require('read the files: '//message, message == '')
        if (message == '') call same_parts('files', c, b, 0.0_dp)
        do k = 1, c%coil_set%ncoil
            call require('name of coil', c%coil_set%name(k) == merge('top     ', 'saddle_1', k == 1))
        end do
    end subroutine imas_solid_parts

    subroutine same_parts(name, a, b, limit)
        character(*), intent(in) :: name
        type(bundle_t), intent(in) :: a, b
        real(dp), intent(in) :: limit
        integer :: k
        call require(name//': number of walls and coils', size(a%walls) == size(b%walls) .and. &
            a%coil_set%ncoil == b%coil_set%ncoil)
        if (failed) return
        call require(name//': points of the coils', all(a%coil_set%first == b%coil_set%first))
        if (failed) return
        call check(name//': coils [m]', maxval(abs(a%coil_set%a - b%coil_set%a)), 0.0_dp, 7.0_dp*limit)
        call check(name//': currents [A]', maxval(abs(a%ampere_turns - b%ampere_turns)), 0.0_dp, 0.0_dp)
        do k = 1, size(a%walls)
            call require(name//': name of a wall', a%walls(k)%name == b%walls(k)%name)
            call require(name//': kind of a wall', allocated(a%walls(k)%mesh) .eqv. allocated(b%walls(k)%mesh))
            if (.not. allocated(b%walls(k)%mesh) .or. failed) cycle
            call require(name//': triangles', size(a%walls(k)%mesh) == size(b%walls(k)%mesh))
            if (failed) return
            call check(name//': mesh [m]', maxval(abs(a%walls(k)%mesh - b%walls(k)%mesh)), 0.0_dp, 0.0_dp)
            call check(name//': box [m]', maxval(abs(a%walls(k)%box - b%walls(k)%box)), 0.0_dp, 0.0_dp)
        end do
    end subroutine same_parts

    subroutine imas_surfaces()
        !! The field at the points of a wout file, integrated over a cross section and over the outer
        !! midplane, gives the fluxes of the profiles, with the signs of the dictionary: psi changes
        !! by the integral of 2 pi R B_Z dR, q is positive for a current in the direction of the
        !! field. The cells fill the torus up to the axis, 2 pi^2 R a^2 (1 - 1/24^2)
        use fortio_h5read, only: h5_reader_t
        use fortio, only: fortio_status_t
        integer, parameter :: surfaces = 24, angles = 48, planes = 24
        type(bundle_t) :: b
        character(:), allocatable :: message
        character(*), parameter :: g = '/equilibrium/0/', &
            o = g//'grids_ggd.grid.space.objects_per_dimension.object.'
        type(h5_reader_t) :: file
        type(fortio_status_t) :: status
        real(dp), allocatable :: x(:, :), list(:), values(:), psi(:), phi(:), q(:)
        integer, allocatable :: nodes(:, :)
        real(dp) :: flux, turn, corner(3, 8), volume, r, width, old
        integer :: k, j, i, n, sense
        do sense = -1, 1, 2
            call write_wout('wout_circle.nc', b0*r0, 0.0_dp, sense)
            call read_text("&bundle version = 1 device = 'tokamak' /"//new_line('a')// &
                "&equilibrium file = 'wout_circle.nc' /"//new_line('a'), b, message)
            call require('wout file: '//message, message == '')
            call imas_write('surfaces.nc', b, message)
            call require('write the surfaces: '//message, message == '')
            if (message /= '') return
            n = surfaces*angles*planes
            call file%open('surfaces.nc', status)
            ! Points are the first and cells the last of the four kinds of objects
            call file%read(o//'geometry', list, status); x = reshape(list(:3*n), [3, n])
            call file%read(o//'nodes', list, status); nodes = reshape(nint(list(3*8*n + 1:)), [8, n])
            call file%read(g//'time_slice.profiles_1d.psi', psi, status)
            call file%read(g//'time_slice.profiles_1d.phi', phi, status)
            call file%read(g//'time_slice.profiles_1d.q', q, status)
            call file%read(g//'time_slice.ggd.b_field_phi.values', values, status)
            call require('read the surfaces: '//trim(status%message), status%ok())
            if (.not. status%ok()) return
            ! Polar sum over the cross section phi = 0 with the trapezoid rule in the radius
            flux = 0
            do j = 1, angles
                do i = 1, surfaces
                    k = i + surfaces*(j - 1)
                    r = 1.8_dp*i/surfaces
                    flux = flux + values(k)*r*merge(0.5_dp, 1.0_dp, i == surfaces)
                end do
            end do
            flux = flux*(1.8_dp/surfaces)*2*pi/angles
            call check('toroidal flux of the field [Wb]', flux, phi(11), 2.0e-3_dp*abs(phi(11)))
            call file%read(g//'time_slice.ggd.b_field_z.values', values, status)
            call file%close(status)
            turn = 0; old = 0
            do i = 1, surfaces
                r = 2*pi*x(1, i)*values(i)
                turn = turn + (old + r)/2*1.8_dp/surfaces; old = r
            end do
            call check('poloidal flux of the field [Wb]', turn, psi(11) - psi(1), 5.0e-3_dp*abs(psi(11) - psi(1)))
            ! Current to larger phi lowers B_Z on the outside
            call check('safety factor', q(5), -2*sign(1.0_dp, values(surfaces)*flux), 1.0e-14_dp)
            volume = 0
            do k = 1, (surfaces - 1)*angles*planes
                do j = 1, 8
                    corner(:, j) = x(:, nodes(j, k))
                end do
                width = modulo(corner(2, 5) - corner(2, 1), 2*pi)
                call require('corners of a cell', all(abs(corner([1, 3], 5:8) - corner([1, 3], 1:4)) < 1.0e-12_dp))
                if (failed) return
                do j = 1, 4
                    i = modulo(j, 4) + 1
                    ! Of a polygon, the integral of R dR dZ by Green's theorem
                    volume = volume + sense_of(corner)*width*(corner(1, j)**2 + corner(1, j)*corner(1, i) + &
                        corner(1, i)**2)*(corner(3, i) - corner(3, j))/6
                end do
            end do
            call check('volume of the cells [m^3]', volume, 2*pi**2*r0*1.8_dp**2*(1 - 1.0_dp/surfaces**2), &
                0.004_dp*2*pi**2*r0*1.8_dp**2)
        end do
    end subroutine imas_surfaces

    pure real(dp) function sense_of(corner) result(s)
        real(dp), intent(in) :: corner(3, 8)
        s = sign(1.0_dp, (corner(1, 2) - corner(1, 1))*(corner(3, 4) - corner(3, 1)) - &
            (corner(3, 2) - corner(3, 1))*(corner(1, 4) - corner(1, 1)))
    end function sense_of

    subroutine damaged()
        !! One change each of the good example. The message has to name the place
        integer :: io, bytes
        call write_example('.')
        open (newunit=io, file='bundle.nml', access='stream', form='unformatted', status='old')
        inquire (unit=io, size=bytes)
        allocate (character(bytes) :: good)
        read (io) good
        close (io)
        call refuse('version = 1', 'version = 2', 'reads version 1')
        call refuse('version = 1', '', 'version is missing')
        call refuse("device = 'tokamak'", "device = 'stellarator'", 'axisymmetric')
        call refuse("device = 'tokamak'", '', 'device must be')
        call refuse('&launcher', '&launchers', 'unknown group &launchers')
        call refuse('&antenna', '&profiles'//new_line('a')//'/'//new_line('a')//'&antenna', &
            'a second group &profiles')
        call refuse('cocos = 1', '', 'cocos is missing')
        call refuse('cocos = 1', 'cocos = 3', 'rises outwards')
        call refuse('cocos = 1', 'cocos = 11', 'Use cocos = 1')
        ! The wrong direction of phi, which only the coils show
        call refuse('cocos = 1', 'cocos = 2', 'Check currents, their signs')
        call refuse('cocos = 1', 'cocos = 1, rho_boundary = 0.9', 'belongs to a wout file')
        call refuse('cocos = 1', 'cocos = 1, rho_boundary = 99', 'between 0.5 and 1')
        call refuse("file = 'equilibrium.eqdsk'", "file = 'absent.eqdsk'", 'cannot open')
        call refuse("format = 'eqdsk'", "format = 'wout'", 'no NetCDF')
        call refuse("format = 'eqdsk'", "format = 'chease'", 'known are')
        call refuse('  density_error =', '  density_eror =', "no variable 'density_eror'")
        call refuse('  temperature =', '  temperature = 3*1.0, ', 'values, rho has 21')
        call refuse('  frequency =  1.7', '  frequency =   1.7E-9 !', 'Frequencies are in Hz')
        call refuse('  energy =  5.0', '  energy =   500.0 !', 'Energies are in eV')
        call refuse('  power =  2.0', '  power =   20.0 !', 'Powers are in W')
        call refuse("mode = 'O'", "mode = 'P'", 'mode must be')
        call refuse("name = 'Be'", "name = 'W'"//new_line('a')//'  charge = 21*80', 'charge')
        call refuse('  shares =', '  shares = 0.5 0.1 0.1 !', 'must add up to 1')
        call refuse('  toroidal_angle =  5.5', '  toroidal_angle =  31.5 !', 'in rad')
        call refuse('  r =', '  r = 4 4 6 7 7 6 !', 'the plasma boundary lies outside')
        call refuse('  r =', '  r = 4 4 6 !', 'unlike numbers')
        call refuse('  a =  4.0026', '  a = 1 !', 'Are they exchanged')
        call refuse('  rotation =', '  rotation = 21*nan !', 'not finite')
        call refuse('  energy =  5.0', '  energy = nan !', '&beam 1: a value is not finite')
        call refuse('  frequency =  1.7', '  frequency = nan !', '&launcher 1: a value is not finite')
        call refuse('  frequency =  5.3', '  frequency = nan !', '&antenna 1: a value is not finite')
        call refuse('  power_error =', '  power_error = -0.02 !', 'must not be negative')
        call refuse('  z =', '  z = -4 4 5 , , -5 -4 !', 'r or z has a gap')
        call refuse("name = 'Be'", "nme = 'Be'", "no variable 'nme'")
        call refuse("&ion"//new_line('a')//"  name = 'Be'", "&ion nme = 'Be'", "no variable 'nme'")
        call refuse('  currents =', '  currents = -8.9e6 !', 'Check currents, their signs')
        call refuse('  currents =', '  currents = 1.0 1.0 !', '2 currents for 1 groups')
        call refuse("'coils.tokamak'", "'equilibrium.eqdsk'", 'has no coil')
        call write_coils('coils.tokamak', 1000.0_dp)
        call refuse('version = 1', 'version = 1', 'Lengths are in m')
        call write_coils('coils.tokamak', 1.0_dp)
        call cut_ion()
        call broken_file()
    end subroutine damaged

    subroutine write_mesh(path, size, first, skip, binary, turned)
        !! Torus with elliptic cross section, half axes 2.4 and 4.4 times size around R = 6, in STL
        character(*), intent(in) :: path
        real(dp), intent(in) :: size
        integer, intent(in) :: first !! of 48 sectors in phi that is written
        logical, intent(in) :: skip !! the quadrangle at the outer midplane in the sector at 50 degrees
        logical, intent(in) :: binary
        integer, intent(in) :: turned !! triangles with opposite orientation
        integer :: io, i, j, k, n
        real :: corner(3, 4), facet(3, 3, 2*24*48)
        n = 0
        do i = first, 48
            do j = 1, 24
                if (skip .and. i == 8 .and. j == 1) cycle
                corner(:, 1) = real(mesh_point(i - 1, j - 1, size)); corner(:, 2) = real(mesh_point(i, j - 1, size))
                corner(:, 3) = real(mesh_point(i, j, size)); corner(:, 4) = real(mesh_point(i - 1, j, size))
                facet(:, :, n + 1) = corner(:, [1, 2, 3]); facet(:, :, n + 2) = corner(:, [1, 3, 4])
                n = n + 2
            end do
        end do
        do k = 1, turned
            facet(:, :, k) = facet(:, [1, 3, 2], k)
        end do
        if (binary) then
            open (newunit=io, file=path, access='stream', form='unformatted', status='replace')
            write (io) repeat(' ', 80), n
            write (io) ([0.0, 0.0, 0.0], facet(:, :, k), achar(0)//achar(0), k=1, n)
        else
            open (newunit=io, file=path, status='replace')
            write (io, '(a)') 'solid torus'
            do k = 1, n
                write (io, '(a)') 'facet normal 0 0 0', 'outer loop'
                write (io, '(a, 3es16.8)') ('vertex ', facet(:, j, k), j=1, 3)
                write (io, '(a)') 'endloop', 'endfacet'
            end do
            write (io, '(a)') 'endsolid torus'
        end if
        close (io)
    end subroutine write_mesh

    function mesh_point(i, j, size) result(x)
        integer, intent(in) :: i, j
        real(dp), intent(in) :: size
        real(dp) :: x(3), r
        ! The same number at both ends of a turn
        r = 6 + size*2.4_dp*cos(2*pi*(modulo(j, 24) - 0.5_dp)/24)
        x = [r*cos(2*pi*modulo(i, 48)/48), r*sin(2*pi*modulo(i, 48)/48), &
            size*4.4_dp*sin(2*pi*(modulo(j, 24) - 0.5_dp)/24)]
    end function mesh_point

    subroutine meshes()
        !! A closed mesh gives no note, one with a hole the part of the directions that the hole takes:
        !! area 2 pi 8.4/48 times 8.8 sin(pi/24) at the distance d from the axis
        type(bundle_t) :: b
        character(:), allocatable :: message, note
        real(dp) :: part, d, r
        integer :: k
        call write_example('.')
        do k = 0, 1
            call write_mesh('wall.stl', 1.0_dp, 1, .false., k == 0, 0)
            call read_with_mesh(b, message, note)
            call require('closed mesh: '//message//note, message == '' .and. note == '')
        end do
        ! Sector 8 lies at 7.5/48 of a turn, the first point of the axis at 0.37/4
        call write_mesh('wall.stl', 1.0_dp, 1, .true., .true., 0)
        call read_with_mesh(b, message, note)
        k = index(note, 'stops ')
        call require('hole is noted: '//note, k > 0)
        if (k > 0) then
            read (note(k + 6:), *) part
            r = 6 + 2.4_dp*cos(pi/24)
            part = 1 - part/100
            d = hypot(r*cos(pi/48)*cos(2*pi*(7.5_dp/48 - 0.0925_dp)) - b%gfile%axis(1), &
                r*cos(pi/48)*sin(2*pi*(7.5_dp/48 - 0.0925_dp)))
            ! Seen at the angle whose cosine is the projection on the normal. The quadrangle is 0.5 of
            ! its distance wide, which changes the solid angle by its square over 8
            call check('part of the directions in a hole', part, 2*r*sin(pi/48)*8.8_dp*sin(pi/24)* &
                (r*cos(pi/48) - b%gfile%axis(1)*cos(2*pi*(7.5_dp/48 - 0.0925_dp)))/d**3/(4*pi), 0.05_dp*part)
        end if
        call write_mesh('wall.stl', 1.0_dp, 25, .false., .true., 0)
        call read_with_mesh(b, message, note)
        call require('half of a torus is noted: '//note, index(note, 'stops ') > 0)
        call write_mesh('wall.stl', 1.0_dp, 1, .false., .true., 40)
        call read_with_mesh(b, message, note)
        call require('turned triangles are noted: '//note, index(note, 'stops ') > 0)
        call write_mesh('wall.stl', 0.6_dp, 1, .false., .true., 0)
        call read_with_mesh(b, message, note)
        call require('wall inside of the plasma: '//message, index(message, 'boundary lies outside') > 0)
    end subroutine meshes

    subroutine read_with_mesh(b, message, note)
        type(bundle_t), intent(out) :: b
        character(:), allocatable, intent(out) :: message, note
        integer :: i
        call read_text(good//new_line('a')//"&wall name = 'mesh' file = 'wall.stl' /"//new_line('a'), b, &
            message)
        note = ''
        do i = 1, size(b%notes)
            if (index(b%notes(i), '&wall mesh') > 0) note = trim(b%notes(i))
        end do
    end subroutine read_with_mesh

    subroutine read_text(text, b, message)
        character(*), intent(in) :: text
        type(bundle_t), intent(out) :: b
        character(:), allocatable, intent(out) :: message
        integer :: io
        open (newunit=io, file='other.nml', access='stream', form='unformatted', status='replace')
        write (io) text
        close (io)
        call bundle_read('other.nml', b, message)
    end subroutine read_text

    subroutine vmec_files()
        !! Circular tokamak in the variables of a wout file. Its field R B_phi has the sign of phi
        !! increasing or the opposite one, which the coils of the example tell apart
        type(bundle_t) :: b
        character(:), allocatable :: message
        character(:), allocatable :: text
        integer :: at
        call write_wout('wout_circle.nc', b0*r0, 0.0_dp)
        at = index(good, '&profiles')
        text = "&bundle version = 1 device = 'tokamak' /"//new_line('a')//"&equilibrium file = "// &
            "'wout_circle.nc' /"//new_line('a')//good(index(good, '&coils'):at - 1)//good(at:)
        call read_text(text, b, message)
        call require('wout file: '//message, message == '')
        if (message == '') call check('boundary of the wout file [m]', sum(b%wout%gr(:, size(b%wout%sf))), &
            r0 + 1.8_dp, 1.0e-14_dp*r0)
        call require('format found', b%format == 'wout')
        if (message == '') call kinds_of_ions(b)
        call write_wout('wout_circle.nc', -b0*r0, 0.0_dp)
        call read_text(text, b, message)
        call require('field against the coils: '//message, index(message, 'Check currents, their signs') > 0)
        call write_wout('wout_circle.nc', b0*r0, 5.0_dp)
        call read_text(text, b, message)
        call require('no tokamak: '//message, index(message, 'depends on the toroidal angle') > 0)
    end subroutine vmec_files

    subroutine kinds_of_ions(given)
        !! Input of the drift-kinetic equation for deuterium and carbon of unlike temperatures, whose
        !! share rises outwards, with 2 % of the charge in fast ions and a kind that is absent.
        !! s = rho^2
        type(bundle_t), intent(in) :: given
        type(bundle_t) :: b
        type(results_t) :: unused
        character(:), allocatable :: message
        real(dp), parameter :: s = 0.25_dp, fast = 0.02_dp
        real(dp) :: electrons(2), density(2, 2), temperature(2, 2), ion_charge(2), ion_mass(2), expected(2, 2)
        character(256) :: line
        integer :: io, k, status
        call execute_command_line('mkdir -p input && cp wout_circle.nc input', exitstat=status)
        b = given
        b%rho = [(k/400.0_dp, k=0, 400)]
        deallocate (b%ions, b%beams, b%launchers, b%antennas, b%walls, b%sources)
        allocate (b%ions(3), b%beams(0), b%launchers(0), b%antennas(0), b%walls(0), b%sources(0))
        if (allocated(b%density_error)) deallocate (b%density_error)
        b%ions%z = [1, 2, 6]; b%ions%a = [2, 4, 12]
        b%temperature = 1.0e4_dp*(1 - 0.8_dp*b%rho**2)
        b%ions(1)%density = 1.0e20_dp*(1 - 0.5_dp*b%rho**2)
        b%ions(2)%density = 0*b%rho
        b%ions(3)%density = 2.0e18_dp*(1 + b%rho**2)
        b%density = (b%ions(1)%density + 6*b%ions(3)%density)/(1 - fast)
        b%ions(1)%fast = fast*b%density
        b%ions(1)%temperature = 2*b%temperature
        b%ions(2)%temperature = b%temperature
        b%ions(3)%temperature = b%temperature
        call bundle_run_all(b, '.', '/nowhere', unused, message)
        call require('input of the drift kinetics: '//message, message == '')
        open (newunit=io, file='neoclassical_2_80.nml', status='old', action='read', iostat=status)
        call require('input of the drift kinetics written', status == 0)
        if (status /= 0) return
        ! The namelist of the program has more variables, so that the values are found by name
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            select case (adjustl(line))
            case ('density ='); read (io, *) electrons
            case ('options%ion_charge ='); read (io, *) ion_charge
            case ('options%ion_mass ='); read (io, *) ion_mass
            case ('options%ion_density(:2, 1) ='); read (io, *) density(:, 1)
            case ('options%ion_density(:2, 2) ='); read (io, *) density(:, 2)
            case ('options%ion_temperature(:2, 1) ='); read (io, *) temperature(:, 1)
            case ('options%ion_temperature(:2, 2) ='); read (io, *) temperature(:, 2)
            end select
        end do
        close (io)
        call require('the absent kind is left out', all(nint(ion_charge) == [1, 6]) .and. &
            all(nint(ion_mass) == [2, 12]))
        electrons(1) = electrons(1) + s*electrons(2)
        density(1, :) = density(1, :) + s*density(2, :); temperature(1, :) = temperature(1, :) + s*temperature(2, :)
        call check('charge of the ions over that of the electrons', sum(ion_charge*density(1, :))/electrons(1), &
            1.0_dp, 1.0e-12_dp)
        ! Values, then slopes in s. The fast ions are counted as thermal ones
        expected = reshape([1.0e20_dp*(1 - 0.5_dp*s), -0.5e20_dp, 2.0e18_dp*(1 + s), 2.0e18_dp], [2, 2])/(1 - fast)
        do k = 1, 2
            ! Straight lines between nodes 1/40 apart, differences over two steps: h^2 times the
            ! curvature, exact for parabolas up to the lines
            call check('density of a kind of ions', density(1, k), expected(1, k), 1.0e-3_dp*expected(1, k))
            call check('its slope', density(2, k), expected(2, k), 5.0e-3_dp*abs(expected(2, k)))
            call check('its temperature [eV]', temperature(1, k), (3 - k)*1.0e4_dp*(1 - 0.8_dp*s), 10.0_dp)
            call check('the slope of it', temperature(2, k), -(3 - k)*8.0e3_dp, 40.0_dp*(3 - k))
        end do
    end subroutine kinds_of_ions

    subroutine write_wout(path, field, toroidal, turn)
        !! R = r0 + 1.8 rho cos(theta - toroidal phi), Z = 1.8 rho sin, or -sin with turn = -1
        use netcdf
        character(*), intent(in) :: path
        real(dp), intent(in) :: field, toroidal
        integer, intent(in), optional :: turn
        integer, parameter :: ns = 11
        real(dp) :: s(ns), r(2, ns), z(2, ns)
        integer :: file, modes, radii, id(12), k, sign_id, bvco_id, jacobian
        s = [((k - 1)/(ns - 1.0_dp), k=1, ns)]
        r(1, :) = r0; r(2, :) = 1.8_dp*sqrt(s); z(1, :) = 0; z(2, :) = r(2, :)
        jacobian = -1
        if (present(turn)) then
            z(2, :) = turn*z(2, :); jacobian = -turn
        end if
        call done(nf90_create(path, nf90_clobber, file))
        call done(nf90_def_dim(file, 'mn_mode', 2, modes)); call done(nf90_def_dim(file, 'radius', ns, radii))
        call done(nf90_def_var(file, 'ns', nf90_int, id(1))); call done(nf90_def_var(file, 'nfp', nf90_int, id(2)))
        call done(nf90_def_var(file, 'mnmax', nf90_int, id(3)))
        call done(nf90_def_var(file, 'lasym__logical__', nf90_int, id(4)))
        call done(nf90_def_var(file, 'xm', nf90_double, [modes], id(5)))
        call done(nf90_def_var(file, 'xn', nf90_double, [modes], id(6)))
        call done(nf90_def_var(file, 'iotaf', nf90_double, [radii], id(7)))
        call done(nf90_def_var(file, 'presf', nf90_double, [radii], id(8)))
        call done(nf90_def_var(file, 'phi', nf90_double, [radii], id(9)))
        call done(nf90_def_var(file, 'rmnc', nf90_double, [modes, radii], id(10)))
        call done(nf90_def_var(file, 'zmns', nf90_double, [modes, radii], id(11)))
        call done(nf90_def_var(file, 'rbtor', nf90_double, id(12)))
        call done(nf90_def_var(file, 'lmns', nf90_double, [modes, radii], k))
        call done(nf90_def_var(file, 'signgs', nf90_int, sign_id))
        call done(nf90_def_var(file, 'bvco', nf90_double, [radii], bvco_id))
        call done(nf90_enddef(file))
        call done(nf90_put_var(file, sign_id, jacobian)); call done(nf90_put_var(file, bvco_id, field + 0*s))
        call done(nf90_put_var(file, id(1), ns)); call done(nf90_put_var(file, id(2), merge(5, 1, toroidal > 0)))
        call done(nf90_put_var(file, id(3), 2)); call done(nf90_put_var(file, id(4), 0))
        call done(nf90_put_var(file, id(5), [0.0_dp, 1.0_dp]))
        call done(nf90_put_var(file, id(6), [0.0_dp, toroidal]))
        call done(nf90_put_var(file, id(7), 0.5_dp + 0*s)); call done(nf90_put_var(file, id(8), 1.0e5_dp*(1 - s)))
        call done(nf90_put_var(file, id(9), pi*1.8_dp**2*b0*s)); call done(nf90_put_var(file, id(10), r))
        call done(nf90_put_var(file, id(11), z)); call done(nf90_put_var(file, id(12), field))
        call done(nf90_put_var(file, k, 0*z)); call done(nf90_close(file))
    end subroutine write_wout

    subroutine done(status)
        use netcdf, only: nf90_noerr
        integer, intent(in) :: status
        if (status /= nf90_noerr) error stop 'cannot write a wout file'
    end subroutine done

    subroutine refuse(from, to, expected)
        character(*), intent(in) :: from, to, expected
        integer :: at, line
        at = index(good, from)
        call require('text to change: '//from, at > 0)
        if (at == 0) return
        ! An exclamation mark drops the rest of the line, and of a list the lines below it
        file = good(:at - 1)//to
        line = at + len(from)
        if (index(to, '!') > 0 .and. good(line:line) == new_line('a')) then
            do
                line = line + index(good(line:), new_line('a'))
                if (good(line:line + 3) /= '    ') exit
            end do
            line = line - 1
        end if
        file = file//good(line:)
        call expect(from//' -> '//to, expected)
    end subroutine refuse

    subroutine expect(what, expected)
        character(*), intent(in) :: what, expected
        type(bundle_t) :: b
        character(:), allocatable :: message
        integer :: io
        open (newunit=io, file='damaged.nml', access='stream', form='unformatted', &
            status='replace')
        write (io) file
        close (io)
        call bundle_read('damaged.nml', b, message)
        print '(a)', message
        call require('refuse '//what//', got: '//message, index(message, expected) > 0)
    end subroutine expect

    subroutine cut_ion()
        !! Without helium the charges do not add up
        integer :: from, to
        from = index(good, "&ion"//new_line('a')//"  name = 'He'")
        to = from + index(good(from:), new_line('a')//'/')
        file = good(:from - 1)//good(to + 1:)
        call expect('a missing species', 'A species is missing')
    end subroutine cut_ion

    subroutine broken_file()
        !! Every cut of the equilibrium is found
        character(:), allocatable :: whole, message
        type(bundle_t) :: b
        integer :: io, bytes, k
        open (newunit=io, file='equilibrium.eqdsk', access='stream', form='unformatted', &
            status='old')
        inquire (unit=io, size=bytes)
        allocate (character(bytes) :: whole)
        read (io) whole
        close (io)
        do k = 0, 19
            open (newunit=io, file='equilibrium.eqdsk', access='stream', form='unformatted', &
                status='replace')
            write (io) whole(:bytes*k/20)
            close (io)
            call bundle_read('bundle.nml', b, message)
            call require('cut file '//integer_text(k), message /= '')
        end do
        open (newunit=io, file='equilibrium.eqdsk', access='stream', form='unformatted', &
            status='replace')
        k = index(whole, '5.300000000E+00')
        write (io) whole(:k - 1)//'*'//whole(k + 1:)
        close (io)
        call bundle_read('bundle.nml', b, message)
        call require('damaged number: '//message, index(message, 'lines 2 to 5') > 0)
    end subroutine broken_file
end program test_plasma_bundle
