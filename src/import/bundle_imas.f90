module milca_bundle_imas
    !! A bundle as the NetCDF file of the IMAS data dictionary and back (docs/plasma-bundle.md#imas).
    !! Version 4 of the dictionary has COCOS 17, version 3 has 11. Arrays of structures stand one
    !! after the other along the leading dimensions of a variable whose name is the path with dots.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortio, only: fortio_status_t
    use fortio_h5read, only: h5_reader_t
    use fortio_h5write, only: h5_writer_t
    use fortio_string, only: string_t, string
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use milca_bundle, only: bundle_t, ion_t, source_t, beam_t, launcher_t, antenna_t, wall_t, &
        bundle_note, integer_text, shared_grid
    use milca_coils_3d, only: coil_set_from_polylines, coil_name_len
    use milca_gfile, only: gfile_t, gfile_convert
    use milca_chart_file, only: chart_file_read
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field, flux_jacobian
    implicit none
    private
    public :: imas_read, imas_write

    character(*), parameter :: dictionary = '4.1.1'
    integer, parameter :: convention = 17
    real(dp), parameter :: fill = 9.96920996838687e+36_dp !! for a value that is missing
    integer, parameter :: fill_integer = -2147483647

    !> Names and numbers of the sources in the data dictionary that a bundle may carry
    integer, parameter :: indices(*) = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15, 16, 100, &
        108, 200, 203, 305, 601, 602]
    character(24), parameter :: identifiers(*) = [character(24) :: 'total', 'nbi', 'ec', 'lh', 'ic', &
        'fusion', 'ohmic', 'bremsstrahlung', 'synchrotron_radiation', 'line_radiation', &
        'collisional_equipartition', 'bootstrap_current', 'pellet', 'ebw', 'helicon', 'auxiliary', &
        'gas_puff', 'radiation', 'impurity_radiation', 'charge_exchange', 'ionisation', &
        'recombination']
    !> Elements of fuel, ash, seeding and walls
    integer, parameter :: charges(*) = [1, 1, 1, 2, 2, 3, 4, 5, 6, 7, 8, 9, 10, 14, 18, 22, 24, 26, &
        28, 29, 36, 42, 54, 74]
    character(3), parameter :: symbols(*) = [character(3) :: 'H', 'D', 'T', 'He', 'He3', 'Li', 'Be', &
        'B', 'C', 'N', 'O', 'F', 'Ne', 'Si', 'Ar', 'Ti', 'Cr', 'Fe', 'Ni', 'Cu', 'Kr', 'Mo', 'Xe', 'W']
    real(dp), parameter :: masses(*) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 3.0_dp, 6.94_dp, 9.01_dp, &
        10.81_dp, 12.01_dp, 14.01_dp, 16.0_dp, 19.0_dp, 20.18_dp, 28.09_dp, 39.95_dp, 47.87_dp, &
        52.0_dp, 55.85_dp, 58.69_dp, 63.55_dp, 83.8_dp, 95.95_dp, 131.29_dp, 183.84_dp]

    type :: output_t
        !! One group of an open file. Dimensions come before the variables that use them.
        type(h5_writer_t) :: file
        type(fortio_status_t) :: status
        character(:), allocatable :: group
        character(90) :: names(32) = '' !! dimensions of the group and their lengths
        integer :: lengths(32) = 0, used = 0
    end type output_t
contains
    subroutine imas_read(path, time, given, self, message)
        !! Adds what the file holds to self. time selects the nearest time slice and may be left
        !! out if there is only one. given: sign convention of a file that does not keep that of
        !! its version of the dictionary, or 0.
        character(*), intent(in) :: path
        integer, intent(in) :: given
        real(dp), intent(in), optional :: time
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        type(h5_reader_t) :: file
        type(fortio_status_t) :: status
        type(string_t) :: version
        character(:), allocatable :: text
        integer :: cocos
        logical :: some
        message = ''
        call file%open(path, status)
        if (.not. status%ok()) then
            message = 'cannot open '//path//' as NetCDF-4 file'
            return
        end if
        call file%read_attribute('/', 'data_dictionary_version', version, status)
        if (.not. status%ok() .or. version%length() == 0) then
            message = path//' has no attribute data_dictionary_version, so it is no IMAS file'
            return
        end if
        text = version%str()
        select case (text(:1))
        case ('3'); cocos = 11
        case ('4'); cocos = 17
        case default
            message = path//': version '//text//' of the IMAS data dictionary is not known'
            return
        end select
        if (given /= 0) cocos = given
        call status%clear()
        some = .false.
        if (file%exists('/equilibrium/0/time')) then
            call read_equilibrium(file, cocos, time, self, message); some = .true.
        end if
        if (message == '' .and. file%exists('/core_profiles/0/time')) then
            call read_profiles(file, time, self, message); some = .true.
        end if
        if (message == '' .and. file%exists('/core_sources/0/time')) then
            call read_sources(file, time, self, message); some = .true.
        end if
        if (message == '' .and. file%exists('/nbi/0/unit')) then
            call read_beams(file, time, self, message); some = .true.
        end if
        if (message == '' .and. file%exists('/ec_launchers/0/beam')) then
            call read_launchers(file, time, self, message); some = .true.
        end if
        if (message == '' .and. file%exists('/ic_antennas/0/antenna')) then
            call read_antennas(file, time, self, message); some = .true.
        end if
        if (message == '' .and. (file%exists('/wall/0/description_2d') .or. &
            file%exists('/wall/0/description_ggd'))) then
            call read_wall(file, self, message); some = .true.
            if (message == '') call read_meshes(file, self, message)
        end if
        if (message == '' .and. file%exists('/coils_non_axisymmetric/0/coil')) then
            call read_coils(file, time, self, message); some = .true.
        end if
        if (message == '' .and. .not. some) message = 'none of equilibrium, core_profiles, '// &
            'core_sources, nbi, ec_launchers, ic_antennas, wall and coils_non_axisymmetric is filled'
        if (message /= '') message = path//': '//message
        call file%close(status)
    end subroutine imas_read

    ! ------------------------------------------------------------------ access

    subroutine vector(file, name, lead, values)
        !! Values along the last dimension at the indices lead of the others. Not allocated if the
        !! variable is absent or not filled there.
        type(h5_reader_t), intent(inout) :: file
        character(*), intent(in) :: name
        integer, intent(in) :: lead(:)
        real(dp), allocatable, intent(out) :: values(:)
        type(fortio_status_t) :: status
        real(dp), allocatable :: all(:)
        integer(int64), allocatable :: dims(:)
        integer :: k, at, n
        if (.not. file%exists(name)) return
        call file%shape(name, dims, status)
        if (.not. status%ok() .or. size(dims) /= size(lead) + 1) return
        if (any(lead > dims(:size(lead)))) return
        call file%read(name, all, status)
        if (.not. status%ok()) return
        at = 0
        do k = 1, size(lead)
            at = at*int(dims(k)) + lead(k) - 1
        end do
        n = int(dims(size(dims)))
        values = all(at*n + 1:(at + 1)*n)
        ! A shorter array is filled up at its end
        k = count(values < fill/2)
        if (k == 0) deallocate (values)
        if (k > 0 .and. k < n) values = values(:k)
    end subroutine vector

    real(dp) function scalar(file, name, at, otherwise) result(value)
        type(h5_reader_t), intent(inout) :: file
        character(*), intent(in) :: name
        integer, intent(in) :: at(:)
        real(dp), intent(in) :: otherwise
        type(fortio_status_t) :: status
        integer(int64), allocatable :: dims(:)
        real(dp), allocatable :: all(:)
        integer :: k, place
        value = otherwise
        if (.not. file%exists(name)) return
        call file%shape(name, dims, status)
        if (.not. status%ok() .or. size(dims) /= size(at)) return
        if (any(at > dims)) return
        call file%read(name, all, status)
        if (.not. status%ok()) return
        place = 0
        do k = 1, size(at)
            place = place*int(dims(k)) + at(k) - 1
        end do
        if (abs(all(place + 1)) < fill/2 .and. nint(max(min(all(place + 1), 1.0_dp), &
            -2.147483647e9_dp)) /= fill_integer) value = all(place + 1)
    end function scalar

    function words(file, name, at) result(text)
        !! Empty if absent
        type(h5_reader_t), intent(inout) :: file
        character(*), intent(in) :: name
        integer, intent(in) :: at(:)
        character(:), allocatable :: text
        type(fortio_status_t) :: status
        integer(int64), allocatable :: dims(:)
        type(string_t), allocatable :: all(:)
        integer :: k, place
        text = ''
        if (.not. file%exists(name)) return
        call file%shape(name, dims, status)
        if (.not. status%ok() .or. size(dims) /= size(at)) return
        if (any(at > dims)) return
        call file%read(name, all, status)
        if (.not. status%ok()) return
        place = 0
        do k = 1, size(at)
            place = place*int(dims(k)) + at(k) - 1
        end do
        text = trim(all(place + 1)%str())
    end function words

    integer function extent(file, name, dimension) result(n)
        type(h5_reader_t), intent(inout) :: file
        character(*), intent(in) :: name
        integer, intent(in) :: dimension
        type(fortio_status_t) :: status
        integer(int64), allocatable :: dims(:)
        n = 0
        if (.not. file%exists(name)) return
        call file%shape(name, dims, status)
        if (status%ok() .and. size(dims) >= dimension) n = int(dims(dimension))
    end function extent

    subroutine slice(file, group, time, at, found, message)
        !! Nearest time slice
        type(h5_reader_t), intent(inout) :: file
        character(*), intent(in) :: group
        real(dp), intent(in), optional :: time
        integer, intent(out) :: at
        real(dp), intent(out) :: found
        character(:), allocatable, intent(out) :: message
        real(dp), allocatable :: times(:)
        character(80) :: text
        message = ''; at = 1; found = 0
        call vector(file, group//'time', [integer ::], times)
        if (.not. allocated(times)) return
        if (size(times) > 1 .and. .not. present(time)) then
            write (text, '(i0, a, es11.4, a, es11.4, a)') size(times), ' times from', times(1), ' to', &
                times(size(times)), ' s'
            message = group//' holds '//trim(text)//'. Choose one with --time'
            return
        end if
        if (present(time)) at = minloc(abs(times - time), 1)
        found = times(at)
    end subroutine slice

    ! ------------------------------------------------------------------ reading

    subroutine read_equilibrium(file, cocos, time, self, message)
        type(h5_reader_t), intent(inout) :: file
        integer, intent(in) :: cocos
        real(dp), intent(in), optional :: time
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = '/equilibrium/0/', s = g//'time_slice.'
        type(gfile_t) :: q
        type(fortio_status_t) :: status
        real(dp), allocatable :: r(:), z(:), edge(:), height(:), psi(:), flux(:), field(:)
        integer(int64), allocatable :: dims(:)
        integer :: t, k, grids, found, offset, i, j
        logical :: total
        call slice(file, g, time, t, self%time, message)
        if (message /= '') return
        if (file%exists(g//'grids_ggd') .and. .not. file%exists(s//'profiles_2d.psi')) then
            call bundle_note(self, 'the equilibrium on a three-dimensional grid is not read, because its '// &
                'points do not say which surfaces they lie on. Import the wout file together with this one')
            return
        end if
        call vector(file, s//'boundary.outline.r', [t], edge)
        call vector(file, s//'boundary.outline.z', [t], height)
        call vector(file, s//'profiles_1d.psi', [t], psi)
        ! Rectangular grid: index 1 of grid_type, also if the index is not filled
        grids = extent(file, s//'profiles_2d.psi', 2); found = 0; total = .false.
        do k = 1, grids
            if (nint(scalar(file, s//'profiles_2d.grid_type.index', [t, k], 1.0_dp)) /= 1) cycle
            if (found == 0) found = k
            ! Type 0 is the total field
            if (nint(scalar(file, s//'profiles_2d.type.index', [t, k], 0.0_dp)) /= 0) cycle
            found = k; total = .true.
            exit
        end do
        if (found > 0 .and. .not. total) call bundle_note(self, 'equilibrium: the flux has the '// &
            'type '//integer_text(nint(scalar(file, s//'profiles_2d.type.index', [t, found], 0.0_dp)))// &
            ', a part of the field. It is taken as the total')
        if (found == 0 .or. .not. (allocated(edge) .and. allocated(height) .and. allocated(psi))) then
            message = 'equilibrium needs psi on a rectangular grid (profiles_2d, grid_type 1), '// &
                'profiles_1d and boundary.outline'
            return
        end if
        call vector(file, s//'profiles_2d.grid.dim1', [t, found], r)
        call vector(file, s//'profiles_2d.grid.dim2', [t, found], z)
        if (.not. (equidistant(r) .and. equidistant(z))) then
            message = 'equilibrium: the grid of profiles_2d is not equidistant'
            return
        end if
        q%cocos = cocos
        q%r_min = r(1); q%r_max = r(size(r)); q%z_min = z(1); q%z_max = z(size(z))
        call file%shape(s//'profiles_2d.psi', dims, status)
        call file%read(s//'profiles_2d.psi', flux, status)
        if (.not. status%ok()) then
            message = 'equilibrium: profiles_2d.psi cannot be read'
            return
        end if
        allocate (q%psi(size(r), size(z)))
        offset = ((t - 1)*int(dims(2)) + found - 1)*int(dims(3)*dims(4))
        do i = 1, size(r)
            do j = 1, size(z)
                q%psi(i, j) = flux(offset + (i - 1)*int(dims(4)) + j)
            end do
        end do
        q%psi_axis = scalar(file, s//'global_quantities.psi_axis', [t], psi(1))
        q%psi_edge = scalar(file, s//'global_quantities.psi_boundary', [t], psi(size(psi)))
        q%axis = [scalar(file, s//'global_quantities.magnetic_axis.r', [t], 0.0_dp), &
            scalar(file, s//'global_quantities.magnetic_axis.z', [t], 0.0_dp)]
        q%current = scalar(file, s//'global_quantities.ip', [t], 0.0_dp)
        q%r_centre = scalar(file, g//'vacuum_toroidal_field.r0', [integer ::], 0.0_dp)
        call vector(file, g//'vacuum_toroidal_field.b0', [integer ::], field)
        if (allocated(field)) q%b_centre = field(min(t, size(field)))
        call profile(s//'profiles_1d.f', q%f); call profile(s//'profiles_1d.pressure', q%p)
        call profile(s//'profiles_1d.f_df_dpsi', q%ff)
        call profile(s//'profiles_1d.dpressure_dpsi', q%pp); call profile(s//'profiles_1d.q', q%q)
        if (message /= '') return
        q%boundary = transpose(reshape([edge, height], [size(edge), 2]))
        allocate (q%limiter(2, 0))
        q%header = 'IMAS equilibrium'
        call move(q)
    contains
        subroutine profile(name, values)
            !! On equal steps of the flux, as the G-EQDSK format wants it
            character(*), intent(in) :: name
            real(dp), allocatable, intent(out) :: values(:)
            real(dp), allocatable :: given(:), x(:)
            real(dp) :: slope(1)
            type(cubic_spline_t) :: spline
            integer :: n, status
            call vector(file, name, [t], given)
            if (.not. allocated(given)) then
                if (message == '') message = 'equilibrium: '//name(len(s) + 1:)//' is missing'
                return
            end if
            if (size(given) /= size(psi)) then
                message = 'equilibrium: '//name(len(s) + 1:)//' and psi have unlike numbers of values'
                return
            end if
            n = size(r)
            x = (psi - psi(1))/(psi(size(psi)) - psi(1))
            if (size(given) == n .and. equidistant(x)) then
                values = given
                return
            end if
            call cubic_spline_init(x, reshape(given, [size(given), 1]), spline, status)
            if (status /= 0) then
                message = 'equilibrium: psi of profiles_1d does not rise or fall'
                return
            end if
            allocate (values(n))
            do k = 1, n
                call cubic_spline_eval(spline, (k - 1)/real(n - 1, dp), values(k:k), slope)
            end do
        end subroutine profile

        subroutine move(g)
            type(gfile_t), intent(in) :: g
            if (allocated(self%gfile)) deallocate (self%gfile)
            allocate (self%gfile, source=g)
            self%format = 'eqdsk'; self%cocos = g%cocos
        end subroutine move
    end subroutine read_equilibrium

    pure logical function equidistant(x)
        real(dp), allocatable, intent(in) :: x(:)
        integer :: k, n
        equidistant = .false.
        if (.not. allocated(x)) return
        n = size(x)
        if (n < 5) return
        equidistant = all(abs(x - [(x(1) + (k - 1)*(x(n) - x(1))/(n - 1), k=1, n)]) &
            < 1.0e-6_dp*abs(x(n) - x(1)))
    end function equidistant

    subroutine read_profiles(file, time, self, message)
        type(h5_reader_t), intent(inout) :: file
        real(dp), intent(in), optional :: time
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = '/core_profiles/0/', p = g//'profiles_1d.'
        type(ion_t) :: ion
        real(dp), allocatable :: total(:), mean(:)
        real(dp) :: mass, nucleus
        integer :: t, k, at
        character(:), allocatable :: name
        call slice(file, g, time, t, self%time, message)
        if (message /= '') return
        call vector(file, p//'grid.rho_tor_norm', [t], self%rho)
        call first(p//'electrons.density_thermal', p//'electrons.density', [t], self%density)
        call vector(file, p//'electrons.temperature', [t], self%temperature)
        call vector(file, p//'electrons.density_error_upper', [t], self%density_error)
        call vector(file, p//'electrons.temperature_error_upper', [t], self%temperature_error)
        call vector(file, p//'zeff', [t], self%zeff)
        call vector(file, p//'phi_potential', [t], self%potential)
        if (.not. (allocated(self%rho) .and. allocated(self%density) .and. &
            allocated(self%temperature))) then
            message = 'core_profiles needs grid.rho_tor_norm, electrons.density and '// &
                'electrons.temperature'
            return
        end if
        ! A grid of cell centres or one that ends inside of the plasma
        call vector(file, p//'t_i_average', [t], mean)
        if (allocated(self%ions)) deallocate (self%ions)
        allocate (self%ions(0))
        do k = 1, extent(file, p//'ion.element.a', 2)
            ion = ion_t()
            mass = scalar(file, p//'ion.element.a', [t, k, 1], 0.0_dp)
            if (.not. mass > 0) cycle
            name = words(file, p//'ion.name', [t, k])
            if (name == '') name = words(file, p//'ion.label', [t, k])
            nucleus = scalar(file, p//'ion.element.z_n', [t, k, 1], 0.0_dp)
            at = findloc(symbols == name, .true., 1)
            if (.not. nucleus > 0) then
                if (at == 0) at = minloc(abs(masses - mass), 1)
                nucleus = charges(at)
                call bundle_note(self, 'core_profiles ion '//integer_text(k)//' ('//name// &
                    ') has no nuclear charge. Taken from its mass: '//integer_text(charges(at)))
            end if
            if (name == '') name = trim(symbols(minloc(abs(masses - mass) + abs(charges - nucleus), 1)))
            ion%name = name; ion%a = mass; ion%z = nucleus
            call first(p//'ion.density_thermal', p//'ion.density', [t, k], ion%density)
            call vector(file, p//'ion.density_fast', [t, k], ion%fast)
            call vector(file, p//'ion.temperature', [t, k], ion%temperature)
            call vector(file, p//'ion.z_ion_1d', [t, k], ion%charge)
            call vector(file, p//'ion.rotation_frequency_tor', [t, k], ion%rotation)
            ! Rounding of the other code
            if (allocated(ion%fast)) where (ion%fast < 0 .and. ion%fast > -1.0e-6_dp*self%density) &
                ion%fast = 0
            if (allocated(ion%density)) where (ion%density < 0 .and. ion%density > &
                -1.0e-6_dp*self%density) ion%density = 0
            call vector(file, p//'ion.density_error_upper', [t, k], ion%density_error)
            call vector(file, p//'ion.temperature_error_upper', [t, k], ion%temperature_error)
            if (.not. allocated(ion%density)) then
                call bundle_note(self, 'core_profiles ion '//name//' has no density and is left out')
                cycle
            end if
            if (.not. maxval(ion%density) > 0) then
                if (.not. allocated(ion%fast)) cycle
                if (.not. maxval(ion%fast) > 0) cycle
            end if
            if (.not. allocated(ion%temperature) .and. allocated(mean)) ion%temperature = mean
            if (.not. allocated(ion%charge)) then
                mass = scalar(file, p//'ion.z_ion', [t, k], nucleus)
                if (abs(mass - nucleus) > 1.0e-9_dp) allocate (ion%charge(size(self%rho)), source=mass)
            end if
            self%ions = [self%ions, ion]
        end do
        if (size(self%ions) == 0) then
            call vector(file, p//'n_i_total_over_n_e', [t], total)
            call bundle_note(self, 'core_profiles holds no ions. Add &ion groups by hand')
        end if
        call widen(self)
    contains
        subroutine first(name, other, at, values)
            character(*), intent(in) :: name, other
            integer, intent(in) :: at(:)
            real(dp), allocatable, intent(out) :: values(:)
            call vector(file, name, at, values)
            if (.not. allocated(values)) call vector(file, other, at, values)
        end subroutine first
    end subroutine read_profiles

    subroutine widen(self)
        !! Profiles at cell centres get the axis and the edge by linear continuation
        type(bundle_t), intent(inout) :: self
        real(dp), allocatable :: old(:)
        integer :: k, n
        logical :: inner, outer
        n = size(self%rho)
        if (n < 2) return
        inner = self%rho(1) > 1.0e-9_dp .and. self%rho(1) < 1.5_dp*(self%rho(2) - self%rho(1))
        outer = self%rho(n) < 1 - 1.0e-6_dp .and. 1 - self%rho(n) < 1.5_dp*(self%rho(n) - self%rho(n - 1))
        if (.not. (inner .or. outer)) return
        old = self%rho
        call bundle_note(self, 'core_profiles: the grid leaves out the axis or the edge. '// &
            'The profiles are continued there')
        call more(self%density); call more(self%temperature); call more(self%density_error)
        call more(self%temperature_error); call more(self%zeff); call more(self%potential)
        do k = 1, size(self%ions)
            associate (o => self%ions(k))
                call more(o%density); call more(o%fast); call more(o%temperature); call more(o%charge)
                call more(o%rotation); call more(o%density_error); call more(o%temperature_error)
            end associate
        end do
        if (inner) self%rho = [0.0_dp, self%rho]
        if (outer) self%rho = [self%rho, 1.0_dp]
    contains
        subroutine more(y)
            real(dp), allocatable, intent(inout) :: y(:)
            real(dp) :: last
            if (.not. allocated(y)) return
            if (size(y) /= n) return
            last = y(n) + (1 - old(n))*(y(n) - y(n - 1))/(old(n) - old(n - 1))
            if (minval(y) >= 0) last = max(last, 0.0_dp)
            if (outer) y = [y, last]
            ! dy/drho = 0 on the axis
            if (inner) y = [y(1), y]
        end subroutine more
    end subroutine widen

    subroutine read_sources(file, time, self, message)
        type(h5_reader_t), intent(inout) :: file
        real(dp), intent(in), optional :: time
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = '/core_sources/0/', s = g//'source.'
        type(source_t) :: new
        real(dp), allocatable :: rho(:)
        real(dp) :: unused
        integer :: t, k, at, n
        call slice(file, g, time, t, unused, message)
        if (message /= '') return
        if (allocated(self%sources)) deallocate (self%sources)
        allocate (self%sources(0))
        n = extent(file, s//'profiles_1d.grid.rho_tor_norm', 1)
        do k = 1, n
            new = source_t()
            at = findloc(indices, nint(scalar(file, s//'identifier.index', [k], -1.0_dp)), 1)
            new%name = words(file, s//'identifier.name', [k])
            if (new%name == '' .and. at > 0) new%name = identifiers(at)
            if (new%name == '') new%name = 'source_'//integer_text(k)
            call vector(file, s//'profiles_1d.grid.rho_tor_norm', [k, t], rho)
            if (.not. allocated(rho)) cycle
            call field('electrons.energy', new%electrons)
            call field('total_ion_energy', new%ions)
            call field('j_parallel', new%current)
            call field('electrons.particles', new%particles)
            if (.not. (allocated(new%electrons) .or. allocated(new%ions) .or. allocated(new%current) &
                .or. allocated(new%particles))) cycle
            self%sources = [self%sources, new]
        end do
    contains
        subroutine field(name, values)
            character(*), intent(in) :: name
            real(dp), allocatable, intent(out) :: values(:)
            real(dp), allocatable :: given(:)
            integer :: i
            call vector(file, s//'profiles_1d.'//name, [k, t], given)
            if (.not. allocated(given)) return
            if (size(given) /= size(rho)) return
            if (.not. any(abs(given) > 0)) return
            if (.not. allocated(self%rho)) self%rho = rho
            if (shared_grid(rho, self%rho)) then
                values = given
            else
                values = [(linear(rho, given, self%rho(i)), i=1, size(self%rho))]
            end if
        end subroutine field
    end subroutine read_sources

    pure real(dp) function linear(x, y, at) result(value)
        !! Constant outside of the range
        real(dp), intent(in) :: x(:), y(:), at
        integer :: k
        real(dp) :: w
        k = max(1, min(count(x <= at), size(x) - 1))
        w = max(0.0_dp, min(1.0_dp, (at - x(k))/(x(k + 1) - x(k))))
        value = (1 - w)*y(k) + w*y(k + 1)
    end function linear

    subroutine read_beams(file, time, self, message)
        type(h5_reader_t), intent(inout) :: file
        real(dp), intent(in), optional :: time
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = '/nbi/0/', u = g//'unit.'
        type(beam_t) :: new
        real(dp) :: tangency, unused
        integer :: t, k, j, groups
        call slice(file, g, time, t, unused, message)
        if (message /= '') return
        if (allocated(self%beams)) deallocate (self%beams)
        allocate (self%beams(0))
        do k = 1, extent(file, u//'power_launched.data', 1)
            new = beam_t()
            new%name = words(file, u//'name', [k])
            new%a = scalar(file, u//'species.a', [k], 2.0_dp)
            new%z = scalar(file, u//'species.z_n', [k], 1.0_dp)
            new%power = scalar(file, u//'power_launched.data', [k, t], 0.0_dp)
            new%energy = scalar(file, u//'energy.data', [k, t], 0.0_dp)
            if (.not. new%power > 0) cycle
            new%power_error = scalar(file, u//'power_launched.data_error_upper', [k, t], 0.0_dp)/new%power
            if (new%energy > 0) new%energy_error = scalar(file, u//'energy.data_error_upper', [k, t], &
                0.0_dp)/new%energy
            do j = 1, 3
                new%shares(j) = scalar(file, u//'beam_power_fraction.data', [k, j, t], new%shares(j))
            end do
            groups = extent(file, u//'beamlets_group.position.r', 2)
            if (groups > 1) call bundle_note(self, 'nbi unit '//integer_text(k)//' has '// &
                integer_text(groups)//' groups of beamlets, the first stands for all')
            new%position = [scalar(file, u//'beamlets_group.position.r', [k, 1], 0.0_dp), &
                scalar(file, u//'beamlets_group.position.phi', [k, 1], 0.0_dp), &
                scalar(file, u//'beamlets_group.position.z', [k, 1], 0.0_dp)]
            tangency = scalar(file, u//'beamlets_group.tangency_radius', [k, 1], 0.0_dp) &
                *scalar(file, u//'beamlets_group.direction', [k, 1], 1.0_dp)
            if (new%position(1) > abs(tangency)) new%toroidal_angle = asin(tangency/new%position(1))
            new%poloidal_angle = scalar(file, u//'beamlets_group.angle', [k, 1], 0.0_dp)
            new%radius = scalar(file, u//'beamlets_group.width_horizontal', [k, 1], 0.0_dp)/2
            new%focus = scalar(file, u//'beamlets_group.focus.focal_length_horizontal', [k, 1], 0.0_dp)
            self%beams = [self%beams, new]
        end do
    end subroutine read_beams

    subroutine read_launchers(file, time, self, message)
        type(h5_reader_t), intent(inout) :: file
        real(dp), intent(in), optional :: time
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = '/ec_launchers/0/', b = g//'beam.'
        type(launcher_t) :: new
        real(dp) :: pol, tor, share, curvature, unused
        integer :: t, k
        call slice(file, g, time, t, unused, message)
        if (message /= '') return
        if (allocated(self%launchers)) deallocate (self%launchers)
        allocate (self%launchers(0))
        do k = 1, extent(file, b//'power_launched.data', 1)
            new = launcher_t()
            new%name = words(file, b//'name', [k])
            new%power = scalar(file, b//'power_launched.data', [k, t], 0.0_dp)
            if (.not. new%power > 0) cycle
            new%power_error = scalar(file, b//'power_launched.data_error_upper', [k, t], 0.0_dp)/new%power
            new%frequency = scalar(file, b//'frequency.data', [k, t], 0.0_dp)
            ! Version 4 has the share of the O mode, version 3 the number 1 or -1
            share = scalar(file, b//'polarization.o_mode_fraction', [k, t], -1.0_dp)
            if (share < 0) share = (scalar(file, b//'mode', [k], 0.0_dp) + 1)/2
            if (share > 0.5_dp) new%mode = 'O'
            if (share < 0.5_dp) new%mode = 'X'
            if (abs(share - nint(share)) > 0.01_dp) call bundle_note(self, 'ec_launchers beam '// &
                integer_text(k)//' has both modes or none, the larger share counts')
            new%position = [scalar(file, b//'launching_position.r', [k, t], 0.0_dp), &
                scalar(file, b//'launching_position.phi', [k, t], 0.0_dp), &
                scalar(file, b//'launching_position.z', [k, t], 0.0_dp)]
            pol = scalar(file, b//'steering_angle_pol', [k, t], 0.0_dp)
            tor = scalar(file, b//'steering_angle_tor', [k, t], 0.0_dp)
            new%poloidal_angle = asin(-cos(tor)*sin(pol))
            new%toroidal_angle = atan2(sin(tor), cos(tor)*cos(pol))
            new%angle_error = scalar(file, b//'steering_angle_tor_error_upper', [k, t], 0.0_dp)
            new%radius = scalar(file, b//'spot.size', [k, 1, t], 0.0_dp)
            curvature = scalar(file, b//'phase.curvature', [k, 1, t], 0.0_dp)
            if (abs(curvature) > 0) new%focus = -1/curvature
            self%launchers = [self%launchers, new]
        end do
    end subroutine read_launchers

    subroutine read_antennas(file, time, self, message)
        type(h5_reader_t), intent(inout) :: file
        real(dp), intent(in), optional :: time
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = '/ic_antennas/0/', a = g//'antenna.'
        type(antenna_t) :: new
        real(dp) :: unused
        integer :: t, k
        call slice(file, g, time, t, unused, message)
        if (message /= '') return
        if (allocated(self%antennas)) deallocate (self%antennas)
        allocate (self%antennas(0))
        do k = 1, extent(file, a//'power_launched.data', 1)
            new%name = words(file, a//'name', [k])
            new%power = scalar(file, a//'power_launched.data', [k, t], 0.0_dp)
            if (.not. new%power > 0) cycle
            new%power_error = scalar(file, a//'power_launched.data_error_upper', [k, t], 0.0_dp)/new%power
            new%frequency = scalar(file, a//'frequency.data', [k, t], 0.0_dp)
            self%antennas = [self%antennas, new]
        end do
    end subroutine read_antennas

    subroutine read_wall(file, self, message)
        type(h5_reader_t), intent(inout) :: file
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: u = '/wall/0/description_2d.limiter.unit.'
        real(dp), allocatable :: r(:), z(:)
        type(wall_t) :: new
        integer :: k
        message = ''
        if (.not. allocated(self%walls)) allocate (self%walls(0))
        do k = 1, extent(file, u//'outline.r', 2)
            call vector(file, u//'outline.r', [1, k], r)
            call vector(file, u//'outline.z', [1, k], z)
            if (.not. (allocated(r) .and. allocated(z))) cycle
            new = wall_t(format='polygon')
            new%name = words(file, u//'name', [1, k])
            if (new%name == '') new%name = 'limiter_'//integer_text(k)
            new%outline = transpose(reshape([r, z], [size(r), 2]))
            self%walls = [self%walls, new]
        end do
    end subroutine read_wall

    subroutine read_meshes(file, self, message)
        !! Triangles of the surfaces in description_ggd, with Cartesian or cylindrical corners
        type(h5_reader_t), intent(inout) :: file
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = '/wall/0/description_ggd.grid_ggd.', o = g//'space.objects_per_dimension.object'
        type(fortio_status_t) :: status
        type(wall_t) :: new
        integer(int64), allocatable :: dims(:), corner(:)
        real(dp), allocatable :: geometry(:), nodes(:), shapes(:)
        real(dp) :: x(3)
        integer :: k, i, j, c, node, points, faces, kinds(3)
        message = ''
        if (.not. (file%exists(o//'.geometry') .and. file%exists(o//'.nodes'))) return
        call file%shape(o//'.geometry', dims, status)
        call file%read(o//'.geometry', geometry, status)
        call file%shape(o//'.nodes', corner, status)
        call file%read(o//'.nodes', nodes, status)
        ! description, time, space, dimension of the objects, object, number
        if (.not. status%ok() .or. size(dims) /= 6 .or. size(corner) /= 6) then
            message = 'wall: the grid of description_ggd cannot be read'
            return
        end if
        if (file%exists(o//':shape')) call file%read(o//':shape', shapes, status)
        do k = 1, int(dims(1))
            points = int(dims(5)); faces = int(dims(5))
            if (allocated(shapes)) then
                points = nint(shapes(int((k - 1)*product(dims(2:4))) + 1))
                faces = nint(shapes(int((k - 1)*product(dims(2:4))) + 3))
            end if
            new = wall_t(format='stl')
            new%name = words(file, g//'identifier.name', [k, 1])
            if (new%name == '') new%name = 'mesh_'//integer_text(k)
            kinds = [(nint(scalar(file, g//'space.coordinates_type.index', [k, 1, 1, c], real(c, dp))), c=1, 3)]
            if (dims(4) < 3 .or. dims(6) < 3 .or. faces == 0) then
                call bundle_note(self, 'wall '//trim(new%name)//' has no faces and is left out')
                cycle
            else if (.not. (all(kinds == [1, 2, 3]) .or. all(kinds == [4, 5, 3]))) then
                message = 'wall '//trim(new%name)//': coordinates are neither x, y, z nor R, phi, Z'
                return
            end if
            allocate (new%mesh(3, 3, faces))
            do i = 1, faces
                associate (at => (((k - 1)*dims(2)*dims(3) + 0)*dims(4) + 2)*corner(5) + i - 1)
                    if (corner(6) > 3) then
                        if (nodes(at*corner(6) + 4) > 0) then
                            message = 'wall '//trim(new%name)//' has faces that are no triangles'
                            return
                        end if
                    end if
                    do j = 1, 3
                        node = nint(nodes(at*corner(6) + j))
                        if (node < 1 .or. node > points) then
                            message = 'wall '//trim(new%name)//': a triangle names a point that does not exist'
                            return
                        end if
                        associate (from => ((k - 1)*dims(2)*dims(3)*dims(4)*dims(5) + node - 1)*dims(6))
                            x = geometry(from + 1:from + 3)
                        end associate
                        if (kinds(1) == 4) x(:2) = x(1)*[cos(x(2)), sin(x(2))]
                        new%mesh(:, j, i) = x
                    end do
                end associate
            end do
            new%triangles = faces
            do c = 1, 3
                new%box(c, :) = [minval(new%mesh(c, :, :)), maxval(new%mesh(c, :, :))]
            end do
            self%walls = [self%walls, new]
        end do
    end subroutine read_meshes

    subroutine read_coils(file, time, self, message)
        !! Filaments of straight lines. Each conductor is a coil with the current times the turns
        type(h5_reader_t), intent(inout) :: file
        real(dp), intent(in), optional :: time
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = '/coils_non_axisymmetric/0/', c = g//'coil.', e = c//'conductor.elements.'
        real(dp), allocatable :: kinds(:), r(:), phi(:), z(:), points(:, :), current(:)
        character(coil_name_len), allocatable :: names(:)
        character(coil_name_len) :: name
        integer, allocatable :: numbers_(:)
        real(dp) :: unused
        integer :: t, k, j, n, status
        call slice(file, g, time, t, unused, message)
        if (message /= '') return
        allocate (points(3, 0), current(0), numbers_(0), names(0))
        do k = 1, extent(file, e//'start_points.r', 1)
            do j = 1, extent(file, e//'start_points.r', 2)
                call vector(file, e//'types', [k, j], kinds)
                call vector(file, e//'start_points.r', [k, j], r)
                call vector(file, e//'start_points.phi', [k, j], phi)
                call vector(file, e//'start_points.z', [k, j], z)
                if (.not. (allocated(r) .and. allocated(phi) .and. allocated(z))) cycle
                n = size(r)
                if (allocated(kinds)) then
                    if (any(nint(kinds(:min(n, size(kinds)))) /= 1)) then
                        message = 'coil '//integer_text(k)//' of coils_non_axisymmetric has elements that are no '// &
                            'straight lines'
                        return
                    end if
                end if
                if (size(phi) /= n .or. size(z) /= n .or. n < 3) then
                    message = 'coil '//integer_text(k)//' of coils_non_axisymmetric has no closed line of points'
                    return
                end if
                points = reshape([points, transpose(reshape([r*cos(phi), r*sin(phi), z], [n, 3]))], &
                    [3, size(points, 2) + n])
                numbers_ = [numbers_, n]
                name = words(file, c//'name', [k])
                if (name == '') name = 'coil_'//integer_text(k)
                names = [names, name]
                current = [current, scalar(file, c//'current.data', [k, t], 0.0_dp)*scalar(file, c//'turns', [k], 1.0_dp)]
            end do
        end do
        if (size(numbers_) == 0) then
            call bundle_note(self, 'coils_non_axisymmetric holds no lines and is left out')
            return
        end if
        call coil_set_from_polylines(self%coil_set, numbers_, points, names, status)
        if (status /= 0) then
            message = 'the lines of coils_non_axisymmetric are no coils'
            return
        end if
        self%ampere_turns = current
    end subroutine read_coils

    ! ------------------------------------------------------------------ writing

    subroutine imas_write(path, self, message)
        !! Version 4 of the dictionary. What it has no place for is added to the notes.
        character(*), intent(in) :: path
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        type(output_t) :: out
        message = ''
        call out%file%create(path, out%status)
        if (.not. out%status%ok()) then
            message = 'cannot write '//path
            return
        end if
        call out%file%attribute('/', 'Conventions', 'IMAS', out%status)
        call out%file%attribute('/', 'data_dictionary_version', dictionary, out%status)
        if (allocated(self%gfile)) call write_equilibrium(out, self)
        if (allocated(self%wout)) then
            call write_surfaces(out, self, message)
            if (self%rho_boundary < 1) call bundle_note(self, 'the radii of the exported surfaces end with 1 '// &
                'at the boundary of the wout file, those of the profiles at the edge of the plasma')
        end if
        if (allocated(self%rho)) call write_profiles(out, self)
        if (size(self%sources) > 0) call write_sources(out, self)
        if (size(self%beams) > 0) call write_beams(out, self)
        if (size(self%launchers) > 0) call write_launchers(out, self)
        if (size(self%antennas) > 0) call write_antennas(out, self)
        if (size(self%walls) > 0) call write_wall(out, self)
        if (allocated(self%ampere_turns)) call write_coils(out, self)
        if (out%status%ok()) call out%file%close(out%status)
        if (message /= '') return
        if (.not. out%status%ok()) message = path//': '//trim(out%status%message)
    end subroutine imas_write

    subroutine begin(out, name, self)
        type(output_t), intent(inout) :: out
        character(*), intent(in) :: name
        type(bundle_t), intent(in) :: self
        out%used = 0
        call out%file%create_group('/'//name, out%status)
        out%group = '/'//name//'/0/'
        call out%file%create_group('/'//name//'/0', out%status)
        call dimension(out, 'time', 1)
        call numbers(out, 'time', 's', [self%time], [character(4) :: 'time'])
        call integers(out, 'ids_properties.homogeneous_time', '', [1], [character(1) ::])
        if (self%title /= '') call texts(out, 'ids_properties.comment', [self%title], [character(1) ::])
        call texts(out, 'code.name', [character(5) :: 'MILCA'], [character(1) ::])
    end subroutine begin

    subroutine dimension(out, name, length)
        type(output_t), intent(inout) :: out
        character(*), intent(in) :: name
        integer, intent(in) :: length
        out%used = out%used + 1
        out%names(out%used) = name; out%lengths(out%used) = length
        ! time has values and becomes a coordinate with them
        if (name /= 'time') call out%file%dimension(out%group//name, int(length, int64), out%status)
    end subroutine dimension

    subroutine structure(out, name)
        !! An array of structures is announced by a variable without values
        type(output_t), intent(inout) :: out
        character(*), intent(in) :: name
        call out%file%placeholder(out%group//name, out%status)
    end subroutine structure

    subroutine scales(out, name, dims)
        type(output_t), intent(inout) :: out
        character(*), intent(in) :: name, dims(:)
        type(string_t), allocatable :: list(:)
        integer :: k
        if (size(dims) == 0) return
        allocate (list(size(dims)))
        do k = 1, size(dims)
            list(k) = string(out%group//trim(dims(k)))
        end do
        if (name == 'time') then
            call out%file%coordinate(out%group//name, out%status)
        else
            call out%file%attach_scales(out%group//name, list, out%status)
        end if
    end subroutine scales

    function lengths(out, dims) result(n)
        type(output_t), intent(in) :: out
        character(*), intent(in) :: dims(:)
        integer(int64) :: n(size(dims))
        integer :: k
        do k = 1, size(dims)
            n(k) = out%lengths(findloc(out%names == dims(k), .true., 1))
        end do
    end function lengths

    subroutine numbers(out, name, unit, values, dims, there, used)
        !! there: for which leading indices values are given, used: how many of them along the last
        !! dimension. The rest becomes missing.
        type(output_t), intent(inout) :: out
        character(*), intent(in) :: name, unit
        real(dp), intent(in) :: values(:)
        character(*), intent(in) :: dims(:)
        logical, intent(in), optional :: there(:)
        integer, intent(in), optional :: used(:)
        real(dp), allocatable :: filled(:)
        integer, allocatable :: length(:)
        integer :: k, n
        filled = values
        if (present(used)) then
            n = size(values)/size(used)
            do k = 1, size(used)
                filled((k - 1)*n + used(k) + 1:k*n) = fill
            end do
        end if
        if (present(there)) then
            if (.not. any(there)) return
            n = size(values)/size(there)
            do k = 1, size(there)
                if (.not. there(k)) filled((k - 1)*n + 1:k*n) = fill
            end do
        end if
        ! gfortran 12 takes the constant [integer(int64) ::] of a scalar for an absent argument
        call out%file%write(out%group//name, filled, out%status, dims=shape_of(size(values)))
        call out%file%attribute(out%group//name, '_FillValue', [fill], out%status)
        if (unit /= '') call out%file%attribute(out%group//name, 'units', unit, out%status)
        call scales(out, name, dims)
        if (present(used)) then
            if (any(used < n)) call sparse(out, name, used, dims(:size(dims) - 1))
        end if
        if (.not. present(there)) return
        if (all(there)) return
        if (size(there) == size(values)) then
            call out%file%attribute(out%group//name, 'sparse', 'Sparse data, missing data is filled '// &
                'with _FillValue', out%status)
            return
        end if
        length = merge(n, 0, there)
        call sparse(out, name, length, dims(:size(dims) - 1))
    contains
        function shape_of(total) result(n)
            integer, intent(in) :: total
            integer(int64) :: n(size(dims))
            n = lengths(out, dims)
            if (product(n) /= total) call out%status%set(1, name//': wrong number of values')
        end function shape_of
    end subroutine numbers

    subroutine sparse(out, name, used, dims)
        !! Number of values, or of structures, for each index of the dimensions before the last one
        type(output_t), intent(inout) :: out
        character(*), intent(in) :: name, dims(:)
        integer, intent(in) :: used(:)
        integer :: k
        call out%file%attribute(out%group//name, 'sparse', 'Sparse data, data shapes are stored in '// &
            name//':shape', out%status)
        call out%file%write(out%group//name//':shape', used, out%status, dims=[lengths(out, dims), 1_int64])
        call out%file%attach_scales(out%group//name//':shape', [(string(out%group//trim(dims(k))), &
            k=1, size(dims)), string(out%group//'1D')], out%status)
    end subroutine sparse

    pure subroutine lay(y, values, there)
        real(dp), allocatable, intent(in) :: y(:)
        real(dp), intent(inout) :: values(:)
        logical, intent(out) :: there
        there = allocated(y)
        if (there) values = y
    end subroutine lay

    subroutine integers(out, name, unit, values, dims, used)
        type(output_t), intent(inout) :: out
        character(*), intent(in) :: name, unit
        integer, intent(in) :: values(:)
        character(*), intent(in) :: dims(:)
        integer, intent(in), optional :: used(:)
        call out%file%write(out%group//name, values, out%status, dims=lengths(out, dims))
        call out%file%attribute(out%group//name, '_FillValue', [fill_integer], out%status)
        if (unit /= '') call out%file%attribute(out%group//name, 'units', unit, out%status)
        call scales(out, name, dims)
        if (present(used)) then
            if (any(used < size(values)/size(used))) call sparse(out, name, used, dims(:size(dims) - 1))
        end if
    end subroutine integers

    subroutine texts(out, name, values, dims)
        type(output_t), intent(inout) :: out
        character(*), intent(in) :: name, values(:), dims(:)
        type(string_t), allocatable :: list(:) ! gfortran 12 fails on an automatic array
        integer :: k
        allocate (list(size(values)))
        do k = 1, size(values)
            list(k) = string(trim(values(k)))
        end do
        call out%file%write(out%group//name, list, out%status, dims=lengths(out, dims))
        call scales(out, name, dims)
    end subroutine texts

    subroutine write_equilibrium(out, self)
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        character(*), parameter :: s = 'time_slice.'
        character(40), parameter :: t(1) = ['time']
        character(40) :: line(2), plane(4), corner(2), side(3)
        type(gfile_t) :: g
        real(dp), allocatable :: psi(:)
        integer :: k, n, i
        g = self%gfile
        call gfile_convert(g, convention)
        n = size(g%f)
        call begin(out, 'equilibrium', self)
        call dimension(out, s//'profiles_1d.psi:i', n)
        call dimension(out, s//'boundary.outline.r:i', size(g%boundary, 2))
        call dimension(out, s//'profiles_2d:i', 1)
        call dimension(out, s//'profiles_2d.grid.dim1:i', size(g%psi, 1))
        call dimension(out, s//'profiles_2d.grid.dim2:i', size(g%psi, 2))
        line = [character(40) :: 'time', s//'profiles_1d.psi:i']
        corner = [character(40) :: 'time', s//'boundary.outline.r:i']
        plane = [character(40) :: 'time', s//'profiles_2d:i', s//'profiles_2d.grid.dim1:i', &
            s//'profiles_2d.grid.dim2:i']
        call structure(out, 'time_slice'); call structure(out, s//'profiles_2d')
        call numbers(out, 'vacuum_toroidal_field.r0', 'm', [g%r_centre], [character(1) ::])
        call numbers(out, 'vacuum_toroidal_field.b0', 'T', [g%b_centre], t)
        call numbers(out, s//'global_quantities.ip', 'A', [g%current], t)
        call numbers(out, s//'global_quantities.psi_axis', 'Wb', [g%psi_axis], t)
        call numbers(out, s//'global_quantities.psi_boundary', 'Wb', [g%psi_edge], t)
        call numbers(out, s//'global_quantities.magnetic_axis.r', 'm', [g%axis(1)], t)
        call numbers(out, s//'global_quantities.magnetic_axis.z', 'm', [g%axis(2)], t)
        psi = [(g%psi_axis + (k - 1)*(g%psi_edge - g%psi_axis)/(n - 1), k=1, n)]
        call numbers(out, s//'profiles_1d.psi', 'Wb', psi, line)
        call numbers(out, s//'profiles_1d.f', 'T.m', g%f, line)
        call numbers(out, s//'profiles_1d.pressure', 'Pa', g%p, line)
        call numbers(out, s//'profiles_1d.f_df_dpsi', 'T^2.m^2.Wb^-1', g%ff, line)
        call numbers(out, s//'profiles_1d.dpressure_dpsi', 'Pa.Wb^-1', g%pp, line)
        call numbers(out, s//'profiles_1d.q', '1', g%q, line)
        call numbers(out, s//'boundary.outline.r', 'm', g%boundary(1, :), corner)
        call numbers(out, s//'boundary.outline.z', 'm', g%boundary(2, :), corner)
        call integers(out, s//'profiles_2d.grid_type.index', '', [1], plane(:2))
        side = plane(:3)
        call numbers(out, s//'profiles_2d.grid.dim1', 'mixed', [(g%r_min + (i - 1)*(g%r_max &
            - g%r_min)/(size(g%psi, 1) - 1), i=1, size(g%psi, 1))], side)
        side(3) = plane(4)
        call numbers(out, s//'profiles_2d.grid.dim2', 'mixed', [(g%z_min + (i - 1)*(g%z_max &
            - g%z_min)/(size(g%psi, 2) - 1), i=1, size(g%psi, 2))], side)
        call numbers(out, s//'profiles_2d.psi', 'Wb', reshape(transpose(g%psi), [size(g%psi)]), plane)
    end subroutine write_equilibrium

    subroutine write_profiles(out, self)
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        character(*), parameter :: p = 'profiles_1d.'
        character(40) :: line(2), ions(3), element(3)
        integer :: k, n
        n = size(self%ions)
        call begin(out, 'core_profiles', self)
        call dimension(out, p//'grid.rho_tor_norm:i', size(self%rho))
        line = [character(40) :: 'time', p//'grid.rho_tor_norm:i']
        call structure(out, 'profiles_1d')
        call numbers(out, p//'grid.rho_tor_norm', '1', self%rho, line)
        call optional_line('electrons.density_thermal', 'm^-3', self%density)
        call optional_line('electrons.density', 'm^-3', self%density)
        call optional_line('electrons.temperature', 'eV', self%temperature)
        call optional_line('electrons.density_error_upper', 'm^-3', self%density_error)
        call optional_line('electrons.temperature_error_upper', 'eV', self%temperature_error)
        call optional_line('zeff', '1', self%zeff)
        call optional_line('phi_potential', 'V', self%potential)
        if (n == 0) return
        call dimension(out, p//'ion:i', n); call dimension(out, p//'ion.element:i', 1); call dimension(out, '1D', 1)
        ions = [character(40) :: 'time', p//'ion:i', p//'grid.rho_tor_norm:i']
        element = [character(40) :: 'time', p//'ion:i', p//'ion.element:i']
        call structure(out, p//'ion'); call structure(out, p//'ion.element')
        call texts(out, p//'ion.name', self%ions%name, ions(:2))
        call numbers(out, p//'ion.element.a', 'u', self%ions%a, element)
        call integers(out, p//'ion.element.z_n', 'e', nint(self%ions%z), element)
        call each('density_thermal', 'm^-3', 1); call each('density_fast', 'm^-3', 2)
        call each('temperature', 'eV', 3); call each('z_ion_1d', '1', 4)
        call each('rotation_frequency_tor', 'rad.s^-1', 5)
        call each('density_error_upper', 'm^-3', 6); call each('temperature_error_upper', 'eV', 7)
        call each('density', 'm^-3', 8)
    contains
        subroutine optional_line(name, unit, values)
            character(*), intent(in) :: name, unit
            real(dp), allocatable, intent(in) :: values(:)
            if (allocated(values)) call numbers(out, p//name, unit, values, line)
        end subroutine optional_line

        subroutine each(name, unit, which)
            character(*), intent(in) :: name, unit
            integer, intent(in) :: which
            real(dp) :: values(size(self%rho), n)
            logical :: there(n)
            values = 0; there = .false.
            do k = 1, n
                associate (o => self%ions(k))
                    select case (which)
                    case (1); call lay(o%density, values(:, k), there(k))
                    case (2); call lay(o%fast, values(:, k), there(k))
                    case (3); call lay(o%temperature, values(:, k), there(k))
                    case (4); call lay(o%charge, values(:, k), there(k))
                    case (5); call lay(o%rotation, values(:, k), there(k))
                    case (6); call lay(o%density_error, values(:, k), there(k))
                    case (7); call lay(o%temperature_error, values(:, k), there(k))
                    case (8)
                        call lay(o%density, values(:, k), there(k))
                        if (allocated(o%fast)) values(:, k) = values(:, k) + o%fast
                    end select
                end associate
            end do
            call numbers(out, p//'ion.'//name, unit, reshape(values, [size(values)]), ions, there)
        end subroutine each
    end subroutine write_profiles

    subroutine write_sources(out, self)
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        character(*), parameter :: p = 'source.profiles_1d.'
        character(50) :: dims(3)
        integer :: k, n, at(size(self%sources))
        n = size(self%sources)
        call begin(out, 'core_sources', self)
        call dimension(out, 'source:i', n); call dimension(out, '1D', 1)
        call dimension(out, p//'grid.rho_tor_norm:i', size(self%rho))
        dims = [character(50) :: 'source:i', 'time', p//'grid.rho_tor_norm:i']
        call structure(out, 'source'); call structure(out, 'source.profiles_1d')
        do k = 1, n
            at(k) = findloc(identifiers == self%sources(k)%name, .true., 1)
            if (at(k) > 0) at(k) = indices(at(k))
        end do
        call integers(out, 'source.identifier.index', '', at, dims(:1))
        call texts(out, 'source.identifier.name', self%sources%name, dims(:1))
        call numbers(out, p//'grid.rho_tor_norm', '1', reshape(spread(self%rho, 2, n), &
            [size(self%rho)*n]), dims)
        call each('electrons.energy', 'W.m^-3', 1); call each('total_ion_energy', 'W.m^-3', 2)
        call each('j_parallel', 'A.m^-2', 3); call each('electrons.particles', 'm^-3.s^-1', 4)
    contains
        subroutine each(name, unit, which)
            character(*), intent(in) :: name, unit
            integer, intent(in) :: which
            real(dp) :: values(size(self%rho), n)
            logical :: there(n)
            values = 0; there = .false.
            do k = 1, n
                associate (o => self%sources(k))
                    select case (which)
                    case (1); call lay(o%electrons, values(:, k), there(k))
                    case (2); call lay(o%ions, values(:, k), there(k))
                    case (3); call lay(o%current, values(:, k), there(k))
                    case (4); call lay(o%particles, values(:, k), there(k))
                    end select
                end associate
            end do
            call numbers(out, p//name, unit, reshape(values, [size(values)]), dims, there)
        end subroutine each

    end subroutine write_sources

    subroutine write_beams(out, self)
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        character(40) :: u(2), t(2), share(3)
        real(dp) :: shares(3, size(self%beams))
        integer :: k
        call begin(out, 'nbi', self)
        call dimension(out, 'unit:i', size(self%beams)); call dimension(out, 'unit.beamlets_group:i', 1)
        call dimension(out, 'unit.beam_power_fraction.data:i', 3)
        u = [character(40) :: 'unit:i', 'unit.beamlets_group:i']
        t = [character(40) :: 'unit:i', 'time']
        share = [character(40) :: 'unit:i', 'unit.beam_power_fraction.data:i', 'time']
        call structure(out, 'unit'); call structure(out, 'unit.beamlets_group')
        do k = 1, size(self%beams)
            shares(:, k) = self%beams(k)%shares
        end do
        associate (b => self%beams)
            call texts(out, 'unit.name', b%name, u(:1))
            call numbers(out, 'unit.species.a', 'u', b%a, u(:1))
            call integers(out, 'unit.species.z_n', 'e', nint(b%z), u(:1))
            call numbers(out, 'unit.power_launched.data', 'W', b%power, t)
            call numbers(out, 'unit.power_launched.data_error_upper', 'W', b%power*b%power_error, t)
            call numbers(out, 'unit.energy.data', 'eV', b%energy, t)
            call numbers(out, 'unit.energy.data_error_upper', 'eV', b%energy*b%energy_error, t)
            call numbers(out, 'unit.beam_power_fraction.data', '1', reshape(shares, [size(shares)]), &
                share)
            call numbers(out, 'unit.beamlets_group.position.r', 'm', positions(1), u)
            call numbers(out, 'unit.beamlets_group.position.phi', 'rad', positions(2), u)
            call numbers(out, 'unit.beamlets_group.position.z', 'm', positions(3), u)
            call integers(out, 'unit.beamlets_group.direction', '', &
                merge(-1, 1, b%toroidal_angle < 0), u)
            call numbers(out, 'unit.beamlets_group.tangency_radius', 'm', &
                positions(1)*abs(sin(b%toroidal_angle)), u)
            call numbers(out, 'unit.beamlets_group.angle', 'rad', b%poloidal_angle, u)
            call numbers(out, 'unit.beamlets_group.width_horizontal', 'm', 2*b%radius, u)
            call numbers(out, 'unit.beamlets_group.width_vertical', 'm', 2*b%radius, u)
            call numbers(out, 'unit.beamlets_group.focus.focal_length_horizontal', 'm', b%focus, u)
            call numbers(out, 'unit.beamlets_group.focus.focal_length_vertical', 'm', b%focus, u)
        end associate
    contains
        function positions(i) result(x)
            integer, intent(in) :: i
            real(dp) :: x(size(self%beams))
            integer :: j
            x = [(self%beams(j)%position(i), j=1, size(self%beams))]
        end function positions
    end subroutine write_beams

    subroutine write_launchers(out, self)
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        character(40) :: t(2), size_(3), curve(3)
        real(dp), dimension(size(self%launchers)) :: p, a, curvature
        integer :: j
        call begin(out, 'ec_launchers', self)
        call dimension(out, 'beam:i', size(self%launchers))
        call dimension(out, 'beam.spot.size:i', 2); call dimension(out, 'beam.phase.curvature:i', 2)
        t = [character(40) :: 'beam:i', 'time']
        size_ = [character(40) :: 'beam:i', 'beam.spot.size:i', 'time']
        curve = [character(40) :: 'beam:i', 'beam.phase.curvature:i', 'time']
        call structure(out, 'beam')
        associate (b => self%launchers)
            p = b%poloidal_angle; a = b%toroidal_angle
            curvature = 0
            where (abs(b%focus) > 0) curvature = -1/b%focus
            call texts(out, 'beam.name', b%name, t(:1))
            call numbers(out, 'beam.power_launched.data', 'W', b%power, t)
            call numbers(out, 'beam.power_launched.data_error_upper', 'W', b%power*b%power_error, t)
            call numbers(out, 'beam.frequency.data', 'Hz', b%frequency, t)
            call numbers(out, 'beam.polarization.o_mode_fraction', '1', &
                merge(1.0_dp, 0.0_dp, b%mode == 'O'), t)
            call numbers(out, 'beam.launching_position.r', 'm', [(b(j)%position(1), j=1, size(b))], t)
            call numbers(out, 'beam.launching_position.phi', 'rad', [(b(j)%position(2), j=1, size(b))], t)
            call numbers(out, 'beam.launching_position.z', 'm', [(b(j)%position(3), j=1, size(b))], t)
            call numbers(out, 'beam.steering_angle_pol', 'rad', atan2(-sin(p), cos(p)*cos(a)), t)
            call numbers(out, 'beam.steering_angle_tor', 'rad', asin(cos(p)*sin(a)), t)
            call numbers(out, 'beam.steering_angle_pol_error_upper', 'rad', b%angle_error, t)
            call numbers(out, 'beam.steering_angle_tor_error_upper', 'rad', b%angle_error, t)
            call numbers(out, 'beam.spot.size', 'm', [(b(j)%radius, b(j)%radius, j=1, size(b))], size_)
            call numbers(out, 'beam.phase.curvature', 'm^-1', [(curvature(j), curvature(j), &
                j=1, size(b))], curve)
            call numbers(out, 'beam.time', 's', spread(self%time, 1, size(b)), t)
        end associate
    end subroutine write_launchers

    subroutine write_antennas(out, self)
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        character(10), parameter :: t(2) = [character(10) :: 'antenna:i', 'time']
        call begin(out, 'ic_antennas', self)
        call dimension(out, 'antenna:i', size(self%antennas))
        call structure(out, 'antenna')
        associate (a => self%antennas)
            call texts(out, 'antenna.name', a%name, t(:1))
            call numbers(out, 'antenna.power_launched.data', 'W', a%power, t)
            call numbers(out, 'antenna.power_launched.data_error_upper', 'W', a%power*a%power_error, t)
            call numbers(out, 'antenna.frequency.data', 'Hz', a%frequency, t)
        end associate
    end subroutine write_antennas

    subroutine write_wall(out, self)
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        integer, allocatable :: flat(:), solid(:)
        integer :: k
        flat = pack([(k, k=1, size(self%walls))], [(allocated(self%walls(k)%outline), k=1, size(self%walls))])
        solid = pack([(k, k=1, size(self%walls))], [(allocated(self%walls(k)%mesh), k=1, size(self%walls))])
        call begin(out, 'wall', self)
        call dimension(out, '1D', 1)
        if (size(flat) > 0) call write_limiters(out, self%walls(flat))
        if (size(solid) > 0) call write_meshes(out, self%walls(solid), self%time)
    end subroutine write_wall

    subroutine write_limiters(out, walls)
        !! Limiters are static. All of them in one array of the largest length
        type(output_t), intent(inout) :: out
        type(wall_t), intent(in) :: walls(:)
        character(*), parameter :: d = 'description_2d', u = d//'.limiter.unit'
        character(50) :: dims(3)
        real(dp), allocatable :: r(:, :), z(:, :)
        character(32), allocatable :: names(:)
        integer, allocatable :: n(:)
        integer :: k
        n = [(size(walls(k)%outline, 2), k=1, size(walls))]
        allocate (r(maxval(n), size(n)), z(maxval(n), size(n)), source=fill)
        names = walls%name
        do k = 1, size(n)
            r(:n(k), k) = walls(k)%outline(1, :)
            z(:n(k), k) = walls(k)%outline(2, :)
        end do
        call dimension(out, d//':i', 1); call dimension(out, u//':i', size(n))
        call dimension(out, u//'.outline.r:i', maxval(n))
        dims = [character(50) :: d//':i', u//':i', u//'.outline.r:i']
        call structure(out, d); call structure(out, u)
        call integers(out, d//'.limiter.type.index', '', [0], dims(:1))
        call texts(out, u//'.name', names, dims(:2))
        call numbers(out, u//'.outline.r', 'm', reshape(r, [size(r)]), dims, used=n)
        call numbers(out, u//'.outline.z', 'm', reshape(z, [size(z)]), dims, used=n)
    end subroutine write_limiters

    subroutine write_meshes(out, walls, time)
        !! Each mesh is a grid of its own with points (dimension 1 of the dictionary) and triangles
        !! (dimension 3). A point belongs to one triangle, as in the STL format, which does not say
        !! which triangles are neighbours
        type(output_t), intent(inout) :: out
        type(wall_t), intent(in) :: walls(:)
        real(dp), intent(in) :: time
        character(*), parameter :: d = 'description_ggd', g = d//'.grid_ggd', s = g//'.space', &
            p = s//'.objects_per_dimension', o = p//'.object'
        character(90) :: dims(6)
        real(dp), allocatable :: corners(:, :, :, :)
        integer, allocatable :: nodes(:, :, :, :), objects(:, :), coordinates(:, :), three(:, :, :)
        character(32), allocatable :: names(:)
        integer :: k, j, i, n, most
        n = size(walls); most = 3*maxval(walls%triangles)
        names = walls%name
        allocate (corners(3, most, 3, n), source=fill)
        allocate (nodes(3, most, 3, n), source=fill_integer)
        allocate (objects(3, n), three(most, 3, n), source=0)
        coordinates = spread([1, 2, 3], 2, n)
        do k = 1, n
            associate (m => walls(k)%triangles)
                objects([1, 3], k) = [3*m, m]
                corners(:, :3*m, 1, k) = reshape(walls(k)%mesh, [3, 3*m])
                nodes(:, :m, 3, k) = reshape([(i, i=1, 3*m)], [3, m])
                three(:3*m, 1, k) = 3
            end associate
        end do
        dims = [character(90) :: d//':i', 'time', s//':i', p//':i', o//':i', s//'.coordinates_type:i']
        call dimension(out, d//':i', n); call dimension(out, s//':i', 1); call dimension(out, p//':i', 3)
        call dimension(out, o//':i', most); call dimension(out, o//'.geometry:i', 3)
        call dimension(out, o//'.nodes:i', 3); call dimension(out, s//'.coordinates_type:i', 3)
        call dimension(out, g//'.grid_subset:i', 1)
        call structure(out, d); call structure(out, g); call structure(out, s)
        call structure(out, s//'.coordinates_type'); call structure(out, p); call structure(out, o)
        call structure(out, g//'.grid_subset')
        call sparse(out, o, [objects], dims(:4))
        call numbers(out, g//'.time', 's', spread(time, 1, n), dims(:2))
        call texts(out, g//'.identifier.name', names, dims(:2))
        call integers(out, g//'.identifier.index', '', spread(0, 1, n), dims(:2))
        call integers(out, s//'.geometry_type.index', '', spread(0, 1, n), dims(:3))
        call integers(out, s//'.coordinates_type.index', '', [coordinates], dims([1, 2, 3, 6]))
        dims(6) = o//'.geometry:i'
        call numbers(out, o//'.geometry', 'mixed', [corners], dims, used=[three])
        three = 0
        do j = 1, n
            three(:walls(j)%triangles, 3, j) = 3
        end do
        dims(6) = o//'.nodes:i'
        call integers(out, o//'.nodes', '', [nodes], dims, used=[three])
        dims(3) = g//'.grid_subset:i'
        ! All faces, number 5 of the identifiers of subsets
        call texts(out, g//'.grid_subset.identifier.name', spread('faces', 1, n), dims(:3))
        call integers(out, g//'.grid_subset.identifier.index', '', spread(5, 1, n), dims(:3))
        call integers(out, g//'.grid_subset.dimension', '', spread(3, 1, n), dims(:3))
    end subroutine write_meshes

    subroutine write_coils(out, self)
        !! Every closed line is a coil of one turn with one conductor of straight lines
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        character(*), parameter :: e = 'coil.conductor.elements.'
        character(40) :: dims(3), t(2)
        real(dp), allocatable :: from(:, :, :), to(:, :, :)
        integer, allocatable :: kinds(:, :), n(:)
        character(32), allocatable :: names(:)
        integer :: k, j, c
        associate (s => self%coil_set)
            n = s%first(2:s%ncoil + 1) - s%first(:s%ncoil)
            c = s%ncoil
            allocate (from(maxval(n), c, 3), to(maxval(n), c, 3), source=fill)
            allocate (kinds(maxval(n), c), source=fill_integer)
            do k = 1, c
                kinds(:n(k), k) = 1
                do j = 1, n(k)
                    from(j, k, :) = cylindrical(s%a(:, s%first(k) + j - 1))
                end do
                to(:n(k), k, :) = cshift(from(:n(k), k, :), 1, 1)
            end do
            names = s%name
            do k = 1, c
                if (names(k) == '') names(k) = 'coil_'//integer_text(k)
            end do
        end associate
        call begin(out, 'coils_non_axisymmetric', self)
        call dimension(out, 'coil:i', c); call dimension(out, 'coil.conductor:i', 1)
        call dimension(out, e//'types:i', maxval(n)); call dimension(out, '1D', 1)
        dims = [character(40) :: 'coil:i', 'coil.conductor:i', e//'types:i']
        t = [character(40) :: 'coil:i', 'time']
        call structure(out, 'coil'); call structure(out, 'coil.conductor')
        call texts(out, 'coil.name', names, t(:1))
        call numbers(out, 'coil.turns', '1', spread(1.0_dp, 1, c), t(:1))
        call numbers(out, 'coil.current.data', 'A', self%ampere_turns, t)
        call integers(out, e//'types', '', [kinds], dims, used=n)
        call points('start_points.', from); call points('end_points.', to)
    contains
        pure function cylindrical(x) result(y)
            real(dp), intent(in) :: x(3)
            real(dp) :: y(3)
            y = [hypot(x(1), x(2)), atan2(x(2), x(1)), x(3)]
        end function cylindrical

        subroutine points(name, x)
            character(*), intent(in) :: name
            real(dp), intent(in) :: x(:, :, :)
            call numbers(out, e//name//'r', 'm', [x(:, :, 1)], dims, used=n)
            call numbers(out, e//name//'phi', 'rad', [x(:, :, 2)], dims, used=n)
            call numbers(out, e//name//'z', 'm', [x(:, :, 3)], dims, used=n)
        end subroutine points
    end subroutine write_coils

    subroutine write_surfaces(out, self, message)
        !! Equilibrium of a wout file: position and field at the points of nested surfaces around the
        !! whole torus, hexahedra between them, and the profiles. The dictionary has no place for
        !! Fourier coefficients
        type(output_t), intent(inout) :: out
        type(bundle_t), intent(in) :: self
        character(:), allocatable, intent(out) :: message
        character(*), parameter :: g = 'grids_ggd.grid', s = g//'.space', p = s//'.objects_per_dimension', &
            o = p//'.object', a = 'time_slice.ggd.', f = 'time_slice.profiles_1d.'
        integer, parameter :: surfaces = 24, angles = 48, steps = 24 !! in each period
        real(dp), parameter :: pi = acos(-1.0_dp)
        class(flux_equilibrium_t), allocatable :: eq
        type(flux_point_t) :: point
        character(90) :: dims(6), line(2), d(4)
        real(dp), allocatable :: corners(:, :, :), field(:, :), psi(:), q(:), pressure(:), rho(:)
        integer, allocatable :: nodes(:, :, :), used(:, :)
        character(1024) :: reason
        real(dp) :: unit, b(3), theta, phi, sense, major
        integer :: nfp, status, i, j, k, n, points, cells, at, planes
        logical :: axisymmetric
        message = ''
        if (self%equilibrium(1:1) == '/') then
            call chart_file_read(trim(self%equilibrium), eq, nfp, unit, axisymmetric, status, reason)
        else
            call chart_file_read(trim(self%path)//trim(self%equilibrium), eq, nfp, unit, axisymmetric, status, reason)
        end if
        if (status /= 0) then
            message = '&equilibrium: '//trim(reason)
            return
        end if
        planes = nfp*steps
        points = surfaces*angles*planes; cells = (surfaces - 1)*angles*planes
        allocate (corners(3, points, 4), source=fill)
        allocate (nodes(8, points, 4), source=fill_integer)
        allocate (used(points, 4), source=0)
        allocate (field(points, 3))
        do k = 1, planes
            phi = 2*pi*(k - 1)/planes
            do j = 1, angles
                theta = 2*pi*(j - 1)/angles
                do i = 1, surfaces
                    call eq%evaluate(real(i, dp)/surfaces, theta, phi, point)
                    at = number_of(i, j, k)
                    b = unit*flux_field(point)
                    corners(:, at, 1) = [hypot(point%x(1), point%x(2)), phi, point%x(3)]
                    field(at, :) = [b(1)*cos(phi) + b(2)*sin(phi), b(2)*cos(phi) - b(1)*sin(phi), b(3)]
                    if (i == surfaces) cycle
                    nodes(:, number_of(i, j, k), 4) = [number_of(i, j, k), number_of(i + 1, j, k), &
                        number_of(i + 1, j + 1, k), number_of(i, j + 1, k), number_of(i, j, k + 1), &
                        number_of(i + 1, j, k + 1), number_of(i + 1, j + 1, k + 1), number_of(i, j + 1, k + 1)]
                end do
            end do
        end do
        nodes(:, :cells, 4) = reshape(pack(nodes(:, :, 4), nodes(:, :, 4) /= fill_integer), [8, cells])
        nodes(:, cells + 1:, 4) = fill_integer
        call begin(out, 'equilibrium', self)
        call structure(out, 'grids_ggd'); call structure(out, g); call structure(out, s)
        call structure(out, s//'.coordinates_type'); call structure(out, p); call structure(out, o)
        call structure(out, g//'.grid_subset')
        call dimension(out, '1D', 1); call dimension(out, g//':i', 1); call dimension(out, s//':i', 1)
        call dimension(out, p//':i', 4); call dimension(out, o//':i', points)
        call dimension(out, o//'.geometry:i', 3); call dimension(out, o//'.nodes:i', 8)
        call dimension(out, s//'.coordinates_type:i', 3); call dimension(out, g//'.grid_subset:i', 1)
        dims = [character(90) :: 'time', g//':i', s//':i', p//':i', o//':i', s//'.coordinates_type:i']
        call sparse(out, o, [points, 0, 0, cells], dims(:4))
        call numbers(out, 'grids_ggd.time', 's', [self%time], dims(:1))
        call integers(out, g//'.identifier.index', '', [0], dims(:2))
        call texts(out, g//'.identifier.name', ['flux surfaces'], dims(:2))
        call texts(out, g//'.identifier.description', ['surfaces run first, at equal steps of rho_tor_norm '// &
            'from 1/24 to 1, then the poloidal and the toroidal angle'], dims(:2))
        call integers(out, s//'.geometry_type.index', '', [0], dims(:3))
        call integers(out, s//'.coordinates_type.index', '', [4, 5, 3], dims([1, 2, 3, 6]))
        used(:, 1) = 3; dims(6) = o//'.geometry:i'
        call numbers(out, o//'.geometry', 'mixed', [corners], dims, used=[used])
        used(:, 1) = 0; used(:cells, 4) = 8; dims(6) = o//'.nodes:i'
        call integers(out, o//'.nodes', '', [nodes], dims, used=[used])
        dims(3) = g//'.grid_subset:i'
        call texts(out, g//'.grid_subset.identifier.name', ['nodes'], dims(:3))
        call integers(out, g//'.grid_subset.identifier.index', '', [1], dims(:3))
        call integers(out, g//'.grid_subset.dimension', '', [1], dims(:3))
        call structure(out, 'time_slice'); call structure(out, 'time_slice.ggd')
        call numbers(out, 'time_slice.time', 's', [self%time], dims(:1))
        call component('b_field_r', field(:, 1)); call component('b_field_phi', field(:, 2))
        call component('b_field_z', field(:, 3))
        ! q is positive if current and field have the same direction and psi falls with the distance
        ! from the axis of a positive current. The angle of VMEC turns as the sign of its Jacobian says
        call eq%evaluate(0.5_dp, 0.0_dp, 0.0_dp, point)
        sense = sign(1.0_dp, flux_jacobian(point))
        n = self%wout%ns
        rho = [(sqrt((k - 1.0_dp)/(n - 1)), k=1, n)]
        q = sense/self%wout%iotaf; pressure = self%wout%presf
        allocate (psi(n)); psi(1) = 0
        do k = 2, n
            psi(k) = psi(k - 1) - sense*self%wout%phiedge*(self%wout%iotaf(k) + self%wout%iotaf(k - 1))/(2*(n - 1))
        end do
        call dimension(out, f//'psi:i', n)
        line = [character(90) :: 'time', f//'psi:i']
        call numbers(out, f//'psi', 'Wb', psi, line)
        call numbers(out, f//'phi', 'Wb', self%wout%phiedge*rho**2, line)
        call numbers(out, f//'rho_tor_norm', '1', rho, line)
        call numbers(out, f//'q', '1', q, line)
        call numbers(out, f//'pressure', 'Pa', pressure, line)
        major = sum(corners(1, number_of(surfaces, 1, 1):points:surfaces, 1))/(angles*planes)
        call numbers(out, 'vacuum_toroidal_field.r0', 'm', [major], [character(1) ::])
        call numbers(out, 'vacuum_toroidal_field.b0', 'T', [self%wout_f/major], line(:1))
    contains
        pure integer function number_of(i, j, k) result(at)
            integer, intent(in) :: i, j, k
            at = i + surfaces*(modulo(j - 1, angles) + angles*modulo(k - 1, planes))
        end function number_of

        subroutine component(name, values)
            character(*), intent(in) :: name
            real(dp), intent(in) :: values(:)
            call structure(out, a//name)
            call out%file%attribute(out%group//a//name, 'units', 'T', out%status)
            call dimension(out, a//name//':i', 1); call dimension(out, a//name//'.values:i', size(values))
            d = [character(90) :: 'time', g//':i', a//name//':i', a//name//'.values:i']
            call integers(out, a//name//'.grid_index', '', [0], d(:3))
            call integers(out, a//name//'.grid_subset_index', '', [1], d(:3))
            call numbers(out, a//name//'.values', 'T', values, d)
        end subroutine component
    end subroutine write_surfaces
end module milca_bundle_imas
