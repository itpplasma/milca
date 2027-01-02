module milca_bundle
    !! Everything that defines one plasma: equilibrium, coils, walls, profiles, beams, launchers
    !! and antennas, in SI units with temperatures and energies in eV and angles in rad
    !! (docs/plasma-bundle.md). Reading, writing and the checks of the text form bundle.nml.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_gfile, only: gfile_t, gfile_read, gfile_check, gfile_radius, cocos_known, &
        cocos_signs
    use milca_vmec_state, only: vmec_state_t, vmec_state_read, vmec_state_eval
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, nf90_nowrite, nf90_noerr
    use milca_coils_3d, only: coil_set_t, coil_set_b_cart
    use milca_makegrid_circuits, only: makegrid_circuits_read
    implicit none
    private
    public :: bundle_t, ion_t, source_t, beam_t, launcher_t, antenna_t, wall_t
    public :: bundle_start, bundle_read, bundle_write, bundle_check, bundle_note, file_format, integer_text, &
        shared_grid, bundle_keep_parts

    !> Version of the text form. A reader refuses any other one
    integer, parameter, public :: bundle_version = 1
    integer, parameter :: most = 1001, many = 64
    real(dp), parameter :: unset = -huge(1.0_dp)

    type :: ion_t
        character(16) :: name = ''
        real(dp) :: a = 0, z = 0 !! mass number, charge of the nucleus
        !> At the nodes rho: mean charge, thermal and fast density [m^-3], temperature [eV],
        !! rotation frequency [rad/s] towards larger phi. Not allocated if not known
        real(dp), allocatable :: charge(:), density(:), fast(:), temperature(:), rotation(:)
        real(dp), allocatable :: density_error(:), temperature_error(:)
    end type ion_t
    type :: source_t
        !! Heating, current and particles given instead of calculated
        character(32) :: name = ''
        !> Power to electrons and ions [W/m^3], parallel current <j.B>/B0 [A/m^2], electrons
        !! [1/(m^3 s)], negative for losses
        real(dp), allocatable :: electrons(:), ions(:), current(:), particles(:)
    end type source_t
    type :: beam_t
        character(32) :: name = ''
        real(dp) :: a = 2, z = 1, energy = 0, power = 0 !! mass number, nucleus, full energy [eV], [W]
        real(dp) :: shares(3) = [1.0_dp, 0.0_dp, 0.0_dp] !! of the power at E, E/2 and E/3
        !> R [m], phi [rad], Z [m] of a point of the axis outside of the plasma. Direction [rad]:
        !! 0, 0 towards the axis of the torus, then to larger phi and upwards
        real(dp) :: position(3) = 0, toroidal_angle = 0, poloidal_angle = 0
        !> Radius at 1/e^2 of the central power density [m], distance of the focus [m], 0 parallel
        real(dp) :: radius = 0, focus = 0
        real(dp) :: energy_error = 0, power_error = 0
    end type beam_t
    type :: launcher_t
        !! Electron cyclotron waves
        character(32) :: name = ''
        character(1) :: mode = ''
        real(dp) :: frequency = 0, power = 0, position(3) = 0, toroidal_angle = 0
        real(dp) :: poloidal_angle = 0, radius = 0, focus = 0, power_error = 0, angle_error = 0
    end type launcher_t
    type :: antenna_t
        !! Ion cyclotron waves
        character(32) :: name = ''
        real(dp) :: frequency = 0, power = 0, power_error = 0
    end type antenna_t
    type :: wall_t
        character(32) :: name = ''
        character(1024) :: file = ''
        character(16) :: format = '' !! polygon or stl
        real(dp), allocatable :: outline(:, :) !! (2, corners) of a polygon, R and Z [m]
        real(dp) :: box(3, 2) = 0 !! smallest and largest x, y, z of a mesh [m]
        integer :: triangles = 0
        real(dp), allocatable :: mesh(:, :, :) !! (3, 3, triangles), corners of a mesh [m]
    end type wall_t

    type :: bundle_t
        character(256) :: path = '', title = '', source = '', licence = ''
        character(16) :: device = '' !! tokamak or stellarator
        real(dp) :: time = 0
        character(1024) :: equilibrium = '', coils = ''
        character(16) :: format = '' !! of the equilibrium: wout or eqdsk
        integer :: cocos = 0
        real(dp) :: rho_boundary = 1 !! radius of the profiles at the boundary of a wout file
        type(gfile_t), allocatable :: gfile
        type(vmec_state_t), allocatable :: wout
        real(dp) :: wout_f = 0 !! R B_phi at the boundary [T m]
        real(dp), allocatable :: coil_currents(:) !! factor of each group [1] or its current [A]
        type(coil_set_t) :: coil_set
        real(dp), allocatable :: ampere_turns(:) !! of each coil [A]
        !> Root of the normalised toroidal flux, electrons: density [m^-3], temperature [eV],
        !! standard deviations in the same units, effective charge, electric potential [V]
        real(dp), allocatable :: rho(:), density(:), temperature(:), density_error(:)
        real(dp), allocatable :: temperature_error(:), zeff(:), potential(:)
        type(ion_t), allocatable :: ions(:)
        type(source_t), allocatable :: sources(:)
        type(beam_t), allocatable :: beams(:)
        type(launcher_t), allocatable :: launchers(:)
        type(antenna_t), allocatable :: antennas(:)
        type(wall_t), allocatable :: walls(:)
        character(512), allocatable :: notes(:) !! what the user should know and is no error
    end type bundle_t
contains
    subroutine bundle_start(self)
        !! Without any part
        type(bundle_t), intent(out) :: self
        allocate (self%ions(0), self%sources(0), self%beams(0), self%launchers(0), &
            self%antennas(0), self%walls(0), self%notes(0))
    end subroutine bundle_start

    subroutine bundle_note(self, text)
        type(bundle_t), intent(inout) :: self
        character(*), intent(in) :: text
        character(512) :: line
        line = text
        self%notes = [self%notes, line]
    end subroutine bundle_note

    subroutine bundle_read(path, self, message)
        !! path: the file bundle.nml or its directory. message is empty on success and otherwise
        !! says what to change.
        character(*), intent(in) :: path
        type(bundle_t), intent(out) :: self
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: file
        integer :: io, status
        logical :: found
        file = path
        inquire (file=trim(path)//'/bundle.nml', exist=found)
        if (found) file = trim(path)//'/bundle.nml'
        call bundle_start(self)
        self%path = file(:index(file, '/', back=.true.))
        message = ''
        open (newunit=io, file=file, status='old', action='read', iostat=status)
        if (status /= 0) then
            message = 'cannot open '//file
            return
        end if
        call groups(io, message)
        if (message == '') call read_head(io, self, message)
        if (message == '') call read_profiles(io, self, message)
        if (message == '') call read_ions(io, self, message)
        if (message == '') call read_sources(io, self, message)
        if (message == '') call read_injectors(io, self, message)
        if (message == '') call read_walls(io, self, message)
        close (io)
        if (message == '') call read_files(self, message)
        if (message == '') call bundle_check(self, message)
        if (message /= '') message = file//': '//message
    end subroutine bundle_read

    subroutine groups(io, message)
        !! Fortran skips a namelist group with an unknown name, so a misspelt one would be lost, and
        !! the compilers report a misspelt variable in different ways
        integer, intent(in) :: io
        character(:), allocatable, intent(out) :: message
        character(12), parameter :: known(10) = [character(12) :: 'bundle', 'equilibrium', 'coils', &
            'wall', 'profiles', 'ion', 'source', 'beam', 'launcher', 'antenna']
        logical, parameter :: single(10) = [.true., .true., .true., .false., .true., .false., &
            .false., .false., .false., .false.]
        character(160), parameter :: variables(10) = [character(160) :: &
            'version title source licence device time', 'file format cocos rho_boundary', 'file currents', &
            'name file format r z', &
            'rho density temperature density_error temperature_error zeff potential', &
            'name a z charge density fast_density temperature rotation density_error '// &
            'temperature_error', 'name electrons ions current particles', &
            'name a z energy power shares position toroidal_angle poloidal_angle radius focus '// &
            'energy_error power_error', 'name mode frequency power position toroidal_angle '// &
            'poloidal_angle radius focus power_error angle_error', 'name frequency power power_error']
        character(4096) :: line
        character(:), allocatable :: name
        integer :: status, number, seen(10), group, start
        message = ''; number = 0; seen = 0; group = 0
        rewind (io)
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            number = number + 1
            line = adjustl(line)
            start = 1
            if (line(1:1) == '&') then
                start = scan(line(2:), ' /'//achar(9)//'!') + 1
                name = lower(line(2:start - 1))
                group = findloc(known == name, .true., 1)
                if (group == 0) then
                    message = 'line '//integer_text(number)//': unknown group &'//name// &
                        '. Known are &bundle, &equilibrium, &coils, &wall, &profiles, &ion, &source, '// &
                        '&beam, &launcher and &antenna'
                    return
                end if
                seen(group) = seen(group) + 1
                if (single(group) .and. seen(group) > 1) then
                    message = 'line '//integer_text(number)//': a second group &'//name
                    return
                end if
            end if
            if (group == 0) cycle
            name = unknown(line(start:), variables(group))
            if (name /= '') then
                message = 'line '//integer_text(number)//': &'//trim(known(group))// &
                    " has no variable '"//name//"'. Known are "//trim(variables(group))
                return
            end if
        end do
        if (seen(1) == 0) message = 'the group &bundle is missing. Is this a bundle?'
    end subroutine groups

    function unknown(line, variables) result(name)
        !! The first word before an equals sign that is not among the variables, empty if none
        character(*), intent(in) :: line, variables
        character(:), allocatable :: name
        character(1) :: quote
        integer :: k, first, last
        name = ''; quote = ' '
        do k = 1, len_trim(line)
            if (quote /= ' ') then
                if (line(k:k) == quote) quote = ' '
            else if (line(k:k) == "'" .or. line(k:k) == '"') then
                quote = line(k:k)
            else if (line(k:k) == '!') then
                return
            else if (line(k:k) == '=') then
                last = len_trim(line(:k - 1))
                first = scan(line(:last), ' ,'//achar(9), back=.true.) + 1
                name = lower(line(first:last))
                if (scan(name, '(') > 0) name = name(:scan(name, '(') - 1)
                if (index(' '//variables//' ', ' '//name//' ') == 0) return
                name = ''
            end if
        end do
    end function unknown

    subroutine read_head(io, self, message)
        integer, intent(in) :: io
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        integer :: version, cocos, status
        character(256) :: title, source, licence
        character(1024) :: file, reason
        character(16) :: device, format
        real(dp) :: time, rho_boundary, currents(most)
        namelist /bundle/ version, title, source, licence, device, time
        namelist /equilibrium/ file, format, cocos, rho_boundary
        namelist /coils/ file, currents
        message = ''
        version = 0; title = ''; source = ''; licence = ''; device = ''; time = 0
        rewind (io)
        read (io, nml=bundle, iostat=status, iomsg=reason)
        if (failed('bundle')) return
        if (version /= bundle_version) then
            message = '&bundle version = '//integer_text(version)//', but this program reads version '// &
                integer_text(bundle_version)
            if (version == 0) message = '&bundle: version is missing, write version = '// &
                integer_text(bundle_version)
            return
        end if
        self%title = title; self%source = source; self%licence = licence
        self%device = lower(trim(device)); self%time = time
        file = ''; format = ''; cocos = 0; rho_boundary = 1
        rewind (io)
        read (io, nml=equilibrium, iostat=status, iomsg=reason)
        if (failed('equilibrium')) return
        if (status == 0 .and. file == '') then
            message = '&equilibrium: file is missing'
            return
        end if
        self%equilibrium = file; self%format = lower(trim(format)); self%cocos = cocos
        self%rho_boundary = rho_boundary
        file = ''; currents = unset
        rewind (io)
        read (io, nml=coils, iostat=status, iomsg=reason)
        if (failed('coils')) return
        self%coils = file
        call take(currents, self%coil_currents)
    contains
        logical function failed(group)
            character(*), intent(in) :: group
            failed = status /= 0 .and. .not. is_iostat_end(status)
            if (failed) message = '&'//group//': '//trim(reason)
        end function failed
    end subroutine read_head

    subroutine read_profiles(io, self, message)
        integer, intent(in) :: io
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        real(dp), dimension(most) :: rho, density, temperature, density_error, temperature_error, &
            zeff, potential
        character(1024) :: reason
        integer :: status
        namelist /profiles/ rho, density, temperature, density_error, temperature_error, zeff, &
            potential
        message = ''
        rho = unset; density = unset; temperature = unset; density_error = unset
        temperature_error = unset; zeff = unset; potential = unset
        rewind (io)
        read (io, nml=profiles, iostat=status, iomsg=reason)
        if (status /= 0) then
            if (.not. is_iostat_end(status)) message = '&profiles: '//trim(reason)
            return
        end if
        call take(rho, self%rho); call take(density, self%density)
        call take(temperature, self%temperature); call take(density_error, self%density_error)
        call take(temperature_error, self%temperature_error); call take(zeff, self%zeff)
        call take(potential, self%potential)
    end subroutine read_profiles

    subroutine read_ions(io, self, message)
        integer, intent(in) :: io
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(16) :: name
        real(dp) :: a, z
        real(dp), dimension(most) :: charge, density, fast_density, temperature, rotation, &
            density_error, temperature_error
        character(1024) :: reason
        type(ion_t) :: new
        integer :: status
        namelist /ion/ name, a, z, charge, density, fast_density, temperature, rotation, &
            density_error, temperature_error
        message = ''
        rewind (io)
        do
            name = ''; a = 0; z = 0; charge = unset; density = unset; fast_density = unset
            temperature = unset; rotation = unset; density_error = unset; temperature_error = unset
            read (io, nml=ion, iostat=status, iomsg=reason)
            if (status /= 0) exit
            new = ion_t(name=name, a=a, z=z)
            call take(charge, new%charge); call take(density, new%density)
            call take(fast_density, new%fast); call take(temperature, new%temperature)
            call take(rotation, new%rotation); call take(density_error, new%density_error)
            call take(temperature_error, new%temperature_error)
            self%ions = [self%ions, new]
        end do
        if (.not. is_iostat_end(status)) message = '&ion number '// &
            integer_text(size(self%ions) + 1)//': '//trim(reason)
    end subroutine read_ions

    subroutine read_sources(io, self, message)
        integer, intent(in) :: io
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(32) :: name
        real(dp), dimension(most) :: electrons, ions, current, particles
        character(1024) :: reason
        type(source_t) :: new
        integer :: status
        namelist /source/ name, electrons, ions, current, particles
        message = ''
        rewind (io)
        do
            name = ''; electrons = unset; ions = unset; current = unset; particles = unset
            read (io, nml=source, iostat=status, iomsg=reason)
            if (status /= 0) exit
            new = source_t(name=name)
            call take(electrons, new%electrons); call take(ions, new%ions)
            call take(current, new%current); call take(particles, new%particles)
            self%sources = [self%sources, new]
        end do
        if (.not. is_iostat_end(status)) message = '&source number '// &
            integer_text(size(self%sources) + 1)//': '//trim(reason)
    end subroutine read_sources

    subroutine read_injectors(io, self, message)
        integer, intent(in) :: io
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(32) :: name
        character(1) :: mode
        real(dp) :: a, z, energy, power, shares(3), position(3), toroidal_angle, poloidal_angle, &
            radius, focus, energy_error, power_error, angle_error, frequency
        character(1024) :: reason
        integer :: status
        namelist /beam/ name, a, z, energy, power, shares, position, toroidal_angle, &
            poloidal_angle, radius, focus, energy_error, power_error
        namelist /launcher/ name, mode, frequency, power, position, toroidal_angle, &
            poloidal_angle, radius, focus, power_error, angle_error
        namelist /antenna/ name, frequency, power, power_error
        message = ''
        rewind (io)
        do
            call reset()
            read (io, nml=beam, iostat=status, iomsg=reason)
            if (status /= 0) exit
            self%beams = [self%beams, beam_t(name, a, z, energy, power, shares, position, &
                toroidal_angle, poloidal_angle, radius, focus, energy_error, power_error)]
        end do
        if (.not. is_iostat_end(status)) message = '&beam number '// &
            integer_text(size(self%beams) + 1)//': '//trim(reason)
        rewind (io)
        do
            call reset()
            read (io, nml=launcher, iostat=status, iomsg=reason)
            if (status /= 0) exit
            self%launchers = [self%launchers, launcher_t(name, mode, frequency, power, position, &
                toroidal_angle, poloidal_angle, radius, focus, power_error, angle_error)]
        end do
        if (.not. is_iostat_end(status)) message = '&launcher number '// &
            integer_text(size(self%launchers) + 1)//': '//trim(reason)
        rewind (io)
        do
            call reset()
            read (io, nml=antenna, iostat=status, iomsg=reason)
            if (status /= 0) exit
            self%antennas = [self%antennas, antenna_t(name, frequency, power, power_error)]
        end do
        if (.not. is_iostat_end(status)) message = '&antenna number '// &
            integer_text(size(self%antennas) + 1)//': '//trim(reason)
    contains
        subroutine reset()
            name = ''; mode = ''; a = 2; z = 1; energy = 0; power = 0; shares = [1, 0, 0]
            position = 0; toroidal_angle = 0; poloidal_angle = 0; radius = 0; focus = 0
            energy_error = 0; power_error = 0; angle_error = 0; frequency = 0
        end subroutine reset
    end subroutine read_injectors

    subroutine read_walls(io, self, message)
        integer, intent(in) :: io
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(32) :: name
        character(1024) :: file, reason
        character(16) :: format
        real(dp) :: r(most), z(most)
        real(dp), allocatable :: corners(:), heights(:)
        type(wall_t) :: new
        integer :: status
        namelist /wall/ name, file, format, r, z
        message = ''
        rewind (io)
        do
            name = ''; file = ''; format = ''; r = unset; z = unset
            read (io, nml=wall, iostat=status, iomsg=reason)
            if (status /= 0) exit
            new = wall_t(name=name, file=file, format=lower(trim(format)))
            call take(r, corners); call take(z, heights)
            if (allocated(corners) .neqv. allocated(heights)) then
                message = '&wall '//trim(name)//': r and z belong together'
                return
            end if
            if (allocated(corners)) then
                if (size(corners) /= size(heights)) then
                    message = '&wall '//trim(name)//': r and z have unlike numbers of values'
                    return
                end if
                new%outline = transpose(reshape([corners, heights], [size(corners), 2]))
            end if
            self%walls = [self%walls, new]
        end do
        if (.not. is_iostat_end(status)) message = '&wall number '// &
            integer_text(size(self%walls) + 1)//': '//trim(reason)
    end subroutine read_walls

    subroutine take(given, values)
        !! The values up to the last one that was given
        real(dp), intent(in) :: given(:)
        real(dp), allocatable, intent(out) :: values(:)
        integer :: n
        n = findloc(.not. given <= unset, .true., 1, back=.true.)
        ! A gap becomes infinite, which the check finds
        if (n > 0) values = given(:n)
    end subroutine take

    function full_path(self, file) result(path)
        type(bundle_t), intent(in) :: self
        character(*), intent(in) :: file
        character(:), allocatable :: path
        path = trim(file)
        if (file(1:1) /= '/') path = trim(self%path)//trim(file)
    end function full_path

    function file_format(path) result(format)
        !! netcdf, stl or text by the content, missing without a file
        character(*), intent(in) :: path
        character(:), allocatable :: format
        character(84) :: start
        integer :: io, status
        integer(8) :: bytes
        format = 'missing'
        open (newunit=io, file=path, access='stream', form='unformatted', status='old', &
            action='read', iostat=status)
        if (status /= 0) return
        inquire (unit=io, size=bytes)
        start = ''
        read (io, iostat=status) start(:int(min(bytes, 84_8)))
        close (io)
        format = 'text'
        if (start(1:3) == 'CDF' .or. start(2:4) == 'HDF') then
            format = 'netcdf'
        else if (start(1:6) == 'solid ') then
            format = 'stl'
        else if (bytes >= 84) then
            ! Binary: 80 characters, number of triangles, 50 bytes for each of them
            if (bytes == 84 + 50*int(transfer(start(81:84), 1), 8)) format = 'stl'
        end if
    end function file_format

    subroutine read_files(self, message)
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: path, kind
        character(1024) :: reason
        integer :: k, status
        message = ''
        if (self%equilibrium /= '') then
            path = full_path(self, trim(self%equilibrium)); kind = file_format(path)
            if (kind == 'missing') then
                message = '&equilibrium: cannot open '//path
                return
            end if
            if (self%format == '') self%format = merge('wout ', 'eqdsk', kind == 'netcdf')
            select case (self%format)
            case ('wout')
                if (kind /= 'netcdf') then
                    message = "&equilibrium: format = 'wout', but "//path//' is no NetCDF file'
                    return
                end if
                allocate (self%wout)
                call vmec_state_read(path, self%wout, status, reason)
                if (status /= 0) message = '&equilibrium: '//trim(reason)
                self%wout_f = boundary_field(path)
            case ('eqdsk')
                if (kind == 'netcdf') then
                    message = "&equilibrium: format = 'eqdsk', but "//path//' is a NetCDF file'
                    return
                end if
                allocate (self%gfile)
                call gfile_read(path, self%cocos, self%gfile, message)
            case default
                message = "&equilibrium: format = '"//trim(self%format)//"', known are 'wout' and "// &
                    "'eqdsk'. An IMAS file is converted by milca_bundle import"
            end select
            if (message /= '') return
        end if
        if (self%coils /= '') then
            path = full_path(self, trim(self%coils))
            if (file_format(path) == 'missing') then
                message = '&coils: cannot open '//path
                return
            end if
            call read_coils(self, path, message)
        end if
        do k = 1, size(self%walls)
            if (message /= '') return
            associate (w => self%walls(k))
                if (w%file == '') then
                    if (.not. allocated(w%outline)) message = '&wall '//trim(w%name)// &
                        ': neither file nor r and z'
                    w%format = 'polygon'
                    cycle
                end if
                path = full_path(self, trim(w%file)); kind = file_format(path)
                if (kind == 'missing') then
                    message = '&wall '//trim(w%name)//': cannot open '//path
                    return
                end if
                if (allocated(w%outline)) then
                    message = '&wall '//trim(w%name)//': both file and r, z'
                    return
                end if
                if (w%format == '') w%format = merge('stl    ', 'polygon', kind == 'stl')
                select case (w%format)
                case ('stl'); call read_mesh(path, w, message)
                case ('polygon'); call read_polygon(path, w, message)
                case default
                    message = "format = '"//trim(w%format)//"', known are 'polygon' and 'stl'"
                end select
                if (message /= '') message = '&wall '//trim(w%name)//': '//message
            end associate
        end do
    end subroutine read_files

    real(dp) function boundary_field(path) result(f)
        !! rbtor of a wout file, 0 without it
        character(*), intent(in) :: path
        integer :: file, id
        f = 0
        if (nf90_open(path, nf90_nowrite, file) /= nf90_noerr) return
        if (nf90_inq_varid(file, 'rbtor', id) == nf90_noerr) then
            if (nf90_get_var(file, id, f) /= nf90_noerr) f = 0
        end if
        id = nf90_close(file)
    end function boundary_field

    subroutine read_coils(self, path, message)
        type(bundle_t), intent(inout) :: self
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: message
        integer, allocatable :: circuit(:)
        integer :: groups, status, k
        message = ''
        call makegrid_circuits_read(path, self%coil_set, circuit, self%ampere_turns, groups, status)
        select case (status)
        case (0)
        case (2); message = '&coils: the current changes along a coil of '//path
        case (3); message = '&coils: '//path//' has no coil or one with fewer than three points'
        case default; message = '&coils: '//path//' is no coils file of MAKEGRID'
        end select
        if (message /= '') return
        if (.not. allocated(self%coil_currents)) then
            call bundle_note(self, '&coils: no currents. The currents in the file are in A')
            return
        end if
        if (size(self%coil_currents) /= groups) then
            message = '&coils: '//integer_text(size(self%coil_currents))//' currents for '// &
                integer_text(groups)//' groups of coils'
            return
        end if
        if (any(self%coil_currents <= unset) .or. .not. all(ieee_is_finite(self%coil_currents))) then
            message = '&coils: currents have a gap or a value that is not finite'
            return
        end if
        do k = 1, size(circuit)
            if (circuit(k) > 0) self%ampere_turns(k) = self%ampere_turns(k)*self%coil_currents(circuit(k))
        end do
    end subroutine read_coils

    subroutine read_polygon(path, w, message)
        !! Two numbers R and Z [m] in every line, # starts a comment
        character(*), intent(in) :: path
        type(wall_t), intent(inout) :: w
        character(:), allocatable, intent(out) :: message
        character(256) :: line
        real(dp) :: x(2)
        integer :: io, status, k
        message = ''
        allocate (w%outline(2, 0))
        open (newunit=io, file=path, status='old', action='read', iostat=status)
        do
            read (io, '(a)', iostat=status) line
            if (status /= 0) exit
            k = index(line, '#')
            if (k > 0) line(k:) = ''
            if (line == '') cycle
            read (line, *, iostat=status) x
            if (status /= 0) then
                message = path//' needs R and Z in every line, not '//trim(line)
                exit
            end if
            w%outline = reshape([w%outline, x], [2, size(w%outline, 2) + 1])
        end do
        close (io)
    end subroutine read_polygon

    subroutine read_mesh(path, w, message)
        !! Extent of a mesh in the STL format, binary or text
        character(*), intent(in) :: path
        type(wall_t), intent(inout) :: w
        character(:), allocatable, intent(out) :: message
        character(80) :: title
        character(256) :: line
        real :: facet(3, 4)
        real(dp) :: x(3)
        real(dp), allocatable :: larger(:, :, :)
        integer :: io, status, k, n
        integer(8) :: bytes
        message = ''
        w%box(:, 1) = huge(1.0_dp); w%box(:, 2) = -huge(1.0_dp); w%triangles = 0
        open (newunit=io, file=path, access='stream', form='unformatted', status='old', &
            action='read', iostat=status)
        inquire (unit=io, size=bytes)
        read (io, iostat=status) title, n
        if (status == 0 .and. bytes == 84 + 50*int(n, 8)) then
            allocate (w%mesh(3, 3, n))
            do k = 1, n
                read (io, pos=85 + 50_8*(k - 1), iostat=status) facet
                if (status /= 0) exit
                w%mesh(:, :, k) = facet(:, 2:)
                call extend(real(facet(:, 2), dp)); call extend(real(facet(:, 3), dp))
                call extend(real(facet(:, 4), dp))
            end do
            w%triangles = n
            close (io)
        else
            close (io)
            open (newunit=io, file=path, status='old', action='read', iostat=status)
            k = 0
            allocate (w%mesh(3, 3, 1024))
            do
                read (io, '(a)', iostat=status) line
                if (status /= 0) exit
                line = adjustl(line)
                if (line(1:7) /= 'vertex ') cycle
                read (line(8:), *, iostat=status) x
                if (status /= 0) then
                    message = path//': no vertex: '//trim(line)
                    exit
                end if
                call extend(x)
                if (k == 3*size(w%mesh, 3)) then
                    allocate (larger(3, 3, 2*size(w%mesh, 3)))
                    larger(:, :, :size(w%mesh, 3)) = w%mesh
                    call move_alloc(larger, w%mesh)
                end if
                w%mesh(:, mod(k, 3) + 1, k/3 + 1) = x
                k = k + 1
            end do
            w%triangles = k/3
            w%mesh = w%mesh(:, :, :w%triangles)
            if (mod(k, 3) /= 0) message = path//' ends within a triangle'
            close (io)
        end if
        if (message == '' .and. (w%triangles == 0 .or. .not. all(ieee_is_finite(w%box)))) &
            message = path//' holds no triangles'
    contains
        subroutine extend(point)
            real(dp), intent(in) :: point(3)
            w%box(:, 1) = min(w%box(:, 1), point); w%box(:, 2) = max(w%box(:, 2), point)
        end subroutine extend
    end subroutine read_mesh

    subroutine bundle_keep_parts(self, directory, message)
        !! Files for the coils and meshes that came from an IMAS file, so that the bundle is complete
        type(bundle_t), intent(inout) :: self
        character(*), intent(in) :: directory
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: name
        integer :: k, j
        message = ''
        if (self%coils == '' .and. allocated(self%ampere_turns)) then
            self%coils = 'coils.imas'
            call write_coils(self, directory//'/coils.imas', message)
        end if
        do k = 1, size(self%walls)
            if (self%walls(k)%file /= '' .or. .not. allocated(self%walls(k)%mesh)) cycle
            name = trim(self%walls(k)%name)
            do j = 1, len(name)
                if (verify(name(j:j), 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_.') > 0) &
                    name(j:j) = '_'
            end do
            if (name(max(1, len(name) - 3):) /= '.stl') name = name//'.stl'
            name = 'wall'//integer_text(k)//'_'//name
            self%walls(k)%file = name
            if (message == '') call write_mesh(directory//'/'//name, self%walls(k)%mesh, message)
        end do
    end subroutine bundle_keep_parts

    subroutine write_coils(self, path, message)
        !! Format of MAKEGRID with the currents in A. Every coil is a group
        type(bundle_t), intent(in) :: self
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: name
        integer :: io, status, k, j
        message = ''
        open (newunit=io, file=path, status='replace', action='write', iostat=status)
        if (status /= 0) then
            message = 'cannot write '//path
            return
        end if
        write (io, '(a)') 'periods 1', 'begin filament', 'mirror NIL'
        associate (c => self%coil_set)
            do k = 1, c%ncoil
                do j = c%first(k), c%first(k + 1) - 1
                    write (io, '(4es25.16e3)') c%a(:, j), self%ampere_turns(k)
                end do
                ! A name is one word in this format
                name = trim(c%name(k))
                do j = 1, len(name)
                    if (name(j:j) == ' ') name(j:j) = '_'
                end do
                if (name == '') name = 'coil_'//integer_text(k)
                write (io, '(4es25.16e3, 1x, i0, 1x, a)') c%a(:, c%first(k)), 0.0_dp, k, name
            end do
        end associate
        write (io, '(a)') 'end'
        close (io)
    end subroutine write_coils

    subroutine write_mesh(path, mesh, message)
        !! Binary STL holds single precision. Other numbers are written as text
        character(*), intent(in) :: path
        real(dp), intent(in) :: mesh(:, :, :)
        character(:), allocatable, intent(out) :: message
        character(80) :: title
        integer :: io, status, k
        message = ''; title = 'written by milca_bundle'
        if (all(real(real(mesh), dp) == mesh)) then
            open (newunit=io, file=path, access='stream', form='unformatted', status='replace', iostat=status)
            if (status == 0) then
                write (io) title, size(mesh, 3)
                do k = 1, size(mesh, 3)
                    write (io) real(normal(mesh(:, :, k))), real(mesh(:, :, k)), achar(0)//achar(0)
                end do
            end if
        else
            open (newunit=io, file=path, status='replace', iostat=status)
            if (status == 0) then
                write (io, '(a)') 'solid mesh'
                do k = 1, size(mesh, 3)
                    write (io, '(a, 3es25.16e3)') 'facet normal', normal(mesh(:, :, k))
                    write (io, '(a)') 'outer loop'
                    write (io, '(a, 3es25.16e3)') 'vertex ', mesh(:, 1, k), 'vertex ', mesh(:, 2, k), 'vertex ', &
                        mesh(:, 3, k)
                    write (io, '(a)') 'endloop', 'endfacet'
                end do
                write (io, '(a)') 'endsolid mesh'
            end if
        end if
        if (status /= 0) then
            message = 'cannot write '//path
            return
        end if
        close (io)
    contains
        pure function normal(x) result(n)
            real(dp), intent(in) :: x(3, 3)
            real(dp) :: n(3), a(3), b(3)
            a = x(:, 2) - x(:, 1); b = x(:, 3) - x(:, 1)
            n = a([2, 3, 1])*b([3, 1, 2]) - a([3, 1, 2])*b([2, 3, 1])
            if (norm2(n) > 0) n = n/norm2(n)
        end function normal
    end subroutine write_mesh

    subroutine bundle_check(self, message)
        !! Errors stop, notes are added
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: note
        real(dp) :: ratio
        integer :: k
        message = ''
        if (self%device /= 'tokamak' .and. self%device /= 'stellarator') then
            message = "&bundle: device must be 'tokamak' or 'stellarator', not '"// &
                trim(self%device)//"'"
            return
        end if
        if (self%format == 'eqdsk' .and. self%device /= 'tokamak') then
            message = '&equilibrium: a G-EQDSK file is axisymmetric, the device is a '// &
                trim(self%device)
            return
        end if
        if (allocated(self%gfile)) then
            call gfile_check(self%gfile, message, note, ratio)
            if (message /= '') then
                message = '&equilibrium: '//message
                return
            end if
            if (note /= '') call bundle_note(self, '&equilibrium: '//note)
            if (abs(ratio - 1) > 0.02_dp) call bundle_note(self, '&equilibrium: the field at the '// &
                'boundary gives '//real_text(100*ratio)//' % of the stated plasma current')
        end if
        if (.not. (self%rho_boundary > 0.5_dp .and. self%rho_boundary <= 1)) then
            message = '&equilibrium: rho_boundary is the square root of the part of the toroidal '// &
                'flux inside of the boundary of the wout file, between 0.5 and 1'
            return
        else if (self%rho_boundary < 1 .and. .not. allocated(self%wout)) then
            message = '&equilibrium: rho_boundary belongs to a wout file, a G-EQDSK file has the '// &
                'whole plasma'
            return
        end if
        if (allocated(self%wout)) then
            if (self%device == 'tokamak' .and. any(abs(self%wout%xn) > 0.5_dp .and. &
                maxval(abs(self%wout%gr), 2) > 0)) then
                message = "&bundle: device = 'tokamak', but the equilibrium depends on the "// &
                    'toroidal angle'
                return
            end if
        end if
        call check_profiles(self, message)
        if (message /= '') return
        call compare_pressure(self)
        if (allocated(self%ampere_turns)) call check_coils(self, message)
        if (message /= '') return
        do k = 1, size(self%beams)
            call check_beam(self, k, message)
            if (message /= '') return
        end do
        do k = 1, size(self%launchers)
            call check_launcher(self, k, message)
            if (message /= '') return
        end do
        do k = 1, size(self%antennas)
            associate (o => self%antennas(k))
                call check_finite('&antenna '//integer_text(k), [o%frequency, o%power], &
                    [o%power_error], message)
                if (message /= '') return
                call check_power('&antenna '//integer_text(k), o%power, message)
                if (o%frequency < 1.0e6_dp .or. o%frequency > 1.0e9_dp) message = '&antenna '// &
                    integer_text(k)//': frequency in Hz, between 1e6 and 1e9'
            end associate
            if (message /= '') return
        end do
        call check_walls(self, message)
    end subroutine bundle_check

    subroutine check_profiles(self, message)
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        real(dp), allocatable :: charge(:), square(:)
        real(dp) :: defect
        integer :: k, n, at
        logical :: complete
        message = ''
        if (.not. allocated(self%rho)) then
            if (allocated(self%density) .or. allocated(self%temperature) .or. size(self%ions) > 0 &
                .or. size(self%sources) > 0) message = '&profiles: rho is missing'
            return
        end if
        n = size(self%rho)
        if (.not. all(ieee_is_finite(self%rho)) .or. n < 4) then
            message = '&profiles: rho needs at least 4 values without gaps'
        else if (abs(self%rho(1)) > 1.0e-9_dp .or. abs(self%rho(n) - 1) > 1.0e-6_dp .or. &
                any(self%rho(2:) <= self%rho(:n - 1))) then
            message = '&profiles: rho must rise from 0 to 1, the root of the normalised toroidal flux'
        end if
        if (message /= '') return
        if (.not. (allocated(self%density) .and. allocated(self%temperature))) then
            message = '&profiles: density and temperature of the electrons are missing'
            return
        end if
        call profile('&profiles: density', self%density, 1.0e15_dp, 1.0e23_dp, 'm^-3')
        call profile('&profiles: temperature', self%temperature, 0.0_dp, 3.0e5_dp, 'eV')
        if (message /= '') return
        if (maxval(self%temperature) < 50) message = '&profiles: the largest temperature is '// &
            real_text(maxval(self%temperature))//' eV. Temperatures are in eV, not in keV'
        call profile('&profiles: density_error', self%density_error, 0.0_dp, 1.0e23_dp, 'm^-3')
        call profile('&profiles: temperature_error', self%temperature_error, 0.0_dp, 3.0e5_dp, 'eV')
        call profile('&profiles: zeff', self%zeff, 1 - 1.0e-6_dp, 100.0_dp, '1')
        call profile('&profiles: potential', self%potential, -1.0e7_dp, 1.0e7_dp, 'V')
        if (message /= '') return
        allocate (charge(n), square(n), source=0.0_dp)
        complete = size(self%ions) > 0
        do k = 1, size(self%ions)
            associate (o => self%ions(k), at_ion => '&ion '//trim(self%ions(k)%name))
                if (.not. (o%z >= 1 .and. o%a >= 1)) then
                    message = at_ion//': mass number a and charge z of the nucleus are missing'
                else if (o%a < 0.99_dp*o%z .or. o%a > 3.1_dp*o%z) then
                    message = at_ion//': no nucleus has a = '//real_text(o%a)//' and z = '// &
                        real_text(o%z)//'. Are they exchanged?'
                end if
                call profile(at_ion//': density', o%density, 0.0_dp, 1.0e23_dp, 'm^-3')
                call profile(at_ion//': fast_density', o%fast, 0.0_dp, 1.0e23_dp, 'm^-3')
                call profile(at_ion//': temperature', o%temperature, 0.0_dp, 3.0e5_dp, 'eV')
                call profile(at_ion//': charge', o%charge, 0.0_dp, o%z*(1 + 1.0e-6_dp), 'e')
                call profile(at_ion//': rotation', o%rotation, -1.0e7_dp, 1.0e7_dp, 'rad/s')
                call profile(at_ion//': density_error', o%density_error, 0.0_dp, 1.0e23_dp, 'm^-3')
                call profile(at_ion//': temperature_error', o%temperature_error, 0.0_dp, 3.0e5_dp, &
                    'eV')
                if (message /= '') return
                if (.not. allocated(o%density)) then
                    message = at_ion//': density is missing'
                    return
                end if
                if (.not. allocated(o%temperature)) then
                    message = at_ion//': temperature is missing'
                    return
                end if
                if (maxval(o%temperature) < 50 .and. maxval(o%density) > 0) then
                    message = at_ion//': the largest temperature is '// &
                        real_text(maxval(o%temperature))//' eV. Temperatures are in eV, not in keV'
                    return
                end if
                if (allocated(o%charge)) then
                    charge = charge + o%charge*o%density; square = square + o%charge**2*o%density
                else
                    charge = charge + o%z*o%density; square = square + o%z**2*o%density
                end if
                if (allocated(o%fast)) then
                    charge = charge + o%z*o%fast; square = square + o%z**2*o%fast
                end if
            end associate
        end do
        if (complete) then
            at = maxloc(abs(charge/max(self%density, tiny(1.0_dp)) - 1), 1)
            defect = charge(at)/self%density(at) - 1
            if (abs(defect) > 0.05_dp) then
                message = 'the charge of all &ion is '//real_text(1 + defect)// &
                    ' times that of the electrons at rho = '//real_text(self%rho(at))// &
                    '. A species is missing or a density is wrong'
                return
            end if
            if (abs(defect) > 0.005_dp) call bundle_note(self, 'ions and electrons differ by '// &
                real_text(100*defect)//' % in charge at rho = '//real_text(self%rho(at)))
            square = square/max(charge, tiny(1.0_dp))
            if (allocated(self%zeff)) then
                at = maxloc(abs(square/self%zeff - 1), 1)
                if (abs(square(at)/self%zeff(at) - 1) > 0.05_dp) call bundle_note(self, &
                    '&profiles zeff is '//real_text(self%zeff(at))//' at rho = '// &
                    real_text(self%rho(at))//', the ions give '//real_text(square(at))// &
                    ', which is used')
            end if
        else if (.not. allocated(self%zeff)) then
            call bundle_note(self, 'neither ions nor zeff are given')
        end if
        do k = 1, size(self%sources)
            associate (o => self%sources(k), at_source => '&source '//trim(self%sources(k)%name))
                if (o%name == '') message = '&source number '//integer_text(k)//': name is missing'
                call profile(at_source//': electrons', o%electrons, -1.0e10_dp, 1.0e10_dp, 'W/m^3')
                call profile(at_source//': ions', o%ions, -1.0e10_dp, 1.0e10_dp, 'W/m^3')
                call profile(at_source//': current', o%current, -1.0e10_dp, 1.0e10_dp, 'A/m^2')
                call profile(at_source//': particles', o%particles, -1.0e25_dp, 1.0e25_dp, &
                    '1/(m^3 s)')
            end associate
            if (message /= '') return
        end do
    contains
        subroutine profile(name, values, least, largest, unit)
            !! The first error stays
            character(*), intent(in) :: name, unit
            real(dp), allocatable, intent(in) :: values(:)
            real(dp), intent(in) :: least, largest
            integer :: worst
            if (message /= '' .or. .not. allocated(values)) return
            if (size(values) /= n) then
                message = name//' has '//integer_text(size(values))//' values, rho has '// &
                    integer_text(n)
            else if (.not. all(ieee_is_finite(values)) .or. any(values <= unset)) then
                message = name//' has a gap or a value that is not finite'
            else if (minval(values) < least .or. maxval(values) > largest) then
                worst = minloc(values, 1)
                if (maxval(values) > largest) worst = maxloc(values, 1)
                message = name//' is '//real_text(values(worst))//' '//unit//' at rho = '// &
                    real_text(self%rho(worst))//', expected are '//real_text(least)//' to '// &
                    real_text(largest)//' '//unit
            end if
        end subroutine profile
    end subroutine check_profiles

    subroutine check_coils(self, message)
        !! Ampere's law on the circle through the axis: the mean of R B_phi of the coils is that of
        !! the vacuum field of the equilibrium
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        integer, parameter :: points = 64
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: radius, angle, b(3), mean
        integer :: k, flux, phi, theta, turns
        message = ''
        if (maxval(abs(self%coil_set%a)) > 1000) then
            message = '&coils: a point lies further than 1000 m away. Lengths are in m'
            return
        end if
        if (allocated(self%gfile)) then
            radius = self%gfile%axis(1)
        else if (allocated(self%wout)) then
            radius = sum(self%wout%gr(:, 1), mask=abs(self%wout%xm) < 0.5_dp .and. abs(self%wout%xn) < 0.5_dp)
        else
            return
        end if
        mean = 0
        do k = 1, points
            ! Irregular against the number of coils
            angle = 2*pi*(k + 0.3_dp)/points
            call coil_set_b_cart(self%coil_set, self%ampere_turns, [radius*cos(angle), &
                radius*sin(angle), 0.0_dp], b)
            mean = mean + radius*(b(2)*cos(angle) - b(1)*sin(angle))/points
        end do
        if (allocated(self%gfile)) then
            call cocos_signs(self%gfile%cocos, flux, phi, theta, turns)
            mean = mean/(phi*self%gfile%r_centre*self%gfile%b_centre)
        else
            if (.not. abs(self%wout_f) > 0) return
            mean = mean/self%wout_f
        end if
        if (abs(mean - 1) > 0.1_dp) then
            message = '&coils: their toroidal field is '//real_text(mean)// &
                ' times that of the equilibrium. Check currents, their signs and cocos'
        else if (abs(mean - 1) > 0.01_dp) then
            call bundle_note(self, '&coils: their toroidal field is '//real_text(mean)// &
                ' times that of the equilibrium')
        end if
    end subroutine check_coils

    subroutine compare_pressure(self)
        !! Equilibrium and profiles may come from different times or codes. Fast ions add to the
        !! pressure of the equilibrium alone, so that a difference is a note
        type(bundle_t), intent(inout) :: self
        real(dp), parameter :: charge = 1.602176634e-19_dp
        real(dp), allocatable :: thermal(:), radius(:), pressure(:)
        real(dp) :: ratio, at
        integer :: k, n
        if (.not. allocated(self%rho) .or. size(self%ions) == 0) return
        if (allocated(self%gfile)) then
            if (any(self%gfile%q*self%gfile%q(1) <= 0)) return
            radius = gfile_radius(self%gfile); pressure = self%gfile%p
        else if (allocated(self%wout)) then
            radius = self%rho_boundary*sqrt(self%wout%sf); pressure = self%wout%presf
        else
            return
        end if
        thermal = charge*self%density*self%temperature
        do k = 1, size(self%ions)
            thermal = thermal + charge*self%ions(k)%density*self%ions(k)%temperature
        end do
        n = minloc(abs(self%rho - 0.5_dp), 1)
        k = min(max(count(radius <= self%rho(n)), 1), size(radius) - 1)
        at = (self%rho(n) - radius(k))/(radius(k + 1) - radius(k))
        ratio = thermal(n)/max((1 - at)*pressure(k) + at*pressure(k + 1), tiny(1.0_dp))
        if (abs(ratio - 1) > 0.1_dp) call bundle_note(self, 'the profiles have '// &
            real_text(ratio)//' times the pressure of the equilibrium at rho = '// &
            real_text(self%rho(n)))
    end subroutine compare_pressure

    subroutine check_finite(name, values, positive, message)
        !! Comparisons with a value that is not a number are false, so the other tests miss it
        character(*), intent(in) :: name
        real(dp), intent(in) :: values(:), positive(:)
        character(:), allocatable, intent(inout) :: message
        if (.not. (all(ieee_is_finite(values)) .and. all(ieee_is_finite(positive)))) then
            message = name//': a value is not finite'
        else if (any(positive < 0)) then
            message = name//': radius and errors must not be negative'
        end if
    end subroutine check_finite

    subroutine check_power(name, power, message)
        character(*), intent(in) :: name
        real(dp), intent(in) :: power
        character(:), allocatable, intent(inout) :: message
        if (.not. power > 0) then
            message = name//': power is missing'
        else if (power < 1000) then
            message = name//': power = '//real_text(power)//' W. Powers are in W, not in MW'
        end if
    end subroutine check_power

    subroutine check_direction(self, name, position, angles, message)
        type(bundle_t), intent(in) :: self
        character(*), intent(in) :: name
        real(dp), intent(in) :: position(3), angles(2)
        character(:), allocatable, intent(inout) :: message
        real(dp), parameter :: pi = acos(-1.0_dp)
        if (.not. position(1) > 0) then
            message = name//': position (R [m], phi [rad], Z [m]) is missing'
        else if (abs(angles(1)) > pi .or. abs(angles(2)) > pi/2 .or. abs(position(2)) > 2*pi) then
            message = name//': phi, toroidal_angle and poloidal_angle are in rad, not in degrees'
        else if (allocated(self%gfile)) then
            if (inside(self%gfile%boundary, position([1, 3]))) message = name// &
                ': position lies inside of the plasma. Give a point of the axis outside of it'
        end if
    end subroutine check_direction

    subroutine check_beam(self, k, message)
        type(bundle_t), intent(in) :: self
        integer, intent(in) :: k
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: name
        message = ''
        name = '&beam '//integer_text(k)
        associate (o => self%beams(k))
            call check_finite(name, [o%a, o%z, o%energy, o%power, o%shares, o%position, &
                o%toroidal_angle, o%poloidal_angle, o%focus], [o%radius, o%energy_error, &
                o%power_error], message)
            if (message /= '') return
            call check_power(name, o%power, message)
            if (o%energy < 1000) then
                message = name//': energy = '//real_text(o%energy)//' eV. Energies are in eV, not in keV'
            else if (o%energy > 1.0e7_dp) then
                message = name//': energy above 1e7 eV'
            else if (abs(sum(o%shares) - 1) > 1.0e-3_dp .or. any(o%shares < 0)) then
                message = name//': shares of the power at E, E/2 and E/3 must add up to 1'
            else if (.not. (o%a >= o%z .and. o%z >= 1)) then
                message = name//': mass number a and nuclear charge z are wrong'
            end if
            call check_direction(self, name, o%position, [o%toroidal_angle, o%poloidal_angle], message)
        end associate
    end subroutine check_beam

    subroutine check_launcher(self, k, message)
        type(bundle_t), intent(in) :: self
        integer, intent(in) :: k
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: name
        message = ''
        name = '&launcher '//integer_text(k)
        associate (o => self%launchers(k))
            call check_finite(name, [o%frequency, o%power, o%position, o%toroidal_angle, &
                o%poloidal_angle, o%focus], [o%radius, o%power_error, o%angle_error], message)
            if (message /= '') return
            call check_power(name, o%power, message)
            if (o%frequency < 1.0e9_dp .or. o%frequency > 1.0e12_dp) then
                message = name//': frequency = '//real_text(o%frequency)//' Hz. Frequencies are in Hz'
            else if (index('OX', o%mode) == 0 .or. o%mode == '') then
                message = name//": mode must be 'O' or 'X'"
            end if
            call check_direction(self, name, o%position, [o%toroidal_angle, o%poloidal_angle], message)
        end associate
    end subroutine check_launcher

    subroutine check_walls(self, message)
        type(bundle_t), intent(inout) :: self
        character(:), allocatable, intent(out) :: message
        real(dp) :: widest, plasma(2)
        integer :: k, j
        message = ''
        do k = 1, size(self%walls)
            associate (w => self%walls(k), name => '&wall '//trim(self%walls(k)%name))
                if (w%format == 'polygon') then
                    if (size(w%outline, 2) < 3) then
                        message = name//': a polygon has at least three corners'
                    else if (.not. all(ieee_is_finite(w%outline)) .or. any(w%outline(1, :) <= 0)) then
                        message = name//': R must be finite and positive'
                    else if (any(w%outline <= unset)) then
                        message = name//': r or z has a gap'
                    else if (maxval(abs(w%outline)) > 100) then
                        message = name//' reaches '//real_text(maxval(abs(w%outline)))// &
                            ' m. Lengths are in m, not in mm or cm'
                    else if (allocated(self%gfile)) then
                        do j = 1, size(self%gfile%boundary, 2)
                            if (inside(w%outline, self%gfile%boundary(:, j))) cycle
                            message = name//': the plasma boundary lies outside of it at R = '// &
                                real_text(self%gfile%boundary(1, j))//' m, Z = '// &
                                real_text(self%gfile%boundary(2, j))//' m'
                            exit
                        end do
                    end if
                else
                    widest = maxval(abs(w%box))
                    if (widest > 100) then
                        message = name//' reaches '//real_text(widest)// &
                            ' m. Lengths are in m, not in mm or cm'
                    else if (allocated(self%gfile)) then
                        ! A mesh may be one tile, so only its place against the machine is checked
                        plasma = [maxval(self%gfile%boundary(1, :)), minval(self%gfile%boundary(1, :))]
                        if (widest < 0.1_dp*plasma(2)) message = name//' reaches only '// &
                            real_text(widest)//' m. Lengths are in m'
                    end if
                    if (message == '' .and. allocated(w%mesh)) call check_mesh(self, w, name, message)
                end if
            end associate
            if (message /= '') return
        end do
    end subroutine check_walls

    subroutine check_mesh(self, w, name, message)
        !! The part of all directions from the magnetic axis that end on the mesh, by solid angles. A
        !! tile or a wall with ports is no error, but a closed wall has to enclose the plasma
        type(bundle_t), intent(inout) :: self
        type(wall_t), intent(in) :: w
        character(*), intent(in) :: name
        character(:), allocatable, intent(out) :: message
        integer, parameter :: turns = 4, angles = 16
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: part(turns), phi, x(2), lambda, unused(2, 2)
        integer :: k, j
        message = ''
        if (.not. allocated(self%gfile) .and. .not. allocated(self%wout)) return
        do k = 1, turns
            call place(k, 0)
            part(k) = enclosed(w%mesh, [x(1)*cos(phi), x(1)*sin(phi), x(2)])
        end do
        if (any(part < 1 - 1.0e-6_dp)) then
            call bundle_note(self, name//': the mesh stops '//real_text(100*minval(part))//' to '// &
                real_text(100*maxval(part))//' % of the directions from four points of the axis. '// &
                'It has gaps, is a part of the wall, has an inner and an outer surface, or its triangles do '// &
                'not all turn the same way')
            return
        end if
        do k = 1, turns
            do j = 1, angles
                call place(k, j)
                if (enclosed(w%mesh, [x(1)*cos(phi), x(1)*sin(phi), x(2)]) > 0.5_dp) cycle
                message = name//': the plasma boundary lies outside of it at R = '// &
                    real_text(x(1))//' m, phi = '//real_text(phi)//', Z = '//real_text(x(2))//' m'
                return
            end do
        end do
    contains
        subroutine place(k, j)
            !! Axis for j = 0, otherwise a point of the boundary. Off the planes of symmetry, where
            !! meshes have their edges
            integer, intent(in) :: k, j
            phi = 2*pi*(k - 0.63_dp)/turns
            if (allocated(self%gfile)) then
                x = self%gfile%axis
                if (j > 0) x = self%gfile%boundary(:, 1 + (j - 1)*size(self%gfile%boundary, 2)/angles)
            else
                call vmec_state_eval(self%wout, merge(1.0_dp, 0.0_dp, j > 0), 2*pi*j/angles, phi, x(1), &
                    x(2), lambda, unused)
            end if
        end subroutine place
    end subroutine check_mesh

    pure real(dp) function enclosed(mesh, x) result(part)
        !! Solid angle of all triangles over 4 pi: 1 inside of a closed surface and 0 outside.
        !! A. van Oosterom and J. Strackee, IEEE Trans. Biomed. Eng. 30, 125 (1983), eq. (8)
        real(dp), intent(in) :: mesh(:, :, :), x(3)
        real(dp) :: a(3), b(3), c(3), la, lb, lc
        integer :: k
        part = 0
        do k = 1, size(mesh, 3)
            a = mesh(:, 1, k) - x; b = mesh(:, 2, k) - x; c = mesh(:, 3, k) - x
            la = norm2(a); lb = norm2(b); lc = norm2(c)
            part = part + atan2(a(1)*(b(2)*c(3) - b(3)*c(2)) + a(2)*(b(3)*c(1) - b(1)*c(3)) &
                + a(3)*(b(1)*c(2) - b(2)*c(1)), la*lb*lc + dot_product(a, b)*lc &
                + dot_product(a, c)*lb + dot_product(b, c)*la)
        end do
        part = abs(part)/(2*acos(-1.0_dp))
    end function enclosed

    pure logical function inside(polygon, x)
        !! Parity of the crossings of a horizontal line from x
        real(dp), intent(in) :: polygon(:, :), x(2)
        integer :: k, n
        n = size(polygon, 2)
        inside = .false.
        do k = 1, n
            associate (a => polygon(:, k), b => polygon(:, mod(k, n) + 1))
                if ((a(2) > x(2)) .eqv. (b(2) > x(2))) cycle
                if (x(1) < a(1) + (x(2) - a(2))/(b(2) - a(2))*(b(1) - a(1))) inside = .not. inside
            end associate
        end do
    end function inside

    subroutine bundle_write(path, self, message)
        !! Text form with 17 digits, so that reading it gives the same numbers
        character(*), intent(in) :: path
        type(bundle_t), intent(in) :: self
        character(:), allocatable, intent(out) :: message
        integer :: io, status, k
        message = ''
        open (newunit=io, file=path, status='replace', action='write', iostat=status)
        if (status /= 0) then
            message = 'cannot write '//path
            return
        end if
        write (io, '(a)') '! Plasma bundle, docs/plasma-bundle.md. SI units, temperatures and '// &
            'energies in eV, angles in rad'
        write (io, '(a)') '&bundle', '  version = '//integer_text(bundle_version)
        call text('title', self%title); call text('source', self%source)
        call text('licence', self%licence); call text('device', self%device)
        call value('time', self%time)
        write (io, '(a)') '/'
        if (self%equilibrium /= '') then
            write (io, '(a)') '&equilibrium'
            call text('file', self%equilibrium); call text('format', self%format)
            if (self%cocos /= 0) write (io, '(a)') '  cocos = '//integer_text(self%cocos)
            if (self%rho_boundary < 1) write (io, '(a, es23.16e3)') '  rho_boundary = ', self%rho_boundary
            write (io, '(a)') '/'
        end if
        if (self%coils /= '') then
            write (io, '(a)') '&coils'
            call text('file', self%coils); call list('currents', self%coil_currents)
            write (io, '(a)') '/'
        end if
        do k = 1, size(self%walls)
            write (io, '(a)') '&wall'
            call text('name', self%walls(k)%name); call text('file', self%walls(k)%file)
            call text('format', self%walls(k)%format)
            if (self%walls(k)%file == '') then
                call plain('r', self%walls(k)%outline(1, :)); call plain('z', self%walls(k)%outline(2, :))
            end if
            write (io, '(a)') '/'
        end do
        if (allocated(self%rho)) then
            write (io, '(a)') '&profiles'
            call list('rho', self%rho); call list('density', self%density)
            call list('temperature', self%temperature)
            call list('density_error', self%density_error)
            call list('temperature_error', self%temperature_error)
            call list('zeff', self%zeff); call list('potential', self%potential)
            write (io, '(a)') '/'
        end if
        do k = 1, size(self%ions)
            associate (o => self%ions(k))
                write (io, '(a)') '&ion'
                call text('name', o%name); call value('a', o%a); call value('z', o%z)
                call list('charge', o%charge); call list('density', o%density)
                call list('fast_density', o%fast); call list('temperature', o%temperature)
                call list('rotation', o%rotation); call list('density_error', o%density_error)
                call list('temperature_error', o%temperature_error)
                write (io, '(a)') '/'
            end associate
        end do
        do k = 1, size(self%sources)
            associate (o => self%sources(k))
                write (io, '(a)') '&source'
                call text('name', o%name); call list('electrons', o%electrons)
                call list('ions', o%ions); call list('current', o%current)
                call list('particles', o%particles)
                write (io, '(a)') '/'
            end associate
        end do
        do k = 1, size(self%beams)
            associate (o => self%beams(k))
                write (io, '(a)') '&beam'
                call text('name', o%name); call value('a', o%a); call value('z', o%z)
                call value('energy', o%energy); call value('power', o%power)
                call plain('shares', o%shares); call plain('position', o%position)
                call value('toroidal_angle', o%toroidal_angle)
                call value('poloidal_angle', o%poloidal_angle)
                call value('radius', o%radius); call value('focus', o%focus)
                call value('energy_error', o%energy_error); call value('power_error', o%power_error)
                write (io, '(a)') '/'
            end associate
        end do
        do k = 1, size(self%launchers)
            associate (o => self%launchers(k))
                write (io, '(a)') '&launcher'
                call text('name', o%name); call text('mode', o%mode)
                call value('frequency', o%frequency); call value('power', o%power)
                call plain('position', o%position); call value('toroidal_angle', o%toroidal_angle)
                call value('poloidal_angle', o%poloidal_angle)
                call value('radius', o%radius); call value('focus', o%focus)
                call value('power_error', o%power_error); call value('angle_error', o%angle_error)
                write (io, '(a)') '/'
            end associate
        end do
        do k = 1, size(self%antennas)
            associate (o => self%antennas(k))
                write (io, '(a)') '&antenna'
                call text('name', o%name); call value('frequency', o%frequency)
                call value('power', o%power); call value('power_error', o%power_error)
                write (io, '(a)') '/'
            end associate
        end do
        close (io, iostat=status)
        if (status /= 0) message = 'cannot write '//path
    contains
        subroutine text(name, string)
            !! A quote inside of a string is doubled
            character(*), intent(in) :: name, string
            integer :: i
            if (string == '') return
            write (io, '(a)', advance='no') '  '//name//" = '"
            do i = 1, len_trim(string)
                write (io, '(a)', advance='no') string(i:i)
                if (string(i:i) == "'") write (io, '(a)', advance='no') "'"
            end do
            write (io, '(a)') "'"
        end subroutine text

        subroutine value(name, x)
            character(*), intent(in) :: name
            real(dp), intent(in) :: x
            if (abs(x) > 0) write (io, '(a, es24.16e3)') '  '//name//' = ', x
        end subroutine value

        subroutine list(name, x)
            character(*), intent(in) :: name
            real(dp), allocatable, intent(in) :: x(:)
            if (allocated(x)) call plain(name, x)
        end subroutine list

        subroutine plain(name, x)
            character(*), intent(in) :: name
            real(dp), intent(in) :: x(:)
            write (io, '(a)') '  '//name//' ='
            write (io, '(4x, 4es25.16e3)') x
        end subroutine plain
    end subroutine bundle_write

    pure logical function shared_grid(a, b)
        real(dp), intent(in) :: a(:), b(:)
        shared_grid = size(a) == size(b)
        if (shared_grid) shared_grid = all(abs(a - b) < 1.0e-9_dp)
    end function shared_grid

    pure function lower(text) result(small)
        character(*), intent(in) :: text
        character(len(text)) :: small
        integer :: k
        small = text
        do k = 1, len(text)
            if (text(k:k) >= 'A' .and. text(k:k) <= 'Z') small(k:k) = achar(iachar(text(k:k)) + 32)
        end do
    end function lower

    pure function integer_text(k) result(text)
        integer, intent(in) :: k
        character(:), allocatable :: text
        character(12) :: buffer
        write (buffer, '(i0)') k
        text = trim(buffer)
    end function integer_text

    pure function real_text(x) result(text)
        real(dp), intent(in) :: x
        character(:), allocatable :: text
        character(16) :: buffer
        if (abs(x) >= 1.0e-3_dp .and. abs(x) < 1.0e5_dp) then
            write (buffer, '(f14.4)') x
        else
            write (buffer, '(es12.3)') x
        end if
        text = trim(adjustl(buffer))
    end function real_text
end module milca_bundle
