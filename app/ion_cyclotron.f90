!> Heating by waves near the gyrofrequencies of the ions: full waves in the poloidal plane or on a
!! line across it, and the absorption of every species (docs/ion-cyclotron-waves.md).
!! Usage: ion_cyclotron INPUT, with INPUT a namelist &waves (doc/user/mhd/ion-cyclotron-heating.md,
!! examples/ion-cyclotron).
program ion_cyclotron
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use milca_chart_file, only: chart_file_read
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_ic_dielectric
    use milca_ic_full_wave
    use milca_ic_section
    use milca_power_ledger
    implicit none
    integer, parameter :: most = 8, nodes = 1000, spectrum = 50
    real(dp), parameter :: pi = acos(-1.0_dp)
    character(1024) :: equilibrium = '', arg, reason
    character(8) :: name(most) = ''
    ! Solov'ev equilibrium without a file: R0 [m], half width [m], elongation, B at R0 [T], q
    real(dp) :: major = 0, minor = 0, elongation = 1, field = 0, safety = 1
    ! Species, the first one is the electrons: charge, mass number, values at equidistant rho from 0
    ! to 1 of density [m^-3] and temperature [eV], highest harmonic
    real(dp) :: charge(most) = 0, mass(most) = 0
    real(dp) :: density(nodes, most) = -1, temperature(nodes, most) = -1
    integer :: harmonics(most) = 4
    real(dp) :: collisions(most) = 0 !! Rate over omega that widens the resonances
    ! Frequency [Hz], power [MW], toroidal mode numbers and their shares of the power
    real(dp) :: frequency = 0, power = 1, share(spectrum) = 0
    integer :: toroidal(spectrum) = 0
    ! Antenna: label rho, or R [m] of a straight one, height [m], centre Z [m], width in rho or [m]
    real(dp) :: antenna_rho = 0, antenna_r = 0, antenna_height = 1, antenna_z = 0, &
        antenna_width = 0.02_dp
    ! Wall rho, length of the density outside of the edge in rho, where the vacuum begins [m^-3]
    real(dp) :: wall = 1.1_dp, decay = 0.02_dp, vacuum = 0
    ! Waves along R and Z, 1: line along R at the height `line` [m], angle [deg] of the plane
    integer :: modes(2) = [64, 64]
    real(dp) :: line = 0, angle = 0
    ! Width of the resonance over omega, 0: that of the mesh
    real(dp) :: width = 0
    !> Tensor at the mean wave number of field and current, or at that of the field
    logical :: centred = .true.
    !> Numerical error of the shares from a second solution with three quarters of the waves
    logical :: errors = .true.
    integer :: shells = 20
    character(1024) :: fields_file = ''
    namelist /waves/ equilibrium, major, minor, elongation, field, safety, name, charge, mass, &
        density, temperature, harmonics, collisions, frequency, power, toroidal, share, antenna_rho, &
        antenna_r, antenna_height, antenna_z, antenna_width, wall, decay, vacuum, modes, line, &
        angle, width, shells, centred, errors, fields_file
    class(flux_equilibrium_t), allocatable, target :: source
    class(ic_geometry_t), allocatable :: geometry
    type(ic_solovev_t) :: solovev
    type(ic_chart_t) :: chart
    type(ic_species_t), allocatable :: species(:)
    type(ic_profiles_t) :: profiles
    type(ic_plane_t), allocatable :: plane(:)
    type(ic_plane_t) :: coarse_plane
    type(ic_wave_t), allocatable :: wave(:)
    type(ic_wave_t) :: coarse
    real(dp), allocatable :: edges(:), volume(:), deposit(:, :), part(:, :), rho(:, :)
    real(dp), allocatable :: parts(:, :), change(:, :)
    real(dp) :: unit
    logical :: axisymmetric
    integer :: io, status, i, k, s, n, ns, nt, nfp
    if (command_argument_count() /= 1) call fail('usage: ion_cyclotron INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=waves, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist waves: '//trim(reason))
    close (io)
    ns = count(mass > 0) + 1
    n = count(density(:, 1) >= 0)
    if (ns < 2 .or. .not. charge(1) < 0) call fail('the first species has to be the electrons')
    if (n < 2) call fail('density and temperature need at least two values')
    do s = 1, ns
        if (count(density(:, s) >= 0) /= n .or. count(temperature(:, s) > 0) /= n) &
            call fail('density and temperature need the same number of values for every species')
    end do
    if (any(abs(matmul(density(:n, :ns), charge(:ns))) > 1.0e-6_dp*maxval(density(:n, 1)))) &
        call fail('the charges do not add up to zero')
    if (.not. (frequency > 0 .and. power > 0 .and. shells > 1)) &
        call fail('frequency, power and shells must be positive')
    nt = count(share > 0)
    if (nt == 0) then
        nt = 1; share(1) = 1
    end if
    share = share/sum(share(:nt))
    if (len_trim(equilibrium) > 0) then
        call chart_file_read(trim(equilibrium), source, nfp, unit, axisymmetric, status, reason)
        if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
        if (.not. axisymmetric .and. modes(2) > 1) &
            call fail('one toroidal mode needs an axisymmetric field: use a line, modes(2) = 1')
        call ic_chart(source, merge(1, nfp, axisymmetric), unit, angle*pi/180, axisymmetric, chart)
        allocate (geometry, source=chart)
    else
        if (.not. (major > 0 .and. minor > 0 .and. minor < major .and. abs(field) > 0)) &
            call fail('equilibrium, or major, minor and field of the Solov''ev equilibrium')
        solovev = ic_solovev_t(major, minor, elongation, field, safety)
        allocate (geometry, source=solovev)
    end if
    allocate (species(ns))
    species(1) = ic_species_t(-1.0_dp, IC_ME, 2, collisions(1))
    do s = 2, ns
        species(s) = ic_species_t(charge(s), mass(s)*IC_U, harmonics(s), collisions(s))
    end do
    profiles%density = density(:n, :ns); profiles%parallel = temperature(:n, :ns)
    profiles%perpendicular = temperature(:n, :ns)
    profiles%decay = decay; profiles%lowest = vacuum; profiles%wall = wall
    allocate (edges(0:shells), source=[(k/real(shells, dp), k=0, shells)])
    allocate (volume(shells), deposit(ns + 1, shells), part(ns + 1, shells), parts(ns + 1, nt), change(ns + 1, nt))
    allocate (plane(nt), wave(nt))
    print '(a)', '#  mode  defect  unresolved  shares of the species'
    deposit = 0
    do i = 1, nt
        ! The last one leaves its rho for write_fields
        if (errors) call solve_wave(i, merge(2*nint(0.375_dp*modes), 1, modes > 1), coarse_plane, coarse)
        call solve_wave(i, modes, plane(i), wave(i))
        if (modes(2) > 1) then
            call ic_shares(geometry, plane(i), edges, wave(i)%power, volume, part)
            deposit = deposit + share(i)*part
        end if
        parts(:, i) = wave(i)%share
        if (errors) change(:, i) = coarse%share - wave(i)%share
        print '(i7, 2es10.2, *(f9.5))', toroidal(i), wave(i)%defect, wave(i)%unresolved, &
            wave(i)%share(:ns)
    end do
    if (len_trim(fields_file) > 0) call write_fields()
    parts(:, 1) = matmul(parts, share(:nt))
    print '(a)', '# species, share of the absorbed power'
    do s = 1, ns
        print '(a8, f10.5)', label(s), parts(s, 1)
    end do
    ! Power moves from one species to another, so the largest change stands for all of them: that of
    ! one can vanish by chance. The resonances are as wide as a cell, and where this limits the
    ! solution the error falls with the first power of the waves and is three times the change
    if (errors) print '(a, f10.5)', '# numerical error of the shares', &
        3*maxval(abs(matmul(change, share(:nt))))
    if (modes(2) > 1) call report()
contains
    subroutine solve_wave(i, modes, plane, wave)
        integer, intent(in) :: i, modes(2)
        type(ic_plane_t), intent(out) :: plane
        type(ic_wave_t), intent(out) :: wave
        type(ic_contour_t) :: edge
        type(ic_antenna_t) :: antenna
        real(dp) :: corner(2), extent(2), low(2), high(2), b(3), label
        integer :: k
        ! Box around the wall, which ends half a cell before the box does
        call geometry%contour(1.0_dp, 400, edge)
        low = minval(edge%at, 2); high = maxval(edge%at, 2)
        call outwards(low, high)
        corner = low; extent = high - low
        if (modes(2) == 1) then
            corner(2) = line - 0.5_dp; extent(2) = 1
        end if
        call ic_plane(corner, extent, modes, species, 2*pi*frequency, real(toroidal(i), dp), plane)
        ! Change of the gyrofrequency over omega in a cell
        plane%width = width; plane%centred = centred
        call geometry%place([0.5_dp*(low(1) + high(1)), line], label, b)
        if (.not. width > 0) plane%width = extent(1)/(2*modes(1))/(0.5_dp*(low(1) + high(1)))
        antenna = ic_antenna_t(antenna_rho, antenna_r, antenna_z, antenna_width, antenna_height)
        call ic_fill(geometry, profiles, antenna, plane, rho)
        if (.not. maxval(abs(plane%current)) > 1.0e-3_dp) call fail('no antenna inside the wall')
        call ic_solve(plane, wave)
        if (wave%status /= 0) call fail('equations of the wave')
        k = count(.not. ieee_finite(wave%share))
        if (k > 0) call fail('field of the wave')
    end subroutine solve_wave

    elemental logical function ieee_finite(x)
        real(dp), intent(in) :: x
        ieee_finite = abs(x) <= huge(x)
    end function ieee_finite

    subroutine outwards(low, high)
        ! From the box of the edge to that of the wall
        real(dp), intent(inout) :: low(2), high(2)
        real(dp) :: step(2), label, b(3), from(2)
        integer :: k, c, side
        from = (low + high)/2; step = high - low
        do c = 1, 2
            do side = -1, 1, 2
                k = 0
                do
                    associate (at => from + side*(0.5_dp + 0.002_dp*k)*step*merge(1, 0, [1, 2] == c))
                        call geometry%place(at, label, b)
                        if (side < 0) low(c) = at(c)
                        if (side > 0) high(c) = at(c)
                    end associate
                    if (label > wall .or. k > 500) exit
                    k = k + 1
                end do
            end do
        end do
        step = (high - low)*0.01_dp
        low = low - step; high = high + step
    end subroutine outwards

    subroutine report()
        !! Profiles of the heating and the ledger
        type(power_ledger_t) :: ledger
        real(dp) :: inside
        integer :: k, s
        integer, parameter :: absent(*) = [P_ELECTRON_CYCLOTRON, P_OTHER, P_CHARGED, P_PROMPT, &
            P_COLLISIONAL, P_EXCHANGE, P_THERMALISED, P_BEAM, P_SHINE, P_MISSED, P_FAST_BORN, &
            P_TO_ELECTRONS, P_TO_IONS, W_FAST, DW_FAST]
        print '(a)', '# power density [W/m^3] absorbed by every species, power up to the edge of the '// &
            'shell over that of the wave'
        print '(a, *(a14))', '#   rho  ', [(label(s), s=1, ns)], [(label(s), s=1, ns)]
        do k = 1, shells
            print '(f8.4, *(es14.5))', (edges(k - 1) + edges(k))/2, &
                power*1.0e6_dp*deposit(:ns, k)/volume(k), sum(deposit(:ns, :k), 2)
        end do
        inside = sum(deposit(:ns, :))
        print '(a, f9.6)', '# share of the absorbed power outside of the edge', 1 - inside
        ledger%title = trim(arg)
        do k = 1, size(absent)
            call ledger%set(absent(k), 0.0_dp, ORIGIN_NEGLECTED)
        end do
        call ledger%set(P_ION_CYCLOTRON, power, ORIGIN_GIVEN)
        call ledger%set(P_UNABSORBED, power*(1 - inside))
        call ledger%set(P_DIRECT, power*inside)
        call ledger%write(output_unit)
    end subroutine report

    subroutine write_fields()
        !! Points of the plane with E_R, E_phi, E_Z for 1 W of every mode and the absorbed powers
        integer :: i, j, k, io, m(2)
        open (newunit=io, file=trim(fields_file), status='replace', action='write', iostat=status)
        if (status /= 0) call fail('cannot write '//trim(fields_file))
        write (io, '(a)') '# mode R[m] Z[m] rho Re,Im E_R E_phi E_Z [V/m], power of the species [1/m^3]'
        do k = 1, nt
            m = ubound(plane(k)%region)
            do j = 1, m(2)
                do i = 1, m(1)
                    write (io, '(i6, *(es14.5))') toroidal(k), plane(k)%corner + plane(k)%size &
                        *([i, j] - 0.5_dp)/m, rho(i, j), wave(k)%field(:, i, j), &
                        wave(k)%power(:ns, i, j)
                end do
            end do
        end do
        close (io)
    end subroutine write_fields

    pure function label(s) result(text)
        integer, intent(in) :: s
        character(8) :: text
        text = name(s)
        if (len_trim(text) == 0) write (text, '(a, i0)') 'species', s
    end function label

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'ion_cyclotron: '//message
        error stop 1
    end subroutine fail
end program ion_cyclotron
