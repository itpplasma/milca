!> Heating by waves near the gyrofrequencies of the ions: full waves in the poloidal plane or on a
!! line across it, absorption of every species, and the distribution of the ions that they heat
!! (docs/ion-cyclotron-waves.md).
!! Usage: ion_cyclotron INPUT, with INPUT a namelist &waves (doc/user/mhd/ion-cyclotron-heating.md,
!! examples/ion-cyclotron).
program ion_cyclotron
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use milca_chart_file, only: chart_file_read
    use milca_fast_ions, only: fast_ion_profiles_t, fast_ion_profiles, fast_ion_write
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_ic_dielectric
    use milca_ic_full_wave
    use milca_ic_section
    use milca_ic_tail
    use milca_power_ledger
    implicit none
    integer, parameter :: most = 8, nodes = 1000, spectrum = 50
    real(dp), parameter :: pi = acos(-1.0_dp)
    character(1024) :: equilibrium = '', arg, reason
    character(8) :: name(most) = ''
    ! Solov'ev equilibrium without a file: R0 [m], half width [m], elongation, B at R0 [T], q
    real(dp) :: major = 0, minor = 0, elongation = 1, field = 0, safety = 1
    ! Species, the first one is the electrons: charge, mass number, values at equidistant rho from 0
    ! to 1 of density [m^-3] and temperature [eV], highest harmonic, solve for its distribution
    real(dp) :: charge(most) = 0, mass(most) = 0
    real(dp) :: density(nodes, most) = -1, temperature(nodes, most) = -1
    integer :: harmonics(most) = 4
    real(dp) :: collisions(most) = 0 !! Rate over omega that widens the resonances
    logical :: tail(most) = .false.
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
    ! Shells of the profiles, points of a surface for the tails, most repetitions of wave and tails
    integer :: shells = 20, angles = 256, rounds = 10
    character(1024) :: fields_file = '', profiles_file = ''
    namelist /waves/ equilibrium, major, minor, elongation, field, safety, name, charge, mass, &
        density, temperature, harmonics, collisions, tail, frequency, power, toroidal, share, antenna_rho, &
        antenna_r, antenna_height, antenna_z, antenna_width, wall, decay, vacuum, modes, line, &
        angle, width, shells, angles, rounds, centred, errors, fields_file, &
        profiles_file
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
    type(tail_result_t), allocatable :: tails(:, :)
    real(dp), allocatable :: edges(:), volume(:), deposit(:, :), part(:, :), rho(:, :), fine_rho(:, :)
    real(dp), allocatable :: parts(:, :), change(:, :)
    real(dp) :: unit, hottest, before
    logical :: axisymmetric
    integer :: io, status, i, k, s, n, ns, nt, nfp, round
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
    if (any(tail(:ns)) .and. modes(2) == 1) call fail('a tail needs the plane, modes(2) > 1')
    if (len_trim(profiles_file) > 0 .and. len_trim(equilibrium) == 0) &
        call fail('profiles_file has rho of the toroidal flux: give an equilibrium')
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
    allocate (plane(nt), wave(nt), tails(ns, shells))
    print '(a)', '# round  mode  defect  unresolved  shares of the species'
    hottest = 0
    do round = 1, merge(rounds, 1, any(tail(:ns)))
        deposit = 0
        do i = 1, nt
            call solve_wave(i, modes, plane(i), wave(i))
            if (modes(2) > 1) then
                call ic_shares(geometry, plane(i), edges, wave(i)%power, volume, part)
                deposit = deposit + share(i)*part
            end if
            parts(:, i) = wave(i)%share
            print '(i3, i7, 2es10.2, *(f9.5))', round, toroidal(i), wave(i)%defect, &
                wave(i)%unresolved, wave(i)%share(:ns)
        end do
        if (.not. any(tail(:ns))) exit
        before = hottest
        call solve_tails()
        hottest = maxval(profiles%perpendicular)
        if (abs(hottest - before) < 1.0e-3_dp*hottest) exit
    end do
    if (any(tail(:ns)) .and. round > rounds) &
        call fail('wave and distribution do not settle: more rounds')
    if (errors) then
        fine_rho = rho ! for write_fields
        do i = 1, nt
            call solve_wave(i, merge(2*nint(0.375_dp*modes), 1, modes > 1), coarse_plane, coarse)
            change(:, i) = coarse%share - wave(i)%share
        end do
        rho = fine_rho
    end if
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

    subroutine solve_tails()
        !! Distribution in every shell for the power of the wave, with the plasma at its centre
        type(ic_contour_t) :: c
        type(tail_surface_t) :: surface
        type(tail_background_t) :: back(ns)
        type(tail_wave_t) :: lines(nt)
        type(tail_grid_t) :: grid
        real(dp) :: mean(shells, 2), here(ns), par(ns), per(ns), step, rho
        integer :: k, s, j, i, other
        do s = 2, ns
            if (.not. tail(s)) cycle
            do k = 1, shells
                rho = (edges(k - 1) + edges(k))/2
                call geometry%contour(rho, angles, c)
                call profiles%at(rho, here, par, per)
                surface = tail_surface(reshape(norm2(c%b, 1), [angles, 1]), &
                    reshape(c%weight, [angles, 1]), reshape(c%slope, [angles, 1]))
                if (.not. deposit(s, k) > 0) call fail('no power to the tail of '//trim(label(s))// &
                    ' in a shell: more modes or fewer shells')
                other = 0
                do j = 1, ns
                    if (j == s) cycle
                    other = other + 1
                    back(other) = tail_background(species(j), here(j), given(j, rho), here(1), &
                        par(1), species(s))
                end do
                do i = 1, nt
                    lines(i) = surface_wave(i, s, c)
                end do
                grid = tail_grid_t()
                ! The mesh from the heating can end before the tail does, mostly at higher harmonics
                do i = 1, 5
                    call tail_solve(species(s), here(s), back(:other), surface, lines, grid, tails(s, k), &
                        power*1.0e6_dp*deposit(s, k)/volume(k))
                    if (tails(s, k)%status /= 0 .or. tails(s, k)%largest < 1.0e-5_dp) exit
                    grid%largest = 1.5_dp*species(s)%mass*maxval(tails(s, k)%edge_v)**2/2/IC_E
                    grid%speeds = nint(1.25_dp*grid%speeds)
                end do
                if (i > 5) call fail('the distribution of '//trim(label(s))//' does not end on the mesh')
                if (tails(s, k)%status /= 0) then
                    print '(a, i3, a, a)', '# shell', k, ' without a steady distribution of ', label(s)
                    call fail('no steady distribution')
                end if
                mean(k, :) = [tails(s, k)%parallel, tails(s, k)%perpendicular]/(here(s)*IC_E)
            end do
            ! Effective temperatures of the ions at the nodes of the profiles for the next wave
            do j = 1, n
                step = (j - 1)*shells/real(n - 1, dp) + 0.5_dp
                k = max(1, min(int(step), shells - 1)); step = max(0.0_dp, min(1.0_dp, step - k))
                profiles%parallel(j, s) = (1 - step)*mean(k, 1) + step*mean(k + 1, 1)
                profiles%perpendicular(j, s) = (1 - step)*mean(k, 2) + step*mean(k + 1, 2)
            end do
        end do
    end subroutine solve_tails

    type(tail_wave_t) function surface_wave(i, s, c) result(w)
        !! Amplitudes along the surface for the ions s, at their harmonic next to resonance there.
        !! The wave number across the field is that of the gradient of the amplitude
        integer, intent(in) :: i, s
        type(ic_contour_t), intent(in) :: c
        complex(dp) :: e(3), de(3, 2), plus, minus, slope(2), turn
        real(dp) :: q(3, 3), low, high, best, r
        integer :: j, k
        low = minval(norm2(c%b, 1)); high = maxval(norm2(c%b, 1))
        w%omega = 2*pi*frequency
        w%harmonic = 1; best = huge(1.0_dp)
        do k = 1, harmonics(s)
            r = w%omega*species(s)%mass/(k*species(s)%charge*IC_E)
            if (max(low - r, r - high) < best) then
                best = max(low - r, r - high); w%harmonic = k
            end if
        end do
        r = sum(c%at(1, :))/size(c%at, 2)
        w%parallel = max(abs(toroidal(i)/r), plane(i)%width*w%omega &
            /sqrt(2*maxval(profiles%parallel(:, s))*IC_E/species(s)%mass))
        allocate (w%plus(angles), w%minus(angles), w%perpendicular(angles))
        !$omp parallel do default(none) shared(c, plane, wave, i, w, angles, share) &
        !$omp private(e, de, plus, minus, slope, turn, q)
        do j = 1, angles
            call ic_field(plane(i), wave(i), c%at(:, j), e, de)
            q = ic_axes(c%b(:, j))
            plus = (e(1) + (0, 1)*e(2))/sqrt(2.0_dp)
            minus = (e(1) - (0, 1)*e(2))/sqrt(2.0_dp)
            ! Derivatives of E+ along the axes across the field, within the plane
            slope = matmul((de(1, :) + (0, 1)*de(2, :))/sqrt(2.0_dp), q([1, 3], 1:2))
            w%plus(j) = abs(plus)*sqrt(share(i))
            w%perpendicular(j) = min(sqrt(sum(abs(slope)**2))/max(abs(plus), tiny(1.0_dp)), &
                plane(i)%modes(1)*pi/plane(i)%size(1))
            ! E- in the phase exp(2 i phi) of the gyration for a wave at the angle phi
            turn = (slope(1) + (0, 1)*slope(2))*conjg(slope(1) - (0, 1)*slope(2))
            turn = turn/max(abs(turn), tiny(1.0_dp))
            w%minus(j) = real(conjg(plus)*minus*turn)/max(abs(plus), tiny(1.0_dp))*sqrt(share(i))
        end do
        !$omp end parallel do
    end function surface_wave

    type(fast_ion_profiles_t) function tail_profiles() result(o)
        !! Ions with a tail as the source of fast ions of the transport: what they give to electrons and
        !! ions, and their pressures above those at the temperature of the input. The ions stay in the
        !! density of the plasma
        real(dp) :: here(ns), par(ns), per(ns), thermal
        integer :: k, s
        o = fast_ion_profiles(edges, volume)
        do s = 2, ns
            if (.not. tail(s)) cycle
            o%power = o%power + power*1.0e6_dp*sum(deposit(s, :))
            do k = 1, shells
                call profiles%at((edges(k - 1) + edges(k))/2, here, par, per)
                thermal = here(s)*IC_E*given(s, (edges(k - 1) + edges(k))/2)
                ! The electrons are the first partner
                o%electrons(k) = o%electrons(k) + tails(s, k)%collisional(1)
                o%ions(k) = o%ions(k) + sum(tails(s, k)%collisional(2:))
                o%parallel(k) = o%parallel(k) + tails(s, k)%parallel - thermal
                o%perpendicular(k) = o%perpendicular(k) + tails(s, k)%perpendicular - thermal
            end do
        end do
    end function tail_profiles

    pure real(dp) function given(s, rho)
        !! Temperature of the input [eV]
        integer, intent(in) :: s
        real(dp), intent(in) :: rho
        real(dp) :: y
        integer :: i
        y = rho*(n - 1)
        i = min(int(y), n - 2); y = y - i
        given = (1 - y)*temperature(i + 1, s) + y*temperature(i + 2, s)
    end function given

    subroutine report()
        !! Profiles of the heating, power to electrons and ions, and the ledger
        type(power_ledger_t) :: ledger
        type(fast_ion_profiles_t) :: fast
        real(dp) :: density, inside, thermal(ns)
        integer :: k, s
        integer, parameter :: absent(*) = [P_ELECTRON_CYCLOTRON, P_OTHER, P_CHARGED, P_PROMPT, &
            P_COLLISIONAL, P_EXCHANGE, P_THERMALISED, P_BEAM, P_SHINE, P_MISSED]
        fast = tail_profiles()
        ! Absorbed by Maxwellians
        thermal = merge(0.0_dp, 1.0_dp, tail(:ns))
        print '(a)', '# power density [W/m^3] absorbed by every species, power up to the edge of the '// &
            'shell over that of the wave, power densities to electrons and ions with the tails, '// &
            'energy density of the tails [J/m^3], squared field for that power over that of the wave'
        print '(a, *(a14))', '#   rho  ', [(label(s), s=1, ns)], [(label(s), s=1, ns)], &
            'to electrons', 'to ions', 'energy', (adjustr('field '//label(s)), s=2, ns)
        do k = 1, shells
            density = power*1.0e6_dp/volume(k)
            print '(f8.4, *(es14.5))', (edges(k - 1) + edges(k))/2, density*deposit(:ns, k), &
                sum(deposit(:ns, :k), 2), density*deposit(1, k) + fast%electrons(k), &
                density*sum(deposit(2:ns, k)*thermal(2:)) + fast%ions(k), &
                fast%parallel(k)/2 + fast%perpendicular(k), merge(tails(2:ns, k)%factor &
                /(1.0e6_dp*power), 0.0_dp, tail(2:ns))
        end do
        inside = sum(deposit(:ns, :))
        print '(a, f9.6)', '# share of the absorbed power outside of the edge', 1 - inside
        ledger%title = trim(arg)
        do k = 1, size(absent)
            call ledger%set(absent(k), 0.0_dp, ORIGIN_NEGLECTED)
        end do
        call ledger%set(DW_FAST, 0.0_dp, ORIGIN_GIVEN)
        call ledger%set(P_ION_CYCLOTRON, power, ORIGIN_GIVEN)
        call ledger%set(P_UNABSORBED, power*(1 - inside))
        call ledger%set(P_DIRECT, power*sum(matmul(thermal, deposit(:ns, :))))
        call ledger%set(P_FAST_BORN, fast%power/1.0e6_dp)
        call ledger%set(P_TO_ELECTRONS, sum(fast%electrons*volume)/1.0e6_dp)
        call ledger%set(P_TO_IONS, sum(fast%ions*volume)/1.0e6_dp)
        call ledger%set(W_FAST, sum((fast%parallel/2 + fast%perpendicular)*volume)/1.0e6_dp)
        call ledger%write(output_unit, tolerance=1.0e-9_dp) ! that of the tails
        if (len_trim(profiles_file) == 0) return
        call fast_ion_write(fast, trim(profiles_file), status)
        if (status /= 0) call fail('cannot write '//trim(profiles_file))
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
