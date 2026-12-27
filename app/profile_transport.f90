!! Steady profiles of T_e, T_i and n_e on nested flux surfaces (docs/profile-transport.md)
!!
!! Usage: profile_transport INPUT, with INPUT a namelist &profiles in SI units and eV
!! (doc/user/mhd/profile-transport.md, examples/profile-transport).
program profile_transport
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse, geometry_chart, &
        geometry_table, interpolate
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_neoclassical_chart, only: neoclassical_options_t, neoclassical_surface_t
    use milca_profile_kinetic, only: profile_solve_kinetic, kinetic_faces, KINETIC_OK, &
        KINETIC_NO_LAW, KINETIC_NEGATIVE, KINETIC_NOT_SETTLED
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, profile_observables, profile_fluxes, input_name, observable_name, &
        term_name, inputs, observables, terms
    implicit none
    integer, parameter :: columns = 10
    !> Root mean square of ln(model/measurement) at rho = 0.4 (docs/profile-transport.md)
    real(dp), parameter :: measured(2) = [0.25_dp, 0.58_dp]
    character(1024) :: equilibrium = '', table = '', arg, reason
    ! Plasma: a VMEC file, a table or ellipses
    real(dp) :: major = 0, minor = 0, elongation = 1, field = 0, iota(10) = 0, edge = 1
    integer :: cells = 100
    logical :: solve_density = .false.
    ! Density as coefficients in s [m^-3], heating [W] and particles [1/s] in Gaussians of rho
    real(dp) :: density(10) = 0, power_e = 0, power_i = 0, width_e = 0.4_dp, width_i = 0.4_dp
    real(dp) :: particles = 0, width_n = 0.4_dp, edge_te = 100, edge_ti = 100, centre = 5.0e3_dp
    type(profile_model_t) :: model
    ! Standard deviations of the logarithms: heating (2), density, edge temperatures (2), then
    ! the published range of thresholds, stiffness and collisional laws
    real(dp) :: spread_input(inputs) = [0.1_dp, 0.1_dp, 0.05_dp, 0.1_dp, 0.1_dp, 0.3_dp, &
        0.68_dp, 0.25_dp, 0.92_dp, 0.69_dp, 0.2_dp, 0.69_dp, 0.0_dp, 0.1_dp, 0.1_dp, 0.05_dp, &
        0.0_dp]
    ! Drift kinetics at kinetic_radii radii in place of the closed collisional laws
    integer :: kinetic_radii = 0, boozer(2) = [16, 12]
    real(dp) :: kinetic_tolerance = 1.0e-2_dp
    type(neoclassical_options_t) :: neoclassical
    namelist /profiles/ kinetic_radii, boozer, kinetic_tolerance, neoclassical, &
        equilibrium, table, major, minor, elongation, field, iota, edge, cells, &
        solve_density, density, power_e, power_i, width_e, width_i, particles, width_n, edge_te, &
        edge_ti, centre, model, spread_input
    logical, parameter :: from_input(inputs) = [.true., .true., .true., .true., .true., &
        .false., .false., .false., .false., .false., .false., .false., .true., .false., &
        .false., .false., .true.]
    type(vmec_flux_t) :: eq
    type(profile_geometry_t) :: g, half
    type(profile_input_t) :: input, factors
    type(profile_state_t) :: state, coarse
    real(dp), allocatable :: rows(:, :), flux(:, :, :), source(:, :), error(:, :, :)
    real(dp) :: value(observables), change(observables, inputs), rough(observables), &
        unused(observables, inputs), radiated
    integer :: k, i, st, io
    integer(8) :: t0, t1, rate
    if (command_argument_count() /= 1) call fail('usage: profile_transport INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=profiles, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist profiles: '//trim(reason))
    close (io)
    if (cells < 8 .or. mod(cells, 2) /= 0) call fail('cells has to be even and at least 8')
    if (min(edge_te, edge_ti) <= 0) call fail('the edge temperatures have to be positive')
    if (equilibrium /= '') then
        call vmec_flux_read(trim(equilibrium), 1.0_dp, eq, st, reason)
        if (st /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    else if (table /= '') then
        call read_table()
    end if
    call build(cells, g, input)
    call profile_solve(g, model, input, centre, coarse)
    if (coarse%status /= 0) call fail('no steady state found')
    call system_clock(t0, rate)
    if (kinetic_radii > 0) then
        call kinetic_state()
    else
        call profile_solve(g, model, input, centre, state)
    end if
    call system_clock(t1)
    call profile_observables(g, model, input, state, value, change)
    allocate (flux(3, terms, cells), source(2, 0:cells))
    call profile_fluxes(g, model, input, state, flux, source, radiated)
    factors = input
    call build(cells/2, half, input)
    ! A face of the half grid lies in the middle between two faces 2 j - 1 and 2 j
    if (allocated(factors%drift)) input%drift = (factors%drift(1::2) + factors%drift(2::2))/2
    if (allocated(factors%kinetic)) &
        input%kinetic = (factors%kinetic(:, 1::2) + factors%kinetic(:, 2::2))/2
    call profile_solve(half, model, input, centre, coarse)
    if (coarse%status /= 0) call fail('no steady state found on half of the cells')
    call profile_observables(half, model, input, coarse, rough, unused)

    ! Second order: a third of the change between both grids. Independent deviations add up
    allocate (error(3, 0:cells, 3))
    do k = 0, cells
        i = k/2
        error(:, k, 1) = abs(state%u(:, k) - (coarse%u(:, i) + mod(k, 2) &
            *(coarse%u(:, min(i + 1, cells/2)) - coarse%u(:, i))/2))/3
        if (mod(k, 2) == 1) error(:, k, 1) = error(:, k - 1, 1)
        do i = 1, 3
            error(i, k, 2) = norm2(pack(state%change(i, k, :)*spread_input, from_input))
            error(i, k, 3) = norm2(pack(state%change(i, k, :)*spread_input, .not. from_input))
        end do
    end do
    print '(a)', '# rho, T_e [eV], T_i [eV], n_e [m^-3], relative errors of T_e and T_i: '// &
        'numerical, input, model'
    do k = 0, cells, max(1, cells/20)
        print '(f7.4, 3es12.4, 6es9.1)', g%rho(k), exp(state%u(:, k)), error(1, k, :), &
            error(2, k, :)
    end do
    print '(/, a)', '# Power through the surface near rho = edge/2 and the outermost one [W]'
    do i = 1, terms
        if (any(flux(:, i, :) /= 0)) print '(a, t26, 2(a, 2es12.3))', term_name(i), &
            'electrons', flux(1, i, [cells/2, cells]), '   ions', flux(2, i, [cells/2, cells])
    end do
    print '(a, es12.4)', 'heating power          ', value(6)
    print '(a, es12.4)', 'radiated power         ', radiated
    print '(a, es12.4)', 'through the edge       ', sum(flux(:2, :, cells)) + sum(source(:, cells))
    print '(a, es9.1)', 'relative balance error ', &
        (sum(flux(:2, :, cells)) + sum(source(:, cells)) + radiated)/value(6) - 1
    print '(/, a)', '# Value, relative errors: numerical, input, model, largest contribution'
    do k = 1, observables
        i = maxloc(abs(change(k, :)*spread_input), 1)
        if (value(k) > 0) print '(a, t26, es12.4, 3es10.1, 3x, a)', observable_name(k), value(k), &
            abs(value(k)/rough(k) - 1)/3, &
            norm2(pack(change(k, :)*spread_input, from_input)), &
            norm2(pack(change(k, :)*spread_input, .not. from_input)), trim(input_name(i))
    end do
    print '(a, 2f5.2, a)', 'Relative scatter of T_e and T_i of the default turbulence against '// &
        'tokamak discharges ', measured, ', a factor of 2 too cold in a stellarator'
    print '(a, i0, a, f7.2, a)', 'Newton steps ', state%steps, ', time ', &
        1.0e3_dp*(t1 - t0)/real(rate, dp), ' ms'
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'profile_transport: '//message
        error stop 1
    end subroutine fail

    subroutine kinetic_state()
        !! Steady state with the drift-kinetic heat flux, and the solutions at its radii
        type(sfl_flux_t) :: chart
        type(neoclassical_surface_t) :: solved(kinetic_radii)
        integer :: face(kinetic_radii), j
        real(dp) :: last
        if (equilibrium == '' .or. kinetic_radii < 2) &
            call fail('kinetic_radii has to be 2 or more, with equilibrium')
        call sfl_flux_init(chart, eq, SFL_BOOZER, eq%state%nfp, 51, boozer(1), boozer(2), &
            4*boozer(1) + 1, 4*boozer(2) + 1, st)
        if (st /= 0) call fail('Boozer angles')
        face = kinetic_faces(cells, kinetic_radii)
        call profile_solve_kinetic(chart, eq%state%nfp, eq%b0, g, model, input, centre, &
            neoclassical, face, kinetic_tolerance, state, solved, last, st)
        if (st == KINETIC_NO_LAW) &
            call fail('drift kinetics in a stellarator needs model%ripple > 0')
        if (st == KINETIC_NEGATIVE) call fail('the drift-kinetic heat flux runs up a gradient')
        if (st == KINETIC_NOT_SETTLED) call fail('the drift-kinetic fluxes did not settle')
        if (st /= KINETIC_OK) call fail('no steady state with drift kinetics')
        print '(a)', '# Drift kinetics: rho, flux over that of the closed laws '// &
            '(electrons, ions), <j.B> [T A/m^2], dPhi/drho [V], '// &
            'particle flux [m^-2 s^-1]'
        do j = 1, kinetic_radii
            print '(f7.4, 5es12.4)', (face(j) - 0.5_dp)*edge/cells, input%kinetic(:, face(j)), &
                solved(j)%parallel, solved(j)%potential, solved(j)%particle(1)
        end do
        print '(a, es9.1, /)', 'last change of ln T and ln n ', last
    end subroutine kinetic_state

    subroutine read_table()
        !! Columns: rho, V' [m^3], <|grad rho|^2> [m^-2], r [m], q, n_e, power densities into
        !! electrons, ions and out by radiation [W/m^3], particles [m^-3 s^-1]
        real(dp) :: row(columns)
        real(dp), allocatable :: grown(:, :)
        character(1024) :: line
        allocate (rows(columns, 0))
        open (newunit=io, file=trim(table), status='old', action='read', iostat=st)
        if (st /= 0) call fail('cannot open '//trim(table))
        do
            read (io, '(a)', iostat=st) line
            if (st /= 0) exit
            if (line == '' .or. adjustl(line(1:1)) == '#') cycle
            read (line, *, iostat=st) row
            if (st /= 0) call fail(trim(table)//': ten numbers per line')
            grown = reshape([rows, row], [columns, size(rows, 2) + 1])
            call move_alloc(grown, rows)
        end do
        close (io)
        if (size(rows, 2) < 2) call fail(trim(table)//': two lines at least')
        if (rows(1, 1) <= 0 .or. any(rows(1, 2:) <= rows(1, :size(rows, 2) - 1))) &
            call fail(trim(table)//': rho has to be positive and to rise')
    end subroutine read_table

    subroutine build(n, geometry, data)
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: geometry
        type(profile_input_t), intent(out) :: data
        integer :: j
        allocate (data%heat_e(0:n), data%heat_i(0:n), data%loss(0:n), data%density(0:n), &
            data%particles(0:n), source=0.0_dp)
        if (equilibrium /= '') then
            call geometry_chart(eq, eq%state%nfp, eq%b0, major_of(), n, edge, geometry, st)
            if (st /= 0) call fail('averages over the flux surfaces')
        else if (table /= '') then
            call geometry_table(major, field, rows(1, :), rows(2, :), rows(3, :), rows(4, :), &
                rows(5, :), n, edge, geometry)
            do j = 0, n
                associate (at => geometry%rho(j))
                    data%density(j) = interpolate(rows(1, :), rows(6, :), at)
                    data%heat_e(j) = interpolate(rows(1, :), rows(7, :), at)
                    data%heat_i(j) = interpolate(rows(1, :), rows(8, :), at)
                    data%loss(j) = interpolate(rows(1, :), rows(9, :), at)
                    data%particles(j) = interpolate(rows(1, :), rows(10, :), at)
                end associate
            end do
        else
            if (min(major, minor, field, abs(iota(1))) <= 0) &
                call fail('equilibrium, table or major, minor, field and iota are missing')
            call geometry_ellipse(major, minor, elongation, field, iota, n, edge, geometry)
        end if
        associate (rho => geometry%rho, volume => geometry%volume)
            if (density(1) > 0) data%density = [(dot_product(density, &
                [1.0_dp, rho(j)**[(2*i, i=1, 9)]]), j=0, n)]
            if (.not. all(data%density > 0)) call fail('the density has to be positive')
            data%heat_e = data%heat_e + power_e*shape_of(rho, volume, width_e)
            data%heat_i = data%heat_i + power_i*shape_of(rho, volume, width_i)
            data%particles = data%particles + particles*shape_of(rho, volume, width_n)
        end associate
        data%edge_te = edge_te; data%edge_ti = edge_ti; data%solve_density = solve_density
    end subroutine build

    real(dp) function major_of()
        !! Mean of the axis from the chart unless it is given
        use milca_flux_chart, only: flux_point_t
        type(flux_point_t) :: p
        integer :: j
        major_of = major
        if (major > 0) return
        do j = 1, 16
            call eq%evaluate(1.0e-3_dp, 0.0_dp, 2*acos(-1.0_dp)*j/(16*eq%state%nfp), p)
            major_of = major_of + norm2(p%x(1:2))/16
        end do
    end function major_of

    pure function shape_of(rho, volume, width) result(density_of)
        !! Gaussian of unit integral over the volume
        real(dp), intent(in) :: rho(:), volume(:), width
        real(dp) :: density_of(size(rho))
        density_of = exp(-(rho/width)**2)
        density_of = density_of/sum(density_of*volume)
    end function shape_of
end program profile_transport
