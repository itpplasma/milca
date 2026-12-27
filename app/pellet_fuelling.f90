!> Penetration of a frozen hydrogen pellet into a nested equilibrium and the source of density
!! that it leaves, with their ranges (docs/pellet-fuelling.md).
!! Usage: pellet_fuelling INPUT, with INPUT a namelist &pellets
!! (doc/user/mhd/pellet.md, examples/pellet/tokamak.nml).
program pellet_fuelling
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_ideal_flux_tokamak, only: tokamak_chart_t, tokamak_chart_init
    use milca_vacuum_surfaces, only: psi_grid_t, eqdsk_read
    use milca_flux_line, only: line_plasma_t, line_spread
    use milca_pellet, only: pellet_t, pellet_chart_t, pellet_path_t, &
        pellet_result_t, pellet_chart_build, pellet_path_build, pellet_ablate, &
        pellet_displaced, pellet_cooling, scaled_equilibrium_t
    implicit none
    ! Measured penetration depths are within this factor of the model in two of three shots, the
    ! displacements between 0 and 2 times (8): docs/pellet-fuelling.md, measurements.
    real(dp), parameter :: scatter = 1.3_dp, drift(4) = [0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp]
    ! Exponent x of (2 T/B)^x of the alternative with magnetic field
    real(dp), parameter :: field_alternative = 0.35_dp
    integer, parameter :: nodes = 201
    ! VMEC wout file or G-EQDSK file. scale and field multiply lengths and field of the file.
    character(1024) :: equilibrium = ''
    real(dp) :: scale = 1, field = 1
    ! Points (R [m], Z [m], phi [degree]) of the straight path, launch outside the plasma
    real(dp) :: launch(3) = 0, target(3) = 0
    ! H, D, T or DT, radius [m] of the sphere of the same volume, speed [m/s]
    character(2) :: fuel = 'D'
    real(dp) :: radius = 0, speed = 0
    ! Root of the normalised toroidal flux, electron density [m^-3] and temperature [eV]
    real(dp) :: rho(nodes) = -1, density(nodes) = 0, temperature(nodes) = 0
    ! Relative errors of density, temperature, radius and speed
    real(dp) :: errors(4) = 0
    real(dp) :: field_exponent = 0
    integer :: points = 200, shells = 20
    namelist /pellets/ equilibrium, scale, field, launch, target, fuel, radius, speed, rho, &
        density, temperature, errors, field_exponent, points, shells
    type(scaled_equilibrium_t), target :: eq
    type(pellet_t) :: pellet
    type(line_plasma_t) :: plasma
    type(pellet_chart_t) :: chart
    type(pellet_path_t) :: path, coarse
    type(pellet_result_t) :: out, half, magnetic
    real(dp), allocatable :: source(:, :), label(:), edge(:), volume(:), after(:), cooled(:)
    real(dp) :: drive, lost(4), from(3), to(3), unit, input_error(2), n0, t0
    logical :: axisymmetric
    integer :: nfp, io, status, i, m
    character(1024) :: arg, reason
    if (command_argument_count() /= 1) call fail('usage: pellet_fuelling INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=pellets, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist pellets: '//trim(reason))
    close (io)
    call check
    call read_equilibrium
    call pellet_chart_build(eq, nfp, unit, chart, axisymmetric)
    from = cartesian(launch); to = cartesian(target)
    call pellet_path_build(chart, from, to, points, path, status)
    if (status /= 0) call fail('launch is inside the plasma or the path does not meet it')
    call pellet_path_build(chart, from, to, points/2, coarse, status)
    call pellet_ablate(path, pellet, plasma, out, chart)
    call pellet_ablate(coarse, pellet, plasma, half)
    pellet%field_exponent = field_alternative
    call pellet_ablate(path, pellet, plasma, magnetic)
    pellet%field_exponent = field_exponent
    allocate (source(shells, 4), label(0:2*points), edge(shells), volume(shells), &
        after(shells), cooled(shells))
    do i = 1, 4
        call pellet_displaced(chart, path, drift(i)*out%shift, label)
        call line_spread(label, out%left, source(:, i), lost(i))
    end do
    call pellet_cooling(chart, pellet, plasma, source(:, 3), edge, volume, after, cooled)
    input_error = sqrt([sum((out%ddepth(:4)*errors)**2), sum((out%drho(:4)*errors)**2)])
    print '(a, 3f8.3, a, f8.3)', '# major and minor radius [m], elongation', chart%major, &
        chart%minor, chart%elongation, ', field on the axis [T]', chart%field
    print '(a, es10.3, a, l1)', '# atoms ', 1.0e20_dp*out%atoms, ', consumed in the plasma ', &
        out%burnt
    print '(a)', '# displacement: 0, 1/2, 1 and 2 times law times drive, the drive is 1 on the', &
        '# outside of a circular tokamak'
    print '(a)', '# errors: numerical, of the inputs, factor of the model in two of three shots'
    print '(a, f9.4, 2es9.1, f6.2)', 'penetration [m]     ', out%depth, &
        abs(out%depth - half%depth), input_error(1), scatter
    print '(a, f9.4, 2es9.1)', 'rho at the end      ', out%rho, abs(out%rho - half%rho), &
        input_error(2)
    print '(a, f9.4)', 'smallest rho        ', out%deepest
    print '(a, 2f9.4)', 'with (2 T/B)^0.35   ', magnetic%depth, magnetic%rho
    ! Mean over the ablated atoms
    drive = sum(norm2(path%out(:, 1:), dim=1)*(out%left(:2*points - 1) - out%left(1:))) &
        /(out%atoms - out%left(2*points))
    print '(a, 2f9.4)', 'law [m], drive      ', out%shift, drive
    print '(a, 4f9.4)', 'displacement [m]    ', out%shift*drive*drift
    print '(a, 4f9.4)', 'fuelling efficiency ', sum(source, dim=1)/out%atoms
    print '(a)', '# derivatives in ln of density, temperature, radius, speed, coefficient, mass'
    print '(a, 6f9.4)', 'd penetration [m]   ', out%ddepth
    print '(a, 6f9.4)', 'd rho at the end    ', out%drho
    print '(a, 6f9.4)', 'd law [m]           ', out%dshift
    print '(a)', '# source: atoms per volume [m^-3] with 0, 1/2, 1 and 2 displacements,', &
        '# n and T: density [m^-3] and temperature [eV] after ionisation, one displacement'
    print '(a)', &
        '#  rho  volume[m^3]   source 0 source 1/2   source 1   source 2          n        T'
    do i = 1, shells
        print '(f6.3, es12.4, 5es11.3, f9.1)', edge(i), volume(i), &
            1.0e20_dp*source(i, :)/volume(i), 1.0e20_dp*after(i), 1.0e3_dp*cooled(i)
    end do
contains
    subroutine check
        real(dp) :: solid(4), mass(4)
        m = count(rho >= 0)
        if (m < 2) call fail('two or more nodes rho are needed')
        if (any(rho(2:m) <= rho(:m - 1)) .or. rho(1) > 0 .or. rho(m) < 1) &
            call fail('rho must rise from 0 to 1')
        if (any(density(:m) < 0) .or. any(temperature(:m) < 0)) &
            call fail('negative density or temperature')
        if (.not. (radius > 0 .and. speed > 0)) call fail('radius and speed must be positive')
        if (points < 4 .or. mod(points, 2) /= 0 .or. shells < 1) &
            call fail('points must be even and at least 4, shells positive')
        if (.not. (scale > 0 .and. field > 0)) call fail('scale and field must be positive')
        solid = [5.30e8_dp, 6.0e8_dp, 6.35e8_dp, 6.15e8_dp]
        mass = [1.008_dp, 2.014_dp, 3.016_dp, 2.515_dp]
        i = findloc([character(2) :: 'H', 'D', 'T', 'DT'], fuel, 1)
        if (i == 0) call fail('fuel must be H, D, T or DT')
        pellet%radius = radius; pellet%speed = speed; pellet%field_exponent = field_exponent
        pellet%solid = solid(i); pellet%mass = mass(i)
        n0 = 1.0e-20_dp; t0 = 1.0e-3_dp
        plasma%rho = rho(:m); plasma%density = n0*density(:m)
        plasma%temperature = t0*temperature(:m)
    end subroutine check

    subroutine read_equilibrium
        type(vmec_flux_t), allocatable :: vmec
        type(tokamak_chart_t), allocatable :: tokamak
        type(psi_grid_t) :: grid
        character(4) :: magic
        eq%factor = scale
        ! NetCDF files begin with CDF or, on HDF5, with HDF in the second byte
        open (newunit=io, file=trim(equilibrium), access='stream', form='unformatted', &
            status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(equilibrium))
        read (io, iostat=status) magic
        close (io)
        if (magic(1:3) == 'CDF' .or. magic(2:4) == 'HDF') then
            allocate (vmec)
            call vmec_flux_read(trim(equilibrium), 1.0_dp, vmec, status, reason)
            if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
            unit = field*vmec%b0; nfp = vmec%state%nfp
            axisymmetric = all(abs(vmec%state%xn) < 0.5_dp)
            call move_alloc(vmec, eq%base)
        else
            allocate (tokamak)
            call eqdsk_read(trim(equilibrium), grid, status)
            if (status /= 0) call fail('cannot read '//trim(equilibrium))
            ! A separatrix has no regular chart: the plasma ends at 0.99 of the poloidal flux
            call tokamak_chart_init(tokamak, grid, 0.99_dp, 0, 40, 24, 96, 512, 1.0_dp, status)
            if (status /= 0) call fail('flux coordinates of '//trim(equilibrium))
            unit = field; nfp = 1; axisymmetric = .true.
            call move_alloc(tokamak, eq%base)
        end if
    end subroutine read_equilibrium

    pure function cartesian(p) result(x)
        real(dp), intent(in) :: p(3)
        real(dp) :: x(3), phi
        phi = p(3)*acos(-1.0_dp)/180
        x = [p(1)*cos(phi), p(1)*sin(phi), p(2)]
    end function cartesian

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'pellet_fuelling: '//message
        error stop 1
    end subroutine fail
end program pellet_fuelling
