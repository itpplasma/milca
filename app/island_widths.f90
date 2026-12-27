!> Widths at which the islands of a nested equilibrium saturate, with their ranges
!! (docs/resonance-range.md#saturated-island).
!! Usage: island_widths INPUT, with INPUT a namelist &islands in SI units
!! (doc/user/mhd/nonlinear.md, examples/stability/island_widths.nml).
program island_widths
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_families, only: family_harmonics
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, bootstrap_parallel, banana_width
    use milca_island_width, only: saturated_island_t, saturated_islands
    implicit none
    real(dp), parameter :: mu0 = 16.0e-7_dp*atan(1.0_dp)
    integer, parameter :: nodes = 40
    character(1024) :: equilibrium = ''
    ! Toroidal mode numbers n + k nfp, |k| <= sidebands, and harmonics m beside the resonant ones
    integer :: n = 1, sidebands = 0, margin = 5
    ! Radial cells, width in rho of the relaxed shells, harmonics m, n/nfp of the Boozer angles
    integer :: cells = 16, boozer(2) = [24, 0]
    real(dp) :: shell = 0.01_dp
    ! Bootstrap current: coefficients in s of n_e [m^-3], T_e and T_i [eV], ion charge, and the
    ! helicity M of |B|(theta - M nfp phi)
    real(dp) :: density(10) = 0, electron_temperature(10) = 0, ion_temperature(10) = 0
    real(dp) :: effective_charge = 1
    ! Mass of the ions [u], whose orbits keep the bootstrap current of narrow islands, 0 without
    real(dp) :: ion_mass = 2
    integer :: helicity = 0
    ! Heat diffusivity across over along the field
    real(dp) :: conduction = 0
    namelist /islands/ equilibrium, n, sidebands, margin, cells, boozer, shell, density, &
        electron_temperature, ion_temperature, effective_charge, ion_mass, helicity, conduction
    type(vmec_flux_t) :: source
    type(sfl_flux_t) :: chart
    type(bootstrap_plasma_t) :: plasma
    type(bootstrap_surface_t), allocatable :: surfaces(:)
    type(saturated_island_t), allocatable :: found(:)
    type(flux_point_t) :: at
    integer, allocatable :: m(:), k(:)
    integer :: status, io, i, nfp
    real(dp) :: rho(0:nodes), iota(0:nodes), current(0:nodes), orbit(0:nodes)
    character(1024) :: arg, reason
    if (command_argument_count() /= 1) call fail('usage: island_widths INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=islands, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist islands: '//trim(reason))
    close (io)
    call vmec_flux_read(trim(equilibrium), 1.0_dp, source, status, reason)
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    nfp = source%state%nfp
    call sfl_flux_init(chart, source, SFL_BOOZER, nfp, 101, boozer(1), boozer(2), 4*boozer(1) + 8, &
        4*boozer(2) + 1, status)
    if (status /= 0) call fail('Boozer angles')
    do i = 0, nodes
        rho(i) = max(i/real(nodes, dp), 1.0e-3_dp)
        call chart%evaluate(rho(i), 0.0_dp, 0.0_dp, at)
        iota(i) = at%iota
    end do
    call family_harmonics(nfp, n, sidebands, minval(iota), maxval(iota), margin, 200, m, k, status)
    if (status /= 0) &
        call fail('no harmonics: the rotational transform changes its sign or an input is wrong')
    current = 0; orbit = 0
    if (density(1) > 0) then
        call bootstrap_chart_surfaces(source, nfp, source%b0, rho, 64, &
            merge(1, 64, boozer(2) == 0), surfaces, status)
        if (status /= 0) call fail('bootstrap current')
        ! A constructor as argument of the elemental function crashes with gfortran 16
        plasma = bootstrap_plasma_t(density, electron_temperature, ion_temperature, &
            effective_charge, helicity)
        current = mu0*bootstrap_parallel(surfaces, plasma, nfp)/surfaces%b2
        ! The trapped fraction vanishes on the axis, the formula has no limit there
        current(0) = 0
        orbit = banana_width(surfaces, plasma, nfp, ion_mass)
        orbit(0) = orbit(1)
    end if
    call saturated_islands(chart, nfp, m, k, [4*maxval(abs(m)) + 8, &
        merge(1, 8*(boozer(2) + sidebands) + 8, boozer(2) == 0)], cells, 1.0_dp, shell, found, status, aligned=.true., bootstrap=current, &
        conduction=conduction, orbit=orbit)
    if (status /= 0) call fail('islands')
    print '(a)', '# widths in rho, the root of the normalised toroidal flux', &
        '# bootstrap, curvature: relative change of the shear by the currents lost in the island,', &
        '# positive if they drive it. critical: width below which heat conduction across the', &
        '# surfaces restores the pressure gradient. orbit: banana width of thermal ions'
    print '(a)', &
        '#  m   n     rho   width    from      to    seed  bootstrap  curvature critical    orbit'
    do i = 1, size(found)
        associate (o => found(i))
            print '(2i4, 5f8.4, 2f11.4, 2f9.4, 2a)', abs(o%m), o%n*sign(1, o%m), o%rho, o%width, &
                o%range, o%seed, o%bootstrap, o%curvature, o%critical, o%orbit, &
                trim(merge(' narrow', '       ', o%narrow)), &
                trim(merge(' overlapping', '            ', o%overlapping))
        end associate
    end do
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'island_widths: '//message
        error stop 1
    end subroutine
end program island_widths
