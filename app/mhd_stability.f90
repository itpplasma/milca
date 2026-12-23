!> Linear stability of a stellarator or tokamak equilibrium from a VMEC wout file.
!! Usage: mhd_stability INPUT, with INPUT a namelist &stability in SI units
!! (doc/user/mhd/stability.md, examples/stability).
program mhd_stability
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_stability_driver
    use milca_ideal_flux_vmec, only: vmec_flux_t
    implicit none
    real(dp), parameter :: mu0 = 4e-7_dp*acos(-1.0_dp)
    character(1024) :: input, equilibrium = '', message
    character(16) :: problem = 'ideal'
    ! Mass density on the axis [kg/m^3], resistivity [Ohm m], growth rate searched [1/s].
    real(dp) :: mass_density = 0, resistivity = 0
    type(vmec_flux_t) :: eq
    integer :: unit, ios
    namelist /stability/ equilibrium, problem, mass_density, resistivity, n0, rows, &
        ksides, mstep, mpad, mabs, cells, core, pack, pack_iota, pack_w, axis, &
        ntheta, nzeta, chart, aligned, conjugates, bns, bm, bk, bnt, bnz, gam, delta, &
        target, growth, nmodes, density, conductivity, viscosity, r0, free, wall, nvt, &
        nvz, surfaces, nalpha, nzeta0, points, turns, ntor
    if (command_argument_count() /= 1) call fail('usage: mhd_stability INPUT')
    chart = 'boozer'; aligned = .true.; conjugates = .true.; r0 = 0; core = 1e-3_dp
    bm = 24; bk = 8; bnt = 96; bnz = 64; ntheta = 64; nzeta = 24; growth = 0
    call get_command_argument(1, input)
    open(newunit=unit, file=trim(input), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail('cannot read '//trim(input))
    read(unit, nml=stability, iostat=ios, iomsg=message)
    if (ios /= 0) call fail('&stability: '//trim(message))
    close(unit)
    if (len_trim(equilibrium) == 0) call fail('equilibrium is missing')
    if (.not. mass_density > 0) call fail('mass_density [kg/m^3] is missing')
    call load(trim(equilibrium), eq)
    unit_rate = eq%b0/sqrt(mu0*mass_density)/r0
    print '(a,f8.4,a,f8.4,a,es11.4,a)', 'R0', r0, ' m, B0', eq%b0, ' T, v_A/R0', &
        unit_rate, ' 1/s'
    ! Settings of the driver in units of mu0 v_A r0, v_A r0 and v_A/r0.
    eta = resistivity/(mu0*unit_rate*r0**2)
    viscosity = viscosity/(unit_rate*r0**2)
    growth = growth/unit_rate
    select case (trim(problem))
    case ('ideal')
        eta = 0; viscosity = 0
        call family_study(trim(equilibrium))
    case ('resistive')
        if (.not. eta > 0) call fail('resistivity [Ohm m] is missing')
        if (.not. growth > 0) call fail('growth [1/s], the rate to search next to, is missing')
        call family_study(trim(equilibrium))
    case ('ballooning')
        if (.not. any(surfaces > 0)) call fail('surfaces are missing')
        call ballooning(trim(equilibrium))
    case default
        call fail("problem must be 'ideal', 'resistive' or 'ballooning'")
    end select
contains
    subroutine fail(text)
        character(*), intent(in) :: text
        write(error_unit, '(a)') 'mhd_stability: '//text
        error stop 1
    end subroutine fail
end program mhd_stability
