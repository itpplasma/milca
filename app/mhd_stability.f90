!> Linear stability of a stellarator or tokamak equilibrium from a VMEC wout or
!! a TERPSICHORE equilibrium file.
!! Usage: mhd_stability INPUT, with INPUT a namelist &stability in SI units
!! (doc/user/mhd/stability.md, examples/stability).
program mhd_stability
    use milca_stability_driver
    use milca_stability_convergence, only: device_growth
    use milca_ideal_flux_vmec, only: vmec_flux_t
    implicit none
    character(1024) :: input
    type(vmec_flux_t) :: eq
    if (command_argument_count() /= 1) call fail('usage: mhd_stability INPUT')
    call get_command_argument(1, input)
    call read_program_input(trim(input))
    if (len_trim(equilibrium_file) == 0) call fail('equilibrium is missing')
    if (.not. mass_density > 0) call fail('mass_density [kg/m^3] is missing')
    call load(trim(equilibrium_file), eq)
    call device_units(eq%b0)
    print '(a,f8.4,a,f8.4,a,es11.4,a)', 'R0', r0, ' m, B0', eq%b0, ' T, v_A/R0', &
        unit_rate, ' 1/s'
    call force_balance(eq)
    select case (trim(problem))
    case ('ideal')
        if (parallel_viscosity > 0 .or. any(rotation /= 0) .or. ion_drift /= 0) &
            call fail("rotation, ion_pressure and parallel_viscosity need problem = 'resistive'")
        call device_growth(trim(equilibrium_file))
    case ('resistive')
        if (.not. eta > 0) call fail('resistivity [Ohm m] is missing')
        if (.not. growth > 0) call fail('growth [1/s], the rate to search next to, is missing')
        call device_growth(trim(equilibrium_file))
    case ('ballooning')
        if (.not. any(surfaces > 0)) call fail('surfaces are missing')
        call ballooning(trim(equilibrium_file))
    case default
        call fail("problem must be 'ideal', 'resistive' or 'ballooning'")
    end select
end program mhd_stability
