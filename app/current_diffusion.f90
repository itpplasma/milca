!! Diffusion of the plasma current between two equilibria on nested surfaces (docs/current-diffusion.md)
!!
!! Usage: current_diffusion INPUT, with INPUT a namelist &diffusion in SI units
!! (doc/user/mhd/current-diffusion.md, examples/stability/current_diffusion.nml).
program current_diffusion
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, bootstrap_chart_surfaces, &
        bootstrap_parallel
    use milca_current_diffusion, only: current_diffusion_t, current_diffusion_build, current_diffusion_steps, &
        current_diffusion_enclosed
    implicit none
    integer, parameter :: cells = 100, angles = 64
    character(1024) :: equilibrium = '', profiles_file = 'current_diffusion_profiles.nml', arg, reason
    ! Coefficients in s of the resistivity along the field [Ohm m]
    real(dp) :: resistivity(10) = 0
    real(dp) :: duration = 0, loop_voltage = 0
    logical :: hold_current = .true.
    ! Coefficients in s of n_e [m^-3], T_e and T_i [eV] for the bootstrap current
    real(dp) :: density(10) = 0, electron_temperature(10) = 0, ion_temperature(10) = 0, effective_charge = 1
    integer :: helicity = 0, outputs = 10
    namelist /diffusion/ equilibrium, resistivity, duration, loop_voltage, hold_current, density, &
        electron_temperature, ion_temperature, effective_charge, helicity, outputs, profiles_file
    type(vmec_flux_t) :: eq
    type(current_diffusion_t) :: state
    type(bootstrap_surface_t), allocatable :: surfaces(:)
    type(bootstrap_plasma_t) :: plasma
    real(dp) :: faces(0:cells), eta(0:cells), driven(0:cells), enclosed(cells + 1)
    integer :: k, st, io
    if (command_argument_count() /= 1) call fail('usage: current_diffusion INPUT')
    call get_command_argument(1, arg)
    open (newunit=io, file=trim(arg), status='old', action='read', iostat=st)
    if (st /= 0) call fail('cannot open '//trim(arg))
    read (io, nml=diffusion, iostat=st, iomsg=reason)
    if (st /= 0) call fail('namelist diffusion: '//trim(reason))
    close (io)
    if (.not. duration > 0 .or. outputs < 1) call fail('duration and outputs have to be positive')
    call vmec_flux_read(trim(equilibrium), 1.0_dp, eq, st, reason)
    if (st /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    faces = [(k/real(cells, dp), k=0, cells)]
    do k = 0, cells
        eta(k) = dot_product(resistivity, [1.0_dp, faces(k)**[(st, st=1, 9)]])
    end do
    if (.not. all(eta > 0)) call fail('the resistivity has to be positive up to the edge')
    driven = 0
    if (density(1) > 0) then
        plasma = bootstrap_plasma_t(density, electron_temperature, ion_temperature, effective_charge, helicity)
        call bootstrap_chart_surfaces(eq, eq%state%nfp, eq%b0, sqrt(faces(1:)), angles, angles, surfaces, st)
        if (st /= 0) call fail('bootstrap current')
        ! It vanishes on the axis.
        driven(1:) = bootstrap_parallel(surfaces, plasma, eq%state%nfp)
    end if
    call current_diffusion_build(eq, eq%state%nfp, eq%b0, eta, driven, loop_voltage, hold_current, state, st)
    if (st /= 0) call fail('averages over the flux surfaces')
    print '(a)', '# time [s], enclosed current [A], iota next to the axis, at s = 1/4, 1/2, 3/4 and next to the edge'
    call report(0.0_dp)
    do k = 1, outputs
        call current_diffusion_steps(state, duration/outputs, 50, st)
        if (st /= 0) call fail('time step')
        call report(k*duration/outputs)
    end do
    call write_profiles()
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'current_diffusion: '//message
        error stop 1
    end subroutine fail

    subroutine report(time)
        real(dp), intent(in) :: time
        enclosed = current_diffusion_enclosed(state)
        print '(es13.6, es15.6, 5f12.7)', time, enclosed(cells + 1), state%iota(1), &
            sum(state%iota(cells/4:cells/4 + 1))/2, sum(state%iota(cells/2:cells/2 + 1))/2, &
            sum(state%iota(3*cells/4:3*cells/4 + 1))/2, state%iota(cells)
    end subroutine report

    subroutine write_profiles()
        ! iota at knots for &nested_input of nested_equilibrium
        integer, parameter :: knots = 21, stride = cells/(knots - 1)
        real(dp) :: iota(0:cells), slope(0:cells)
        associate (y => state%iota, h => 1.0_dp/cells)
            iota(1:cells - 1) = (y(:cells - 1) + y(2:))/2
            slope(1:cells - 1) = (y(2:) - y(:cells - 1))/h
            iota(0) = 1.5_dp*y(1) - 0.5_dp*y(2); slope(0) = (y(2) - y(1))/h
            iota(cells) = 1.5_dp*y(cells) - 0.5_dp*y(cells - 1); slope(cells) = (y(cells) - y(cells - 1))/h
        end associate
        open (newunit=io, file=trim(profiles_file), status='replace', action='write', iostat=st)
        if (st /= 0) call fail('cannot write '//trim(profiles_file))
        write (io, '(a, i0)') "  iota_type = 'hermite', n_knots = ", knots
        write (io, '(a, *(4(es17.9, ","), :, /, 4x))') '  profile_knots = ', faces(::stride)
        write (io, '(a, *(4(es17.9, ","), :, /, 4x))') '  iota_values = ', iota(::stride)
        write (io, '(a, *(4(es17.9, ","), :, /, 4x))') '  iota_slopes = ', slope(::stride)
        close (io)
    end subroutine write_profiles
end program current_diffusion
