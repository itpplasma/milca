!! Diffusion of the plasma current between two equilibria on nested surfaces (docs/current-diffusion.md)
!!
!! Usage: current_diffusion INPUT, with INPUT a namelist &diffusion in SI units
!! (doc/user/mhd/current-diffusion.md, examples/stability/current_diffusion.nml).
program current_diffusion
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, bootstrap_chart_surfaces, &
        bootstrap_parallel, neoclassical_conductivity
    use milca_steady_plasma, only: monotone_slopes
    use milca_current_diffusion, only: current_diffusion_t, current_diffusion_build, current_diffusion_steps, &
        current_diffusion_enclosed, current_diffusion_renew
    use milca_toroidal_profile, only: hermite_profile_evaluate
    implicit none
    integer, parameter :: cells = 100, angles = 64, most = 50
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi, unset = huge(1.0_dp)
    character(1024) :: equilibrium = '', profiles_file = 'current_diffusion_profiles.nml', arg, reason
    ! Profiles: values at knots in s, without knots coefficients in s. Resistivity along the field
    ! [Ohm m], driven current <J.B>/B0 [A/m^2], n_e [m^-3], T_e and T_i [eV]
    real(dp) :: knots(most) = unset, resistivity(most) = 0, driven_current(most) = 0
    real(dp) :: density(most) = 0, electron_temperature(most) = 0, ion_temperature(most) = 0, effective_charge = 1
    real(dp) :: duration = 0, loop_voltage = 0, external_inductance = 0, final_current = unset
    logical :: hold_current = .true., start_without_current = .false., bootstrap = .true.
    integer :: helicity = 0, outputs = 10
    namelist /diffusion/ equilibrium, knots, resistivity, driven_current, duration, loop_voltage, external_inductance, &
        hold_current, final_current, start_without_current, bootstrap, density, electron_temperature, ion_temperature, &
        effective_charge, helicity, outputs, profiles_file
    type(vmec_flux_t) :: eq
    type(current_diffusion_t) :: state
    type(bootstrap_surface_t), allocatable :: surfaces(:)
    type(bootstrap_plasma_t) :: plasma
    real(dp) :: faces(0:cells), eta(0:cells), driven(0:cells), enclosed(cells + 1), rise
    integer :: n, k, st, io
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
    n = count(knots < unset)
    if (n > 0 .and. n < 3) call fail('profiles need at least three knots')
    if (n > 0) then
        if (knots(1) > 0 .or. knots(n) < 1 .or. any(knots(2:n) <= knots(:n - 1))) call fail('knots have to rise from 0 to 1')
    end if
    eta = profile(resistivity); driven = 0
    ! The chart has no surface on the axis itself
    call bootstrap_chart_surfaces(eq, eq%state%nfp, eq%b0, sqrt([1.0e-6_dp, faces(1:)]), angles, angles, surfaces, st)
    if (st /= 0) call fail('averages for the bootstrap current and the resistivity')
    if (density(1) > 0) then
        plasma = bootstrap_plasma_t(density, electron_temperature, ion_temperature, effective_charge, helicity)
        if (n > 0) then
            plasma%knots = knots(:n)
            plasma%values = reshape([density(:n), electron_temperature(:n), ion_temperature(:n)], [n, 3])
            allocate (plasma%slopes(n, 3))
            do k = 1, 3
                plasma%slopes(:, k) = monotone_slopes(knots(:n), plasma%values(:, k))
            end do
        end if
        if (bootstrap) driven(1:) = bootstrap_parallel(surfaces(2:), plasma, eq%state%nfp)
        if (all(abs(resistivity) <= 0)) eta = 1/neoclassical_conductivity(surfaces, plasma, eq%state%nfp)
    end if
    driven = driven + sqrt(surfaces(1)%b2)*profile(driven_current)
    if (.not. all(eta > 0 .and. eta < huge(eta))) call fail('the resistivity has to be positive up to the edge')
    if (hold_current .and. abs(external_inductance) > 0) call fail('external_inductance needs hold_current = .false.')
    if (.not. hold_current .and. final_current < unset) call fail('final_current needs hold_current = .true.')
    call current_diffusion_build(eq, eq%state%nfp, eq%b0, eta, driven, loop_voltage, hold_current, state, st, &
        external_inductance)
    if (st /= 0) call fail('averages over the flux surfaces')
    if (start_without_current) then
        state%iota = -state%offset/state%slope; state%edge_current = 0
        call current_diffusion_renew(state, eta, driven, loop_voltage)
    end if
    print '(a)', '# time [s], enclosed current [A], iota next to the axis, at s = 1/4, 1/2, 3/4 and next to the edge'
    call report(0.0_dp)
    do k = 1, outputs
        rise = 0
        if (final_current < unset) rise = (mu0/(2*pi)*final_current - state%edge_current)/(outputs + 1 - k)
        call current_diffusion_steps(state, duration/outputs, 50, st, state%edge_current + rise)
        if (st /= 0) call fail('time step')
        call report(k*duration/outputs)
    end do
    call write_profiles()
contains
    function profile(values) result(y)
        !! At the faces
        real(dp), intent(in) :: values(:)
        real(dp) :: y(0:cells), slopes(n)
        integer :: j
        if (n > 0) slopes = monotone_slopes(knots(:n), values(:n))
        do j = 0, cells
            if (n > 0) then
                call hermite_profile_evaluate(knots(:n), values(:n), slopes, faces(j), y(j))
            else
                y(j) = dot_product(values, [1.0_dp, faces(j)**[(st, st=1, most - 1)]])
            end if
        end do
    end function profile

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
