!! Largest density at which a plasma stays hot against its radiation (docs/density-limit.md)
!!
!! Usage: density_limit INPUT [HIGHEST], with INPUT the namelist &profiles of profile_transport
!! (doc/user/mhd/density-limit.md, examples/density-limit). Its density is multiplied by a factor up to
!! HIGHEST, 100 if missing.
program density_limit
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_power_ledger, only: power_ledger_t
    use milca_profile_case, only: profile_case_t, profile_case_read, profile_case_build
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_ledger, only: profile_ledger
    use milca_profile_limit, only: profile_limit_t, profile_limit, LIMIT_FOUND, LIMIT_NONE, &
        LIMIT_START, LIMIT_UNSTABLE
    use milca_profile_transport, only: profile_input_t, profile_fluxes, input_name, inputs, terms
    implicit none
    logical, parameter :: from_input(inputs) = [.true., .true., .true., .true., .true., &
        .false., .false., .false., .false., .false., .false., .false., .true., .false., &
        .false., .false., .true., .true., .true., .true., .true., .true., .true., .true.]
    character(1024) :: arg, reason
    character(:), allocatable :: message
    type(profile_case_t) :: case
    type(vmec_flux_t) :: eq
    type(profile_geometry_t) :: g, half
    type(profile_input_t) :: input
    type(profile_limit_t) :: limit, coarse
    type(power_ledger_t) :: ledger
    real(dp), allocatable :: flux(:, :, :), source(:, :)
    real(dp) :: highest, radiated, edge, line
    integer :: k, st
    integer(8) :: t0, t1, rate
    if (command_argument_count() < 1 .or. command_argument_count() > 2) &
        call fail('usage: density_limit INPUT [HIGHEST]')
    call get_command_argument(1, arg)
    call profile_case_read(trim(arg), case, message)
    if (message /= '') call fail(message)
    if (case%mode_radii > 0 .or. case%kinetic_radii > 0 .or. case%tungsten > 0) &
        call fail('mode_radii, kinetic_radii and tungsten are not followed in the density')
    highest = 100
    if (command_argument_count() == 2) then
        call get_command_argument(2, reason)
        read (reason, *, iostat=st) highest
        if (st /= 0 .or. .not. highest > 1) call fail('HIGHEST is a number above 1')
    end if
    if (case%equilibrium /= '') then
        call vmec_flux_read(trim(case%equilibrium), 1.0_dp, eq, st, reason)
        if (st /= 0) call fail(trim(case%equilibrium)//': '//trim(reason))
    end if
    call system_clock(t0, rate)
    call search(case%cells, g, limit)
    call system_clock(t1)
    call search(case%cells/2, half, coarse)
    print '(a)', '# rho, T_e [eV], T_i [eV], n_e [m^-3] at the largest density'
    do k = 0, case%cells, max(1, case%cells/20)
        print '(f7.4, 3es12.4)', g%rho(k), exp(limit%state%u(:, k))
    end do
    allocate (flux(3, terms, case%cells), source(2, 0:case%cells))
    call profile_fluxes(g, case%model, limit%input, limit%state, flux, source, radiated)
    edge = sum(flux(:2, :, case%cells)) + sum(source(:, case%cells))
    line = sum(exp(limit%state%u(3, :case%cells - 1)) + exp(limit%state%u(3, 1:)))/(2*case%cells)
    print '(/, a)', '# Largest density, relative errors: numerical, input, model'
    print '(a, t40, es12.4, 3es10.1)', 'average over rho [m^-3]', line, &
        abs(coarse%factor/limit%factor - 1)/3, &
        norm2(pack(limit%change*case%spread_input, from_input)), &
        norm2(pack(limit%change*case%spread_input, .not. from_input))
    print '(a, t40, es12.4)', 'over that of the input', limit%factor
    if (limit%dark > 0) print '(a, t40, es12.4)', 'where no heat reaches the edge [m^-3]', &
        line*limit%dark/limit%factor
    if (limit%first < limit%factor*(1 - 1.0e-6_dp)) print '(a, t40, es12.4)', &
        'jump to a colder edge before [m^-3]', line*limit%first/limit%factor
    print '(a, t40, 2es12.4)', 'T_e(0) before, 1 % above it [eV]', exp(limit%state%u(1, 0)), limit%after
    print '(a, t40, es12.4)', 'radiated power [W]', radiated
    print '(a, t40, es12.4)', 'its part of the heating', radiated/(radiated + edge)
    print '(a, t40, es12.4)', 'passage at 1 % above the limit [s]', limit%passage/sqrt(0.01_dp)
    print '(/, a)', '# Input, exponent of the largest density in it'
    do k = 1, inputs
        if (abs(limit%change(k)) > 1.0e-6_dp) print '(a, t26, f9.4)', input_name(k), limit%change(k)
    end do
    if (case%impurity_fraction > 0) print '(a, t26, f9.4)', 'impurity', limit%impurity
    print '(/, a, i0, a, es9.2, a)', 'points of the path ', limit%steps, ', time ', &
        (t1 - t0)/real(rate, dp), ' s'
    ledger = profile_ledger(g, case%model, limit%input, limit%state, trim(arg)//' at the largest density')
    call ledger%write(output_unit, 1.0e-7_dp)
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'density_limit: '//message
        error stop 1
    end subroutine fail

    subroutine search(n, geometry, found)
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: geometry
        type(profile_limit_t), intent(out) :: found
        if (case%equilibrium /= '') then
            call profile_case_build(case, n, geometry, input, message, eq, eq%state%nfp, eq%b0)
        else
            call profile_case_build(case, n, geometry, input, message)
        end if
        if (message /= '') call fail(message)
        call profile_limit(geometry, case%model, input, case%centre, found, highest)
        select case (found%status)
        case (LIMIT_FOUND)
        case (LIMIT_NONE); call fail('steady up to the highest density')
        case (LIMIT_START); call fail('no steady state at a density of the input or 64 times less')
        case (LIMIT_UNSTABLE); call fail('the states followed are unstable')
        case default; call fail('the steady states could not be followed')
        end select
    end subroutine search
end program density_limit
