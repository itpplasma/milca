!! Steady profiles of T_e, T_i and n_e on nested flux surfaces (docs/profile-transport.md)
!!
!! Usage: profile_transport INPUT, with INPUT a namelist &profiles in SI units and eV
!! (doc/user/mhd/profile-transport.md, examples/profile-transport).
program profile_transport
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit, output_unit
    use milca_edge_cooling_rate, only: cooling_rate, COOLING_CORONAL
    use milca_power_ledger, only: power_ledger_t
    use milca_profile_ledger, only: profile_ledger
    use milca_fusion_channels, only: channels, channel_name, channel_energy, channel_neutron
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_profile_geometry, only: profile_geometry_t
    use milca_neoclassical_chart, only: neoclassical_surface_t
    use milca_profile_case, only: profile_case_t, profile_case_read, profile_case_build, &
        profile_case_solve
    use milca_profile_transport, only: profile_input_t, profile_state_t, profile_solve, &
        profile_observables, profile_fluxes, profile_reactions, &
        profile_fast_ions, profile_fast_t, input_name, observable_name, term_name, inputs, &
        observables, terms
    implicit none
    !> Root mean square of ln(model/measurement) at rho = 0.4 (docs/profile-transport.md)
    real(dp), parameter :: measured(2) = [0.25_dp, 0.58_dp], qe = 1.602176634e-19_dp
    character(1024) :: arg, reason
    character(:), allocatable :: message
    type(profile_case_t) :: case
    logical, parameter :: from_input(inputs) = [.true., .true., .true., .true., .true., &
        .false., .false., .false., .false., .false., .false., .false., .true., .false., &
        .false., .false., .true., .true., .true., .true., .true., .true., .true., .true.]
    type(power_ledger_t) :: ledger
    type(vmec_flux_t) :: eq
    type(profile_geometry_t) :: g, half
    type(profile_input_t) :: input, factors
    type(profile_state_t) :: state, coarse
    type(neoclassical_surface_t), allocatable :: solved(:)
    integer, allocatable :: face(:)
    real(dp), allocatable :: flux(:, :, :), source(:, :), error(:, :, :), tungsten(:)
    real(dp) :: value(observables), change(observables, inputs), rough(observables), &
        unused(observables, inputs), radiated, last, loss, slope, &
        rate_of(channels), fast_of(channels)
    type(profile_fast_t) :: fast
    integer :: k, i, st
    integer(8) :: t0, t1, rate
    if (command_argument_count() /= 1) call fail('usage: profile_transport INPUT')
    call get_command_argument(1, arg)
    call profile_case_read(trim(arg), case, message)
    if (message /= '') call fail(message)
    if (case%equilibrium /= '') then
        call vmec_flux_read(trim(case%equilibrium), 1.0_dp, eq, st, reason)
        if (st /= 0) call fail(trim(case%equilibrium)//': '//trim(reason))
    end if
    call build(case%cells, g, input)
    call system_clock(t0, rate)
    if (case%equilibrium /= '') then
        call profile_case_solve(case, g, input, state, message, eq, eq%state%nfp, eq%b0, face, &
            solved, last, tungsten)
    else
        call profile_case_solve(case, g, input, state, message, tungsten=tungsten)
    end if
    if (message /= '') call fail(message)
    call system_clock(t1)
    if (allocated(solved)) call report_kinetic()
    call profile_observables(g, case%model, input, state, value, change)
    allocate (flux(3, terms, case%cells), source(2, 0:case%cells))
    call profile_fluxes(g, case%model, input, state, flux, source, radiated)
    ledger = profile_ledger(g, case%model, input, state, trim(arg))
    if (any(case%model%amount > 0)) then
        rate_of = profile_reactions(g, case%model, input, state)
        fast_of = profile_reactions(g, case%model, input, state, .true.)
        fast = profile_fast_ions(g, case%model, input, state)
    end if
    ! From here on input holds half of the cells
    factors = input
    call build(case%cells/2, half, input)
    ! A face of the half grid lies in the middle between two faces 2 j - 1 and 2 j
    if (allocated(factors%drift)) input%drift = (factors%drift(1::2) + factors%drift(2::2))/2
    if (allocated(factors%kinetic)) &
        input%kinetic = (factors%kinetic(:, 1::2) + factors%kinetic(:, 2::2))/2
    if (allocated(factors%turbulence)) then
        input%turbulence = factors%turbulence
        associate (law => factors%turbulence)
            input%turbulence%value = (law%value(:, 1::2) + law%value(:, 2::2))/2
            input%turbulence%slope = (law%slope(:, :, 1::2) + law%slope(:, :, 2::2))/2
            input%turbulence%at = (law%at(:, 1::2) + law%at(:, 2::2))/2
            input%turbulence%unit = (law%unit(1::2) + law%unit(2::2))/2
        end associate
    end if
    if (allocated(factors%impurity)) then
        input%impurity = factors%impurity
        associate (heavy => factors%impurity, nodes => half%n)
            ! Nodes are counted from zero
            deallocate (input%impurity%fraction, input%impurity%charge, input%impurity%pick)
            allocate (input%impurity%fraction(0:nodes), source=heavy%fraction(::2))
            allocate (input%impurity%charge(0:nodes), source=heavy%charge(::2))
            allocate (input%impurity%pick(0:nodes), source=heavy%pick(::2))
        end associate
    end if
    call profile_solve(half, case%model, input, case%centre, coarse)
    if (coarse%status /= 0) call fail('no steady state found on half of the cells')
    call profile_observables(half, case%model, input, coarse, rough, unused)

    ! Second order: a third of the change between both grids. Independent deviations add up
    allocate (error(3, 0:case%cells, 3))
    do k = 0, case%cells
        i = k/2
        error(:, k, 1) = abs(state%u(:, k) - (coarse%u(:, i) + mod(k, 2) &
            *(coarse%u(:, min(i + 1, case%cells/2)) - coarse%u(:, i))/2))/3
        if (mod(k, 2) == 1) error(:, k, 1) = error(:, k - 1, 1)
        do i = 1, 3
            error(i, k, 2) = norm2(pack(state%change(i, k, :)*case%spread_input, from_input))
            error(i, k, 3) = norm2(pack(state%change(i, k, :)*case%spread_input, .not. from_input))
        end do
    end do
    print '(a)', '# rho, T_e [eV], T_i [eV], n_e [m^-3], relative errors of T_e and T_i: '// &
        'numerical, input, model'
    do k = 0, case%cells, max(1, case%cells/20)
        print '(f7.4, 3es12.4, 6es9.1)', g%rho(k), exp(state%u(:, k)), error(1, k, :), &
            error(2, k, :)
    end do
    if (allocated(tungsten)) then
        print '(/, a)', '# rho, density of tungsten over n_e, its radiation [W/m^3]'
        do k = 0, case%cells, max(1, case%cells/20)
            associate (heavy => factors%impurity, u => state%u(:, k))
                call cooling_rate(heavy%atom, exp(u(1)), heavy%pick(k), COOLING_CORONAL, loss, &
                    slope, last)
                print '(f7.4, 2es12.4)', g%rho(k), tungsten(k)/exp(u(3)), &
                    heavy%fraction(k)*exp(2*u(3))*loss
            end associate
        end do
    end if
    print '(/, a)', '# Power through the surface near rho = edge/2 and the outermost one [W]'
    do i = 1, terms
        if (any(flux(:, i, :) /= 0)) print '(a, t26, 2(a, 2es12.3))', term_name(i), &
            'electrons', flux(1, i, [case%cells/2, case%cells]), '   ions', &
            flux(2, i, [case%cells/2, case%cells])
    end do
    print '(a, es12.4)', 'heating power          ', value(6)
    print '(a, es12.4)', 'radiated power         ', radiated
    print '(a, es12.4)', 'through the edge       ', &
        sum(flux(:2, :, case%cells)) + sum(source(:, case%cells))
    print '(a, es9.1)', 'relative balance error ', &
        (sum(flux(:2, :, case%cells)) + sum(source(:, case%cells)) + radiated)/value(6) - 1
    print '(/, a)', '# Value, relative errors: numerical, input, model, largest contribution'
    do k = 1, observables
        i = maxloc(abs(change(k, :)*case%spread_input), 1)
        if (value(k) > 0) print '(a, t26, es12.4, 3es10.1, 3x, a)', observable_name(k), value(k), &
            abs(value(k)/rough(k) - 1)/3, &
            norm2(pack(change(k, :)*case%spread_input, from_input)), &
            norm2(pack(change(k, :)*case%spread_input, .not. from_input)), trim(input_name(i))
    end do
    if (any(case%model%amount > 0)) then
        print '(/, a)', '# Reaction, rate [1/s], power [W], power of the neutrons [W], part of '// &
            'beam ions with the plasma'
        print '(a)', '# and, not in the balance: beam ions with each other, tritons and '// &
            'helium-3 of D-D with deuterium [1/s]'
        do k = 1, channels
            print '(a, t10, 3es12.4, f8.4, 2es12.4)', channel_name(k), rate_of(k), &
                rate_of(k)*1.0e3_dp*qe*[channel_energy(k), channel_neutron(k)], &
                fast_of(k)/max(rate_of(k), tiny(1.0_dp)), fast%among(k), fast%burnt(k)
        end do
        if (fast%share > 0) print '(a, f6.3)', 'largest fast part of an isotope ', fast%share
        if (fast%share > 1) call fail('more fast ions than the density and the amounts allow')
    end if
    if (case%line_turbulence) then
        print '(a)', 'Central T_e and T_i over measured values in three plasmas of W7-X '// &
            '1.1 to 1.4 and 0.8 to 0.9'
    else
        print '(a, 2f5.2, a)', 'Relative scatter of T_e and T_i of the default turbulence against '// &
            'tokamak discharges ', measured, ', a factor of 2 too cold in a stellarator'
    end if
    print '(a, i0, a, es9.2, a)', 'Newton steps ', state%steps, ', time ', &
        (t1 - t0)/real(rate, dp), ' s'
    ! Newton steps end at a defect of each cell of about 1e-9 of the heating
    call ledger%write(output_unit, 1.0e-7_dp)
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'profile_transport: '//message
        error stop 1
    end subroutine fail

    subroutine build(n, geometry, data)
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: geometry
        type(profile_input_t), intent(out) :: data
        if (case%equilibrium /= '') then
            call profile_case_build(case, n, geometry, data, message, eq, eq%state%nfp, eq%b0)
        else
            call profile_case_build(case, n, geometry, data, message)
        end if
        if (message /= '') call fail(message)
    end subroutine build

    subroutine report_kinetic()
        integer :: j
        print '(a)', '# Drift kinetics: rho, flux over that of the closed laws '// &
            '(electrons, ions), <j.B> [T A/m^2], dPhi/drho [V], '// &
            'particle flux [m^-2 s^-1]'
        do j = 1, size(face)
            print '(f7.4, 5es12.4)', (face(j) - 0.5_dp)*case%edge/case%cells, &
                input%kinetic(:, face(j)), solved(j)%parallel, solved(j)%potential, &
                solved(j)%particle(1)
        end do
        print '(a, es9.1, /)', 'last change of ln T and ln n ', last
    end subroutine report_kinetic
end program profile_transport
