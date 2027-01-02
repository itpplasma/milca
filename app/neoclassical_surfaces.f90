!> Neoclassical fluxes and bootstrap current on surfaces of a VMEC equilibrium from drift kinetics
!! (docs/bootstrap-current.md), next to the current of the formula for quasi-symmetry.
!! Usage: neoclassical_surfaces INPUT, with INPUT a namelist &neoclassical in SI units
!! (examples/neoclassical/w7x.nml).
program neoclassical_surfaces_program
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, bootstrap_parallel
    use milca_neoclassical_chart, only: neoclassical_surfaces, neoclassical_errors, &
        neoclassical_options_t, &
        neoclassical_surface_t, neoclassical_geometry
    use milca_dk_ambipolar, only: ambipolar_surface_t
    use milca_dk_moment, only: moment_collisions_t
    use milca_impurity_transport, only: impurity_surface_t, impurity_surface, impurity_pair, &
        impurity_coefficients, IMPURITY_OK
    implicit none
    character(1024) :: equilibrium = '', path, reason
    ! Surfaces s, coefficients in s of n_e [m^-3], T_e and T_i [eV], ion charge, helicity M of
    ! |B|(theta - M nfp phi), harmonics m and n/nfp of the Boozer angles
    real(dp) :: s(100) = -1, density(10) = 0, electron_temperature(10) = 0, ion_temperature(10) = 0
    real(dp) :: effective_charge = 1
    integer :: helicity = 0, boozer(2) = [16, 12]
    ! Trace impurities (docs/impurity-transport.md) up to the first charge of 0, masses in u, their
    ! flux with the classical one or as the drift-kinetic equation gives it
    real(dp) :: impurity_charge(10) = 0, impurity_mass(10) = 183.84_dp
    logical :: classical = .true.
    ! Numerical errors from three more solutions with lower resolutions
    logical :: errors = .true.
    type(neoclassical_options_t) :: options
    namelist /neoclassical/ equilibrium, s, density, electron_temperature, ion_temperature, &
        effective_charge, helicity, boozer, options, impurity_charge, impurity_mass, classical, errors
    type(vmec_flux_t) :: source
    type(sfl_flux_t) :: chart
    type(bootstrap_plasma_t) :: plasma
    type(bootstrap_surface_t), allocatable :: averages(:)
    type(neoclassical_surface_t), allocatable :: found(:), band(:)
    real(dp), allocatable :: rho(:)
    integer :: io, status, k, nfp, coarse
    if (command_argument_count() /= 1) call fail('usage: neoclassical_surfaces INPUT')
    call get_command_argument(1, path)
    open (newunit=io, file=trim(path), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(path))
    read (io, nml=neoclassical, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist neoclassical: '//trim(reason))
    close (io)
    rho = sqrt(pack(s, s > 0 .and. s <= 1))
    if (size(rho) == 0) call fail('no surface 0 < s <= 1')
    call vmec_flux_read(trim(equilibrium), 1.0_dp, source, status, reason)
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    nfp = source%state%nfp
    call sfl_flux_init(chart, source, SFL_BOOZER, nfp, 51, boozer(1), boozer(2), 4*boozer(1) + 1, &
        4*boozer(2) + 1, status)
    if (status /= 0) call fail('Boozer angles')
    plasma = bootstrap_plasma_t(density, electron_temperature, ion_temperature, effective_charge, &
        helicity)
    call bootstrap_chart_surfaces(chart, nfp, source%b0, rho, 65, 65, averages, status)
    if (status /= 0) call fail('surface averages')
    call neoclassical_surfaces(chart, nfp, source%b0, rho, plasma, options, found, status)
    print '(a)', '# s, <j.B> [T A/m^2] of drift kinetics and of the formula, dPhi/drho [V], '// &
        '<Gamma.grad rho> [m^-3 s^-1] of electrons and ions,', &
        '# <Q.grad rho> [W/m^3] of electrons and ions, deviation of |B| from its symmetry, status'
    if (errors) call error_lines()
    do k = 1, size(rho)
        ! Numbers of docs/bootstrap-current.md, the flux of the asymmetry grows with its square
        if (found(k)%asymmetry > 1.0e-3_dp .and. found(k)%asymmetry <= options%symmetry) &
            print '(a, f8.5, a)', '# s =', rho(k)**2, ' is solved with one angle. Left out: the '// &
            'fluxes of the asymmetry of |B|, in a quasi-axisymmetric field with 1.5 % of it 0.56 '// &
            'of the ion particle and 0.11 of the ion heat flux. options%symmetry = 0 keeps them'
    end do
    do k = 1, size(rho)
        print '(f8.5,8es14.6,i3)', rho(k)**2, found(k)%parallel, bootstrap_parallel(averages(k), &
            plasma, nfp), found(k)%potential, found(k)%particle, found(k)%energy, &
            found(k)%asymmetry, found(k)%status
    end do
    if (impurity_charge(1) > 0) call impurity()
    if (status /= 0) call fail('a surface has no solution, status 2: no electric field, 3: solver')
contains
    subroutine error_lines()
        call neoclassical_errors(chart, nfp, source%b0, rho, plasma, options, found, band, coarse)
        print '(a)', '# Numerical errors of the resolution in the same columns, estimated'
        do k = 1, size(rho)
            if (band(k)%status /= 0) then
                print '(a, f8.5, a)', '# error ', rho(k)**2, ' unknown'
            else
                print '(a, f8.5, es14.6, a14, 6es14.6)', '# error ', rho(k)**2, band(k)%parallel, &
                    '-', band(k)%potential, band(k)%particle, band(k)%energy
            end if
        end do
    end subroutine error_lines

    subroutine impurity()
        type(impurity_surface_t) :: surface
        type(moment_collisions_t) :: pair
        integer :: i
        type(ambipolar_surface_t) :: at
        real(dp) :: b0, asymmetry, geometric, diffusion, speed, n, te, ti, dn, dte, dti
        integer :: st
        print '(/, a)', '# s, charge, impurity <Gamma.grad rho>/n = -D d ln n/drho + V: D, V [1/s]'
        do k = 1, size(rho)
            call neoclassical_geometry(chart, nfp, source%b0, rho(k), helicity, options, at, b0, &
                asymmetry, st, geometric)
            if (st == 0) call impurity_surface(at%b, at%nper, at%q, at%i_over_g, at%kappa, &
                at%psi_r, merge(geometric, 0.0_dp, classical), options%legendre, surface, st)
            call plasma%at(rho(k)**2, n, te, ti, dn, dte, dti)
            if (st /= IMPURITY_OK) call fail('surface of the impurity')
            do i = 1, count(impurity_charge > 0)
                call impurity_pair(options%mass, impurity_mass(i), pair, st)
                if (st == IMPURITY_OK) call impurity_coefficients(surface, pair, effective_charge, &
                    n/effective_charge, ti, 2*rho(k)*dn/n, 2*rho(k)*dti/ti, found(k)%potential, &
                    impurity_charge(i), 1.0e-6_dp*n, diffusion, speed, st, options%logarithms(2))
                if (st /= IMPURITY_OK) call fail('flux of the impurity')
                print '(f8.5, f7.2, 2es14.6)', rho(k)**2, impurity_charge(i), diffusion, speed
            end do
        end do
    end subroutine impurity

    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'neoclassical_surfaces: '//message
        error stop 1
    end subroutine fail
end program neoclassical_surfaces_program
