!> Loss of fusion alpha particles from the confined plasma of a VMEC equilibrium until they are
!! slowed down (docs/wall-loads.md, "Confined region").
!! Usage: alpha_orbits INPUT, with INPUT a namelist &alpha in SI units (examples/alpha-orbits).
program alpha_orbits
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit
    use milca_boozer_mc, only: boozer_mc_field_t, boozer_mc_field, boozer_mc_profiles, &
        boozer_mc_control_t, boozer_mc_end_t, boozer_mc_run, boozer_mc_loss, BOOZER_MC_OK, &
        END_THERMAL, END_LOST
    use milca_booz_xform_file, only: booz_xform_strength
    use milca_flux_chart, only: flux_point_t
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    use milca_species, only: qe => elementary_charge_si
    implicit none
    real(dp), parameter :: dalton = 1.66053906892e-27_dp
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: most = 1000
    ! Electron density [m^-3], temperature [eV] and births up to a factor at equal distances of
    ! sqrt(s) from 0 to 1, output times [s], factor of the field
    real(dp) :: density(most) = -1, temperature(most) = -1, births(most) = -1, times(100) = -1
    real(dp) :: energy = 3.52e6_dp, field = 1
    ! Fuel ions: mass in u and share of the electron density for the charge
    real(dp) :: ion_mass(10) = 0, ion_charge(10) = 1, ion_share(10) = 0
    ! Harmonics m and n/nfp of the Boozer angles, radii and angles of the table of |B|
    integer :: boozer(2) = [16, 12], grid(3) = [48, 64, 48], surfaces = 65
    character(1024) :: equilibrium = '', markers_file = '', path, reason
    ! Births given as lines s, theta, zeta, v_par/v in Boozer angles, and their mass in u
    character(1024) :: births_file = ''
    real(dp) :: mass = 4.0015_dp
    ! Field strength from a file of booz_xform. lambda of the equilibrium file even if it leaves a
    ! radial current. Radial covariant component of the field
    character(1024) :: strength_file = ''
    logical :: own_lambda = .false., radial = .true.
    ! Largest variation of the covariant components on a surface over G
    real(dp) :: most_deviation = 0.02_dp
    type(boozer_mc_control_t) :: control
    namelist /alpha/ equilibrium, density, temperature, births, times, energy, field, ion_mass, &
        ion_charge, ion_share, boozer, surfaces, grid, control, markers_file, &
        births_file, mass, strength_file, own_lambda, radial, most_deviation
    type(vmec_flux_t) :: source
    type(sfl_flux_t) :: chart
    type(flux_point_t) :: place
    type(boozer_mc_field_t) :: f
    type(mc_plasma_t) :: ions
    type(mc_particle_t) :: particle
    type(boozer_mc_end_t), allocatable :: ends(:)
    integer(int64) :: clock(3), rate
    real(dp), allocatable :: given(:, :), strength(:, :, :)
    real(dp) :: line(4)
    integer :: io, status, k, n
    ion_mass(:2) = [2.0141_dp, 3.0160_dp]; ion_share(:2) = 0.5_dp
    times(:4) = [1e-4_dp, 1e-3_dp, 1e-2_dp, 1.0_dp]
    if (command_argument_count() /= 1) call fail('usage: alpha_orbits INPUT')
    call get_command_argument(1, path)
    open (newunit=io, file=trim(path), status='old', action='read', iostat=status)
    if (status /= 0) call fail('cannot open '//trim(path))
    read (io, nml=alpha, iostat=status, iomsg=reason)
    if (status /= 0) call fail('namelist alpha: '//trim(reason))
    close (io)
    call system_clock(clock(1), rate)
    call vmec_flux_read(trim(equilibrium), 1.0_dp, source, status, reason, &
        own_lambda=own_lambda)
    if (status /= 0) call fail(trim(equilibrium)//': '//trim(reason))
    call sfl_flux_init(chart, source, SFL_BOOZER, source%state%nfp, surfaces, boozer(1), boozer(2), &
        4*boozer(1) + 1, 4*boozer(2) + 1, status)
    if (status /= 0) call fail('Boozer angles')
    if (strength_file /= '') then
        call booz_xform_strength(trim(strength_file), &
            [((2*k - 1.0_dp)/(2*grid(1) - 1), k=1, grid(1))], &
            [(2*pi*(k - 1)/grid(2), k=1, grid(2))], &
            [(2*pi*(k - 1)/(grid(3)*source%state%nfp), k=1, grid(3))], strength, status)
        if (status /= 0) call fail('cannot read '//trim(strength_file))
        strength = strength*field
    end if
    ! an array that is not allocated is an absent argument
    call boozer_mc_field(f, chart, source%state%nfp, source%b0*field, grid, status, radial, strength, &
        most_deviation)
    if (status /= BOOZER_MC_OK) then
        write (error_unit, '(a, es9.2)') 'covariant components: ', f%deviation
        call fail('field in Boozer angles')
    end if
    if (births_file /= '') then
        open (newunit=io, file=trim(births_file), status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//trim(births_file))
        n = 0
        do
            read (io, *, iostat=status) line
            if (status /= 0) exit
            n = n + 1
        end do
        if (.not. is_iostat_end(status)) call fail(trim(births_file)//' needs four numbers per line')
        rewind (io)
        allocate (given(4, n))
        read (io, *) given
        close (io)
    end if
    n = count(density >= 0)
    if (n > 0) then
        call boozer_mc_profiles(f, density(:n), temperature(:n), births(:n), status)
        if (status /= BOOZER_MC_OK) call fail('density, temperature and births need the same radii')
    end if
    ions%mass = pack(ion_mass, ion_share > 0)*dalton
    ions%charge = pack(ion_charge, ion_share > 0)
    ions%share = pack(ion_share, ion_share > 0)
    particle%mass = mass*dalton; particle%nuclear = 2
    call system_clock(clock(2))
    call boozer_mc_run(f, ions, particle, 2.0_dp, energy*qe, control, ends, status, given)
    if (status /= BOOZER_MC_OK) call fail('orbits')
    call system_clock(clock(3))
    print '(a)', 'time_s,lost,error,energy_lost,error,slowed_down'
    do k = 1, count(times > 0)
        print '(es9.2,5(",",f8.5))', times(k), boozer_mc_loss(ends, times(k)), &
            count(ends%kind == END_THERMAL .and. ends%t <= times(k))/real(size(ends), dp)
    end do
    write (error_unit, '(a, es9.2, a, f7.3, a, f8.2, a, f9.2, a)') 'covariant components: ', &
        f%deviation, ', |B| along the field: ', f%variation, ' 1/m, field ', &
        real(clock(2) - clock(1), dp)/rate, ' s, orbits ', real(clock(3) - clock(2), dp)/rate, ' s'
    if (markers_file /= '') then
        open (newunit=io, file=trim(markers_file), status='replace')
        write (io, '(a)') 'kind,time_s,energy_J,s,pitch,field_T,theta,zeta,s_end,x_m,y_m,z_m'
        do k = 1, size(ends)
            call chart%evaluate(sqrt(ends(k)%s_end), ends(k)%theta, ends(k)%zeta, place)
            write (io, '(i0,11(",",es15.7))') ends(k)%kind, ends(k)%t, ends(k)%energy, ends(k)%s, &
                ends(k)%pitch, ends(k)%b, ends(k)%theta, ends(k)%zeta, ends(k)%s_end, place%x
        end do
        close (io)
    end if
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'alpha_orbits: '//message
        error stop 1
    end subroutine fail
end program alpha_orbits
