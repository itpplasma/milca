!> One field line of a VMEC equilibrium for the nonlinear flux tube and for the rule of linear modes (README.md).
!! usage: benchmark_stellarator_tube WOUT RHO ZETA0 TURNS POINTS_PER_TURN TPRIM FPRIM OUT
!! TPRIM, FPRIM: -d ln(T, n)/d rho. Writes OUT.csv, the line as gk_tube_turb reads it in
!! `line`, and prints its length, <|grad x|>, the minor radius [m], the reference field [T] and the heat flux <Q.grad x> of the
!! ions of rule (I9) with Boltzmann electrons over n T (T/m)^(1/2) (rho_i/a)^2, in all and per unit ln k_y.
program benchmark_stellarator_tube
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use milca_flux_chart, only: flux_point_t
    use milca_gk_line, only: gk_species_t
    use milca_gk_turbulent_flux, only: gk_turbulent_flux, binormal, k_binormal
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_itg_lines, only: field_line, turn_length
    use milca_profile_geometry, only: profile_geometry_t, geometry_chart
    implicit none
    integer, parameter :: cells = 60
    character(512) :: path, out, word, reason
    real(dp) :: value(6), length, major, minor, reference, flux(2, 3, 2), spectrum(binormal)
    real(dp), allocatable :: line(:, :)
    type(vmec_flux_t) :: eq
    type(flux_point_t) :: e
    type(profile_geometry_t) :: g
    type(gk_species_t) :: s(2)
    integer :: k, status, unit, points
    if (command_argument_count() /= 8) call fail('usage: see the head of the source')
    call get_command_argument(1, path); call get_command_argument(8, out)
    do k = 1, 6
        call get_command_argument(k + 1, word); read (word, *) value(k)
    end do
    associate (rho => value(1), zeta0 => value(2), turns => value(3), tprim => value(5), fprim => value(6))
        call vmec_flux_read(trim(path), 1.0_dp, eq, status, reason)
        if (status /= 0) call fail(trim(reason))
        major = 0
        do k = 1, 16
            call eq%evaluate(1.0e-3_dp, 0.0_dp, 2*acos(-1.0_dp)*k/(16*eq%state%nfp), e)
            major = major + norm2(e%x(1:2))/16
        end do
        call geometry_chart(eq, eq%state%nfp, eq%b0, major, cells, 0.9_dp, g, status)
        if (status /= 0) call fail('geometry')
        ! Radius and field of milca_profile_turbulence
        minor = g%radius(cells) + g%slope(cells)*(1 - (cells - 0.5_dp)*g%edge/cells)
        call eq%evaluate(g%edge, 0.0_dp, 0.0_dp, e)
        reference = abs(e%psi1)/(g%edge*minor**2)
        call turn_length(eq, rho, 0.0_dp, zeta0, minor, length, status)
        if (status /= 0) call fail('length of the line')
        points = nint(turns*value(4))
        allocate (line(8, points))
        call field_line(eq, rho, 0.0_dp, zeta0, minor, reference, turns*length/points, line, status)
        if (status /= 0) call fail('field line')
        open (newunit=unit, file=trim(out)//'.csv', status='replace', action='write')
        write (unit, '(a)') '# '//trim(path)
        write (unit, '(2(f0.6, ","), a)') tprim, fprim, '0'
        write (unit, '(7(es16.9, ","), es16.9)') line
        close (unit)
        s(1) = gk_species_t(1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, fprim, tprim, 0.0_dp, boltzmann=.false.)
        s(2) = gk_species_t(-1.0_dp, 1.0_dp, 1.0_dp, 1/1836.0_dp, fprim, tprim, 0.0_dp, boltzmann=.true.)
        call gk_turbulent_flux(line, turns*length/points, turns, s, flux, status, spectrum=spectrum, stellarator=.true.)
        if (status /= 0) call fail('modes')
        print '(a, 5(1x, es13.6))', trim(out), turns*length, sum(sqrt(line(2, :))/line(1, :))/sum(1/line(1, :)), minor, &
            reference*eq%b0, sum(flux(2, :, 1)*[1.0_dp, fprim, tprim])
        print '(a, *(f6.3, ":", es9.2))', '# ', (k_binormal(k), spectrum(k), k=1, binormal)
    end associate
contains
    subroutine fail(message)
        character(*), intent(in) :: message
        write (error_unit, '(a)') 'stellarator_tube: '//message
        error stop 1
    end subroutine fail
end program benchmark_stellarator_tube
