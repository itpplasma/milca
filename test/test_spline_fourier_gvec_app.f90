program test_spline_fourier_gvec_app
    ! nested_equilibrium (spline_fourier, GVEC's lambda space) on a public
    ! deck at GVEC's resolution against GVEC's converged state:
    ! usage RESULT.nc W_GVEC TOL_W [AXIS AXIS_GVEC TOL_AXIS [RAXIS SURFACES]].
    ! W relative to GVEC's W, the axis as max |dR|, |dZ| on the 64 planes
    ! of one period (m). The error bands have to hold the axis radius RAXIS and
    ! the distance SURFACES (m) of the flux surfaces from a finer state, the
    ! latter within a factor of 5.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, &
        nf90_get_att, NF90_NOWRITE, NF90_NOERR, NF90_GLOBAL
    implicit none
    character(512) :: path, arg
    character(8) :: converged
    real(dp) :: w, wref, tolw, tola, mine(3, 64), ref(3, 64), e
    integer :: ncid, varid
    call get_command_argument(1, path)
    call get_command_argument(2, arg); read (arg, *) wref
    call get_command_argument(3, arg); read (arg, *) tolw
    if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open result'
    if (nf90_get_att(ncid, NF90_GLOBAL, 'converged', converged) /= NF90_NOERR) &
        error stop 'converged attribute'
    if (trim(converged) /= 'true') error stop 'not converged'
    if (nf90_inq_varid(ncid, 'energy', varid) /= NF90_NOERR) error stop 'energy'
    if (nf90_get_var(ncid, varid, w) /= NF90_NOERR) error stop 'energy value'
    if (nf90_close(ncid) /= NF90_NOERR) error stop 'close'
    e = abs(w - wref)/abs(wref)
    print '(a,es24.15,a,es10.2,a,es8.1,a)', 'W ', w, ', relative to GVEC ', e, &
        ' (tolerance ', tolw, ')'
    if (.not. e <= tolw) error stop 'energy differs from GVEC'
    if (command_argument_count() >= 8) call check_bands
    if (command_argument_count() < 6) stop
    call get_command_argument(4, arg); call read_axis(arg, mine)
    call get_command_argument(5, arg); call read_axis(arg, ref)
    call get_command_argument(6, arg); read (arg, *) tola
    e = max(maxval(abs(mine(2, :) - ref(2, :))), maxval(abs(mine(3, :) - ref(3, :))))
    print '(a,es10.2,a,es8.1,a)', 'axis max |dR|, |dZ| (m) ', e, ' (tolerance ', tola, ')'
    if (maxval(abs(mine(1, :) - ref(1, :))) > 1e-9_dp) error stop 'axis planes differ'
    if (.not. e <= tola) error stop 'axis differs from GVEC'
contains
    subroutine check_bands
        real(dp) :: raxis, surfaces, band
        call get_command_argument(7, arg); read (arg, *) raxis
        call get_command_argument(8, arg); read (arg, *) surfaces
        band = value('surfaces_error')
        print '(2(a,es10.2))', 'surfaces within (m) ', band, ', distance ', surfaces
        if (band < surfaces .or. band > 5*surfaces) error stop 'band of the flux surfaces'
        band = value('raxis_error')
        print '(2(a,es10.2))', 'axis within (m) ', band, ', distance ', abs(value('raxis_cc') - raxis)
        if (.not. abs(value('raxis_cc') - raxis) <= band) error stop 'band of the axis'
    end subroutine

    real(dp) function value(name) result(x)
        character(*), intent(in) :: name
        if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open result'
        if (nf90_inq_varid(ncid, name, varid) /= NF90_NOERR) error stop 'no error band'
        if (nf90_get_var(ncid, varid, x) /= NF90_NOERR) error stop 'value'
        if (nf90_close(ncid) /= NF90_NOERR) error stop 'close'
    end function

    subroutine read_axis(file, a)
        character(*), intent(in) :: file
        real(dp), intent(out) :: a(3, 64)
        character(256) :: line
        integer :: u, k
        open (newunit=u, file=trim(file), status='old')
        k = 0
        do while (k < 64)
            read (u, '(a)') line
            if (line(1:1) == '#') cycle
            k = k + 1
            read (line, *) a(:, k)
        end do
        close (u)
    end subroutine
end program test_spline_fourier_gvec_app
