program test_nested_equilibrium_app
    ! Checks output/nested_equilibrium.nc against the same input solved by a
    ! VMEC code: usage RESULT RAXIS WB [VOLUME [IOTA_EDGE]]. The axis must agree
    ! to 1.5 mm, the magnetic energy to 2e-5, the volume (when given, > 0) to
    ! 1e-4 and the edge iota (when given) to 1e-3. With RAXIS = failure the
    ! result must instead report converged = false and a failure reason, which
    ! contains the word given as WB (when given). With RAXIS a .nc file, the
    ! expected values are that result's (the same equilibrium solved otherwise),
    ! and an optional third argument scales all four tolerances.
    ! With RAXIS = boundary and WB the exported surface_s1.00.txt, the volume
    ! enclosed by that surface must be the result's volume_p to 1e-3.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, &
        nf90_get_att, NF90_NOWRITE, NF90_NOERR, NF90_GLOBAL
    implicit none
    character(256) :: path, arg
    character(8) :: converged
    character(256) :: failure
    real(dp) :: volume, raxis, wb, iota_edge, expected(4), scale
    logical :: check_iota
    integer :: ncid, k
    call get_command_argument(1, path)
    call get_command_argument(2, arg)
    if (trim(arg) == 'boundary') then
        call check_boundary()
        stop
    end if
    expected = -1; scale = 1
    check_iota = command_argument_count() >= 5
    call get_command_argument(2, arg)
    if (len_trim(arg) > 3 .and. index(arg, '.nc') == len_trim(arg) - 2) then
        if (nf90_open(trim(arg), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open reference'
        if (nf90_get_att(ncid, NF90_GLOBAL, 'converged', converged) /= NF90_NOERR) &
            error stop 'reference converged attribute'
        if (trim(converged) /= 'true') error stop 'reference not converged'
        expected = [scalar('raxis_cc'), scalar('wb'), scalar('volume_p'), scalar('iotaf_edge')]
        if (nf90_close(ncid) /= NF90_NOERR) error stop 'close reference'
        check_iota = .true.
        if (command_argument_count() >= 3) then
            call get_command_argument(3, arg); read (arg, *) scale
        end if
    else if (trim(arg) /= 'failure') then
        do k = 2, min(command_argument_count(), 5)
            call get_command_argument(k, arg); read (arg, *) expected(k - 1)
        end do
    end if
    if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open result'
    if (nf90_get_att(ncid, NF90_GLOBAL, 'converged', converged) /= NF90_NOERR) &
        error stop 'converged attribute'
    call get_command_argument(2, arg)
    if (trim(arg) == 'failure') then
        failure = ''
        if (nf90_get_att(ncid, NF90_GLOBAL, 'failure', failure) /= NF90_NOERR) &
            error stop 'failure attribute'
        if (trim(converged) /= 'false' .or. len_trim(failure) == 0) error stop 'failure not reported'
        ! an optional third argument is a word the reason must contain
        if (command_argument_count() >= 3) then
            call get_command_argument(3, arg)
            if (index(failure, trim(arg)) == 0) error stop 'unexpected failure reason'
        end if
        print '(2a)', 'PASS failure reported: ', trim(failure)
        stop
    end if
    volume = scalar('volume_p'); wb = scalar('wb')
    ! Sections normal to a curve: the axis is given along its normal
    if (nf90_inq_varid(ncid, 'axis_q1', k) == NF90_NOERR) then
        raxis = scalar('axis_q1')
    else
        raxis = scalar('raxis_cc')
    end if
    iota_edge = scalar('iotaf_edge')
    if (nf90_close(ncid) /= NF90_NOERR) error stop 'close result'
    print '(a,4es16.8)', 'volume, raxis, wb, iota edge: ', volume, raxis, wb, iota_edge
    if (trim(converged) /= 'true') error stop 'not converged'
    if (abs(raxis - expected(1)) > scale*1.5e-3_dp) error stop 'axis'
    if (abs(wb/expected(2) - 1) > scale*2e-5_dp) error stop 'magnetic energy'
    if (expected(3) > 0 .and. abs(volume/expected(3) - 1) > scale*1e-4_dp) error stop 'volume'
    if (check_iota .and. abs(iota_edge - expected(4)) > scale*1e-3_dp) error stop 'edge iota'
    print '(a)', 'PASS nested equilibrium'
contains
    subroutine check_boundary()
        ! Pappus by plane: V = int dphi int R dR dZ, polygon moments in each of
        ! the equally spaced planes of one period
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: row(5), first(5), last(5), moment, total
        integer :: u, io, planes
        call get_command_argument(3, arg)
        if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open result'
        volume = scalar('volume_p')
        if (nf90_close(ncid) /= NF90_NOERR) error stop 'close result'
        open (newunit=u, file=trim(arg), status='old', action='read', iostat=io)
        if (io /= 0) error stop 'no exported boundary'
        read (u, *)
        total = 0; planes = 0
        read (u, *, iostat=io) first
        if (io /= 0) error stop 'empty boundary'
        do
            moment = 0; last = first
            do
                read (u, *, iostat=io) row
                if (io /= 0) exit
                if (abs(row(1) - first(1)) > 1e-12_dp) exit
                moment = moment + edge(last, row); last = row
            end do
            total = total + moment + edge(last, first); planes = planes + 1
            if (io /= 0) exit
            first = row
        end do
        close (u)
        total = 2*pi*abs(total)/planes
        print '(a,2es16.8)', 'volume of the exported boundary, volume_p: ', total, volume
        if (abs(total/volume - 1) > 1e-3_dp) error stop 'exported boundary volume'
        print '(a)', 'PASS exported boundary'
    end subroutine

    real(dp) function edge(a, b)
        ! int R dR dZ of the polygon: contribution of the edge a -> b
        real(dp), intent(in) :: a(5), b(5)
        edge = (a(3) + b(3))*(a(3)*b(4) - b(3)*a(4))/6
    end function

    real(dp) function scalar(name) result(x)
        character(*), intent(in) :: name
        integer :: varid
        if (nf90_inq_varid(ncid, name, varid) /= NF90_NOERR) error stop name
        if (nf90_get_var(ncid, varid, x) /= NF90_NOERR) error stop name
    end function
end program
