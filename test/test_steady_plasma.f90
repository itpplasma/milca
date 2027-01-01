program test_steady_plasma
    ! Results of nested_equilibrium (docs/steady-plasma.md).
    ! voltage FILE: test/data/ohmic_tokamak.nml. benchmarks/steady-plasma/ohmic.py gives 48.922 mV
    !     in the limit of a large aspect ratio R/a = 20. The deviation of 1.07 %, 0.33 % and 0.08 % for
    !     R/a = 10, 20 and 40 falls as (a/R)^2.
    ! balance FILE: examples/steady-plasma/iter.nml. The heating is the injected power, the
    !     3.52 of the 17.59 MeV of each D-T reaction that the alpha particle takes, and the loop
    !     voltage times the current inside rho = 0.94.
    !     iota stays below sawtooth_iota.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_inquire_variable, &
        nf90_inquire_dimension, nf90_get_var, NF90_NOWRITE, NF90_NOERR
    implicit none
    character(512) :: mode, path
    real(dp), allocatable :: s(:), current(:), iota(:)
    real(dp) :: inside, t, ohmic
    integer :: ncid, j
    call get_command_argument(1, mode)
    call get_command_argument(2, path)
    if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'open'
    select case (mode)
    case ('voltage')
        call close('loop voltage', scalar('loop_voltage'), 4.892213e-2_dp, 5.0e-3_dp)
        call close('current', scalar('ctor'), 1.0e6_dp, 1.0e-6_dp)
    case ('balance')
        s = array('s'); current = array('toroidal_current'); iota = array('iota')
        j = count(s <= 0.94_dp**2); t = (0.94_dp**2 - s(j))/(s(j + 1) - s(j))
        inside = (1 - t)*current(j) + t*current(j + 1)
        ohmic = scalar('transport_heating') - scalar('transport_fusion')*3.52_dp/17.59_dp - 50.0e6_dp
        ! The difference of 255 MW keeps the 3.10^-6 of the last change of the iteration
        call close('ohmic heating', ohmic, scalar('loop_voltage')*inside, 2.0e-2_dp)
        if (maxval(iota) > 1 + 1.0e-6_dp) error stop 'iota above the limit of sawteeth'
        if (abs(iota(1) - 1) > 1.0e-6_dp) error stop 'no sawteeth'
        call close('current', scalar('ctor'), 15.0e6_dp, 1.0e-3_dp)
    case default
        error stop 'usage: test_steady_plasma voltage|balance FILE'
    end select
    if (nf90_close(ncid) /= NF90_NOERR) error stop 'close'
contains
    subroutine close(name, found, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: found, expected, tolerance
        print '(a, 2es14.6, a, es8.1)', name, found, expected, ' tolerance ', tolerance
        if (.not. abs(found/expected - 1) <= tolerance) error stop 'deviation'
    end subroutine close

    real(dp) function scalar(name) result(value)
        character(*), intent(in) :: name
        integer :: id
        if (nf90_inq_varid(ncid, name, id) /= NF90_NOERR) error stop 'variable'
        if (nf90_get_var(ncid, id, value) /= NF90_NOERR) error stop 'read'
    end function scalar

    function array(name) result(values)
        character(*), intent(in) :: name
        real(dp), allocatable :: values(:)
        integer :: id, dims(1), n
        if (nf90_inq_varid(ncid, name, id) /= NF90_NOERR) error stop 'variable'
        if (nf90_inquire_variable(ncid, id, dimids=dims) /= NF90_NOERR) error stop 'shape'
        if (nf90_inquire_dimension(ncid, dims(1), len=n) /= NF90_NOERR) error stop 'size'
        allocate (values(n))
        if (nf90_get_var(ncid, id, values) /= NF90_NOERR) error stop 'read'
    end function array
end program test_steady_plasma
