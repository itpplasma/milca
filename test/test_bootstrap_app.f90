program test_bootstrap_app
    ! Enclosed current and iota at s = 0.3, 0.5, 0.7, 0.9 of the equilibrium at beta 2.5 %
    ! of Landreman, Buller and Drevlak, Phys. Plasmas 29, 082501 (2022), from
    ! doi:10.5281/zenodo.6810762. The published <j . B> lies 2 to 3.3 % below
    ! the formula evaluated on the published field (simsopt), hence 3 % for the current and
    ! 0.01, 2 % of iota.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_inquire_variable, &
        nf90_inquire_dimension, nf90_get_var, NF90_NOWRITE, NF90_NOERR
    implicit none
    character(512) :: path
    real(dp), parameter :: at(4) = [0.3_dp, 0.5_dp, 0.7_dp, 0.9_dp]
    real(dp), parameter :: expected_i(4) = [7.8016e5_dp, 1.4972e6_dp, 2.2250e6_dp, 2.6812e6_dp]
    real(dp), parameter :: expected_iota(4) = [0.4125_dp, 0.4582_dp, 0.4813_dp, 0.4604_dp]
    real(dp), allocatable :: s(:), i(:), iota(:)
    real(dp) :: found(2), t
    integer :: ncid, k, j
    call get_command_argument(1, path)
    if (nf90_open(trim(path), NF90_NOWRITE, ncid) /= NF90_NOERR) error stop 'published: open'
    s = array(ncid, 's'); i = array(ncid, 'toroidal_current'); iota = array(ncid, 'iota')
    if (nf90_close(ncid) /= NF90_NOERR) error stop 'published: close'
    do k = 1, size(at)
        j = count(s <= at(k)); t = (at(k) - s(j))/(s(j + 1) - s(j))
        found = [(1 - t)*i(j) + t*i(j + 1), (1 - t)*iota(j) + t*iota(j + 1)]
        print '(a,f4.1,2es12.4,2f8.4)', 'published: s, current (A), iota ', at(k), &
            found(1), expected_i(k), found(2), expected_iota(k)
        if (abs(found(1)/expected_i(k) - 1) > 0.03_dp) error stop 'published: current'
        if (abs(found(2) - expected_iota(k)) > 0.01_dp) error stop 'published: iota'
    end do
contains
    function array(ncid, name) result(values)
        integer, intent(in) :: ncid
        character(*), intent(in) :: name
        real(dp), allocatable :: values(:)
        integer :: id, dims(1), n
        if (nf90_inq_varid(ncid, name, id) /= NF90_NOERR) error stop 'published: variable'
        if (nf90_inquire_variable(ncid, id, dimids=dims) /= NF90_NOERR) error stop 'published: shape'
        if (nf90_inquire_dimension(ncid, dims(1), len=n) /= NF90_NOERR) error stop 'published: size'
        allocate (values(n))
        if (nf90_get_var(ncid, id, values) /= NF90_NOERR) error stop 'published: read'
    end function array
end program test_bootstrap_app
