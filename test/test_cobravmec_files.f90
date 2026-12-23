program test_cobravmec_files
    ! Files for COBRAVMEC from a wout file with the entries of VMEC++ only.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf
    use milca_cobravmec_files
    implicit none
    integer, parameter :: ns = 5, xm(4) = [0, 0, 1, 1], xn(4) = [0, 2, 0, -2]
    character(9), parameter :: scalars(5) = [character(9) :: 'nfp', 'ns', 'mpol', 'ntor', &
        'signgs'], modes(4) = [character(9) :: 'xm', 'xn', 'xm_nyq', 'xn_nyq'], &
        tables(10) = [character(9) :: 'rmnc', 'zmns', 'lmns', 'gmnc', 'bmnc', 'bsubumnc', &
        'bsubvmnc', 'bsubsmns', 'bsupumnc', 'bsupvmnc']
    real(dp), parameter :: p(ns) = [0.0_dp, 9e3_dp, 7e3_dp, 5e3_dp, 3e3_dp]
    integer, parameter :: numbers(5) = [2, ns, 2, 1, -1]
    real(dp) :: r(4, ns), z(4, ns), found(4, ns), axis(2), length, field, one, rho
    type(cobra_t) :: a, b
    integer :: id, dim(2), v(20), k, j, n, status
    ! R = 3 + 0.2 cos 2 phi + rho (0.5 cos theta + 0.1 cos(theta + 2 phi)) at the edge has the
    ! largest value 3.8 and the smallest 2.6 - 0.2 = 2.4 at theta = pi, phi = pi/2.
    do j = 1, ns
        rho = sqrt((j - 1)/4.0_dp)
        r(:, j) = [3.0_dp, 0.2_dp, 0.5_dp*rho, 0.1_dp*rho]
        z(:, j) = [0.0_dp, -0.3_dp, 0.5_dp*rho, 0.1_dp*rho]
    end do
    call ok(nf90_create('cobra_small.nc', NF90_CLOBBER, id))
    call ok(nf90_def_dim(id, 'mn_mode', 4, dim(1)))
    call ok(nf90_def_dim(id, 'radius', ns, dim(2)))
    do k = 1, 5
        call ok(nf90_def_var(id, trim(scalars(k)), NF90_INT, v(k)))
    end do
    do k = 1, 4
        call ok(nf90_def_var(id, trim(modes(k)), NF90_DOUBLE, dim(1), v(5 + k)))
    end do
    do k = 1, 10
        call ok(nf90_def_var(id, trim(tables(k)), NF90_DOUBLE, dim, v(9 + k)))
    end do
    call ok(nf90_def_var(id, 'pres', NF90_DOUBLE, dim(2), v(20)))
    call ok(nf90_enddef(id))
    do k = 1, 5
        call ok(nf90_put_var(id, v(k), numbers(k)))
    end do
    do k = 1, 4
        call ok(nf90_put_var(id, v(5 + k), real(merge(xm, xn, mod(k, 2) == 1), dp)))
    end do
    do k = 1, 10
        call ok(nf90_put_var(id, v(9 + k), merge(z, k*r, k == 2)))
    end do
    call ok(nf90_put_var(id, v(20), p))
    call ok(nf90_close(id))

    call cobra_units('cobra_small.nc', length, field, n, status)
    call require(status == 0 .and. n == ns .and. abs(length - 3.1_dp) < 1e-12_dp .and. &
        abs(field - 1) < 1e-12_dp, 'units of the source file')
    call cobra_equilibrium('cobra_small.nc', 'cobra_full.nc', status)
    call require(status == 0, 'equilibrium not written')
    call cobra_units('cobra_full.nc', length, field, n, status)
    call require(status == 0 .and. n == ns .and. abs(length - 3.1_dp) < 1e-12_dp .and. &
        abs(field - 1) < 1e-12_dp, 'units of the written file')
    call ok(nf90_open('cobra_full.nc', NF90_NOWRITE, id))
    call ok(nf90_inq_varid(id, 'raxis_cc', k)); call ok(nf90_get_var(id, k, axis))
    call require(all(abs(axis - [3.0_dp, 0.2_dp]) < 1e-12_dp), 'R of the axis')
    call ok(nf90_inq_varid(id, 'zaxis_cs', k)); call ok(nf90_get_var(id, k, axis))
    call require(all(abs(axis - [0.0_dp, -0.3_dp]) < 1e-12_dp), 'Z of the axis')
    call ok(nf90_inq_varid(id, 'betaxis', k)); call ok(nf90_get_var(id, k, one))
    call require(abs(one/(16e-7_dp*acos(-1.0_dp)*5e3_dp) - 1) < 1e-12_dp, 'betaxis')
    call ok(nf90_inq_varid(id, 'bsupvmnc', k)); call ok(nf90_get_var(id, k, found))
    call require(all(abs(found - 10*r) < 1e-12_dp), 'table of coefficients')
    call ok(nf90_close(id))

    a%extension = 'small'; a%wells = 7; a%geometric = .true.
    a%zeta = [0.0_dp, 22.5_dp]; a%theta = [0.0_dp, 120.0_dp, 240.0_dp]; a%surface = [2, 4]
    call cobra_write('in_cobra.small', a, status)
    call require(status == 0, 'input not written')
    call cobra_read('in_cobra.small', b, status)
    call require(status == 0 .and. b%extension == 'small' .and. b%wells == 7 .and. &
        b%mode == 1 .and. b%geometric .and. .not. b%tokamak, 'settings')
    call require(size(b%zeta) == 2 .and. size(b%theta) == 3 .and. size(b%surface) == 2, 'sizes')
    call require(all(abs(b%zeta - a%zeta) < 1e-9_dp) .and. &
        all(abs(b%theta - a%theta) < 1e-9_dp) .and. all(b%surface == a%surface), 'lists')
contains
    subroutine ok(code)
        integer, intent(in) :: code
        call require(code == NF90_NOERR, trim(nf90_strerror(code)))
    end subroutine ok

    subroutine require(good, message)
        logical, intent(in) :: good
        character(*), intent(in) :: message
        if (good) return
        print '(a)', 'FAIL '//message
        error stop 1
    end subroutine require
end program test_cobravmec_files
