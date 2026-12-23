module milca_spline_fourier_wout
    ! A spline-Fourier equilibrium as a VMEC wout file with the entries that the
    ! stability programs read. The map has VMEC's coordinates: the normalised toroidal
    ! flux, any poloidal angle and the cylindrical angle, left-handed (signgs = -1), so
    ! only the radial grid changes.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_create, nf90_close, nf90_def_dim, nf90_def_var, nf90_enddef, &
        nf90_put_var, NF90_CLOBBER, NF90_DOUBLE, NF90_INT, NF90_NOERR
    use fortnum_bspline, only: bspline_workspace_t, bspline_init, bspline_set_knots, &
        bspline_eval_deriv
    use fortnum_status, only: fortnum_status_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_full, sf_map_point, SF_R, SF_Z, &
        SF_LAMBDA
    implicit none
    private
    public :: sf_write_wout
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
contains
    subroutine sf_write_wout(map, path, ns, status)
        type(sf_map_t), intent(in) :: map
        character(*), intent(in) :: path
        !> Surfaces, equidistant in the toroidal flux.
        integer, intent(in) :: ns
        !> 0, or the error code of netCDF.
        integer, intent(out) :: status
        real(dp), dimension(map%nmode, ns) :: rmnc, zmns, lmns
        real(dp), dimension(ns) :: s, iotaf, iotas, presf, pres, bvco, buco
        real(dp) :: unused, x(3), b(3), jac, v(10)
        integer :: j, k, l, point_status, file, dims(2), ids(17)
        s = [((j - 1.0_dp)/(ns - 1), j=1, ns)]
        iotas = 0; pres = 0; bvco = 0; buco = 0; lmns = 0
        do j = 1, ns
            rmnc(:, j) = coefficients(SF_R, s(j))
            zmns(:, j) = coefficients(SF_Z, s(j))
            call map%profile%evaluate(s(j), iotaf(j), presf(j), unused)
            if (j == 1) cycle
            ! lambda, the profiles and the currents lie on VMEC's half grid.
            lmns(:, j) = coefficients(SF_LAMBDA, s(j) - s(2)/2)
            call map%profile%evaluate(s(j) - s(2)/2, iotas(j), pres(j), unused)
        end do
        !$omp parallel do collapse(2) reduction(+: bvco, buco) default(shared) &
        !$omp private(x, b, jac, v, point_status, l)
        do j = 2, ns
            do k = 1, map%nphi
                do l = 1, map%ntheta
                    call sf_map_point(map, sqrt(s(j) - s(2)/2), map%theta(l), map%phi(k), x, &
                        b, jac, point_status, v)
                    bvco(j) = bvco(j) + b(1)*v(4) + b(2)*v(1) + b(3)*v(8)
                    buco(j) = buco(j) + b(1)*v(3) + b(3)*v(7)
                end do
            end do
        end do
        !$omp end parallel do
        bvco = bvco/(map%nphi*map%ntheta); buco = buco/(map%nphi*map%ntheta)
        status = nf90_create(path, NF90_CLOBBER, file)
        if (status /= NF90_NOERR) return
        call check(nf90_def_dim(file, 'mn_mode', map%nmode, dims(1)))
        call check(nf90_def_dim(file, 'radius', ns, dims(2)))
        call define(1, 'ns', NF90_INT, [integer ::])
        call define(2, 'nfp', NF90_INT, [integer ::])
        call define(3, 'mnmax', NF90_INT, [integer ::])
        call define(4, 'lasym__logical__', NF90_INT, [integer ::])
        call define(5, 'signgs', NF90_INT, [integer ::])
        call define(6, 'xm', NF90_DOUBLE, dims(:1))
        call define(7, 'xn', NF90_DOUBLE, dims(:1))
        call define(8, 'phi', NF90_DOUBLE, dims(2:))
        call define(9, 'iotaf', NF90_DOUBLE, dims(2:))
        call define(10, 'iotas', NF90_DOUBLE, dims(2:))
        call define(11, 'presf', NF90_DOUBLE, dims(2:))
        call define(12, 'pres', NF90_DOUBLE, dims(2:))
        call define(13, 'bvco', NF90_DOUBLE, dims(2:))
        call define(14, 'buco', NF90_DOUBLE, dims(2:))
        call define(15, 'rmnc', NF90_DOUBLE, dims)
        call define(16, 'zmns', NF90_DOUBLE, dims)
        call define(17, 'lmns', NF90_DOUBLE, dims)
        call check(nf90_enddef(file))
        call check(nf90_put_var(file, ids(1), ns))
        call check(nf90_put_var(file, ids(2), map%nfp))
        call check(nf90_put_var(file, ids(3), map%nmode))
        call check(nf90_put_var(file, ids(4), 0))
        call check(nf90_put_var(file, ids(5), -1))
        call check(nf90_put_var(file, ids(6), real(map%m, dp)))
        call check(nf90_put_var(file, ids(7), real(map%n*map%nfp, dp)))
        call check(nf90_put_var(file, ids(8), map%phiedge*s))
        call check(nf90_put_var(file, ids(9), iotaf))
        call check(nf90_put_var(file, ids(10), iotas))
        call check(nf90_put_var(file, ids(11), presf/mu0))
        call check(nf90_put_var(file, ids(12), pres/mu0))
        call check(nf90_put_var(file, ids(13), bvco))
        call check(nf90_put_var(file, ids(14), buco))
        call check(nf90_put_var(file, ids(15), rmnc))
        call check(nf90_put_var(file, ids(16), zmns))
        call check(nf90_put_var(file, ids(17), lmns))
        call check(nf90_close(file))
    contains
        subroutine check(code)
            integer, intent(in) :: code
            if (status == NF90_NOERR) status = code
        end subroutine check

        subroutine define(k, name, kind, shape)
            integer, intent(in) :: k, kind, shape(:)
            character(*), intent(in) :: name
            call check(nf90_def_var(file, name, kind, shape, ids(k)))
        end subroutine define

        function coefficients(field, flux) result(values)
            integer, intent(in) :: field
            real(dp), intent(in) :: flux
            real(dp) :: values(map%nmode), c(map%nbasis, map%nmode, 3), basis(0:0, map%nbasis)
            type(bspline_workspace_t) :: ws
            type(fortnum_status_t) :: st
            if (field == SF_LAMBDA .and. map%harmonic) then
                values = sqrt(flux)**map%m*map%y(1, :, SF_LAMBDA)
                return
            end if
            call sf_map_full(map, c)
            call bspline_init(ws, map%degree + 1, map%nelem + 1, st)
            call bspline_set_knots(ws, map%breaks, st)
            call bspline_eval_deriv(ws, sqrt(flux), 0, basis, st)
            values = matmul(basis(0, :), c(:, :, field))
        end function coefficients
    end subroutine sf_write_wout
end module milca_spline_fourier_wout
