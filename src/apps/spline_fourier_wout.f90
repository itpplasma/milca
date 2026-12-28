module milca_spline_fourier_wout
    ! A spline-Fourier equilibrium as a VMEC wout file with the entries that the
    ! stability programs read. The map has VMEC's coordinates: the normalised toroidal
    ! flux, any poloidal angle and the cylindrical angle, left-handed (signgs = -1), so
    ! only the radial grid changes.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use netcdf, only: nf90_create, nf90_close, nf90_def_dim, nf90_def_var, nf90_enddef, &
        nf90_put_var, NF90_CLOBBER, NF90_DOUBLE, NF90_INT, NF90_NOERR
    use milca_spline_fourier_map, only: sf_map_t, sf_map_point, SF_R, SF_Z, SF_LAMBDA
    use milca_spline_fourier_surfaces, only: sf_surfaces_t, sf_to_surfaces
    use milca_spline_fourier_flux, only: sf_flux
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_complete_lambda
    implicit none
    private
    public :: sf_write_wout
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
contains
    subroutine sf_write_wout(map, path, ns, status, band_factor, flux)
        type(sf_map_t), intent(in) :: map
        character(*), intent(in) :: path
        !> Surfaces, equidistant in the toroidal flux.
        integer, intent(in) :: ns
        !> 0, or the error code of netCDF.
        integer, intent(out) :: status
        !> For the equilibrium at another resolution: factor of nested_error_band.
        real(dp), intent(in), optional :: band_factor
        !> The map as sf_flux on ns surfaces after vmec_flux_complete_lambda, computed if absent.
        type(vmec_flux_t), intent(in), optional :: flux
        type(sf_surfaces_t) :: surfaces
        type(vmec_flux_t) :: eq
        real(dp), allocatable :: c(:, :, :)
        integer, allocatable :: even(:), odd(:)
        real(dp), dimension(ns) :: s, iotas, pres, bvco, buco
        real(dp) :: drift(2), force(2), unused, x(3), b(3), jac, v(10)
        integer :: j, k, l, point_status, file, nmode, dims(3), ids(24)
        s = [((j - 1.0_dp)/(ns - 1), j=1, ns)]
        iotas = 0; pres = 0; bvco = 0; buco = 0
        call sf_to_surfaces(map, ns, surfaces)
        ! lambda with more modes than R and Z, zero there, where J^s is not small
        if (present(flux)) then
            eq = flux
        else
            call sf_flux(map, ns, 1.0_dp, eq, anisotropic=.true.)
            call vmec_flux_complete_lambda(eq, drift, force)
        end if
        associate (st => eq%state)
            allocate (c(st%mnmax, ns, 3), source=0.0_dp)
            c(:map%nmode, :, :) = surfaces%c
            do j = 2, ns
                c(:, j, SF_LAMBDA) = st%hl(:, j)*sqrt(st%sh(j))**st%parity
            end do
            even = pack([(k, k=1, st%mnmax)], st%odd == 0)
            odd = pack([(k, k=1, st%mnmax)], st%odd == 1)
        end associate
        nmode = size(even)
        do j = 2, ns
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
        call check(nf90_def_dim(file, 'mn_mode', nmode, dims(1)))
        call check(nf90_def_dim(file, 'radius', ns, dims(2)))
        call define(1, 'ns', NF90_INT, [integer ::])
        call define(2, 'nfp', NF90_INT, [integer ::])
        call define(3, 'mnmax', NF90_INT, [integer ::])
        call define(4, 'lasym__logical__', NF90_INT, [integer ::])
        call define(5, 'signgs', NF90_INT, [integer ::])
        call define(6, 'xm', NF90_DOUBLE, dims(:1))
        call define(7, 'xn', NF90_DOUBLE, dims(:1))
        call define(8, 'phi', NF90_DOUBLE, dims(2:2))
        call define(9, 'iotaf', NF90_DOUBLE, dims(2:2))
        call define(10, 'iotas', NF90_DOUBLE, dims(2:2))
        call define(11, 'presf', NF90_DOUBLE, dims(2:2))
        call define(12, 'pres', NF90_DOUBLE, dims(2:2))
        call define(13, 'bvco', NF90_DOUBLE, dims(2:2))
        call define(14, 'buco', NF90_DOUBLE, dims(2:2))
        call define(15, 'rmnc', NF90_DOUBLE, dims(:2))
        call define(16, 'zmns', NF90_DOUBLE, dims(:2))
        call define(17, 'lmns', NF90_DOUBLE, dims(:2))
        if (map%asymmetric) then
            call define(18, 'rmns', NF90_DOUBLE, dims(:2))
            call define(19, 'zmnc', NF90_DOUBLE, dims(:2))
            call define(20, 'lmnc', NF90_DOUBLE, dims(:2))
        end if
        if (allocated(map%hot)) then
            ! An addition to VMEC's format, presf stays the isotropic pressure alone.
            call check(nf90_def_dim(file, 'hot_coefficient', size(map%hot%profile), dims(3)))
            call define(21, 'hot_pressure', NF90_DOUBLE, dims(3:))
            call define(22, 'hot_anisotropy', NF90_DOUBLE, [integer ::])
            call define(23, 'hot_critical_field', NF90_DOUBLE, [integer ::])
        end if
        if (present(band_factor)) call define(24, 'band_factor', NF90_DOUBLE, [integer ::])
        call check(nf90_enddef(file))
        if (present(band_factor)) call check(nf90_put_var(file, ids(24), band_factor))
        call check(nf90_put_var(file, ids(1), ns))
        call check(nf90_put_var(file, ids(2), map%nfp))
        call check(nf90_put_var(file, ids(3), nmode))
        call check(nf90_put_var(file, ids(4), merge(1, 0, map%asymmetric)))
        call check(nf90_put_var(file, ids(5), -1))
        call check(nf90_put_var(file, ids(6), eq%state%xm(even)))
        call check(nf90_put_var(file, ids(7), eq%state%xn(even)))
        call check(nf90_put_var(file, ids(8), map%phiedge*s))
        call check(nf90_put_var(file, ids(9), surfaces%iota))
        call check(nf90_put_var(file, ids(10), iotas))
        call check(nf90_put_var(file, ids(11), surfaces%pres/mu0))
        call check(nf90_put_var(file, ids(12), pres/mu0))
        call check(nf90_put_var(file, ids(13), bvco))
        call check(nf90_put_var(file, ids(14), buco))
        call check(nf90_put_var(file, ids(15), c(even, :, SF_R)))
        call check(nf90_put_var(file, ids(16), c(even, :, SF_Z)))
        call check(nf90_put_var(file, ids(17), c(even, :, SF_LAMBDA)))
        if (map%asymmetric) then
            call check(nf90_put_var(file, ids(18), c(odd, :, SF_R)))
            call check(nf90_put_var(file, ids(19), -c(odd, :, SF_Z)))
            call check(nf90_put_var(file, ids(20), -c(odd, :, SF_LAMBDA)))
        end if
        if (allocated(map%hot)) then
            call check(nf90_put_var(file, ids(21), map%hot%profile/mu0))
            call check(nf90_put_var(file, ids(22), map%hot%anisotropy))
            call check(nf90_put_var(file, ids(23), map%hot%critical_field))
        end if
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
    end subroutine sf_write_wout
end module milca_spline_fourier_wout
