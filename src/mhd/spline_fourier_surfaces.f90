module milca_spline_fourier_surfaces
    ! A spline-Fourier map on ns surfaces equidistant in the toroidal flux, in the
    ! layout of a VMEC wout file (R, Z, iota and p on the full grid, lambda on the
    ! half grid), and the transpose of this linear map.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_radial_basis, sf_map_lambda, region_of, SF_LAMBDA
    implicit none
    private
    public :: sf_surface_count, sf_surfaces_t, sf_to_surfaces, sf_from_surfaces
    public :: sf_profile_size, sf_profile_basis

    !> Coefficients (mode, surface, field) of R, Z, lambda, iota and mu0 p.
    type :: sf_surfaces_t
        real(dp), allocatable :: c(:, :, :), iota(:), pres(:)
    end type sf_surfaces_t
contains
    pure integer function sf_surface_count(map) result(ns)
        !! Surfaces uniform in s = rho^2 that keep the error of the cubic splines of their readers
        !! below that of the map: spacing h/4 for the smallest element h in rho, eight surfaces
        !! in such an element at the edge. At least 401.
        type(sf_map_t), intent(in) :: map
        associate (x => map%packing, last => size(map%packing))
            ns = max(401, 1 + ceiling(4*map%elements/((last - 1)*minval(x(2:) - x(:last - 1)))))
        end associate
    end function sf_surface_count

    subroutine sf_to_surfaces(map, ns, surfaces)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: ns
        type(sf_surfaces_t), intent(out) :: surfaces
        real(dp) :: psi(0:map%degree, 0:0, 0:map%mpol), unused
        integer :: j, k, f, e, status
        allocate (surfaces%c(map%nmode, ns, 3), surfaces%iota(ns), surfaces%pres(ns), &
            source=0.0_dp)
        do j = 1, ns
            call map%profile%evaluate(flux(j, ns, 1), surfaces%iota(j), surfaces%pres(j), unused)
            do f = 1, 3
                if (f == SF_LAMBDA .and. j == 1) cycle
                call sf_map_radial_basis(map, sqrt(flux(j, ns, f)), e, psi, status)
                do k = 1, map%nmode
                    if (f == SF_LAMBDA) then
                        surfaces%c(k, j, f) = sf_map_lambda(map, k, sqrt(flux(j, ns, f)), e, psi(:, 0, map%m(k)))
                    else
                        surfaces%c(k, j, f) = sum(psi(:, 0, map%m(k))*map%y(e:e + map%degree, k, f))
                    end if
                end do
            end do
        end do
    end subroutine sf_to_surfaces

    subroutine sf_from_surfaces(map, surfaces, y, iota, pressure)
        ! Transpose of sf_to_surfaces: derivatives in the surface data become
        ! derivatives in map%y and in the profile coefficients (sf_profile_basis).
        type(sf_map_t), intent(in) :: map
        type(sf_surfaces_t), intent(in) :: surfaces
        real(dp), allocatable, intent(out) :: y(:, :, :), iota(:), pressure(:)
        real(dp) :: psi(0:map%degree, 0:0, 0:map%mpol)
        real(dp), allocatable :: basis_iota(:, :), basis_pressure(:, :)
        integer :: j, k, f, e, l, ns, status
        ns = size(surfaces%c, 2)
        allocate (y, mold=map%y)
        y = 0
        do j = 1, ns
            do f = 1, 3
                if (f == SF_LAMBDA .and. j == 1) cycle
                call sf_map_radial_basis(map, sqrt(flux(j, ns, f)), e, psi, status)
                do k = 1, map%nmode
                    if (f == SF_LAMBDA .and. map%harmonic) then
                        l = region_of(map, sqrt(flux(j, ns, f)))
                        y(l, k, f) = y(l, k, f) + sqrt(flux(j, ns, f))**map%m(k)*surfaces%c(k, j, f)
                    else
                        y(e:e + map%degree, k, f) = y(e:e + map%degree, k, f) &
                            + psi(:, 0, map%m(k))*surfaces%c(k, j, f)
                    end if
                end do
            end do
        end do
        call sf_profile_basis(map%profile, [(flux(j, ns, 1), j=1, ns)], basis_iota, basis_pressure)
        iota = matmul(surfaces%iota, basis_iota)
        pressure = matmul(surfaces%pres, basis_pressure)
    end subroutine sf_from_surfaces

    pure real(dp) function flux(j, ns, field)
        integer, intent(in) :: j, ns, field
        flux = (j - merge(1.5_dp, 1.0_dp, field == SF_LAMBDA))/(ns - 1)
    end function flux

    pure function sf_profile_size(profile) result(n)
        ! Coefficients of iota and of the pressure: the monomials, or the values
        ! followed by the slopes of a Hermite profile.
        type(toroidal_profile_t), intent(in) :: profile
        integer :: n(2)
        if (allocated(profile%iota_values)) then
            n(1) = 2*size(profile%iota_values)
        else
            n(1) = size(profile%iota)
        end if
        if (allocated(profile%pressure_values)) then
            n(2) = 2*size(profile%pressure_values)
        else
            n(2) = size(profile%pressure)
        end if
    end function sf_profile_size

    subroutine sf_profile_basis(profile, s, iota, pressure)
        ! Values at s (row) of the profiles with one unit coefficient (column).
        type(toroidal_profile_t), intent(in) :: profile
        real(dp), intent(in) :: s(:)
        real(dp), allocatable, intent(out) :: iota(:, :), pressure(:, :)
        type(toroidal_profile_t) :: unit
        real(dp), allocatable :: e(:)
        real(dp) :: other, unused
        integer :: n(2), j, k, h
        n = sf_profile_size(profile)
        allocate (iota(size(s), n(1)), pressure(size(s), n(2)))
        do k = 1, n(1)
            unit = profile
            e = merge(1.0_dp, 0.0_dp, [(j == k, j=1, n(1))])
            h = n(1)/2
            if (allocated(profile%iota_values)) then
                call unit%set_hermite_iota(profile%iota_knots, e(:h), e(h + 1:))
            else
                unit%iota = e
            end if
            do j = 1, size(s)
                call unit%evaluate(s(j), iota(j, k), other, unused)
            end do
        end do
        do k = 1, n(2)
            unit = profile
            e = merge(1.0_dp, 0.0_dp, [(j == k, j=1, n(2))])
            h = n(2)/2
            if (allocated(profile%pressure_values)) then
                call unit%set_hermite_pressure(profile%pressure_knots, e(:h), e(h + 1:))
            else
                unit%pressure = e
            end if
            do j = 1, size(s)
                call unit%evaluate(s(j), other, pressure(j, k), unused)
            end do
        end do
    end subroutine sf_profile_basis
end module milca_spline_fourier_surfaces
