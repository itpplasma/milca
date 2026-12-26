module milca_coil_growth
    ! Derivatives of an ideal growth rate and of the deviation from quasi-symmetry in the currents
    ! and points of the coils that hold a free-boundary equilibrium at prescribed plasma current
    ! (docs/spline-fourier-map.md, "Derivatives in the data"). One adjoint solve serves all coils.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_point
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_direct_field_t, &
        sf_external_pullback
    use milca_spline_fourier_sensitivity, only: sf_linear_t, sf_data_t
    use milca_spline_fourier_flux, only: sf_flux, sf_flux_pullback
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_eigenvalue_gradient
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_pullback
    use milca_flux_symmetry, only: flux_symmetry_error
    use milca_wall_surface, only: wall_surface_read
    use milca_coils_3d, only: coil_set_b_pullback
    use milca_stability_driver
    implicit none
    private
    public :: coil_slope_t, coil_growth_t, coil_growth, coil_symmetry

    type :: coil_slope_t
        real(dp), allocatable :: current(:)   ! derivative in ln(current) of each coil
        real(dp), allocatable :: points(:, :) ! derivative in each segment start [1/m]
    end type coil_slope_t

    type, extends(coil_slope_t) :: coil_growth_t
        real(dp) :: rate = 0                  ! growth rate [1/s], 0 if stable
        integer :: m = 0, n = 0               ! its largest harmonic
    end type coil_growth_t

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    integer, parameter :: ns = 401 ! surfaces of the flux coordinates, as in the wout file
contains
    subroutine coil_growth(linear, map, vac, field, input, result, reason, turns)
        ! map and vac: converged state and its vacuum, coils of field. linear: from map and vac. input: file with the
        ! namelist &stability of mhd_stability, without its entries equilibrium and aligned.
        ! The harmonics of the mode in the angles of chart stay fixed. The plasma edge is free,
        ! without a wall or with the ideal wall of wall_file. reason: empty on success.
        ! turns: the periods of map hold that many of those that input is written for.
        type(sf_linear_t), intent(inout) :: linear
        type(sf_map_t), intent(in) :: map
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_direct_field_t), intent(in) :: field
        character(*), intent(in) :: input
        type(coil_growth_t), intent(out) :: result
        character(:), allocatable, intent(out) :: reason
        integer, intent(in), optional :: turns
        type(vmec_flux_t) :: eq
        type(flux_gradient_t) :: points
        class(flux_equilibrium_t), allocatable :: ch
        real(dp), allocatable :: surface(:, :)
        real(dp) :: b0
        integer :: ok
        call read_program_input(input)
        ! The unknowns along the field depend on the equilibrium.
        aligned = .false.
        if (present(turns)) then
            nvz = turns*nvz; ksides = turns*ksides
        end if
        if (problem /= 'ideal' .or. .not. free .or. wall > 0 .or. wall_conductance > 0 .or. &
            any(wall_openings(3:, :) > 0) .or. len_trim(coil_file) > 0 .or. &
            target < 0) then
            reason = 'needs an ideal mode with free = T and no wall or an ideal wall_file'
            return
        end if
        if (.not. mass_density > 0) then
            reason = 'mass_density [kg/m^3] is missing'
            return
        end if
        call axis_means(map, r0, b0)
        call sf_flux(map, ns, b0, eq, anisotropic=.true.)
        given = eq
        unit_rate = b0/sqrt(mu0*mass_density)/r0
        call family_study('')
        reason = ''
        if (found_mode%below == 0) return
        if (found_mode%status /= 0) reason = 'the fastest mode was not found'
        if (len(reason) > 0) return
        result%rate = found_growth*unit_rate
        result%m = found_mode%m_dom; result%n = found_mode%n_dom
        if (len_trim(wall_file) > 0) &
            call wall_surface_read(trim(wall_file), map%nfp, nvt, nvz, surface, reason)
        if (len(reason) > 0) return
        call select_chart(given, ch)
        call flux_eigenvalue_gradient(found_space, ch, gam, 1.0_dp, found_mode%lambda, &
            found_mode%x, points, ok, vacuum_grid=[nvt, nvz], surface=surface)
        select type (ch)
        class is (sfl_flux_t)
            if (ok == 0) call sfl_flux_pullback(ch, points%at, points%point)
        end select
        ! rate = sqrt(-lambda) b0/sqrt(mu0 density) at fixed b0
        if (ok == 0) call coil_pullback(linear, map, vac, field, b0, points, &
            -unit_rate*r0/(2*sqrt(-found_mode%lambda)), result, ok)
        if (ok /= 0) reason = 'derivative of the eigenvalue'
        if (ok /= 0) return
        deallocate (given)
    end subroutine coil_growth

    subroutine coil_symmetry(linear, map, vac, field, s, helicity, error, slope, status)
        ! Deviation from quasi-symmetry on the surfaces s (flux_symmetry_error) and its derivatives.
        type(sf_linear_t), intent(inout) :: linear
        type(sf_map_t), intent(in) :: map
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_direct_field_t), intent(in) :: field
        real(dp), intent(in) :: s(:)
        integer, intent(in) :: helicity
        real(dp), intent(out) :: error
        type(coil_slope_t), intent(out) :: slope
        integer, intent(out) :: status
        type(vmec_flux_t) :: eq
        type(flux_gradient_t) :: points
        real(dp) :: major, b0
        call axis_means(map, major, b0)
        call sf_flux(map, ns, b0, eq)
        call flux_symmetry_error(eq, sqrt(s), helicity, map%nfp, &
            [8*maxval(map%m) + 8, 8*maxval(map%n) + 8], error, points)
        call coil_pullback(linear, map, vac, field, b0, points, 1.0_dp, slope, status)
    end subroutine coil_symmetry

    subroutine axis_means(map, major, b0)
        ! Major radius [m] and field [T], means along the axis
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: major, b0
        integer, parameter :: planes = 64
        real(dp) :: b(3), at(3), jac
        integer :: k, ok
        major = 0; b0 = 0
        do k = 0, planes - 1
            call sf_map_point(map, 1e-3_dp, 0.0_dp, 2*pi*k/(planes*map%nfp), at, b, jac, ok)
            major = major + at(1)/planes; b0 = b0 + norm2(b)/planes
        end do
    end subroutine axis_means

    subroutine coil_pullback(linear, map, vac, field, b0, points, factor, slope, status)
        ! factor times the derivatives at the points of sf_flux, taken to the coils
        type(sf_linear_t), intent(inout) :: linear
        type(sf_map_t), intent(in) :: map
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_direct_field_t), intent(in) :: field
        real(dp), intent(in) :: b0, factor
        type(flux_gradient_t), intent(in) :: points
        class(coil_slope_t), intent(inout) :: slope
        integer, intent(out) :: status
        type(sf_data_t) :: data
        real(dp), allocatable :: x(:, :), a(:, :), m(:, :, :)
        real(dp) :: circulation
        call sf_flux_pullback(linear, ns, b0, points, data, status)
        if (status == 0) call sf_external_pullback(vac, map, data%edge, x, a, m, circulation, status)
        if (status /= 0) return
        allocate (slope%current(field%coils%ncoil), slope%points(3, field%coils%nseg))
        call coil_set_b_pullback(field%coils, field%weight, x, a, m, slope%current, slope%points)
        slope%current = factor*field%weight*slope%current
        slope%points = factor*slope%points
    end subroutine coil_pullback
end module milca_coil_growth
