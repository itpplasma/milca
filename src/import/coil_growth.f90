module milca_coil_growth
    ! Derivatives of an ideal growth rate in the currents and points of the coils that
    ! hold a free-boundary equilibrium at prescribed plasma current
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
    use milca_wall_surface, only: wall_surface_read
    use milca_coils_3d, only: coil_set_b_pullback
    use milca_stability_driver
    implicit none
    private
    public :: coil_growth_t, coil_growth

    type :: coil_growth_t
        real(dp) :: rate = 0                  ! growth rate [1/s], 0 if stable
        integer :: m = 0, n = 0               ! its largest harmonic
        real(dp), allocatable :: current(:)   ! d rate/d ln(current) of each coil [1/s]
        real(dp), allocatable :: points(:, :) ! d rate/d point of each segment start [1/(s m)]
    end type coil_growth_t

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    integer, parameter :: ns = 401 ! surfaces of the flux coordinates, as in the wout file
contains
    subroutine coil_growth(map, vac, field, input, result, reason)
        ! map and vac: converged state and its vacuum, coils of field. input: file with the
        ! namelist &stability of mhd_stability, without its entries equilibrium and aligned.
        ! The harmonics of the mode in the angles of chart stay fixed. The plasma edge is free,
        ! without a wall or with the ideal wall of wall_file. reason: empty on success.
        type(sf_map_t), intent(in) :: map
        type(sf_vacuum_t), target, intent(inout) :: vac
        type(sf_direct_field_t), intent(in) :: field
        character(*), intent(in) :: input
        type(coil_growth_t), intent(out) :: result
        character(:), allocatable, intent(out) :: reason
        type(sf_linear_t) :: linear
        type(sf_data_t) :: slope
        type(vmec_flux_t) :: eq
        type(flux_gradient_t) :: points
        class(flux_equilibrium_t), allocatable :: ch
        real(dp), allocatable :: x(:, :), a(:, :), m(:, :, :), surface(:, :)
        real(dp) :: b0, b(3), at(3), jac, circulation, scale
        integer :: k, ok
        integer, parameter :: planes = 64
        call read_program_input(input)
        ! The unknowns along the field depend on the equilibrium.
        aligned = .false.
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
        r0 = 0; b0 = 0
        do k = 0, planes - 1
            call sf_map_point(map, 1e-3_dp, 0.0_dp, 2*pi*k/(planes*map%nfp), at, b, jac, ok)
            r0 = r0 + at(1)/planes; b0 = b0 + norm2(b)/planes
        end do
        call sf_flux(map, ns, b0, eq)
        given = eq
        unit_rate = b0/sqrt(mu0*mass_density)/r0
        call family_study('')
        reason = ''
        if (found_mode%below == 0) return
        if (found_mode%status /= 0) reason = 'the fastest mode was not found'
        if (len(reason) > 0) return
        result%rate = found_growth*unit_rate
        result%m = found_mode%m_dom; result%n = found_mode%n_dom
        call linear%init(map, ok, vac)
        if (ok /= 0) reason = 'the equilibrium has no regular Hessian or no prescribed current'
        if (ok /= 0) return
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
        if (ok == 0) call sf_flux_pullback(linear, ns, b0, points, slope, ok)
        if (ok == 0) call sf_external_pullback(vac, map, slope%edge, x, a, m, circulation, ok)
        if (ok /= 0) reason = 'derivative of the eigenvalue'
        if (ok /= 0) return
        allocate (result%current(field%coils%ncoil), result%points(3, field%coils%nseg))
        call coil_set_b_pullback(field%coils, field%weight, x, a, m, result%current, result%points)
        ! rate = sqrt(-lambda) b0/sqrt(mu0 density) at fixed b0
        scale = -unit_rate*r0/(2*sqrt(-found_mode%lambda))
        result%current = scale*field%weight*result%current
        result%points = scale*result%points
        deallocate (given)
    end subroutine coil_growth
end module milca_coil_growth
