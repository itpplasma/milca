module milca_spline_fourier_flux
    ! A native spline-Fourier equilibrium in flux coordinates for the stability
    ! solvers, and the derivatives of a growth rate or ballooning limit in the edge,
    ! the profiles and the flux of that equilibrium
    ! (docs/stability-flux-coordinates.md, "Derivatives of the growth rate").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t
    use milca_spline_fourier_surfaces, only: sf_surfaces_t, sf_to_surfaces, sf_from_surfaces
    use milca_spline_fourier_sensitivity, only: sf_data_t, sf_linear_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_set
    use milca_ideal_flux_gradient, only: flux_gradient_t
    use milca_vmec_flux_gradient, only: vmec_gradient_t, vmec_flux_pullback
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    private
    public :: sf_flux, sf_flux_pullback
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
contains
    subroutine sf_flux(map, ns, b0, eq, anisotropic)
        ! Lengths in metres, B in units of b0 [T]. The map is left-handed, hence the
        ! sign of the flux. The change of a map (sf_linear_t%tangent) gives the change
        ! of the equilibrium at zero density. anisotropic: the caller treats eq%hot (vmec_flux_read).
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: ns
        real(dp), intent(in) :: b0
        type(vmec_flux_t), intent(out) :: eq
        logical, intent(in), optional :: anisotropic
        type(sf_surfaces_t) :: surfaces
        logical :: treated
        call sf_to_surfaces(map, ns, surfaces)
        treated = .false.
        if (present(anisotropic)) treated = anisotropic
        ! Others need p = p(s). Without it their results have to be no numbers.
        if (allocated(map%hot) .and. .not. treated) surfaces%pres = ieee_value(1.0_dp, ieee_quiet_nan)
        call vmec_flux_set(eq, map%nfp, real(map%m, dp), real(map%n*map%nfp, dp), surfaces%c, &
            surfaces%iota, surfaces%pres/b0**2, -map%phiedge/(twopi*b0), map%odd)
        if (.not. (allocated(map%hot) .and. treated)) return
        allocate (eq%hot, source=map%hot)
        eq%hot%profile = eq%hot%profile/b0**2; eq%hot%critical_field = eq%hot%critical_field/b0
    end subroutine sf_flux

    subroutine sf_flux_pullback(linear, ns, b0, points, gradient, status)
        ! points: derivatives at the points of the equilibrium of sf_flux.
        type(sf_linear_t), intent(inout) :: linear
        integer, intent(in) :: ns
        real(dp), intent(in) :: b0
        type(flux_gradient_t), intent(in) :: points
        type(sf_data_t), intent(out) :: gradient
        integer, intent(out) :: status
        type(vmec_flux_t) :: eq
        type(vmec_gradient_t) :: slope
        type(sf_surfaces_t) :: surfaces
        real(dp), allocatable :: y(:, :, :)
        real(dp) :: s
        integer :: j, k
        call sf_flux(linear%map, ns, b0, eq, anisotropic=.true.)
        call vmec_flux_pullback(eq, points, slope, status)
        if (status /= 0) return
        surfaces%c = reshape([slope%rmnc, slope%zmns, slope%lmns], [shape(slope%rmnc), 3])
        surfaces%iota = slope%iota; surfaces%pres = slope%pres/b0**2
        call sf_from_surfaces(linear%map, surfaces, y, gradient%iota, gradient%pressure)
        ! With a prescribed current these are derivatives in the resulting iota.
        gradient%phiedge = -slope%phis/(twopi*b0)
        if (allocated(linear%map%hot)) then
            allocate (gradient%hot(size(linear%map%hot%profile)), source=0.0_dp)
            do k = 1, size(points%point)
                s = points%at(1, k)**2
                do j = 1, size(gradient%hot)
                    gradient%hot(j) = gradient%hot(j) + (points%point(k)%hot(0)*s**(j - 1) &
                        + points%point(k)%hot(1)*2*points%at(1, k)*(j - 1)*s**max(j - 2, 0))/b0**2
                end do
            end do
        end if
        allocate (gradient%edge(linear%map%nmode, 2), source=0.0_dp)
        call linear%adjoint(y, gradient, status)
    end subroutine sf_flux_pullback
end module milca_spline_fourier_flux
