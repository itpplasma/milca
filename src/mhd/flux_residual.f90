module milca_flux_residual
    !! Deviation of a nested equilibrium from J x B = grad p, which has no radial current
    !! (docs/stability-flux-coordinates.md, "Radial current").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_hot_t, flux_hot
    use milca_ideal_flux_leaves, only: flux_jets_array
    implicit none
    private
    public :: flux_residual

    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
contains
    subroutine flux_residual(eq, nfp, rho, points, drift, radial, helical)
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: rho
        integer, intent(in) :: points(2) !! in theta and in one field period
        !> Radial drift of particles from J^rho over that from the gradient of |B|, both root mean
        !! square on the surface
        real(dp), intent(out) :: drift
        !> Root mean square of the two parts of J x B - grad p = F_rho grad rho - sqrt(g) J^rho
        !! (B^zeta grad theta - B^theta grad zeta) over that of grad(B^2/2). The second is another
        !! measure of J^rho. The first has the radial derivatives of B and their noise.
        real(dp), intent(out) :: radial, helical
        type(flux_point_t) :: point
        type(flux_hot_t) :: hot
        real(dp) :: jac, b(3), g(3, 3), q(3), t(12, 12)
        real(dp) :: area(3), curl(3), rise(3), force(3), part(3)
        real(dp) :: false, true, square(3)
        integer :: i, j
        false = 0; true = 0; square = 0
        !$omp parallel do collapse(2) default(none) reduction(+: false, true, square) &
        !$omp private(point, hot, jac, b, g, q, t, area, curl, rise, force, part) &
        !$omp shared(eq, nfp, rho, points)
        do j = 1, points(2)
            do i = 1, points(1)
                call eq%evaluate(rho, twopi*i/points(1), twopi*j/(points(2)*nfp), point)
                ! Cartesian B, derivative l of its component k in g(k, l) and grad p
                call flux_jets_array(point%xu, point%xuu, point%psi1, point%psi2, point%iota, &
                    point%iota1, point%pp, point%lam, jac, b, g, q, t)
                area = cross(point%xu(:, 2), point%xu(:, 3))
                curl = [g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)]
                rise = matmul(b, g)
                true = true + (dot_product(cross(b, rise), area)/dot_product(b, b))**2
                if (abs(point%hot(0)) > 0) then
                    ! J is the curl of tau B, grad p that at fixed |B|
                    hot = flux_hot(point, norm2(b), 1.0_dp)
                    q = q + hot%slope*area/jac
                    curl = hot%tau*curl + hot%tau_e*cross(rise, b)
                end if
                false = false + dot_product(curl, area)**2
                force = cross(curl, b) - q
                part = dot_product(force, point%xu(:, 1))*area/jac
                square = square + abs(jac)*[sum(part**2), sum((force - part)**2), sum(rise**2)]
            end do
        end do
        !$omp end parallel do
        drift = sqrt(false/max(true, tiny(1.0_dp)))
        radial = sqrt(square(1)/square(3)); helical = sqrt(square(2)/square(3))
    end subroutine flux_residual

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_flux_residual
