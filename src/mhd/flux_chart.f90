module milca_flux_chart
    ! Nested flux-surface chart x(rho, theta, zeta) of an equilibrium with
    ! B = grad psi x grad(theta + lambda) + iota grad zeta x grad psi
    ! (docs/stability-flux-coordinates.md, chart providers). Providers: VMEC angle and PEST
    ! angle (milca_ideal_flux_vmec, milca_ideal_flux_tokamak), Boozer and
    ! Hamada angles (milca_flux_sfl) over any of them.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_hot_pressure, only: hot_pressure_t
    implicit none
    private
    public :: flux_point_t, flux_equilibrium_t, flux_hot_t, flux_hot, flux_field, flux_jacobian

    !> Pointwise equilibrium data at (rho, theta, zeta): Cartesian chart jets,
    !> toroidal flux per radian psi(rho), iota, lambda jets, pressure, density.
    type :: flux_point_t
        real(dp) :: xu(3, 3) = 0, xuu(3, 3, 3) = 0
        !> Cartesian position, needed only for the vacuum outside the edge.
        real(dp) :: x(3) = 0
        real(dp) :: psi1 = 0, psi2 = 0, iota = 0, iota1 = 0
        !> lambda_theta, lambda_zeta, then d_rho, d_theta, d_zeta of
        !> lambda_theta and d_rho, d_zeta of lambda_zeta.
        real(dp) :: lam(7) = 0
        !> lambda, lambda_rho, lambda_rho_rho: needed only by angle changes.
        real(dp) :: lam0(3) = 0
        real(dp) :: p = 0, pp = 0, density = 0
        !> Electric conductivity relative to 1/eta, eta the resistivity of the problem.
        real(dp) :: conductivity = 1
        !> Angular velocity of a flow along zeta and its first two derivatives in rho.
        real(dp) :: rotation(0:2) = 0
        !> Parallel pressure of a further species at the critical field, with its derivative in rho,
        !> T_perp/T_par and the critical field (milca_hot_pressure).
        real(dp) :: hot(0:1) = 0, anisotropy = 1, critical_field = 1
    end type flux_point_t

    !> An equilibrium on nested surfaces, evaluated pointwise.
    type, abstract :: flux_equilibrium_t
    contains
        procedure(flux_evaluate), deferred :: evaluate
    end type flux_equilibrium_t

    !> Coefficients of the parallel pressure h(s, B) of the further species, e = B^2/(2 mu):
    !> tau = 1 - h_e, mirror = tau - 2 e h_ee and the derivatives of h and h_e in rho at fixed e.
    type :: flux_hot_t
        real(dp) :: tau, mirror, slope, slope_e, curvature
        !> e, the derivatives of tau, mirror and slope_e in it, and h, h_e and h_ee for hot(0) = 1
        real(dp) :: e, tau_e, mirror_e, slope_ee, unit(0:2)
    end type flux_hot_t

    abstract interface
        subroutine flux_evaluate(self, rho, theta, zeta, point)
            import :: dp, flux_point_t, flux_equilibrium_t
            class(flux_equilibrium_t), intent(in) :: self
            real(dp), intent(in) :: rho, theta, zeta
            type(flux_point_t), intent(out) :: point
        end subroutine flux_evaluate
    end interface
contains
    pure function flux_field(point) result(b)
        !! Cartesian components of B in the units of the chart
        type(flux_point_t), intent(in) :: point
        real(dp) :: b(3)
        b = point%psi1/flux_jacobian(point)*((point%iota - point%lam(2))*point%xu(:, 2) &
            + (1 + point%lam(1))*point%xu(:, 3))
    end function flux_field

    pure real(dp) function flux_jacobian(point)
        !! x_rho . x_theta x x_zeta
        type(flux_point_t), intent(in) :: point
        associate (a => point%xu(:, 1), b => point%xu(:, 2), c => point%xu(:, 3))
            flux_jacobian = a(1)*(b(2)*c(3) - b(3)*c(2)) + a(2)*(b(3)*c(1) - b(1)*c(3)) &
                + a(3)*(b(1)*c(2) - b(2)*c(1))
        end associate
    end function flux_jacobian

    pure type(flux_hot_t) function flux_hot(point, field, mu) result(hot)
        type(flux_point_t), intent(in) :: point
        real(dp), intent(in) :: field, mu !! B and mu0 in the units of the point
        type(hot_pressure_t) :: species
        real(dp) :: h, he, hee, heee, e
        species%anisotropy = point%anisotropy; species%critical_field = point%critical_field
        e = field**2/(2*mu)
        call species%parallel(1.0_dp, e, mu, h, he, hee, heee)
        hot%tau = 1 - point%hot(0)*he
        hot%curvature = point%hot(0)*hee
        hot%mirror = hot%tau - 2*e*hot%curvature
        hot%slope = point%hot(1)*h; hot%slope_e = point%hot(1)*he
        hot%e = e; hot%tau_e = -hot%curvature; hot%slope_ee = point%hot(1)*hee
        hot%mirror_e = -3*hot%curvature - 2*e*point%hot(0)*heee
        hot%unit = [h, he, hee]
    end function flux_hot
end module milca_flux_chart
