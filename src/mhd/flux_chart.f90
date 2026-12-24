module milca_flux_chart
    ! Nested flux-surface chart x(rho, theta, zeta) of an equilibrium with
    ! B = grad psi x grad(theta + lambda) + iota grad zeta x grad psi
    ! (docs/stability-flux-coordinates.md, chart providers). Providers: VMEC angle and PEST
    ! angle (milca_ideal_flux_vmec, milca_ideal_flux_tokamak), Boozer and
    ! Hamada angles (milca_flux_sfl) over any of them.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: flux_point_t, flux_equilibrium_t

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
    end type flux_point_t

    !> An equilibrium on nested surfaces, evaluated pointwise.
    type, abstract :: flux_equilibrium_t
    contains
        procedure(flux_evaluate), deferred :: evaluate
    end type flux_equilibrium_t

    abstract interface
        subroutine flux_evaluate(self, rho, theta, zeta, point)
            import :: dp, flux_point_t, flux_equilibrium_t
            class(flux_equilibrium_t), intent(in) :: self
            real(dp), intent(in) :: rho, theta, zeta
            type(flux_point_t), intent(out) :: point
        end subroutine flux_evaluate
    end interface
end module milca_flux_chart
