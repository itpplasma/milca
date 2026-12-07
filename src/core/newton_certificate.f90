!> A posteriori Newton certificate for F(x) = 0 at a candidate x0
!> (docs/resonant-boundary-certificate.md, proof/Milca/NewtonCertificate.lean).
!>
!> Inputs, with A = J(x0)^-1:
!>   eta   >= |A F(x0)|                        (Newton correction)
!>   omega >= |A (J(x) - J(y))| / |x - y|      (affine-covariant Lipschitz bound)
!> For h = omega eta <= 1/4 the simplified Newton map contracts on the ball
!> of radius r = 2 eta/(1 + sqrt(1 - 4h)) <= 2 eta about x0: F has exactly
!> one zero there, and no other zero within (1 + sqrt(1 - 4h))/(2 omega).
!> The radii are bounds only if eta and omega are; this module does not
!> enclose their rounding error.
module milca_newton_certificate
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: newton_certificate_t, newton_certificate

    type :: newton_certificate_t
        logical :: certified = .false.
        real(dp) :: h = huge(1.0_dp)
        !> the zero lies within radius of the candidate
        real(dp) :: radius = huge(1.0_dp)
        !> no other zero lies within uniqueness_radius
        real(dp) :: uniqueness_radius = 0.0_dp
    end type newton_certificate_t

contains

    pure function newton_certificate(eta, omega) result(c)
        real(dp), intent(in) :: eta, omega
        type(newton_certificate_t) :: c
        real(dp) :: root

        if (.not. (eta >= 0.0_dp .and. omega >= 0.0_dp)) return
        c%h = omega*eta
        if (.not. c%h <= 0.25_dp) return
        root = sqrt(1.0_dp - 4.0_dp*c%h)
        c%certified = .true.
        c%radius = 2.0_dp*eta/(1.0_dp + root)
        c%uniqueness_radius = huge(1.0_dp)
        if (omega > 0.0_dp) c%uniqueness_radius = (1.0_dp + root)/(2.0_dp*omega)
    end function newton_certificate

end module milca_newton_certificate
