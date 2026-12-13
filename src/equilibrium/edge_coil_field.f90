!> Vacuum field of filament coils as an edge_field_t
!> (docs/edge-divertor.md): closed-form straight-segment Biot-Savart field
!> and Jacobian of milca_coils_3d, plus an optional toroidal field
!> F/R e_phi of a current on the z axis.
module milca_edge_coil_field
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_coils_3d, only: coil_set_t, coil_set_b_jacobian
    use milca_edge_field, only: edge_field_t, FIELD_OK, FIELD_OUTSIDE
    implicit none
    private
    public :: edge_coil_field_t

    type, extends(edge_field_t) :: edge_coil_field_t
        type(coil_set_t) :: coils
        real(dp), allocatable :: current(:)
        real(dp) :: ftor = 0
    contains
        procedure :: eval => coil_eval
    end type
contains

    subroutine coil_eval(self, x, b, status, jac)
        class(edge_coil_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp) :: j(3, 3), r2
        call coil_set_b_jacobian(self%coils, self%current, x, b, j)
        r2 = x(1)**2 + x(2)**2
        if (abs(self%ftor) > 0 .and. r2 > 0) then
            ! F/R e_phi = F (-y, x, 0)/R^2
            b = b + self%ftor*[-x(2), x(1), 0.0_dp]/r2
            j(1, :) = j(1, :) + self%ftor*[2*x(1)*x(2), x(2)**2 - x(1)**2, 0.0_dp]/r2**2
            j(2, :) = j(2, :) + self%ftor*[x(2)**2 - x(1)**2, -2*x(1)*x(2), 0.0_dp]/r2**2
        end if
        status = merge(FIELD_OK, FIELD_OUTSIDE, all(ieee_is_finite(b)))
        if (present(jac)) jac = j
    end subroutine coil_eval
end module milca_edge_coil_field
