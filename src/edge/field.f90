!> Static magnetic field of the divertor geometry layer
!> (docs/edge-divertor.md): Cartesian position x [m], field b [T] and its
!> Jacobian jac(c, i) = dB_c/dx_i [T/m]. A field is invariant under
!> rotation by 2 pi/periods about the z axis; axisymmetric fields set
!> periods = 0.
module milca_edge_field
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: edge_field_t, edge_sum_field_t, edge_scaled_field_t, edge_field_cyl

    integer, parameter, public :: FIELD_OK = 0, FIELD_OUTSIDE = 1

    type, abstract :: edge_field_t
        integer :: periods = 1
    contains
        procedure(field_eval), deferred :: eval
    end type

    abstract interface
        subroutine field_eval(self, x, b, status, jac)
            import :: edge_field_t, dp
            class(edge_field_t), intent(in) :: self
            real(dp), intent(in) :: x(3)
            real(dp), intent(out) :: b(3)
            integer, intent(out) :: status
            real(dp), intent(out), optional :: jac(3, 3)
        end subroutine field_eval
    end interface

    !> Sum of two fields, such as a tokamak and its perturbation.
    type, extends(edge_field_t) :: edge_sum_field_t
        class(edge_field_t), pointer :: a => null(), b => null()
    contains
        procedure :: eval => sum_eval
    end type

    !> A field times a factor. The same lines at a large factor have no drifts.
    type, extends(edge_field_t) :: edge_scaled_field_t
        class(edge_field_t), pointer :: a => null()
        real(dp) :: factor = 1
    contains
        procedure :: eval => scaled_eval
    end type
contains

    subroutine sum_eval(self, x, b, status, jac)
        class(edge_sum_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp) :: c(3), j(3, 3)
        integer :: st
        if (present(jac)) then
            call self%a%eval(x, b, status, jac)
            call self%b%eval(x, c, st, j)
            jac = jac + j
        else
            call self%a%eval(x, b, status)
            call self%b%eval(x, c, st)
        end if
        b = b + c
        if (st /= FIELD_OK) status = st
    end subroutine sum_eval

    subroutine scaled_eval(self, x, b, status, jac)
        class(edge_scaled_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        call self%a%eval(x, b, status, jac)
        b = self%factor*b
        if (present(jac)) jac = self%factor*jac
    end subroutine scaled_eval

    !> Cylindrical components (B_R, B_phi, B_Z) at (R, phi, Z).
    subroutine edge_field_cyl(field, r, phi, z, bc, status)
        class(edge_field_t), intent(in) :: field
        real(dp), intent(in) :: r, phi, z
        real(dp), intent(out) :: bc(3)
        integer, intent(out) :: status
        real(dp) :: b(3), c, s
        c = cos(phi)
        s = sin(phi)
        call field%eval([r*c, r*s, z], b, status)
        bc = [b(1)*c + b(2)*s, -b(1)*s + b(2)*c, b(3)]
    end subroutine edge_field_cyl
end module milca_edge_field
