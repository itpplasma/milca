module spline_geometry
    !! Control points of a C0 spline section as one vector per global function,
    !! read from and written to the space.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_spline_space, only: spline_space_t
    implicit none
    private
    public :: spline_geometry_dofs, spline_set_geometry

contains

    subroutine spline_geometry_dofs(space, x, status)
        !! Control points per global function, x(2, dof_count), of a C0 space
        !! (every broken function is one global function with weight 1).
        type(spline_space_t), intent(in) :: space
        real(dp), allocatable, intent(out) :: x(:, :)
        integer, intent(out) :: status
        integer :: b, p
        status = 1
        allocate (x(2, space%dof_count), source=0.0_dp)
        do b = 1, space%broken_count
            do p = space%broken_ptr(b), space%broken_ptr(b + 1) - 1
                if (abs(space%broken_weight(p) - 1) > 1e-12_dp) return
                x(:, space%broken_dof(p)) = space%geometry(:, b)
            end do
        end do
        status = 0
    end subroutine spline_geometry_dofs

    subroutine spline_set_geometry(space, x)
        type(spline_space_t), intent(inout) :: space
        real(dp), intent(in) :: x(:, :)
        integer :: b, p
        do b = 1, space%broken_count
            space%geometry(:, b) = 0
            do p = space%broken_ptr(b), space%broken_ptr(b + 1) - 1
                space%geometry(:, b) = space%geometry(:, b) + &
                                       space%broken_weight(p)*x(:, space%broken_dof(p))
            end do
        end do
    end subroutine spline_set_geometry

end module spline_geometry
