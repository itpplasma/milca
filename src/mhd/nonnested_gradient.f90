module milca_nonnested_gradient
    ! First derivatives of a non-nested equilibrium (NN1 or NN2). The field of
    ! the closed 2-form jumps between elements and its derivative inside an
    ! element is one order less accurate, so the components are averaged at
    ! the V0 nodes and the continuous interpolant is differentiated. The
    ! vacuum part F_vac/R e_phi is differentiated analytically.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use fortfem_meridian_feec_n, only: meridian_point_basis
    use fortfem_triangle_lagrange_arbitrary_order, only: triangle_lagrange_nodes
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_locate
    use milca_nonnested_leaves, only: cartesian_field_gradient
    implicit none
    private
    public :: nn_gradient_t, nn_gradient

    type :: nn_gradient_t
        type(free_b_field_t), pointer :: field => null()
        complex(dp), allocatable :: b(:, :, :) ! (B_R, B_phi, B_Z), V0 node, mode
    contains
        procedure :: cartesian
    end type nn_gradient_t
contains
    subroutine nn_gradient(field, self, status)
        type(free_b_field_t), intent(in), target :: field
        type(nn_gradient_t), intent(out) :: self
        integer, intent(out) :: status
        real(dp), allocatable :: nodes(:, :), v2(:, :), share(:)
        real(dp) :: x(2)
        integer :: t, m, j, n, i, n2
        status = 1
        if (.not. allocated(field%b)) return
        if (field%fs%cyl_r0 > 0) return
        self%field => field
        n2 = field%fs%sp(2)%nloc
        call triangle_lagrange_nodes(field%pb%lb, nodes)
        allocate(self%b(3, field%fs%n0, 0:ubound(field%b, 2)), v2(3, n2), &
            share(field%fs%n0))
        self%b = 0; share = 0
        do t = 1, field%fs%mm%topology%n_triangles
            do m = 1, field%fs%nl0
                call meridian_point_basis(field%fs, field%pb, 2, t, nodes(1, m), &
                    nodes(2, m), x, v2, status)
                if (status /= 0) return
                i = field%fs%sp(0)%dof(m, t)
                share(i) = share(i) + 1
                do n = 0, ubound(field%b, 2)
                    do j = 1, n2
                        self%b(:, i, n) = self%b(:, i, n) + v2(:, j)*field%fs%sp(2)%sgn(j, t) &
                            *field%b(field%fs%sp(2)%dof(j, t), n)
                    end do
                end do
            end do
        end do
        do i = 1, field%fs%n0
            self%b(:, i, :) = self%b(:, i, :)/share(i)
        end do
        status = 0
    end subroutine nn_gradient

    subroutine cartesian(self, x, b, db)
        ! B and db(i, j) = dB_i/dx_j in Cartesian components, NaN outside.
        class(nn_gradient_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), db(3, 3)
        real(dp) :: radius, phi, xi, eta, y(2), c(3), g(3, 3)
        real(dp) :: v0(3, self%field%fs%nl0), dv(2, self%field%fs%nl0)
        complex(dp) :: amplitude(3, self%field%fs%nl0), phase
        integer :: t, n, status
        b = ieee_value(b, ieee_quiet_nan); db = b(1)
        radius = norm2(x(:2)); phi = atan2(x(2), x(1))
        call nn_locate(self%field, [radius, x(3)], t, xi, eta, status)
        if (status /= 0) return
        call meridian_point_basis(self%field%fs, self%field%pb, 0, t, xi, eta, y, v0, &
            status, grad=dv)
        if (status /= 0) return
        c = 0; g = 0 ! g(:, j) = derivative along R, phi, Z
        do n = 0, ubound(self%b, 3)
            phase = merge(1, 2, n == 0)*exp(cmplx(0, n*self%field%period*phi, dp))
            amplitude = phase*self%b(:, self%field%fs%sp(0)%dof(:, t), n)
            c = c + matmul(real(amplitude, dp), v0(1, :))
            g(:, 1) = g(:, 1) + matmul(real(amplitude, dp), dv(1, :))
            g(:, 3) = g(:, 3) + matmul(real(amplitude, dp), dv(2, :))
            g(:, 2) = g(:, 2) - n*self%field%period*matmul(aimag(amplitude), v0(1, :))
        end do
        c(2) = c(2) + self%field%f_vac/radius
        g(2, 1) = g(2, 1) - self%field%f_vac/radius**2
        call cartesian_field_gradient(radius, cos(phi), sin(phi), c(1), c(2), c(3), &
            g(1, 1), g(2, 1), g(3, 1), g(1, 2), g(2, 2), g(3, 2), g(1, 3), g(2, 3), g(3, 3), &
            b(1), b(2), b(3), db(1, 1), db(2, 1), db(3, 1), db(1, 2), db(2, 2), db(3, 2), &
            db(1, 3), db(2, 3), db(3, 3))
    end subroutine cartesian
end module milca_nonnested_gradient
