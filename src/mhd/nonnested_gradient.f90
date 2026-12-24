module milca_nonnested_gradient
    ! First derivatives of a non-nested equilibrium (NN1 or NN2). The field of
    ! the closed 2-form jumps between elements and its derivative inside an
    ! element is one order less accurate, so the components are averaged at
    ! the V0 nodes and the continuous interpolant is differentiated. The
    ! vacuum part F_vac/R e_phi is differentiated analytically. On a mapped
    ! domain the nodes hold the physical components of the whole field, and
    ! the derivatives follow from the Jacobian of the map.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use fortfem_meridian_feec_n, only: meridian_point_basis
    use fortfem_triangle_lagrange_arbitrary_order, only: triangle_lagrange_nodes
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_locate
    use milca_nonnested_mapped, only: nn_map_t, nn_map_jet, nn_map_point
    use milca_nonnested_leaves, only: cartesian_field_gradient
    implicit none
    private
    public :: nn_gradient_t, nn_gradient

    type :: nn_gradient_t
        type(free_b_field_t), pointer :: field => null()
        type(nn_map_t), pointer :: map => null()
        complex(dp), allocatable :: b(:, :, :) ! (B_R, B_phi, B_Z), V0 node, mode
        complex(dp), allocatable :: p(:, :)    ! pressure, V0 node, mode
    contains
        procedure :: cartesian
        procedure :: pressure
    end type nn_gradient_t
contains
    subroutine nn_gradient(field, self, status, map)
        type(free_b_field_t), intent(in), target :: field
        type(nn_map_t), intent(in), target, optional :: map
        type(nn_gradient_t), intent(out) :: self
        integer, intent(out) :: status
        real(dp), allocatable :: nodes(:, :), v2(:, :), share(:)
        real(dp) :: x(2)
        integer :: t, m, j, n, i, n2
        status = 1
        if (.not. allocated(field%b)) return
        if (field%fs%cyl_r0 > 0) return
        self%field => field
        call pressure_modes()
        if (present(map)) then
            if (allocated(map%chart)) return
            self%map => map
            call mapped_nodes()
            return
        end if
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
    contains
        subroutine pressure_modes()
            integer :: k
            if (.not. allocated(field%p)) return
            allocate(self%p(field%fs%n0, 0:(size(field%p)/field%fs%n0 - 1)/2))
            self%p(:, 0) = field%p(:field%fs%n0)
            do k = 1, ubound(self%p, 2)
                self%p(:, k) = cmplx(field%p((2*k - 1)*field%fs%n0 + 1:2*k*field%fs%n0), &
                    -field%p(2*k*field%fs%n0 + 1:(2*k + 1)*field%fs%n0), dp)/2
            end do
        end subroutine pressure_modes

        subroutine mapped_nodes()
            ! The map moves the harmonics, so the physical components are
            ! sampled in phi and transformed. The samples resolve the harmonics
            ! of the field and two factors of the map.
            real(dp), allocatable :: physical(:, :, :), v0(:, :), g0(:, :)
            real(dp) :: phi, reference(3), position(3), p1(3, 3), p2(3, 3), jac, turn(3, 3)
            complex(dp) :: form(3, 0:ubound(field%b, 2))
            integer :: np, modes
            modes = ubound(field%b, 2) + 2*map%modes
            np = 2*modes + 2; n2 = field%fs%sp(2)%nloc
            call triangle_lagrange_nodes(field%pb%lb, nodes)
            allocate(physical(3, field%fs%n0, np), share(field%fs%n0), v2(3, n2), &
                v0(3, field%fs%nl0), g0(2, field%fs%nl0))
            physical = 0; share = 0
            do t = 1, field%fs%mm%topology%n_triangles
                do m = 1, field%fs%nl0
                    call meridian_point_basis(field%fs, field%pb, 2, t, nodes(1, m), &
                        nodes(2, m), x, v2, status)
                    if (status /= 0) return
                    call meridian_point_basis(field%fs, field%pb, 0, t, nodes(1, m), &
                        nodes(2, m), x, v0, status, grad=g0)
                    if (status /= 0) return
                    i = field%fs%sp(0)%dof(m, t)
                    share(i) = share(i) + 1
                    form = 0
                    do j = 1, n2
                        do n = 0, ubound(field%b, 2)
                            form(:, n) = form(:, n) + v2(:, j)*field%fs%sp(2)%sgn(j, t) &
                                *field%b(field%fs%sp(2)%dof(j, t), n)
                        end do
                    end do
                    do j = 1, np
                        phi = 2*acos(-1.0_dp)*(j - 1)/(np*field%period)
                        reference = real(form(:, 0), dp)
                        do n = 1, ubound(form, 2)
                            reference = reference + &
                                2*real(form(:, n)*exp(cmplx(0, n*field%period*phi, dp)), dp)
                        end do
                        reference(2) = reference(2) + field%f_vac/x(1)
                        call nn_map_point(map, field%fs%sp(0)%dof(:, t), v0(1, :), g0, x, &
                            phi, position, p1, p2, jac, status)
                        if (status /= 0) return
                        turn = reshape([cos(phi), -sin(phi), 0.0_dp, sin(phi), cos(phi), &
                            0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
                        physical(:, i, j) = physical(:, i, j) + &
                            matmul(turn, matmul(p2, reference))
                    end do
                end do
            end do
            allocate(self%b(3, field%fs%n0, 0:modes))
            self%b = 0
            do n = 0, modes
                do j = 1, np
                    self%b(:, :, n) = self%b(:, :, n) + physical(:, :, j) &
                        *exp(cmplx(0, -2*acos(-1.0_dp)*n*(j - 1)/np, dp))/np
                end do
                do i = 1, field%fs%n0
                    self%b(:, i, n) = self%b(:, i, n)/share(i)
                end do
            end do
            status = 0
        end subroutine mapped_nodes
    end subroutine nn_gradient

    subroutine reference_point(self, target_rz, phi, t, v0, dv, inverse, status)
        ! The triangle, its V0 basis at the reference point of the physical
        ! (R, Z) and the inverse Jacobian d(reference)/d(physical) in the
        ! orthonormal frames, by damped Newton iteration on the map.
        class(nn_gradient_t), intent(in) :: self
        real(dp), intent(in) :: target_rz(2), phi
        integer, intent(out) :: t, status
        real(dp), intent(out) :: v0(:, :), dv(:, :), inverse(3, 3)
        real(dp) :: xi, eta, x(2), y(2), at(2), trial(2), df(3, 3), jac, step(2), far, last
        integer :: it, halving
        inverse = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
        if (.not. associated(self%map)) then
            call evaluate(target_rz)
            return
        end if
        call evaluate(self%field%centre)
        if (status /= 0) return
        at = self%field%centre; last = norm2(y - target_rz)
        do it = 1, 40
            if (last < 1e-13_dp*norm2(target_rz)) exit
            ! The meridional block of the Jacobian (phi does not move).
            step = target_rz - y
            step = [df(3, 3)*step(1) - df(1, 3)*step(2), df(1, 1)*step(2) - df(3, 1)*step(1)] &
                /(df(1, 1)*df(3, 3) - df(1, 3)*df(3, 1))
            do halving = 0, 20
                trial = at + step/2**halving
                call evaluate(trial)
                if (status /= 0) cycle
                far = norm2(y - target_rz)
                if (far < last) exit
            end do
            if (halving > 20) exit
            at = trial; last = far
        end do
        call evaluate(at)
        if (last > 1e-10_dp*norm2(target_rz)) status = 1
        if (status /= 0) return
        inverse(:, 1) = [df(2, 2)*df(3, 3) - df(2, 3)*df(3, 2), &
            df(2, 3)*df(3, 1) - df(2, 1)*df(3, 3), df(2, 1)*df(3, 2) - df(2, 2)*df(3, 1)]
        inverse(:, 2) = [df(1, 3)*df(3, 2) - df(1, 2)*df(3, 3), &
            df(1, 1)*df(3, 3) - df(1, 3)*df(3, 1), df(1, 2)*df(3, 1) - df(1, 1)*df(3, 2)]
        inverse(:, 3) = [df(1, 2)*df(2, 3) - df(1, 3)*df(2, 2), &
            df(1, 3)*df(2, 1) - df(1, 1)*df(2, 3), df(1, 1)*df(2, 2) - df(1, 2)*df(2, 1)]
        inverse = inverse/jac
        ! d/dphi of the reference frame is taken at the reference radius.
        inverse(2, :) = inverse(2, :)/at(1)
    contains
        subroutine evaluate(point)
            real(dp), intent(in) :: point(2)
            call nn_locate(self%field, point, t, xi, eta, status)
            if (status /= 0) return
            call meridian_point_basis(self%field%fs, self%field%pb, 0, t, xi, eta, x, v0, &
                status, grad=dv)
            if (status /= 0 .or. .not. associated(self%map)) return
            call nn_map_jet(self%map, self%field%fs%sp(0)%dof(:, t), v0(1, :), dv, point, &
                phi, y, df, jac)
        end subroutine evaluate
    end subroutine reference_point

    subroutine pressure(self, x, p, dp_dx)
        ! p and its Cartesian gradient, NaN outside.
        class(nn_gradient_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: p, dp_dx(3)
        real(dp) :: radius, phi, inverse(3, 3), g(3)
        real(dp) :: v0(3, self%field%fs%nl0), dv(2, self%field%fs%nl0)
        complex(dp) :: amplitude(self%field%fs%nl0)
        integer :: t, n, status
        p = ieee_value(p, ieee_quiet_nan); dp_dx = p
        if (.not. allocated(self%p)) return
        radius = norm2(x(:2)); phi = atan2(x(2), x(1))
        call reference_point(self, [radius, x(3)], phi, t, v0, dv, inverse, status)
        if (status /= 0) return
        p = 0; g = 0
        do n = 0, ubound(self%p, 2)
            amplitude = merge(1, 2, n == 0)*exp(cmplx(0, n*self%field%period*phi, dp)) &
                *self%p(self%field%fs%sp(0)%dof(:, t), n)
            p = p + dot_product(v0(1, :), real(amplitude, dp))
            g(1) = g(1) + dot_product(dv(1, :), real(amplitude, dp))
            g(3) = g(3) + dot_product(dv(2, :), real(amplitude, dp))
            g(2) = g(2) - n*self%field%period*dot_product(v0(1, :), aimag(amplitude))
        end do
        if (.not. associated(self%map)) g(2) = g(2)/radius
        g = matmul(g, inverse)
        dp_dx = [cos(phi)*g(1) - sin(phi)*g(2), sin(phi)*g(1) + cos(phi)*g(2), g(3)]
    end subroutine pressure

    subroutine cartesian(self, x, b, db)
        ! B and db(i, j) = dB_i/dx_j in Cartesian components, NaN outside.
        class(nn_gradient_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), db(3, 3)
        real(dp) :: radius, phi, c(3), g(3, 3), inverse(3, 3)
        real(dp) :: v0(3, self%field%fs%nl0), dv(2, self%field%fs%nl0)
        complex(dp) :: amplitude(3, self%field%fs%nl0), phase
        integer :: t, n, status
        b = ieee_value(b, ieee_quiet_nan); db = b(1)
        radius = norm2(x(:2)); phi = atan2(x(2), x(1))
        call reference_point(self, [radius, x(3)], phi, t, v0, dv, inverse, status)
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
        if (associated(self%map)) then
            g = matmul(g, inverse)
            g(:, 2) = radius*g(:, 2)
        else
            c(2) = c(2) + self%field%f_vac/radius
            g(2, 1) = g(2, 1) - self%field%f_vac/radius**2
        end if
        call cartesian_field_gradient(radius, cos(phi), sin(phi), c(1), c(2), c(3), &
            g(1, 1), g(2, 1), g(3, 1), g(1, 2), g(2, 2), g(3, 2), g(1, 3), g(2, 3), g(3, 3), &
            b(1), b(2), b(3), db(1, 1), db(2, 1), db(3, 1), db(1, 2), db(2, 2), db(3, 2), &
            db(1, 3), db(2, 3), db(3, 3))
    end subroutine cartesian
end module milca_nonnested_gradient
