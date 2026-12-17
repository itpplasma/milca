module milca_gs_solovev_operation
    !! Fixed-boundary Solov'ev Grad--Shafranov equilibrium as one operation
    !! with value, JVP and VJP behind the C contract fortad.op.v1, so that JAX,
    !! PyTorch and Warp call it through the Python package fortad.
    !!
    !! ints nb, ns; inputs contour(2,nb), theta(3) = [p', FF', F_edge] with
    !! mu0 = 1, points(2,ns); outputs psi_s(ns) = psi at the points and
    !! axis(4) = [R_a, Z_a, psi_a, q0]. psi = 0 on the P2 curved-boundary mesh of
    !! the periodic spline through the contour (CCW, R > 0).
    !!
    !! The discrete flux is psi = A^-1 b(theta) with b linear in (p', FF'), so
    !! dpsi = A^-1 b(dtheta) exactly, and the VJP is one solve with the same
    !! symmetric A. The axis is the interior flux minimum x_a of one cell:
    !! dpsi_a = dpsi(x_a), dx_a = -H^-1 grad dpsi(x_a), dH = hess dpsi(x_a)
    !! (exact for an affine P2 cell), F_a^2 = F_edge^2 + 2 FF' psi_a and q0 from
    !! the generated leaf gs_smooth_axis_q. A sample moves with grad psi of its
    !! cell. The contour is a fixed input (`fixed contour`): the mesh depends
    !! on it discontinuously, so no derivative is offered. An axis on a mesh
    !! node or edge or in a curved cell, a point on a cell edge and a nonzero
    !! contour tangent give code 4.
    !!
    !! Status codes are fortad's: 0 ok, 1 invalid input, 2 not converged,
    !! 3 singular, 4 derivative unavailable, 5 internal. Each call builds and
    !! frees its own mesh and factor. Module state on the path is limited to the
    !! GS options (read once) and the GS phase timers, which concurrent calls
    !! may garble but which never enter a result.
    use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_size_t, c_ptr, &
        c_char, c_null_char, c_f_pointer
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_krylov, only: KRYLOV_OK, KRYLOV_MAX_ITERATIONS
    use milca_grad_shafranov, only: gs_state_t, initialize_gs, solve_gs, &
        assemble_gs_rhs, gs_linear_response, gs_axis_candidate, &
        gs_axis_safety_factor, gs_element_local, gs_cell_data, gs_release
    use milca_grad_shafranov_leaves, only: gs_smooth_axis_q_jvp, gs_smooth_axis_q_vjp
    use milca_gs_options, only: gs_options_error
    implicit none
    private
    public :: gs_solovev_value, gs_solovev_jvp, gs_solovev_vjp
    public :: milca_gs_solovev_fixed_value, milca_gs_solovev_fixed_jvp
    public :: milca_gs_solovev_fixed_vjp, milca_gs_solovev_fixed_describe
    integer, parameter, public :: OP_OK = 0, OP_INVALID_INPUT = 1, &
        OP_NOT_CONVERGED = 2, OP_SINGULAR = 3, OP_DERIVATIVE_UNAVAILABLE = 4, &
        OP_INTERNAL = 5
    integer, parameter :: max_boundary = 4096
    character(*), parameter :: name = 'milca_gs_solovev_fixed'

    ! One solved case: mesh, flux, sample interpolation and axis jet.
    type :: solved_t
        type(gs_state_t) :: state
        integer, allocatable :: cell(:)
        real(dp), allocatable :: shape(:, :), gradient(:, :, :)
        real(dp) :: axis(4) = 0, hessian(2, 2) = 0, f_axis = 0
        real(dp) :: axis_shape(6) = 0, axis_gradient(2, 6) = 0
        real(dp) :: axis_hessian(2, 2, 6) = 0
        integer :: axis_cell = 0
        logical :: smooth = .false.
        logical :: points_smooth = .true.
        character(128) :: why = ''
    end type solved_t

contains

    subroutine gs_solovev_value(contour, theta, points, psi_s, axis, status, message)
        real(dp), intent(in) :: contour(:, :), theta(3), points(:, :)
        real(dp), intent(out) :: psi_s(:), axis(4)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(solved_t) :: s
        psi_s = 0; axis = 0
        call solve(contour, theta, points, s, status, message)
        if (status == OP_OK) then
            psi_s = samples(s, s%state%psi)
            axis = s%axis
        end if
        call gs_release(s%state)
    end subroutine gs_solovev_value

    subroutine gs_solovev_jvp(contour, theta, points, dcontour, dtheta, dpoints, &
                              psi_s, axis, dpsi_s, daxis, status, message)
        real(dp), intent(in) :: contour(:, :), theta(3), points(:, :)
        real(dp), intent(in) :: dcontour(:, :), dtheta(3), dpoints(:, :)
        real(dp), intent(out) :: psi_s(:), axis(4), dpsi_s(:), daxis(4)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(solved_t) :: s
        real(dp), allocatable :: rhs(:), dpsi(:)
        real(dp) :: jet(6), dx(2), dh(2, 2), df, dq
        psi_s = 0; axis = 0; dpsi_s = 0; daxis = 0
        call solve(contour, theta, points, s, status, message)
        if (status /= OP_OK) then
            call gs_release(s%state)
            return
        end if
        psi_s = samples(s, s%state%psi)
        axis = s%axis
        status = OP_DERIVATIVE_UNAVAILABLE
        if (any(dcontour /= 0)) then
            message = name//': no derivative with respect to the fixed contour'
        else if (.not. s%smooth) then
            message = s%why
        else if (.not. s%points_smooth .and. any(dpoints /= 0)) then
            message = name//': a point lies on a cell edge, where psi has no gradient'
        else
            allocate (rhs(size(s%state%psi)))
            call assemble_gs_rhs(s%state, 1.0_dp, dtheta(1), dtheta(2), rhs, status)
            if (status /= 0) then
                status = OP_INTERNAL
                message = name//': tangent load failed'
            else
                call linear_solve(s%state, rhs, dpsi, status, message)
            end if
        end if
        if (status /= OP_OK) then
            call gs_release(s%state)
            return
        end if
        ! Point samples move with the flux, and their derivative in the point
        ! positions is the field gradient.
        dpsi_s = samples(s, dpsi) + sum(flux_gradients(s)*dpoints, dim=1)
        jet = axis_jet(s, dpsi)
        dx = -solve2(s%hessian, jet(2:3))
        dh = reshape([jet(4), jet(5), jet(5), jet(6)], [2, 2])
        df = (theta(3)*dtheta(3) + dtheta(2)*s%axis(3) + theta(2)*jet(1))/s%f_axis
        call gs_smooth_axis_q_jvp(s%axis(1), s%f_axis, s%hessian(1, 1), &
            s%hessian(1, 2), s%hessian(2, 2), dx(1), df, dh(1, 1), dh(1, 2), &
            dh(2, 2), dq)
        daxis = [dx(1), dx(2), jet(1), dq]
        call gs_release(s%state)
    end subroutine gs_solovev_jvp

    subroutine gs_solovev_vjp(contour, theta, points, bpsi_s, baxis, bcontour, &
                              btheta, bpoints, status, message)
        real(dp), intent(in) :: contour(:, :), theta(3), points(:, :)
        real(dp), intent(in) :: bpsi_s(:), baxis(4)
        real(dp), intent(out) :: bcontour(:, :), btheta(3), bpoints(:, :)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(solved_t) :: s
        real(dp), allocatable :: source(:), lambda(:), basis(:)
        real(dp) :: gx(2), gr, gf, gh(3), bx(2), bpsi_a, w(2)
        integer :: j, node
        ! The fixed contour has no derivative. Its slot is not one, and fortad
        ! never returns it.
        bcontour = 0
        btheta = 0; bpoints = 0
        call solve(contour, theta, points, s, status, message)
        if (status /= OP_OK) then
            call gs_release(s%state)
            return
        end if
        if (.not. s%smooth .or. .not. s%points_smooth) then
            status = OP_DERIVATIVE_UNAVAILABLE
            message = s%why
            if (s%smooth) message = name//': a point lies on a cell edge, where '// &
                'psi has no gradient'
            call gs_release(s%state)
            return
        end if
        allocate (source(size(s%state%psi)), basis(size(s%state%psi)))
        source = 0
        do j = 1, size(bpsi_s)
            source(s%state%triangles(:, s%cell(j))) = &
                source(s%state%triangles(:, s%cell(j))) + bpsi_s(j)*s%shape(:, j)
        end do
        bpoints = flux_gradients(s)*spread(bpsi_s, 1, 2)
        ! Reverse of q0 = q(R_a, F_a, H) and F_a^2 = F_edge^2 + 2 FF' psi_a.
        call gs_smooth_axis_q_vjp(s%axis(1), s%f_axis, s%hessian(1, 1), &
            s%hessian(1, 2), s%hessian(2, 2), baxis(4), gr, gf, gh(1), gh(2), gh(3))
        bx = [baxis(1) + gr, baxis(2)]
        bpsi_a = baxis(3) + gf*theta(2)/s%f_axis
        btheta(2) = gf*s%axis(3)/s%f_axis
        btheta(3) = gf*theta(3)/s%f_axis
        ! Reverse of dx = -H^-1 grad dpsi, dpsi_a = dpsi, dH = hess dpsi at x_a.
        gx = -solve2(s%hessian, bx)
        do j = 1, 6
            node = s%state%triangles(j, s%axis_cell)
            source(node) = source(node) + bpsi_a*s%axis_shape(j) &
                + dot_product(gx, s%axis_gradient(:, j)) &
                + gh(1)*s%axis_hessian(1, 1, j) + gh(2)*s%axis_hessian(1, 2, j) &
                + gh(3)*s%axis_hessian(2, 2, j)
        end do
        call linear_solve(s%state, source, lambda, status, message)
        if (status /= OP_OK) then
            call gs_release(s%state)
            return
        end if
        ! A is symmetric, so theta_bar = b_theta . lambda.
        w = 0
        call assemble_gs_rhs(s%state, 1.0_dp, 1.0_dp, 0.0_dp, basis, status)
        if (status == 0) w(1) = dot_product(basis, lambda)
        if (status == 0) call assemble_gs_rhs(s%state, 1.0_dp, 0.0_dp, 1.0_dp, &
            basis, status)
        if (status == 0) w(2) = dot_product(basis, lambda)
        if (status /= 0) then
            status = OP_INTERNAL
            message = name//': adjoint load failed'
            call gs_release(s%state)
            return
        end if
        btheta(1:2) = btheta(1:2) + w
        status = OP_OK
        call gs_release(s%state)
    end subroutine gs_solovev_vjp

    subroutine solve(contour, theta, points, s, status, message)
        real(dp), intent(in) :: contour(:, :), theta(3), points(:, :)
        type(solved_t), intent(inout) :: s
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp) :: perimeter, h, x(2), local(2), point(2), det, q, f2
        integer :: stat, k, e, entity
        logical :: inside
        message = ''
        status = OP_INVALID_INPUT
        call check_inputs(contour, theta, points, message)
        if (len_trim(message) > 0) return
        if (len(gs_options_error()) > 0) then
            message = name//': '//gs_options_error()
            return
        end if
        perimeter = sum(norm2(contour - cshift(contour, 1, dim=2), dim=1))
        h = perimeter/size(contour, 2)
        call initialize_gs(s%state, contour, h*h/2, stat, element_order=2, &
            curved=.true.)
        if (stat /= 0) then
            message = name//': the contour cannot be meshed with curved P2 cells'
            return
        end if
        call solve_gs(s%state, 1.0_dp, theta(1), theta(2), stat)
        if (stat == KRYLOV_MAX_ITERATIONS) then
            status = OP_NOT_CONVERGED
            message = name//': the GS solve did not reach its residual'
            return
        else if (stat /= KRYLOV_OK) then
            status = OP_INTERNAL
            message = name//': the GS solve failed'
            return
        end if
        allocate (s%cell(size(points, 2)), s%shape(6, size(points, 2)), &
            s%gradient(2, 6, size(points, 2)))
        do k = 1, size(points, 2)
            call locate(s%state, points(:, k), s%cell(k), s%shape(:, k), &
                s%gradient(:, :, k), inside)
            s%points_smooth = s%points_smooth .and. inside
            if (s%cell(k) == 0) then
                write (message, '(a,i0,a)') name//': point ', k, &
                    ' is outside the domain'
                return
            end if
        end do
        call gs_axis_candidate(s%state, x, s%axis(3), s%hessian, e, stat, entity)
        if (stat == 5) then
            message = name//': the flux has two interior minima'
            return
        else if (stat /= 0) then
            message = name//': the flux has no interior minimum (no axis)'
            return
        end if
        f2 = theta(3)**2 + 2*theta(2)*s%axis(3)
        if (.not. f2 > 0) then
            message = name//': F^2 = F_edge^2 + 2 FF'' psi_a is not positive'
            return
        end if
        s%f_axis = sign(sqrt(f2), theta(3))
        call gs_axis_safety_factor(x(1), s%f_axis, s%hessian, q, stat)
        if (stat /= 0) then
            message = name//': the axis Hessian is not positive definite'
            return
        end if
        s%axis = [x(1), x(2), s%axis(3), q]
        s%axis_cell = e
        if (entity /= 3) then
            s%why = name//': the axis lies on a mesh node or edge, where its '// &
                'position has no derivative'
        else if (s%state%curved_cell(e)) then
            s%why = name//': the axis lies in a curved boundary cell'
        else
            call gs_element_local(s%state, e, x(1), x(2), local, stat)
            if (stat == 0) call gs_cell_data(s%state, e, local, point, det, &
                s%axis_shape, s%axis_gradient, s%axis_hessian, stat)
            if (stat /= 0) then
                status = OP_INTERNAL
                message = name//': axis cell data failed'
                return
            end if
            s%smooth = .true.
        end if
        status = OP_OK
    end subroutine solve

    subroutine check_inputs(contour, theta, points, message)
        real(dp), intent(in) :: contour(:, :), theta(3), points(:, :)
        character(*), intent(inout) :: message
        real(dp) :: scale, area, a(2), b(2), c(2), d(2)
        integer :: n, i, j
        n = size(contour, 2)
        if (size(contour, 1) /= 2 .or. n < 8 .or. n > max_boundary) then
            write (message, '(a,i0,a)') name//': nb must be 8 to ', max_boundary, &
                ' contour points'
            return
        end if
        if (size(points, 1) /= 2 .or. size(points, 2) < 1) then
            message = name//': ns must be at least 1'
            return
        end if
        if (.not. all(ieee_is_finite(contour)) .or. .not. all(ieee_is_finite(points)) &
                .or. .not. all(ieee_is_finite(theta))) then
            message = name//': inputs must be finite'
            return
        end if
        if (minval(contour(1, :)) <= 0 .or. minval(points(1, :)) <= 0) then
            message = name//': R must be positive'
            return
        end if
        if (theta(3) == 0) then
            message = name//': F_edge must be nonzero'
            return
        end if
        scale = maxval(abs(contour))
        area = 0
        do i = 1, n
            a = contour(:, i); b = contour(:, mod(i, n) + 1)
            area = area + (a(1)*b(2) - b(1)*a(2))/2
            if (norm2(b - a) <= 1.0e-10_dp*scale) then
                write (message, '(a,i0,a)') name//': contour point ', i, &
                    ' repeats its successor'
                return
            end if
        end do
        if (.not. area > 0) then
            message = name//': the contour must be counter-clockwise'
            return
        end if
        ! A self-intersecting contour has no interior; the mesher stops on it.
        do i = 1, n
            a = contour(:, i); b = contour(:, mod(i, n) + 1)
            do j = i + 2, n
                if (i == 1 .and. j == n) cycle
                c = contour(:, j); d = contour(:, mod(j, n) + 1)
                if (segments_meet(a, b, c, d)) then
                    write (message, '(a,i0,a,i0,a)') name//': contour segments ', &
                        i, ' and ', j, ' intersect'
                    return
                end if
            end do
        end do
    end subroutine check_inputs

    pure logical function segments_meet(a, b, c, d) result(meet)
        real(dp), intent(in) :: a(2), b(2), c(2), d(2)
        real(dp) :: o1, o2, o3, o4
        o1 = cross(b - a, c - a); o2 = cross(b - a, d - a)
        o3 = cross(d - c, a - c); o4 = cross(d - c, b - c)
        meet = o1*o2 <= 0 .and. o3*o4 <= 0
        if (meet .and. o1 == 0 .and. o2 == 0) then
            ! Collinear: they meet only if their extents overlap.
            meet = max(min(a(1), b(1)), min(c(1), d(1))) <= &
                    min(max(a(1), b(1)), max(c(1), d(1))) .and. &
                max(min(a(2), b(2)), min(c(2), d(2))) <= &
                    min(max(a(2), b(2)), max(c(2), d(2)))
        end if
    end function segments_meet

    pure real(dp) function cross(u, v)
        real(dp), intent(in) :: u(2), v(2)
        cross = u(1)*v(2) - u(2)*v(1)
    end function cross

    subroutine locate(state, point, cell, shape, gradient, inside)
        ! inside: the point is off every cell edge, so psi has a gradient there.
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: point(2)
        integer, intent(out) :: cell
        real(dp), intent(out) :: shape(6), gradient(2, 6)
        logical, intent(out) :: inside
        real(dp) :: local(2), x(2), det, hs(2, 2, 6)
        integer :: e, stat
        cell = 0; shape = 0; gradient = 0; inside = .false.
        do e = 1, size(state%triangles, 2)
            call gs_element_local(state, e, point(1), point(2), local, stat)
            if (stat /= 0) cycle
            call gs_cell_data(state, e, local, x, det, shape, gradient, hs, stat)
            if (stat /= 0) cycle
            cell = e
            inside = minval([local, 1 - sum(local)]) > 1.0e-10_dp
            return
        end do
    end subroutine locate

    function samples(s, nodal) result(values)
        type(solved_t), intent(in) :: s
        real(dp), intent(in) :: nodal(:)
        real(dp) :: values(size(s%cell))
        integer :: k
        do k = 1, size(s%cell)
            values(k) = dot_product(s%shape(:, k), nodal(s%state%triangles(:, s%cell(k))))
        end do
    end function samples

    function flux_gradients(s) result(values)
        ! grad psi at each point, inside its cell.
        type(solved_t), intent(in) :: s
        real(dp) :: values(2, size(s%cell))
        integer :: k
        do k = 1, size(s%cell)
            values(:, k) = matmul(s%gradient(:, :, k), &
                s%state%psi(s%state%triangles(:, s%cell(k))))
        end do
    end function flux_gradients

    function axis_jet(s, nodal) result(jet)
        ! [value, R, Z, RR, RZ, ZZ] of the nodal field at the axis.
        type(solved_t), intent(in) :: s
        real(dp), intent(in) :: nodal(:)
        real(dp) :: jet(6), d(6)
        d = nodal(s%state%triangles(:, s%axis_cell))
        jet(1) = dot_product(s%axis_shape, d)
        jet(2:3) = matmul(s%axis_gradient, d)
        jet(4) = dot_product(s%axis_hessian(1, 1, :), d)
        jet(5) = dot_product(s%axis_hessian(1, 2, :), d)
        jet(6) = dot_product(s%axis_hessian(2, 2, :), d)
    end function axis_jet

    pure function solve2(a, b) result(x)
        real(dp), intent(in) :: a(2, 2), b(2)
        real(dp) :: x(2)
        x = [a(2, 2)*b(1) - a(1, 2)*b(2), a(1, 1)*b(2) - a(2, 1)*b(1)] &
            /(a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1))
    end function solve2

    subroutine linear_solve(state, rhs, x, status, message)
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: rhs(:)
        real(dp), allocatable, intent(out) :: x(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp) :: residual
        integer :: stat
        call gs_linear_response(state, rhs, x, stat, relative_tolerance=1.0e-12_dp, &
            residual_norm=residual)
        status = OP_OK
        if (stat /= KRYLOV_OK .or. .not. residual <= 1.0e-10_dp*max(norm2(rhs), &
                tiny(1.0_dp))) then
            status = OP_NOT_CONVERGED
            message = name//': the tangent or adjoint solve did not converge'
        end if
    end subroutine linear_solve

    ! C entry points of the contract fortad.op.v1 ----------------------------

    integer(c_int) function milca_gs_solovev_fixed_value(ints, inputs, outputs, &
            message, capacity) bind(c, name='milca_gs_solovev_fixed_value') result(code)
        integer(c_int64_t), intent(in) :: ints(*)
        type(c_ptr), intent(in) :: inputs(*), outputs(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        real(dp), pointer :: contour(:, :), theta(:), points(:, :), psi_s(:), axis(:)
        character(256) :: text
        integer :: status
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        call c_f_pointer(inputs(1), contour, [2_c_int64_t, ints(1)])
        call c_f_pointer(inputs(2), theta, [3])
        call c_f_pointer(inputs(3), points, [2_c_int64_t, ints(2)])
        call c_f_pointer(outputs(1), psi_s, [ints(2)])
        call c_f_pointer(outputs(2), axis, [4])
        call gs_solovev_value(contour, theta, points, psi_s, axis, status, text)
        code = status
        call put_message(message, capacity, text)
    end function milca_gs_solovev_fixed_value

    integer(c_int) function milca_gs_solovev_fixed_jvp(ints, inputs, tangents, &
            outputs, output_tangents, message, capacity) &
            bind(c, name='milca_gs_solovev_fixed_jvp') result(code)
        integer(c_int64_t), intent(in) :: ints(*)
        type(c_ptr), intent(in) :: inputs(*), tangents(*), outputs(*), output_tangents(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        real(dp), pointer :: contour(:, :), theta(:), points(:, :), psi_s(:), axis(:)
        real(dp), pointer :: dcontour(:, :), dtheta(:), dpoints(:, :), dpsi_s(:), &
            daxis(:)
        character(256) :: text
        integer :: status
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        call c_f_pointer(inputs(1), contour, [2_c_int64_t, ints(1)])
        call c_f_pointer(inputs(2), theta, [3])
        call c_f_pointer(inputs(3), points, [2_c_int64_t, ints(2)])
        call c_f_pointer(tangents(1), dcontour, [2_c_int64_t, ints(1)])
        call c_f_pointer(tangents(2), dtheta, [3])
        call c_f_pointer(tangents(3), dpoints, [2_c_int64_t, ints(2)])
        call c_f_pointer(outputs(1), psi_s, [ints(2)])
        call c_f_pointer(outputs(2), axis, [4])
        call c_f_pointer(output_tangents(1), dpsi_s, [ints(2)])
        call c_f_pointer(output_tangents(2), daxis, [4])
        call gs_solovev_jvp(contour, theta, points, dcontour, dtheta, dpoints, psi_s, &
            axis, dpsi_s, daxis, status, text)
        code = status
        call put_message(message, capacity, text)
    end function milca_gs_solovev_fixed_jvp

    integer(c_int) function milca_gs_solovev_fixed_vjp(ints, inputs, cotangents, &
            input_cotangents, message, capacity) &
            bind(c, name='milca_gs_solovev_fixed_vjp') result(code)
        integer(c_int64_t), intent(in) :: ints(*)
        type(c_ptr), intent(in) :: inputs(*), cotangents(*), input_cotangents(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        real(dp), pointer :: contour(:, :), theta(:), points(:, :), bpsi_s(:), baxis(:)
        real(dp), pointer :: bcontour(:, :), btheta(:), bpoints(:, :)
        character(256) :: text
        integer :: status
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        call c_f_pointer(inputs(1), contour, [2_c_int64_t, ints(1)])
        call c_f_pointer(inputs(2), theta, [3])
        call c_f_pointer(inputs(3), points, [2_c_int64_t, ints(2)])
        call c_f_pointer(cotangents(1), bpsi_s, [ints(2)])
        call c_f_pointer(cotangents(2), baxis, [4])
        call c_f_pointer(input_cotangents(1), bcontour, [2_c_int64_t, ints(1)])
        call c_f_pointer(input_cotangents(2), btheta, [3])
        call c_f_pointer(input_cotangents(3), bpoints, [2_c_int64_t, ints(2)])
        call gs_solovev_vjp(contour, theta, points, bpsi_s, baxis, bcontour, btheta, &
            bpoints, status, text)
        code = status
        call put_message(message, capacity, text)
    end function milca_gs_solovev_fixed_vjp

    integer(c_int) function milca_gs_solovev_fixed_describe(buffer, capacity, &
            required) bind(c, name='milca_gs_solovev_fixed_describe') result(code)
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(*), parameter :: nl = achar(10)
        character(*), parameter :: text = 'fortad.op.v1'//nl//'op '//name//nl// &
            'version 1'//nl//'int nb'//nl//'int ns'//nl// &
            'in contour real64 2,nb'//nl//'fixed contour'//nl// &
            'in theta real64 3'//nl//'in points real64 2,ns'//nl// &
            'out psi_s real64 ns'//nl//'out axis real64 4'//nl//'end'//nl
        integer :: k
        required = len(text) + 1
        code = 1
        if (capacity < required) return
        do k = 1, len(text)
            buffer(k) = text(k:k)
        end do
        buffer(len(text) + 1) = c_null_char
        code = 0
    end function milca_gs_solovev_fixed_describe

    logical function sizes_ok(ints, message, capacity) result(ok)
        integer(c_int64_t), intent(in) :: ints(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        character(128) :: text
        ok = ints(1) >= 8 .and. ints(1) <= max_boundary .and. ints(2) >= 1 &
            .and. ints(2) <= huge(1)
        if (ok) return
        write (text, '(a,i0,a)') name//': need 8 <= nb <= ', max_boundary, &
            ' and ns >= 1'
        call put_message(message, capacity, text)
    end function sizes_ok

    subroutine put_message(message, capacity, text)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        character(*), intent(in) :: text
        integer :: k, n
        if (capacity < 1) return
        n = int(min(int(len_trim(text), c_size_t), capacity - 1))
        do k = 1, n
            message(k) = text(k:k)
        end do
        message(n + 1) = c_null_char
    end subroutine put_message
end module milca_gs_solovev_operation
