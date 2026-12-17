module milca_gs_solovev_operation
    !! Fixed-boundary Solov'ev Grad--Shafranov equilibrium as one operation
    !! with value, JVP and VJP behind the C contract fortad.op.v1, so that JAX,
    !! PyTorch and Warp call it through the Python package fortad.
    !!
    !! ints nb, ns; inputs contour(2,nb), theta(3) = [p', FF', F_edge] with
    !! mu0 = 1, points(2,ns); outputs psi_s(ns) = psi at the points and
    !! axis(4) = [R_a, Z_a, psi_a, q0]. psi = 0 on the P3 curved-boundary mesh of
    !! the periodic spline through the contour (CCW, R > 0).
    !!
    !! The discrete flux is psi = A^-1 b(theta) with b linear in (p', FF'), so
    !! dpsi = A^-1 b(dtheta) exactly, and the VJP is one solve with the same
    !! symmetric A. The axis [R_a, Z_a] = x* is the stationary point of a
    !! moving weighted L2 projection q of the flux onto quartics (`mls_t`), started
    !! from the discrete minimum; psi_a = q(x*), H* = hess q(x*), F_a^2 =
    !! F_edge^2 + 2 FF' psi_a and q0 = F_a/(R_a sqrt(det H*)) (generated leaf
    !! gs_smooth_axis_q). The discrete minimum and its cellwise Hessian
    !! converge erratically and have no derivative on mesh nodes and edges;
    !! the fit is smooth in the flux and in x*. A sample moves with grad psi
    !! of its cell. The contour is a fixed input (`fixed contour`): the mesh
    !! depends on it discontinuously, so no derivative is offered. A point on
    !! a cell edge and a nonzero contour tangent give code 4.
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
    use fortfem_gauss_quadrature_2d, only: gauss_quadrature_triangle_t
    implicit none
    private
    public :: gs_solovev_value, gs_solovev_jvp, gs_solovev_vjp
    public :: milca_gs_solovev_fixed_value, milca_gs_solovev_fixed_jvp
    public :: milca_gs_solovev_fixed_vjp, milca_gs_solovev_fixed_describe
    integer, parameter, public :: OP_OK = 0, OP_INVALID_INPUT = 1, &
        OP_NOT_CONVERGED = 2, OP_SINGULAR = 3, OP_DERIVATIVE_UNAVAILABLE = 4, &
        OP_INTERNAL = 5
    integer, parameter :: max_boundary = 4096
    ! Monomials up to degree 4 in (x - x_a)/radius.
    integer, parameter :: n_mono = 15
    ! Twice the quartic's coefficients: fewer nodes leave the fit ill posed.
    integer, parameter :: min_fit_nodes = 2*n_mono
    integer, parameter :: mono(2, n_mono) = reshape([0, 0, 1, 0, 0, 1, 2, 0, 1, 1, &
        0, 2, 3, 0, 2, 1, 1, 2, 0, 3, 4, 0, 3, 1, 2, 2, 1, 3, 0, 4], [2, n_mono])

    ! Quartic q minimising the integral of w (psi_h - q)^2 over the disk of
    ! the given radius around x_a, w = (1 - |x - x_a|^2/radius^2)^3, with the
    ! cell quadrature points x_j inside the disk. Its coefficients a = G
    ! psi(nodes) are linear in the flux, and q depends smoothly on x_a because
    ! a quadrature point enters the disk with zero weight. Per quadrature
    ! point: basis, d weight/d x_a, and the cell shape values with their nodes
    ! as positions in `nodes`.
    type :: mls_t
        real(dp) :: radius = 0
        integer, allocatable :: nodes(:), local(:, :)
        real(dp), allocatable :: g(:, :), basis(:, :), dweight(:, :), inverse(:, :)
        real(dp), allocatable :: shape(:, :)
    end type mls_t
    character(*), parameter :: name = 'milca_gs_solovev_fixed'
    ! Patch radius in units of r0 (h/r0)^(3/5).
    real(dp), parameter :: mls_scale = 2.0_dp

    ! One solved case: mesh, flux, sample interpolation and axis jet.
    type :: solved_t
        type(gs_state_t) :: state
        integer, allocatable :: cell(:)
        real(dp), allocatable :: shape(:, :), gradient(:, :, :)
        real(dp) :: axis(4) = 0, f_axis = 0
        logical :: points_smooth = .true.
        type(mls_t) :: mls
        ! Recovered axis x*: fit coefficients a, their change da(:, i) with
        ! the patch centre x*(i) at fixed flux, the Jacobian k of the fit
        ! gradient at x*, the Hessian H* and its derivative dh(:, i) in x*(i).
        real(dp) :: star(2) = 0, coef(n_mono) = 0, da(n_mono, 2) = 0
        real(dp) :: k(2, 2) = 0, recovered(3) = 0, dh(3, 2) = 0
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
        real(dp) :: dh(3), df, dq, a(n_mono), dstar(2), dpsi_star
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
        ! grad q(x*) = 0 gives dx* = -k^-1 grad q[dpsi], and psi_a = q(x*)
        ! moves only through the flux and the weights (envelope).
        a = matmul(s%mls%g, dpsi(s%mls%nodes))
        dstar = -solve2(s%k, a(2:3)/s%mls%radius)
        dpsi_star = a(1) + dot_product(s%da(1, :), dstar)
        dh = [2*a(4), a(5), 2*a(6)]/s%mls%radius**2 + matmul(s%dh, dstar)
        df = (theta(3)*dtheta(3) + dtheta(2)*s%coef(1) + theta(2)*dpsi_star)/s%f_axis
        call gs_smooth_axis_q_jvp(s%star(1), s%f_axis, s%recovered(1), &
            s%recovered(2), s%recovered(3), dstar(1), df, dh(1), dh(2), dh(3), dq)
        daxis = [dstar(1), dstar(2), dpsi_star, dq]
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
        real(dp) :: gr, gf, gh(3), w(2), bstar(2), y(2), bpsi_star
        integer :: j
        ! The fixed contour has no derivative. Its slot is not one, and fortad
        ! never returns it.
        bcontour = 0
        btheta = 0; bpoints = 0
        call solve(contour, theta, points, s, status, message)
        if (status /= OP_OK) then
            call gs_release(s%state)
            return
        end if
        if (.not. s%points_smooth) then
            status = OP_DERIVATIVE_UNAVAILABLE
            message = name//': a point lies on a cell edge, where psi has no gradient'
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
        ! Reverse of q0 = q(R*, F*, H*), F*^2 = F_edge^2 + 2 FF' psi*.
        call gs_smooth_axis_q_vjp(s%star(1), s%f_axis, s%recovered(1), &
            s%recovered(2), s%recovered(3), baxis(4), gr, gf, gh(1), gh(2), gh(3))
        bpsi_star = baxis(3) + gf*theta(2)/s%f_axis
        btheta(2) = gf*s%coef(1)/s%f_axis
        btheta(3) = gf*theta(3)/s%f_axis
        ! Reverse of dpsi* = a1 + da(1, :).dx*, dH* = H(a) + dh dx* and
        ! dx* = -k^-1 [a2, a3]/radius, with a = g dpsi on the patch.
        bstar = [baxis(1) + gr, baxis(2)] + matmul(gh, s%dh) + bpsi_star*s%da(1, :)
        y = solve2(transpose(s%k), bstar)
        source(s%mls%nodes) = source(s%mls%nodes) + bpsi_star*s%mls%g(1, :) &
            + mls_hessian_adjoint(s%mls, gh) &
            - (y(1)*s%mls%g(2, :) + y(2)*s%mls%g(3, :))/s%mls%radius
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
        real(dp) :: perimeter, h, x(2), q, f2, step(2), psi_min, hessian(2, 2)
        logical :: close
        integer :: stat, k, e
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
        call initialize_gs(s%state, contour, h*h/2, stat, element_order=3, &
            curved=.true.)
        if (stat /= 0) then
            message = name//': the contour cannot be meshed with curved P3 cells'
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
        allocate (s%cell(size(points, 2)), &
            s%shape(size(s%state%triangles, 1), size(points, 2)), &
            s%gradient(2, size(s%state%triangles, 1), size(points, 2)))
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
        call gs_axis_candidate(s%state, x, psi_min, hessian, e, stat)
        if (stat == 5) then
            message = name//': the flux has two interior minima'
            return
        else if (stat /= 0) then
            message = name//': the flux has no interior minimum (no axis)'
            return
        end if
        ! Recovered axis: Newton on the gradient of the fit, recentred at
        ! each step, from the discrete axis.
        ! One more step after the tolerance, so x* is converged to rounding.
        s%star = x
        close = .false.
        do k = 1, 30
            call recover(s, contour, stat)
            if (stat /= 0) exit
            step = -solve2(s%k, s%coef(2:3)/s%mls%radius)
            s%star = s%star + step
            if (close) exit
            close = norm2(step) <= 1.0e-10_dp*s%mls%radius
        end do
        if (stat == 0) call recover(s, contour, stat)
        if (stat == 2) then
            write (message, '(a,i0,a,i0,a)') name//': the flux fit around the '// &
                'axis has ', size(s%mls%nodes), ' mesh nodes and needs ', &
                min_fit_nodes, '; refine the contour'
            return
        else if (stat /= 0) then
            status = OP_SINGULAR
            message = name//': the flux fit around the axis is singular'
            return
        end if
        if (k > 30 .or. norm2(s%star - x) > s%mls%radius/2) then
            status = OP_NOT_CONVERGED
            message = name//': no stationary point of the flux fit near the axis'
            return
        end if
        f2 = theta(3)**2 + 2*theta(2)*s%coef(1)
        if (.not. f2 > 0) then
            message = name//': F^2 = F_edge^2 + 2 FF'' psi_a is not positive'
            return
        end if
        s%f_axis = sign(sqrt(f2), theta(3))
        call gs_axis_safety_factor(s%star(1), s%f_axis, reshape([s%recovered(1), &
            s%recovered(2), s%recovered(2), s%recovered(3)], [2, 2]), q, stat)
        if (stat /= 0) then
            message = name//': the axis Hessian is not positive definite'
            return
        end if
        s%axis = [s%star(1), s%star(2), s%coef(1), q]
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
        real(dp), intent(out) :: shape(:), gradient(:, :)
        logical, intent(out) :: inside
        real(dp) :: local(2), x(2), det, hs(2, 2, size(shape))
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

    subroutine mls_prepare(state, contour, x, mls, status)
        ! Patch radius r = 2 r0 (h/r0)^(3/5), r0 = sqrt(area/pi), h =
        ! perimeter/nb. The projection reproduces quartics, also under
        ! quadrature, because data and moments use the same rule. With a
        ! radial weight centred at x_a, remainder terms of odd degree do not
        ! reach even coefficients and vice versa, so the smooth remainder gives
        ! O(r^6) in the value and O(r^4) in the gradient and the Hessian,
        ! independent of the mesh. The flux error e = psi - psi_h enters the
        ! k-th derivative as the integral of e against a kernel of size
        ! r^(-2-k), which by duality is O(h^(2p) r^(-p-k)) for degree p cells:
        ! O(h^6 r^(-3-k)) for P3, O(h^4 r^(-4)) for the P2 Hessian. With
        ! r ~ h^(3/5) and P3: psi_a O(h^(18/5)), x_a and q0 O(h^(12/5)), with
        ! the mesh-dependent flux part at least 3/5 order higher. The spline
        ! boundary adds O(h^4). A sum over nodes instead of the integral breaks
        ! the symmetry through the node layout.
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: contour(:, :), x(2)
        type(mls_t), intent(out) :: mls
        integer, intent(out) :: status
        type(gauss_quadrature_triangle_t) :: rule
        real(dp), allocatable :: points(:, :), shape(:, :), measure(:), weight(:)
        real(dp), allocatable :: q(:, :), hs(:, :, :), gradients(:, :)
        integer, allocatable :: cells(:), position(:), n_of(:)
        logical, allocatable :: near(:)
        real(dp) :: area, r0, h, rho(2), s2, r(n_mono, n_mono), rinv(n_mono, n_mono)
        real(dp) :: c(n_mono), det, reach
        integer :: j, k, m, n, pass, e, nq, stat, nloc
        status = 1
        area = sum(contour(1, :)*cshift(contour(2, :), 1) &
            - cshift(contour(1, :), 1)*contour(2, :))/2
        h = sum(norm2(contour - cshift(contour, 1, dim=2), dim=1))/size(contour, 2)
        r0 = sqrt(area/acos(-1.0_dp))
        mls%radius = mls_scale*r0*(h/r0)**0.6_dp
        call rule%init(6)
        nloc = size(state%triangles, 1)
        ! Cells whose first vertex is within the radius plus twice the cell size.
        allocate (near(size(state%triangles, 2)))
        do e = 1, size(near)
            reach = maxval(norm2(state%points(:, state%triangles(2:3, e)) &
                - spread(state%points(:, state%triangles(1, e)), 2, 2), dim=1))
            near(e) = norm2(state%points(:, state%triangles(1, e)) - x) &
                < mls%radius + 2*reach
        end do
        cells = pack([(e, e=1, size(near))], near)
        allocate (points(2, size(cells)*rule%n_points), &
            shape(nloc, size(cells)*rule%n_points), measure(size(cells)*rule%n_points), &
            position(size(cells)*rule%n_points), hs(2, 2, nloc), gradients(2, nloc))
        nq = 0
        do k = 1, size(cells)
            do j = 1, rule%n_points
                call gs_cell_data(state, cells(k), [rule%xi(j), rule%eta(j)], &
                    points(:, nq + 1), det, shape(:, nq + 1), gradients, hs, stat)
                if (stat /= 0) return
                if (sum((points(:, nq + 1) - x)**2) >= mls%radius**2) cycle
                nq = nq + 1
                measure(nq) = abs(det)*rule%weights(j)
                position(nq) = cells(k)
            end do
        end do
        ! The nodes of the cells that hold quadrature points in the disk.
        allocate (n_of(size(state%points, 2)))
        n_of = 0
        do n = 1, nq
            n_of(state%triangles(:, position(n))) = 1
        end do
        mls%nodes = pack([(j, j=1, size(n_of))], n_of > 0)
        m = size(mls%nodes)
        status = 2
        if (m < min_fit_nodes) return
        status = 1
        n_of(mls%nodes) = [(j, j=1, m)]
        allocate (mls%local(nloc, nq))
        do n = 1, nq
            mls%local(:, n) = n_of(state%triangles(:, position(n)))
        end do
        allocate (mls%basis(n_mono, nq), weight(nq), mls%dweight(2, nq), &
            mls%g(n_mono, m), mls%inverse(n_mono, n_mono), q(nq, n_mono))
        mls%shape = shape(:, :nq)
        do n = 1, nq
            rho = (points(:, n) - x)/mls%radius
            s2 = sum(rho**2)
            weight(n) = measure(n)*(1 - s2)**3
            ! d weight/d x_a, from d rho/d x_a = -1/radius.
            mls%dweight(:, n) = measure(n)*6*(1 - s2)**2*rho/mls%radius
            mls%basis(:, n) = rho(1)**mono(1, :)*rho(2)**mono(2, :)
        end do
        ! QR of the weighted basis by Gram-Schmidt applied twice; the normal
        ! equations would square the condition number of the quartic fit.
        q = transpose(mls%basis*spread(sqrt(weight), 1, n_mono))
        r = 0
        do k = 1, n_mono
            do pass = 1, 2
                c = matmul(q(:, k), q(:, :k - 1))
                q(:, k) = q(:, k) - matmul(q(:, :k - 1), c)
                r(:k - 1, k) = r(:k - 1, k) + c
            end do
            r(k, k) = norm2(q(:, k))
            if (.not. r(k, k) > 1.0e-12_dp*norm2(r(:k, k))) return
            q(:, k) = q(:, k)/r(k, k)
        end do
        ! inverse = M^-1 = R^-1 R^-T. The coefficients per quadrature point,
        ! R^-1 Q^T W^(1/2), are gathered onto the nodes with the shape values.
        rinv = 0
        do k = n_mono, 1, -1
            rinv(k, k) = 1/r(k, k)
            do j = k + 1, n_mono
                rinv(k, j) = -dot_product(r(k, k + 1:j), rinv(k + 1:j, j))/r(k, k)
            end do
        end do
        mls%inverse = matmul(rinv, transpose(rinv))
        q = matmul(q*spread(sqrt(weight), 2, n_mono), transpose(rinv))
        mls%g = 0
        do n = 1, nq
            do k = 1, nloc
                mls%g(:, mls%local(k, n)) = mls%g(:, mls%local(k, n)) &
                    + q(n, :)*mls%shape(k, n)
            end do
        end do
        if (.not. all(ieee_is_finite(mls%g))) return
        status = 0
    end subroutine mls_prepare

    pure function mls_hessian_adjoint(mls, bar) result(values)
        type(mls_t), intent(in) :: mls
        real(dp), intent(in) :: bar(3)
        real(dp) :: values(size(mls%nodes))
        values = (2*bar(1)*mls%g(4, :) + bar(2)*mls%g(5, :) + 2*bar(3)*mls%g(6, :)) &
            /mls%radius**2
    end function mls_hessian_adjoint

    subroutine recover(s, contour, status)
        ! The fit centred at s%star and its derivatives in the centre.
        type(solved_t), intent(inout) :: s
        real(dp), intent(in) :: contour(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: values(:), residual(:)
        real(dp) :: a(n_mono), da(n_mono), r
        integer :: i, j
        call mls_prepare(s%state, contour, s%star, s%mls, status)
        if (status /= 0) return
        values = s%state%psi(s%mls%nodes)
        a = matmul(s%mls%g, values)
        ! psi_h - q at the quadrature points.
        allocate (residual(size(s%mls%basis, 2)))
        do j = 1, size(residual)
            residual(j) = dot_product(s%mls%shape(:, j), values(s%mls%local(:, j)))
        end do
        residual = residual - matmul(a, s%mls%basis)
        r = s%mls%radius
        s%coef = a
        s%recovered = [2*a(4), a(5), 2*a(6)]/r**2
        ! Third derivatives of the fit, then the moving weights over the
        ! quadrature points x_j: da = M^-1 sum_j dw_j p_j (psi_h - q)(x_j).
        s%dh(:, 1) = [6*a(7), 2*a(8), 2*a(9)]/r**3
        s%dh(:, 2) = [2*a(8), 2*a(9), 6*a(10)]/r**3
        s%k = reshape([2*a(4), a(5), a(5), 2*a(6)], [2, 2])/r**2
        do i = 1, 2
            da = matmul(s%mls%inverse, matmul(s%mls%basis, &
                s%mls%dweight(i, :)*residual))
            s%da(:, i) = da
            s%dh(:, i) = s%dh(:, i) + [2*da(4), da(5), 2*da(6)]/r**2
            s%k(:, i) = s%k(:, i) + da(2:3)/r
        end do
    end subroutine recover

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
        ! Version 2: P3 cells and the integral axis fit change every output.
        character(*), parameter :: text = 'fortad.op.v1'//nl//'op '//name//nl// &
            'version 2'//nl//'int nb'//nl//'int ns'//nl// &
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
