program test_gs_solovev_operation
    ! The Solov'ev operation (milca_gs_solovev_operation) against the exact
    ! Cerfon-Freidberg ITER-like solution, its JVP against exact linearity and
    ! central differences, its VJP against the JVP, and its error codes.
    use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_size_t, c_ptr, c_loc, &
        c_char, c_null_char
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use cerfon_freidberg_fixture, only: cf_case_t, cf_setup, cf_jet, cf_surface
    use milca_grad_shafranov, only: gs_state_t, initialize_gs, solve_gs, &
        gs_axis_candidate, gs_release
    use milca_gs_solovev_operation, only: gs_solovev_value, gs_solovev_jvp, &
        gs_solovev_vjp, milca_gs_solovev_fixed_value, &
        milca_gs_solovev_fixed_describe, OP_OK, OP_INVALID_INPUT, &
        OP_DERIVATIVE_UNAVAILABLE
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: nb = 64, ns = 12
    type(cf_case_t) :: model
    type(gs_state_t) :: state
    real(dp) :: contour(2, nb), theta(3), points(2, ns), exact(ns), jet(6)
    real(dp) :: psi_s(ns), axis(4), radius, slope, q_exact, f_axis
    real(dp) :: errors(4)
    character(256) :: message
    integer :: k, status

    call cf_setup('iter-155', model)
    do k = 1, nb
        call cf_surface(model, 2*pi*(k - 1)/nb, 0.0_dp, contour(:, k), radius, slope)
    end do
    ! Two rings of samples on exact flux surfaces, off the up-down symmetry line.
    do k = 1, ns
        call cf_surface(model, 2*pi*(k - 0.37_dp)/(ns/2), &
            model%psi_axis*merge(0.3_dp, 0.7_dp, k <= ns/2), points(:, k), radius, &
            slope)
        call cf_jet(model, points(:, k), jet)
        exact(k) = jet(1)
    end do
    theta = [model%a - 1, -model%a, 1.0_dp]

    call gs_solovev_value(contour, theta, points, psi_s, axis, status, message)
    if (status /= OP_OK) then
        print *, trim(message)
        error stop 'value status'
    end if
    call cf_jet(model, [model%axis, 0.0_dp], jet)
    f_axis = sqrt(1 - 2*model%a*model%psi_axis)
    q_exact = f_axis/(model%axis*sqrt(jet(4)*jet(6) - jet(5)**2))
    errors = [maxval(abs(psi_s - exact))/abs(model%psi_axis), &
        norm2(axis(1:2) - [model%axis, 0.0_dp])/model%eps, &
        abs(axis(3)/model%psi_axis - 1), abs(axis(4)/q_exact - 1)]
    print '(a,4es11.3)', '[V] value vs Cerfon-Freidberg: psi_s, x_a, psi_a, q0 = ', &
        errors
    if (any(errors > 1.0e-3_dp)) error stop 'value against Cerfon-Freidberg'

    call check_q_convergence()
    call check_linearity()
    call check_differences()
    call check_adjoint()
    call check_errors()
    call check_c_entry()
    call check_edge_axis()
    call check_edge_point()
    call check_node_axis()
    print '(a)', 'PASS'

contains

    subroutine check_q_convergence()
        ! The fitted axis against the exact one under refinement, nb = 64 to 512,
        ! on four boundary samplings shifted by a quarter segment each: R_a and
        ! Z_a relative to the minor radius eps, psi_a and q0 relative. Each nb
        ! meshes the domain anew, so a single refinement step scatters; the
        ! order is fitted over all levels and samplings.
        ! Design orders with patch radius r ~ h^(3/5): a quartic fit has value
        ! error O(r^5 + h^3) = O(h^3) for psi_a, gradient error
        ! O(r^4 + h^3/r) = O(h^(12/5)) for the axis position and Hessian error
        ! O(r^3 + h^3/r^2) = O(h^(9/5)) for q0 (mls_prepare).
        ! Margins are twice the standard error of the pooled fit measured on
        ! macOS. The bound C h^p with C from the coarsest level fails
        ! an error plateau by 2^(3p) at nb = 512.
        integer, parameter :: nlev = 4, noff = 4
        real(dp), parameter :: design(4) = [2.4_dp, 2.4_dp, 3.0_dp, 1.8_dp]
        real(dp), parameter :: margin(4) = [0.7_dp, 0.7_dp, 0.5_dp, 0.4_dp]
        real(dp), parameter :: factor = 2
        character(5), parameter :: label(4) = ['R_a  ', 'Z_a  ', 'psi_a', 'q0   ']
        real(dp), allocatable :: fine(:, :)
        real(dp) :: error(4, nlev, noff), x(nlev*noff), order(4), bound
        integer :: level, n, j, o, i
        do o = 1, noff
            do level = 1, nlev
                n = nb*2**(level - 1)
                allocate (fine(2, n))
                do j = 1, n
                    call cf_surface(model, 2*pi*(j - 1 + (o - 1)/4.0_dp)/n, 0.0_dp, &
                        fine(:, j), radius, slope)
                end do
                call gs_solovev_value(fine, theta, points, psi_s, axis, status, message)
                if (status /= OP_OK) error stop 'value status (refinement)'
                error(:, level, o) = [abs(axis(1) - model%axis)/model%eps, &
                    abs(axis(2))/model%eps, abs(axis(3)/model%psi_axis - 1), &
                    abs(axis(4)/q_exact - 1)]
                deallocate (fine)
            end do
        end do
        ! Least-squares slope of log2(error) against -log2(nb/64).
        x = [((-(level - 1.0_dp), level=1, nlev), o=1, noff)]
        do i = 1, 4
            order(i) = slope_fit(x, log(reshape(error(i, :, :), [nlev*noff]))/log(2.0_dp))
        end do
        print '(a)', '[V] nb=64,128,256,512 errors on four samplings, fitted order:'
        do i = 1, 4
            do o = 1, noff
                print '(a,a,i2,4es11.3)', '[V]   ', label(i), o, error(i, :, o)
            end do
            print '(a,a,a,f6.2,a,f4.1,a,f4.1)', '[V]   ', label(i), ' order ', &
                order(i), ', design ', design(i), ', margin ', margin(i)
        end do
        do i = 1, 4
            if (order(i) < design(i) - margin(i)) then
                print '(a)', label(i)
                error stop 'fitted order below the design order'
            end if
            do level = 1, nlev
                bound = factor*maxval(error(i, 1, :))*2.0_dp**(-design(i)*(level - 1))
                if (any(error(i, level, :) > bound)) then
                    print '(a,i2)', label(i), level
                    error stop 'error above C h^p from the coarsest level'
                end if
            end do
        end do
        call gs_solovev_value(contour, theta, points, psi_s, axis, status, message)
    end subroutine check_q_convergence

    pure real(dp) function slope_fit(x, y) result(p)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: mx, my
        mx = sum(x)/size(x); my = sum(y)/size(y)
        p = sum((x - mx)*(y - my))/sum((x - mx)**2)
    end function slope_fit

    subroutine check_linearity()
        real(dp) :: dtheta(3), psi_p(ns), axis_p(4), dpsi_s(ns), daxis(4), error
        real(dp) :: zero_c(2, nb), zero_p(2, ns), psi_0(ns), axis_0(4)
        zero_c = 0; zero_p = 0
        dtheta = [0.3_dp, -0.2_dp, 0.5_dp]
        call gs_solovev_jvp(contour, theta, points, zero_c, dtheta, zero_p, psi_0, &
            axis_0, dpsi_s, daxis, status, message)
        if (status /= OP_OK) then
            print *, trim(message)
            error stop 'jvp status'
        end if
        if (any(psi_0 /= psi_s) .or. any(axis_0 /= axis)) error stop 'jvp value'
        call gs_solovev_value(contour, theta + dtheta, points, psi_p, axis_p, status, &
            message)
        if (status /= OP_OK) error stop 'shifted value status'
        error = maxval(abs(psi_p - psi_s - dpsi_s))/maxval(abs(dpsi_s))
        print '(a,es11.3)', '[V] psi_s: |value(theta+dtheta)-value(theta)-JVP|/|JVP| = ', &
            error
        if (error > 1.0e-10_dp) error stop 'JVP against linearity'
    end subroutine check_linearity

    subroutine check_differences()
        ! Central differences along theta and the sample points: O(h^2) for the
        ! axis, exact up to rounding for psi_s, which is quadratic in a cell.
        real(dp) :: dtheta(3), dpoints(2, ns), dpsi_s(ns), daxis(4), zero_c(2, nb)
        real(dp) :: plus_s(ns), plus_a(4), minus_s(ns), minus_a(4), error(5), h
        real(dp) :: best(5), scale(5)
        integer :: m, i
        zero_c = 0
        dtheta = [0.2_dp, -0.1_dp, 0.3_dp]
        do k = 1, ns
            dpoints(:, k) = [cos(1.7_dp*k), sin(2.3_dp*k)]
        end do
        call gs_solovev_jvp(contour, theta, points, zero_c, dtheta, dpoints, psi_s, &
            axis, dpsi_s, daxis, status, message)
        if (status /= OP_OK) error stop 'jvp status (differences)'
        ! Z_a barely moves in this up-down symmetric case: positions are
        ! measured against the size of the whole position tangent.
        scale = [maxval(abs(dpsi_s)), norm2(daxis(1:2)), norm2(daxis(1:2)), &
            abs(daxis(3:4))]
        best = huge(1.0_dp)
        do m = 2, 5
            h = 10.0_dp**(-m)
            call gs_solovev_value(contour, theta + h*dtheta, points + h*dpoints, &
                plus_s, plus_a, status, message)
            if (status /= OP_OK) error stop 'plus value'
            call gs_solovev_value(contour, theta - h*dtheta, points - h*dpoints, &
                minus_s, minus_a, status, message)
            if (status /= OP_OK) error stop 'minus value'
            error(1) = maxval(abs((plus_s - minus_s)/(2*h) - dpsi_s))
            error(2:) = abs((plus_a - minus_a)/(2*h) - daxis)
            error = error/scale
            print '(a,es8.1,a,5es11.3)', '[V] h=', h, &
                ' central difference error psi_s,R_a,Z_a,psi_a,q0: ', error
            best = min(best, error)
        end do
        do i = 1, 5
            if (best(i) > 1.0e-7_dp) error stop 'JVP against central differences'
        end do
    end subroutine check_differences

    subroutine check_adjoint()
        real(dp) :: dtheta(3), dpoints(2, ns), dpsi_s(ns), daxis(4), zero_c(2, nb)
        real(dp) :: bpsi_s(ns), baxis(4), bcontour(2, nb), btheta(3), bpoints(2, ns)
        real(dp) :: left, right
        zero_c = 0
        dtheta = [-0.4_dp, 0.7_dp, 0.2_dp]
        baxis = [0.3_dp, -1.1_dp, 0.6_dp, 0.9_dp]
        do k = 1, ns
            dpoints(:, k) = [sin(0.9_dp*k), cos(1.3_dp*k)]
            bpsi_s(k) = cos(0.7_dp*k)
        end do
        call gs_solovev_jvp(contour, theta, points, zero_c, dtheta, dpoints, psi_s, &
            axis, dpsi_s, daxis, status, message)
        if (status /= OP_OK) error stop 'jvp status (adjoint)'
        call gs_solovev_vjp(contour, theta, points, bpsi_s, baxis, bcontour, btheta, &
            bpoints, status, message)
        if (status /= OP_OK) then
            print *, trim(message)
            error stop 'vjp status'
        end if
        left = dot_product(bpsi_s, dpsi_s) + dot_product(baxis, daxis)
        right = dot_product(btheta, dtheta) + sum(bpoints*dpoints)
        print '(a,2es24.16,es11.3)', '[V] <w,Jv>, <J^T w,v>, relative difference: ', &
            left, right, abs(left - right)/abs(left)
        if (abs(left - right) > 1.0e-10_dp*abs(left)) error stop 'adjoint identity'
    end subroutine check_adjoint

    subroutine check_errors()
        real(dp) :: bad(2, nb), dcontour(2, nb), zero_p(2, ns), dpsi_s(ns), daxis(4)
        bad = contour(:, nb:1:-1)
        call expect(bad, OP_INVALID_INPUT, 'clockwise contour')
        bad = contour
        bad(:, [5, 30]) = contour(:, [30, 5])
        call expect(bad, OP_INVALID_INPUT, 'self-intersecting contour')
        bad = contour
        bad(1, 7) = -1
        call expect(bad, OP_INVALID_INPUT, 'R <= 0')
        call gs_solovev_value(contour, [model%a - 1, -model%a, 0.0_dp], points, &
            psi_s, axis, status, message)
        if (status /= OP_INVALID_INPUT) error stop 'F_edge = 0 accepted'
        call gs_solovev_value(contour, [0.0_dp, 0.0_dp, 1.0_dp], points, psi_s, axis, &
            status, message)
        print '(a,i0,2a)', '[V] zero source: status ', status, ' ', trim(message)
        if (status /= OP_INVALID_INPUT) error stop 'flux without axis accepted'
        call gs_solovev_value(contour, theta, points + 5, psi_s, axis, status, message)
        if (status /= OP_INVALID_INPUT) error stop 'point outside accepted'
        dcontour = 0; dcontour(1, 3) = 1; zero_p = 0
        call gs_solovev_jvp(contour, theta, points, dcontour, [0.0_dp, 0.0_dp, 0.0_dp], &
            zero_p, psi_s, axis, dpsi_s, daxis, status, message)
        print '(a,i0,2a)', '[V] contour tangent: status ', status, ' ', trim(message)
        if (status /= OP_DERIVATIVE_UNAVAILABLE) error stop 'contour tangent accepted'
    end subroutine check_errors

    subroutine expect(bad, code, what)
        real(dp), intent(in) :: bad(:, :)
        integer, intent(in) :: code
        character(*), intent(in) :: what
        call gs_solovev_value(bad, theta, points, psi_s, axis, status, message)
        print '(3a,i0,2a)', '[V] ', what, ': status ', status, ' ', trim(message)
        if (status /= code) error stop 'wrong status'
    end subroutine expect

    subroutine check_c_entry()
        ! The contract as a C caller sees it: pointers, ints and the message.
        integer(c_int64_t) :: ints(2)
        real(dp), target :: c_contour(2, nb), c_theta(3), c_points(2, ns)
        real(dp), target :: c_psi(ns), c_axis(4)
        type(c_ptr) :: inputs(3), outputs(2)
        character(kind=c_char) :: text(512), buffer(512)
        integer(c_size_t) :: required
        integer(c_int) :: code
        character(512) :: description
        integer :: n
        c_contour = contour; c_theta = theta; c_points = points
        inputs = [c_loc(c_contour), c_loc(c_theta), c_loc(c_points)]
        outputs = [c_loc(c_psi), c_loc(c_axis)]
        ints = [int(nb, c_int64_t), int(ns, c_int64_t)]
        code = milca_gs_solovev_fixed_value(ints, inputs, outputs, text, 512_c_size_t)
        if (code /= 0 .or. any(c_psi /= psi_s) .or. any(c_axis /= axis)) &
            error stop 'C value entry'
        ints(1) = 3
        code = milca_gs_solovev_fixed_value(ints, inputs, outputs, text, 512_c_size_t)
        n = index(transfer(text, repeat(' ', 512)), c_null_char) - 1
        print '(a,i0,2a)', '[V] C entry with nb=3: status ', code, ' ', &
            transfer(text(:n), repeat(' ', n))
        if (code /= OP_INVALID_INPUT .or. n < 1) error stop 'C entry nb=3'
        code = milca_gs_solovev_fixed_describe(buffer, 4_c_size_t, required)
        if (code == 0) error stop 'describe into a short buffer'
        code = milca_gs_solovev_fixed_describe(buffer, required, required)
        description = transfer(buffer(:required - 1), description(:required - 1))
        if (code /= 0 .or. index(description, 'fortad.op.v1') /= 1 .or. &
            index(description, 'fixed contour') == 0 .or. &
            index(description, 'out axis real64 4') == 0) error stop 'describe'
    end subroutine check_c_entry

    subroutine check_edge_axis()
        ! theta(t) = [-(1-t), -t, 1] moves the axis across the mesh. Bisect for
        ! the parameter where the discrete minimum leaves its cell, so that it
        ! sits on a node or edge: the fitted axis still has a derivative.
        real(dp) :: lo, hi, mid, perimeter, h
        integer :: cell_lo, cell, entity, stat, m
        perimeter = sum(norm2(contour - cshift(contour, 1, dim=2), dim=1))
        h = perimeter/nb
        call initialize_gs(state, contour, h*h/2, stat, element_order=2, curved=.true.)
        if (stat /= 0) error stop 'mesh'
        lo = 0; hi = 0
        call axis_cell(0.0_dp, cell_lo, entity)
        do m = 1, 32
            hi = real(m, dp)/32
            call axis_cell(hi, cell, entity)
            if (cell /= cell_lo) exit
            lo = hi
        end do
        if (cell == cell_lo) error stop 'axis never leaves its cell'
        do m = 1, 60
            mid = (lo + hi)/2
            call axis_cell(mid, cell, entity)
            if (entity /= 3) exit
            if (cell == cell_lo) then
                lo = mid
            else
                hi = mid
            end if
        end do
        print '(a,i0,a,f19.16)', '[V] discrete minimum on mesh entity ', entity, &
            ' at t=', mid
        if (entity == 3) error stop 'no node or edge minimum found'
        call gs_release(state)
        call check_smooth(contour, [-(1 - mid), -mid, 1.0_dp], points, 'edge')
    end subroutine check_edge_axis

    subroutine check_smooth(c, th, probe, what)
        ! JVP of the axis against central differences along theta = [1, -1, 0].
        real(dp), intent(in) :: c(:, :), th(3), probe(:, :)
        character(*), intent(in) :: what
        real(dp) :: dpsi_s(size(probe, 2)), daxis(4), plus(4), minus(4), s(size(probe, 2))
        real(dp) :: error(4), best(4), scale(4), dtheta(3), h
        integer :: m
        dtheta = [1.0_dp, -1.0_dp, 0.0_dp]
        call gs_solovev_jvp(c, th, probe, 0*c, dtheta, 0*probe, s, axis, dpsi_s, daxis, &
            status, message)
        print '(3a,i0,2a)', '[V] ', what, ' minimum, JVP status ', status, ' ', &
            trim(message)
        if (status /= OP_OK) error stop 'axis JVP across the mesh'
        scale = [norm2(daxis(1:2)), norm2(daxis(1:2)), abs(daxis(3:4))]
        best = huge(1.0_dp)
        do m = 3, 5
            h = 10.0_dp**(-m)
            call gs_solovev_value(c, th + h*dtheta, probe, s, plus, status, message)
            if (status /= OP_OK) error stop 'plus value (axis)'
            call gs_solovev_value(c, th - h*dtheta, probe, s, minus, status, message)
            if (status /= OP_OK) error stop 'minus value (axis)'
            error = abs((plus - minus)/(2*h) - daxis)/scale
            best = min(best, error)
        end do
        print '(3a,4es11.3)', '[V] ', what, &
            ' minimum, best central difference error R_a,Z_a,psi_a,q0: ', best
        if (any(best > 1.0e-6_dp)) error stop 'axis JVP against central differences'
    end subroutine check_smooth

    subroutine check_edge_point()
        ! A sample on a mesh vertex lies on cell edges, where psi has no
        ! gradient: code 4 for a point tangent and for the whole VJP.
        real(dp) :: moved(2, ns), dpoints(2, ns), zero_c(2, nb), dpsi_s(ns), daxis(4)
        real(dp) :: bc(2, nb), bt(3), bp(2, ns), perimeter, h
        integer :: stat, j
        perimeter = sum(norm2(contour - cshift(contour, 1, dim=2), dim=1))
        h = perimeter/nb
        call initialize_gs(state, contour, h*h/2, stat, element_order=2, curved=.true.)
        if (stat /= 0) error stop 'mesh'
        moved = points
        do j = 1, size(state%points, 2)
            if (.not. state%boundary(j) .and. any(state%triangles(1:3, :) == j)) exit
        end do
        moved(:, 1) = state%points(:, j)
        call gs_release(state)
        zero_c = 0; dpoints = 0; dpoints(1, 1) = 1
        call gs_solovev_jvp(contour, theta, moved, zero_c, [0.0_dp, 0.0_dp, 0.0_dp], &
            dpoints, psi_s, axis, dpsi_s, daxis, status, message)
        print '(a,i0,2a)', '[V] point on a vertex, point tangent: status ', status, &
            ' ', trim(message)
        if (status /= OP_DERIVATIVE_UNAVAILABLE) error stop 'edge point JVP'
        call gs_solovev_vjp(contour, theta, moved, psi_s, [0.0_dp, 0.0_dp, 0.0_dp, &
            1.0_dp], bc, bt, bp, status, message)
        if (status /= OP_DERIVATIVE_UNAVAILABLE) error stop 'edge point VJP'
        call gs_solovev_value(contour, theta, moved, psi_s, axis, status, message)
        if (status /= OP_OK) error stop 'edge point value'
    end subroutine check_edge_point

    subroutine check_node_axis()
        ! A coarse thin ellipse puts the discrete minimum on a mesh node. With
        ! 12 contour points the fit around the axis has too few nodes.
        integer, parameter :: n = 18
        real(dp) :: ellipse(2, n), h, t, x(2), psi_a, hessian(2, 2), probe(2, 1)
        real(dp) :: coarse(2, 12), sample(1)
        integer :: j, cell, entity, stat
        do j = 1, n
            ellipse(:, j) = [2 + cos(2*pi*(j - 1)/n), 0.1_dp*sin(2*pi*(j - 1)/n)]
        end do
        h = sum(norm2(ellipse - cshift(ellipse, 1, dim=2), dim=1))/n
        call initialize_gs(state, ellipse, h*h/2, stat, element_order=2, curved=.true.)
        if (stat /= 0) error stop 'ellipse mesh'
        entity = 0
        do j = 0, 150
            t = -5 + 0.1_dp*j
            state%psi = 0
            call solve_gs(state, 1.0_dp, -(1 - t), -t, stat)
            if (stat /= 0) cycle
            call gs_axis_candidate(state, x, psi_a, hessian, cell, stat, entity)
            if (stat == 0 .and. entity == 1) exit
        end do
        call gs_release(state)
        print '(a,i0,a,f6.2)', '[V] thin ellipse: axis on mesh entity ', entity, &
            ' at t=', t
        if (entity /= 1) error stop 'no node axis found'
        probe(:, 1) = [2.0_dp, 0.03_dp]
        call check_smooth(ellipse, [-(1 - t), -t, 1.0_dp], probe, 'node')
        do j = 1, 12
            coarse(:, j) = [2 + cos(2*pi*(j - 1)/12), 0.1_dp*sin(2*pi*(j - 1)/12)]
        end do
        call gs_solovev_value(coarse, [-(1 - t), -t, 1.0_dp], probe, sample, axis, &
            status, message)
        print '(a,i0,2a)', '[V] 12-point thin ellipse: status ', status, ' ', &
            trim(message)
        if (status /= OP_INVALID_INPUT .or. index(message, 'needs 30') == 0) &
            error stop 'coarse mesh status'
    end subroutine check_node_axis

    subroutine axis_cell(t, cell, entity)
        real(dp), intent(in) :: t
        integer, intent(out) :: cell, entity
        real(dp) :: x(2), psi_a, hessian(2, 2)
        integer :: stat
        state%psi = 0
        call solve_gs(state, 1.0_dp, -(1 - t), -t, stat)
        if (stat /= 0) error stop 'family solve'
        call gs_axis_candidate(state, x, psi_a, hessian, cell, stat, entity)
        if (stat /= 0) error stop 'family axis'
    end subroutine axis_cell
end program test_gs_solovev_operation
