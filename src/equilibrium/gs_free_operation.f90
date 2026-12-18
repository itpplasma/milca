module milca_gs_free_operation
    !! Free-boundary Grad--Shafranov equilibrium (FEM-BEM, milca_gs_free_boundary)
    !! as one operation with value, JVP and VJP behind the C contract
    !! fortad.op.v1, for JAX, PyTorch and Warp through the Python package fortad.
    !!
    !! ints nb nh nc nk nl nt nx ns ng nr order mode sign. Inputs, all in SI
    !! units with mu0 = 4 pi 1e-7: gamma_c(2,nb) the outer curve (CCW),
    !! chain(2,nh) the plasma-boundary mesh loop inside it, coils(5,nc) =
    !! [R, Z, dR, dZ, turns] (rectangle, or filament for dR = dZ = 0),
    !! incidence(nc,nk) coil-by-circuit, knots(nl+1) of s in [0, 1], targets(2,nt)
    !! limiter points (modes 1 and 2) or target points (mode 3), hints(2,1+nx)
    !! axis and X-point guesses, seed(4) = [R0, a, b, I] filament seed on an
    !! ellipse, segments(4,ng) = [o, e] gap segments, config(3) = [cut
    !! fraction, search radius, area factor (max cell area / (perimeter/nb)^2)],
    !! and the differentiable currents(nk) (A), pp(4,nl), ff(4,nl) (p' and FF'
    !! in ascending powers of s - knot), points(2,ns) and f_vac (vacuum R B_t,
    !! T m). Outputs: psi_s(ns),
    !! axis(3) = [R, Z, psi], xpoints(3,nx), bound(2) = [psi_b, Ip],
    !! lcfs(2,nr) on equal-angle rays from the axis, gaps(ng) the distance from
    !! o to the first psi = psi_b crossing towards e, errors(3) = [||F||/||b +
    !! C I||, chain distance / h, inf-sup beta] without derivative, figures(3)
    !! = [q95, beta_p, l_i] (milca_gs_free_figures): q95 the secant of
    !! q = (1/2 pi) d Phi_t/d psi over s in [0.94, 0.96], beta_p and l_i as in
    !! FreeGS (poloidalBeta, internalInductance2).
    !!
    !! The residual F(psi; I, lambda) = A psi - B(psi) lambda - C I is solved by
    !! Newton from the filament seed to 1e-12 and one more step, repeated after
    !! Picard steps where it stalls. The axis and the X points are the
    !! stationary points of the weighted L2 quartic fit of milca_gs_critical_fit
    !! (radius from the chain), so psi_a and psi_b are smooth in psi also where
    !! a critical point crosses a cell edge. In modes 1 and 2 the X points and
    !! the limiter points compete, and the one with the larger sign*psi sets
    !! psi_b (limited or diverted). Tangent and adjoint are the implicit-function
    !! rules J dpsi = C dI + B dlambda and J^T w = G_psi^T y_bar, with the
    !! Newton Jacobian J and its factor; no solver iteration is differentiated.
    !! Critical points move by dx = -K^-1 grad q[dpsi], crossings by dt =
    !! -(dpsi_h - dpsi_b)/(d.grad psi_h). Where the derivative does not exist
    !! or the Jacobian is inexact (ties of bounding candidates, a degenerate
    !! critical point, crossings on cell edges, edge sources on a separatrix
    !! or a fitted face, a limiter point on a vertex), the derivative calls
    !! return code 4 and name the event; the value is still returned by the
    !! value call. Version 2: the fitted critical points move every output by
    !! the discretisation error against version 1. Version 3 adds f_vac and
    !! figures. Each call builds and frees its own mesh, system and factor.
    use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_size_t, c_ptr, c_char, &
        c_f_pointer
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortfem_axisymmetric_gs_kernel, only: gs_mu0, gs_rect_coil_t
    use milca_grad_shafranov, only: gs_state_t, initialize_gs, gs_cell_data
    use milca_gs_coils, only: gs_circuit_set_t, gs_circuit_flux_vectors, gs_coil_filaments
    use milca_gs_coupling, only: gs_coupled_apply, GS_COUPLING_BEM_FAILED
    use milca_gs_profile_law, only: gs_profile_law_t, gs_law_sources
    use milca_gs_free_boundary, only: gs_fb_config_t, gs_fb_system_t, gs_fb_eval_t, &
        gs_fb_factor_t, gs_fb_history_t, gs_fb_setup, gs_fb_evaluate, gs_fb_newton, &
        gs_fb_factor, gs_fb_solve, gs_fb_release, gs_fb_locate, gs_fb_lcfs_levels, &
        gs_fb_law_loads, gs_fb_filament_seed, gs_fb_chain_movement, GS_FB_OK, &
        GS_FB_XPOINT, GS_FB_LIMITER, GS_FB_TARGET_MEAN, GS_FB_NO_AXIS, &
        GS_FB_NO_XPOINT, GS_FB_BAD_LCFS, GS_FB_SOURCE_FAILED, GS_FB_FACTOR_FAILED, &
        GS_FB_NOT_CONVERGED, GS_FB_LINE_SEARCH, GS_FB_UNSUPPORTED_DEVICE, &
        GS_FB_BAD_INPUT
    use milca_gs_majorant, only: gs_fb_inf_sup
    use milca_gs_critical_fit, only: gs_critical_fit_t, gs_fit_radius
    use milca_gs_free_figures, only: gs_free_figures_t, gs_free_figure_rows, &
        gs_free_band_flux
    use milca_gs_options, only: gs_options_error
    use milca_operation_contract, only: OP_OK, OP_INVALID_INPUT, OP_NOT_CONVERGED, &
        OP_SINGULAR, OP_DERIVATIVE_UNAVAILABLE, OP_INTERNAL, put_message, &
        put_description, contour_error, inside_polygon, segments_meet
    implicit none
    private
    public :: gs_free_input_t, gs_free_output_t, gs_free_tangent_t
    public :: gs_free_value, gs_free_jvp, gs_free_vjp
    public :: milca_gs_free_value, milca_gs_free_jvp, milca_gs_free_vjp
    public :: milca_gs_free_describe, gs_free_q_profile
    character(*), parameter :: name = 'milca_gs_free'
    integer, parameter, public :: GS_FREE_NO_INTERFACE = 1, GS_FREE_NO_RESPONSE = 2, &
        GS_FREE_NO_LEIBNIZ = 3
    integer, parameter :: max_boundary = 4096
    integer, parameter :: n_ints = 13

    ! Event margins (test_gs_free_operation measures the floors and shows a
    ! case on each side). Barycentric distances are relative to the cell.
    !> A sample point or crossing this close to a cell edge: grad psi_h jumps.
    real(dp), parameter, public :: margin_edge = 1.0e-9_dp
    !> Two bounding candidates within this fraction of |psi_a - psi_b|.
    real(dp), parameter, public :: margin_tie = 1.0e-9_dp
    !> |det H| / (|H|_F^2 / 2) of a critical point below this: degenerate.
    real(dp), parameter, public :: margin_degenerate = 1.0e-6_dp
    !> |d . grad psi_h| t / |psi_a - psi_b| below this: the ray grazes the
    !! level or passes through the saddle.
    real(dp), parameter, public :: margin_slope = 1.0e-6_dp

    type :: gs_free_input_t
        integer :: order = 2, mode = GS_FB_XPOINT, sign = 1, nr = 0
        real(dp), allocatable :: gamma_c(:, :), chain(:, :), coils(:, :)
        real(dp), allocatable :: incidence(:, :), knots(:), targets(:, :), hints(:, :)
        real(dp), allocatable :: seed(:), segments(:, :), config(:)
        real(dp), allocatable :: currents(:), pp(:, :), ff(:, :), points(:, :)
        real(dp) :: f_vac = 1
    end type gs_free_input_t

    type :: gs_free_output_t
        real(dp), allocatable :: psi_s(:), axis(:), xpoints(:, :), bound(:)
        real(dp), allocatable :: lcfs(:, :), gaps(:), errors(:), figures(:)
    end type gs_free_output_t

    !> Tangents or cotangents of the differentiable inputs.
    type :: gs_free_tangent_t
        real(dp), allocatable :: currents(:), pp(:, :), ff(:, :), points(:, :)
        real(dp) :: f_vac = 0
    end type gs_free_tangent_t

    ! First crossing of psi_h = psi_b along x = o + t d, |d| = 1.
    type :: crossing_t
        integer :: cell = 0
        real(dp) :: x(2) = 0, t = 0, d(2) = 0, slope = 0, gradient(2) = 0
        real(dp) :: shape(10) = 0
        logical :: event = .false.
    end type crossing_t

    type :: solved_t
        type(gs_state_t) :: state
        type(gs_fb_system_t) :: sys
        type(gs_fb_eval_t) :: ev
        type(gs_circuit_set_t) :: set
        real(dp), allocatable :: psi(:)
        type(gs_critical_fit_t) :: axis
        type(gs_critical_fit_t), allocatable :: xpoint(:)
        logical, allocatable :: xpoint_event(:)
        integer :: bounding = 0 !< the X-point column that sets the X-point level
        integer, allocatable :: point_cell(:)
        real(dp), allocatable :: point_shape(:, :), point_gradient(:, :)
        logical, allocatable :: point_event(:)
        type(crossing_t), allocatable :: ray(:), gap(:)
        real(dp) :: errors(3) = 0, sigma = 1, span = 1
        type(gs_free_figures_t) :: figures
        integer :: ndof = 0
        !> First event that removes every derivative, empty if none.
        character(256) :: event = ''
        character(256) :: local_event = ''
    end type solved_t

contains

    subroutine gs_free_value(input, output, status, message)
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_output_t), intent(out) :: output
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(solved_t) :: s
        call allocate_outputs(input, output)
        call solve(input, s, status, message)
        if (status == OP_OK) call fill_outputs(input, s, output)
    end subroutine gs_free_value

    subroutine gs_free_jvp(input, tangent, output, doutput, status, message, control)
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_tangent_t), intent(in) :: tangent
        type(gs_free_output_t), intent(out) :: output, doutput
        integer, intent(out) :: status
        character(*), intent(out) :: message
        !> Negative controls of the tests: GS_FREE_NO_INTERFACE drops the
        !! moving-boundary term from J, GS_FREE_NO_RESPONSE the whole plasma
        !! response (J = A), GS_FREE_NO_LEIBNIZ the moving-boundary terms of
        !! q95, beta_p and l_i.
        integer, intent(in), optional :: control
        type(solved_t) :: s
        type(gs_fb_factor_t) :: fac
        real(dp), allocatable :: rhs(:), dpsi(:), loads(:, :), integrals(:), dlaw(:)
        real(dp) :: dx_a(2), dt, ip_term
        logical :: moving
        integer :: j, k
        call allocate_outputs(input, output)
        call allocate_outputs(input, doutput)
        doutput%errors = 0
        call solve(input, s, status, message)
        if (status /= OP_OK) return
        call fill_outputs(input, s, output)
        moving = any(tangent%currents /= 0) .or. any(tangent%pp /= 0) .or. &
            any(tangent%ff /= 0) .or. tangent%f_vac /= 0
        status = OP_DERIVATIVE_UNAVAILABLE
        if (len_trim(s%event) > 0 .and. (moving .or. any(tangent%points /= 0))) then
            message = s%event
            return
        end if
        do k = 1, size(input%points, 2)
            if (s%point_event(k) .and. any(tangent%points(:, k) /= 0)) then
                write (message, '(a,i0,a)') name//': point ', k, &
                    ' lies on a cell edge, where grad psi_h jumps'
                return
            end if
        end do
        if (moving .and. len_trim(s%local_event) > 0) then
            message = s%local_event
            return
        end if
        ! J dpsi = C dI + B dlambda, with B from one load per nonzero coefficient.
        dlaw = [reshape(tangent%pp, [size(tangent%pp)]), &
            reshape(tangent%ff, [size(tangent%ff)])]
        allocate (rhs(s%sys%n), dpsi(s%sys%n))
        rhs = matmul(s%sys%coil_load, tangent%currents)
        call basis_loads(input, s, dlaw /= 0, loads, integrals, status, message)
        if (status /= OP_OK) return
        rhs = rhs + matmul(loads, dlaw)
        ip_term = dot_product(integrals, dlaw)
        if (present(control)) then
            if (control == GS_FREE_NO_LEIBNIZ) then
                call figures(input, s, 1.0e-12_dp, status, message, leibniz=.false.)
                if (status /= OP_OK) return
            else
                call drop_response(s, control)
            end if
        end if
        call factor(s, fac, status, message)
        if (status /= OP_OK) return
        call gs_fb_solve(s%sys, s%ev, fac, rhs, dpsi, status)
        call gs_fb_release(fac)
        if (status /= GS_FB_OK) then
            call map_factor_status(status, message)
            return
        end if
        do k = 1, size(input%points, 2)
            doutput%psi_s(k) = dot_product(s%point_shape(:s%ndof, k), &
                cell_values(s, s%point_cell(k), dpsi)) &
                + dot_product(s%point_gradient(:, k), tangent%points(:, k))
        end do
        dx_a = critical_tangent(s%axis, dpsi)
        doutput%axis = [dx_a, dot_product(s%ev%ga, dpsi)]
        do j = 1, size(s%xpoint)
            doutput%xpoints(:, j) = [critical_tangent(s%xpoint(j), dpsi), &
                dot_product(s%xpoint(j)%dpsi, dpsi(s%xpoint(j)%fit%nodes))]
        end do
        doutput%bound = [dot_product(s%ev%gb, dpsi), &
            (ip_term + sum(plasma_response(s, dpsi, .false.)))/gs_mu0]
        do j = 1, size(s%ray)
            associate (r => s%ray(j))
                dt = -(dot_product(r%shape(:s%ndof), cell_values(s, r%cell, dpsi)) &
                    + dot_product(r%gradient, dx_a) - dot_product(s%ev%gb, dpsi))/r%slope
                doutput%lcfs(:, j) = dx_a + dt*r%d
            end associate
        end do
        do j = 1, size(s%gap)
            associate (r => s%gap(j))
                doutput%gaps(j) = -(dot_product(r%shape(:s%ndof), &
                    cell_values(s, r%cell, dpsi)) - dot_product(s%ev%gb, dpsi))/r%slope
            end associate
        end do
        doutput%figures = matmul(dpsi, s%figures%a) + matmul(dlaw, s%figures%b) &
            + s%figures%c*tangent%f_vac + s%figures%current*doutput%bound(2)
        status = OP_OK
    end subroutine gs_free_jvp

    subroutine gs_free_vjp(input, bar, bar_input, status, message)
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_output_t), intent(in) :: bar
        type(gs_free_tangent_t), intent(out) :: bar_input
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(solved_t) :: s
        type(gs_fb_factor_t) :: fac
        real(dp), allocatable :: r(:), w(:), loads(:, :), integrals(:), blaw(:)
        real(dp) :: bx_a(2), c, bar_ip
        integer :: j, k, nl
        logical :: any_bar
        nl = size(input%pp, 2)
        allocate (bar_input%currents(size(input%currents)), bar_input%pp(4, nl), &
            bar_input%ff(4, nl), bar_input%points(2, size(input%points, 2)))
        bar_input%currents = 0; bar_input%pp = 0; bar_input%ff = 0
        bar_input%points = 0; bar_input%f_vac = 0
        status = OP_DERIVATIVE_UNAVAILABLE
        if (any(bar%errors /= 0)) then
            message = name//': errors is a fixed output and has no derivative'
            return
        end if
        call solve(input, s, status, message)
        if (status /= OP_OK) return
        any_bar = any(bar%psi_s /= 0) .or. any(bar%axis /= 0) .or. &
            any(bar%xpoints /= 0) .or. any(bar%bound /= 0) .or. any(bar%lcfs /= 0) &
            .or. any(bar%gaps /= 0) .or. any(bar%figures /= 0)
        status = OP_DERIVATIVE_UNAVAILABLE
        if (len_trim(s%event) > 0 .and. any_bar) then
            message = s%event
            return
        end if
        do k = 1, size(input%points, 2)
            if (s%point_event(k) .and. bar%psi_s(k) /= 0) then
                write (message, '(a,i0,a)') name//': point ', k, &
                    ' lies on a cell edge, where grad psi_h jumps'
                return
            end if
        end do
        if (local_event_hit(s, bar)) then
            message = s%local_event
            return
        end if
        ! r = G_psi^T y_bar, and the axis position collects the ray terms.
        allocate (r(s%sys%n))
        r = 0
        do k = 1, size(input%points, 2)
            call scatter(s, s%point_cell(k), bar%psi_s(k)*s%point_shape(:s%ndof, k), r)
            bar_input%points(:, k) = s%point_gradient(:, k)*bar%psi_s(k)
        end do
        r = r + bar%axis(3)*s%ev%ga + bar%bound(1)*s%ev%gb
        bx_a = bar%axis(1:2)
        do j = 1, size(s%ray)
            associate (ray => s%ray(j))
                c = -dot_product(ray%d, bar%lcfs(:, j))/ray%slope
                bx_a = bx_a + bar%lcfs(:, j) + c*ray%gradient
                call scatter(s, ray%cell, c*ray%shape(:s%ndof), r)
                r = r - c*s%ev%gb
            end associate
        end do
        call critical_adjoint(s%axis, bx_a, r)
        do j = 1, size(s%xpoint)
            associate (x => s%xpoint(j))
                r(x%fit%nodes) = r(x%fit%nodes) + bar%xpoints(3, j)*x%dpsi
                call critical_adjoint(x, bar%xpoints(1:2, j), r)
            end associate
        end do
        do j = 1, size(s%gap)
            associate (gap => s%gap(j))
                c = -bar%gaps(j)/gap%slope
                call scatter(s, gap%cell, c*gap%shape(:s%ndof), r)
                r = r - c*s%ev%gb
            end associate
        end do
        ! The figures; l_i also through I_p.
        r = r + matmul(s%figures%a, bar%figures)
        bar_ip = bar%bound(2) + dot_product(s%figures%current, bar%figures)
        allocate (w(s%sys%n))
        w = 1
        r = r + bar_ip/gs_mu0*plasma_response(s, w, .true.)
        call factor(s, fac, status, message)
        if (status /= OP_OK) return
        call gs_fb_solve(s%sys, s%ev, fac, r, w, status, transpose=.true.)
        call gs_fb_release(fac)
        if (status /= GS_FB_OK) then
            call map_factor_status(status, message)
            return
        end if
        bar_input%currents = matmul(w, s%sys%coil_load)
        allocate (blaw(8*nl))
        blaw = 1
        call basis_loads(input, s, blaw /= 0, loads, integrals, status, message)
        if (status /= OP_OK) return
        blaw = matmul(w, loads) + bar_ip/gs_mu0*integrals + matmul(s%figures%b, bar%figures)
        bar_input%f_vac = dot_product(s%figures%c, bar%figures)
        bar_input%pp = reshape(blaw(:4*nl), [4, nl])
        bar_input%ff = reshape(blaw(4*nl + 1:), [4, nl])
        status = OP_OK
    end subroutine gs_free_vjp

    subroutine gs_free_q_profile(input, bands, q_band, q_point, status, message)
        !! For each band [bands(1, k), bands(2, k)] of normalised flux, the band
        !! q of the solution as in q95 and the pointwise q = (1/2 pi) d Phi/d psi
        !! at the band centre from the contour integral oint F/(R |grad psi|) dl.
        type(gs_free_input_t), intent(in) :: input
        real(dp), intent(in) :: bands(:, :)
        real(dp), intent(out) :: q_band(:), q_point(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(solved_t) :: s
        real(dp), allocatable :: a(:), b(:)
        real(dp) :: flux(2), c, slope, delta, centre
        integer :: k, j
        call solve(input, s, status, message)
        if (status /= OP_OK) return
        delta = s%ev%psi_axis - s%ev%psi_bound
        do k = 1, size(bands, 2)
            do j = 1, 2
                call gs_free_band_flux(s%state, s%sys%law, s%psi, s%ev%plasma_cell, &
                    s%ev%psi_axis, s%ev%psi_bound, s%sigma, s%ev%ga, s%ev%gb, &
                    input%f_vac, bands(j, k), 1.0e-12_dp, flux(j), a, b, c, status)
                if (status /= 0) exit
            end do
            if (status == 0) call gs_free_band_flux(s%state, s%sys%law, s%psi, &
                s%ev%plasma_cell, s%ev%psi_axis, s%ev%psi_bound, s%sigma, s%ev%ga, &
                s%ev%gb, input%f_vac, sum(bands(:, k))/2, 1.0e-12_dp, centre, a, b, c, &
                status, slope)
            if (status /= 0) then
                status = OP_INTERNAL
                message = name//': band flux failed'
                return
            end if
            q_band(k) = (flux(2) - flux(1))/(2*acos(-1.0_dp)*(-delta) &
                *(bands(2, k) - bands(1, k)))
            q_point(k) = slope/(2*acos(-1.0_dp))
        end do
        status = OP_OK
    end subroutine gs_free_q_profile

    logical function local_event_hit(s, bar) result(hit)
        ! A local event touches an output with a nonzero cotangent.
        type(solved_t), intent(in) :: s
        type(gs_free_output_t), intent(in) :: bar
        integer :: j
        hit = .false.
        do j = 1, size(s%xpoint_event)
            if (s%xpoint_event(j) .and. any(bar%xpoints(:, j) /= 0)) hit = .true.
        end do
        do j = 1, size(s%ray)
            if (s%ray(j)%event .and. any(bar%lcfs(:, j) /= 0)) hit = .true.
        end do
        do j = 1, size(s%gap)
            if (s%gap(j)%event .and. bar%gaps(j) /= 0) hit = .true.
        end do
    end function local_event_hit

    ! ------------------------------------------------------------------
    ! The solve and its derived quantities.
    ! ------------------------------------------------------------------

    subroutine solve(input, s, status, message)
        ! The cut-cell quadrature at 1e-12 can exhaust its panel budget in a
        ! cell of a fine mesh; such a call is repeated at 1e-11.
        type(gs_free_input_t), intent(in) :: input
        type(solved_t), intent(inout) :: s
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(solved_t) :: fresh
        call solve_at(input, 1.0e-12_dp, s, status, message)
        if (status /= OP_INTERNAL .or. index(message, 'quadrature') == 0) return
        s = fresh
        call solve_at(input, 1.0e-11_dp, s, status, message)
    end subroutine solve

    subroutine solve_at(input, tolerance, s, status, message)
        type(gs_free_input_t), intent(in) :: input
        real(dp), intent(in) :: tolerance
        type(solved_t), intent(inout) :: s
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(gs_profile_law_t) :: law
        type(gs_fb_config_t) :: cfg
        type(gs_fb_history_t) :: history
        type(gs_fb_factor_t) :: fac
        real(dp), allocatable :: vac(:, :), step(:), scale_load(:), seed_psi(:)
        integer, parameter :: picard(3) = [0, 2, 1]
        integer :: attempt, first
        type(gs_fb_history_t) :: trial
        real(dp) :: h, perimeter, beta
        integer :: stat, iterations, nx
        message = ''
        status = OP_INVALID_INPUT
        call check_inputs(input, message)
        if (len_trim(message) > 0) return
        if (len(gs_options_error()) > 0) then
            message = name//': '//gs_options_error()
            return
        end if
        nx = size(input%hints, 2) - 1
        perimeter = sum(norm2(input%gamma_c - cshift(input%gamma_c, 1, dim=2), dim=1))
        h = perimeter/size(input%gamma_c, 2)
        call initialize_gs(s%state, input%gamma_c, input%config(3)*h*h, stat, &
            element_order=input%order, curved=.true., interior_chain=input%chain)
        if (stat /= 0) then
            message = name//': gamma_c and chain cannot be meshed with curved cells'
            return
        end if
        s%ndof = size(s%state%triangles, 1)
        s%sigma = real(input%sign, dp)
        call build_coils(input, s%set)
        law%knots = input%knots
        law%pp = input%pp
        law%ff = input%ff
        law%normalized = .true.
        law%f_edge = 1
        law%p_edge = 0
        law%axis = -s%sigma
        ! Modes 1 and 2 with X points and limiter points: the one that bounds
        ! the plasma sets psi_b (limited or diverted).
        cfg%mode = input%mode
        if (input%mode == GS_FB_LIMITER .and. nx >= 1) cfg%mode = GS_FB_XPOINT
        cfg%select_bound = input%mode /= GS_FB_TARGET_MEAN .and. nx >= 1 .and. &
            size(input%targets, 2) >= 1
        cfg%axis_sign = input%sign
        cfg%axis_guess = input%hints(:, 1)
        if (nx >= 1) cfg%xpoint_guess = input%hints(:, 2)
        if (nx == 2) cfg%xpoint_guess2 = input%hints(:, 3)
        cfg%two_xpoints = cfg%mode == GS_FB_XPOINT .and. nx == 2
        cfg%cut_fraction = input%config(1)
        cfg%search_radius = input%config(2)
        cfg%points = input%targets
        ! Smooth axis and X points: the weighted L2 quartic fit over a disk
        ! whose radius follows from the chain (milca_gs_critical_fit).
        cfg%fit_radius = gs_fit_radius(input%chain)
        cfg%quadrature_tolerance = tolerance
        cfg%jacobian_tolerance = tolerance
        cfg%tolerance = 1.0e-12_dp
        cfg%max_iterations = 40
        call gs_fb_setup(s%state, s%sys, law, cfg, s%set, stat)
        if (stat /= GS_FB_OK) then
            if (stat == GS_FB_UNSUPPORTED_DEVICE) then
                status = OP_INTERNAL
                message = name//': the free-boundary solver runs on the CPU only'
            else if (stat == GS_FB_BAD_INPUT + 100*GS_COUPLING_BEM_FAILED) then
                status = OP_INTERNAL
                message = name//': the boundary-element coupling on gamma_c failed'
            else
                message = name//': the free-boundary setup rejected the inputs'
            end if
            return
        end if
        ! Seed: coil flux plus the filament flux of the plasma estimate.
        allocate (vac(size(s%state%points, 2), size(input%currents)))
        call gs_circuit_flux_vectors(s%set, s%state%points(1, :), s%state%points(2, :), &
            vac)
        s%state%psi = matmul(vac, input%currents)
        call gs_fb_filament_seed(s%state%points, input%seed(1:3), input%seed(4), &
            s%state%psi)
        ! Newton from the seed. Where it stalls, the first step has overshot
        ! along a nearly singular direction of J; Newton is then repeated after
        ! two Picard steps, and after one, which remove that direction from
        ! the seed (milca_gs_free_boundary, picard_steps).
        seed_psi = s%state%psi
        do attempt = 1, size(picard)
            ! Each attempt starts from the seed and the hints: Newton moves the
            ! search hints with its iterates, and a stalled attempt leaves them
            ! on its own branch.
            s%state%psi = seed_psi
            s%sys%axis_hint = cfg%axis_guess
            s%sys%xpoint_hint = cfg%xpoint_guess
            s%sys%cfg%picard_steps = picard(attempt)
            call gs_fb_newton(s%state, s%sys, input%currents, stat, trial)
            ! On fine meshes rounding stalls the line search just above the
            ! tolerance; the final step and the residual check below decide.
            if (stat == GS_FB_LINE_SEARCH .and. allocated(trial%residual)) then
                if (trial%residual(trial%iterations) <= 100*cfg%tolerance) &
                    stat = GS_FB_OK
            end if
            ! The first attempt's failure is the one reported.
            if (attempt == 1 .or. stat == GS_FB_OK) then
                history = trial
                first = stat
            end if
            if (stat == GS_FB_OK) exit
            if (attempt == 1 .and. stat /= GS_FB_NOT_CONVERGED .and. &
                stat /= GS_FB_LINE_SEARCH) exit
        end do
        stat = first
        if (stat /= GS_FB_OK) then
            call map_newton_status(stat, history, status, message)
            return
        end if
        status = OP_NOT_CONVERGED
        if (history%axis_drift > cfg%search_radius .or. &
            history%xpoint_drift > cfg%search_radius) then
            write (message, '(a,es9.2,a,es9.2,a)') name//': branch jump, the axis or '// &
                'X point moved ', max(history%axis_drift, history%xpoint_drift), &
                ' m from its hint, more than the search radius ', cfg%search_radius, &
                '; give hints and seed on the wanted branch'
            return
        end if
        ! One more Newton step, so the state is converged to rounding.
        s%psi = s%state%psi
        call gs_fb_evaluate(s%state, s%sys, s%psi, input%currents, s%ev, stat)
        if (stat == GS_FB_OK) call gs_fb_factor(s%state, s%sys, s%ev, fac, stat)
        if (stat == GS_FB_OK) then
            allocate (step(s%sys%n))
            call gs_fb_solve(s%sys, s%ev, fac, -s%ev%residual, step, stat)
        end if
        call gs_fb_release(fac)
        if (stat == GS_FB_OK) then
            s%psi = s%psi + step
            call gs_fb_evaluate(s%state, s%sys, s%psi, input%currents, s%ev, stat)
        end if
        if (stat /= GS_FB_OK) then
            status = OP_NOT_CONVERGED
            message = name//': the final Newton step failed'
            if (stat == GS_FB_FACTOR_FAILED) then
                status = OP_SINGULAR
                message = name//': the Jacobian is singular at the solution'
            else if (stat == GS_FB_SOURCE_FAILED) then
                status = OP_INTERNAL
                message = name//': the cut-cell quadrature of the plasma source failed'
            end if
            return
        end if
        s%state%psi = s%psi
        scale_load = s%ev%source + matmul(s%sys%coil_load, input%currents)
        s%errors(1) = norm2(s%ev%residual)/max(norm2(scale_load), tiny(1.0_dp))
        if (.not. s%errors(1) <= 1.0e-10_dp) then
            status = OP_NOT_CONVERGED
            write (message, '(a,es9.2)') name//': the final residual ||F||/scale is ', &
                s%errors(1)
            return
        end if
        if (norm2(s%ev%axis - cfg%axis_guess) > cfg%search_radius) then
            status = OP_NOT_CONVERGED
            message = name//': branch jump, the axis left the search radius of its hint'
            return
        end if
        s%span = abs(s%ev%psi_axis - s%ev%psi_bound)
        s%errors(2) = gs_fb_chain_movement(s%state, s%psi, s%ev%psi_bound, input%chain)
        call gs_fb_inf_sup(s%state, s%sys, s%ev, beta, iterations, stat, &
            max_iterations=60)
        s%errors(3) = merge(beta, 0.0_dp, stat == 0)
        call critical_points(input, s, status, message)
        if (status /= OP_OK) return
        call jacobian_events(s)
        call sample_points(input, s, status, message)
        if (status /= OP_OK) return
        call crossings(input, s, status, message)
        if (status /= OP_OK) return
        call figures(input, s, tolerance, status, message)
    end subroutine solve_at

    subroutine figures(input, s, tolerance, status, message, leibniz)
        ! q95, beta_p, l_i and their rows (milca_gs_free_figures).
        type(gs_free_input_t), intent(in) :: input
        type(solved_t), intent(inout) :: s
        real(dp), intent(in) :: tolerance
        integer, intent(out) :: status
        character(*), intent(out) :: message
        logical, intent(in), optional :: leibniz
        real(dp), allocatable :: r_row(:)
        allocate (r_row(s%sys%n))
        r_row = 0
        r_row(s%axis%fit%nodes) = s%axis%dx(1, :)
        call gs_free_figure_rows(s%state, s%sys%law, s%psi, s%ev%plasma_cell, &
            s%ev%psi_axis, s%ev%psi_bound, s%sigma, s%ev%ga, s%ev%gb, input%f_vac, &
            s%axis%x(1), r_row, s%ev%plasma_current, tolerance, s%figures, status, &
            leibniz)
        if (status == 0) then
            status = OP_OK
            return
        end if
        status = OP_INTERNAL
        message = name//': q95, beta_p or l_i failed (quadrature, contour or F^2 <= 0)'
    end subroutine figures

    subroutine map_newton_status(stat, history, status, message)
        integer, intent(in) :: stat
        type(gs_fb_history_t), intent(in) :: history
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp) :: residual
        residual = 0
        if (allocated(history%residual)) residual = history%residual(history%iterations)
        select case (stat)
        case (GS_FB_NO_AXIS, GS_FB_NO_XPOINT, GS_FB_BAD_LCFS)
            ! Newton reports these only for the seed; a failed trial step
            ! ends in the line search.
            status = OP_INVALID_INPUT
            if (stat == GS_FB_NO_AXIS) then
                message = name//': no axis in the search radius of its hint at the seed'
            else if (stat == GS_FB_NO_XPOINT) then
                message = name//': no X point in the search radius of its hint at '// &
                    'the seed'
            else
                message = name//': no plasma boundary at the seed (limiter or '// &
                    'target point outside the mesh, or psi_a not beyond psi_b)'
            end if
        case (GS_FB_NOT_CONVERGED, GS_FB_LINE_SEARCH)
            status = OP_NOT_CONVERGED
            write (message, '(a,i0,a,es9.2)') name//': Newton stopped after ', &
                history%iterations, ' iterations at ||F||/scale = ', residual
            if (stat == GS_FB_LINE_SEARCH) message = trim(message)//' (line search)'
        case (GS_FB_FACTOR_FAILED)
            status = OP_SINGULAR
            message = name//': the Newton Jacobian is singular'
        case (GS_FB_SOURCE_FAILED)
            status = OP_INTERNAL
            message = name//': the cut-cell quadrature of the plasma source failed'
        case default
            status = OP_INTERNAL
            write (message, '(a,i0)') name//': free-boundary solver status ', stat
        end select
    end subroutine map_newton_status

    subroutine map_factor_status(stat, message)
        integer, intent(inout) :: stat
        character(*), intent(out) :: message
        if (stat == GS_FB_FACTOR_FAILED) then
            stat = OP_SINGULAR
            message = name//': J or its rank-two Schur block is singular (fold, '// &
                'pitchfork or marginal vertical mode)'
        else
            stat = OP_INTERNAL
            message = name//': the tangent or adjoint solve failed'
        end if
    end subroutine map_factor_status

    subroutine factor(s, fac, status, message)
        type(solved_t), intent(inout) :: s
        type(gs_fb_factor_t), intent(inout) :: fac
        integer, intent(out) :: status
        character(*), intent(out) :: message
        call gs_fb_factor(s%state, s%sys, s%ev, fac, status)
        if (status == GS_FB_OK) return
        call map_factor_status(status, message)
    end subroutine factor

    subroutine drop_response(s, control)
        ! J without the interface term or without any plasma response.
        type(solved_t), intent(inout) :: s
        integer, intent(in) :: control
        integer :: e, i
        if (control == GS_FREE_NO_RESPONSE) then
            s%ev%mass = 0
            s%ev%ua = 0
        else if (control == GS_FREE_NO_INTERFACE) then
            s%ev%mass = s%ev%mass - s%ev%interface_mass
        else
            return
        end if
        s%ev%ub = -s%ev%ua
        do e = 1, size(s%state%triangles, 2)
            do i = 1, s%ndof
                s%ev%ub(s%state%triangles(i, e)) = s%ev%ub(s%state%triangles(i, e)) &
                    - sum(s%ev%mass(i, :, e))
            end do
        end do
    end subroutine drop_response

    subroutine build_coils(input, set)
        type(gs_free_input_t), intent(in) :: input
        type(gs_circuit_set_t), intent(out) :: set
        integer :: c, nk
        nk = size(input%incidence, 2)
        allocate (set%coils(size(input%coils, 2)), set%incidence(size(input%coils, 2), nk), &
            set%i_min(nk), set%i_max(nk), set%circuit_names(nk))
        set%incidence = input%incidence
        set%i_min = -huge(1.0_dp)
        set%i_max = huge(1.0_dp)
        set%circuit_names = ''
        do c = 1, size(input%coils, 2)
            associate (k => input%coils(:, c))
                if (k(3) == 0 .and. k(4) == 0) then
                    set%coils(c)%kind = gs_coil_filaments
                    set%coils(c)%fil_r = [k(1)]
                    set%coils(c)%fil_z = [k(2)]
                    set%coils(c)%fil_turns = [k(5)]
                else
                    set%coils(c)%rect = gs_rect_coil_t(k(1), k(2), k(3), k(4), k(5))
                end if
            end associate
        end do
    end subroutine build_coils

    subroutine critical_points(input, s, status, message)
        ! Axis and X points with their response rows, and the events of the
        ! bounding candidates: a tie between two X points, between two limiter
        ! points or between the X-point level and a limiter point (the
        ! limited/diverted switch), a degenerate critical point, and a bounding
        ! limiter point on a mesh vertex.
        type(gs_free_input_t), intent(in) :: input
        type(solved_t), intent(inout) :: s
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(gs_fb_config_t) :: cfg
        real(dp), allocatable :: ga(:), gb(:)
        real(dp) :: psi_a, psi_x, axis(2), xpoint(2), value, best, second, xi(2), b(3)
        real(dp) :: level_x
        integer :: j, nx, cell, xcell, stat, best_target
        logical :: found
        status = OP_INVALID_INPUT
        nx = size(input%hints, 2) - 1
        s%axis = s%ev%axis_fit
        if (degenerate(s%axis%hessian) .or. s%sigma*(s%axis%hessian(1) &
            + s%axis%hessian(3)) >= 0) call fire(s%event, 'the axis Hessian is degenerate')
        allocate (s%xpoint(nx), s%xpoint_event(nx))
        s%xpoint_event = .false.
        cfg = s%sys%cfg
        cfg%mode = GS_FB_XPOINT
        cfg%two_xpoints = .false.
        cfg%select_bound = .false.
        cfg%cut_fraction = 1
        do j = 1, nx
            cfg%xpoint_guess = input%hints(:, 1 + j)
            call gs_fb_lcfs_levels(s%state, s%psi, cfg, s%ev%axis, cfg%xpoint_guess, &
                psi_a, psi_x, axis, xpoint, cell, ga, gb, stat, xcell, &
                saddle_fit=s%xpoint(j))
            if (stat /= GS_FB_OK .or. xcell == 0) then
                write (message, '(a,i0)') name//': no X point near hint ', j
                return
            end if
            s%xpoint_event(j) = degenerate(s%xpoint(j)%hessian)
        end do
        s%bounding = 0
        if (s%sys%cfg%mode == GS_FB_XPOINT) then
            ! The X point of the larger sigma*psi sets the X-point level; the
            ! solver's own fit of it enters J.
            s%bounding = 1
            do j = 2, nx
                if (s%sigma*s%xpoint(j)%psi > s%sigma*s%xpoint(s%bounding)%psi) &
                    s%bounding = j
            end do
            s%xpoint(s%bounding) = s%ev%saddle_fit
            if (s%xpoint_event(s%bounding) .and. s%ev%bound_kind == GS_FB_XPOINT) &
                call fire(s%event, 'the bounding X point is degenerate')
            if (s%ev%bound_kind == GS_FB_XPOINT) s%xpoint_event(s%bounding) = .false.
            if (nx == 2 .and. s%ev%bound_kind == GS_FB_XPOINT) then
                if (abs(s%xpoint(1)%psi - s%xpoint(2)%psi) < margin_tie*s%span) &
                    call fire(s%event, 'the two X points bound the plasma together')
            end if
        end if
        if (s%sys%cfg%mode == GS_FB_LIMITER .or. s%sys%cfg%select_bound) then
            ! The limiter that bounds against the others and against the
            ! X-point level.
            best = -huge(1.0_dp)
            second = -huge(1.0_dp)
            best_target = 0
            do j = 1, size(input%targets, 2)
                value = s%sigma*flux_at(s, input%targets(:, j))
                if (value > best) then
                    second = best
                    best = value
                    best_target = j
                else
                    second = max(second, value)
                end if
            end do
            if (s%sys%cfg%select_bound) then
                level_x = s%ev%psi_axis + s%sys%cfg%cut_fraction &
                    *(s%xpoint(s%bounding)%psi - s%ev%psi_axis)
                if (abs(best - s%sigma*level_x) < margin_tie*s%span) call fire(s%event, &
                    'a limiter point touches the X-point level (limited/diverted switch)')
            end if
            if (s%ev%bound_kind == GS_FB_LIMITER) then
                if (best - second < margin_tie*s%span) call fire(s%event, &
                    'two limiter points bound the plasma together')
                ! The boundary passes through the limiter point; at a mesh vertex
                ! its cut-cell terms depend on the rounding of psi - psi_b there
                ! (#742).
                call gs_fb_locate(s%state, input%targets(1, best_target), &
                    input%targets(2, best_target), cell, xi, found, hint=s%ev%bound_cell)
                if (found) then
                    b = [1 - sum(xi), xi]
                    if (sum(b) - maxval(b) < margin_edge) call fire(s%event, &
                        'the limiter point is a mesh vertex')
                end if
            end if
        end if
        if (any(s%xpoint_event)) call fire(s%local_event, 'an X point is degenerate')
        status = OP_OK
    end subroutine critical_points

    subroutine jacobian_events(s)
        ! Unless the source vanishes at s = 1, the moving-cut term of J is
        ! unbounded on a separatrix (#733) and one-sided when a cell face lies
        ! on the boundary (#734).
        type(solved_t), intent(inout) :: s
        type(gs_profile_law_t) :: law
        real(dp) :: pp_edge, ff_edge
        law = s%sys%law
        law%axis = s%ev%psi_axis - s%ev%psi_bound
        call gs_law_sources(law, 0.0_dp, pp_edge, ff_edge)
        if (abs(pp_edge) + abs(ff_edge) == 0) return
        ! On the separatrix oint dl/|grad psi| diverges logarithmically at the
        ! saddle, so d b/d psi_b does not exist, dropped arcs or not.
        if ((s%ev%bound_kind == GS_FB_XPOINT .and. s%sys%cfg%cut_fraction >= 1) .or. &
            s%ev%interface_dropped > 0) call fire(s%event, 'the boundary passes '// &
            'through a saddle with a nonzero edge source: d b/d psi_b diverges '// &
            'logarithmically')
        if (s%ev%face_cells > 0) call fire(s%event, 'a cell face lies on the '// &
            'boundary with a nonzero edge source: the one-sided interface terms differ')
    end subroutine jacobian_events

    subroutine fire(event, text)
        character(*), intent(inout) :: event
        character(*), intent(in) :: text
        if (len_trim(event) == 0) event = name//': '//text
    end subroutine fire

    pure logical function degenerate(h)
        ! h = [H11, H12, H22] of a fitted critical point.
        real(dp), intent(in) :: h(3)
        degenerate = abs(h(1)*h(3) - h(2)**2) &
            < margin_degenerate*(h(1)**2 + 2*h(2)**2 + h(3)**2)/2
    end function degenerate

    function critical_tangent(c, dpsi) result(dx)
        ! dx* of a fitted critical point for the nodal flux change dpsi.
        type(gs_critical_fit_t), intent(in) :: c
        real(dp), intent(in) :: dpsi(:)
        real(dp) :: dx(2)
        dx = matmul(c%dx, dpsi(c%fit%nodes))
    end function critical_tangent

    subroutine critical_adjoint(c, bar, nodal)
        ! Adds the nodal cotangent of x* for its cotangent bar.
        type(gs_critical_fit_t), intent(in) :: c
        real(dp), intent(in) :: bar(2)
        real(dp), intent(inout) :: nodal(:)
        nodal(c%fit%nodes) = nodal(c%fit%nodes) + matmul(bar, c%dx)
    end subroutine critical_adjoint

    subroutine sample_points(input, s, status, message)
        type(gs_free_input_t), intent(in) :: input
        type(solved_t), intent(inout) :: s
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp) :: value, b
        integer :: k, n
        n = size(input%points, 2)
        allocate (s%point_cell(n), s%point_shape(10, n), s%point_gradient(2, n), &
            s%point_event(n))
        status = OP_INVALID_INPUT
        do k = 1, n
            call evaluate_at(s, input%points(:, k), s%point_cell(k), &
                s%point_shape(:, k), value, s%point_gradient(:, k), b)
            if (s%point_cell(k) == 0) then
                write (message, '(a,i0,a)') name//': point ', k, ' is outside gamma_c'
                return
            end if
            s%point_event(k) = b < margin_edge
        end do
        status = OP_OK
    end subroutine sample_points

    subroutine evaluate_at(s, x, cell, shape, value, gradient, barycentric, hint)
        ! psi_h, its gradient and the shape functions at x; cell = 0 outside.
        type(solved_t), intent(in) :: s
        real(dp), intent(in) :: x(2)
        integer, intent(out) :: cell
        real(dp), intent(out) :: shape(10), value, gradient(2), barycentric
        integer, intent(in), optional :: hint
        real(dp) :: xi(2), point(2), det, grads(2, 10), hess(2, 2, 10), values(10)
        integer :: stat
        logical :: found
        shape = 0; value = 0; gradient = 0; barycentric = 0
        call gs_fb_locate(s%state, x(1), x(2), cell, xi, found, hint)
        if (.not. found) then
            cell = 0
            return
        end if
        call gs_cell_data(s%state, cell, xi, point, det, shape(:s%ndof), &
            grads(:, :s%ndof), hess(:, :, :s%ndof), stat)
        if (stat /= 0) then
            cell = 0
            return
        end if
        values(:s%ndof) = s%psi(s%state%triangles(:, cell))
        value = dot_product(shape(:s%ndof), values(:s%ndof))
        gradient = matmul(grads(:, :s%ndof), values(:s%ndof))
        barycentric = minval([1 - sum(xi), xi])
    end subroutine evaluate_at

    real(dp) function flux_at(s, x) result(value)
        type(solved_t), intent(in) :: s
        real(dp), intent(in) :: x(2)
        real(dp) :: shape(10), gradient(2), b
        integer :: cell
        call evaluate_at(s, x, cell, shape, value, gradient, b)
    end function flux_at

    subroutine crossings(input, s, status, message)
        ! LCFS on equal-angle rays from the axis and the first boundary
        ! crossing along each gap segment.
        type(gs_free_input_t), intent(in) :: input
        type(solved_t), intent(inout) :: s
        integer, intent(out) :: status
        character(*), intent(out) :: message
        real(dp) :: d(2), length, step
        integer :: j
        logical :: found
        status = OP_INVALID_INPUT
        step = 0.25_dp*sqrt(input%config(3))*sum(norm2(input%gamma_c &
            - cshift(input%gamma_c, 1, dim=2), dim=1))/size(input%gamma_c, 2)
        allocate (s%ray(input%nr), s%gap(size(input%segments, 2)))
        do j = 1, input%nr
            d = [cos(2*acos(-1.0_dp)*(j - 1)/input%nr), &
                sin(2*acos(-1.0_dp)*(j - 1)/input%nr)]
            call first_crossing(s, s%axis%x, d, huge(1.0_dp), step, s%ray(j), found)
            if (.not. found) then
                write (message, '(a,i0,a)') name//': ray ', j, &
                    ' from the axis leaves gamma_c without meeting psi_b'
                return
            end if
            if (s%ray(j)%event) call fire(s%local_event, 'an LCFS ray crosses '// &
                'psi_b on a cell edge, tangentially or through the saddle')
        end do
        do j = 1, size(input%segments, 2)
            d = input%segments(3:4, j) - input%segments(1:2, j)
            length = norm2(d)
            call first_crossing(s, input%segments(1:2, j), d/length, length, step, &
                s%gap(j), found)
            if (.not. found) then
                write (message, '(a,i0,a)') name//': segment ', j, &
                    ' does not cross psi_b'
                return
            end if
            if (s%gap(j)%event) call fire(s%local_event, 'a gap segment crosses '// &
                'psi_b on a cell edge, tangentially or through the saddle')
        end do
        status = OP_OK
    end subroutine crossings

    subroutine first_crossing(s, origin, d, length, step, c, found)
        ! First sign change of psi_h - psi_b along origin + t d, t <= length:
        ! march, bisection to rounding, then the jet at the root.
        type(solved_t), intent(in) :: s
        real(dp), intent(in) :: origin(2), d(2), length, step
        type(crossing_t), intent(out) :: c
        logical, intent(out) :: found
        real(dp) :: lo, hi, mid, g0, g, value, gradient(2), shape(10), b
        integer :: cell, hint, k
        found = .false.
        c%d = d
        call evaluate_at(s, origin, cell, shape, value, gradient, b)
        if (cell == 0) return
        g0 = value - s%ev%psi_bound
        if (g0 == 0) then
            hi = 0
        else
            lo = 0
            hint = cell
            do
                hi = min(lo + step, length)
                call evaluate_at(s, origin + hi*d, cell, shape, value, gradient, b, hint)
                if (cell == 0) return
                hint = cell
                g = value - s%ev%psi_bound
                if (sign(1.0_dp, g) /= sign(1.0_dp, g0) .or. g == 0) exit
                if (hi >= length) return
                lo = hi
            end do
            do k = 1, 200
                mid = (lo + hi)/2
                if (mid <= lo .or. mid >= hi) exit
                call evaluate_at(s, origin + mid*d, cell, shape, value, gradient, b, hint)
                if (cell == 0) return
                g = value - s%ev%psi_bound
                if (sign(1.0_dp, g) == sign(1.0_dp, g0) .and. g /= 0) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
        end if
        c%t = hi
        c%x = origin + hi*d
        call evaluate_at(s, c%x, c%cell, c%shape, value, c%gradient, b)
        if (c%cell == 0) return
        c%slope = dot_product(d, c%gradient)
        c%event = b < margin_edge .or. &
            abs(c%slope)*max(c%t, step) < margin_slope*s%span
        found = .true.
    end subroutine first_crossing

    ! ------------------------------------------------------------------
    ! Linear pieces of the derivatives.
    ! ------------------------------------------------------------------

    function cell_values(s, cell, nodal) result(values)
        type(solved_t), intent(in) :: s
        integer, intent(in) :: cell
        real(dp), intent(in) :: nodal(:)
        real(dp) :: values(s%ndof)
        values = nodal(s%state%triangles(:, cell))
    end function cell_values

    subroutine scatter(s, cell, local, nodal)
        type(solved_t), intent(in) :: s
        integer, intent(in) :: cell
        real(dp), intent(in) :: local(:)
        real(dp), intent(inout) :: nodal(:)
        nodal(s%state%triangles(:, cell)) = nodal(s%state%triangles(:, cell)) + local
    end subroutine scatter

    function plasma_response(s, x, transpose) result(y)
        ! (A - J) x = d b/d psi x = M x + u_a (g_a.x) + u_b (g_b.x), or its
        ! transpose: the plasma part of the Jacobian.
        type(solved_t), intent(in) :: s
        real(dp), intent(in) :: x(:)
        logical, intent(in) :: transpose
        real(dp) :: y(size(x))
        integer :: e
        y = 0
        do e = 1, size(s%state%triangles, 2)
            if (transpose) then
                call scatter(s, e, matmul(cell_values(s, e, x), s%ev%mass(:s%ndof, &
                    :s%ndof, e)), y)
            else
                call scatter(s, e, matmul(s%ev%mass(:s%ndof, :s%ndof, e), &
                    cell_values(s, e, x)), y)
            end if
        end do
        if (transpose) then
            y = y + s%ev%ga*dot_product(s%ev%ua, x) + s%ev%gb*dot_product(s%ev%ub, x)
        else
            y = y + s%ev%ua*dot_product(s%ev%ga, x) + s%ev%ub*dot_product(s%ev%gb, x)
        end if
    end function plasma_response

    subroutine basis_loads(input, s, wanted, loads, integrals, status, message)
        ! Column k of loads is B(psi) e_k for the law coefficient k (pp first,
        ! then ff, each in Fortran order), zero where not wanted.
        type(gs_free_input_t), intent(in) :: input
        type(solved_t), intent(inout) :: s
        logical, intent(in) :: wanted(:)
        real(dp), allocatable, intent(out) :: loads(:, :), integrals(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(gs_profile_law_t), allocatable :: directions(:)
        real(dp), allocatable :: block(:, :), part(:)
        integer, allocatable :: index(:)
        integer :: k, nl, m
        nl = size(input%pp, 2)
        allocate (loads(s%sys%n, 8*nl), integrals(8*nl))
        loads = 0
        integrals = 0
        index = pack([(k, k=1, 8*nl)], wanted)
        m = size(index)
        status = OP_OK
        if (m == 0) return
        allocate (directions(m), block(s%sys%n, m), part(m))
        do k = 1, m
            directions(k) = s%sys%law
            directions(k)%pp = 0
            directions(k)%ff = 0
            if (index(k) <= 4*nl) then
                directions(k)%pp(mod(index(k) - 1, 4) + 1, (index(k) - 1)/4 + 1) = 1
            else
                directions(k)%ff(mod(index(k) - 4*nl - 1, 4) + 1, &
                    (index(k) - 4*nl - 1)/4 + 1) = 1
            end if
        end do
        call gs_fb_law_loads(s%state, s%sys, s%psi, s%ev, directions, block, part, status)
        if (status /= GS_FB_OK) then
            status = OP_INTERNAL
            message = name//': the plasma load of a law direction failed'
            return
        end if
        loads(:, index) = block
        integrals(index) = part
    end subroutine basis_loads

    ! ------------------------------------------------------------------
    ! Inputs and outputs.
    ! ------------------------------------------------------------------

    subroutine allocate_outputs(input, output)
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_output_t), intent(out) :: output
        allocate (output%psi_s(size(input%points, 2)), output%axis(3), &
            output%xpoints(3, max(0, size(input%hints, 2) - 1)), output%bound(2), &
            output%lcfs(2, input%nr), output%gaps(size(input%segments, 2)), &
            output%errors(3), output%figures(3))
        output%psi_s = 0; output%axis = 0; output%xpoints = 0; output%bound = 0
        output%lcfs = 0; output%gaps = 0; output%errors = 0; output%figures = 0
    end subroutine allocate_outputs

    subroutine fill_outputs(input, s, output)
        type(gs_free_input_t), intent(in) :: input
        type(solved_t), intent(in) :: s
        type(gs_free_output_t), intent(inout) :: output
        integer :: k
        do k = 1, size(input%points, 2)
            output%psi_s(k) = dot_product(s%point_shape(:s%ndof, k), &
                cell_values(s, s%point_cell(k), s%psi))
        end do
        output%axis = [s%axis%x, s%ev%psi_axis]
        do k = 1, size(s%xpoint)
            output%xpoints(:, k) = [s%xpoint(k)%x, s%xpoint(k)%psi]
        end do
        output%bound = [s%ev%psi_bound, s%ev%plasma_current]
        do k = 1, size(s%ray)
            output%lcfs(:, k) = s%ray(k)%x
        end do
        do k = 1, size(s%gap)
            output%gaps(k) = s%gap(k)%t
        end do
        output%errors = s%errors
        output%figures = s%figures%values
    end subroutine fill_outputs

    subroutine check_inputs(input, message)
        type(gs_free_input_t), intent(in) :: input
        character(*), intent(inout) :: message
        real(dp) :: corner(2, 4)
        integer :: j, i, nx
        associate (g => input%gamma_c, h => input%chain)
            if (size(g, 1) /= 2 .or. size(g, 2) < 8 .or. size(g, 2) > max_boundary) then
                write (message, '(a,i0)') name//': nb must be 8 to ', max_boundary
                return
            end if
            if (size(h, 1) /= 2 .or. size(h, 2) < 8 .or. size(h, 2) > max_boundary) then
                write (message, '(a,i0)') name//': nh must be 8 to ', max_boundary
                return
            end if
            if (.not. (all(ieee_is_finite(g)) .and. all(ieee_is_finite(h)) .and. &
                    all(ieee_is_finite(input%coils)) .and. &
                    all(ieee_is_finite(input%incidence)) .and. &
                    all(ieee_is_finite(input%knots)) .and. &
                    all(ieee_is_finite(input%targets)) .and. &
                    all(ieee_is_finite(input%hints)) .and. &
                    all(ieee_is_finite(input%seed)) .and. &
                    all(ieee_is_finite(input%segments)) .and. &
                    all(ieee_is_finite(input%config)) .and. &
                    all(ieee_is_finite(input%currents)) .and. &
                    all(ieee_is_finite(input%pp)) .and. all(ieee_is_finite(input%ff)) &
                    .and. all(ieee_is_finite(input%points)) .and. &
                    ieee_is_finite(input%f_vac))) then
                message = name//': inputs must be finite'
                return
            end if
            message = contour_error(g, name//': gamma_c')
            if (len_trim(message) > 0) return
            message = contour_error(h, name//': the chain')
            if (len_trim(message) > 0) return
            do j = 1, size(h, 2)
                if (.not. inside_polygon(g, h(:, j))) then
                    write (message, '(a,i0,a)') name//': chain point ', j, &
                        ' is outside gamma_c'
                    return
                end if
                do i = 1, size(g, 2)
                    if (segments_meet(h(:, j), h(:, mod(j, size(h, 2)) + 1), g(:, i), &
                            g(:, mod(i, size(g, 2)) + 1))) then
                        message = name//': the chain meets gamma_c'
                        return
                    end if
                end do
            end do
            if (input%order /= 2 .and. input%order /= 3) then
                message = name//': order must be 2 or 3'
                return
            end if
            if (input%mode < GS_FB_XPOINT .or. input%mode > GS_FB_TARGET_MEAN) then
                message = name//': mode must be 1 (X point), 2 (limiter) or 3 '// &
                    '(target mean)'
                return
            end if
            if (abs(input%sign) /= 1) then
                message = name//': sign must be +1 (axis maximum) or -1 (minimum)'
                return
            end if
            nx = size(input%hints, 2) - 1
            if (size(input%hints, 1) /= 2 .or. nx < 0 .or. nx > 2) then
                message = name//': nx must be 0, 1 or 2'
                return
            end if
            if (input%mode == GS_FB_XPOINT .and. nx < 1) then
                message = name//': X-point mode needs nx >= 1'
                return
            end if
            if (input%mode /= GS_FB_XPOINT .and. size(input%targets, 2) < 1) then
                message = name//': limiter and target-mean modes need nt >= 1'
                return
            end if
            if (input%nr < 0) then
                message = name//': nr must not be negative'
                return
            end if
            if (size(input%coils, 1) /= 5 .or. size(input%coils, 2) < 1 .or. &
                    size(input%incidence, 1) /= size(input%coils, 2) .or. &
                    size(input%incidence, 2) /= size(input%currents) .or. &
                    size(input%currents) < 1) then
                message = name//': need coils(5,nc), incidence(nc,nk), currents(nk), '// &
                    'nc, nk >= 1'
                return
            end if
            do j = 1, size(input%coils, 2)
                associate (k => input%coils(:, j))
                    if (k(3) < 0 .or. k(4) < 0 .or. ((k(3) == 0) .neqv. (k(4) == 0)) &
                            .or. k(5) == 0 .or. k(1) - k(3)/2 <= 0) then
                        write (message, '(a,i0,a)') name//': coil ', j, ' needs dR, '// &
                            'dZ both positive or both zero, R - dR/2 > 0 and turns /= 0'
                        return
                    end if
                    corner = reshape([k(1) - k(3)/2, k(2) - k(4)/2, k(1) + k(3)/2, &
                        k(2) - k(4)/2, k(1) + k(3)/2, k(2) + k(4)/2, k(1) - k(3)/2, &
                        k(2) + k(4)/2], [2, 4])
                    if (coil_meets(g, corner)) then
                        write (message, '(a,i0,a)') name//': coil ', j, &
                            ' reaches into gamma_c'
                        return
                    end if
                end associate
            end do
            do j = 1, size(input%targets, 2)
                if (.not. inside_polygon(g, input%targets(:, j))) then
                    write (message, '(a,i0,a)') name//': target ', j, &
                        ' is outside gamma_c'
                    return
                end if
            end do
            do j = 1, nx + 1
                if (.not. inside_polygon(g, input%hints(:, j))) then
                    write (message, '(a,i0,a)') name//': hint ', j, ' is outside gamma_c'
                    return
                end if
            end do
            do j = 1, size(input%points, 2)
                if (.not. inside_polygon(g, input%points(:, j))) then
                    write (message, '(a,i0,a)') name//': point ', j, &
                        ' is outside gamma_c'
                    return
                end if
            end do
            if (size(input%segments, 1) /= 4) then
                message = name//': segments must be (4, ng)'
                return
            end if
            do j = 1, size(input%segments, 2)
                if (.not. (inside_polygon(g, input%segments(1:2, j)) .and. &
                        inside_polygon(g, input%segments(3:4, j))) .or. &
                        norm2(input%segments(3:4, j) - input%segments(1:2, j)) <= 0) then
                    write (message, '(a,i0,a)') name//': segment ', j, &
                        ' needs two distinct end points inside gamma_c'
                    return
                end if
            end do
            if (size(input%seed) /= 4 .or. size(input%config) /= 3) then
                message = name//': seed(4) and config(3) required'
                return
            end if
            if (.not. (input%seed(2) > 0 .and. input%seed(3) > 0 .and. &
                    input%seed(1) > input%seed(2))) then
                message = name//': seed = [R0, a, b, I] needs R0 > a > 0 and b > 0'
                return
            end if
            if (.not. (input%config(1) > 0 .and. input%config(1) <= 1 .and. &
                    input%config(2) > 0 .and. input%config(3) >= 0.01_dp)) then
                message = name//': config needs 0 < cut fraction <= 1, search '// &
                    'radius > 0 and area factor >= 0.01'
                return
            end if
        end associate
        message = law_error(input)
        if (len_trim(message) > 0) return
        if (input%f_vac == 0) message = name//': f_vac (vacuum R B_t) must be nonzero'
    end subroutine check_inputs

    logical function coil_meets(polygon, corner) result(meets)
        ! The coil rectangle (or filament point) touches the inside of polygon.
        real(dp), intent(in) :: polygon(:, :), corner(2, 4)
        integer :: i, j, n
        n = size(polygon, 2)
        meets = inside_polygon(polygon, sum(corner, dim=2)/4)
        do j = 1, 4
            meets = meets .or. inside_polygon(polygon, corner(:, j))
            do i = 1, n
                meets = meets .or. segments_meet(corner(:, j), corner(:, mod(j, 4) + 1), &
                    polygon(:, i), polygon(:, mod(i, n) + 1))
            end do
        end do
        do i = 1, n
            meets = meets .or. (minval(corner(1, :)) < polygon(1, i) .and. &
                polygon(1, i) < maxval(corner(1, :)) .and. &
                minval(corner(2, :)) < polygon(2, i) .and. &
                polygon(2, i) < maxval(corner(2, :)))
        end do
    end function coil_meets

    function law_error(input) result(message)
        type(gs_free_input_t), intent(in) :: input
        character(:), allocatable :: message
        type(gs_profile_law_t) :: law
        integer :: nl
        message = ''
        nl = size(input%pp, 2)
        if (nl < 1 .or. size(input%pp, 1) /= 4 .or. any(shape(input%ff) /= [4, nl]) &
                .or. size(input%knots) /= nl + 1) then
            message = name//': need knots(nl+1), pp(4,nl) and ff(4,nl) with nl >= 1'
            return
        end if
        law%knots = input%knots
        law%pp = input%pp
        law%ff = input%ff
        law%normalized = .true.
        law%axis = 1
        if (.not. law%valid()) message = name//': the law needs knots from 0 to 1, '// &
            'increasing, and pp, ff continuous at the inner knots'
    end function law_error

    ! ------------------------------------------------------------------
    ! C entry points of the contract fortad.op.v1.
    ! ------------------------------------------------------------------

    subroutine c_input(ints, inputs, input)
        integer(c_int64_t), intent(in) :: ints(n_ints)
        type(c_ptr), intent(in) :: inputs(15)
        type(gs_free_input_t), intent(out) :: input
        real(dp), pointer :: a1(:), a2(:, :)
        call c_f_pointer(inputs(1), a2, [2_c_int64_t, ints(1)]); input%gamma_c = a2
        call c_f_pointer(inputs(2), a2, [2_c_int64_t, ints(2)]); input%chain = a2
        call c_f_pointer(inputs(3), a2, [5_c_int64_t, ints(3)]); input%coils = a2
        call c_f_pointer(inputs(4), a2, [ints(3), ints(4)]); input%incidence = a2
        call c_f_pointer(inputs(5), a1, [ints(5) + 1]); input%knots = a1
        call c_f_pointer(inputs(6), a2, [2_c_int64_t, ints(6)]); input%targets = a2
        call c_f_pointer(inputs(7), a2, [2_c_int64_t, 1 + ints(7)]); input%hints = a2
        call c_f_pointer(inputs(8), a1, [4]); input%seed = a1
        call c_f_pointer(inputs(9), a2, [4_c_int64_t, ints(9)]); input%segments = a2
        call c_f_pointer(inputs(10), a1, [3]); input%config = a1
        call c_f_pointer(inputs(11), a1, [ints(4)]); input%currents = a1
        call c_f_pointer(inputs(12), a2, [4_c_int64_t, ints(5)]); input%pp = a2
        call c_f_pointer(inputs(13), a2, [4_c_int64_t, ints(5)]); input%ff = a2
        call c_f_pointer(inputs(14), a2, [2_c_int64_t, ints(8)]); input%points = a2
        call c_f_pointer(inputs(15), a1, [1]); input%f_vac = a1(1)
        input%nr = int(ints(10))
        input%order = int(ints(11))
        input%mode = int(ints(12))
        input%sign = int(ints(13))
    end subroutine c_input

    subroutine c_tangent(ints, tangents, tangent, fixed_moves)
        ! The differentiable slots; fixed_moves when a fixed slot is nonzero.
        integer(c_int64_t), intent(in) :: ints(n_ints)
        type(c_ptr), intent(in) :: tangents(15)
        type(gs_free_tangent_t), intent(out) :: tangent
        logical, intent(out) :: fixed_moves
        type(gs_free_input_t) :: fixed
        real(dp), pointer :: a1(:), a2(:, :)
        call c_input(ints, tangents, fixed)
        fixed_moves = any(fixed%gamma_c /= 0) .or. any(fixed%chain /= 0) .or. &
            any(fixed%coils /= 0) .or. any(fixed%incidence /= 0) .or. &
            any(fixed%knots /= 0) .or. any(fixed%targets /= 0) .or. &
            any(fixed%hints /= 0) .or. any(fixed%seed /= 0) .or. &
            any(fixed%segments /= 0) .or. any(fixed%config /= 0)
        call c_f_pointer(tangents(11), a1, [ints(4)]); tangent%currents = a1
        call c_f_pointer(tangents(12), a2, [4_c_int64_t, ints(5)]); tangent%pp = a2
        call c_f_pointer(tangents(13), a2, [4_c_int64_t, ints(5)]); tangent%ff = a2
        call c_f_pointer(tangents(14), a2, [2_c_int64_t, ints(8)]); tangent%points = a2
        call c_f_pointer(tangents(15), a1, [1]); tangent%f_vac = a1(1)
    end subroutine c_tangent

    subroutine c_output(ints, pointers, output)
        integer(c_int64_t), intent(in) :: ints(n_ints)
        type(c_ptr), intent(in) :: pointers(8)
        type(gs_free_output_t), intent(in) :: output
        real(dp), pointer :: a1(:), a2(:, :)
        call c_f_pointer(pointers(1), a1, [ints(8)]); a1 = output%psi_s
        call c_f_pointer(pointers(2), a1, [3]); a1 = output%axis
        call c_f_pointer(pointers(3), a2, [3_c_int64_t, ints(7)]); a2 = output%xpoints
        call c_f_pointer(pointers(4), a1, [2]); a1 = output%bound
        call c_f_pointer(pointers(5), a2, [2_c_int64_t, ints(10)]); a2 = output%lcfs
        call c_f_pointer(pointers(6), a1, [ints(9)]); a1 = output%gaps
        call c_f_pointer(pointers(7), a1, [3]); a1 = output%errors
        call c_f_pointer(pointers(8), a1, [3]); a1 = output%figures
    end subroutine c_output

    subroutine c_bar(ints, pointers, bar)
        integer(c_int64_t), intent(in) :: ints(n_ints)
        type(c_ptr), intent(in) :: pointers(8)
        type(gs_free_output_t), intent(out) :: bar
        real(dp), pointer :: a1(:), a2(:, :)
        call c_f_pointer(pointers(1), a1, [ints(8)]); bar%psi_s = a1
        call c_f_pointer(pointers(2), a1, [3]); bar%axis = a1
        call c_f_pointer(pointers(3), a2, [3_c_int64_t, ints(7)]); bar%xpoints = a2
        call c_f_pointer(pointers(4), a1, [2]); bar%bound = a1
        call c_f_pointer(pointers(5), a2, [2_c_int64_t, ints(10)]); bar%lcfs = a2
        call c_f_pointer(pointers(6), a1, [ints(9)]); bar%gaps = a1
        call c_f_pointer(pointers(7), a1, [3]); bar%errors = a1
        call c_f_pointer(pointers(8), a1, [3]); bar%figures = a1
    end subroutine c_bar

    logical function sizes_ok(ints, message, capacity) result(ok)
        integer(c_int64_t), intent(in) :: ints(n_ints)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        ok = ints(1) >= 8 .and. ints(1) <= max_boundary .and. ints(2) >= 8 .and. &
            ints(2) <= max_boundary .and. all(ints(3:5) >= 1) .and. &
            all(ints(3:5) <= 100000) .and. ints(6) >= 0 .and. ints(6) <= 100000 .and. &
            ints(7) >= 0 .and. ints(7) <= 2 .and. all(ints(8:10) >= 0) .and. &
            all(ints(8:10) <= 1000000) .and. (ints(11) == 2 .or. ints(11) == 3) .and. &
            ints(12) >= 1 .and. ints(12) <= 3 .and. abs(ints(13)) == 1
        if (ok) return
        call put_message(message, capacity, name//': need 8 <= nb, nh <= 4096, '// &
            'nc, nk, nl >= 1, nt, ns, ng, nr >= 0, nx in 0..2, order 2 or 3, '// &
            'mode 1..3, sign +-1')
    end function sizes_ok

    integer(c_int) function milca_gs_free_value(ints, inputs, outputs, message, &
            capacity) bind(c, name='milca_gs_free_value') result(code)
        integer(c_int64_t), intent(in) :: ints(n_ints)
        type(c_ptr), intent(in) :: inputs(15), outputs(8)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(gs_free_input_t) :: input
        type(gs_free_output_t) :: output
        character(256) :: text
        integer :: status
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        call c_input(ints, inputs, input)
        call gs_free_value(input, output, status, text)
        call c_output(ints, outputs, output)
        code = status
        call put_message(message, capacity, text)
    end function milca_gs_free_value

    integer(c_int) function milca_gs_free_jvp(ints, inputs, tangents, outputs, &
            output_tangents, message, capacity) bind(c, name='milca_gs_free_jvp') &
            result(code)
        integer(c_int64_t), intent(in) :: ints(n_ints)
        type(c_ptr), intent(in) :: inputs(15), tangents(15), outputs(8)
        type(c_ptr), intent(in) :: output_tangents(8)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(gs_free_input_t) :: input
        type(gs_free_tangent_t) :: tangent
        type(gs_free_output_t) :: output, doutput
        character(256) :: text
        integer :: status
        logical :: fixed_moves
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        call c_input(ints, inputs, input)
        call c_tangent(ints, tangents, tangent, fixed_moves)
        if (fixed_moves) then
            call gs_free_value(input, output, status, text)
            call c_output(ints, outputs, output)
            code = OP_DERIVATIVE_UNAVAILABLE
            if (status /= OP_OK) code = status
            if (status == OP_OK) text = name//': no derivative with respect to a '// &
                'fixed input'
            call put_message(message, capacity, text)
            return
        end if
        call gs_free_jvp(input, tangent, output, doutput, status, text)
        call c_output(ints, outputs, output)
        call c_output(ints, output_tangents, doutput)
        code = status
        call put_message(message, capacity, text)
    end function milca_gs_free_jvp

    integer(c_int) function milca_gs_free_vjp(ints, inputs, cotangents, &
            input_cotangents, message, capacity) bind(c, name='milca_gs_free_vjp') &
            result(code)
        integer(c_int64_t), intent(in) :: ints(n_ints)
        type(c_ptr), intent(in) :: inputs(15), cotangents(8), input_cotangents(15)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(gs_free_input_t) :: input
        type(gs_free_output_t) :: bar
        type(gs_free_tangent_t) :: bar_input
        real(dp), pointer :: a1(:), a2(:, :)
        character(256) :: text
        integer :: status, k
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        call c_input(ints, inputs, input)
        call c_bar(ints, cotangents, bar)
        call gs_free_vjp(input, bar, bar_input, status, text)
        ! Fixed inputs have no derivative: their slots get zeros, which fortad
        ! never returns.
        do k = 1, 10
            call zero_slot(k)
        end do
        call c_f_pointer(input_cotangents(11), a1, [ints(4)]); a1 = bar_input%currents
        call c_f_pointer(input_cotangents(12), a2, [4_c_int64_t, ints(5)])
        a2 = bar_input%pp
        call c_f_pointer(input_cotangents(13), a2, [4_c_int64_t, ints(5)])
        a2 = bar_input%ff
        call c_f_pointer(input_cotangents(14), a2, [2_c_int64_t, ints(8)])
        a2 = bar_input%points
        call c_f_pointer(input_cotangents(15), a1, [1]); a1 = bar_input%f_vac
        code = status
        call put_message(message, capacity, text)
    contains
        subroutine zero_slot(slot)
            integer, intent(in) :: slot
            integer(c_int64_t) :: extent
            select case (slot)
            case (1); extent = 2*ints(1)
            case (2); extent = 2*ints(2)
            case (3); extent = 5*ints(3)
            case (4); extent = ints(3)*ints(4)
            case (5); extent = ints(5) + 1
            case (6); extent = 2*ints(6)
            case (7); extent = 2*(1 + ints(7))
            case (8); extent = 4
            case (9); extent = 4*ints(9)
            case default; extent = 3
            end select
            call c_f_pointer(input_cotangents(slot), a1, [extent])
            a1 = 0
        end subroutine zero_slot
    end function milca_gs_free_vjp

    integer(c_int) function milca_gs_free_describe(buffer, capacity, required) &
            bind(c, name='milca_gs_free_describe') result(code)
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(*), parameter :: nl = achar(10)
        character(*), parameter :: text = 'fortad.op.v1'//nl//'op '//name//nl// &
            'version 3'//nl//'int nb'//nl//'int nh'//nl//'int nc'//nl//'int nk'//nl// &
            'int nl'//nl//'int nt'//nl//'int nx'//nl//'int ns'//nl//'int ng'//nl// &
            'int nr'//nl//'int order'//nl//'int mode'//nl//'int sign'//nl// &
            'in gamma_c real64 2,nb'//nl//'fixed gamma_c'//nl// &
            'in chain real64 2,nh'//nl//'fixed chain'//nl// &
            'in coils real64 5,nc'//nl//'fixed coils'//nl// &
            'in incidence real64 nc,nk'//nl//'fixed incidence'//nl// &
            'in knots real64 nl+1'//nl//'fixed knots'//nl// &
            'in targets real64 2,nt'//nl//'fixed targets'//nl// &
            'in hints real64 2,1+nx'//nl//'fixed hints'//nl// &
            'in seed real64 4'//nl//'fixed seed'//nl// &
            'in segments real64 4,ng'//nl//'fixed segments'//nl// &
            'in config real64 3'//nl//'fixed config'//nl// &
            'in currents real64 nk'//nl//'in pp real64 4,nl'//nl// &
            'in ff real64 4,nl'//nl//'in points real64 2,ns'//nl// &
            'in f_vac real64 1'//nl// &
            'out psi_s real64 ns'//nl//'out axis real64 3'//nl// &
            'out xpoints real64 3,nx'//nl//'out bound real64 2'//nl// &
            'out lcfs real64 2,nr'//nl//'out gaps real64 ng'//nl// &
            'out errors real64 3'//nl//'fixed errors'//nl// &
            'out figures real64 3'//nl// &
            'note f_vac is the vacuum R B_t (T m), F^2 = f_vac^2 + 2 int_psi_b^psi FF'' '// &
            'dpsi'//nl// &
            'note figures = [q95, beta_p, l_i]: q95 = (Phi(0.96) - Phi(0.94))/(2 pi '// &
            '(psi(0.96) - psi(0.94))) with Phi(s) = int_{s'' < s} F/R dA and psi(s) = '// &
            'psi_a - s (psi_a - psi_b), the band secant of q = (1/2 pi) dPhi/dpsi; '// &
            'beta_p = 2 mu0 int p dV/int B_p^2 dV; l_i = 2 int B_p^2 dV/(mu0^2 R_a '// &
            'I_p^2)'//nl//'end'//nl
        code = put_description(text, buffer, capacity, required)
    end function milca_gs_free_describe
end module milca_gs_free_operation
