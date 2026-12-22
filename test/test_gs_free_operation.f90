program test_gs_free_operation
    ! The free-boundary operation milca_gs_free (milca_gs_free_operation): its
    ! derivatives against the adjoint identity, exact homogeneity and central
    ! differences with negative controls; its events and error codes; its
    ! values against Shafranov's large-aspect formula, the double-null
    ! Solov'ev X points and FreeGS; convergence under a caller-side refit; and
    ! concurrent calls. The argument selects the group.
    use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_size_t, c_ptr, c_loc, &
        c_char, c_null_char
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_axisymmetric_gs_kernel, only: gs_mu0
    use milca_grad_shafranov, only: gs_state_t, initialize_gs, gs_cell_data
    use milca_gs_coils, only: gs_circuit_set_t, gs_circuit_flux_vectors, gs_read_coil_table
    use milca_gs_free_boundary, only: gs_fb_config_t, gs_fb_lcfs_levels, gs_fb_locate, GS_FB_OK, &
        GS_FB_XPOINT, GS_FB_LIMITER, GS_FB_TARGET_MEAN
    use milca_gs_free_operation, only: gs_free_input_t, gs_free_output_t, &
        gs_free_tangent_t, gs_free_value, gs_free_jvp, gs_free_vjp, &
        milca_gs_free_value, milca_gs_free_jvp, milca_gs_free_vjp, &
        milca_gs_free_describe, GS_FREE_NO_INTERFACE, GS_FREE_NO_RESPONSE, &
        GS_FREE_NO_LEIBNIZ, gs_free_q_profile, &
        margin_edge, margin_tie
    use milca_gs_critical_fit, only: gs_critical_fit_t, gs_critical_fit, gs_fit_radius, &
        GS_FIT_OK
    use milca_operation_contract, only: OP_OK, OP_INVALID_INPUT, OP_NOT_CONVERGED, &
        OP_DERIVATIVE_UNAVAILABLE
    !$ use omp_lib, only: omp_set_num_threads
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    character(256) :: group, message
    integer :: failures

    failures = 0
    call get_command_argument(1, group)
    select case (trim(group))
    case ('derivatives')
        call derivative_group()
    case ('events')
        call event_group()
    case ('threads')
        call thread_group()
    case ('convergence')
        call convergence_group()
    case ('references')
        call shafranov_reference()
        call solovev_xpoints()
        call band_q()
        if (command_argument_count() > 1) call freegs_parity()
    case default
        error stop 'usage: test_gs_free_operation derivatives|events|references|'// &
            'convergence|threads [freegs data directory, coil table]'
    end select
    if (failures /= 0) error stop 'test_gs_free_operation failures'
    print '(a)', 'PASS'

contains

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        failures = failures + 1
        print '(2a)', 'FAIL: ', what
    end subroutine require

    ! ------------------------------------------------------------------
    ! Fixtures
    ! ------------------------------------------------------------------

    subroutine machine(kind, input)
        ! 'target': circular plasma at aspect ratio 4 between a vertical-field
        ! pair and a quadrupole, boundary flux the mean over 16 targets, P2,
        ! source vanishing at s = 1. 'limiter': the same machine limited by
        ! two points, P3, two law pieces with an edge jump (interface term).
        character(*), intent(in) :: kind
        type(gs_free_input_t), intent(out) :: input
        real(dp), parameter :: r0 = 2, a = 0.5_dp
        integer :: j
        allocate (input%gamma_c(2, 64), input%chain(2, 48))
        do j = 1, 64
            input%gamma_c(:, j) = [r0 + 2*a*cos(2*pi*(j - 1)/64), 2*a*sin(2*pi*(j - 1)/64)]
        end do
        do j = 1, 48
            input%chain(:, j) = [r0 + a*cos(2*pi*(j - 1)/48), a*sin(2*pi*(j - 1)/48)]
        end do
        input%coils = reshape([3*r0, 1.5_dp*r0, 0.1_dp, 0.1_dp, 1.0_dp, &
            3*r0, -1.5_dp*r0, 0.1_dp, 0.1_dp, 1.0_dp, r0, 3*a, 0.1_dp, 0.1_dp, 1.0_dp, &
            r0, -3*a, 0.1_dp, 0.1_dp, 1.0_dp, r0 + 3*a, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
            r0 - 3*a, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [5, 6])
        input%incidence = reshape([1, 1, 0, 0, 0, 0, 0, 0, 1, 1, -1, -1]*1.0_dp, [6, 2])
        input%hints = reshape([r0, 0.0_dp], [2, 1])
        input%seed = [r0, 0.8_dp*a, 0.8_dp*a, 3.0e5_dp]
        input%config = [1.0_dp, 0.4_dp, 0.4_dp]
        input%points = reshape([r0 + 0.1_dp, 0.1_dp, r0 - 0.2_dp, -0.15_dp, &
            r0 + 0.31_dp, 0.27_dp, r0 + 0.6_dp, -0.3_dp], [2, 4])
        allocate (input%segments(4, 2))
        input%segments(:, 1) = [r0 + 0.2_dp, 0.05_dp, r0 + 0.9_dp, 0.05_dp]
        input%segments(:, 2) = [r0 - 0.03_dp, -0.9_dp, r0 - 0.03_dp, -0.1_dp]
        input%nr = 12
        input%sign = 1
        input%f_vac = 2*r0
        select case (kind)
        case ('target')
            input%mode = GS_FB_TARGET_MEAN
            input%order = 2
            allocate (input%targets(2, 16))
            do j = 1, 16
                input%targets(:, j) = [r0 + a*cos(2*pi*(j - 0.5_dp)/16), &
                    a*sin(2*pi*(j - 0.5_dp)/16)]
            end do
            input%knots = [0.0_dp, 1.0_dp]
            input%pp = reshape(0.6_dp/(gs_mu0*r0)*[1.0_dp, -1.0_dp, 0.0_dp, 0.0_dp], &
                [4, 1])
            input%ff = reshape(0.6_dp*r0*[1.0_dp, -1.0_dp, 0.0_dp, 0.0_dp], [4, 1])
            input%currents = [-3.5e5_dp, 2.0e4_dp]
        case ('limiter')
            input%mode = GS_FB_LIMITER
            input%order = 3
            ! Off the up-down symmetry, so that no two limiter points tie.
            input%targets = reshape([r0 + a, 0.1_dp, r0 - a + 0.01_dp, 0.017_dp], &
                [2, 2])
            ! Pieces 1 - 0.8 s on [0, 1/2] and 0.6 - 0.4 (s - 1/2) + 0.3 (s - 1/2)^2
            ! on [1/2, 1]: continuous, f(1) /= 0.
            input%knots = [0.0_dp, 0.5_dp, 1.0_dp]
            input%pp = 0.5_dp/(gs_mu0*r0)*reshape([1.0_dp, -0.8_dp, 0.0_dp, 0.0_dp, &
                0.6_dp, -0.4_dp, 0.3_dp, 0.0_dp], [4, 2])
            input%ff = 0.5_dp*r0*reshape([1.0_dp, -0.8_dp, 0.0_dp, 0.0_dp, &
                0.6_dp, -0.4_dp, 0.3_dp, 0.0_dp], [4, 2])
            input%currents = [-3.5e5_dp, 1.5e4_dp]
        case default
            error stop 'unknown fixture'
        end select
    end subroutine machine

    subroutine direction(input, k, tangent)
        ! A fixed pseudo-random direction over all differentiable inputs; its
        ! law part keeps the law continuous at the inner knots.
        type(gs_free_input_t), intent(in) :: input
        integer, intent(in) :: k
        type(gs_free_tangent_t), intent(out) :: tangent
        integer :: j
        ! Each block moves its input by a fraction of order one, so that a
        ! difference step of 1e-3 to 1e-6 is that relative change everywhere.
        tangent%currents = [(0.2_dp*abs(input%currents(j))*sin(1.3_dp*j + k), &
            j=1, size(input%currents))]
        tangent%pp = input%pp*cos(0.7_dp*k)
        tangent%ff = input%ff*sin(0.9_dp*k + 0.4_dp)
        tangent%pp(2, 1) = tangent%pp(2, 1) + 0.2_dp*input%pp(1, 1)*sin(2.1_dp*k)
        if (size(input%pp, 2) > 1) tangent%pp(1, 2) = tangent%pp(1, 2) &
            + 0.2_dp*input%pp(1, 1)*sin(2.1_dp*k)*(input%knots(2) - input%knots(1))
        allocate (tangent%points(2, size(input%points, 2)))
        do j = 1, size(input%points, 2)
            tangent%points(:, j) = 0.1_dp*[cos(1.7_dp*j + k), sin(2.3_dp*j - k)]
        end do
        tangent%f_vac = 0.3_dp*input%f_vac*sin(1.9_dp*k + 0.2_dp)
    end subroutine direction

    subroutine cotangent(output, k, bar)
        ! Fixed pseudo-random cotangents of all differentiable outputs, each
        ! block scaled by the inverse of its output scale.
        type(gs_free_output_t), intent(in) :: output
        integer, intent(in) :: k
        type(gs_free_output_t), intent(out) :: bar
        integer :: j
        bar = output
        bar%psi_s = [(cos(0.7_dp*j + k), j=1, size(bar%psi_s))]/maxval(abs(output%psi_s))
        bar%axis = [0.3_dp, -1.1_dp, 0.6_dp/abs(output%axis(3))]*sin(k + 0.5_dp)
        if (size(bar%xpoints) > 0) bar%xpoints = 0.4_dp
        if (size(bar%xpoints) > 0) bar%xpoints(3, :) = 0.4_dp/abs(output%axis(3))
        bar%bound = [0.8_dp/abs(output%axis(3)), -0.5_dp/output%bound(2)]
        bar%lcfs = reshape([(sin(1.1_dp*j*k), j=1, size(bar%lcfs))], shape(bar%lcfs))
        bar%gaps = [(cos(2.0_dp*j + k), j=1, size(bar%gaps))]
        bar%figures = [0.7_dp, -0.4_dp, 0.9_dp]*cos(k + 0.3_dp)/abs(output%figures)
        bar%errors = 0
    end subroutine cotangent

    real(dp) function pairing(a, b) result(p)
        type(gs_free_output_t), intent(in) :: a, b
        p = dot_product(a%psi_s, b%psi_s) + dot_product(a%axis, b%axis) &
            + sum(a%xpoints*b%xpoints) + dot_product(a%bound, b%bound) &
            + sum(a%lcfs*b%lcfs) + dot_product(a%gaps, b%gaps) &
            + dot_product(a%figures, b%figures)
    end function pairing

    real(dp) function pairing_magnitude(a, b) result(p)
        type(gs_free_output_t), intent(in) :: a, b
        p = sum(abs(a%psi_s*b%psi_s)) + sum(abs(a%axis*b%axis)) &
            + sum(abs(a%xpoints*b%xpoints)) + sum(abs(a%bound*b%bound)) &
            + sum(abs(a%lcfs*b%lcfs)) + sum(abs(a%gaps*b%gaps)) &
            + sum(abs(a%figures*b%figures))
    end function pairing_magnitude

    real(dp) function input_pairing(a, b) result(p)
        type(gs_free_tangent_t), intent(in) :: a, b
        p = dot_product(a%currents, b%currents) + sum(a%pp*b%pp) + sum(a%ff*b%ff) &
            + sum(a%points*b%points) + a%f_vac*b%f_vac
    end function input_pairing

    subroutine shifted(input, tangent, step, moved)
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_tangent_t), intent(in) :: tangent
        real(dp), intent(in) :: step
        type(gs_free_input_t), intent(out) :: moved
        moved = input
        moved%currents = input%currents + step*tangent%currents
        moved%pp = input%pp + step*tangent%pp
        moved%ff = input%ff + step*tangent%ff
        moved%points = input%points + step*tangent%points
        moved%f_vac = input%f_vac + step*tangent%f_vac
    end subroutine shifted

    subroutine value_ok(input, output, what)
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_output_t), intent(out) :: output
        character(*), intent(in) :: what
        integer :: status
        call gs_free_value(input, output, status, message)
        if (status /= OP_OK) print '(a,i0,2a)', what//': status ', status, ' ', &
            trim(message)
        call require(status == OP_OK, what)
    end subroutine value_ok

    ! ------------------------------------------------------------------
    ! Derivatives
    ! ------------------------------------------------------------------

    subroutine derivative_group()
        type(gs_free_input_t) :: input
        character(8), parameter :: kinds(2) = [character(8) :: 'target', 'limiter']
        integer :: i
        do i = 1, size(kinds)
            call machine(trim(kinds(i)), input)
            print '(2a)', '[V] fixture ', trim(kinds(i))
            call check_adjoint(input)
            call check_homogeneity(input)
            call check_differences(input, trim(kinds(i)) == 'limiter')
        end do
        ! The X point and the separatrix (source vanishing at s = 1, P3).
        if (command_argument_count() < 2) return
        call diverted_machine(input)
        print '(a)', '[V] fixture diverted'
        call check_adjoint(input)
        call check_homogeneity(input)
        call check_differences(input, .false.)
    end subroutine derivative_group

    subroutine check_adjoint(input)
        ! <y_bar, J v> = <J^T y_bar, v> for two direction pairs.
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_tangent_t) :: tangent, bar_input
        type(gs_free_output_t) :: output, doutput, bar
        real(dp) :: left, right, scale
        integer :: status, k
        do k = 1, 2
            call direction(input, k, tangent)
            ! A discontinuous law direction: the load is linear in every
            ! coefficient.
            tangent%pp(1, size(tangent%pp, 2)) = tangent%pp(1, size(tangent%pp, 2)) &
                + 0.3_dp*input%pp(1, 1)
            call gs_free_jvp(input, tangent, output, doutput, status, message)
            call require(status == OP_OK, 'jvp status')
            if (status /= OP_OK) print '(a)', trim(message)
            call cotangent(output, k, bar)
            call gs_free_vjp(input, bar, bar_input, status, message)
            call require(status == OP_OK, 'vjp status')
            if (status /= OP_OK) print '(a)', trim(message)
            left = pairing(bar, doutput)
            right = input_pairing(bar_input, tangent)
            ! Both sides are sums over the outputs; their rounding and the 1e-12
            ! solve tolerances scale with the sum of the magnitudes of the
            ! terms, which exceeds |<y_bar, J v>| where the terms cancel.
            scale = pairing_magnitude(bar, doutput)
            print '(a,2es24.16,es10.2)', '[V] <y_bar,J v>, <J^T y_bar,v>, relative to '// &
                'sum |y_bar_k (J v)_k|: ', left, right, abs(left - right)/scale
            call require(abs(left - right) <= 1.0e-12_dp*scale, 'adjoint identity')
        end do
    end subroutine check_adjoint

    subroutine check_homogeneity(input)
        ! F(alpha psi; alpha I, alpha lambda) = alpha F(psi; I, lambda) holds for
        ! the discrete map: along (I, lambda, f_vac) the tangent is the output
        ! itself for psi_s, psi_a, psi_X, psi_b and Ip, and zero for every
        ! position and for q95, beta_p and l_i (p and B_p^2 have degree 2, F
        ! and the toroidal flux degree 1, F^2 = f_vac^2 + 2 int FF' dpsi).
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_tangent_t) :: tangent, bar_input
        type(gs_free_output_t) :: output, doutput, bar
        real(dp) :: errors(4), left, right, flux, defect
        integer :: status
        tangent%currents = input%currents
        tangent%pp = input%pp
        tangent%ff = input%ff
        tangent%f_vac = input%f_vac
        allocate (tangent%points(2, size(input%points, 2)))
        tangent%points = 0
        call gs_free_jvp(input, tangent, output, doutput, status, message)
        call require(status == OP_OK, 'homogeneity jvp status')
        flux = abs(output%axis(3))
        errors(1) = max(maxval(abs(doutput%psi_s - output%psi_s)), &
            abs(doutput%axis(3) - output%axis(3)), &
            maxval(abs(doutput%xpoints(3, :) - output%xpoints(3, :)), &
            mask=size(output%xpoints) > 0), abs(doutput%bound(1) - output%bound(1)))/flux
        errors(2) = abs(doutput%bound(2)/output%bound(2) - 1)
        errors(3) = max(maxval(abs(doutput%axis(1:2))), maxval(abs(doutput%lcfs)), &
            maxval(abs(doutput%gaps)), maxval(abs(doutput%xpoints(1:2, :)), &
            mask=size(output%xpoints) > 0))
        errors(4) = maxval(abs(doutput%figures/output%figures))
        print '(a,4es10.2)', '[V] homogeneity JVP: flux/psi_a, Ip relative, '// &
            'positions (m), q95 beta_p l_i relative: ', errors
        ! The load and the Jacobian are quadratures at 1e-12; measured 6e-13 on
        ! macOS and 2e-11 on Linux.
        call require(all(errors < 1.0e-10_dp), 'homogeneity of the JVP')
        call cotangent(output, 3, bar)
        call gs_free_vjp(input, bar, bar_input, status, message)
        call require(status == OP_OK, 'homogeneity vjp status')
        ! The VJP side is the JVP side paired with y_bar: with the tangent
        ! theta = (I, lambda, f_vac) the adjoint identity gives
        !     I_bar.I + lambda_bar.lambda + f_vac_bar f_vac = <y_bar, dy>,
        ! so it misses sum y_bar y (degree 1) by <y_bar, e>, e = dy - y on the
        ! fluxes and Ip and e = dy on the positions: the JVP defect above,
        ! which comes from the Newton residual and the quadratures through
        ! J^-1. Bound: |<y_bar, e>| <= sum |y_bar_k e_k|, twice that plus the
        ! adjoint-identity rounding 1e-12 |<y_bar, dy>|.
        left = input_pairing(bar_input, tangent)
        right = dot_product(bar%psi_s, output%psi_s) + bar%axis(3)*output%axis(3) &
            + sum(bar%xpoints(3, :)*output%xpoints(3, :)) + dot_product(bar%bound, &
            output%bound)
        defect = sum(abs(bar%psi_s*(doutput%psi_s - output%psi_s))) &
            + sum(abs(bar%axis(1:2)*doutput%axis(1:2))) &
            + abs(bar%axis(3)*(doutput%axis(3) - output%axis(3))) &
            + sum(abs(bar%xpoints(1:2, :)*doutput%xpoints(1:2, :))) &
            + sum(abs(bar%xpoints(3, :)*(doutput%xpoints(3, :) - output%xpoints(3, :)))) &
            + sum(abs(bar%bound*(doutput%bound - output%bound))) &
            + sum(abs(bar%lcfs*doutput%lcfs)) + sum(abs(bar%gaps*doutput%gaps)) &
            + sum(abs(bar%figures*doutput%figures))
        print '(a,2es24.16,2es10.2)', '[V] homogeneity VJP: I_bar.I + lambda_bar.'// &
            'lambda, sum y_bar y (degree 1), |difference|, bound from the JVP defect: ', &
            left, right, abs(left - right), 2*defect + 1.0e-12_dp*abs(pairing(bar, doutput))
        call require(abs(left - right) <= 2*defect + 1.0e-12_dp*abs(pairing(bar, doutput)), &
            'homogeneity of the VJP')
    end subroutine check_homogeneity

    subroutine check_differences(input, interface)
        ! Central differences of re-converged solves per input block against
        ! the JVP, best over four steps; negative controls must miss by 1e3. The
        ! output is linear in a scaling of the currents, so that their error is
        ! rounding over the step, 1.1e-6 at 1e-4 and 1.3e-7 at 1e-3 on x86.
        type(gs_free_input_t), intent(in) :: input
        logical, intent(in) :: interface
        real(dp), parameter :: tolerance = 1.0e-6_dp
        character(8), parameter :: block(5) = [character(8) :: 'currents', 'pp', 'ff', &
            'points', 'f_vac']
        type(gs_free_tangent_t) :: full, tangent
        type(gs_free_input_t) :: moved
        type(gs_free_output_t) :: output, doutput, plus, minus, control
        real(dp) :: step, error, best, missed
        integer :: b, m, status
        call direction(input, 5, full)
        do b = 1, 5
            tangent = full
            if (b /= 1) tangent%currents = 0
            if (b /= 2) tangent%pp = 0
            if (b /= 3) tangent%ff = 0
            if (b /= 4) tangent%points = 0
            if (b /= 5) tangent%f_vac = 0
            call gs_free_jvp(input, tangent, output, doutput, status, message)
            call require(status == OP_OK, 'jvp status (differences)')
            best = huge(1.0_dp)
            do m = 3, 6
                step = 10.0_dp**(-m)
                call shifted(input, tangent, step, moved)
                call value_ok(moved, plus, 'plus value')
                call shifted(input, tangent, -step, moved)
                call value_ok(moved, minus, 'minus value')
                error = difference_error(plus, minus, step, doutput)
                best = min(best, error)
            end do
            print '(3a,es10.2)', '[V] ', block(b), ': best central difference error ', best
            call require(best < tolerance, 'JVP against central differences')
            if (b >= 4) cycle
            ! Without the moving-boundary terms of W and of the band edges.
            call gs_free_jvp(input, tangent, output, control, status, message, &
                control=GS_FREE_NO_LEIBNIZ)
            missed = difference_error(plus, minus, step, control)
            print '(3a,es10.2)', '[V] ', block(b), ': control without the moving '// &
                'boundary of q95, beta_p, l_i ', missed
            call require(missed > 1.0e3_dp*tolerance, 'moving boundary of the figures matters')
            ! The same direction with the plasma response or the interface
            ! term dropped from J.
            call gs_free_jvp(input, tangent, output, control, status, message, &
                control=GS_FREE_NO_RESPONSE)
            missed = difference_error(plus, minus, step, control)
            print '(3a,es10.2)', '[V] ', block(b), ': control without plasma response ', &
                missed
            call require(missed > 1.0e3_dp*tolerance, 'plasma response matters')
            if (.not. interface) cycle
            call gs_free_jvp(input, tangent, output, control, status, message, &
                control=GS_FREE_NO_INTERFACE)
            missed = difference_error(plus, minus, step, control)
            print '(3a,es10.2)', '[V] ', block(b), ': control without interface term ', &
                missed
            call require(missed > 1.0e3_dp*tolerance, 'interface term matters')
        end do
    end subroutine check_differences

    real(dp) function difference_error(plus, minus, step, tangent) result(error)
        ! Largest error of each output block relative to that block's tangent.
        type(gs_free_output_t), intent(in) :: plus, minus, tangent
        real(dp), intent(in) :: step
        error = max(block_error(plus%psi_s, minus%psi_s, tangent%psi_s, step), &
            block_error(plus%axis(1:2), minus%axis(1:2), tangent%axis(1:2), step), &
            block_error(plus%axis(3:3), minus%axis(3:3), tangent%axis(3:3), step), &
            block_error(plus%bound(1:1), minus%bound(1:1), tangent%bound(1:1), step), &
            block_error(plus%bound(2:2), minus%bound(2:2), tangent%bound(2:2), step), &
            block_error(reshape(plus%lcfs, [size(plus%lcfs)]), &
            reshape(minus%lcfs, [size(minus%lcfs)]), &
            reshape(tangent%lcfs, [size(tangent%lcfs)]), step), &
            block_error(plus%gaps, minus%gaps, tangent%gaps, step), &
            block_error(plus%figures(1:1), minus%figures(1:1), tangent%figures(1:1), step), &
            block_error(plus%figures(2:2), minus%figures(2:2), tangent%figures(2:2), step), &
            block_error(plus%figures(3:3), minus%figures(3:3), tangent%figures(3:3), step))
    end function difference_error

    real(dp) function block_error(p, m, t, step) result(e)
        real(dp), intent(in) :: p(:), m(:), t(:), step
        e = 0
        if (size(t) == 0) return
        if (maxval(abs(t)) == 0) return
        e = maxval(abs((p - m)/(2*step) - t))/maxval(abs(t))
    end function block_error

    ! ------------------------------------------------------------------
    ! Events and error codes
    ! ------------------------------------------------------------------
    ! Margins (macOS): a point or critical point on a cell edge is located at
    ! barycentric distance below 3e-15; the axis next to an edge, off the
    ! plateau where its maximum sits on the edge, at 4e-8 and more. The
    ! margins of 1e-9 lie between, and the checks below put a case on each
    ! side (points at 1e-10 and 1e-8, limiter fluxes 2e-13 and 2e-6 apart).

    subroutine event_group()
        type(gs_free_input_t) :: input, bad
        type(gs_free_output_t) :: output, bar
        type(gs_free_tangent_t) :: bar_input
        integer :: status
        call machine('target', input)
        call expect_value(input, OP_OK, 'target fixture')
        bad = input
        bad%gamma_c = input%gamma_c(:, size(input%gamma_c, 2):1:-1)
        call expect_value(bad, OP_INVALID_INPUT, 'clockwise gamma_c')
        bad = input
        bad%chain = input%chain*2.1_dp - spread([2.2_dp, 0.0_dp], 2, size(input%chain, 2))
        call expect_value(bad, OP_INVALID_INPUT, 'chain reaching gamma_c')
        bad = input
        bad%coils(1:2, 1) = [2.0_dp, 0.8_dp]
        call expect_value(bad, OP_INVALID_INPUT, 'coil inside gamma_c')
        bad = input
        bad%pp(2, 1) = bad%pp(2, 1)*(1 + 1.0e-3_dp)
        bad%knots = [0.0_dp, 0.9_dp]
        call expect_value(bad, OP_INVALID_INPUT, 'law not normalised')
        bad = input
        bad%points(1, 1) = 5
        call expect_value(bad, OP_INVALID_INPUT, 'point outside gamma_c')
        bad = input
        bad%mode = GS_FB_XPOINT
        bad%hints = reshape([2.0_dp, 0.0_dp, 2.0_dp, -0.8_dp], [2, 2])
        bad%config(2) = 0.15_dp
        call expect_value(bad, OP_INVALID_INPUT, 'no X point at the seed')
        bad = input
        bad%hints(:, 1) = [2.32_dp, 0.0_dp]
        bad%config(2) = 0.38_dp
        call expect_value(bad, OP_NOT_CONVERGED, 'branch jump from the hint')
        call check_c_entry(input)
        ! A cotangent of the fixed output errors.
        call gs_free_value(input, output, status, message)
        call cotangent(output, 1, bar)
        bar%errors(2) = 1
        call gs_free_vjp(input, bar, bar_input, status, message)
        print '(a,i0,2a)', '[V] errors cotangent: status ', status, ' ', trim(message)
        call require(status == OP_DERIVATIVE_UNAVAILABLE, 'errors cotangent')
        call check_point_margin(input)
        call check_tie_margin(input)
        call check_limiter_vertex()
        call check_axis_crossing(input)
        if (command_argument_count() > 1) then
            call check_seeds()
            call check_limited_diverted()
        end if
    end subroutine event_group

    subroutine check_seeds()
        ! The diverted machine from seven filament ellipses [a, b] about the
        ! axis hint. Every solve must converge to the same equilibrium: another
        ! root differs in psi_a by a fraction of order one of |psi_a - psi_b|,
        ! so agreement to 1e-6 of it identifies the branch.
        real(dp), parameter :: ellipses(2, 7) = reshape([0.25_dp, 0.35_dp, 0.3_dp, 0.45_dp, &
            0.3_dp, 0.55_dp, 0.2_dp, 0.3_dp, 0.35_dp, 0.5_dp, 0.25_dp, 0.5_dp, 0.3_dp, &
            0.35_dp], [2, 7])
        type(gs_free_input_t) :: input
        type(gs_free_output_t) :: output, first
        integer :: k, status
        call diverted_machine(input)
        do k = 1, size(ellipses, 2)
            input%seed(2:3) = ellipses(:, k)
            call gs_free_value(input, output, status, message)
            print '(a,2f6.2,a,i2,1x,a)', '[V] diverted machine, seed ellipse ', &
                ellipses(:, k), ': status', status, trim(message)
            call require(status == OP_OK, 'diverted machine from a seed ellipse')
            if (status /= OP_OK) cycle
            if (k == 1) first = output
            call require(abs(output%axis(3) - first%axis(3)) < 1.0e-6_dp &
                *abs(first%axis(3) - first%bound(1)), 'one equilibrium from every seed')
        end do
    end subroutine check_seeds

    subroutine diverted_machine(input)
        ! The FreeGS machine of freegs_machine with its reference currents and
        ! law amplitudes rounded to four digits: a lower-X-point plasma.
        type(gs_free_input_t), intent(out) :: input
        real(dp) :: reference(23)
        character(1024) :: table
        call get_command_argument(2, table)
        reference = 0
        reference(2:7) = [1.528e5_dp, 6.223e4_dp, -9.830e4_dp, -5.763e4_dp, 5.623e4_dp, &
            2.236_dp]
        reference(10:13) = [1.28_dp, 0.04_dp, 1.09_dp, -0.6_dp]
        reference(22) = 2.0e5_dp
        call freegs_machine(reference, trim(table), input)
    end subroutine diverted_machine

    subroutine check_limited_diverted()
        ! A limiter point on the inboard midplane of the diverted machine. With
        ! the limiter outside the separatrix, psi_b = psi_X and the equilibrium
        ! does not depend on the limiter radius R_l, so g(R_l) = psi(R_l, 0) -
        ! psi_X is the flux of one solution along the midplane, and the secant
        ! method on it finds the switch R*. There the limiter point lies on the
        ! separatrix, the two candidate levels tie, and modes 1 and 2 give code
        ! 4. A limiter 1e-7 |psi_a - psi_b| outside the separatrix gives the
        ! same values in modes 1 and 2 and code 0. Moving the limiter inward
        ! changes the equilibrium discontinuously at fixed currents and law
        ! amplitudes (the normalised law rescales with psi_b), so the limited
        ! side is checked on the level functional (solovev_bound_selection).
        type(gs_free_input_t) :: input
        type(gs_free_output_t) :: output, doutput, other
        type(gs_free_tangent_t) :: tangent
        real(dp) :: r(2), g(2), x, span, gradient
        integer :: k, status, mode
        call diverted_machine(input)
        call direction(input, 1, tangent)
        tangent%points = 0
        r = [0.8_dp, 0.84_dp]
        input%points = reshape([r(1), 0.0_dp, r(2), 0.0_dp], [2, 2])
        call value_ok(input, output, 'diverted machine')
        if (failures /= 0) return
        span = abs(output%axis(3) - output%bound(1))
        g = output%psi_s - output%xpoints(3, 1)
        call require(g(1) < 0 .and. g(2) < 0, 'limiter radii outside the separatrix')
        do k = 1, 20
            x = r(2) - g(2)*(r(2) - r(1))/(g(2) - g(1))
            r = [r(2), x]
            input%points(:, 1) = [x, 0.0_dp]
            call value_ok(input, output, 'diverted machine')
            g = [g(2), output%psi_s(1) - output%xpoints(3, 1)]
            if (abs(g(2)) < 1.0e-3_dp*margin_tie*span) exit
        end do
        gradient = (g(2) - g(1))/(r(2) - r(1))
        print '(a,f16.12,a,es10.2,a)', '[V] separatrix on the inboard midplane at R* = ', &
            r(2), ' m, |g| = ', abs(g(2))/span, ' |psi_a - psi_b|'
        do k = 1, 2
            ! At R*, then 1e-7 |psi_a - psi_b| outside.
            x = r(2) - merge(0.0_dp, 1.0e-7_dp*span/gradient, k == 1)
            do mode = GS_FB_XPOINT, GS_FB_LIMITER
                input%mode = mode
                input%targets = reshape([x, 0.0_dp], [2, 1])
                call gs_free_jvp(input, tangent, output, doutput, status, message)
                print '(a,es10.2,a,i1,a,i2,2a)', '[V] limiter at R* - ', r(2) - x, &
                    ' m, mode ', mode, ': JVP status', status, ' ', trim(message)
                if (k == 1) then
                    call require(status == OP_DERIVATIVE_UNAVAILABLE, &
                        'limiter on the separatrix')
                else
                    call require(status == OP_OK, 'limiter outside the separatrix')
                    if (mode == GS_FB_XPOINT) other = output
                    if (mode == GS_FB_LIMITER) call require(same(output, other), &
                        'modes 1 and 2 select the same bound')
                end if
            end do
        end do
    end subroutine check_limited_diverted

    subroutine expect_value(input, code, what)
        type(gs_free_input_t), intent(in) :: input
        integer, intent(in) :: code
        character(*), intent(in) :: what
        type(gs_free_output_t) :: output
        integer :: status
        call gs_free_value(input, output, status, message)
        print '(3a,i0,2a)', '[V] ', what, ': status ', status, ' ', trim(message)
        call require(status == code, what)
    end subroutine expect_value

    subroutine check_c_entry(input)
        ! The contract as a C caller sees it, and the fixed-input tangent.
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_input_t), target :: c, t
        type(gs_free_output_t) :: reference
        real(dp), target :: psi_s(size(input%points, 2)), axis(3), xpoints(3, 0)
        real(dp), target :: bound(2), lcfs(2, input%nr), gaps(size(input%segments, 2))
        real(dp), target :: errors(3), figures(3)
        type(c_ptr) :: inputs(15), tangents(15), outputs(8)
        integer(c_int64_t) :: ints(13)
        character(kind=c_char) :: text(512), buffer(4096)
        integer(c_size_t) :: required
        integer(c_int) :: code
        character(4096) :: description
        integer :: status, n
        c = input
        call gs_free_value(input, reference, status, message)
        ints = [size(c%gamma_c, 2), size(c%chain, 2), size(c%coils, 2), &
            size(c%currents), size(c%pp, 2), size(c%targets, 2), size(c%hints, 2) - 1, &
            size(c%points, 2), size(c%segments, 2), c%nr, c%order, c%mode, c%sign]
        inputs = [c_loc(c%gamma_c), c_loc(c%chain), c_loc(c%coils), c_loc(c%incidence), &
            c_loc(c%knots), c_loc(c%targets), c_loc(c%hints), c_loc(c%seed), &
            c_loc(c%segments), c_loc(c%config), c_loc(c%currents), c_loc(c%pp), &
            c_loc(c%ff), c_loc(c%points), c_loc(c%f_vac)]
        outputs = [c_loc(psi_s), c_loc(axis), c_loc(xpoints), c_loc(bound), c_loc(lcfs), &
            c_loc(gaps), c_loc(errors), c_loc(figures)]
        code = milca_gs_free_value(ints, inputs, outputs, text, 512_c_size_t)
        call require(code == 0 .and. all(psi_s == reference%psi_s) .and. &
            all(axis == reference%axis) .and. all(lcfs == reference%lcfs) .and. &
            all(errors == reference%errors) .and. all(figures == reference%figures), &
            'C value entry')
        ! A nonzero tangent of the fixed chain.
        t = c
        t%gamma_c = 0; t%chain = 0; t%coils = 0; t%incidence = 0; t%knots = 0
        t%targets = 0; t%hints = 0; t%seed = 0; t%segments = 0; t%config = 0
        t%currents = 0; t%pp = 0; t%ff = 0; t%points = 0; t%f_vac = 0
        t%chain(1, 3) = 1
        tangents = [c_loc(t%gamma_c), c_loc(t%chain), c_loc(t%coils), c_loc(t%incidence), &
            c_loc(t%knots), c_loc(t%targets), c_loc(t%hints), c_loc(t%seed), &
            c_loc(t%segments), c_loc(t%config), c_loc(t%currents), c_loc(t%pp), &
            c_loc(t%ff), c_loc(t%points), c_loc(t%f_vac)]
        code = milca_gs_free_jvp(ints, inputs, tangents, outputs, outputs, text, &
            512_c_size_t)
        n = index(transfer(text, repeat(' ', 512)), c_null_char) - 1
        print '(a,i0,2a)', '[V] C entry, chain tangent: status ', code, ' ', &
            transfer(text(:n), repeat(' ', n))
        call require(code == OP_DERIVATIVE_UNAVAILABLE, 'fixed-input tangent')
        ints(1) = 3
        code = milca_gs_free_value(ints, inputs, outputs, text, 512_c_size_t)
        call require(code == OP_INVALID_INPUT, 'C entry with nb = 3')
        code = milca_gs_free_describe(buffer, 4_c_size_t, required)
        call require(code /= 0, 'describe into a short buffer')
        code = milca_gs_free_describe(buffer, required, required)
        description = transfer(buffer(:required - 1), description(:required - 1))
        call require(code == 0 .and. index(description, 'fortad.op.v1') == 1 .and. &
            index(description, 'out errors real64 3'//achar(10)//'fixed errors') > 0 &
            .and. index(description, 'in hints real64 2,1+nx') > 0, 'describe')
    end subroutine check_c_entry

    subroutine mesh_of(input, state)
        ! The mesh the operation builds for input.
        type(gs_free_input_t), intent(in) :: input
        type(gs_state_t), intent(out) :: state
        real(dp) :: h
        integer :: stat
        h = sum(norm2(input%gamma_c - cshift(input%gamma_c, 1, dim=2), dim=1)) &
            /size(input%gamma_c, 2)
        call initialize_gs(state, input%gamma_c, input%config(3)*h*h, stat, &
            element_order=input%order, curved=.true., interior_chain=input%chain)
        if (stat /= 0) error stop 'test mesh'
    end subroutine mesh_of

    real(dp) function barycentric(state, x) result(b)
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: x(2)
        real(dp) :: xi(2)
        integer :: e
        logical :: found
        call gs_fb_locate(state, x(1), x(2), e, xi, found)
        b = minval([1 - sum(xi), xi])
    end function barycentric

    subroutine check_point_margin(input)
        ! A sample at barycentric distance b from a straight cell edge: a point
        ! tangent or cotangent gives code 4 below margin_edge only.
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_input_t) :: moved
        type(gs_free_output_t) :: output, doutput, bar
        type(gs_free_tangent_t) :: tangent, bar_input
        type(gs_state_t) :: state
        real(dp) :: xi(2), x(2), det, shape(10), grads(2, 10), hess(2, 2, 10), b
        integer :: e, stat, side, status, status_vjp
        logical :: found
        call mesh_of(input, state)
        call gs_fb_locate(state, input%points(1, 1), input%points(2, 1), e, xi, found)
        if (.not. found) error stop 'point cell'
        do side = 1, 2
            b = merge(0.1_dp, 10.0_dp, side == 1)*margin_edge
            call gs_cell_data(state, e, [0.5_dp, b], x, det, shape, grads, hess, stat)
            moved = input
            moved%points(:, 1) = x
            b = barycentric(state, x)
            tangent%currents = 0*input%currents
            tangent%pp = 0*input%pp
            tangent%ff = 0*input%ff
            tangent%points = 0*input%points
            tangent%points(:, 1) = [1.0_dp, 0.5_dp]
            call gs_free_jvp(moved, tangent, output, doutput, status, message)
            call cotangent(output, 2, bar)
            call gs_free_vjp(moved, bar, bar_input, status_vjp, message)
            print '(a,es10.2,a,2i2)', '[V] point at barycentric distance ', b, &
                ' from an edge: JVP, VJP status', status, status_vjp
            if (b < margin_edge) then
                call require(status == OP_DERIVATIVE_UNAVAILABLE .and. &
                    status_vjp == OP_DERIVATIVE_UNAVAILABLE, 'point on an edge')
                bar%psi_s(1) = 0
                call gs_free_vjp(moved, bar, bar_input, status_vjp, message)
                call require(status_vjp == OP_OK, 'edge point without cotangent')
            else
                call require(status == OP_OK .and. status_vjp == OP_OK, &
                    'point off the edge')
            end if
        end do
    end subroutine check_point_margin

    subroutine check_tie_margin(input)
        ! Two limiter points whose fluxes differ by r |psi_a - psi_b|: a tie
        ! below margin_tie gives code 4.
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_input_t) :: limited
        type(gs_free_output_t) :: output, doutput
        type(gs_free_tangent_t) :: tangent
        real(dp) :: p(2), r
        integer :: k, status
        limited = input
        limited%mode = GS_FB_LIMITER
        p = [1.55_dp, 0.0_dp]
        call direction(input, 1, tangent)
        tangent%points = 0
        do k = 1, 2
            limited%targets = reshape([p, p + [merge(1.0e-13_dp, 1.0e-6_dp, k == 1), &
                0.0_dp]], [2, 2])
            limited%points(:, 1:2) = limited%targets
            call gs_free_jvp(limited, tangent, output, doutput, status, message)
            r = abs(output%psi_s(1) - output%psi_s(2))/abs(output%axis(3) - output%bound(1))
            print '(a,es10.2,a,i2,2a)', '[V] limiter points with flux difference ', r, &
                ' |psi_a - psi_b|: JVP status', status, ' ', trim(message)
            if (r < 0.1_dp*margin_tie) then
                call require(status == OP_DERIVATIVE_UNAVAILABLE, 'limiter tie')
            else
                call require(status == OP_OK .and. r > 10*margin_tie, 'limiter points apart')
            end if
        end do
    end subroutine check_tie_margin

    subroutine check_limiter_vertex()
        ! A limiter point on a chain node, which is a mesh vertex. There
        ! psi_h - psi_b is zero up to rounding, and the cut-cell terms must not
        ! follow the sign of that residue: the JVP is checked against central
        ! differences with the tolerance of the derivative group.
        real(dp), parameter :: tolerance = 1.0e-6_dp
        type(gs_free_input_t) :: input, moved
        type(gs_free_output_t) :: output, doutput, plus, minus
        type(gs_free_tangent_t) :: tangent
        real(dp) :: step, error(3)
        integer :: m, status
        call machine('limiter', input)
        input%targets(:, 2) = input%chain(:, 25)
        call direction(input, 1, tangent)
        call gs_free_jvp(input, tangent, output, doutput, status, message)
        print '(a,i2,2a)', '[V] limiter point on a mesh vertex: JVP status', status, ' ', &
            trim(message)
        call require(status == OP_OK, 'limiter on a vertex: JVP')
        if (status /= OP_OK) return
        do m = 4, 6
            step = 10.0_dp**(-m)
            call shifted(input, tangent, step, moved)
            call value_ok(moved, plus, 'limiter on a vertex: plus value')
            call shifted(input, tangent, -step, moved)
            call value_ok(moved, minus, 'limiter on a vertex: minus value')
            error(m - 3) = difference_error(plus, minus, step, doutput)
        end do
        print '(a,3es10.2)', '[V] limiter on a vertex: central difference error at '// &
            'steps 1e-4, 1e-5, 1e-6 ', error
        call require(minval(error) < tolerance, 'limiter on a vertex: JVP against '// &
            'central differences')
    end subroutine check_limiter_vertex

    subroutine check_axis_crossing(input)
        ! The vertical-field current moves the axis across a cell edge. Bisect
        ! for the switch of the axis cell to 1e-12 of the current, then compare
        ! the JVP there with central differences whose two solves lie in
        ! different cells. The fitted axis does not see the cell, so the
        ! error of a step eps (relative) is eps^2 |y'''|/6 + delta/eps with
        ! |y'''| of order one on the relative scale of each output block and
        ! delta ~ 1e-12 the quadrature and Newton noise of a value: at eps =
        ! 1e-5 about 1e-7, so the tolerance is 1e-6. With the axis of one cell
        ! polynomial, x_a has no derivative there (#735).
        type(gs_free_input_t), intent(in) :: input
        type(gs_free_input_t) :: moved, side
        type(gs_free_output_t) :: output, doutput, plus, minus
        type(gs_free_tangent_t) :: tangent
        type(gs_state_t) :: state
        real(dp) :: lo, hi, mid, step, error, best
        integer :: cell_lo, k, m, status
        call mesh_of(input, state)
        lo = 0
        cell_lo = axis_cell(input, state, lo)
        hi = 0
        do k = 1, 40
            hi = k*2.0e-3_dp
            if (axis_cell(input, state, hi) /= cell_lo) exit
            lo = hi
        end do
        if (axis_cell(input, state, hi) == cell_lo) error stop 'the axis never changes its cell'
        do k = 1, 40
            mid = (lo + hi)/2
            if (hi - lo < 1.0e-12_dp) exit
            if (axis_cell(input, state, mid) == cell_lo) then
                lo = mid
            else
                hi = mid
            end if
        end do
        moved = input
        moved%currents(1) = input%currents(1)*(1 + lo)
        tangent%currents = 0*input%currents
        tangent%currents(1) = input%currents(1)
        tangent%pp = 0*input%pp
        tangent%ff = 0*input%ff
        tangent%points = 0*input%points
        call gs_free_jvp(moved, tangent, output, doutput, status, message)
        print '(a,i2,2a)', '[V] axis on a cell edge: JVP status', status, ' ', trim(message)
        call require(status == OP_OK, 'axis on a cell edge is differentiable')
        best = huge(1.0_dp)
        do m = 4, 6
            step = 10.0_dp**(-m)
            call shifted(moved, tangent, step, side)
            call value_ok(side, plus, 'plus value')
            call shifted(moved, tangent, -step, side)
            call value_ok(side, minus, 'minus value')
            error = difference_error(plus, minus, step, doutput)
            best = min(best, error)
        end do
        print '(a,es10.2)', '[V] axis on a cell edge: best central difference error ', best
        call require(best < 1.0e-6_dp, 'axis crossing a cell edge against central differences')
    end subroutine check_axis_crossing

    integer function axis_cell(input, state, t) result(cell)
        ! Cell of the axis with the vertical-field current scaled by 1 + t.
        type(gs_free_input_t), intent(in) :: input
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: t
        type(gs_free_input_t) :: moved
        type(gs_free_output_t) :: out
        real(dp) :: xi(2)
        logical :: found
        integer :: stat
        moved = input
        moved%currents(1) = input%currents(1)*(1 + t)
        call gs_free_value(moved, out, stat, message)
        if (stat /= OP_OK) error stop 'axis sweep value'
        call gs_fb_locate(state, out%axis(1), out%axis(2), cell, xi, found)
    end function axis_cell

    ! ------------------------------------------------------------------
    ! Concurrent calls
    ! ------------------------------------------------------------------

    subroutine thread_group()
        ! Calls with 2 and 8 threads inside, and calls from four OpenMP threads
        ! at once, give the results of a single-threaded call bit for bit: the
        ! threaded loops sum in a fixed order, and no call writes state that
        ! another one reads.
        integer, parameter :: n = 4
        type(gs_free_input_t) :: input
        type(gs_free_tangent_t) :: tangent
        type(gs_free_output_t) :: value, output, doutput, values(n), tangents(n)
        character(256) :: messages(n)
        integer :: status, statuses(n), k
        call machine('target', input)
        call direction(input, 1, tangent)
        !$ call omp_set_num_threads(1)
        call gs_free_value(input, value, status, message)
        call require(status == OP_OK, 'serial value')
        call gs_free_jvp(input, tangent, output, doutput, status, message)
        call require(status == OP_OK, 'serial jvp')
        ! The same calls with threaded loops inside.
        do k = 2, 8, 6
            !$ call omp_set_num_threads(k)
            call gs_free_value(input, values(1), statuses(1), messages(1))
            call gs_free_jvp(input, tangent, values(2), tangents(2), statuses(2), &
                messages(2))
            call require(all(statuses(1:2) == OP_OK) .and. same(values(1), value) .and. &
                same(tangents(2), doutput), 'threaded call bitwise equal to serial')
        end do
        !$ call omp_set_num_threads(n)
        !$omp parallel do num_threads(n) private(k) schedule(static, 1)
        do k = 1, n
            if (mod(k, 2) == 1) then
                call gs_free_value(input, values(k), statuses(k), messages(k))
            else
                call gs_free_jvp(input, tangent, values(k), tangents(k), statuses(k), &
                    messages(k))
            end if
        end do
        !$omp end parallel do
        do k = 1, n
            call require(statuses(k) == OP_OK, 'concurrent status')
            call require(same(values(k), value), 'concurrent value bitwise')
            if (mod(k, 2) == 0) call require(same(tangents(k), doutput), &
                'concurrent tangent bitwise')
        end do
        print '(a,i0,a)', '[V] calls with 2 and 8 threads and ', n, &
            ' concurrent calls equal the serial call bitwise'
    end subroutine thread_group

    logical function same(a, b)
        type(gs_free_output_t), intent(in) :: a, b
        same = all(a%psi_s == b%psi_s) .and. all(a%axis == b%axis) .and. &
            all(a%xpoints == b%xpoints) .and. all(a%bound == b%bound) .and. &
            all(a%lcfs == b%lcfs) .and. all(a%gaps == b%gaps) .and. &
            all(a%errors == b%errors) .and. all(a%figures == b%figures)
    end function same

    ! ------------------------------------------------------------------
    ! Value references
    ! ------------------------------------------------------------------

    subroutine shafranov_reference()
        ! Large aspect ratio (Shafranov): a circular plasma of radius a at R0
        ! with flat FF' (beta_p = 0, l_i = 1/2 up to O(eps^2)) is held by
        !     B_v = mu0 Ip/(4 pi R_g) (ln(8 R_g/a_g) + beta_p + l_i/2 - 3/2)
        ! with R_g, a_g from the LCFS rays and B_v the coil field at (R_g, 0).
        ! The vertical-field current is rescaled twice to centre the plasma;
        ! the relative mismatch of the third pass falls as eps -> 0.
        real(dp), parameter :: a = 0.5_dp, eps_list(3) = [0.125_dp, 0.0625_dp, &
            0.03125_dp]
        type(gs_free_input_t) :: input
        type(gs_free_output_t) :: output
        type(gs_circuit_set_t) :: set
        real(dp) :: r0, mismatch(3), r_g, a_g, ip, b_coil, b_shafranov, g(1, 1), &
            gr(1, 1), gz(1, 1), order
        integer :: i, j, pass
        do i = 1, size(eps_list)
            r0 = a/eps_list(i)
            allocate (input%gamma_c(2, 96), input%chain(2, 64), input%targets(2, 16))
            do j = 1, 96
                input%gamma_c(:, j) = [r0 + 2*a*cos(2*pi*(j - 1)/96), &
                    2*a*sin(2*pi*(j - 1)/96)]
            end do
            do j = 1, 64
                input%chain(:, j) = [r0 + a*cos(2*pi*(j - 1)/64), a*sin(2*pi*(j - 1)/64)]
            end do
            do j = 1, 16
                input%targets(:, j) = [r0 + a*cos(2*pi*(j - 0.5_dp)/16), &
                    a*sin(2*pi*(j - 0.5_dp)/16)]
            end do
            input%coils = reshape([3*r0, 1.5_dp*r0, 0.1_dp, 0.1_dp, 1.0_dp, &
                3*r0, -1.5_dp*r0, 0.1_dp, 0.1_dp, 1.0_dp], [5, 2])
            input%incidence = reshape([1.0_dp, 1.0_dp], [2, 1])
            input%knots = [0.0_dp, 1.0_dp]
            input%pp = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [4, 1])
            input%ff = reshape(1.2_dp*r0*[1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [4, 1])
            input%hints = reshape([r0, 0.0_dp], [2, 1])
            ip = 1.2_dp*pi*a*a/gs_mu0
            input%seed = [r0, 0.8_dp*a, 0.8_dp*a, ip]
            allocate (input%segments(4, 0))
            input%config = [1.0_dp, 0.4_dp, 0.4_dp]
            input%points = reshape([r0, 0.0_dp], [2, 1])
            input%nr = 64
            input%order = 2
            input%mode = GS_FB_TARGET_MEAN
            input%sign = 1
            allocate (set%coils(2), set%incidence(2, 1), set%i_min(1), set%i_max(1))
            set%incidence = 1
            set%coils(1)%rect%r = 3*r0
            set%coils(1)%rect%z = 1.5_dp*r0
            set%coils(1)%rect%dr = 0.1_dp
            set%coils(1)%rect%dz = 0.1_dp
            set%coils(1)%rect%turns = 1
            set%coils(2)%rect = set%coils(1)%rect
            set%coils(2)%rect%z = -1.5_dp*r0
            call gs_circuit_flux_vectors(set, [r0], [0.0_dp], g, gr, gz)
            input%currents = [-gs_mu0*ip/(4*pi*r0)*(log(8*r0/a) - 1.25_dp)/(gr(1, 1)/r0)]
            do pass = 1, 3
                call value_ok(input, output, 'Shafranov case')
                if (failures /= 0) return
                r_g = (maxval(output%lcfs(1, :)) + minval(output%lcfs(1, :)))/2
                a_g = (maxval(output%lcfs(1, :)) - minval(output%lcfs(1, :)))/2
                ip = output%bound(2)
                call gs_circuit_flux_vectors(set, [r_g], [0.0_dp], g, gr, gz)
                b_coil = -gr(1, 1)*input%currents(1)/r_g
                b_shafranov = gs_mu0*ip/(4*pi*r_g)*(log(8*r_g/a_g) - 1.25_dp)
                mismatch(i) = (b_coil - b_shafranov)/b_shafranov
                print '(a,f8.5,a,i1,a,es11.4,a,f9.5,a,f8.5,a,es10.2)', '[V] eps ', &
                    eps_list(i), ' pass ', pass, ' Ip ', ip, ' R_g - R0 ', r_g - r0, &
                    ' a_g ', a_g, ' B_v mismatch ', mismatch(i)
                call gs_circuit_flux_vectors(set, [r0], [0.0_dp], g, gr, gz)
                input%currents = input%currents*gs_mu0*ip/(4*pi*r0)*(log(8*r0/a_g) &
                    - 1.25_dp)/(-gr(1, 1)*input%currents(1)/r0)
            end do
            deallocate (input%gamma_c, input%chain, input%targets, input%segments)
            deallocate (set%coils, set%incidence, set%i_min, set%i_max)
        end do
        order = log(abs(mismatch(2)/mismatch(3)))/log(2.0_dp)
        print '(a,f6.2)', '[V] Shafranov mismatch order (finest pair) ', order
        call require(abs(mismatch(3)) < abs(mismatch(2)) .and. &
            abs(mismatch(2)) < abs(mismatch(1)), 'Shafranov mismatch falls with eps')
        call require(order > 1.5_dp, 'Shafranov mismatch order above 1.5')
        call require(abs(mismatch(3)) < 2.0e-3_dp, 'Shafranov mismatch below 0.2 %')
    end subroutine shafranov_reference

    subroutine solovev_xpoints()
        ! The fitted X point on the interpolated exact double-null Solov'ev flux
        ! psi = (R^2 - 1)^2 + (5/4 - R^2) Z^2 (test_gs_separatrix): X points
        ! (sqrt(5)/2, +-1/sqrt(2)), Hessian [10, -+sqrt(10); ., 0]. The mesh of
        ! #735: the circle of radius 0.95 about (1, 0) with 96 points and a
        ! 16-point chain of radius 0.15 m with a vertex on the lower X point,
        ! or moved by 0.02 m in R and Z. psi is a quartic, so the fit has no
        ! smooth remainder and its error is the interpolation error of psi_h
        ! averaged over the disk, while the X point of one cell polynomial
        ! takes the error of one cell, 230 times worse with a vertex on it for
        ! P3 (#735). On the vertex mesh the fit must be closer than the cell
        ! polynomial, and its error must change less between the two meshes.
        ! The row dx = dx* dpsi(nodes) for dpsi = Z and dpsi = R^2 against the
        ! central difference of the re-fitted saddle of psi_h +- eps dpsi: its
        ! error is eps^2 |d3x/deps3|/6 + delta/eps, with the third derivative of
        ! order 1 and delta ~ 1e-15 m the rounding of the fit Newton, below 1e-9
        ! for eps = 1e-5, so the tolerance is 1e-8.
        real(dp), parameter :: x_exact(2) = [sqrt(1.25_dp), -sqrt(0.5_dp)]
        real(dp), parameter :: eps = 1.0e-5_dp
        type(gs_state_t) :: state
        type(gs_fb_config_t) :: cfg
        type(gs_critical_fit_t) :: c, cp, cm
        real(dp) :: contour(2, 96), chain(2, 16), centre(2), errors(2), dx(2), cell_errors(2)
        real(dp), allocatable :: psi(:), dpsi(:), ga(:), gb(:)
        real(dp) :: pa, pb, axis(2), xp(2), row_error
        integer :: order, layout, j, cell, xcell, stat, k
        do j = 1, 96
            contour(:, j) = [1 + 0.95_dp*cos(2*pi*(j - 1)/96), 0.95_dp*sin(2*pi*(j - 1)/96)]
        end do
        do order = 2, 3
            do layout = 1, 2
                centre = x_exact + [0.15_dp, 0.0_dp] + merge(0.0_dp, 0.02_dp, layout == 1)
                do j = 1, 16
                    chain(:, j) = centre + 0.15_dp*[cos(pi + 2*pi*(j - 1)/16), &
                        sin(pi + 2*pi*(j - 1)/16)]
                end do
                call initialize_gs(state, contour, 0.5_dp*(2*pi*0.95_dp/96)**2, stat, &
                    element_order=order, curved=.true., interior_chain=chain)
                call require(stat == 0, 'Solovev mesh')
                psi = (state%points(1, :)**2 - 1)**2 &
                    + (1.25_dp - state%points(1, :)**2)*state%points(2, :)**2
                cfg%mode = GS_FB_XPOINT
                cfg%axis_sign = -1
                cfg%axis_guess = [1.0_dp, 0.0_dp]
                cfg%xpoint_guess = x_exact
                cfg%search_radius = 0.15_dp
                cfg%fit_radius = gs_fit_radius(chain)
                call gs_fb_lcfs_levels(state, psi, cfg, cfg%axis_guess, cfg%xpoint_guess, &
                    pa, pb, axis, xp, cell, ga, gb, stat, xcell, saddle_fit=c)
                call require(stat == GS_FB_OK, 'Solovev X point')
                errors(layout) = norm2(c%x - x_exact)
                cfg%fit_radius = 0
                call gs_fb_lcfs_levels(state, psi, cfg, cfg%axis_guess, cfg%xpoint_guess, &
                    pa, pb, axis, xp, cell, ga, gb, stat, xcell)
                cell_errors(layout) = norm2(xp - x_exact)
                cfg%fit_radius = gs_fit_radius(chain)
                row_error = 0
                do k = 1, 2
                    if (k == 1) then
                        dpsi = state%points(2, :)
                    else
                        dpsi = state%points(1, :)**2
                    end if
                    dx = matmul(c%dx, dpsi(c%fit%nodes))
                    call gs_critical_fit(state, psi + eps*dpsi, c%x, cfg%fit_radius, cp, stat)
                    call require(stat == GS_FIT_OK, 'refit plus')
                    call gs_critical_fit(state, psi - eps*dpsi, c%x, cfg%fit_radius, cm, stat)
                    call require(stat == GS_FIT_OK, 'refit minus')
                    row_error = max(row_error, norm2((cp%x - cm%x)/(2*eps) - dx)/norm2(dx))
                end do
                print '(a,i1,a,a,a,3es10.2)', '[V] Solovev P', order, ', chain ', &
                    trim(merge('vertex on X', 'moved      ', layout == 1)), &
                    ': |x_X - exact| (m) fitted, cell polynomial; dx vs re-fitted saddle ', &
                    errors(layout), cell_errors(layout), row_error
                call require(row_error < 1.0e-8_dp, 'X-point row against the re-fitted saddle')
            end do
            call bound_selection(state, psi, cfg)
            call require(errors(1) < cell_errors(1), 'fitted X point closer on the vertex mesh')
            call require(maxval(errors)/minval(errors) < &
                maxval(cell_errors)/minval(cell_errors), &
                'fitted X point less sensitive to the vertex layout')
        end do
    end subroutine solovev_xpoints

    subroutine freegs_machine(reference, table, input)
        ! FreeGS 0.8.2 TestTokamak (01-freeboundary.py): the coil filaments of
        ! benchmarks/freegs/coils.dat, the reference circuit currents and the
        ! (1 - s)^2 law, lower X-point boundary, P3 inside the ellipse of
        ! test_gs_freegs.
        real(dp), intent(in) :: reference(23)
        character(*), intent(in) :: table
        type(gs_free_input_t), intent(out) :: input
        type(gs_circuit_set_t) :: set
        integer :: j, c, stat, n
        call gs_read_coil_table(table, set, stat, message)
        if (stat /= 0) error stop 'FreeGS coil table'
        n = 0
        do c = 1, size(set%coils)
            n = n + size(set%coils(c)%fil_r)
        end do
        allocate (input%coils(5, n), input%incidence(n, size(set%incidence, 2)))
        input%incidence = 0
        n = 0
        do c = 1, size(set%coils)
            do j = 1, size(set%coils(c)%fil_r)
                n = n + 1
                input%coils(:, n) = [set%coils(c)%fil_r(j), set%coils(c)%fil_z(j), &
                    0.0_dp, 0.0_dp, set%coils(c)%fil_turns(j)]
                input%incidence(n, :) = set%incidence(c, :)
            end do
        end do
        allocate (input%gamma_c(2, 96), input%chain(2, 48))
        do j = 1, 96
            input%gamma_c(:, j) = [1 + 0.8_dp*cos(2*pi*(j - 1)/96), &
                0.95_dp*sin(2*pi*(j - 1)/96)]
        end do
        do j = 1, 48
            input%chain(:, j) = [reference(10) + 0.25_dp*cos(2*pi*(j - 1)/48), &
                reference(11) + 0.35_dp*sin(2*pi*(j - 1)/48)]
        end do
        input%knots = [0.0_dp, 1.0_dp]
        input%pp = reshape(reference(6)*[1.0_dp, -2.0_dp, 1.0_dp, 0.0_dp], [4, 1])
        input%ff = reshape(reference(7)*[1.0_dp, -2.0_dp, 1.0_dp, 0.0_dp], [4, 1])
        input%currents = reference(2:5)
        input%hints = reshape([reference(10:11), reference(12:13)], [2, 2])
        input%seed = [reference(10), 0.25_dp, 0.35_dp, reference(22)]
        allocate (input%targets(2, 0), input%segments(4, 0))
        input%config = [1.0_dp, 0.2_dp, 0.5_dp]
        input%points = reshape(reference(10:11), [2, 1])
        input%nr = 64
        input%order = 3
        input%mode = GS_FB_XPOINT
        input%sign = 1
        ! fvac = 2 T m of 01-freeboundary.py.
        input%f_vac = 2
    end subroutine freegs_machine

    subroutine freegs_parity()
        ! FreeGS fixes the coil currents and solves the two law amplitudes for
        ! the axis pressure p_a = (psi_a - psi_b) int_0^1 p'(s) ds = 1 kPa and
        ! Ip = 200 kA. The caller does the same with the operation's JVP.
        type(gs_free_input_t) :: input
        type(gs_free_tangent_t) :: tangent
        type(gs_free_output_t) :: output, doutput
        real(dp) :: reference(23, 3), alpha(2), residual(2), jacobian(2, 2), shape_pp
        real(dp) :: values(10), expected(10), caps(10)
        character(1024) :: path, line, table
        character(8), parameter :: names(10) = [character(8) :: 'psi_a', 'psi_b', &
            'R_a', 'Z_a', 'R_X', 'Z_X', 'Ip', 'q95', 'beta_p', 'l_i']
        integer :: unit, i, k, status
        call get_command_argument(2, path)
        call get_command_argument(3, table)
        open (newunit=unit, file=trim(path)//'/reference.dat', status='old')
        i = 0
        do while (i < 3)
            read (unit, '(a)') line
            if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
            i = i + 1
            read (line, *) reference(:, i)
        end do
        close (unit)
        call freegs_machine(reference(:, 3), trim(table), input)
        alpha = 1
        shape_pp = reference(6, 3)/3
        do k = 1, 6
            input%pp(:, 1) = alpha(1)*reference(6, 3)*[1.0_dp, -2.0_dp, 1.0_dp, 0.0_dp]
            input%ff(:, 1) = alpha(2)*reference(7, 3)*[1.0_dp, -2.0_dp, 1.0_dp, 0.0_dp]
            do i = 1, 2
                tangent%currents = 0*input%currents
                tangent%points = 0*input%points
                tangent%pp = merge(input%pp/alpha(1), 0*input%pp, i == 1)
                tangent%ff = merge(input%ff/alpha(2), 0*input%ff, i == 2)
                call gs_free_jvp(input, tangent, output, doutput, status, message)
                if (status /= OP_OK) print '(a,i0,2a)', '[V] FreeGS JVP status ', status, &
                    ' ', trim(message)
                call require(status == OP_OK, 'FreeGS amplitude tangent')
                if (status /= OP_OK) return
                jacobian(1, i) = (doutput%axis(3) - doutput%bound(1))*alpha(1)*shape_pp &
                    /1.0e3_dp
                if (i == 1) jacobian(1, i) = jacobian(1, i) &
                    + (output%axis(3) - output%bound(1))*shape_pp/1.0e3_dp
                jacobian(2, i) = doutput%bound(2)/2.0e5_dp
            end do
            residual = [(output%axis(3) - output%bound(1))*alpha(1)*shape_pp/1.0e3_dp - 1, &
                output%bound(2)/2.0e5_dp - 1]
            print '(a,i0,a,2es12.4,a,2f12.8)', '[V] FreeGS amplitudes, iteration ', k, &
                ': residual ', residual, ', alpha ', alpha
            if (maxval(abs(residual)) < 1.0e-10_dp) exit
            alpha = alpha - matmul(inverse2(jacobian), residual)
        end do
        call require(maxval(abs(residual)) < 1.0e-10_dp, 'FreeGS constraints met')
        ! FreeGS reports q > 0 for F > 0 and I_p > 0; q95 here is the secant
        ! d Phi/d psi with psi decreasing outwards, negative, so |q95| is
        ! compared. FreeGS q(0.95) is pointwise and q95 the band average over
        ! [0.94, 0.96], which differs by (0.02)^2 q''/24 + O(0.02^4); with q ~
        ! -a log(1 - s) near the separatrix and q' = a/(1 - s) ~ 28 from
        ! FreeGS's q(0.9) and q(0.95), q'' = a/(1 - s)^2 ~ 560, so the band
        ! shifts q95 by about 1e-2, 0.12 % of 7.8, inside the 1 % cap.
        values = [output%axis(3), output%bound(1), output%axis(1:2), &
            output%xpoints(1:2, 1), output%bound(2), abs(output%figures(1)), &
            output%figures(2:3)]
        expected = [reference(8:13, 3), reference(22, 3), reference(19:21, 3)]
        ! Every comparison within 1 % of its scale or 5 mm for a position, the
        ! caps of gs_free_boundary_freegs_public_parity.
        caps = [0.01_dp*abs(expected(1:2)), 0.005_dp, 0.005_dp, 0.005_dp, 0.005_dp, &
            0.01_dp*expected(7), 0.01_dp*expected(8:10)]
        caps(1:2) = 0.01_dp*abs(expected(1) - expected(2))
        do i = 1, 10
            print '(a,a8,3es16.7)', '[V] FreeGS ', names(i), values(i), expected(i), &
                abs(values(i) - expected(i))
            call require(abs(values(i) - expected(i)) <= caps(i), 'FreeGS '//names(i))
        end do
    end subroutine freegs_parity

    subroutine bound_selection(state, psi, cfg)
        ! The X-point level against a limiter point on the double-null flux
        ! (axis minimum, psi_X = 1/16): at (1.1, 0), psi = 0.21^2 < 1/16 lies
        ! inside the separatrix and bounds the plasma (limited); at (1.15, 0),
        ! psi = 0.3225^2 > 1/16 lies outside (diverted). psi_b and g_b are those
        ! of the bounding candidate, g_b . psi = psi_b (a sum of at most 10
        ! products of |psi| < 1 against the same products: rounding below
        ! 10 eps < 1e-14), the limited psi_b is psi_h at the limiter (the same
        ! products, equal to 1e-15), and a forced candidate keeps its level
        ! while the bounding one is reported.
        type(gs_state_t), intent(inout) :: state
        real(dp), intent(in) :: psi(:)
        type(gs_fb_config_t), intent(in) :: cfg
        type(gs_fb_config_t) :: c
        real(dp), allocatable :: ga(:), gb(:)
        real(dp) :: pa, pb, axis(2), xp(2), psi_l, xi(2), x(2), det, shape(10)
        real(dp) :: grads(2, 10), hess(2, 2, 10)
        integer :: cell, xcell, stat, kind, natural, k
        logical :: found
        character(9), parameter :: label(3) = [character(9) :: 'inside', 'outside', &
            'forced X']
        do k = 1, 3
            c = cfg
            c%select_bound = .true.
            c%points = reshape([merge(1.15_dp, 1.1_dp, k == 2), 0.0_dp], [2, 1])
            if (k == 3) c%forced_bound = GS_FB_XPOINT
            call gs_fb_locate(state, c%points(1, 1), c%points(2, 1), cell, xi, found)
            associate (n => size(state%triangles, 1))
                call gs_cell_data(state, cell, xi, x, det, shape(:n), grads(:, :n), &
                    hess(:, :, :n), stat)
                psi_l = dot_product(shape(:n), psi(state%triangles(:, cell)))
            end associate
            call gs_fb_lcfs_levels(state, psi, c, c%axis_guess, c%xpoint_guess, pa, pb, &
                axis, xp, cell, ga, gb, stat, xcell, bound_kind=kind, natural_kind=natural)
            call require(stat == GS_FB_OK, 'bound selection status')
            print '(a,a9,a,2i2,a,2es10.2)', '[V] limiter ', label(k), ': bound kind, '// &
                'bounding kind', kind, natural, '; |psi_b - g_b.psi|, |psi_b - psi(limiter)| ', &
                abs(pb - dot_product(gb, psi)), abs(pb - psi_l)
            call require(abs(pb - dot_product(gb, psi)) < 1.0e-14_dp, 'g_b . psi = psi_b')
            select case (k)
            case (1)
                call require(kind == GS_FB_LIMITER .and. natural == GS_FB_LIMITER .and. &
                    abs(pb - psi_l) < 1.0e-15_dp, 'limited: psi_b = psi(limiter)')
            case (2)
                call require(kind == GS_FB_XPOINT .and. natural == GS_FB_XPOINT .and. &
                    pb < psi_l, 'diverted: psi_b = psi_X')
            case (3)
                call require(kind == GS_FB_XPOINT .and. natural == GS_FB_LIMITER .and. &
                    pb > psi_l, 'forced X-point level')
            end select
        end do
    end subroutine bound_selection

    subroutine band_q()
        ! q95 is the band average of q(s) = (1/2 pi) d Phi/d psi over
        ! [0.95 - w/2, 0.95 + w/2]: q_band - q(0.95) = w^2 q''/24 + O(w^4) for
        ! smooth q. Pointwise q from the contour integral oint F/(R |grad psi|)
        ! dl against the band q from the cut-cell area integrals, w = 0.08 to
        ! 0.005 (bands inside s < 1), target machine on P3. A band off its
        ! centre or a one-sided difference converges as w, the centred secant
        ! as w^2: the fitted order must exceed 1.5, between the two, and every
        ! difference lie below 2 e(0.08) (w/0.08)^2.
        integer, parameter :: nw = 5
        type(gs_free_input_t) :: input
        real(dp) :: bands(2, nw), q_band(nw), q_point(nw), w(nw), e(nw), p, se
        integer :: k, status
        call machine('target', input)
        input%order = 3
        do k = 1, nw
            w(k) = 0.08_dp/2**(k - 1)
            bands(:, k) = 0.95_dp + [-0.5_dp, 0.5_dp]*w(k)
        end do
        call gs_free_q_profile(input, bands, q_band, q_point, status, message)
        call require(status == OP_OK, 'band q status')
        if (status /= OP_OK) return
        e = abs(q_band - q_point)/abs(q_point)
        do k = 1, nw
            print '(a,f7.4,a,2es20.12,es10.2)', '[V] band width ', w(k), &
                ': q band, q pointwise, relative difference ', q_band(k), q_point(k), e(k)
        end do
        p = fitted_order(reshape(e, [nw, 1]), 1, se)
        print '(a,f6.2,a,f5.2)', '[V] band q - pointwise q, order in the band width ', p, &
            ' +- ', se
        call require(p > 1.5_dp, 'band q converges as w^2')
        call require(all(e <= 2*e(1)*(w/w(1))**2), 'band q below 2 e(w0) (w/w0)^2')
    end subroutine band_q

    pure function inverse2(a) result(b)
        real(dp), intent(in) :: a(2, 2)
        real(dp) :: b(2, 2)
        b = reshape([a(2, 2), -a(2, 1), -a(1, 2), a(1, 1)], [2, 2]) &
            /(a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1))
    end function inverse2

    ! ------------------------------------------------------------------
    ! Convergence under a caller-side refit
    ! ------------------------------------------------------------------

    subroutine convergence_group()
        ! P3 'target' machine, source vanishing at s = 1. For n = 24, 48, 96,
        ! 192 chain edges (gamma_c with n points, four samplings shifted by a
        ! quarter point each) the caller refits the chain onto the LCFS rays
        ! of the operation until it lies within 1e-3 h of the boundary. Errors
        ! of psi_s, psi_b, Ip, gaps and of their JVPs against the refitted
        ! solution on 384 edges; least-squares order over all samplings at
        ! least p less twice its standard error, and every error below
        ! 2 e_24 (24/n)^p. The design order p = 3 is the lowest order among
        ! the ingredients of these errors on P3 cells: point fluxes O(h^4), the
        ! fitted psi_a O(h^(18/5)) (milca_gs_critical_fit), and the gradient
        ! O(h^3), which enters through the crossing slopes and the moving
        ! boundary of the tangents. The JVPs are pre-asymptotic at n = 24
        ! (their error grows to n = 48), so their order and bound start at
        ! n = 48.
        integer, parameter :: nlev = 4, noff = 4, nq = 8
        character(10), parameter :: label(nq) = [character(10) :: 'psi_s', 'psi_b', &
            'Ip', 'gaps', 'd psi_s', 'd psi_b', 'd Ip', 'd gaps']
        real(dp), parameter :: design(nq) = 3.0_dp
        real(dp) :: q_ref(nq), q(nq), error(nq, nlev, noff), order(nq), bound, se
        integer :: level, o, i, first
        call refit_case(384, 0, q_ref)
        do o = 1, noff
            do level = 1, nlev
                call refit_case(24*2**(level - 1), o - 1, q)
                error(:, level, o) = abs(q - q_ref)/abs(q_ref)
                print '(a,i4,a,i1,a,8es9.2)', '[V] n=', 24*2**(level - 1), ' offset ', &
                    o - 1, ' errors ', error(:, level, o)
            end do
        end do
        do i = 1, nq
            first = merge(2, 1, i > 4)
            order(i) = fitted_order(error(i, first:, :), first, se)
            print '(a,a,a,f6.2,a,f5.2,a,f4.1)', '[V] ', label(i), ' fitted order ', &
                order(i), ' +- ', se, ', design ', design(i)
            call require(order(i) >= design(i) - 2*se, trim(label(i))//' order')
            do level = first, nlev
                bound = 2*maxval(error(i, first, :))*2.0_dp**(-design(i)*(level - first))
                call require(all(error(i, level, :) <= bound), trim(label(i))// &
                    ' below 2 e_n0 (n0/n)^p')
            end do
        end do
    end subroutine convergence_group

    real(dp) function fitted_order(error, first, se) result(p)
        ! Least-squares slope of -log2(error) against log2(n/24) and its
        ! standard error.
        real(dp), intent(in) :: error(:, :)
        integer, intent(in) :: first
        real(dp), intent(out) :: se
        real(dp) :: x(size(error)), y(size(error))
        integer :: level, o, k
        k = 0
        do o = 1, size(error, 2)
            do level = 1, size(error, 1)
                k = k + 1
                x(k) = level + first - 2
                y(k) = log(error(level, o))/log(2.0_dp)
            end do
        end do
        p = -slope(x, y)
        se = sqrt(sum((y - sum(y)/k + p*(x - sum(x)/k))**2)/(k - 2) &
            /sum((x - sum(x)/k)**2))
    end function fitted_order

    pure real(dp) function slope(x, y) result(p)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: mx, my
        mx = sum(x)/size(x); my = sum(y)/size(y)
        p = sum((x - mx)*(y - my))/sum((x - mx)**2)
    end function slope

    subroutine refit_case(n, offset, q)
        ! The refitted solution with n chain edges: psi_s(1), psi_b, Ip,
        ! gaps(1) and their tangents along a fixed law and current direction.
        integer, intent(in) :: n, offset
        real(dp), intent(out) :: q(8)
        type(gs_free_input_t) :: input
        type(gs_free_output_t) :: output, doutput
        type(gs_free_tangent_t) :: tangent
        integer :: j, pass, status
        real(dp) :: previous
        call machine('target', input)
        input%order = 3
        deallocate (input%gamma_c, input%chain)
        allocate (input%gamma_c(2, n), input%chain(2, n))
        do j = 1, n
            input%gamma_c(:, j) = [2 + cos(2*pi*(j - 1 + offset/4.0_dp)/n), &
                sin(2*pi*(j - 1 + offset/4.0_dp)/n)]
            input%chain(:, j) = [2 + 0.5_dp*cos(2*pi*(j - 1)/n), &
                0.5_dp*sin(2*pi*(j - 1)/n)]
        end do
        input%nr = n
        previous = huge(1.0_dp)
        do pass = 1, 8
            call value_ok(input, output, 'refit pass')
            if (failures /= 0) error stop 'refit'
            if (output%errors(2) < 1.0e-3_dp .or. output%errors(2) > 0.7_dp*previous) exit
            previous = output%errors(2)
            input%chain = output%lcfs
        end do
        call direction(input, 4, tangent)
        tangent%points = 0
        ! The chain nodes lie on the rays: the LCFS crossings sit next to cell
        ! vertices, and they are not compared.
        input%nr = 0
        call gs_free_jvp(input, tangent, output, doutput, status, message)
        if (status /= OP_OK) print '(a)', trim(message)
        call require(status == OP_OK, 'refitted JVP')
        print '(a,i4,a,i1,a,es9.2)', '[V] n=', n, ' passes ', pass, &
            ' chain distance/h ', output%errors(2)
        q = [output%psi_s(1), output%bound(1), output%bound(2), output%gaps(1), &
            doutput%psi_s(1), doutput%bound(1), doutput%bound(2), doutput%gaps(1)]
    end subroutine refit_case
end program test_gs_free_operation
