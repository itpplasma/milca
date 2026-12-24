module milca_nested_operation
    !! Fixed-boundary nested equilibrium (docs/spline-fourier-map.md) as one operation
    !! with value, JVP and VJP behind the C contract fortad.op.v1, so that JAX,
    !! PyTorch and Warp call it through the Python package fortad.
    !!
    !! ints nfp, mpol, ntor, mnmax, elements, degree, ncurr, nd, np, ns with
    !! mnmax = 1 + ntor + mpol (2 ntor + 1) and the modes of a VMEC wout file:
    !! m = 0 with n = 0..ntor, then m = 1..mpol with n = -ntor..ntor. Inputs, for
    !! R = sum r cos(m theta - n nfp phi), Z = sum z sin(m theta - n nfp phi):
    !!   edge_r, edge_z (mnmax)   the boundary (m), theta counterclockwise
    !!   drive (nd)               ascending powers of s: iota (ncurr = 0) or the
    !!                            enclosed toroidal current in A (ncurr = 1)
    !!   pressure (np)            ascending powers of s, Pa
    !!   phiedge                  toroidal flux of the edge, Wb
    !! Outputs on ns surfaces s_j = (j - 1)/(ns - 1), those of a wout file:
    !!   rmnc, zmns (mnmax, ns), lmns (mnmax, ns) and iotas (ns) on s_j - 1/(2 (ns - 1))
    !!   with an unused first surface.
    !!
    !! The state minimises the energy, W_y(y, data) = 0. Its derivative is the
    !! implicit one (milca_spline_fourier_sensitivity) with the exact Hessian of the
    !! returned state, and the iteration that found the state does not enter.
    use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_size_t, c_ptr, c_char, c_f_pointer
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_report_t, sf_map_eliminate_lambda, SF_OK, &
        SF_NOT_CONVERGED, SF_FOLDED
    use milca_spline_fourier_start, only: sf_map_start
    use milca_spline_fourier_surfaces, only: sf_surfaces_t, sf_to_surfaces, sf_from_surfaces, &
        sf_profile_basis
    use milca_spline_fourier_sensitivity, only: sf_linear_t, sf_data_t
    use milca_nested_solver, only: nested_options_t, nested_fixed_boundary, nested_trust_solve
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_operation_contract, only: OP_OK, OP_INVALID_INPUT, OP_NOT_CONVERGED, &
        OP_SINGULAR, OP_INTERNAL, put_message, put_description
    implicit none
    private
    public :: nested_data_t, nested_state_t, nested_grid_t
    public :: nested_value, nested_jvp, nested_vjp
    public :: milca_nested_fixed_value, milca_nested_fixed_jvp
    public :: milca_nested_fixed_vjp, milca_nested_fixed_describe
    public :: OP_OK, OP_INVALID_INPUT, OP_NOT_CONVERGED, OP_SINGULAR, OP_INTERNAL

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    character(*), parameter :: name = 'milca_nested_fixed'
    integer, parameter :: nints = 10

    type :: nested_grid_t
        integer :: nfp = 1, mpol = 1, ntor = 0, elements = 8, degree = 5
        logical :: prescribe_current = .false.
    end type nested_grid_t

    !> The inputs, a change of them or the derivatives in them.
    type :: nested_data_t
        real(dp), allocatable :: edge(:, :), drive(:), pressure(:)
        real(dp) :: phiedge = 0
    end type nested_data_t

    !> The outputs, a change of them or the derivatives in them.
    type :: nested_state_t
        real(dp), allocatable :: c(:, :, :), iotas(:)
    end type nested_state_t

contains

    subroutine nested_value(grid, data, ns, state, status, message)
        type(nested_grid_t), intent(in) :: grid
        type(nested_data_t), intent(in) :: data
        integer, intent(in) :: ns
        type(nested_state_t), intent(out) :: state
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(sf_map_t) :: map
        call solve(grid, data, map, status, message)
        if (status == OP_OK) call to_state(map, ns, state)
    end subroutine nested_value

    subroutine nested_jvp(grid, data, change, ns, state, tangent, status, message)
        type(nested_grid_t), intent(in) :: grid
        type(nested_data_t), intent(in) :: data, change
        integer, intent(in) :: ns
        type(nested_state_t), intent(out) :: state, tangent
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(sf_map_t) :: map, response
        type(sf_linear_t) :: linear
        type(sf_data_t) :: step
        call linearise(grid, data, map, linear, status, message)
        if (status /= OP_OK) return
        call to_state(map, ns, state)
        step%edge = change%edge
        step%pressure = mu0*change%pressure
        step%phiedge = change%phiedge
        if (grid%prescribe_current) then
            step%current = matmul(powers(map%rho**2, size(change%drive)), change%drive)
        else
            step%iota = change%drive
        end if
        call linear%tangent(step, response, status)
        call check_linear(status, message)
        if (status == OP_OK) call to_state(response, ns, tangent)
    end subroutine nested_jvp

    subroutine nested_vjp(grid, data, weights, gradient, status, message)
        type(nested_grid_t), intent(in) :: grid
        type(nested_data_t), intent(in) :: data
        type(nested_state_t), intent(in) :: weights
        type(nested_data_t), intent(out) :: gradient
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(sf_map_t) :: map
        type(sf_linear_t) :: linear
        type(sf_data_t) :: slope
        type(sf_surfaces_t) :: surfaces
        real(dp), allocatable :: y(:, :, :), basis(:, :), unused(:, :)
        call linearise(grid, data, map, linear, status, message)
        if (status /= OP_OK) return
        surfaces%c = weights%c
        allocate (surfaces%iota(size(weights%iotas)), surfaces%pres(size(weights%iotas)), &
            source=0.0_dp)
        call sf_from_surfaces(map, surfaces, y, slope%iota, slope%pressure)
        call sf_profile_basis(map%profile, half_mesh(size(weights%iotas)), basis, unused)
        slope%iota = matmul(weights%iotas(2:), basis)
        allocate (slope%edge(map%nmode, 2), source=0.0_dp)
        call linear%adjoint(y, slope, status)
        call check_linear(status, message)
        if (status /= OP_OK) return
        gradient%edge = slope%edge
        gradient%pressure = mu0*slope%pressure
        gradient%phiedge = slope%phiedge
        if (grid%prescribe_current) then
            gradient%drive = matmul(slope%current, powers(map%rho**2, size(data%drive)))
        else
            gradient%drive = slope%iota
        end if
    end subroutine nested_vjp

    subroutine solve(grid, data, map, status, message)
        type(nested_grid_t), intent(in) :: grid
        type(nested_data_t), intent(in) :: data
        type(sf_map_t), intent(out) :: map
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(toroidal_profile_t) :: profile
        type(nested_options_t) :: options
        type(sf_map_report_t) :: report
        real(dp), allocatable :: boundary(:, :, :)
        integer :: k, local
        message = ''
        status = OP_INVALID_INPUT
        if (.not. all(ieee_is_finite(data%edge)) .or. .not. all(ieee_is_finite(data%drive)) .or. &
            .not. all(ieee_is_finite(data%pressure)) .or. .not. ieee_is_finite(data%phiedge)) then
            message = name//': an input is not finite'
            return
        end if
        if (.not. abs(data%phiedge) > 0) then
            message = name//': phiedge is zero'
            return
        end if
        call sf_map_init(map, grid%nfp, grid%mpol, grid%ntor, grid%elements, grid%degree, 0, 0, 0, &
            local, harmonic=.true.)
        if (local /= SF_OK) then
            message = name//': the grid is invalid'
            return
        end if
        if (size(data%edge, 1) /= map%nmode) then
            message = name//': mnmax is not 1 + ntor + mpol (2 ntor + 1)'
            return
        end if
        if (abs(data%edge(1, 2)) > 0) then
            message = name//': edge_z of m = n = 0 multiplies sin(0) and must be zero'
            return
        end if
        if (enclosed_area(map, data%edge) <= 0) then
            message = name//': theta must run counterclockwise in the (R, Z) plane'
            return
        end if
        if (grid%prescribe_current) then
            profile%iota = [0.0_dp]
        else
            profile%iota = data%drive
        end if
        profile%pressure = mu0*data%pressure
        call sf_map_set_profiles(map, profile, data%phiedge)
        allocate (boundary(4, -grid%ntor:grid%ntor, 0:grid%mpol), source=0.0_dp)
        do k = 1, map%nmode
            boundary(1, map%n(k), map%m(k)) = data%edge(k, 1)
            boundary(4, map%n(k), map%m(k)) = data%edge(k, 2)
        end do
        call sf_map_set_boundary(map, boundary, grid%ntor, local)
        if (local /= SF_OK) then
            message = name//': the boundary is invalid'
            return
        end if
        call sf_map_start(map, local, message)
        if (local /= SF_OK) return
        if (grid%prescribe_current) map%current_target = &
            matmul(powers(map%rho**2, size(data%drive)), data%drive)
        options%tolerance = 1e-11_dp
        if (grid%prescribe_current) then
            call nested_trust_solve(map, options, options%tolerance, -1.0_dp, report, local)
            ! The trust region stalls where the gradient reaches its roundoff floor.
            if (local == SF_NOT_CONVERGED .and. report%gradient <= 1e-9_dp &
                *report%initial_gradient) local = SF_OK
            if (local == SF_OK) call sf_map_eliminate_lambda(map, local)
        else
            call nested_fixed_boundary(map, options, report, local)
        end if
        status = OP_NOT_CONVERGED
        select case (local)
        case (SF_OK)
            status = OP_OK
        case (SF_NOT_CONVERGED)
            message = name//': the equilibrium did not converge'
        case (SF_FOLDED)
            message = name//': the flux surfaces overlap'
        case default
            message = name//': no minimum of the energy at these modes and elements'
        end select
    end subroutine solve

    subroutine linearise(grid, data, map, linear, status, message)
        type(nested_grid_t), intent(in) :: grid
        type(nested_data_t), intent(in) :: data
        type(sf_map_t), intent(out) :: map
        type(sf_linear_t), intent(out) :: linear
        integer, intent(out) :: status
        character(*), intent(out) :: message
        call solve(grid, data, map, status, message)
        if (status /= OP_OK) return
        call linear%init(map, status)
        call check_linear(status, message)
    end subroutine linearise

    subroutine check_linear(status, message)
        integer, intent(inout) :: status
        character(*), intent(inout) :: message
        if (status /= SF_OK) message = name//': the Hessian of the equilibrium is singular'
        status = merge(OP_OK, OP_SINGULAR, status == SF_OK)
    end subroutine check_linear

    subroutine to_state(map, ns, state)
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: ns
        type(nested_state_t), intent(out) :: state
        type(sf_surfaces_t) :: surfaces
        real(dp) :: s(ns - 1), pressure, unused
        integer :: j
        call sf_to_surfaces(map, ns, surfaces)
        call move_alloc(surfaces%c, state%c)
        allocate (state%iotas(ns), source=0.0_dp)
        s = half_mesh(ns)
        do j = 2, ns
            call map%profile%evaluate(s(j - 1), state%iotas(j), pressure, unused)
        end do
    end subroutine to_state

    pure function half_mesh(ns) result(s)
        integer, intent(in) :: ns
        real(dp) :: s(ns - 1)
        integer :: j
        s = [((j - 0.5_dp)/(ns - 1), j=1, ns - 1)]
    end function half_mesh

    pure function powers(s, n) result(basis)
        !! s**(k - 1) in column k
        real(dp), intent(in) :: s(:)
        integer, intent(in) :: n
        real(dp) :: basis(size(s), n)
        integer :: k
        basis(:, 1) = 1
        do k = 2, n
            basis(:, k) = basis(:, k - 1)*s
        end do
    end function powers

    pure real(dp) function enclosed_area(map, edge) result(area)
        !! (1/2 pi) times the oriented section area averaged over phi:
        !! the mean of R dZ/dtheta over both angles.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: edge(:, :)
        area = sum(map%m*edge(:, 1)*edge(:, 2))/2
    end function enclosed_area

    ! C entry points of the contract fortad.op.v1 ----------------------------

    integer(c_int) function milca_nested_fixed_value(ints, inputs, outputs, message, &
            capacity) bind(c, name='milca_nested_fixed_value') result(code)
        integer(c_int64_t), intent(in) :: ints(*)
        type(c_ptr), intent(in) :: inputs(*), outputs(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(nested_state_t) :: state
        character(256) :: text
        integer :: status
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        call nested_value(grid_of(ints), read_data(ints, inputs), int(ints(10)), state, status, text)
        if (status == OP_OK) call write_state(ints, state, outputs)
        code = status
        call put_message(message, capacity, text)
    end function milca_nested_fixed_value

    integer(c_int) function milca_nested_fixed_jvp(ints, inputs, tangents, outputs, &
            output_tangents, message, capacity) bind(c, name='milca_nested_fixed_jvp') &
            result(code)
        integer(c_int64_t), intent(in) :: ints(*)
        type(c_ptr), intent(in) :: inputs(*), tangents(*), outputs(*), output_tangents(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(nested_state_t) :: state, tangent
        character(256) :: text
        integer :: status
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        call nested_jvp(grid_of(ints), read_data(ints, inputs), read_data(ints, tangents), &
            int(ints(10)), state, tangent, status, text)
        if (status == OP_OK) then
            call write_state(ints, state, outputs)
            call write_state(ints, tangent, output_tangents)
        end if
        code = status
        call put_message(message, capacity, text)
    end function milca_nested_fixed_jvp

    integer(c_int) function milca_nested_fixed_vjp(ints, inputs, cotangents, &
            input_cotangents, message, capacity) bind(c, name='milca_nested_fixed_vjp') &
            result(code)
        integer(c_int64_t), intent(in) :: ints(*)
        type(c_ptr), intent(in) :: inputs(*), cotangents(*), input_cotangents(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        type(nested_state_t) :: weights
        type(nested_data_t) :: gradient
        real(dp), pointer :: r(:), z(:), drive(:), pressure(:), phiedge(:)
        real(dp), pointer :: c(:, :), iotas(:)
        character(256) :: text
        integer :: status, f
        code = OP_INVALID_INPUT
        if (.not. sizes_ok(ints, message, capacity)) return
        allocate (weights%c(ints(4), ints(10), 3))
        do f = 1, 3
            call c_f_pointer(cotangents(f), c, [ints(4), ints(10)])
            weights%c(:, :, f) = c
        end do
        call c_f_pointer(cotangents(4), iotas, [ints(10)])
        weights%iotas = iotas
        call nested_vjp(grid_of(ints), read_data(ints, inputs), weights, gradient, status, text)
        if (status == OP_OK) then
            call data_pointers(ints, input_cotangents, r, z, drive, pressure, phiedge)
            r = gradient%edge(:, 1); z = gradient%edge(:, 2)
            drive = gradient%drive; pressure = gradient%pressure
            phiedge = gradient%phiedge
        end if
        code = status
        call put_message(message, capacity, text)
    end function milca_nested_fixed_vjp

    integer(c_int) function milca_nested_fixed_describe(buffer, capacity, required) &
            bind(c, name='milca_nested_fixed_describe') result(code)
        character(kind=c_char), intent(out) :: buffer(*)
        integer(c_size_t), value :: capacity
        integer(c_size_t), intent(out) :: required
        character(*), parameter :: nl = achar(10)
        character(*), parameter :: text = 'fortad.op.v1'//nl//'op '//name//nl//'version 1'//nl// &
            'int nfp'//nl//'int mpol'//nl//'int ntor'//nl//'int mnmax'//nl//'int elements'//nl// &
            'int degree'//nl//'int ncurr'//nl//'int nd'//nl//'int np'//nl//'int ns'//nl// &
            'in edge_r real64 mnmax'//nl//'in edge_z real64 mnmax'//nl//'in drive real64 nd'//nl// &
            'in pressure real64 np'//nl//'in phiedge real64 1'//nl// &
            'out rmnc real64 mnmax,ns'//nl//'out zmns real64 mnmax,ns'//nl// &
            'out lmns real64 mnmax,ns'//nl//'out iotas real64 ns'//nl//'end'//nl
        code = put_description(text, buffer, capacity, required)
    end function milca_nested_fixed_describe

    logical function sizes_ok(ints, message, capacity) result(ok)
        integer(c_int64_t), intent(in) :: ints(*)
        character(kind=c_char), intent(out) :: message(*)
        integer(c_size_t), value :: capacity
        ok = all(ints(:nints) <= 100000) .and. ints(1) >= 1 .and. ints(2) >= 1 .and. &
            ints(3) >= 0 .and. ints(5) >= 2 .and. ints(6) >= 1 .and. ints(8) >= 1 .and. &
            ints(9) >= 1 .and. ints(10) >= 2
        if (ok) ok = ints(4) == 1 + ints(3) + ints(2)*(2*ints(3) + 1) .and. &
            (ints(7) == 0 .or. ints(7) == 1)
        if (.not. ok) call put_message(message, capacity, name//': need nfp, mpol, degree, nd, ' &
            //'np >= 1, ntor >= 0, elements, ns >= 2, ncurr 0 or 1 and ' &
            //'mnmax = 1 + ntor + mpol (2 ntor + 1)')
    end function sizes_ok

    pure function grid_of(ints) result(grid)
        integer(c_int64_t), intent(in) :: ints(*)
        type(nested_grid_t) :: grid
        grid = nested_grid_t(int(ints(1)), int(ints(2)), int(ints(3)), int(ints(5)), &
            int(ints(6)), ints(7) == 1)
    end function grid_of

    subroutine data_pointers(ints, arrays, r, z, drive, pressure, phiedge)
        integer(c_int64_t), intent(in) :: ints(*)
        type(c_ptr), intent(in) :: arrays(*)
        real(dp), pointer, intent(out) :: r(:), z(:), drive(:), pressure(:), phiedge(:)
        call c_f_pointer(arrays(1), r, [ints(4)])
        call c_f_pointer(arrays(2), z, [ints(4)])
        call c_f_pointer(arrays(3), drive, [ints(8)])
        call c_f_pointer(arrays(4), pressure, [ints(9)])
        call c_f_pointer(arrays(5), phiedge, [1])
    end subroutine data_pointers

    function read_data(ints, arrays) result(data)
        integer(c_int64_t), intent(in) :: ints(*)
        type(c_ptr), intent(in) :: arrays(*)
        type(nested_data_t) :: data
        real(dp), pointer :: r(:), z(:), drive(:), pressure(:), phiedge(:)
        call data_pointers(ints, arrays, r, z, drive, pressure, phiedge)
        allocate (data%edge(size(r), 2))
        data%edge(:, 1) = r; data%edge(:, 2) = z
        data%drive = drive; data%pressure = pressure
        data%phiedge = phiedge(1)
    end function read_data

    subroutine write_state(ints, state, arrays)
        integer(c_int64_t), intent(in) :: ints(*)
        type(nested_state_t), intent(in) :: state
        type(c_ptr), intent(in) :: arrays(*)
        real(dp), pointer :: c(:, :), iotas(:)
        integer :: f
        do f = 1, 3
            call c_f_pointer(arrays(f), c, [ints(4), ints(10)])
            c = state%c(:, :, f)
        end do
        call c_f_pointer(arrays(4), iotas, [ints(10)])
        iotas = state%iotas
    end subroutine write_state
end module milca_nested_operation
