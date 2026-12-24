program test_nested_operation
    ! The operation milca_nested_fixed with prescribed iota and prescribed current
    ! (argument): its boundary and iota against the input, its JVP against differences
    ! of fourth order of the re-solved equilibrium for each input, its VJP against the
    ! JVP, and its error codes through the C entries.
    use, intrinsic :: iso_c_binding, only: c_int64_t, c_size_t, c_ptr, c_loc, c_char, &
        c_null_char
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_nested_operation, only: nested_grid_t, nested_data_t, nested_state_t, &
        nested_value, nested_jvp, nested_vjp, milca_nested_fixed_value, &
        milca_nested_fixed_describe, OP_OK, OP_INVALID_INPUT, OP_NOT_CONVERGED
    implicit none
    character(8), parameter :: groups(5) = [character(8) :: 'edge', 'drive', 'pressure', &
        'flux', 'all']
    integer, parameter :: mpol = 4, ntor = 1, mnmax = 1 + ntor + mpol*(2*ntor + 1), ns = 21
    ! Index of (m, n) = (1, -1), (1, 0), (1, 1) behind (0, 0), (0, 1)
    integer, parameter :: m1 = 3
    real(dp), parameter :: h = 2e-3_dp
    type(nested_grid_t) :: grid
    type(nested_data_t) :: data, change, gradient
    type(nested_state_t) :: base, state, tangent, up, down, up2, down2, weights
    character(256) :: message
    character(8) :: argument
    real(dp) :: error(2), along, product, scale
    integer :: status, k, j

    call get_command_argument(1, argument)
    grid = nested_grid_t(nfp=2, mpol=mpol, ntor=ntor, elements=5, degree=5, &
        prescribe_current=argument == 'current')
    allocate (data%edge(mnmax, 2), source=0.0_dp)
    data%edge(1, 1) = 5; data%edge(2, :) = [0.12_dp, 0.1_dp]
    data%edge(m1 + 1, :) = [1.0_dp, 1.2_dp]
    data%edge(m1, :) = [0.1_dp, -0.08_dp]
    data%edge(m1 + 4, :) = [0.06_dp, 0.0_dp]
    data%drive = [0.45_dp, 0.12_dp]
    if (grid%prescribe_current) data%drive = [0.0_dp, 2.4e6_dp, -1.0e6_dp]
    data%pressure = [2e4_dp, -1e4_dp, -1e4_dp]
    data%phiedge = 6

    call nested_value(grid, data, ns, base, status, message)
    call require(status == OP_OK, 'value: '//trim(message))
    call require(maxval(abs(base%c(:, ns, 1:2) - data%edge)) < 1e-14_dp, 'edge of the state')
    if (.not. grid%prescribe_current) call require(maxval(abs(base%iotas(2:) &
        - [(0.45_dp + 0.12_dp*(j - 0.5_dp)/(ns - 1), j=1, ns - 1)])) < 1e-14_dp, 'iota')

    allocate (weights%c(mnmax, ns, 3), weights%iotas(ns))
    weights%c = reshape([(sin(0.4_dp + 1.7_dp*k), k=1, size(weights%c))], shape(weights%c))
    weights%iotas = [(cos(2.1_dp*k), k=1, ns)]
    call nested_vjp(grid, data, weights, gradient, status, message)
    call require(status == OP_OK, 'vjp: '//trim(message))
    do k = 1, size(groups)
        call direction(k)
        call nested_jvp(grid, data, change, ns, state, tangent, status, message)
        call require(status == OP_OK, 'jvp: '//trim(message))
        call require(all(state%c == base%c) .and. all(state%iotas == base%iotas), &
            'value of the jvp')
        up = moved(h); down = moved(-h); up2 = moved(2*h); down2 = moved(-2*h)
        scale = maxval(abs(tangent%c))
        error(1) = maxval(abs(tangent%c - (8*(up%c - down%c) - (up2%c - down2%c))/(12*h)))/scale
        error(2) = maxval(abs(tangent%iotas - (8*(up%iotas - down%iotas) &
            - (up2%iotas - down2%iotas))/(12*h)))/max(maxval(abs(tangent%iotas)), scale)
        along = sum(weights%c*tangent%c) + sum(weights%iotas*tangent%iotas)
        product = sum(gradient%edge*change%edge) + sum(gradient%drive*change%drive) &
            + sum(gradient%pressure*change%pressure) + gradient%phiedge*change%phiedge
        print '(a,3es10.2)', groups(k)//' JVP of the harmonics and iota, VJP: ', error, &
            abs(product/along - 1)
        call require(all(error < 1e-7_dp), 'jvp against differences: '//groups(k))
        call require(abs(product/along - 1) < 1e-9_dp, 'vjp against jvp: '//groups(k))
    end do
    call check_errors()
    print '(a)', 'PASS nested equilibrium operation'

contains

    subroutine direction(group)
        integer, intent(in) :: group
        integer :: i
        change = data
        change%edge = 0; change%drive = 0; change%pressure = 0; change%phiedge = 0
        if (any(group == [1, 5])) then
            do i = 1, m1 + 5
                change%edge(i, 1) = 0.1_dp - 0.02_dp*i
                if (i > 1) change%edge(i, 2) = 0.05_dp + 0.01_dp*i
            end do
        end if
        if (any(group == [2, 5])) change%drive = data%drive*[(0.5_dp - 0.3_dp*i, &
            i=1, size(data%drive))]
        if (any(group == [3, 5])) change%pressure = [1e4_dp, 2e4_dp, -3e4_dp]
        if (any(group == [4, 5])) change%phiedge = 0.5_dp
    end subroutine direction

    function moved(step) result(result)
        real(dp), intent(in) :: step
        type(nested_state_t) :: result
        type(nested_data_t) :: other
        other = data
        other%edge = data%edge + step*change%edge
        other%drive = data%drive + step*change%drive
        other%pressure = data%pressure + step*change%pressure
        other%phiedge = data%phiedge + step*change%phiedge
        call nested_value(grid, other, ns, result, status, message)
        call require(status == OP_OK, 'moved: '//trim(message))
    end function moved

    subroutine check_errors()
        type(nested_data_t) :: bad
        integer(c_int64_t) :: ints(10)
        type(c_ptr) :: none(5)
        character(kind=c_char) :: text(256), buffer(1024)
        integer(c_size_t) :: required
        bad = data; bad%edge(:, 2) = -bad%edge(:, 2)
        call nested_value(grid, bad, ns, state, status, message)
        call require(status == OP_INVALID_INPUT, 'clockwise theta')
        bad = data; bad%phiedge = 0
        call nested_value(grid, bad, ns, state, status, message)
        call require(status == OP_INVALID_INPUT, 'zero flux')
        bad = data; bad%edge = bad%edge(:mnmax - 1, :)
        call nested_value(grid, bad, ns, state, status, message)
        call require(status == OP_INVALID_INPUT, 'missing mode')
        ! A figure of eight as boundary has no nested surfaces.
        bad = data; bad%edge(m1 + 4, :) = [0.0_dp, 3.0_dp]
        call nested_value(grid, bad, ns, state, status, message)
        call require(status == OP_NOT_CONVERGED .or. status == OP_INVALID_INPUT, 'crossing boundary')
        ints = [2, 4, 1, 13, 5, 5, 0, 2, 3, 21]
        status = milca_nested_fixed_value(ints, none, none, text, 256_c_size_t)
        call require(status == OP_INVALID_INPUT .and. text(1) /= c_null_char, 'C entry sizes')
        status = milca_nested_fixed_describe(buffer, 1024_c_size_t, required)
        call require(status == 0 .and. index(transfer(buffer(:required - 1), &
            repeat(' ', int(required) - 1)), 'out lmns real64 mnmax,ns') > 0, 'describe')
    end subroutine check_errors

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'FAIL '//what
        error stop 1
    end subroutine require
end program test_nested_operation
