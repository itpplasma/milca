program test_coil_pullback
    ! Transposes that lead from an observable of a free-boundary equilibrium to the
    ! shape and currents of the coils: coil_set_b_pullback against differences of the
    ! field of moved coils, sf_external_pullback against sf_external_load.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_jacobian, &
        coil_set_b_pullback
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, SF_OK
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_vacuum_init, &
        sf_direct_field_t, sf_external_load, sf_external_pullback
    implicit none
    integer, parameter :: npts(3) = [4, 4, 24]
    real(dp), parameter :: pi = acos(-1.0_dp), amps(3) = [2e5_dp, 2e5_dp, 7e5_dp]
    real(dp) :: points(3, sum(npts)), motion(3, sum(npts)), damps(3), angle
    integer :: i
    do i = 1, 4
        points(:, i) = [merge(4.5_dp, 6.5_dp, i == 1 .or. i == 4), &
            merge(-1.0_dp, 1.0_dp, i < 3), 0.0_dp]
        points(:, 4 + i) = [-points(1:2, i), 0.0_dp]
    end do
    do i = 1, 24
        angle = 2*pi*(i - 1)/24
        points(:, 8 + i) = [6*cos(angle), 6*sin(angle), 4.0_dp]
    end do
    ! A motion with the two field periods of the coils
    do i = 1, 4
        motion(:, i) = [0.1_dp*i, 0.3_dp - 0.1_dp*i, 0.05_dp*i**2]
        motion(:, 4 + i) = [-motion(1:2, i), motion(3, i)]
    end do
    do i = 1, 12
        motion(:, 8 + i) = [0.2_dp*sin(1.0_dp*i), 0.1_dp*cos(2.0_dp*i), 0.03_dp*i]
        motion(:, 20 + i) = [-motion(1:2, 8 + i), motion(3, 8 + i)]
    end do
    damps = [1e4_dp, 1e4_dp, -3e4_dp]
    call field_transpose()
    call boundary_transpose()
    print '(a)', 'PASS transposes from the boundary force to the coils'
contains
    function moved(step) result(set)
        real(dp), intent(in) :: step
        type(coil_set_t) :: set
        integer :: status
        call coil_set_from_polylines(set, npts, points + step*motion, status=status)
        if (status /= 0) error stop 'coils'
    end function moved

    subroutine field_transpose()
        ! Points near a long segment (inside the ball over it) and far from it
        integer, parameter :: n = 5
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: p(3, n), a(3, n), m(3, 3, n), current(3), shape_(3, size(points, 2))
        real(dp) :: product, difference
        integer :: k
        p = reshape([5.5_dp, -0.9_dp, 0.2_dp, 3.0_dp, 0.4_dp, 0.3_dp, 5.0_dp, 0.0_dp, 0.1_dp, &
            0.3_dp, 0.2_dp, 3.9_dp, -8.0_dp, 5.0_dp, 1.0_dp], [3, n])
        a = reshape([(cos(1.7_dp*k), k=1, 3*n)], [3, n])
        m = reshape([(sin(0.9_dp*k), k=1, 9*n)], [3, 3, n])
        call coil_set_b_pullback(moved(0.0_dp), amps, p, a, m, current, shape_)
        product = dot_product(current, damps) + sum(shape_*motion)
        difference = (8*(functional(h, p, a, m) - functional(-h, p, a, m)) &
            - (functional(2*h, p, a, m) - functional(-2*h, p, a, m)))/(12*h)
        print '(a,2es22.14)', 'field of moved coils', product, difference
        if (.not. abs(product/difference - 1) < 1e-9_dp) error stop 'coil pullback'
    end subroutine field_transpose

    real(dp) function functional(step, p, a, m)
        real(dp), intent(in) :: step, p(:, :), a(:, :), m(:, :, :)
        type(coil_set_t) :: set
        real(dp) :: b(3), jac(3, 3)
        integer :: j
        set = moved(step)
        functional = 0
        do j = 1, size(p, 2)
            call coil_set_b_jacobian(set, amps + step*damps, p(:, j), b, jac)
            functional = functional + dot_product(a(:, j), b) + sum(m(:, :, j)*jac)
        end do
    end function functional

    subroutine boundary_transpose()
        type(sf_map_t) :: map
        type(sf_vacuum_t) :: vac
        type(sf_direct_field_t) :: field, change
        real(dp) :: boundary(4, -1:1, 0:1), axis(3, 64), current(3), shape_(3, size(points, 2))
        real(dp), allocatable :: load(:, :), v(:, :), x(:, :), a(:, :), m(:, :, :)
        real(dp) :: circulation, forward, backward
        real(dp), parameter :: change_of_circulation = 0.3_dp, h = 1e-3_dp, weight(2) = [8, -1]
        integer :: status, k
        call sf_map_init(map, 2, 3, 1, 5, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= SF_OK) error stop 'map'
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        boundary(1, 1, 1) = 0.1_dp; boundary(4, 1, 1) = -0.1_dp
        call sf_map_set_boundary(map, boundary, 1, status)
        if (status /= SF_OK) error stop 'boundary'
        map%fixed(map%nbasis, :, 1:2) = .false.; map%fixed(map%nbasis, 1, 2) = .true.
        field%coils = moved(0.0_dp); field%weight = amps; field%wire = 3
        allocate (field%y(3, 0), field%q(0))
        do k = 1, 64
            axis(:, k) = 3*[cos(2*pi*(k - 1)/64), sin(2*pi*(k - 1)/64), 0.0_dp]
        end do
        call sf_vacuum_init(vac, map, field, axis, status)
        if (status /= SF_OK) error stop 'vacuum'
        vac%nystrom_grid = [24, 16]; vac%circulation = 1.4_dp
        allocate (load(map%nmode, 2), v(map%nmode, 2))
        v = reshape([(cos(2.3_dp*k), k=1, 2*map%nmode)], shape(v))
        call sf_external_pullback(vac, map, v, x, a, m, circulation, status)
        if (status /= SF_OK) error stop 'boundary pullback'
        call coil_set_b_pullback(field%coils, amps, x, a, m, current, shape_)
        ! Currents alone, against the load of the same coils with changed currents
        change = field; change%weight = damps; change%wire = 0
        call sf_external_load(vac, map, change, change_of_circulation, load, status)
        if (status /= SF_OK) error stop 'load'
        forward = sum(v*load)
        backward = dot_product(current, damps) + circulation*change_of_circulation
        print '(a,2es22.14)', 'boundary force, currents', forward, backward
        if (.not. abs(backward/forward - 1) < 1e-10_dp) error stop 'transpose in the currents'
        ! Shape: the load is linear in the field, so its difference over moved coils is
        ! the load of the difference
        change%weight = amps
        forward = 0
        do k = 1, 2
            change%coils = moved(k*h)
            call sf_external_load(vac, map, change, 0.0_dp, load, status)
            forward = forward + weight(k)*sum(v*load)/(12*h)
            change%coils = moved(-k*h)
            call sf_external_load(vac, map, change, 0.0_dp, load, status)
            forward = forward - weight(k)*sum(v*load)/(12*h)
        end do
        backward = sum(shape_*motion)
        print '(a,2es22.14)', 'boundary force, shape   ', forward, backward
        if (.not. abs(backward/forward - 1) < 1e-9_dp) error stop 'transpose in the shape'
    end subroutine boundary_transpose
end program test_coil_pullback
