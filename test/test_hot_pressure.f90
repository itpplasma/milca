program test_hot_pressure
    ! Anisotropic pressure of a nested equilibrium (docs/spline-fourier-map.md).
    ! closure: both pressures against velocity integrals of the distribution
    !   F = exp(-mu B_c/T_perp - |E - mu B_c|/T_par), on both sides of B_c.
    ! isotropic: with T_perp = T_par and B > B_c everywhere the pressure is that of a plasma p(s).
    ! balance: the divergence of the stress tensor (p + p_perp + B^2/2) I - (1 - (p_par - p_perp)/B^2) B B
    !   in Cartesian components, from points of the solved map by differences of fourth order,
    !   falls with the resolution of the map.
    ! derivatives: a linear functional of the state in all data, by the adjoint, the tangent and
    !   differences of solved equilibria.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_hot_pressure, only: hot_pressure_t
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial, sf_map_solve, sf_map_report_t, &
        sf_map_point
    use milca_spline_fourier_sensitivity, only: sf_data_t, sf_linear_t
    implicit none
    type(hot_pressure_t) :: hot
    type(sf_data_t) :: change
    real(dp) :: ellipse = 0.1_dp, iota(2) = [0.42_dp, 0.06_dp]
    hot%profile = [0.02_dp, -0.02_dp]; hot%anisotropy = 3; hot%critical_field = 0.95_dp
    call closure()
    call isotropic()
    call balance()
    call derivatives()
    print '(a)', 'PASS anisotropic pressure of a nested equilibrium'
contains
    subroutine closure()
        real(dp), parameter :: fields(5) = [0.4_dp, 0.7_dp, 0.97_dp, 1.2_dp, 2.5_dp]
        type(hot_pressure_t) :: species
        real(dp) :: h, he, hee, unit(2), p(2), e
        integer :: i, j
        do j = 1, 2
            species%profile = [1.0_dp]
            species%anisotropy = merge(3.0_dp, 0.4_dp, j == 1); species%critical_field = 1.7_dp
            unit = moments(species%anisotropy, 1.0_dp)
            do i = 1, size(fields)
                p = moments(species%anisotropy, fields(i))/unit(1)
                e = (fields(i)*species%critical_field)**2/2
                call species%parallel(1.0_dp, e, 1.0_dp, h, he, hee)
                print '(a,2f6.2,4f12.8)', 'closure, T ratio and B/Bc ', species%anisotropy, fields(i), &
                    h, p(1), h - 2*e*he, p(2)
                if (maxval(abs([h, h - 2*e*he] - p)) > 1e-8_dp*maxval(p)) error stop 'closure'
            end do
        end do
    end subroutine closure

    function moments(t, b) result(p)
        ! p_par and p_perp for T_par = B_c = 1 up to a common factor. The energy integral is
        ! E^(3/2) exp(-E c), c = L/t + |1 - L|, L = mu/E = (1 - s^2)/b. Simpson's rule in s.
        real(dp), intent(in) :: t, b
        real(dp) :: p(2), ends(0:2), s, l, c, w
        integer, parameter :: n = 2000
        integer :: i, part
        ends = [0.0_dp, sqrt(max(1 - b, 0.0_dp)), 1.0_dp]
        p = 0
        do part = 1, 2
            do i = 0, n
                s = ends(part - 1) + (ends(part) - ends(part - 1))*i/n
                l = (1 - s**2)/b; c = l/t + abs(1 - l)
                w = merge(1, merge(4, 2, mod(i, 2) == 1), i == 0 .or. i == n)*(ends(part) - ends(part - 1))/(3*n)
                p = p + w*c**(-2.5_dp)*[2*s**2, l*b]
            end do
        end do
    end function moments

    subroutine solve(map, modes, elements, step, species, pressure)
        type(sf_map_t), intent(out) :: map
        integer, intent(in) :: modes(2), elements
        real(dp), intent(in) :: step
        type(hot_pressure_t), intent(in), optional :: species
        real(dp), intent(in), optional :: pressure(:)
        type(toroidal_profile_t) :: profile
        type(hot_pressure_t) :: other
        type(sf_map_report_t) :: report
        real(dp) :: boundary(4, -1:1, 0:1), raxis(0:modes(2)), zaxis(0:modes(2)), flux
        integer :: status
        call sf_map_init(map, 2, modes(1), modes(2), elements, 4, 0, 0, 0, status, harmonic=.true.)
        if (status /= 0) error stop 'init'
        profile%iota = iota; profile%pressure = [0.01_dp, -0.01_dp]
        if (present(pressure)) profile%pressure = pressure
        boundary = 0; flux = 3
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        boundary(1, 1, 1) = ellipse; boundary(4, 1, 1) = -ellipse
        call sf_map_set_boundary(map, boundary, 1, status)
        if (status /= 0) error stop 'boundary'
        if (abs(step) > 0) then
            profile%iota = profile%iota + step*change%iota
            profile%pressure = profile%pressure + step*change%pressure
            map%y(map%nbasis, :, 1:2) = map%y(map%nbasis, :, 1:2) + step*change%edge
            flux = flux + step*change%phiedge
        end if
        if (present(species)) then
            other = species
            if (abs(step) > 0) other%profile = other%profile + step*change%hot
            call sf_map_set_profiles(map, profile, flux, other)
        else
            call sf_map_set_profiles(map, profile, flux)
        end if
        call sf_map_centroid_axis(map, raxis, zaxis)
        call sf_map_initial(map, raxis, zaxis, status)
        if (status /= 0) error stop 'start'
        call sf_map_solve(map, 1e-12_dp, 100, report, status)
        if (status /= 0) then
            print *, 'solve', status, report%iterations, report%gradient, report%initial_gradient
            error stop 'equilibrium'
        end if
    end subroutine solve

    subroutine isotropic()
        type(sf_map_t) :: one, two
        type(hot_pressure_t) :: species
        real(dp) :: change_of
        species%profile = [0.02_dp, -0.02_dp]; species%critical_field = 0.05_dp
        call solve(one, [3, 1], 4, 0.0_dp, species)
        call solve(two, [3, 1], 4, 0.0_dp, pressure=[0.03_dp, -0.03_dp])
        change_of = maxval(abs(one%y - two%y))
        call solve(two, [3, 1], 4, 0.0_dp)
        print '(a,2es10.2)', 'isotropic limit: difference of the maps, effect of the pressure', change_of, &
            maxval(abs(one%y - two%y))
        if (change_of > 1e-10_dp) error stop 'isotropic limit'
    end subroutine isotropic

    subroutine balance()
        ! m, n and radial elements
        integer, parameter :: tokamak(3, 3) = reshape([4, 1, 6, 6, 1, 8, 8, 1, 10], [3, 3]), &
            stellarator(3, 3) = reshape([5, 3, 6, 7, 3, 9, 10, 3, 14], [3, 3])
        type(sf_map_t) :: map
        type(hot_pressure_t) :: species
        real(dp) :: residual(3), plain, usual(2)
        integer :: k, side, mesh(3)
        ! B on one side of B_c, where the closure is analytic. Across B_c it has a singular third
        ! derivative. The third case is a stellarator without resonances of low order, whose
        ! singular currents would end the convergence.
        species = hot; usual = iota
        do side = 1, 3
            ellipse = merge(0.1_dp, 0.0_dp, side == 3)
            if (side == 3) iota = [0.447_dp, 0.012_dp]
            species%critical_field = merge(2.0_dp, 0.3_dp, side == 2)
            do k = 1, 3
                mesh = merge(stellarator(:, k), tokamak(:, k), side == 3)
                call solve(map, mesh(1:2), mesh(3), 0.0_dp, species)
                residual(k) = force(map, species)
            end do
            ! The equilibrium with an isotropic pressure instead is no solution.
            call solve(map, mesh(1:2), mesh(3), 0.0_dp, pressure=[0.03_dp, -0.03_dp])
            plain = force(map, species)
            print '(a,3es10.2,a,es10.2)', 'balance: force over grad B^2/2', residual, &
                ', isotropic state', plain
            if (residual(3) > 1e-3_dp .or. residual(3) > 0.4_dp*residual(2)) error stop 'force balance'
            if (plain < 30*residual(3)) error stop 'the balance does not see the anisotropy'
        end do
        iota = usual
    end subroutine balance

    real(dp) function force(map, species)
        ! Root mean square over points in the volume
        type(sf_map_t), intent(in) :: map
        type(hot_pressure_t), intent(in) :: species
        real(dp), parameter :: h = 2e-3_dp, weight(-2:2) = [1, -8, 0, 8, -1]/12.0_dp
        real(dp) :: u(3), at(3), div(3), grad(3), flow(3, 3), energy, square(2), volume
        integer :: i, j, k, axis, step
        square = 0
        do i = 1, 3
            do j = 1, 5
                do k = 1, 3
                    u = [0.25_dp*i, 1.2_dp*j, 0.9_dp*k]
                    div = 0; grad = 0
                    do axis = 1, 3
                        do step = -2, 2
                            at = u; at(axis) = at(axis) + step*h
                            call stress(map, species, at, flow, energy, volume)
                            div = div + weight(step)*flow(:, axis)/h
                            grad(axis) = grad(axis) + weight(step)*energy/h
                        end do
                    end do
                    call stress(map, species, u, flow, energy, volume)
                    ! |grad| is that of B^2/2 per radian and radius, the minor radius is 1.
                    square = square + [sum((div/volume)**2), sum(grad**2)]
                end do
            end do
        end do
        force = sqrt(square(1)/square(2))
    end function force

    subroutine stress(map, species, u, flow, energy, volume)
        ! flow(:, a) = T . (e_b x e_c), the flux of the stress through the coordinate surfaces
        type(sf_map_t), intent(in) :: map
        type(hot_pressure_t), intent(in) :: species
        real(dp), intent(in) :: u(3)
        real(dp), intent(out) :: flow(3, 3), energy, volume
        real(dp) :: x(3), b(3), jac, v(10), e(3, 3), t(3, 3), frame(3, 3), normal(3, 3), h, he, hee, p, unused(2)
        integer :: status, i
        call sf_map_point(map, u(1), u(2), u(3), x, b, jac, status, v)
        if (status /= 0) error stop 'point'
        frame = reshape([cos(u(3)), sin(u(3)), 0.0_dp, -sin(u(3)), cos(u(3)), 0.0_dp, 0.0_dp, 0.0_dp, &
            1.0_dp], [3, 3])
        e = matmul(frame, reshape([v(2), 0.0_dp, v(6), v(3), 0.0_dp, v(7), v(4), v(1), v(8)], [3, 3]))
        b = matmul(frame, b)
        energy = sum(b**2)/2
        call map%profile%evaluate(u(1)**2, unused(1), p, unused(2))
        call species%parallel(species%at(u(1)**2), energy, 1.0_dp, h, he, hee)
        t = 0
        do i = 1, 3
            t(i, i) = p + h - 2*energy*he + energy
        end do
        ! p_par - p_perp = 2 e h_e over B^2 = 2 e
        t = t - (1 - he)*spread(b, 2, 3)*spread(b, 1, 3)
        normal = reshape([cross(e(:, 2), e(:, 3)), cross(e(:, 3), e(:, 1)), cross(e(:, 1), e(:, 2))], [3, 3])
        volume = dot_product(e(:, 1), normal(:, 1))
        flow = matmul(t, normal)
    end subroutine stress

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    subroutine derivatives()
        real(dp), parameter :: h = 1e-3_dp
        character(8), parameter :: groups(5) = [character(8) :: 'edge', 'iota', 'pressure', 'flux', 'hot']
        type(sf_map_t) :: base, tangent, up, down, up2, down2
        type(sf_linear_t) :: linear
        type(sf_data_t) :: slope
        real(dp), allocatable :: weights(:, :, :)
        real(dp) :: product, along, fine
        integer :: status, k, i
        call solve(base, [3, 1], 4, 0.0_dp, hot)
        call linear%init(base, status)
        if (status /= 0) error stop 'factor'
        weights = reshape([(sin(1.0_dp + 2.3_dp*i), i=1, size(base%y))], shape(base%y))
        weights(2:, :, 3) = 0; weights(:, 1, 2:3) = 0
        allocate (slope%edge(base%nmode, 2), slope%iota(2), slope%pressure(2), source=0.0_dp)
        call linear%adjoint(weights, slope, status)
        if (status /= 0) error stop 'adjoint'
        do k = 1, size(groups)
            change = sf_data_t()
            allocate (change%edge(base%nmode, 2), change%iota(2), change%pressure(2), change%hot(2), &
                source=0.0_dp)
            if (k == 1) change%edge(2:, :) = 0.03_dp
            if (k == 2) change%iota = [0.03_dp, -0.04_dp]
            if (k == 3) change%pressure = [0.01_dp, -0.02_dp]
            if (k == 4) change%phiedge = 0.05_dp
            if (k == 5) change%hot = [0.01_dp, -0.02_dp]
            call linear%tangent(change, tangent, status)
            if (status /= 0) error stop 'tangent'
            call solve(up, [3, 1], 4, h, hot); call solve(down, [3, 1], 4, -h, hot)
            call solve(up2, [3, 1], 4, 2*h, hot); call solve(down2, [3, 1], 4, -2*h, hot)
            fine = sum(weights*(8*(up%y - down%y) - (up2%y - down2%y)))/(12*h)
            along = sum(weights*tangent%y)
            product = sum(slope%edge*change%edge) + dot_product(slope%iota, change%iota) &
                + dot_product(slope%pressure, change%pressure) + slope%phiedge*change%phiedge &
                + dot_product(slope%hot, change%hot)
            print '(2a,3es20.12)', 'derivative in ', groups(k), product, along, fine
            if (abs(product - along) > 1e-9_dp*abs(along)) error stop 'transpose'
            if (abs(product - fine) > 1e-6_dp*abs(fine)) error stop 'difference'
        end do
    end subroutine derivatives
end program test_hot_pressure
