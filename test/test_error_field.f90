program test_error_field
    ! Response of a free-boundary stellarator to fields that break the symmetry of its three
    ! field periods. rigid: coils displaced or tilted as a whole take the plasma with them,
    ! which is exact at any shape and pressure. coil: one displaced coil against the
    ! equilibrium of the plasma without symmetry, solved for both signs of the displacement.
    ! mode: a moving edge without external fields.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_centroid_axis, sf_map_initial
    use milca_spline_fourier_trust, only: sf_trust_solve
    use milca_spline_fourier_free_boundary, only: sf_vacuum_t, sf_vacuum_init, sf_direct_field_t
    use milca_spline_fourier_flux, only: sf_flux
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_coils_3d, only: coil_set_from_polylines
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_error_field, only: error_field_response, mode_edge
    use milca_spline_fourier_edge, only: sf_edge_t, sf_edge
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_periodic_derivative
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    integer, parameter :: nfp = 3, nt = 32, np = 16, all = nt*np*nfp
    character(8) :: mode
    !> Plasma current (A), pressure on the axis (T**2), currents of the loops and windows (A)
    real(dp) :: current, pressure, loops, windows
    type(sf_map_t) :: map
    type(vmec_flux_t) :: eq
    type(sf_edge_t) :: edge
    type(sf_edge_t), allocatable :: change(:)
    real(dp), allocatable :: applied(:, :, :), normal(:, :), area(:), bt(:, :), bz(:, :)
    real(dp) :: skew
    integer :: i, j, ok
    call get_command_argument(1, mode)
    select case (mode)
    case ('rigid', 'mode')
        current = 0.3e6_dp; pressure = 0.004_dp; loops = 2.8e5_dp; windows = 3.5e5_dp
    case ('coil')
        ! iota below 1/7: no surface in resonance with the displaced coil
        current = 0.1e6_dp; pressure = 0.00044_dp; loops = 0.93e5_dp; windows = 1.2e5_dp
    case default
        error stop 'usage: test_error_field rigid|mode|coil'
    end select
    call solve(map, nfp, 0.0_dp)
    call sf_flux(map, 61, 1.0_dp, eq)
    call edge_of(map, edge)
    allocate (normal(3, all), area(all), bt(3, all), bz(3, all))
    do i = 1, all
        normal(:, i) = cross(edge%x_theta(:, i), edge%x_phi(:, i))
        area(i) = norm2(normal(:, i)); normal(:, i) = normal(:, i)/area(i)
    end do
    call along_edge(edge%b, bt, bz)
    select case (mode)
    case ('rigid')
        call rigid()
    case ('mode')
        call moving_edge()
    case default
        call one_coil()
    end select
contains
    subroutine rigid()
        character(5), parameter :: cases(2) = ['shift', 'tilt ']
        real(dp), parameter :: axis(3) = [0.2_dp, 1.0_dp, 0.0_dp]
        type(sf_direct_field_t) :: field
        real(dp) :: b(3, all), grad(3, 3, all), move(3, all), turned(3, all), exact(3, all), error(2)
        integer :: c, k
        call coils(field, 0.0_dp)
        call field%field_jacobian(edge%x, b, grad, ok)
        if (ok /= 0) error stop 'field'
        allocate (applied(3, all, 2))
        do c = 1, 2
            call motion(c, axis, move, turned)
            do k = 1, all
                applied(:, k, c) = -matmul(grad(:, :, k), move(:, k))
                if (c == 2) applied(:, k, c) = applied(:, k, c) + cross(axis, b(:, k))
            end do
        end do
        call error_field_response(eq, nfp, 7, 2, 8, [nt, np], 1.0_dp, applied, change, skew, ok)
        if (ok /= 0) error stop 'response'
        do c = 1, 2
            call motion(c, axis, move, turned)
            exact = follow_edge(move, turned)
            error = [norm2(sum((change(c)%x - move)*normal, 1))/norm2(sum(move*normal, 1)), &
                norm2(change(c)%b - exact)/norm2(exact)]
            print '(2a,2es10.2)', cases(c), ': error of displacement and field', error
            if (any(error > 3e-3_dp)) error stop 'rigid displacement'
        end do
        print '(a)', 'PASS plasma follows its coils'
    end subroutine rigid

    subroutine moving_edge()
        ! The field outside a plasma whose edge moves with the symmetry of the periods broken
        ! and the coils at rest. The total field B stays tangent to the moved edge. The
        ! currents N x B and charges N.B of the edge give inside minus the field of the coils,
        !     F = int [(N x B) x K + (N.B) K] dtheta dphi,   K = (x - x')/(4 pi |x - x'|^3),
        ! N = x_theta x x_phi, so that F does not change.
        integer, parameter :: ms(24) = [(i - 3, i=0, 7), (i - 3, i=0, 7), (i - 3, i=0, 7)], &
            ns(24) = [(-2, i=0, 7), (1, i=0, 7), (4, i=0, 7)]
        complex(dp) :: amplitude(24)
        real(dp), dimension(3, all) :: tilted, inside
        real(dp) :: centre(3), size_of, error(2), d(3), n(3), kernel(3), turned(3)
        integer :: c, k, l
        do k = 1, 24
            amplitude(k) = cmplx(sin(2.1_dp*k), cos(3.7_dp*k), dp)*exp(-0.8_dp*abs(ms(k)) - &
                0.4_dp*abs(ns(k)))
        end do
        call mode_edge(eq, nfp, ms, ns, amplitude, [nt, np], 1.0_dp, change, skew, ok)
        if (ok /= 0) error stop 'mode'
        do c = 1, 2
            do k = 1, all
                tilted(:, k) = cross(change(c)%x_theta(:, k), edge%x_phi(:, k)) &
                    + cross(edge%x_theta(:, k), change(c)%x_phi(:, k))
            end do
            error(1) = norm2(sum(change(c)%b*normal, 1)*area + sum(edge%b*tilted, 1)) &
                /norm2(sum(edge%b*tilted, 1))
            error(2) = 0
            do l = 1, nfp*np, 7
                centre = sum(edge%x(:, nt*(l - 1) + 1:nt*l), 2)/nt
                do k = 1, all
                    d = centre - edge%x(:, k)
                    n = normal(:, k)*area(k)
                    kernel = d/(4*pi*norm2(d)**3)
                    turned = (3*d*dot_product(d, change(c)%x(:, k))/sum(d**2) - change(c)%x(:, k)) &
                        /(4*pi*norm2(d)**3)
                    inside(:, k) = cross(cross(tilted(:, k), edge%b(:, k)) &
                        + cross(n, change(c)%b(:, k)), kernel) + cross(cross(n, edge%b(:, k)), turned) &
                        + (dot_product(tilted(:, k), edge%b(:, k)) &
                        + dot_product(n, change(c)%b(:, k)))*kernel
                end do
                size_of = sum(norm2(inside, 1))
                error(2) = max(error(2), norm2(sum(inside, 2))/size_of)
            end do
            print '(a,i2,a,2es10.2)', 'phase', c, ': normal field on the moved edge, field inside', &
                error
            if (error(1) > 1e-6_dp) error stop 'the field leaves the moved edge'
            if (error(2) > 1e-4_dp) error stop 'the field outside is not that of a vacuum'
        end do
        print '(a)', 'PASS edge of a mode'
    end subroutine moving_edge

    subroutine motion(c, axis, move, turned)
        ! Shift or tilt: displacement of the edge, rotation of its field
        integer, intent(in) :: c
        real(dp), intent(in) :: axis(3)
        real(dp), intent(out) :: move(3, all), turned(3, all)
        integer :: k
        move = spread([1.0_dp, 0.3_dp, 0.0_dp], 2, all); turned = 0
        if (c == 1) return
        do k = 1, all
            move(:, k) = cross(axis, edge%x(:, k)); turned(:, k) = cross(axis, edge%b(:, k))
        end do
    end subroutine motion

    subroutine one_coil()
        real(dp), parameter :: step = 0.02_dp
        type(sf_map_t) :: full
        type(sf_edge_t) :: moved(2)
        type(sf_direct_field_t) :: field
        complex(dp) :: wave(all), solved, found
        real(dp) :: b(3, all, 2), grad(3, 3, all), move(3, all), error, largest
        integer :: side, m, n
        do side = 1, 2
            call coils(field, merge(step, -step, side == 1))
            call field%field_jacobian(edge%x, b(:, :, side), grad, ok)
            if (ok /= 0) error stop 'field'
            call solve(full, 1, merge(step, -step, side == 1))
            call edge_of(full, moved(side))
        end do
        applied = reshape((b(:, :, 1) - b(:, :, 2))/(2*step), [3, all, 1])
        move = (moved(1)%x - moved(2)%x)/(2*step)
        call error_field_response(eq, nfp, 7, 2, 8, [nt, np], 1.0_dp, applied, change, skew, ok)
        if (ok /= 0) error stop 'response'
        print '(a)', '  m   n   displacement times area: re-solved, response'
        error = 0; largest = 0
        do n = -2, 2
            if (n == 0) cycle
            do m = 1, 3
                wave = [((exp(cmplx(0, -2*pi*(m*(i - 1)/real(nt, dp) + n*(j - 1)/real(nfp*np, dp)), &
                    dp)), i=1, nt), j=1, nfp*np)]*area/all
                solved = sum(wave*sum(move*normal, 1))
                found = sum(wave*sum(change(1)%x*normal, 1))
                print '(2i4,2es13.4)', m, n, real(solved, dp), real(found, dp)
                error = max(error, abs(found - solved)); largest = max(largest, abs(solved))
            end do
        end do
        print '(a,es10.2)', 'largest error over the largest harmonic', error/largest
        ! 2.7e-2 with m <= 5 in the re-solved equilibrium, 5e-4 with m <= 8
        if (error > 4e-2_dp*largest) error stop 'one coil'
        print '(a)', 'PASS response to one displaced coil'
    end subroutine one_coil

    function follow_edge(move, turned) result(b)
        ! Change of the field on the edge that moves along its normal, for a change turned at
        ! points that move with move
        real(dp), intent(in) :: move(:, :), turned(:, :)
        real(dp) :: b(3, all)
        integer :: k
        do k = 1, all
            b(:, k) = turned(:, k) &
                - dot_product(move(:, k), cross(edge%x_phi(:, k), normal(:, k)))/area(k)*bt(:, k) &
                - dot_product(move(:, k), cross(normal(:, k), edge%x_theta(:, k)))/area(k)*bz(:, k)
        end do
    end function follow_edge

    subroutine edge_of(map, edge)
        type(sf_map_t), intent(in) :: map
        type(sf_edge_t), intent(out) :: edge
        call sf_edge(map, [((2*pi*(i - 1)/nt, i=1, nt), j=1, nfp*np)], &
            [((2*pi*(j - 1)/(nfp*np), i=1, nt), j=1, nfp*np)], edge)
    end subroutine edge_of

    subroutine along_edge(f, ft, fz)
        real(dp), intent(in) :: f(:, :)
        real(dp), intent(out) :: ft(:, :), fz(:, :)
        real(dp) :: plane(nt, nfp*np)
        integer :: c
        do c = 1, 3
            plane = reshape(f(c, :), shape(plane))
            ft(c, :) = reshape(matmul(toroidal_nystrom_periodic_derivative(nt), plane), [all])
            fz(c, :) = reshape(matmul(plane, transpose( &
                toroidal_nystrom_periodic_derivative(nfp*np))), [all])
        end do
    end subroutine along_edge

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    subroutine coils(field, outward)
        ! Two loops for the vertical field, one window per field period, a current on the z
        ! axis. outward: displacement of the first window
        type(sf_direct_field_t), intent(out) :: field
        real(dp), intent(in) :: outward
        integer, parameter :: nloop = 24
        real(dp) :: x(3, 2*nloop + 4*nfp), a, turn
        integer :: i, status
        do i = 1, nloop
            a = 2*pi*(i - 1)/nloop
            x(:, i) = [8*cos(a), 8*sin(a), 4.0_dp]
            x(:, nloop + i) = [8*cos(a), 8*sin(a), -4.0_dp]
        end do
        do i = 1, 4*nfp
            turn = 2*pi*((i - 1)/4)/nfp
            a = merge(8.5_dp, 6.5_dp, any(mod(i - 1, 4) == [1, 2]))
            if (i <= 4) a = a + outward
            x(:, 2*nloop + i) = [a*cos(turn), a*sin(turn), 0.0_dp] &
                + merge(2.0_dp, -2.0_dp, mod(i - 1, 4) > 1)*[-sin(turn), cos(turn), 0.0_dp]
        end do
        call coil_set_from_polylines(field%coils, [nloop, nloop, (4, i=1, nfp)], x, status=status)
        if (status /= 0) error stop 'coils'
        field%weight = [loops, loops, (windows, i=1, nfp)]; field%wire = 3
        allocate (field%y(3, 0), field%q(0))
    end subroutine coils

    subroutine solve(map, periods, outward)
        type(sf_map_t), intent(out) :: map
        integer, intent(in) :: periods
        real(dp), intent(in) :: outward
        type(sf_direct_field_t) :: field
        type(sf_vacuum_t) :: vac
        type(toroidal_profile_t) :: profile
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        real(dp) :: boundary(4, -1:1, 0:1), raxis(0:8), zaxis(0:8), ring(3, 64)
        integer :: status, i, ntor
        ntor = merge(2, 8, periods == nfp)
        call sf_map_init(map, periods, 5, ntor, 6, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= 0) error stop 'init'
        profile%iota = [0.4_dp]; profile%pressure = pressure*[1.0_dp, -2.0_dp, 1.0_dp]
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 1, status)
        if (status /= 0) error stop 'boundary'
        call sf_map_set_profiles(map, profile, 3.0_dp)
        map%current_target = current*map%rho**2*(2 - map%rho**2)
        call sf_map_centroid_axis(map, raxis(:ntor), zaxis(:ntor))
        call sf_map_initial(map, raxis(:ntor), zaxis(:ntor), status)
        if (status /= 0) error stop 'start'
        map%fixed(map%nbasis, :, 1:2) = .false.
        map%fixed(map%nbasis, 1, 2) = .true.
        call coils(field, outward)
        do i = 1, size(ring, 2)
            ring(:, i) = 3*[cos(2*pi*(i - 1)/64), sin(2*pi*(i - 1)/64), 0.0_dp]
        end do
        call sf_vacuum_init(vac, map, field, ring, status)
        if (status /= 0) error stop 'vacuum'
        vac%nystrom_grid = [24, 16*nfp/periods]; vac%circulation = mu0*current
        options%max_iterations = 200
        options%gradient_tolerance = 1e-10_dp; options%relative_tolerance = 0
        call sf_trust_solve(map, vac, options, result, status, slice=.true.)
        if (status /= 0 .or. (result%status /= 0 .and. result%gradient_norm > 1e-8_dp)) &
            error stop 'equilibrium'
    end subroutine solve
end program test_error_field
