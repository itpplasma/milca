program test_thin_wall
    ! Eddy currents in thin conductors (docs/wall-model.md, W2) against closed forms.
    !
    ! sphere: the currents of degree l in a spherical shell of radius a decay with
    !   the time mu0 a/(resistance (2 l + 1)), 2 l + 1 of them for each l.
    ! torus: the net poloidal current makes the field mu0 I/(2 pi R) inside and none
    !   outside. Its decay time is mu0 (R0 - s) s/(a resistance), s^2 = R0^2 - a^2,
    !   with the flux mu0 I (R0 - s) through a loop round the tube and none through a
    !   loop round the major axis.
    ! topology: number of unknowns of a plate, of a torus with one opening and of a
    !   torus in two parts. A Moebius strip is rejected.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_thin_wall, only: thin_wall_t, thin_wall_build, thin_wall_inductance, &
        thin_wall_resistance, thin_wall_decay, thin_wall_linkage, thin_wall_field
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu = 4e-7_dp*pi, r0 = 3, a = 1, eta = 2e-5_dp
    logical :: ok
    ok = .true.
    call sphere_case()
    call torus_case()
    call topology_case()
    if (.not. ok) error stop 'thin wall'
contains
    subroutine check(name, value, exact, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, exact, tolerance
        logical :: good
        good = abs(value - exact) <= tolerance*abs(exact)
        print '(a, 2es14.5, es10.2, 1x, a)', name, value, exact, value/exact - 1, &
            merge('ok  ', 'FAIL', good)
        ok = ok .and. good
    end subroutine check

    subroutine decay_times(vertices, triangles, wall, time, current)
        real(dp), intent(in) :: vertices(:, :)
        integer, intent(in) :: triangles(:, :)
        type(thin_wall_t), intent(out) :: wall
        real(dp), allocatable, intent(out) :: time(:), current(:, :)
        real(dp), allocatable :: inductance(:, :), resistance(:, :)
        integer :: status
        call thin_wall_build(vertices, triangles, wall, status)
        if (status /= 0) error stop 'wall'
        call thin_wall_inductance(wall, mu, inductance, status)
        if (status /= 0) error stop 'inductance'
        call thin_wall_resistance(wall, spread(eta, 1, size(triangles, 2)), resistance)
        call thin_wall_decay(inductance, resistance, time, current, status)
        if (status /= 0) error stop 'decay'
    end subroutine decay_times

    subroutine sphere_case()
        ! Octahedron with each edge halved levels times
        type(thin_wall_t) :: wall
        real(dp), allocatable :: x(:, :), time(:), current(:, :)
        integer, allocatable :: t(:, :)
        real(dp) :: coarse(2), fine(2), limit(2)
        integer :: level
        do level = 2, 3
            call octahedron(level, x, t)
            call decay_times(x, t, wall, time, current)
            coarse = fine
            fine = [sum(time(1:3))/3, sum(time(4:8))/5]
        end do
        if (wall%handles /= 0) error stop 'sphere has no handle'
        limit = (4*fine - coarse)/3
        call check('sphere, l = 1', limit(1), mu/(3*eta), 3e-3_dp)
        call check('sphere, l = 2', limit(2), mu/(5*eta), 6e-3_dp)
        call check('sphere, order of convergence', &
            log((coarse(1) - mu/(3*eta))/(fine(1) - mu/(3*eta)))/log(2.0_dp), 2.0_dp, 5e-2_dp)
    end subroutine sphere_case

    subroutine octahedron(level, x, t)
        integer, intent(in) :: level
        real(dp), allocatable, intent(out) :: x(:, :)
        integer, allocatable, intent(out) :: t(:, :)
        integer, allocatable :: fine(:, :)
        integer :: i, j, m(3)
        x = reshape(real([1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1], dp), [3, 6])
        t = reshape([1, 3, 5, 3, 2, 5, 2, 4, 5, 4, 1, 5, 3, 1, 6, 2, 3, 6, 4, 2, 6, 1, 4, 6], &
            [3, 8])
        do i = 1, level
            allocate (fine(3, 4*size(t, 2)))
            do j = 1, size(t, 2)
                m = [middle(x, t(1, j), t(2, j)), 0, 0]
                m(2) = middle(x, t(2, j), t(3, j)); m(3) = middle(x, t(3, j), t(1, j))
                fine(:, 4*j - 3) = [t(1, j), m(1), m(3)]
                fine(:, 4*j - 2) = [m(1), t(2, j), m(2)]
                fine(:, 4*j - 1) = [m(3), m(2), t(3, j)]
                fine(:, 4*j) = m
            end do
            call move_alloc(fine, t)
        end do
    end subroutine octahedron

    integer function middle(x, i, j)
        real(dp), allocatable, intent(inout) :: x(:, :)
        integer, intent(in) :: i, j
        real(dp) :: p(3)
        p = x(:, i) + x(:, j); p = p/norm2(p)
        do middle = 1, size(x, 2)
            if (norm2(x(:, middle) - p) < 1e-10_dp) return
        end do
        x = reshape([x, p], [3, middle])
    end function middle

    subroutine torus(nt, np, x, t)
        ! Triangles of the cell (i, j) are 2 k - 1 and 2 k with k = i + (j - 1) nt
        integer, intent(in) :: nt, np
        real(dp), allocatable, intent(out) :: x(:, :)
        integer, allocatable, intent(out) :: t(:, :)
        integer :: i, j, k, right, up, across
        real(dp) :: theta, phi
        allocate (x(3, nt*np), t(3, 2*nt*np))
        do j = 1, np
            do i = 1, nt
                k = i + (j - 1)*nt
                theta = 2*pi*(i - 1)/nt; phi = 2*pi*(j - 1)/np
                x(:, k) = [(r0 + a*cos(theta))*cos(phi), (r0 + a*cos(theta))*sin(phi), &
                    a*sin(theta)]
                right = modulo(i, nt) + 1 + (j - 1)*nt
                up = i + modulo(j, np)*nt
                across = modulo(i, nt) + 1 + modulo(j, np)*nt
                t(:, 2*k - 1) = [k, right, across]; t(:, 2*k) = [k, across, up]
            end do
        end do
    end subroutine torus

    subroutine torus_case()
        type(thin_wall_t) :: wall
        real(dp), allocatable :: x(:, :), time(:), current(:, :), field(:, :, :), flux(:), &
            along(:)
        integer, allocatable :: t(:, :)
        real(dp) :: coarse(3), fine(3), limit(3), exact, s, tube, loop(3, 40), hole(3, 40)
        integer :: n, k, i
        s = sqrt(r0**2 - a**2)
        exact = mu*(r0 - s)*s/(a*eta)
        do n = 2, 3
            call torus(10*n, 18*n, x, t)
            call decay_times(x, t, wall, time, current)
            ! The current with a field along phi inside, on the axis of the tube
            call thin_wall_field(wall, mu, reshape([r0, 0.0_dp, 0.0_dp, 0.0_dp, -r0, 0.0_dp, &
                -r0, 0.0_dp, 0.0_dp, 0.0_dp, r0, 0.0_dp], [3, 4]), field)
            along = field(2, 1, :) + field(1, 2, :) - field(2, 3, :) - field(1, 4, :)
            k = maxloc(abs(matmul(along, current)), 1)
            ! The flux through a loop round the tube outside the wall gives I
            do i = 1, 40
                loop(:, i) = [r0 + 1.5_dp*cos(2*pi*i/40), 0.0_dp, 1.5_dp*sin(2*pi*i/40)]
                hole(:, i) = [5*cos(2*pi*i/40), 5*sin(2*pi*i/40), 0.3_dp]
            end do
            call thin_wall_linkage(wall, mu, loop, flux)
            ! signed as the current pattern, whose sign is arbitrary
            tube = dot_product(flux, current(:, k))/(r0 - s)
            call thin_wall_linkage(wall, mu, hole, flux)
            coarse = fine
            fine = [time(k), abs(dot_product(field(2, 1, :), current(:, k))/tube), &
                dot_product(flux, current(:, k))/tube]
        end do
        if (wall%handles /= 2 .or. wall%unknowns /= size(x, 2) + 1) error stop 'torus unknowns'
        limit = (9*fine - 4*coarse)/5
        call check('torus, net poloidal current', limit(1), exact, 1e-3_dp)
        call check('torus, field over flux', limit(2), 1/(2*pi*r0), 1e-3_dp)
        call check('torus, no flux in the hole', 1 + limit(3), 1.0_dp, 1e-3_dp)
    end subroutine torus_case

    subroutine topology_case()
        type(thin_wall_t) :: wall
        real(dp), allocatable :: x(:, :), flat(:, :)
        integer, allocatable :: t(:, :), strip(:, :)
        logical, allocatable :: kept(:)
        integer :: status, i, j, k, list(5)
        integer, parameter :: nt = 8, np = 12
        ! Plate of 4 x 5 cells: the inner vertices
        allocate (flat(3, 30), strip(3, 40))
        do j = 1, 6
            do i = 1, 5
                flat(:, i + 5*(j - 1)) = [real(i, dp), real(j, dp), 0.0_dp]
                if (i == 5 .or. j == 6) cycle
                k = i + 4*(j - 1)
                strip(:, 2*k - 1) = [i, i + 1, i + 6] + 5*(j - 1)
                strip(:, 2*k) = [i, i + 5, i + 6] + 5*(j - 1)
            end do
        end do
        call thin_wall_build(flat, strip, wall, status)
        call counts('plate', wall, status, 3*4, 0, 1)
        call torus(nt, np, x, t)
        ! Opening of 2 x 2 cells: one vertex less, one value for the opening
        allocate (kept(size(t, 2)), source=.true.)
        list(:4) = [2, 3, 2 + nt, 3 + nt]
        do i = 1, 4
            kept(2*list(i) - 1:2*list(i)) = .false.
        end do
        call thin_wall_build(x, select_triangles(t, kept), wall, status)
        call counts('torus with an opening', wall, status, nt*np - 9 + 2, 2, 1)
        ! Cut all round the tube at two places: two tubes with two rims each
        kept = .true.
        do i = 1, nt
            kept(2*i - 1:2*i) = .false.
            kept(2*(i + 5*nt) - 1:2*(i + 5*nt)) = .false.
        end do
        call thin_wall_build(x, select_triangles(t, kept), wall, status)
        call counts('torus in two parts', wall, status, nt*(np - 4) + 2, 0, 2)
        ! Strip of five squares closed with a twist
        deallocate (flat, strip)
        allocate (flat(3, 10), strip(3, 10))
        do i = 1, 5
            flat(:, 2*i - 1) = [cos(2*pi*i/5), sin(2*pi*i/5), 0.0_dp]
            flat(:, 2*i) = 2*flat(:, 2*i - 1) + [0.0_dp, 0.0_dp, real(i, dp)]
            list = [2*i - 1, 2*i, 2*i + 1, 2*i + 2, 0]
            if (i == 5) list(3:4) = [2, 1]
            strip(:, 2*i - 1) = list([1, 2, 3]); strip(:, 2*i) = list([2, 3, 4])
        end do
        call thin_wall_build(flat, strip, wall, status)
        if (status == 0) then
            print '(a)', 'Moebius strip accepted FAIL'; ok = .false.
        end if
    end subroutine topology_case

    subroutine counts(name, wall, status, unknowns, handles, parts)
        character(*), intent(in) :: name
        type(thin_wall_t), intent(in) :: wall
        integer, intent(in) :: status, unknowns, handles, parts
        logical :: good
        good = status == 0 .and. wall%unknowns == unknowns .and. wall%handles == handles &
            .and. wall%parts == parts
        print '(2a, 3(i0, 1x), a, 3(i0, 1x), a)', name, ': ', wall%unknowns, wall%handles, &
            wall%parts, 'expected ', unknowns, handles, parts, merge('ok  ', 'FAIL', good)
        ok = ok .and. good
    end subroutine counts

    function select_triangles(t, kept) result(s)
        integer, intent(in) :: t(:, :)
        logical, intent(in) :: kept(:)
        integer, allocatable :: s(:, :)
        integer :: i
        s = t(:, pack([(i, i=1, size(kept))], kept))
    end function select_triangles
end program test_thin_wall
