program test_spline_fourier_interface
    !! Surfaces where iota and the pressure jump (docs/current-sheet-equilibrium.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, &
        sf_map_set_profiles, sf_map_initial, sf_map_solve, sf_map_report_t, sf_map_energy, &
        sf_map_hessian, sf_map_border_width, sf_map_dof, sf_map_sheet, sf_map_point, &
        lambda_vector, SF_OK
    use milca_toroidal_profile, only: toroidal_profile_t
    use pinch_with_jump, only: pinch_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi, star = 0.5_dp
    integer :: failures = 0
    call derivatives()
    call no_jump()
    call pinch()
    call torus()
    if (failures > 0) error stop 1
contains
    subroutine check(name, value, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, limit
        logical :: ok
        ok = value <= limit
        print '(a,2(a,es10.3))', merge('ok   ', 'FAIL ', ok), name//' ', value, ' <= ', limit
        if (.not. ok) failures = failures + 1
    end subroutine check

    subroutine derivatives()
        !! Energy, gradient and Hessian with two interfaces against central differences,
        !! away from the equilibrium and with lambda different in every region.
        type(sf_map_t) :: map, moved
        type(toroidal_profile_t) :: profile
        real(dp) :: boundary(4, -1:1, 0:2), energy(-1:1)
        real(dp), allocatable :: g(:, :, :), gp(:, :, :), gm(:, :, :), d(:, :, :), ab(:, :), &
            border(:, :), corner(:, :), x(:), hx(:), hl(:)
        integer :: status, k, i, j, f, n, nl
        real(dp), parameter :: h = 1.0e-6_dp
        call sf_map_init(map, 2, 2, 1, 6, 3, 0, 0, 0, status, harmonic=.true., &
            interfaces=sqrt([0.3_dp, 0.7_dp]))
        call check('interfaces accepted', real(status, dp), 0.0_dp)
        profile%iota = [0.4_dp, 0.3_dp]; profile%pressure = [0.05_dp, -0.04_dp]
        call profile%set_steps([0.3_dp, 0.7_dp], [0.1_dp, -0.2_dp], [-0.004_dp, -0.002_dp])
        call sf_map_set_profiles(map, profile, pi)
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        boundary(1, 1, 1) = 0.1_dp; boundary(4, 1, 1) = -0.1_dp
        call sf_map_set_boundary(map, boundary, 1, status)
        call sf_map_initial(map, [3.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], status)
        allocate (d, mold=map%y); allocate (g, gp, gm, mold=map%y)
        do f = 1, 3
            do k = 1, map%nmode
                do i = 1, map%nbasis
                    d(i, k, f) = 0.02_dp*sin(1.3_dp*i + 2.1_dp*k + 0.7_dp*f)
                end do
            end do
        end do
        where (map%fixed) d = 0
        map%y = map%y + d
        do f = 1, 3
            d(:, :, f) = cshift(d(:, :, f), 1, 1)
        end do
        where (map%fixed) d = 0
        moved = map
        call sf_map_energy(map, energy(0), status, gradient=g)
        moved%y = map%y + h*d
        call sf_map_energy(moved, energy(1), status, gradient=gp)
        moved%y = map%y - h*d
        call sf_map_energy(moved, energy(-1), status, gradient=gm)
        ! errors: h^2 of the third derivatives, epsilon/h
        call check('gradient', abs((energy(1) - energy(-1))/(2*h) - sum(g*d))/abs(sum(g*d)), &
            1.0e-7_dp)
        gp = (gp - gm)/(2*h)
        n = map%nbasis*map%nband*map%nmode; nl = sf_map_border_width(map)
        allocate (ab((map%degree + 1)*map%nband*map%nmode, n), border(n, nl), corner(nl, nl), &
            x(n), hx(n))
        call sf_map_hessian(map, ab, .false., border, corner)
        do f = 1, 2
            do k = 1, map%nmode
                do i = 1, map%nbasis
                    x(sf_map_dof(map, i, k, f)) = d(i, k, f)
                end do
            end do
        end do
        hx = matmul(border, lambda_vector(map, d))
        hl = matmul(transpose(border), x) + matmul(corner, lambda_vector(map, d))
        do j = 1, n
            do i = j, min(n, j + size(ab, 1) - 1)
                hx(i) = hx(i) + ab(1 + i - j, j)*x(j)
                if (i > j) hx(j) = hx(j) + ab(1 + i - j, j)*x(i)
            end do
        end do
        do f = 1, 2
            do k = 1, map%nmode
                do i = 1, map%nbasis
                    x(sf_map_dof(map, i, k, f)) = gp(i, k, f)
                end do
            end do
        end do
        call check('Hessian, R and Z', norm2(hx - x)/norm2(x), 3.0e-7_dp)
        call check('Hessian, lambda of the regions', norm2(hl - lambda_vector(map, gp)) &
            /norm2(hl), 3.0e-7_dp)
    end subroutine derivatives

    subroutine solve(map, major, iota, pressure, jump, interface, mpol, degree)
        type(sf_map_t), intent(out) :: map
        real(dp), intent(in) :: major, iota(:), pressure(:), jump(2)
        logical, intent(in) :: interface
        integer, intent(in), optional :: mpol, degree
        type(toroidal_profile_t) :: profile
        type(sf_map_report_t) :: report
        real(dp) :: boundary(4, 0:0, 0:1)
        integer :: status, m, p
        m = 4; p = 4
        if (present(degree)) p = degree
        if (present(mpol)) m = mpol
        if (interface) then
            call sf_map_init(map, 1, m, 0, 16, p, 0, 0, 0, status, harmonic=.true., &
                interfaces=[sqrt(star)])
        else
            call sf_map_init(map, 1, m, 0, 16, p, 0, 0, 0, status, harmonic=.true.)
        end if
        profile%iota = iota; profile%pressure = pressure
        if (interface) call profile%set_steps([star], jump(1:1), jump(2:2))
        call sf_map_set_profiles(map, profile, pi)
        boundary = 0
        boundary(1, 0, 0) = major; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 0, status)
        call sf_map_initial(map, [major], [0.0_dp], status)
        call sf_map_solve(map, 1.0e-11_dp, 100, report, status)
        call check('solve', real(status, dp), 0.0_dp)
    end subroutine solve

    subroutine sheet(map, radius, current, jump)
        !! At the interface: radius of the circle with its area, theta mean of the current
        !! (toroidal, poloidal) and the largest violation of the pressure balance.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: radius, current(2), jump
        integer, parameter :: nt = 32
        real(dp) :: theta, k(3), x(3), b(3), jac, v(10), rest, area
        integer :: i, status
        area = 0; current = 0; jump = 0
        do i = 1, nt
            theta = 2*pi*i/nt
            call sf_map_sheet(map, 1, theta, 0.0_dp, k, rest, status)
            if (status /= SF_OK) error stop 'sheet current'
            call sf_map_point(map, map%interfaces(1), theta, 0.0_dp, x, b, jac, status, v)
            area = area + x(1)*v(7)*2*pi/nt
            ! e_theta along (R_theta, Z_theta)
            current = current + [k(2), (k(1)*v(3) + k(3)*v(7))/norm2([v(3), v(7)])]/nt
            jump = max(jump, abs(rest))
        end do
        radius = sqrt(area/pi)
    end subroutine sheet

    subroutine no_jump()
        !! An interface without a jump carries no current and leaves the energy as it was.
        type(sf_map_t) :: with, without
        real(dp) :: energy(2), radius, current(2), jump
        integer :: status
        call solve(with, 3.0_dp, [0.6_dp, -0.2_dp], [0.04_dp, -0.04_dp], [0.0_dp, 0.0_dp], .true.)
        call solve(without, 3.0_dp, [0.6_dp, -0.2_dp], [0.04_dp, -0.04_dp], [0.0_dp, 0.0_dp], .false.)
        call sf_map_energy(with, energy(1), status)
        call sf_map_energy(without, energy(2), status)
        call check('energy without a jump', abs(energy(1)/energy(2) - 1), 1.0e-8_dp)
        call sheet(with, radius, current, jump)
        call check('current without a jump, mu0 K/T', mu0*maxval(abs(current)), 1.0e-4_dp)
    end subroutine no_jump

    subroutine pinch()
        !! A torus of aspect ratio N tends to the screw pinch of length 2 pi N as 1/N^2.
        real(dp), parameter :: iota(2) = [0.6_dp, -0.2_dp], pressure(2) = [0.04_dp, -0.03_dp], &
            jump(2) = [0.1_dp, -0.008_dp]
        type(sf_map_t) :: map
        type(pinch_t) :: exact
        real(dp) :: radius, current(2), rest, error(3, 2)
        integer :: i, n
        do i = 1, 2
            n = 25*i
            call solve(map, real(n, dp), n*iota, pressure, [n*jump(1), jump(2)], .true.)
            call sheet(map, radius, current, rest)
            exact = pinch_t(real(n, dp), star, n*iota, pressure, [n*jump(1), jump(2)])
            call exact%solve()
            current = mu0*current
            error(:, i) = abs([radius, current]/[exact%radius, exact%current] - 1)
            print '(a,i0,a,3es24.15)', 'aspect ratio ', n, ': r, mu0 K_phi, mu0 K_theta of the torus ', &
                radius, current
            print '(a,3es24.15,a,3es10.2)', 'pinch ', exact%radius, exact%current, ', deviations ', error(:, i)
            call check('pressure balance', rest, 1.0e-6_dp)
        end do
        call check('deviation from the pinch', maxval(error(:, 2)), 2.0e-4_dp)
        call check('order 1/N^2 of the deviations', &
            maxval(abs(log(error(:, 1)/error(:, 2))/log(2.0_dp) - 2)), 0.1_dp)
    end subroutine pinch

    subroutine torus()
        !! Aspect ratio 3: the balance grad p = j x B on both sides of the interface, by
        !! differences of the field, and of p + B^2/2 across it. Both fall with the harmonics.
        type(sf_map_t) :: map
        real(dp) :: radius, current(2), rest(2), force(2)
        integer :: i
        do i = 1, 2
            call solve(map, 3.0_dp, [0.6_dp, -0.2_dp], [0.04_dp, -0.03_dp], [0.1_dp, -0.008_dp], &
                .true., 3 + 3*i, 6)
            call sheet(map, radius, current, rest(i))
            force(i) = force_error(map)
            print '(a,i0,2(a,es10.3))', 'aspect ratio 3, m <= ', 3 + 3*i, ': force error ', force(i), &
                ', pressure balance ', rest(i)
        end do
        call check('force balance beside the interface', force(2), 1.0e-5_dp)
        call check('its fall with the harmonics', force(2)/force(1), 0.1_dp)
        call check('pressure balance of the torus', rest(2), 1.0e-6_dp)
    end subroutine torus

    real(dp) function force_error(map) result(error)
        !! Largest |grad p - j x B| in rho (B about 1, so in units of B^2/a), with
        !! J j^phi = d_rho B_theta - d_theta B_rho and J j^theta = -d_rho B_phi, B_i covariant.
        type(sf_map_t), intent(in) :: map
        real(dp), parameter :: h = 1.0e-4_dp, rho(4) = [0.3_dp, 0.65_dp, 0.75_dp, 0.95_dp]
        real(dp) :: up(5), down(5), left(5), right(5), here(5), theta, force
        integer :: i, j
        error = 0
        do j = 1, size(rho)
            do i = 1, 16
                theta = 2*pi*i/16
                here = covariant(map, rho(j), theta)
                up = covariant(map, rho(j) + h, theta); down = covariant(map, rho(j) - h, theta)
                right = covariant(map, rho(j), theta + h); left = covariant(map, rho(j), theta - h)
                ! B^theta = here(4), p the profile: pressure falls by its slope 0.03 per unit s
                force = -0.06_dp*rho(j) + ((up(3) - down(3))*here(5) &
                    + (up(2) - down(2) - right(1) + left(1))*here(4))/(2*h)
                error = max(error, abs(force))
            end do
        end do
    end function force_error

    function covariant(map, rho, theta) result(c)
        !! B_rho, B_theta, B_phi and the contravariant B^theta, B^phi
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: rho, theta
        real(dp) :: c(5), x(3), b(3), jac, v(10)
        integer :: status
        call sf_map_point(map, rho, theta, 0.0_dp, x, b, jac, status, v)
        if (status /= SF_OK) error stop 'point'
        c = [b(1)*v(2) + b(3)*v(6), b(1)*v(3) + b(3)*v(7), b(2)*x(1), &
            (b(1)*v(3) + b(3)*v(7))/(v(3)**2 + v(7)**2), b(2)/x(1)]
    end function covariant
end program test_spline_fourier_interface
