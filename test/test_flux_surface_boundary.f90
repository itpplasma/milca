!> Flux-surface closure on the exact field B = grad(theta) x grad(psi) + iota grad(psi) x grad(phi),
!> psi = rho^2/2, with (rho, theta) polar about the helical axis R = R0 + d cos(N phi), Z = d sin(N phi).
!> Its flux surfaces are the circles rho = const, B_phi = 1, and the enclosed flux is pi rho^2.
module flux_surface_test_field
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    use milca_island_leaves, only: cylindrical_field_jacobian
    implicit none
    real(dp), parameter :: r0 = 1.0_dp, shift = 0.05_dp, iota = 0.41_dp
    integer, parameter :: nfp = 2
    type, extends(sf_external_field_t) :: helical_field_t
    contains
        procedure :: field
        procedure :: field_jacobian
    end type helical_field_t
contains
    subroutine field(self, x, b, status)
        class(helical_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp) :: r, phi, xx, y, xp, yp, rho2, gpsi(3), gth(3), gphi(3), c(3)
        integer :: i

        status = 0
        do i = 1, size(x, 2)
            r = hypot(x(1, i), x(2, i)); phi = atan2(x(2, i), x(1, i))
            xx = r - r0 - shift*cos(nfp*phi); y = x(3, i) - shift*sin(nfp*phi)
            xp = shift*nfp*sin(nfp*phi); yp = -shift*nfp*cos(nfp*phi)
            rho2 = xx*xx + y*y
            gpsi = [xx, (xx*xp + y*yp)/r, y]
            gth = [-y/rho2, (xx*yp - y*xp)/(rho2*r), xx/rho2]
            gphi = [0.0_dp, 1/r, 0.0_dp]
            c = cross(gth, gpsi) + iota*cross(gpsi, gphi)
            b(:, i) = [c(1)*cos(phi) - c(2)*sin(phi), c(1)*sin(phi) + c(2)*cos(phi), c(3)]
        end do
    end subroutine field

    subroutine field_jacobian(self, x, b, j, status, h)
        ! B_cyl = (-(x' + iota y), R, iota x - y')/R with x', y' the phi derivatives of the
        ! axis offsets, and its derivatives along u = (R, phi, Z) mapped to Cartesian
        class(helical_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        real(dp) :: r, phi, xx, y, xp, yp, cs, sn, cyl(3), d(3, 3)
        integer :: i

        status = 0
        do i = 1, size(x, 2)
            r = hypot(x(1, i), x(2, i)); phi = atan2(x(2, i), x(1, i))
            cs = cos(nfp*phi); sn = sin(nfp*phi)
            xx = r - r0 - shift*cs; y = x(3, i) - shift*sn
            xp = shift*nfp*sn; yp = -shift*nfp*cs
            cyl = [-(xp + iota*y)/r, 1.0_dp, (iota*xx - yp)/r]
            ! d(a, c) = dB_a/du_c
            d(1, :) = [(xp + iota*y)/r**2, -shift*nfp*cs*(nfp - iota)/r, -iota/r]
            d(2, :) = 0
            d(3, :) = [iota/r - (iota*xx - yp)/r**2, shift*nfp*sn*(iota - nfp)/r, 0.0_dp]
            call cylindrical_field_jacobian(x(1, i), x(2, i), x(3, i), cyl(1), cyl(2), cyl(3), &
                d(1, 1), d(1, 2), d(1, 3), d(2, 1), d(2, 2), d(2, 3), d(3, 1), d(3, 2), d(3, 3), &
                b(1, i), b(2, i), b(3, i), j(1, 1, i), j(1, 2, i), j(1, 3, i), j(2, 1, i), &
                j(2, 2, i), j(2, 3, i), j(3, 1, i), j(3, 2, i), j(3, 3, i))
        end do
        if (present(h)) then
            h = 0
            status = 1
        end if
    end subroutine field_jacobian

    pure function cross(a, c) result(v)
        real(dp), intent(in) :: a(3), c(3)
        real(dp) :: v(3)
        ! right-handed (R, phi, Z)
        v = [a(2)*c(3) - a(3)*c(2), a(3)*c(1) - a(1)*c(3), a(1)*c(2) - a(2)*c(1)]
    end function cross
end module flux_surface_test_field

program test_flux_surface_boundary
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_surface_boundary, only: flux_surface_boundary, flux_surface_report_t, &
        flux_surface_toroidal_flux, flux_surface_problem_t, flux_surface_problem_init, FS_OK
    use milca_spline_fourier_free_boundary, only: sf_mgrid_field_t, sf_mgrid_field_set_currents
    use milca_mgrid_basis, only: mgrid_basis_init
    use flux_surface_test_field, only: helical_field_t, r0, shift, nfp
    implicit none
    integer, parameter :: nt = 64, np = 32
    real(dp), parameter :: pi = acos(-1.0_dp), a = 0.2_dp
    real(dp) :: r(nt, np), z(nt, np), flux, error
    type(flux_surface_report_t) :: report
    type(helical_field_t) :: field
    integer :: info

    ! Start 1 cm inside with 4 mm in the mode (5, 1), where 5 iota - 2 = 0.05, and two other modes.
    call start_boundary(0.0_dp, 0.0_dp, r, z)
    call flux_surface_toroidal_flux(field, nfp, r, z, flux, info)
    call check(info == 0 .and. abs(flux - pi*(0.19_dp**2 + 0.5_dp*(0.004_dp**2 + 0.003_dp**2 + 0.002_dp**2))) &
        < 1.0e-12_dp, 'enclosed flux of the start boundary')
    call taylor_remainder(r, z)
    call flux_surface_boundary(field, nfp, 16, 8, pi*a**2, r, z, report, tolerance=1.0e-12_dp)
    error = distance(r, z)
    print '(a,i0,a,i0,a,es9.2,a,es9.2,a,es9.2)', 'near start: iterations ', report%iterations, &
        ' rejected ', report%rejected, ' correction ', report%correction, ' B.n/B ', &
        report%normal_field, ' error ', error
    call check(report%status == FS_OK, 'converged')
    call check(error < 5.0e-6_dp, 'boundary on the exact flux surface')
    call check(abs(report%flux - pi*a**2) < 1.0e-10_dp, 'prescribed toroidal flux')
    call check(report%normal_field < 1.0e-6_dp .and. report%normal_field_start > 1.0e-3_dp, 'normal field removed')
    call check(report%iterations <= 8, 'at most 8 steps from near the surface')
    call far_start()
    call bean_start()
    call tabulated_field()
    print '(a)', 'PASS flux-surface boundary'

contains

    !> rho = 0.19 + 4 mm cos(5 theta - nfp phi) + 3 mm cos(2 theta) + 2 mm sin(3 theta - 2 nfp phi)
    !> about the helical axis, its sections stretched by 1 + stretch along R and moved by offset in R
    subroutine start_boundary(stretch, offset, r, z)
        real(dp), intent(in) :: stretch, offset
        real(dp), intent(out) :: r(:, :), z(:, :)
        real(dp) :: theta, phi, rho
        integer :: i, j
        do j = 1, size(r, 2)
            do i = 1, size(r, 1)
                theta = 2*pi*(i - 1)/size(r, 1); phi = 2*pi*(j - 1)/(nfp*size(r, 2))
                rho = 0.19_dp + 0.004_dp*cos(5*theta - nfp*phi) + 0.003_dp*cos(2*theta) &
                    + 0.002_dp*sin(3*theta - 2*nfp*phi)
                r(i, j) = r0 + shift*cos(nfp*phi) + offset + (1 + stretch)*rho*cos(theta)
                z(i, j) = shift*sin(nfp*phi) + rho*sin(theta)
            end do
        end do
    end subroutine start_boundary

    !> largest distance from the exact flux surface rho = a
    real(dp) function distance(r, z)
        real(dp), intent(in) :: r(:, :), z(:, :)
        real(dp) :: phi
        integer :: i, j
        distance = 0
        do j = 1, size(r, 2)
            phi = 2*pi*(j - 1)/(nfp*size(r, 2))
            do i = 1, size(r, 1)
                distance = max(distance, abs(hypot(r(i, j) - r0 - shift*cos(nfp*phi), &
                    z(i, j) - shift*sin(nfp*phi)) - a))
            end do
        end do
    end function distance

    !> |F(c + t v) - F(c) - t J v| falls as t^2, for the normal-field rows and for the flux row
    subroutine taylor_remainder(r, z)
        real(dp), intent(in) :: r(:, :), z(:, :)
        type(flux_surface_problem_t) :: problem
        real(dp), allocatable :: c(:), v(:), f0(:), ft(:), jac(:, :), jv(:)
        real(dp) :: e(5), ef(5), t
        integer :: k, m, status
        call flux_surface_problem_init(problem, field, nfp, 6, 3, pi*a**2, r, z)
        m = problem%residual_count()
        allocate (c(problem%nb), v(problem%nb), f0(m), ft(m), jac(m, problem%nb), jv(m))
        do k = 1, problem%nb
            c(k) = 1.0e-3_dp*sin(1.7_dp*k)
            v(k) = 1.0e-3_dp*cos(1.3_dp*k)
        end do
        call problem%residual(c, f0, status)
        call check(status == 0, 'Taylor: residual')
        call problem%jacobian(c, jac, status)
        call check(status == 0, 'Taylor: Jacobian')
        jv = matmul(jac, v)
        do k = 1, 5
            t = 0.5_dp**(k - 1)
            call problem%residual(c + t*v, ft, status)
            e(k) = norm2(ft(:m - 1) - f0(:m - 1) - t*jv(:m - 1))
            ef(k) = abs(ft(m) - f0(m) - t*jv(m))
        end do
        print '(a,5es10.2)', 'Taylor remainder, B.N rows ', e
        print '(a,5es10.2)', 'Taylor remainder, flux row ', ef
        call check(all(e(:4)/e(2:) > 3.6_dp .and. e(:4)/e(2:) < 4.4_dp), 'Taylor: B.N rows O(t^2)')
        call check(all(ef(:4)/ef(2:) > 3.6_dp .and. ef(:4)/ef(2:) < 4.4_dp), 'Taylor: flux row O(t^2)')
    end subroutine taylor_remainder

    !> sections 25 % wide and 3 cm out: the undamped Newton step of the linearisation
    !> exact only on the surface leaves star-shaped sections; the trust region converges
    subroutine far_start()
        real(dp) :: rf(nt, np), zf(nt, np)
        call start_boundary(0.25_dp, 0.03_dp, rf, zf)
        call flux_surface_boundary(field, nfp, 16, 8, pi*a**2, rf, zf, report, tolerance=1.0e-12_dp)
        error = distance(rf, zf)
        print '(a,i0,a,i0,a,es9.2,a,es9.2)', 'far start: iterations ', report%iterations, &
            ' rejected ', report%rejected, ' B.n/B ', report%normal_field, ' error ', error
        call check(report%status == FS_OK .and. error < 5.0e-6_dp, 'far start: exact flux surface')
    end subroutine far_start

    !> Sections x = 0.15 cos(theta) + bend cos(2 theta), y = 0.22 sin(theta) about the
    !> helical axis enclose the flux pi 0.15 0.22, since B_phi = 1, and are not star-shaped
    !> about their centroid for bend > 0.15/sqrt(2)
    subroutine bean_start()
        real(dp), parameter :: bend = 0.12_dp
        real(dp) :: rb(nt, np), zb(nt, np), theta, phi
        integer :: i, j
        do j = 1, np
            do i = 1, nt
                theta = 2*pi*(i - 1)/nt; phi = 2*pi*(j - 1)/(nfp*np)
                rb(i, j) = r0 + shift*cos(nfp*phi) + 0.15_dp*cos(theta) + bend*cos(2*theta)
                zb(i, j) = shift*sin(nfp*phi) + 0.22_dp*sin(theta)
            end do
        end do
        call flux_surface_toroidal_flux(field, nfp, rb, zb, flux, info)
        call check(info == 0 .and. abs(flux - pi*0.15_dp*0.22_dp) < 1.0e-12_dp, 'enclosed flux of a bean')
        call taylor_remainder(rb, zb)
    end subroutine bean_start

    !> The same field tabulated on an mgrid and interpolated locally, off the nodes and planes.
    subroutine tabulated_field()
        integer, parameter :: ir = 49, jz = 49, kp = 24
        real(dp), parameter :: rmin = 0.7_dp, rmax = 1.3_dp, zmin = -0.3_dp, zmax = 0.3_dp
        type(sf_mgrid_field_t) :: table
        real(dp), allocatable :: b(:, :, :, :, :)
        real(dp) :: x(3, 1), bx(3, 1), exact(3, 1), ph, rr
        integer :: i, j, l, status

        allocate (b(3, ir, jz, kp, 1))
        do l = 1, kp
            ph = 2*pi*(l - 1)/(nfp*kp)
            do j = 1, jz
                do i = 1, ir
                    rr = rmin + (rmax - rmin)*(i - 1)/(ir - 1)
                    x(:, 1) = [rr*cos(ph), rr*sin(ph), zmin + (zmax - zmin)*(j - 1)/(jz - 1)]
                    call field%field(x, bx, status)
                    b(:, i, j, l, 1) = [bx(1, 1)*cos(ph) + bx(2, 1)*sin(ph), -bx(1, 1)*sin(ph) + bx(2, 1)*cos(ph), bx(3, 1)]
                end do
            end do
        end do
        call mgrid_basis_init(table%basis, b, nfp, rmin, rmax, zmin, zmax, [1.0_dp], 5, status)
        call check(status == 0, 'mgrid basis')
        call sf_mgrid_field_set_currents(table, [2.0_dp], status)
        call check(status == 0, 'mgrid interpolant')
        do i = 1, 5
            ph = 0.37_dp + 1.1_dp*i
            x(:, 1) = [(1.05_dp + 0.031_dp*i)*cos(ph), (1.05_dp + 0.031_dp*i)*sin(ph), 0.21_dp - 0.07_dp*i]
            call table%field(x, bx, status)
            call field%field(x, exact, l)
            call check(status == 0 .and. maxval(abs(bx - 2*exact)) < 1.0e-6_dp, 'local mgrid interpolation')
        end do
        x(:, 1) = [1.5_dp, 0.0_dp, 0.0_dp]
        call table%field(x, bx, status)
        call check(status /= 0, 'points outside the grid are flagged')
    end subroutine tabulated_field

    subroutine check(ok, label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (ok) return
        print '(a,a)', 'FAIL ', label
        error stop 1
    end subroutine check

end program test_flux_surface_boundary
