!> Flux-surface closure of a vacuum free boundary
!> (docs/resonant-boundary-certificate.md, equations (2) to (4)).
!>
!> The boundary is sampled as R(theta_i, phi_j), Z(theta_i, phi_j) on a uniform
!> grid over one field period. With N = x_theta x x_phi and the exterior field
!> B = B^theta x_theta + B^phi x_phi + (B.N) N/|N|^2, one Newton step of
!> B.N = 0 at prescribed enclosed toroidal flux solves
!>   d_theta(|N| B^theta w) + d_phi(|N| B^phi w) = B.N,   delta Phi(w) = Phi_0 - Phi
!> for the displacement w along N/|N| by Fourier least squares and moves every
!> point in its poloidal plane. The Jacobian has the singular values
!> Phi' |m iota - n|, against (m iota - n)^2 for pressure balance.
!> The report carries the last Newton correction in metres and the computed
!> Kantorovich estimate h = 2 |w_{k+1}|/|w_k|. Both are estimates, not enclosures.
module milca_flux_surface_boundary
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    implicit none
    private
    public :: flux_surface_mgrid_t, flux_surface_mgrid_init
    public :: flux_surface_report_t, flux_surface_boundary, flux_surface_toroidal_flux
    public :: FS_OK, FS_NOT_CONVERGED, FS_NOT_CONTRACTING, FS_NOT_STAR_SHAPED, FS_SOLVE_FAILED, &
        FS_FIELD_FAILED

    integer, parameter :: FS_OK = 0, FS_NOT_CONVERGED = 1, FS_NOT_CONTRACTING = 2, &
        FS_NOT_STAR_SHAPED = 3, FS_SOLVE_FAILED = 4, FS_FIELD_FAILED = 5
    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Coil field of an mgrid by local Lagrange interpolation of degree p in R, Z
    !> and phi. Local in phi because the toroidal Fourier series of a modular-coil
    !> field at fixed (R, Z) does not converge where the circle passes a coil.
    type, extends(sf_external_field_t) :: flux_surface_mgrid_t
        integer :: nfp = 1, degree = 5
        real(dp) :: rmin = 0, rmax = 0, zmin = 0, zmax = 0
        !> (B_R, B_phi, B_Z)(R_i, Z_j, phi_l) at the deck's coil currents (T)
        real(dp), allocatable :: b(:, :, :, :)
    contains
        procedure :: field => mgrid_local_field
        procedure :: field_jacobian => mgrid_local_jacobian
    end type flux_surface_mgrid_t

    type :: flux_surface_report_t
        integer :: status = FS_NOT_CONVERGED
        integer :: iterations = 0
        !> largest |w| of the last Newton step (m)
        real(dp) :: correction = huge(1.0_dp)
        !> 2 |w_k|/|w_{k-1}| of the last two steps; below 1/2 inside the Kantorovich region
        real(dp) :: h = huge(1.0_dp)
        !> rms of B.n/|B| on the start and on the final boundary
        real(dp) :: normal_field_start = 0.0_dp, normal_field = 0.0_dp
        !> enclosed toroidal flux of the field on the final boundary
        real(dp) :: flux = 0.0_dp
    end type flux_surface_report_t

contains

    !> b(3, ir, jz, kp, ngroup) as in the mgrid file, current(k) the factor of group k.
    subroutine flux_surface_mgrid_init(coils, b, nfp, rmin, rmax, zmin, zmax, current, degree)
        type(flux_surface_mgrid_t), intent(out) :: coils
        real(dp), intent(in) :: b(:, :, :, :, :), rmin, rmax, zmin, zmax, current(:)
        integer, intent(in) :: nfp, degree
        integer :: k

        coils%nfp = nfp; coils%degree = degree
        coils%rmin = rmin; coils%rmax = rmax; coils%zmin = zmin; coils%zmax = zmax
        allocate (coils%b(3, size(b, 2), size(b, 3), size(b, 4)))
        coils%b = 0
        do k = 1, size(b, 5)
            coils%b = coils%b + current(k)*b(:, :, :, :, k)
        end do
    end subroutine flux_surface_mgrid_init

    subroutine mgrid_local_field(self, x, b, status)
        class(flux_surface_mgrid_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp) :: r, phi, t(3), w(0:self%degree, 3), c(3), period
        integer :: n(3), i0(3), i, a, e, f, l, p

        p = self%degree
        n = [size(self%b, 2), size(self%b, 3), size(self%b, 4)]
        period = 2*pi/self%nfp
        status = 0
        do i = 1, size(x, 2)
            r = hypot(x(1, i), x(2, i))
            phi = modulo(atan2(x(2, i), x(1, i)), period)
            if (r < self%rmin .or. r > self%rmax .or. x(3, i) < self%zmin .or. x(3, i) > self%zmax) status = 1
            t = [(r - self%rmin)/(self%rmax - self%rmin)*(n(1) - 1), &
                 (x(3, i) - self%zmin)/(self%zmax - self%zmin)*(n(2) - 1), phi/period*n(3)]
            i0 = floor(t) - (p - 1)/2
            i0(1:2) = max(0, min(n(1:2) - 1 - p, i0(1:2)))
            do a = 1, 3
                call lagrange_uniform(p, t(a) - i0(a), w(:, a))
            end do
            c = 0
            do l = 0, p
                do f = 0, p
                    do e = 0, p
                        c = c + w(e, 1)*w(f, 2)*w(l, 3)*self%b(:, i0(1) + e + 1, i0(2) + f + 1, modulo(i0(3) + l, n(3)) + 1)
                    end do
                end do
            end do
            phi = atan2(x(2, i), x(1, i))
            b(:, i) = [c(1)*cos(phi) - c(2)*sin(phi), c(1)*sin(phi) + c(2)*cos(phi), c(3)]
        end do
    end subroutine mgrid_local_field

    subroutine mgrid_local_jacobian(self, x, b, j, status, h)
        class(flux_surface_mgrid_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        ! the flux-surface closure needs no field gradient
        call self%field(x, b, status)
        j = 0
        if (present(h)) h = 0
        status = 1
    end subroutine mgrid_local_jacobian

    !> Lagrange weights on the nodes 0..p at the point t.
    pure subroutine lagrange_uniform(p, t, w)
        integer, intent(in) :: p
        real(dp), intent(in) :: t
        real(dp), intent(out) :: w(0:p)
        integer :: e, f

        do e = 0, p
            w(e) = 1
            do f = 0, p
                if (f /= e) w(e) = w(e)*(t - f)/(e - f)
            end do
        end do
    end subroutine lagrange_uniform

    !> Newton iteration on (r, z), shape (ntheta, nphi) with even ntheta and nphi,
    !> displacement modes cos, sin(m theta - k nfp phi), m <= mpol, |k| <= ntor.
    subroutine flux_surface_boundary(field, nfp, mpol, ntor, target_flux, r, z, report, tolerance, max_iterations)
        class(sf_external_field_t), intent(in) :: field
        integer, intent(in) :: nfp, mpol, ntor
        real(dp), intent(in) :: target_flux
        real(dp), intent(inout) :: r(:, :), z(:, :)
        type(flux_surface_report_t), intent(out) :: report
        real(dp), intent(in), optional :: tolerance
        integer, intent(in), optional :: max_iterations
        real(dp), allocatable :: dth(:, :), dph(:, :), a(:, :), rhs(:, :), basis(:, :, :), work(:)
        real(dp), allocatable :: rt(:, :), zt(:, :), rp(:, :), zp(:, :), bn(:, :), ct(:, :), cp(:, :)
        real(dp), allocatable :: slide(:, :), fluxw(:, :), b(:, :), w(:, :), nr(:, :), nz(:, :)
        real(dp) :: tol, flux, weight, previous, lwork(1), n3(3), norm, bt, bp, gtt, gtp, gpp, det, orient
        integer :: nt, np, nb, itmax, it, i, j, k, col, info, rows
        interface
            subroutine dgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
                import :: dp
                character, intent(in) :: trans
                integer, intent(in) :: m, n, nrhs, lda, ldb, lwork
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                real(dp), intent(out) :: work(*)
                integer, intent(out) :: info
            end subroutine dgels
        end interface

        nt = size(r, 1); np = size(r, 2)
        tol = 1.0e-9_dp; if (present(tolerance)) tol = tolerance
        itmax = 20; if (present(max_iterations)) itmax = max_iterations
        nb = 2*(mpol*(2*ntor + 1) + ntor) + 1
        rows = nt*np + 1
        allocate (dth(nt, nt), dph(np, np), a(rows, nb), rhs(rows, 1), basis(nt, np, nb))
        allocate (rt(nt, np), zt(nt, np), rp(nt, np), zp(nt, np), bn(nt, np), ct(nt, np), cp(nt, np))
        allocate (slide(nt, np), fluxw(nt, np), b(3, nt*np), w(nt, np), nr(nt, np), nz(nt, np))
        call fourier_derivative(nt, 1.0_dp, dth)
        call fourier_derivative(np, real(nfp, dp), dph)
        call displacement_basis(nt, np, mpol, ntor, basis)
        previous = huge(1.0_dp)
        do it = 1, itmax + 1
            call flux_surface_toroidal_flux(field, nfp, r, z, flux, info)
            if (info /= 0) then
                report%status = merge(FS_NOT_STAR_SHAPED, FS_FIELD_FAILED, info == 1)
                return
            end if
            rt = matmul(dth, r); zt = matmul(dth, z)
            rp = matmul(r, transpose(dph)); zp = matmul(z, transpose(dph))
            call sample(field, nfp, r, z, b, info)
            if (info /= 0) then
                report%status = FS_FIELD_FAILED
                return
            end if
            orient = sign(1.0_dp, sum(r*zt - z*rt))
            do j = 1, np
                do i = 1, nt
                    k = i + (j - 1)*nt
                    ! cylindrical components of N = x_theta x x_phi, x_theta = (R_t, 0, Z_t), x_phi = (R_p, R, Z_p)
                    n3 = [-zt(i, j)*r(i, j), zt(i, j)*rp(i, j) - rt(i, j)*zp(i, j), rt(i, j)*r(i, j)]
                    norm = norm2(n3)
                    bn(i, j) = dot_product(b(:, k), n3)
                    gtt = rt(i, j)**2 + zt(i, j)**2
                    gtp = rt(i, j)*rp(i, j) + zt(i, j)*zp(i, j)
                    gpp = rp(i, j)**2 + r(i, j)**2 + zp(i, j)**2
                    bt = b(1, k)*rt(i, j) + b(3, k)*zt(i, j)
                    bp = b(1, k)*rp(i, j) + b(2, k)*r(i, j) + b(3, k)*zp(i, j)
                    det = gtt*gpp - gtp**2
                    ct(i, j) = norm*(gpp*bt - gtp*bp)/det
                    cp(i, j) = norm*(gtt*bp - gtp*bt)/det
                    ! outward unit normal of the section curve, and metres along it per metre along N/|N|
                    nr(i, j) = orient*zt(i, j)/sqrt(gtt); nz(i, j) = -orient*rt(i, j)/sqrt(gtt)
                    slide(i, j) = norm/(n3(1)*nr(i, j) + n3(3)*nz(i, j))
                    ! change of the section area times B_phi per unit w
                    fluxw(i, j) = b(2, k)*slide(i, j)*sqrt(gtt)*2*pi/(nt*np)
                    w(i, j) = bn(i, j)/(norm*norm2(b(:, k)))
                end do
            end do
            report%normal_field = sqrt(sum(w**2)/(nt*np))
            if (it == 1) report%normal_field_start = report%normal_field
            report%flux = flux
            if (it > itmax) exit
            do col = 1, nb
                a(1:nt*np, col) = reshape(matmul(dth, ct*basis(:, :, col)) &
                    + matmul(cp*basis(:, :, col), transpose(dph)), [nt*np])
                a(rows, col) = sum(fluxw*basis(:, :, col))
            end do
            rhs(1:nt*np, 1) = reshape(bn, [nt*np])
            ! the weighted flux row fixes the step to the neighbouring flux surface
            weight = 1.0e4_dp*sqrt(sum(a(1:nt*np, :)**2)/nb)/max(norm2(a(rows, :)), tiny(1.0_dp))
            a(rows, :) = weight*a(rows, :)
            rhs(rows, 1) = weight*(target_flux - flux)
            call dgels('N', rows, nb, 1, a, rows, rhs, rows, lwork, -1, info)
            allocate (work(int(lwork(1))))
            call dgels('N', rows, nb, 1, a, rows, rhs, rows, work, size(work), info)
            deallocate (work)
            if (info /= 0) then
                report%status = FS_SOLVE_FAILED
                return
            end if
            w = 0
            do col = 1, nb
                w = w + rhs(col, 1)*basis(:, :, col)
            end do
            r = r + w*slide*nr
            z = z + w*slide*nz
            report%iterations = it
            report%correction = maxval(abs(w))
            report%h = 2*report%correction/previous
            if (report%correction <= tol) then
                report%status = FS_OK
            else if (it > 2 .and. report%h >= 2.0_dp) then
                report%status = FS_NOT_CONTRACTING
                return
            end if
            ! one more pass evaluates the final boundary without a step
            if (report%status == FS_OK) itmax = it
            previous = report%correction
        end do
    end subroutine flux_surface_boundary

    !> Toroidal flux of the field through the sections phi_j, averaged over the planes.
    !> Each section must be star-shaped about its centroid (info = 1 otherwise; 2: field failed).
    subroutine flux_surface_toroidal_flux(field, nfp, r, z, flux, info)
        class(sf_external_field_t), intent(in) :: field
        integer, intent(in) :: nfp
        real(dp), intent(in) :: r(:, :), z(:, :)
        real(dp), intent(out) :: flux
        integer, intent(out) :: info
        integer, parameter :: nrho = 16
        real(dp) :: rho(nrho), wrho(nrho), r0, z0, jac, orient
        real(dp), allocatable :: rq(:), pq(:), zq(:), b(:, :), dth(:, :), rt(:), zt(:)
        integer :: nt, np, i, j, q, status

        nt = size(r, 1); np = size(r, 2)
        info = 0
        flux = 0
        call gauss_legendre(nrho, rho, wrho)
        allocate (rq(nt*nrho), pq(nt*nrho), zq(nt*nrho), b(3, nt*nrho), dth(nt, nt), rt(nt), zt(nt))
        call fourier_derivative(nt, 1.0_dp, dth)
        do j = 1, np
            r0 = sum(r(:, j))/nt; z0 = sum(z(:, j))/nt
            rt = matmul(dth, r(:, j)); zt = matmul(dth, z(:, j))
            orient = sign(1.0_dp, sum((r(:, j) - r0)*zt - (z(:, j) - z0)*rt))
            do q = 1, nrho
                do i = 1, nt
                    rq(i + (q - 1)*nt) = r0 + rho(q)*(r(i, j) - r0)
                    zq(i + (q - 1)*nt) = z0 + rho(q)*(z(i, j) - z0)
                end do
            end do
            pq = 2*pi*(j - 1)/(nfp*np)
            call cylindrical_field(field, rq, pq, zq, b, status)
            if (status /= 0) info = 2
            do q = 1, nrho
                do i = 1, nt
                    jac = orient*((r(i, j) - r0)*zt(i) - (z(i, j) - z0)*rt(i))
                    if (jac <= 0) info = 1
                    flux = flux + wrho(q)*rho(q)*jac*b(2, i + (q - 1)*nt)*2*pi/(nt*np)
                end do
            end do
        end do
    end subroutine flux_surface_toroidal_flux

    subroutine sample(field, nfp, r, z, b, status)
        class(sf_external_field_t), intent(in) :: field
        integer, intent(in) :: nfp
        real(dp), intent(in) :: r(:, :), z(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: phi(:)
        integer :: i, j, nt, np

        nt = size(r, 1); np = size(r, 2)
        allocate (phi(nt*np))
        do j = 1, np
            do i = 1, nt
                phi(i + (j - 1)*nt) = 2*pi*(j - 1)/(nfp*np)
            end do
        end do
        call cylindrical_field(field, reshape(r, [nt*np]), phi, reshape(z, [nt*np]), b, status)
    end subroutine sample

    !> (B_R, B_phi, B_Z) at cylindrical points from the Cartesian field interface.
    subroutine cylindrical_field(field, r, phi, z, b, status)
        class(sf_external_field_t), intent(in) :: field
        real(dp), intent(in) :: r(:), phi(:), z(:)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: x(:, :), bx(:, :)
        integer :: i

        allocate (x(3, size(r)), bx(3, size(r)))
        do i = 1, size(r)
            x(:, i) = [r(i)*cos(phi(i)), r(i)*sin(phi(i)), z(i)]
        end do
        call field%field(x, bx, status)
        do i = 1, size(r)
            b(1, i) = bx(1, i)*cos(phi(i)) + bx(2, i)*sin(phi(i))
            b(2, i) = -bx(1, i)*sin(phi(i)) + bx(2, i)*cos(phi(i))
            b(3, i) = bx(3, i)
        end do
    end subroutine cylindrical_field

    !> Spectral derivative matrix on n (even) uniform points of a function with period 2 pi/scale.
    pure subroutine fourier_derivative(n, scale, d)
        integer, intent(in) :: n
        real(dp), intent(in) :: scale
        real(dp), intent(out) :: d(n, n)
        integer :: i, j

        do j = 1, n
            do i = 1, n
                d(i, j) = 0
                if (i /= j) d(i, j) = 0.5_dp*scale*(-1)**(i - j)/tan(pi*(i - j)/n)
            end do
        end do
    end subroutine fourier_derivative

    pure subroutine displacement_basis(nt, np, mpol, ntor, basis)
        integer, intent(in) :: nt, np, mpol, ntor
        real(dp), intent(out) :: basis(:, :, :)
        real(dp) :: angle
        integer :: i, j, m, k, col

        col = 1
        basis(:, :, 1) = 1
        do m = 0, mpol
            do k = -ntor, ntor
                if (m == 0 .and. k <= 0) cycle
                do j = 1, np
                    do i = 1, nt
                        ! phi_j = 2 pi (j - 1)/(nfp np), so k nfp phi_j = 2 pi k (j - 1)/np
                        angle = 2*pi*(m*real(i - 1, dp)/nt - k*real(j - 1, dp)/np)
                        basis(i, j, col + 1) = cos(angle)
                        basis(i, j, col + 2) = sin(angle)
                    end do
                end do
                col = col + 2
            end do
        end do
    end subroutine displacement_basis

    pure subroutine gauss_legendre(n, x, w)
        integer, intent(in) :: n
        real(dp), intent(out) :: x(n), w(n)
        real(dp) :: t, p0, p1, p2, dp1
        integer :: i, k, it

        do i = 1, n
            t = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
            do it = 1, 100
                p0 = 1; p1 = t
                do k = 2, n
                    p2 = ((2*k - 1)*t*p1 - (k - 1)*p0)/k
                    p0 = p1; p1 = p2
                end do
                dp1 = n*(t*p1 - p0)/(t*t - 1)
                t = t - p1/dp1
                if (abs(p1/dp1) < 1.0e-15_dp) exit
            end do
            ! mapped from (-1, 1) to (0, 1)
            x(i) = 0.5_dp*(1 + t)
            w(i) = 1/((1 - t*t)*dp1*dp1)
        end do
    end subroutine gauss_legendre

end module milca_flux_surface_boundary
