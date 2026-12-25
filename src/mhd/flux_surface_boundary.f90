!> Flux-surface closure of a vacuum free boundary
!> (docs/resonant-boundary-certificate.md, equations (2) to (4)).
!>
!> The boundary is sampled as R(theta_i, phi_j), Z(theta_i, phi_j) on a uniform
!> grid over one field period. Each point moves along a fixed direction e of its section,
!>   (R, Z) = x_0 + w e,   w = sum_k c_k {cos, sin}(m theta - k nfp phi).
!> e is the ray (x_0 - c_j)/|x_0 - c_j| from the centroid c_j of the start section,
!> which gives w the narrowest spectrum. If a start section is not star-shaped about
!> its centroid, e = (Z_theta, -R_theta)/l in every section, the normal with the mean l
!> of |x_theta|, transverse to any section and without harmonics beyond those of the
!> start. The points keep the smooth angular distribution of the start. The
!> coefficients c minimise |F|^2,
!>   F_ij = B.N/(sum |B|^2 |N|^2)_0^(1/2),   F_last = (Phi - Phi_0)/|Phi_0|,
!> N = x_theta x x_phi from spectral derivatives, Phi the enclosed toroidal flux
!> and the subscript 0 the start, by the trust-region Levenberg-Marquardt method
!> of fortopt with the exact Jacobian
!>   d(B.N) = (grad B dx).N + B.(dx_theta x x_phi + x_theta x dx_phi)
!> and the exact first variation of the discrete flux integral, both from the
!> field gradient of sf_external_field_t%field_jacobian. A trial on which e is no
!> longer transverse to a section (on rays: a section not star-shaped about c_j)
!> or a section leaves the field grid is rejected.
!> The report carries the largest displacement in the last accepted step.
module milca_flux_surface_boundary
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    use fortopt_residual_problem, only: residual_problem_t, OPT_OK, OPT_DOMAIN, OPT_FAILED
    use fortopt_levenberg_marquardt, only: levenberg_marquardt, lm_options_t, lm_result_t, &
        TR_CONVERGED, TR_START_FAILED, TR_EVALUATION_FAILED
    implicit none
    private
    public :: flux_surface_report_t, flux_surface_boundary, flux_surface_toroidal_flux
    public :: flux_surface_resample
    public :: flux_surface_problem_t, flux_surface_problem_init
    public :: FS_OK, FS_NOT_CONVERGED, FS_FOLDED, FS_SOLVE_FAILED, FS_FIELD_FAILED

    integer, parameter :: FS_OK = 0, FS_NOT_CONVERGED = 1, FS_FOLDED = 3, &
        FS_SOLVE_FAILED = 4, FS_FIELD_FAILED = 5
    integer, parameter :: nrho = 16
    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: flux_surface_report_t
        integer :: status = FS_NOT_CONVERGED
        !> trust-region iterations and rejected trial steps
        integer :: iterations = 0, rejected = 0
        !> largest displacement in the last accepted step (m)
        real(dp) :: correction = huge(1.0_dp)
        !> rms of B.n/|B| on the start and on the final boundary
        real(dp) :: normal_field_start = 0.0_dp, normal_field = 0.0_dp
        !> enclosed toroidal flux of the field on the final boundary
        real(dp) :: flux = 0.0_dp
        !> wall time of the solve and of its Jacobians (s), the rest mostly the
        !> QR factors of Levenberg-Marquardt
        real(dp) :: seconds = 0.0_dp, jacobian_seconds = 0.0_dp
    end type flux_surface_report_t

    !> F(c) and its Jacobian; c are the coefficients of w
    type, extends(residual_problem_t) :: flux_surface_problem_t
        class(sf_external_field_t), pointer :: field => null()
        integer :: nfp = 1, nt = 0, np = 0, nb = 0
        real(dp) :: target_flux = 0.0_dp, normal_scale = 1.0_dp
        !> 1 for sections that run counter-clockwise in (R, Z), else -1
        real(dp) :: orient = 1.0_dp
        real(dp), allocatable :: r0(:, :), z0(:, :), er(:, :), ez(:, :), w(:, :)
        real(dp), allocatable :: basis(:, :, :), dth(:, :), dph(:, :)
        !> of the last residual call: 0, 1 a section turned against e, 2 field failed
        integer :: info = 0
        real(dp) :: flux = 0.0_dp, normal_field = 0.0_dp, correction = huge(1.0_dp)
        real(dp) :: jacobian_seconds = 0.0_dp
    contains
        procedure :: residual_count => problem_residual_count
        procedure :: residual => problem_residual
        procedure :: jacobian => problem_jacobian
        procedure :: accepted => problem_accepted
    end type flux_surface_problem_t

contains

    !> Closure on (r, z), shape (ntheta, nphi) with even ntheta and nphi,
    !> displacement modes cos, sin(m theta - k nfp phi), m <= mpol, |k| <= ntor.
    !> tolerance: More's relative reduction and step tolerance (default 1e-10).
    subroutine flux_surface_boundary(field, nfp, mpol, ntor, target_flux, r, z, report, tolerance, max_iterations)
        class(sf_external_field_t), intent(in), target :: field
        integer, intent(in) :: nfp, mpol, ntor
        real(dp), intent(in) :: target_flux
        real(dp), intent(inout) :: r(:, :), z(:, :)
        type(flux_surface_report_t), intent(out) :: report
        real(dp), intent(in), optional :: tolerance
        integer, intent(in), optional :: max_iterations
        type(flux_surface_problem_t) :: problem
        type(lm_options_t) :: options
        type(lm_result_t) :: result
        real(dp), allocatable :: c(:), f(:)
        integer :: status
        integer(8) :: count0, count1, rate

        call system_clock(count0, rate)
        call flux_surface_problem_init(problem, field, nfp, mpol, ntor, target_flux, r, z)
        allocate (c(problem%nb), f(problem%residual_count()))
        c = 0
        call problem%residual(c, f, status)
        report%normal_field_start = problem%normal_field
        if (status /= OPT_OK) then
            report%status = merge(FS_FOLDED, FS_FIELD_FAILED, problem%info == 1)
            return
        end if
        options%reduction_tolerance = 1.0e-10_dp
        if (present(tolerance)) options%reduction_tolerance = tolerance
        options%step_tolerance = options%reduction_tolerance
        options%max_iterations = 100
        if (present(max_iterations)) options%max_iterations = max_iterations
        call levenberg_marquardt(problem, c, options, result)
        report%iterations = result%iterations
        report%rejected = result%rejected
        report%correction = problem%correction
        call problem%residual(c, f, status)
        r = problem%r0 + problem%w*problem%er
        z = problem%z0 + problem%w*problem%ez
        report%normal_field = problem%normal_field
        report%flux = problem%flux
        call system_clock(count1)
        report%seconds = real(count1 - count0, dp)/rate
        report%jacobian_seconds = problem%jacobian_seconds
        if (result%status == TR_CONVERGED) then
            report%status = FS_OK
        else if (result%status == TR_EVALUATION_FAILED .or. result%status == TR_START_FAILED) then
            report%status = FS_SOLVE_FAILED
        else
            report%status = FS_NOT_CONVERGED
        end if
    end subroutine flux_surface_boundary

    !> The residual problem at the start boundary (r, z); field must outlive it.
    subroutine flux_surface_problem_init(problem, field, nfp, mpol, ntor, target_flux, r, z)
        type(flux_surface_problem_t), intent(out) :: problem
        class(sf_external_field_t), intent(in), target :: field
        integer, intent(in) :: nfp, mpol, ntor
        real(dp), intent(in) :: target_flux, r(:, :), z(:, :)
        real(dp), allocatable :: rt(:, :), zt(:, :), rp(:, :), zp(:, :), b(:, :), rho(:, :)
        real(dp) :: n3(3), length
        integer :: nt, np, i, j, status

        nt = size(r, 1); np = size(r, 2)
        problem%field => field
        problem%nfp = nfp; problem%nt = nt; problem%np = np
        problem%nb = 2*(mpol*(2*ntor + 1) + ntor) + 1
        problem%target_flux = target_flux
        allocate (problem%dth(nt, nt), problem%dph(np, np), problem%basis(nt, np, problem%nb))
        allocate (b(3, nt*np))
        call fourier_derivative(nt, 1.0_dp, problem%dth)
        call fourier_derivative(np, real(nfp, dp), problem%dph)
        call displacement_basis(nt, np, mpol, ntor, problem%basis)
        problem%r0 = r; problem%z0 = z
        allocate (problem%er(nt, np), problem%ez(nt, np), problem%w(nt, np))
        problem%w = 0
        call tangents(problem, r, z, rt, zt, rp, zp)
        do j = 1, np
            problem%er(:, j) = r(:, j) - sum(r(:, j))/nt
            problem%ez(:, j) = z(:, j) - sum(z(:, j))/nt
        end do
        rho = hypot(problem%er, problem%ez)
        problem%er = problem%er/rho
        problem%ez = problem%ez/rho
        problem%orient = sign(1.0_dp, sum(zt*problem%er - rt*problem%ez))
        if (any(problem%orient*(zt*problem%er - rt*problem%ez) <= 0)) then
            length = sum(hypot(rt, zt))/(nt*np)
            problem%er = problem%orient*zt/length
            problem%ez = -problem%orient*rt/length
        end if
        call sample(field, nfp, r, z, b, status)
        problem%normal_scale = 1
        if (status == 0) then
            problem%normal_scale = 0
            do j = 1, np
                do i = 1, nt
                    n3 = normal(r(i, j), rt(i, j), zt(i, j), rp(i, j), zp(i, j))
                    problem%normal_scale = problem%normal_scale + &
                        sum(b(:, i + (j - 1)*nt)**2)*sum(n3**2)
                end do
            end do
            problem%normal_scale = sqrt(problem%normal_scale)
        end if
    end subroutine flux_surface_problem_init

    integer function problem_residual_count(self)
        class(flux_surface_problem_t), intent(inout) :: self
        problem_residual_count = self%nt*self%np + 1
    end function problem_residual_count

    subroutine problem_residual(self, x, f, status)
        class(flux_surface_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f(:)
        integer, intent(out) :: status
        real(dp), allocatable :: r(:, :), z(:, :), rt(:, :), zt(:, :), rp(:, :), zp(:, :), b(:, :)
        real(dp) :: n3(3), ratio
        integer :: nt, np, i, j, k, info

        nt = self%nt; np = self%np
        call boundary(self, x, r, z)
        f = 0
        call flux_surface_toroidal_flux(self%field, self%nfp, r, z, self%flux, self%info)
        status = OPT_DOMAIN
        if (self%info /= 0) return
        call tangents(self, r, z, rt, zt, rp, zp)
        if (any(self%orient*(zt*self%er - rt*self%ez) <= 0)) then
            self%info = 1
            return
        end if
        allocate (b(3, nt*np))
        call sample(self%field, self%nfp, r, z, b, info)
        if (info /= 0) then
            self%info = 2
            return
        end if
        ratio = 0
        do j = 1, np
            do i = 1, nt
                k = i + (j - 1)*nt
                n3 = normal(r(i, j), rt(i, j), zt(i, j), rp(i, j), zp(i, j))
                f(k) = dot_product(b(:, k), n3)/self%normal_scale
                ratio = ratio + (dot_product(b(:, k), n3)/(norm2(b(:, k))*norm2(n3)))**2
            end do
        end do
        self%normal_field = sqrt(ratio/(nt*np))
        f(nt*np + 1) = (self%flux - self%target_flux)/abs(self%target_flux)
        status = OPT_OK
    end subroutine problem_residual

    !> dF/dc at the point of the last residual call
    subroutine problem_jacobian(self, x, jac, status)
        class(flux_surface_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: jac(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: r(:, :), z(:, :), rt(:, :), zt(:, :), rp(:, :), zp(:, :)
        real(dp), allocatable :: pts(:, :), b(:, :), gb(:, :, :), gr(:, :), gz(:, :)
        real(dp), allocatable :: cr(:, :), cz(:, :), crt(:, :), czt(:, :), crp(:, :), czp(:, :)
        real(dp), allocatable :: dr(:, :), dz(:, :)
        real(dp) :: phi, bc(3), dbr(3), dbz(3), n3(3), u(3), v(3)
        integer :: nt, np, i, j, k, col
        integer(8) :: count0, count1, rate

        call system_clock(count0, rate)
        nt = self%nt; np = self%np
        call boundary(self, x, r, z)
        call tangents(self, r, z, rt, zt, rp, zp)
        allocate (pts(3, nt*np), b(3, nt*np), gb(3, 3, nt*np))
        allocate (cr(nt, np), cz(nt, np), crt(nt, np), czt(nt, np), crp(nt, np), czp(nt, np))
        do j = 1, np
            phi = 2*pi*(j - 1)/(self%nfp*np)
            do i = 1, nt
                pts(:, i + (j - 1)*nt) = [r(i, j)*cos(phi), r(i, j)*sin(phi), z(i, j)]
            end do
        end do
        call self%field%field_jacobian(pts, b, gb, status)
        if (status /= 0) then
            status = OPT_FAILED
            return
        end if
        ! d(B.N) = cr dR + cz dZ + crt dR_theta + czt dZ_theta + crp dR_phi + czp dZ_phi with
        ! dx_theta = (dR_theta, 0, dZ_theta) and dx_phi = (dR_phi, dR, dZ_phi)
        do j = 1, np
            phi = 2*pi*(j - 1)/(self%nfp*np)
            do i = 1, nt
                k = i + (j - 1)*nt
                call cylindrical_jet(phi, b(:, k), gb(:, :, k), bc, dbr, dbz)
                n3 = normal(r(i, j), rt(i, j), zt(i, j), rp(i, j), zp(i, j))
                u = cross([rp(i, j), r(i, j), zp(i, j)], bc)
                v = cross(bc, [rt(i, j), 0.0_dp, zt(i, j)])
                cr(i, j) = dot_product(dbr, n3) + v(2); cz(i, j) = dot_product(dbz, n3)
                crt(i, j) = u(1); czt(i, j) = u(3)
                crp(i, j) = v(1); czp(i, j) = v(3)
            end do
        end do
        call flux_gradient(self%field, self%nfp, r, z, gr, gz, status)
        if (status /= 0) then
            status = OPT_FAILED
            return
        end if
        !$omp parallel do default(shared) private(col, dr, dz) schedule(dynamic)
        do col = 1, self%nb
            dr = self%basis(:, :, col)*self%er
            dz = self%basis(:, :, col)*self%ez
            jac(1:nt*np, col) = reshape(cr*dr + cz*dz + crt*matmul(self%dth, dr) &
                + czt*matmul(self%dth, dz) + crp*matmul(dr, transpose(self%dph)) &
                + czp*matmul(dz, transpose(self%dph)), [nt*np])/self%normal_scale
            jac(nt*np + 1, col) = sum(gr*dr + gz*dz)/abs(self%target_flux)
        end do
        !$omp end parallel do
        call system_clock(count1)
        self%jacobian_seconds = self%jacobian_seconds + real(count1 - count0, dp)/rate
        status = OPT_OK
    end subroutine problem_jacobian

    subroutine problem_accepted(self, x)
        class(flux_surface_problem_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable :: w(:, :)
        w = reshape(matmul(reshape(self%basis, [self%nt*self%np, self%nb]), x), [self%nt, self%np])
        self%correction = maxval(abs(w - self%w)*hypot(self%er, self%ez))
        self%w = w
    end subroutine problem_accepted

    subroutine boundary(self, x, r, z)
        type(flux_surface_problem_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: r(:, :), z(:, :)
        real(dp), allocatable :: w(:, :)
        w = reshape(matmul(reshape(self%basis, [self%nt*self%np, self%nb]), x), [self%nt, self%np])
        r = self%r0 + w*self%er
        z = self%z0 + w*self%ez
    end subroutine boundary

    subroutine tangents(self, r, z, rt, zt, rp, zp)
        type(flux_surface_problem_t), intent(in) :: self
        real(dp), intent(in) :: r(:, :), z(:, :)
        real(dp), allocatable, intent(out) :: rt(:, :), zt(:, :), rp(:, :), zp(:, :)
        rt = matmul(self%dth, r); zt = matmul(self%dth, z)
        rp = matmul(r, transpose(self%dph)); zp = matmul(z, transpose(self%dph))
    end subroutine tangents

    !> cylindrical components of N = x_theta x x_phi, x_theta = (R_t, 0, Z_t), x_phi = (R_p, R, Z_p)
    pure function normal(r, rt, zt, rp, zp) result(n3)
        real(dp), intent(in) :: r, rt, zt, rp, zp
        real(dp) :: n3(3)
        n3 = [-zt*r, zt*rp - rt*zp, rt*r]
    end function normal

    !> right-handed (R, phi, Z)
    pure function cross(a, c) result(v)
        real(dp), intent(in) :: a(3), c(3)
        real(dp) :: v(3)
        v = [a(2)*c(3) - a(3)*c(2), a(3)*c(1) - a(1)*c(3), a(1)*c(2) - a(2)*c(1)]
    end function cross

    !> B_cyl and its derivatives along R and Z at fixed phi from the Cartesian
    !> field b and gradient g(a, i) = dB_a/dx_i
    pure subroutine cylindrical_jet(phi, b, g, bc, dbr, dbz)
        real(dp), intent(in) :: phi, b(3), g(3, 3)
        real(dp), intent(out) :: bc(3), dbr(3), dbz(3)
        real(dp) :: c, s, gr(3)
        c = cos(phi); s = sin(phi)
        gr = g(:, 1)*c + g(:, 2)*s
        bc = [c*b(1) + s*b(2), -s*b(1) + c*b(2), b(3)]
        dbr = [c*gr(1) + s*gr(2), -s*gr(1) + c*gr(2), gr(3)]
        dbz = [c*g(1, 3) + s*g(2, 3), -s*g(1, 3) + c*g(2, 3), g(3, 3)]
    end subroutine cylindrical_jet

    !> Toroidal flux of the field through the sections phi_j, averaged over the planes.
    !> The rays from the centroid cover a section that is not star-shaped about it
    !> several times, and the sign of jac cancels all but one, so the field only has to
    !> be regular on them (info = 2: field failed).
    subroutine flux_surface_toroidal_flux(field, nfp, r, z, flux, info)
        class(sf_external_field_t), intent(in) :: field
        integer, intent(in) :: nfp
        real(dp), intent(in) :: r(:, :), z(:, :)
        real(dp), intent(out) :: flux
        integer, intent(out) :: info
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
                    flux = flux + wrho(q)*rho(q)*jac*b(2, i + (q - 1)*nt)*2*pi/(nt*np)
                end do
            end do
        end do
    end subroutine flux_surface_toroidal_flux

    !> Gradient (gr, gz) = dPhi/d(R_ij, Z_ij) of flux_surface_toroidal_flux: through the
    !> Jacobian of the star map, the centroid and the field at the quadrature points.
    subroutine flux_gradient(field, nfp, r, z, gr, gz, status)
        class(sf_external_field_t), intent(in) :: field
        integer, intent(in) :: nfp
        real(dp), intent(in) :: r(:, :), z(:, :)
        real(dp), allocatable, intent(out) :: gr(:, :), gz(:, :)
        integer, intent(out) :: status
        real(dp) :: rho(nrho), wrho(nrho), r0, z0, orient, phi, c, s, weight, bphi, dbr, dbz
        real(dp), allocatable :: x(:, :), b(:, :), g(:, :, :), dth(:, :), rt(:), zt(:), jac(:), u(:)
        real(dp), allocatable :: hr(:, :), hz(:, :)
        integer :: nt, np, i, j, q, k

        nt = size(r, 1); np = size(r, 2)
        call gauss_legendre(nrho, rho, wrho)
        allocate (x(3, nt*nrho), b(3, nt*nrho), g(3, 3, nt*nrho), dth(nt, nt), rt(nt), zt(nt), &
            jac(nt), u(nt), hr(nt, nrho), hz(nt, nrho), gr(nt, np), gz(nt, np))
        call fourier_derivative(nt, 1.0_dp, dth)
        do j = 1, np
            r0 = sum(r(:, j))/nt; z0 = sum(z(:, j))/nt
            rt = matmul(dth, r(:, j)); zt = matmul(dth, z(:, j))
            orient = sign(1.0_dp, sum((r(:, j) - r0)*zt - (z(:, j) - z0)*rt))
            jac = orient*((r(:, j) - r0)*zt - (z(:, j) - z0)*rt)
            phi = 2*pi*(j - 1)/(nfp*np)
            c = cos(phi); s = sin(phi)
            do q = 1, nrho
                do i = 1, nt
                    x(:, i + (q - 1)*nt) = [(r0 + rho(q)*(r(i, j) - r0))*c, &
                        (r0 + rho(q)*(r(i, j) - r0))*s, z0 + rho(q)*(z(i, j) - z0)]
                end do
            end do
            call field%field_jacobian(x, b, g, status)
            if (status /= 0) return
            ! Phi_j = sum_i u_i jac_i; hr, hz: the field part per quadrature point
            u = 0
            do q = 1, nrho
                weight = wrho(q)*rho(q)*2*pi/(nt*np)
                do i = 1, nt
                    k = i + (q - 1)*nt
                    bphi = -s*b(1, k) + c*b(2, k)
                    dbr = -s*(g(1, 1, k)*c + g(1, 2, k)*s) + c*(g(2, 1, k)*c + g(2, 2, k)*s)
                    dbz = -s*g(1, 3, k) + c*g(2, 3, k)
                    u(i) = u(i) + weight*bphi
                    hr(i, q) = weight*jac(i)*dbr
                    hz(i, q) = weight*jac(i)*dbz
                end do
            end do
            gr(:, j) = orient*(u*zt - sum(u*zt)/nt - matmul(transpose(dth), u*(z(:, j) - z0)))
            gz(:, j) = orient*(matmul(transpose(dth), u*(r(:, j) - r0)) - u*rt + sum(u*rt)/nt)
            ! x_qi = centroid + rho_q (x_i - centroid)
            do q = 1, nrho
                gr(:, j) = gr(:, j) + rho(q)*hr(:, q) + (1 - rho(q))*sum(hr(:, q))/nt
                gz(:, j) = gz(:, j) + rho(q)*hz(:, q) + (1 - rho(q))*sum(hz(:, q))/nt
            end do
        end do
    end subroutine flux_gradient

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

    !> The trigonometric interpolant of f, sampled on a uniform (even) grid
    !> over theta and one field period, on the uniform nt x np grid.
    pure function flux_surface_resample(f, nt, np) result(g)
        real(dp), intent(in) :: f(:, :)
        integer, intent(in) :: nt, np
        real(dp) :: g(nt, np), tt(nt, size(f, 1)), tp(np, size(f, 2))
        tt = interpolation(size(f, 1), nt)
        tp = interpolation(size(f, 2), np)
        g = matmul(matmul(tt, f), transpose(tp))
    end function flux_surface_resample

    !> Rows: the interpolant on n uniform points of samples on n0 (even) uniform points.
    pure function interpolation(n0, n) result(t)
        integer, intent(in) :: n0, n
        real(dp) :: t(n, n0), d
        integer :: i, k, l

        do k = 1, n0
            do i = 1, n
                d = 2*pi*(real(i - 1, dp)/n - real(k - 1, dp)/n0)
                t(i, k) = 1 + cos(n0/2*d)
                do l = 1, n0/2 - 1
                    t(i, k) = t(i, k) + 2*cos(l*d)
                end do
                t(i, k) = t(i, k)/n0
            end do
        end do
    end function interpolation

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
