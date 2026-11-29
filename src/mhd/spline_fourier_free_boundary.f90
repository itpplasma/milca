module milca_spline_fourier_free_boundary
    ! Free boundary of the spline-Fourier map (docs/spline-fourier-map.md,
    ! "Free boundary"). Outside the plasma boundary Gamma the field is
    !     B = B_e + grad u,   B_e = B_coil + Gamma_I b_I,
    ! b_I the field of a closed filament inside the plasma with circulation
    ! one around Gamma, Gamma_I = oint B . dX/dtheta dtheta of the plasma at
    ! rho = 1, and u the decaying single-valued potential with
    ! du/dn = -B_e . n on Gamma. u is a sum of point sources on a surface
    ! inside the plasma (method of fundamental solutions), repeated over the
    ! field periods, with strengths fitted to the Neumann data in least
    ! squares on a collocation grid of Gamma. Boundary force on the
    ! coefficients c of the boundary slot: the shape derivative of minus the
    ! exterior magnetic energy at fixed coil currents,
    !     F_c = int |B_t|^2/2 (dX/dc . n) dA,
    ! which the energy gradient of the map completes to
    ! int (|B_t|^2 - |B_in|^2 - 2 p)/2 (dX/dc . n) dA.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_cart
    use milca_ideal_fb_mgrid, only: mgrid_basis_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_point, sf_boundary_force_t, &
        SF_OK, SF_BAD_INPUT, SF_R, SF_Z
    implicit none
    private
    public :: sf_external_field_t, sf_vacuum_t, sf_vacuum_init, sf_vacuum_field
    public :: sf_vacuum_circulation, sf_mgrid_field_t
    real(dp), parameter :: pi = acos(-1.0_dp), mu0_si = 4.0e-7_dp*pi

    type, abstract :: sf_external_field_t
    contains
        procedure(external_field), deferred :: field
    end type
    abstract interface
        subroutine external_field(self, x, b, status)
            ! Field (T) of the coils at Cartesian points x(3, n) (m).
            import :: sf_external_field_t, dp
            class(sf_external_field_t), intent(in) :: self
            real(dp), intent(in) :: x(:, :)
            real(dp), intent(out) :: b(:, :)
            integer, intent(out) :: status
        end subroutine
    end interface

    ! Coil groups of an mgrid file at the currents extcur (A).
    type, extends(sf_external_field_t) :: sf_mgrid_field_t
        type(mgrid_basis_t) :: basis
        real(dp), allocatable :: extcur(:)
    contains
        procedure :: field => mgrid_field
    end type

    type, extends(sf_boundary_force_t) :: sf_vacuum_t
        ! Gamma: R = sum rc cos(m theta - n nfp phi), Z = sum zs sin(...)
        integer :: nfp = 1
        integer, allocatable :: m(:), n(:)
        real(dp), allocatable :: rc(:), zs(:)
        class(sf_external_field_t), allocatable :: external
        type(coil_set_t) :: filament
        ! point sources ys(3, nst nfine) of one period (Cartesian), theta
        ! fastest; w(nfine, nb) the strength basis along a line; unknowns
        ! q(nst, nb); collocation angles tc, pc
        real(dp), allocatable :: ys(:, :), w(:, :), tc(:), pc(:), q(:, :)
        integer :: nst = 0, nfine = 0, nb = 0
        ! QR factors of the collocation matrix (dgeqrf) at the last refactor
        real(dp), allocatable :: qr(:, :), tau(:)
        real(dp) :: circulation = 0, fd_step = 1.0e-4_dp
        real(dp) :: field_seconds = 0, fit_residual = 0, asymmetry = 0
        integer :: solves = 0, stiffness_calls = 0, stiffness_every = 1
        real(dp), allocatable :: h_last(:, :)
        ! refit the collocation matrix in every stiffness column (else use the
        ! factors of the unperturbed boundary)
        logical :: exact_columns = .true.
        ! keep circulation fixed in the force (outer iteration on it), so the
        ! force is the gradient of a functional and its Jacobian symmetric
        logical :: hold_circulation = .false.
    contains
        procedure :: force => vacuum_force
        procedure :: stiffness => vacuum_stiffness
    end type
contains
    subroutine mgrid_field(self, x, b, status)
        ! The trigonometric interpolant across the planes of the grid
        ! (mgrid_sample) summed at phi, cylindrical to Cartesian.
        class(sf_mgrid_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: rz(:, :), bc(:, :, :, :), bs(:, :, :, :)
        real(dp) :: phi, cyl(3), ang
        integer :: k, h, g, nh, ng
        nh = (self%basis%kp - 1)/2; ng = self%basis%ngroup
        allocate (rz(2, size(x, 2)), bc(3, 0:nh, ng, size(x, 2)), bs(3, 0:nh, ng, size(x, 2)))
        rz(1, :) = hypot(x(1, :), x(2, :)); rz(2, :) = x(3, :)
        call self%basis%sample(rz, self%basis%nfp, nh, bc, bs, status)
        if (status /= 0) return
        do k = 1, size(x, 2)
            phi = atan2(x(2, k), x(1, k))
            cyl = 0
            do g = 1, ng
                do h = 0, nh
                    ang = h*self%basis%nfp*phi
                    cyl = cyl + self%extcur(g)*(bc(:, h, g, k)*cos(ang) + bs(:, h, g, k)*sin(ang))
                end do
            end do
            b(:, k) = [cyl(1)*cos(phi) - cyl(2)*sin(phi), cyl(1)*sin(phi) + cyl(2)*cos(phi), cyl(3)]
        end do
    end subroutine

    pure subroutine surface_point(vac, theta, phi, x, xt, xp)
        ! Cartesian point of Gamma and its tangents d/dtheta, d/dphi.
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: theta, phi
        real(dp), intent(out) :: x(3), xt(3), xp(3)
        real(dp) :: r, z, rt, rp, zt, zp, a, c, s
        integer :: k
        r = 0; z = 0; rt = 0; rp = 0; zt = 0; zp = 0
        do k = 1, size(vac%m)
            a = vac%m(k)*theta - vac%n(k)*vac%nfp*phi
            c = cos(a); s = sin(a)
            r = r + vac%rc(k)*c; z = z + vac%zs(k)*s
            rt = rt - vac%rc(k)*vac%m(k)*s; rp = rp + vac%rc(k)*vac%n(k)*vac%nfp*s
            zt = zt + vac%zs(k)*vac%m(k)*c; zp = zp - vac%zs(k)*vac%n(k)*vac%nfp*c
        end do
        c = cos(phi); s = sin(phi)
        x = [r*c, r*s, z]
        xt = [rt*c, rt*s, zt]
        xp = [rp*c - r*s, rp*s + r*c, zp]
    end subroutine

    subroutine sf_vacuum_init(vac, map, external, axis_points, status, alpha, nsource)
        ! Gamma from the boundary slot of map, the filament through
        ! axis_points(3, :) (Cartesian, one full turn in increasing phi).
        ! Sources lie on Gamma with its m > 0 coefficients scaled by alpha
        ! (default 0.6), on nst lines theta = const; along each line the
        ! strength is a trigonometric polynomial of degree nh in nfp phi
        ! (nsource = (nst, nh)), sampled by point sources spaced at most d/4,
        ! d = (1 - alpha) a. Defaults: nst = max(2 mpol + 4, 2 pi a/d),
        ! nh = 2 ntor + 2 (0 for an axisymmetric boundary). Collocation on
        ! 2 nst x 2 (2 nh + 1) points of a period (at least 8 planes).
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        class(sf_external_field_t), intent(in) :: external
        real(dp), intent(in) :: axis_points(:, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: alpha
        integer, intent(in), optional :: nsource(2)
        real(dp) :: al, minor, d, xt(3), xp(3), r0, phi
        real(dp), allocatable :: rc(:), zs(:)
        integer :: nst, nh, nfine, ncp, i, j, k, b
        status = SF_BAD_INPUT
        al = 0.6_dp
        if (present(alpha)) al = alpha
        if (.not. (al > 0 .and. al < 1)) return
        allocate (vac%external, source=external)
        vac%nfp = map%nfp; vac%m = map%m; vac%n = map%n
        vac%rc = map%y(map%nbasis, :, SF_R); vac%zs = map%y(map%nbasis, :, SF_Z)
        r0 = vac%rc(1)
        minor = sqrt(sum(merge(vac%rc**2 + vac%zs**2, 0.0_dp, vac%m == 1))/2)
        if (.not. minor > 0) return
        d = (1 - al)*minor
        nst = max(2*maxval(map%m) + 4, ceiling(2*pi*minor/d))
        nh = 2*maxval(abs(map%n)) + merge(2, 0, maxval(abs(map%n)) > 0)
        if (present(nsource)) then
            nst = nsource(1); nh = nsource(2)
        end if
        if (nst < 4 .or. nh < 0) return
        nfine = max(4*(2*nh + 1), ceiling(4*2*pi*(r0 + minor)/(map%nfp*d)))
        vac%nst = nst; vac%nfine = nfine; vac%nb = 2*nh + 1
        rc = vac%rc; zs = vac%zs
        where (vac%m > 0)
            vac%rc = al*vac%rc; vac%zs = al*vac%zs
        end where
        allocate (vac%ys(3, nst*nfine), vac%w(nfine, 2*nh + 1))
        do j = 1, nfine
            phi = 2*pi*(j - 0.5_dp)/(map%nfp*nfine)
            do i = 1, nst
                call surface_point(vac, 2*pi*(i - 0.5_dp)/nst, phi, &
                    vac%ys(:, i + (j - 1)*nst), xt, xp)
            end do
            vac%w(j, 1) = 1
            do b = 1, nh
                vac%w(j, 2*b) = cos(b*map%nfp*phi); vac%w(j, 2*b + 1) = sin(b*map%nfp*phi)
            end do
        end do
        vac%w = vac%w/nfine
        vac%rc = rc; vac%zs = zs
        ncp = max(8, 2*(2*nh + 1))
        allocate (vac%tc(2*nst*ncp), vac%pc(2*nst*ncp))
        k = 0
        do j = 1, ncp
            do i = 1, 2*nst
                k = k + 1
                vac%tc(k) = 2*pi*(i - 1)/(2*nst)
                vac%pc(k) = 2*pi*(j - 1)/(map%nfp*ncp)
            end do
        end do
        call coil_set_from_polylines(vac%filament, [size(axis_points, 2)], axis_points, &
                                     status=status)
        if (status /= 0) return
        status = SF_OK
    end subroutine

    subroutine external_total(vac, x, b, status)
        ! B_e = B_coil + Gamma_I b_I at Cartesian points.
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        real(dp) :: bi(3)
        integer :: k
        call vac%external%field(x, b, status)
        if (status /= 0) return
        if (vac%circulation == 0) return
        !$omp parallel do default(shared) private(k, bi) schedule(static)
        do k = 1, size(x, 2)
            ! a current I along +phi has the circulation -mu0 I along theta
            call coil_set_b_cart(vac%filament, [-vac%circulation/mu0_si], x(:, k), bi)
            b(:, k) = b(:, k) + bi
        end do
        !$omp end parallel do
    end subroutine

    subroutine source_gradient(vac, x, n, g)
        ! g(:, j) = grad_x of sum over the field periods of 1/(4 pi |x - y_j|).
        type(sf_vacuum_t), intent(in) :: vac
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: g(:, :)
        integer, intent(in) :: n
        real(dp) :: y(3), d(3), r, c, s
        integer :: j, p
        g = 0
        do p = 0, vac%nfp - 1
            c = cos(2*pi*p/vac%nfp); s = sin(2*pi*p/vac%nfp)
            do j = 1, n
                y = [c*vac%ys(1, j) - s*vac%ys(2, j), s*vac%ys(1, j) + c*vac%ys(2, j), vac%ys(3, j)]
                d = x - y; r = norm2(d)
                g(:, j) = g(:, j) - d/(4*pi*r**3)
            end do
        end do
    end subroutine

    subroutine fit(vac, refactor, status)
        ! Source strengths q of grad u . n = -B_e . n at the collocation
        ! points, least squares by QR (new factors with refactor).
        type(sf_vacuum_t), intent(inout) :: vac
        logical, intent(in) :: refactor
        integer, intent(out) :: status
        real(dp), allocatable :: x(:, :), nh(:, :), be(:, :), rhs(:), work(:), g(:, :)
        real(dp) :: xt(3), xp(3), lw(1)
        integer :: nc, ns, k, info, lwork
        status = SF_BAD_INPUT
        nc = size(vac%tc); ns = vac%nst*vac%nb
        allocate (x(3, nc), nh(3, nc), be(3, nc), rhs(nc))
        do k = 1, nc
            call surface_point(vac, vac%tc(k), vac%pc(k), x(:, k), xt, xp)
            nh(:, k) = cross(xp, xt); nh(:, k) = nh(:, k)/norm2(nh(:, k))
        end do
        call external_total(vac, x, be, status)
        if (status /= 0) return
        rhs = -sum(be*nh, dim=1)
        if (refactor .or. .not. allocated(vac%qr)) then
            if (allocated(vac%qr)) deallocate (vac%qr, vac%tau)
            allocate (vac%qr(nc, ns), vac%tau(ns))
            !$omp parallel do default(shared) private(k, g) schedule(static)
            do k = 1, nc
                allocate (g(3, size(vac%ys, 2)))
                call source_gradient(vac, x(:, k), size(vac%ys, 2), g)
                vac%qr(k, :) = reshape(matmul(reshape(matmul(nh(:, k), g), &
                    [vac%nst, vac%nfine]), vac%w), [ns])
                deallocate (g)
            end do
            !$omp end parallel do
            call dgeqrf(nc, ns, vac%qr, nc, vac%tau, lw, -1, info)
            lwork = int(lw(1)); allocate (work(lwork))
            call dgeqrf(nc, ns, vac%qr, nc, vac%tau, work, lwork, info)
            if (info /= 0) return
            deallocate (work)
        end if
        call dormqr('L', 'T', nc, 1, ns, vac%qr, nc, vac%tau, rhs, nc, lw, -1, info)
        lwork = int(lw(1)); allocate (work(lwork))
        call dormqr('L', 'T', nc, 1, ns, vac%qr, nc, vac%tau, rhs, nc, work, lwork, info)
        if (info /= 0) return
        vac%fit_residual = norm2(rhs(ns + 1:nc))/max(tiny(1.0_dp), norm2(sum(be*nh, dim=1)))
        do k = ns, 1, -1
            rhs(k) = (rhs(k) - dot_product(vac%qr(k, k + 1:ns), rhs(k + 1:ns)))/vac%qr(k, k)
        end do
        vac%q = reshape(rhs(1:ns), [vac%nst, vac%nb])
        vac%solves = vac%solves + 1
        status = SF_OK
    end subroutine

    subroutine sf_vacuum_field(vac, theta, phi, bt, status, xout, normal, refactor)
        ! Tangential exterior field B_t (Cartesian, T) at the points (theta,
        ! phi) of Gamma. xout: the points, normal: outward dA n per
        ! d theta d phi.
        type(sf_vacuum_t), intent(inout) :: vac
        real(dp), intent(in) :: theta(:), phi(:)
        real(dp), intent(out) :: bt(:, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: xout(:, :), normal(:, :)
        logical, intent(in), optional :: refactor
        real(dp), allocatable :: x(:, :), be(:, :), g(:, :), strength(:)
        real(dp) :: xt(3), xp(3), nh(3), gu(3)
        integer :: k, ns
        integer(int64) :: t0, t1, rate
        logical :: again
        call system_clock(t0, rate)
        again = .true.
        if (present(refactor)) again = refactor
        call fit(vac, again, status)
        if (status /= SF_OK) return
        ns = size(vac%ys, 2)
        strength = reshape(matmul(vac%q, transpose(vac%w)), [ns])
        allocate (x(3, size(theta)), be(3, size(theta)))
        do k = 1, size(theta)
            call surface_point(vac, theta(k), phi(k), x(:, k), xt, xp)
            if (present(normal)) normal(:, k) = cross(xp, xt)
        end do
        call external_total(vac, x, be, status)
        if (status /= 0) return
        !$omp parallel do default(shared) private(k, g, gu, nh, xt, xp) schedule(static)
        do k = 1, size(theta)
            allocate (g(3, ns))
            call surface_point(vac, theta(k), phi(k), nh, xt, xp)
            nh = cross(xp, xt); nh = nh/norm2(nh)
            call source_gradient(vac, x(:, k), ns, g)
            gu = matmul(g, strength) + be(:, k)
            bt(:, k) = gu - dot_product(gu, nh)*nh
            deallocate (g)
        end do
        !$omp end parallel do
        if (present(xout)) xout = x
        call system_clock(t1)
        vac%field_seconds = vac%field_seconds + real(t1 - t0, dp)/rate
        status = SF_OK
    end subroutine

    subroutine force_vector(vac, map, fvec, refactor, status)
        ! F_c = int |B_t|^2/2 (dX/dc . n) dA for the R (1:nmode) and Z
        ! (nmode+1:2 nmode) coefficients of the boundary, on the quadrature
        ! grid of map.
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: fvec(:)
        logical, intent(in) :: refactor
        integer, intent(out) :: status
        real(dp), allocatable :: th(:), ph(:), bt(:, :), nrm(:, :), half(:)
        real(dp) :: a, nr
        integer :: i, j, k, idx, npt
        npt = map%ntheta*map%nphi
        allocate (th(npt), ph(npt), bt(3, npt), nrm(3, npt), half(npt))
        do j = 1, map%nphi
            do i = 1, map%ntheta
                idx = i + (j - 1)*map%ntheta
                th(idx) = map%theta(i); ph(idx) = map%phi(j)
            end do
        end do
        call sf_vacuum_field(vac, th, ph, bt, status, normal=nrm, refactor=refactor)
        if (status /= SF_OK) return
        half = 0.5_dp*sum(bt**2, dim=1)*4*pi**2/npt
        fvec = 0
        do idx = 1, npt
            nr = nrm(1, idx)*cos(ph(idx)) + nrm(2, idx)*sin(ph(idx))
            do k = 1, map%nmode
                a = map%m(k)*th(idx) - map%n(k)*map%nfp*ph(idx)
                fvec(k) = fvec(k) + half(idx)*cos(a)*nr
                fvec(map%nmode + k) = fvec(map%nmode + k) + half(idx)*sin(a)*nrm(3, idx)
            end do
        end do
        if (.not. all(ieee_is_finite(fvec))) status = SF_BAD_INPUT
    end subroutine

    subroutine vacuum_force(self, map, gradient, status)
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(inout) :: gradient(:, :, :)
        integer, intent(out) :: status
        real(dp) :: fvec(2*map%nmode)
        integer :: k
        self%rc = map%y(map%nbasis, :, SF_R); self%zs = map%y(map%nbasis, :, SF_Z)
        if (.not. self%hold_circulation) then
            call sf_vacuum_circulation(map, self%circulation, status)
            if (status /= SF_OK) return
        end if
        call force_vector(self, map, fvec, .true., status)
        if (status /= SF_OK) return
        do k = 1, map%nmode
            if (.not. map%fixed(map%nbasis, k, SF_R)) gradient(map%nbasis, k, SF_R) = &
                gradient(map%nbasis, k, SF_R) + fvec(k)
            if (.not. map%fixed(map%nbasis, k, SF_Z)) gradient(map%nbasis, k, SF_Z) = &
                gradient(map%nbasis, k, SF_Z) + fvec(map%nmode + k)
        end do
    end subroutine

    subroutine vacuum_stiffness(self, map, h, status)
        ! dF/dc by central differences in the boundary coefficients (the
        ! circulation held), symmetrised. h(2 nmode, 2 nmode), rows and
        ! columns as force_vector.
        class(sf_vacuum_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        real(dp) :: fp(2*map%nmode), fm(2*map%nmode), eps
        integer :: col, k, f
        ! modified Newton: the last differences for stiffness_every - 1 calls
        if (allocated(self%h_last)) then
            if (mod(self%stiffness_calls, self%stiffness_every) /= 0) then
                h = self%h_last
                self%stiffness_calls = self%stiffness_calls + 1
                status = SF_OK
                return
            end if
        end if
        h = 0
        self%rc = map%y(map%nbasis, :, SF_R); self%zs = map%y(map%nbasis, :, SF_Z)
        eps = self%fd_step*abs(self%rc(1))
        if (.not. self%exact_columns) call fit(self, .true., status)
        do col = 1, 2*map%nmode
            k = mod(col - 1, map%nmode) + 1; f = merge(SF_R, SF_Z, col <= map%nmode)
            if (map%fixed(map%nbasis, k, f)) cycle
            call shift(k, f, eps)
            call force_vector(self, map, fp, self%exact_columns, status)
            call shift(k, f, -2*eps)
            if (status == SF_OK) call force_vector(self, map, fm, self%exact_columns, status)
            call shift(k, f, eps)
            if (status /= SF_OK) return
            h(:, col) = (fp - fm)/(2*eps)
        end do
        self%asymmetry = maxval(abs(h - transpose(h)))/max(tiny(1.0_dp), maxval(abs(h)))
        h = 0.5_dp*(h + transpose(h))
        self%h_last = h
        self%stiffness_calls = self%stiffness_calls + 1
        status = SF_OK
    contains
        subroutine shift(kk, ff, d)
            integer, intent(in) :: kk, ff
            real(dp), intent(in) :: d
            if (ff == SF_R) then
                self%rc(kk) = self%rc(kk) + d
            else
                self%zs(kk) = self%zs(kk) + d
            end if
        end subroutine
    end subroutine

    subroutine sf_vacuum_circulation(map, circulation, status)
        ! oint B . dX/dtheta dtheta at rho = 1 (T m), mean over the planes of
        ! the quadrature grid.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: circulation
        integer, intent(out) :: status
        real(dp) :: x(3), b(3), jac, v(10)
        integer :: i, j, local
        circulation = 0; status = SF_OK
        do j = 1, map%nphi
            do i = 1, map%ntheta
                call sf_map_point(map, 1.0_dp, map%theta(i), map%phi(j), x, b, jac, local, v)
                if (local /= SF_OK) status = local
                circulation = circulation + (b(1)*v(3) + b(3)*v(7))
            end do
        end do
        circulation = circulation*2*pi/(map%ntheta*map%nphi)
    end subroutine

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
end module milca_spline_fourier_free_boundary
