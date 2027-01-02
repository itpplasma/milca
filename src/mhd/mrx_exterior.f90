module milca_mrx_exterior
    ! Boundary-integral exterior (X2) of the plasma boundary Gamma of a relaxed
    ! equilibrium (docs/equilibrium-mrxmhd.md (10)-(13)). Outside Gamma
    !     B = B_e + grad u,   B_e = B_coil + c b_I,
    ! b_I the field of a current on a closed filament along the axis, inside
    ! Gamma, with oint b_I . dX/dtheta dtheta = 1 on Gamma, so c is the
    ! poloidal circulation mu0 I_tor of the exterior field. u is harmonic,
    ! single valued and decaying, du/dn = -B_e . n on Gamma (n out of the
    ! plasma), and solves (1/2 - K) u = -S du/dn (FortFEM toroidal Nystrom)
    ! on a uniform grid of one field period of Gamma with about equal spacing
    ! in theta and phi, n_phi nfp = n_theta R0/a. On Gamma B = B_e,t + grad_s u.
    ! B^2/2 on the angular grid of a map is its trigonometric interpolant from
    ! that grid, band-limited to (2 mpol, 2 ntor).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_cart, &
        coil_set_b_jacobian
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient, TNYS_OK, &
        toroidal_nystrom_operator_jvp_many, toroidal_nystrom_solve_many, &
        toroidal_nystrom_surface_gradient_jvp
    implicit none
    private
    public :: mrx_exterior_t, mrx_coil_field_t, mrx_exterior_init, mrx_exterior_field
    public :: mrx_exterior_pressure, mrx_exterior_pressure_jvp, mrx_exterior_resample
    public :: mrx_exterior_grid
    integer, parameter, public :: MRX_EXT_OK = 0, MRX_EXT_BAD_INPUT = 1, MRX_EXT_FAILED = 2
    real(dp), parameter :: pi = acos(-1.0_dp)

    ! Biot-Savart field of filament coils at their currents (A).
    type, extends(sf_external_field_t) :: mrx_coil_field_t
        type(coil_set_t) :: coils
        real(dp), allocatable :: currents(:)
    contains
        procedure :: field => coil_field
        procedure :: field_jacobian => coil_field_jacobian
    end type

    ! exterior solution on the Nystrom grid: points, tangents d/dtheta,
    ! d/dphi, unit normal and area element, the filament field b_I with
    ! weight w = c/unit, B_e, the Neumann data g, the potential u and B; je
    ! and ji the Cartesian gradients of B_e and b_I when requested
    type :: exterior_state_t
        integer :: nt = 0, np = 0
        type(toroidal_nystrom_t) :: op
        real(dp), allocatable :: pts(:, :), xt(:, :), xp(:, :), nh(:, :), area(:)
        real(dp), allocatable :: bi(:, :), ji(:, :, :), be(:, :), je(:, :, :)
        real(dp), allocatable :: g(:), u(:), b(:, :)
        real(dp) :: unit = 1, w = 0, orientation = 1
    end type

    type :: mrx_exterior_t
        integer :: nfp = 1
        class(sf_external_field_t), allocatable :: external
        ! filament along the axis, one full turn
        type(coil_set_t) :: filament
        ! c = mu0 I_tor (T m)
        real(dp) :: circulation = 0
        ! Nystrom grid (n_theta, n_phi per period); 0 selects the default
        integer :: grid(2) = 0
        ! Solution of the last surface kept_x. Residual, Jacobian and field of one
        ! Newton step need the same operators, whose assembly is the largest cost.
        type(exterior_state_t) :: kept
        real(dp), allocatable :: kept_x(:, :)
    end type

contains
    subroutine coil_field(self, x, b, status)
        class(mrx_coil_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(out) :: status
        integer :: k
        !$omp parallel do schedule(static)
        do k = 1, size(x, 2)
            call coil_set_b_cart(self%coils, self%currents, x(:, k), b(:, k))
        end do
        !$omp end parallel do
        status = 0
    end subroutine

    subroutine coil_field_jacobian(self, x, b, j, status, h)
        class(mrx_coil_field_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: b(:, :), j(:, :, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: h(:, :, :, :)
        integer :: k
        !$omp parallel do schedule(static)
        do k = 1, size(x, 2)
            if (present(h)) then
                call coil_set_b_jacobian(self%coils, self%currents, x(:, k), b(:, k), &
                                         j(:, :, k), h(:, :, :, k))
            else
                call coil_set_b_jacobian(self%coils, self%currents, x(:, k), b(:, k), &
                                         j(:, :, k))
            end if
        end do
        !$omp end parallel do
        status = 0
    end subroutine

    subroutine mrx_exterior_init(ext, nfp, external, circulation, raxis, zaxis, status, &
                                 rsaxis, zcaxis, grid)
        ! The axis R = sum raxis(n) cos(-n nfp phi) [+ rsaxis(n) sin(...)],
        ! Z = sum zaxis(n) sin(-n nfp phi) [+ zcaxis(n) cos(...)] carries the
        ! filament.
        type(mrx_exterior_t), intent(out) :: ext
        integer, intent(in) :: nfp
        class(sf_external_field_t), intent(in) :: external
        real(dp), intent(in) :: circulation, raxis(0:), zaxis(0:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: rsaxis(0:), zcaxis(0:)
        integer, intent(in), optional :: grid(2)
        real(dp), allocatable :: pts(:, :)
        real(dp) :: phi, r, z
        integer :: npt, j, n
        status = MRX_EXT_BAD_INPUT
        if (nfp < 1 .or. size(zaxis) /= size(raxis)) return
        ext%nfp = nfp
        allocate (ext%external, source=external)
        ext%circulation = circulation
        if (present(grid)) ext%grid = grid
        npt = 64*nfp
        allocate (pts(3, npt))
        do j = 1, npt
            phi = 2*pi*(j - 1)/npt
            r = 0; z = 0
            do n = 0, size(raxis) - 1
                r = r + raxis(n)*cos(n*nfp*phi)
                z = z - zaxis(n)*sin(n*nfp*phi)
                if (present(rsaxis)) r = r - rsaxis(n)*sin(n*nfp*phi)
                if (present(zcaxis)) z = z + zcaxis(n)*cos(n*nfp*phi)
            end do
            pts(:, j) = [r*cos(phi), r*sin(phi), z]
        end do
        call coil_set_from_polylines(ext%filament, [npt], pts, status=status)
        status = merge(MRX_EXT_OK, MRX_EXT_BAD_INPUT, status == 0)
    end subroutine

    subroutine mrx_exterior_grid(ext, map, x, nt, np)
        ! Nystrom grid: n_theta >= max(48, map grid), n_phi nfp = n_theta R0/a,
        ! at least the map grid, a from the m = 1 coefficients.
        type(mrx_exterior_t), intent(in) :: ext
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        integer, intent(out) :: nt, np
        real(dp) :: minor
        minor = sqrt(sum(merge(sum(x**2, 2), 0.0_dp, map%m == 1))/2)
        nt = max(48, map%ntheta)
        np = max(map%nphi, ceiling(nt*x(1, 1)/(minor*map%nfp)))
        if (ext%grid(1) > 0) nt = ext%grid(1)
        if (ext%grid(2) > 0) np = ext%grid(2)
    end subroutine

    subroutine mrx_exterior_field(ext, map, x, pts, b, status, u)
        ! Gamma: R = sum x(k, 1) cos(m_k theta - n_k nfp phi), Z = sum x(k, 2)
        ! sin(...) [+ x(k, 3) sin, x(k, 4) cos] on the modes of map. pts(3,
        ! nt np) the Cartesian grid points theta_i = 2 pi (i - 1)/nt, phi_j =
        ! 2 pi (j - 1)/(np nfp), point i + (j - 1) nt, b the exterior field
        ! there and u its potential (mrx_exterior_grid gives nt, np).
        type(mrx_exterior_t), intent(inout) :: ext
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: pts(:, :), b(:, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: u(:)
        integer :: nt, np
        status = MRX_EXT_BAD_INPUT
        call mrx_exterior_grid(ext, map, x, nt, np)
        if (size(pts, 2) /= nt*np .or. size(b, 2) /= nt*np) return
        call exterior_state(ext, map, x, status)
        if (status /= MRX_EXT_OK) return
        pts = ext%kept%pts; b = ext%kept%b
        if (present(u)) u = ext%kept%u
    end subroutine

    subroutine exterior_state(ext, map, x, status)
        ! The solution (10)-(12) on the Nystrom grid in ext%kept.
        type(mrx_exterior_t), intent(inout), target :: ext
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        integer, intent(out) :: status
        type(exterior_state_t), pointer :: s
        real(dp), allocatable :: gs(:, :)
        real(dp) :: a(3)
        integer :: npt, k, st, nt, np
        call mrx_exterior_grid(ext, map, x, nt, np)
        status = MRX_EXT_OK
        if (allocated(ext%kept_x)) then
            if (ext%kept%nt == nt .and. ext%kept%np == np .and. size(ext%kept_x) == size(x)) then
                if (all(abs(ext%kept_x - x) <= 0)) return
            end if
            deallocate (ext%kept_x)
        end if
        status = MRX_EXT_BAD_INPUT
        ext%kept = exterior_state_t()
        s => ext%kept
        s%nt = nt; s%np = np
        npt = nt*np
        allocate (s%pts(3, npt), s%xt(3, npt), s%xp(3, npt), s%nh(3, npt), s%area(npt))
        allocate (s%be(3, npt), s%g(npt), s%u(npt), s%b(3, npt), gs(3, npt))
        call surface_grid(map, x, s%nt, s%np, s%pts, s%xt, s%xp)
        call toroidal_nystrom_build(s%op, s%pts, s%nt, s%np, map%nfp, st)
        if (st /= TNYS_OK) return
        s%orientation = s%op%orientation
        status = MRX_EXT_FAILED
        call ext%external%field(s%pts, s%be, st)
        if (st /= 0) return
        if (ext%circulation /= 0) then
            ! b_I scaled to the circulation c on Gamma (the grid mean of the
            ! theta circulations, exact for the trapezoidal rule)
            allocate (s%bi(3, npt))
            !$omp parallel do schedule(static)
            do k = 1, npt
                call coil_set_b_cart(ext%filament, [1.0_dp], s%pts(:, k), s%bi(:, k))
            end do
            !$omp end parallel do
            s%unit = 2*pi*sum(s%bi*s%xt)/npt
            if (.not. abs(s%unit) > 0) return
            s%w = ext%circulation/s%unit
            s%be = s%be + s%w*s%bi
        end if
        ! the outward normal of the analytic tangents, oriented as the operators
        do k = 1, npt
            a = s%orientation*cross(s%xt(:, k), s%xp(:, k))
            s%area(k) = norm2(a)
            s%nh(:, k) = a/s%area(k)
            s%g(k) = -dot_product(s%be(:, k), s%nh(:, k))
            s%b(:, k) = s%be(:, k) + s%g(k)*s%nh(:, k)
        end do
        call toroidal_nystrom_exterior_neumann(s%op, s%g, s%u, st)
        if (st /= TNYS_OK) return
        call toroidal_nystrom_surface_gradient(s%op, s%u, gs, st)
        if (st /= TNYS_OK) return
        s%b = s%b + gs
        ext%kept_x = x
        status = MRX_EXT_OK
    end subroutine

    subroutine field_gradients(ext, status)
        ! je and ji of ext%kept, the gradients of B_e and of the filament field
        type(mrx_exterior_t), intent(inout), target :: ext
        integer, intent(out) :: status
        type(exterior_state_t), pointer :: s
        real(dp), allocatable :: b(:, :)
        integer :: k, npt
        s => ext%kept
        status = MRX_EXT_OK
        if (allocated(s%je)) return
        npt = s%nt*s%np
        allocate (s%je(3, 3, npt), b(3, npt))
        call ext%external%field_jacobian(s%pts, b, s%je, k)
        if (k /= 0) then
            deallocate (s%je)
            status = MRX_EXT_FAILED
            return
        end if
        if (.not. allocated(s%bi)) return
        allocate (s%ji(3, 3, npt))
        !$omp parallel do schedule(static)
        do k = 1, npt
            call coil_set_b_jacobian(ext%filament, [1.0_dp], s%pts(:, k), b(:, k), s%ji(:, :, k))
        end do
        !$omp end parallel do
        s%je = s%je + s%w*s%ji
    end subroutine

    subroutine mrx_exterior_pressure(ext, map, x, e, status)
        ! e = B^2/2 of the exterior field on the angular grid of map
        type(mrx_exterior_t), intent(inout) :: ext
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: e(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: pts(:, :), b(:, :)
        integer :: nt, np
        call mrx_exterior_grid(ext, map, x, nt, np)
        allocate (pts(3, nt*np), b(3, nt*np))
        call mrx_exterior_field(ext, map, x, pts, b, status)
        if (status /= MRX_EXT_OK) return
        call mrx_exterior_resample(map, reshape(sum(b**2, 1)/2, [nt, np]), e)
    end subroutine

    subroutine mrx_exterior_pressure_jvp(ext, map, x, dx, e, de, status)
        ! e as in mrx_exterior_pressure and its exact derivatives de(:, :, c)
        ! along the boundary changes dx(:, :, c), all at once: along the
        ! displacement dX of the grid points the fields change by their
        ! gradients, the normal by dn = (dA - n (n . dA))/|A| (A the area
        ! normal), w by -w dunit/unit, g = -B_e . n, and the potential by
        !     du = (1/2 - K)^-1 (dK u - dS g - S dg),
        ! the shape derivative of the discrete operators (FortFEM).
        type(mrx_exterior_t), intent(inout), target :: ext
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :), dx(:, :, :)
        real(dp), intent(out) :: e(:, :), de(:, :, :)
        integer, intent(out) :: status
        type(exterior_state_t), pointer :: s
        real(dp), allocatable :: dpts(:, :, :), dxt(:, :, :), dxp(:, :, :), dg(:, :)
        real(dp), allocatable :: db(:, :, :), dunit(:), sv(:, :), kw(:, :), du(:, :)
        real(dp), allocatable :: dgs(:, :)
        real(dp) :: dbe(3), da(3), dn(3)
        integer :: nt, np, npt, ncol, col, k, st, fail
        call exterior_state(ext, map, x, status)
        if (status == MRX_EXT_OK) call field_gradients(ext, status)
        if (status /= MRX_EXT_OK) return
        s => ext%kept
        nt = s%nt; np = s%np; npt = nt*np; ncol = size(dx, 3)
        call mrx_exterior_resample(map, reshape(sum(s%b**2, 1)/2, [nt, np]), e)
        status = MRX_EXT_FAILED
        allocate (dpts(3, npt, ncol), dxt(3, npt, ncol), dxp(3, npt, ncol))
        allocate (dg(npt, ncol), db(3, npt, ncol), dunit(ncol))
        dunit = 0
        do col = 1, ncol
            call surface_grid(map, dx(:, :, col), nt, np, dpts(:, :, col), dxt(:, :, col), &
                              dxp(:, :, col))
            if (.not. allocated(s%bi)) cycle
            do k = 1, npt
                dunit(col) = dunit(col) + dot_product(matmul(s%ji(:, :, k), dpts(:, k, col)), &
                                                      s%xt(:, k)) &
                    + dot_product(s%bi(:, k), dxt(:, k, col))
            end do
            dunit(col) = 2*pi*dunit(col)/npt
        end do
        !$omp parallel do collapse(2) default(shared) private(col, k, dbe, da, dn)
        do col = 1, ncol
            do k = 1, npt
                dbe = matmul(s%je(:, :, k), dpts(:, k, col))
                if (allocated(s%bi)) dbe = dbe - s%w*dunit(col)/s%unit*s%bi(:, k)
                da = s%orientation*(cross(dxt(:, k, col), s%xp(:, k)) + &
                                    cross(s%xt(:, k), dxp(:, k, col)))
                dn = (da - s%nh(:, k)*dot_product(s%nh(:, k), da))/s%area(k)
                dg(k, col) = -dot_product(dbe, s%nh(:, k)) - dot_product(s%be(:, k), dn)
                db(:, k, col) = dbe + dg(k, col)*s%nh(:, k) + s%g(k)*dn
            end do
        end do
        !$omp end parallel do
        allocate (sv(npt, ncol), kw(npt, ncol), du(npt, ncol))
        call toroidal_nystrom_operator_jvp_many(s%op, dpts, s%g, s%u, sv, kw, st)
        if (st /= TNYS_OK) return
        kw = kw - sv - matmul(s%op%single, dg)
        call toroidal_nystrom_solve_many(s%op, kw, du, st)
        if (st /= TNYS_OK) return
        fail = MRX_EXT_OK
        !$omp parallel do default(shared) private(col, dgs, st) reduction(max:fail)
        do col = 1, ncol
            allocate (dgs(3, npt))
            call toroidal_nystrom_surface_gradient_jvp(s%op, s%u, du(:, col), dpts(:, :, col), &
                                                       dgs, st)
            if (st /= TNYS_OK) then
                fail = MRX_EXT_FAILED
            else
                call mrx_exterior_resample(map, reshape(sum(s%b*(db(:, :, col) + dgs), 1), &
                                                        [nt, np]), de(:, :, col))
            end if
            deallocate (dgs)
        end do
        !$omp end parallel do
        status = fail
    end subroutine

    subroutine mrx_exterior_resample(map, f, e)
        ! e on the grid of map from f(nt, np) on theta_i = 2 pi (i - 1)/nt,
        ! phi_j = 2 pi (j - 1)/(np nfp): its Fourier coefficients
        ! c(m, n) of exp(i (m theta - n nfp phi)), |m| <= M, |n| <= N, with M
        ! = min(2 mpol, (nt - 1)/2) and N = min(2 ntor, (np - 1)/2), summed
        ! on the map grid.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: f(:, :)
        real(dp), intent(out) :: e(:, :)
        complex(dp), allocatable :: et(:, :), ep(:, :), c(:, :)
        integer :: nt, np, mm, nn, i, j, m, n
        nt = size(f, 1); np = size(f, 2)
        mm = min(2*map%mpol, (nt - 1)/2); nn = min(2*map%ntor, (np - 1)/2)
        allocate (et(-mm:mm, nt), ep(np, -nn:nn))
        do i = 1, nt
            do m = -mm, mm
                et(m, i) = exp(cmplx(0, -m*2*pi*(i - 1)/nt, dp))/nt
            end do
        end do
        do n = -nn, nn
            do j = 1, np
                ep(j, n) = exp(cmplx(0, n*2*pi*(j - 1)/np, dp))/np
            end do
        end do
        c = matmul(matmul(et, cmplx(f, 0, dp)), ep)
        e = real(matmul(matmul(map%eth(:, -mm:mm), c), transpose(map%eph(:, -nn:nn))))
    end subroutine

    subroutine surface_grid(map, x, nt, np, pts, xt, xp)
        ! points and d/dtheta, d/dphi of Gamma on the Nystrom grid (linear in x)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        integer, intent(in) :: nt, np
        real(dp), intent(out) :: pts(:, :), xt(:, :), xp(:, :)
        real(dp) :: th, ph, a, c, s, r, z, rt, zt, rp, zp, wn
        integer :: i, j, k, idx
        !$omp parallel do collapse(2) private(idx, th, ph, r, z, rt, zt, rp, zp, wn, k, a, c, s)
        do j = 1, np
            do i = 1, nt
                idx = i + (j - 1)*nt
                th = 2*pi*(i - 1)/nt; ph = 2*pi*(j - 1)/(np*map%nfp)
                r = 0; z = 0; rt = 0; zt = 0; rp = 0; zp = 0
                do k = 1, map%nmode
                    a = map%m(k)*th - map%n(k)*map%nfp*ph
                    c = cos(a); s = sin(a); wn = map%n(k)*map%nfp
                    r = r + x(k, 1)*c; rt = rt - map%m(k)*x(k, 1)*s; rp = rp + wn*x(k, 1)*s
                    z = z + x(k, 2)*s; zt = zt + map%m(k)*x(k, 2)*c; zp = zp - wn*x(k, 2)*c
                    if (size(x, 2) < 4) cycle
                    r = r + x(k, 3)*s; rt = rt + map%m(k)*x(k, 3)*c; rp = rp - wn*x(k, 3)*c
                    z = z + x(k, 4)*c; zt = zt - map%m(k)*x(k, 4)*s; zp = zp + wn*x(k, 4)*s
                end do
                pts(:, idx) = [r*cos(ph), r*sin(ph), z]
                xt(:, idx) = [rt*cos(ph), rt*sin(ph), zt]
                xp(:, idx) = [rp*cos(ph) - r*sin(ph), rp*sin(ph) + r*cos(ph), zp]
            end do
        end do
        !$omp end parallel do
    end subroutine

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
end module milca_mrx_exterior
