module milca_mrx_exterior
    ! Boundary-integral exterior (X2) of the plasma boundary Gamma of a relaxed
    ! equilibrium (docs/equilibrium-mrxmhd.md (8)-(11)). Outside Gamma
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
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_cart
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_exterior_neumann, toroidal_nystrom_surface_gradient, TNYS_OK
    implicit none
    private
    public :: mrx_exterior_t, mrx_coil_field_t, mrx_exterior_init, mrx_exterior_field
    public :: mrx_exterior_pressure, mrx_exterior_resample, mrx_exterior_grid
    integer, parameter, public :: MRX_EXT_OK = 0, MRX_EXT_BAD_INPUT = 1, MRX_EXT_FAILED = 2
    real(dp), parameter :: pi = acos(-1.0_dp)

    ! Biot-Savart field of filament coils at their currents (A).
    type, extends(sf_external_field_t) :: mrx_coil_field_t
        type(coil_set_t) :: coils
        real(dp), allocatable :: currents(:)
    contains
        procedure :: field => coil_field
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
        type(mrx_exterior_t), intent(in) :: ext
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: pts(:, :), b(:, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: u(:)
        type(toroidal_nystrom_t) :: op
        real(dp), allocatable :: g(:), uu(:), gs(:, :), bi(:, :), xt(:, :)
        real(dp) :: unit
        integer :: nt, np, npt, k, st
        status = MRX_EXT_BAD_INPUT
        call mrx_exterior_grid(ext, map, x, nt, np)
        npt = nt*np
        if (size(pts, 2) /= npt .or. size(b, 2) /= npt) return
        allocate (g(npt), uu(npt), gs(3, npt), xt(3, npt))
        call surface_grid(map, x, nt, np, pts, xt)
        call toroidal_nystrom_build(op, pts, nt, np, map%nfp, st)
        if (st /= TNYS_OK) return
        status = MRX_EXT_FAILED
        call ext%external%field(pts, b, st)
        if (st /= 0) return
        if (ext%circulation /= 0) then
            ! b_I scaled to the circulation c on Gamma (the grid mean of the
            ! theta circulations, exact for the trapezoidal rule)
            allocate (bi(3, npt))
            !$omp parallel do schedule(static)
            do k = 1, npt
                call coil_set_b_cart(ext%filament, [1.0_dp], pts(:, k), bi(:, k))
            end do
            !$omp end parallel do
            unit = 2*pi*sum(bi*xt)/npt
            if (.not. abs(unit) > 0) return
            b = b + (ext%circulation/unit)*bi
        end if
        do k = 1, npt
            g(k) = -dot_product(b(:, k), op%normal(:, k))
            b(:, k) = b(:, k) + g(k)*op%normal(:, k)
        end do
        call toroidal_nystrom_exterior_neumann(op, g, uu, st)
        if (st /= TNYS_OK) return
        call toroidal_nystrom_surface_gradient(op, uu, gs, st)
        if (st /= TNYS_OK) return
        b = b + gs
        if (present(u)) u = uu
        status = MRX_EXT_OK
    end subroutine

    subroutine mrx_exterior_pressure(ext, map, x, e, status)
        ! e = B^2/2 of the exterior field on the angular grid of map
        type(mrx_exterior_t), intent(in) :: ext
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

    subroutine surface_grid(map, x, nt, np, pts, xt)
        ! points and d/dtheta of Gamma on the Nystrom grid
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        integer, intent(in) :: nt, np
        real(dp), intent(out) :: pts(:, :), xt(:, :)
        real(dp) :: th, ph, a, c, s, r, z, rt, zt
        integer :: i, j, k, idx
        !$omp parallel do collapse(2) private(idx, th, ph, r, z, rt, zt, k, a, c, s)
        do j = 1, np
            do i = 1, nt
                idx = i + (j - 1)*nt
                th = 2*pi*(i - 1)/nt; ph = 2*pi*(j - 1)/(np*map%nfp)
                r = 0; z = 0; rt = 0; zt = 0
                do k = 1, map%nmode
                    a = map%m(k)*th - map%n(k)*map%nfp*ph
                    c = cos(a); s = sin(a)
                    r = r + x(k, 1)*c; rt = rt - map%m(k)*x(k, 1)*s
                    z = z + x(k, 2)*s; zt = zt + map%m(k)*x(k, 2)*c
                    if (size(x, 2) < 4) cycle
                    r = r + x(k, 3)*s; rt = rt + map%m(k)*x(k, 3)*c
                    z = z + x(k, 4)*c; zt = zt - map%m(k)*x(k, 4)*s
                end do
                pts(:, idx) = [r*cos(ph), r*sin(ph), z]
                xt(:, idx) = [rt*cos(ph), rt*sin(ph), zt]
            end do
        end do
        !$omp end parallel do
    end subroutine
end module milca_mrx_exterior
