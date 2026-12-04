module milca_exterior_nystrom
    ! Exterior vacuum field on a closed toroidal surface Gamma by the boundary
    ! integral equation (roadmap X2), and its linear response to a motion of
    ! Gamma, on a uniform grid of one field period: theta_i = 2 pi (i - 1)/nt,
    ! phi_j = 2 pi (j - 1)/(np nfp), point k = i + (j - 1) nt, cylindrical
    ! components (R, phi, Z) throughout.
    !
    ! Field. B = B_e + grad u outside Gamma, B_e the given external field
    ! (coils and a filament carrying the plasma current), u harmonic, single
    ! valued and decaying with du/dn = -B_e . n (n out of the plasma). The
    ! Neumann problem is solved by FortFEM's toroidal Nystrom operators, for
    ! np = 1 (axisymmetric Gamma and B_e) by the toroidal-mode operators at
    ! n = 0. On Gamma, B = B_e - (B_e . n) n + grad_s u is tangential, and
    !     f = |B|^2/2
    ! is the magnetic pressure whose shape derivative is the boundary force.
    !
    ! Response. A motion V of the grid points (V_R, V_Z; no V_phi) changes
    ! f at a moving point by
    !     df = B . grad_s u' - V_n II(B, B) + V . grad_s f,
    ! where u' is harmonic outside with du'/dn = div_s(V_n B), V_n = V . n and
    ! II(B, B) = B . ((B . grad) n). The first two terms are the shape
    ! derivative of the Neumann solution (Eulerian u', and n . d_n B . B =
    ! -II(B, B) for a curl-free field tangent to Gamma), the third the
    ! transport along Gamma. The area normal N = X_theta x X_zeta changes by
    ! dN = V_theta x X_zeta + X_theta x V_zeta. Every u' takes one more
    ! back-substitution on the factorised operator.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_exterior_neumann, toroidal_nystrom_periodic_derivative, &
        TNYS_OK
    use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, &
        toroidal_mode_nystrom_build, toroidal_mode_nystrom_exterior_neumann, TMNYS_OK
    implicit none
    private
    public :: exterior_nystrom_t, exterior_nystrom_points, exterior_nystrom_solve
    public :: exterior_nystrom_response
    integer, parameter, public :: EXTN_OK = 0, EXTN_BAD_INPUT = 1, EXTN_FAILED = 2
    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: exterior_nystrom_t
        integer :: nt = 0, np = 0, nfp = 1, n = 0
        ! area weight of one grid point (dtheta dzeta); +1 if X_theta x X_zeta
        ! points out of the plasma
        real(dp) :: weight = 0, orientation = 1
        type(toroidal_nystrom_t), allocatable :: op3
        type(toroidal_mode_nystrom_t), allocatable :: op2
        ! d/dtheta (nt, nt) and d/dzeta (np, np) on the grid
        real(dp), allocatable :: dt(:, :), dz(:, :), phi(:)
        ! tangents, outward area normal N, unit normal, metric (tt, tz, zz)
        real(dp), allocatable :: xt(:, :), xz(:, :), area(:, :), normal(:, :)
        real(dp), allocatable :: metric(:, :), jac(:)
        ! field B = alpha X_theta + beta X_zeta, f = |B|^2/2, grad_s f, II(B, B)
        real(dp), allocatable :: b(:, :), alpha(:), beta(:), f(:), gradf(:, :), &
            curvature(:)
    end type

contains

    subroutine exterior_nystrom_points(rz, nt, np, nfp, x)
        ! Cartesian points x(3, nt np) of the grid with (R, Z) = rz(:, k).
        real(dp), intent(in) :: rz(:, :)
        integer, intent(in) :: nt, np, nfp
        real(dp), intent(out) :: x(:, :)
        real(dp) :: phi
        integer :: i, j, k
        do j = 1, np
            phi = 2*pi*(j - 1)/(np*nfp)
            do i = 1, nt
                k = i + (j - 1)*nt
                x(:, k) = [rz(1, k)*cos(phi), rz(1, k)*sin(phi), rz(2, k)]
            end do
        end do
    end subroutine

    subroutine exterior_nystrom_solve(ext, rz, nt, np, nfp, be, status)
        ! The field on Gamma, (R, Z) = rz(:, k), from the Cartesian external
        ! field be(3, k) at the points of exterior_nystrom_points.
        type(exterior_nystrom_t), intent(inout) :: ext
        real(dp), intent(in) :: rz(:, :), be(:, :)
        integer, intent(in) :: nt, np, nfp
        integer, intent(out) :: status
        real(dp), allocatable :: x(:, :), bc(:, :), g(:), u(:), ug(:, :), nth(:, :), &
            nze(:, :)
        real(dp) :: volume, c, s
        integer :: k, st
        status = EXTN_BAD_INPUT
        ext = exterior_nystrom_t()
        ext%nt = nt; ext%np = np; ext%nfp = nfp; ext%n = nt*np
        if (any(shape(rz) /= [2, ext%n]) .or. any(shape(be) /= [3, ext%n])) return
        ext%weight = (2*pi/nt)*(2*pi/(np*nfp))
        ext%dt = toroidal_nystrom_periodic_derivative(nt)
        ext%dz = nfp*toroidal_nystrom_periodic_derivative(np)
        ext%phi = [(2*pi*(k - 1)/(np*nfp), k = 1, np)]
        allocate (x(3, ext%n), bc(3, ext%n), g(ext%n), u(ext%n))
        x = 0
        x(1, :) = rz(1, :); x(3, :) = rz(2, :)
        ext%xt = d_theta(ext, x)
        ext%xz = d_zeta(ext, x)
        allocate (ext%area(3, ext%n), ext%normal(3, ext%n), ext%jac(ext%n), &
            ext%metric(3, ext%n))
        volume = 0
        do k = 1, ext%n
            ext%area(:, k) = cross(ext%xt(:, k), ext%xz(:, k))
            volume = volume + dot_product(x(:, k), ext%area(:, k))
            ext%metric(:, k) = [dot_product(ext%xt(:, k), ext%xt(:, k)), &
                dot_product(ext%xt(:, k), ext%xz(:, k)), &
                dot_product(ext%xz(:, k), ext%xz(:, k))]
        end do
        ext%orientation = merge(1.0_dp, -1.0_dp, volume > 0)
        ext%area = ext%orientation*ext%area
        ext%jac = norm2(ext%area, dim=1)
        if (any(.not. ext%jac > 0)) return
        do k = 1, ext%n
            ext%normal(:, k) = ext%area(:, k)/ext%jac(k)
            c = cos(ext%phi((k - 1)/nt + 1)); s = sin(ext%phi((k - 1)/nt + 1))
            bc(:, k) = [c*be(1, k) + s*be(2, k), -s*be(1, k) + c*be(2, k), be(3, k)]
            g(k) = -dot_product(bc(:, k), ext%normal(:, k))
        end do
        status = EXTN_FAILED
        if (np == 1) then
            allocate (ext%op2)
            call toroidal_mode_nystrom_build(ext%op2, rz, 0, st)
            if (st /= TMNYS_OK) return
            call toroidal_mode_nystrom_exterior_neumann(ext%op2, g, u, st)
            if (st /= TMNYS_OK) return
        else
            allocate (ext%op3)
            block
                real(dp), allocatable :: xc(:, :)
                allocate (xc(3, ext%n))
                call exterior_nystrom_points(rz, nt, np, nfp, xc)
                call toroidal_nystrom_build(ext%op3, xc, nt, np, nfp, st)
            end block
            if (st /= TNYS_OK) return
            call toroidal_nystrom_exterior_neumann(ext%op3, g, u, st)
            if (st /= TNYS_OK) return
        end if
        ug = surface_gradient(ext, u)
        ext%b = bc + spread(g, 1, 3)*ext%normal + ug
        call tangent_components(ext, ext%b, ext%alpha, ext%beta)
        ext%f = 0.5_dp*sum(ext%b**2, dim=1)
        ext%gradf = surface_gradient(ext, ext%f)
        nth = d_theta(ext, ext%normal)
        nze = d_zeta(ext, ext%normal)
        allocate (ext%curvature(ext%n))
        do k = 1, ext%n
            ext%curvature(k) = dot_product(ext%b(:, k), ext%alpha(k)*nth(:, k) &
                + ext%beta(k)*nze(:, k))
        end do
        status = EXTN_OK
    end subroutine

    subroutine exterior_nystrom_response(ext, v, df, dn, status)
        ! df(:, l) and dN(3, :, l) for the motions v(1:2, :, l) = (V_R, V_Z).
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: v(:, :, :)
        real(dp), intent(out) :: df(:, :), dn(:, :, :)
        integer, intent(out) :: status
        real(dp), allocatable :: gp(:, :), up(:, :)
        integer :: l, nl, st
        status = EXTN_BAD_INPUT
        nl = size(v, 3)
        if (size(v, 1) /= 2 .or. size(v, 2) /= ext%n) return
        if (any(shape(df) /= [ext%n, nl]) .or. any(shape(dn) /= [3, ext%n, nl])) return
        allocate (gp(ext%n, nl), up(ext%n, nl))
        st = 0
        !$omp parallel do default(shared) private(l) schedule(dynamic)
        do l = 1, nl
            call neumann_data(ext, v(:, :, l), gp(:, l), df(:, l), dn(:, :, l))
        end do
        !$omp end parallel do
        if (allocated(ext%op2)) then
            call toroidal_mode_nystrom_exterior_neumann(ext%op2, gp, up, st)
            if (st /= TMNYS_OK) st = 1
        else
            !$omp parallel do default(shared) private(l) reduction(max:st) &
            !$omp schedule(dynamic)
            do l = 1, nl
                call neumann_one(l, st)
            end do
            !$omp end parallel do
        end if
        status = EXTN_FAILED
        if (st /= 0) return
        !$omp parallel do default(shared) private(l) schedule(static)
        do l = 1, nl
            df(:, l) = df(:, l) + along_field(ext, up(:, l))
        end do
        !$omp end parallel do
        status = EXTN_OK
    contains
        subroutine neumann_one(col, worst)
            integer, intent(in) :: col
            integer, intent(inout) :: worst
            integer :: s1
            call toroidal_nystrom_exterior_neumann(ext%op3, gp(:, col), up(:, col), s1)
            if (s1 /= TNYS_OK) worst = 1
        end subroutine
    end subroutine

    subroutine neumann_data(ext, v, g, df, dn)
        ! g = div_s(V_n B), the local part -V_n II(B, B) + V . grad_s f of df
        ! and dN for one motion v(2, n).
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: v(:, :)
        real(dp), intent(out) :: g(:), df(:), dn(:, :)
        real(dp), allocatable :: vc(:, :), vt(:, :), vz(:, :), vn(:), ja(:), jb(:)
        integer :: k
        allocate (vc(3, ext%n))
        vc(1, :) = v(1, :); vc(2, :) = 0; vc(3, :) = v(2, :)
        vn = sum(vc*ext%normal, dim=1)
        ja = ext%jac*vn*ext%alpha
        jb = ext%jac*vn*ext%beta
        g = (scalar_theta(ext, ja) + scalar_zeta(ext, jb))/ext%jac
        df = -vn*ext%curvature + sum(vc*ext%gradf, dim=1)
        vt = d_theta(ext, vc)
        vz = d_zeta(ext, vc)
        do k = 1, ext%n
            dn(:, k) = ext%orientation*(cross(vt(:, k), ext%xz(:, k)) &
                + cross(ext%xt(:, k), vz(:, k)))
        end do
    end subroutine

    function along_field(ext, u) result(d)
        ! B . grad_s u = alpha u_theta + beta u_zeta.
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: u(:)
        real(dp) :: d(size(u))
        d = ext%alpha*scalar_theta(ext, u) + ext%beta*scalar_zeta(ext, u)
    end function

    function surface_gradient(ext, u) result(grad)
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: u(:)
        real(dp) :: grad(3, size(u))
        real(dp) :: ut(size(u)), uz(size(u)), det, a, c
        integer :: k
        ut = scalar_theta(ext, u)
        uz = scalar_zeta(ext, u)
        do k = 1, size(u)
            associate (m => ext%metric(:, k))
                det = m(1)*m(3) - m(2)**2
                a = (m(3)*ut(k) - m(2)*uz(k))/det
                c = (m(1)*uz(k) - m(2)*ut(k))/det
            end associate
            grad(:, k) = a*ext%xt(:, k) + c*ext%xz(:, k)
        end do
    end function

    subroutine tangent_components(ext, w, a, c)
        ! w = a X_theta + c X_zeta for tangential w.
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: w(:, :)
        real(dp), allocatable, intent(out) :: a(:), c(:)
        real(dp) :: wt, wz, det
        integer :: k
        allocate (a(ext%n), c(ext%n))
        do k = 1, ext%n
            wt = dot_product(w(:, k), ext%xt(:, k))
            wz = dot_product(w(:, k), ext%xz(:, k))
            associate (m => ext%metric(:, k))
                det = m(1)*m(3) - m(2)**2
                a(k) = (m(3)*wt - m(2)*wz)/det
                c(k) = (m(1)*wz - m(2)*wt)/det
            end associate
        end do
    end subroutine

    function scalar_theta(ext, u) result(d)
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: u(:)
        real(dp) :: d(size(u))
        d = reshape(matmul(ext%dt, reshape(u, [ext%nt, ext%np])), [ext%n])
    end function

    function scalar_zeta(ext, u) result(d)
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: u(:)
        real(dp) :: d(size(u))
        d = reshape(matmul(reshape(u, [ext%nt, ext%np]), transpose(ext%dz)), [ext%n])
    end function

    function d_theta(ext, w) result(d)
        ! d/dtheta of a vector field in cylindrical components.
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: w(:, :)
        real(dp) :: d(3, size(w, 2))
        integer :: c
        do c = 1, 3
            d(c, :) = scalar_theta(ext, w(c, :))
        end do
    end function

    function d_zeta(ext, w) result(d)
        ! d/dphi of a vector field in cylindrical components, with the turn
        ! of the frame: d e_R/dphi = e_phi, d e_phi/dphi = -e_R.
        type(exterior_nystrom_t), intent(in) :: ext
        real(dp), intent(in) :: w(:, :)
        real(dp) :: d(3, size(w, 2))
        integer :: c
        do c = 1, 3
            d(c, :) = scalar_zeta(ext, w(c, :))
        end do
        d(1, :) = d(1, :) - w(2, :)
        d(2, :) = d(2, :) + w(1, :)
    end function

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
end module
