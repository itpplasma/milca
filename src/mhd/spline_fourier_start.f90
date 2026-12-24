module milca_spline_fourier_start
    !! Start map of the spline-Fourier map that does not fold for any simply
    !! connected section (docs/spline-fourier-map.md#initial-map). In every
    !! plane of the angular quadrature the interior is the Winslow map of the
    !! section (milca_winslow_seed): its inverse is harmonic and maps the
    !! section onto the disc, which is convex, so by Rado-Kneser-Choquet it is
    !! a diffeomorphism, whether or not the section is star-shaped about any
    !! point. The plane maps, sampled at the radial Gauss points and the
    !! uniform angles, are transformed in (theta, phi) and projected in rho
    !! onto the regular B-spline basis of every mode by least squares, with
    !! the boundary slot held. The projection converges to the Winslow map as
    !! the resolution rises; whether it folds at the given resolution is
    !! decided by sf_map_fold_check.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, SF_OK, SF_BAD_INPUT, SF_FOLDED, &
        SF_R, SF_Z, SF_LAMBDA, sf_map_radial_basis, sf_map_wave
    use milca_grad_shafranov, only: gs_state_t
    use milca_winslow_seed, only: winslow_disc_t, winslow_disc_mesh, winslow_disc_init, winslow_disc_solve, &
        WINSLOW_OK
    use milca_curved_triangle, only: triangle_locate
    use milca_triangle_basis, only: triangle_basis_jet
    implicit none
    private
    public :: sf_map_harmonic_start, sf_map_prolong, sf_map_project

    real(dp), parameter :: pi = acos(-1.0_dp)

    interface
        subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: info
        end subroutine
    end interface
contains

    subroutine sf_map_harmonic_start(map, status, boundary_nodes, degree)
        !! Replace R and Z of map below its boundary slot by the projected
        !! Winslow maps and set lambda = 0. The disc mesh has boundary_nodes
        !! cell vertices on its boundary (default max(16, 2 mpol)) and Lagrange cells
        !! of the given degree (default 3). status SF_FOLDED when a plane has
        !! no Winslow map, SF_BAD_INPUT when its section is not simple.
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        integer, intent(in), optional :: boundary_nodes, degree
        type(gs_state_t) :: mesh
        type(winslow_disc_t) :: disc
        real(dp), allocatable :: shapes(:, :, :), values(:, :, :, :), x(:, :), previous(:, :)
        integer, allocatable :: cells(:, :), plane_status(:)
        integer :: nb, fe, local, j, a, r, i
        real(dp) :: u, v, rho, theta, centre(2), xb(2)
        status = SF_BAD_INPUT
        if (map%annulus) return
        nb = max(16, 2*map%mpol)
        if (present(boundary_nodes)) nb = boundary_nodes
        fe = 3
        if (present(degree)) fe = degree
        call winslow_disc_mesh(mesh, nb, fe, local)
        if (local /= 0) return
        call winslow_disc_init(disc, mesh%points, mesh%triangles, mesh%boundary)
        call locate_samples(map, mesh, cells, shapes, local)
        if (local /= 0) return
        allocate (values(2, map%nrad, map%ntheta, map%nphi), plane_status(map%nphi), &
            x(2, size(mesh%points, 2)), previous(2, size(mesh%points, 2)))
        ! Stellarator symmetry, X(theta, -phi) = (R, -Z)(-theta, phi), gives the
        ! planes beyond the middle one. Each plane starts from the previous
        ! one moved by rho times the change of the boundary point at its angle,
        ! the first from the straight map from the mean boundary point; the
        ! untangling of the Winslow solve admits folded starts.
        plane_status = WINSLOW_OK
        do j = 1, merge(map%nphi, (map%nphi + 1)/2, map%asymmetric)
            centre = 0
            do i = 1, map%ntheta
                centre = centre + boundary_point(map, map%theta(i), map%phi(j))/map%ntheta
            end do
            do a = 1, size(mesh%points, 2)
                u = mesh%points(1, a) - 2; v = mesh%points(2, a)
                rho = min(1.0_dp, hypot(u, v))
                xb = boundary_point(map, atan2(v, u), map%phi(j))
                if (mesh%boundary(a)) then
                    x(:, a) = xb
                else if (j == 1) then
                    x(:, a) = centre + rho*(xb - centre)
                else
                    x(:, a) = x(:, a) + rho*(xb - previous(:, a))
                end if
                previous(:, a) = xb
            end do
            call winslow_disc_solve(disc, x, plane_status(j), 1e-6_dp)
            if (plane_status(j) /= WINSLOW_OK) exit
            do i = 1, map%ntheta
                do r = 1, map%nrad
                    values(:, r, i, j) = matmul(x(:, mesh%triangles(:, cells(r, i))), &
                        shapes(:, r, i))
                end do
            end do
            if (map%asymmetric .or. 2*j == map%nphi + 1) cycle
            do i = 1, map%ntheta
                values(1, :, map%ntheta + 1 - i, map%nphi + 1 - j) = values(1, :, i, j)
                values(2, :, map%ntheta + 1 - i, map%nphi + 1 - j) = -values(2, :, i, j)
            end do
        end do
        if (any(plane_status /= WINSLOW_OK)) then
            status = merge(SF_FOLDED, SF_BAD_INPUT, all(plane_status <= 1))
            return
        end if
        call sf_map_project(map, values, local)
        if (local /= 0) return
        map%y(:, :, SF_LAMBDA) = 0
        status = SF_OK
    end subroutine

    function boundary_point(map, theta, phi) result(x)
        ! (R, Z) of the boundary slot
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: theta, phi
        real(dp) :: x(2)
        integer :: k
        x = 0
        do k = 1, map%nmode
            x(1) = x(1) + map%y(map%nbasis, k, SF_R)*sf_map_wave(map, k, SF_R, theta, phi)
            x(2) = x(2) + map%y(map%nbasis, k, SF_Z)*sf_map_wave(map, k, SF_Z, theta, phi)
        end do
    end function

    subroutine locate_samples(map, mesh, cells, shapes, status)
        ! cell and Lagrange shape values of the reference point (2, 0) +
        ! rho_r (cos theta_i, sin theta_i) of every sample
        type(sf_map_t), intent(in) :: map
        type(gs_state_t), intent(in) :: mesh
        integer, allocatable, intent(out) :: cells(:, :)
        real(dp), allocatable, intent(out) :: shapes(:, :, :)
        integer, intent(out) :: status
        real(dp) :: point(2), xi(2), lo(2), hi(2), margin, gradient(2, size(mesh%triangles, 1))
        real(dp), allocatable :: box(:, :, :)
        integer :: r, i, e, nloc, local
        nloc = size(mesh%triangles, 1)
        allocate (cells(map%nrad, map%ntheta), shapes(nloc, map%nrad, map%ntheta), &
            box(2, 2, size(mesh%triangles, 2)))
        do e = 1, size(mesh%triangles, 2)
            lo = minval(mesh%points(:, mesh%triangles(:, e)), 2)
            hi = maxval(mesh%points(:, mesh%triangles(:, e)), 2)
            ! a curved boundary edge bulges beyond its nodes
            margin = 0.1_dp*maxval(hi - lo)
            box(:, 1, e) = lo - margin; box(:, 2, e) = hi + margin
        end do
        status = 1
        cells = 0
        !$omp parallel do default(shared) private(i, e, point, xi, local, gradient)
        do r = 1, map%nrad
            do i = 1, map%ntheta
                point = [2 + map%rho(r)*cos(map%theta(i)), map%rho(r)*sin(map%theta(i))]
                do e = 1, size(mesh%triangles, 2)
                    if (any(point < box(:, 1, e)) .or. any(point > box(:, 2, e))) cycle
                    call triangle_locate(mesh%points(:, mesh%triangles(:, e)), point, xi, local)
                    if (local /= 0) cycle
                    cells(r, i) = e
                    call triangle_basis_jet(xi, shapes(:, r, i), gradient)
                    exit
                end do
            end do
        end do
        !$omp end parallel do
        if (any(cells == 0)) return
        status = 0
    end subroutine

    subroutine sf_map_project(map, values, status)
        !! R and Z of map below its boundary slot from values(R:Z, r, i, j) at
        !! rho_r, theta_i, phi_j: Fourier coefficients a_k(rho_r) of the samples on the uniform angles,
        ! then per mode and field the least-squares fit
        ! min sum_r w_r (sum_s y_s psi_s(rho_r) - a_k(rho_r))^2 over the free
        ! slots s, the boundary slot held
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: values(:, :, :, :)
        integer, intent(out) :: status
        real(dp) :: tc(map%nrad, 0:map%mpol, map%nphi, 2), ts(map%nrad, 0:map%mpol, map%nphi, 2)
        real(dp) :: coef(map%nrad, 2), even(map%nrad), odd(map%nrad), cp(map%nphi), sp(map%nphi), scale
        integer :: f, mm, k, r
        do f = 1, 2
            do mm = 0, map%mpol
                do r = 1, map%nrad
                    tc(r, mm, :, f) = matmul(cos(mm*map%theta), values(f, r, :, :))
                    ts(r, mm, :, f) = matmul(sin(mm*map%theta), values(f, r, :, :))
                end do
            end do
        end do
        do k = 1, map%nmode
            mm = map%m(k)
            cp = cos(map%n(k)*map%nfp*map%phi); sp = sin(map%n(k)*map%nfp*map%phi)
            scale = merge(1.0_dp, 2.0_dp, mm == 0 .and. map%n(k) == 0)/(map%ntheta*map%nphi)
            do f = SF_R, SF_Z
                ! cos(m theta - n N phi) and sin(m theta - n N phi), the
                ! functions of the mode (sf_map_angle)
                even = matmul(tc(:, mm, :, f), cp) + matmul(ts(:, mm, :, f), sp)
                odd = matmul(ts(:, mm, :, f), cp) - matmul(tc(:, mm, :, f), sp)
                if (map%odd(k) == 0) then
                    coef(:, f) = scale*merge(even, odd, f == SF_R)
                else
                    coef(:, f) = scale*merge(odd, -even, f == SF_R)
                end if
            end do
            call fit_mode(map, k, coef, status)
            if (status /= 0) return
        end do
    end subroutine

    subroutine fit_mode(map, k, coef, status)
        ! R, Z of mode k from their values coef(r, f) at the radial points
        type(sf_map_t), intent(inout) :: map
        integer, intent(in) :: k
        real(dp), intent(in) :: coef(:, :)
        integer, intent(out) :: status
        real(dp) :: g(map%nbasis, map%nbasis), b(map%nbasis)
        real(dp), allocatable :: gf(:, :), bf(:)
        integer :: f, r, s, a, c, mm, nfree, info, idx(map%nbasis)
        mm = map%m(k)
        g = 0
        do r = 1, map%nrad
            do a = 0, map%degree
                do c = 0, map%degree
                    g(map%elem(r) + a, map%elem(r) + c) = g(map%elem(r) + a, map%elem(r) + c) &
                        + map%wrad(r)*map%psi(a, 0, mm, r)*map%psi(c, 0, mm, r)
                end do
            end do
        end do
        status = 1
        do f = 1, 2
            b = 0
            do r = 1, map%nrad
                do a = 0, map%degree
                    b(map%elem(r) + a) = b(map%elem(r) + a) &
                        + map%wrad(r)*map%psi(a, 0, mm, r)*coef(r, f)
                end do
            end do
            b = b - g(:, map%nbasis)*map%y(map%nbasis, k, f)
            nfree = 0
            do s = 1, map%nbasis - 1
                if (map%fixed(s, k, f)) cycle
                nfree = nfree + 1
                idx(nfree) = s
            end do
            if (nfree == 0) cycle
            gf = g(idx(:nfree), idx(:nfree))
            bf = b(idx(:nfree))
            call dposv('U', nfree, 1, gf, nfree, bf, nfree, info)
            if (info /= 0) return
            map%y(idx(:nfree), k, f) = bf
        end do
        status = 0
    end subroutine

    subroutine sf_map_prolong(from, map, status)
        !! R and Z of map below its boundary slot from the state from of the
        !! same boundary with fewer modes or other radial elements: the modes
        !! of from fitted in rho, the others zero. Exact where the splines of
        !! map contain those of from. lambda = 0.
        type(sf_map_t), intent(in) :: from
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        real(dp) :: psi(0:from%degree, 0:0, 0:from%mpol, map%nrad), coef(map%nrad, 2)
        integer :: k, l, r, e(map%nrad)
        status = SF_BAD_INPUT
        if (from%nfp /= map%nfp .or. from%mpol > map%mpol .or. from%ntor > map%ntor) return
        do r = 1, map%nrad
            call sf_map_radial_basis(from, map%rho(r), e(r), psi(:, :, :, r), status)
            if (status /= SF_OK) return
        end do
        map%y(:map%nbasis - 1, :, :) = 0
        map%y(:, :, SF_LAMBDA) = 0
        do k = 1, map%nmode
            l = findloc(from%m == map%m(k) .and. from%n == map%n(k) .and. from%odd == map%odd(k), .true., 1)
            if (l == 0) cycle
            do r = 1, map%nrad
                coef(r, :) = matmul(psi(:, 0, map%m(k), r), from%y(e(r):e(r) + from%degree, l, 1:2))
            end do
            call fit_mode(map, k, coef, status)
            if (status /= 0) return
        end do
        status = SF_OK
    end subroutine
end module milca_spline_fourier_start
