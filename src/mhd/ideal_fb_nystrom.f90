module milca_ideal_fb_nystrom
    ! Exterior of the triangle-Fourier free boundary on the plasma boundary
    ! Gamma_p by the boundary integral equation (roadmap X2,
    ! milca_exterior_nystrom): no vacuum shell and no coupling surface.
    !
    ! Gamma_p is the chain of nb boundary nodes in elements of order p, node
    ! b carrying the (R, Z) coefficients x(1:2, m, b) of the real toroidal
    ! modes m (1: n = 0, 2k: cos(k nfp phi), 2k + 1: sin(k nfp phi)), and the
    ! nodes at theta_b = 2 pi (b - 1)/nb. The piecewise-polynomial chain
    ! X_h(theta) = sum_b phi_b(theta) x_b (phi_b the Lagrange functions of
    ! the elements) is only C0 at the element ends, which would cost the
    ! Nystrom rule its high order, so the exterior sees its Fourier
    ! projection onto |k| <= K = nb/2 - 1,
    !     X(theta, phi) = sum_b sum_m (P_K phi_b)(theta) T_m(phi) x(:, m, b),
    ! sampled on the uniform grid of milca_exterior_nystrom. It differs from
    ! the chain by the chain's own interpolation error.
    !
    ! Boundary force on a node coefficient (shape derivative of minus the
    ! exterior magnetic energy at fixed coil currents and circulation, per
    ! field period), on the chain itself with the plasma's test functions:
    !     F_d = (1/mu0) int f phi_b T_m (e_c . N_h) dtheta dphi,  f = |B|^2/2,
    ! N_h = X_h,theta x X_h,phi the area normal of the chain, f interpolated
    ! from the grid to Gauss points of the elements. Every node motion the
    ! chain can make, also a zig-zag that P_K does not see, meets the vacuum
    ! pressure. The stiffness dF_d/dx_e takes df from exterior_nystrom_response
    ! (smooth motion P_K phi_e, one Neumann back-substitution per column) and
    ! dN_h from the chain motion phi_e.
    ! In 3D the exterior energy itself is not evaluated: it changes along the
    ! path of the solve by the trapezoidal integral of F (energy), enough for
    ! the step acceptance of the inertia-controlled Newton.
    !
    ! Axisymmetric exterior energy (fb_nystrom_energy). With the poloidal
    ! flux psi of the coils and of a ring on the axis carrying the plasma
    ! current (B_e = grad psi x grad phi + F grad phi), and B = B_e + grad u
    ! outside Gamma_p, minus the exterior magnetic energy is up to a
    ! constant
    !     L_v = (1/mu0) [-1/2 oint u g dA + 1/2 int_P |B_e|^2 dV],
    !     1/2 int_P |B_e,pol|^2 dV = pi oint (psi/R) d_n psi dl + const,
    ! g = -B_e . n = d_n u, since psi is GS-harmonic in P off the ring; the
    ! F^2 part is the plasma's toroidal_energy. Its shape derivative is the
    ! pressure f = |B|^2/2 of the force above. On the grid of the Fourier
    ! projection (nt points, h = 2 pi/nt, X' = D X spectral):
    !     L_v = (1/mu0) [1/2 b . v + sum_i e_i],  A v = S g,  A = 1/2 - K,
    ! b_i = 2 pi h R_i l_i g_i, e_i = pi h (psi/R)(R l d_n psi) at node i
    ! (gen/gen_fb_nystrom_flux.f90), S and K the toroidal-mode operators at
    ! n = 0 (u = -v). With a = A^-T b and the stationary form
    !     Phi = 1/2 [b . v + a . (S g - A v)],
    ! the gradient is grad Phi at fixed (v, a), and the Hessian
    !     H = Phi_xx + 1/2 [T^T A^-1 R + R^T A^-T T],
    !     T = J_b + d(K^T a)/dx,  R = d(S g)/dx|_g + S J_g + d(K v)/dx|_v,
    ! with the exact derivatives of S and K from FortFEM. Chain node
    ! coefficients enter through the linear projection only; the chain
    ! modes the projection drops (the zig-zag of the nodes) see no vacuum.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_exterior_nystrom, only: exterior_nystrom_t, exterior_nystrom_points, &
        exterior_nystrom_solve, exterior_nystrom_response, EXTN_OK
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_cart
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_special_toroidal, only: toroidal_q, toroidal_q_derivative
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_periodic_derivative
    use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, &
        toroidal_mode_nystrom_build, toroidal_mode_nystrom_exterior_neumann, &
        toroidal_mode_nystrom_shape_derivatives, TMNYS_OK, TMNYS_SINGLE_LAYER, &
        TMNYS_DOUBLE_LAYER
    use milca_fb_nystrom_flux_leaves, only: fb_ring_flux_jet, fb_flux_node_terms
    implicit none
    private
    public :: fb_nystrom_t, fb_nystrom_setup, fb_nystrom_points, fb_nystrom_update
    public :: fb_nystrom_stiffness, fb_nystrom_set_flux, fb_nystrom_energy
    interface
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            integer, intent(in) :: ipiv(*)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgetrs
    end interface
    real(dp), parameter :: pi = acos(-1.0_dp), mu0_si = 4.0e-7_dp*pi

    type :: fb_nystrom_t
        integer :: nb = 0, nmode = 1, nfp = 1, nt = 0, np = 0
        ! (P_K phi_b)(theta_i) (nt, nb), modes T_m(phi_j) and dT_m/dphi
        ! (np, nmode)
        real(dp), allocatable :: interp(:, :), trig(:, :), dtrig(:, :)
        ! nq Gauss points theta_q of the chain elements: phi_b and dphi_b/dtheta
        ! (nq, nb), the weight w_q phi_b, and the interpolation from the grid
        ! (nq, nt)
        integer :: nq = 0
        real(dp), allocatable :: shapeq(:, :), dshapeq(:, :), test(:, :), eval(:, :)
        ! chain area normal (3, nq np) and f at the Gauss points (nq np)
        real(dp), allocatable :: nh(:, :), fq(:)
        ! closed filament through the magnetic axis of the set-up state; it
        ! carries the plasma current, so B_e has the circulation of the vacuum
        type(coil_set_t) :: filament
        type(exterior_nystrom_t) :: ext
        ! node coefficients (2, nmode, nb) of the field in ext and the force
        ! on them; ready once a field has been computed
        logical :: ready = .false.
        real(dp), allocatable :: state(:, :, :), force(:, :, :)
        real(dp) :: energy = 0
        ! the last visited states and their energies: a state the solver
        ! returns to gets its energy back instead of a new path integral
        real(dp), allocatable :: visited(:, :, :, :), visited_energy(:)
        integer :: nvisited = 0
        ! ring sources (R, Z) of psi (Wb/rad) = sum flux_weight G(., source);
        ! allocated: the axisymmetric exterior energy is available
        real(dp), allocatable :: flux_source(:, :), flux_weight(:)
    end type

contains

    subroutine fb_nystrom_setup(x2, nb, order, nfp, ntor, x, axis, status, grid)
        ! x(2, nmode, nb) the chain node coefficients (elements of order),
        ! axis(2, nmode) those of the magnetic axis. grid = (theta, phi per
        ! period) points; 0 takes nt = max(48, nb) (even) and np nfp ~ nt R0/a
        ! (np = 1 for ntor = 0, where the toroidal-mode operator at n = 0
        ! serves).
        type(fb_nystrom_t), intent(out) :: x2
        integer, intent(in) :: nb, order, nfp, ntor
        real(dp), intent(in) :: x(:, :, :), axis(:, :)
        integer, intent(out) :: status
        integer, intent(in), optional :: grid(2)
        real(dp), allocatable :: pts(:, :)
        real(dp) :: area, r0, minor, phi
        integer :: j, b, k, nf
        status = 1
        x2%nb = nb; x2%nfp = nfp; x2%nmode = 2*ntor + 1
        if (nb < 8 .or. nfp < 1 .or. ntor < 0 .or. order < 1) return
        if (mod(nb, order) /= 0) return
        if (any(shape(x) /= [2, x2%nmode, nb]) .or. any(shape(axis) /= [2, x2%nmode])) return
        area = 0
        do b = 1, nb
            k = modulo(b, nb) + 1
            area = area + x(1, 1, b)*x(2, 1, k) - x(1, 1, k)*x(2, 1, b)
        end do
        minor = sqrt(abs(area)/(2*pi))
        r0 = sum(x(1, 1, :))/nb
        x2%nt = max(48, nb + mod(nb, 2))
        x2%np = 1
        if (ntor > 0) x2%np = max(2*ntor + 1, ceiling(20.0_dp/nfp), &
            ceiling(x2%nt*r0/(minor*nfp)))
        if (present(grid)) then
            if (grid(1) > 0) x2%nt = grid(1)
            if (grid(2) > 0) x2%np = grid(2)
        end if
        if (mod(x2%nt, 2) /= 0 .or. (ntor > 0 .and. x2%np < 2*ntor + 1)) return
        if (x2%nt < nb) return
        allocate (x2%trig(x2%np, x2%nmode), x2%dtrig(x2%np, x2%nmode))
        call projected_shapes(nb, order, nb/2 - 1, x2%nt, x2%interp)
        call chain_quadrature(x2, order)
        do j = 1, x2%np
            phi = 2*pi*(j - 1)/(x2%np*nfp)
            x2%trig(j, :) = modes(phi)
            x2%dtrig(j, 1) = 0
            do k = 1, ntor
                x2%dtrig(j, 2*k) = -k*nfp*sin(k*nfp*phi)
                x2%dtrig(j, 2*k + 1) = k*nfp*cos(k*nfp*phi)
            end do
        end do
        nf = 64*nfp
        allocate (pts(3, nf))
        do j = 1, nf
            phi = 2*pi*(j - 1)/nf
            associate (rz => matmul(axis, modes(phi)))
                pts(:, j) = [rz(1)*cos(phi), rz(1)*sin(phi), rz(2)]
            end associate
        end do
        call coil_set_from_polylines(x2%filament, [nf], pts, status=status)
    contains
        function modes(p) result(tm)
            real(dp), intent(in) :: p
            real(dp) :: tm(2*ntor + 1)
            integer :: kk
            tm(1) = 1
            do kk = 1, ntor
                tm(2*kk) = cos(kk*nfp*p); tm(2*kk + 1) = sin(kk*nfp*p)
            end do
        end function
    end subroutine

    subroutine chain_quadrature(x2, order)
        ! Gauss points of the chain elements, the Lagrange functions there and
        ! the trigonometric interpolation from the grid.
        type(fb_nystrom_t), intent(inout) :: x2
        integer, intent(in) :: order
        real(dp), allocatable :: xg(:), wg(:)
        real(dp) :: h, t, l, dl, f
        integer :: ng, e, g, j, i, i2, b, q, m
        ng = 2*order + 8
        x2%nq = ng*x2%nb/order
        allocate (xg(ng), wg(ng))
        allocate (x2%shapeq(x2%nq, x2%nb), x2%dshapeq(x2%nq, x2%nb), &
            x2%test(x2%nq, x2%nb), x2%eval(x2%nq, x2%nt))
        call gauss_legendre(ng, xg, wg)
        xg = (xg + 1)/2; wg = wg/2
        h = 2*pi/x2%nb
        x2%shapeq = 0; x2%dshapeq = 0; x2%test = 0
        q = 0
        do e = 1, x2%nb/order
            do g = 1, ng
                q = q + 1
                t = h*order*(e - 1 + xg(g))
                do j = 0, order
                    l = 1; dl = 0
                    do i = 0, order
                        if (i == j) cycle
                        f = 1
                        do i2 = 0, order
                            if (i2 /= j .and. i2 /= i) f = f*(order*xg(g) - i2)/(j - i2)
                        end do
                        dl = dl + f/(j - i)
                        l = l*(order*xg(g) - i)/(j - i)
                    end do
                    b = modulo(order*(e - 1) + j, x2%nb) + 1
                    x2%shapeq(q, b) = x2%shapeq(q, b) + l
                    ! d/dtheta = (order/(order h)) d/dxi_local, xi_local = order xg
                    x2%dshapeq(q, b) = x2%dshapeq(q, b) + dl/h
                    x2%test(q, b) = x2%test(q, b) + order*h*wg(g)*l
                end do
                do m = 1, x2%nt
                    x2%eval(q, m) = cardinal(x2%nt, t - 2*pi*(m - 1)/x2%nt)
                end do
            end do
        end do
    end subroutine

    pure real(dp) function cardinal(n, t)
        ! Periodic cardinal function of n equispaced points at offset t
        ! (the Nyquist term of even n as a cosine).
        integer, intent(in) :: n
        real(dp), intent(in) :: t
        integer :: m
        cardinal = 1
        do m = 1, (n - 1)/2
            cardinal = cardinal + 2*cos(m*t)
        end do
        if (mod(n, 2) == 0) cardinal = cardinal + cos(n/2*t)
        cardinal = cardinal/n
    end function

    subroutine projected_shapes(nb, order, kmax, nt, shape)
        ! shape(i, b) = (P_K phi_b)(2 pi (i - 1)/nt): Fourier coefficients
        ! |k| <= kmax of the chain's Lagrange functions by Gauss quadrature on
        ! each element.
        integer, intent(in) :: nb, order, kmax, nt
        real(dp), allocatable, intent(out) :: shape(:, :)
        real(dp), allocatable :: xg(:), wg(:), a(:, :), s(:, :)
        real(dp) :: t, w, l, h
        integer :: e, g, j, k, b, ng, i
        ng = 2*order + 8
        allocate (xg(ng), wg(ng), a(0:kmax, nb), s(0:kmax, nb), shape(nt, nb))
        call gauss_legendre(ng, xg, wg)
        xg = (xg + 1)/2; wg = wg/2
        h = 2*pi/nb
        a = 0; s = 0
        do e = 1, nb/order
            do g = 1, ng
                t = h*(order*(e - 1) + order*xg(g))
                w = order*h*wg(g)
                do j = 0, order
                    l = 1
                    do i = 0, order
                        if (i /= j) l = l*(order*xg(g) - i)/(j - i)
                    end do
                    b = modulo(order*(e - 1) + j, nb) + 1
                    do k = 0, kmax
                        a(k, b) = a(k, b) + w*l*cos(k*t)/pi
                        s(k, b) = s(k, b) + w*l*sin(k*t)/pi
                    end do
                end do
            end do
        end do
        a(0, :) = a(0, :)/2
        do i = 1, nt
            t = 2*pi*(i - 1)/nt
            do b = 1, nb
                shape(i, b) = sum(a(:, b)*cos([(k*t, k = 0, kmax)])) &
                    + sum(s(:, b)*sin([(k*t, k = 0, kmax)]))
            end do
        end do
    end subroutine

    subroutine fb_nystrom_points(x2, x, rz, cart)
        ! Grid points of Gamma_p: (R, Z) rz(2, nt np) and Cartesian cart.
        type(fb_nystrom_t), intent(in) :: x2
        real(dp), intent(in) :: x(:, :, :)
        real(dp), allocatable, intent(out) :: rz(:, :), cart(:, :)
        integer :: c
        allocate (rz(2, x2%nt*x2%np), cart(3, x2%nt*x2%np))
        do c = 1, 2
            rz(c, :) = reshape(matmul(x2%interp, matmul(transpose(x(c, :, :)), &
                transpose(x2%trig))), [x2%nt*x2%np])
        end do
        call exterior_nystrom_points(rz, x2%nt, x2%np, x2%nfp, cart)
    end subroutine

    subroutine fb_nystrom_update(x2, x, bcoil, circulation, mu0, status)
        ! Field and force at the node coefficients x(2, nmode, nb); bcoil(3, :)
        ! the Cartesian coil field at the points of fb_nystrom_points,
        ! circulation the poloidal circulation of the vacuum (T m,
        ! counter-clockwise in (R, Z), -mu0 I_phi).
        type(fb_nystrom_t), intent(inout) :: x2
        real(dp), intent(in) :: x(:, :, :), bcoil(:, :), circulation, mu0
        integer, intent(out) :: status
        real(dp), allocatable :: rz(:, :), cart(:, :), be(:, :), old(:, :, :), q(:, :)
        real(dp) :: bi(3)
        integer :: k, c
        status = 1
        call fb_nystrom_points(x2, x, rz, cart)
        if (any(shape(bcoil) /= shape(cart))) return
        be = bcoil
        if (abs(circulation) > 0) then
            !$omp parallel do default(shared) private(k, bi) schedule(static)
            do k = 1, size(cart, 2)
                call coil_set_b_cart(x2%filament, [-circulation/mu0_si], cart(:, k), bi)
                be(:, k) = be(:, k) + bi
            end do
            !$omp end parallel do
        end if
        call exterior_nystrom_solve(x2%ext, rz, x2%nt, x2%np, x2%nfp, be, status)
        if (status /= EXTN_OK) return
        if (x2%ready) old = x2%force
        if (allocated(x2%force)) deallocate (x2%force)
        call chain_normal(x2, x)
        x2%fq = reshape(matmul(x2%eval, reshape(x2%ext%f, [x2%nt, x2%np])), &
            [x2%nq*x2%np])
        allocate (x2%force(2, x2%nmode, x2%nb), q(x2%nq*x2%np, 1))
        do c = 1, 2
            q(:, 1) = x2%fq*x2%nh(2*c - 1, :)*(2*pi/(x2%np*x2%nfp))/mu0
            x2%force(c, :, :) = reshape(contract(x2, q), [x2%nmode, x2%nb])
        end do
        if (x2%ready) x2%energy = x2%energy &
            + 0.5_dp*sum((old + x2%force)*(x - x2%state))
        call remember(x2, x)
        x2%state = x
        x2%ready = .true.
        status = 0
    end subroutine

    subroutine remember(x2, x)
        ! Energy of a revisited state from the record, else record it.
        type(fb_nystrom_t), intent(inout) :: x2
        real(dp), intent(in) :: x(:, :, :)
        integer, parameter :: depth = 64
        integer :: k, slot
        if (.not. allocated(x2%visited)) then
            allocate (x2%visited(2, x2%nmode, x2%nb, depth), x2%visited_energy(depth))
        end if
        do k = 1, min(x2%nvisited, depth)
            if (all(x2%visited(:, :, :, k) == x)) then
                x2%energy = x2%visited_energy(k)
                return
            end if
        end do
        slot = mod(x2%nvisited, depth) + 1
        x2%visited(:, :, :, slot) = x
        x2%visited_energy(slot) = x2%energy
        x2%nvisited = x2%nvisited + 1
    end subroutine

    subroutine chain_normal(x2, x)
        ! Area normal N_h of the chain at the Gauss points (cylindrical
        ! components, oriented like the grid's).
        type(fb_nystrom_t), intent(inout) :: x2
        real(dp), intent(in) :: x(:, :, :)
        real(dp), allocatable :: v(:, :, :)
        integer :: k
        ! v(:, :, 1:6) = R, Z, R_theta, Z_theta, R_phi, Z_phi on (nq, np)
        allocate (v(x2%nq, x2%np, 6))
        v(:, :, 1) = matmul(x2%shapeq, matmul(transpose(x(1, :, :)), transpose(x2%trig)))
        v(:, :, 2) = matmul(x2%shapeq, matmul(transpose(x(2, :, :)), transpose(x2%trig)))
        v(:, :, 3) = matmul(x2%dshapeq, matmul(transpose(x(1, :, :)), transpose(x2%trig)))
        v(:, :, 4) = matmul(x2%dshapeq, matmul(transpose(x(2, :, :)), transpose(x2%trig)))
        v(:, :, 5) = matmul(x2%shapeq, matmul(transpose(x(1, :, :)), transpose(x2%dtrig)))
        v(:, :, 6) = matmul(x2%shapeq, matmul(transpose(x(2, :, :)), transpose(x2%dtrig)))
        if (allocated(x2%nh)) deallocate (x2%nh)
        allocate (x2%nh(3, x2%nq*x2%np))
        do k = 1, x2%nq*x2%np
            associate (q => mod(k - 1, x2%nq) + 1, j => (k - 1)/x2%nq + 1)
                x2%nh(:, k) = x2%ext%orientation*cross([v(q, j, 3), 0.0_dp, v(q, j, 4)], &
                    [v(q, j, 5), v(q, j, 1), v(q, j, 6)])
            end associate
        end do
    end subroutine

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function

    function contract(x2, a) result(h)
        ! h(m + nmode (b - 1), l) = sum_q,j w_q phi_b(theta_q) T_m(phi_j) a(q j, l).
        type(fb_nystrom_t), intent(in) :: x2
        real(dp), intent(in) :: a(:, :)
        real(dp) :: h(x2%nmode*x2%nb, size(a, 2))
        integer :: l
        do l = 1, size(a, 2)
            h(:, l) = reshape(transpose(matmul(transpose(x2%test), &
                matmul(reshape(a(:, l), [x2%nq, x2%np]), x2%trig))), [x2%nmode*x2%nb])
        end do
    end function

    subroutine fb_nystrom_stiffness(x2, mu0, h, status)
        ! h(d, e) = dF_d/dx_e at the state of the last update, symmetrised,
        ! d = c + 2 (m - 1) + 2 nmode (b - 1).
        type(fb_nystrom_t), intent(in) :: x2
        real(dp), intent(in) :: mu0
        real(dp), intent(out) :: h(:, :)
        integer, intent(out) :: status
        integer, parameter :: batch = 256
        real(dp), allocatable :: v(:, :, :), df(:, :), dn(:, :, :), a(:, :), hc(:, :)
        real(dp), allocatable :: dfq(:, :), xt(:, :), xz(:, :), sg(:), sz(:), dnh(:, :)
        real(dp) :: wz
        integer :: nd, n, e0, e1, e, c, m, b, ce, l, nqp, k
        status = 1
        nd = 2*x2%nmode*x2%nb
        n = x2%nt*x2%np
        if (.not. x2%ready .or. any(shape(h) /= [nd, nd])) return
        nqp = x2%nq*x2%np
        wz = 2*pi/(x2%np*x2%nfp)
        call chain_tangents(x2, xt, xz)
        allocate (dnh(3, nqp))
        do e0 = 1, nd, batch
            e1 = min(nd, e0 + batch - 1)
            allocate (v(2, n, e0:e1), df(n, e0:e1), dn(3, n, e0:e1), a(nqp, e0:e1), &
                dfq(nqp, e0:e1))
            v = 0
            do e = e0, e1
                call unpack(e, ce, m, b)
                v(ce, :, e) = reshape(spread(x2%interp(:, b), 2, x2%np) &
                    *spread(x2%trig(:, m), 1, x2%nt), [n])
            end do
            call exterior_nystrom_response(x2%ext, v, df, dn, status)
            if (status /= EXTN_OK) return
            do e = e0, e1
                dfq(:, e) = reshape(matmul(x2%eval, reshape(df(:, e), [x2%nt, x2%np])), &
                    [nqp])
            end do
            do c = 1, 2
                do e = e0, e1
                    ! dN_h of the chain motion phi_b T_m e_ce
                    call unpack(e, ce, m, b)
                    sg = reshape(spread(x2%shapeq(:, b), 2, x2%np) &
                        *spread(x2%trig(:, m), 1, x2%nq), [nqp])
                    sz = reshape(spread(x2%shapeq(:, b), 2, x2%np) &
                        *spread(x2%dtrig(:, m), 1, x2%nq), [nqp])
                    a(:, e) = reshape(spread(x2%dshapeq(:, b), 2, x2%np) &
                        *spread(x2%trig(:, m), 1, x2%nq), [nqp])
                    do k = 1, nqp
                        if (ce == 1) then
                            dnh(:, k) = cross([a(k, e), 0.0_dp, 0.0_dp], xz(:, k)) &
                                + cross(xt(:, k), [sz(k), sg(k), 0.0_dp])
                        else
                            dnh(:, k) = cross([0.0_dp, 0.0_dp, a(k, e)], xz(:, k)) &
                                + cross(xt(:, k), [0.0_dp, 0.0_dp, sz(k)])
                        end if
                    end do
                    a(:, e) = wz*(dfq(:, e)*x2%nh(2*c - 1, :) &
                        + x2%fq*x2%ext%orientation*dnh(2*c - 1, :))/mu0
                end do
                hc = contract(x2, a)
                do e = e0, e1
                    do l = 1, x2%nmode*x2%nb
                        m = mod(l - 1, x2%nmode) + 1; b = (l - 1)/x2%nmode + 1
                        h(c + 2*(m - 1) + 2*x2%nmode*(b - 1), e) = hc(l, e - e0 + 1)
                    end do
                end do
            end do
            deallocate (v, df, dn, a, dfq)
        end do
        h = 0.5_dp*(h + transpose(h))
        status = 0
    contains
        subroutine chain_tangents(w, t, z)
            ! X_h,theta and X_h,phi of the chain at the Gauss points.
            type(fb_nystrom_t), intent(in) :: w
            real(dp), allocatable, intent(out) :: t(:, :), z(:, :)
            real(dp), allocatable :: r(:, :), rt(:, :), zt(:, :), rp(:, :), zp(:, :)
            r = matmul(w%shapeq, matmul(transpose(w%state(1, :, :)), transpose(w%trig)))
            rt = matmul(w%dshapeq, matmul(transpose(w%state(1, :, :)), transpose(w%trig)))
            zt = matmul(w%dshapeq, matmul(transpose(w%state(2, :, :)), transpose(w%trig)))
            rp = matmul(w%shapeq, matmul(transpose(w%state(1, :, :)), transpose(w%dtrig)))
            zp = matmul(w%shapeq, matmul(transpose(w%state(2, :, :)), transpose(w%dtrig)))
            allocate (t(3, nqp), z(3, nqp))
            t(1, :) = reshape(rt, [nqp]); t(2, :) = 0; t(3, :) = reshape(zt, [nqp])
            z(1, :) = reshape(rp, [nqp]); z(2, :) = reshape(r, [nqp])
            z(3, :) = reshape(zp, [nqp])
        end subroutine

        subroutine unpack(d, cc, mm, bb)
            integer, intent(in) :: d
            integer, intent(out) :: cc, mm, bb
            cc = mod(d - 1, 2) + 1
            mm = mod((d - 1)/2, x2%nmode) + 1
            bb = (d - 1)/(2*x2%nmode) + 1
        end subroutine
    end subroutine
    subroutine fb_nystrom_set_flux(x2, sources, weights, axis, circulation)
        ! psi of the axisymmetric exterior energy: the rings sources(2, :)
        ! with weights (Wb/rad, psi = sum weights G) and the axis ring at
        ! axis = (R, Z) carrying the plasma current (circulation in T m,
        ! counter-clockwise in (R, Z), -mu0 I_phi: weight -circulation).
        type(fb_nystrom_t), intent(inout) :: x2
        real(dp), intent(in) :: sources(:, :), weights(:), axis(2), circulation
        integer :: n
        n = size(weights)
        if (allocated(x2%flux_source)) deallocate (x2%flux_source, x2%flux_weight)
        allocate (x2%flux_source(2, n + 1), x2%flux_weight(n + 1))
        x2%flux_source(:, 1:n) = sources(:, 1:n)
        x2%flux_weight(1:n) = weights
        x2%flux_source(:, n + 1) = axis
        x2%flux_weight(n + 1) = -circulation
    end subroutine

    subroutine fb_nystrom_energy(x2, x, mu0, energy, status, grad, hess)
        ! L_v per field period at the chain node coefficients x(2, 1, nb)
        ! (axisymmetric), its gradient grad(2, nb) and Hessian hess(d, e),
        ! d = c + 2 (b - 1), in the node coefficients.
        type(fb_nystrom_t), intent(in) :: x2
        real(dp), intent(in) :: x(:, :, :), mu0
        real(dp), intent(out) :: energy
        integer, intent(out) :: status
        real(dp), intent(out), optional :: grad(:, :), hess(:, :)
        type(toroidal_mode_nystrom_t) :: op
        real(dp), allocatable :: rz(:, :), d(:, :), tg(:, :), g(:), b(:), v(:), a(:), &
            sa(:), node(:, :), gs(:, :), gk(:, :), grz(:, :), w(:, :), hs(:, :, :, :), &
            hk(:, :, :, :), jrs(:, :, :), jls(:, :, :), jrk(:, :, :), jlk(:, :, :), &
            jb(:, :), jg(:, :), t(:, :), r(:, :), h(:, :), ext(:, :)
        real(dp) :: hh, e, scale
        integer :: nt, nb, i, k, c, n2, st
        status = 1
        energy = 0
        nt = x2%nt; nb = x2%nb; n2 = 2*nt
        if (.not. allocated(x2%flux_source) .or. x2%nmode /= 1 .or. x2%np /= 1) return
        if (any(shape(x) /= [2, 1, nb])) return
        if (present(grad)) then
            if (any(shape(grad) /= [2, nb])) return
        end if
        if (present(hess)) then
            if (any(shape(hess) /= [2*nb, 2*nb])) return
        end if
        allocate (rz(2, nt))
        do c = 1, 2
            rz(c, :) = matmul(x2%interp, x(c, 1, :))
        end do
        call toroidal_mode_nystrom_build(op, rz, 0, st)
        if (st /= TMNYS_OK) return
        hh = 2*pi/nt
        d = toroidal_nystrom_periodic_derivative(nt)
        tg = transpose(matmul(d, transpose(rz)))
        ! node(1:45, i): b, g, e with their gradients (4) and Hessians (10) in
        ! (R, Z, R', Z') at grid point i
        allocate (node(45, nt), g(nt), b(nt))
        !$omp parallel do default(shared) private(i) schedule(static)
        do i = 1, nt
            call node_terms(rz(:, i), tg(:, i), node(:, i))
        end do
        !$omp end parallel do
        b = node(1, :); g = node(16, :)
        e = sum(node(31, :))
        allocate (v(nt), a(nt))
        call toroidal_mode_nystrom_exterior_neumann(op, g, v, st)
        if (st /= TMNYS_OK) return
        v = -v
        a = b
        call dgetrs('T', nt, 1, op%factors, nt, op%pivots, a, nt, st)
        if (st /= 0) return
        scale = 1/(mu0*x2%nfp)
        energy = scale*(0.5_dp*dot_product(b, v) + e)
        status = 0
        if (.not. (present(grad) .or. present(hess))) return
        sa = matmul(transpose(op%single), a)
        allocate (gs(2, nt), gk(2, nt), hs(2, nt, 2, nt), hk(2, nt, 2, nt), &
            jrs(nt, 2, nt), jls(nt, 2, nt), jrk(nt, 2, nt), jlk(nt, 2, nt))
        status = 1
        if (present(hess)) then
            call toroidal_mode_nystrom_shape_derivatives(op, TMNYS_SINGLE_LAYER, a, g, &
                gs, hs, jrs, jls, st)
            if (st /= TMNYS_OK) return
            call toroidal_mode_nystrom_shape_derivatives(op, TMNYS_DOUBLE_LAYER, a, v, &
                gk, hk, jrk, jlk, st)
        else
            call toroidal_mode_nystrom_shape_derivatives(op, TMNYS_SINGLE_LAYER, a, g, &
                grad=gs, status=st)
            if (st /= TMNYS_OK) return
            call toroidal_mode_nystrom_shape_derivatives(op, TMNYS_DOUBLE_LAYER, a, v, &
                grad=gk, status=st)
        end if
        if (st /= TMNYS_OK) return
        ! ext(:, 4 (i - 1) + q) = d(R, Z, R', Z')_q at i/d rz
        allocate (ext(n2, 4*nt), source=0.0_dp)
        do i = 1, nt
            do c = 1, 2
                ext(c + 2*(i - 1), 4*(i - 1) + c) = 1
                do k = 1, nt
                    ext(c + 2*(k - 1), 4*(i - 1) + 2 + c) = d(i, k)
                end do
            end do
        end do
        ! node gradients weighted by 1/2 v (b), 1/2 S^T a (g) and 1 (e)
        allocate (w(4, nt))
        do i = 1, nt
            w(:, i) = 0.5_dp*v(i)*node(2:5, i) + 0.5_dp*sa(i)*node(17:20, i) &
                + node(32:35, i)
        end do
        grz = reshape(matmul(ext, reshape(w, [4*nt])), [2, nt]) + 0.5_dp*(gs + gk)
        if (present(grad)) grad = scale*matmul(grz, x2%interp)
        if (present(hess)) then
            allocate (jb(nt, n2), jg(nt, n2))
            do i = 1, nt
                jb(i, :) = matmul(ext(:, 4*i - 3:4*i), node(2:5, i))
                jg(i, :) = matmul(ext(:, 4*i - 3:4*i), node(17:20, i))
            end do
            h = 0.5_dp*reshape(hs + hk, [n2, n2])
            do i = 1, nt
                associate (ei => ext(:, 4*i - 3:4*i))
                    h = h + matmul(ei, matmul(0.5_dp*v(i)*sym4(node(6:15, i)) &
                        + 0.5_dp*sa(i)*sym4(node(21:30, i)) + sym4(node(36:45, i)), &
                        transpose(ei)))
                end associate
            end do
            associate (jl => reshape(jls, [nt, n2]))
                h = h + 0.5_dp*(matmul(transpose(jg), jl) + matmul(transpose(jl), jg))
            end associate
            t = jb + reshape(jlk, [nt, n2])
            r = reshape(jrs, [nt, n2]) + matmul(op%single, jg) + reshape(jrk, [nt, n2])
            call dgetrs('N', nt, n2, op%factors, nt, op%pivots, r, nt, st)
            if (st /= 0) return
            r = matmul(transpose(t), r)
            h = h + 0.5_dp*(r + transpose(r))
            hess = scale*chain_hessian(h)
        end if
        status = 0
    contains
        subroutine node_terms(p, tp, out)
            real(dp), intent(in) :: p(2), tp(2)
            real(dp), intent(out) :: out(45)
            real(dp) :: jet(10), unit(10), xx
            integer :: j
            jet = 0
            do j = 1, size(x2%flux_weight)
                associate (s => x2%flux_source(:, j))
                    xx = 1 + ((p(1) - s(1))**2 + (p(2) - s(2))**2)/(2*p(1)*s(1))
                    call fb_ring_flux_jet(p(1), p(2), s(1), s(2), &
                        toroidal_q(1, 0, xx), toroidal_q_derivative(1, 0, xx), unit(1), &
                        unit(2), unit(3), unit(4), unit(5), unit(6), unit(7), unit(8), &
                        unit(9), unit(10))
                end associate
                jet = jet + x2%flux_weight(j)*unit
            end do
            call fb_flux_node_terms(p(1), p(2), tp(1), tp(2), jet(1), jet(2), jet(3), &
                jet(4), jet(5), jet(6), jet(7), jet(8), jet(9), jet(10), &
                op%orientation, hh, out(1), out(2), out(3), out(4), out(5), out(6), &
                out(7), out(8), out(9), out(10), out(11), out(12), out(13), out(14), &
                out(15), out(16), out(17), out(18), out(19), out(20), out(21), &
                out(22), out(23), out(24), out(25), out(26), out(27), out(28), &
                out(29), out(30), out(31), out(32), out(33), out(34), out(35), &
                out(36), out(37), out(38), out(39), out(40), out(41), out(42), &
                out(43), out(44), out(45))
        end subroutine

        pure function sym4(u) result(m)
            ! the upper triangle u(j (j - 1)/2 + i), i <= j, as a full 4 x 4
            real(dp), intent(in) :: u(10)
            real(dp) :: m(4, 4)
            integer :: ii, jj
            do jj = 1, 4
                do ii = 1, jj
                    m(ii, jj) = u(jj*(jj - 1)/2 + ii); m(jj, ii) = m(ii, jj)
                end do
            end do
        end function

        function chain_hessian(hg) result(hc)
            ! (P x I2)^T hg (P x I2), P = x2%interp
            real(dp), intent(in) :: hg(:, :)
            real(dp) :: hc(2*nb, 2*nb)
            real(dp), allocatable :: pp(:, :)
            integer :: cc, bb
            allocate (pp(n2, 2*nb), source=0.0_dp)
            do bb = 1, nb
                do cc = 1, 2
                    pp(cc:n2:2, cc + 2*(bb - 1)) = x2%interp(:, bb)
                end do
            end do
            hc = matmul(transpose(pp), matmul(hg, pp))
        end function
    end subroutine
end module
