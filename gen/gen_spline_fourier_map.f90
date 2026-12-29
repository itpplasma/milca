program gen_spline_fourier_map
    ! Point leaves of the spline-Fourier map (docs/spline-fourier-map.md).
    ! Abstract coordinates s = (rho, theta, phi); the map is q = (R, Z, phi) in
    ! the cylindrical chart X = (R cos phi, R sin phi, Z), which is left-handed
    ! (sigma = -1). The frozen flux density is the 2-form
    !   b = (Phi'/2pi) [(iota - lambda_phi) e^theta + (1 + lambda_theta) e^phi],
    ! with chip = iota Phi'/2pi, and the energy is frozen_energy (the one
    ! definition of the map lane, gen/milca_symbolic_ideal.f90). The rotation
    ! about the Z axis leaves w unchanged, so DH is taken at phi = 0.
    ! Local variables u = (R, R_rho, R_theta, R_phi, Z, Z_rho, Z_theta, Z_phi,
    ! lambda_theta, lambda_phi). With a prescribed current chip is an unknown
    ! next to lambda (Legendre transform in iota): dw/dchip is Ampere's
    ! integrand B . X_theta/mu0, and w is a positive semidefinite quadratic
    ! form in (lambda_theta, lambda_phi, chip).
    ! The fold barrier density beta = -log J (spline_fourier_trust) depends on
    ! v = (R, R_rho, R_theta, Z_rho, Z_theta) only and is emitted over these.
    use fortsym_expr, only: expr_t, sym, num, log, operator(+), operator(-), &
        operator(*), operator(/), operator(**)
    use fortsym_diff, only: diff
    use fortsym_products, only: jvp, vjp
    use fortsym_subs, only: subs_many
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use milca_symbolic_ideal, only: frozen_energy
    use milca_gen_support, only: leaf_writer_t, fortsym_revision
    implicit none
    character(4), parameter :: names(10) = [character(4) :: 'r', 'rr', 'rt', 'rp', &
        'z', 'zr', 'zt', 'zp', 'lt', 'lp']
    character(4), parameter :: params(4) = [character(4) :: 'phip', 'chip', 'p', 'mu0']
    character(4), parameter :: bnames(5) = [character(4) :: 'r', 'rr', 'rt', 'zr', 'zt']
    integer, parameter :: bvar(5) = [1, 2, 3, 6, 7]
    type(leaf_writer_t) :: w
    type(native_engine_t) :: engine
    type(engine_result_t) :: proof
    type(expr_t) :: u(10), phip, chip, p, mu0, sigma, cyl(3, 3), q(3, 3), d(3, 3)
    type(expr_t) :: b(3), jac, density, g(10), h(55), field(3), b2
    character(4), parameter :: ename(3) = [character(4) :: 'er', 'et', 'ep']
    type(expr_t) :: e(3), change(10), gauge
    type(expr_t) :: v(5), jb, barrier, gb(5), hb(15)
    type(expr_t) :: gc, hc(10), hcc, vc(3), db(3, 3), dx(3, 3)
    ! The energy at a given flux density a = (a1, a2, a3) over s = (r, rr, rt, rp, zr, zt, zp)
    character(4), parameter :: snames(7) = [character(4) :: 'r', 'rr', 'rt', 'rp', 'zr', 'zt', 'zp']
    integer, parameter :: svar(7) = [1, 2, 3, 4, 6, 7, 8]
    type(expr_t) :: a(3), given, jgiven, gs(7), hs(28)
    character(4) :: gsn(7), hsn(28)
    ! A point of the edge with its tangents and field in Cartesian components
    character(4), parameter :: edge_in(14) = [character(4) :: names, 'phip', 'chip', 'c', 's'], &
        edge_out(12) = [character(4) :: 'x1', 'x2', 'x3', 't1', 't2', 't3', 'f1', 'f2', 'f3', &
        'b1', 'b2', 'b3']
    type(expr_t) :: c, s, edge(12), flow(12), seed(12)
    character(4) :: flow_in(12), flow_out(12), seed_in(12), seed_out(12)
    character(4) :: gn(10), hn(55), gbn(5), hbn(15), hcn(10)
    integer :: i, j, k, n
    engine = make_native_engine()
    do i = 1, 10
        u(i) = sym(trim(names(i)))
        write (gn(i), '(a,i2.2)') 'g', i
    end do
    phip = sym('phip'); chip = sym('chip'); p = sym('p'); mu0 = sym('mu0')
    sigma = num(-1)
    cyl = num(0)
    cyl(1, 1) = num(1); cyl(3, 2) = num(1); cyl(2, 3) = u(1)
    q = num(0)
    q(1, :) = u(2:4); q(2, :) = u(6:8); q(3, 3) = num(1)
    do j = 1, 3
        do i = 1, 3
            d(i, j) = cyl(i, 1)*q(1, j) + cyl(i, 2)*q(2, j) + cyl(i, 3)*q(3, j)
        end do
    end do
    b = [num(0), chip - phip*u(10), phip*(1 + u(9))]
    density = frozen_energy(d, b, p, mu0, sigma, jac)
    ! J = R (R_rho Z_theta - R_theta Z_rho): positive for a counterclockwise theta.
    proof = engine%zero_test(jac - u(1)*(u(2)*u(7) - u(3)*u(6)))
    if (proof%verdict /= VERDICT_TRUE) error stop 'spline-Fourier Jacobian unproved'
    ! B^theta J = b^theta and B^phi J = b^phi: the field line of b has
    ! d(theta + lambda)/dphi = iota on every surface.
    do i = 1, 3
        field(i) = d(i, 1)*b(1) + d(i, 2)*b(2) + d(i, 3)*b(3)
    end do
    b2 = field(1)**2 + field(2)**2 + field(3)**2
    proof = engine%zero_test(density - (b2/(2*mu0*jac) - p*jac))
    if (proof%verdict /= VERDICT_TRUE) error stop 'spline-Fourier energy unproved'
    ! Affine in p with slope -J: the volume leaf of adiabatic pressure is
    ! sf_point_gradient at phip = 0, chip = 0, p = -1.
    proof = engine%zero_test(diff(density, p) + jac)
    if (proof%verdict /= VERDICT_TRUE) error stop 'spline-Fourier pressure slope unproved'
    proof = engine%zero_test(((chip - phip*u(10))*(1 + u(9)) + phip*(1 + u(9))*u(10)) &
        - chip*(1 + u(9)))
    if (proof%verdict /= VERDICT_TRUE) error stop 'spline-Fourier field-line angle unproved'
    ! Ampere: dw/dchip = (DX b) . (DX e_theta)/(mu0 J) = B . X_theta/mu0, so
    ! the chip derivative of W on a surface is 2 pi/mu0 oint B . X_theta dtheta.
    gc = diff(density, chip)
    proof = engine%zero_test(gc - (field(1)*d(1, 2) + field(2)*d(2, 2) + field(3)*d(3, 2)) &
        /(mu0*jac))
    if (proof%verdict /= VERDICT_TRUE) error stop 'spline-Fourier Ampere integrand unproved'
    ! Convexity in v = (lambda_theta, lambda_phi, chip): b is affine in v, so
    ! d2w/dv_i dv_j = (DX db/dv_i) . (DX db/dv_j)/(mu0 J) is a Gram matrix,
    ! positive semidefinite where J > 0, and |X_theta|^2/(mu0 J) for chip.
    vc = [u(9), u(10), chip]
    db = num(0)
    db(3, 1) = phip; db(2, 2) = -phip; db(2, 3) = num(1)
    do j = 1, 3
        do i = 1, 3
            dx(i, j) = d(i, 1)*db(1, j) + d(i, 2)*db(2, j) + d(i, 3)*db(3, j)
        end do
    end do
    do j = 1, 3
        do i = 1, 3
            proof = engine%zero_test(diff(diff(density, vc(i)), vc(j)) &
                - (dx(1, i)*dx(1, j) + dx(2, i)*dx(2, j) + dx(3, i)*dx(3, j))/(mu0*jac))
            if (proof%verdict /= VERDICT_TRUE) &
                error stop 'spline-Fourier (lambda, chip) Gram form unproved'
        end do
    end do
    ! A relabelling eta(rho, theta, phi) of theta changes R and Z by R_theta eta and
    ! Z_theta eta and lambda by (1 + lambda_theta) eta, and with them w by
    ! d(eta w)/dtheta, so that W stays. Without the terms in eta, which are the
    ! derivative of w along theta, the changes of u are those in the derivatives of eta:
    e = [(sym(ename(j)), j=1, 3)]
    change = [num(0), u(3)*e(1), u(3)*e(2), u(3)*e(3), num(0), u(7)*e(1), u(7)*e(2), u(7)*e(3), &
        (1 + u(9))*e(2), (1 + u(9))*e(3)]
    gauge = -density*e(2)
    do i = 1, 10
        gauge = gauge + diff(density, u(i))*change(i)
    end do
    proof = engine%zero_test(gauge)
    if (proof%verdict /= VERDICT_TRUE) error stop 'spline-Fourier relabelling unproved'
    do i = 1, 10
        g(i) = diff(density, u(i))
        hc(i) = diff(gc, u(i))
        write (hcn(i), '(a,i2.2)') 'c', i
    end do
    hcc = diff(gc, chip)
    n = 0
    do j = 1, 10
        do i = 1, j
            n = n + 1
            write (hn(n), '(a,i2.2)') 'h', n
            h(n) = diff(g(i), u(j))
        end do
    end do
    ! Fold barrier: beta = -log J with the Jacobian of the energy, so that
    ! the barrier is infinite exactly where w is singular; its gradient is
    ! -grad J/J and its Hessian grad J grad J^T/J^2 - hess J/J.
    v = u(bvar)
    jb = v(1)*(v(2)*v(5) - v(3)*v(4))
    proof = engine%zero_test(jb - jac)
    if (proof%verdict /= VERDICT_TRUE) error stop 'fold barrier Jacobian unproved'
    barrier = 0 - log(jb)
    do i = 1, 5
        write (gbn(i), '(a,i1)') 'gb', i
        gb(i) = diff(barrier, v(i))
        proof = engine%zero_test(gb(i) + diff(jb, v(i))/jb)
        if (proof%verdict /= VERDICT_TRUE) error stop 'fold barrier gradient unproved'
    end do
    n = 0
    do j = 1, 5
        do i = 1, j
            n = n + 1
            write (hbn(n), '(a,i2.2)') 'hb', n
            hb(n) = diff(gb(i), v(j))
            proof = engine%zero_test(hb(n) - (diff(jb, v(i))*diff(jb, v(j))/jb**2 &
                - diff(diff(jb, v(i)), v(j))/jb))
            if (proof%verdict /= VERDICT_TRUE) error stop 'fold barrier Hessian unproved'
        end do
    end do
    ! Given flux density, as of the Beltrami field in a relaxed region, with b^rho /= 0. It
    ! is held in the derivatives, and at b of the frozen fluxes the density is the one above.
    do i = 1, 3
        write (gsn(i), '(a,i1)') 'a', i
        a(i) = sym(trim(gsn(i)))
    end do
    given = frozen_energy(d, a, p, mu0, sigma, jgiven)
    proof = engine%zero_test(subs_many(given, a, b) - density)
    if (proof%verdict /= VERDICT_TRUE) error stop 'energy at a given flux density unproved'
    n = 0
    do j = 1, 7
        write (gsn(j), '(a,i1)') 'g', j
        gs(j) = diff(given, u(svar(j)))
        do i = 1, j
            n = n + 1
            write (hsn(n), '(a,i2.2)') 'h', n
            hs(n) = diff(gs(i), u(svar(j)))
        end do
    end do
    ! X = (R cos phi, R sin phi, Z) with c = cos phi, s = sin phi
    c = sym('c'); s = sym('s')
    edge(1:3) = [u(1)*c, u(1)*s, u(5)]
    edge(4:6) = [u(3)*c, u(3)*s, u(7)]
    edge(7:9) = [u(4)*c - u(1)*s, u(4)*s + u(1)*c, u(8)]
    edge(10:12) = [(field(1)*c - field(2)*s)/jac, (field(1)*s + field(2)*c)/jac, field(3)/jac]
    do i = 1, 12
        write (flow_in(i), '(a,i2.2)') 'd', i
        write (flow_out(i), '(a,i2.2)') 'e', i
        write (seed_in(i), '(a,i2.2)') 'a', i
        write (seed_out(i), '(a,i2.2)') 'g', i
        flow(i) = sym(trim(flow_in(i))); seed(i) = sym(trim(seed_in(i)))
    end do
    w%simplify_roots = .true.
    call w%open('gen_spline_fourier_map', 'src/generated/milca_spline_fourier_leaves.f90')
    call w%line('! Generated by gen/gen_spline_fourier_map.f90; do not edit.')
    call w%line('! FortSym revision: '//fortsym_revision)
    call w%line('! w = |DX b|^2/(2 mu0 J) - p J of the spline-Fourier map in the cylindrical')
    call w%line('! chart; u = (r, rr, rt, rp, z, zr, zt, zp, lt, lp) are R, Z and their')
    call w%line('! (rho, theta, phi) derivatives and the angle derivatives of lambda.')
    call w%line('! g(i) = dw/du_i; h(i + j(j-1)/2) = d2w/du_i du_j, i <= j.')
    call w%line('! gc = dw/dchip = B . X_theta/mu0; c(i) = d2w/dchip du_i; hcc = d2w/dchip2.')
    call w%line('! Fold barrier b = -log J over v = (r, rr, rt, zr, zt): gb(i) = db/dv_i,')
    call w%line('! hb(i + j(j-1)/2) = d2b/dv_i dv_j, i <= j.')
    call w%line('module milca_spline_fourier_leaves')
    call w%line('implicit none')
    call w%line('contains')
    call w%emit('sf_point_energy', [character(4) :: names, params], ['w  ', 'jac'], &
        [density, jac])
    call w%emit('sf_point_gradient', [character(4) :: names, params], &
        [character(4) :: 'w', 'jac', gn], [density, jac, g])
    call w%emit('sf_point_hessian', [character(4) :: names, params], &
        [character(4) :: 'w', 'jac', gn, hn], [density, jac, g, h])
    call w%emit('sf_point_chip_gradient', [character(4) :: names, params], ['gc'], [gc])
    call w%emit('sf_point_chip_hessian', [character(4) :: names, params], &
        [character(4) :: 'gc', hcn, 'hcc'], [gc, hc, hcc])
    ! Cylindrical (B_R, B_phi, B_Z) = DX b / J at phi = 0.
    call w%emit('sf_point_field', [character(4) :: names, params], &
        [character(4) :: 'br', 'bp', 'bz'], [(field(k)/jac, k=1, 3)])
    call w%line('! Edge point with c = cos phi, s = sin phi: Cartesian position x, tangents')
    call w%line('! t = X_theta, f = X_phi and field b, with their product with the direction d of')
    call w%line('! (u, phip, chip) and the transposed product with the weights a of (x, t, f, b).')
    call w%emit('sf_edge_point', edge_in, edge_out, edge)
    call w%emit('sf_edge_point_jvp', [character(4) :: edge_in, flow_in], flow_out, &
        jvp(edge, [u, phip, chip], flow))
    call w%emit('sf_edge_point_vjp', [character(4) :: edge_in, seed_in], seed_out, &
        vjp(edge, [u, phip, chip], seed))
    call w%emit('sf_point_barrier', bnames, [character(4) :: 'b', 'jac'], [barrier, jb])
    call w%emit('sf_point_barrier_gradient', bnames, [character(4) :: 'b', 'jac', gbn], &
        [barrier, jb, gb])
    call w%emit('sf_point_barrier_hessian', bnames, [character(4) :: 'b', 'jac', gbn, hbn], &
        [barrier, jb, gb, hb])
    call w%line('! The energy at a given flux density a over (r, rr, rt, rp, zr, zt, zp).')
    call w%emit('sf_given_energy', [character(4) :: snames, 'a1', 'a2', 'a3', 'p', 'mu0'], &
        ['w  ', 'jac'], [given, jgiven])
    call w%emit('sf_given_gradient', [character(4) :: snames, 'a1', 'a2', 'a3', 'p', 'mu0'], &
        [character(4) :: 'w', 'jac', gsn], [given, jgiven, gs])
    call w%emit('sf_given_hessian', [character(4) :: snames, 'a1', 'a2', 'a3', 'p', 'mu0'], &
        [character(4) :: 'w', 'jac', gsn, hsn], [given, jgiven, gs, hs])
    call w%line('end module milca_spline_fourier_leaves')
    call w%close()
end program gen_spline_fourier_map
