program gen_sf_vacuum
    ! Point leaves of the discrete vacuum energy E - V of the spline-Fourier
    ! free boundary (milca_spline_fourier_free_boundary, sf_vacuum_energy).
    !
    ! Boundary point. Local variables y = (r, rt, rp, z, zt, zp): R, Z of
    ! Gamma and their theta and phi derivatives, at fixed phi with c = cos
    ! phi, s = sin phi. X = (r c, r s, z), N = X_phi x X_theta,
    !     G = -B . N,   g = G/|N| = -B . n,
    ! B the coil field at X. B enters as its Taylor polynomial of degree 2 in
    ! e = X - X0 with the value b, the Jacobian j(a, l) = dB_a/dx_l and the
    ! Hessian h(a, l, m); e is a symbol moving with X and set to 0 after
    ! differentiation, so the derivatives up to second order in y are those
    ! of B(X(y)). Leaves: g, G and their gradients in y, and the Hessian of
    ! al G - sg g (al = w u/2, sg = (S^T v) of the adjoint).
    !
    ! Swept volume. Variables (rg, zg, rgt, zgt) of Gamma at a point of the
    ! shell X = P + q (Gamma - P), P = (pr, pz) the fixed inner surface with
    ! theta derivatives (prt, pzt), at the Gauss point q of [0, 1] in the
    ! plane phi:
    !     F = |B|^2/2 ori R ((rg - pr) Z_theta - R_theta (zg - pz)),
    ! R = pr + q (rg - pr), R_theta = prt + q (rgt - prt), Z_theta = pzt +
    ! q (zgt - pzt). Leaves: F, its gradient and Hessian (k = j (j - 1)/2 + i
    ! for i <= j).
    !
    ! Identities proved: the sweep weight is -ori X_q . (X_theta x X_phi),
    ! the volume element for any phi dependence of P and Gamma; the gradients
    ! equal the hand-written chain rules they replace (sf_vacuum_energy and
    ! swept_volume before the exact Hessian); the Hessian of F is
    ! phi_XX[X_a, X_b] J + phi_X[X_a] J_b + phi_X[X_b] J_a + phi J_ab with
    ! phi = |B|^2/2, J the sweep weight and X_a = dX/dv_a (X is linear in v).
    use fortsym_expr, only: expr_t, sym, num, operator(+), operator(-), &
        operator(*), operator(/), sqrt
    use fortsym_diff, only: diff
    use fortsym_subs, only: subs_many
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_string, only: chars
    use milca_gen_support, only: leaf_writer_t, fortsym_revision
    implicit none
    type(leaf_writer_t) :: w
    type(native_engine_t) :: engine
    type(engine_result_t) :: identity
    type(expr_t) :: zero, c, s, b(3), j(3, 3), h(3, 3, 3), e(3), x(3)
    type(expr_t) :: y(6), xt(3), xp(3), nv(3), bv(3), gg, g, ln, al, sg, phi
    type(expr_t) :: yv(4), sq, pr, pz, prt, pzt, ori, rr, zz, rt, zt, jac, f, b2
    type(expr_t) :: xs(3), xq(3), prp, pzp, rgp, zgp, rp_, zp_, triple(3)
    type(expr_t) :: nh(3), dn(3), dnh(3), dbe(3), lold, xv(3, 4), px(4), pxx
    type(expr_t) :: fr, fz, dr, dz, old(4)
    type(expr_t), allocatable :: out1(:), out2(:), sw1(:), sw2(:)
    character(4), allocatable :: fieldj(:), fieldh(:)
    character(6) :: name
    character(4), parameter :: yn(6) = [character(4) :: 'r', 'rt', 'rp', 'z', 'zt', 'zp']
    character(4), parameter :: vn(4) = [character(4) :: 'rg', 'zg', 'rgt', 'zgt']
    character(6), allocatable :: n1(:), n2(:), m1(:), m2(:)
    integer :: a, l, m, k, n
    engine = make_native_engine()
    zero = num(0)
    c = sym('c'); s = sym('s')
    ! field jet: b, j(a, l), h(a, l, m) = h(a, m, l)
    allocate (fieldj(12), fieldh(18))
    n = 0
    do a = 1, 3
        write (fieldj(a), '(a,i1)') 'b', a
        b(a) = sym(trim(fieldj(a)))
        write (name, '(a,i1)') 'e', a
        e(a) = sym(trim(name))
        do l = 1, 3
            write (fieldj(3 + 3*(a - 1) + l), '(a,2i1)') 'j', a, l
            j(a, l) = sym(trim(fieldj(3 + 3*(a - 1) + l)))
            do m = l, 3
                n = n + 1
                write (fieldh(n), '(a,3i1)') 'h', a, l, m
                h(a, l, m) = sym(trim(fieldh(n)))
                h(a, m, l) = h(a, l, m)
            end do
        end do
    end do

    ! boundary point
    do k = 1, 6
        y(k) = sym(trim(yn(k)))
    end do
    x = [y(1)*c, y(1)*s, y(4)]
    xt = [y(2)*c, y(2)*s, y(5)]
    xp = [y(3)*c - y(1)*s, y(3)*s + y(1)*c, y(6)]
    nv = cross(xp, xt)
    call field_jet(bv)
    gg = -dot(bv, nv)
    ln = sqrt(dot(nv, nv))
    g = gg/ln
    al = sym('al'); sg = sym('sg')
    phi = al*gg - sg*g
    allocate (out1(14), n1(14), out2(35), n2(35))
    out1(1) = g; out1(2) = gg; n1(1) = 'g'; n1(2) = 'gg'
    do k = 1, 6
        out1(2 + k) = td(g, y(k)); write (n1(2 + k), '(a,i1)') 'dg', k
        out1(8 + k) = td(gg, y(k)); write (n1(8 + k), '(a,i1)') 'dgg', k
    end do
    out2(1:14) = out1; n2(1:14) = n1
    n = 14
    do l = 1, 6
        do k = 1, l
            n = n + 1
            write (n2(n), '(a,i2.2)') 'hp', l*(l - 1)/2 + k
            out2(n) = td(td(phi, y(k)), y(l))
        end do
    end do
    out1 = at_point(out1); out2 = at_point(out2)
    ! the gradient of g replaced: dg = -(j dX) . n - b . dn, dn = (dN - n (n . dN))/|N|
    lold = sqrt(dot(nv, nv))
    nh = nv/lold
    do k = 1, 6
        dn = [diff(nv(1), y(k)), diff(nv(2), y(k)), diff(nv(3), y(k))]
        dnh = (dn - nh*dot(nh, dn))/lold
        do a = 1, 3
            dbe(a) = j(a, 1)*diff(x(1), y(k)) + j(a, 2)*diff(x(2), y(k)) + j(a, 3)*diff(x(3), y(k))
        end do
        call prove(out1(2 + k) - (-dot(dbe, nh) - dot(b, dnh)), 'normal field gradient')
        call prove(out1(8 + k) - (out1(2 + k)*lold + out1(1)*dot(nh, dn)), 'area field gradient')
    end do

    ! swept volume
    do k = 1, 4
        yv(k) = sym(trim(vn(k)))
    end do
    sq = sym('sq'); pr = sym('pr'); pz = sym('pz'); prt = sym('prt'); pzt = sym('pzt')
    ori = sym('ori')
    rr = pr + sq*(yv(1) - pr); zz = pz + sq*(yv(2) - pz)
    rt = prt + sq*(yv(3) - prt); zt = pzt + sq*(yv(4) - pzt)
    dr = yv(1) - pr; dz = yv(2) - pz
    x = [rr*c, rr*s, zz]
    call field_jet(bv)
    b2 = dot(bv, bv)/2
    jac = ori*rr*(dr*zt - rt*dz)
    f = b2*jac
    allocate (sw1(5), m1(5), sw2(15), m2(15))
    sw1(1) = f; m1(1) = 'f'
    do k = 1, 4
        sw1(1 + k) = td(f, yv(k)); write (m1(1 + k), '(a,i1)') 'df', k
    end do
    sw2(1:5) = sw1; m2(1:5) = m1
    n = 5
    do l = 1, 4
        do k = 1, l
            n = n + 1
            write (m2(n), '(a,i2.2)') 'hf', l*(l - 1)/2 + k
            sw2(n) = td(td(f, yv(k)), yv(l))
        end do
    end do
    sw1 = at_point(sw1); sw2 = at_point(sw2)
    ! the volume element: X_q . (X_theta x X_phi) at phi = 0 (the rotation
    ! about Z leaves it unchanged) for any phi derivatives of P and Gamma
    prp = sym('prp'); pzp = sym('pzp'); rgp = sym('rgp'); zgp = sym('zgp')
    rp_ = prp + sq*(rgp - prp); zp_ = pzp + sq*(zgp - pzp)
    xs = [dr, zero, dz]
    xq = [rt, zero, zt]
    triple = cross(xq, [rp_, rr, zp_])
    call prove(jac + ori*dot(xs, triple), 'sweep volume element')
    ! the swept_volume gradient replaced (the coefficients of cos, m sin,
    ! sin, m cos per Gauss point, without the weights)
    fr = b(1)*(j(1, 1)*c + j(1, 2)*s) + b(2)*(j(2, 1)*c + j(2, 2)*s) &
        + b(3)*(j(3, 1)*c + j(3, 2)*s)
    fz = b(1)*j(1, 3) + b(2)*j(2, 3) + b(3)*j(3, 3)
    old(1) = fr*sq*jac + dot(b, b)/2*(sq*ori*(dr*zt - rt*dz) + ori*rr*zt)
    old(2) = fz*sq*jac - dot(b, b)/2*ori*rr*rt
    old(3) = -dot(b, b)/2*ori*rr*sq*dz
    old(4) = dot(b, b)/2*ori*rr*sq*dr
    do k = 1, 4
        call prove(sw1(1 + k) - old(k), 'swept volume gradient')
    end do
    ! the Hessian by the product rule of phi(X(v)) J(v), X linear in v:
    ! phi_X = b . j, phi_XX = j^T j + b . h at the point
    do k = 1, 4
        do a = 1, 3
            xv(a, k) = diff(x(a), yv(k))
        end do
        px(k) = zero
        do a = 1, 3
            do l = 1, 3
                px(k) = px(k) + b(a)*j(a, l)*xv(l, k)
            end do
        end do
    end do
    n = 5
    do l = 1, 4
        do k = 1, l
            n = n + 1
            pxx = phi_xx(xv(:, k), xv(:, l))
            call prove(sw2(n) - (pxx*jac + px(k)*diff(jac, yv(l)) + px(l)*diff(jac, yv(k)) &
                + dot(b, b)/2*diff(diff(jac, yv(k)), yv(l))), 'swept volume Hessian')
        end do
    end do

    w%simplify_roots = .true.
    call w%open('gen_sf_vacuum', 'src/generated/milca_sf_vacuum_leaves.f90')
    call w%line('! Generated by gen/gen_sf_vacuum.f90; do not edit.')
    call w%line('! FortSym revision: '//fortsym_revision)
    call w%line('! Point leaves of the vacuum energy E - V of the spline-Fourier free')
    call w%line('! boundary: the boundary point (y = r, rt, rp, z, zt, zp), the swept')
    call w%line('! volume over the shell (rg, zg, rgt, zgt); Hessians as the upper triangle,')
    call w%line('! k = j (j - 1)/2 + i for i <= j.')
    call w%line('module milca_sf_vacuum_leaves')
    call w%line('implicit none')
    call w%line('contains')
    call w%emit('sfv_point_jet1', [character(4) :: yn, 'c', 's', fieldj], n1, out1)
    call w%emit('sfv_point_jet2', [character(4) :: yn, 'c', 's', fieldj, fieldh, 'al', 'sg'], &
        n2, out2)
    call w%emit('sfv_sweep_jet1', [character(4) :: vn, 'sq', 'pr', 'pz', 'prt', 'pzt', 'c', &
        's', 'ori', fieldj], m1, sw1)
    call w%emit('sfv_sweep_jet2', [character(4) :: vn, 'sq', 'pr', 'pz', 'prt', 'pzt', 'c', &
        's', 'ori', fieldj, fieldh], m2, sw2)
    call w%line('end module milca_sf_vacuum_leaves')
    call w%close()
    write (*, '(a)') 'gen_sf_vacuum identities PASS'
contains
    subroutine field_jet(bv)
        ! B(X) to second order in e = X - X0
        type(expr_t), intent(out) :: bv(3)
        integer :: a, l, m
        do a = 1, 3
            bv(a) = b(a)
            do l = 1, 3
                bv(a) = bv(a) + j(a, l)*e(l)
                do m = 1, 3
                    bv(a) = bv(a) + h(a, l, m)*e(l)*e(m)/2
                end do
            end do
        end do
    end subroutine

    function td(f, v) result(d)
        ! d/dv with e = X - X0 moving with X
        type(expr_t), intent(in) :: f, v
        type(expr_t) :: d
        d = diff(f, v) + diff(f, e(1))*diff(x(1), v) + diff(f, e(2))*diff(x(2), v) &
            + diff(f, e(3))*diff(x(3), v)
    end function

    function phi_xx(u, v) result(r)
        ! second derivative of |B|^2/2 at the point along u and v:
        ! (j u) . (j v) + b . h[u, v]
        type(expr_t), intent(in) :: u(3), v(3)
        type(expr_t) :: r, ju(3), jv(3), huv(3)
        integer :: a, l, m
        do a = 1, 3
            ju(a) = j(a, 1)*u(1) + j(a, 2)*u(2) + j(a, 3)*u(3)
            jv(a) = j(a, 1)*v(1) + j(a, 2)*v(2) + j(a, 3)*v(3)
            huv(a) = zero
            do l = 1, 3
                do m = 1, 3
                    huv(a) = huv(a) + h(a, l, m)*u(l)*v(m)
                end do
            end do
        end do
        r = dot(ju, jv) + dot(b, huv)
    end function

    function at_point(f) result(r)
        type(expr_t), intent(in) :: f(:)
        type(expr_t) :: r(size(f))
        integer :: k
        do k = 1, size(f)
            r(k) = subs_many(f(k), e, [zero, zero, zero])
        end do
    end function

    function cross(u, v) result(r)
        type(expr_t), intent(in) :: u(3), v(3)
        type(expr_t) :: r(3)
        r = [u(2)*v(3) - u(3)*v(2), u(3)*v(1) - u(1)*v(3), u(1)*v(2) - u(2)*v(1)]
    end function

    function dot(u, v) result(r)
        type(expr_t), intent(in) :: u(3), v(3)
        type(expr_t) :: r
        r = u(1)*v(1) + u(2)*v(2) + u(3)*v(3)
    end function

    subroutine prove(ex, label)
        type(expr_t), intent(in) :: ex
        character(*), intent(in) :: label
        identity = engine%zero_test(ex)
        if (identity%verdict /= VERDICT_TRUE) then
            write (*, '(a,1x,i0,1x,a)') label, identity%verdict, chars(identity%message)
            error stop 'gen_sf_vacuum identity unproved'
        end if
    end subroutine
end program gen_sf_vacuum
