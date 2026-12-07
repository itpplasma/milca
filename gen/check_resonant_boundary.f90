program check_resonant_boundary
    !! Symbolic checks behind docs/resonant-boundary-certificate.md. Every claim
    !! is a FortSym zero test or an exact definite integral. No point evaluation.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_arena, only: arena_t
    use fortsym_expr, only: expr_t, sym, rat, sqrt, sin, cos, sinh, cosh, exp, pi_expr, &
        operator(+), operator(-), operator(*), operator(/), operator(**)
    use fortsym_diff, only: diff
    use fortsym_subs, only: subs
    use fortsym_engine, only: engine_result_t, VERDICT_TRUE
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_defint, only: definite_integral
    use fortsym_print, only: print_expr
    use fortsym_string, only: chars
    use fortsym_context, only: current_arena
    implicit none
    type(arena_t), pointer :: arena
    type(native_engine_t) :: engine
    type(expr_t) :: th, ze, psi, i0, ip, ep, m, n, cc, u, del, amp, chi, surf, root, s
    type(expr_t) :: x, y, a, k, by, xi0, xi, inner, outer, mean, z
    logical :: ok
    character(:), allocatable :: why
    integer :: nchk

    arena => current_arena()
    engine = make_native_engine()
    nchk = 0
    th = sym('theta'); ze = sym('zeta'); psi = sym('psi'); i0 = sym('iota_0'); ip = sym('iota_p')
    ep = sym('epsilon'); m = sym('m'); n = sym('n'); cc = sym('C'); s = sym('s')
    z = rat(0_int64, 1_int64)

    ! (1) Field lines d theta/d zeta = d chi/d psi, d psi/d zeta = -d chi/d theta of
    ! chi = iota_0 psi + iota_p psi^2/2 + epsilon cos(m theta - n zeta). The surface
    ! psi = Psi(theta, zeta) is invariant iff
    ! d_zeta Psi + (d chi/d psi)(Psi) d_theta Psi + d chi/d theta = 0.
    u = m*th - n*ze
    del = m*i0 - n
    amp = 2*m*m*ip*ep
    chi = i0*psi + ip*psi*psi/2 + ep*cos(u)
    root = sqrt(cc - amp*cos(u))
    surf = (root - del)/(m*ip)
    ! s stands for the square root; the factor s clears the denominator of its derivative
    call zero(subs(root*(diff(surf, ze) + subs(diff(chi, psi), psi, surf)*diff(surf, th) + diff(chi, th)), &
        root, s), '(1) closed-form invariant surface of one harmonic')

    ! (2) Linearisation about Psi = 0: the mode cos(m theta - n zeta) is multiplied by m iota_0 - n.
    call zero(diff(cos(u), ze) + i0*diff(cos(u), th) + del*sin(u), '(2) linearised residual = (m iota_0 - n) x mode')

    ! (3) Last surface with zero mean flux: C = amp, Psi = (sqrt(2 amp) sin(u/2) - delta)/(m iota_p) on
    ! 0 <= u <= 2 pi. Its mean vanishes at delta = (2/pi) sqrt(2 amp), i.e. m^2 iota_p epsilon/delta^2 = pi^2/16.
    u = sym('u')
    call zero((1 - cos(u)) - 2*sin(u/2)**2, '(3) 1 - cos u = 2 sin^2(u/2)')
    call definite_integral(arena, sin(u/2), u, z, 2*pi_expr(), mean, ok, why)
    if (.not. ok) then
        print '(a,a)', 'Integral failed: ', why
        error stop 1
    end if
    call zero(mean - 4, '(3) integral of sin(u/2) over a period = 4')
    del = sqrt(2*amp)*mean/(2*pi_expr())
    call zero(m*m*ip*ep*16 - pi_expr()**2*del**2, '(3) existence threshold h = pi^2/16')

    ! (4) Slab vacuum on both sides of the surface x = a + xi_0 cos(k y) in the uniform field
    ! (0, B_y, B_z), wall of symmetry at x = 0. Perturbed potentials inner (0 < x < a) and outer (x > a).
    x = sym('x'); y = sym('y'); a = sym('a'); k = sym('k'); by = sym('B_y'); xi0 = sym('xi_0')
    xi = xi0*cos(k*y)
    inner = -by*xi0*cosh(k*x)*sin(k*y)/sinh(k*a)
    outer = by*xi0*exp(-k*(x - a))*sin(k*y)
    call zero(diff(diff(inner, x), x) + diff(diff(inner, y), y), '(4) inner potential harmonic')
    call zero(diff(diff(outer, x), x) + diff(diff(outer, y), y), '(4) outer potential harmonic')
    call zero(subs(diff(inner, x), x, z), '(4) symmetry at x = 0')
    call zero(subs(diff(inner, x), x, a) - by*diff(xi, y), '(4) inner field tangent to the displaced surface')
    call zero(subs(diff(outer, x), x, a) - by*diff(xi, y), '(4) outer field tangent to the displaced surface')
    ! jump of B.dB across the surface = (k B_y)^2 (1 + coth(k a))/k xi
    call zero(sinh(k*a)*(by*subs(diff(outer - inner, y), x, a) - (k*by)**2*(1 + cosh(k*a)/sinh(k*a))/k*xi), &
        '(4) pressure-balance stiffness = (k.B)^2 (1 + coth(k a))/k')
    print '(a,i0,a)', 'PASS resonant boundary identities (', nchk, ' zero tests)'

contains

    subroutine zero(f, label)
        type(expr_t), intent(in) :: f
        character(*), intent(in) :: label
        type(engine_result_t) :: rs
        rs = engine%zero_test(f)
        if (rs%verdict /= VERDICT_TRUE) then
            print '(a,a)', 'Unproved: ', label
            print '(a,a)', '  residual: ', chars(print_expr(f))
            error stop 1
        end if
        nchk = nchk + 1
    end subroutine zero

end program check_resonant_boundary
