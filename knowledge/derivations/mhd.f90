! Relations of magnetohydrodynamics derived from their starting equations.
! Fractional powers are cleared: a scaling y = prod x^p is checked as y^k = prod x^(k p).
program derive_mhd
   use fortsym_arena, only: arena_t
   use fortsym_expr, only: expr_t, sym, num, operator(+), operator(-), operator(*), operator(/), operator(**)
   use fortsym_parse, only: parse_expr
   use fortsym_diff, only: diff
   use fortsym_subs, only: subs
   use fortsym_defint, only: definite_integral
   use fortsym_engine_native, only: native_engine_t, make_native_engine
   use fortsym_check, only: suite_t, suite_begin, check_identity, suite_end
   implicit none
   type(arena_t), target :: arena
   type(native_engine_t) :: eng
   type(suite_t) :: suite
   type(expr_t) :: r, x, e, f, g, h
   call arena%init()
   eng = make_native_engine(arena)
   r = sym(arena, 'r'); x = sym(arena, 'x')
   call suite_begin(suite, 'magnetohydrodynamics')
   call equilibrium()
   call ideal_limits()
   call closures()
   call resistive_modes()
   call islands()
   call walls_and_disruptions()
   call fishbone()
   call suite_end(suite, 'mhd.json')
contains
   subroutine fishbone()
      ! Internal kink at marginal ideal stability with trapped fast ions of precession wd:
      ! -i w/wA + b (w/wd) ln(1 - wd/w) = 0. For w < wd the logarithm is ln(wd/w - 1) + i pi.
      ! Real part: w = wd/2. Imaginary part: b = wd/(pi wA).
      call check_identity(suite, eng, 'fishbone_threshold_scaling real part', p('b*(1/2)*log(wd/(wd/2)-1)'))
      call check_identity(suite, eng, 'fishbone_threshold_scaling imaginary part', &
                          p('-(wd/2)/wA+pi*(wd/(pi*wA))*((wd/2)/wd)'))
      ! wd = q E/(Z B R^2 e), wA = vA/R, pressure ratio b/beta.
      call check_identity(suite, eng, 'fishbone_threshold_scaling exponents', &
                          p('q*En/(Z*B*R**2*e)/(v/R)/beta-q*En/(Z*B*e*R*v*beta)'))
   end subroutine
   subroutine equilibrium()
      ! Ampere: 2 pi a Bt = m0 I. Field line in a cylinder: q = a B/(R Bt).
      e = at('a*B/(R*Bt)', 'Bt', 'm0*I/(2*pi*a)')
      call same('safety_factor_current', e, '2*pi*a**2*B/(m0*R*I)')
      ! Mean field on an ellipse of circumference 2 pi a s, s = sqrt((1 + k^2)/2). Exponent of k: -(k/s) ds/dk = -k^2/(1 + k^2)
      g = p('((1+k**2)/2)**(1/2)')
      call same('poloidal_field_current', p('-k')*diff(g, sym(arena, 'k'))/g, '-k**2/(1+k**2)')
      ! iota = 1/q, so an additional current dI changes iota by diota.
      f = p('1')/at('2*pi*a**2*B/(m0*R*I)', 'I', 'I+dI') - p('1')/p('2*pi*a**2*B/(m0*R*I)')
      call same('iota_from_current', f, 'm0*R*dI/(2*pi*a**2*B)')
      ! W = 3/2 <p> V and beta = 2 m0 <p>/B^2.
      call same('beta_energy', at('2*m0*pm/B**2', 'pm', '2*W/(3*V)'), '4*m0*W/(3*V*B**2)')
      ! beta_p = 2 m0 <p>/Bt^2 with Bt = a B/(q R).
      e = subs(at('2*m0*pm/Bt**2', 'pm', 'be*B**2/(2*m0)'), p('Bt'), p('a*B/(q*R)'))
      call same('beta_poloidal_beta', e, 'be*q**2*(R/a)**2')
      ! beta_N = 100 be a B/I, I in MA, with m0 = 4 pi 1e-7: 1/(A q) = I[MA] 1e6 m0/(2 pi a B) = I/(5 a B).
      ! Hence be = be_p/(A q)^2 gives beta_N = 20 be_p/(A q).
      e = subs(p('100*bp/(A*q)**2*a*B/I'), p('I'), p('5*a*B/(A*q)'))
      call same('beta_n_poloidal', e, '20*bp/(A*q)')
      ! Internal inductance li = 2 int_0^1 (Bt/Bta)^2 x dx for j = j0 (1-x^2)^n, n = 0 and 1.
      f = integral(p('2*x**2*x'), '0', '1'); call same('internal_inductance flat current', f, '1/2')
      g = p('2*x-x**3')
      call same('internal_inductance field of the parabolic current', diff(x*g, x)/x, '4*(1-x**2)')
      f = integral(p('2*x*(2*x-x**3)**2'), '0', '1')
      call same('internal_inductance parabolic current', f, '11/12')
      ! Energy of the poloidal field inside the plasma, li from its definition <Bt^2>/Bta^2.
      e = at('li*Bta**2/(2*m0)*2*pi**2*R*a**2', 'Bta', 'm0*I/(2*pi*a)')
      call same('poloidal_energy', e, 'm0*R*li*I**2/4')
      ! Shifted circles, first order in a/R: (r Bt^2 D')' = -(r Bt^2 - 2 m0 r^2 p')/R,
      ! uniform current Bt = Ba r/a, p = p0 (1-r^2/a^2), beta_p = m0 p0/Ba^2, li = 1/2, D(a) = 0.
      e = p('-r*Ba**2*r**2/a**2/R+2*m0*r**2/R*(-2*p0*r/a**2)')
      f = p('-(r/R)*(m0*p0/Ba**2+1/4)')
      call check_identity(suite, eng, 'shafranov_shift differential equation', diff(p('r*Ba**2*r**2/a**2')*f, r) - e)
      g = p('(a**2-r**2)/(2*R)*(m0*p0/Ba**2+1/4)')
      call check_identity(suite, eng, 'shafranov_shift integral', diff(g, r) - f)
      ! With beta_p = be q^2 A^2 >> li/2 the shift of the axis over a.
      e = subs(at('a/(2*R)*bp', 'bp', 'be*q**2*A**2'), p('R'), p('A*a'))
      call same('shift_over_a_beta', e, 'be*q**2*A/2')
      ! Limit: shift of the axis = a/2.
      call check_identity(suite, eng, 'equilibrium_beta_limit', at('be*q**2*A/2', 'be', '1/(A*q**2)') - p('1/2'))
      ! Vertical field, 2 pi R I Bv = sum of the outward forces on a slender ring:
      ! hoop I^2/2 d(Le+Li)/dR with Le = m0 R (ln(8R/a)-2), Li = m0 R li/2, pressure 2 pi^2 a^2 <p>,
      ! toroidal field 2 pi^2 a^2 (Ba^2-<B^2>)/(2 m0) = 2 pi^2 a^2 (<p>-Bta^2/(2 m0)) by radial force balance.
      f = subs(p('2*pi**2*a**2*(2*pm-Bta**2/(2*m0))'), p('pm'), p('bp*Bta**2/(2*m0)'))
      f = subs(f, p('Bta'), p('m0*I/(2*pi*a)'))
      e = (p('I**2/2')*diff(p('m0*R*(log(8*R/a)-2)+m0*R*li/2'), p('R')) + f)/p('2*pi*R*I')
      call same('vertical_field', e, 'm0*I/(4*pi*R)*(log(8*R/a)+bp+li/2-3/2)')
      ! S = tau_R/tau_A with tau_R = m0 a^2/eta, tau_A = R sqrt(m0 rho)/B, squared.
      call same('lundquist_number', p('(m0*a**2/eta)**2/(R**2*m0*rho/B**2)'), 'm0*a**4*B**2/(eta**2*R**2*rho)')
      ! Viscosity nu and magnetic diffusivity eta/m0.
      call same('magnetic_prandtl', p('(a**2*m0/eta)/(a**2/nu)'), 'm0*nu/eta')
   end subroutine
   subroutine ideal_limits()
      ! External kink of a cylinder without wall, displacement constant: plasma edge and vacuum
      ! dW/W0 = m (n/m-1/q)^2 + n^2/m^2-1/q^2, here m = 1 (Freidberg 2014, ch. 11).
      e = p('(n-1/q)**2+n**2-1/q**2')
      call same('kruskal_shafranov factorised', e, '2*n*(n-1/q)')
      e = at('2*pi*a**2*B/(m0*R*I)', 'I', '2*pi*a**2*B/(m0*R)')
      call same('kruskal_shafranov current limit is q = 1', e, '1')
      ! Suydam: k.B = m Bt/r + k Bz vanishes at the resonance. With q = r Bz/(R Bt):
      ! F = (m Bt/r)(1 + k R q/m), F' = (Bt/r) k R q'. Terms: f = r F^2/k0^2, g = 2 k^2 m0 p'/k0^2,
      ! k0^2 = k^2 + m^2/r^2 with m^2/r^2 = k^2 Bz^2/Bt^2. Euler equation (x^2 u')' + D u = 0, D = -g/(r F'^2/k0^2).
      f = p('(Bt/r)*k*R')*p('qp')
      g = p('0')-p('2*k**2*m0*pp')/(r*f**2)
      g = subs(g, p('Bt'), p('r*Bz/(R*q)'))
      call same('suydam drive', g, '-2*m0*pp/(r*Bz**2*(qp/q)**2)')
      ! u = x^s: s^2 + s + D = 0, a real exponent needs D <= 1/4.
      h = p('(-1+sqrt(1-4*D))/2')
      call check_identity(suite, eng, 'suydam indicial equation', h**2 + h + p('D'))
      e = subs(g, p('pp'), p('-(r*qp/q)**2*Bz**2/(8*m0*r)'))
      call same('suydam_gradient', e, '1/4')
      ! First ballooning limit alpha = -q^2 R b' = c s in the s-alpha model for q = 1 up to x1 = qa^(-1/2),
      ! q = x^2 qa outside. <b> = -int x^2 b' dx, z = x1, 1/qa = z^2, b' in x = r/a, A = R/a.
      e = p('c*2/(A*(x**2/z**2)**2)')
      g = p('-2*c*z**4/(A*x)')
      call check_identity(suite, eng, 'ballooning_beta antiderivative', diff(g, x) - x**2*e)
      f = subs(g, x, p('1')) - subs(g, x, p('z'))
      call same('ballooning_beta', f, '2*c*z**3*(1-z)/A')
      ! Largest beta A qa at qa = 4: with 1/(A qa) = I/(5 a B) beta_N = 100 f A qa/5.
      g = p('2*c*z**3*(1-z)/z**2*100/5')
      call check_identity(suite, eng, 'ballooning_beta maximum at qa = 4', subs(diff(g, p('z')), p('z'), p('1/2')))
      call same('ballooning_beta normalised', subs(subs(g, p('z'), p('1/2')), p('c'), p('3/5')), '6')
   end subroutine
   subroutine closures()
      type(expr_t) :: wp, ideal, cgl, d, xx, det
      ! Validity numbers of Freidberg: X = sqrt(mi/me) v tau_i/a, Y = rho_i/a. The third, Y^2/X, follows from both.
      call same('mhd_resistive_parameter', p('(23*10**7)**2*be/(n*a**2)/(92*10**22*T**2/(a*n))'), &
                '529/9200000000*be/(a*T**2)')
      ! Compressible energy for div xi = 0 vanishes, both closures then agree:
      ! dp/dt = -gam p D and the collisionless B.grad T = 0 differ only by terms in D = div v.
      ! d/dt(p rho^-gam) = 0 with drho/dt = -rho D.
      e = p('-gam*pr*D')
      f = p('pr')*diff(p('log(pr)'), p('pr'))*e + p('gam*pr*D')
      call check_identity(suite, eng, 'incompressible_closure adiabatic law', f)
      call check_identity(suite, eng, 'incompressible_closure no pressure change without compression', subs(e, p('D'), p('0')))
      ! CGL: p_perp ~ rho B, p_par ~ rho^3/B^2, dB/dt = B(b.grad v.b - D). With K = b.(b.grad)v:
      ! dp_perp/dt = p(K - 2 D), dp_par/dt = -p(2 K + D). Mean pressure (2 p_perp + p_par)/3 changes by -5/3 p D.
      e = p('pr*((K-D)-D)'); f = p('pr*(-3*D-2*(K-D))')
      call same('cgl_mean_pressure', (num(arena, 2)*e + f)/num(arena, 3), '-5/3*pr*D')
      ! Interchange m = 0 of a Z pinch. X = xi_r/r, D = div xi, force balance p' = -B/(m0 r) (r B)',
      ! perturbed field Q = B(-D + 2X + X r m0 p'/B^2), current j = -p'/B,
      ! dW density = Q^2/(2 m0) + (-xi.(j x Q) + (xi.grad p) div xi)/2, (j x Q)_r = p' Q/B.
      xx = p('X'); d = p('D')
      f = p('B*(-D+2*X+X*r*m0*pp/B**2)')
      wp = f**2/p('2*m0') + (p('0') - p('X*r*pp')*f/p('B') + p('X*r*pp*D'))/num(arena, 2)
      wp = subs(wp, p('pp'), p('P*pr/r'))
      call same('zpinch perpendicular energy', wp, 'B**2/(2*m0)*(D-2*X)**2+P*pr*X**2')
      ! Ideal compression 5/6 p D^2. Double adiabatic, equal to the kinetic result for closed lines:
      ! additional p/6 (D + 3 xi.kappa)^2 with xi.kappa = -X.
      ideal = wp + p('5/6*pr*D**2')
      cgl = ideal + p('pr/6*(D-3*X)**2')
      call check_identity(suite, eng, 'closure ordering, difference is a square', cgl - ideal - p('pr/6*(D-3*X)**2'))
      ! Marginal: determinant of the quadratic form in (D, X) vanishes. be = 2 m0 p/B^2.
      det = diff(diff(ideal, d), d)*diff(diff(ideal, xx), xx) - diff(diff(ideal, d), xx)**2
      det = subs(subs(det, p('P'), p('-20/(6+5*be)')), p('be'), p('2*m0*pr/B**2'))
      call check_identity(suite, eng, 'zpinch_ideal', det)
      det = diff(diff(cgl, d), d)*diff(diff(cgl, xx), xx) - diff(diff(cgl, d), xx)**2
      det = subs(subs(det, p('P'), p('-(14+5*be)/(4*(1+be))')), p('be'), p('2*m0*pr/B**2'))
      call check_identity(suite, eng, 'zpinch_kinetic', det)
      ! Static equilibrium of Vlasov ions f(m v^2/2 + e phi) and massless electrons: sum of the forces is j x B = grad p.
      ! E = -phi', ions: pi' = -n e phi', electrons: pe' = n e phi' - j B. Sum: (pi + pe)' = -j B, phi drops out.
      call same('kinetic_equilibrium', p('-n*q*phi1+(n*q*phi1-j*B)'), '-j*B')
   end subroutine
   subroutine resistive_modes()
      ! Inner layer of width d around k.B = k B' x. Induction with flux psi: g psi = eta/m0 psi Dp/d.
      ! Vorticity: inertia rho g u/d^2 against the field line force (k B' d)^2 u/eta of the current k B' d u/eta:
      ! d^4 = g h v with h = eta/m0, v = m0 rho/(k B')^2.
      ! g = h Dp/d gives g^5 = h^3 Dp^4/v.
      e = p('h*Dp/dl')**5*p('dl**4') - p('h**3*Dp**4/v')*p('(h*Dp/dl)*h*v')
      call check_identity(suite, eng, 'tearing_growth', e)
      ! In times: h = a^2/tR, B' k a = K B/L gives v = a^2 (tA/K)^2, Dp = Da/a.
      e = subs(subs(subs(p('h**3*Dp**4/v'), p('h'), p('a**2/tR')), p('v'), p('a**2*(tA/K)**2')), p('Dp'), p('Da/a'))
      call same('tearing_growth in times', e, 'Da**4*K**2/(tR**3*tA**2)')
      call same('tearing_growth with S', subs(e, p('tR'), p('S*tA')), 'Da**4*K**2/(S**3*tA**5)')
      ! Large Dp: Dp d = 1, so g = h/d^2 and d^4 = g h v: g^3 = h/v.
      e = p('h/dl**2')**3*p('dl**4') - p('h/v')*p('(h/dl**2)*h*v')
      call check_identity(suite, eng, 'internal_kink_growth', e)
      ! Viscous layer: rho nu/d^2 replaces rho g, d^6 = nu h v. g = h Dp/d: g^6 = h^5 Dp^6/(nu v).
      e = p('h*Dp/dl')**6 - subs(p('h**5*Dp**6/(nu*v)'), p('nu'), p('dl**6/(h*v)'))
      call check_identity(suite, eng, 'viscotearing_growth', e)
      ! Sweet-Parker: inflow u L = v d, outflow v = vA, Ohm u = h/d. So d^2 = h L/vA, time L/u with S = L vA/h.
      e = p('(L/(h/dl))**2')*p('vA**2/L**2') - subs(p('L*vA/h'), p('L'), p('dl**2*vA/h'))
      e = subs(e, p('L'), p('dl**2*vA/h'))
      call check_identity(suite, eng, 'kadomtsev_time', e)
      ! Resistive diffusion dB/dt = h B'' of the wave number k: rate h k^2.
      e = p('exp(-h*k**2*t)*cos(k*x)')
      call check_identity(suite, eng, 'resistive_time', diff(e, p('t')) - p('h')*diff(diff(e, x), x))
      ! Error field: viscous layer d^6 = nu h v, response Delta = w T with T = d/h.
      ! Magnetic torque b^2/(m0 w T) against viscous torque rho (w0-w)/tv: b^2 = C w (w0-w) T rho/tv.
      f = p('C*w*(w0-w)*T*rho/tv')
      call check_identity(suite, eng, 'error_field_threshold bifurcation at half rotation', &
                          subs(diff(f, p('w')), p('w'), p('w0/2')))
      ! T^6 = d^6/h^6 = nu v/h^5, nu = a^2/tv, v ~ rho/B^2, h ~ Te^(-3/2). (b/B)^12 = b^12/B^12 with y = Te^(1/2):
      g = subs(f, p('w'), p('w0/2'))**6/p('T**6')*p('a**2/tv*rho/Bf**2*(y**3)**5')/p('Bf**12')
      call same('error_field_threshold', g, 'C**6*a**2/4**6*w0**12*rho**7*y**15*tv**(-7)*Bf**(-14)')
      ! Neo-Alcator tv ~ n removes the density.
      call check_identity(suite, eng, 'error_field_threshold without density for tv ~ n', &
                          diff(subs(g, p('tv'), p('c0*rho')), p('rho')))
      ! Connor-Taylor, collisional quasi-neutral plasma with beta: b/B = F(n R^2, B R^(5/4)).
      ! A power law n^a B^c R^d is invariant under n -> n/l^8, B -> B/l^5, R -> l^4 R only for d = 2a + 5c/4.
      ! Exponent of l: -8 a - 5 c + 4 d.
      call check_identity(suite, eng, 'connor_taylor_size', at('-8*a-5*c+4*d', 'd', '2*a+5/4*c'))
   end subroutine
   subroutine islands()
      ! Field line near the resonance, per toroidal angle: x' = R b/B sin(m u), u' = -x d(1/q)/dr = s x/(q r).
      ! Invariant H = s x^2/(2 q r) + R b/(B m) cos(m u).
      h = p('s*x**2/(2*q*r)+R*b/(B*m)*cos(m*u)')
      call check_identity(suite, eng, 'island_width invariant', &
                          diff(h, x)*p('R*b/B*sin(m*u)') + diff(h, p('u'))*p('s*x/(q*r)'))
      ! Separatrix through x = 0, cos = 1. Half width at cos = -1.
      g = subs(subs(h, x, p('0')), p('u'), p('0')) - p('s*(w/2)**2/(2*q*r)+R*b/(B*m)*(-1)')
      call same('island_width', solve_linear(g, 'w', '16*q*r*R*b/(B*m*s)'), '0')
      ! Distance of the resonances m/n and (m+1)/n: dq = 1/n = q' dr, s = r q'/q. Overlap w/dr.
      e = subs(p('w/(1/(n*q1))'), p('q1'), p('s*q/r'))
      call same('chirikov_overlap', e, 'w*n*q*s/r')
      ! Shift of a resonance iota(r) = n/m: iota' dr + diota = 0, s = -r iota'/iota.
      e = subs(p('-di/ip'), p('ip'), p('-s*io/r'))
      call same('resonance_shift', e, 'r*di/(s*io)')
      ! Temperature flattened if parallel conduction wins: cl (kt w/Ls)^2 = cp/w^2.
      e = p('cl*(kt*w/Ls)**2*w**2')
      call same('flattening_width', subs(e, p('w'), p('sqrt(Ls/kt)*(cp/cl)**(1/4)')), 'cp')
      ! Rutherford: t dw/dt = Dp + b w/(w^2+wd^2). Drive largest at w = wd, then marginal b = -2 wd Dp.
      f = p('Dp+b*w/(w**2+wd**2)')
      call check_identity(suite, eng, 'ntm_marginal largest drive', subs(diff(f, p('w')), p('w'), p('wd')))
      call check_identity(suite, eng, 'ntm_marginal_beta', subs(subs(f, p('w'), p('wd')), p('b'), p('-2*wd*Dp')))
      ! Saturation for w >> wd: w = -b/Dp.
      call check_identity(suite, eng, 'ntm_saturated_width', subs(subs(f, p('wd'), p('0')), p('w'), p('-b/Dp')))
   end subroutine
   subroutine walls_and_disruptions()
      type(expr_t) :: c1, c2, out, in
      ! Thin resistive wall at b. Vacuum psi = c1 r^m + c2 r^-m between a and b, r^-m outside, z = (a/b)^m.
      ! Plasma edge: -(r psi'/psi) at a = L. Wall: jump of r psi' = G psi, G = growth times wall time.
      ! Amplitudes at b: c1 + c2 = 1, inside slope m (c1 - c2), outside -m.
      ! At a: r^m gives c1 z, r^-m gives c2/z.
      c1 = p('-G/(2*m)'); c2 = p('1')+p('G/(2*m)')
      out = p('-m'); in = p('m')*(c1 - c2)
      call check_identity(suite, eng, 'rwm_growth jump condition', out - in - p('G'))
      ! Without wall dW ~ m - L, with ideal wall (c1 = -c2) dWb ~ m (1+z^2)/(1-z^2) - L.
      f = p('-2*m/(1-z**2)*(m-L)/(m*(1+z**2)/(1-z**2)-L)')
      e = p('m')*(c2/p('z') - c1*p('z')) - p('L')*(c2/p('z') + c1*p('z'))
      call check_identity(suite, eng, 'rwm_growth', subs(e, p('G'), f))
      ! Amplification of a static outer field: psi = c1 r^m + c2 r^-m with source c1: c2/z m - c1 z m = L (c2/z + c1 z).
      ! Total field at a over source field: 1 + c2/(c1 z^2).
      e = p('1') + p('(m+L)/(m-L)')
      call same('resonant_amplification', e, '2*m/(m-L)')
      ! Decay of the current: L_i dI/dt = -R_p I, L_i = m0 R G, R_p = eta 2 pi R/(pi ka a^2).
      call same('current_quench_lr', p('m0*R*G/(eta*2*pi*R/(pi*ka*a**2))'), 'm0*ka*a**2*G/(2*eta)')
      ! Slowest decay of a cylinder, exp(-x1^2 D t/a^2), D = L_c v dB^2 with L_c = pi q R, v = c
      call same('runaway_loss_stochastic', p('1/(x1**2*(pi*q*R*c*dB**2)/a**2)'), 'a**2/(x1**2*pi*c*q*R*dB**2)')
      ! Drift orbit without magnetic moment: dP/dz = (G p/e) d(1/B)/dt with 1/B = (1 - b cos(m t - n z))/B0,
      ! t = io z, P = B0 r^2/2 the toroidal flux and G = B0 R. Amplitude dP = B0 r dr
      e = p('(B0*R)*pm/(e*B0)*m*b/(m*io-n)/(B0*r)')
      call same('runaway_orbit_shift', e, 'pm/(e*B0)*(R/r)*m*b/(m*io-n)')
      call same('runaway_orbit_shift axisymmetric', subs(subs(subs(e, p('b'), p('r/R')), p('m'), p('1')), p('n'), p('0')), &
         'pm/(e*B0*io)')
      ! m c^2 dg/dt = e E c, growth rate e E/(m c L s), s = sqrt(5 + Z)
      call same('runaway_energy', p('e*E*c/(e*E/(m*c*L*s))'), 'm*c**2*L*s')
      ! int E dt = chi/R for coil currents that decay to zero
      call same('runaway_coil_quench', p('e/(m*c*L*s)*(chi/R)'), 'e*chi/(m*c*R*L*s)')
   end subroutine
   function p(text) result(e)
      character(*), intent(in) :: text
      type(expr_t) :: e
      character(:), allocatable :: message
      logical :: good
      e = parse_expr(arena, text, good, message)
      if (.not. good) then
         print *, text, message
         error stop 1
      end if
   end function
   function at(text, name, value) result(e)
      character(*), intent(in) :: text, name, value
      type(expr_t) :: e
      e = subs(p(text), p(name), p(value))
   end function
   function integral(f, lo, hi) result(v)
      type(expr_t), intent(in) :: f
      character(*), intent(in) :: lo, hi
      type(expr_t) :: v
      character(:), allocatable :: why
      logical :: ok
      call definite_integral(arena, f, x, p(lo), p(hi), v, ok, why)
      if (.not. ok) then
         print *, why
         error stop 2
      end if
   end function
   function solve_linear(g, name, square) result(v)
      ! Inserts name**2 = square into g, which depends on name only by its square.
      type(expr_t), intent(in) :: g
      character(*), intent(in) :: name, square
      type(expr_t) :: v
      v = subs(g, p(name), p('sqrt('//square//')'))
   end function
   subroutine same(label, e, text)
      character(*), intent(in) :: label, text
      type(expr_t), intent(in) :: e
      call check_identity(suite, eng, label, e - p(text))
   end subroutine
end program
