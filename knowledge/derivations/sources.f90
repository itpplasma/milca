! Derivations of the relations in ../sources.nml, proved with FortSym.
! Every check subtracts the claimed scaling from the result of the starting equations stated above it.
program sources_derivations
   use fortsym_arena, only: arena_t
   use fortsym_expr, only: expr_t, sym, operator(+), operator(-), operator(*), operator(/), operator(**)
   use fortsym_parse, only: parse_expr
   use fortsym_diff, only: diff
   use fortsym_subs, only: subs
   use fortsym_engine_native, only: native_engine_t, make_native_engine
   use fortsym_check, only: suite_t, suite_begin, check_identity, suite_end
   implicit none
   type(arena_t), target :: arena
   type(native_engine_t) :: eng
   type(suite_t) :: suite
   type(expr_t) :: a, b, x
   call arena%init()
   eng = make_native_engine(arena)
   call suite_begin(suite, 'sources')

   ! Debye length. Poisson equation with the linear Boltzmann response: eps0 (phi'' + 2 phi'/r) = n e^2 phi/T.
   ! phi = exp(-r/L)/r solves it for the claimed L^2 = eps0 T/(n e^2), here solved for T
   x = sym(arena, 'r')
   a = p('exp(-r/L)/r')
   call check_identity(suite, eng, 'src_debye_length', &
                       p('eps0')*(diff(diff(a, x), x) + p('2/r')*diff(a, x)) - p('n*e**2/(L**2*n*e**2/eps0)')*a)

   ! Plasma frequency. Slab of electrons shifted by u: field n e u/eps0, m u'' = -e field. Claim omega^2 = n e^2/(eps0 m)
   x = sym(arena, 't')
   a = p('cos(w*t)')
   call check_identity(suite, eng, 'src_electron_plasma_frequency', &
                       p('n*e**2/(eps0*w**2)')*diff(diff(a, x), x) + p('n*e**2/eps0')*a)

   ! Cyclotron frequency. m dvx/dt = -e vy B, m dvy/dt = e vx B with vx = cos(w t), vy = sin(w t). Claim w = e B/m
   call check_identity(suite, eng, 'src_electron_cyclotron_freq x', p('m')*diff(p('cos(e*B/m*t)'), x) + p('e*B*sin(e*B/m*t)'))
   call check_identity(suite, eng, 'src_electron_cyclotron_freq y', p('m')*diff(p('sin(e*B/m*t)'), x) - p('e*B*cos(e*B/m*t)'))

   ! Dilution. The charges f + 2 h + Z c of fuel, helium and impurity add up to 1. With the effective charge
   ! Y = f + 4 h + Z^2 c the impurity content is c = (Y - 1 - 2 h)/(Z (Z - 1))
   a = p('1-2*h-Z*c')
   b = a + p('4*h+Z**2*c')
   call check_identity(suite, eng, 'src_fuel_fraction', (b - p('1+2*h'))/p('Z*(Z-1)') - p('c'))

   ! Profile factor. p = p0 (1 - x)^(P-1) with x = rho^2. Means are integrals over x from 0 to 1: 1/P and 1/(2 P - 1)
   x = sym(arena, 'x')
   call check_identity(suite, eng, 'src_profile_factor mean', diff(p('-(1-x)**P/P'), x) - p('(1-x)**(P-1)'))
   call check_identity(suite, eng, 'src_profile_factor mean square', &
                       diff(p('-(1-x)**(2*P-1)/(2*P-1)'), x) - p('(1-x)**(2*P-2)'))
   call check_identity(suite, eng, 'src_profile_factor ratio', p('(1/(2*P-1))/(1/P)**2') - p('P**2/(2*P-1)'))

   ! Alpha energy. Equal and opposite momenta: v_n = m_a v_a/m_n, E = m_a v_a^2/2 + m_n v_n^2/2
   a = p('ma*v**2/2')
   call check_identity(suite, eng, 'src_alpha_energy', a/(a + p('mn*(ma*v/mn)**2/2')) - p('mn/(mn+ma)'))

   ! Fusion power. Rate (f n/2)^2 s T^2 E V with p = 2 n T and <p^2> = F p^2
   a = p('(f*(q/(2*T))/2)**2*s*T**2*E*V*F')
   call check_identity(suite, eng, 'src_fusion_power_pressure', a - p('s*E*f**2*F*q**2*V/16'))
   ! The same with p = beta B^2/(2 mu0)
   a = p('(f*(b*B**2/(2*mu0)/(2*T))/2)**2*s*T**2*E*V*F')
   call check_identity(suite, eng, 'src_fusion_power_beta', a - p('s*E*f**2*F*b**2*B**4*V/(64*mu0**2)'))

   ! Triple product X = n T tau. Balance 3 n T/tau = (f n/2)^2 s T^2 Ea (1 + 5/Q), ignition for 1/Q = 0
   call check_identity(suite, eng, 'src_ignition_triple_product', &
                       p('3*n*T*n*T/(12/(s*Ea*f**2))') - p('(f*n/2)**2*s*T**2*Ea'))
   call check_identity(suite, eng, 'src_triple_product_gain balance', &
                       p('3*n*T*n*T/(12/(s*Ea*f**2*(1+5/Q)))') - p('(f*n/2)**2*s*T**2*Ea*(1+5/Q)'))
   ! Local exponent of Q/(Q + 5) is 5/(Q + 5), that is 1/3 at Q = 10
   a = p('Q/(Q+5)')
   call check_identity(suite, eng, 'src_triple_product_gain exponent', p('Q')*diff(a, sym(arena, 'Q'))/a - p('5/(Q+5)'))

   ! Alpha share. Alpha power is a fifth of the fusion power Q Pe
   call check_identity(suite, eng, 'src_alpha_power_fraction', p('(Q*Pe/5)/(Q*Pe/5+Pe)') - p('Q/(Q+5)'))

   ! Burn stability. dy/dt = (h y^g + 1 - h - y^L)/tau for y = W/W0, alpha power ~ T^g, loss ~ W^L.
   ! Growth rate times tau is the derivative of the right side at y = 1
   a = diff(p('h*y**g+1-h-y**L'), sym(arena, 'y'))
   call check_identity(suite, eng, 'src_burn_stability derivative', a - p('g*h*y**g/y-L*y**L/y'))
   call check_identity(suite, eng, 'src_burn_stability at y = 1', p('g*h*1**g/1-L*1**L/1') - p('g*h-L'))

   ! Slowing down dv/dt = -(v^3 + c^3)/(v^2 tau), source S per volume at v0. Steady distribution N(v) = S tau v^2/(v^3 + c^3)
   x = sym(arena, 'v')
   call check_identity(suite, eng, 'src_alpha_pressure continuity', &
                       diff(p('S*tau*v**2/(v**3+c**3)*(v**3+c**3)/(v**2*tau)'), x) - p('0'))
   ! Pressure int m v^2/3 N dv without ion drag (c = 0): antiderivative S tau m v^2/6, at v0 with E = m v0^2/2
   call check_identity(suite, eng, 'src_alpha_pressure integral', diff(p('S*tau*m*v**2/6'), x) - p('m*v**2/3*S*tau/v'))
   call check_identity(suite, eng, 'src_alpha_pressure limit', p('S*tau*m*v0**2/6') - p('S*(m*v0**2/2)*tau/3'))
   ! Ratio to the thermal pressure 2 n T: source f^2 n^2 s T^2/4, tau = k T^(3/2)/n, T = u^2. The density cancels
   call check_identity(suite, eng, 'src_alpha_pressure_ratio', &
                       p('f**2*n**2*s*u**4/4*E*(k*u**3/n)/3/(2*n*u**2)') - p('s*E*k/24*f**2*u**5'))

   ! Toroidal gap: parallel wave numbers (n - m/q)/R and (n - (m + 1)/q)/R of opposite sign, q = (m + 1/2)/n
   a = p('(n-m/q)/R+(n-(m+1)/q)/R')
   call check_identity(suite, eng, 'src_tae_frequency crossing', a - p('2/(q*R)*(n*q-(m+1/2))'))
   call check_identity(suite, eng, 'src_tae_frequency', p('((m+1/2)/q-m/q)/R*vA/(2*pi)') - p('vA/(4*pi*q*R)'))

   ! Beam attenuation dI/dl = -n sigma I with the thickness t = n sigma l. In ln t, ln I = -t has the slope -t and half
   ! of the second derivative -t/2: -3 and -1.5 at t = 3
   a = p('exp(-n*sig*l)')
   call check_identity(suite, eng, 'src_shine_through attenuation', diff(a, sym(arena, 'l')) + p('n*sig')*a)
   a = p('t')*diff(p('exp(-t)'), sym(arena, 't'))/p('exp(-t)')
   call check_identity(suite, eng, 'src_shine_through exponent', a + p('t'))
   call check_identity(suite, eng, 'src_shine_through curvature', p('t')*diff(a, sym(arena, 't'))/2 + p('t/2'))

   ! Beam torque. Atoms per time P/E, momentum m v, arm Rt, E = m v^2/2. Claim (sqrt(2) P Rt sqrt(m/E))^2
   call check_identity(suite, eng, 'src_beam_torque', p('(P/(m*v**2/2)*m*v*Rt)**2') - p('2*P**2*Rt**2*m/(m*v**2/2)'))

   ! Cutoffs. Ordinary mode wp^2 = w^2, extraordinary mode w^2 - w wc - wp^2 = 0 (right-hand cutoff),
   ! wp^2 = n e^2/(eps0 m), wc = e B/m, w = h wc. Claims n = eps0 B^2/m times 1, 2 and 4
   call check_identity(suite, eng, 'src_cutoff_o1', p('(eps0*B**2/m)*e**2/(eps0*m)') - p('(e*B/m)**2'))
   call check_identity(suite, eng, 'src_cutoff_x2', &
                       p('(2*e*B/m)**2-(2*e*B/m)*(e*B/m)') - p('(2*eps0*B**2/m)*e**2/(eps0*m)'))
   call check_identity(suite, eng, 'src_cutoff_o2', p('(4*eps0*B**2/m)*e**2/(eps0*m)') - p('(2*e*B/m)**2'))

   ! Optical depth across the field. tau = k/N int dx e*.eps_a.e with eps_a = pi mu X <|Pi|^2 delta(gamma - n Y)>,
   ! mu = m c^2/T, and n Y = 1 + x/R gives the factor R. Low density: N = 1, X2 and O2 at Y = 1/2, O1 at Y = 1.
   ! X2: Pi = u J_2'(2 u) = u^2/2. O2: Pi = w J_2(2 u) = w u^2/2. O1: Pi = w J_1(u) = w u/2, u across and w along B.
   ! <w^2> = 1/mu, <u^2> = 2/mu, <u^4> = 8/mu^2 from the integral of mu u^(k+1) exp(-mu u^2/2)
   x = sym(arena, 'u')
   call check_identity(suite, eng, 'src_optical_depth_x2 moment', &
                       diff(p('-(u**4+4*u**2/mu+8/mu**2)*exp(-mu*u**2/2)'), x) - p('mu*u**5*exp(-mu*u**2/2)'))
   ! k = 2 wc/c, X = wp^2/(4 wc^2). Claim pi wp^2/wc^2 T/(m c^2) wc R/c, times T/(m c^2) for O2, half of it for O1
   call check_identity(suite, eng, 'src_optical_depth_x2', &
                       p('(2*wc/c)*R*pi*mu*(wp**2/(4*wc**2))*(8/mu**2)/4') - p('pi*wp**2/wc**2/mu*wc*R/c'))
   call check_identity(suite, eng, 'src_optical_depth_o2', &
                       p('(2*wc/c)*R*pi*mu*(wp**2/(4*wc**2))*(1/mu)*(8/mu**2)/4') - p('pi*wp**2/wc**2/mu**2*wc*R/c'))
   call check_identity(suite, eng, 'src_optical_depth_x2 half for O1', &
                       p('(wc/c)*R*pi*mu*(wp**2/wc**2)*(1/mu)*(2/mu)/4') - p('pi*wp**2/wc**2/mu*wc*R/c/2'))
   ! Claim in units: n T R/B times pi e/(eps0 c m c^2)
   call check_identity(suite, eng, 'src_optical_depth_x2 units', &
                       p('pi*(n*e**2/(eps0*m))/(e*B/m)**2*(T/(m*c**2))*(e*B/m)*R/c') - p('pi*e/(eps0*c)*n*T*R/(B*m*c**2)'))

   ! Ring of length 2 pi R and section pi a^2 kappa
   call check_identity(suite, eng, 'src_plasma_resistance', p('eta*(2*pi*R)/(pi*a**2*kap)') - p('2*eta*R/(kap*a**2)'))

   ! Toroidal field without current in the bore: d(r B)/dr = 0, enclosed current from Ampere's law 2 pi r B = mu0 NI
   a = p('B0*R0/r')
   call check_identity(suite, eng, 'src_coil_current no current in the bore', diff(p('r')*a, sym(arena, 'r')) - p('0'))
   call check_identity(suite, eng, 'src_coil_current', p('2*pi*r/mu0')*a - p('2*pi*R0*B0/mu0'))
   ! Local exponents of B0 R/(R - a - D): 1 - R/(R - a - D) for R, a/(R - a - D) for a
   a = p('B0*R/(R-a-D)')
   call check_identity(suite, eng, 'src_coil_peak_field exponent of R', p('R')*diff(a, sym(arena, 'R'))/a - p('-(a+D)/(R-a-D)'))
   call check_identity(suite, eng, 'src_coil_peak_field exponent of a', p('a')*diff(a, sym(arena, 'a'))/a - p('a/(R-a-D)'))

   ! Vacuum field in a cylinder: phi = r^m cos(m th) solves the Laplace equation, the field falls as r^(m-1)
   a = p('r**m*cos(m*th)')
   x = sym(arena, 'r')
   call check_identity(suite, eng, 'src_coil_harmonic_decay Laplace', &
                       diff(diff(a, x), x) + diff(a, x)/p('r') + diff(diff(a, sym(arena, 'th')), sym(arena, 'th'))/p('r**2'))
   a = diff(p('r**6'), x)
   call check_identity(suite, eng, 'src_coil_harmonic_decay field m = 6', a - p('6*r**5'))

   ! Stellarator size. n T tau, T, P and P_fus ~ n^2 T^2 R^3 fixed: n ~ R^(-3/2), and n tau is constant with ISS04,
   ! tau ~ a^2.28 R^0.64 n^0.54 B^0.84 P^-0.61, a ~ R. The sum of the exponents of B vanishes for R ~ B^x, x = -84/61
   call check_identity(suite, eng, 'src_reactor_radius_field', &
                       p('(-3/2*(1+54/100)+228/100+64/100)*(-84/61)+84/100') - p('0'))

   ! Burn-up: reactions n^2 s/4 over the tritium leaving the core n/(2 tau), times the fuelling efficiency
   call check_identity(suite, eng, 'src_tritium_burnup', p('n**2*s/4/(n/(2*tau))*eta') - p('n*s*tau*eta/2'))

   ! Alpha gradient. Flat density, T = T0 (1-u) with u = (r/a)^2, beta_alpha ~ p T^(5/2) ~ T^(7/2). The gradient
   ! g = -r d/dr = -2 u d/du has its maximum at u = 2/7 with 2 (5/7)^(5/2) = 0.862
   x = sym(arena, 'u')
   a = p('-2*u')*diff(p('(1-u)**(7/2)'), x)
   call check_identity(suite, eng, 'src_alpha_gradient slope', diff(a, x) - p('7*(1-u)**(3/2)*(1-7*u/2)'))
   call check_identity(suite, eng, 'src_alpha_gradient value', subs(a, x, p('2/7')) - p('2*(5/7)**(5/2)'))

   ! Saturation. A trapped fast ion in a wave of amplitude A obeys y'' = -K A y. It oscillates with c g, g the growth
   ! rate, if A = (c g)^2/K, so the amplitude is quadratic in g
   x = sym(arena, 't')
   a = p('cos(c*g*t)')
   call check_identity(suite, eng, 'src_mode_amplitude_trapping', diff(diff(a, x), x) + p('K*(c*g)**2/K')*a)

   ! Avalanche curve E = C p/ln(D p L) with y = ln(D p L), p = exp(y)/(D L). Minimum at y = 1: E = C exp(1)/(D L)
   x = sym(arena, 'y')
   a = p('C*exp(y)/(D*L*y)')
   call check_identity(suite, eng, 'src_breakdown_field_minimum slope', diff(a, x) - p('C*exp(y)*(y-1)/(D*L*y**2)'))
   call check_identity(suite, eng, 'src_breakdown_field_minimum value', subs(a, x, p('1')) - p('C*exp(1)/(D*L)'))

   call suite_end(suite, '')
contains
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
end program
