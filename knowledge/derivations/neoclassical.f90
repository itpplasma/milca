! Derivations of the relations in ../neoclassical.nml, proved with FortSym.
! Every check subtracts the claimed scaling from the result of the starting equations stated above it.
program neoclassical_derivations
   use fortsym_arena, only: arena_t
   use fortsym_expr, only: expr_t, sym, operator(+), operator(-), operator(*), operator(/), operator(**)
   use fortsym_parse, only: parse_expr
   use fortsym_diff, only: diff
   use fortsym_engine_native, only: native_engine_t, make_native_engine
   use fortsym_check, only: suite_t, suite_begin, check_identity, suite_end
   implicit none
   type(arena_t), target :: arena
   type(native_engine_t) :: eng
   type(suite_t) :: suite
   type(expr_t) :: a, b, c, d, w, x
   call arena%init()
   eng = make_native_engine(arena)
   call suite_begin(suite, 'neoclassical')

   ! Electron collision time. Friction of a slowly shifted Maxwellian on ions at rest:
   ! 1/tau = m/(3 T) int v^2 nu(v) f d^3v, nu(v) = Z n e^4 L/(4 pi eps0^2 m^2 v^3), f = exp(-v^2/w^2)/(pi^(3/2) w^3), w^2 = 2 T/m
   x = sym(arena, 'v')
   call check_identity(suite, eng, 'nc_electron_collision_time integral', &
                       diff(p('-w**2/2*exp(-v**2/w**2)'), x) - p('v**2*exp(-v**2/w**2)/v**3*v**2'))
   ! the integral from 0 to infinity is w^2/2. Squares avoid the root of the mass
   a = p('(2/(3*w**2)*4*pi*Z*n*e**4*L/(4*pi*eps0**2*m**2)*w**2/2/w**3)**2/pi**3')
   b = p('9*8*pi**3*eps0**4*m*(m*w**2/2)**3/(n*Z*e**4*L)**2')
   call check_identity(suite, eng, 'nc_electron_collision_time coefficient 3 (2 pi)^(3/2)', a*b - p('1'))

   ! Bounce motion of deeply trapped particles. m dv/dt = -mu dB/dl, dtheta/dt = v/(q R), B = B0 (1 - eps cos theta),
   ! mu = m v0^2/(2 B0). Small angle: theta'' = -force theta with theta = cos(omega t)
   a = p('m*v0**2/(2*B0)')*diff(p('B0*(1-eps*cos(th))'), sym(arena, 'th'))/p('q*R*q*R*m*sin(th)')
   call check_identity(suite, eng, 'nc_bounce_frequency restoring force', a - p('eps/2*v0**2/(q*R)**2'))
   w = p('cos(s*v0/(q*R)*t)')
   call check_identity(suite, eng, 'nc_bounce_frequency frequency', &
                       diff(diff(w, sym(arena, 't')), sym(arena, 't')) + p('s**2*v0**2/(q*R)**2')*w)

   ! Local trapped fraction at the field minimum: f^2 = 1 - Bmin/Bmax with B = B0/(1 + eps cos theta)
   a = p('1-(1/(1+eps))/(1/(1-eps))')
   call check_identity(suite, eng, 'nc_trapped_fraction_outboard', a - p('2*eps/(1+eps)'))

   ! Banana width. Canonical momentum: m v R = e dpsi = e R Bp w, barely trapped: v^2 = 2 eps vt^2, Bp = eps B/q, rho = m vt/(e B)
   a = p('(m/(e*(eps*B/q)))**2*2*eps*vt**2')
   call check_identity(suite, eng, 'nc_banana_width', a - p('2*(q*m*vt/(e*B))**2/eps'))
   ! The same in a quasisymmetric field: psi_p replaced by the helical flux, q by 1/(iota - N)
   a = p('(m/(e*(eps*B*(iota-N))))**2*2*eps*vt**2')
   call check_identity(suite, eng, 'nc_banana_width_qs', a - p('2*(m*vt/(e*B*(iota-N)))**2/eps'))
   ! Potato width: the banana estimate q rho/sqrt(r/R) at r = w gives w^2 = (q rho)^2 R/w. Claim w = (q rho)^(2/3) R^(1/3)
   a = p('(u**2*k)**2*(u**2*k)/k**3')
   call check_identity(suite, eng, 'nc_potato_width', a - p('(u**3)**2'))

   ! Random walk in the banana regime: trapped fraction s = sqrt(eps), effective collisions nu/eps, step q rho/s
   call check_identity(suite, eng, 'nc_chi_i_banana', p('s*nu/s**2*(q*rho/s)**2') - p('q**2*rho**2*nu/s**3'))

   ! Moments over energy. L_ij = 2/sqrt(pi) int K^(1/2) exp(-K) D(K) K^(i+j-2) dK. For D ~ K^(a-3/2) the integrals are
   ! G(a), a G(a), a (a+1) G(a) by partial integration, so L22 - L12^2/L11 = a G(a) and L12/L11 - 3/2 = a - 3/2
   x = sym(arena, 'K')
   call check_identity(suite, eng, 'nc_moments partial integration', &
                       diff(p('-K**a*exp(-K)'), x) - (p('K**a*exp(-K)') - p('a*K**(a-1)*exp(-K)')))
   call check_identity(suite, eng, 'nc_moments heat flux at zero particle flux', &
                       p('a*(a+1)*G-(a*G)**2/G') - p('a*G'))
   ! Plateau: D = pi/4 vd^2 q R/v with vd = m v^2/(2 e B R), so D ~ K^(3/2), a = 3, G = 2, chi = 12/sqrt(pi) D(vt)
   a = p('12*pi/4*(m*vt**2/(2*e*B*R))**2*q*R/vt')
   call check_identity(suite, eng, 'nc_chi_i_plateau', a - p('3*pi/4*q*(m*vt/(e*B))**2*vt/R'))
   ! 1/nu: D = 4/(9 pi) (2 eps)^(3/2) vd^2/nu, nu ~ K^(-3/2), D ~ K^(7/2), a = 5, G = 24, chi = 240/sqrt(pi) D(vt)
   ! nu(vt) = 3 sqrt(pi)/4 (1 + h)/tau with h the part of like-particle collisions
   a = p('240*4/(9*pi)*(m*vt**2/(2*e*B*R))**2*tau/(3*pi/4*(1+h))')
   call check_identity(suite, eng, 'nc_chi_e_1nu', a - p('1280/(9*pi**2*(1+h))*(m*vt**2/2)**2*tau/(e*B*R)**2'))
   ! Temperature exponents of vd^2/nu and of vd^2 nu^(1/2), with vd ~ T and nu ~ T^(-3/2)
   x = sym(arena, 'T')
   call check_identity(suite, eng, 'nc_chi_e_1nu temperature exponent', &
                       x*diff(p('T**2/T**(-3/2)'), x)/p('T**2/T**(-3/2)') - p('7/2'))
   call check_identity(suite, eng, 'nc_chi_i_sqrtnu', &
                       x*diff(p('T**2*(T**(-3/2))**(1/2)'), x)/p('T**2*(T**(-3/2))**(1/2)') - p('5/4'))
   ! Field for zero particle flux: n'/n - e E/T + (a - 3/2) T'/T = 0, a - 1 the exponent of K^(1/2) D(K)
   x = sym(arena, 'K')
   d = p('K**(1/2)*K**2/K**(-3/2)')
   call check_identity(suite, eng, 'nc_er_1nu', x*diff(d, x)/d + p('1-3/2') - p('7/2'))
   d = p('K**(1/2)*K**2*(K**(-3/2))**(1/2)')
   call check_identity(suite, eng, 'nc_er_sqrtnu', x*diff(d, x)/d + p('1-3/2') - p('5/4'))

   ! Pfirsch-Schlueter heat flux, B ~ 1/(1 + eps cos), C = 5/2 n T T'/(e B). Parallel flux qp = -2 q C cos(th) from
   ! (qp eps/q + 2 eps C cos)' = 0. Temperature: qp = kap/(q R) dT1/dth, T1 = -2 q^2 R C sin(th)/kap.
   ! Radial flux: average of 5/2 n T/(e B r) (1 + 2 eps cos) dT1/dth
   x = sym(arena, 'th')
   c = p('5/2*n*T*g/(e*B)')
   call check_identity(suite, eng, 'nc_chi_i_ps divergence', &
                       diff(p('-2*q*cos(th)*eps/q+2*eps*cos(th)'), x)*c)
   d = diff(p('-2*q**2*R*sin(th)/kap'), x)*c*p('5/2*n*T/(e*B*r)*(1+2*r/R*cos(th))')
   a = p('-5*q**2*n*T/(e*B*kap)')*c*p('R/r*sin(th)+th+sin(2*th)/2')
   call check_identity(suite, eng, 'nc_chi_i_ps flux average', diff(a, x) - d + p('0'))
   ! Over one turn the average is -5 q^2 n T C/(e B kap). With kap = 39/10 n T tau/m and rho^2 = 2 m T/(e B)^2:
   a = p('5*q**2*n*T/(e*B)*5/2*n*T/(e*B)/(39/10*n*T*tau/m)/n')
   call check_identity(suite, eng, 'nc_chi_i_ps coefficient', a - p('125/78*q**2*(2*m*T/(e*B)**2)/tau'))

   ! Pfirsch-Schlueter particle flux with C = p'/B: parallel current j = -2 q C cos(th) as above, Ohm's law
   ! -dphi/dth/(q R) = eta j, flux n/(B r) (1 + 2 eps cos) dphi/dth averaged, p' = 2 T n'
   d = p('2*q**2*R*eta*(2*T*g/B)*sin(th)')
   call check_identity(suite, eng, 'nc_d_ps potential', diff(d, x)/p('q*R') - p('eta*2*q*(2*T*g/B)*cos(th)'))
   a = p('2*q**2*eta*n*2*T*g/B**2')*p('R/r*sin(th)+th+sin(2*th)/2')
   call check_identity(suite, eng, 'nc_d_ps flux average', diff(a, x) - p('n/(B*r)*(1+2*r/R*cos(th))')*diff(d, x))
   ! Braginskii: friction force F = 51/100 m n u/tau + 71/100 n t, heat flow 71/100 n T u - 316/100 n T tau/m t, t = dT/dl.
   ! The heat cannot leave the flux tube, so the heat flow vanishes and t = 71/316 m u/tau. eta = F/(n e)/(n e u)
   d = p('71/316*m*u/tau')
   call check_identity(suite, eng, 'nc_d_ps heat flow', p('71/100*n*T*u') - p('316/100*n*T*tau/m')*d)
   c = (p('51/100*m*n*u/tau') + p('71/100*n')*d)/p('n*e*n*e*u')
   ! The average is 2 q^2 eta n p'/B^2. With rho^2 = 2 m T/(e B)^2:
   a = p('2*q**2*n*2*T/B**2')*c
   call check_identity(suite, eng, 'nc_d_ps coefficient', a - p('21157/15800*q**2*(2*m*T/(e*B)**2)/tau'))

   ! Drift of a trapped particle across the surface before the poloidal rotation reverses it: w = vd/omega_E,
   ! vd = T/(e B R), omega_E = E/(r B), r = eps R
   call check_identity(suite, eng, 'nc_helical_excursion', p('T/(e*B*R)/(E/(eps*R*B))') - p('eps*T/(e*E)'))

   ! Torque of a small field delta with toroidal number n, trapped fraction s = sqrt(eps):
   ! radial drift u = n delta T/(e R Bp), flux of the electric force Gamma = D N e Er/T, Er = Om R Bp, torque = e R Bp Gamma
   ! 1/nu: D = s u^2 eps/nu
   b = p('(n*del*T/(e*R*Bp))**2')
   d = p('e*R*Bp*N*e*Om*R*Bp/T')
   call check_identity(suite, eng, 'nc_ntv_1nu', p('s*s**2/nu')*b*d - p('s**3*N*T/nu*(n*del)**2*Om'))
   ! superbanana plateau: D = s u^2/(n wd) with the precession frequency wd
   call check_identity(suite, eng, 'nc_ntv_sbp', p('s/(n*wd)')*b*d - p('s*N*T*n*del**2*Om/wd'))
   ! sqrt(nu): only a layer of relative width y, y^2 = nu/(eps n wE), contributes, D = s y u^2/(n wE)
   call check_identity(suite, eng, 'nc_ntv_sqrtnu', (p('s/(n*wE)')*b*d)**2*p('nu/(s**2*n*wE)') &
                       - p('(N*T*del**2*Om)**2*n*nu/wE**3'))
   ! Field at the displaced surface: B ~ 1/R, delta = |xi dB/dR|/B
   x = sym(arena, 'R')
   call check_identity(suite, eng, 'nc_displacement_field', p('-xi')*diff(p('B0*R0/R'), x)/p('B0*R0/R') - p('xi/R'))
   ! Offset: E for zero ion flux in the 1/nu regime in the force balance 0 = e n (E + vpol B - vtor Bp) - p',
   ! vpol = kp T'/(e B). Claim vtor = (5/2 + kp) T'/(e Bp)
   a = p('T*(np/n+7/2*Tp/T)/e+kp*Tp/(e*B)*B-(np*T+n*Tp)/(e*n)')/p('Bp')
   call check_identity(suite, eng, 'nc_offset_rotation', a - p('(5/2+kp)*Tp/(e*Bp)'))

   ! Rotation: dL/dt = T - L/tau is solved by L = T tau (1 - exp(-t/tau)), steady state Om = T tau/I
   x = sym(arena, 't')
   w = p('Tq*tau*(1-exp(-t/tau))')
   call check_identity(suite, eng, 'nc_rotation_balance', diff(w, x) - p('Tq') + w/p('tau'))

   ! Toroidal precession of deeply trapped particles: drift vd = m v^2/(2 e B R) turns the poloidal position by
   ! vd/(eps R), a field line passed at this rate advances by q in the toroidal angle, T = m v^2/2
   call check_identity(suite, eng, 'nc_precession_frequency', &
                       p('q*(m*v**2/(2*e*B*R))/(eps*R)') - p('q*(m*v**2/2)/(e*B*eps*R**2)'))

   ! Bootstrap fraction: j = c s p/(Bp r), Bp = mu0 I/(2 pi r), betap = 2 mu0 p/Bp^2, current j pi r^2.
   a = p('c*s*pr/(Bp*r)*pi*r**2')/p('2*pi*r*Bp/mu0')
   call check_identity(suite, eng, 'nc_bootstrap_fraction', a - p('c/4*s*2*mu0*pr/Bp**2'))

   ! Slowing down on electrons from momentum conservation: electrons drifting through ions of density nb and charge zb lose
   ! me ne u/tau zb^2 nb/ne per volume, which is the force mb nb u/taus on the ions
   a = p('mb*nb*u')/p('me*ne*u/tau*zb**2*nb/ne')
   call check_identity(suite, eng, 'nc_slowing_down_time', a - p('tau*mb/me/zb**2'))
   ! dE/dt = -2 E/taus (1 + (Ec/E)^(3/2)). With y = E^(3/2): dy/dt = -3/taus (y + yc)
   w = p('(y0+yc)*exp(-3*t/taus)-yc')
   call check_identity(suite, eng, 'nc_thermalisation_time equation', diff(w, x) + p('3/taus')*(w + p('yc')))
   x = sym(arena, 'E')
   call check_identity(suite, eng, 'nc_thermalisation_time energy', &
                       diff(p('E**(3/2)'), x)*p('-2*E/taus*(1+yc/E**(3/2))') + p('3/taus*(E**(3/2)+yc)'))

   ! Ripple wells: B = B0 (1 - eps cos(ph/q) + del cos(N ph)) has local minima if the second term of the slope wins
   x = sym(arena, 'ph')
   call check_identity(suite, eng, 'nc_ripple_well', diff(p('-eps*cos(ph/q)+del*cos(N*ph)'), x) &
                       - p('N*del*(eps*sin(ph/q)/(N*q*del)-sin(N*ph))'))
   ! Stochastic ripple loss. The canonical momentum changes at the banana tip by m v^2/2 N del I, I the time of stationary
   ! phase, I^2 = 2 pi/(N q thdd), thdd = eps v^2/(2 q^2 R^2) the acceleration at the tip. Radial step dr = change/(e Bp R).
   ! Stochastic if the phase between the tips at -pi/2 and pi/2 changes by N pi q1 dr = 1, q1 = dq/dr
   a = p('(m*v**2/2*N)**2*2*pi/(N*q*(eps*v**2/(2*q**2*R**2)))/(e*eps*B/q*R)**2')
   call check_identity(suite, eng, 'nc_stochastic_ripple step', a - p('(m*v/(e*B))**2*pi*N*(q/eps)**3'))
   call check_identity(suite, eng, 'nc_stochastic_ripple threshold', &
                       p('1/(N*pi*q1)**2')/a - p('(eps/(pi*N*q))**3/((m*v/(e*B))*q1)**2'))

   ! Transition to the electron root where the electron coefficient in the 1/nu regime equals that of ions in the sqrt(nu)
   ! regime. t = Te/Ti, M^2 = mi/me, D_e = t^2 eh^(3/2)/nu_e, nu_e = M nu t^(-3/2), D_i = b^2 nu^(1/2)/w^(3/2)
   a = p('t**2*eh**(3/2)/(nu*M*t**(-3/2))')/p('b**2*nu**(1/2)/w**(3/2)')
   call check_identity(suite, eng, 'nc_electron_root_threshold', a**2 - p('t**7/(M**2*(nu/(w*eh))**3*b**4)'))
   ! Force balance: 0 = e n (E + vpol B - vtor Bp) - p'
   a = p('dp/(e*n)-vpol*B+vtor*Bp')
   call check_identity(suite, eng, 'nc_force_balance', p('e*n')*(a + p('vpol*B-vtor*Bp')) - p('dp'))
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
