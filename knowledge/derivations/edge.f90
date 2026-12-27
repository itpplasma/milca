program edge_derivations
   ! Proves scalings of knowledge/edge.nml. L before a name is its natural logarithm, constants of
   ! proportionality drop out unless stated. Each check inserts the claimed law into the starting
   ! equations and requires a zero remainder.
   use fortsym_arena, only: arena_t
   use fortsym_expr, only: expr_t, operator(+), operator(-), operator(*), operator(/), operator(**)
   use fortsym_parse, only: parse_expr
   use fortsym_diff, only: diff
   use fortsym_engine_native, only: native_engine_t, make_native_engine
   use fortsym_check, only: suite_t, suite_begin, check_identity, suite_end
   implicit none
   type(arena_t), target :: arena
   type(native_engine_t) :: eng
   type(suite_t) :: suite
   type(expr_t) :: x, prof, n
   call arena%init()
   eng = make_native_engine(arena)
   call suite_begin(suite, 'edge scalings')
   x = p('x')

   ! Interchange heat flux q = c^(3/2) s R^(1/4)/(W l^(3/4)) sqrt(n/(M g)) n T with sound speed c^2 = T/M, gyrofrequency
   ! W = B/M, conductivity g = T^(3/2), safety factor s, balances the power per length P/R over the perimeter
   ! a K^(1/2), K = 1+kappa^2. Conduction T^(7/2) = (P/R) (s R)^2/(l a). Limit: pressure length l = a.
   n = p('LM/6+3*La/14+10*LP/21-43*LR/42-22*Ls/21-LK/3+2*LB/3')
   call check_identity(suite, eng, 'ed_limit_giacomin', interchange(n))
   ! The same with s = a^2 B K/(R I).
   call check_identity(suite, eng, 'ed_limit_giacomin_current', &
      p('LM/6+10*LP/21+LR/42-8*LB/21-29*LK/21+22*LI/21-79*La/42') &
      - (p('LM/6+3*La/14+10*LP/21-43*LR/42-LK/3+2*LB/3') - p('22/21*(2*La+LB+LK-LR-LI)')))

   ! Radiation n^2 f in a layer with loss by the diffusivity a^2/tau equals the power:
   ! n = P/(R a) sqrt(tau/(a^2 n f)), tau = H a^2.28 R^0.64 P^-0.61 n^0.54 B^0.84 i^0.41.
   call check_identity(suite, eng, 'ed_limit_radiative', radiative( &
      p('139*LP/246-50*Lf/123+50*LH/123-68*LR/123-86*La/123+14*LB/41+Li/6')))

   ! Width w = c b^(1/2) and stability limit b = d w^(3/4) give b = (d c^(3/4))^(8/5), p = b Bp^2/(2 mu0).
   call check_identity(suite, eng, 'ed_ped_height', &
      p('8/5*(Ld+3*Lc/4)') - p('Ld+3/4*(Lc+(8/5*(Ld+3*Lc/4))/2)'))

   ! Energy 3 pe per volume in a tube of length 2 pi R q, pe = p/2.
   call check_identity(suite, eng, 'ed_elm_fluence', p('3*(p/2)*(2*pi*R*q)') - p('3*pi*R*q*p'))
   ! Transit of 2 pi R q at the speed sqrt(2 T/M).
   call check_identity(suite, eng, 'ed_elm_time', &
      p('(LR+Lq+LM/2-LT/2)+(L2+LT-LM)/2') - p('L2/2+LR+Lq'))

   ! Drift width l = (a/R) sqrt(M T)/Bp. Conduction T^(7/2) = [P B/(R l Bp)] [s R], s = a B S^(1/2)/(R Bp),
   ! Bp = I/(a S^(1/2)).
   call check_identity(suite, eng, 'ed_width_goldston', drift( &
      p('LP/8+5*LS/8+17*La/8+LB/4-9*LI/8-LR+7*LM/16')))

   ! Power P = q (Bp/B) 2 pi R l through the ring of width l.
   call check_identity(suite, eng, 'ed_parallel_flux', p('(P*B/(2*pi*R*l*Bp))*(Bp/B)*2*pi*R*l') - p('P'))
   ! Poloidal turn i dphi = pi around the island, length R dphi.
   call check_identity(suite, eng, 'ed_connection_island', p('i*((pi*R/i)/R)') - p('pi'))

   ! q = -K T^(5/2) dT/dx = -(2/7) K d(T^(7/2))/dx, T(L) = 0, so T^(7/2)(0) = 7 q L/(2 K).
   prof = p('7*q*(L-x)/(2*K)')
   call check_identity(suite, eng, 'ed_two_point_upstream', p('-2/7*K')*diff(prof, x) - p('q'))
   ! Pressure f 2 n U = 4 N t, density N and temperature t at the target, heat q = g N t c, c^2 = 2 t/m.
   call check_identity(suite, eng, 'ed_two_point_target', &
      p('g^2*(f*n*U/2)^2*2/m')*p('2*m*q^2/(g^2*n^2*U^2*f^2)') - p('q^2'))
   ! Total pressure at the target N 2 t + m N c^2 with c^2 = 2 t/m, N = f n U/(2 t).
   call check_identity(suite, eng, 'ed_two_point_density', &
      p('(f*n*U/(2*t))*(2*t+m*(2*t/m))') - p('2*f*n*U'))

   ! Linear response to the potential F: ions dn/n (m c^2-Ti) = e F, electrons dn/n = e F/Te. Marginal at equality.
   call check_identity(suite, eng, 'ed_sound_speed', p('1/(m*((Te+Ti)/m)-Ti)') - p('1/Te'))
   ! n c = (n/4) sqrt(8 T/(pi me)) exp(-F), c^2 = 2 T/mi, so exp(2F) = mi/(4 pi me). Squared equation.
   call check_identity(suite, eng, 'ed_floating_potential', &
      p('2*T/mi')*p('mi/(4*pi*me)') - p('8*T/(16*pi*me)'))

   ! D n'' = n c/L with n = exp(-x/l), l^2 = D L/c.
   n = p('exp(-x/l)')
   call check_identity(suite, eng, 'ed_diffusive_width', p('D*l^2')*diff(diff(n, x), x) - p('D')*n)
   call check_identity(suite, eng, 'ed_diffusive_width loss', p('D/(D*L/c)-c/L'))

   ! Curvature current 2 n T/(B R d) equals the sheath current e^2 n c F/(T L). Speed F/(B d).
   ! With r^2 = T m/(e B)^2 and c^2 = T/m the product r^2 c^2 is (T/(e B))^2.
   call check_identity(suite, eng, 'ed_blob_sheath', &
      p('(2*T^2*L/(e^2*B*R*d*c))/(B*d)') - p('2*c*L*(T^2/(e^2*B^2*c^2))/(R*d^2)'))
   ! Equal speeds 2 c L r^2/(R d^2) = 2^(1/2) c (d/R)^(1/2).
   call check_identity(suite, eng, 'ed_blob_critical', &
      p('L2+LL+2*Lr-LR-2*(L2/5+2*LL/5+4*Lr/5-LR/5)') - p('L2/2+(L2/5+2*LL/5+4*Lr/5-LR/5)/2-LR/2'))

   ! q dq/ds = K T^(5/2) dT/ds n^2 c Z with n T = P0. For constant Z, y = T^(1/2):
   ! q^2 = 2 K P0^2 c I, I = (2/3) Z y^3, d(q^2/2)/dT = d(q^2/2)/dy/(2 y).
   call check_identity(suite, eng, 'ed_detach_lengyel', &
      diff(p('K*P0^2*c*2/3*Z*x^3'), x)/(p('2')*x) - p('K*x^5*(P0/x^2)^2*c*Z'))
   ! c = q^2/(K n^2 T^2 I) with T = (q L/K)^(2/7).
   call check_identity(suite, eng, 'ed_lengyel_flux', &
      p('2*Lq-LK-2*Ln-4/7*(Lq+LL-LK)-LI') - p('10*Lq/7-4*LL/7-3*LK/7-2*Ln-LI'))

   ! Source (f n/2)^2 s equals the loss c n/(r tau).
   call check_identity(suite, eng, 'ed_helium', p('(f*n/2)^2*s') - p('(n*tau*s*r*f^2/4)*n/(r*tau)'))
   ! Source P/E equals the pumped helium (h c) 2 (p/k) S, k the thermal energy of the gas.
   call check_identity(suite, eng, 'ed_helium_pumped', p('h*(P*k/(2*E*p*S*h))*2*(p/k)*S') - p('P/E'))
   ! dN/dt = -(1-R) N/tau without fuelling.
   n = p('exp(-x*(1-R)/tau)')
   call check_identity(suite, eng, 'ed_replacement_time', diff(n, x) + n/p('tau/(1-R)'))
   ! Response of a half space to a pulse of heat 1/(w sqrt(pi u)). With u = x^2 the integral over the constant flux
   ! q is D = 2 q x/(w sqrt(pi)). Pi stands for sqrt(pi). Factor F = q x = D w sqrt(pi)/2.
   call check_identity(suite, eng, 'ed_melting', &
      diff(p('2*(D*w*s/(2*x0))*x/(w*s)'), x) - p('2*x')*p('(D*w*s/(2*x0))/(w*s*x)'))
   call suite_end(suite, 'edge-derivations.json')
contains
   function interchange(ln) result(v)
      type(expr_t), intent(in) :: ln
      type(expr_t) :: v, lt, lc, lq
      lt = p('2/7*(LP-LR+2*Ls+2*LR-2*La)')
      lc = (lt - p('LM'))/p('2')
      lq = p('3/2')*lc + p('Ls+LR/4-(LB-LM)-3*La/4') + (ln - p('LM') - p('3/2')*lt)/p('2') + ln + lt
      v = lq + p('La+LK/2') - p('LP-LR')
   end function
   function radiative(ln) result(v)
      type(expr_t), intent(in) :: ln
      type(expr_t) :: v, tau
      tau = p('LH+57*La/25+16*LR/25-61*LP/100+21*LB/25+41*Li/100') + p('27/50')*ln
      v = ln - p('LP-LR-La') - (tau - p('2*La') - ln - p('Lf'))/p('2')
   end function
   function drift(ll) result(v)
      type(expr_t), intent(in) :: ll
      type(expr_t) :: v, lb, lt
      lb = p('LI-La-LS/2')
      lt = p('2/7')*(p('LP+LB-LR') - ll - lb + p('La+LB+LS/2') - lb)
      v = ll - p('La-LR') - (p('LM') + lt)/p('2') + lb
   end function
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
