program transport_derivations
   ! Proves scalings of knowledge/transport.nml. Capital L before a name is its natural logarithm,
   ! constants of proportionality drop out unless stated. Each check inserts the claimed law
   ! into the starting equations and requires a zero remainder.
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
   type(expr_t) :: x, tem, mean, flux, prof
   call arena%init()
   eng = make_native_engine(arena)
   call suite_begin(suite, 'transport scalings')
   x = p('x')

   ! Speed v = sqrt(2 T/m), gyroradius rho = m v/(e B), random walk of step rho and rate v/a.
   call check_identity(suite, eng, 'gyrobohm_diffusivity', &
      p('2*(Lm+(L2+LT-Lm)/2-Le-LB)+(L2+LT-Lm)/2-La') &
      - p('3*L2/2+Lm/2+3*LT/2-2*Le-2*LB-La'))
   ! Step rho at rate v/rho, so chi = rho v = 2 T/(e B). With Bohm's 1/16 T/(e B) the ratio is 1/32.
   call check_identity(suite, eng, 'bohm_diffusivity', &
      p('(Lm+(L2+LT-Lm)/2-Le-LB)+(L2+LT-Lm)/2-5*L2') - p('LT-Le-LB-4*L2'))
   call check_identity(suite, eng, 'gyrobohm_over_bohm', &
      p('3*L2/2+Lm/2+3*LT/2-2*Le-2*LB-La') - p('LT-Le-LB-4*L2') &
      - p('5*L2+(Lm+(L2+LT-Lm)/2-Le-LB)-La'))

   ! tau = a^2/chi and gyrofrequency omega = v/rho. chi = rho^2 v/a or chi = rho v.
   call check_identity(suite, eng, 'normalized_time_gyrobohm', &
      p('(Lv-Lr)+2*La-(2*Lr+Lv-La)') - p('-3*(Lr-La)'))
   call check_identity(suite, eng, 'normalized_time_bohm', &
      p('(Lv-Lr)+2*La-(Lr+Lv)') - p('-2*(Lr-La)'))

   ! tau = a^2/chi, chi = M^(1/2) T^(3/2) q^(3/2)/(sqrt(a R) B^2), T = P tau/(n a^2 R).
   call check_identity(suite, eng, 'tau_gyrobohm', &
      gyrobohm(p('11*La/5+4*LR/5-3*LP/5+3*Ln/5+4*LB/5-3*Lq/5-LM/5')))
   ! tau = a^2/chi, chi = T/B
   call check_identity(suite, eng, 'tau_bohm', bohm(p('2*La+LR/2-LP/2+Ln/2+LB/2')))
   ! Gradient held at its threshold: P = n a R M^(1/2) T^(5/2)/B^2 (loss through the surface a R, L of size a).
   call check_identity(suite, eng, 'stiff_temperature', &
      stiff(p('2*LP/5-2*Ln/5+4*LB/5+2*La/5-2*LR/5-LM/5')))

   ! Uniform cylinder heated by S per volume in all species: -(1/r) d/dr(r (-2 n chi dT/dr)) + S = 0.
   ! tau = 3 n <T>/S = 3 a^2/(16 chi).
   tem = p('S*(a^2-x^2)/(8*n*c)')
   flux = p('-2*n*c')*diff(tem, x)
   call check_identity(suite, eng, 'cylinder heat balance', diff(x*flux, x)/x - p('S'))
   prof = p('S*(a^2*x^2/2-x^4/4)/(8*n*c)')
   call check_identity(suite, eng, 'cylinder mean temperature', diff(prof, x) - x*tem)
   mean = p('2/a^2*S*(a^4/2-a^4/4)/(8*n*c)')
   call check_identity(suite, eng, 'diffusivity_from_time', p('3*n/S')*mean - p('3*a^2/(16*c)'))

   ! q = K (g-c) g with gradient g and threshold c. Sensitivity S = dln q/dln g, heat pulse chi = dq/dg.
   call check_identity(suite, eng, 'stiffness_from_threshold', &
      diff(p('K*(x-c)*x'), x)*x/p('K*(x-c)*x') - p('(2*x-c)/(x-c)'))
   call check_identity(suite, eng, 'heat_pulse_ratio', &
      diff(p('K*(x-c)*x'), x)/(p('K*(x-c)*x')/x) - p('(2*x-c)/(x-c)'))
   ! d ln T/dx = -g/R between two radii a distance d apart.
   call check_identity(suite, eng, 'core_over_edge_temperature', &
      diff(p('exp(-g*x/R)'), x)/p('exp(-g*x/R)') + p('g/R'))

   ! No source: -D n' + V n = 0, solved by n = exp(V x/D), so that R/Ln = -R n'/n = -R V/D.
   call check_identity(suite, eng, 'sourcefree_gradient', &
      p('-D')*diff(p('exp(V*x/D)'), x) + p('V*exp(V*x/D)'))

   ! W = 3/2 p V, beta = 2 mu0 p/B^2, W = P tau, p = 2 n T.
   call check_identity(suite, eng, 'beta_from_energy', &
      p('2*mu*(2*W/(3*V))/B^2') - p('4*mu*W/(3*B^2*V)'))
   call check_identity(suite, eng, 'triple_product_from_power', &
      p('n*(P*t/V/(3*n))*t') - p('P*t^2/(3*V)'))

   ! E = T/(e a), shearing rate E/(B a), v and rho as above: rate/(v/a) = rho/(2 a), as 2 T/(e B) = rho v.
   call check_identity(suite, eng, 'diamagnetic_shear', &
      p('r*v/(2*a^2)')/p('v/a') - p('r/(2*a)'))

   ! Similarity: tau B depends on rho_*, beta, nu_* only. Fits with exponents of I, B, n, P, R (with a) and
   ! I = B R, P = n T R^3/tau. A remainder in R breaks the similarity.
   call convert('tau98_dimensionless', '93/100', '15/100', '41/100', '-69/100', '197/100', &
                '-167/62', '-111/124', '-1/124', '-1/124')
   call convert('itpa20_dimensionless', '98/100', '22/100', '24/100', '-669/1000', '171/100', &
                '-1539/662', '-1523/1324', '-193/1324', '-153/1324')
   call convert('tau_electrostatic_gyrobohm', '83/100', '7/100', '49/100', '-55/100', '211/100', &
                '-271/90', '1/180', '-5/36', '-1/180')
   call convert('iss04_dimensionless', '0', '84/100', '54/100', '-61/100', '292/100', &
                '-73/26', '-9/52', '-1/156', '-1/156')
   ! Fast ions: the flux q = S (g p/(p + f) - c) with the gradient g scaled by thermal over total pressure starts at the
   ! gradient c (1 + f/p).
   call check_identity(suite, eng, 'itg_threshold_fast', p('S*(c*(1+f/k)*k/(k+f)-c)'))
   call suite_end(suite, 'transport-identities.json')
contains
   subroutine convert(name, i, b, n, w, r, rho, beta, nu, size)
      character(*), intent(in) :: name, i, b, n, w, r, rho, beta, nu, size
      type(expr_t) :: tau, law
      tau = (p(i)*p('LB+LR') + p(b)*p('LB') + p(n)*p('Ln') + p(w)*p('Ln+LT+3*LR') + p(r)*p('LR'))/(p('1') + p(w))
      law = p(rho)*p('LT/2-LB-LR') + p(beta)*p('Ln+LT-2*LB') + p(nu)*p('Ln+LR-2*LT') + p(size)*p('LR')
      call check_identity(suite, eng, name, tau + p('LB') - law)
   end subroutine
   function gyrobohm(tau) result(e)
      type(expr_t), intent(in) :: tau
      type(expr_t) :: e, t
      t = p('LP-Ln-2*La-LR') + tau
      e = tau - p('2*La') + p('LM/2') + p('3/2')*t + p('3*Lq/2-(La+LR)/2-2*LB')
   end function
   function bohm(tau) result(e)
      type(expr_t), intent(in) :: tau
      type(expr_t) :: e
      e = tau - p('2*La') + p('LP-Ln-2*La-LR') + tau - p('LB')
   end function
   function stiff(t) result(e)
      type(expr_t), intent(in) :: t
      type(expr_t) :: e
      ! flux P/(a R) = n T chi/a, chi = M^(1/2) T^(3/2)/(a B^2)
      e = p('LP-La-LR') - p('Ln-La') - t - p('LM/2-La-2*LB') - p('3/2')*t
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
