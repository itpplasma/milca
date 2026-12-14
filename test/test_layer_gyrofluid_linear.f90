!> Linear gyrofluid layer response (stage LG1 of docs/layer-gyrofluid.md):
!> the pointwise electron response against a closed-form elimination, the
!> limit k_par = 0, the residual of quasi-neutrality with operators applied
!> by an independent Fourier sum, parity, conjugate symmetry, grid
!> dependence and regression numbers of the prototype.
program test_layer_gyrofluid_linear
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_layer_gyrofluid_linear
    use milca_layer_gyrofluid_closure, only: lg_ion_response
    use milca_layer_gyrofluid_leaves, only: gyrofluid_electron_operators
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)
    real(dp), parameter :: half = 0.02_dp, width = 5e-3_dp
    integer :: failures

    failures = 0
    call electron_point_closed_form()
    call electron_point_at_resonance()
    call quasineutrality_residual()
    call parity_and_conjugation()
    call regression()
    call grid_dependence()
    call ion_side_minimum()
    call statuses()
    if (failures > 0) error stop 'test_layer_gyrofluid_linear failed'
    write (*, '(a)') 'test_layer_gyrofluid_linear passed'
contains
    !> Reference surface of the specification.
    function surface() result(s)
        type(lg_surface_t) :: s
        s%n0 = 2.5e19_dp; s%te = 750*qe; s%ti = 750*qe
        s%b0 = 1.8_dp; s%nu = 2.5e5_dp; s%ks = -12; s%dkpar = -5
        s%dn = -s%n0/0.15_dp; s%dte = -s%te/0.08_dp; s%dti = -s%ti/0.30_dp
    end function

    real(dp) function drift_n(s)
        type(lg_surface_t), intent(in) :: s
        drift_n = s%ks*s%ti*s%dn/(qe*s%n0*s%b0)
    end function

    !> T, q and N_e eliminated by hand: the conduction rate
    !> 3 k^2 T_e/(m_e (3 nu - i w)) closes T, continuity closes N_e, and the
    !> momentum equation gives u.
    subroutine closed_form(s, k, w, p)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: k, w
        type(lg_electron_point_t), intent(out) :: p
        complex(dp) :: du, dq, vr, cond, t_beta, t_phi, t_j, n_phi, n_om, n_j, den

        du = s%nu - iu*w; dq = 3*s%nu - iu*w
        vr = -iu*s%ks/s%b0
        cond = 3*k**2*s%te/(s%me*dq)
        t_beta = 3*iu*k*s%te*s%dte/(s%me*dq*(cond - iu*w))
        t_phi = -vr*s%dte/(cond - iu*w)
        t_j = 2*iu*k*s%te/(qe*s%n0*(cond - iu*w))
        n_phi = vr*s%dn/(iu*w)
        n_om = (s%n0/s%te)*vr*s%dte/(iu*w)
        n_j = -k/(qe*w)
        den = s%me*du/qe - iu*k*(s%te*n_j + s%n0*t_j)
        p%alpha = (qe*s%n0*w*s%b0/s%ks + s%dn*s%te + s%n0*s%dte + iu*k*s%n0*t_beta)/den
        p%gamma_f = -iu*k*qe*s%n0/den
        p%gamma_c = iu*k*(s%te*n_phi + s%n0*t_phi)/den
        p%gamma_o = iu*k*s%te*n_om/den
        p%a_n = n_j*p%alpha
        p%g_f = n_j*p%gamma_f
        p%g_c = n_phi + n_j*p%gamma_c
        p%g_o = n_om + n_j*p%gamma_o
    end subroutine

    real(dp) function distance(p, q)
        type(lg_electron_point_t), intent(in) :: p, q
        distance = max(abs(p%alpha/q%alpha - 1), abs(p%gamma_f/q%gamma_f - 1), &
                       abs(p%gamma_c/q%gamma_c - 1), abs(p%gamma_o/q%gamma_o - 1), &
                       abs(p%a_n/q%a_n - 1), abs(p%g_f/q%g_f - 1), abs(p%g_c/q%g_c - 1), &
                       abs(p%g_o/q%g_o - 1))
    end function

    subroutine electron_point_closed_form()
        real(dp), parameter :: ks(5) = [1e-5_dp, 1e-3_dp, -2e-2_dp, 0.1_dp, 3.0_dp]
        real(dp), parameter :: lams(2) = [0.95_dp, -2.4_dp]
        type(lg_surface_t) :: s
        type(lg_electron_point_t) :: p, q
        real(dp) :: worst
        integer :: i, j, status

        s = surface(); worst = 0
        do i = 1, size(ks)
            do j = 1, size(lams)
                call lg_electron_point(s, ks(i), lams(j)*drift_n(s), p, status)
                if (status /= LG_OK) failures = failures + 1
                call closed_form(s, ks(i), lams(j)*drift_n(s), q)
                worst = max(worst, distance(p, q))
            end do
        end do
        call check('electron point against closed-form elimination', worst, 1e-10_dp)
    end subroutine

    subroutine electron_point_at_resonance()
        type(lg_surface_t) :: s
        type(lg_electron_point_t) :: p
        complex(dp) :: vr, n_c, n_o, ohm
        real(dp) :: w
        integer :: status

        s = surface(); w = 0.7_dp*drift_n(s)
        call lg_electron_point(s, 0.0_dp, w, p, status)
        vr = -iu*s%ks/s%b0
        n_c = vr*s%dn/(iu*w)
        n_o = (s%n0/s%te)*vr*s%dte/(iu*w)
        ohm = (qe*s%n0*w*s%b0/s%ks + s%dn*s%te + s%n0*s%dte)*qe/(s%me*(s%nu - iu*w))
        call check('k_par = 0: density convected by E x B only', &
                   max(abs(p%g_c/n_c - 1), abs(p%g_o/n_o - 1)), 1e-13_dp)
        call check('k_par = 0: no density from B_r or the force', &
                   max(abs(p%a_n), abs(p%g_f)), 0.0_dp)
        call check('k_par = 0: current from Ohm''s law alone', abs(p%alpha/ohm - 1), 1e-13_dp)
        call check('k_par = 0: no current from the potential', &
                   max(abs(p%gamma_f), abs(p%gamma_c), abs(p%gamma_o)), 0.0_dp)
    end subroutine

    !> f -> sum_l m_l fhat_l exp(i k_l x), by direct sums.
    function apply(m, f) result(g)
        complex(dp), intent(in) :: m(:), f(:)
        complex(dp) :: g(size(f)), fh(size(f))
        integer :: n, l, j

        n = size(f)
        do l = 1, n
            fh(l) = sum([(f(j)*exp(-2*pi*iu*real(mod((l - 1 - n/2)*(j - 1 - n/2), n), dp)/n), &
                          j=1, n)])/n
        end do
        do j = 1, n
            g(j) = sum([(m(l)*fh(l)*exp(2*pi*iu*real(mod((l - 1 - n/2)*(j - 1 - n/2), n), dp)/n), &
                         l=1, n)])
        end do
    end function

    subroutine quasineutrality_residual()
        integer, parameter :: n = 128
        type(lg_surface_t) :: s
        type(lg_electron_point_t) :: p
        real(dp) :: x(n), w, kl, k2, b, be, pp, fn, ft, g0e, g1e, g2e, kpar, scale
        complex(dp) :: phi(n), jpar(n), m1(n), m2(n), md(n), an(n), gfc(n), go(n)
        complex(dp) :: ne(n), res(n), jref(n), alpha(n), cfc(n), co(n), vr, theta
        integer :: l, j, status

        s = surface(); w = 0.95_dp*drift_n(s)
        call lg_linear_response(s, w, half, n, x, phi, jpar, status)
        if (status /= LG_OK) failures = failures + 1
        vr = -iu*s%ks/s%b0
        do l = 1, n
            kl = pi*(l - 1 - n/2)/half
            k2 = kl**2 + s%ks**2
            b = k2*s%ti*s%mi/(qe*s%b0)**2
            be = k2*s%te*s%me/(qe*s%b0)**2
            call lg_ion_response(b, pp, fn, ft)
            call gyrofluid_electron_operators(be, g0e, g1e, g2e)
            m1(l) = g1e; m2(l) = g2e
            theta = vr*(s%dte*g1e + (s%te*s%dn/s%n0 + 2*s%dte)*g2e)/(iu*w)
            md(l) = (qe*s%n0/s%te)*(1 - g0e) + (s%n0/s%te)*g2e*theta &
                    + (qe*s%n0/s%ti)*(pp + (fn*drift_n(s) - ft*s%ks*s%dti/(qe*s%b0))/w) &
                    + lg_epsilon0*k2/qe
        end do
        do j = 1, n
            kpar = s%dkpar*half/pi*sin(pi*x(j)/half)
            call lg_electron_point(s, kpar, w, p, status)
            an(j) = p%a_n/s%b0; gfc(j) = p%g_f + p%g_c; go(j) = p%g_o
            alpha(j) = p%alpha/s%b0; cfc(j) = p%gamma_f + p%gamma_c; co(j) = p%gamma_o
        end do
        ne = an + gfc*apply(m1, phi) + go*apply(m2, phi)
        res = apply(m1, ne) + apply(md, phi)
        scale = maxval(abs(apply(md, phi)))
        call check('quasi-neutrality residual', maxval(abs(res))/scale, 1e-9_dp)
        jref = alpha + cfc*apply(m1, phi) + co*apply(m2, phi)
        call check('current from the potential', maxval(abs(jpar - jref))/maxval(abs(jref)), &
                   1e-10_dp)
        call check('grid is x_j = (j - n/2) 2L/n', max(abs(x(1) + half), abs(x(n/2 + 1)), &
                                                      abs(x(2) - x(1) - 2*half/n)), 1e-15_dp)
    end subroutine

    subroutine parity_and_conjugation()
        integer, parameter :: n = 256
        type(lg_surface_t) :: s, t
        real(dp) :: x(n), w
        complex(dp) :: phi(n), jpar(n), phi2(n), jpar2(n)
        integer :: j, status

        s = surface(); w = 1.3_dp*drift_n(s)
        call lg_linear_response(s, w, half, n, x, phi, jpar, status)
        call check('Phi odd in x', maxval([(abs(phi(n/2 + 1 + j) + phi(n/2 + 1 - j)), j=1, n/2 - 1)]) &
                   /maxval(abs(phi)), 1e-8_dp)
        call check('J_par even in x', maxval([(abs(jpar(n/2 + 1 + j) - jpar(n/2 + 1 - j)), &
                                               j=1, n/2 - 1)])/maxval(abs(jpar)), 1e-8_dp)
        ! Complex conjugation of exp(i k_s y - i w t) with k_par -> -k_par.
        t = s; t%ks = -s%ks; t%dkpar = -s%dkpar
        call lg_linear_response(t, -w, half, n, x, phi2, jpar2, status)
        call check('conjugate symmetry', max(maxval(abs(phi2 - conjg(phi)))/maxval(abs(phi)), &
            maxval(abs(jpar2 - conjg(jpar)))/maxval(abs(jpar))), 1e-10_dp)
    end subroutine

    subroutine solve(lam, n, current, phi_probe)
        real(dp), intent(in) :: lam
        integer, intent(in) :: n
        complex(dp), intent(out) :: current, phi_probe
        type(lg_surface_t) :: s
        real(dp) :: x(n)
        complex(dp) :: phi(n), jpar(n)
        integer :: status

        s = surface()
        call lg_linear_response(s, lam*drift_n(s), half, n, x, phi, jpar, status)
        if (status /= LG_OK) failures = failures + 1
        current = lg_layer_current(x, jpar, width)
        phi_probe = phi(n/2 + 1 + n/16)
    end subroutine

    !> Numbers of the Python prototype of the model on the same surface and
    !> window (n = 512): layer current [A T^-1 m^-1] and Phi(2.5 mm) [V/T].
    subroutine regression()
        real(dp), parameter :: lams(4) = [0.5_dp, 0.95_dp, 1.5_dp, -2.4_dp]
        complex(dp), parameter :: ref(4) = [ &
            (-3.263262749494e7_dp, -2.538943700168e7_dp), &
            (-1.269320374279e7_dp, -6.399171129782e6_dp), &
            (-4.091345091052e7_dp, 2.181244592937e7_dp), &
            (5.040710923155e6_dp, -5.200860660370e6_dp)]
        complex(dp), parameter :: phi_ref = (-2.22238039436905e4_dp, -4.30294957665888e5_dp)/1.8_dp
        complex(dp) :: current, probe
        real(dp) :: worst
        integer :: i

        worst = 0
        do i = 1, size(lams)
            call solve(lams(i), 512, current, probe)
            worst = max(worst, abs(current/ref(i) - 1))
            if (i == 2) call check('Phi(2.5 mm) of the prototype', abs(probe/phi_ref - 1), 1e-6_dp)
        end do
        call check('layer current of the prototype', worst, 1e-6_dp)
    end subroutine

    subroutine grid_dependence()
        complex(dp) :: coarse, fine, probe
        call solve(0.95_dp, 512, coarse, probe)
        call solve(0.95_dp, 1024, fine, probe)
        call check('n = 512 against n = 1024', abs(coarse/fine - 1), 1e-5_dp)
    end subroutine

    subroutine ion_side_minimum()
        real(dp) :: a(9)
        complex(dp) :: current, probe
        integer :: i, at

        do i = 1, size(a)
            call solve(0.6_dp + 0.1_dp*(i - 1), 256, current, probe)
            a(i) = abs(current)
        end do
        at = minloc(a, 1)
        call check('|I_par| has a minimum for 0.8 < lambda < 1.1', &
                   abs(0.6_dp + 0.1_dp*(at - 1) - 0.95_dp), 0.11_dp)
        call check('the minimum is below 0.4 of the value at lambda = 0.6', &
                   a(at)/a(1), 0.4_dp)
    end subroutine

    subroutine statuses()
        integer, parameter :: n = 16
        type(lg_surface_t) :: s
        type(lg_electron_point_t) :: p
        real(dp) :: x(n), xo(15)
        complex(dp) :: phi(n), jpar(n), po(15), jo(15)
        integer :: status

        s = surface()
        call lg_linear_response(s, 0.0_dp, half, n, x, phi, jpar, status)
        call check_status('zero frequency', status, LG_BAD_INPUT)
        call lg_linear_response(s, 1e4_dp, -half, n, x, phi, jpar, status)
        call check_status('negative half width', status, LG_BAD_INPUT)
        call lg_linear_response(s, 1e4_dp, half, 15, xo, po, jo, status)
        call check_status('odd number of points', status, LG_BAD_INPUT)
        s%ks = 0
        call lg_linear_response(s, 1e4_dp, half, n, x, phi, jpar, status)
        call check_status('k_s = 0', status, LG_BAD_INPUT)
        s = surface(); s%n0 = -1
        call lg_electron_point(s, 0.1_dp, 1e4_dp, p, status)
        call check_status('negative density', status, LG_BAD_INPUT)
        s = surface()
        call lg_linear_response(s, 1e4_dp, half, n, x, phi, jpar, status)
        call check_status('valid input', status, LG_OK)
    end subroutine

    subroutine check(name, value, bound)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, bound
        if (value <= bound) return
        failures = failures + 1
        write (*, '(a,a,2es12.4)') 'FAIL ', name, value, bound
    end subroutine

    subroutine check_status(name, status, expected)
        character(*), intent(in) :: name
        integer, intent(in) :: status, expected
        if (status == expected) return
        failures = failures + 1
        write (*, '(a,a,2i4)') 'FAIL status ', name, status, expected
    end subroutine
end program test_layer_gyrofluid_linear
