!> Transport terms and matching of the linear gyrofluid layer (stage LG2 of
!> docs/layer-gyrofluid.md): the limit without transport against LG1, the
!> case without shear in closed form, residuals of the moment equations and
!> of quasi-neutrality in real space, the matching formula, and regression
!> numbers of the prototype.
program test_layer_gyrofluid_shielding
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_layer_gyrofluid_linear
    use milca_layer_gyrofluid_shielding
    use milca_layer_gyrofluid_closure, only: lg_ion_response
    use milca_layer_gyrofluid_leaves, only: gyrofluid_electron_operators, gyrofluid_matching, &
        gyrofluid_matching_jvp
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), mu0 = 4e-7_dp*pi
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)
    real(dp), parameter :: half = 0.02_dp
    integer :: failures

    failures = 0
    call without_transport()
    call without_shear()
    call residuals('ions only', 0.0_dp, 1e-2_dp, [.false., .false., .false., .false., .false., &
                                                  .true., .true.])
    call residuals('N_e only', 1.0_dp, 1e-2_dp, [.true., .false., .false., .false., .false., &
                                                 .false., .false.])
    call residuals('all moments', 1.0_dp, 1e-3_dp, spread(.true., 1, 7))
    call diffusivity()
    call matching()
    call regression()
    call depth()
    call statuses()
    if (failures > 0) error stop 'test_layer_gyrofluid_shielding failed'
    write (*, '(a)') 'test_layer_gyrofluid_shielding passed'
contains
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

    subroutine without_transport()
        integer, parameter :: n = 256
        real(dp), parameter :: lams(2) = [0.95_dp, -2.4_dp]
        type(lg_surface_t) :: s
        type(lg_transport_t) :: tr
        real(dp) :: x(n), y(n), worst
        complex(dp) :: phi(n), jpar(n), phi1(n), jpar1(n)
        integer :: i, status

        s = surface(); worst = 0
        do i = 1, size(lams)
            call lg_linear_response(s, lams(i)*drift_n(s), half, n, x, phi1, jpar1, status)
            call lg_transport_response(s, lams(i)*drift_n(s), half, n, tr, y, phi, jpar, status)
            if (status /= LG_OK) failures = failures + 1
            worst = max(worst, maxval(abs(phi - phi1))/maxval(abs(phi1)), &
                        maxval(abs(jpar - jpar1))/maxval(abs(jpar1)), maxval(abs(x - y)))
        end do
        call check('no transport terms: equal to the pointwise elimination', worst, 1e-9_dp)
    end subroutine

    subroutine without_shear()
        integer, parameter :: n = 32
        type(lg_surface_t) :: s
        type(lg_transport_t) :: tr
        real(dp) :: x(n), w
        complex(dp) :: phi(n), jpar(n), u0
        integer :: status

        s = surface(); s%dkpar = 0; w = 0.8_dp*drift_n(s)
        tr%d_classical = 3e-4_dp; tr%d_perp = 2e-3_dp
        call lg_transport_response(s, w, half, n, tr, x, phi, jpar, status)
        u0 = -(qe*s%n0*w*s%b0/s%ks + s%dn*s%te + s%n0*s%dte)/s%b0 &
             /(s%me*s%n0*(s%nu - iu*w + (tr%d_classical + tr%d_perp)*s%ks**2))
        call check('no shear: Ohm''s law with the diffusion rate', &
                   maxval(abs(jpar + qe*s%n0*u0))/abs(qe*s%n0*u0), 1e-13_dp)
        call check('no shear: no potential', maxval(abs(phi))*qe*s%b0/s%te, 1e-13_dp)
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

    real(dp) function norm(terms)
        complex(dp), intent(in) :: terms(:, :)
        norm = maxval(abs(sum(terms, 2)))/maxval(abs(terms))
    end function

    subroutine residuals(name, classical, d_perp, mask)
        character(*), intent(in) :: name
        real(dp), intent(in) :: classical, d_perp
        logical, intent(in) :: mask(7)
        integer, parameter :: n = 64
        type(lg_surface_t) :: s
        type(lg_transport_t) :: tr
        real(dp) :: x(n), w, k2, b, be, pp, fn, ft, g0e, g1e, g2e, de, d(7), beta
        complex(dp) :: phi(n), jpar(n), mom(n, 4), m1(n), m2(n), md(n), mdel(n, 4), msrc(n)
        complex(dp) :: ne(n), u(n), t(n), q(n), phie(n), ome(n), ik(n), vr, theta, wi
        integer :: l, f, status

        s = surface(); w = 0.95_dp*drift_n(s)
        de = classical*lg_classical_diffusivity(s)
        tr%d_classical = de; tr%d_perp = d_perp; tr%perp_moments = mask
        call lg_transport_response(s, w, half, n, tr, x, phi, jpar, status, mom)
        if (status /= LG_OK) failures = failures + 1
        vr = -iu*s%ks/s%b0
        beta = 1/s%b0
        do l = 1, n
            k2 = (pi*(l - 1 - n/2)/half)**2 + s%ks**2
            b = k2*s%ti*s%mi/(qe*s%b0)**2
            be = k2*s%te*s%me/(qe*s%b0)**2
            call lg_ion_response(b, pp, fn, ft)
            call gyrofluid_electron_operators(be, g0e, g1e, g2e)
            d = merge(d_perp*k2, 0.0_dp, mask)
            d(1:5) = d(1:5) + de*k2
            mdel(l, :) = d(1:4)
            m1(l) = g1e; m2(l) = g2e
            msrc(l) = de*k2*(qe*s%n0/s%te)*g1e
            theta = (-vr*(s%dte*g1e + (s%te*s%dn/s%n0 + 2*s%dte)*g2e) + de*k2*qe*g2e) &
                    /(-iu*w + d(5))
            ! Both ion moments carry the same rate in the cases tested here.
            wi = w + iu*d(6)
            md(l) = (qe*s%n0/s%te)*(1 - g0e) + (s%n0/s%te)*g2e*theta + (qe*s%n0/s%ti) &
                    *(pp + (fn*drift_n(s) - ft*s%ks*s%dti/(qe*s%b0))/wi) + lg_epsilon0*k2/qe
        end do
        ne = mom(:, 1); u = mom(:, 2); t = mom(:, 3); q = mom(:, 4)
        ik = iu*s%dkpar*half/pi*sin(pi*x/half)
        phie = apply(m1, phi); ome = apply(m2, phi)
        call check(name//': continuity', norm(reshape([-iu*w*ne, apply(mdel(:, 1), ne), &
            ik*s%n0*u, vr*s%dn*phie, (s%n0/s%te)*vr*s%dte*ome, -apply(msrc, phi)], [n, 6])), &
            1e-9_dp)
        call check(name//': momentum', norm(reshape([ik*s%te*ne, s%me*s%n0*(s%nu - iu*w)*u, &
            s%me*s%n0*apply(mdel(:, 2), u), ik*s%n0*t, -ik*qe*s%n0*phie, &
            [(cmplx(beta*(qe*s%n0*w*s%b0/s%ks + s%dn*s%te + s%n0*s%dte), 0, dp), f=1, n)]], &
            [n, 6])), 1e-9_dp)
        call check(name//': temperature', norm(reshape([2*ik*s%n0*s%te*u, -iu*w*s%n0*t, &
            s%n0*apply(mdel(:, 3), t), ik*q, s%n0*vr*s%dte*phie], [n, 5])), 1e-9_dp)
        call check(name//': heat flux', norm(reshape([3*ik*(s%n0*s%te/s%me)*t, &
            (3*s%nu - iu*w)*q, apply(mdel(:, 4), q), &
            [(cmplx(3*beta*s%n0*s%te*s%dte/s%me, 0, dp), f=1, n)]], [n, 4])), 1e-9_dp)
        call check(name//': quasi-neutrality', norm(reshape([apply(m1, ne), apply(md, phi)], &
                                                            [n, 2])), 1e-9_dp)
        call check(name//': current is -e n0 u', maxval(abs(jpar + qe*s%n0*u))/maxval(abs(jpar)), &
                   1e-14_dp)
    end subroutine

    subroutine diffusivity()
        call check('D_e of the reference surface', &
                   abs(lg_classical_diffusivity(surface())/3.2902951988e-4_dp - 1), 1e-9_dp)
    end subroutine

    subroutine matching()
        real(dp), parameter :: d0 = -24.0_dp, ks = -12.0_dp, icr = -1.3e7_dp, ici = -6.3e6_dp
        real(dp) :: dlr, dli, sr, si, p(4), m(4), dv(4), h
        complex(dp) :: dl, sh

        call gyrofluid_matching(d0, ks, 0.0_dp, 0.0_dp, mu0, dlr, dli, sr, si)
        call check('no layer current: S = 1', max(abs(sr - 1), abs(si), abs(dlr), abs(dli)), 0.0_dp)
        call gyrofluid_matching(d0, ks, icr, ici, mu0, dlr, dli, sr, si)
        dl = cmplx(dlr, dli, dp); sh = cmplx(sr, si, dp)
        call check('Delta_layer = -i mu0 k_s I_c', abs(dl + iu*mu0*ks*cmplx(icr, ici, dp))/abs(dl), &
                   1e-15_dp)
        call check('S (Delta_0 - Delta_layer) = Delta_0', abs(sh*(d0 - dl) - d0)/abs(d0), 1e-14_dp)
        h = 1e-4_dp
        call gyrofluid_matching(d0*(1 + h), ks, icr*(1 + h), ici, mu0, p(1), p(2), p(3), p(4))
        call gyrofluid_matching(d0*(1 - h), ks, icr*(1 - h), ici, mu0, m(1), m(2), m(3), m(4))
        call gyrofluid_matching_jvp(d0, ks, icr, ici, mu0, d0, 0.0_dp, icr, 0.0_dp, 0.0_dp, &
                                    dv(1), dv(2), dv(3), dv(4))
        call check('matching: tangent against central differences', &
                   maxval(abs(dv - (p - m)/(2*h))/abs(dv)), 1e-7_dp)
    end subroutine

    subroutine shield(lam, n, tr, ic, sh)
        real(dp), intent(in) :: lam
        integer, intent(in) :: n
        type(lg_transport_t), intent(in) :: tr
        complex(dp), intent(out) :: ic, sh
        type(lg_surface_t) :: s
        complex(dp) :: dl
        integer :: status

        s = surface()
        call lg_shielding(s, lam*drift_n(s), half, n, tr, -2*abs(s%ks), sh, dl, ic, status)
        if (status /= LG_OK) failures = failures + 1
    end subroutine

    !> Python prototype of the model: driven steady state of its
    !> time-dependent linear operator on the same surface and window.
    subroutine regression()
        type(lg_transport_t) :: none, cl, p3, p2, both, ions, dens
        real(dp) :: de

        de = lg_classical_diffusivity(surface())
        cl%d_classical = de
        p3%d_perp = 1e-3_dp
        p2%d_perp = 1e-2_dp
        both%d_classical = de; both%d_perp = 1e-3_dp
        ions%d_perp = 1e-2_dp; ions%perp_moments = [.false., .false., .false., .false., .false., &
                                                    .true., .true.]
        dens%d_perp = 1e-2_dp; dens%perp_moments = [.true., .false., .false., .false., .false., &
                                                    .false., .false.]
        call compare('classical, 0.95', 0.95_dp, 256, cl, (-2.132166466e7_dp, -8.467643753e6_dp), &
                     (2.880475269e-2_dp, 6.105512303e-2_dp), 1e-5_dp)
        call compare('D_perp 1e-3, 0.95', 0.95_dp, 256, p3, (-2.301450535e7_dp, -8.731502003e6_dp), &
                     (2.582332349e-2_dp, 5.757125405e-2_dp), 1e-5_dp)
        call compare('D_perp 1e-2, 0.95', 0.95_dp, 256, p2, (-3.843229179e7_dp, -7.930365367e6_dp), &
                     (9.666722958e-3_dp, 3.901676556e-2_dp), 1e-5_dp)
        call compare('both, 0.95', 0.95_dp, 256, both, (-2.607813211e7_dp, -8.343967271e6_dp), &
                     (2.030457327e-2_dp, 5.329419294e-2_dp), 1e-5_dp)
        call compare('D_perp on N_e, 0.95', 0.95_dp, 256, dens, &
                     (-4.101121357e7_dp, -3.435777430e6_dp), &
                     (4.686778905e-3_dp, 3.823313979e-2_dp), 1e-5_dp)
        call compare('classical, 0.5', 0.5_dp, 256, cl, (-3.100459735e7_dp, -2.229885909e7_dp), &
                     (2.481844376e-2_dp, 3.220898692e-2_dp), 1e-5_dp)
        call compare('D_perp 1e-2, 0.5', 0.5_dp, 256, p2, (-3.599842028e7_dp, -1.374966805e7_dp), &
                     (1.594545495e-2_dp, 3.741627349e-2_dp), 1e-5_dp)
        call compare('no transport, 0.95', 0.95_dp, 512, none, &
                     (-1.267564364e7_dp, -6.344266284e6_dp), &
                     (5.647347685e-2_dp, 9.020341363e-2_dp), 1e-4_dp)
        call compare('D_perp on ions, 0.95', 0.95_dp, 512, ions, &
                     (-7.957065927e6_dp, -1.058325601e7_dp), &
                     (9.159843389e-2_dp, 5.986582544e-2_dp), 1e-4_dp)
    end subroutine

    subroutine compare(name, lam, n, tr, ic_ref, s_ref, bound)
        character(*), intent(in) :: name
        real(dp), intent(in) :: lam, bound
        integer, intent(in) :: n
        type(lg_transport_t), intent(in) :: tr
        complex(dp), intent(in) :: ic_ref, s_ref
        complex(dp) :: ic, sh

        call shield(lam, n, tr, ic, sh)
        call check('prototype I_c: '//name, abs(ic/ic_ref - 1), bound)
        call check('prototype S: '//name, abs(sh/s_ref - 1), bound)
    end subroutine

    subroutine depth()
        type(lg_transport_t) :: none, cl, p2
        complex(dp) :: a, b, sh
        real(dp) :: ratio

        cl%d_classical = lg_classical_diffusivity(surface())
        p2%d_perp = 1e-2_dp
        call shield(0.95_dp, 256, none, a, sh); call shield(0.5_dp, 256, none, b, sh)
        call check('depth without transport below 0.45', abs(a)/abs(b), 0.45_dp)
        call shield(0.95_dp, 256, cl, a, sh); call shield(0.5_dp, 256, cl, b, sh)
        ratio = abs(a)/abs(b)
        call check('depth with D_e between 0.5 and 0.7', abs(ratio - 0.6_dp), 0.1_dp)
        call shield(0.95_dp, 256, p2, a, sh); call shield(0.5_dp, 256, p2, b, sh)
        call check('no minimum with D_perp = 1e-2', abs(b)/abs(a), 1.0_dp)
    end subroutine

    subroutine statuses()
        integer, parameter :: n = 16
        type(lg_surface_t) :: s
        type(lg_transport_t) :: tr
        real(dp) :: x(n), x2(18)
        complex(dp) :: phi(n), jpar(n), sh, dl, ic
        integer :: status

        s = surface()
        tr%d_perp = -1
        call lg_transport_response(s, 1e4_dp, half, n, tr, x, phi, jpar, status)
        call check_status('negative D_perp', status, LG_BAD_INPUT)
        tr%d_perp = 0; tr%d_classical = -1
        call lg_transport_response(s, 1e4_dp, half, n, tr, x, phi, jpar, status)
        call check_status('negative D_e', status, LG_BAD_INPUT)
        tr%d_classical = 0
        call lg_shielding(s, 1e4_dp, half, size(x2), tr, -24.0_dp, sh, dl, ic, status)
        call check_status('n not a multiple of 4', status, LG_BAD_INPUT)
        call lg_shielding(s, 1e4_dp, half, n, tr, 0.0_dp, sh, dl, ic, status)
        call check_status('Delta_0 = 0', status, LG_BAD_INPUT)
        call lg_shielding(s, 1e4_dp, half, n, tr, -24.0_dp, sh, dl, ic, status)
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
end program test_layer_gyrofluid_shielding
