program test_edge_atomic_fits
    ! Owned fits against their publications. The Janev et al. (1987) H
    ! ionization rate reproduces the book's <sigma v>(T_min) and maximum over
    ! the fitted range (p. 258); these printed values are of the fitted data,
    ! which the fit meets to 2.5 % at T_min and 0.6 % at the maximum. The Yamamura-Tawara (1996) yield matches
    ! Eq. (15) typed independently from the paper, vanishes below the
    ! threshold of Eqs. (18)-(19), has continuous alpha* and E_th across the
    ! two mass branches of Eqs. (17)-(18), and both carry derivatives that
    ! agree with central differences and a provenance record.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data
    use milca_edge_atomic_fits
    use milca_edge_atomic_leaves, only: yamamura_tawara_light, yamamura_tawara_heavy
    implicit none

    call janev_rate()
    call yamamura_tawara_yields()
    call mass_branches()
    print '(a)', 'owned atomic fits match their publications'

contains

    subroutine janev_rate()
        type(atomic_data_t) :: data
        real(dp) :: k, dk, unused, kmax, t, kp, km, h
        integer :: status, i
        call janev_h_ionization(data, status)
        call require(status == ATOMIC_OK, 'Janev fit built')
        ! p. 258: <sigma v>(T_min = 2 eV) = 7.22e-12 cm^3/s (3 digits)
        call atomic_eval(data, 2.0_dp, 0.0_dp, k, dk, unused, status)
        call require(status == ATOMIC_OK, 'T_min inside the range')
        print '(a,es12.5,a)', 'Janev 2.1.5 K(2 eV)   = ', k, ' m^3/s (book 7.22e-18)'
        call require(abs(k/7.22e-18_dp - 1) < 3e-2_dp, 'K(T_min) as printed')
        ! p. 258: maximum <sigma v> = 3.11e-8 cm^3/s over 0.1 eV - 20 keV
        kmax = 0
        do i = 0, 4000
            t = 2.0_dp*1.0e4_dp**(i/4000.0_dp)
            call atomic_eval(data, t, 0.0_dp, k, dk, unused, status)
            kmax = max(kmax, k)
        end do
        print '(a,es12.5,a)', 'Janev 2.1.5 max K     = ', kmax, ' m^3/s (book 3.11e-14)'
        call require(abs(kmax/3.11e-14_dp - 1) < 1e-2_dp, 'maximum K as printed')
        t = 37.0_dp; h = 1e-5_dp*t
        call atomic_eval(data, t, 0.0_dp, k, dk, unused, status)
        call atomic_eval(data, t + h, 0.0_dp, kp, unused, unused, status)
        call atomic_eval(data, t - h, 0.0_dp, km, unused, unused, status)
        call require(abs((kp - km)/(2*h)/dk - 1) < 1e-7_dp, 'dK/dT against central differences')
        call atomic_eval(data, 1.0_dp, 0.0_dp, k, dk, unused, status)
        call require(status == ATOMIC_OUT_OF_RANGE, 'below T_min rejected')
        call atomic_eval(data, 3.0e4_dp, 0.0_dp, k, dk, unused, status)
        call require(status == ATOMIC_OUT_OF_RANGE, 'above 20 keV rejected')
        call require(index(atomic_provenance_text(data), 'p. 258') > 0, 'provenance cites the page')
    end subroutine

    ! Eq. (15) with Eqs. (4), (16), (17), (18)-(22), as printed.
    pure real(dp) function yt_paper(e, z1, m1, z2, m2, us, q, w, s) result(y)
        real(dp), intent(in) :: e, z1, m1, z2, m2, us, q, w, s
        real(dp) :: eps, sn_tf, sn, ke, gam, alpha, eth, gamma_w, zz
        zz = z1**(2.0_dp/3) + z2**(2.0_dp/3)
        eps = 0.03255_dp/(z1*z2*sqrt(zz))*m2/(m1 + m2)*e
        sn_tf = 3.441_dp*sqrt(eps)*log(eps + 2.718_dp)/ &
            (1 + 6.355_dp*sqrt(eps) + eps*(6.882_dp*sqrt(eps) - 1.708_dp))
        ! 8.478 gives 10^-15 eV cm^2 = 10 eV A^2 (see the curve check below)
        sn = 84.78_dp*z1*z2/sqrt(zz)*m1/(m1 + m2)*sn_tf
        ke = 0.079_dp*(m1 + m2)**1.5_dp/(m1**1.5_dp*m2**0.5_dp)*z1**(2.0_dp/3)*z2**0.5_dp/zz**0.75_dp
        gam = 4*m1*m2/(m1 + m2)**2
        if (m1 <= m2) then
            alpha = 0.249_dp*(m2/m1)**0.56_dp + 0.0035_dp*(m2/m1)**1.5_dp
            eth = us*(1 + 5.7_dp*m1/m2)/gam
        else
            alpha = 0.0875_dp*(m2/m1)**(-0.15_dp) + 0.165_dp*(m2/m1)
            eth = us*6.7_dp/gam
        end if
        gamma_w = w/(1 + (m1/7)**3)
        y = 0
        if (e > eth) y = 0.042_dp*q*alpha/us*sn/(1 + gamma_w*ke*eps**0.3_dp)*(1 - sqrt(eth/e))**s
    end function

    subroutine yamamura_tawara_yields()
        type(atomic_data_t) :: dw, arw, wself
        real(dp) :: y, dy, unused, yp, ym, h, e, eth
        real(dp), parameter :: md = 2.0141_dp, mw = 183.84_dp, mar = 39.948_dp
        integer :: status, i
        ! Table I, W: U_s = 8.9 eV, Q = 0.72, W = 2.14, s = 2.8
        call yamamura_tawara(dw, 'D', 1.0_dp, md, 'W', mw, status)
        call require(status == ATOMIC_OK, 'D on W built')
        call yamamura_tawara(arw, 'Ar', 18.0_dp, mar, 'W', mw, status)
        call yamamura_tawara(wself, 'W', 74.0_dp, mw, 'W', mw, status)
        eth = 8.9_dp*(1 + 5.7_dp*md/mw)/(4*md*mw/(md + mw)**2)
        print '(a,f8.2,a)', 'Yamamura-Tawara D->W E_th = ', dw%yt%eth, ' eV'
        call require(abs(dw%yt%eth/eth - 1) < 1e-13_dp, 'threshold of Eq. (18)')
        call atomic_eval(dw, 0.999_dp*eth, 0.0_dp, y, dy, unused, status)
        call require(status == ATOMIC_OK .and. y == 0, 'no yield below threshold')
        do i = 1, 6
            e = eth*1.1_dp*10.0_dp**(0.6_dp*(i - 1))
            call atomic_eval(dw, e, 0.0_dp, y, dy, unused, status)
            call require(abs(y/yt_paper(e, 1.0_dp, md, 74.0_dp, mw, 8.9_dp, 0.72_dp, 2.14_dp, 2.8_dp) &
                - 1) < 1e-12_dp, 'D on W against Eq. (15)')
            call atomic_eval(arw, e, 0.0_dp, y, dy, unused, status)
            call require(abs(y/yt_paper(e, 18.0_dp, mar, 74.0_dp, mw, 8.9_dp, 0.72_dp, 2.14_dp, &
                2.8_dp) - 1) < 1e-12_dp, 'Ar on W against Eq. (15)')
            call atomic_eval(wself, e, 0.0_dp, y, dy, unused, status)
            call require(abs(y/yt_paper(e, 74.0_dp, mw, 74.0_dp, mw, 8.9_dp, 0.72_dp, 2.14_dp, &
                2.8_dp) - 1) < 1e-12_dp, 'W on W against Eq. (15)')
        end do
        ! Values read from the paper's curves to about 10 %: Fig. 256 (D on W,
        ! p. 233) Y(1 keV) = 3.0e-3 and Y(10 keV) = 6.2e-3, Fig. 264 (Kr on W,
        ! p. 235) Y(100 keV) = 6.2. S_n in eV A^2 instead of 10 eV A^2 would
        ! fall a factor 10 below all three.
        call atomic_eval(dw, 1.0e4_dp, 0.0_dp, y, dy, unused, status)
        print '(a,es12.5,a)', 'Yamamura-Tawara D->W Y(10 keV) = ', y, ' (Fig. 256: 6.2e-3)'
        call require(abs(y/6.2e-3_dp - 1) < 0.25_dp, 'D on W at 10 keV as in Fig. 256')
        call yamamura_tawara(arw, 'Kr', 36.0_dp, 83.798_dp, 'W', mw, status)
        call atomic_eval(arw, 1.0e5_dp, 0.0_dp, y, dy, unused, status)
        print '(a,es12.5,a)', 'Yamamura-Tawara Kr->W Y(100 keV) = ', y, ' (Fig. 264: 6.2)'
        call require(abs(y/6.2_dp - 1) < 0.25_dp, 'Kr on W at 100 keV as in Fig. 264')
        e = 1000.0_dp
        call atomic_eval(dw, e, 0.0_dp, y, dy, unused, status)
        print '(a,es12.5,a)', 'Yamamura-Tawara D->W Y(1 keV) = ', y, ' (Fig. 256: 3.0e-3)'
        call require(abs(y/3.0e-3_dp - 1) < 0.25_dp, 'D on W at 1 keV as in Fig. 256')
        h = 1e-4_dp*e
        call atomic_eval(dw, e + h, 0.0_dp, yp, unused, unused, status)
        call atomic_eval(dw, e - h, 0.0_dp, ym, unused, unused, status)
        call require(abs((yp - ym)/(2*h)/dy - 1) < 1e-7_dp, 'dY/dE against central differences')
        call require(index(atomic_provenance_text(dw), 'adnd.1996.0005') > 0, 'provenance cites the paper')
        call yamamura_tawara(dw, 'D', 1.0_dp, md, 'Xx', mw, status)
        call require(status == ATOMIC_NOT_FOUND, 'target outside Table I rejected')
    end subroutine

    ! Eqs. (17) and (18) are continuous at M1 = M2 (alpha* = 0.2525, E_th/U_s = 6.7).
    subroutine mass_branches()
        real(dp) :: a_light, e_light, a_heavy, e_heavy
        call yamamura_tawara_light(50.0_dp, 50.0_dp, a_light, e_light)
        call yamamura_tawara_heavy(50.0_dp, 50.0_dp, a_heavy, e_heavy)
        call require(abs(a_light - 0.2525_dp) < 1e-14_dp .and. abs(a_heavy - 0.2525_dp) < 1e-14_dp, &
            'alpha* continuous at equal masses')
        call require(abs(e_light - 6.7_dp) < 1e-13_dp .and. abs(e_heavy - 6.7_dp) < 1e-13_dp, &
            'E_th/U_s continuous at equal masses')
    end subroutine

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAILED: ', what
            error stop 1
        end if
    end subroutine
end program test_edge_atomic_fits
