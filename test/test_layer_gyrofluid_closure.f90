!> Closure functions of the gyrofluid layer model (stage LG0 of
!> docs/layer-gyrofluid.md) against the kinetic functions exp(-b) I_n(b) of
!> fortnum, their limits at b = 0, the existence bound of the closure
!> constant c, and derivatives against central differences.
program test_layer_gyrofluid_closure
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_special_bessel, only: bessel_in_scaled
    use milca_layer_gyrofluid_closure
    use milca_layer_gyrofluid_leaves, only: gyrofluid_electron_operators, &
        gyrofluid_electron_operators_jvp, gyrofluid_electron_operators_vjp
    implicit none
    integer :: failures

    failures = 0
    call kinetic_agreement()
    call long_wavelength_limit()
    call signs()
    call existence_bound()
    call electron_operators()
    call derivatives()
    if (failures > 0) error stop 'test_layer_gyrofluid_closure failed'
    write (*, '(a)') 'test_layer_gyrofluid_closure passed'
contains
    !> P = 1 - G0, f_n = G0, f_T = b (G0 - G1) with Gn = exp(-b) I_n(b).
    subroutine kinetic(b, p, fn, ft)
        real(dp), intent(in) :: b
        real(dp), intent(out) :: p, fn, ft
        fn = bessel_in_scaled(0, b)
        p = 1 - fn
        ft = b*(fn - bessel_in_scaled(1, b))
    end subroutine

    subroutine kinetic_agreement()
        integer, parameter :: n = 4000
        real(dp) :: b, p, fn, ft, kp, kn, kt, low(3), high(3)
        integer :: i

        low = 0; high = 0
        do i = 1, n
            b = 10.0_dp**(-3 + 6*real(i - 1, dp)/(n - 1))
            call lg_ion_response(b, p, fn, ft)
            call kinetic(b, kp, kn, kt)
            if (b <= 100) then
                low = max(low, abs([p/kp, fn/kn, ft/kt] - 1))
            else
                high = max(high, abs([p/kp, fn/kn, ft/kt] - 1))
            end if
        end do
        call check('P against 1 - Gamma0 kinetic, b <= 100', low(1), 0.011_dp)
        call check('f_n against Gamma0 kinetic, b <= 100', low(2), 0.018_dp)
        call check('f_T against b (Gamma0 - Gamma1) kinetic, b <= 100', low(3), 0.036_dp)
        ! The table is the fitted one: a better or worse one is another model.
        call check_above('P error is that of the fitted table', low(1), 0.0055_dp)
        call check_above('f_n error is that of the fitted table', low(2), 0.009_dp)
        call check_above('f_T error is that of the fitted table', low(3), 0.018_dp)
        call check('P, 100 < b <= 1000', high(1), 2e-4_dp)
        call check('f_n, 100 < b <= 1000', high(2), 9e-3_dp)
        call check('f_T, 100 < b <= 1000', high(3), 9e-3_dp)
    end subroutine

    subroutine long_wavelength_limit()
        real(dp) :: g(3), b

        call lg_ion_operators(0.0_dp, g)
        call check('Gamma0(0) = 1', abs(g(1) - 1), 1e-14_dp)
        call check('Gamma1(0) = 1', abs(g(2) - 1), 1e-14_dp)
        call check('Gamma2(0) = 0', abs(g(3)), 1e-14_dp)
        b = 1e-6_dp
        call lg_ion_operators(b, g)
        call check('Gamma0 = 1 - b', abs((1 - g(1))/b - 1), 3e-6_dp)
        call check('Gamma1 = 1 - b/2', abs(2*(1 - g(2))/b - 1), 3e-6_dp)
        call check('Gamma2 = -b/2', abs(-2*g(3)/b - 1), 3e-6_dp)
        call check('sum |a_j| of Gamma2', abs(sum(abs(lg_residues(:, 3))) - 17.58_dp), 0.01_dp)
        call check('poles: eleven, 0.2 to 6236', abs(lg_poles(lg_pole_count)/lg_poles(1) &
                                                    - 2.2_dp**7*125)/31179, 1e-12_dp)
    end subroutine

    subroutine signs()
        integer, parameter :: n = 8000
        real(dp) :: b, g(3), p, fn, ft
        integer :: i, bad

        bad = 0
        do i = 1, n
            b = 10.0_dp**(-6 + 10*real(i - 1, dp)/(n - 1))
            call lg_ion_operators(b, g)
            call lg_ion_response(b, p, fn, ft)
            if (p <= 0 .or. fn <= 0 .or. ft <= 0 .or. g(2) <= 0 .or. g(3) >= 0) bad = bad + 1
        end do
        call check('P, f_n, f_T, Gamma1 > 0 and Gamma2 < 0 up to b = 1e4', real(bad, dp), 0.5_dp)
    end subroutine

    !> Real Gamma1, Gamma2 with kinetic f_n, f_T need
    !> f_T/f_n <= sqrt(1 + c^2/4) - c/2. On the branch through (1, 0):
    !> Gamma1 = r cos(theta), Gamma2 = r sin(theta), r^2 = f_n,
    !> cos(2 theta + delta) = (f_T/f_n + c/2)/sqrt(1 + c^2/4), tan(delta) = 2/c.
    subroutine existence_bound()
        integer, parameter :: n = 4000
        real(dp) :: b, p, fn, ft, ratio, worst, c, amp, theta, g1, g2
        integer :: i

        ratio = 0; worst = 0
        c = lg_closure_c
        amp = sqrt(1 + c**2/4)
        do i = 1, n
            b = 10.0_dp**(-3 + 7*real(i - 1, dp)/(n - 1))
            call kinetic(b, p, fn, ft)
            ratio = max(ratio, ft/fn)
            theta = (acos(min((ft/fn + c/2)/amp, 1.0_dp)) - atan2(1.0_dp, c/2))/2
            g1 = sqrt(fn)*cos(theta); g2 = sqrt(fn)*sin(theta)
            worst = max(worst, abs((g1**2 + g2**2)/fn - 1), abs(-g2*(2*g1 + c*g2)/ft - 1))
        end do
        call check('closure constant c = 1', abs(c - 1), 0.0_dp)
        call check('kinetic f_T/f_n peaks at 0.609', abs(ratio - 0.6089_dp), 1e-4_dp)
        call check_above('c = 1 admits real operators', sqrt(1.25_dp) - 0.5_dp, ratio)
        call check_above('c = 2 does not', ratio, sqrt(2.0_dp) - 1)
        ! b (Gamma0 - Gamma1) of the oracle loses 2 b eps by cancellation.
        call check('exact pair reproduces f_n, f_T', worst, 1e-12_dp)
    end subroutine

    subroutine electron_operators()
        real(dp), parameter :: bes(4) = [0.0_dp, 1e-3_dp, 0.7_dp, 40.0_dp]
        real(dp) :: g0, g1, g2, worst
        integer :: i

        worst = 0
        do i = 1, size(bes)
            call gyrofluid_electron_operators(bes(i), g0, g1, g2)
            worst = max(worst, abs(g0 - 1/(1 + bes(i))), abs(g1 - 1/(1 + bes(i)/2)), &
                        abs(g2 + (bes(i)/2)/(1 + bes(i)/2)**2))
        end do
        call check('electron operators, closed forms', worst, 1e-15_dp)
        call gyrofluid_electron_operators(1e-8_dp, g0, g1, g2)
        call check('electron operators at small b_e', max(abs((1 - g0)/1e-8_dp - 1), &
            abs(2*(1 - g1)/1e-8_dp - 1), abs(-2*g2/1e-8_dp - 1)), 1e-7_dp)
    end subroutine

    subroutine derivatives()
        real(dp), parameter :: bs(5) = [1e-3_dp, 0.3_dp, 2.0_dp, 60.0_dp, 900.0_dp]
        real(dp) :: b, h, gp(3), gm(3), dg(3), fp(3), fm(3), df(3), w(3), bbar
        real(dp) :: jvp_g, jvp_f, dot_g, dot_f, e0, e1, e2, d0, d1, d2
        integer :: i

        jvp_g = 0; jvp_f = 0; dot_g = 0; dot_f = 0
        w = [0.7_dp, -1.3_dp, 0.4_dp]
        do i = 1, size(bs)
            b = bs(i); h = 1e-4_dp*max(b, 0.1_dp)
            call lg_ion_operators(b + h, gp)
            call lg_ion_operators(b - h, gm)
            call lg_ion_operators_jvp(b, 1.0_dp, dg)
            jvp_g = max(jvp_g, maxval(abs(dg - (gp - gm)/(2*h))/abs(dg)))
            call lg_ion_operators_vjp(b, w, bbar)
            dot_g = max(dot_g, abs(bbar - dot_product(w, dg))/abs(bbar))
            call lg_ion_response(b + h, fp(1), fp(2), fp(3))
            call lg_ion_response(b - h, fm(1), fm(2), fm(3))
            call lg_ion_response_jvp(b, 1.0_dp, df(1), df(2), df(3))
            jvp_f = max(jvp_f, maxval(abs(df - (fp - fm)/(2*h))/abs(df)))
            call lg_ion_response_vjp(b, w(1), w(2), w(3), bbar)
            dot_f = max(dot_f, abs(bbar - dot_product(w, df))/abs(bbar))
        end do
        call check('operators: tangent against central differences', jvp_g, 1e-7_dp)
        call check('operators: adjoint against tangent', dot_g, 1e-14_dp)
        call check('response: tangent against central differences', jvp_f, 1e-7_dp)
        call check('response: adjoint against tangent', dot_f, 1e-13_dp)
        b = 0.7_dp; h = 1e-5_dp
        call gyrofluid_electron_operators(b + h, e0, e1, e2)
        call gyrofluid_electron_operators(b - h, d0, d1, d2)
        call gyrofluid_electron_operators_jvp(b, 1.0_dp, df(1), df(2), df(3))
        call check('electron operators: tangent', maxval(abs(df - [e0 - d0, e1 - d1, e2 - d2] &
                                                            /(2*h))/abs(df)), 1e-8_dp)
        call gyrofluid_electron_operators_vjp(b, w(1), w(2), w(3), bbar)
        call check('electron operators: adjoint', abs(bbar - dot_product(w, df))/abs(bbar), &
                   1e-14_dp)
    end subroutine

    subroutine check(name, value, bound)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, bound
        if (value <= bound) return
        failures = failures + 1
        write (*, '(a,a,2es12.4)') 'FAIL ', name, value, bound
    end subroutine

    subroutine check_above(name, value, bound)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, bound
        if (value > bound) return
        failures = failures + 1
        write (*, '(a,a,2es12.4)') 'FAIL ', name, value, bound
    end subroutine
end program test_layer_gyrofluid_closure
