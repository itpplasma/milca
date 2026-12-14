!> Static nonlinear state of the gyrofluid layer at a prescribed field (stage
!> LG3 of docs/layer-gyrofluid.md): the residual is quadratic and its
!> tangent exact, the small-amplitude limit equals the linear response of
!> LG2, the Newton solution has a vanishing residual, and regression numbers
!> of the prototype.
program test_layer_gyrofluid_steady
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_layer_gyrofluid_linear
    use milca_layer_gyrofluid_shielding
    use milca_layer_gyrofluid_steady
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)
    real(dp), parameter :: half = 0.02_dp
    integer, parameter :: ne = 1, u = 2, t = 3, q = 4
    integer :: failures

    failures = 0
    call quadratic_residual()
    call unperturbed()
    call linear_limit()
    call amplitude_scaling()
    call solution_properties()
    call regression()
    call statuses()
    if (failures > 0) error stop 'test_layer_gyrofluid_steady failed'
    write (*, '(a)') 'test_layer_gyrofluid_steady passed'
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

    !> Options of the regression cases: classical term of the surface and
    !> diffusion of the mean.
    function options(s, n, harmonics, d_mean, d_parallel) result(o)
        type(lg_surface_t), intent(in) :: s
        integer, intent(in) :: n, harmonics
        real(dp), intent(in) :: d_mean, d_parallel
        type(lg_steady_options_t) :: o
        o%n = n; o%harmonics = harmonics; o%half = half
        o%tr%d_classical = lg_classical_diffusivity(s)
        o%d_mean = d_mean; o%d_mean_parallel = d_parallel
    end function

    !> Random state of a real field with decaying spectrum, of relative size
    !> `size` in the units of each moment.
    subroutine random_state(s, o, size, state)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_options_t), intent(in) :: o
        real(dp), intent(in) :: size
        type(lg_steady_state_t), intent(out) :: state
        real(dp) :: unit(7), vt, a, b
        integer :: l, h, f, k, status

        call lg_steady_zero(o, state, status)
        k = ubound(state%c, 1)
        vt = sqrt(s%te/s%me)
        unit = [s%n0, vt, s%te, s%n0*s%te*vt, s%te, s%n0, s%ti]
        do f = 1, 7
            do h = 0, o%harmonics
                do l = -k, k
                    call random_number(a); call random_number(b)
                    state%c(l, h, f) = size*unit(f)*cmplx(a - 0.5_dp, b - 0.5_dp, dp)*exp(-abs(l)/6.0_dp)
                end do
            end do
            do l = 1, k
                state%c(-l, 0, f) = conjg(state%c(l, 0, f))
            end do
            state%c(0, 0, f) = real(state%c(0, 0, f), dp)
        end do
    end subroutine

    !> Largest coefficient difference in the units of each moment.
    real(dp) function distance(s, a, b)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_state_t), intent(in) :: a, b
        real(dp) :: unit(7), vt
        integer :: f
        vt = sqrt(s%te/s%me)
        unit = [s%n0, vt, s%te, s%n0*s%te*vt, s%te, s%n0, s%ti]
        distance = 0
        do f = 1, 7
            distance = max(distance, maxval(abs(a%c(:, :, f) - b%c(:, :, f)))/unit(f))
        end do
    end function

    function combine(a, fb, b) result(c)
        type(lg_steady_state_t), intent(in) :: a, b
        real(dp), intent(in) :: fb
        type(lg_steady_state_t) :: c
        allocate (c%c, mold=a%c)
        c%c = a%c + fb*b%c
    end function

    subroutine quadratic_residual()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: a, v, zero, ra, rav, rv, r0, ja, j0, lhs, rhs, rp, rm, fd
        complex(dp), parameter :: bs = (3e-7_dp, -2e-7_dp)
        real(dp) :: w, eps
        integer :: status

        s = surface(); w = 0.95_dp*drift_n(s)
        o = options(s, 32, 2, 1.0_dp, 0.5_dp)
        o%tr%d_perp = 1e-3_dp; o%absorber_rate = 1e5_dp; o%absorber_start = 0.01_dp; o%inertia = 3
        call random_state(s, o, 1e-3_dp, a)
        call random_state(s, o, 1e-3_dp, v)
        call lg_steady_zero(o, zero, status)
        call lg_steady_residual(s, w, bs, o, a, ra, status)
        call check_status('residual', status, LG_OK)
        call lg_steady_residual(s, w, bs, o, combine(a, 1.0_dp, v), rav, status)
        call lg_steady_residual(s, w, bs, o, v, rv, status)
        call lg_steady_residual(s, w, bs, o, zero, r0, status)
        call lg_steady_tangent(s, w, bs, o, a, v, ja, status)
        call check_status('tangent', status, LG_OK)
        call lg_steady_tangent(s, w, bs, o, zero, v, j0, status)
        lhs = combine(combine(rav, -1.0_dp, ra), -1.0_dp, ja)
        rhs = combine(combine(rv, -1.0_dp, r0), -1.0_dp, j0)
        ! rates per second in moment units; the terms are of order 1e-3 x 1e7 /s
        call check('residual is quadratic', distance(s, lhs, rhs)/distance(s, rav, zero), 1e-12_dp)
        call check('tangent is not zero', 1e-3_dp/(distance(s, ja, zero)/distance(s, rav, zero) + 1e-300_dp), 1.0_dp)
        eps = 1e-4_dp
        call lg_steady_residual(s, w, bs, o, combine(a, eps, v), rp, status)
        call lg_steady_residual(s, w, bs, o, combine(a, -eps, v), rm, status)
        fd%c = (rp%c - rm%c)/(2*eps)
        call check('tangent against central differences', distance(s, fd, ja)/distance(s, ja, zero), 1e-7_dp)
    end subroutine

    subroutine unperturbed()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: zero, r
        integer :: status, steps
        real(dp) :: res

        s = surface()
        o = options(s, 32, 2, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, zero, status)
        call lg_steady_residual(s, 0.95_dp*drift_n(s), (0.0_dp, 0.0_dp), o, zero, r, status)
        call check('no field: unperturbed state has no residual', maxval(abs(r%c)), 0.0_dp)
        call lg_steady_solve(s, 0.95_dp*drift_n(s), (0.0_dp, 0.0_dp), o, zero, status, steps, res)
        call check_status('no field: solve', status, LG_OK)
        call check('no field: state stays zero', maxval(abs(zero%c)), 0.0_dp)
    end subroutine

    !> LG2 keeps all n radial modes, LG3 those up to n/3. With D_perp = 1e-2
    !> m^2/s the dropped modes carry nothing at n = 256 (the difference is
    !> 2e-2 at n = 64 and 1e-6 at n = 128).
    subroutine linear_limit()
        integer, parameter :: n = 256
        complex(dp), parameter :: bs = (6e-13_dp, 8e-13_dp)
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state
        real(dp) :: x(n), y(n), w, res
        complex(dp) :: phi(n), jpar(n), moments(n, 4), a(n)
        integer :: status, steps, f

        s = surface(); w = 0.95_dp*drift_n(s)
        o = options(s, n, 1, 1.0_dp, 1.0_dp)
        o%tr%d_perp = 1e-2_dp
        call lg_transport_response(s, w, half, n, o%tr, x, phi, jpar, status, moments)
        call lg_steady_zero(o, state, status)
        call lg_steady_solve(s, w, bs, o, state, status, steps, res)
        call check_status('linear limit: solve', status, LG_OK)
        do f = 1, 4
            call lg_steady_harmonic(o, state, f, 1, y, a)
            call check('linear limit: first harmonic equals LG2', &
                       maxval(abs(a/bs - moments(:, f)))/maxval(abs(moments(:, f))), 1e-10_dp)
        end do
        call check('linear limit: grid', maxval(abs(x - y)), 1e-15_dp)
        call check('linear limit: current', abs(lg_steady_current(s, o, state, half/2)/bs &
            - lg_layer_current(x, jpar, half/2))/abs(lg_layer_current(x, jpar, half/2)), 1e-10_dp)
    end subroutine

    subroutine amplitude_scaling()
        integer, parameter :: n = 64
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: one, two
        real(dp) :: x(n), w, res
        complex(dp) :: a1(n), a2(n)
        integer :: status, steps

        s = surface(); w = 0.95_dp*drift_n(s)
        o = options(s, n, 2, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, one, status); call lg_steady_zero(o, two, status)
        call lg_steady_solve(s, w, (1e-9_dp, 0.0_dp), o, one, status, steps, res)
        call lg_steady_solve(s, w, (2e-9_dp, 0.0_dp), o, two, status, steps, res)
        call lg_steady_harmonic(o, one, u, 2, x, a1)
        call lg_steady_harmonic(o, two, u, 2, x, a2)
        call check('second harmonic scales with B_s^2', maxval(abs(a2 - 4*a1))/maxval(abs(a2)), 1e-2_dp)
        call check('second harmonic is there', 1e-30_dp/maxval(abs(a2)), 1.0_dp)
        call check('mean gradient scales with B_s^2', abs(lg_steady_mean_gradient(o, two, ne) &
            /lg_steady_mean_gradient(o, one, ne) - 4), 4e-2_dp)
    end subroutine

    subroutine solution_properties()
        integer, parameter :: n = 64
        complex(dp), parameter :: bs = (1e-6_dp, 0.0_dp)
        real(dp), parameter :: alpha = 0.7_dp
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state, shifted, zero, r, r0
        real(dp) :: x(n), w, res, worst, top, gap
        complex(dp) :: a(n), b(n)
        integer :: status, steps, h, f

        s = surface(); w = 0.95_dp*drift_n(s)
        o = options(s, n, 2, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, state, status); call lg_steady_zero(o, zero, status)
        call lg_steady_solve(s, w, bs, o, state, status, steps, res)
        call check_status('solve', status, LG_OK)
        call lg_steady_residual(s, w, bs, o, state, r, status)
        call lg_steady_residual(s, w, bs, o, zero, r0, status)
        call check('residual of the solution', distance(s, r, zero)/distance(s, r0, zero), 1e-9_dp)
        call check('reported residual', res, 1e-9_dp)
        call check('mean at l = 0 stays zero', maxval(abs(state%c(0, 0, :))), 0.0_dp)
        call lg_steady_solve(s, w, bs, o, state, status, steps, res)
        call check('restart from the solution takes one step', real(steps, dp), 1.0_dp)
        ! translation in y: B_s e^{i alpha} gives A_h e^{i h alpha}
        call lg_steady_zero(o, shifted, status)
        call lg_steady_solve(s, w, bs*exp(iu*alpha), o, shifted, status, steps, res)
        ! relative to the largest harmonic of each moment: the weak harmonics
        ! are known to the round-off of the solve only
        worst = 0
        do f = 1, 7
            top = 0; gap = 0
            do h = 0, 2
                call lg_steady_harmonic(o, state, f, h, x, a)
                call lg_steady_harmonic(o, shifted, f, h, x, b)
                top = max(top, maxval(abs(a)))
                gap = max(gap, maxval(abs(b - a*exp(iu*h*alpha))))
            end do
            worst = max(worst, gap/top)
        end do
        call check('translation in y', worst, 1e-8_dp)
    end subroutine

    subroutine regression()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o

        s = surface()
        o = options(s, 64, 2, 1.0_dp, 1.0_dp)
        call anchor('H = 2, 1e-6 T', 0.95_dp, o, 1e-6_dp, &
            (-1.396191727834e7_dp, -9.326446949233e6_dp), (-1.388090218909e7_dp, -9.287482194845e6_dp), &
            -1.040653836530e-4_dp, -1.106745421571e-4_dp, -4.082852688196e-1_dp, &
            (-8.435768473280e0_dp, 4.394983056979e2_dp), (-1.282527353013e2_dp, 4.400061218123e2_dp))
        o = options(s, 64, 4, 1.0_dp, 1.0_dp)
        call anchor('H = 4, 2e-6 T', 0.95_dp, o, 2e-6_dp, &
            (-1.794425641480e7_dp, -9.982644599197e6_dp), (-1.785276470398e7_dp, -9.948239271782e6_dp), &
            -5.287291472647e-4_dp, -6.168762066368e-4_dp, -2.080239042955e0_dp, &
            (2.691676281858e1_dp, 8.335773860660e2_dp), (-4.383669333706e2_dp, 1.704778898885e3_dp))
        o = options(s, 64, 2, 1.0_dp, 1.0_dp)
        o%absorber_rate = 1e5_dp; o%absorber_start = 0.01_dp; o%inertia = 98.5_dp; o%tr%d_perp = 1e-3_dp
        call anchor('absorber, M, D_perp', 0.95_dp, o, 1e-6_dp, &
            (-2.725750934027e7_dp, -8.556998797138e6_dp), (-2.717665166316e7_dp, -8.732552852708e6_dp), &
            -2.382226083424e-4_dp, -3.093084586002e-4_dp, -1.376647099339e-3_dp, &
            (-6.646168097338e2_dp, 2.834324468335e2_dp), (-4.911609760131e1_dp, 2.546226456724e2_dp))
        o = options(s, 64, 2, 0.3_dp, 0.1_dp)
        call anchor('lambda = 0.5', 0.5_dp, o, 1e-6_dp, &
            (-3.122175850548e7_dp, -2.556227402472e7_dp), (-3.097023691356e7_dp, -2.518550137639e7_dp), &
            -6.351923313621e-4_dp, -8.036789892636e-4_dp, -2.604177694536e0_dp, &
            (5.754746772442e2_dp, 1.146379601181e3_dp), (7.615489460242e1_dp, 3.635953920542e2_dp))
    end subroutine

    subroutine anchor(label, lam, o, bs, i5, ic, dne, dt, dvy, u1, u2)
        character(*), intent(in) :: label
        real(dp), intent(in) :: lam, bs, dne, dt, dvy
        type(lg_steady_options_t), intent(in) :: o
        complex(dp), intent(in) :: i5, ic, u1, u2
        real(dp), parameter :: tol = 1e-7_dp
        type(lg_surface_t) :: s
        type(lg_steady_state_t) :: state
        real(dp) :: x(o%n), res
        complex(dp) :: a(o%n)
        integer :: status, steps, at

        s = surface(); at = o%n/2 + 3
        call lg_steady_zero(o, state, status)
        call lg_steady_solve(s, lam*drift_n(s), cmplx(bs, 0.0_dp, dp), o, state, status, steps, res)
        call check_status(label//': solve', status, LG_OK)
        call check(label//': current over 5 mm', abs(lg_steady_current(s, o, state, 5e-3_dp)/bs - i5)/abs(i5), tol)
        call check(label//': current over L/2', abs(lg_steady_current(s, o, state, half/2)/bs - ic)/abs(ic), tol)
        call check(label//': mean N_e gradient', abs(lg_steady_mean_gradient(o, state, ne)/s%dn/dne - 1), tol)
        call check(label//': mean T gradient', abs(lg_steady_mean_gradient(o, state, t)/s%dte/dt - 1), tol)
        call check(label//': mean flow', abs(lg_steady_mean_flow(s, o, state)/dvy - 1), tol)
        call lg_steady_harmonic(o, state, u, 1, x, a)
        call check(label//': u, harmonic 1', abs(a(at) - u1)/abs(u1), tol)
        call lg_steady_harmonic(o, state, u, 2, x, a)
        call check(label//': u, harmonic 2', abs(a(at) - u2)/abs(u2), tol)
    end subroutine

    subroutine statuses()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o, bad
        type(lg_steady_state_t) :: state
        real(dp) :: w, res
        integer :: status, steps

        s = surface(); w = 0.95_dp*drift_n(s)
        o = options(s, 32, 1, 1.0_dp, 1.0_dp)
        bad = o; bad%n = 6
        call lg_steady_zero(bad, state, status)
        call check_status('n too small', status, LG_BAD_INPUT)
        bad = o; bad%harmonics = 0
        call lg_steady_zero(bad, state, status)
        call check_status('no harmonic', status, LG_BAD_INPUT)
        bad = o; bad%d_mean = -1
        call lg_steady_zero(o, state, status)
        call lg_steady_solve(s, w, (1e-7_dp, 0.0_dp), bad, state, status, steps, res)
        call check_status('negative diffusivity', status, LG_BAD_INPUT)
        bad = o; bad%inertia = 0.5_dp
        call lg_steady_solve(s, w, (1e-7_dp, 0.0_dp), bad, state, status, steps, res)
        call check_status('inertia factor below 1', status, LG_BAD_INPUT)
        bad = o; bad%absorber_rate = 1e5_dp; bad%absorber_start = 2*half
        call lg_steady_solve(s, w, (1e-7_dp, 0.0_dp), bad, state, status, steps, res)
        call check_status('absorber outside the window', status, LG_BAD_INPUT)
        call lg_steady_solve(s, 0.0_dp, (1e-7_dp, 0.0_dp), o, state, status, steps, res)
        call check_status('zero frequency', status, LG_BAD_INPUT)
        bad = options(s, 64, 2, 1.0_dp, 1.0_dp); bad%max_steps = 1
        call lg_steady_zero(bad, state, status)
        call lg_steady_solve(s, w, (1e-6_dp, 0.0_dp), bad, state, status, steps, res)
        call check_status('iteration limit', status, LG_NOT_CONVERGED)
    end subroutine

    subroutine check(label, value, bound)
        character(*), intent(in) :: label
        real(dp), intent(in) :: value, bound
        if (value <= bound) return
        failures = failures + 1
        write (*, '(a,a,a,es10.3,a,es10.3)') 'FAIL ', label, ': ', value, ' > ', bound
    end subroutine

    subroutine check_status(label, status, expected)
        character(*), intent(in) :: label
        integer, intent(in) :: status, expected
        if (status == expected) return
        failures = failures + 1
        write (*, '(a,a,a,i0,a,i0)') 'FAIL ', label, ': status ', status, ', expected ', expected
    end subroutine
end program test_layer_gyrofluid_steady
