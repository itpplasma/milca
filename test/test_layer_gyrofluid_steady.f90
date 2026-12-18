!> Static nonlinear state of the gyrofluid layer at a prescribed field (stage
!> LG3 of docs/layer-gyrofluid.md): the residual is quadratic and its
!> tangent exact, the small-amplitude limit equals the linear response of
!> LG2, the Newton solution has a vanishing residual, and stored
!> regression numbers. Stage LG4: the state matched to an outer solution and
!> the growth rates of its perturbations.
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
    if (command_argument_count() > 0) then
        call single_case()
        stop
    end if
    call quadratic_residual()
    call unperturbed()
    call linear_limit()
    call amplitude_scaling()
    call solution_properties()
    call regression()
    call matched_linear_limit()
    call matched_state()
    call matched_regression()
    call growth_rates()
    call stiff_mean()
    call stiff_mean_flux_balance()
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
        complex(dp), parameter :: dbs = (-1e-7_dp, 4e-7_dp)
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
        ! derivative with respect to the field
        call lg_steady_tangent(s, w, bs, o, a, zero, ja, status, dbs)
        ! the residual is linear in the field: a step of full size is exact
        call lg_steady_residual(s, w, bs + dbs, o, a, rp, status)
        call lg_steady_residual(s, w, bs - dbs, o, a, rm, status)
        fd%c = (rp%c - rm%c)/2
        call check('field tangent is not zero', 1e-6_dp/(distance(s, ja, zero)/distance(s, rav, zero) + 1e-300_dp), 1.0_dp)
        call check('field tangent against differences', distance(s, fd, ja)/distance(s, ja, zero), 1e-10_dp)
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

    subroutine matched_linear_limit()
        integer, parameter :: n = 256
        complex(dp), parameter :: b_full = (6e-12_dp, 8e-12_dp)
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state
        real(dp) :: w, res
        complex(dp) :: bs, shield, delta_layer, i_central
        integer :: status, steps

        s = surface(); w = 0.95_dp*drift_n(s)
        o = options(s, n, 1, 1.0_dp, 1.0_dp)
        o%tr%d_perp = 1e-2_dp
        call lg_shielding(s, w, half, n, o%tr, -2*abs(s%ks), shield, delta_layer, i_central, status)
        call lg_steady_zero(o, state, status)
        call lg_steady_solve_matched(s, w, b_full, -2*abs(s%ks), o, state, bs, status, steps, res)
        call check_status('matched linear limit: solve', status, LG_OK)
        call check('matched linear limit: B_s/B_full equals S of LG2', abs(bs/b_full - shield)/abs(shield), 1e-10_dp)
    end subroutine

    subroutine matched_state()
        integer, parameter :: n = 64
        complex(dp), parameter :: b_full = (1.5e-5_dp, 0.0_dp)
        real(dp), parameter :: mu0 = 4e-7_dp*pi
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state, fixed
        real(dp) :: w, res, delta
        complex(dp) :: bs, relation
        integer :: status, steps

        s = surface(); w = 0.95_dp*drift_n(s); delta = -2*abs(s%ks)
        o = options(s, n, 2, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, state, status)
        call lg_steady_solve_matched(s, w, b_full, delta, o, state, bs, status, steps, res)
        call check_status('matched: solve', status, LG_OK)
        ! B_s = B_full + Delta_layer B_s/Delta'_0, Delta_layer B_s = -i mu0 k_s I_c
        relation = b_full - iu*mu0*s%ks*lg_steady_current(s, o, state, half/2)/delta
        call check('matched: constant-psi relation', abs(bs - relation)/abs(bs), 1e-12_dp)
        call check('matched: field is shielded', abs(bs/b_full), 0.2_dp)
        call lg_steady_zero(o, fixed, status)
        call lg_steady_solve(s, w, bs, o, fixed, status, steps, res)
        call check('matched: same state at fixed B_s', distance(s, fixed, state)/distance(s, state, combine(state, -1.0_dp, state)), 1e-8_dp)
    end subroutine

    subroutine matched_regression()
        call matched_one(0.95_dp, 2, 1.5e-5_dp, (5.140963153004e-2_dp, 6.885517464135e-2_dp))
        call matched_one(0.95_dp, 4, 3e-5_dp, (3.830192729465e-2_dp, 6.136877911827e-2_dp))
        call matched_one(0.5_dp, 2, 2e-5_dp, (2.536372598706e-2_dp, 2.898339756875e-2_dp))
    end subroutine

    subroutine matched_one(lam, harmonics, b_full, expected)
        real(dp), intent(in) :: lam, b_full
        integer, intent(in) :: harmonics
        complex(dp), intent(in) :: expected
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state
        real(dp) :: res
        complex(dp) :: bs
        integer :: status, steps

        s = surface()
        o = options(s, 64, harmonics, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, state, status)
        call lg_steady_solve_matched(s, lam*drift_n(s), cmplx(b_full, 0.0_dp, dp), -2*abs(s%ks), o, &
                                     state, bs, status, steps, res)
        call check_status('matched regression: solve', status, LG_OK)
        call check('matched regression: S', abs(bs/b_full - expected)/abs(expected), 1e-7_dp)
    end subroutine

    subroutine growth_rates()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state, zero, jm
        type(lg_steady_state_t), allocatable :: modes(:, :)
        complex(dp), allocatable :: spectrum(:)
        real(dp) :: g1, f1, g2, f2, res, harmonic
        integer :: status, steps, growing

        s = surface()
        o = options(s, 64, 2, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, state, status)
        call lg_steady_growth(s, 0.95_dp*drift_n(s), (0.0_dp, 0.0_dp), o, state, g1, f1, growing, status)
        call check_status('growth: unperturbed', status, LG_OK)
        call lg_steady_growth(s, 1.5_dp*drift_n(s), (0.0_dp, 0.0_dp), o, state, g2, f2, growing, status)
        call check('growth does not depend on the rotation', abs(g2/g1 - 1), 1e-8_dp)
        harmonic = abs(f2 - f1)/(0.55_dp*abs(drift_n(s)))
        call check('frequency shifts by a harmonic of the rotation', abs(harmonic - nint(harmonic)), 1e-8_dp)
        call check('that harmonic is 1 or 2', abs(harmonic - 1.5_dp), 0.6_dp)
        call check('growth, unperturbed (stored)', abs(g1/2.2849431844e3_dp - 1), 1e-6_dp)
        call check('frequency, unperturbed (stored)', abs(f1/8.7886923897e4_dp - 1), 1e-6_dp)
        call lg_steady_solve(s, 0.95_dp*drift_n(s), (1e-6_dp, 0.0_dp), o, state, status, steps, res)
        call lg_steady_growth(s, 0.95_dp*drift_n(s), (1e-6_dp, 0.0_dp), o, state, g1, f1, growing, status)
        call check('growth at 1e-6 T (stored)', abs(g1/2.2720107784e3_dp - 1), 1e-6_dp)
        call check('frequency at 1e-6 T (stored)', abs(f1/8.7941715676e4_dp - 1), 1e-6_dp)
        call check('number of growing eigenvalues at 1e-6 T', abs(real(growing - 206, dp)), 0.0_dp)
        ! eigenvector m1 + i m2 of the fastest mode: J m1 = Re(gamma) m1 - Im(gamma) m2
        call lg_steady_growth(s, 0.95_dp*drift_n(s), (1e-6_dp, 0.0_dp), o, state, g2, f2, growing, status, &
            spectrum, [cmplx(g1, f1, dp)], modes)
        call check_status('growth with modes', status, LG_OK)
        call check('spectrum holds the fastest eigenvalue', abs(maxval(real(spectrum, dp))/g1 - 1), 1e-12_dp)
        call lg_steady_zero(o, zero, status)
        call lg_steady_tangent(s, 0.95_dp*drift_n(s), (1e-6_dp, 0.0_dp), o, state, modes(1, 1), jm, status)
        call check('mode is an eigenvector of the tangent', distance(s, jm, &
            combine(combine(zero, g1, modes(1, 1)), -f1, modes(2, 1)))/(f1*distance(s, modes(1, 1), zero)), 1e-8_dp)
        o = options(s, 64, 4, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, state, status)
        call lg_steady_solve(s, 0.95_dp*drift_n(s), (2e-6_dp, 0.0_dp), o, state, status, steps, res)
        call lg_steady_growth(s, 0.95_dp*drift_n(s), (2e-6_dp, 0.0_dp), o, state, g1, f1, growing, status)
        call check('growth at 2e-6 T, H = 4 (stored)', abs(g1/4.8394994127e3_dp - 1), 1e-6_dp)
        call check('frequency at 2e-6 T, H = 4 (stored)', abs(f1/1.3692399808e5_dp - 1), 1e-6_dp)
    end subroutine

    !> Gradient-driven diffusion of the mean: the term on a density ripple
    !> against its closed form, s = 0 against the constant D_a, and the
    !> tangent against differences.
    subroutine stiff_mean()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o, base
        type(lg_steady_state_t) :: a, v, r0, r1, ja, rp, rm, fd, zero
        complex(dp), parameter :: bs = (3e-7_dp, -2e-7_dp)
        real(dp), parameter :: d_mean = 0.7_dp
        complex(dp) :: expected
        real(dp) :: w, k1, e, eps
        integer :: status

        s = surface(); w = 0.95_dp*drift_n(s)
        base = options(s, 32, 2, d_mean, 0.5_dp)
        call lg_steady_zero(base, a, status)
        call lg_steady_zero(base, zero, status)
        ! <N_e> = 2 A cos(k1 x): g/g0 = 1 + e sin(k1 x), e = -2 A k1/g0
        k1 = pi/half
        a%c(1, 0, ne) = 2e-3_dp*s%n0; a%c(-1, 0, ne) = a%c(1, 0, ne)
        e = -2*real(a%c(1, 0, ne), dp)*k1/s%dn
        o = base; o%mean_stiffness = 2
        call lg_steady_residual(s, w, (0.0_dp, 0.0_dp), base, a, r0, status)
        call lg_steady_residual(s, w, (0.0_dp, 0.0_dp), o, a, r1, status)
        call check_status('stiff mean: residual', status, LG_OK)
        ! d/dx of D g0 [(1 + e S)^3 - (1 + e S)], S = sin(k1 x): harmonic 2 from 3 e^2 S^2
        expected = -1.5_dp*iu*d_mean*s%dn*e**2*k1
        call check('stiff mean: density, harmonic 2', abs(r1%c(2, 0, ne) - r0%c(2, 0, ne) - expected)/abs(expected), 1e-10_dp)
        ! d/dx of D dte [(1 + e S)^2 - 1]: harmonic 2 from e^2 S^2
        expected = -0.5_dp*iu*d_mean*s%dte*e**2*k1
        call check('stiff mean: temperature, harmonic 2', abs(r1%c(2, 0, t) - r0%c(2, 0, t) - expected)/abs(expected), 1e-10_dp)
        call check('stiff mean: no change of the harmonics of y', maxval(abs(r1%c(:, 1:, :) - r0%c(:, 1:, :))), 0.0_dp)
        o = base; o%mean_stiffness = 0; o%mean_floor = 0.3_dp
        call lg_steady_residual(s, w, bs, o, a, r1, status)
        call lg_steady_residual(s, w, bs, base, a, r0, status)
        call check('stiff mean: s = 0 is the constant D_a', distance(s, r1, r0), 0.0_dp)
        o = base; o%mean_stiffness = 1.5_dp; o%mean_floor = 0.1_dp
        o%absorber_rate = 1e5_dp; o%absorber_start = 0.01_dp
        call random_state(s, o, 1e-4_dp, a)
        call random_state(s, o, 1e-4_dp, v)
        call lg_steady_tangent(s, w, bs, o, a, v, ja, status)
        call check_status('stiff mean: tangent', status, LG_OK)
        eps = 1e-4_dp
        call lg_steady_residual(s, w, bs, o, combine(a, eps, v), rp, status)
        call lg_steady_residual(s, w, bs, o, combine(a, -eps, v), rm, status)
        allocate (fd%c, mold=rp%c)
        fd%c = (rp%c - rm%c)/(2*eps)
        call check('stiff mean: tangent against central differences', distance(s, fd, ja)/distance(s, ja, zero), 1e-7_dp)
        o = base; o%mean_stiffness = -1
        call lg_steady_residual(s, w, bs, o, a, r1, status)
        call check_status('stiff mean: negative stiffness', status, LG_BAD_INPUT)
        o = base; o%mean_stiffness = 1; o%mean_floor = 1
        call lg_steady_residual(s, w, bs, o, a, r1, status)
        call check_status('stiff mean: floor of 1', status, LG_BAD_INPUT)
        o = base; o%mean_stiffness = 1; s%dn = 0
        call lg_steady_residual(s, w, bs, o, a, r1, status)
        call check_status('stiff mean: no background gradient', status, LG_BAD_INPUT)
    end subroutine

    !> At small amplitude the flux of the perturbation is the same with and
    !> without stiffness, so the change of the mean density gradient is
    !> 1/(1 + s) of its change at constant D_a.
    subroutine stiff_mean_flux_balance()
        integer, parameter :: n = 64
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: constant, stiff
        real(dp) :: w, res
        integer :: status, steps

        s = surface(); w = 0.95_dp*drift_n(s)
        o = options(s, n, 2, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, constant, status); call lg_steady_zero(o, stiff, status)
        call lg_steady_solve(s, w, (2e-9_dp, 0.0_dp), o, constant, status, steps, res)
        o%mean_stiffness = 2
        call lg_steady_solve(s, w, (2e-9_dp, 0.0_dp), o, stiff, status, steps, res)
        call check_status('flux balance: solve', status, LG_OK)
        call check('flux balance: gradient change is 1/(1 + s)', abs(3*lg_steady_mean_gradient(o, stiff, ne) &
            /lg_steady_mean_gradient(o, constant, ne) - 1), 1e-3_dp)
    end subroutine

    subroutine statuses()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o, bad
        type(lg_steady_state_t) :: state
        real(dp) :: w, res
        complex(dp) :: bs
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
        o = options(s, 32, 1, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, state, status)
        call lg_steady_solve_matched(s, w, (1e-7_dp, 0.0_dp), 0.0_dp, o, state, bs, status, steps, res)
        call check_status('matching without Delta', status, LG_BAD_INPUT)
        bad = o; bad%n = 30
        call lg_steady_zero(bad, state, status)
        call lg_steady_solve_matched(s, w, (1e-7_dp, 0.0_dp), -24.0_dp, bad, state, bs, status, steps, res)
        call check_status('matching, n not a multiple of 4', status, LG_BAD_INPUT)
    end subroutine

    !> Arguments n, harmonics, lambda, B_full [T]: matched state on the
    !> reference surface with Delta'_0 = -2 |k_s|, D_e and D_a = 1 m^2/s.
    subroutine single_case()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state
        character(64) :: arg
        real(dp) :: lam, b_full, res
        complex(dp) :: bs
        integer :: n, harmonics, status, steps, clock0, clock1, rate

        call get_command_argument(1, arg); read (arg, *) n
        call get_command_argument(2, arg); read (arg, *) harmonics
        call get_command_argument(3, arg); read (arg, *) lam
        call get_command_argument(4, arg); read (arg, *) b_full
        s = surface()
        o = options(s, n, harmonics, 1.0_dp, 1.0_dp)
        call lg_steady_zero(o, state, status)
        call system_clock(clock0, rate)
        call lg_steady_solve_matched(s, lam*drift_n(s), cmplx(b_full, 0.0_dp, dp), -2*abs(s%ks), o, state, &
                                     bs, status, steps, res)
        call system_clock(clock1)
        write (*, '(a,i0,a,i0,a,f6.3,a,es10.3,a,i0,a,i0,a,es9.2,a,2es19.11,a,es12.5,a,f8.1,a)') &
            'n ', n, ' H ', harmonics, ' lambda ', lam, ' B_full ', b_full, ' status ', status, ' steps ', steps, &
            ' residual ', res, ' S ', bs/b_full, ' dNe/dn ', lg_steady_mean_gradient(o, state, ne)/s%dn, &
            ' wall ', real(clock1 - clock0, dp)/rate, ' s'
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
