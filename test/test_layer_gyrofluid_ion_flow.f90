!> Parallel ion flow in the static state of the gyrofluid layer (stage LG5
!> of docs/layer-gyrofluid.md): three ion moments U, T_par, Q beside the
!> seven of LG3. The added terms against their formulas for states with one
!> radial mode, the exact tangent, the friction, the current of the ion
!> flow and the Newton solution.
program test_layer_gyrofluid_ion_flow
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_layer_gyrofluid_linear
    use milca_layer_gyrofluid_shielding
    use milca_layer_gyrofluid_steady
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)
    real(dp), parameter :: half = 0.02_dp
    integer, parameter :: ne = 1, u = 2, ni = 6, ui = 8, tp = 9, qi = 10, nm = 10
    integer :: failures

    failures = 0
    call state_size()
    call unperturbed()
    call direct_terms()
    call landau_term()
    call tangent()
    call ion_current()
    call solution()
    if (failures > 0) error stop 'test_layer_gyrofluid_ion_flow failed'
    write (*, '(a)') 'test_layer_gyrofluid_ion_flow passed'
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

    function options(s, n, harmonics) result(o)
        type(lg_surface_t), intent(in) :: s
        integer, intent(in) :: n, harmonics
        type(lg_steady_options_t) :: o
        o%n = n; o%harmonics = harmonics; o%half = half
        o%tr%d_classical = lg_classical_diffusivity(s)
        o%d_mean = 1; o%d_mean_parallel = 2
        o%ion_flow = .true.; o%ion_collision_rate = 3e3_dp
    end function

    function units(s) result(unit)
        type(lg_surface_t), intent(in) :: s
        real(dp) :: unit(nm), vt, vi
        vt = sqrt(s%te/s%me); vi = sqrt(s%ti/s%mi)
        unit = [s%n0, vt, s%te, s%n0*s%te*vt, s%te, s%n0, s%ti, vi, s%ti, s%n0*s%ti*vi]
    end function

    subroutine random_state(s, o, size, state)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_options_t), intent(in) :: o
        real(dp), intent(in) :: size
        type(lg_steady_state_t), intent(out) :: state
        real(dp) :: unit(nm), a, b
        integer :: l, h, f, k, status

        call lg_steady_zero(o, state, status)
        k = ubound(state%c, 1)
        unit = units(s)
        do f = 1, nm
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

    real(dp) function distance(s, a, b)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_state_t), intent(in) :: a, b
        real(dp) :: unit(nm)
        integer :: f
        unit = units(s)
        distance = 0
        do f = 1, nm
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

    subroutine state_size()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: state
        integer :: status

        s = surface()
        o = options(s, 32, 2)
        call lg_steady_zero(o, state, status)
        call check_status('zero state', status, LG_OK)
        call check('ten moments', real(abs(size(state%c, 3) - nm), dp), 0.0_dp)
        o%ion_flow = .false.
        call lg_steady_zero(o, state, status)
        call check('seven moments without ion flow', real(abs(size(state%c, 3) - 7), dp), 0.0_dp)
        o = options(s, 32, 2); o%ion_collision_rate = -1
        call lg_steady_zero(o, state, status)
        call check_status('negative ion collision rate', status, LG_BAD_INPUT)
        o = options(s, 32, 2); o%ion_landau = -1
        call lg_steady_zero(o, state, status)
        call check_status('negative Landau coefficient', status, LG_BAD_INPUT)
    end subroutine

    subroutine unperturbed()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: zero, r
        integer :: status

        s = surface()
        o = options(s, 32, 2)
        call lg_steady_zero(o, zero, status)
        call lg_steady_residual(s, 0.95_dp*drift_n(s), (0.0_dp, 0.0_dp), o, zero, r, status)
        call check_status('no field: residual', status, LG_OK)
        call check('no field: unperturbed state has no residual', maxval(abs(r%c)), 0.0_dp)
    end subroutine

    !> Without shear grad_par f = (B_x/B0) df/dx. A state with one radial
    !> mode l of the y-average of one ion moment: residual of the first
    !> harmonic and of the y-average against the formulas.
    subroutine direct_terms()
        integer, parameter :: l = 3
        complex(dp), parameter :: bs = (3e-5_dp, -2e-5_dp), amp = (0.3_dp, 0.4_dp)
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: zero, a, r, r0
        real(dp) :: unit(nm), w, kx, rate
        complex(dp) :: par, c
        integer :: status

        s = surface(); s%dkpar = 0
        w = 0.95_dp*drift_n(s)
        o = options(s, 32, 2)
        unit = units(s)
        kx = pi*l/half
        ! coefficient of harmonic 1 of grad_par of exp(i kx x) with unit amplitude
        par = bs/(2*s%b0)*iu*kx
        call lg_steady_zero(o, zero, status)
        call lg_steady_residual(s, w, bs, o, zero, r0, status)
        call check('background: force on the ion flow', abs(r0%c(0, 1, ui) + bs/(2*s%b0)*(-qe*w*s%b0/s%ks &
            + (s%ti*s%dn + s%n0*s%dti)/s%n0)/s%mi)/abs(r0%c(0, 1, ui)), 1e-12_dp)
        call check('background: ion heat flux', abs(r0%c(0, 1, qi) + 3*(s%n0*s%ti/s%mi)*bs/(2*s%b0)*s%dti) &
            /abs(r0%c(0, 1, qi)), 1e-12_dp)

        call lg_steady_zero(o, a, status)
        c = amp*unit(tp); a%c(l, 0, tp) = c; a%c(-l, 0, tp) = conjg(c)
        call lg_steady_residual(s, w, bs, o, a, r, status)
        r%c = r%c - r0%c
        call check('T_par: force on U', abs(r%c(l, 1, ui) + par*c/s%mi)/abs(r%c(l, 1, ui)), 1e-12_dp)
        call check('T_par: heat flux', abs(r%c(l, 1, qi) + 3*(s%n0*s%ti/s%mi)*par*c)/abs(r%c(l, 1, qi)), 1e-12_dp)
        call check('T_par: diffusion of the mean', abs(r%c(l, 0, tp) + o%d_mean*kx**2*c)/abs(r%c(l, 0, tp)), 1e-12_dp)
        call check('T_par: no other term', maxval(abs(r%c(:, :, [ne, ni])))/unit(ne)/abs(w), 1e-12_dp)

        call lg_steady_zero(o, a, status)
        c = amp*unit(ui); a%c(l, 0, ui) = c; a%c(-l, 0, ui) = conjg(c)
        call lg_steady_residual(s, w, bs, o, a, r, status)
        r%c = r%c - r0%c
        call check('U: compression in N', abs(r%c(l, 1, ni) + s%n0*par*c)/abs(r%c(l, 1, ni)), 1e-12_dp)
        call check('U: compression in T_par', abs(r%c(l, 1, tp) + 2*s%ti*par*c)/abs(r%c(l, 1, tp)), 1e-12_dp)
        rate = o%d_mean_parallel*kx**2 + s%me/s%mi*s%nu
        call check('U: friction and diffusion of the mean', abs(r%c(l, 0, ui) + rate*c)/abs(r%c(l, 0, ui)), 1e-12_dp)
        call check('U: friction on the electrons', abs(r%c(l, 0, u) - s%nu*c)/abs(r%c(l, 0, u)), 1e-12_dp)

        call lg_steady_zero(o, a, status)
        c = amp*unit(u); a%c(l, 0, u) = c; a%c(-l, 0, u) = conjg(c)
        call lg_steady_residual(s, w, bs, o, a, r, status)
        r%c = r%c - r0%c
        call check('u: friction on the ions', abs(r%c(l, 0, ui) - s%me/s%mi*s%nu*c)/abs(r%c(l, 0, ui)), 1e-12_dp)

        call lg_steady_zero(o, a, status)
        c = amp*unit(qi); a%c(l, 0, qi) = c; a%c(-l, 0, qi) = conjg(c)
        call lg_steady_residual(s, w, bs, o, a, r, status)
        r%c = r%c - r0%c
        call check('Q: heat flux in T_par', abs(r%c(l, 1, tp) + par*c/s%n0)/abs(r%c(l, 1, tp)), 1e-12_dp)
        rate = o%d_mean_parallel*kx**2 + 3*o%ion_collision_rate
        call check('Q: collisions and diffusion of the mean', abs(r%c(l, 0, qi) + rate*c)/abs(r%c(l, 0, qi)), 1e-12_dp)
    end subroutine

    !> With shear the heat flux is damped at 4 alpha |k_par(x)| v_Ti, k_par
    !> the periodised one of LG1: y-average of the residual of a y-averaged Q
    !> against the sum over the grid.
    subroutine landau_term()
        integer, parameter :: n = 48, l = 2
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: a, r
        real(dp) :: x, q, rate, kx, error, scale
        complex(dp) :: c, expected
        integer :: status, j, lp

        s = surface()
        o = options(s, n, 1)
        o%ion_collision_rate = 0; o%d_mean_parallel = 0; o%ion_landau = 0.445_dp
        call lg_steady_zero(o, a, status)
        c = (0.3_dp, 0.4_dp)*s%n0*s%ti*sqrt(s%ti/s%mi)
        a%c(l, 0, qi) = c; a%c(-l, 0, qi) = conjg(c)
        call lg_steady_residual(s, 0.95_dp*drift_n(s), (0.0_dp, 0.0_dp), o, a, r, status)
        error = 0; scale = 0
        do lp = lbound(r%c, 1), ubound(r%c, 1)
            if (lp == 0) cycle
            kx = pi*lp/half
            expected = 0
            do j = 1, n
                x = (j - 1 - n/2)*(2*half/n)
                q = 2*real(c*exp(iu*pi*l*x/half), dp)
                rate = 4*o%ion_landau*abs(s%dkpar*half/pi*sin(pi*x/half))*sqrt(s%ti/s%mi)
                expected = expected - rate*q*exp(-iu*kx*x)/n
            end do
            error = max(error, abs(r%c(lp, 0, qi) - expected))
            scale = max(scale, abs(expected))
        end do
        call check('Landau damping of Q', error/scale, 1e-12_dp)
        call check('Landau damping is there', 1e-3_dp*abs(c)/scale, 1.0_dp)
        o%ion_landau = 0
        call lg_steady_residual(s, 0.95_dp*drift_n(s), (0.0_dp, 0.0_dp), o, a, r, status)
        call check('no damping without the coefficient', maxval(abs(r%c(1:, 0, qi)))/scale, 1e-14_dp)
    end subroutine

    subroutine tangent()
        real(dp), parameter :: eps = 1e-4_dp
        complex(dp), parameter :: bs = (3e-5_dp, -2e-5_dp), dbs = (1e-5_dp, 2e-5_dp)
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: a, v, zero, ra, rav, rv, r0, ja, j0, lhs, rhs, rp, rm, fd
        real(dp) :: w
        integer :: status

        s = surface(); w = 0.95_dp*drift_n(s)
        o = options(s, 32, 2)
        o%absorber_rate = 1e5_dp; o%absorber_start = 0.01_dp
        call random_state(s, o, 1e-3_dp, a)
        call random_state(s, o, 1e-3_dp, v)
        call lg_steady_zero(o, zero, status)
        call lg_steady_residual(s, w, bs, o, a, ra, status)
        call lg_steady_residual(s, w, bs, o, combine(a, 1.0_dp, v), rav, status)
        call lg_steady_residual(s, w, bs, o, v, rv, status)
        call lg_steady_residual(s, w, bs, o, zero, r0, status)
        call lg_steady_tangent(s, w, bs, o, a, v, ja, status)
        call check_status('tangent', status, LG_OK)
        call lg_steady_tangent(s, w, bs, o, zero, v, j0, status)
        ! R(a + v) = R(a) + J(a) v + Q(v), Q(v) = R(v) - R(0) - J(0) v
        lhs = combine(rav, -1.0_dp, ra)
        rhs = combine(combine(ja, 1.0_dp, rv), -1.0_dp, combine(r0, 1.0_dp, j0))
        call check('residual is quadratic', distance(s, lhs, rhs)/distance(s, rav, zero), 1e-12_dp)
        call lg_steady_residual(s, w, bs, o, combine(a, eps, v), rp, status)
        call lg_steady_residual(s, w, bs, o, combine(a, -eps, v), rm, status)
        allocate (fd%c, mold=a%c); fd%c = (rp%c - rm%c)/(2*eps)
        call check('tangent against central differences', distance(s, fd, ja)/distance(s, ja, zero), 1e-7_dp)
        call check('tangent of the ion moments is there', 1e-6_dp*maxval(abs(ja%c(:, :, 1)))/s%n0 &
            /(maxval(abs(ja%c(:, :, ui)))/sqrt(s%ti/s%mi) + 1e-300_dp), 1.0_dp)
        call lg_steady_tangent(s, w, bs, o, a, zero, ja, status, dbs)
        call lg_steady_residual(s, w, bs + dbs, o, a, rp, status)
        call lg_steady_residual(s, w, bs - dbs, o, a, rm, status)
        fd%c = (rp%c - rm%c)/2
        call check('field tangent against differences', distance(s, fd, ja)/distance(s, ja, zero), 1e-10_dp)
    end subroutine

    !> The layer current is -e n0 int A_1[u - U] dx.
    subroutine ion_current()
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: a, b
        complex(dp) :: je, ji
        integer :: status

        s = surface()
        o = options(s, 32, 1)
        call lg_steady_zero(o, a, status); call lg_steady_zero(o, b, status)
        a%c(0, 1, u) = (2.0_dp, 1.0_dp); a%c(1, 1, u) = (0.5_dp, -1.0_dp)
        b%c(:, :, ui) = a%c(:, :, u)
        je = lg_steady_current(s, o, a, half/2)
        ji = lg_steady_current(s, o, b, half/2)
        call check('ion flow carries the opposite current', abs(je + ji)/abs(je), 1e-14_dp)
    end subroutine

    !> Newton solution with ion flow: vanishing residual, ion flow driven,
    !> first harmonic linear in B_s, matched state consistent.
    subroutine solution()
        complex(dp), parameter :: bs = (1e-9_dp, 0.0_dp)
        real(dp), parameter :: mu0 = 4e-7_dp*pi
        type(lg_surface_t) :: s
        type(lg_steady_options_t) :: o
        type(lg_steady_state_t) :: one, two, r, zero, matched
        real(dp) :: w, res, delta0, x(32)
        complex(dp) :: a1(32), a2(32), field, full
        integer :: status, steps

        s = surface(); w = 0.8_dp*drift_n(s)
        o = options(s, 32, 2)
        o%tr%d_perp = 1e-2_dp
        call lg_steady_zero(o, one, status); call lg_steady_zero(o, two, status)
        call lg_steady_zero(o, zero, status)
        call lg_steady_solve(s, w, bs, o, one, status, steps, res)
        call check_status('solve', status, LG_OK)
        call check('solve: residual', res, 1e-9_dp)
        call lg_steady_residual(s, w, bs, o, one, r, status)
        call check('solve: residual of the ion moments', maxval(abs(r%c(:, :, ui)))/sqrt(s%ti/s%mi)/abs(w), 1e-14_dp)
        call lg_steady_solve(s, w, 2*bs, o, two, status, steps, res)
        call lg_steady_harmonic(o, one, ui, 1, x, a1)
        call lg_steady_harmonic(o, two, ui, 1, x, a2)
        call check('ion flow is driven', 1e-12_dp/maxval(abs(a1)), 1.0_dp)
        call check('ion flow is linear in B_s', maxval(abs(a2 - 2*a1))/maxval(abs(a2)), 1e-4_dp)

        delta0 = -2*abs(s%ks)
        full = (2e-5_dp, 0.0_dp)
        call lg_steady_zero(o, matched, status)
        call lg_steady_solve_matched(s, w, full, delta0, o, matched, field, status, steps, res)
        call check_status('matched solve', status, LG_OK)
        call check('matched: relation with the current of both species', abs(field - full &
            - iu*mu0*s%ks/delta0*lg_steady_current(s, o, matched, half/2)*(-1))/abs(full), 1e-12_dp)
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
end program test_layer_gyrofluid_ion_flow
