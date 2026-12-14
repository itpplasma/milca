!> Static nonlinear state of the gyrofluid layer at a prescribed field
!> (stage LG3 of docs/layer-gyrofluid.md). SI.
!>
!> Fields f(x, y) = sum_{h=-H}^{H} F_h(x) exp(i h k_s y), F_{-h} = F_h^*,
!> F_h(x) = sum_{|l| <= K} c(l, h) exp(i k_l x) on the window of LG1. The
!> state solves the model equations with d/dt = 0 in the frame where the
!> perturbation field B_x = Re(B_s exp(i k_s y)) is static and the
!> equilibrium potential carries the rotation. The quadratic terms are
!> evaluated on n x (3H + 1) points, which makes their projection on the
!> retained (l, h) exact. Newton's method with the full Jacobian; its
!> columns are the exact tangent of the residual.
module milca_layer_gyrofluid_steady
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use fortnum_fft, only: fortnum_fft_plan_t, fortnum_fft_workspace_t, fft_c2c_plan_init, &
        fft_workspace_init, fft_c2c
    use milca_layer_gyrofluid_linear, only: lg_surface_t, LG_OK, LG_BAD_INPUT, LG_SINGULAR, &
        lg_epsilon0, lg_electron_c, lg_layer_current
    use milca_layer_gyrofluid_shielding, only: lg_transport_t
    use milca_layer_gyrofluid_closure, only: lg_ion_operators, lg_closure_c
    use milca_layer_gyrofluid_leaves, only: gyrofluid_electron_operators, gyrofluid_static_rates, &
        gyrofluid_static_rates_jvp
    implicit none
    private
    public :: lg_steady_options_t, lg_steady_state_t, LG_NOT_CONVERGED
    public :: lg_steady_zero, lg_steady_residual, lg_steady_tangent, lg_steady_solve
    public :: lg_steady_harmonic, lg_steady_current, lg_steady_mean_gradient, lg_steady_mean_flow

    integer, parameter :: LG_NOT_CONVERGED = 3
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)
    integer, parameter :: m_ne = 1, m_u = 2, m_t = 3, m_q = 4, m_h = 5, m_ni = 6, m_th = 7
    !> Real-space fields of one state: x and y derivatives of the seven
    !> moments (1:14) and of phi_e, Omega_e, phi_G, Omega_G (15:22).
    integer, parameter :: nfield = 22

    !> n radial points on |x| <= half, harmonics H >= 1. tr: classical term on
    !> all harmonics, D_perp on h /= 0. d_mean on the y-average of N_e, T,
    !> Theta_e, N, Theta, d_mean_parallel on that of u, q [m^2/s]. Absorbing
    !> region: rate absorber_rate [1/s] at |x| = half, zero for
    !> |x| <= absorber_start; off for absorber_rate = 0. inertia: factor M of
    !> the polarization of the mean flow.
    type :: lg_steady_options_t
        integer :: n = 64, harmonics = 2
        real(dp) :: half = 0.02_dp
        type(lg_transport_t) :: tr
        real(dp) :: d_mean = 0, d_mean_parallel = 0
        real(dp) :: absorber_rate = 0, absorber_start = 0
        real(dp) :: inertia = 1
        real(dp) :: tolerance = 1e-10_dp
        integer :: max_steps = 30
    end type

    !> c(l, h, moment), l = -K..K, h = 0..H; moments ordered N_e, u, T, q,
    !> Theta_e, N, Theta. c(-l, 0, :) = conjg(c(l, 0, :)).
    type :: lg_steady_state_t
        complex(dp), allocatable :: c(:, :, :)
    end type

    type :: work_t
        integer :: n, nh, k, ny
        real(dp) :: ks, b0, n0, te, ti, me, w0
        real(dp), allocatable :: kx(:), k2(:, :), g1(:, :), g2(:, :), g1e(:, :), g2e(:, :)
        real(dp), allocatable :: qn_inverse(:, :), rate(:, :, :), source_ne(:, :), source_h(:, :)
        real(dp), allocatable :: sigma(:), ap(:), by(:), x(:), unit(:), background(:)
        complex(dp), allocatable :: phase(:, :)
        logical :: absorber
        type(fortnum_fft_plan_t) :: plan
        type(fortnum_fft_workspace_t) :: ws
    end type

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
    end interface
contains
    pure logical function valid_options(o) result(ok)
        type(lg_steady_options_t), intent(in) :: o
        ok = o%n >= 8 .and. mod(o%n, 2) == 0 .and. o%harmonics >= 1 .and. o%half > 0 &
             .and. o%tr%d_classical >= 0 .and. o%tr%d_perp >= 0 .and. o%d_mean >= 0 &
             .and. o%d_mean_parallel >= 0 .and. o%absorber_rate >= 0 .and. o%inertia >= 1 &
             .and. o%tolerance > 0 .and. o%max_steps >= 1
        if (ok .and. o%absorber_rate > 0) ok = o%absorber_start >= 0 .and. o%absorber_start < o%half
    end function

    pure logical function valid_surface(s, wt) result(ok)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        ok = s%n0 > 0 .and. s%te > 0 .and. s%ti > 0 .and. s%b0 > 0 .and. s%nu >= 0 .and. s%me > 0 &
             .and. s%mi > 0 .and. abs(s%ks) > 0 .and. abs(wt) > 0
    end function

    !> Unperturbed state.
    subroutine lg_steady_zero(o, state, status)
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(out) :: state
        integer, intent(out) :: status
        integer :: k

        status = LG_BAD_INPUT
        if (.not. valid_options(o)) return
        k = (o%n - 1)/3
        allocate (state%c(-k:k, 0:o%harmonics, 7))
        state%c = 0
        status = LG_OK
    end subroutine

    logical function valid_state(o, state) result(ok)
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        integer :: k
        k = (o%n - 1)/3
        ok = allocated(state%c)
        if (ok) ok = lbound(state%c, 1) == -k .and. ubound(state%c, 1) == k .and. &
                     ubound(state%c, 2) == o%harmonics .and. size(state%c, 3) == 7
    end function

    subroutine setup(s, wt, bs, o, w)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(work_t), intent(out) :: w
        real(dp) :: b, be, g(3), g0e, g1e, g2e, qn, vt, v, d(7)
        integer :: l, h, j, m

        w%n = o%n; w%nh = o%harmonics; w%k = (o%n - 1)/3; w%ny = 3*o%harmonics + 1
        w%ks = s%ks; w%b0 = s%b0; w%n0 = s%n0; w%te = s%te; w%ti = s%ti; w%me = s%me
        w%w0 = abs(wt)
        allocate (w%kx(-w%k:w%k), w%k2(-w%k:w%k, 0:w%nh), w%g1(-w%k:w%k, 0:w%nh), &
                  w%g2(-w%k:w%k, 0:w%nh), w%g1e(-w%k:w%k, 0:w%nh), w%g2e(-w%k:w%k, 0:w%nh), &
                  w%qn_inverse(-w%k:w%k, 0:w%nh), w%rate(-w%k:w%k, 0:w%nh, 7), &
                  w%source_ne(-w%k:w%k, 0:w%nh), w%source_h(-w%k:w%k, 0:w%nh), &
                  w%sigma(w%n), w%ap(w%n), w%by(w%ny), w%x(w%n), w%unit(7), w%background(nfield), &
                  w%phase(w%ny, 0:w%nh))
        vt = sqrt(s%te/s%me)
        w%unit = [s%n0, vt, s%te, s%n0*s%te*vt, s%te, s%n0, s%ti]
        w%background = 0
        w%background([1, 5, 9, 11, 13]) = [s%dn, s%dte, s%dte, s%dn, s%dti]
        w%background([15, 19]) = -wt*s%b0/s%ks
        do l = -w%k, w%k
            w%kx(l) = pi*l/o%half
        end do
        do h = 0, w%nh
            do l = -w%k, w%k
                w%k2(l, h) = w%kx(l)**2 + (h*s%ks)**2
                b = w%k2(l, h)*s%ti*s%mi/(qe*s%b0)**2
                be = w%k2(l, h)*s%te*s%me/(qe*s%b0)**2
                call lg_ion_operators(b, g)
                call gyrofluid_electron_operators(be, g0e, g1e, g2e)
                w%g1(l, h) = g(2); w%g2(l, h) = g(3); w%g1e(l, h) = g1e; w%g2e(l, h) = g2e
                qn = (qe*s%n0/s%ti)*(1 - g(1)) + (qe*s%n0/s%te)*(1 - g0e) + lg_epsilon0*w%k2(l, h)/qe
                if (h == 0) qn = qn + (o%inertia - 1)*(qe*s%n0/s%ti)*b
                w%qn_inverse(l, h) = 0
                if (w%k2(l, h) > 0) w%qn_inverse(l, h) = 1/qn
                ! terms that are diagonal in (l, h)
                d = 0
                d([m_ne, m_u, m_t, m_q, m_h]) = o%tr%d_classical*w%k2(l, h)
                if (h > 0) then
                    d = d + merge(o%tr%d_perp*w%k2(l, h), 0.0_dp, o%tr%perp_moments)
                else
                    d([m_ne, m_t, m_h, m_ni, m_th]) = d([m_ne, m_t, m_h, m_ni, m_th]) + o%d_mean*w%kx(l)**2
                    d([m_u, m_q]) = d([m_u, m_q]) + o%d_mean_parallel*w%kx(l)**2
                end if
                d(m_u) = d(m_u) + s%nu
                d(m_q) = d(m_q) + 3*s%nu
                w%rate(l, h, :) = -d
                ! classical term on the non-adiabatic parts: sources from phi
                w%source_ne(l, h) = o%tr%d_classical*w%k2(l, h)*(qe*s%n0/s%te)*g1e
                w%source_h(l, h) = o%tr%d_classical*w%k2(l, h)*qe*g2e
            end do
        end do
        w%absorber = o%absorber_rate > 0
        do j = 1, w%n
            w%x(j) = (j - 1 - w%n/2)*(2*o%half/w%n)
            w%ap(j) = -s%dkpar*o%half/pi*sin(pi*w%x(j)/o%half)*s%b0/s%ks
            w%sigma(j) = 0
            if (w%absorber) then
                v = min(max((abs(w%x(j)) - o%absorber_start)/(o%half - o%absorber_start), 0.0_dp), 1.0_dp)
                w%sigma(j) = o%absorber_rate*v**3*(10 - 15*v + 6*v**2)
            end if
        end do
        do m = 1, w%ny
            do h = 0, w%nh
                w%phase(m, h) = exp(2*pi*iu*real(h*(m - 1), dp)/w%ny)
            end do
            w%by(m) = real(bs*w%phase(m, 1), dp)
        end do
        call fft_c2c_plan_init(w%plan, w%n)
        call fft_workspace_init(w%ws, w%plan)
    end subroutine

    !> Real field on the grid from the coefficients of its harmonics h >= 0.
    subroutine synthesis(w, c, f)
        type(work_t), intent(inout) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:)
        real(dp), intent(out) :: f(:, :)
        complex(dp) :: z(w%n)
        integer :: l, h, m

        do h = 0, w%nh
            z = 0
            do l = -w%k, w%k
                z(modulo(l, w%n) + 1) = merge(c(l, h), -c(l, h), mod(l, 2) == 0)
            end do
            call fft_c2c(z, 1, w%plan, w%ws)
            if (h == 0) then
                do m = 1, w%ny
                    f(:, m) = real(z, dp)
                end do
            else
                do m = 1, w%ny
                    f(:, m) = f(:, m) + 2*real(z*w%phase(m, h), dp)
                end do
            end if
        end do
    end subroutine

    !> Coefficients of the retained harmonics of a real field on the grid.
    subroutine analysis(w, f, c)
        type(work_t), intent(inout) :: w
        real(dp), intent(in) :: f(:, :)
        complex(dp), intent(out) :: c(-w%k:, 0:)
        complex(dp) :: z(w%n)
        integer :: l, h, m

        do h = 0, w%nh
            z = 0
            do m = 1, w%ny
                z = z + f(:, m)*conjg(w%phase(m, h))
            end do
            call fft_c2c(z, -1, w%plan, w%ws)
            do l = -w%k, w%k
                c(l, h) = merge(1.0_dp, -1.0_dp, mod(l, 2) == 0)*z(modulo(l, w%n) + 1)/(w%n*w%ny)
            end do
        end do
    end subroutine

    subroutine potential(w, c, phi)
        type(work_t), intent(in) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:, :)
        complex(dp), intent(out) :: phi(-w%k:, 0:)
        phi = w%qn_inverse*(w%g1*c(:, :, m_ni) + (w%n0/w%ti)*w%g2*c(:, :, m_th) &
                            - w%g1e*c(:, :, m_ne) - (w%n0/w%te)*w%g2e*c(:, :, m_h))
    end subroutine

    !> Derivative fields of a state on the grid (background added when
    !> asked for) and, with the absorbing region, the moments themselves.
    subroutine fields(w, c, with_background, d, values)
        type(work_t), intent(inout) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:, :)
        logical, intent(in) :: with_background
        real(dp), intent(out) :: d(:, :, :), values(:, :, :)
        complex(dp) :: phi(-w%k:w%k, 0:w%nh), a(-w%k:w%k, 0:w%nh), e(-w%k:w%k, 0:w%nh)
        integer :: f, h, p

        do f = 1, 7
            call derivatives(c(:, :, f), 2*f - 1)
            if (w%absorber) call synthesis(w, c(:, :, f), values(:, :, f))
        end do
        call potential(w, c, phi)
        do p = 1, 4
            select case (p)
            case (1); a = w%g1e*phi
            case (2); a = w%g2e*phi
            case (3); a = w%g1*phi
            case (4); a = w%g2*phi
            end select
            call derivatives(a, 13 + 2*p)
        end do
        if (with_background) then
            do f = 1, nfield
                if (abs(w%background(f)) > 0) d(:, :, f) = d(:, :, f) + w%background(f)
            end do
        end if
    contains
        subroutine derivatives(a, at)
            complex(dp), intent(in) :: a(-w%k:, 0:)
            integer, intent(in) :: at
            do h = 0, w%nh
                e(:, h) = iu*w%kx*a(:, h)
            end do
            call synthesis(w, e, d(:, :, at))
            do h = 0, w%nh
                e(:, h) = iu*h*w%ks*a(:, h)
            end do
            call synthesis(w, e, d(:, :, at + 1))
        end subroutine
    end subroutine

    !> Terms of the residual that are linear and diagonal in (l, h), the
    !> absorbing region, and the pinned mean at l = 0.
    subroutine finish(w, c, values, out, r)
        type(work_t), intent(inout) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:, :)
        real(dp), intent(inout) :: out(:, :, :)
        real(dp), intent(in) :: values(:, :, :)
        complex(dp), intent(out) :: r(-w%k:, 0:, :)
        complex(dp) :: phi(-w%k:w%k, 0:w%nh)
        integer :: f, m

        do f = 1, 7
            if (w%absorber) then
                do m = 1, w%ny
                    out(:, m, f) = out(:, m, f) - w%sigma*values(:, m, f)
                end do
            end if
            call analysis(w, out(:, :, f), r(:, :, f))
        end do
        call potential(w, c, phi)
        r = r + w%rate*c
        r(:, :, m_ne) = r(:, :, m_ne) + w%source_ne*phi
        r(:, :, m_h) = r(:, :, m_h) + w%source_h*phi
        if (.not. w%absorber) r(0, 0, :) = -w%w0*c(0, 0, :)
    end subroutine

    subroutine rates(w, d, out)
        type(work_t), intent(in) :: w
        real(dp), intent(in) :: d(:, :, :)
        real(dp), intent(out) :: out(:, :, :)
        integer :: m

        do m = 1, w%ny
            call gyrofluid_static_rates(d(:, m, 1), d(:, m, 2), d(:, m, 3), d(:, m, 4), d(:, m, 5), &
                d(:, m, 6), d(:, m, 7), d(:, m, 8), d(:, m, 9), d(:, m, 10), d(:, m, 11), d(:, m, 12), &
                d(:, m, 13), d(:, m, 14), d(:, m, 15), d(:, m, 16), d(:, m, 17), d(:, m, 18), &
                d(:, m, 19), d(:, m, 20), d(:, m, 21), d(:, m, 22), w%ap, w%by(m), w%n0, w%te, w%ti, &
                w%b0, lg_electron_c, lg_closure_c, w%me, qe, out(:, m, 1), out(:, m, 2), out(:, m, 3), &
                out(:, m, 4), out(:, m, 5), out(:, m, 6), out(:, m, 7))
        end do
    end subroutine

    subroutine rates_tangent(w, d, t, out)
        type(work_t), intent(in) :: w
        real(dp), intent(in) :: d(:, :, :), t(:, :, :)
        real(dp), intent(out) :: out(:, :, :)
        real(dp), parameter :: z = 0
        integer :: m

        do m = 1, w%ny
            call gyrofluid_static_rates_jvp(d(:, m, 1), d(:, m, 2), d(:, m, 3), d(:, m, 4), d(:, m, 5), &
                d(:, m, 6), d(:, m, 7), d(:, m, 8), d(:, m, 9), d(:, m, 10), d(:, m, 11), d(:, m, 12), &
                d(:, m, 13), d(:, m, 14), d(:, m, 15), d(:, m, 16), d(:, m, 17), d(:, m, 18), &
                d(:, m, 19), d(:, m, 20), d(:, m, 21), d(:, m, 22), w%ap, w%by(m), w%n0, w%te, w%ti, &
                w%b0, lg_electron_c, lg_closure_c, w%me, qe, &
                t(:, m, 1), t(:, m, 2), t(:, m, 3), t(:, m, 4), t(:, m, 5), t(:, m, 6), t(:, m, 7), &
                t(:, m, 8), t(:, m, 9), t(:, m, 10), t(:, m, 11), t(:, m, 12), t(:, m, 13), t(:, m, 14), &
                t(:, m, 15), t(:, m, 16), t(:, m, 17), t(:, m, 18), t(:, m, 19), t(:, m, 20), &
                t(:, m, 21), t(:, m, 22), z, z, z, z, z, z, z, z, z, z, &
                out(:, m, 1), out(:, m, 2), out(:, m, 3), out(:, m, 4), out(:, m, 5), out(:, m, 6), &
                out(:, m, 7))
        end do
    end subroutine

    !> Right-hand side of the moment equations at the state, same layout and
    !> units per second.
    subroutine lg_steady_residual(s, wt, bs, o, state, r, status)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        type(lg_steady_state_t), intent(out) :: r
        integer, intent(out) :: status
        type(work_t) :: w
        real(dp), allocatable :: d(:, :, :), values(:, :, :), out(:, :, :)

        status = LG_BAD_INPUT
        if (.not. (valid_options(o) .and. valid_surface(s, wt))) return
        if (.not. valid_state(o, state)) return
        call setup(s, wt, bs, o, w)
        allocate (d(w%n, w%ny, nfield), values(w%n, w%ny, 7), out(w%n, w%ny, 7))
        allocate (r%c, mold=state%c)
        call fields(w, state%c, .true., d, values)
        call rates(w, d, out)
        call finish(w, state%c, values, out, r%c)
        status = LG_OK
    end subroutine

    !> Derivative of the residual at the state in the direction dstate.
    subroutine lg_steady_tangent(s, wt, bs, o, state, dstate, dr, status)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state, dstate
        type(lg_steady_state_t), intent(out) :: dr
        integer, intent(out) :: status
        type(work_t) :: w
        real(dp), allocatable :: d(:, :, :), t(:, :, :), values(:, :, :), out(:, :, :)

        status = LG_BAD_INPUT
        if (.not. (valid_options(o) .and. valid_surface(s, wt))) return
        if (.not. (valid_state(o, state) .and. valid_state(o, dstate))) return
        call setup(s, wt, bs, o, w)
        allocate (d(w%n, w%ny, nfield), t(w%n, w%ny, nfield), values(w%n, w%ny, 7), out(w%n, w%ny, 7))
        allocate (dr%c, mold=state%c)
        call fields(w, state%c, .true., d, values)
        call fields(w, dstate%c, .false., t, values)
        call rates_tangent(w, d, t, out)
        call finish(w, dstate%c, values, out, dr%c)
        status = LG_OK
    end subroutine

    !> Real unknowns in the units of each moment: h = 0 has l >= 0 only.
    pure integer function unknowns(w) result(n)
        type(work_t), intent(in) :: w
        n = 7*((2*w%k + 1) + 2*(2*w%k + 1)*w%nh)
    end function

    subroutine pack(w, c, scale, v)
        type(work_t), intent(in) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:, :)
        real(dp), intent(in) :: scale
        real(dp), intent(out) :: v(:)
        integer :: f, h, l, at

        at = 0
        do f = 1, 7
            v(at + 1) = real(c(0, 0, f), dp)
            do l = 1, w%k
                v(at + 2*l) = real(c(l, 0, f), dp)
                v(at + 2*l + 1) = aimag(c(l, 0, f))
            end do
            v(at + 1:at + 2*w%k + 1) = v(at + 1:at + 2*w%k + 1)*scale/w%unit(f)
            at = at + 2*w%k + 1
            do h = 1, w%nh
                do l = -w%k, w%k
                    v(at + 1) = real(c(l, h, f), dp)*scale/w%unit(f)
                    v(at + 2) = aimag(c(l, h, f))*scale/w%unit(f)
                    at = at + 2
                end do
            end do
        end do
    end subroutine

    subroutine unpack(w, v, c)
        type(work_t), intent(in) :: w
        real(dp), intent(in) :: v(:)
        complex(dp), intent(out) :: c(-w%k:, 0:, :)
        integer :: f, h, l, at

        at = 0
        do f = 1, 7
            c(0, 0, f) = v(at + 1)*w%unit(f)
            do l = 1, w%k
                c(l, 0, f) = cmplx(v(at + 2*l), v(at + 2*l + 1), dp)*w%unit(f)
                c(-l, 0, f) = conjg(c(l, 0, f))
            end do
            at = at + 2*w%k + 1
            do h = 1, w%nh
                do l = -w%k, w%k
                    c(l, h, f) = cmplx(v(at + 1), v(at + 2), dp)*w%unit(f)
                    at = at + 2
                end do
            end do
        end do
    end subroutine

    !> Newton iteration from `state`. steps: Newton steps taken; residual:
    !> norm of the residual at the result over that of the unperturbed state.
    !> LG_NOT_CONVERGED: the step did not fall below tolerance x |state|
    !> within max_steps.
    subroutine lg_steady_solve(s, wt, bs, o, state, status, steps, residual)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(inout) :: state
        integer, intent(out) :: status, steps
        real(dp), intent(out) :: residual
        type(work_t) :: w
        real(dp), allocatable :: d(:, :, :), t(:, :, :), values(:, :, :), out(:, :, :)
        real(dp), allocatable :: jac(:, :), x(:), r(:), dx(:), trial(:), unit(:), column(:)
        complex(dp), allocatable :: c(:, :, :), rc(:, :, :)
        integer, allocatable :: ipiv(:)
        real(dp) :: reference, size, lam, new
        integer :: n, k, info

        steps = 0; residual = 0
        status = LG_BAD_INPUT
        if (.not. (valid_options(o) .and. valid_surface(s, wt))) return
        if (.not. valid_state(o, state)) return
        call setup(s, wt, bs, o, w)
        n = unknowns(w)
        allocate (d(w%n, w%ny, nfield), t(w%n, w%ny, nfield), values(w%n, w%ny, 7), out(w%n, w%ny, 7))
        allocate (jac(n, n), x(n), r(n), dx(n), trial(n), unit(n), column(n), ipiv(n))
        allocate (c, mold=state%c); allocate (rc, mold=state%c)
        c = 0
        call evaluate(c, r)
        reference = norm2(r)
        call pack(w, state%c, 1.0_dp, x)
        call unpack(w, x, c)
        call evaluate(c, r)
        if (reference <= 0 .and. norm2(r) <= 0) then
            status = LG_OK
            return
        end if
        status = LG_NOT_CONVERGED
        do while (steps < o%max_steps)
            ! d holds the fields of c from the last evaluation
            do k = 1, n
                unit = 0; unit(k) = 1
                call unpack(w, unit, rc)
                call fields(w, rc, .false., t, values)
                call rates_tangent(w, d, t, out)
                call finish(w, rc, values, out, state%c)
                call pack(w, state%c, 1/w%w0, column)
                jac(:, k) = column
            end do
            dx = -r
            call dgesv(n, 1, jac, n, ipiv, dx, n, info)
            if (info /= 0) then
                status = LG_SINGULAR
                exit
            end if
            lam = 1
            do
                trial = x + lam*dx
                call unpack(w, trial, c)
                call evaluate(c, column)
                new = norm2(column)
                if (new <= norm2(r) .or. lam < 1e-3_dp) exit
                lam = lam/2
            end do
            ! the full Newton step estimates the distance to the solution; at
            ! round-off the residual no longer falls and lam is not a criterion
            size = norm2(dx)
            x = trial; r = column
            steps = steps + 1
            if (size <= o%tolerance*norm2(x)) then
                status = LG_OK
                exit
            end if
        end do
        call unpack(w, x, state%c)
        if (reference > 0) residual = norm2(r)/reference
    contains
        !> Residual of the coefficients a in scaled units; leaves the fields
        !> of a in d.
        subroutine evaluate(a, v)
            complex(dp), intent(in) :: a(-w%k:, 0:, :)
            real(dp), intent(out) :: v(:)
            call fields(w, a, .true., d, values)
            call rates(w, d, out)
            call finish(w, a, values, out, rc)
            call pack(w, rc, 1/w%w0, v)
        end subroutine
    end subroutine

    !> Amplitude A_h(x) of a moment, f = Re sum_{h >= 0} A_h exp(i h k_s y).
    subroutine lg_steady_harmonic(o, state, moment, h, x, a)
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        integer, intent(in) :: moment, h
        real(dp), intent(out) :: x(:)
        complex(dp), intent(out) :: a(:)
        integer :: j, l

        do j = 1, o%n
            x(j) = (j - 1 - o%n/2)*(2*o%half/o%n)
            a(j) = 0
            do l = lbound(state%c, 1), ubound(state%c, 1)
                a(j) = a(j) + state%c(l, h, moment)*exp(iu*pi*l*x(j)/o%half)
            end do
        end do
        if (h > 0) a = 2*a
    end subroutine

    !> Layer current of the first harmonic, -e n0 int_{|x| <= width} A_1[u] dx
    !> [A/m], trapezoid on the grid.
    function lg_steady_current(s, o, state, width) result(current)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        real(dp), intent(in) :: width
        complex(dp) :: current
        real(dp) :: x(o%n)
        complex(dp) :: a(o%n)

        call lg_steady_harmonic(o, state, m_u, 1, x, a)
        current = lg_layer_current(x, -qe*s%n0*a, width)
    end function

    !> d/dx of the y-average of a moment at x = 0.
    function lg_steady_mean_gradient(o, state, moment) result(gradient)
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        integer, intent(in) :: moment
        real(dp) :: gradient
        integer :: l

        gradient = 0
        do l = lbound(state%c, 1), ubound(state%c, 1)
            gradient = gradient + real(iu*pi*l/o%half*state%c(l, 0, moment), dp)
        end do
    end function

    !> Change of the y-averaged E x B velocity at x = 0, d<phi>/dx / B0 [m/s].
    function lg_steady_mean_flow(s, o, state) result(flow)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        real(dp) :: flow
        type(work_t) :: w
        complex(dp), allocatable :: phi(:, :)
        integer :: l

        call setup(s, 1.0_dp, (0.0_dp, 0.0_dp), o, w)
        allocate (phi(-w%k:w%k, 0:w%nh))
        call potential(w, state%c, phi)
        flow = 0
        do l = -w%k, w%k
            flow = flow + real(iu*w%kx(l)*phi(l, 0), dp)/s%b0
        end do
    end function
end module milca_layer_gyrofluid_steady
