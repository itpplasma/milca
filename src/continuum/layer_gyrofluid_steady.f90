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
!> columns are the exact tangent of the residual. Stage LG4: the field B_s
!> matched to an outer solution, and the growth rates of perturbations of
!> a state.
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
        gyrofluid_static_rates_jvp, gyrofluid_static_ion_rates, gyrofluid_static_ion_rates_jvp
    implicit none
    private
    public :: lg_steady_options_t, lg_steady_state_t, LG_NOT_CONVERGED
    public :: lg_steady_zero, lg_steady_residual, lg_steady_tangent, lg_steady_solve
    public :: lg_steady_solve_matched, lg_steady_solve_balanced, lg_steady_growth
    public :: lg_steady_harmonic, lg_steady_current, lg_steady_mean_gradient, lg_steady_mean_flow

    integer, parameter :: LG_NOT_CONVERGED = 3
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)
    integer, parameter :: m_ne = 1, m_u = 2, m_t = 3, m_q = 4, m_h = 5, m_ni = 6, m_th = 7
    !> Moments of the parallel ion flow (stage LG5): U, T_par, Q.
    integer, parameter :: m_ui = 8, m_tp = 9, m_qi = 10
    !> Real-space fields of one state: x and y derivatives of the seven
    !> moments (1:14), of phi_e, Omega_e, phi_G, Omega_G (15:22) and of the
    !> moments of the ion flow (23:28).
    integer, parameter :: nfield = 28

    !> n radial points on |x| <= half, harmonics H >= 1. tr: classical term on
    !> all harmonics, D_perp on h /= 0. d_mean on the y-average of N_e, T,
    !> Theta_e, N, Theta, d_mean_parallel on that of u, q [m^2/s]. Absorbing
    !> region: rate absorber_rate [1/s] at |x| = half, zero for
    !> |x| <= absorber_start; off for absorber_rate = 0. inertia: factor M of
    !> the polarization of the mean flow. mean_stiffness s > 0: d_mean and
    !> d_mean_parallel times floor + (1 - floor) (g/g0)^s, g the gradient of
    !> the y-averaged N_e with its background g0, at the unperturbed flux.
    !> ion_flow: three more moments U, T_par, Q of the ions with friction on
    !> the electrons at the rate nu of the surface; Q is damped at
    !> 3 ion_collision_rate + 4 ion_landau |k_par(x)| v_Ti, v_Ti^2 = T_i/m_i.
    type :: lg_steady_options_t
        integer :: n = 64, harmonics = 2
        real(dp) :: half = 0.02_dp
        type(lg_transport_t) :: tr
        real(dp) :: d_mean = 0, d_mean_parallel = 0
        real(dp) :: mean_stiffness = 0, mean_floor = 0
        real(dp) :: absorber_rate = 0, absorber_start = 0
        real(dp) :: inertia = 1
        logical :: ion_flow = .false.
        real(dp) :: ion_collision_rate = 0, ion_landau = 0.445_dp
        real(dp) :: tolerance = 1e-10_dp
        integer :: max_steps = 30
    end type

    !> c(l, h, moment), l = -K..K, h = 0..H; moments ordered N_e, u, T, q,
    !> Theta_e, N, Theta and, with ion flow, U, T_par, Q.
    !> c(-l, 0, :) = conjg(c(l, 0, :)).
    type :: lg_steady_state_t
        complex(dp), allocatable :: c(:, :, :)
    end type

    type :: work_t
        integer :: n, nh, k, ny, nm
        real(dp) :: ks, b0, n0, te, ti, me, mi, w0, friction
        real(dp), allocatable :: kx(:), k2(:, :), g1(:, :), g2(:, :), g1e(:, :), g2e(:, :)
        real(dp), allocatable :: qn_inverse(:, :), rate(:, :, :), source_ne(:, :), source_h(:, :)
        real(dp), allocatable :: sigma(:), ap(:), by(:), x(:), unit(:), background(:), nuq(:)
        complex(dp), allocatable :: phase(:, :)
        logical :: absorber, ion
        real(dp) :: stiffness, floor, d_mean(m_qi)
        type(fortnum_fft_plan_t) :: plan
        type(fortnum_fft_workspace_t) :: ws
    end type

    interface
        subroutine dgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
            import :: dp
            character, intent(in) :: jobvl, jobvr
            integer, intent(in) :: n, lda, ldvl, ldvr, lwork
            real(dp), intent(inout) :: a(lda, *)
            real(dp), intent(out) :: wr(*), wi(*), vl(ldvl, *), vr(ldvr, *), work(*)
            integer, intent(out) :: info
        end subroutine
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
             .and. o%tolerance > 0 .and. o%max_steps >= 1 .and. o%mean_stiffness >= 0 &
             .and. o%mean_floor >= 0 .and. o%mean_floor < 1 .and. o%ion_collision_rate >= 0 &
             .and. o%ion_landau >= 0
        if (ok .and. o%absorber_rate > 0) ok = o%absorber_start >= 0 .and. o%absorber_start < o%half
    end function

    !> The gradient-driven diffusion of the mean needs a background gradient.
    pure logical function valid_stiffness(o, s) result(ok)
        type(lg_steady_options_t), intent(in) :: o
        type(lg_surface_t), intent(in) :: s
        ok = .not. (o%mean_stiffness > 0) .or. abs(s%dn) > 0
    end function

    pure logical function valid_surface(s, wt) result(ok)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        ok = s%n0 > 0 .and. s%te > 0 .and. s%ti > 0 .and. s%b0 > 0 .and. s%nu >= 0 .and. s%me > 0 &
             .and. s%mi > 0 .and. abs(s%ks) > 0 .and. abs(wt) > 0
    end function

    pure integer function moments(o) result(nm)
        type(lg_steady_options_t), intent(in) :: o
        nm = merge(m_qi, m_th, o%ion_flow)
    end function

    !> Place of the x derivative of a moment among the fields.
    pure integer function slot(f)
        integer, intent(in) :: f
        slot = merge(2*f - 1, 2*f + 7, f <= m_th)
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
        allocate (state%c(-k:k, 0:o%harmonics, moments(o)))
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
                     ubound(state%c, 2) == o%harmonics .and. size(state%c, 3) == moments(o)
    end function

    subroutine setup(s, wt, bs, o, w)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(work_t), intent(out) :: w
        real(dp) :: b, be, g(3), g0e, g1e, g2e, qn, vt, vi, v, d(m_qi)
        logical :: perp(m_qi)
        integer :: l, h, j, m

        w%n = o%n; w%nh = o%harmonics; w%k = (o%n - 1)/3; w%ny = 3*o%harmonics + 1
        w%ks = s%ks; w%b0 = s%b0; w%n0 = s%n0; w%te = s%te; w%ti = s%ti; w%me = s%me
        w%w0 = abs(wt)
        w%nm = moments(o); w%ion = o%ion_flow; w%mi = s%mi; w%friction = s%nu
        w%stiffness = o%mean_stiffness; w%floor = o%mean_floor
        w%d_mean = o%d_mean
        w%d_mean([m_u, m_q, m_ui, m_qi]) = o%d_mean_parallel
        perp(:m_th) = o%tr%perp_moments; perp(m_ui:) = o%tr%perp_moments(m_ni)
        allocate (w%kx(-w%k:w%k), w%k2(-w%k:w%k, 0:w%nh), w%g1(-w%k:w%k, 0:w%nh), &
                  w%g2(-w%k:w%k, 0:w%nh), w%g1e(-w%k:w%k, 0:w%nh), w%g2e(-w%k:w%k, 0:w%nh), &
                  w%qn_inverse(-w%k:w%k, 0:w%nh), w%rate(-w%k:w%k, 0:w%nh, w%nm), &
                  w%source_ne(-w%k:w%k, 0:w%nh), w%source_h(-w%k:w%k, 0:w%nh), &
                  w%sigma(w%n), w%ap(w%n), w%by(w%ny), w%x(w%n), w%unit(w%nm), w%background(nfield), &
                  w%phase(w%ny, 0:w%nh), w%nuq(w%n))
        vt = sqrt(s%te/s%me)
        vi = sqrt(s%ti/s%mi)
        w%unit(:m_th) = [s%n0, vt, s%te, s%n0*s%te*vt, s%te, s%n0, s%ti]
        if (w%ion) w%unit(m_ui:) = [vi, s%ti, s%n0*s%ti*vi]
        w%background = 0
        w%background([1, 5, 9, 11, 13]) = [s%dn, s%dte, s%dte, s%dn, s%dti]
        if (w%ion) w%background(slot(m_tp)) = s%dti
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
                    d = d + merge(o%tr%d_perp*w%k2(l, h), 0.0_dp, perp)
                else
                    d = d + w%d_mean*w%kx(l)**2
                end if
                d(m_u) = d(m_u) + s%nu
                d(m_q) = d(m_q) + 3*s%nu
                d(m_ui) = d(m_ui) + s%me/s%mi*s%nu
                d(m_qi) = d(m_qi) + 3*o%ion_collision_rate
                w%rate(l, h, :) = -d(:w%nm)
                ! classical term on the non-adiabatic parts: sources from phi
                w%source_ne(l, h) = o%tr%d_classical*w%k2(l, h)*(qe*s%n0/s%te)*g1e
                w%source_h(l, h) = o%tr%d_classical*w%k2(l, h)*qe*g2e
            end do
        end do
        w%absorber = o%absorber_rate > 0
        do j = 1, w%n
            w%x(j) = (j - 1 - w%n/2)*(2*o%half/w%n)
            w%ap(j) = -s%dkpar*o%half/pi*sin(pi*w%x(j)/o%half)*s%b0/s%ks
            w%nuq(j) = 4*o%ion_landau*abs(s%dkpar*o%half/pi*sin(pi*w%x(j)/o%half))*vi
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
    !> asked for) and, with the absorbing region, the moments themselves
    !> (without it Q of the ions only).
    subroutine fields(w, c, with_background, d, values)
        type(work_t), intent(inout) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:, :)
        logical, intent(in) :: with_background
        real(dp), intent(out) :: d(:, :, :), values(:, :, :)
        complex(dp) :: phi(-w%k:w%k, 0:w%nh), a(-w%k:w%k, 0:w%nh), e(-w%k:w%k, 0:w%nh)
        integer :: f, h, p

        do f = 1, w%nm
            call derivatives(c(:, :, f), slot(f))
            if (w%absorber .or. f == m_qi) call synthesis(w, c(:, :, f), values(:, :, f))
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
    !> absorbing region, the damping of the ion heat flux, the friction
    !> between the flows, and the pinned mean at l = 0.
    subroutine finish(w, c, values, out, r)
        type(work_t), intent(inout) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:, :)
        real(dp), intent(inout) :: out(:, :, :)
        real(dp), intent(in) :: values(:, :, :)
        complex(dp), intent(out) :: r(-w%k:, 0:, :)
        complex(dp) :: phi(-w%k:w%k, 0:w%nh)
        integer :: f, m

        do f = 1, w%nm
            if (w%absorber) then
                do m = 1, w%ny
                    out(:, m, f) = out(:, m, f) - w%sigma*values(:, m, f)
                end do
            end if
            if (f == m_qi) then
                do m = 1, w%ny
                    out(:, m, f) = out(:, m, f) - w%nuq*values(:, m, f)
                end do
            end if
            call analysis(w, out(:, :, f), r(:, :, f))
        end do
        call potential(w, c, phi)
        r = r + w%rate*c
        if (w%ion) then
            r(:, :, m_u) = r(:, :, m_u) + w%friction*c(:, :, m_ui)
            r(:, :, m_ui) = r(:, :, m_ui) + w%me/w%mi*w%friction*c(:, :, m_u)
        end if
        r(:, :, m_ne) = r(:, :, m_ne) + w%source_ne*phi
        r(:, :, m_h) = r(:, :, m_h) + w%source_h*phi
        if (.not. w%absorber) r(0, 0, :) = -w%w0*c(0, 0, :)
    end subroutine

    subroutine rates(w, d, out)
        type(work_t), intent(in) :: w
        real(dp), intent(in) :: d(:, :, :)
        real(dp), intent(out) :: out(:, :, :)
        real(dp) :: dni(w%n)
        integer :: m

        do m = 1, w%ny
            call gyrofluid_static_rates(d(:, m, 1), d(:, m, 2), d(:, m, 3), d(:, m, 4), d(:, m, 5), &
                d(:, m, 6), d(:, m, 7), d(:, m, 8), d(:, m, 9), d(:, m, 10), d(:, m, 11), d(:, m, 12), &
                d(:, m, 13), d(:, m, 14), d(:, m, 15), d(:, m, 16), d(:, m, 17), d(:, m, 18), &
                d(:, m, 19), d(:, m, 20), d(:, m, 21), d(:, m, 22), w%ap, w%by(m), w%n0, w%te, w%ti, &
                w%b0, lg_electron_c, lg_closure_c, w%me, qe, out(:, m, 1), out(:, m, 2), out(:, m, 3), &
                out(:, m, 4), out(:, m, 5), out(:, m, 6), out(:, m, 7))
            if (.not. w%ion) cycle
            call gyrofluid_static_ion_rates(d(:, m, 23), d(:, m, 24), d(:, m, 25), d(:, m, 26), d(:, m, 27), &
                d(:, m, 28), d(:, m, 11), d(:, m, 12), d(:, m, 19), d(:, m, 20), w%ap, w%by(m), w%n0, w%ti, &
                w%b0, w%mi, qe, dni, out(:, m, 8), out(:, m, 9), out(:, m, 10))
            out(:, m, 6) = out(:, m, 6) + dni
        end do
    end subroutine

    !> dby: tangent of the perturbation field on the y grid (default 0).
    subroutine rates_tangent(w, d, t, out, dby)
        type(work_t), intent(in) :: w
        real(dp), intent(in) :: d(:, :, :), t(:, :, :)
        real(dp), intent(out) :: out(:, :, :)
        real(dp), intent(in), optional :: dby(:)
        real(dp), parameter :: z = 0
        real(dp) :: tb(w%ny), dni(w%n)
        integer :: m

        tb = 0
        if (present(dby)) tb = dby

        do m = 1, w%ny
            call gyrofluid_static_rates_jvp(d(:, m, 1), d(:, m, 2), d(:, m, 3), d(:, m, 4), d(:, m, 5), &
                d(:, m, 6), d(:, m, 7), d(:, m, 8), d(:, m, 9), d(:, m, 10), d(:, m, 11), d(:, m, 12), &
                d(:, m, 13), d(:, m, 14), d(:, m, 15), d(:, m, 16), d(:, m, 17), d(:, m, 18), &
                d(:, m, 19), d(:, m, 20), d(:, m, 21), d(:, m, 22), w%ap, w%by(m), w%n0, w%te, w%ti, &
                w%b0, lg_electron_c, lg_closure_c, w%me, qe, &
                t(:, m, 1), t(:, m, 2), t(:, m, 3), t(:, m, 4), t(:, m, 5), t(:, m, 6), t(:, m, 7), &
                t(:, m, 8), t(:, m, 9), t(:, m, 10), t(:, m, 11), t(:, m, 12), t(:, m, 13), t(:, m, 14), &
                t(:, m, 15), t(:, m, 16), t(:, m, 17), t(:, m, 18), t(:, m, 19), t(:, m, 20), &
                t(:, m, 21), t(:, m, 22), z, tb(m), z, z, z, z, z, z, z, z, &
                out(:, m, 1), out(:, m, 2), out(:, m, 3), out(:, m, 4), out(:, m, 5), out(:, m, 6), &
                out(:, m, 7))
            if (.not. w%ion) cycle
            call gyrofluid_static_ion_rates_jvp(d(:, m, 23), d(:, m, 24), d(:, m, 25), d(:, m, 26), &
                d(:, m, 27), d(:, m, 28), d(:, m, 11), d(:, m, 12), d(:, m, 19), d(:, m, 20), w%ap, w%by(m), &
                w%n0, w%ti, w%b0, w%mi, qe, t(:, m, 23), t(:, m, 24), t(:, m, 25), t(:, m, 26), t(:, m, 27), &
                t(:, m, 28), t(:, m, 11), t(:, m, 12), t(:, m, 19), t(:, m, 20), z, tb(m), z, z, z, z, z, &
                dni, out(:, m, 8), out(:, m, 9), out(:, m, 10))
            out(:, m, 6) = out(:, m, 6) + dni
        end do
    end subroutine

    !> Factor phi of the mean diffusivities on the x grid, from the fields d
    !> of a state with background, and its derivative with respect to g.
    subroutine stiff_factor(w, d, phi, dphi)
        type(work_t), intent(in) :: w
        real(dp), intent(in) :: d(:, :, :)
        real(dp), intent(out) :: phi(:), dphi(:)
        real(dp) :: g(w%n), q(w%n)

        g = sum(d(:, :, 2*m_ne - 1), 2)/w%ny
        ! the derivative is unbounded at g = 0 for s < 1
        q = max((g/w%background(2*m_ne - 1))**2, 1e-24_dp)
        phi = w%floor + (1 - w%floor)*q**(w%stiffness/2)
        dphi = (1 - w%floor)*w%stiffness*q**(w%stiffness/2 - 1)*g/w%background(2*m_ne - 1)**2
    end subroutine

    !> Adds d/dx of a flux on the x grid to the y-average of a moment.
    subroutine add_divergence(w, flux, r)
        type(work_t), intent(inout) :: w
        real(dp), intent(in) :: flux(:)
        complex(dp), intent(inout) :: r(-w%k:)
        complex(dp) :: z(w%n)
        integer :: l

        z = flux
        call fft_c2c(z, -1, w%plan, w%ws)
        do l = -w%k, w%k
            r(l) = r(l) + iu*w%kx(l)*merge(1.0_dp, -1.0_dp, mod(l, 2) == 0)*z(modulo(l, w%n) + 1)/w%n
        end do
    end subroutine

    !> Gradient-driven diffusion of the mean beyond the constant one in
    !> rate: d/dx [(phi - 1) D_f G_f], G_f the gradient of the y-average of
    !> moment f with its background.
    subroutine stiff_mean(w, d, r)
        type(work_t), intent(inout) :: w
        real(dp), intent(in) :: d(:, :, :)
        complex(dp), intent(inout) :: r(-w%k:, 0:, :)
        real(dp) :: phi(w%n), dphi(w%n)
        integer :: f

        if (.not. w%stiffness > 0) return
        call stiff_factor(w, d, phi, dphi)
        do f = 1, w%nm
            call add_divergence(w, (phi - 1)*w%d_mean(f)*sum(d(:, :, slot(f)), 2)/w%ny, r(:, 0, f))
        end do
    end subroutine

    !> Its derivative at the state with fields d in the direction with
    !> fields t (without background).
    subroutine stiff_mean_tangent(w, d, t, r)
        type(work_t), intent(inout) :: w
        real(dp), intent(in) :: d(:, :, :), t(:, :, :)
        complex(dp), intent(inout) :: r(-w%k:, 0:, :)
        real(dp) :: phi(w%n), dphi(w%n), dg(w%n)
        integer :: f

        if (.not. w%stiffness > 0) return
        call stiff_factor(w, d, phi, dphi)
        dg = sum(t(:, :, 2*m_ne - 1), 2)/w%ny
        do f = 1, w%nm
            call add_divergence(w, w%d_mean(f)*(dphi*dg*sum(d(:, :, slot(f)), 2) &
                + (phi - 1)*sum(t(:, :, slot(f)), 2))/w%ny, r(:, 0, f))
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
        if (.not. (valid_options(o) .and. valid_surface(s, wt) .and. valid_stiffness(o, s))) return
        if (.not. valid_state(o, state)) return
        call setup(s, wt, bs, o, w)
        allocate (d(w%n, w%ny, nfield), values(w%n, w%ny, w%nm), out(w%n, w%ny, w%nm))
        allocate (r%c, mold=state%c)
        call fields(w, state%c, .true., d, values)
        call rates(w, d, out)
        call finish(w, state%c, values, out, r%c)
        call stiff_mean(w, d, r%c)
        status = LG_OK
    end subroutine

    !> Derivative of the residual at the state in the direction dstate and,
    !> when given, the directions dbs of the field and dwt of the frequency.
    subroutine lg_steady_tangent(s, wt, bs, o, state, dstate, dr, status, dbs, dwt)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state, dstate
        type(lg_steady_state_t), intent(out) :: dr
        integer, intent(out) :: status
        complex(dp), intent(in), optional :: dbs
        real(dp), intent(in), optional :: dwt
        type(work_t) :: w
        real(dp), allocatable :: d(:, :, :), t(:, :, :), values(:, :, :), out(:, :, :)
        complex(dp), allocatable :: extra(:, :, :)

        status = LG_BAD_INPUT
        if (.not. (valid_options(o) .and. valid_surface(s, wt) .and. valid_stiffness(o, s))) return
        if (.not. (valid_state(o, state) .and. valid_state(o, dstate))) return
        call setup(s, wt, bs, o, w)
        allocate (d(w%n, w%ny, nfield), t(w%n, w%ny, nfield), values(w%n, w%ny, w%nm), out(w%n, w%ny, w%nm))
        allocate (dr%c, mold=state%c)
        call fields(w, state%c, .true., d, values)
        call fields(w, dstate%c, .false., t, values)
        call rates_tangent(w, d, t, out)
        call finish(w, dstate%c, values, out, dr%c)
        call stiff_mean_tangent(w, d, t, dr%c)
        if (present(dbs)) then
            allocate (extra, mold=state%c)
            call field_tangent(w, d, dbs, extra)
            dr%c = dr%c + extra
        end if
        if (present(dwt)) then
            if (.not. allocated(extra)) allocate (extra, mold=state%c)
            call rotation_tangent(w, d, extra)
            dr%c = dr%c + dwt*extra
            if (.not. w%absorber) dr%c(0, 0, :) = dr%c(0, 0, :) - sign(dwt, wt)*state%c(0, 0, :)
        end if
        status = LG_OK
    end subroutine

    !> Real unknowns in the units of each moment: h = 0 has l >= 0 only.
    pure integer function unknowns(w) result(n)
        type(work_t), intent(in) :: w
        n = w%nm*((2*w%k + 1) + 2*(2*w%k + 1)*w%nh)
    end function

    subroutine pack(w, c, scale, v)
        type(work_t), intent(in) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:, :)
        real(dp), intent(in) :: scale
        real(dp), intent(out) :: v(:)
        integer :: f, h, l, at

        at = 0
        do f = 1, w%nm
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
        do f = 1, w%nm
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

    !> Newton iteration from `state` at the field bs. steps: Newton steps
    !> taken; residual: norm of the residual at the result over that of the
    !> unperturbed state. LG_NOT_CONVERGED: the Newton step did not fall
    !> below tolerance x |state| within max_steps.
    subroutine lg_steady_solve(s, wt, bs, o, state, status, steps, residual)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(inout) :: state
        integer, intent(out) :: status, steps
        real(dp), intent(out) :: residual
        complex(dp) :: field

        field = bs
        call newton(s, wt, o, state, .false., bs, 0.0_dp, field, status, steps, residual)
    end subroutine

    !> The same with bs matched to an outer solution with delta0 = Delta'_0
    !> [1/m] < 0 and the field b_full it gives at the surface without a
    !> layer current: bs = b_full + i mu0 k_s e n0/delta0 int_c A_1[u] dx,
    !> int_c over |x| <= half/2. n is a multiple of 4.
    subroutine lg_steady_solve_matched(s, wt, b_full, delta0, o, state, bs, status, steps, residual)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt, delta0
        complex(dp), intent(in) :: b_full
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(inout) :: state
        complex(dp), intent(out) :: bs
        integer, intent(out) :: status, steps
        real(dp), intent(out) :: residual

        bs = 0; steps = 0; residual = 0
        status = LG_BAD_INPUT
        if (.not. delta0 < 0 .or. mod(o%n, 4) /= 0) return
        call newton(s, wt, o, state, .true., b_full, delta0, bs, status, steps, residual)
    end subroutine

    !> The same at the field bs with the frequency as an unknown that follows
    !> the force of the field on the layer current,
    !> wt = wt0 + coefficient F, F = Re(conjg(bs) I_c)/2 [N/m^2], I_c the
    !> layer current over |x| <= half/2. wt: starting value on entry, result
    !> on exit. n is a multiple of 4.
    subroutine lg_steady_solve_balanced(s, wt0, bs, coefficient, o, state, wt, status, steps, residual)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt0, coefficient
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(inout) :: state
        real(dp), intent(inout) :: wt
        integer, intent(out) :: status, steps
        real(dp), intent(out) :: residual
        complex(dp) :: field

        steps = 0; residual = 0
        status = LG_BAD_INPUT
        if (mod(o%n, 4) /= 0) return
        field = bs
        call newton(s, wt0, o, state, .false., bs, 0.0_dp, field, status, steps, residual, coefficient, wt)
    end subroutine

    !> Jacobian of the residual at the state whose fields are in d, in the
    !> units of pack: columns are the exact tangent.
    subroutine assemble(w, d, jac)
        type(work_t), intent(inout) :: w
        real(dp), intent(in) :: d(:, :, :)
        real(dp), intent(out) :: jac(:, :)
        type(work_t) :: wl
        real(dp), allocatable :: t(:, :, :), values(:, :, :), out(:, :, :), unit(:)
        complex(dp), allocatable :: dc(:, :, :), dr(:, :, :)
        integer :: k, n

        n = unknowns(w)
        ! each thread has its own copy of w: the transforms use its workspace
        !$omp parallel default(shared) private(k, wl, t, values, out, unit, dc, dr)
        wl = w
        allocate (t(w%n, w%ny, nfield), values(w%n, w%ny, w%nm), out(w%n, w%ny, w%nm), unit(n))
        allocate (dc(-w%k:w%k, 0:w%nh, w%nm), dr(-w%k:w%k, 0:w%nh, w%nm))
        !$omp do schedule(static)
        do k = 1, n
            unit = 0; unit(k) = 1
            call unpack(wl, unit, dc)
            call fields(wl, dc, .false., t, values)
            call rates_tangent(wl, d, t, out)
            call finish(wl, dc, values, out, dr)
            call stiff_mean_tangent(wl, d, t, dr)
            call pack(wl, dr, 1/wl%w0, jac(1:n, k))
        end do
        !$omp end do
        !$omp end parallel
    end subroutine

    !> Derivative of the residual with respect to the field B_s in the
    !> direction db, at the state whose fields are in d.
    subroutine field_tangent(w, d, db, dr)
        type(work_t), intent(inout) :: w
        real(dp), intent(in) :: d(:, :, :)
        complex(dp), intent(in) :: db
        complex(dp), intent(out) :: dr(-w%k:, 0:, :)
        real(dp), allocatable :: t(:, :, :), out(:, :, :)
        integer :: f

        allocate (t(w%n, w%ny, nfield), out(w%n, w%ny, w%nm))
        t = 0
        call rates_tangent(w, d, t, out, real(db*w%phase(:, 1), dp))
        do f = 1, w%nm
            call analysis(w, out(:, :, f), dr(:, :, f))
        end do
        if (.not. w%absorber) dr(0, 0, :) = 0
    end subroutine

    !> Derivative of the residual with respect to the frequency wt, which
    !> enters through the equilibrium potential, at the state whose fields
    !> are in d.
    subroutine rotation_tangent(w, d, dr)
        type(work_t), intent(inout) :: w
        real(dp), intent(in) :: d(:, :, :)
        complex(dp), intent(out) :: dr(-w%k:, 0:, :)
        real(dp), allocatable :: t(:, :, :), out(:, :, :)
        integer :: f

        allocate (t(w%n, w%ny, nfield), out(w%n, w%ny, w%nm))
        t = 0
        t(:, :, [15, 19]) = -w%b0/w%ks
        call rates_tangent(w, d, t, out)
        do f = 1, w%nm
            call analysis(w, out(:, :, f), dr(:, :, f))
        end do
        if (.not. w%absorber) dr(0, 0, :) = 0
    end subroutine

    !> First harmonic of the flow that carries the current, u - U.
    pure function net_flow(w, c) result(a)
        type(work_t), intent(in) :: w
        complex(dp), intent(in) :: c(-w%k:, 0:, :)
        complex(dp) :: a(-w%k:w%k)
        a = c(:, 1, m_u)
        if (w%ion) a = a - c(:, 1, m_ui)
    end function

    subroutine set_field(w, bs)
        type(work_t), intent(inout) :: w
        complex(dp), intent(in) :: bs
        w%by = real(bs*w%phase(:, 1), dp)
    end subroutine

    subroutine newton(s, wt, o, state, matched, b_given, delta0, bs, status, steps, residual, coefficient, rotation)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt, delta0
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(inout) :: state
        logical, intent(in) :: matched
        complex(dp), intent(in) :: b_given
        complex(dp), intent(inout) :: bs
        integer, intent(out) :: status, steps
        real(dp), intent(out) :: residual
        real(dp), intent(in), optional :: coefficient
        real(dp), intent(inout), optional :: rotation
        real(dp), parameter :: mu0 = 4e-7_dp*pi
        logical :: balanced
        type(work_t) :: w
        real(dp), allocatable :: d(:, :, :), values(:, :, :), out(:, :, :)
        real(dp), allocatable :: jac(:, :), x(:), r(:), dx(:), trial(:), column(:)
        complex(dp), allocatable :: c(:, :, :), rc(:, :, :), weight(:)
        integer, allocatable :: ipiv(:)
        complex(dp) :: coupling, db, row
        real(dp) :: reference, lam, new, bunit
        integer :: n, nt, k, l, info

        steps = 0; residual = 0
        status = LG_BAD_INPUT
        if (.not. (valid_options(o) .and. valid_surface(s, wt) .and. valid_stiffness(o, s))) return
        if (.not. valid_state(o, state)) return
        call setup(s, wt, b_given, o, w)
        balanced = present(coefficient)
        n = unknowns(w); nt = n
        if (matched) nt = n + 2
        if (balanced) nt = n + 1
        allocate (d(w%n, w%ny, nfield), values(w%n, w%ny, w%nm), out(w%n, w%ny, w%nm))
        allocate (jac(nt, nt), x(nt), r(nt), dx(nt), trial(nt), column(nt), ipiv(nt))
        allocate (c, mold=state%c); allocate (rc, mold=state%c)
        allocate (weight(-w%k:w%k))
        bunit = max(abs(b_given), tiny(1.0_dp))
        coupling = 0
        if (matched) coupling = iu*mu0*s%ks*qe*s%n0/delta0
        if (matched .or. balanced) then
            ! int_c A_1[f] dx = sum_l c(l, 1) weight(l)
            do l = -w%k, w%k
                weight(l) = 2*lg_layer_current(w%x, exp(iu*w%kx(l)*w%x), o%half/2)
            end do
        end if
        ! reference: the unperturbed state in the given field
        x = 0
        if (matched) x(n + 1) = real(b_given, dp)/bunit
        if (matched) x(n + 2) = aimag(b_given)/bunit
        call evaluate(x, r)
        reference = norm2(r(1:n))
        call pack(w, state%c, 1.0_dp, x(1:n))
        if (matched) then
            bs = b_given + coupling*sum(weight*net_flow(w, state%c))
            x(n + 1) = real(bs, dp)/bunit; x(n + 2) = aimag(bs)/bunit
        end if
        if (balanced) x(n + 1) = (rotation - wt)/w%w0
        call evaluate(x, r)
        if (reference <= 0 .and. norm2(r) <= 0) then
            status = LG_OK
            return
        end if
        status = LG_NOT_CONVERGED
        do while (steps < o%max_steps)
            ! d holds the fields of x from the last evaluation
            jac = 0
            call assemble(w, d, jac)
            if (matched) then
                do k = 1, n
                    column(1:n) = 0; column(k) = 1
                    call unpack(w, column(1:n), rc)
                    row = -coupling*sum(weight*net_flow(w, rc))/bunit
                    jac(n + 1, k) = real(row, dp); jac(n + 2, k) = aimag(row)
                end do
                do k = 1, 2
                    db = bunit*merge((1.0_dp, 0.0_dp), iu, k == 1)
                    call field_tangent(w, d, db, rc)
                    call pack(w, rc, 1/w%w0, jac(1:n, n + k))
                    jac(n + k, n + k) = 1
                end do
            end if
            if (balanced) then
                do k = 1, n
                    column(1:n) = 0; column(k) = 1
                    call unpack(w, column(1:n), rc)
                    jac(n + 1, k) = -coefficient*force(rc)/w%w0
                end do
                call rotation_tangent(w, d, rc)
                call pack(w, rc, 1.0_dp, jac(1:n, n + 1))
                jac(n + 1, n + 1) = 1
            end if
            dx = -r
            call dgesv(nt, 1, jac, nt, ipiv, dx, nt, info)
            if (info /= 0) then
                status = LG_SINGULAR
                exit
            end if
            lam = 1
            do
                trial = x + lam*dx
                call evaluate(trial, column)
                new = norm2(column)
                if (new <= norm2(r) .or. lam < 1e-3_dp) exit
                lam = lam/2
            end do
            x = trial; r = column
            steps = steps + 1
            ! the full Newton step estimates the distance to the solution; at
            ! round-off the residual no longer falls and lam is not a criterion
            if (norm2(dx) <= o%tolerance*norm2(x)) then
                status = LG_OK
                exit
            end if
        end do
        call unpack(w, x(1:n), state%c)
        if (matched) bs = bunit*cmplx(x(n + 1), x(n + 2), dp)
        if (balanced) rotation = wt + x(n + 1)*w%w0
        if (reference > 0) residual = norm2(r)/reference
    contains
        !> Force of the given field on the layer current of the state a.
        real(dp) function force(a)
            complex(dp), intent(in) :: a(-w%k:, 0:, :)
            force = real(conjg(b_given)*(-qe*s%n0)*sum(weight*net_flow(w, a)), dp)/2
        end function

        !> Residual of the unknowns a; leaves the fields of a in d and its
        !> field in w.
        subroutine evaluate(a, v)
            real(dp), intent(in) :: a(:)
            real(dp), intent(out) :: v(:)
            complex(dp) :: field, gap
            real(dp) :: now

            if (balanced) then
                now = wt + a(n + 1)*w%w0
                w%background([15, 19]) = -now*w%b0/w%ks
            end if
            field = b_given
            if (matched) field = bunit*cmplx(a(n + 1), a(n + 2), dp)
            call set_field(w, field)
            call unpack(w, a(1:n), c)
            call fields(w, c, .true., d, values)
            call rates(w, d, out)
            call finish(w, c, values, out, rc)
            call stiff_mean(w, d, rc)
            call pack(w, rc, 1/w%w0, v(1:n))
            if (matched) then
                gap = (field - b_given - coupling*sum(weight*net_flow(w, c)))/bunit
                v(n + 1) = real(gap, dp); v(n + 2) = aimag(gap)
            end if
            if (balanced) v(n + 1) = (now - wt - coefficient*force(c))/w%w0
        end subroutine
    end subroutine

    !> Growth of perturbations exp(gamma t) of a static state at the fixed
    !> field bs: gamma are the eigenvalues of the Jacobian of the residual.
    !> growth: largest Re gamma [1/s]; frequency: |Im gamma| of that
    !> eigenvalue; growing: number with Re gamma > 1e-3 /s; spectrum: all
    !> gamma [1/s].
    subroutine lg_steady_growth(s, wt, bs, o, state, growth, frequency, growing, status, spectrum, targets, modes)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt
        complex(dp), intent(in) :: bs
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        real(dp), intent(out) :: growth, frequency
        integer, intent(out) :: growing, status
        complex(dp), allocatable, intent(out), optional :: spectrum(:)
        complex(dp), intent(in), optional :: targets(:)
        type(lg_steady_state_t), allocatable, intent(out), optional :: modes(:, :)
        type(work_t) :: w
        real(dp), allocatable :: d(:, :, :), values(:, :, :), jac(:, :), wr(:), wi(:), work(:)
        real(dp), allocatable :: vr(:, :), part(:)
        real(dp) :: vl(1, 1), query(1)
        integer :: n, info, top, j, at
        character :: job

        growth = 0; frequency = 0; growing = 0
        status = LG_BAD_INPUT
        if (.not. (valid_options(o) .and. valid_surface(s, wt) .and. valid_stiffness(o, s))) return
        if (.not. valid_state(o, state)) return
        call setup(s, wt, bs, o, w)
        n = unknowns(w)
        allocate (d(w%n, w%ny, nfield), values(w%n, w%ny, w%nm), jac(n, n), wr(n), wi(n))
        call fields(w, state%c, .true., d, values)
        call assemble(w, d, jac)
        job = 'N'
        allocate (vr(1, 1))
        if (present(targets) .and. present(modes)) then
            job = 'V'
            deallocate (vr)
            allocate (vr(n, n))
        end if
        call dgeev('N', job, n, jac, n, wr, wi, vl, 1, vr, size(vr, 1), query, -1, info)
        allocate (work(int(query(1))))
        call dgeev('N', job, n, jac, n, wr, wi, vl, 1, vr, size(vr, 1), work, size(work), info)
        status = LG_SINGULAR
        if (info /= 0) return
        top = maxloc(wr, 1)
        growth = wr(top)*w%w0
        frequency = abs(wi(top))*w%w0
        growing = count(wr*w%w0 > 1e-3_dp)
        if (present(spectrum)) spectrum = w%w0*cmplx(wr, wi, dp)
        if (job == 'V') then
            allocate (modes(2, size(targets)), part(n))
            do j = 1, size(targets)
                at = minloc(abs(w%w0*cmplx(wr, wi, dp) - targets(j)), 1)
                if (wi(at) < 0) at = at - 1
                allocate (modes(1, j)%c(-w%k:w%k, 0:w%nh, w%nm), modes(2, j)%c(-w%k:w%k, 0:w%nh, w%nm))
                call unpack(w, vr(:, at), modes(1, j)%c)
                part = 0
                if (wi(at) > 0) part = vr(:, at + 1)
                call unpack(w, part, modes(2, j)%c)
            end do
        end if
        status = LG_OK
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
    !> [A/m], trapezoid on the grid; with ion flow u - U in place of u.
    function lg_steady_current(s, o, state, width) result(current)
        type(lg_surface_t), intent(in) :: s
        type(lg_steady_options_t), intent(in) :: o
        type(lg_steady_state_t), intent(in) :: state
        real(dp), intent(in) :: width
        complex(dp) :: current
        real(dp) :: x(o%n)
        complex(dp) :: a(o%n), ai(o%n)

        call lg_steady_harmonic(o, state, m_u, 1, x, a)
        if (o%ion_flow) then
            call lg_steady_harmonic(o, state, m_ui, 1, x, ai)
            a = a - ai
        end if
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
