!> Orbit spectrum of thin guiding-centre orbits on one surface of an
!! axisymmetric Boozer field (P1h stage A2, docs/alfven.md): poloidal
!! frequency omega_theta, bounce-averaged toroidal drift <Omega_tB> and the
!! orbit harmonics H_mb of a perturbation delta B = Re(dB_n(theta) e^{i n phi}),
!!   H_mb = (1/tau) int_0^tau (m v^2/2) (2 - eta B) (dB_n/B) e^{i n q theta(t)} e^{-i k omega_theta t} dt,
!! k = mb for trapped and mb + n q for passing orbits (theta(t) along the
!! field line phi = q theta), and the collisionless resonant torque at
!! omega = 0 on a Maxwellian,
!!   dT/ds = sgn(psi' iota) pi^3 n^2/(Z e) sum_mb int deta sum_roots
!!           v^3 tau |H_mb|^2 f0(v) (A1 + A2 u^2)/|dR/dv|,
!!   R = k omega_theta + n (Omega_tE + <Omega_tB>),  u = v/v_th,
!!   A1 = n_s'/n_s + Z e Phi'/T - (3/2) T'/T,  A2 = T'/T,  ' = d/ds,
!! the s derivative of ln f0 at fixed total energy, with Phi' = -Omega_tE iota psi'. The torque is that of the perturbation on
!! the species, dT/ds = -(pi n/2) int dGamma delta(R) |H|^2 n dF/dp_phi over
!! the shell ds; the phase-space volume of one orbit class per ds, deta and dv
!! is 2 pi^2 v^3 |psi' iota| tau (thin orbits, d^3v = pi v^2 B dv deta/|xi|).
!! A surface built by spectrum_surface_mode carries an electrostatic
!! shear-Alfven mode instead, whose harmonics are those of
!! Z e v_d.grad(phi)/(i omega) with the local magnetic drift v_d.
!! Lengths in m, B in T, energies in J, frequencies in rad/s.
module milca_orbit_spectrum
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_integrate_gk, only: gk_function_t, integrate_gk
    use milca_boozer_file, only: boozer_file_t, boozer_field_t, boozer_field, &
        boozer_field_eval, boozer_harmonics, spline_value, BOOZER_OK
    use milca_boozer_orbit, only: orbit_state, ORBIT_OK
    use milca_orbit_spectrum_leaves, only: orbit_spectrum_rates, orbit_spectrum_drift
    implicit none
    private
    public :: spectrum_surface_t, spectrum_species_t, spectrum_surface, spectrum_orbit, &
        spectrum_torque, spectrum_harmonic_root, spectrum_surface_mode
    integer, parameter, public :: SPECTRUM_OK = 0, SPECTRUM_BAD_INPUT = 1, &
        SPECTRUM_NO_ORBIT = 2
    ! Orbit classes: co-passing (v_par > 0), counter-passing, trapped.
    integer, parameter, public :: SPECTRUM_CO = 1, SPECTRUM_CTR = 2, SPECTRUM_TRAPPED = 3

    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> One surface s of the field file bf with the harmonics of the toroidal
    !> mode n of the perturbation file and the Chebyshev rule of n_cheb + 1
    !> Lobatto points used on each panel of an orbit leg.
    type :: spectrum_surface_t
        type(boozer_file_t), pointer :: bf => null()
        type(boozer_field_t) :: pert
        integer :: n_tor = 0, n_cheb = 0
        real(dp) :: s = 0, iota = 0, iota_s = 0, psi_prime = 0
        real(dp) :: b_min = 0, b_max = 0, theta_min = 0, theta_max = 0, b_tt_max = 0
        ! Sign of B^theta/B = iota B/(G + iota I).
        real(dp) :: theta_sign = 1
        ! Chebyshev-Lobatto points x_j = -cos(pi j/n_cheb), the cumulative
        ! integration matrix (int_{-1}^{x_j} f = sum_k cum(j, k) f(x_k)).
        real(dp), allocatable :: x(:), cum(:, :)
        ! Electrostatic mode instead of the perturbation file (spectrum_surface_mode):
        ! phi = Re sum_a f_a e^{i(m_a theta + n phi) - i omega t} [V] near s.
        logical :: has_mode = .false.
        integer, allocatable :: mode_m(:)
        complex(dp), allocatable :: mode_f(:), mode_f_s(:)
        real(dp) :: omega = 0
    end type

    !> Species: mass [kg], charge Z e [C], density [m^-3] and its s derivative,
    !> temperature [J] and its s derivative, E x B rotation Omega_tE [rad/s].
    type :: spectrum_species_t
        real(dp) :: mass = 0, charge = 0, density = 0, density_s = 0
        real(dp) :: temperature = 0, temperature_s = 0, omega_e = 0
    end type

    type, extends(gk_function_t) :: torque_integrand_t
        type(spectrum_surface_t), pointer :: surf => null()
        type(spectrum_species_t) :: sp
        integer :: mb = 0, orbit_class = 0
        real(dp) :: v_max = 0, eta_tp = 0, span = 0
    contains
        procedure :: evaluate => torque_integrand
    end type

contains

    !> Surface s of bf with the toroidal mode n_tor of pert; status SPECTRUM_OK
    !> or SPECTRUM_BAD_INPUT outside the files.
    subroutine spectrum_surface(bf, pert, n_tor, s, n_cheb, surf, status)
        type(boozer_file_t), target, intent(in) :: bf
        type(boozer_file_t), intent(in) :: pert
        integer, intent(in) :: n_tor, n_cheb
        real(dp), intent(in) :: s
        type(spectrum_surface_t), intent(out) :: surf
        integer, intent(out) :: status
        status = SPECTRUM_BAD_INPUT
        if (n_tor == 0 .or. n_cheb < 4) return
        call boozer_field(pert, n_tor, surf%pert)
        if (size(surf%pert%m) == 0) return
        call surface_geometry(bf, n_tor, s, n_cheb, surf, status)
    end subroutine spectrum_surface

    !> Surface s of bf with the electrostatic mode phi = Re sum_a f(a)
    !> e^{i(m(a) theta + n_tor phi) - i omega t} [V] of a shear-Alfven wave
    !> (E_par = 0), f_s = df/ds, instead of a perturbation file. The orbit
    !> harmonics are then those of Z e v_d.grad(phi)/(i omega), docs/alfven.md.
    subroutine spectrum_surface_mode(bf, m, n_tor, f, f_s, omega, s, n_cheb, surf, status)
        type(boozer_file_t), target, intent(in) :: bf
        integer, intent(in) :: m(:), n_tor, n_cheb
        complex(dp), intent(in) :: f(:), f_s(:)
        real(dp), intent(in) :: omega, s
        type(spectrum_surface_t), intent(out) :: surf
        integer, intent(out) :: status
        status = SPECTRUM_BAD_INPUT
        if (n_tor == 0 .or. n_cheb < 4 .or. omega == 0 .or. size(m) == 0 .or. &
            size(f) /= size(m) .or. size(f_s) /= size(m)) return
        surf%has_mode = .true.
        surf%mode_m = m
        surf%mode_f = f
        surf%mode_f_s = f_s
        surf%omega = omega
        call surface_geometry(bf, n_tor, s, n_cheb, surf, status)
    end subroutine spectrum_surface_mode

    !> B_min, B_max and the flux functions of surface s, the Chebyshev rule.
    subroutine surface_geometry(bf, n_tor, s, n_cheb, surf, status)
        type(boozer_file_t), target, intent(in) :: bf
        integer, intent(in) :: n_tor, n_cheb
        real(dp), intent(in) :: s
        type(spectrum_surface_t), intent(inout) :: surf
        integer, intent(out) :: status
        integer, parameter :: n_scan = 1024
        real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, b_t, b_tt, th, iota_v, bs(n_scan)
        integer :: j, st
        status = SPECTRUM_BAD_INPUT
        surf%bf => bf
        surf%s = s
        surf%n_tor = n_tor
        do j = 1, n_scan
            th = 2*pi*(j - 1)/n_scan
            call orbit_state(bf, s, th, bs(j), b_s, g, i, g_s, i_s, iota, psi_prime, st)
            if (st /= ORBIT_OK) return
        end do
        call spline_value(bf%axi%iota, s, iota_v, surf%iota_s)
        surf%iota = iota
        surf%psi_prime = psi_prime
        surf%theta_sign = sign(1.0_dp, iota/(g + iota*i))
        ! Maximum of B by Newton on dB/dtheta from the best scan point.
        th = 2*pi*(maxloc(bs, 1) - 1)/n_scan
        do j = 1, 50
            call orbit_state(bf, s, th, b, b_s, g, i, g_s, i_s, iota, psi_prime, st, &
                b_t=b_t, b_tt=b_tt)
            if (b_tt >= 0) exit
            th = th - b_t/b_tt
            if (abs(b_t/b_tt) < 1e-14_dp) exit
        end do
        call orbit_state(bf, s, th, b, b_s, g, i, g_s, i_s, iota, psi_prime, st, b_tt=b_tt)
        surf%theta_max = th
        surf%b_max = max(b, maxval(bs))
        surf%b_tt_max = abs(b_tt)
        ! Minimum of B by Newton on dB/dtheta from the best scan point.
        th = 2*pi*(minloc(bs, 1) - 1)/n_scan
        do j = 1, 50
            call orbit_state(bf, s, th, b, b_s, g, i, g_s, i_s, iota, psi_prime, st, &
                b_t=b_t, b_tt=b_tt)
            if (b_tt <= 0) exit
            th = th - b_t/b_tt
            if (abs(b_t/b_tt) < 1e-14_dp) exit
        end do
        call orbit_state(bf, s, th, b, b_s, g, i, g_s, i_s, iota, psi_prime, st)
        surf%theta_min = th
        surf%b_min = b
        surf%n_cheb = n_cheb
        call chebyshev_rule(n_cheb, surf%x, surf%cum)
        status = SPECTRUM_OK
    end subroutine surface_geometry

    !> One orbit at pitch eta (lambda = eta B): trapped for orbit_class =
    !> SPECTRUM_TRAPPED, else passing with v_par of the class's sign. Per unit
    !> speed: tau_hat = v tau [m], omega_hat = omega_theta/v [1/m] (signed),
    !> drift_hat = <Omega_tB> Z e/(m v^2) [1/(T m^2)], and h(k) = H_mb(k)/(m v^2/2)
    !> for the harmonics mb(:). Each orbit leg is a composite Chebyshev rule in
    !> x in [-1, 1] whose panels shrink geometrically towards the slow passage
    !> near the maximum of B, so that orbits close to the trapped-passing
    !> boundary keep their accuracy.
    subroutine spectrum_orbit(surf, eta, orbit_class, mb, tau_hat, omega_hat, drift_hat, &
            h, status)
        type(spectrum_surface_t), intent(in) :: surf
        real(dp), intent(in) :: eta
        integer, intent(in) :: orbit_class, mb(:)
        real(dp), intent(out) :: tau_hat, omega_hat, drift_hat
        complex(dp), intent(out) :: h(:)
        integer, intent(out) :: status
        real(dp), allocatable :: brk(:), x(:), theta(:), dtdx(:), drift(:), t(:), w(:)
        complex(dp), allocatable :: amp(:)
        real(dp) :: theta1, theta2, centre, width, sigma, q, kq, d_end, theta_d, half
        integer :: j, k, p, np, nn, i0, i
        status = SPECTRUM_BAD_INPUT
        h = 0
        tau_hat = 0
        omega_hat = 0
        drift_hat = 0
        p = surf%n_cheb
        q = 1/surf%iota
        if (orbit_class == SPECTRUM_TRAPPED) then
            if (eta*surf%b_min >= 1 .or. eta*surf%b_max <= 1) return
            call turning_points(theta1, theta2, status)
            if (status /= SPECTRUM_OK) return
            centre = (theta1 + theta2)/2
            width = (theta2 - theta1)/2
            ! theta = centre + width sin(pi x/2) removes the square-root turning
            ! points. The orbit is slow where B is close to its maximum, within
            ! theta_d of a turning point, i.e. pi (1 - |x|)/2 < sqrt(2 theta_d/width).
            theta_d = min(distance(theta1), distance(theta2))
            d_end = 0.4_dp*sqrt(2*theta_d/width)/pi
        else
            if (eta*surf%b_max >= 1 .or. eta < 0) return
            ! theta = theta_max + pi (1 + x): the slow passage over the maximum of
            ! B, of width sqrt((1 - eta B_max)/(eta |B''|/2)), lies at both ends.
            d_end = 0.2_dp*sqrt((1 - eta*surf%b_max)/(max(eta, tiny(1.0_dp)) &
                *surf%b_tt_max/2))/pi
        end if
        call graded_breaks(d_end, brk)
        np = size(brk) - 1
        nn = np*p
        allocate (x(0:nn), theta(0:nn), dtdx(0:nn), drift(0:nn), t(0:nn), w(0:nn), amp(0:nn))
        w = 0
        t = 0
        do j = 1, np
            half = (brk(j + 1) - brk(j))/2
            i0 = (j - 1)*p
            do i = 0, p
                x(i0 + i) = brk(j) + half*(surf%x(i) + 1)
            end do
        end do
        status = SPECTRUM_OK
        do j = 0, nn
            if (orbit_class == SPECTRUM_TRAPPED) then
                theta(j) = centre + width*sin(pi*x(j)/2)
                call leg_point(j, theta(j), pi*width*cos(pi*x(j)/2)/2, abs(x(j)) == 1)
            else
                theta(j) = surf%theta_max + pi*(1 + x(j))
                call leg_point(j, theta(j), pi, .false.)
            end if
            if (status /= SPECTRUM_OK) return
        end do
        ! Composite cumulative integral and weights of the full leg.
        do j = 1, np
            half = (brk(j + 1) - brk(j))/2
            i0 = (j - 1)*p
            t(i0 + 1:i0 + p) = t(i0) + half*matmul(surf%cum(1:p, :), dtdx(i0:i0 + p))
            w(i0:i0 + p) = w(i0:i0 + p) + half*surf%cum(p, :)
        end do
        if (orbit_class == SPECTRUM_TRAPPED) then
            tau_hat = 2*t(nn)
            omega_hat = 2*pi/tau_hat
            drift_hat = 2*sum(w*dtdx*drift)/tau_hat
            ! Leg 1 runs theta1 -> theta2 in t in [0, tau/2], leg 2 returns over
            ! the same points with t -> tau - t.
            do k = 1, size(mb)
                kq = mb(k)
                h(k) = sum(w*dtdx*amp*(exp(cmplx(0, -kq*omega_hat*t, dp)) &
                    + exp(cmplx(0, -kq*omega_hat*(tau_hat - t), dp))))/tau_hat
            end do
        else
            sigma = merge(1.0_dp, -1.0_dp, orbit_class == SPECTRUM_CO)
            tau_hat = t(nn)
            ! theta_dot = v_par B^theta/B: the orbit runs backwards in theta when
            ! sigma B^theta/B < 0, through the same points with t -> tau - t,
            ! ending at theta - 2 pi, which multiplies e^{i n q theta} by e^{-2 pi i n q}.
            omega_hat = sigma*surf%theta_sign*2*pi/tau_hat
            drift_hat = sum(w*dtdx*drift)/tau_hat
            if (omega_hat < 0) then
                t = tau_hat - t
                amp = amp*exp(cmplx(0, -2*pi*surf%n_tor*q, dp))
            end if
            do k = 1, size(mb)
                kq = mb(k) + surf%n_tor*q
                h(k) = sum(w*dtdx*amp*exp(cmplx(0, -kq*omega_hat*t, dp)))/tau_hat
            end do
        end if
    contains
        !> Rates at theta(j): dt/dx (per unit speed, positive), the drift and
        !> the drive times dB_n/B e^{i n q theta}.
        subroutine leg_point(jj, th, dthdx, turning)
            integer, intent(in) :: jj
            real(dp), intent(in) :: th, dthdx
            logical, intent(in) :: turning
            real(dp) :: b, b_s, g, i, g_s, i_s, iota, psi_prime, b_t, rate, drv, dr, dr0, drv0
            integer :: st
            call orbit_state(surf%bf, surf%s, th, b, b_s, g, i, g_s, i_s, iota, psi_prime, st, &
                b_t=b_t)
            if (st /= ORBIT_OK) then
                status = SPECTRUM_BAD_INPUT
                return
            end if
            call orbit_spectrum_rates(eta, b, b_s, g, i, g_s, i_s, iota, surf%iota_s, &
                psi_prime, rate, dr, drv)
            ! Nodes within rounding of a turning point take its limit as well.
            if (turning .or. (orbit_class == SPECTRUM_TRAPPED .and. 1 - eta*b <= 64*epsilon(1.0_dp))) then
                ! At a turning point 1 - eta B ~ eta |B_theta| width (1 - |sin|), so
                ! cos(pi x/2)/sqrt(1 - eta B) -> 1/sqrt(eta |B_theta| width/2).
                call orbit_spectrum_rates(0.0_dp, b, b_s, g, i, g_s, i_s, iota, surf%iota_s, &
                    psi_prime, rate, dr0, drv0)
                dtdx(jj) = pi*width/2/(abs(rate)*sqrt(eta*abs(b_t)*width/2))
            else
                dtdx(jj) = abs(dthdx/rate)
            end if
            drift(jj) = dr
            if (surf%has_mode) then
                amp(jj) = mode_drive(surf, th, eta, b, b_s, b_t, g, i, g_s, i_s, iota, psi_prime) &
                    *exp(cmplx(0, surf%n_tor*q*th, dp))
            else
                amp(jj) = drv*perturbation(surf, th, b)*exp(cmplx(0, surf%n_tor*q*th, dp))
            end if
        end subroutine leg_point

        !> Distance in theta from th to the nearest maximum of B.
        real(dp) function distance(th)
            real(dp), intent(in) :: th
            distance = abs(modulo(th - surf%theta_max + pi, 2*pi) - pi)
        end function distance

        !> Roots of 1 - eta B(theta) on both sides of the minimum of B.
        subroutine turning_points(a, b, st)
            real(dp), intent(out) :: a, b
            integer, intent(out) :: st
            a = crossing(-1.0_dp, st)
            if (st /= SPECTRUM_OK) return
            b = crossing(1.0_dp, st)
        end subroutine turning_points

        real(dp) function crossing(dir, st) result(th)
            real(dp), intent(in) :: dir
            integer, intent(out) :: st
            real(dp) :: lo, hi, f, f_t, bb, b_s, g, i, g_s, i_s, io, pp, b_t, step, span
            integer :: j, ost
            st = SPECTRUM_NO_ORBIT
            ! Scan from the minimum of B to the maximum on the side dir.
            span = modulo(dir*(surf%theta_max - surf%theta_min), 2*pi)
            lo = surf%theta_min
            hi = lo
            do j = 1, 1024
                hi = surf%theta_min + dir*span*j/1024
                call orbit_state(surf%bf, surf%s, hi, bb, b_s, g, i, g_s, i_s, io, pp, ost)
                if (1 - eta*bb < 0) exit
                lo = hi
            end do
            th = hi
            if (1 - eta*bb >= 0) return
            ! Newton on 1 - eta B inside the bracket [lo, hi].
            th = 0.5_dp*(lo + hi)
            do j = 1, 100
                call orbit_state(surf%bf, surf%s, th, bb, b_s, g, i, g_s, i_s, io, pp, ost, &
                    b_t=b_t)
                f = 1 - eta*bb
                f_t = -eta*b_t
                if (f == 0) exit
                if (f > 0) then
                    lo = th
                else
                    hi = th
                end if
                step = f/f_t
                if (f_t == 0 .or. (th - step - lo)*(th - step - hi) > 0) step = th - 0.5_dp*(lo + hi)
                th = th - step
                if (abs(step) <= 4*epsilon(1.0_dp)*max(1.0_dp, abs(th))) exit
            end do
            st = SPECTRUM_OK
        end function crossing
    end subroutine spectrum_orbit

    !> Panel breaks on [-1, 1]: -1, 0, 1 and the points at distances
    !> 0.5 r^k (r = 1/4) from both ends down to d_end.
    subroutine graded_breaks(d_end, brk)
        real(dp), intent(in) :: d_end
        real(dp), allocatable, intent(out) :: brk(:)
        real(dp) :: d(64)
        integer :: k, nk
        nk = 0
        do k = 0, 63
            if (0.5_dp*0.25_dp**k < d_end .and. k > 0) exit
            nk = nk + 1
            d(nk) = 0.5_dp*0.25_dp**k
        end do
        brk = [-1.0_dp, -1 + d(nk:1:-1), 0.0_dp, 1 - d(1:nk), 1.0_dp]
    end subroutine graded_breaks

    !> dB_n/B at theta for the field strength b: sum over the modes of n_tor of
    !> (bmnc - i bmns) e^{i m theta}, the perturbation file's
    !> delta B = Re sum (bmnc - i bmns) e^{i(m theta + n phi)} (NEO-2 convention,
    !> as in milca_ntv_device).
    complex(dp) function perturbation(surf, theta, b) result(eps)
        type(spectrum_surface_t), intent(in) :: surf
        real(dp), intent(in) :: theta, b
        real(dp), dimension(size(surf%pert%m)) :: bmn, bma, bmn_s, bma_s, cm, sm
        real(dp) :: iota, gc, ic, gc_s, ic_s
        integer :: k, st
        eps = 0
        call boozer_field_eval(surf%pert, surf%s, iota, gc, ic, gc_s, ic_s, bmn, bma, bmn_s, &
            bma_s, st)
        if (st /= BOOZER_OK) return
        call boozer_harmonics(surf%pert%m, theta, cm, sm)
        do k = 1, size(surf%pert%m)
            eps = eps + cmplx(bmn(k), -bma(k), dp)*cmplx(cm(k), sm(k), dp)
        end do
        eps = eps/b
    end function perturbation

    !> Z e v_d.grad(phi)/(i omega) per m v^2/2 of the surface's mode at theta on
    !> the orbit of pitch eta (phi_n = sum_a f_a e^{i m_a theta}).
    complex(dp) function mode_drive(surf, theta, eta, b, b_s, b_t, g, i, g_s, i_s, iota, &
            psi_prime) result(h)
        type(spectrum_surface_t), intent(in) :: surf
        real(dp), intent(in) :: theta, eta, b, b_s, b_t, g, i, g_s, i_s, iota, psi_prime
        real(dp) :: s_rate, theta_rate, phi_rate
        complex(dp) :: e
        integer :: a
        call orbit_spectrum_drift(eta, b, b_s, b_t, g, i, g_s, i_s, iota, psi_prime, s_rate, &
            theta_rate, phi_rate)
        h = 0
        do a = 1, size(surf%mode_m)
            e = exp(cmplx(0, surf%mode_m(a)*theta, dp))
            h = h + (s_rate*surf%mode_f_s(a) + cmplx(0, surf%mode_m(a)*theta_rate &
                + surf%n_tor*phi_rate, dp)*surf%mode_f(a))*e
        end do
        h = h/cmplx(0, surf%omega, dp)
    end function mode_drive

    !> Resonant speeds v of harmonic mb at the orbit (tau_hat, omega_hat,
    !> drift_hat): the positive roots below v_max of
    !> R(v) = k omega_hat v + n (Omega_tE + drift_hat m v^2/(Z e)), and dR/dv.
    pure subroutine spectrum_harmonic_root(sp, n_tor, kq, omega_hat, drift_hat, v_max, &
            nroot, v, dr_dv)
        type(spectrum_species_t), intent(in) :: sp
        integer, intent(in) :: n_tor
        real(dp), intent(in) :: kq, omega_hat, drift_hat, v_max
        integer, intent(out) :: nroot
        real(dp), intent(out) :: v(2), dr_dv(2)
        real(dp) :: a, b, c, disc, r(2), qq
        integer :: j
        a = n_tor*drift_hat*sp%mass/sp%charge
        b = kq*omega_hat
        c = n_tor*sp%omega_e
        nroot = 0
        v = 0
        dr_dv = 0
        if (a == 0) then
            if (b == 0) return
            r = [-c/b, -1.0_dp]
        else
            disc = b*b - 4*a*c
            if (disc < 0) return
            qq = -(b + sign(sqrt(disc), b))/2
            if (qq == 0) then
                r = [0.0_dp, -1.0_dp]
            else
                r = [qq/a, c/qq]
            end if
        end if
        do j = 1, 2
            if (r(j) > 0 .and. r(j) <= v_max) then
                nroot = nroot + 1
                v(nroot) = r(j)
                dr_dv(nroot) = 2*a*r(j) + b
            end if
        end do
    end subroutine spectrum_harmonic_root

    !> Collisionless resonant torque dT/ds [N m] of the harmonics mb(:) on the
    !> species sp, per orbit class (torque(class, k)), from speeds up to
    !> u_max v_th; eta is integrated adaptively to the relative tolerance tol.
    subroutine spectrum_torque(surf, sp, mb, u_max, tol, torque, status)
        type(spectrum_surface_t), target, intent(in) :: surf
        type(spectrum_species_t), intent(in) :: sp
        integer, intent(in) :: mb(:)
        real(dp), intent(in) :: u_max, tol
        real(dp), intent(out) :: torque(3, size(mb))
        integer, intent(out) :: status
        type(torque_integrand_t) :: f
        real(dp), parameter :: y_max = 36
        real(dp) :: res, err, eta_tp
        integer :: k, c, ierr
        status = SPECTRUM_BAD_INPUT
        torque = 0
        if (sp%mass <= 0 .or. sp%charge == 0 .or. sp%temperature <= 0) return
        f%surf => surf
        f%sp = sp
        f%v_max = u_max*sqrt(2*sp%temperature/sp%mass)
        ! The logarithmic slow-down of orbits at the trapped-passing boundary
        ! eta_tp = 1/B_max is resolved in y: eta - eta_tp = span e^{-y}.
        eta_tp = 1/surf%b_max
        f%eta_tp = eta_tp
        do k = 1, size(mb)
            do c = 1, 3
                f%mb = mb(k)
                f%orbit_class = c
                f%span = merge(1/surf%b_min - eta_tp, -eta_tp, c == SPECTRUM_TRAPPED)
                call integrate_gk(f, 0.0_dp, y_max, 0.0_dp, tol, res, err, ierr, key=21, &
                    limit=400)
                torque(c, k) = res
            end do
        end do
        status = SPECTRUM_OK
    end subroutine spectrum_torque

    !> d(dT/ds)/dy of one harmonic and orbit class (module header) at
    !> eta = eta_tp + span e^{-y}.
    function torque_integrand(self, x) result(fx)
        class(torque_integrand_t), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: fx
        real(dp) :: tau_hat, omega_hat, drift_hat, v(2), dr_dv(2), kq, vth, u, f0, a1, a2, &
            phi_s, e_kin, eta
        complex(dp) :: h(1)
        integer :: nroot, j, st
        fx = 0
        eta = self%eta_tp + self%span*exp(-x)
        call spectrum_orbit(self%surf, eta, self%orbit_class, [self%mb], tau_hat, omega_hat, &
            drift_hat, h, st)
        if (st /= SPECTRUM_OK) return
        kq = self%mb
        if (self%orbit_class /= SPECTRUM_TRAPPED) kq = kq + self%surf%n_tor/self%surf%iota
        call spectrum_harmonic_root(self%sp, self%surf%n_tor, kq, omega_hat, drift_hat, &
            self%v_max, nroot, v, dr_dv)
        vth = sqrt(2*self%sp%temperature/self%sp%mass)
        phi_s = -self%sp%omega_e*self%surf%iota*self%surf%psi_prime
        a1 = self%sp%density_s/self%sp%density + self%sp%charge*phi_s/self%sp%temperature &
            - 1.5_dp*self%sp%temperature_s/self%sp%temperature
        a2 = self%sp%temperature_s/self%sp%temperature
        do j = 1, nroot
            u = v(j)/vth
            f0 = self%sp%density/(pi**1.5_dp*vth**3)*exp(-u*u)
            e_kin = self%sp%mass*v(j)**2/2
            fx = fx + v(j)**3*(tau_hat/v(j))*e_kin**2*abs(h(1))**2*f0*(a1 + a2*u*u) &
                /abs(dr_dv(j))
        end do
        ! deta = |span| e^{-y} dy.
        fx = sign(1.0_dp, self%surf%psi_prime*self%surf%iota)*pi**3*self%surf%n_tor**2 &
            /self%sp%charge*fx*abs(self%span)*exp(-x)
    end function torque_integrand

    !> Chebyshev-Lobatto points x_j = -cos(pi j/n) and the matrix of the
    !> cumulative integral from -1 of the interpolant through them.
    subroutine chebyshev_rule(n, x, cum)
        integer, intent(in) :: n
        real(dp), allocatable, intent(out) :: x(:), cum(:, :)
        real(dp) :: tk(0:n + 1, 0:n), a(0:n + 1), b(0:n + 1), c
        integer :: j, k, col
        allocate (x(0:n), cum(0:n, 0:n))
        x = [(-cos(pi*j/n), j=0, n)]
        do j = 0, n
            do k = 0, n + 1
                tk(k, j) = cos(k*acos(max(-1.0_dp, min(1.0_dp, x(j)))))
            end do
        end do
        do col = 0, n
            ! Chebyshev coefficients of the unit vector e_col.
            do k = 0, n
                c = merge(0.5_dp, 1.0_dp, col == 0 .or. col == n)
                a(k) = 2*c*tk(k, col)/n
            end do
            a(0) = a(0)/2
            a(n) = a(n)/2
            a(n + 1) = 0
            ! int T_k = T_{k+1}/(2(k+1)) - T_{k-1}/(2(k-1)), int T_0 = T_1, int T_1 = T_2/4 + const.
            b = 0
            b(1) = a(0) - a(2)/2
            do k = 2, n + 1
                b(k) = (a(k - 1) - merge(a(k + 1), 0.0_dp, k + 1 <= n))/(2*k)
            end do
            ! F(-1) = 0 fixes b(0): T_k(-1) = (-1)^k.
            b(0) = -sum([((-1)**k*b(k), k=1, n + 1)])
            do j = 0, n
                cum(j, col) = sum(b(0:n + 1)*tk(0:n + 1, j))
            end do
        end do
    end subroutine chebyshev_rule

end module milca_orbit_spectrum
