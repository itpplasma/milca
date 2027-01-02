!> Ambipolar radial electric field E_r of one 3D surface from local
!! drift-kinetic fluxes (stage K1 of drift-kinetics.md): the radial current
!! J(E_r) = sum_a Z_a e <Gamma_a.grad r> of surface_transport, its exact
!! derivative dJ/dE_r, all roots of J = 0 bracketed on a scan, their
!! stability and the root selected by the equal-area rule
!! (docs/ambipolar-electric-field.md).
!!
!! The electric field enters twice: through the force Z e Phi'/T of the
!! Maxwellian drive and through the incompressible E x B rate of the kinetic
!! equation. The slope dJ/dE_r adds the flux of the force derivative (fluxes
!! are linear in the forces) and the flux of the matrix derivative d_drate
!! that surface_transport returns, so it is the derivative of the discrete
!! current, not a difference quotient. Without a parallel electric field the
!! radial fluxes need only the density and temperature drives, so the
!! inductive drive is not solved.
!!
!! Scan intervals where |J| has a local minimum near zero are bisected, so
!! that root pairs between scan points are bracketed. A root is stable when
!! dJ/dE_r > 0 (eps dE_r/dt = -J), and a stable root with E_r < 0 is the ion
!! root, with E_r >= 0 the electron root. At E_r = 0 the slope is not
!! evaluated (NaN), see ambipolar_current.
module milca_dk_ambipolar
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, &
        ieee_quiet_nan
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_ions
    use milca_dk_surface, only: surface_transport, surface_fluxes, SURFACE_OK
    use milca_dk_surface_gpu, only: surface_device_t
    use milca_dk_collop, only: collop_species_t, collop_grid_t, COLLOP_LORENTZ
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_electric, dk_ambipolar_electric_jvp, &
        dk_ambipolar_radial, dk_ambipolar_radial_jvp, dk_ambipolar_segment
    implicit none
    private
    public :: ambipolar_surface_t, ambipolar_point_t, ambipolar_root_t
    public :: ambipolar_current, ambipolar_roots, ambipolar_select, radial_current_t
    public :: ambipolar_refine, ambipolar_logarithms, coarser_resolution
    !> Coarser solutions of an estimate of the numerical error, see coarser_resolution
    integer, parameter, public :: COARSER = 3
    integer, parameter, public :: AMBIPOLAR_OK = 0, AMBIPOLAR_BAD_INPUT = 1, &
        AMBIPOLAR_SOLVE = 2, AMBIPOLAR_NO_ROOT = 3
    integer, parameter, public :: ROOT_ION = 1, ROOT_UNSTABLE = 2, ROOT_ELECTRON = 3
    real(dp), parameter :: elementary = 1.602176634e-19_dp
    integer, parameter :: max_newton = 60

    !> One surface: b, nper, q, i_over_g, kappa and n_leg as in
    !> surface_transport, psi_r = dpsi/dr [T m] (psi the toroidal flux over
    !> 2 pi, r the radius of the E_r convention), species, Coulomb
    !> logarithms, speed grid, collision model, and the logarithmic radial
    !> gradients d ln n_a/dr and d ln T_a/dr [1/m].
    type :: ambipolar_surface_t
        real(dp), allocatable :: b(:, :)
        integer :: nper = 1, n_leg = 0, model = COLLOP_LORENTZ
        type(surface_device_t) :: gpu
        real(dp) :: q = 0, i_over_g = 0, kappa = 0, psi_r = 0
        type(collop_species_t), allocatable :: species(:)
        real(dp), allocatable :: lnlambda(:, :), dln_n(:), dln_t(:)
        type(collop_grid_t) :: grid
    end type

    !> J [A/m^2] and dJ/dE_r [A/(V m)] at E_r [V/m], with the radial particle
    !> flux density [1/(m^2 s)] and kinetic-energy flux density [W/m^2] of
    !> every species and the FGMRES iterations of surface_transport. gamma_part
    !> and q_part (species, drive) are the shares of both fluxes driven by
    !> dn/dr, dT/dr and E_r, each at the other two zero in the forces and the
    !> E x B rate of E_r kept, so that they add up to gamma_r and q_r.
    type :: ambipolar_point_t
        real(dp) :: er = 0, current = 0, slope = 0
        real(dp), allocatable :: gamma_r(:), q_r(:), gamma_part(:, :), q_part(:, :)
        integer :: iterations = 0
    end type

    !> A root E_r [V/m] of J, dJ/dE_r there, its kind and the Newton steps.
    type :: ambipolar_root_t
        real(dp) :: er = 0, slope = 0
        integer :: kind = ROOT_UNSTABLE, steps = 0
    end type

    !> Radial current as a function of E_r. An object, because an internal procedure as argument
    !> needs a trampoline.
    type, abstract :: radial_current_t
    contains
        procedure(radial_current_at), deferred :: at
    end type radial_current_t

    abstract interface
        !> J and dJ/dE_r at er; status AMBIPOLAR_OK on success.
        subroutine radial_current_at(self, er, current, slope, status)
            import :: dp, radial_current_t
            class(radial_current_t), intent(inout) :: self
            real(dp), intent(in) :: er
            real(dp), intent(out) :: current, slope
            integer, intent(out) :: status
        end subroutine radial_current_at
    end interface

contains

    !> Resolution number direction = 1 to COARSER of an estimate of the numerical error: two thirds
    !> of the points on the surface, two thirds of the Legendre polynomials or one element less in
    !> speed, one after the other, since together their changes may cancel. The error is twice the
    !> sum of the changes (docs/bootstrap-current.md, "Numerical errors").
    pure subroutine coarser_resolution(direction, ntheta, nzeta, legendre, elements, status)
        integer, intent(in) :: direction
        integer, intent(inout) :: ntheta, nzeta, legendre, elements
        integer, intent(out) :: status
        status = AMBIPOLAR_BAD_INPUT
        if (ntheta < 5 .or. legendre < 6 .or. elements < 2) return
        select case (direction)
        case (1); ntheta = 2*(ntheta/3) + 1; nzeta = 2*(nzeta/3) + 1
        case (2); legendre = 2*(legendre/3)
        case (3); elements = elements - 1
        end select
        status = AMBIPOLAR_OK
    end subroutine coarser_resolution

    !> Coulomb logarithms of all pairs, the first species are the electrons
    pure function ambipolar_logarithms(species) result(l)
        type(collop_species_t), intent(in) :: species(:)
        real(dp) :: l(size(species), size(species))
        real(dp) :: light, screening
        integer :: k, j
        associate (t => species%t/elementary, n => species%n, z => species%z, m => species%m)
            call coulomb_electron(n(1), t(1), light)
            l = light
            screening = sum(n(2:)*z(2:)**2/t(2:))
            do k = 2, size(species)
                do j = 2, size(species)
                    l(j, k) = coulomb_ions(screening, z(j)*z(k), m(j), t(j), m(k), t(k))
                end do
            end do
        end associate
    end function ambipolar_logarithms

    !> Newton steps from er to the root of J next to it until the step is below tolerance [V/m]. p
    !> is J and the fluxes at the last er before its step.
    subroutine ambipolar_refine(s, er, tolerance, p, status)
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(inout) :: er
        real(dp), intent(in) :: tolerance
        type(ambipolar_point_t), intent(out) :: p
        integer, intent(out) :: status
        integer :: k
        do k = 1, 12
            call ambipolar_current(s, er, p, status)
            if (status /= AMBIPOLAR_OK) return
            er = er - p%current/p%slope
            if (abs(p%current/p%slope) < tolerance) return
        end do
        status = AMBIPOLAR_NO_ROOT
    end subroutine ambipolar_refine

    subroutine ambipolar_current(s, er, p, status)
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: er
        type(ambipolar_point_t), intent(out) :: p
        integer, intent(out) :: status
        real(dp), allocatable :: d(:, :, :, :), d_rate(:, :, :, :), particle(:), energy(:), &
            flow(:), particle_rate(:), particle_phi(:), energy_phi(:), unused(:), zero(:), &
            part(:, :), part_q(:, :), part_j(:, :)
        real(dp) :: phi_prime, rate, dphi, drate, dgamma, dq, dcurrent, current
        integer :: ns, a, st

        status = AMBIPOLAR_BAD_INPUT
        ns = size(s%species)
        if (ns < 2 .or. .not. allocated(s%b)) return
        if (size(s%dln_n) /= ns .or. size(s%dln_t) /= ns) return
        if (.not. ieee_is_finite(er) .or. s%psi_r == 0) return
        call dk_ambipolar_electric(er, s%psi_r, s%q, s%i_over_g, phi_prime, rate)
        call dk_ambipolar_electric_jvp(er, s%psi_r, s%q, s%i_over_g, 1.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, dphi, drate)
        allocate (d(ns, ns, 3, 3), d_rate(ns, ns, 3, 3), particle(ns), energy(ns), flow(ns), &
            particle_rate(ns), particle_phi(ns), energy_phi(ns), unused(ns), zero(ns), &
            part(ns, 3), part_q(ns, 3), part_j(ns, 3))
        zero = 0
        status = AMBIPOLAR_SOLVE
        if (er == 0) then
            ! Without E x B the pitch-independent functions constant along the
            ! field lines of a near-rational truncated surface are almost in the
            ! null space, and the rate derivative excites them: J only.
            call surface_transport(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%species, &
                s%lnlambda, s%grid, s%model, s%n_leg, d, p%iterations, st, &
                electric_rate=rate, drives=[.true., .true., .false.], gpu=s%gpu)
            d_rate = 0
        else
            call surface_transport(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%species, &
                s%lnlambda, s%grid, s%model, s%n_leg, d, p%iterations, st, &
                electric_rate=rate, d_drate=d_rate, drives=[.true., .true., .false.], &
                gpu=s%gpu)
        end if
        if (st /= SURFACE_OK) return
        call surface_fluxes(d, s%q, s%i_over_g, s%species, s%dln_n/s%psi_r, &
            s%dln_t/s%psi_r, phi_prime, 0.0_dp, particle, energy, flow, st)
        if (st /= SURFACE_OK) return
        ! Fluxes are linear in the forces: the matrix derivative at fixed
        ! forces plus the flux of the force derivative alone.
        call surface_fluxes(d_rate, s%q, s%i_over_g, s%species, s%dln_n/s%psi_r, &
            s%dln_t/s%psi_r, phi_prime, 0.0_dp, particle_rate, unused, flow, st)
        if (st /= SURFACE_OK) return
        call surface_fluxes(d, s%q, s%i_over_g, s%species, zero, zero, dphi, 0.0_dp, &
            particle_phi, energy_phi, flow, st)
        if (st /= SURFACE_OK) return
        call surface_fluxes(d, s%q, s%i_over_g, s%species, s%dln_n/s%psi_r, zero, 0.0_dp, &
            0.0_dp, part(:, 1), part_q(:, 1), flow, st)
        if (st /= SURFACE_OK) return
        call surface_fluxes(d, s%q, s%i_over_g, s%species, zero, s%dln_t/s%psi_r, 0.0_dp, &
            0.0_dp, part(:, 2), part_q(:, 2), flow, st)
        if (st /= SURFACE_OK) return
        ! Phi' is proportional to E_r
        part(:, 3) = er*particle_phi
        part_q(:, 3) = er*energy_phi
        allocate (p%gamma_r(ns), p%q_r(ns), p%gamma_part(ns, 3), p%q_part(ns, 3))
        p%er = er
        call dk_ambipolar_radial(part, part_q, s%psi_r, 0.0_dp, elementary, p%gamma_part, &
            p%q_part, part_j)
        do a = 1, ns
            call dk_ambipolar_radial(particle(a), energy(a), s%psi_r, s%species(a)%z, &
                elementary, p%gamma_r(a), p%q_r(a), current)
            call dk_ambipolar_radial_jvp(particle(a), energy(a), s%psi_r, s%species(a)%z, &
                elementary, particle_rate(a)*drate + particle_phi(a), 0.0_dp, 0.0_dp, &
                0.0_dp, 0.0_dp, dgamma, dq, dcurrent)
            p%current = p%current + current
            p%slope = p%slope + dcurrent
        end do
        if (.not. all(ieee_is_finite([p%current, p%slope]))) return
        if (er == 0) p%slope = ieee_value(1.0_dp, ieee_quiet_nan)
        status = AMBIPOLAR_OK
    end subroutine ambipolar_current

    !> All roots of fn on the increasing scan points scan(:). An interval
    !> whose ends have equal signs of J, slopes that both point towards zero
    !> (|J| falls inwards) and a cubic Hermite interpolant that dips below half
    !> the smaller end |J| may hide a root pair. It is bisected until one of
    !> these fails or it is narrower than 10 tolerance. Sign changes are refined by Newton steps safeguarded by
    !> bisection to |step| <= tolerance [V/m]. er, current and slope return
    !> fn on the refined scan. A slope fn cannot give is NaN: Newton then
    !> falls back to bisection, and the dip test uses the difference quotient
    !> with the neighbouring scan point.
    subroutine ambipolar_roots(fn, scan, tolerance, roots, er, current, slope, status)
        class(radial_current_t), intent(inout) :: fn
        real(dp), intent(in) :: scan(:), tolerance
        type(ambipolar_root_t), allocatable, intent(out) :: roots(:)
        real(dp), allocatable, intent(out) :: er(:), current(:), slope(:)
        integer, intent(out) :: status
        type(ambipolar_root_t), allocatable :: found(:)
        real(dp) :: x, j, sj
        integer :: i, n, st

        status = AMBIPOLAR_BAD_INPUT
        allocate (roots(0), er(0), current(0), slope(0))
        if (size(scan) < 2) return
        if (any(scan(2:) <= scan(:size(scan) - 1)) .or. .not. (tolerance > 0)) return
        do i = 1, size(scan)
            call fn%at(scan(i), j, sj, st)
            if (st /= AMBIPOLAR_OK) then
                status = st
                return
            end if
            er = [er, scan(i)]; current = [current, j]; slope = [slope, sj]
        end do
        i = 1
        do while (i < size(er))
            if (hides_pair(i)) then
                x = (er(i) + er(i + 1))/2
                call fn%at(x, j, sj, st)
                if (st /= AMBIPOLAR_OK) then
                    status = st
                    return
                end if
                er = [er(:i), x, er(i + 1:)]
                current = [current(:i), j, current(i + 1:)]
                slope = [slope(:i), sj, slope(i + 1:)]
            else
                i = i + 1
            end if
        end do
        allocate (found(size(er)))
        n = 0
        do i = 1, size(er)
            if (current(i) == 0) then
                n = n + 1
                found(n) = classified(er(i), slope(i), 0)
            else if (i < size(er)) then
                if (current(i)*current(i + 1) >= 0) cycle
                n = n + 1
                call refine(fn, er(i), er(i + 1), current(i), current(i + 1), slope(i), &
                    slope(i + 1), tolerance, found(n), st)
                if (st /= AMBIPOLAR_OK) then
                    status = st
                    return
                end if
            end if
        end do
        roots = found(:n)
        status = merge(AMBIPOLAR_OK, AMBIPOLAR_NO_ROOT, n > 0)
    contains
        logical function hides_pair(k)
            integer, intent(in) :: k
            real(dp) :: sl, sr
            hides_pair = .false.
            if (current(k)*current(k + 1) <= 0) return
            if (er(k + 1) - er(k) <= 10*tolerance) return
            sl = known_slope(k, k - 1)
            sr = known_slope(k + 1, k + 2)
            if (.not. (current(k)*sl < 0 .and. current(k + 1)*sr > 0)) return
            hides_pair = deep_dip(k, sl, sr)
        end function hides_pair

        !> The slope at point k, or without one the difference quotient with
        !> its outer neighbour o (with the inner one at the ends of the scan).
        real(dp) function known_slope(k, o) result(sk)
            integer, intent(in) :: k, o
            integer :: m
            sk = slope(k)
            if (.not. ieee_is_nan(sk)) return
            m = o
            if (m < 1 .or. m > size(er)) m = 2*k - o
            sk = (current(m) - current(k))/(er(m) - er(k))
        end function known_slope

        !> The cubic Hermite interpolant with end slopes sl, sr falls below
        !> half the smaller end value of |J| or changes sign.
        logical function deep_dip(k, sl, sr)
            integer, intent(in) :: k
            real(dp), intent(in) :: sl, sr
            real(dp) :: h, t, h00, h10, h01, h11, v
            integer :: m
            deep_dip = .true.
            h = er(k + 1) - er(k)
            do m = 1, 31
                t = m/32.0_dp
                h00 = (1 + 2*t)*(1 - t)**2; h10 = t*(1 - t)**2
                h01 = t*t*(3 - 2*t); h11 = t*t*(t - 1)
                v = h00*current(k) + h*h10*sl + h01*current(k + 1) + h*h11*sr
                if (v*current(k) < 0 .or. &
                    abs(v) < 0.5_dp*min(abs(current(k)), abs(current(k + 1)))) return
            end do
            deep_dip = .false.
        end function deep_dip
    end subroutine ambipolar_roots

    subroutine refine(fn, a0, b0, ja, jb, sa, sb, tolerance, root, status)
        class(radial_current_t), intent(inout) :: fn
        real(dp), intent(in) :: a0, b0, ja, jb, sa, sb, tolerance
        type(ambipolar_root_t), intent(out) :: root
        integer, intent(out) :: status
        real(dp) :: a, b, fa, x, fx, sx, step, trial
        integer :: k

        a = a0; b = b0; fa = ja
        if (abs(ja) <= abs(jb)) then
            x = a0; fx = ja; sx = sa
        else
            x = b0; fx = jb; sx = sb
        end if
        do k = 1, max_newton
            trial = x - fx/sx
            if (ieee_is_nan(sx) .or. sx == 0 .or. .not. (trial > a .and. trial < b)) &
                trial = (a + b)/2
            step = trial - x
            x = trial
            call fn%at(x, fx, sx, status)
            if (status /= AMBIPOLAR_OK) return
            if (fx == 0 .or. abs(step) <= tolerance) exit
            if (fa*fx < 0) then
                b = x
            else
                a = x
                fa = fx
            end if
            if (b - a <= tolerance) exit
        end do
        ! The sign change of the bracket fixes the stability when the slope
        ! at the root is unavailable.
        if (ieee_is_nan(sx)) sx = sign(1.0_dp, jb - ja)
        root = classified(x, sx, k)
        status = AMBIPOLAR_OK
    end subroutine refine

    pure function classified(er, slope, steps) result(r)
        real(dp), intent(in) :: er, slope
        integer, intent(in) :: steps
        type(ambipolar_root_t) :: r
        r%er = er
        r%slope = slope
        r%steps = steps
        if (slope <= 0) then
            r%kind = ROOT_UNSTABLE
        else if (er < 0) then
            r%kind = ROOT_ION
        else
            r%kind = ROOT_ELECTRON
        end if
    end function classified

    !> Index of the selected root: the stable root with the smallest
    !> potential U(E_r) = int J dE_r (docs/ambipolar-electric-field.md),
    !> integrated by cubic Hermite segments through the scan and the roots
    !> (trapezoids next to a point without slope).
    !> potential(k) is U at root k relative to the first root [A V/m^3].
    subroutine ambipolar_select(roots, er, current, slope, selected, potential, status)
        type(ambipolar_root_t), intent(in) :: roots(:)
        real(dp), intent(in) :: er(:), current(:), slope(:)
        integer, intent(out) :: selected
        real(dp), intent(out) :: potential(:)
        integer, intent(out) :: status
        real(dp) :: x(size(er) + size(roots)), j(size(x)), s(size(x)), u(size(x)), piece
        integer :: order(size(x)), i, k, n, m

        status = AMBIPOLAR_BAD_INPUT
        selected = 0
        potential = 0
        if (size(potential) /= size(roots) .or. size(roots) < 1) return
        if (size(current) /= size(er) .or. size(slope) /= size(er)) return
        n = size(er)
        m = size(x)
        x(:n) = er; j(:n) = current; s(:n) = slope
        x(n + 1:) = roots%er; j(n + 1:) = 0; s(n + 1:) = roots%slope
        order = sorted(x)
        u(order(1)) = 0
        do i = 2, m
            if (ieee_is_nan(s(order(i - 1))) .or. ieee_is_nan(s(order(i)))) then
                call dk_ambipolar_segment(x(order(i)) - x(order(i - 1)), j(order(i - 1)), &
                    j(order(i)), 0.0_dp, 0.0_dp, piece)
            else
                call dk_ambipolar_segment(x(order(i)) - x(order(i - 1)), j(order(i - 1)), &
                    j(order(i)), s(order(i - 1)), s(order(i)), piece)
            end if
            u(order(i)) = u(order(i - 1)) + piece
        end do
        do k = 1, size(roots)
            potential(k) = u(n + k) - u(n + 1)
            if (roots(k)%kind == ROOT_UNSTABLE) cycle
            if (selected == 0) then
                selected = k
            else if (potential(k) < potential(selected)) then
                selected = k
            end if
        end do
        status = merge(AMBIPOLAR_OK, AMBIPOLAR_NO_ROOT, selected > 0)
    end subroutine ambipolar_select

    !> Permutation sorting x ascending (insertion sort; scans are short).
    pure function sorted(x) result(order)
        real(dp), intent(in) :: x(:)
        integer :: order(size(x)), i, k, t
        order = [(i, i=1, size(x))]
        do i = 2, size(x)
            k = i
            do while (k > 1)
                if (x(order(k - 1)) <= x(order(k))) exit
                t = order(k); order(k) = order(k - 1); order(k - 1) = t
                k = k - 1
            end do
        end do
    end function sorted
end module milca_dk_ambipolar
