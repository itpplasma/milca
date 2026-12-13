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
!! current, not a difference quotient.
!!
!! Roots are searched only on the scan: a pair of roots between two scan
!! points with equal signs of J is not seen. A root is stable when dJ/dE_r >
!! 0 (eps dE_r/dt = -J); a stable root with E_r < 0 is the ion root, with
!! E_r >= 0 the electron root.
module milca_dk_ambipolar
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_dk_surface, only: surface_transport, surface_fluxes, SURFACE_OK
    use milca_dk_collop, only: collop_species_t, collop_grid_t, COLLOP_LORENTZ
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_electric, dk_ambipolar_electric_jvp, &
        dk_ambipolar_radial, dk_ambipolar_radial_jvp, dk_ambipolar_segment
    implicit none
    private
    public :: ambipolar_surface_t, ambipolar_point_t, ambipolar_root_t
    public :: ambipolar_current, ambipolar_roots, ambipolar_select, ambipolar_current_fn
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
        real(dp) :: q = 0, i_over_g = 0, kappa = 0, psi_r = 0
        type(collop_species_t), allocatable :: species(:)
        real(dp), allocatable :: lnlambda(:, :), dln_n(:), dln_t(:)
        type(collop_grid_t) :: grid
    end type

    !> J [A/m^2] and dJ/dE_r [A/(V m)] at E_r [V/m], with the radial particle
    !> flux density [1/(m^2 s)] and kinetic-energy flux density [W/m^2] of
    !> every species and the FGMRES iterations of surface_transport.
    type :: ambipolar_point_t
        real(dp) :: er = 0, current = 0, slope = 0
        real(dp), allocatable :: gamma_r(:), q_r(:)
        integer :: iterations = 0
    end type

    !> A root E_r [V/m] of J, dJ/dE_r there, its kind and the Newton steps.
    type :: ambipolar_root_t
        real(dp) :: er = 0, slope = 0
        integer :: kind = ROOT_UNSTABLE, steps = 0
    end type

    abstract interface
        !> J and dJ/dE_r at er; status AMBIPOLAR_OK on success.
        subroutine ambipolar_current_fn(er, current, slope, status)
            import :: dp
            real(dp), intent(in) :: er
            real(dp), intent(out) :: current, slope
            integer, intent(out) :: status
        end subroutine ambipolar_current_fn
    end interface

contains

    subroutine ambipolar_current(s, er, p, status)
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: er
        type(ambipolar_point_t), intent(out) :: p
        integer, intent(out) :: status
        real(dp), allocatable :: d(:, :, :, :), d_rate(:, :, :, :), particle(:), energy(:), &
            flow(:), particle_rate(:), particle_phi(:), unused(:), zero(:)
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
            particle_rate(ns), particle_phi(ns), unused(ns), zero(ns))
        zero = 0
        status = AMBIPOLAR_SOLVE
        call surface_transport(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%species, &
            s%lnlambda, s%grid, s%model, s%n_leg, d, p%iterations, st, &
            electric_rate=rate, d_drate=d_rate)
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
            particle_phi, unused, flow, st)
        if (st /= SURFACE_OK) return
        allocate (p%gamma_r(ns), p%q_r(ns))
        p%er = er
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
        status = AMBIPOLAR_OK
    end subroutine ambipolar_current

    !> All roots of fn bracketed on the increasing scan er(:), refined by
    !> Newton steps safeguarded by bisection to |step| <= tolerance [V/m].
    !> current and slope return fn on the scan.
    subroutine ambipolar_roots(fn, er, tolerance, roots, current, slope, status)
        procedure(ambipolar_current_fn) :: fn
        real(dp), intent(in) :: er(:), tolerance
        type(ambipolar_root_t), allocatable, intent(out) :: roots(:)
        real(dp), intent(out) :: current(:), slope(:)
        integer, intent(out) :: status
        type(ambipolar_root_t) :: found(size(er))
        integer :: i, n, st

        status = AMBIPOLAR_BAD_INPUT
        allocate (roots(0))
        if (size(er) < 2 .or. size(current) /= size(er) .or. size(slope) /= size(er)) return
        if (any(er(2:) <= er(:size(er) - 1)) .or. .not. (tolerance > 0)) return
        do i = 1, size(er)
            call fn(er(i), current(i), slope(i), st)
            if (st /= AMBIPOLAR_OK) then
                status = st
                return
            end if
        end do
        n = 0
        do i = 1, size(er) - 1
            if (current(i) == 0) then
                n = n + 1
                found(n) = classified(er(i), slope(i), 0)
            else if (current(i)*current(i + 1) < 0) then
                n = n + 1
                call refine(fn, er(i), er(i + 1), current(i), current(i + 1), slope(i), &
                    slope(i + 1), tolerance, found(n), st)
                if (st /= AMBIPOLAR_OK) then
                    status = st
                    return
                end if
            end if
        end do
        if (current(size(er)) == 0) then
            n = n + 1
            found(n) = classified(er(size(er)), slope(size(er)), 0)
        end if
        roots = found(:n)
        status = merge(AMBIPOLAR_OK, AMBIPOLAR_NO_ROOT, n > 0)
    end subroutine ambipolar_roots

    subroutine refine(fn, a0, b0, ja, jb, sa, sb, tolerance, root, status)
        procedure(ambipolar_current_fn) :: fn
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
            if (sx == 0 .or. .not. (trial > a .and. trial < b)) trial = (a + b)/2
            step = trial - x
            x = trial
            call fn(x, fx, sx, status)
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
    !> integrated by cubic Hermite segments through the scan and the roots.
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
            call dk_ambipolar_segment(x(order(i)) - x(order(i - 1)), j(order(i - 1)), &
                j(order(i)), s(order(i - 1)), s(order(i)), piece)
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
