!> Derivatives of fluxes, bootstrap current and ambipolar electric field on a surface without
!! symmetry (docs/drift-kinetics.md), hydrogen plasma with electrons and ions of different
!! temperatures:
!!   fluxes     derivatives of a weighted sum of all fluxes and flows at a given electric field
!!              against differences of the fluxes of changed surfaces with a new table each,
!!   current    derivatives of the bootstrap current at the ambipolar field and of this field
!!              against differences of solved roots,
!!   symmetric  the first check in a field with one angle and without electric drift,
!!   operator, operator_current
!!              the first two checks with the full linearised operator,
!!   kinetic    bootstrap current, electric field and all derivatives of the moment form against
!!              those of the full solver with the same operator, COLLOP_MOMENTUM.
program test_dk_moment_gradient
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_root_t, ambipolar_point_t, &
        ambipolar_current, AMBIPOLAR_OK
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_electric
    use milca_dk_collop, only: collop_species_t, collop_make_grid, COLLOP_FULL, &
        COLLOP_MOMENTUM
    use milca_dk_moment, only: moment_table_t, moment_table, moment_rows_t, full_collisions, &
        MOMENT_OK
    use milca_dk_surface_adjoint, only: surface_target_t, surface_gradient_t
    use milca_dk_surface_gradient, only: surface_gradients
    use milca_dk_moment_gradient, only: moment_gradient_t, moment_flux_gradient, &
        moment_surface_gradient, moment_ambipolar, moment_ambipolar_gradient
    use milca_dk_surface, only: surface_transport, surface_fluxes, SURFACE_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), ev = 1.602176634e-19_dp, u = 1.66053906660e-27_dp
    integer, parameter :: inputs = 10, all_inputs = inputs + 1
    character(8), parameter :: names(all_inputs) = [character(8) :: 'B', 'B one', 'q', 'I/G', &
        'kappa', 'psi_r', 'n_e', 'n_i', 'T_e', 'T_i', 'all']
    type(ambipolar_surface_t) :: base
    real(dp), allocatable :: pattern(:, :)
    character(16) :: which
    logical :: full = .false.
    integer :: st
    call get_command_argument(1, which)
    select case (which)
    case ('fluxes'); call prepare(7, 7, 5); call derivatives(.false., 9.0e3_dp)
    case ('symmetric'); call prepare(15, 1, 1); call derivatives(.false., 0.0_dp)
    case ('current'); call prepare(7, 7, 5); call derivatives(.true., 0.0_dp)
    case ('operator', 'operator_current')
        full = .true.
        call prepare(7, 5, 5)
        call derivatives(which == 'operator_current', 9.0e3_dp)
    case ('kinetic'); call prepare(9, 9, 5); call kinetic()
    case default; error stop 'unknown case'
    end select
contains
    subroutine prepare(nt, nz, nper)
        integer, intent(in) :: nt, nz, nper
        integer :: i, j
        allocate (base%b(nt, nz), pattern(nt, nz))
        do j = 1, nz
            do i = 1, nt
                associate (t => 2*pi*(i - 1)/nt, z => 2*pi*(j - 1)/nz)
                    base%b(i, j) = 1 - 0.1_dp*cos(t)
                    if (nz > 1) base%b(i, j) = base%b(i, j) - 0.05_dp*cos(t - z) + 0.03_dp*cos(z)
                    pattern(i, j) = cos(2*t - z) + 0.4_dp*sin(t) + 0.3_dp*cos(2*z) + 0.2_dp
                end associate
            end do
        end do
        base%nper = nper; base%n_leg = merge(12, 24, full); base%model = COLLOP_FULL
        base%q = 1/0.87_dp; base%i_over_g = merge(0.02_dp, 0.0_dp, nz > 1)
        base%kappa = 0.87_dp/5.5_dp; base%psi_r = 1.2_dp
        base%species = [collop_species_t(9.1093837015e-31_dp, -1.0_dp, 8.0e19_dp, 2500*ev), &
            collop_species_t(1.00784_dp*u, 1.0_dp, 8.0e19_dp, 2000*ev)]
        base%lnlambda = reshape([16.0_dp, 16.0_dp, 16.0_dp, 17.5_dp], [2, 2])
        base%dln_n = [-1.0_dp, -1.0_dp]; base%dln_t = [-4.0_dp, -3.0_dp]
        call collop_make_grid(5.0_dp, 4, 5, base%grid, st)
        if (st /= 0) error stop 'grid'
    end subroutine prepare

    subroutine tabulate(s, table)
        type(ambipolar_surface_t), intent(in) :: s
        type(moment_table_t), intent(out) :: table
        integer :: k
        ! Nodes that do not move with the surface
        real(dp), parameter :: unit = 0.15_dp
        if (size(s%b, 2) == 1) then
            call moment_table(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%n_leg, &
                [(unit*10**(-6 + k/4.0_dp), k=0, 40)], [(0.0_dp, k=1, 0)], table, st)
        else
            call moment_table(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%n_leg, &
                [(unit*10**(-6 + k/4.0_dp), k=0, 40)], [(unit*10**(-5 + k/5.0_dp), k=0, 25)], &
                table, st)
        end if
        if (st /= MOMENT_OK) error stop 'table'
    end subroutine tabulate

    function weights(current) result(w)
        !! Fluxes of every kind, or the bootstrap current <j.b>
        logical, intent(in) :: current
        type(surface_target_t) :: w
        w%flow = base%species%z*base%species%n*ev
        w%particle = [0.0_dp, 0.0_dp]; w%energy = w%particle
        if (current) return
        w%flow = [0.3_dp, -1.0_dp]*w%flow
        w%particle = [2.0e-16_dp, 1.0e-16_dp]; w%energy = [0.5_dp, -0.8_dp]
    end function weights

    function changed(input, step) result(s)
        integer, intent(in) :: input
        real(dp), intent(in) :: step
        type(ambipolar_surface_t) :: s
        integer :: i
        if (input == all_inputs) then
            s = base
            do i = 1, inputs
                call add(s, i, step*scale(i))
            end do
        else
            s = base
            call add(s, input, step)
        end if
    end function changed

    subroutine add(s, input, step)
        type(ambipolar_surface_t), intent(inout) :: s
        integer, intent(in) :: input
        real(dp), intent(in) :: step
        select case (input)
        case (1); s%b = s%b + step*pattern
        case (2); s%b(3, 1) = s%b(3, 1) + step
        case (3); s%q = s%q + step
        case (4); s%i_over_g = s%i_over_g + step
        case (5); s%kappa = s%kappa + step
        case (6); s%psi_r = s%psi_r + step
        case (7, 8); s%dln_n(input - 6) = s%dln_n(input - 6) + step
        case (9, 10); s%dln_t(input - 8) = s%dln_t(input - 8) + step
        end select
    end subroutine add

    recursive function along(g, input) result(d)
        class(surface_gradient_t), intent(in) :: g
        integer, intent(in) :: input
        real(dp) :: d
        integer :: i
        select case (input)
        case (all_inputs); d = sum([(scale(i)*along(g, i), i=1, inputs)])
        case (1); d = sum(g%b*pattern)
        case (2); d = g%b(3, 1)
        case (3); d = g%q
        case (4); d = g%i_over_g
        case (5); d = g%kappa
        case (6); d = g%psi_r
        case (7, 8); d = g%dln_n(input - 6)
        case default; d = g%dln_t(input - 8)
        end select
    end function along

    subroutine derivatives(ambipolar, field)
        logical, intent(in) :: ambipolar
        real(dp), intent(in) :: field
        type(moment_table_t) :: table
        type(moment_rows_t) :: rows
        type(moment_gradient_t) :: g, ge, none
        type(surface_target_t) :: w, only
        real(dp) :: value, other, er, v(2, -2:2), d(2), exact(2), unit(2), worst
        type(surface_gradient_t) :: parts(2)
        real(dp) :: step, limit, rounding, values(2)
        integer(8) :: t(0:4), hz
        integer :: i, k, its
        ! Error of the solved values relative to them: rounding, measured 3e-12, or the tolerance
        ! 1e-10 of the iterative solver and 1e-9 of the root
        step = merge(2.0e-3_dp, 2.5e-4_dp, full); limit = merge(1.0e-6_dp, 3.0e-8_dp, full)
        rounding = merge(1.0e-9_dp, 1.0e-11_dp, full)
        w = weights(ambipolar)
        call system_clock(t(0), hz)
        if (.not. full) call tabulate(base, table)
        call full_collisions(base%species, base%lnlambda, base%grid, rows, st)
        if (st /= MOMENT_OK) error stop 'collisions'
        call system_clock(t(1))
        er = field
        if (ambipolar .and. full) then
            er = -7.0e3_dp
            call operator_root(base, er)
        else if (ambipolar) then
            call root(base, table, er)
        end if
        call system_clock(t(2))
        only = w; only%flow = 0; only%field = 1
        if (full .and. ambipolar) then
            call surface_gradients(base, er, [w, only], .true., values, parts, its, st)
            value = values(1)
            g%surface_gradient_t = parts(1); ge%surface_gradient_t = parts(2)
            call system_clock(t(3))
        else if (full) then
            call surface_gradients(base, er, [w], .false., values(:1), parts(:1), its, st)
            value = values(1); g%surface_gradient_t = parts(1)
            call system_clock(t(3))
        else if (ambipolar) then
            call moment_ambipolar_gradient(base, table, er, w, value, g, st)
            call system_clock(t(3))
            if (st == MOMENT_OK) &
                call moment_ambipolar_gradient(base, table, er, only, other, ge, st)
        else
            call moment_flux_gradient(base, table, er, w, value, g, st, rows)
            call system_clock(t(3))
            if (st == MOMENT_OK) call moment_surface_gradient(base, table, g, st)
        end if
        call system_clock(t(4))
        if (st /= MOMENT_OK) error stop 'gradient'
        print '(a, 4f8.3)', 'time of table and collisions, root, pass 1, pass 2 [s] ', real(t(1:4) - t(:3), dp)/hz
        print '(a, 2es16.8)', 'field [V/m], value ', er, value
        worst = 0
        do i = 0, all_inputs
            if (i == 0 .and. ambipolar) cycle
            ! Every solution of the full operator takes a second: one direction with the root, and
            ! without it the inputs that enter the kinetic equation
            if (full .and. ambipolar .and. i /= all_inputs) cycle
            if (full .and. .not. ambipolar .and. i > 5) cycle
            if (i == 4 .and. size(base%b, 2) == 1) cycle
            do k = -2, 2
                if (k == 0) cycle
                associate (h => k*step*scale(i))
                    if (i == 0 .and. full) then
                        v(:, k) = operator_value(base, w, er + h)
                    else if (i == 0) then
                        call moment_flux_gradient(base, table, er + h, w, v(1, k), none, st, &
                            rows)
                    else
                        call solved(changed(i, h), i < 6 .or. i == all_inputs, table, rows, w, ambipolar, field, &
                            v(:, k))
                    end if
                end associate
            end do
            ! Fourth order
            d = (8*(v(:, 1) - v(:, -1)) - (v(:, 2) - v(:, -2)))/(12*step*scale(i))
            exact = g%er
            if (i > 0) exact(1) = along(g, i)
            if (i > 0 .and. ambipolar) exact(2) = along(ge, i)
            if (.not. ambipolar) then
                d(2) = d(1); exact(2) = exact(1)
            end if
            unit = abs(d) + rounding/limit*abs([value, merge(er, value, ambipolar)])/(step*scale(i))
            print '(a8, 4es16.8, 2es10.1)', merge('E_r     ', names(max(i, 1)), i == 0), exact, d, &
                (exact - d)/unit
            worst = max(worst, maxval(abs(exact - d)/unit))
        end do
        print '(a, es9.1)', 'largest relative deviation ', worst
        if (.not. worst < limit) error stop 'derivatives'
    end subroutine derivatives

    subroutine solved(s, new, table, rows, w, ambipolar, field, y)
        !! W and the electric field of a changed surface, new: it has another table
        type(ambipolar_surface_t), intent(in) :: s
        logical, intent(in) :: new
        type(moment_table_t), intent(in) :: table
        type(moment_rows_t), intent(in) :: rows
        type(surface_target_t), intent(in) :: w
        logical, intent(in) :: ambipolar
        real(dp), intent(in) :: field
        real(dp), intent(out) :: y(2)
        type(moment_table_t) :: fresh
        type(moment_gradient_t) :: none
        y(2) = field
        if (full) then
            if (ambipolar) then
                y(2) = -7.0e3_dp
                call operator_root(s, y(2))
            end if
            y(1) = operator_value(s, w, y(2))
            return
        end if
        if (new) then
            call tabulate(s, fresh)
        else
            fresh = table
        end if
        if (ambipolar) call root(s, fresh, y(2))
        call moment_flux_gradient(s, fresh, y(2), w, y(1), none, st, rows)
        if (st /= MOMENT_OK) error stop 'fluxes'
    end subroutine solved

    real(dp) function scale(input)
        integer, intent(in) :: input
        scale = 1
        if (input == 0) scale = 3.0e3_dp
        if (input == 1) scale = 0.25_dp
        if (input == 2) scale = 0.1_dp
        if (input == 5) scale = 0.15_dp
    end function scale

    subroutine root(s, table, er)
        type(ambipolar_surface_t), intent(in) :: s
        type(moment_table_t), intent(in) :: table
        real(dp), intent(out) :: er
        type(ambipolar_root_t) :: found
        integer :: k
        call moment_ambipolar(s, table, [(4.0e3_dp*k, k=-6, 6)], 1.0e-9_dp, found, st)
        if (st /= AMBIPOLAR_OK) error stop 'no root'
        er = found%er
    end subroutine root

    real(dp) function operator_value(s, w, er) result(value)
        !! W of surface_transport
        type(ambipolar_surface_t), intent(in) :: s
        type(surface_target_t), intent(in) :: w
        real(dp), intent(in) :: er
        real(dp) :: d(2, 2, 3, 3), flux(2), energy(2), flow(2), phi, rate
        integer :: its
        call dk_ambipolar_electric(er, s%psi_r, s%q, s%i_over_g, phi, rate)
        call surface_transport(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%species, s%lnlambda, s%grid, &
            s%model, s%n_leg, d, its, st, electric_rate=rate, drives=[.true., .true., .false.])
        if (st == SURFACE_OK) call surface_fluxes(d, s%q, s%i_over_g, s%species, s%dln_n/s%psi_r, &
            s%dln_t/s%psi_r, phi, 0.0_dp, flux, energy, flow, st)
        if (st /= SURFACE_OK) error stop 'drift kinetics'
        value = sum(w%particle*flux + w%energy*energy + w%flow*flow)
    end function operator_value

    subroutine operator_root(s, er)
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(inout) :: er
        type(ambipolar_point_t) :: p
        integer :: k
        do k = 1, 8
            call ambipolar_current(s, er, p, st)
            if (st /= AMBIPOLAR_OK) error stop 'drift kinetics'
            er = er - p%current/p%slope
            if (abs(p%current/p%slope) < 1.0e-6_dp) return
        end do
        error stop 'no root'
    end subroutine operator_root

    subroutine kinetic()
        type(moment_table_t) :: table
        type(moment_gradient_t) :: g
        type(surface_gradient_t) :: f(1)
        type(surface_target_t) :: w
        real(dp) :: er, full_er, value, current, currents(1), a, b
        integer :: i, its
        call tabulate(base, table)
        call root(base, table, er)
        w = weights(.true.)
        call moment_ambipolar_gradient(base, table, er, w, value, g, st)
        if (st /= MOMENT_OK) error stop 'gradient'
        base%model = COLLOP_MOMENTUM
        full_er = er
        call operator_root(base, full_er)
        call surface_gradients(base, full_er, [w], .true., currents, f, its, st)
        current = currents(1)
        if (st /= SURFACE_OK) error stop 'gradient'
        print '(a, 2es13.5)', 'electric field [V/m], drift kinetics ', er, full_er
        print '(a, 2es13.5)', 'bootstrap current <j.b> [A/m^2], drift kinetics ', value, current
        ! Interpolation in the table
        if (abs(er/full_er - 1) > 3.0e-3_dp .or. abs(value/current - 1) > 3.0e-3_dp) &
            error stop 'kinetic'
        do i = 1, inputs
            a = along(g%surface_gradient_t, i); b = along(f(1), i)
            print '(a8, 2es16.8, es10.1)', names(i), a, b, a/b - 1
            if (abs(a - b) > 1.0e-2_dp*abs(b)) error stop 'derivatives'
        end do
    end subroutine kinetic
end program test_dk_moment_gradient
