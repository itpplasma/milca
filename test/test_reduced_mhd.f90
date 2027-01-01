!> Reduced MHD of docs/reduced-mhd-nn2.md.
!!   leaf:            the generated rows and defects against their closed forms
!!                    and the leaf JVP against central differences;
!!   jacobian ORDER:  the assembled Jacobian against central differences of
!!                    the residual;
!!   mms ORDER ORDER_EXPECTED:  manufactured solution in the island field
!!                    (2) of island-heat-jorek on 8, 16, 32 rings, L2 order of
!!                    u, j, p and Phi;
!!   mapped:          jacobian 2 and mms 2 3 on a domain bent in the toroidal angle, with
!!                    n <= 4, which holds the manufactured solution there exactly;
!!   limit:           the island-pressure case at s0 = 0.04, 0.02, 0.01: p and
!!                    Phi of the reduced and the full NN2 model differ by O(beta);
!!   advection:       the pressure advection of a given drift in the field
!!                    F/R against v.grad p + gamma p div v, div v = 2 dPhi/dZ/F;
!!   tearing [NR R0 ETA*R0]:  growth rate of the 2/1 tearing mode at large
!!                    aspect ratio against the cylindrical reduced-MHD
!!                    eigenproblem;
!!   flow:            the same mode with viscosity, at rest and in a rigid rotation;
!!   fold:            growth rate of an unstable island state against the error field at
!!                    which that state ceases to exist;
!!   evolution:       time evolution of the state of fold from its unstable to its saturated
!!                    island: growth rate and order of the time step in the linear phase, and
!!                    the end state against the steady solver;
!!   gradient:        derivatives of the growth rate of an island state in the current of a
!!                    coil, the wall data, the heat source and the coefficients against
!!                    differences of re-solved states and modes.
program test_reduced_mhd
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use island_heat_case, only: circle_map, island_b, r0, gauss
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build
    use milca_nonnested_coupled, only: nc_problem_t, nc_report_t, nc_background, nc_tabulate, &
        nc_trig, nc_layout_t, nc_layout, nc_continue
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_residual, rm_jacobian, &
        rm_solve, rm_exact_load, rm_fixed, rm_continue, rm_motion_t, rm_pencil
    use milca_reduced_mhd_evolution, only: rm_evolution_t, rm_evolution_init, rm_step, rm_evolve
    use milca_reduced_mhd_gradient, only: rm_gradient_t, rm_eigenvalue_gradient, &
        rm_state_gradient
    use milca_nonnested_mapped, only: nn_map_t, nn_map_build, nn_map_point
    use milca_shift_invert, only: shift_invert_spectrum
    use milca_reduced_mhd_leaves, only: reduced_rows, reduced_rows_jvp, &
        reduced_defect
    use fortfem_meridian_feec_n, only: meridian_qgrad, meridian_lagrange_nodes
    use fortsparse, only: csc_t, csc_matvec
    implicit none
    character(32) :: mode, arg
    integer :: order
    real(dp) :: order_expected
    real(dp) :: s0 = 0 ! source amplitude of the limit case
    real(dp), parameter :: r_large = 40
    real(dp) :: r_major = r_large ! major radius of the tearing case, a = 1
    logical :: mapped = .false. ! setup on the bent domain
    type(nn_map_t), target :: map
    call get_command_argument(1, mode)
    select case (trim(mode))
    case ('leaf')
        call check_leaf()
    case ('jacobian')
        call get_command_argument(2, arg); read (arg, *) order
        call check_jacobian(order)
    case ('mms')
        call get_command_argument(2, arg); read (arg, *) order
        call get_command_argument(3, arg); read (arg, *) order_expected
        call check_mms(order, 1, [8, 16, 32], order_expected)
    case ('mapped')
        mapped = .true.
        call check_jacobian(2)
        call check_mms(2, 4, [4, 8, 16], 3.0_dp)
    case ('limit')
        call check_limit()
    case ('advection')
        call check_advection()
    case ('tearing')
        call check_tearing()
    case ('neoclassical')
        call check_neoclassical()
    case ('flow')
        call check_flow()
    case ('fold')
        call check_fold()
    case ('bootstrap')
        call check_bootstrap()
    case ('evolution')
        call check_evolution()
    case ('gradient')
        call check_gradient()
    case default
        error stop 'usage: test_reduced_mhd leaf | jacobian ORDER | mms ORDER | mapped | limit | advection | tearing | '// &
            'neoclassical | flow | fold | evolution | gradient | bootstrap'
    end select
contains
    subroutine check_flow()
        ! check_tearing with the vorticity w = L f as a field: g w = -F L a + (m/r) j' a +
        ! nu L w with w = 0 at r = 1. Reference for nu = 1e-6 from the same collocation on
        ! 60 and 90 radii, equal to 1e-5. A rigid rotation about the axis with the angular
        ! velocity spin turns the mode with m spin and leaves its growth unchanged.
        real(dp), parameter :: exact = 1.61197e-3_dp, viscosity = 1.0e-6_dp, spin = 2.0e-4_dp
        complex(dp) :: rest, turning(2)
        rest = tearing_rate(14, 1.0e-3_dp, exact, viscosity, 0.0_dp)
        turning(1) = tearing_rate(14, 1.0e-3_dp, exact, viscosity, spin)
        turning(2) = tearing_rate(14, 1.0e-3_dp, exact, viscosity, -spin)
        print '(a, 6es14.6)', 'at rest, in both rotations', rest, turning
        if (abs(real(rest)/exact - 1) > 0.01_dp) error stop 'viscous growth rate'
        if (any(abs(real(turning - rest)) > 1.0e-3_dp*spin)) error stop 'growth in the rotation'
        ! The mode turns slowly on the mesh at rest, which the mean of both directions drops.
        if (abs(sum(abs(aimag(turning)))/(4*spin) - 1) > 1.0e-3_dp) error stop 'frequency'
    end subroutine

    subroutine check_tearing()
        ! q = 1.4 (1 + (r/0.7)^2), uniform density, zero pressure, times in
        ! R0/v_A. The reference is the largest eigenvalue of
        !   g a = F f + eta L a,  g L f = -F L a + (m/r) j' a,  F = m/q - n,
        ! L = (1/r) d_r r d_r - m^2/r^2, a = f = 0 at r = 1, for m/n = 2/1 and
        ! eta = 1e-3, from a Chebyshev collocation on 60 and 100 radii, which
        ! agree in all digits. The torus differs by O(1/R0^2).
        real(dp), parameter :: exact = 2.276202e-3_dp
        real(dp) :: eta, rate
        integer :: nr, clock(3)
        nr = 14; eta = 1.0e-3_dp
        if (command_argument_count() > 1) then
            call get_command_argument(2, arg); read (arg, *) nr
            call get_command_argument(3, arg); read (arg, *) r_major
            call get_command_argument(4, arg); read (arg, *) eta
        end if
        call system_clock(clock(1), clock(3))
        rate = real(tearing_rate(nr, eta, 2*exact))
        call system_clock(clock(2))
        print '(a, i0, a, f7.1, a, es13.6, a, es10.2, a, f6.1)', 'rings ', nr, ' R0 ', r_major, &
            ' rate ', rate, ' error ', rate/exact - 1, ' seconds ', &
            real(clock(2) - clock(1), dp)/clock(3)
        if (command_argument_count() > 1) return
        if (abs(rate/exact - 1) > 0.01_dp) error stop 'tearing growth rate'
    end subroutine

    subroutine check_neoclassical()
        ! check_tearing with the pressure p0 = 1 - r^2 and the bootstrap current boot r p':
        !   g a = F f + eta (L a + boot r p'),  g p = (m/r) p0' f + chi L p - par F (F p - (m/r) p0' a)
        ! with chi = 1e-3 and par = 2.5. Reference: benchmarks/reduced-mhd/cylinder_growth.py,
        ! 60 and 100 radii, equal to 8e-5.
        real(dp), parameter :: boot(2) = [0.1_dp, -0.1_dp], exact(2) = [3.636653e-3_dp, 1.21643e-3_dp]
        real(dp) :: rate(2)
        integer :: k, nr
        nr = 14
        call get_command_argument(2, arg); if (arg /= '') read (arg, *) nr
        call get_command_argument(3, arg); if (arg /= '') read (arg, *) r_major
        do k = 1, 2
            rate(k) = real(tearing_rate(nr, 1.0e-3_dp, 1.2_dp*exact(k), boot=boot(k)))
        end do
        print '(a, 2es14.6, a, 2es9.1)', 'rates with bootstrap current ', rate, ' error', rate/exact - 1
        if (command_argument_count() > 1) return
        if (any(abs(rate/exact - 1) > 0.01_dp)) error stop 'growth rate with bootstrap current'
    end subroutine

    complex(dp) function tearing_rate(nr, eta, near, viscosity, spin, boot)
        ! Rate times R0 of the fastest mode next to near on the state of check_tearing.
        integer, intent(in) :: nr
        real(dp), intent(in) :: eta, near
        real(dp), intent(in), optional :: viscosity, spin, boot
        real(dp), parameter :: q0 = 1.4_dp, rq = 0.7_dp
        ! Small enough for a pressure without force
        real(dp), parameter :: pressure = 1.0e-9_dp
        type(flux_mesh_t) :: fm
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: motion
        type(csc_t) :: shifted, mass
        real(dp), allocatable :: x(:), nodes(:, :)
        logical, allocatable :: massless(:)
        complex(dp) :: values(2)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(2), s
        integer :: i, st
        if (present(viscosity)) then
            motion%vorticity = .true.
            motion%viscosity = viscosity/r_major
        end if
        call flux_mesh_build([(real(i, dp)/nr, i=1, nr)], 8, 4096, 3, large_circle, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, 3, 1, [r_major, 0.0_dp], 1.0_dp, r_major, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        lay = rm_layout(field, motion)
        problem%g_par = r_major/eta; problem%g_perp = 1.0e-9_dp
        problem%source => heating ! s0 = 0
        problem%closure%drive = 'V'
        allocate (x(lay%n), source=0.0_dp)
        call meridian_lagrange_nodes(field%fs, nodes)
        do i = 1, lay%n0
            s = ((nodes(1, i) - r_major)**2 + nodes(2, i)**2)/rq**2
            x(lay%iu + i) = rq**2/(2*r_major*q0)*log((1 + s)/(1 + 1/rq**2))
            x(lay%ij + i) = 2/(r_major*q0*(1 + s)**2)
            if (present(boot)) x(lay%ip + i) = pressure*(1 - s*rq**2)
            if (.not. present(spin)) cycle
            ! v = grad Phi/|B_v| in the angle and W = -div grad Phi with |B_v| = 1
            x(lay%iphi + i) = spin/r_major*s*rq**2/2
            x(lay%iw + i) = -2*spin/r_major
        end do
        if (present(boot)) then
            problem%chi_perp = 1.0e-3_dp/r_major; problem%chi_par = 2.5_dp*r_major
            call nc_tabulate(field, problem, minor_radius, problem%bootstrap, st)
            if (st /= 0) error stop 'bootstrap'
            problem%bootstrap = boot/(pressure*r_major)*problem%bootstrap
        end if
        motion%shift = near/r_major
        call rm_pencil(field, problem, x, motion, shifted, mass, massless, st)
        if (st /= 0) error stop 'pencil'
        allocate (vectors(lay%n, size(values)))
        call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, vectors, &
            residuals, st)
        if (st /= 0) error stop 'spectrum'
        print '(a, 2(2es13.5, 2x))', 'eigenvalues times R0', values*r_major
        tearing_rate = values(maxloc(real(values), 1))*r_major
    end function

    subroutine peaked_current(nr, degree, field, problem, axisymmetric, wall, load, at, q0, rq, harmonic)
        ! The state of check_fold without its island, the unit error field on the wall and
        ! the loop voltage as a load. harmonic: poloidal one of the error field, 2 by default,
        ! where q equals it. Then a ring passes through the resonance. Node at lies closest to the resonance at Z = 0.
        integer, intent(in) :: nr, degree
        type(free_b_field_t), intent(out) :: field
        type(nc_problem_t), intent(out) :: problem
        real(dp), allocatable, intent(out) :: axisymmetric(:), wall(:), load(:)
        integer, intent(out) :: at
        real(dp), intent(in) :: q0, rq
        integer, intent(in), optional :: harmonic
        real(dp), parameter :: eta = 1.0e-3_dp
        type(flux_mesh_t) :: fm
        type(rm_layout_t) :: lay
        real(dp), allocatable :: nodes(:, :)
        real(dp) :: s, r, th, rs, rings(nr)
        integer :: i, st, m
        m = 2
        if (present(harmonic)) m = harmonic
        rs = rq*sqrt(m/q0 - 1)
        rings = packed_rings(nr, rs)
        if (present(harmonic)) rings(minloc(abs(rings - rs))) = rs
        call flux_mesh_build(rings, 8, 4096, degree, large_circle, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, degree, 1, [r_major, 0.0_dp], 1.0_dp, r_major, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        lay = rm_layout(field)
        ! Without g_perp the steady layer of a small island has no width.
        problem%g_par = r_major/eta; problem%g_perp = 1.0e-5_dp
        problem%source => heating ! s0 = 0
        problem%closure%drive = 'V'
        allocate (axisymmetric(lay%n), wall(lay%n), source=0.0_dp)
        call meridian_lagrange_nodes(field%fs, nodes)
        at = 1
        do i = 1, lay%n0
            r = hypot(nodes(1, i) - r_major, nodes(2, i))
            th = atan2(nodes(2, i), nodes(1, i) - r_major)
            s = (r/rq)**2
            axisymmetric(lay%iu + i) = rq**2/(2*r_major*q0)*log((1 + s)/(1 + 1/rq**2))
            axisymmetric(lay%ij + i) = 2/(r_major*q0*(1 + s)**2)
            wall(lay%iu + lay%n0 + i) = r**m*cos(m*th)
            wall(lay%iu + 2*lay%n0 + i) = r**m*sin(m*th)
            if (norm2(nodes(:, i) - [r_major + rs, 0.0_dp]) < &
                norm2(nodes(:, at) - [r_major + rs, 0.0_dp])) at = i
        end do
        call rm_residual(field, problem, axisymmetric, load, st)
        if (st /= 0) error stop 'load'
    end subroutine

    subroutine check_bootstrap()
        ! An island (3, 1) that an error field drives in q = 2.05 (1 + (r/0.9)^2), p = p0 (1 - r^2)
        ! and the bootstrap current (c r dp/dr) B, chi_par/chi_perp = g_par/g_perp = 1e8
        ! or 1e10 (fourth argument).
        ! Reference for the flux of the island at the resonance: benchmarks/reduced-mhd/
        ! helical_island.py, the same equations in a straight cylinder with one harmonic, equal
        ! on 14 and 24 radial elements to 4e-5. The torus differs by O(1/R0^2).
        real(dp), parameter :: q0 = 2.05_dp, rq = 0.9_dp, c = 4.0e4_dp, seed = 2.0e-5_dp
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(nc_report_t) :: report
        type(rm_layout_t) :: lay
        real(dp), allocatable :: axisymmetric(:), wall(:), load(:), x(:), nodes(:, :), outward(:, :, :, :)
        logical, allocatable :: fixed(:)
        real(dp) :: flux(2), exact(2), ratio, last
        integer :: nr, i, k, st, at, opposite
        nr = 8
        call get_command_argument(2, arg); if (arg /= '') read (arg, *) nr
        call get_command_argument(3, arg); if (arg /= '') read (arg, *) r_major
        exact = [4.154628e-6_dp, 4.536525e-6_dp]; last = 1.0e8_dp
        call get_command_argument(4, arg)
        if (arg == '1e10') then
            exact = [4.649104e-6_dp, 5.893278e-6_dp]; last = 1.0e10_dp
        end if
        s0 = 0
        call peaked_current(nr, 3, field, problem, axisymmetric, wall, load, at, q0, rq, 3)
        lay = rm_layout(field)
        problem%source => even
        s0 = 4.0e-8_dp
        call meridian_lagrange_nodes(field%fs, nodes)
        do i = 1, lay%n0
            axisymmetric(lay%ip + i) = s0/4*(1 - (nodes(1, i) - r_major)**2 - nodes(2, i)**2)
        end do
        call nc_tabulate(field, problem, minor_radius, outward, st)
        if (st /= 0) error stop 'bootstrap'
        opposite = minloc((nodes(1, :) + nodes(1, at) - 2*r_major)**2 + nodes(2, :)**2, 1)
        fixed = rm_fixed(field)
        do k = 1, 2
            problem%bootstrap = (k - 1)*c*outward
            if (k == 1) then
                x = axisymmetric
                where (fixed) x = axisymmetric + seed*wall
                ratio = 1
            end if
            do
                ratio = min(100*ratio, last)
                problem%chi_par = ratio; problem%g_perp = problem%g_par/ratio
                call rm_residual(field, problem, axisymmetric, load, st)
                if (st /= 0) error stop 'load'
                call rm_solve(field, problem, x, report, st, tol=1.0e-9_dp, load=load)
                if (st /= 0) error stop 'island state'
                if (ratio >= last) exit
            end do
            ! Opposite nodes cancel the neighbouring harmonics, which are of the order 1/R0.
            flux(k) = abs(x(lay%iu + lay%n0 + at) - x(lay%iu + lay%n0 + opposite))/2
        end do
        print '(a, 2es14.6, a, 2es9.1, a, es9.1)', 'island flux without and with bootstrap current', flux, &
            ' error', flux/exact - 1, ' of the change', (flux(2) - flux(1))/(exact(2) - exact(1)) - 1
        if (command_argument_count() > 1) return
        ! 6, 8 and 10 rings leave 1.3e-2, 2.4e-3 and 4e-4, in the change 0.12, 0.025 and 5e-3.
        if (any(abs(flux/exact - 1) > 5.0e-3_dp)) error stop 'island flux'
        if (abs((flux(2) - flux(1))/(exact(2) - exact(1)) - 1) > 0.05_dp) &
            error stop 'drive of the bootstrap current'
    end subroutine

    real(dp) function even(x) result(s)
        real(dp), intent(in) :: x(2)
        s = s0 + 0*x(1)
    end function

    subroutine check_evolution()
        ! An unstable island state of check_fold, moved along its mode. It has to grow at the
        ! rate of the eigenvalue solver, with an error of order 2 in the step, and to end
        ! in the saturated island of the steady solver.
        type(free_b_field_t), target :: field
        type(nc_problem_t), target :: problem
        type(nc_report_t) :: report
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: motion
        type(rm_evolution_t) :: evolution
        type(csc_t) :: shifted, mass
        real(dp), allocatable :: axisymmetric(:), wall(:), load(:), steady(:), mode(:), x(:)
        logical, allocatable :: massless(:), fixed(:)
        complex(dp) :: values(2)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(2), rate, growth(2), dt, error, size0
        integer :: at, k, st, j, steps
        call peaked_current(6, 2, field, problem, axisymmetric, wall, load, at, 1.4_dp, 0.5_dp)
        lay = rm_layout(field)
        fixed = rm_fixed(field)
        steady = axisymmetric
        do k = 1, 2
            steady(lay%ip + 1:lay%ip + lay%n0) = 1.0e-24_dp
            where (fixed) steady = axisymmetric + 2.0e-6_dp*k*wall
            call rm_solve(field, problem, steady, report, st, tol=1.0e-10_dp, load=load)
            if (st /= 0) error stop 'island state'
        end do
        motion%shift = 1.0e-3_dp/r_major
        allocate (vectors(lay%n, 2))
        call rm_pencil(field, problem, steady, motion, shifted, mass, massless, st)
        if (st /= 0) error stop 'pencil'
        call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, vectors, &
            residuals, st)
        if (st /= 0) error stop 'spectrum'
        k = minloc(real(values), 1); rate = real(values(k))
        mode = real(vectors(:, k)/vectors(lay%iu + lay%n0 + at, k))
        print '(a, 2es14.6)', 'growth rates', real(values)*r_major
        motion%shift = 0
        call rm_evolution_init(evolution, field, problem, motion, st, load)
        if (st /= 0) error stop 'evolution'
        size0 = 1.0e-4_dp*abs(steady(lay%iu + lay%n0 + at))
        do j = 1, 2
            steps = 4*2**(j - 1); dt = 1/(rate*steps)
            x = steady + size0*mode
            do k = 1, steps
                call rm_step(evolution, x, dt, error, report, st)
                if (st /= 0) error stop 'step'
            end do
            growth(j) = log((x(lay%iu + lay%n0 + at) - steady(lay%iu + lay%n0 + at))/size0)
            print '(a, i3, a, f12.8, a, es9.2, i3)', 'steps', steps, ' growth', growth(j), &
                ' error of the last step, Newton steps', error, report%newton_steps
        end do
        if (abs((4*growth(2) - growth(1))/3 - 1) > 2.0e-4_dp) error stop 'growth'
        if (abs((growth(1) - 1)/(growth(2) - 1) - 4) > 0.5_dp) error stop 'order'
        ! This sign leads to the island in the stable phase of the error field.
        x = steady + 1.0e-2_dp*abs(steady(lay%iu + lay%n0 + at))*mode
        dt = 0.1_dp/rate
        call rm_evolve(evolution, x, 100/rate, dt, 1.0e-2_dp, report, steps, st)
        if (st /= 0) error stop 'saturation'
        mode = x
        call rm_solve(field, problem, mode, report, st, tol=1.0e-10_dp, load=load)
        if (st /= 0) error stop 'saturated state'
        print '(a, 3es16.8, i4)', 'amplitude: unstable state, evolution, steady solver', &
            steady(lay%iu + lay%n0 + at), x(lay%iu + lay%n0 + at), mode(lay%iu + lay%n0 + at), &
            steps
        ! The slowest mode of the saturated island has decayed to 3e-7 by then.
        if (abs(x(lay%iu + lay%n0 + at)/mode(lay%iu + lay%n0 + at) - 1) > 1.0e-6_dp) &
            error stop 'evolution and steady solver'
        if (mode(lay%iu + lay%n0 + at) < 3*abs(steady(lay%iu + lay%n0 + at))) &
            error stop 'the island did not grow'
    end subroutine

    subroutine check_fold()
        ! The tearing-unstable current profile of check_tearing, more peaked, held by its
        ! own loop voltage, in an error field u = eps r^2 cos(2 theta - phi) on the wall.
        ! The island state that starts from the axisymmetric one is unstable. It meets the
        ! state with the larger, saturated island at eps_c and vanishes there. Near eps_c
        ! its amplitude A at the resonance and its growth rate g obey
        !   (A_c - A)^2 ~ eps_c - eps,   g^2 ~ eps_c - eps.
        ! The nonlinear solutions alone give eps_c from A, the eigenvalues alone from g.
        real(dp), parameter :: level(5) = [1.0e-6_dp, 2.0e-6_dp, 4.4e-6_dp, 4.55e-6_dp, 4.62e-6_dp]
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(nc_report_t) :: report
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: motion
        type(csc_t) :: shifted, mass
        real(dp), allocatable :: axisymmetric(:), wall(:), x(:), load(:)
        logical, allocatable :: massless(:), fixed(:)
        complex(dp) :: values(2)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(2), amplitude(5), rate(4:5), from_rate, from_shape
        integer :: k, st, at
        call peaked_current(8, 3, field, problem, axisymmetric, wall, load, at, 1.4_dp, 0.5_dp)
        lay = rm_layout(field)
        allocate (vectors(lay%n, 2))
        fixed = rm_fixed(field)
        x = axisymmetric
        motion%shift = 1.5e-3_dp/r_major
        do k = 1, size(level)
            ! Rounding in the pressure, which is zero, must not keep Newton from converging.
            x(lay%ip + 1:lay%ip + lay%n0) = 1.0e-24_dp
            where (fixed) x = axisymmetric + level(k)*wall
            call rm_solve(field, problem, x, report, st, tol=1.0e-10_dp, load=load)
            if (st /= 0) error stop 'island state'
            if (report%newton_steps > 8) error stop 'Newton steps'
            amplitude(k) = x(lay%iu + lay%n0 + at)
            if (k < 4) cycle
            call rm_pencil(field, problem, x, motion, shifted, mass, massless, st)
            if (st /= 0) error stop 'pencil'
            call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, vectors, &
                residuals, st)
            if (st /= 0) error stop 'spectrum'
            ! The other one shifts the phase of the island and stays unstable.
            rate(k) = minval(real(values))*r_major
            print '(a, es9.2, a, es12.4, a, 2es12.4)', 'error field', level(k), ' amplitude', &
                amplitude(k), ' growth rates', real(values)*r_major
        end do
        from_rate = level(5) + rate(5)**2*(level(5) - level(4))/(rate(4)**2 - rate(5)**2)
        from_shape = fold_of(level(3:5), amplitude(3:5))
        print '(a, 2es12.4)', 'end of the branch from the growth rate, from the amplitude', &
            from_rate, from_shape
        if (abs(from_rate/from_shape - 1) > 0.002_dp) error stop 'fold'
    end subroutine

    subroutine check_gradient()
        ! The island state of check_fold with a heated plasma, next to a helical pair of
        ! windings. The derivatives see the state, its modes and the left mode at once.
        ! Also those of the island flux at the resonance, an observable of the state.
        real(dp), parameter :: q0 = 1.4_dp, rq = 0.5_dp, eta = 1.0e-3_dp
        integer, parameter :: nr = 6, COIL = 1, LEVEL = 2, SOURCE = 3, CHI_PAR = 4, &
            CHI_PERP = 5, G_PAR = 6, G_PERP = 7, RHO = 8, GAM = 9, MODE_G = 10, BOOT = 11, ALL = 11
        character(12), parameter :: names(ALL) = [character(12) :: 'coil current', &
            'wall data', 'heat source', 'chi_par', 'chi_perp', 'g_par', 'g_perp', &
            'density', 'gamma', 'mode g_par', 'bootstrap']
        real(dp), parameter :: base(ALL) = [2.0e-6_dp, 2.0e-6_dp, 4.0e-3_dp, 1.0e3_dp, &
            1.0_dp, r_large/eta, 1.0e-5_dp, 1.0_dp, 5.0_dp/3, 1.0_dp, 0.1_dp/r_large]
        type(flux_mesh_t) :: fm
        type(free_b_field_t) :: field
        type(rm_layout_t) :: lay
        type(rm_gradient_t) :: gradient, of_flux
        type(nc_problem_t) :: problem, modes
        type(rm_motion_t) :: motion
        real(dp), allocatable :: axisymmetric(:), wall(:), x(:), load(:), nodes(:, :)
        real(dp), allocatable :: unit(:, :, :, :), outward(:, :, :, :), change(:), r_heated(:)
        complex(dp), allocatable :: v(:), vm(:), probe(:)
        complex(dp) :: lambda, moved(2), slope(ALL), difference
        real(dp) :: p(ALL), h, r, th, s, worst, flux(2), flux_slope(ALL), worst_flux
        integer :: i, k, st, at
        r_major = r_large
        call flux_mesh_build(packed_rings(nr, rq*sqrt(2/q0 - 1)), 8, 4096, 2, large_circle, &
            fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, 2, 1, [r_major, 0.0_dp], 1.0_dp, r_major, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        lay = rm_layout(field)
        problem%source => central_heating
        problem%closure%drive = 'V'
        call nc_background(field, problem, winding, st)
        if (st /= 0) error stop 'background'
        unit = problem%background
        call nc_tabulate(field, problem, minor_radius, outward, st)
        if (st /= 0) error stop 'bootstrap'
        allocate (axisymmetric(lay%n), wall(lay%n), source=0.0_dp)
        call meridian_lagrange_nodes(field%fs, nodes)
        do i = 1, lay%n0
            r = hypot(nodes(1, i) - r_major, nodes(2, i))
            th = atan2(nodes(2, i), nodes(1, i) - r_major)
            s = (r/rq)**2
            axisymmetric(lay%iu + i) = rq**2/(2*r_major*q0)*log((1 + s)/(1 + 1/rq**2))
            axisymmetric(lay%ij + i) = 2/(r_major*q0*(1 + s)**2)
            wall(lay%iu + lay%n0 + i) = r**2*cos(2*th)
            wall(lay%iu + 2*lay%n0 + i) = r**2*sin(2*th)
        end do
        x = axisymmetric
        call apply(base, 0*unit, 0*outward, field, problem, modes, motion, x, axisymmetric)
        s0 = 0
        call rm_residual(field, problem, axisymmetric, load, st)
        if (st /= 0) error stop 'load'
        lambda = 0
        call apply(base, unit, outward, field, problem, modes, motion, x, axisymmetric + base(LEVEL)*wall)
        call growth(field, problem, modes, motion, load, x, lambda, v)
        call rm_eigenvalue_gradient(field, problem, modes, x, motion, lambda, v, &
            gradient, st)
        if (st /= 0) error stop 'gradient'
        at = minloc((nodes(1, :) - r_major - rq*sqrt(2/q0 - 1))**2 + nodes(2, :)**2, 1) + lay%n0
        allocate (probe(lay%n), source=(0.0_dp, 0.0_dp))
        probe(at) = 1
        call rm_state_gradient(field, problem, x, probe, of_flux, st)
        if (st /= 0) error stop 'gradient of the island flux'
        slope(COIL) = sum(gradient%background*unit)
        slope(LEVEL) = sum(gradient%wall*wall)
        s0 = 0
        call rm_residual(field, problem, x, change, st)
        s0 = 1
        call rm_residual(field, problem, x, r_heated, st)
        slope(SOURCE) = sum(gradient%residual*(r_heated - change))
        slope(CHI_PAR:G_PERP) = gradient%steady + gradient%transport
        flux_slope = 0
        flux_slope(COIL) = sum(real(of_flux%background)*unit)
        flux_slope(LEVEL) = sum(real(of_flux%wall)*wall)
        flux_slope(SOURCE) = sum(real(of_flux%residual)*(r_heated - change))
        flux_slope(CHI_PAR:G_PERP) = real(of_flux%steady)
        slope(RHO) = gradient%density; slope(GAM) = gradient%gamma
        slope(BOOT) = sum(gradient%bootstrap*outward)
        flux_slope(BOOT) = sum(real(of_flux%bootstrap)*outward)
        slope(MODE_G) = gradient%transport(3)*base(G_PAR)
        worst = 0; worst_flux = 0
        do k = 1, ALL
            ! A step that changes the eigenvalue by at most 1e-4 of itself.
            h = 1.0e-4_dp*base(k)*min(1.0_dp, abs(lambda/(slope(k)*base(k))))
            do i = 1, 2
                p = base
                p(k) = base(k) + (3 - 2*i)*h
                moved(i) = lambda
                change = x
                call apply(p, unit, outward, field, problem, modes, motion, change, &
                    axisymmetric + p(LEVEL)*wall)
                call growth(field, problem, modes, motion, load, change, &
                    moved(i), vm)
                flux(i) = change(at)
            end do
            difference = (moved(1) - moved(2))/(2*h)
            print '(a, 2(2es18.9, 2x), es9.1)', names(k), slope(k)*base(k), &
                difference*base(k), abs(slope(k)/difference - 1)
            worst = max(worst, abs(slope(k) - difference)*base(k) &
                /max(abs(lambda), abs(slope(k)*base(k))))
            flux(1) = (flux(1) - flux(2))/(2*h)
            print '(12x, 2es18.9)', flux_slope(k)*base(k), flux(1)*base(k)
            worst_flux = max(worst_flux, abs(flux_slope(k) - flux(1))*base(k) &
                /max(abs(x(at)), abs(flux_slope(k)*base(k))))
        end do
        print '(a, es14.6, a, es9.1)', 'island flux', x(at), ' largest error', worst_flux
        if (worst_flux > 1.0e-6_dp) error stop 'derivative of the island flux'
        print '(a, 2es14.6, a, es9.1)', 'growth rate', lambda, ' largest error', worst
        ! The differences have an error of the order of 1e-7.
        if (worst > 1.0e-6_dp) error stop 'derivative of the growth rate'
    end subroutine

    subroutine minor_radius(x, k)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: k(3)
        k = [x(1) - r_major, 0.0_dp, x(2)]
    end subroutine

    subroutine apply(p, unit, outward, field, problem, modes, motion, x, data)
        ! The parameters of check_gradient. data is the wall data of x.
        real(dp), intent(in) :: p(:), unit(:, :, :, :), outward(:, :, :, :), data(:)
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(inout) :: problem, modes
        type(rm_motion_t), intent(out) :: motion
        real(dp), intent(inout) :: x(:)
        problem%background = p(1)*unit; problem%bootstrap = p(11)*outward
        where (rm_fixed(field)) x = data
        s0 = p(3)
        problem%chi_par = p(4); problem%chi_perp = p(5)
        problem%g_par = p(6); problem%g_perp = p(7)
        modes = problem
        modes%g_par = p(10)*p(6)
        motion%density = p(8); motion%gamma = p(9)
        motion%shift = 1.5e-3_dp/r_major
    end subroutine

    subroutine growth(field, problem, modes, motion, load, x, lambda, v)
        ! The mode nearest to lambda, the fastest one for lambda = 0.
        type(free_b_field_t), intent(inout) :: field
        type(nc_problem_t), intent(inout) :: problem
        type(nc_problem_t), intent(in) :: modes
        type(rm_motion_t), intent(in) :: motion
        real(dp), intent(in) :: load(:)
        real(dp), intent(inout) :: x(:)
        complex(dp), intent(inout) :: lambda
        complex(dp), allocatable, intent(out) :: v(:)
        type(nc_report_t) :: report
        type(csc_t) :: shifted, mass
        logical, allocatable :: massless(:)
        complex(dp) :: values(4)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(4)
        integer :: st, k
        call rm_solve(field, problem, x, report, st, tol=1.0e-12_dp, load=load)
        if (st /= 0) print '(a)', trim(report%message)
        if (st /= 0) error stop 'island state'
        call rm_pencil(field, modes, x, motion, shifted, mass, massless, st)
        if (st /= 0) error stop 'pencil'
        allocate (vectors(size(x), size(values)))
        call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, &
            vectors, residuals, st)
        if (st /= 0) error stop 'spectrum'
        if (abs(lambda) > 0) then
            k = minloc(abs(values - lambda), 1)
        else
            print '(a, 4(2es12.4, 2x))', 'eigenvalues', values
            k = maxloc(real(values), 1)
        end if
        lambda = values(k); v = vectors(:, k)
    end subroutine

    real(dp) function central_heating(x) result(s)
        real(dp), intent(in) :: x(2)
        s = s0*exp(-4*((x(1) - r_major)**2 + x(2)**2))
    end function

    subroutine winding(x, b)
        ! grad chi, chi = r^2 cos(2 theta - phi) next to a helical winding of unit current,
        ! and a vertical field.
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        associate (a => x(1) - r_major, z => x(2))
            b(1) = 2*(a*cos(x(3)) + z*sin(x(3)))
            b(2) = ((a**2 - z**2)*(-sin(x(3))) + 2*a*z*cos(x(3)))/x(1)
            b(3) = 2*(a*sin(x(3)) - z*cos(x(3))) + 1
        end associate
    end subroutine

    real(dp) function fold_of(e, a) result(ec)
        ! e = ec - c (ac - a)^2 through three points.
        real(dp), intent(in) :: e(3), a(3)
        real(dp) :: d1, d2, c, ac
        d1 = (e(2) - e(1))/(a(2) - a(1)); d2 = (e(3) - e(2))/(a(3) - a(2))
        c = -(d2 - d1)/(a(3) - a(1))
        ac = (a(1) + a(2))/2 + d1/(2*c)
        ec = e(3) + c*(ac - a(3))**2
    end function

    function packed_rings(nr, rs) result(u)
        ! Radii with the density 1 + 4 exp(-((r - rs)/0.12)^2).
        integer, intent(in) :: nr
        real(dp), intent(in) :: rs
        integer, parameter :: fine = 2000
        real(dp) :: u(nr), c(0:fine)
        integer :: i, k
        c(0) = 0
        do i = 1, fine
            c(i) = c(i - 1) + 1 + 4*exp(-(((i - 0.5_dp)/fine - rs)/0.12_dp)**2)
        end do
        do k = 1, nr
            u(k) = real(minloc(abs(c - k*c(fine)/nr), 1) - 1, dp)/fine
        end do
    end function

    subroutine check_advection()
        ! v = B x grad Phi/B^2 = (R/F)(Phi_Z, -Phi_R) in B = F/R e_phi. With
        ! x = R - R0, Phi = (1 - r^2) (x + 2 Z), p = 1 + x + Z/2 and the test
        ! function w = 1 - r^2, which vanishes on the wall, the weak row equals
        ! the integral of w (v.grad p + gamma p div v), taken here by the
        ! polar midpoint rule.
        real(dp), parameter :: gam = 5.0_dp/3
        integer, parameter :: nu = 2000, nt = 64
        type(flux_mesh_t) :: fm
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: motion
        type(csc_t) :: moving, mass, steady
        real(dp), allocatable :: x(:), y(:), w(:), nodes(:, :)
        logical, allocatable :: massless(:)
        real(dp) :: u, th, xx, z, s, pr, exact, got, store, exact_store, area
        integer :: i, j, st
        r_major = 3
        call flux_mesh_build([(real(i, dp)/6, i=1, 6)], 8, 4096, 3, large_circle, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, 4, 0, [r_major, 0.0_dp], 1.0_dp, 2*r_major, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        lay = rm_layout(field)
        problem%g_perp = 1.0e-3_dp; problem%source => heating; problem%closure%drive = 'V'
        call meridian_lagrange_nodes(field%fs, nodes)
        allocate (x(lay%n), y(lay%n), w(lay%n), source=0.0_dp)
        do i = 1, lay%n0
            xx = nodes(1, i) - r_major; z = nodes(2, i); s = 1 - xx**2 - z**2
            x(lay%ip + i) = 1 + xx + z/2
            y(lay%iphi + i) = s*(xx + 2*z)
            w(lay%ip + i) = s
        end do
        motion%gamma = gam
        call rm_pencil(field, problem, x, motion, moving, mass, massless, st)
        if (st /= 0) error stop 'pencil'
        call rm_jacobian(field, problem, x, steady, st)
        if (st /= 0) error stop 'jacobian'
        got = dot_product(w, csc_matvec(moving, y) - csc_matvec(steady, y))
        store = dot_product(w, csc_matvec(mass, w))
        exact = 0; exact_store = 0
        do i = 1, nu
            u = (i - 0.5_dp)/nu
            do j = 1, nt
                th = 2*acos(-1.0_dp)*j/nt
                xx = u*cos(th); z = u*sin(th); s = 1 - u*u; pr = 1 + xx + z/2
                area = (r_major + xx)*u*2*acos(-1.0_dp)/nt/nu
                associate (f_r => s - 2*xx*(xx + 2*z), f_z => 2*s - 2*z*(xx + 2*z), &
                        f => 2*r_major)
                    exact = exact + area*s*((r_major + xx)/f*(f_z - f_r/2) &
                        + gam*pr*2*f_z/f)
                end associate
                exact_store = exact_store + area*s*s
            end do
        end do
        print '(a, 2es20.12)', 'advection of p, exact ', got, exact
        print '(a, 2es20.12)', 'mass of p, exact      ', store, exact_store
        if (abs(got/exact - 1) > 1.0e-5_dp) error stop 'pressure advection'
        if (abs(store/exact_store - 1) > 1.0e-5_dp) error stop 'pressure mass'
    end subroutine

    subroutine large_circle(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [r_major + u*cos(theta), u*sin(theta)]
    end subroutine

    subroutine check_leaf()
        ! Closed forms of the reduced rows written from the model equations
        ! of docs/reduced-mhd-nn2.md, not from the NN2 leaves.
        real(dp) :: s(20), bv(3), gu(3), gp(3), gf(3), jc, cpar, cperp, gpar, gperp
        real(dp) :: b(3), bh(3), bv2, ref(11), out(11), d(5), dref(5), e(20), h
        real(dp) :: plus(11), minus(11), dout(11), err, ferr, scale
        integer :: k, i, seed(64)
        seed = 7
        call random_seed(put=seed(:size_seed()))
        err = 0; ferr = 0
        do k = 1, 200
            call random_number(s)
            s(1:13) = 2*s(1:13) - 1
            s(2) = s(2) + 2 ! B_v mostly toroidal, as for a tokamak
            s(4:6) = 0.1_dp*s(4:6)
            s(18:) = 2*s(18:) - 1
            s(14:17) = [10 + 90*s(14), 1 + s(15), 1 + 9*s(16), 0.01_dp + s(17)]
            bv = s(1:3); gu = s(4:6); jc = s(7); gp = s(8:10); gf = s(11:13)
            cpar = s(14); cperp = s(15); gpar = s(16); gperp = s(17)
            bv2 = dot_product(bv, bv)
            b = bv + cross(gu, bv)
            bh = b/norm2(b)
            ref(1) = dot_product(b, gf)/bv2 - (jc + dot_product(s(18:), gp))/gpar
            ref(2) = jc*bv2
            ref(3:5) = bv2*gu - dot_product(bv, gu)*bv
            ref(6:8) = cperp*gp + (cpar - cperp)*dot_product(bh, gp)*bh
            ref(9:11) = -jc*b + cross(bv, gp)/bv2 &
                - gperp*(gf - dot_product(bv, gf)*bv/bv2)
            call rows(s, out)
            scale = maxval(abs(ref))
            err = max(err, maxval(abs(out - ref))/scale)
            dref(1) = dot_product(b, gf)*(1/dot_product(b, b) - 1/bv2)
            dref(2) = -dot_product(bv, cross(b, gp)/dot_product(b, b) &
                - gperp*(gf - dot_product(bh, gf)*bh))
            dref(3:5) = cross(b, gp)/dot_product(b, b) - gperp*(gf &
                - dot_product(bh, gf)*bh) - cross(bv, gp)/bv2 &
                + gperp*(gf - dot_product(bv, gf)*bv/bv2)
            call reduced_defect(bv(1), bv(2), bv(3), gu(1), gu(2), gu(3), jc, gp(1), &
                gp(2), gp(3), gf(1), gf(2), gf(3), gpar, gperp, d(1), d(2), d(3), &
                d(4), d(5))
            err = max(err, maxval(abs(d - dref))/scale)
            ! JVP along a random direction against central differences: the
            ! truncation error is O(h^2 f''') ~ 1e-12 and rounding eps/h ~ 1e-10.
            call random_number(e)
            e = 2*e - 1
            h = 1.0e-6_dp
            call rows(s + h*e, plus)
            call rows(s - h*e, minus)
            call reduced_rows_jvp(s(1), s(2), s(3), s(4), s(5), s(6), s(7), s(8), &
                s(9), s(10), s(11), s(12), s(13), s(14), s(15), s(16), s(17), s(18), s(19), s(20), e(1), &
                e(2), e(3), e(4), e(5), e(6), e(7), e(8), e(9), e(10), e(11), e(12), &
                e(13), e(14), e(15), e(16), e(17), e(18), e(19), e(20), dout(1), dout(2), dout(3), &
                dout(4), dout(5), dout(6), dout(7), dout(8), dout(9), dout(10), &
                dout(11))
            do i = 1, 11
                ferr = max(ferr, abs(dout(i) - (plus(i) - minus(i))/(2*h)) &
                    /max(1.0_dp, abs(dout(i))))
            end do
        end do
        print '(a, es10.2, a, es10.2)', 'leaf closed-form error ', err, &
            '  JVP - central difference ', ferr
        if (err > 1.0e-12_dp) error stop 'reduced leaf differs from its closed form'
        if (ferr > 1.0e-7_dp) error stop 'reduced leaf JVP differs from differences'
    end subroutine

    integer function size_seed() result(n)
        call random_seed(size=n)
    end function

    subroutine rows(s, out)
        real(dp), intent(in) :: s(20)
        real(dp), intent(out) :: out(11)
        call reduced_rows(s(1), s(2), s(3), s(4), s(5), s(6), s(7), s(8), s(9), &
            s(10), s(11), s(12), s(13), s(14), s(15), s(16), s(17), s(18), s(19), s(20), out(1), out(2), &
            out(3), out(4), out(5), out(6), out(7), out(8), out(9), out(10), out(11))
    end subroutine

    pure function cross(a, c) result(d)
        real(dp), intent(in) :: a(3), c(3)
        real(dp) :: d(3)
        d = [a(2)*c(3) - a(3)*c(2), a(3)*c(1) - a(1)*c(3), a(1)*c(2) - a(2)*c(1)]
    end function

    subroutine setup(nr, order, modes, field, problem)
        ! The island field (2) of island-heat-jorek as B_v on the disk r <= 1.
        integer, intent(in) :: nr, order, modes
        type(free_b_field_t), intent(out) :: field
        type(nc_problem_t), intent(out) :: problem
        type(flux_mesh_t) :: fm
        real(dp), allocatable :: rings(:)
        integer :: i, st
        rings = [(real(i, dp)/nr, i=1, nr)]
        call flux_mesh_build(rings, 8, 4096, min(order, 3), circle_map, fm, st)
        if (st /= 0) error stop 'mesh'
        call nn_build(fm, order, modes, [r0, 0.0_dp], 1.0_dp, 0.0_dp, 1.0_dp, field, st)
        if (st /= 0) error stop 'build'
        problem%chi_perp = 1; problem%chi_par = 10
        problem%g_par = 1; problem%g_perp = 0.1_dp
        problem%closure%drive = 'V'; problem%voltage = 0
        problem%source => no_source
        if (mapped) then
            call nn_map_build(field%fs, 1, 4, bent, map, st)
            if (st /= 0) error stop 'map'
            problem%map => map
        end if
        call nc_background(field, problem, island_b, st)
        if (st /= 0) error stop 'background'
    end subroutine

    subroutine bent(x, phi, y)
        ! Linear in cos phi and sin phi, with all entries of its Jacobian
        real(dp), intent(in) :: x(2), phi
        real(dp), intent(out) :: y(2)
        y = [x(1) + 0.15_dp*cos(phi) + 0.1_dp*x(2)*sin(phi), &
            1.2_dp*x(2) + 0.1_dp*sin(phi) + 0.1_dp*(x(1) - r0)*cos(phi)]
    end subroutine

    real(dp) function no_source(x) result(s)
        real(dp), intent(in) :: x(2)
        s = 0*x(1)
    end function

    subroutine check_jacobian(order)
        integer, intent(in) :: order
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: motion
        type(csc_t) :: jac
        real(dp), allocatable :: x(:), v(:), rp(:), rm(:), jv(:)
        logical, allocatable :: fixed(:)
        real(dp) :: h, err
        integer :: st, seed(64)
        call setup(3, order, 1, field, problem)
        ! with the motion of the pressure by the drift and of the vorticity
        motion%vorticity = .true.; motion%viscosity = 0.3_dp
        lay = rm_layout(field, motion)
        allocate (x(lay%n), v(lay%n))
        seed = 11
        call random_seed(put=seed(:size_seed()))
        call random_number(x); call random_number(v)
        x = 0.1_dp*(2*x - 1); v = 2*v - 1
        call rm_jacobian(field, problem, x, jac, st, motion)
        if (st /= 0) error stop 'jacobian'
        ! Central differences: the error falls from 3.5e-7 at h = 4e-5 to
        ! 1e-10 at h = 1e-6, the rounding floor eps |r|/(h |J v|).
        h = 1.0e-6_dp
        call rm_residual(field, problem, x + h*v, rp, st, motion=motion)
        if (st /= 0) error stop 'residual +'
        call rm_residual(field, problem, x - h*v, rm, st, motion=motion)
        if (st /= 0) error stop 'residual -'
        jv = csc_matvec(jac, v)
        fixed = rm_fixed(field, motion)
        where (fixed) jv = 0
        err = maxval(abs(jv - (rp - rm)/(2*h)))/maxval(abs(jv))
        print '(a, i0, a, i0, a, es10.2)', 'P', order, ' unknowns ', lay%n, &
            '  |J v - central difference|/|J v| ', err
        if (err > 1.0e-8_dp) error stop 'Jacobian differs from the residual differences'
    end subroutine

    subroutine exact(x, phi, f, g)
        ! Manufactured u, j, p, Phi with modes 0 and 1 in phi; u, j, Phi vanish
        ! and p = 1e-3 on the wall r = 1.
        real(dp), intent(in) :: x(2), phi
        real(dp), intent(out) :: f(4), g(3, 4)
        real(dp) :: dr, z, w, wr, wz, a(4), ar(4), az(4), ap(4), c, s
        dr = x(1) - r0; z = x(2); c = cos(phi); s = sin(phi)
        w = 1 - dr*dr - z*z; wr = -2*dr; wz = -2*z
        a = [1.0e-2_dp*(dr + 0.5_dp*z*c + 0.3_dp*dr*s), 0.1_dp*(1 + 0.4_dp*z*s), &
            5.0e-2_dp*(1 + 0.2_dp*dr*c), 1.0e-3_dp*(z + 0.5_dp*dr*c)]
        ar = [1.0e-2_dp*(1 + 0.3_dp*s), 0.0_dp, 1.0e-2_dp*c, 5.0e-4_dp*c]
        az = [5.0e-3_dp*c, 4.0e-2_dp*s, 0.0_dp, 1.0e-3_dp]
        ap = [1.0e-2_dp*(-0.5_dp*z*s + 0.3_dp*dr*c), 4.0e-2_dp*z*c, &
            -1.0e-2_dp*dr*s, -5.0e-4_dp*dr*s]
        f = w*a
        g(1, :) = wr*a + w*ar
        g(2, :) = w*ap/x(1)
        g(3, :) = wz*a + w*az
        f(3) = f(3) + 1.0e-3_dp
    end subroutine

    subroutine check_mms(order, modes, levels, expected)
        integer, intent(in) :: order, modes, levels(3)
        real(dp), intent(in) :: expected
        type(free_b_field_t) :: field
        type(nc_problem_t) :: problem
        type(nc_report_t) :: report
        type(rm_layout_t) :: lay
        real(dp), allocatable :: x(:), load(:)
        real(dp) :: err(4, 3), rate(4)
        integer :: l, st
        do l = 1, 3
            call setup(levels(l), order, modes, field, problem)
            lay = rm_layout(field)
            call rm_exact_load(field, problem, exact, load, st)
            if (st /= 0) error stop 'load'
            allocate (x(lay%n))
            x = 0
            call wall_data(field, lay, x)
            call rm_solve(field, problem, x, report, st, load=load)
            if (st /= 0) then
                print '(a)', trim(report%message)
                error stop 'manufactured solve'
            end if
            err(:, l) = l2_error(field, problem, x)
            print '(a, i0, a, i0, a, i0, a, 4es11.3)', 'P', order, ' rings ', &
                levels(l), ' Newton ', report%newton_steps, &
                '  relative L2 error u j p Phi ', err(:, l)
            deallocate (x)
        end do
        rate = log(err(:, 2)/err(:, 3))/log(2.0_dp)
        print '(a, i0, a, i0, a, 4f6.2, a, f5.2)', 'order (', levels(2), ' -> ', levels(3), ' rings) u j p Phi ', rate, &
            '  expected ', expected
        ! The polar axis fan of the flux mesh limits the observed order as in
        ! the NN2 transport test: P2 within 0.35 of 3, P3 within 0.5 of 4.
        if (any(rate < expected - merge(0.35_dp, 0.5_dp, order == 2))) &
            error stop 'convergence order below expected'
    end subroutine

    subroutine wall_data(field, lay, x)
        ! Fourier coefficients of exact in the nodes on the wall
        type(free_b_field_t), intent(in) :: field
        type(rm_layout_t), intent(in) :: lay
        real(dp), intent(inout) :: x(:)
        integer, parameter :: n = 16
        real(dp), allocatable :: nodes(:, :)
        real(dp) :: tr(lay%nb), dtr(lay%nb), phi, y(2), f(4), g(3, 4)
        integer :: i, j, k, bk
        call meridian_lagrange_nodes(field%fs, nodes)
        do i = 1, lay%n0
            if (.not. field%fs%sp(0)%bnd(i)) cycle
            do j = 1, n
                phi = 2*acos(-1.0_dp)*(j - 1)/n
                call nc_trig(lay%modes, phi, tr, dtr)
                y = nodes(:, i)
                if (mapped) call bent(nodes(:, i), phi, y)
                call exact(y, phi, f, g)
                do k = 1, 4
                    do bk = 1, lay%nb
                        associate (at => (k - 1)*lay%nv + (bk - 1)*lay%n0 + i)
                            x(at) = x(at) + merge(1, 2, bk == 1)*tr(bk)*f(k)/n
                        end associate
                    end do
                end do
            end do
        end do
    end subroutine

    real(dp) function heating(x) result(s)
        real(dp), intent(in) :: x(2)
        s = s0*gauss(x)
    end function

    subroutine check_limit()
        ! Both models share the vacuum limit, and the reduction drops terms
        ! of relative order beta (delta B_par, B_p in J_perp and the |B|^2 of
        ! Ohm's law), so p - p_b differs by O(beta) relative
        ! (docs/reduced-mhd-nn2.md, eq. (D9)). Phi differs in addition by the
        ! beta-independent projection of the Ohmic current onto the j space,
        ! a discretisation difference that falls under refinement, so its
        ! O(beta) part is the difference quotient w = (Phi_r - Phi_f)/s0
        ! between successive s0.
        real(dp), parameter :: levels(3) = [0.04_dp, 0.02_dp, 0.01_dp]
        real(dp), allocatable :: w(:, :), wfine(:, :)
        real(dp) :: e(2, 3), rate(2), fine(2)
        integer :: l
        do l = 1, 3
            call compare(6, levels(l), e(:, l), w, l)
        end do
        call compare(12, levels(3), fine, wfine, 1)
        rate(1) = log(e(1, 2)/e(1, 3))/log(2.0_dp)
        rate(2) = log(norm2(w(:, 1) - w(:, 2))/norm2(w(:, 2) - w(:, 3)))/log(2.0_dp)
        print '(a, 2f6.2)', 'order in s0 of the beta part (0.02 -> 0.01) p Phi ', rate
        print '(a, 2es11.3)', 's0  0.010 on 12 rings: p, Phi ', fine
        if (any(abs(rate - 1) > 0.2_dp)) error stop 'reduced-full difference not O(beta)'
        if (fine(2) > e(2, 3)/2) error stop 'Phi difference does not fall under refinement'
    end subroutine

    subroutine compare(nr, amplitude, e, w, column)
        ! Full and reduced state of the island case on nr rings (P2, n <= 1,
        ! chi ratio 1e3, g ratio 1e5); e = relative differences of p - p_b
        ! and Phi, w(:, column) = (Phi_r - Phi_f)/s0.
        integer, intent(in) :: nr, column
        real(dp), intent(in) :: amplitude
        real(dp), intent(out) :: e(2)
        real(dp), allocatable, intent(inout) :: w(:, :)
        real(dp), parameter :: p_b = 1.0e-6_dp
        type(free_b_field_t), target :: field
        type(nc_problem_t) :: problem
        type(nc_report_t) :: report
        type(nc_layout_t) :: lay
        type(rm_layout_t) :: rlay
        real(dp), allocatable :: x(:), y(:)
        integer :: st, k
        s0 = amplitude
        call setup(nr, 2, 1, field, problem)
        problem%chi_par = 1.0e3_dp
        problem%g_par = 1.0e7_dp; problem%g_perp = 1.0e2_dp
        problem%source => heating
        lay = nc_layout(field); rlay = rm_layout(field)
        allocate (x(lay%n), y(rlay%n))
        if (.not. allocated(w)) allocate (w(rlay%nv, 3))
        x = 0; y = 0
        x(lay%ip + 1:lay%ip + lay%n0) = p_b
        y(rlay%ip + 1:rlay%ip + rlay%n0) = p_b
        call nc_continue(field, problem, x, report, st)
        if (st /= 0) error stop 'full solve'
        call rm_continue(field, problem, y, report, st)
        if (st /= 0) error stop 'reduced solve'
        associate (pf => x(lay%ip + 1:lay%ip + lay%nv), &
                pr => y(rlay%ip + 1:rlay%ip + rlay%nv), &
                ff => x(lay%iphi + 1:lay%iphi + lay%nv), &
                fr => y(rlay%iphi + 1:rlay%iphi + rlay%nv))
            e(1) = norm2(pr - pf)/norm2(pf - merge(p_b, 0.0_dp, &
                [(k <= lay%n0, k=1, lay%nv)]))
            e(2) = norm2(fr - ff)/norm2(ff)
            w(:, column) = (fr - ff)/s0
        end associate
        print '(a, i0, a, f6.3, a, 2es11.3)', 'rings ', nr, ' s0 ', s0, &
            '  |p_r - p_f|/|p_f - p_b|, |Phi_r - Phi_f|/|Phi_f| ', e
    end subroutine

    function l2_error(field, problem, x) result(e)
        ! sqrt(int (f_h - f)^2)/sqrt(int f^2) of u, j, p - p_b, Phi with the
        ! residual's quadrature and phi rule.
        type(free_b_field_t), intent(in) :: field
        type(nc_problem_t), intent(in) :: problem
        real(dp), intent(in) :: x(:)
        real(dp) :: e(4)
        type(rm_layout_t) :: lay
        real(dp) :: val(field%fs%nl0), grad(2, field%fs%nl0), xq(2), wq, phi, w
        real(dp) :: f(4), g(3, 4), fh(4), tr(2*ubound(field%b, 2) + 1), &
            dtr(2*ubound(field%b, 2) + 1), num(4), den(4), at(3), p1(3, 3), p2(3, 3), volume
        integer :: t, q, j, k, bk, nphi, st
        lay = rm_layout(field)
        nphi = 4*lay%modes + 1
        if (problem%nphi > 0) nphi = problem%nphi
        num = 0; den = 0
        do t = 1, field%fs%mm%topology%n_triangles
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, st)
                if (st /= 0) error stop 'quadrature'
                do j = 1, nphi
                    phi = 2*acos(-1.0_dp)*(j - 1)/nphi
                    call nc_trig(lay%modes, phi, tr, dtr)
                    at(:2) = xq; volume = 1
                    if (mapped) then
                        call nn_map_point(map, field%fs%sp(0)%dof(:, t), val, grad, xq, phi, at, p1, p2, volume, st)
                        if (st /= 0) error stop 'map point'
                        at(:2) = [hypot(at(1), at(2)), at(3)]
                    end if
                    call exact(at(:2), phi, f, g)
                    f(3) = f(3) - 1.0e-3_dp
                    fh = 0
                    do k = 1, 4
                        do bk = 1, lay%nb
                            fh(k) = fh(k) + tr(bk)*dot_product(val, x((k - 1)*lay%nv &
                                + (bk - 1)*lay%n0 + field%fs%sp(0)%dof(:, t)))
                        end do
                    end do
                    fh(3) = fh(3) - 1.0e-3_dp
                    w = wq/nphi*volume
                    num = num + w*(fh - f)**2
                    den = den + w*f**2
                end do
            end do
        end do
        e = sqrt(num/den)
    end function
end program
