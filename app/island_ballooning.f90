!> Ballooning on the flux surfaces around a 2/1 island of a tokamak R0/a = 10
!! at finite pressure (benchmarks/island-ballooning/README.md).
!!
!! usage: island_ballooning RINGS MODES RATIO S0 EPS [DECADES STEPS [Q0 QC]]
!!   RINGS   > 0: equal rings, < 0: |RINGS| per 0.1 from r = 0.5 outwards
!!   MODES   highest toroidal mode, 0: nested state without island
!!   RATIO   chi_par/chi_perp = g_par/g_perp
!!   S0, EPS heat source over chi_perp, amplitude of the 2/1 vacuum field
!!   Q0, QC  q = Q0 + QC r^2
module ib_case
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_island_leaves, only: driven_cylinder_data
    implicit none
    real(dp) :: r0 = 10, q0 = 1.2_dp, qc = 1.8_dp, amplitude = 0, s0 = 0
contains
    function source(x) result(s)
        real(dp), intent(in) :: x(2)
        real(dp) :: s
        s = s0
    end function
    subroutine mapping(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [r0 + u*cos(theta), u*sin(theta)]
    end subroutine
    function conductivity(x) result(w)
        real(dp), intent(in) :: x(2)
        real(dp) :: w, q, psi
        call driven_cylinder_data(norm2(x - [r0, 0.0_dp]), q0, qc, q, w, psi)
    end function
    subroutine boundary_potential(x, a)
        real(dp), intent(in) :: x(2)
        complex(dp), intent(out) :: a(3)
        complex(dp) :: z
        z = cmplx(x(1) - r0, -x(2), dp)
        a = amplitude*[cmplx(0.0_dp, 1.0_dp, dp)*z, cmplx(0.0_dp, 0.0_dp, dp), z]
    end subroutine
end module

program island_ballooning
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use ib_case
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build, nn_report_t, nn_vacuum_mode, nn_point
    use fortfem_meridian_feec_n, only: meridian_lagrange_nodes
    use milca_nonnested_coupled, only: nc_problem_t, nc_layout_t, nc_report_t, nc_layout, nc_continue
    use milca_nonnested_residual, only: nn_residual
    use milca_equilibrium_residual, only: equilibrium_residual_t
    use milca_island_diagnostics, only: equilibrium_lines
    use neo_island_measure, only: trace_options_t, island_point_t, &
        periodic_point, field_line_trace
    use milca_equilibrium_state, only: EQ_VALUES, EQ_BR, EQ_BZ, EQ_BPHI, EQ_P
    use milca_nonnested_gradient, only: nn_gradient_t, nn_gradient
    use milca_local_ballooning, only: ballooning_t, field_line_ballooning
    implicit none
    save
    real(dp), parameter :: pi = acos(-1.0_dp)
    type(free_b_field_t), target :: field
    type(nn_gradient_t) :: jets
    type(flux_mesh_t) :: mesh
    type(nc_problem_t) :: problem
    type(nc_layout_t) :: lay
    type(nc_report_t) :: report
    type(nn_report_t) :: vr
    type(equilibrium_residual_t) :: stress
    type(trace_options_t) :: opt
    type(island_point_t) :: op, xp
    type(ballooning_t) :: r, cell
    real(dp) :: rad(-8:12, 0:1), rates(-8:12, 0:1, 3), defect(-8:12, 0:1, 3)
    integer :: m, ok
    real(dp), allocatable :: rings(:), x(:), nodes(:, :)
    complex(dp), allocatable :: a(:)
    real(dp) :: po, px, rs, q, w, psi, ratio, eps, half, u, v(EQ_VALUES), th
    real(dp) :: decades
    integer :: ms, c0, c1, rate
    integer :: nr, modes, k, j, st, n
    character(32) :: arg
    call get_command_argument(1, arg); read(arg, *) nr
    call get_command_argument(2, arg); read(arg, *) modes
    call get_command_argument(3, arg); read(arg, *) ratio
    call get_command_argument(4, arg); read(arg, *) s0
    call get_command_argument(5, arg); read(arg, *) eps
    call get_command_argument(8, arg); if (len_trim(arg) > 0) read(arg, *) q0
    call get_command_argument(9, arg); if (len_trim(arg) > 0) read(arg, *) qc
    k = 3
    ! nr < 0: rings packed around the island, |nr| per 0.1
    if (nr > 0) then
        rings = [(real(j, dp)/nr, j=1, nr)]
    else
        rings = [0.15_dp, 0.3_dp, 0.42_dp, [(0.5_dp + 0.1_dp*j/abs(nr), j=0, 5*abs(nr))]]
        nr = 8*abs(nr)
    end if
    call flux_mesh_build(rings, 8, 8*nr, k, mapping, mesh, st)
    call nn_build(mesh, k, modes, [r0, 0.0_dp], 1.0_dp, r0, 1.0_dp, field, st)
    if (st /= 0) error stop 'build'
    call meridian_lagrange_nodes(field%fs, nodes)
    lay = nc_layout(field)
    allocate(x(lay%n)); x = 0
    do j = 1, lay%n0
        u = norm2(nodes(:, j) - [r0, 0.0_dp])
        call driven_cylinder_data(u, q0, qc, q, w, psi)
        x(lay%ia + field%fs%nn + j) = psi
        x(lay%ip + j) = s0/4*(1 - u**2)
    end do
    x(lay%iv) = -4*pi/q0
    problem%current = -2*pi/(r0*(q0 + qc))
    problem%g_par_shape => conductivity
    problem%source => source
    problem%g_par = 1; problem%g_perp = 1/ratio
    problem%chi_par = ratio; problem%chi_perp = 1
    amplitude = eps
    if (modes > 0) then
        call nn_vacuum_mode(field, 1, boundary_potential, vr, st, solution=a)
        if (st /= 0) error stop 'drive'
        x(lay%ia + lay%na1 + 1:lay%ia + lay%na1 + field%fs%nn) = 2*real(a, dp)
        x(lay%ia + 2*lay%na1 + 1:lay%ia + 2*lay%na1 + field%fs%nn) = -2*aimag(a)
    end if
    decades = 1; ms = 12
    call get_command_argument(6, arg); if (len_trim(arg) > 0) read(arg, *) decades
    call get_command_argument(7, arg); if (len_trim(arg) > 0) read(arg, *) ms
    call system_clock(c0, rate)
    call nc_continue(field, problem, x, report, st, decades=decades, max_steps=ms)
    call system_clock(c1)
    print '(a,f8.1,i4,40es9.1)', 'seconds, stages, last history ', real(c1 - c0, dp)/rate, report%stages, &
        report%history(:report%newton_steps)
    print '(a,i0,a,i0,a,i0,a,es9.2)', 'unknowns ', lay%n, ' status ', st, ' steps ', report%total_steps, &
        ' residual ', maxval(report%residual)
    if (st /= 0) then
        print '(a)', trim(report%message); error stop 'solve'
    end if
    call nn_residual(field, modes, stress, st)
    print '(a,es11.3)', 'D3 ', stress%normalized
    call nn_gradient(field, jets, st)
    if (st /= 0) error stop 'gradient'
    do j = 0, 9
        call nn_point(field, [r0 + 0.1_dp*j, 0.0_dp, 0.0_dp], v, st)
        print '(a,f5.2,2es13.5)', 'outboard r, p, q_cyl ', 0.1_dp*j, v(EQ_P), 0.1_dp*j*v(EQ_BPHI)/(r0*v(EQ_BZ))
    end do
    opt%fixed_steps = 256; opt%root_tol = 2e-6_dp
    if (modes == 0) then
        !$omp parallel do private(m, cell, ok) schedule(dynamic)
        do j = 1, 10
            do m = 1, 3
                call line([r0 + 0.5_dp + 0.045_dp*j, 0.0_dp, 0.0_dp], m, cell, ok)
                rates(j, 0, m) = cell%gamma2
            end do
            rad(j, 0) = safety(r0 + 0.5_dp + 0.045_dp*j)
        end do
        do j = 1, 10
            call nn_point(field, [r0 + 0.5_dp + 0.045_dp*j, 0.0_dp, 0.0_dp], v, st)
            print '(a,f7.3,4es12.3,f9.4)', 'nested r, p, rates, q ', 0.5_dp + 0.045_dp*j, v(EQ_P), rates(j, 0, :), rad(j, 0)
        end do
        stop
    end if
    rs = sqrt((2 - q0)/qc)
    do j = 0, 5
        call periodic_point(equilibrium_lines(field), [r0 + rs + 0.02_dp*j - 0.05_dp, 0.0_dp], 0.0_dp, &
                            2, [r0, 0.0_dp], 2, 1, opt, op)
        if (op%status == 0) exit
    end do
    do j = 0, 5
        call periodic_point(equilibrium_lines(field), [r0 - 0.04_dp + 0.02_dp*j, rs - 0.02_dp], 0.0_dp, &
                            2, [r0, 0.0_dp], 2, 1, opt, xp)
        if (xp%status == 0) exit
    end do
    if (op%residue < 0) print '(a)', 'phases exchanged: phi = 0 is the X phase'
    print '(a,i3,2f10.6,2es11.3)', 'O ', op%status, op%x, op%residue, op%closure
    print '(a,i3,2f10.6,2es11.3)', 'X ', xp%status, xp%x, xp%residue, xp%closure
    call nn_point(field, [op%x, 0.0_dp], v, st); po = v(EQ_P)
    call nn_point(field, [xp%x, 0.0_dp], v, st); px = v(EQ_P)
    if (op%residue < 0) px = po
    print '(a,2es14.6)', 'p at O, X ', po, px
    ! the midplane at the O and the X phase
    do j = 0, 20
        u = 0.55_dp + 0.02_dp*j
        call nn_point(field, [r0 + u, 0.0_dp, 0.0_dp], v, st); po = v(EQ_P)
        call nn_point(field, [r0 + u, 0.0_dp, pi], v, st)
        print '(a,f6.3,2f9.5)', 'chord r, p/p_X at O and X phase ', u, po/px, v(EQ_P)/px
    end do
    !$omp parallel do collapse(3) private(j, n, m, u, ok, cell) schedule(dynamic)
    do m = 1, 3
        do n = 0, 1
            do j = -8, 12
                call at_pressure(px*(1 - 0.03_dp*j), n*pi, u)
                call line([(r0 + u)*cos(n*pi), (r0 + u)*sin(n*pi), 0.0_dp], m, cell, ok)
                rad(j, n) = u
                rates(j, n, m) = merge(cell%gamma2, 9.0_dp, ok == 0)
                defect(j, n, m) = cell%balance - cell%gamma2
            end do
        end do
    end do
    do j = -8, 12
        print '(a,f6.2,2(f9.4,3es12.3),es10.1)', 'surface p/p_X, r and rates at O, X phase ', 1 - 0.03_dp*j, &
            rad(j, 0), rates(j, 0, :), rad(j, 1), rates(j, 1, :), maxval(abs(defect(j, :, 2:)))
    end do
contains
    subroutine line(s, m, cell, ok)
        real(dp), intent(in) :: s(3)
        integer, intent(in) :: m
        type(ballooning_t), intent(out) :: cell
        integer, intent(out) :: ok
        real(dp) :: b(3), db(3, 3), g(3), wv(3)
        call jets%cartesian(s, b, db)
        g = cr([db(3, 2) - db(2, 3), db(1, 3) - db(3, 1), db(2, 1) - db(1, 2)], b)
        wv = cr(b, g)
        call field_line_ballooning(solved, s, g, wv, (2.0_dp*4**(m - 1))*2*pi*r0, 200*4**(m - 1), cell, ok)
    end subroutine
    real(dp) function safety(start) result(q)
        ! toroidal turns per poloidal turn of the line from (start, 0)
        real(dp), intent(in) :: start
        integer, parameter :: turns = 40
        real(dp) :: x(2, 0:4*turns), axis, angle, change
        integer :: i, bad
        x(:, 0) = [start, 0.0_dp]
        do i = 1, 4*turns
            call field_line_trace(equilibrium_lines(field), x(:, i - 1), pi/2*(i - 1), 0.25_dp, opt, x(:, i), bad)
            if (bad /= 0) error stop 'line'
        end do
        axis = sum(x(1, :))/size(x, 2)
        angle = 0
        do i = 1, 4*turns
            change = atan2(x(2, i), x(1, i) - axis) - atan2(x(2, i - 1), x(1, i - 1) - axis)
            angle = angle + modulo(change + pi, 2*pi) - pi
        end do
        q = turns*2*pi/angle
    end function safety
    subroutine at_pressure(level, phi, u)
        real(dp), intent(in) :: level, phi
        real(dp), intent(out) :: u
        real(dp) :: lo, hi, mid, v(EQ_VALUES)
        integer :: m, bad
        lo = 0.35_dp; hi = 0.99_dp
        do m = 1, 40
            mid = (lo + hi)/2
            call nn_point(field, [r0 + mid, 0.0_dp, phi], v, bad)
            if (v(EQ_P) > level) then
                lo = mid
            else
                hi = mid
            end if
        end do
        u = mid
    end subroutine
    pure function cr(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function
    subroutine solved(x, b, db)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), db(3, 3)
        call jets%cartesian(x, b, db)
    end subroutine
end program
