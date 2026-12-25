!> Coupled finite-pressure island, the MILCA side of
!! benchmarks/island-pressure-jorek (README.md there): the NN2 coupled solve
!! with the field (2) of island-heat-jorek as fixed external field B_ext,
!!   B = B_ext + curl A,  curl curl A = J (mu0 = 1),
!!   -div(K grad p) = s0 exp(-(r/0.3)^2),  p = p_b at r = 1,
!!   J = B x grad p/|B|^2 - g_par b b.grad Phi - g_perp (I - b b) grad Phi,
!! zero loop voltage, A = 0, Phi = 0 on the wall. curl B_ext is an external
!! current that enters neither Ampere's law nor the force balance.
!! MODEL = reduced solves the reduced-MHD reduction of the same problem
!! (docs/reduced-mhd-nn2.md): B = B_ext + grad u x B_ext, J_perp with B_ext
!! and the parallel current from the reduced Ampere law.
!! Prints the resonant field c21, the 2/1 O and X points of the total field
!! and p at phi = 0 along the rays theta = 0, pi/2, pi, 3 pi/2.
!! usage: island_pressure RATIO NR ORDER MODES S0 G_PAR [P_B [G_PAR/G_PERP [MODEL [CHI_PERP SHIFT [VISCOSITY]]]]]
!! With CHI_PERP the reduced state is followed by its growth rates nearest
!! SHIFT, for unit density, gamma = 5/3 and the diffusivities CHI_PERP and
!! RATIO CHI_PERP. With VISCOSITY the state is the steady one of the evolution
!! with this kinematic viscosity instead, reached in growing time steps, and
!! SHIFT is not used.
module island_pressure_case
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use island_heat_case, only: island_b, gauss
    use milca_equilibrium_state, only: equilibrium_field_t, EQ_BR, EQ_BZ, EQ_BPHI, EQ_VALUES
    use milca_equilibrium_nonnested, only: free_b_field_t
    implicit none
    real(dp) :: s0 = 0, chi = 1

    ! B_ext plus the plasma field of the coupled solve.
    type, extends(equilibrium_field_t) :: total_field_t
        type(free_b_field_t), pointer :: plasma => null()
    contains
        procedure :: sample => total_sample
    end type
contains
    real(dp) function source(x) result(s)
        real(dp), intent(in) :: x(2)
        s = chi*s0*gauss(x)
    end function

    subroutine total_sample(field, points, values, statuses)
        class(total_field_t), intent(in) :: field
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: values(:, :)
        integer, intent(out) :: statuses(:)
        real(dp) :: b(3)
        integer :: i
        call field%plasma%sample(points, values, statuses)
        do i = 1, size(points, 2)
            call island_b(points(:, i), b)
            values(EQ_BR, i) = values(EQ_BR, i) + b(1)
            values(EQ_BPHI, i) = values(EQ_BPHI, i) + b(2)
            values(EQ_BZ, i) = values(EQ_BZ, i) + b(3)
        end do
    end subroutine

    function resonant(field, u) result(c)
        ! c21 = <R B_r/B_phi exp(-i(2 theta + phi))> over theta and phi on
        ! the circle of radius u: the 2/1 harmonic of dr/dphi along lines.
        class(equilibrium_field_t), intent(in) :: field
        real(dp), intent(in) :: u
        complex(dp) :: c
        integer, parameter :: nt = 64, np = 16
        real(dp) :: pts(3, nt*np), val(EQ_VALUES, nt*np), th, ph, br
        integer :: i, j, k, st(nt*np)
        do j = 1, np
            do i = 1, nt
                k = i + nt*(j - 1)
                th = 2*acos(-1.0_dp)*(i - 1)/nt; ph = 2*acos(-1.0_dp)*(j - 1)/np
                pts(:, k) = [3 + u*cos(th), u*sin(th), ph]
            end do
        end do
        call field%sample(pts, val, st)
        if (any(st /= 0)) error stop 'resonant sample'
        c = 0
        do k = 1, nt*np
            th = atan2(pts(2, k), pts(1, k) - 3); ph = pts(3, k)
            br = val(EQ_BR, k)*cos(th) + val(EQ_BZ, k)*sin(th)
            c = c + pts(1, k)*br/val(EQ_BPHI, k)*exp(cmplx(0.0_dp, -(2*th + ph), dp))
        end do
        c = c/(nt*np)
    end function
end module

program island_pressure
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use island_heat_case, only: island_field_t, circle_map
    use island_pressure_case
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_equilibrium_state, only: EQ_VALUES, EQ_P
    use milca_equilibrium_nonnested, only: nn_build
    use milca_nonnested_coupled, only: nc_problem_t, nc_layout_t, nc_report_t, &
        nc_layout, nc_continue, nc_background
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_continue, rm_field_t, &
        rm_defect, rm_motion_t, rm_pencil
    use milca_reduced_mhd_evolution, only: rm_evolution_t, rm_evolution_init, rm_step
    use milca_shift_invert, only: shift_invert_spectrum
    use fortsparse, only: csc_t
    use milca_equilibrium_state, only: equilibrium_field_t
    use milca_island_diagnostics, only: equilibrium_lines
    use neo_island_measure, only: trace_options_t, island_point_t, &
        periodic_point
    implicit none
    integer, parameter :: npts = 99
    type(flux_mesh_t) :: fm
    type(free_b_field_t), target :: plasma
    type(total_field_t), target :: total
    type(rm_field_t), target :: reduced
    class(equilibrium_field_t), pointer :: solved
    type(island_field_t) :: vacuum
    type(nc_problem_t) :: problem
    type(nc_layout_t) :: lay
    type(rm_layout_t) :: rlay
    type(nc_report_t) :: report
    type(trace_options_t) :: opt
    type(island_point_t) :: pt
    real(dp), allocatable :: x(:), rings(:)
    real(dp) :: ratio, g_par, g_ratio, p_b, u, th, pts(3, 4), val(EQ_VALUES, 4), seeds(2, 4)
    real(dp) :: defect(3), phimax
    complex(dp) :: cv, ct
    character(32) :: arg, model
    integer :: nr, order, modes, i, k, st, sts(4)
    call get_command_argument(1, arg); read (arg, *) ratio
    call get_command_argument(2, arg); read (arg, *) nr
    call get_command_argument(3, arg); read (arg, *) order
    call get_command_argument(4, arg); read (arg, *) modes
    call get_command_argument(5, arg); read (arg, *) s0
    call get_command_argument(6, arg); read (arg, *) g_par
    p_b = 0; g_ratio = ratio
    if (command_argument_count() >= 7) then
        call get_command_argument(7, arg); read (arg, *) p_b
    end if
    if (command_argument_count() >= 8) then
        call get_command_argument(8, arg); read (arg, *) g_ratio
    end if
    model = 'full'
    if (command_argument_count() >= 9) call get_command_argument(9, model)
    if (model /= 'full' .and. model /= 'reduced') error stop 'MODEL is full or reduced'
    rings = [(real(i, dp)/nr, i=1, nr)]
    call flux_mesh_build(rings, 8, 4096, min(order, 3), circle_map, fm, st)
    if (st /= 0) error stop 'mesh'
    ! F_vac = 0: the toroidal field is part of B_ext.
    call nn_build(fm, order, modes, [3.0_dp, 0.0_dp], 1.0_dp, 0.0_dp, 1.0_dp, plasma, st)
    if (st /= 0) error stop 'build'
    lay = nc_layout(plasma)
    problem%chi_perp = 1; problem%chi_par = ratio
    problem%g_par = g_par; problem%g_perp = g_par/g_ratio
    problem%closure%drive = 'V'; problem%voltage = 0
    problem%source => source
    call nc_background(plasma, problem, island_b, st)
    if (st /= 0) error stop 'background'
    if (model == 'full') then
        allocate (x(lay%n))
        x = 0
        x(lay%ip + 1:lay%ip + lay%n0) = p_b
        call nc_continue(plasma, problem, x, report, st)
        k = lay%n
        if (st == 0) phimax = maxval(abs(x(lay%iphi + 1:lay%iphi + lay%nv)))
        total%plasma => plasma
        solved => total
    else
        rlay = rm_layout(plasma)
        allocate (x(rlay%n))
        x = 0
        x(rlay%ip + 1:rlay%ip + rlay%n0) = p_b
        call rm_continue(plasma, problem, x, report, st)
        k = rlay%n
        if (st == 0) phimax = maxval(abs(x(rlay%iphi + 1:rlay%iphi + rlay%nv)))
        if (command_argument_count() >= 12 .and. st == 0) call viscous_state()
        reduced%mesh => plasma; reduced%x = x; reduced%background => island_b
        solved => reduced
    end if
    print '(a, a, a, es10.3, a, i0, a, i0, a, i0, a, i0, a, i0)', '# model ', trim(model), &
        ' ratio ', ratio, ' nr ', nr, ' order ', order, ' modes ', modes, ' unknowns ', k, &
        ' Newton ', report%total_steps
    if (st /= 0) then
        print '(a)', '# ' // trim(report%message)
        error stop 'coupled solve'
    end if
    print '(a, es10.3, a, es10.3, a, es10.3, a, es10.3)', '# s0 ', s0, ' g_par ', g_par, &
        ' g_par/g_perp ', g_ratio, ' max|Phi| ', phimax
    if (model == 'reduced') then
        call rm_defect(plasma, problem, x, defect, st)
        if (st /= 0) error stop 'defect'
        print '(a, 3es10.2)', '# dropped/kept: Ohm |B|^2, Ampere B_v.J_perp, J_perp(B) ', &
            defect
    end if
    if (command_argument_count() == 11) call growth()
    do i = 1, 3
        u = 0.65_dp + 0.05_dp*(i - 1)
        cv = resonant(vacuum, u); ct = resonant(solved, u)
        print '(a, f5.2, a, 2es16.8, a, 2es16.8)', '# c21 u ', u, ' vacuum ', cv, ' total ', ct
    end do
    ! 2/1 periodic points of the two-turn map at phi = 0; vacuum O at
    ! theta = 0, pi and X at theta = +-pi/2 near u = 0.71.
    seeds = reshape([3.71_dp, 0.0_dp, 2.29_dp, 0.0_dp, 2.85_dp, 0.65_dp, 3.145_dp, -0.65_dp], [2, 4])
    opt%rtol = 1.0e-9_dp; opt%atol = 1.0e-11_dp; opt%root_tol = 2.0e-6_dp
    do k = 1, 8
        if (k <= 4) then
            call periodic_point(equilibrium_lines(vacuum), seeds(:, k), 0.0_dp, 2, [3.0_dp, 0.0_dp], &
                2, 1, opt, pt)
        else
            call periodic_point(equilibrium_lines(solved), seeds(:, k - 4), 0.0_dp, 2, [3.0_dp, 0.0_dp], &
                2, 1, opt, pt)
        end if
        print '(a, a, i0, a, 2f10.6, a, f10.6, a, f10.6, a, es10.2, a, es10.2)', &
            merge('# vacuum point ', '# total point  ', k <= 4), ' status ', pt%status, &
            ' R Z ', pt%x, ' u ', norm2(pt%x - [3.0_dp, 0.0_dp]), ' theta ', &
            atan2(pt%x(2), pt%x(1) - 3), ' residue ', pt%residue, ' closure ', pt%closure
    end do
    print '(a)', '# u  p(theta=0)  p(theta=pi/2)  p(theta=pi)  p(theta=3pi/2), phi = 0, u = r/a'
    do i = 0, npts
        u = 0.99_dp*i/npts
        do k = 1, 4
            th = (k - 1)*acos(-1.0_dp)/2
            pts(:, k) = [3 + u*cos(th), u*sin(th), 0.0_dp]
        end do
        call solved%sample(pts, val, sts)
        if (any(sts /= 0)) error stop 'sample'
        print '(f8.5, 4es17.9)', u, val(EQ_P, :)
    end do
contains
    subroutine viscous_state()
        type(nc_problem_t), target :: dynamic
        type(rm_motion_t) :: motion
        type(rm_evolution_t) :: flow
        real(dp), allocatable :: y(:), last(:)
        real(dp) :: dt, error, change
        integer :: k
        call get_command_argument(10, arg); read (arg, *) chi
        call get_command_argument(12, arg); read (arg, *) motion%viscosity
        motion%vorticity = .true.
        dynamic = problem
        dynamic%chi_perp = chi; dynamic%chi_par = ratio*chi
        allocate (y(rlay%n + rlay%nv)); y = 0; y(:rlay%n) = x
        call rm_evolution_init(flow, plasma, dynamic, motion, st)
        if (st /= 0) error stop 'evolution'
        dt = 1; change = 1
        do k = 1, 80
            last = y
            call rm_step(flow, y, dt, error, report, st, tol=1.0e-8_dp)
            if (st /= 0) then
                dt = dt/4
                cycle
            end if
            change = norm2(y(:rlay%nv) - last(:rlay%nv))/norm2(y(:rlay%nv))
            if (dt > 1.0e6_dp .and. change < 1.0e-8_dp) exit
            dt = 2*dt
        end do
        if (k > 80) error stop 'viscous steady state'
        x = y(:rlay%n)
    end subroutine

    subroutine growth()
        ! The state depends on chi_par/chi_perp only, its growth rates on both.
        type(nc_problem_t) :: dynamic
        type(rm_motion_t) :: motion
        type(csc_t) :: shifted, mass
        logical, allocatable :: massless(:)
        complex(dp) :: values(4)
        complex(dp), allocatable :: vectors(:, :)
        real(dp) :: residuals(4), weight(0:32)
        integer :: j, n
        if (model /= 'reduced') error stop 'growth rates need MODEL = reduced'
        call get_command_argument(10, arg); read (arg, *) chi
        call get_command_argument(11, arg); read (arg, *) motion%shift
        dynamic = problem
        dynamic%chi_perp = chi; dynamic%chi_par = ratio*chi
        call rm_pencil(plasma, dynamic, x, motion, shifted, mass, massless, st)
        if (st /= 0) error stop 'pencil'
        allocate (vectors(rlay%n, size(values)))
        call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, vectors, &
            residuals, st)
        if (st /= 0) error stop 'spectrum'
        do j = 1, size(values)
            weight = 0
            do n = 0, 2*rlay%modes
                associate (part => vectors(rlay%iphi + n*rlay%n0 + 1:rlay%iphi &
                        + (n + 1)*rlay%n0, j))
                    weight((n + 1)/2) = weight((n + 1)/2) + sum(abs(part)**2)
                end associate
            end do
            weight = sqrt(weight/sum(weight))
            print '(a, 2es14.6, a, es9.1, a, *(f7.4))', '# growth rate, frequency ', &
                values(j), ' residual ', residuals(j), ' |Phi_n| ', weight(:rlay%modes)
        end do
    end subroutine
end program
