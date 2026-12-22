program coil_box_equilibrium
    !! Finite-pressure resistive equilibrium (NN2, closure A+D) of MAKEGRID
    !! coils in the mapped coil box: heating source about a given axis,
    !! p = 0 on the wall, zero net toroidal current, continuation in
    !! chi_par/chi_perp and g_par/g_perp. Islands are not imposed; they
    !! follow from the coils and the plasma response. B is the closed-form
    !! coil field plus curl A of the plasma currents. The wall is either a
    !! conductor for the plasma field (zero tangential trace of A) or, with
    !! free_boundary, transparent: A couples to the decaying exterior field
    !! of the plasma currents through the 3D Steklov map of the wall, by
    !! Galerkin panels (exterior = 'panels') or by the high-order Nystrom
    !! method on the smooth Fourier wall (exterior = 'nystrom').
    !! Usage: coil_box_equilibrium input.nml   (namelists /box/, /plasma/)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use coil_box_geometry
    use coil_box_setup, only: box_build, poincare, island_chains, section
    use milca_coils_3d, only: coil_mu0
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_fourier_value
    use milca_equilibrium_state, only: EQ_VALUES, EQ_BR, EQ_BZ, EQ_BPHI
    use milca_nonnested_mapped, only: nn_map_t, nn_map_point, nn_split_field_t
    use milca_nonnested_coupled, only: nc_problem_t, nc_layout_t, nc_report_t, &
        nc_layout, nc_continue, nc_solve, nc_store, nc_background
    use milca_nonnested_exterior, only: nn_exterior_t, nn_attach_exterior_mapped, &
        nn_attach_exterior_nystrom
    use fortfem_parametric_bem_high_order, only: bem_pair_options_t, bem_pair_report_t
    use fortfem_meridian_feec_n, only: meridian_qgrad
    implicit none
    character(len=512) :: coils_file = '', wall_file = '', arg
    real(dp) :: extcur(64) = 0, tolerance = 1.0e-10_dp
    integer :: period = 1, nring = 8, ncore = 8, nthmax = 256, order = 2, modes = 4
    integer :: map_modes = 8, nphi = 0, nphi_error = 0, nth_wall = 0
    integer :: trace_lines = 0, trace_periods = 100
    real(dp) :: trace_u0 = 0.5_dp, trace_u1 = 0.95_dp, max_error = huge(1.0_dp)
    ! A test gate on the largest distance (m) between the box and the
    ! Biot-Savart section points; meaningful only without plasma current.
    real(dp) :: max_trace_distance = huge(1.0_dp)
    character(len=512) :: trace_file = 'poincare.txt', section_file = ''
    ! Island chains (see island_chains): toroidal turns to closure (0: off),
    ! helical numbers m, n of the phase, bracket in physical R on Z = 0 at
    ! phi = 0, width reach (m, 0: no width); a test gate on the largest
    ! box / Biot-Savart distance of the points, meaningful only in vacuum.
    integer :: island_turns(8) = 0, island_m(8) = 0, island_n(8) = 0
    real(dp) :: island_bracket(2, 8) = 0, island_reach(8) = 0
    real(dp) :: max_island_distance = huge(1.0_dp)
    namelist /box/ coils_file, wall_file, extcur, period, nring, ncore, nthmax, &
        order, modes, map_modes, nphi, nphi_error, nth_wall, tolerance, trace_lines, &
        trace_periods, trace_u0, trace_u1, trace_file, section_file, max_error, max_trace_distance, &
        island_turns, island_m, island_n, island_bracket, island_reach, max_island_distance
    real(dp) :: chi_perp = 1, chi_ratio = 1.0e4_dp, g_par = 1, g_ratio = 1.0e4_dp
    real(dp) :: decades = 1, newton_tolerance = 1.0e-10_dp
    ! A test gate on <beta>; the default accepts any value.
    real(dp) :: beta_range(2) = [-huge(1.0_dp), huge(1.0_dp)]
    ! Continuation in the source: the anisotropy continuation runs at
    ! source_peak/source_steps, then each step adds that amount and is
    ! solved by Newton from the previous state at the target anisotropy.
    ! A step that fails is retried from the last converged state with half
    ! the increment, at most source_halvings times in a row.
    integer :: source_steps = 1, source_halvings = 3
    ! Net toroidal plasma current (A), held by the loop voltage; its profile
    ! follows the parallel conductivity (Ohmic), not a bootstrap closure.
    real(dp) :: plasma_current = 0
    ! Free boundary: wall panels per field period and pair quadrature degree.
    logical :: free_boundary = .false.
    ! Poincare traces of every intermediate state (trace_file.stateK).
    logical :: trace_states = .false.
    integer :: bem_nphi = 0, bem_degree = 10, bem_max_degree = 40
    ! Nystrom grid of one period: nystrom_nt points in theta, nystrom_np in
    ! phi (0: about isotropic in arc length on the mean wall).
    character(len=16) :: exterior = 'panels'
    integer :: nystrom_nt = 48, nystrom_np = 0
    namelist /plasma/ axis_rc, axis_zs, source_peak, source_width, chi_perp, &
        chi_ratio, g_par, g_ratio, decades, newton_tolerance, beta_range, &
        source_steps, source_halvings, plasma_current, free_boundary, trace_states, bem_nphi, &
        bem_degree, bem_max_degree, exterior, nystrom_nt, nystrom_np
    type(nn_exterior_t) :: exterior_map
    type(bem_pair_options_t) :: bem_options
    type(bem_pair_report_t) :: bem_report
    type(free_b_field_t), target :: field
    type(nn_map_t), target :: map
    type(nc_problem_t) :: problem
    type(nc_layout_t) :: lay
    type(nc_report_t) :: report, report_last
    type(nn_split_field_t) :: total
    real(dp), allocatable :: x(:), x_last(:), x_prev(:), wall_grid(:, :)
    real(dp) :: pmax, pmean, b2mean, volume, peak, distance
    real(dp) :: fraction, increment, trial, f_prev
    logical :: have_prev
    integer :: unit, st, c0, c1, rate, halvings, steps_done

    call get_command_argument(1, arg)
    open (newunit=unit, file=trim(arg), status='old', action='read')
    read (unit, nml=box)
    read (unit, nml=plasma)
    close (unit)
    if (nphi == 0) nphi = 4*modes + 4
    call system_clock(c0, rate)
    call box_build(trim(coils_file), trim(wall_file), extcur, period, nring, ncore, &
        nthmax, order, modes, map_modes, nphi, field, map, split=.true., nth_wall=nth_wall)
    lay = nc_layout(field)
    allocate (x(lay%n))
    x = 0
    problem%chi_perp = chi_perp; problem%chi_par = chi_ratio*chi_perp
    problem%g_par = g_par; problem%g_perp = g_par/g_ratio
    problem%current = plasma_current
    problem%nphi = nphi
    problem%source_3d => box_source
    problem%map => map
    call nc_background(field, problem, box_field_cyl, st)
    if (st /= 0) error stop 'coil field at the quadrature points'
    total%field => field; total%map => map; total%background => box_field_cyl
    if (free_boundary .and. exterior == 'nystrom') then
        if (nystrom_np == 0) nystrom_np = isotropic_np(nystrom_nt)
        call nystrom_wall(nystrom_nt, nystrom_np, wall_grid)
        call nn_attach_exterior_nystrom(field, problem, wall_grid, nystrom_nt, &
            nystrom_np, exterior_map, st)
        write (*, '(a,i0,a,i0,a,i0,a,2f9.1)') 'free boundary (Nystrom) status ', st, &
            ' grid ', nystrom_nt, ' x ', nystrom_np, ' assembly/coupling s ', &
            exterior_map%assembly_seconds, exterior_map%dtn_seconds
        if (st /= 0) error stop 'free-boundary exterior'
    else if (free_boundary) then
        if (exterior /= 'panels') error stop 'exterior must be panels or nystrom'
        if (bem_nphi == 0) bem_nphi = 2*modes + 2
        ! The trace samples toroidal harmonics up to modes without aliasing.
        if (bem_nphi <= 2*modes) error stop 'bem_nphi must exceed 2*modes'
        bem_options%maximum_degree = bem_max_degree
        call nn_attach_exterior_mapped(field, problem, map, bem_nphi, bem_degree, &
            bem_options, exterior_map, bem_report, st)
        write (*, '(a,i0,a,i0,a,i0,a,3f9.1)') 'free boundary status ', st, ' panels ', &
            exterior_map%panels, ' trace dofs ', exterior_map%trace_dofs, &
            ' assembly/DtN/coupling s ', exterior_map%assembly_seconds, &
            exterior_map%dtn_seconds, exterior_map%coupling_seconds
        write (*, '(a,i0,a,i0,a,i0,a,es9.2)') 'BEM pairs accepted ', &
            bem_report%accepted_pairs, ' failed ', bem_report%failed_pairs, &
            ' max degree ', bem_report%maximum_degree_used, ' error ratio ', &
            bem_report%error_ratio
        if (st /= 0) error stop 'free-boundary exterior'
    end if
    if (source_steps < 1) error stop 'source_steps'
    steps_done = 1
    peak = source_peak
    fraction = 1.0_dp/source_steps; halvings = 0
    do
        ! The anisotropy continuation starts from the isotropic problem, whose
        ! Newton iteration converges only linearly at high source; a failed
        ! first step is retried from zero at half the source.
        source_peak = peak*fraction
        x = 0
        call nc_store(field, x, st)
        if (st /= 0) error stop 'store of the zero state'
        call nc_continue(field, problem, x, report, st, tol=newton_tolerance, &
            decades=decades)
        write (*, '(a,f7.4,a,i0,a,i0,a,i0,a,es9.2,a,a)') 'source step 1 fraction ', &
            fraction, ' Newton stages ', report%stages, ' steps ', report%total_steps, &
            ' status ', st, ' divergence ', report%divergence, ' ', trim(report%message)
        write (*, '(a,*(es9.1))') 'last stage backward errors ', &
            report%history(:report%newton_steps)
        if (st == 0) exit
        halvings = halvings + 1
        if (halvings > source_halvings) error stop 'coupled solve'
        fraction = fraction/2
    end do
    increment = fraction; halvings = 0
    if (fraction < 1 - 1.0e-12_dp) call report_state(fraction, 1)
    have_prev = .false.
    do while (fraction < 1 - 1.0e-12_dp)
        trial = min(1.0_dp, fraction + increment)
        source_peak = peak*trial
        x_last = x
        report_last = report
        ! The Newton basin at the target anisotropy shrinks like 1/chi_ratio,
        ! so the seed is the secant prediction from the last two states.
        if (have_prev) x = x_last + (trial - fraction)/(fraction - f_prev)*(x_last - x_prev)
        call nc_solve(field, problem, x, report, st, tol=newton_tolerance, max_steps=12)
        write (*, '(a,f7.4,a,i0,a,i0,a,es9.2,a,a)') 'source fraction ', trial, &
            ' Newton steps ', report%newton_steps, ' status ', st, &
            ' divergence ', report%divergence, ' ', trim(report%message)
        if (st /= 0) then
            ! Outside the basin: walk the anisotropy again from zero.
            x = 0
            call nc_store(field, x, st)
            if (st /= 0) error stop 'store of the zero state'
            call nc_continue(field, problem, x, report, st, tol=newton_tolerance, &
                decades=decades)
            write (*, '(a,f7.4,a,i0,a,i0,a,i0)') 'source fraction ', trial, &
                ' anisotropy continuation stages ', report%stages, ' steps ', &
                report%total_steps, ' status ', st
        end if
        if (st == 0) then
            x_prev = x_last; f_prev = fraction; have_prev = .true.
            fraction = trial; halvings = 0
            steps_done = steps_done + 1
            if (fraction < 1 - 1.0e-12_dp) call report_state(fraction, steps_done)
            cycle
        end if
        ! Keep the last converged state: its source fraction is reported
        ! and the moments and traces below describe it.
        x = x_last
        report = report_last
        source_peak = peak*fraction
        call nc_store(field, x, st)
        if (st /= 0) error stop 'store of the last converged state'
        halvings = halvings + 1
        if (halvings > source_halvings) then
            write (*, '(a,f7.4,a)') 'reached source fraction ', fraction, &
                ' (later steps not converged)'
            exit
        end if
        increment = increment/2
    end do
    call moments(field, total, map, nphi, pmax, pmean, b2mean, volume)
    call system_clock(c1)
    write (*, '(a,es11.3,a,es11.3,a,es11.3,a,es11.3,a,es11.3,a,f9.1)') &
        'p_max (Pa)= ', pmax, ' <p>= ', pmean, ' <beta>= ', &
        2*coil_mu0*pmean/b2mean, ' volume (m^3)= ', volume, ' V= ', report%voltage, &
        ' s= ', real(c1 - c0, dp)/rate
    if (report%divergence > 1.0e-12_dp) error stop 'divergence'
    if (2*coil_mu0*pmean/b2mean < beta_range(1) .or. &
        2*coil_mu0*pmean/b2mean > beta_range(2)) error stop '<beta> outside beta_range'
    if (trace_lines > 0) then
        call poincare(total, field, map, period, trace_lines, trace_periods, trace_u0, trace_u1, &
            trim(trace_file), distance)
        write (*, '(a,es11.3)') 'largest box / Biot-Savart section distance (m)= ', &
            distance
        if (distance > max_trace_distance) error stop 'trace distance'
    end if
    if (len_trim(section_file) > 0) call section(total, field, map, trim(section_file))
    if (any(island_turns > 0)) then
        call island_chains(total, field, map, period, island_turns, island_m, island_n, &
            island_bracket, island_reach, distance)
        write (*, '(a,es11.3)') 'largest box / Biot-Savart periodic-point distance (m)= ', &
            distance
        if (distance > max_island_distance) error stop 'island distance'
    end if
contains
    integer function isotropic_np(nt) result(np)
        ! Grid spacing about equal in arc length on the mean wall: np P
        ! points per turn of length 2 pi R0 for nt along its perimeter.
        integer, intent(in) :: nt
        real(dp) :: perimeter, p(2), q(2), c(2)
        integer :: k
        perimeter = 0; c = ref_centre()
        do k = 0, 255
            call ref_polar(1.0_dp, 2*acos(-1.0_dp)*k/256, p)
            call ref_polar(1.0_dp, 2*acos(-1.0_dp)*(k + 1)/256, q)
            perimeter = perimeter + norm2(q - p)
        end do
        np = max(2*modes + 1, ceiling(nt*2*acos(-1.0_dp)*c(1)/(perimeter*period)))
    end function

    subroutine nystrom_wall(nt, np, x)
        ! The Fourier wall on the grid of one period; theta is the polar
        ! angle of the reference ring (box_map keeps it on the wall).
        integer, intent(in) :: nt, np
        real(dp), allocatable, intent(out) :: x(:, :)
        real(dp) :: rz(2), phi
        integer :: i, j
        allocate (x(3, nt*np))
        do j = 1, np
            phi = 2*acos(-1.0_dp)*(j - 1)/(np*period)
            do i = 1, nt
                rz = wall_point(2*acos(-1.0_dp)*(i - 1)/nt, phi, .false.)
                x(:, i + (j - 1)*nt) = [rz(1)*cos(phi), rz(1)*sin(phi), rz(2)]
            end do
        end do
    end subroutine

    subroutine report_state(f, k)
        ! Every converged state of the source continuation is an equilibrium
        ! of its own <beta>, so a ladder of them comes from one run.
        real(dp), intent(in) :: f
        integer, intent(in) :: k
        character(len=600) :: name
        call moments(field, total, map, nphi, pmax, pmean, b2mean, volume)
        write (*, '(a,f7.4,a,es11.3,a,es11.3,a,es11.3,a,es11.3)') 'state source fraction ', f, &
            ' p_max (Pa)= ', pmax, ' <p>= ', pmean, ' <beta>= ', 2*coil_mu0*pmean/b2mean, &
            ' volume (m^3)= ', volume
        if (len_trim(section_file) > 0) then
            write (name, '(a,a,i0)') trim(section_file), '.state', k
            call section(total, field, map, trim(name))
        end if
        if (trace_states .and. trace_lines > 0) then
            write (name, '(a,a,i0)') trim(trace_file), '.state', k
            call poincare(total, field, map, period, trace_lines, trace_periods, trace_u0, &
                trace_u1, trim(name), distance)
        end if
    end subroutine

    subroutine moments(field, total, map, nphi, pmax, pmean, b2mean, volume)
        ! Physical-volume means of p and |B|^2 and the largest p at the
        ! quadrature points of nphi planes of one period.
        type(free_b_field_t), intent(in) :: field
        type(nn_split_field_t), intent(in) :: total
        type(nn_map_t), intent(in) :: map
        integer, intent(in) :: nphi
        real(dp), intent(out) :: pmax, pmean, b2mean, volume
        real(dp) :: xq(2), wq, val(field%fs%nl0), grad(2, field%fs%nl0), pos(3)
        real(dp) :: p1(3, 3), p2(3, 3), jw, ph, p, values(EQ_VALUES, 1), pts(3, 1), bref(3)
        ! Per-triangle sums (p_max, p, |B|^2, volume), added in triangle
        ! order, so the result does not depend on the number of threads.
        real(dp), allocatable :: part(:, :)
        integer :: t, q, j, st, sts(1)
        allocate (part(4, field%fs%mm%topology%n_triangles))
        part = 0
        !$omp parallel do default(shared) schedule(dynamic, 4) &
        !$omp private(t, q, j, st, sts, xq, wq, val, grad, pos, p1, p2, jw, ph, p, &
        !$omp values, pts, bref)
        do t = 1, field%fs%mm%topology%n_triangles
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, xq, wq, val, grad, st)
                if (st /= 0) error stop 'quadrature point of a degenerate triangle'
                do j = 1, nphi
                    ph = 2*acos(-1.0_dp)*(j - 1)/(nphi*field%period)
                    call nn_map_point(map, field%fs%sp(0)%dof(:, t), val, grad, xq, &
                        ph, pos, p1, p2, jw, st)
                    if (st /= 0) error stop 'degenerate map at a quadrature point'
                    p = nn_fourier_value(field%p, field%fs%n0, &
                        field%fs%sp(0)%dof(:, t), val, field%period*ph)
                    pts(:, 1) = [xq, ph]
                    call total%sample(pts, values, sts)
                    bref = [values(EQ_BR, 1), values(EQ_BPHI, 1), values(EQ_BZ, 1)]
                    part(1, t) = max(part(1, t), p)
                    part(2, t) = part(2, t) + wq*jw*p/nphi
                    part(3, t) = part(3, t) + wq*jw*sum(matmul(p2, bref)**2)/nphi
                    part(4, t) = part(4, t) + wq*jw/nphi
                end do
            end do
        end do
        !$omp end parallel do
        pmax = 0; pmean = 0; b2mean = 0; volume = 0
        do t = 1, size(part, 2)
            pmax = max(pmax, part(1, t))
            pmean = pmean + part(2, t)
            b2mean = b2mean + part(3, t)
            volume = volume + part(4, t)
        end do
        pmean = pmean/volume; b2mean = b2mean/volume
        volume = 2*acos(-1.0_dp)*volume
    end subroutine
end program coil_box_equilibrium
