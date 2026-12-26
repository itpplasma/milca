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
    !! Usage: coil_box_equilibrium input.nml   (namelists /box/, /plasma/ and optionally /growth/)
    !! For the error band the program starts itself with a second argument, the level of coarsening.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use coil_box_geometry
    use milca_nonnested_gradient, only: nn_gradient_t, nn_gradient
    use milca_local_ballooning, only: ballooning_t, field_line_ballooning
    use coil_box_setup, only: box_build, poincare, island_chains, section
    use milca_refinement_band, only: settled_ratio, refinement_band, largest_ratio
    use milca_coils_3d, only: coil_mu0, coil_set_b_jacobian
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_fourier_value
    use milca_equilibrium_state, only: EQ_VALUES, EQ_BR, EQ_BZ, EQ_BPHI
    use milca_nonnested_mapped, only: nn_map_t, nn_map_point, nn_map_position, nn_split_field_t
    use milca_nonnested_coupled, only: nc_problem_t, nc_layout_t, nc_report_t, &
        nc_layout, nc_continue, nc_solve, nc_store, nc_background, nc_tabulate
    use milca_nonnested_exterior, only: nn_exterior_t, nn_attach_exterior_mapped, &
        nn_attach_exterior_nystrom
    use fortfem_parametric_bem_high_order, only: bem_pair_options_t, bem_pair_report_t
    use fortfem_meridian_feec_n, only: meridian_qgrad
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_continue, rm_motion_t, rm_pencil
    use fortsparse, only: csc_t
    use milca_shift_invert, only: shift_invert_spectrum
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_flux_chart, only: flux_point_t
    use milca_flux_label, only: flux_label_t, flux_label_build
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_field_t, bootstrap_field_build
    implicit none
    ! Internal procedures are passed as arguments. With static host variables
    ! they need no trampoline.
    save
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
    ! Estimated error of the results from two more solves with 2/3 and 4/9 of nring and ncore and one and two
    ! toroidal harmonics fewer.
    logical :: error_band = .true.
    namelist /box/ error_band, coils_file, wall_file, extcur, period, nring, ncore, nthmax, &
        order, modes, map_modes, nphi, nphi_error, nth_wall, tolerance, trace_lines, &
        trace_periods, trace_u0, trace_u1, trace_file, section_file, max_error, max_trace_distance, &
        island_turns, island_m, island_n, island_bracket, island_reach, max_island_distance
    real(dp) :: chi_perp = 1, chi_ratio = 1.0e4_dp, g_par = 1, g_ratio = 1.0e6_dp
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
    ! The state is read from this file if it exists, else written to it.
    character(len=512) :: state_file = ''
    ! Ideal ballooning limit on the field lines through ballooning_points
    ! points of each ray (R, Z, R, Z, phi in rad), followed for
    ! ballooning_turns toroidal turns to each side.
    real(dp) :: ballooning_ray(5, 8) = 0, ballooning_turns = 6
    integer :: ballooning_points = 0
    ! Nested equilibrium of the same coils (VMEC file). The heat source is source_peak times the
    ! one that holds its pressure without islands. density, in power series of s of
    ! n_e (m^-3), T_e and T_i (eV), adds the bootstrap current of a quasi-symmetric field and no loop
    ! voltage. |B| depends on theta_B - helicity*period*phi_B.
    character(len=512) :: nested_file = ''
    real(dp) :: density(10) = 0, electron_temperature(10) = 0, ion_temperature(10) = 0
    real(dp) :: effective_charge = 1
    integer :: helicity = 0
    namelist /plasma/ axis_rc, axis_zs, source_peak, source_width, chi_perp, &
        chi_ratio, g_par, g_ratio, decades, newton_tolerance, beta_range, &
        source_steps, source_halvings, plasma_current, free_boundary, trace_states, bem_nphi, &
        bem_degree, bem_max_degree, exterior, nystrom_nt, nystrom_np, state_file, &
        ballooning_ray, ballooning_turns, ballooning_points, nested_file, density, &
        electron_temperature, ion_temperature, effective_charge, helicity
    ! Growth rates of the reduced-MHD state with the same sources, islands included, on the mesh of the box: the
    ! modes nearest to growth_shift (1/s) among the harmonics of the box, a conductor on its wall.
    ! kg/m^3, Ohm m, m^2/s; chi_par = chi_ratio*conduction.
    real(dp) :: mass_density = 0, resistivity = 0, conduction = 0, viscosity = 0, growth_shift = 0
    real(dp) :: adiabatic_index = 5.0_dp/3
    integer :: growth_modes = 4
    namelist /growth/ mass_density, resistivity, conduction, viscosity, growth_shift, adiabatic_index, growth_modes
    type(vmec_flux_t), target :: nested
    type(bootstrap_field_t) :: bootstrap
    type(flux_label_t) :: labels
    character(len=256) :: reason
    type(nn_exterior_t) :: exterior_map
    type(bem_pair_options_t) :: bem_options
    type(bem_pair_report_t) :: bem_report
    type(free_b_field_t), target :: field
    type(nn_map_t), target :: map
    type(nc_problem_t) :: problem
    type(nc_layout_t) :: lay
    type(nc_report_t) :: report, report_last
    type(nn_split_field_t) :: total
    type(nn_gradient_t), pointer :: response => null()
    real(dp), allocatable :: x(:), x_last(:), x_prev(:), wall_grid(:, :)
    real(dp) :: pmax, pmean, b2mean, volume, peak, distance
    real(dp) :: fraction, increment, trial, f_prev
    logical :: have_prev
    integer :: unit, st, c0, c1, rate, halvings, steps_done
    integer :: level = 0
    real(dp) :: chains(3, 8) = huge(1.0_dp)

    call get_command_argument(1, arg)
    open (newunit=unit, file=trim(arg), status='old', action='read')
    read (unit, nml=box)
    read (unit, nml=plasma)
    rewind (unit)
    read (unit, nml=growth, iostat=st, iomsg=reason)
    if (st > 0) error stop 'invalid namelist /growth/'
    close (unit)
    call get_command_argument(2, arg)
    if (len_trim(arg) > 0) read (arg, *) level
    call get_command_argument(1, arg)
    if (level > 0) call coarsen()
    if (modes < 2) error_band = .false.
    if (level > 0) error_band = .false.
    if (mass_density > 0 .and. .not. (resistivity > 0 .and. conduction > 0)) &
        error stop 'mass_density needs resistivity and conduction'
    if (nphi == 0) nphi = 4*modes + 4
    call system_clock(c0, rate)
    call box_build(trim(coils_file), trim(wall_file), extcur, period, nring, ncore, &
        nthmax, order, modes, map_modes, nphi, field, map, split=.true., nth_wall=nth_wall)
    if (error_band) call solve_coarser()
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
    if (len_trim(nested_file) > 0) then
        call vmec_flux_read(trim(nested_file), 1.0_dp, nested, st, reason)
        if (st /= 0) error stop 'nested_file'
        call flux_label_build(nested, period, labels)
        problem%source_3d => null()
        problem%source_flux => nested_heat_flux
    end if
    if (density(1) > 0) then
        if (len_trim(nested_file) == 0) error stop 'the bootstrap current needs nested_file'
        if (plasma_current /= 0) error stop 'plasma_current with a bootstrap current'
        call bootstrap_field_build(nested, period, nested%b0, bootstrap_plasma_t(density, &
            electron_temperature, ion_temperature, effective_charge, helicity), bootstrap, st)
        if (st == 0) call nc_tabulate(field, problem, bootstrap_vector_at, problem%bootstrap, st)
        if (st /= 0) error stop 'bootstrap current'
        problem%closure%drive = 'V'
    end if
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
    solve: block
    if (state_loaded()) exit solve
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
    if (len_trim(state_file) > 0) call save_state()
    end block solve
    call moments(field, total, map, nphi, pmax, pmean, b2mean, volume)
    call system_clock(c1)
    write (*, '(a,es11.3,a,es11.3,a,es11.3,a,es11.3,a,es11.3,a,f9.1)') &
        'p_max (Pa)= ', pmax, ' <p>= ', pmean, ' <beta>= ', &
        2*coil_mu0*pmean/b2mean, ' volume (m^3)= ', volume, ' V= ', report%voltage, &
        ' s= ', real(c1 - c0, dp)/rate
    if (allocated(exterior_map%current_row)) write (*, '(a,es11.3)') 'net toroidal current (A)= ', &
        dot_product(exterior_map%current_row, x(lay%ia + exterior_map%magnetic_dofs))/coil_mu0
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
    if (ballooning_points > 0) call ballooning()
    if (mass_density > 0) call growth_rates()
    if (any(island_turns > 0)) then
        call island_chains(total, field, map, period, island_turns, island_m, island_n, &
            island_bracket, island_reach, distance, chains)
        write (*, '(a,es11.3)') 'largest box / Biot-Savart periodic-point distance (m)= ', &
            distance
        if (distance > max_island_distance) error stop 'island distance'
    end if
    if (level > 0) call write_results()
    if (error_band) call report_band()
contains
    subroutine coarsen()
        ! Only the numbers of the band are wanted, without their gates
        nring = max(2, nint(nring*(2.0_dp/3)**level)); ncore = max(4, nint(ncore*(2.0_dp/3)**level))
        modes = modes - level
        if (nphi > 0) nphi = max(2*modes + 2, nphi - 4*level)
        trace_lines = 0; ballooning_points = 0; mass_density = 0; state_file = ''; section_file = ''
        max_island_distance = huge(1.0_dp); beta_range = [-huge(1.0_dp), huge(1.0_dp)]
    end subroutine coarsen

    subroutine solve_coarser()
        ! In processes of their own, before the large solve takes the memory
        character(len=1024) :: program
        real(dp) :: share
        integer :: k, code, u, ios
        ! All three solves would miss the same harmonics, and their small changes would mean nothing.
        share = unresolved_share()
        if (share > 0.1_dp) then
            write (*, '(a,i0,a,f5.1,a)') 'error band: none, the toroidal harmonics above ', modes, ' hold ', &
                100*share, ' % of the non-axisymmetric coil field'
            error_band = .false.
            return
        end if
        call get_command_argument(0, program)
        do k = 1, 2
            open (newunit=u, file=coarse_name(k, '.txt'), status='old', iostat=ios)
            if (ios == 0) close (u, status='delete')
            call execute_command_line('"'//trim(program)//'" "'//trim(arg)//'" '//achar(48 + k)//' > "'// &
                coarse_name(k, '.log')//'" 2>&1', exitstat=code)
            if (code /= 0) write (*, '(2a)') 'error band: a coarser solve failed, see ', coarse_name(k, '.log')
        end do
    end subroutine solve_coarser

    function coarse_name(k, ending) result(name)
        integer, intent(in) :: k
        character(*), intent(in) :: ending
        character(:), allocatable :: name
        name = trim(arg)//'.coarse'//achar(48 + k)//ending
    end function coarse_name

    function results() result(v)
        real(dp) :: v(28)
        v = [pmax, pmean, 2*coil_mu0*pmean/b2mean, report%voltage, chains]
    end function results

    subroutine write_results()
        integer :: u
        open (newunit=u, file=coarse_name(level, '.txt'), status='replace', action='write')
        write (u, *) results()
        close (u)
    end subroutine write_results

    subroutine report_band()
        real(dp) :: v(28, 0:2)
        integer :: u, ios, k
        v(:, 0) = results()
        do k = 1, 2
            open (newunit=u, file=coarse_name(k, '.txt'), status='old', action='read', iostat=ios)
            if (ios /= 0) return
            read (u, *) v(:, k)
            close (u)
        end do
        associate (size => max(abs(v(:4, 0)), tiny(1.0_dp)))
            call print_band('p_max (Pa), <p>, <beta>', v(:3, :), size(:3))
            ! At zero net current V is the small remainder of large currents and settles far later
            call print_band('V', v(4:4, :), size(4:4))
        end associate
        do k = 1, 8
            if (island_turns(k) > 0) call print_band('chain '//achar(48 + k)//' R, Z, width (m)', &
                v(3*k + 2:3*k + 4, :), [1.0_dp, 1.0_dp, 1.0_dp])
        end do
    end subroutine report_band

    real(dp) function unresolved_share() result(share)
        ! Amplitude of the coil field beyond the resolved toroidal harmonics over that of all but n = 0, half way
        ! between the centre and the wall
        integer, parameter :: planes = 64, angles = 8
        real(dp) :: b(3, planes), x(2), part(2, planes/2 - 1)
        integer :: i, j, n
        part = 0
        do i = 1, angles
            call ref_polar(0.5_dp, 2*acos(-1.0_dp)*i/angles, x)
            do j = 1, planes
                call box_field_cyl([x, 2*acos(-1.0_dp)*j/(planes*period)], b(:, j))
            end do
            do n = 1, planes/2 - 1
                part(1, n) = part(1, n) + sum(matmul(b, [(cos(2*acos(-1.0_dp)*n*j/planes), j=1, planes)])**2)
                part(2, n) = part(2, n) + sum(matmul(b, [(sin(2*acos(-1.0_dp)*n*j/planes), j=1, planes)])**2)
            end do
        end do
        share = 0
        if (sum(part) > 0) share = sqrt(sum(part(:, modes + 1:))/sum(part))
    end function unresolved_share

    subroutine print_band(names, v, scale)
        ! v: numbers of the finest state and of both coarser ones
        character(*), intent(in) :: names
        real(dp), intent(in) :: v(:, 0:), scale(:)
        real(dp) :: first(size(v, 1)), second(size(v, 1)), ratio
        logical :: seen(size(v, 1))
        character(len=12) :: field(size(v, 1))
        integer :: k
        ! a chain or its width can be missing at a coarse resolution
        seen = all(v < huge(1.0_dp), dim=2)
        first = merge(v(:, 1) - v(:, 2), 0.0_dp, seen); second = merge(v(:, 0) - v(:, 1), 0.0_dp, seen)
        ratio = settled_ratio(norm2(first/scale), norm2(second/scale))
        if (.not. any(seen)) then
            write (*, '(3a)') 'error band of ', names, ': none, not found at every resolution'
            return
        end if
        if (ratio > largest_ratio) then
            write (*, '(3a,f6.2)') 'error band of ', names, ': none, the changes do not shrink, ratio', ratio
            return
        end if
        do k = 1, size(field)
            field(k) = '     unknown'
            if (seen(k)) write (field(k), '(es12.3)') refinement_band(first(k), second(k), ratio)
        end do
        write (*, '(3a,*(a))') 'error band of ', names, ':', field
    end subroutine print_band
    subroutine bootstrap_vector_at(x, v)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: v(3)
        v = bootstrap%at(x)
    end subroutine

    subroutine nested_heat_flux(x, v)
        ! chi_perp grad p of the nested state. Its field has b.grad p = 0, so p is a solution for every chi_ratio.
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: v(3)
        v = source_peak*chi_perp*nested%b0**2/coil_mu0*labels%pressure_gradient(x)
    end subroutine

    subroutine growth_rates()
        ! mu0 = 1: pressure mu0 p, density mu0 rho, magnetic diffusivity eta/mu0.
        type(nc_problem_t) :: reduced
        type(nc_report_t) :: steady
        type(rm_layout_t) :: rlay
        type(rm_motion_t) :: motion
        type(csc_t) :: shifted, mass
        logical, allocatable :: massless(:)
        real(dp), allocatable :: y(:), residuals(:)
        complex(dp), allocatable :: values(:), vectors(:, :)
        real(dp) :: weight(0:modes)
        integer :: j, n, k
        ! Without the exterior field and the loop voltage of the full model.
        reduced%closure%drive = 'V'; reduced%nphi = nphi; reduced%map => map
        reduced%source_3d => problem%source_3d; reduced%source_flux => problem%source_flux
        reduced%background = problem%background
        source_peak = coil_mu0*source_peak
        reduced%chi_perp = chi_perp; reduced%chi_par = chi_ratio*chi_perp
        reduced%g_par = coil_mu0/resistivity; reduced%g_perp = reduced%g_par/g_ratio
        if (allocated(problem%bootstrap)) reduced%bootstrap = coil_mu0*problem%bootstrap
        rlay = rm_layout(field)
        allocate (y(rlay%n), source=0.0_dp)
        call rm_continue(field, reduced, y, steady, st, tol=newton_tolerance, decades=decades)
        source_peak = source_peak/coil_mu0
        write (*, '(a,i0,a,i0,2a)') 'reduced state: status ', st, ' Newton steps ', steady%total_steps, &
            ' ', trim(steady%message)
        if (st /= 0) error stop 'reduced state'
        write (*, '(a,es11.3)') 'reduced state: largest mean pressure over phi (Pa) ', &
            maxval(y(rlay%ip + 1:rlay%ip + rlay%n0))/coil_mu0
        ! The steady state depends on the ratio of the conductivities only, its growth rates on both.
        ! The current g_perp E of the steady model would brake the plasma at the rate B^2 g_perp/rho.
        reduced%g_perp = 1e-12_dp*reduced%g_perp
        reduced%chi_perp = conduction; reduced%chi_par = chi_ratio*conduction
        motion%density = coil_mu0*mass_density; motion%gamma = adiabatic_index; motion%shift = growth_shift
        ! The vorticity is a field of its own only for its viscosity. That of the weak steady flow is left out.
        motion%viscosity = viscosity; motion%vorticity = viscosity > 0
        rlay = rm_layout(field, motion)
        y = [y, (0.0_dp, j=size(y) + 1, rlay%n)]
        call rm_pencil(field, reduced, y, motion, shifted, mass, massless, st)
        if (st /= 0) error stop 'matrices of the growth rates'
        allocate (values(growth_modes), residuals(growth_modes), vectors(rlay%n, growth_modes))
        call shift_invert_spectrum(shifted, mass, massless, motion%shift, values, vectors, residuals, st)
        if (st /= 0) error stop 'growth rates'
        write (*, '(a)') 'growth: rate (1/s), frequency (rad/s), residual, R, Z (m) and phi of the largest Phi,'// &
            ' share of Phi in the harmonics'
        do j = 1, growth_modes
            weight = 0
            do n = 0, 2*rlay%modes
                k = rlay%iphi + n*rlay%n0
                weight((n + 1)/2) = weight((n + 1)/2) + sum(abs(vectors(k + 1:k + rlay%n0, j))**2)
            end do
            write (*, '(a,2es14.6,es9.1,3f8.3,*(f7.4))') 'growth ', values(j), residuals(j), &
                largest(vectors(rlay%iphi + 1:rlay%iphi + rlay%nv, j)), weight/sum(weight)
        end do
    end subroutine

    function largest(mode) result(place)
        ! Vertex (R, Z) and angle phi of the largest |mode|
        complex(dp), intent(in) :: mode(:)
        real(dp) :: place(3), phi, best, x(2)
        complex(dp) :: here
        integer :: t, i, k, n, n0, dof, vertex
        n0 = field%fs%n0; best = -1; vertex = 1; place = 0
        do t = 1, size(field%fs%mm%topology%triangles, 2)
            do i = 1, 3
                dof = field%fs%sp(0)%dof(i, t)
                do k = 0, nphi - 1
                    phi = 2*acos(-1.0_dp)*k/nphi
                    here = mode(dof)
                    do n = 1, modes
                        here = here + cos(n*phi)*mode((2*n - 1)*n0 + dof) + sin(n*phi)*mode(2*n*n0 + dof)
                    end do
                    if (abs(here) <= best) cycle
                    best = abs(here); place(3) = phi/period
                    vertex = field%fs%mm%topology%triangles(i, t)
                end do
            end do
        end do
        ! The map starts off the edges of the mesh.
        x = field%centre + (1 - 1e-6_dp)*(field%fs%mm%topology%vertices(:, vertex) - field%centre)
        call nn_map_position(field, map, x, place(3), place(:2), st)
        if (st /= 0) error stop 'position of a mode'
    end function

    logical function state_loaded() result(loaded)
        integer :: u, n
        loaded = .false.
        if (len_trim(state_file) == 0) return
        inquire (file=trim(state_file), exist=loaded)
        if (.not. loaded) return
        open (newunit=u, file=trim(state_file), access='stream', form='unformatted', status='old')
        read (u) n
        if (n /= size(x)) error stop 'state_file belongs to another discretisation'
        read (u) x, report%voltage
        close (u)
        call nc_store(field, x, st)
        if (st /= 0) error stop 'store of the state read'
    end function

    subroutine save_state()
        integer :: u
        open (newunit=u, file=trim(state_file), access='stream', form='unformatted', &
            status='replace')
        write (u) size(x), x, report%voltage
        close (u)
    end subroutine

    subroutine ballooning()
        ! gamma^2 mu0 rho in T^2/m^2 at the wave vector B x grad p of the
        ! start point, on lines of the given and of twice the length. The
        ! second form of the drive differs by the defect of force balance.
        type(nn_gradient_t), target :: jets
        type(ballooning_t) :: short, long
        real(dp) :: start(3), b(3), db(3, 3), p, gp(3), wave(3), s, half, c
        real(dp), allocatable :: row(:, :)
        integer :: ray, i, k, bad, nray
        call nn_gradient(field, jets, bad, map)
        if (bad /= 0) error stop 'derivatives of the state'
        response => jets
        nray = count(ballooning_ray(1, :) > 0)
        allocate (row(8, nray*ballooning_points))
        !$omp parallel do schedule(dynamic) default(shared) &
        !$omp private(ray, i, s, start, b, db, p, gp, wave, half, short, long, bad, c)
        do k = 1, size(row, 2)
            ray = (k - 1)/ballooning_points + 1
            i = k - (ray - 1)*ballooning_points
            s = real(i - 1, dp)/max(1, ballooning_points - 1)
            start(:2) = (1 - s)*ballooning_ray(1:2, ray) + s*ballooning_ray(3:4, ray)
            row(:2, k) = start(:2); row(3:, k) = -huge(1.0_dp)
            c = start(1)
            start = [c*cos(ballooning_ray(5, ray)), c*sin(ballooning_ray(5, ray)), start(2)]
            call line_field(start, b, db)
            call jets%pressure(start, p, gp)
            gp = coil_mu0*(gp - b*dot_product(b, gp)/dot_product(b, b))
            wave = [b(2)*gp(3) - b(3)*gp(2), b(3)*gp(1) - b(1)*gp(3), b(1)*gp(2) - b(2)*gp(1)]
            wave = wave/norm2(wave)
            row(3:4, k) = [p, norm2(gp)/coil_mu0]
            half = ballooning_turns*2*acos(-1.0_dp)*c/norm2(b)
            call field_line_ballooning(line_field, start, gp, wave, half, &
                nint(100*ballooning_turns)*2, short, bad)
            if (bad /= 0) cycle
            row(5, k) = short%gamma2
            call field_line_ballooning(line_field, start, gp, wave, 2*half, &
                nint(100*ballooning_turns)*4, long, bad)
            if (bad == 0) row(6:8, k) = [long%gamma2, long%balance, long%error]
        end do
        !$omp end parallel do
        write (*, '(a)') 'ballooning: ray, R, Z, p, |grad p|, gamma^2 mu0 rho at the length, '// &
            'at twice the length, second form, error'
        do k = 1, size(row, 2)
            write (*, '(a,i3,2f10.5,6es13.4)') 'ballooning ', (k - 1)/ballooning_points + 1, row(:, k)
        end do
    end subroutine

    subroutine line_field(x, b, db)
        ! Coils in closed form plus the plasma field of the solve.
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), db(3, 3)
        real(dp) :: bc(3), dbc(3, 3)
        call response%cartesian(x, b, db)
        call coil_set_b_jacobian(coils, weights, x, bc, dbc)
        b = b + bc; db = db + dbc
    end subroutine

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
