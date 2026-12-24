program nested_equilibrium
    ! Nested 3D equilibrium from a boundary, the toroidal flux and the
    ! profiles iota(s), p(s) in the normalized toroidal flux s, solved by the
    ! native map Newton (docs/nested-equilibrium-input.md). With free_boundary
    ! the boundary is the initial guess and the plasma sits in the vacuum field
    ! of coil groups tabulated in an mgrid file, scaled by extcur
    ! (milca_ideal_free_boundary). Writes the solved state's global quantities
    ! for cross-code comparison.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_ideal_seed_3d, only: toroidal_profile_t, toroidal_seed_t, &
        ideal_seed_3d_init, ideal_seed_disk_mesh, hermite_profile_evaluate, &
        ideal_seed_3d_angle_density
    use milca_ideal_map_leaves, only: ideal_point_gradient_jets, &
        ideal_point_field_gradient_jets
    use milca_ideal_map, only: ideal_map_t, ideal_map_solve, ideal_map_solve_report_t, &
        ideal_map_energy, ideal_map_reduce, ideal_map_prolong, ideal_map_prolong_correction, &
        ideal_map_freeze, ideal_map_sensitivity, IDEAL_MAP_OK
    use milca_map_3d_equilibrium, only: map_3d_coordinates, map_3d_sample
    use milca_map_3d_force, only: map_3d_force, map_3d_force_field
    use milca_flux_map_force, only: flux_map_force_t, flux_map_force_print
    use milca_equilibrium_state, only: EQ_VALUES, EQ_BR, EQ_BZ, EQ_BPHI
    use milca_grad_shafranov, only: gs_state_t
    use milca_curved_triangle, only: triangle_locate
    use milca_result_io, only: run_t, result_file_t
    use milca_spline_fourier_wout, only: sf_write_wout
    use fortnum_quadrature, only: gauss_legendre
    use milca_map_3d_loop, only: map_3d_loop_t, map_3d_loop_setup, map_3d_loop_integral
    use fortnum_polynomial, only: lagrange_weights, lagrange_deriv_weights
    use milca_ideal_seed_3d_leaves, only: seed_hermite_profile_jvp
    use milca_equilibrium_chart, only: ideal_chart_t, cylindrical_chart_t, curve_chart_t
    use milca_spline_fourier_map, only: sf_map_enclosed_current
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_surfaces, bootstrap_parallel, bootstrap_enclosed
    use milca_spline_fourier_map, only: sf_relaxed_status
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_initial, sf_map_solve, sf_map_report_t, sf_map_point, &
        sf_map_solve_stationary, sf_map_energy, sf_map_eliminate_lambda, &
        sf_map_integrals, sf_map_centroid_axis, sf_map_fold_check, SF_OK, SF_FOLDED, SF_R, SF_Z, &
        SF_NOT_CONVERGED, SF_NO_MINIMUM
    use milca_flux_surface_boundary, only: flux_surface_boundary, flux_surface_report_t, &
        flux_surface_toroidal_flux, flux_surface_resample, FS_OK
    use milca_spline_fourier_trust, only: sf_trust_solve, sf_slice_boundary, sf_trust_tangent
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t, TR_CONVERGED
    use milca_spline_fourier_free_boundary, only: sf_direct_field_t, sf_direct_field_read, &
        sf_direct_field_flip, sf_vacuum_t, sf_vacuum_init, sf_mgrid_field_t, sf_vacuum_export, &
        sf_vacuum_circulation, sf_external_field_t, sf_mgrid_field_set_currents
    use milca_spline_fourier_start, only: sf_map_harmonic_start, sf_map_prolong
    use milca_makegrid_circuits, only: makegrid_circuits_read
    use milca_spline_fourier_flux_map, only: sfu_map_t, sfu_report_t, sfu_init, sfu_start, &
        sfu_solve, sfu_point, sfu_surface_point, sfu_energy, sfu_solve_free, sfu_circulation, &
        SFU_OK, SFU_NOT_CONVERGED
    use milca_deck_chart, only: deck_axis_chart, deck_boundary_to_chart
    use milca_ideal_free_boundary, only: step_cap_fraction, fb_prof_seconds, fb_prof_calls, ideal_fb_t, ideal_fb_init, &
        ideal_fb_solve, &
        ideal_fb_report_t, ideal_fb_drive_traces, ideal_fb_set_traces, &
        ideal_fb_gradient, ideal_fb_sensitivity, IDEAL_FB_OK, IDEAL_FB_FOLDED, &
        ideal_fb_init_bem, ideal_fb_bem_settle, ideal_fb_fix_vertical, &
        ideal_fb_init_nystrom, ideal_fb_nystrom_settle, ideal_fb_set_coil_split, ideal_fb_enable_angle, &
        ideal_fb_solve_shell_map, ideal_fb_solve_vacuum, ideal_fb_solve_multipliers, &
        ideal_fb_hessian, ideal_fb_step
    use milca_ideal_fb_bem, only: fb_coil_flux_t
    use milca_ideal_fb_circuits, only: ideal_fb_circuits_t, ideal_fb_circuits_build
    use milca_ideal_fb_mgrid, only: mgrid_basis_t, mgrid_basis_init, mgrid_current_nodes
    use milca_ideal_fb_nested, only: fb_nested_geometry, fb_nested_mesh, &
        fb_nested_seed, fb_nested_transfer, fb_nested_settle, filament_basis_t, &
        fb_nested_plasma_mesh, fb_nested_coil_flux
    use milca_mgrid_file, only: mgrid_t, mgrid_read
    use fortfem_gs_single_layer_shape_2d, only: sl_near_order => near_order, &
        sl_far_order => far_order, sl_radial_n => radial_n
    implicit none
    ! Static program variables: the internal procedures passed as arguments
    ! then need no trampoline to reach them.
    save
    ! namelist storage: the toroidal modes a boundary and map need follow
    ! from the spectrum and fourier_tolerance, memory grows like map_ntor^2
    integer, parameter :: mmax = 64, nmax = 256, kmax = 32, knot_max = 1024
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    integer :: nfp, mpol, ntor, boundary_nodes, degree, max_iterations, angle_mpol
    integer :: unit, ios, status, solve_status, step, steps, nodes, order, n
    integer :: ladder_nodes(8), ladder_degree(8)
    integer :: map_ntor, ntor_level
    ! iota of the current matching: polynomial through iota_nodes
    ! Chebyshev-Gauss surfaces, stored as a Hermite profile on store_knots
    integer :: iota_nodes, iota_level
    integer, parameter :: store_knots = 129, iota_nodes_max = 32
    integer, parameter :: mesh_nodes(7) = [16, 24, 32, 48, 64, 96, 128]
    logical :: automatic_mpol, automatic_ntor, automatic_mesh, automatic_iota
    logical :: mesh_confirmed, modes_confirmed, iota_confirmed, converged
    logical :: iota_vanishes = .false.
    ! the solved map of the level folds at the volume-integral points
    logical :: level_folded = .false.
    real(dp) :: fourier_tolerance, fourier_error, mesh_tolerance, mesh_error
    real(dp) :: iota_tolerance, iota_error
    ! damping of the near-null slides along B (ideal_map_t%parallel_damping)
    real(dp) :: parallel_damping
    real(dp) :: observed(4), previous_observed(4)
    real(dp), allocatable :: boundary_input(:, :, :)
    ! free boundary: seeds from the solved boundary (axisymmetric decks)
    integer, parameter :: max_reseeds = 10, reseed_modes = 16, coarse_nodes = 16
    real(dp), parameter :: reseed_tolerance = 1e-5_dp
    integer :: reseed_step
    real(dp) :: reseed_move, reseed_change, reseed_seen(4), reseed_last(4)
    ! the free-boundary residual target of a level: loose for the seeds of the
    ! reseed loop, whose boundaries only start the next seed
    real(dp) :: level_tolerance = 0
    real(dp), parameter :: seed_tolerance = 1e-5_dp
    type(ideal_map_t) :: previous_map
    real(dp), allocatable :: previous_seed(:, :, :)
    real(dp) :: phiedge, tolerance
    real(dp) :: rbc(-nmax:nmax, 0:mmax), rbs(-nmax:nmax, 0:mmax)
    real(dp) :: zbc(-nmax:nmax, 0:mmax), zbs(-nmax:nmax, 0:mmax)
    real(dp) :: iota(0:kmax), pressure(0:kmax), current(0:kmax)
    character(16) :: iota_type, pressure_type, current_type
    integer :: n_knots
    real(dp) :: profile_knots(knot_max), iota_values(knot_max), iota_slopes(knot_max)
    real(dp) :: pressure_values(knot_max), pressure_slopes(knot_max)
    real(dp) :: current_values(knot_max), current_slopes(knot_max)
    logical :: prescribe_current, stationary
    integer :: max_current_iterations
    real(dp) :: current_tolerance, current_error, solve_tolerance
    integer :: current_iterations
    ! bootstrap: the current of the formula for quasi-symmetry adds to current(k), and
    ! the kinetic profiles, coefficients of s^k in m^-3 and eV, give the pressure
    logical :: bootstrap
    real(dp) :: density(0:kmax), electron_temperature(0:kmax), ion_temperature(0:kmax)
    real(dp) :: effective_charge, bootstrap_change
    integer :: helicity, bootstrap_iterations
    type(bootstrap_plasma_t) :: plasma
    real(dp), allocatable :: bootstrap_knots(:), bootstrap_values(:), bootstrap_slopes(:)
    real(dp), allocatable :: boundary(:, :, :), seed_x(:, :, :), coarse_seed(:, :, :)
    real(dp) :: residual, reference, volume, area, magnetic, kinetic, raxis
    real(dp) :: iota_axis, iota_edge, p_axis, unused, ctor
    type(run_t) :: run
    type(result_file_t) :: result
    type(gs_state_t) :: mesh
    type(ideal_map_t) :: map, coarse
    type(toroidal_seed_t) :: seed
    type(toroidal_profile_t) :: profile
    type(ideal_map_solve_report_t) :: report
    integer :: newton_total = 0 ! Newton steps of all fixed-boundary solves
    character(256) :: message
    ! Free boundary: coil groups of mgrid_file scaled by extcur, mgrid
    ! interpolation degree in (R, Z), and the clearance of the coupling
    ! surface Gamma_c around the guess in units of the minor radius.
    integer, parameter :: extcur_max = 512
    logical :: free_boundary
    ! the free-boundary solver is active (off for the fixed-boundary interior
    ! of the seed, which matches the current on the guess)
    logical :: fb_solving = .false.
    character(512) :: mgrid_file, wout_file
    ! external_sources: the external field from point sources and a z-axis
    ! wire evaluated directly (sf_direct_field_read) instead of mgrid_file
    character(512) :: external_sources
    ! coils_file: a MAKEGRID coils file evaluated by Biot-Savart instead of
    ! mgrid_file, coil group k at extcur(k) times its current column
    character(512) :: coils_file
    real(dp) :: extcur(extcur_max), coupling_margin, margin_used
    integer :: mgrid_degree
    ! spline_fourier free boundary: exterior sources on the boundary with its
    ! m > 0 coefficients scaled by vacuum_alpha, vacuum_sources (theta, phi
    ! per period; 0: from the source spacing (1 - vacuum_alpha) a)
    real(dp) :: vacuum_alpha
    integer :: vacuum_sources(2)
    ! > 0: the sources are refined by 3/2 per direction until the relative
    ! Neumann misfit on the start boundary is at most vacuum_tolerance
    real(dp) :: vacuum_tolerance
    ! Newton steps per recomputation of the exterior stiffness
    integer :: vacuum_stiffness_every
    ! > 0: the free boundary is solved at map_mpol - 4, - 8, ... down to
    ! free_mpol_start first, and each level starts from the one below
    integer :: free_mpol_start
    ! the plasma current of the free boundary as a Newton unknown
    logical :: free_bordered
    ! 'trust': each free-boundary solve is one trust-region Newton (fortopt)
    ! on the energy W - W_v at fixed coil currents and circulation; 'newton':
    ! the Levenberg Newton with relaxation cycles.
    character(len=8) :: free_solver
    ! prescribe_current with spline_fourier and free_solver = 'trust':
    ! 'legendre' eliminates iota with lambda (Legendre transform W_I), so the
    ! fixed and the free boundary are each one trust-region solve, without the
    ! iota loop and the circulation passes; 'iota_loop' matches the current
    ! by the iota loop, which free_solver = 'newton' always runs
    character(len=16) :: current_method
    ! with free_solver = 'trust': 'frozen' (default) freezes the gauge of each
    ! minimisation's start boundary, 'slice' fixes the boundary angle on the
    ! gauge slice of least spectral width (Riemannian trust region), which
    ! widens the boundary spectrum of elongated sections
    character(len=8) :: free_angle
    ! exterior field of the force: 'sources' (point sources) or 'nystrom'
    ! (boundary integral equation on a uniform grid of the boundary,
    ! vacuum_nystrom_grid = theta, phi per period; 0: default)
    character(16) :: vacuum_method
    ! spline_fourier free boundary closed by pressure balance ('pressure') or, for
    ! a vacuum field, by B.n = 0 of the coil field at the toroidal flux phiedge
    ! ('flux_surface', milca_flux_surface_boundary)
    character(16) :: free_closure
    ! start of the energy trust region (free_closure = 'pressure', free_solver
    ! = 'trust'): 'flux_surface', the vacuum flux surface with the interior in
    ! equilibrium there, or 'deck', the deck's boundary
    character(16) :: free_start
    ! free_solver = 'trust' at finite pressure from the vacuum flux surface
    ! (free_start = 'flux_surface'): the minimum at zero pressure first, then
    ! the pressure scale from 0 to 1 by the exact tangent predictor and the
    ! trust region as corrector (free_pressure_continuation); .false.: one
    ! solve at the full pressure
    logical :: free_continuation
    ! poloidal and toroidal displacement modes of the flux_surface closure (0: from the map)
    integer :: flux_surface_modes(2)
    integer :: vacuum_nystrom_grid(2)
    type(ideal_fb_t) :: fb
    type(ideal_fb_report_t) :: fb_report
    type(mgrid_basis_t) :: coil_basis
    type(filament_basis_t) :: filament
    type(ideal_fb_circuits_t) :: circuits
    type(cylindrical_chart_t) :: cylinder
    ! Chart of the map: 'cylindrical' (R, Z, phi) or 'deck', the curve chart
    ! along the boundary's m = 0 curve (milca_deck_chart), whose sections
    ! stay centred on a helical boundary.
    character(16) :: chart
    type(curve_chart_t) :: deck_frame
    class(ideal_chart_t), allocatable :: map_chart
    ! poloidal modes of the boundary in the deck chart's geometric angle
    integer, parameter :: deck_mpol = 32
    real(dp), allocatable :: filament_drive(:, :), filament_load(:, :)
    real(dp) :: fb_centre(2), fb_axes(2), circulation, coil_closure
    real(dp), allocatable :: fb_curve(:), fit_curve(:)
    ! Vacuum of the free boundary: 'bem' (sheet current on Gamma_p, no vacuum
    ! mesh; axisymmetric decks), 'shell' (shell to Gamma_c), 'nystrom' (boundary
    ! integral equation on Gamma_p, no vacuum mesh, any deck) or 'auto' (bem
    ! for axisymmetric decks, otherwise shell).
    character(8) :: vacuum
    logical :: use_bem = .false., split_coils = .false., use_x2 = .false.
    type(fb_coil_flux_t) :: coil_flux
    real(dp) :: bem_f_vac, bem_f_spread
    ! Discretisation: 'triangle' (the map on a disc mesh) or 'spline_fourier'
    ! (radial B-splines times Fourier modes, docs/spline-fourier-map.md) with
    ! radial_elements, map_mpol poloidal modes, lambda_form 'spline' or
    ! 'harmonic' and angular_points (theta, phi per period; 0: 4 m + 1).
    character(16) :: discretisation, lambda_form
    ! spline_fourier direction: 'inverse', the inverse map X(rho, theta, phi)
    ! from flux coordinates to space (docs/spline-fourier-map.md), or 'direct',
    ! the direct flux map u from space to the flux disc on the chart
    ! direct_chart: 'initial', the start map, or 'solved', the solved inverse
    ! map (docs/flux-map.md)
    character(8) :: direction, direct_chart
    integer :: radial_elements, map_mpol, angular_points(2)
    ! spline_fourier start axis as VMEC's RAXIS_CC, ZAXIS_CS (cos/sin(-n nfp phi));
    ! all zero: the boundary centroid. A start that folds about a given axis
    ! is replaced by the harmonic start map, which has no axis.
    real(dp) :: raxis_cc(0:nmax), zaxis_cs(0:nmax)
    ! axis guess of an imported deck: the start axis when the centroid axis folds
    real(dp) :: deck_raxis_cc(0:nmax), deck_zaxis_cs(0:nmax)
    namelist /nested_input/ nfp, mpol, ntor, rbc, rbs, zbc, zbs, phiedge, &
        iota, pressure, boundary_nodes, degree, tolerance, max_iterations, angle_mpol, &
        ladder_nodes, ladder_degree, stationary, prescribe_current, current, max_current_iterations, &
        current_tolerance, iota_type, pressure_type, &
        current_type, n_knots, profile_knots, iota_values, iota_slopes, pressure_values, &
        pressure_slopes, current_values, current_slopes, map_ntor, fourier_tolerance, mesh_tolerance, &
        iota_nodes, iota_tolerance, free_boundary, mgrid_file, external_sources, coils_file, extcur, mgrid_degree, &
        vacuum_alpha, vacuum_sources, vacuum_tolerance, vacuum_stiffness_every, free_mpol_start, free_bordered, free_solver, &
            free_angle, free_closure, free_start, free_continuation, flux_surface_modes, &
        current_method, vacuum_method, vacuum_nystrom_grid, coupling_margin, vacuum, chart, parallel_damping, discretisation, &
            radial_elements, &
        map_mpol, lambda_form, angular_points, raxis_cc, zaxis_cs, direction, direct_chart, &
        deck_raxis_cc, deck_zaxis_cs, &
        bootstrap, density, electron_temperature, ion_temperature, effective_charge, helicity, wout_file

    nfp = 1; mpol = 1; ntor = 0; phiedge = 1
    rbc = 0; rbs = 0; zbc = 0; zbs = 0; iota = 0; pressure = 0
    boundary_nodes = -1; degree = -1; tolerance = 1e-8_dp; max_iterations = 200
    angle_mpol = -1; ladder_nodes = -1; ladder_degree = 0
    parallel_damping = 1.0e-2_dp
    stationary = .false.
    prescribe_current = .false.; current = 0; max_current_iterations = 30
    current_tolerance = 1e-5_dp
    map_ntor = -1; fourier_tolerance = 1e-4_dp
    mesh_tolerance = 1e-4_dp
    iota_nodes = -1; iota_tolerance = 1e-4_dp
    wout_file = ''
    free_boundary = .false.; mgrid_file = ''; external_sources = ''; coils_file = ''; extcur = 0; mgrid_degree = 5
    vacuum_alpha = 0.6_dp; vacuum_sources = 0; vacuum_tolerance = 0; vacuum_stiffness_every = 1; free_mpol_start = 6
    free_bordered = .true.; free_solver = 'newton'; free_angle = 'frozen'
    current_method = 'legendre'
    free_closure = 'auto'; free_start = 'flux_surface'; free_continuation = .true.
    flux_surface_modes = 0
    vacuum_method = 'nystrom'; vacuum_nystrom_grid = 0
    coupling_margin = 0.5_dp; vacuum = 'auto'; chart = 'cylindrical'
    iota_type = 'power_series'; pressure_type = 'power_series'; current_type = 'power_series'
    discretisation = 'spline_fourier'; radial_elements = -1; map_mpol = -1; lambda_form = 'harmonic'
    angular_points = 0; raxis_cc = 0; zaxis_cs = 0; deck_raxis_cc = 0; deck_zaxis_cs = 0
    direction = 'inverse'; direct_chart = 'initial'
    bootstrap = .false.; density = 0; electron_temperature = 0; ion_temperature = 0
    effective_charge = 1; helicity = 0
    n_knots = 0; profile_knots = 0; iota_values = 0; iota_slopes = 0
    pressure_values = 0; pressure_slopes = 0; current_values = 0; current_slopes = 0
    call run%start('nested_equilibrium')
    call run%open_config(unit)
    ios = 0; message = ''
    if (run%has_config()) read (unit, nml=nested_input, iostat=ios, iomsg=message)
    call run%close_config(unit, 'nested_input', ios, message)
    if (run%argument_count() /= 0) error stop 'usage: nested_equilibrium [--config FILE]'
    ! spline_fourier: near a resonance the free boundary amplifies the radial
    ! error of the edge field, which at 8 elements is 5x smaller at degree 5
    ! than 3 (docs/spline-fourier-map.md#free-boundary)
    if (degree < 0) degree = merge(5, 3, discretisation == 'spline_fourier')
    if (nfp < 1 .or. mpol < 1 .or. mpol > mmax .or. ntor < 0 .or. ntor > nmax) &
        error stop 'nested_equilibrium: mpol, ntor or nfp out of range'
    if (.not. phiedge > 0 .or. .not. ieee_is_finite(phiedge)) &
        error stop 'nested_equilibrium: phiedge must be positive'
    if (.not. all([kind_ok(iota_type), kind_ok(pressure_type), kind_ok(current_type)])) &
        error stop 'nested_equilibrium: profile types are power_series or hermite'
    if (any([iota_type, pressure_type, current_type] == 'hermite') .and. &
        (n_knots < 2 .or. n_knots > knot_max)) &
        error stop 'nested_equilibrium: hermite profiles need 2 to 1024 knots'
    if (map_ntor > nmax .or. (map_ntor >= 0 .and. map_ntor < ntor)) &
        error stop 'nested_equilibrium: map_ntor below the boundary ntor or above 256'
    if (.not. fourier_tolerance > 0) error stop 'nested_equilibrium: fourier_tolerance'
    if (.not. mesh_tolerance > 0) error stop 'nested_equilibrium: mesh_tolerance'
    if (.not. iota_tolerance > 0) error stop 'nested_equilibrium: iota_tolerance'
    if (iota_nodes > iota_nodes_max .or. (iota_nodes >= 0 .and. iota_nodes < 2)) &
        error stop 'nested_equilibrium: iota_nodes from 2 to 32, or -1'
    if (bootstrap) call admit_bootstrap()
    if (current_method /= 'legendre' .and. current_method /= 'iota_loop') &
        error stop 'nested_equilibrium: current_method is legendre or iota_loop'
    if (stationary .and. (free_boundary .or. prescribe_current)) &
        error stop 'nested_equilibrium: stationary requires a fixed boundary and prescribed iota'
    if (free_boundary .and. len_trim(mgrid_file) == 0 .and. len_trim(external_sources) == 0 &
        .and. len_trim(coils_file) == 0) &
        error stop 'nested_equilibrium: free_boundary needs mgrid_file, coils_file or external_sources'
    if (free_boundary .and. .not. coupling_margin > 0) &
        error stop 'nested_equilibrium: coupling_margin must be positive'
    if (vacuum /= 'auto' .and. vacuum /= 'shell' .and. vacuum /= 'bem' .and. &
        vacuum /= 'split' .and. vacuum /= 'nystrom') &
        error stop 'nested_equilibrium: vacuum is auto, bem, shell, split or nystrom'
    use_x2 = vacuum == 'nystrom'
    split_coils = vacuum == 'split'
    if (free_boundary .and. split_coils .and. (ntor /= 0 .or. map_ntor > 0)) &
        error stop 'nested_equilibrium: vacuum = split needs an axisymmetric deck'
    if (chart /= 'cylindrical' .and. chart /= 'deck') &
        error stop 'nested_equilibrium: chart is cylindrical or deck'
    if (chart == 'deck' .and. (free_boundary .or. prescribe_current)) &
        error stop 'nested_equilibrium: chart = deck needs a fixed boundary and prescribed iota'
    use_bem = vacuum == 'bem' .or. (vacuum == 'auto' .and. ntor == 0 .and. map_ntor <= 0)
    if (free_boundary .and. use_bem .and. (ntor /= 0 .or. map_ntor > 0)) &
        error stop 'nested_equilibrium: vacuum = bem needs an axisymmetric deck'
    ! Default ladder: one level at half the boundary nodes takes the damped,
    ! indefinite first Newton steps at a quarter of the cost (QA 24-3: 46 s
    ! instead of 64 s, surfaces within 2 um); ladder_nodes = 0 solves directly.
    if (ladder_nodes(1) < 0) then
        ladder_nodes = 0
        if (boundary_nodes >= 24 .and. .not. stationary) then
            ladder_nodes(1) = boundary_nodes/2; ladder_degree(1) = degree
        end if
    end if
    where (ladder_nodes < 0) ladder_nodes = 0
    call run%open_resolved(unit)
    write (unit, nml=nested_input)
    call run%close_resolved(unit)

    if (bootstrap) pressure = kinetic_pressure()

    ! boundary(1:4, n, m) = (rc, rs, zc, zs) of cos/sin(m theta - n nfp phi)
    allocate (boundary_input(4, -ntor:ntor, 0:mpol))
    boundary_input(1, :, :) = rbc(-ntor:ntor, 0:mpol)
    boundary_input(2, :, :) = rbs(-ntor:ntor, 0:mpol)
    boundary_input(3, :, :) = zbc(-ntor:ntor, 0:mpol)
    boundary_input(4, :, :) = zbs(-ntor:ntor, 0:mpol)
    if (chart == 'deck') then
        call deck_axis_chart(boundary_input, ntor, nfp, deck_frame, status)
        if (status /= 0) call fail('the chart of the boundary''s m = 0 curve is not admitted')
        allocate (map_chart, source=deck_frame)
    else
        allocate (map_chart, source=cylinder)
    end if
    profile%iota = iota(0:last(iota))
    ! the solver uses mu0 = 1 pressure units
    profile%pressure = mu0*pressure(0:last(pressure))
    if (iota_type == 'hermite') call profile%set_hermite_iota(profile_knots(:n_knots), &
        iota_values(:n_knots), iota_slopes(:n_knots))
    if (pressure_type == 'hermite') call profile%set_hermite_pressure( &
        profile_knots(:n_knots), mu0*pressure_values(:n_knots), mu0*pressure_slopes(:n_knots))
    call profile%evaluate(0.0_dp, iota_axis, p_axis, unused)
    call profile%evaluate(1.0_dp, iota_edge, unused, unused)
    if (discretisation == 'triangle' .and. prescribe_current .and. &
        all(boundary_input(:, -ntor:-1, :) == 0) .and. &
        all(boundary_input(:, 1:ntor, :) == 0)) call admit_axisymmetric_current()

    if (len_trim(wout_file) > 0 .and. (discretisation /= 'spline_fourier' .or. &
        direction /= 'inverse')) then
        error stop 'nested_equilibrium: wout_file needs discretisation = spline_fourier'
    end if
    if (discretisation == 'spline_fourier') then
        call spline_fourier_equilibrium()
        stop
    end if
    if (discretisation /= 'triangle') &
        error stop 'nested_equilibrium: discretisation is triangle or spline_fourier'

    ! Resolution under error control: the mesh (boundary_nodes < 0), the
    ! interior toroidal modes (map_ntor < 0; a 3D boundary's interior needs more
    ! harmonics than the boundary) and the nodes of the matched iota
    ! (iota_nodes < 0) are raised until the observables change by at most
    ! their tolerance between successive levels. The active ladders alternate
    ! until each is confirmed by one refinement or is at its finest level;
    ! axisymmetric data keep ntor = 0.
    automatic_mesh = boundary_nodes < 0
    automatic_ntor = map_ntor < 0 .and. ntor > 0
    ! a change between levels estimates the truncation error only when each
    ! level's current is matched well below it
    if (automatic_ntor) current_tolerance = min(current_tolerance, fourier_tolerance/10)
    if (automatic_mesh) current_tolerance = min(current_tolerance, mesh_tolerance/10)
    automatic_iota = prescribe_current .and. iota_nodes < 0
    if (automatic_iota) current_tolerance = min(current_tolerance, iota_tolerance/10)
    iota_level = merge(6, iota_nodes, automatic_iota)
    if (automatic_mesh) boundary_nodes = mesh_nodes(1)
    ntor_level = merge(ntor, map_ntor, map_ntor < 0)
    mesh_error = 0; fourier_error = 0; iota_error = 0
    call set_toroidal_level(ntor_level)
    if (free_boundary) then
        call set_bem_orders(boundary_nodes)
        call free_boundary_setup()
        ! the frozen field carries the seed's labelling: seed again from the
        ! solved boundary until it stops moving (axisymmetric decks), on a
        ! coarse mesh first, then on the requested one from that boundary
        ! the first solves only start the seeds: loose residual target
        if (ntor == 0) level_tolerance = seed_tolerance
        if (ntor == 0 .and. boundary_nodes > coarse_nodes) then
            call fb_level(coarse_nodes, .true.)
            call reseed_loop(coarse_nodes, max_reseeds)
            call reseed_from_solution(reseed_move)
            call fb_level(boundary_nodes, .true.)
            call reseed_loop(boundary_nodes, 2)
        else
            call fb_level(boundary_nodes, .true.)
            if (ntor == 0) call reseed_loop(boundary_nodes, max_reseeds)
        end if
    else
        call mesh_ladder()
    end if
    call finish_level()
    call refine_folded()
    do
        ! an iota without a resolved sign ends the resolution ladders
        if (iota_vanishes) exit
        mesh_confirmed = .true.; modes_confirmed = .true.; iota_confirmed = .true.
        if (automatic_mesh) call raise_mesh(mesh_confirmed)
        if (iota_vanishes) exit
        if (automatic_ntor) call raise_modes(modes_confirmed)
        if (iota_vanishes) exit
        if (automatic_iota) call raise_iota(iota_confirmed)
        if (iota_vanishes) exit
        if (count([automatic_mesh, automatic_ntor, automatic_iota]) < 2) exit
        if (mesh_confirmed .and. modes_confirmed .and. iota_confirmed) exit
    end do
    call profile%evaluate(0.0_dp, iota_axis, unused, unused)
    call profile%evaluate(1.0_dp, iota_edge, unused, unused)
    if (free_boundary) then
        residual = fb_report%residual
    else
        residual = free_gradient()/max(tiny(1.0_dp), reference)
    end if
    call integrals(volume, area, magnetic, kinetic, status)
    if (status /= 0) call fail('a volume integral met a folded map')
    call axis_radius(raxis, status)
    if (status /= 0) call fail('the magnetic axis was not found')
    ctor = edge_current(status)
    if (status /= 0) call fail('the edge current readback met a folded map')

    call result%create(run)
    call result%attribute('physical_model', merge('free-boundary ', 'fixed-boundary', &
        free_boundary)//' nested ideal MHD, prescribed iota')
    converged = solve_status == 0 .and. residual <= tolerance .and. current_error <= current_tolerance &
        .and. .not. iota_vanishes &
        .and. (.not. automatic_ntor .or. fourier_error <= fourier_tolerance) &
        .and. (.not. automatic_mesh .or. mesh_error <= mesh_tolerance) &
        .and. (.not. automatic_iota .or. iota_error <= iota_tolerance)
    call result%attribute('converged', merge('true ', 'false', converged))
    call result%attribute('chart', trim(chart))
    call result%write('volume_p', volume, 'm^3', 'plasma volume')
    call result%write('aminor_p', sqrt(area/pi), 'm', 'sqrt of mean cross-section area / pi')
    call result%write('rmajor_p', volume/(2*pi*area), 'm', 'volume / (2 pi mean area)')
    call result%write('aspect', volume/(2*pi*area)/sqrt(area/pi), '1', 'rmajor_p / aminor_p')
    call result%write('raxis_cc', raxis, 'm', 'toroidal mean of the axis major radius')
    call result%write('iotaf_axis', iota_axis, '1', 'rotational transform on axis')
    call result%write('iotaf_edge', iota_edge, '1', 'rotational transform at the edge')
    call result%write('pressure_axis', p_axis/mu0, 'Pa', 'pressure on axis')
    call result%write('wb', magnetic/(4*pi**2), 'T^2 m^3', &
        'VMEC normalisation int B^2/2 dV / (2 pi)^2 (mu0 = 1)')
    call result%write('betatotal', kinetic/magnetic, '1', 'int p dV / int B^2/2 dV')
    call result%write('ctor', ctor, 'A', 'enclosed toroidal current at the edge')
    if (free_boundary) then
        if (use_x2) then
            call result%attribute('vacuum', 'nystrom')
        else
            call result%attribute('vacuum', merge('bem  ', 'shell', use_bem))
        end if
        call result%write('coupling_margin', margin_used, '1', &
            'clearance of the coupling surface around the guess / minor radius')
        call result%write('coil_closure', coil_closure, 'T m', &
            'largest curl-free mismatch of the coil traces on the coupling surface')
        call result%write('circulation', circulation, 'T m', &
            'poloidal circulation of the vacuum field around the plasma')
        call result%write('vacuum_f', fb%f_vac, 'T m', 'R B_phi of the coil field')
    end if
    if (prescribe_current) then
        call result%attribute('current_status', merge('iota vanishes', 'matched      ', &
            iota_vanishes))
        if (iota_vanishes) call result%attribute('failure', 'the iota matched to the' &
            //' prescribed current comes within current_tolerance of zero, which the' &
            //' frozen map does not admit')
        call result%write('current_error', current_error, '1', &
            'largest iota change of the last Newton step on the prescribed current')
        call result%write('current_iterations', real(current_iterations, dp), '1', &
            'iota updates to match the prescribed current')
    end if
    call result%write('map_ntor', real(ntor_level, dp), '1', 'interior toroidal modes')
    call result%write('boundary_nodes', real(boundary_nodes, dp), '1', &
        'boundary nodes of the reference disk mesh')
    if (automatic_mesh) call result%write('mesh_error', mesh_error, '1', &
        'largest change of wb (relative), raxis/aminor_p and iota on axis and edge' &
        //' from the previous mesh')
    if (prescribe_current) call result%write('iota_nodes', real(iota_level, dp), '1', &
        'Chebyshev-Gauss surfaces of the polynomial iota matched to the current')
    if (automatic_iota) call result%write('iota_error', iota_error, '1', &
        'largest change of wb (relative), raxis/aminor_p and iota on axis and edge' &
        //' from iota_nodes - 2')
    if (automatic_ntor) call result%write('fourier_error', fourier_error, '1', &
        'largest change of wb (relative), raxis/aminor_p and iota on axis and edge' &
        //' from map_ntor - 2')
    call result%write('force_residual', residual, '1', 'relative free reduced-gradient l2')
    call result%write('tolerance', tolerance, '1', 'requested force_residual')
    if (free_boundary) report%iterations = fb_report%iterations
    call result%write('iterations', real(report%iterations, dp), '1', 'Newton iterations')
    call result%write('energy_seconds', report%energy_s, 's', 'final solve: energy and gradient')
    call result%write('hessian_seconds', report%hessian_s, 's', 'final solve: Hessian assembly')
    call result%write('factor_seconds', report%factor_s, 's', 'final solve: factorisation and solves')
    call result%write('factorizations', real(report%factorizations, dp), '1', &
        'final solve: factorisations')
    call result%write('indefinite_trials', real(report%indefinite_trials, dp), '1', &
        'final solve: trials whose damped Hessian was not positive definite')
    call result%write('analyses', real(report%analyses, dp), '1', 'final solve: symbolic analyses')
    call result%close()
    call benchmark_export()

    block
        integer :: venv
        call get_environment_variable('MILCA_FB_PROFILE', status=venv)
        if (venv == 0) print '(a,13(i6,f8.3))', 'profile calls/s: map energy, toroidal, ' &
            //'bem terms, map hessian, toroidal hessian, bem hessian, factor, refactor, ' &
            //'newton factor, slide system, exact blocks, map steps, newton solve', &
            (fb_prof_calls(venv), fb_prof_seconds(venv), venv=1, 13)
    end block
    if (iota_vanishes) stop 1
contains

    subroutine spline_fourier_equilibrium()
        ! Cylindrical chart, stellarator symmetry. A resolution given as -1 is
        ! raised until the observables change by at most their tolerance.
        type(sf_map_t) :: sf
        type(sf_map_report_t) :: sf_report
        type(bootstrap_surface_t), allocatable :: surfaces(:)
        real(dp) :: current_edge, fold_bound
        if (chart /= 'cylindrical') &
            error stop "nested_equilibrium: chart = deck needs discretisation = 'triangle'"
        if (boundary_nodes >= 0) &
            error stop "nested_equilibrium: boundary_nodes needs discretisation = 'triangle'"
        if (direction /= 'inverse' .and. direction /= 'direct') &
            error stop 'nested_equilibrium: direction is inverse or direct'
        if (direction == 'direct' .and. prescribe_current) &
            error stop 'nested_equilibrium: direction = direct takes a prescribed iota, not prescribe_current'
        if (free_boundary .and. direction == 'direct' .and. direct_chart /= 'solved') &
            error stop 'nested_equilibrium: direct free_boundary needs direct_chart = solved'
        if (lambda_form /= 'spline' .and. lambda_form /= 'harmonic') &
            error stop 'nested_equilibrium: lambda_form is spline or harmonic'
        if (stationary .and. lambda_form /= 'harmonic') &
            error stop 'nested_equilibrium: stationary spline_fourier needs lambda_form = harmonic'
        automatic_mpol = map_mpol < 0
        automatic_ntor = map_ntor < 0 .and. ntor > 0
        automatic_mesh = radial_elements < 0
        if ((automatic_mpol .and. angular_points(1) > 0) .or. &
            (automatic_ntor .and. angular_points(2) > 0)) &
            error stop 'nested_equilibrium: angular_points need map_mpol and map_ntor'
        if (direction == 'direct') then
            if (automatic_mpol .or. automatic_ntor .or. automatic_mesh) error stop &
                'nested_equilibrium: direction = direct needs map_mpol, map_ntor and radial_elements'
        end if
        map_mpol = max(merge(6, map_mpol, automatic_mpol), mpol)
        ! with the toroidal modes of the boundary alone the map can fold or have
        ! no minimum (fold-between-planes)
        map_ntor = merge(ntor + 2, max(map_ntor, ntor), automatic_ntor)
        if (automatic_mesh) radial_elements = 8
        if (direction == 'direct') then
            call sf_start(sf)
            call direct_spline_fourier(sf, map_mpol, map_ntor)
            return
        end if
        mesh_error = 0; fourier_error = 0
        ! the change between levels measures truncation only if the current is
        ! matched well below it
        if (automatic_mpol .or. automatic_ntor) &
            current_tolerance = min(current_tolerance, fourier_tolerance/10)
        if (automatic_mesh) current_tolerance = min(current_tolerance, mesh_tolerance/10)
        call sf_level(sf, sf_report, surfaces, current_edge, fold_bound)
        do
            modes_confirmed = .true.; mesh_confirmed = .true.
            if (automatic_mpol .or. automatic_ntor) &
                call sf_raise(.true., modes_confirmed, sf, sf_report, surfaces, current_edge, fold_bound)
            if (automatic_mesh) call sf_raise(.false., mesh_confirmed, sf, sf_report, &
                surfaces, current_edge, fold_bound)
            if (.not. (automatic_mesh .and. (automatic_mpol .or. automatic_ntor))) exit
            if (modes_confirmed .and. mesh_confirmed) exit
        end do
        converged = solve_status == SF_OK .and. fourier_error <= fourier_tolerance .and. &
            mesh_error <= mesh_tolerance
        call sf_result(sf, sf_report, surfaces, current_edge, fold_bound)
    end subroutine

    subroutine sf_raise(modes, confirmed, sf, sf_report, surfaces, current_edge, fold_bound)
        ! Levels of map_mpol + 2 and map_ntor + 2, or of 3/2 the radial
        ! elements, until the change is within its tolerance. confirmed when
        ! the first one is, or when no further level reduces the change.
        logical, intent(in) :: modes
        logical, intent(out) :: confirmed
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        type(bootstrap_surface_t), allocatable, intent(inout) :: surfaces(:)
        real(dp), intent(inout) :: current_edge, fold_bound
        real(dp) :: error, before, target
        integer :: k
        target = merge(fourier_tolerance, mesh_tolerance, modes)
        before = huge(1.0_dp)
        do k = 1, 12
            previous_observed = observed
            if (modes) then
                if (automatic_mpol) map_mpol = map_mpol + 2
                if (automatic_ntor) map_ntor = map_ntor + 2
                if (map_mpol > mmax .or. map_ntor > nmax) &
                    call fail('spline_fourier: fourier_tolerance needs more modes than admitted')
            else
                radial_elements = (3*radial_elements + 1)/2
            end if
            call sf_level(sf, sf_report, surfaces, current_edge, fold_bound)
            error = change()
            print '(3(a,i0),a,es10.3)', 'spline_fourier level: map_mpol ', map_mpol, &
                ', map_ntor ', map_ntor, ', radial_elements ', radial_elements, ', change ', error
            if (modes) fourier_error = error
            if (.not. modes) mesh_error = error
            if (error <= target .or. error >= before .or. solve_status /= SF_OK) exit
            before = error
        end do
        confirmed = k == 1 .or. error > target
    end subroutine

    subroutine sf_start(sf)
        ! The start map at map_mpol, map_ntor and radial_elements, without folds.
        type(sf_map_t), intent(out) :: sf
        real(dp), dimension(0:nmax) :: raxis_n, zaxis_n, raxis_sin, zaxis_cos
        real(dp) :: fold_bound
        logical :: folded_map, asymmetric
        integer :: nt
        nt = map_ntor
        asymmetric = maxval(abs(boundary_input(2:3, :, :))) > 0
        if (asymmetric .and. (free_boundary .or. direction == 'direct')) call fail('free_boundary and' &
            //" direction = direct need a stellarator symmetric boundary or discretisation = 'triangle'")
        call sf_map_init(sf, nfp, map_mpol, nt, radial_elements, degree, angular_points(1), &
            angular_points(2), 0, status, harmonic=lambda_form == 'harmonic', asymmetric=asymmetric)
        if (status /= SF_OK) call fail('spline_fourier: radial_elements >= 2, degree >= 1')
        call sf_map_set_profiles(sf, profile, phiedge)
        call sf_map_set_boundary(sf, boundary_input, ntor, status)
        if (status /= SF_OK) call fail('spline_fourier: boundary')
        call sf_map_centroid_axis(sf, raxis_n(0:nt), zaxis_n(0:nt), raxis_sin(0:nt), zaxis_cos(0:nt))
        if (asymmetric) then
            ! the input has no sine of the axis R and no cosine of its Z
            call sf_map_initial(sf, raxis_n(0:nt), zaxis_n(0:nt), status, &
                raxis_sin=raxis_sin(0:nt), zaxis_cos=zaxis_cos(0:nt))
            if (status /= SF_OK) call fail('spline_fourier: initial map')
            call sf_map_fold_check(sf, folded_map, fold_bound)
            if (folded_map) call sf_harmonic_start(sf)
            return
        end if
        if (maxval(abs(raxis_cc)) > 0) then
            raxis_n(0:nt) = raxis_cc(0:nt); zaxis_n(0:nt) = zaxis_cs(0:nt)
        end if
        call sf_map_initial(sf, raxis_n(0:nt), zaxis_n(0:nt), status)
        if (status /= SF_OK) call fail('spline_fourier: initial map')
        call sf_map_fold_check(sf, folded_map, fold_bound)
        if (folded_map .and. maxval(abs(raxis_cc)) > 0) then
            print '(a)', 'spline_fourier: start map folds about the given axis'
            call sf_harmonic_start(sf)
        else if (folded_map) then
            ! strongly shaped sections (W7-X bean) fold about the centroid
            ! axis: the deck's axis, else the axis that maximises the
            ! smallest section Jacobian (VMEC's guess), else straight lines
            ! from that axis
            if (maxval(abs(deck_raxis_cc)) > 0) then
                print '(a)', 'spline_fourier: start map folds about the centroid axis; ' &
                    //'taking the axis of the deck'
                raxis_n(0:nt) = deck_raxis_cc(0:nt); zaxis_n(0:nt) = deck_zaxis_cs(0:nt)
                call sf_map_initial(sf, raxis_n(0:nt), zaxis_n(0:nt), status)
                if (status /= SF_OK) call fail('spline_fourier: initial map')
                call sf_map_fold_check(sf, folded_map, fold_bound)
            end if
            if (folded_map) then
                print '(a)', 'spline_fourier: start map folds; taking the axis of largest ' &
                    //'smallest section Jacobian'
                call sf_guess_axis(sf, nt, raxis_n(0:nt), zaxis_n(0:nt))
                call sf_map_initial(sf, raxis_n(0:nt), zaxis_n(0:nt), status)
                if (status /= SF_OK) call fail('spline_fourier: initial map')
                call sf_map_fold_check(sf, folded_map, fold_bound)
            end if
            if (folded_map) then
                print '(a)', 'spline_fourier: start map folds; straight from the axis'
                call sf_map_initial(sf, raxis_n(0:nt), zaxis_n(0:nt), status, straight=.true.)
                if (status /= SF_OK) call fail('spline_fourier: initial map')
                call sf_map_fold_check(sf, folded_map, fold_bound)
            end if
            ! a section star-shaped about no point (ARIES-CS crescent)
            if (folded_map) call sf_harmonic_start(sf)
        end if
    end subroutine

    subroutine sf_level(sf, sf_report, surfaces, current_edge, fold_bound)
        ! The equilibrium at map_mpol, map_ntor and radial_elements from a cold
        ! start, its integrals and observables.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        type(bootstrap_surface_t), allocatable, intent(out) :: surfaces(:)
        real(dp), intent(out) :: current_edge, fold_bound
        type(sf_map_t) :: last_level, cold
        real(dp) :: x(3), b(3), jac, gscale
        logical :: folded_map, legendre
        integer :: k
        ! a fixed boundary starts from the last level, against the gradient of
        ! the first cold start
        gscale = -1
        if (allocated(sf%y) .and. .not. free_boundary) then
            last_level = sf; gscale = sf_report%initial_gradient
        end if
        call sf_start(sf)
        if (gscale > 0) then
            cold = sf
            call sf_map_prolong(last_level, sf, status)
            folded_map = status /= SF_OK
            if (.not. folded_map) call sf_map_fold_check(sf, folded_map, fold_bound)
            if (folded_map) then
                sf = cold; gscale = -1
            end if
        end if
        ! I_target(rho) at every radial point by the Legendre transform in iota.
        ! The polynomial through iota_nodes of the iota loop is wrong by 0.006
        ! on the edge of the QI deck however many nodes it has
        legendre = prescribe_current .and. current_method == 'legendre' .and. &
            (free_solver == 'trust' .or. (.not. free_boundary .and. .not. stationary &
            .and. lambda_form == 'harmonic'))
        if (legendre .and. lambda_form /= 'harmonic') call fail('spline_fourier: the' &
            //' prescribed current with free_solver = trust needs lambda_form = harmonic')
        if (legendre) then
            ! first estimate of the bootstrap current: start map, iota of the input
            if (bootstrap) then
                call sf_map_eliminate_lambda(sf, status)
                if (status /= SF_OK) call fail('spline_fourier: the start map folds')
            end if
            allocate (sf%current_target(sf%nrad))
            do k = 1, sf%nrad
                sf%current_target(k) = current_target(sf%rho(k)**2)
            end do
            bootstrap_iterations = 0
            if (bootstrap) call bootstrap_update(sf, surfaces)
            call trust_map_solve(sf, sf_report, solve_status, tolerance, gscale)
        else if (stationary) then
            call sf_pressure_continuation(sf, sf_report, solve_status)
            if (solve_status == SF_OK) print '(a,i0,a)', 'spline_fourier: stationary point with ', &
                sf_report%negative, ' negative directions'
        else if (gscale > 0) then
            call sf_map_solve(sf, tolerance, max_iterations, sf_report, solve_status, &
                verbose=sf_verbose(), gradient_scale=gscale)
        else
            call sf_map_solve(sf, tolerance, max_iterations, sf_report, solve_status, &
                verbose=sf_verbose())
        end if
        ! a tokamak without current: its field lines close toroidally and
        ! span no flux surface
        if (legendre) then
            call sf_map_eliminate_lambda(sf, status)
            iota_vanishes = status == SF_OK
            do k = 1, sf%nrad
                if (.not. iota_vanishes) exit
                call sf%profile%evaluate(sf%rho(k)**2, iota_edge, unused, unused)
                iota_vanishes = abs(iota_edge) <= current_tolerance
            end do
            if (iota_vanishes) call fail('iota vanishes within current_tolerance on every surface')
        end if
        if (solve_status /= SF_OK) print '(a,i0)', 'spline_fourier: Newton status ', solve_status
        if (solve_status == SF_FOLDED) call fail('spline_fourier: the start map folds')
        if (solve_status == SF_NO_MINIMUM) call fail(no_minimum(sf_report))
        if (prescribe_current .and. .not. legendre) call sf_match_current(sf, sf_report, .false.)
        ! auto: without pressure and current the field inside is the coil
        ! field, so the boundary is its flux surface (B . n = 0), which near a
        ! rational edge iota is far stiffer than pressure balance
        ! (docs/resonant-boundary-certificate.md)
        if (free_closure == 'auto') free_closure = merge('flux_surface', 'pressure    ', &
            vacuum_deck())
        select case (merge(free_closure, 'none            ', free_boundary))
        case ('pressure')
            if (free_start /= 'flux_surface' .and. free_start /= 'deck') &
                call fail('free_start must be flux_surface or deck')
            if (free_angle /= 'frozen' .and. free_angle /= 'slice') &
                call fail('free_angle must be frozen or slice')
            ! the energy trust region starts on the vacuum flux surface or on the
            ! deck's boundary, in the slice angle, with the interior and its
            ! iota in equilibrium there
            if (free_solver == 'trust' .and. (free_start == 'flux_surface' .or. &
                free_angle == 'slice')) then
                if (free_start == 'flux_surface') then
                    call spline_fourier_flux_surface(sf, sf_report)
                else
                    call deck_slice_start(sf, sf_report)
                end if
                if (prescribe_current .and. .not. legendre) call sf_match_current(sf, sf_report, .false.)
            end if
            call spline_fourier_free_boundary(sf, sf_report)
            if (prescribe_current .and. .not. legendre) call sf_match_current(sf, sf_report, .true.)
        case ('flux_surface')
            ! with pressure or current the exterior field is tangent to every
            ! boundary by construction, and only pressure balance closes it
            if (any(pressure /= 0) .or. any(pressure_values /= 0)) &
                call fail('free_closure = flux_surface needs zero pressure')
            call spline_fourier_flux_surface(sf, sf_report)
            if (prescribe_current .and. .not. legendre) &
                call sf_match_current(sf, sf_report, .false.)
        case ('none')
        case default
            call fail('free_closure must be pressure or flux_surface')
        end select
        if (bootstrap) call bootstrap_loop(sf, sf_report, surfaces)
        ! the solved iota, interpolated between the radial points (current_iota)
        if (legendre) profile = sf%profile
        call sf_map_fold_check(sf, folded_map, fold_bound)
        if (folded_map) call fail('spline_fourier: the solved map folds between the quadrature' &
            //' points; raise radial_elements, map_mpol or map_ntor')
        call sf_map_integrals(sf, volume, area, magnetic, kinetic, current_edge, status)
        if (status /= SF_OK) call fail('spline_fourier: the solved map folds')
        raxis = 0
        do k = 0, 63
            call sf_map_point(sf, 0.0_dp, 0.0_dp, 2*pi*k/(64*nfp), x, b, jac, status)
            raxis = raxis + x(1)/64
        end do
        call profile%evaluate(0.0_dp, iota_axis, p_axis, unused)
        call profile%evaluate(1.0_dp, iota_edge, unused, unused)
        observed = [magnetic, raxis/sqrt(area/pi), iota_axis, iota_edge]
    end subroutine

    subroutine sf_result(sf, sf_report, surfaces, current_edge, fold_bound)
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(in) :: sf_report
        type(bootstrap_surface_t), allocatable, intent(in) :: surfaces(:)
        real(dp), intent(in) :: current_edge, fold_bound
        character(16) :: count_text
        call profile%evaluate(0.0_dp, iota_axis, p_axis, unused)
        call profile%evaluate(1.0_dp, iota_edge, unused, unused)
        call result%create(run)
        call result%attribute('physical_model', trim(merge('free-boundary ', 'fixed-boundary', &
            free_boundary))//' nested ideal MHD, prescribed '//trim(merge('current', 'iota   ', &
            prescribe_current)))
        call result%attribute('discretisation', 'spline_fourier')
        if (prescribe_current .and. .not. allocated(sf%current_target)) then
            call result%write('current_error', current_error, '1', &
                'largest iota change of the last Newton step on the prescribed current')
            call result%write('current_iterations', real(current_iterations, dp), '1', &
                'iota updates to match the prescribed current')
            call result%write('iota_nodes', real(iota_level, dp), '1', &
                'Chebyshev-Gauss surfaces of the polynomial iota matched to the current')
        end if
        call result%attribute('converged', merge('true ', 'false', converged))
        call result%write('map_mpol', real(map_mpol, dp), '1', 'poloidal modes of the map')
        call result%write('map_ntor', real(map_ntor, dp), '1', 'toroidal modes of the map')
        call result%write('radial_elements', real(radial_elements, dp), '1', 'radial elements')
        if (automatic_mpol .or. automatic_ntor) call result%write('fourier_error', fourier_error, '1', &
            'largest change of wb (relative), raxis/aminor_p and iota on axis and edge' &
            //' from the last raise of the modes')
        if (automatic_mesh) call result%write('mesh_error', mesh_error, '1', &
            'the same change from the last raise of radial_elements')
        call result%write('volume_p', volume, 'm^3', 'plasma volume')
        call result%write('aminor_p', sqrt(area/pi), 'm', 'sqrt of mean cross-section area / pi')
        call result%write('rmajor_p', volume/(2*pi*area), 'm', 'volume / (2 pi mean area)')
        call result%write('raxis_cc', raxis, 'm', 'toroidal mean of the axis major radius')
        call result%write('iotaf_axis', iota_axis, '1', 'rotational transform on axis')
        call result%write('iotaf_edge', iota_edge, '1', 'rotational transform at the edge')
        call result%write('wb', magnetic/(4*pi**2), 'T^2 m^3', &
            'VMEC normalisation int B^2/2 dV / (2 pi)^2 (mu0 = 1)')
        call result%write('betatotal', kinetic/magnetic, '1', 'int p dV / int B^2/2 dV')
        call result%write('energy', magnetic - kinetic, 'T^2 m^3', 'int (B^2/2 - mu0 p) dV')
        call result%write('ctor', current_edge, 'A', 'enclosed toroidal current at the edge')
        if (bootstrap) then
            call result%write('bootstrap_current', bootstrap_values(size(bootstrap_values)), 'A', &
                'enclosed bootstrap current at the edge')
            call result%write('bootstrap_iterations', real(bootstrap_iterations, dp), '1', &
                'equilibria solved for the bootstrap current')
            call result%write('bootstrap_change', bootstrap_change, '1', &
                'largest change of the bootstrap current in the last update / its maximum')
            call result%write('s', surfaces%s, '1', 'normalised toroidal flux', dims='surface')
            call result%write('iota', surfaces%iota, '1', 'rotational transform', dims='surface')
            call result%write('toroidal_current', surface_current(surfaces), 'A', &
                'enclosed toroidal current', dims='surface')
            call result%write('bootstrap_parallel', bootstrap_parallel(surfaces, plasma, nfp), &
                'T A/m^2', 'bootstrap current <j . B>, positive where it raises current(k)', &
                dims='surface')
            call result%write('trapped_fraction', surfaces%trapped, '1', &
                'effective trapped fraction', dims='surface')
        end if
        call result%write('force_residual', sf_report%gradient/max(tiny(1.0_dp), &
            sf_report%initial_gradient), '1', 'relative gradient l2')
        call result%write('iterations', real(sf_report%iterations, dp), '1', 'Newton iterations')
        call result%write('fold_bound', fold_bound, '1', &
            'certified lower bound of the Jacobian / its maximum (sf_map_fold_check)')
        call result%write('folded_trials', real(sf_report%folded_trials, dp), '1', &
            'Newton trials rejected because the map folds between quadrature points')
        call result%write('indefinite_steps', real(sf_report%indefinite_steps, dp), '1', &
            'stationary Newton steps on an indefinite Hessian (unstable directions)')
        call result%write('hessian_indefinite', merge(1.0_dp, 0.0_dp, sf_report%negative > 0), &
            '1', '1 if the Hessian at the returned state has negative directions')
        call result%write('negative_directions', real(sf_report%negative, dp), '1', &
            'negative eigenvalues of the exact Hessian of min_lambda W at the returned state'// &
            ' (-1: not computed)')
        if (stationary) then
            write (count_text, '(i0)') sf_report%negative
            call result%attribute('critical_point', 'stationary point with '// &
                trim(count_text)//' negative directions')
        else
            call result%attribute('critical_point', trim(merge('minimum         ', &
                'stationary point', sf_report%negative == 0)))
        end if
        call result%write('fold_seconds', sf_report%fold_s, 's', 'fold checks of the trials')
        call result%write('energy_seconds', sf_report%energy_s, 's', 'energy, gradient, lambda')
        call result%write('hessian_seconds', sf_report%hessian_s, 's', 'Hessian assembly')
        call result%write('factor_seconds', sf_report%factor_s, 's', 'factorisation and solves')
        call result%close()
        if (len_trim(wout_file) > 0 .and. solve_status == SF_OK) then
            call sf_write_wout(sf, trim(wout_file), 401, status)
            if (status /= 0) call fail('wout_file: cannot write '//trim(wout_file))
        end if
        call spline_fourier_export(sf, sf_report)
    end subroutine

    subroutine admit_bootstrap()
        if (discretisation /= 'spline_fourier' .or. direction /= 'inverse' .or. &
            lambda_form /= 'harmonic' .or. stationary) &
            error stop 'nested_equilibrium: bootstrap needs discretisation = spline_fourier'
        if (any(pressure /= 0) .or. any(pressure_values /= 0) .or. pressure_type /= 'power_series') &
            error stop 'nested_equilibrium: bootstrap takes the pressure from the kinetic profiles'
        if (last(density) + max(last(electron_temperature), last(ion_temperature)) > kmax) &
            error stop 'nested_equilibrium: the product of the kinetic profiles exceeds degree 32'
        if (.not. (density(0) > 0 .and. electron_temperature(0) > 0 .and. ion_temperature(0) > 0 &
            .and. effective_charge >= 1)) &
            error stop 'nested_equilibrium: bootstrap needs density, temperatures and effective_charge >= 1'
        if (iota(0) == 0 .and. iota_type == 'power_series') &
            error stop 'nested_equilibrium: bootstrap needs iota as start value'
        prescribe_current = .true.; current_method = 'legendre'; free_solver = 'trust'
        plasma = bootstrap_plasma_t(density, electron_temperature, ion_temperature, &
            effective_charge, helicity)
    end subroutine

    function kinetic_pressure() result(p)
        ! coefficients of n_e T_e + (n_e/Z) T_i in Pa
        real(dp) :: p(0:kmax), t(0:kmax)
        integer :: k
        t = 1.602176634e-19_dp*(electron_temperature + ion_temperature/effective_charge)
        do k = 0, kmax
            p(k) = dot_product(density(0:k), t(k:0:-1))
        end do
    end function

    pure elemental real(dp) function surface_current(surface) result(value)
        ! (1/mu0) oint B . e_theta dtheta in A
        type(bootstrap_surface_t), intent(in) :: surface
        value = 2*pi*surface%i/mu0
    end function

    subroutine bootstrap_update(sf, surfaces)
        ! the bootstrap current of the field of sf joins the prescribed current
        type(sf_map_t), intent(inout) :: sf
        type(bootstrap_surface_t), allocatable, intent(out) :: surfaces(:)
        real(dp), allocatable :: knots(:), values(:), slopes(:)
        integer :: k, local
        call bootstrap_surfaces(sf, surfaces, local)
        if (local /= 0) call fail('bootstrap: a surface average is not finite')
        call bootstrap_enclosed(sf, surfaces, bootstrap_parallel(surfaces, plasma, nfp), &
            knots, values, slopes)
        if (.not. all(ieee_is_finite(values))) call fail('bootstrap: the current is not finite')
        bootstrap_change = 1
        if (allocated(bootstrap_values)) bootstrap_change = &
            maxval(abs(values - bootstrap_values))/max(tiny(1.0_dp), maxval(abs(values)))
        print '(a,i0,a,es14.6,a,es10.3)', 'bootstrap: equilibria ', bootstrap_iterations, &
            ', current (A) ', values(size(values)), ', change ', bootstrap_change
        bootstrap_knots = knots; bootstrap_values = values; bootstrap_slopes = slopes
        do k = 1, sf%nrad
            sf%current_target(k) = current_target(sf%rho(k)**2)
        end do
    end subroutine

    subroutine bootstrap_loop(sf, sf_report, surfaces)
        ! Fixed point: the current of the solved equilibrium enters the next solve,
        ! which starts from the last map.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        type(bootstrap_surface_t), allocatable, intent(out) :: surfaces(:)
        free_continuation = .false.; free_mpol_start = 0
        do bootstrap_iterations = 1, max_current_iterations
            call bootstrap_update(sf, surfaces)
            if (bootstrap_change <= current_tolerance) return
            if (free_boundary) then
                call spline_fourier_free_boundary(sf, sf_report)
            else
                call trust_map_solve(sf, sf_report, solve_status, tolerance, &
                    sf_report%initial_gradient)
            end if
            if (solve_status /= SF_OK) call fail('bootstrap: the equilibrium with the updated' &
                //' current did not converge')
        end do
        call fail('bootstrap: the current did not settle within max_current_iterations')
    end subroutine

    recursive subroutine spline_fourier_free_boundary(sf, sf_report)
        ! From the fixed-boundary solution of the deck's boundary: the coil
        ! groups of mgrid_file at extcur, the plasma current on a filament
        ! along the start axis, the boundary slot free
        ! (milca_spline_fourier_free_boundary).
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        class(sf_external_field_t), allocatable :: coils
        type(sf_vacuum_t) :: vac
        real(dp) :: gamma_old, gscale, gamma_new, f_new, gamma_prev, f_prev, tol_pass, gamma_scale
        integer :: local, k, pass
        logical :: warm
        type(sf_map_report_t) :: inner
        warm = free_mpol_start > 0 .and. sf%mpol > free_mpol_start
        if (warm) then
            call free_boundary_start(sf, sf_report)
            ! the interior at the coarse boundary, the higher modes included
            call sf_map_solve(sf, tolerance, max_iterations, inner, local, verbose=sf_verbose(), &
                gradient_scale=sf_report%initial_gradient)
        end if
        ! with vacuum_tolerance, the sources are refined on the solved
        ! boundary and the solve repeated until its misfit is within it
        do pass = 1, 3
            call vacuum_setup(sf, coils, vac)
            vac%stiffness_every = max(1, vacuum_stiffness_every)
            sf%fixed(sf%nbasis, :, SF_R:SF_Z) = .false.
            sf%fixed(sf%nbasis, 1, SF_Z) = .true.
            ! Newton at a held plasma current, then the next current by secant
            ! steps on the solution's current, until they agree to the tolerance
            vac%hold_circulation = .true.
            call sf_vacuum_circulation(sf, vac%circulation, local, gamma_scale)
            ! prescribed current with iota eliminated: the circulation is the
            ! edge current (circulation mu0 I, as sf_map_enclosed_current)
            if (allocated(sf%current_target)) vac%circulation = mu0*current_target(1.0_dp)
            ! the circulation as a Newton unknown (bordered system) instead of
            ! secant passes, each a Newton solve of its own
            vac%bordered = free_bordered .and. free_solver /= 'trust'
            vac%circulation_scale = max(tiny(1.0_dp), gamma_scale)
            tol_pass = tolerance
            do k = 1, 30
                if (free_solver == 'trust') then
                    if (k == 1) gscale = sf_report%initial_gradient
                    if (k > 1) tol_pass = max(tolerance, 1e-2_dp*abs(f_new/gamma_scale))
                    if (k == 1 .and. free_continuation .and. free_start == 'flux_surface' &
                        .and. any(sf%pres /= 0)) then
                        call free_pressure_continuation(sf, sf_report, vac, solve_status, gscale)
                    else
                        call trust_map_solve(sf, sf_report, solve_status, tol_pass, gscale, vac)
                    end if
                else if (k == 1) then
                    solve_status = SF_NOT_CONVERGED
                    if (warm) then
                        ! from the coarse free boundary plain Newton takes 7
                        ! steps at mpol 10 instead of 16 relaxed ones, but
                        ! stalls on some decks: 8 steps, else the relaxation
                        gscale = sf_report%initial_gradient
                        call sf_map_solve(sf, tolerance, 8, sf_report, solve_status, &
                            verbose=sf_verbose(), boundary=vac, gradient_scale=gscale)
                    end if
                    if (solve_status /= SF_OK) call relaxed_free_solve(sf, vac, sf_report, gscale)
                else
                    ! the next secant step moves the state by about the
                    ! current misfit, so a tighter gradient is wasted
                    tol_pass = max(tolerance, 1e-2_dp*abs(f_new/gamma_scale))
                    call sf_map_solve(sf, tol_pass, max_iterations, sf_report, solve_status, &
                        verbose=sf_verbose(), boundary=vac, gradient_scale=gscale)
                end if
                ! secant on f(Gamma) = Gamma_plasma(Gamma) - Gamma
                gamma_old = vac%circulation
                call sf_vacuum_circulation(sf, gamma_new, local)
                f_new = gamma_new - gamma_old
                print '(a,i0,a,i0,a,i0,a,f9.2,a,es20.12,es10.2)', 'spline_fourier free boundary: status ', &
                    solve_status, ', Newton ', sf_report%iterations, ', vacuum fits ', vac%solves, &
                    ', vacuum s ', vac%field_seconds, ', circulation T m ', gamma_new, f_new/gamma_scale
                if (sf_report%boundary_step > 0) print '(a,es10.3,a,es10.3,a,es10.3)', &
                    'spline_fourier free boundary: last Newton correction of the boundary (m) ', &
                    sf_report%boundary_step, ', Levenberg shift ', sf_report%boundary_step_damping, &
                    ', h ', boundary_newton_h(sf_report)
                if (solve_status /= SF_OK .and. solve_status /= SF_NOT_CONVERGED) exit
                if (allocated(sf%current_target)) exit
                if (abs(f_new) <= tolerance*gamma_scale .and. tol_pass <= tolerance) exit
                if (k == 1 .or. f_new == f_prev) then
                    vac%circulation = gamma_new
                else
                    vac%circulation = gamma_old - f_new*(gamma_old - gamma_prev)/(f_new - f_prev)
                end if
                gamma_prev = gamma_old; f_prev = f_new
            end do
            print '(a,es10.3,a,i0,a,es10.3)', 'spline_fourier free boundary: Neumann fit residual ', &
                vac%fit_residual, ', sources ', size(vac%ys, 2), ', stiffness asymmetry ', vac%asymmetry
            if (solve_status == SF_FOLDED) call fail('spline_fourier: the free-boundary map folds')
            call export_vacuum(vac)
            if (.not. vacuum_tolerance > 0 .or. vac%fit_residual <= vacuum_tolerance) exit
        end do
        ! the exported state stays for diagnosis, but it is no equilibrium
        if (solve_status /= SF_OK) call fail('spline_fourier: the free boundary did not converge')
    end subroutine

    subroutine trust_map_solve(sf, sf_report, status, tol, gscale, vac)
        ! one trust-region Newton on W - W_v at the held circulation, or with
        ! no vac on W at the fixed boundary, to |g| <= tol gscale (gscale < 0:
        ! the start's gradient, the scale of the fixed-boundary solve)
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        integer, intent(out) :: status
        real(dp), intent(in) :: tol, gscale
        type(sf_vacuum_t), intent(inout), optional :: vac
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: res
        real(dp), allocatable :: g(:, :, :)
        real(dp) :: energy
        opt%gradient_tolerance = tol*gscale
        if (gscale < 0) then
            call sf_map_eliminate_lambda(sf, status)
            if (status /= SF_OK) return
            allocate (g(sf%nbasis, sf%nmode, 3))
            call sf_map_energy(sf, energy, status, gradient=g)
            if (status /= SF_OK) return
            sf_report%initial_gradient = norm2(g)
            opt%gradient_tolerance = tol*norm2(g)
        end if
        opt%relative_tolerance = 0
        opt%max_iterations = max_iterations
        opt%verbose = sf_verbose()
        if (present(vac)) then
            call sf_trust_solve(sf, vac, opt, res, status, slice=free_angle == 'slice')
        else
            call sf_trust_solve(sf, options=opt, result=res, status=status)
        end if
        if (status /= SF_OK) return
        status = merge(SF_OK, SF_NOT_CONVERGED, res%status == TR_CONVERGED)
        sf_report%iterations = res%iterations
        sf_report%gradient = res%gradient_norm
        sf_report%factorizations = res%factorizations
        if (sf_verbose()) print '(a,i0,a,i0,a,i0,a,i0,a,i0)', 'trust region: status ', res%status, &
            ', iterations ', res%iterations, ', evaluations ', res%evaluations, ', gradients ', &
            res%gradients, ', rejected ', res%rejected
    end subroutine

    subroutine free_pressure_continuation(sf, sf_report, vac, status, gscale)
        ! The energy minimum at zero pressure from the start (the vacuum flux
        ! surface or the deck's boundary), then the pressure scale lambda from
        ! 0 to 1: the predictor y + dlambda dy/dlambda with the exact tangent
        ! (sf_trust_tangent), the trust region at the new pressure as
        ! corrector, to 1e-6 of the gradient scale before the last step.
        ! dlambda starts at 1/4, doubles after a corrector of at most 8 steps
        ! (up to 1/2) and halves after a failed one. A state whose Hessian is
        ! not positive definite on the slice ends the continuation: no minimum
        ! is left to follow, and the state keeps its pressure scale.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        type(sf_vacuum_t), intent(inout) :: vac
        integer, intent(out) :: status
        real(dp), intent(in) :: gscale
        type(sf_map_report_t) :: stage
        real(dp), allocatable :: p1(:), y0(:, :, :), dy(:, :, :)
        real(dp) :: lam, dlam, next, bound
        integer :: local, steps
        logical :: positive, folded
        p1 = sf%pres
        sf%pres = 0
        call trust_map_solve(sf, sf_report, status, tolerance, gscale, vac)
        steps = sf_report%iterations
        print '(a,i0,a,i0)', 'pressure continuation: lambda 0 status ', status, ', trust steps ', &
            sf_report%iterations
        lam = 0; dlam = 0.25_dp
        do while (status == SF_OK .and. lam < 1)
            call sf_trust_tangent(sf, p1, dy, positive, local, vac, slice=free_angle == 'slice')
            if (local /= SF_OK) call fail('pressure continuation: no tangent')
            if (.not. positive) then
                print '(a,f8.5,a)', 'pressure continuation: at lambda', lam, ' the Hessian is not' &
                    //' positive definite on the slice: no minimum to follow, the continuation stops'
                status = SF_NOT_CONVERGED
                exit
            end if
            y0 = sf%y
            next = min(1.0_dp, lam + dlam)
            sf%y(:, :, SF_R:SF_Z) = y0(:, :, SF_R:SF_Z) + (next - lam)*dy(:, :, SF_R:SF_Z)
            call sf_map_fold_check(sf, folded, bound)
            if (folded) sf%y = y0
            sf%pres = next*p1
            call trust_map_solve(sf, stage, local, merge(tolerance, max(tolerance, 1e-6_dp), &
                next >= 1), gscale, vac)
            steps = steps + stage%iterations
            print '(a,f8.5,a,i0,a,i0,a,l2)', 'pressure continuation: lambda', next, ' status ', &
                local, ', trust steps ', stage%iterations, ', predictor folded', folded
            if (local == SF_OK) then
                lam = next
                sf_report%gradient = stage%gradient
                if (stage%iterations <= 8) dlam = min(0.5_dp, 2*dlam)
            else
                sf%y = y0; sf%pres = lam*p1
                dlam = dlam/2
                if (dlam < 1.0_dp/64) status = SF_NOT_CONVERGED
            end if
        end do
        sf_report%iterations = steps
        if (lam < 1) print '(a,f8.5)', 'pressure continuation: ended at the pressure scale', lam
    end subroutine

    recursive subroutine free_boundary_start(sf, sf_report)
        ! A cold free-boundary start takes 12 Newton steps at mpol 6 and 44 at
        ! mpol 14 on the CTH-like deck, so the modes up to mpol - 4 are solved
        ! first and the remaining ones start from the fixed-boundary state.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        type(sf_map_t) :: coarse
        integer :: local
        call sf_map_init(coarse, nfp, max(free_mpol_start, sf%mpol - 4), sf%ntor, radial_elements, &
            degree, angular_points(1), angular_points(2), 0, local, harmonic=sf%harmonic)
        if (local /= SF_OK) return
        call sf_map_set_profiles(coarse, profile, phiedge)
        ! modes are ordered by m, so the coarse modes are the first ones
        coarse%y = sf%y(:, :coarse%nmode, :)
        call spline_fourier_free_boundary(coarse, sf_report)
        sf%y(:, :coarse%nmode, :) = coarse%y
    end subroutine

    subroutine relaxed_free_solve(sf, vac, sf_report, gscale)
        ! The first free-boundary solve from the fixed-boundary state: four
        ! free-boundary Newton steps, then the interior relaxed at the new
        ! boundary, until converged. The surfaces next to the boundary relabel
        ! with little curvature, and a free-boundary Newton step in these
        ! directions overshoots (95 damped steps on the CTH-like deck at L2,
        ! 32 with the relaxation).
        type(sf_map_t), intent(inout) :: sf
        type(sf_vacuum_t), intent(inout) :: vac
        type(sf_map_report_t), intent(inout) :: sf_report
        real(dp), intent(out) :: gscale
        integer, parameter :: free_steps = 4
        logical, allocatable :: free(:, :, :)
        type(sf_map_report_t) :: inner
        integer :: cycle_, steps, local
        real(dp) :: glast
        ! the gradient scale of the problem is that of the fixed-boundary
        ! start: relative to its own start, a free boundary that the fixed
        ! one nearly balances (Solov'ev, 1e-13) asks for 1e-23 and stalls
        gscale = sf_report%initial_gradient; steps = 0; glast = huge(1.0_dp)
        do cycle_ = 1, max(1, max_iterations/free_steps)
            call sf_map_solve(sf, tolerance, free_steps, sf_report, solve_status, &
                verbose=sf_verbose(), boundary=vac, gradient_scale=gscale)
            steps = steps + sf_report%iterations
            if (solve_status /= SF_NOT_CONVERGED) exit
            if (sf_report%gradient <= tolerance*gscale) exit
            ! at the roundoff floor of the exterior force a cycle stops gaining
            if (sf_report%gradient <= sqrt(tolerance)*gscale .and. &
                sf_report%gradient > 0.5_dp*glast) then
                solve_status = SF_OK
                exit
            end if
            glast = sf_report%gradient
            free = sf%fixed
            sf%fixed(sf%nbasis, :, SF_R:SF_Z) = .true.
            ! the free-boundary scale: an interior already relaxed to roundoff
            ! must not be driven 1e-10 below its own tiny gradient
            call sf_map_solve(sf, tolerance, max_iterations, inner, local, verbose=sf_verbose(), &
                gradient_scale=gscale)
            sf%fixed = free
        end do
        ! only a solve that ran to its step limit carries a gradient; a failed
        ! one returns its status with an empty report
        solve_status = sf_relaxed_status(solve_status, sf_report, tolerance, gscale)
        sf_report%iterations = steps
    end subroutine

    subroutine spline_fourier_flux_surface(sf, sf_report)
        ! The boundary becomes the flux surface of the coil field that encloses
        ! phiedge, in the slice angle of the trust region, then the interior is
        ! solved at it: the vacuum free boundary, or the start of the energy
        ! solve (free_solver = 'trust').
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        class(sf_external_field_t), allocatable :: coils
        type(flux_surface_report_t) :: closure
        type(sf_map_t) :: change
        real(dp), allocatable :: r(:, :), z(:, :), dn(:, :), cs(:, :), sn(:, :)
        real(dp), allocatable :: rc(:), zs(:)
        real(dp) :: align, flux, weight, bound, axis_r(0:sf%ntor), axis_z(0:sf%ntor)
        integer :: local, mc, nc, nt, np, k, rung, mk, nk
        logical :: folded
        call external_coils(sf, coils, align)
        ! displacement modes beyond the map's, on a grid that holds their
        ! products: with 16 and 8 the HSX closure kept rms B.n/|B| = 1.7e-3
        ! and missed the traced surface by 1.6 mm, with 24 and 16 1.4e-4 and
        ! 0.25 mm at the same cost. The slice transfer resolves the angle
        ! with about twice the map's poloidal modes, and with fewer it left
        ! several times the truncation of the map modes.
        mc = max(20, 2*sf%mpol + 4); nc = max(12, 2*sf%ntor + 4)
        if (all(flux_surface_modes > 0)) then
            mc = flux_surface_modes(1); nc = flux_surface_modes(2)
        end if
        ! the far start converges first on half the modes, where its many
        ! trust-region steps are cheap, and the full modes, whose dense QR
        ! costs ~ modes^3, take a few steps from there. A quarter first left
        ! the samples an angle that the slice transfer handled worse.
        do rung = 1, 0, -1
            mk = max(1, mc/2**rung); nk = max(1, nc/2**rung)
            nt = 4*mk; np = 4*nk
            if (rung == 1) then
                allocate (r(nt, np), z(nt, np), cs(nt, np), sn(nt, np))
                r = 0; z = 0
                do k = 1, sf%nmode
                    call flux_surface_mode(sf%m(k), sf%n(k), cs, sn)
                    r = r + sf%y(sf%nbasis, k, SF_R)*cs
                    z = z + sf%y(sf%nbasis, k, SF_Z)*sn
                end do
                call flux_surface_toroidal_flux(coils, nfp, r, z, flux, local)
                if (local /= 0) call fail('flux_surface: the start boundary sections are not star-shaped')
            else
                r = flux_surface_resample(r, nt, np); z = flux_surface_resample(z, nt, np)
            end if
            call flux_surface_boundary(coils, nfp, mk, nk, sign(phiedge, flux), r, z, closure)
            print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,es9.2,a,f7.2,a,f7.2,a)', 'flux-surface closure: modes ', &
                mk, ', ', nk, ': status ', closure%status, ', trust-region steps ', closure%iterations, &
                ' (rejected ', closure%rejected, '), last correction (m) ', closure%correction, &
                ', ', closure%seconds, ' s (Jacobians ', closure%jacobian_seconds, ' s)'
        end do
        print '(a,es9.2,a,es9.2,a,es13.6)', 'flux-surface closure: rms B.n/|B| ', &
            closure%normal_field_start, ' -> ', closure%normal_field, ', toroidal flux (Wb) ', closure%flux
        if (closure%status /= FS_OK) call fail('flux_surface: the closure did not converge')
        call slice_angle_start(sf, sf_report, r, z)
    end subroutine

    subroutine deck_slice_start(sf, sf_report)
        ! free_start = 'deck' with the slice angle: the deck's boundary, sampled
        ! on the grid of the closure's full modes, in the slice angle, and the
        ! interior solved at it (the slice retraction alone relabels only the
        ! boundary, and the map folds where the deck's angle is far from it)
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        real(dp), allocatable :: r(:, :), z(:, :), cs(:, :), sn(:, :)
        integer :: k, nt, np
        nt = 4*max(20, 2*sf%mpol + 4); np = 4*max(12, 2*sf%ntor + 4)
        allocate (r(nt, np), z(nt, np), cs(nt, np), sn(nt, np))
        r = 0; z = 0
        do k = 1, sf%nmode
            call flux_surface_mode(sf%m(k), sf%n(k), cs, sn)
            r = r + sf%y(sf%nbasis, k, SF_R)*cs
            z = z + sf%y(sf%nbasis, k, SF_Z)*sn
        end do
        call slice_angle_start(sf, sf_report, r, z)
    end subroutine

    subroutine slice_angle_start(sf, sf_report, r, z)
        ! The closed surface sampled as (r, z) becomes the boundary of sf in the
        ! slice angle of the trust region, and the interior is solved at it.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        real(dp), intent(in) :: r(:, :), z(:, :)
        type(sf_map_t) :: change
        real(dp), allocatable :: dn(:, :), rc(:), zs(:)
        real(dp) :: weight, bound, axis_r(0:sf%ntor), axis_z(0:sf%ntor)
        integer :: local
        logical :: folded
        ! a sampled angle (the closure's ray angle) has a wide spectrum, the
        ! slice angle the narrowest the map can hold
        call sf_slice_boundary(sf, r, z, rc, zs, dn, local)
        if (local /= SF_OK) call fail('slice angle: none found on the start surface')
        ! the interior follows the boundary change with the rho^m map of
        ! sf_map_initial and starts again from the new boundary where that
        ! folds (CTH-like start 6 cm off)
        change = sf
        change%y(sf%nbasis, :, SF_R) = rc - sf%y(sf%nbasis, :, SF_R)
        change%y(sf%nbasis, :, SF_Z) = zs - sf%y(sf%nbasis, :, SF_Z)
        axis_r = 0; axis_z = 0
        call sf_map_initial(change, axis_r, axis_z, local)
        if (local /= SF_OK) call fail('slice angle: initial map')
        sf%y(:, :, SF_R:SF_Z) = sf%y(:, :, SF_R:SF_Z) + change%y(:, :, SF_R:SF_Z)
        call sf_map_fold_check(sf, folded, bound)
        if (folded) then
            call sf_map_centroid_axis(sf, axis_r, axis_z)
            call sf_map_initial(sf, axis_r, axis_z, local)
            if (local /= SF_OK) call fail('slice angle: initial map')
            call sf_map_fold_check(sf, folded, bound)
            if (folded) then
                call sf_map_initial(sf, axis_r, axis_z, local, straight=.true.)
                if (local /= SF_OK) call fail('slice angle: initial map')
            end if
        end if
        print '(a,es9.2)', 'slice angle: largest normal distance of the start surface left out by the map modes (m) ', &
            maxval(abs(dn))
        call flux_surface_export(r, z, dn)
        ! same gradient scale as the solve at the deck's boundary
        weight = sf_report%initial_gradient
        call sf_map_solve(sf, tolerance, max_iterations, sf_report, solve_status, verbose=sf_verbose(), &
            gradient_scale=weight)
        if (solve_status /= SF_OK) print '(a,i0)', 'spline_fourier: Newton status ', solve_status
    end subroutine

    subroutine flux_surface_mode(m, n, cs, sn)
        ! cos, sin(m theta_i - n nfp phi_j), theta_i = 2 pi (i - 1)/nt, phi_j = 2 pi (j - 1)/(nfp np)
        integer, intent(in) :: m, n
        real(dp), intent(out) :: cs(:, :), sn(:, :)
        real(dp) :: angle
        integer :: i, j
        do j = 1, size(cs, 2)
            do i = 1, size(cs, 1)
                angle = 2*pi*(m*real(i - 1, dp)/size(cs, 1) - n*real(j - 1, dp)/size(cs, 2))
                cs(i, j) = cos(angle); sn(i, j) = sin(angle)
            end do
        end do
    end subroutine

    subroutine flux_surface_export(r, z, dn)
        ! MILCA_NESTED_EXPORT=DIR: the flux surface, and its distance from the map's boundary
        real(dp), intent(in) :: r(:, :), z(:, :), dn(:, :)
        character(512) :: dir
        integer :: length, unit, i, j
        call get_environment_variable('MILCA_NESTED_EXPORT', dir, length)
        if (length == 0) return
        call execute_command_line('mkdir -p '//trim(dir))
        open (newunit=unit, file=trim(dir)//'/flux_surface.txt', status='replace', action='write')
        write (unit, '(a)') '# phi theta R Z (m): the flux surface of the closure'
        do j = 1, size(r, 2)
            do i = 1, size(r, 1)
                write (unit, '(4es24.15)') 2*pi*(j - 1)/(nfp*size(r, 2)), 2*pi*(i - 1)/size(r, 1), &
                    r(i, j), z(i, j)
            end do
        end do
        close (unit)
        open (newunit=unit, file=trim(dir)//'/flux_surface_remainder.txt', status='replace', action='write')
        write (unit, '(a)') '# theta phi dn (m): normal distance of the flux surface from the boundary held by the map'
        do j = 1, size(dn, 2)
            do i = 1, size(dn, 1)
                write (unit, '(3es24.15)') 2*pi*(i - 1)/size(dn, 1), 2*pi*(j - 1)/(nfp*size(dn, 2)), &
                    dn(i, j)
            end do
        end do
        close (unit)
    end subroutine

    pure real(dp) function boundary_newton_h(report) result(h)
        ! Computed Kantorovich estimate 2 |dx_k|/|dx_(k-1)| of the last two
        ! boundary corrections, below 1/2 inside the region of quadratic
        ! convergence. -1: fewer than two full Newton steps in the last solve.
        type(sf_map_report_t), intent(in) :: report
        h = -1
        if (report%boundary_step_previous > 0 .and. report%boundary_step_damping == 0 .and. &
            report%boundary_step_previous_damping == 0) &
            h = 2*report%boundary_step/report%boundary_step_previous
    end function

    subroutine vacuum_setup(sf, coils, vac)
        ! The coil groups of mgrid_file at extcur and the exterior of the
        ! boundary of sf, with the plasma current on a filament along its axis.
        type(sf_map_t), intent(in) :: sf
        class(sf_external_field_t), allocatable, intent(out) :: coils
        type(sf_vacuum_t), intent(out) :: vac
        real(dp), allocatable :: axis(:, :)
        real(dp) :: x(3), b(3), jac, phi, align
        real(dp), allocatable :: g(:, :, :)
        integer :: local, k, nax, ns(2), level
        call external_coils(sf, coils, align)
        print '(a,f8.4)', 'spline_fourier free boundary: mean B . B_coil / |B| |B_coil| at the edge ', &
            align
        nax = 64*nfp
        allocate (axis(3, nax))
        do k = 1, nax
            phi = 2*pi*(k - 1)/nax
            call sf_map_point(sf, 0.0_dp, 0.0_dp, phi, x, b, jac, local)
            axis(:, k) = [x(1)*cos(phi), x(1)*sin(phi), x(2)]
        end do
        if (vacuum_sources(1) > 0) then
            call sf_vacuum_init(vac, sf, coils, axis, local, alpha=vacuum_alpha, &
                nsource=vacuum_sources)
        else
            call sf_vacuum_init(vac, sf, coils, axis, local, alpha=vacuum_alpha)
        end if
        if (local /= SF_OK) call fail('spline_fourier: free-boundary vacuum setup')
        vac%stiffness_every = max(1, vacuum_stiffness_every)
        select case (trim(vacuum_method))
        case ('sources')
        case ('nystrom')
            vac%nystrom = .true.; vac%nystrom_grid = vacuum_nystrom_grid
            return
        case default
            call fail('vacuum_method must be sources or nystrom')
        end select
        if (.not. vacuum_tolerance > 0) return
        allocate (g(sf%nbasis, sf%nmode, sf%nband))
        do level = 0, 8
            g = 0
            call vac%force(sf, g, local)
            if (local /= SF_OK) call fail('spline_fourier: free-boundary vacuum fit')
            print '(a,2i5,a,es10.3)', 'spline_fourier free boundary: sources ', vac%nst, &
                (vac%nb - 1)/2, ', Neumann misfit ', vac%fit_residual
            if (vac%fit_residual <= vacuum_tolerance) return
            ns = [ceiling(1.5_dp*vac%nst), ceiling(1.5_dp*max(1, (vac%nb - 1)/2))]
            if (all(sf%n == 0)) ns(2) = 0
            vac = sf_vacuum_t()
            call sf_vacuum_init(vac, sf, coils, axis, local, alpha=vacuum_alpha, nsource=ns)
            if (local /= SF_OK) call fail('spline_fourier: free-boundary vacuum setup')
            vac%stiffness_every = max(1, vacuum_stiffness_every)
        end do
        call fail('spline_fourier: vacuum_tolerance not reached with 8 refinements')
    end subroutine

    subroutine direct_free_boundary(fm, sf, report)
        ! The direct map with the last slot of the chart sf free
        ! (sfu_solve_free), the exterior of vacuum_setup, the plasma current
        ! held per solve and corrected by secant steps as in
        ! spline_fourier_free_boundary.
        type(sfu_map_t), intent(inout) :: fm
        type(sf_map_t), intent(inout) :: sf
        type(sfu_report_t), intent(inout) :: report
        class(sf_external_field_t), allocatable :: coils
        type(sf_vacuum_t) :: vac
        type(sf_map_t) :: start
        real(dp) :: gamma_old, gamma_new, f_new, gamma_prev, f_prev, gscale
        integer :: local, k, pass
        ! with vacuum_tolerance, the sources are refined on the solved
        ! boundary and the solve repeated until its misfit is within it
        start = sf
        do pass = 1, 3
            call vacuum_setup(sf, coils, vac)
            vac%hold_circulation = .true.
            ! the Schur complement is solved by LU: Newton takes the exact dF/dc
            vac%symmetric = .false.
            call sfu_circulation(fm, sf, vac%circulation, local)
            if (local /= SFU_OK) call fail('direct: wall circulation')
            do k = 1, 30
                if (k == 1) then
                    call sfu_solve_free(fm, sf, vac, tolerance, max_iterations, report, solve_status, &
                        verbose=sf_verbose())
                    gscale = report%initial_gradient
                else
                    call sfu_solve_free(fm, sf, vac, tolerance, max_iterations, report, solve_status, &
                        verbose=sf_verbose(), gradient_scale=gscale)
                end if
                gamma_old = vac%circulation
                call sfu_circulation(fm, sf, gamma_new, local)
                if (local /= SFU_OK) call fail('direct: wall circulation')
                f_new = gamma_new - gamma_old
                print '(a,i0,a,i0,a,i0,a,f9.2,a,es20.12,es10.2)', 'direct free boundary: status ', &
                    solve_status, ', Newton ', report%iterations, ', vacuum fits ', vac%solves, &
                    ', vacuum s ', vac%field_seconds, ', circulation T m ', gamma_new, f_new/gamma_old
                if (solve_status /= SFU_OK .and. solve_status /= SFU_NOT_CONVERGED) exit
                if (abs(f_new) <= tolerance*abs(gamma_old)) exit
                if (k == 1 .or. f_new == f_prev) then
                    vac%circulation = gamma_new
                else
                    vac%circulation = gamma_old - f_new*(gamma_old - gamma_prev)/(f_new - f_prev)
                end if
                gamma_prev = gamma_old; f_prev = f_new
            end do
            print '(a,es10.3,a,i0,a,es10.3)', 'direct free boundary: Neumann fit residual ', &
                vac%fit_residual, ', sources ', size(vac%ys, 2), ', stiffness asymmetry ', &
                vac%asymmetry
            call export_vacuum(vac)
            print '(a,es10.3)', 'direct free boundary: max boundary shift from the inverse-map ' &
                //'free boundary (m) ', boundary_shift(start, sf)
            if (.not. vacuum_tolerance > 0 .or. vac%fit_residual <= vacuum_tolerance) exit
        end do
    end subroutine

    subroutine export_vacuum(vac)
        ! MILCA_NESTED_EXPORT=DIR: the exterior's sources and boundary field
        ! (sf_vacuum_export)
        type(sf_vacuum_t), intent(inout) :: vac
        character(512) :: dir
        integer :: length, local
        call get_environment_variable('MILCA_NESTED_EXPORT', dir, length)
        if (length == 0) return
        call execute_command_line('mkdir -p '//trim(dir))
        call sf_vacuum_export(vac, trim(dir), local)
        if (local /= SF_OK) print '(a,i0)', 'free boundary: vacuum export failed, status ', local
    end subroutine

    real(dp) function boundary_shift(a, b) result(shift)
        ! max |X_b - X_a| at rho = 1 over the angular grid (an upper bound
        ! of the normal shift)
        type(sf_map_t), intent(in) :: a, b
        real(dp) :: xa(3), xb(3), bb(3), jac
        integer :: i, j, local
        shift = 0
        do j = 1, a%nphi
            do i = 1, a%ntheta
                call sf_map_point(a, 1.0_dp, a%theta(i), a%phi(j), xa, bb, jac, local)
                call sf_map_point(b, 1.0_dp, a%theta(i), a%phi(j), xb, bb, jac, local)
                shift = max(shift, norm2(xb(1:2) - xa(1:2)))
            end do
        end do
    end function

    subroutine external_coils(sf, coils, align)
        ! The coil field: the groups of mgrid_file at extcur, or the sources
        ! of external_sources. The import may reverse B (theta flip for a
        ! negative toroidal flux); B -> -B with all coil currents reversed is
        ! the same equilibrium.
        type(sf_map_t), intent(in) :: sf
        class(sf_external_field_t), allocatable, intent(out) :: coils
        real(dp), intent(out) :: align
        type(sf_mgrid_field_t) :: grid_field
        type(sf_direct_field_t) :: direct
        type(mgrid_t) :: grid
        integer, allocatable :: circuit(:)
        real(dp), allocatable :: turns(:)
        integer :: local, ncircuit
        if (len_trim(external_sources) > 0 .or. len_trim(coils_file) > 0) then
            if (len_trim(external_sources) > 0) then
                call sf_direct_field_read(direct, trim(external_sources), local)
                if (local /= 0) call fail('external_sources: cannot read '//trim(external_sources))
            end if
            if (len_trim(coils_file) > 0) then
                call makegrid_circuits_read(trim(coils_file), direct%coils, circuit, turns, &
                    ncircuit, local)
                if (local /= 0) call fail('coils_file: cannot read '//trim(coils_file))
                if (ncircuit > extcur_max) call fail('coils_file: more coil groups than extcur')
                direct%weight = turns*merge(extcur(max(1, circuit)), 0.0_dp, circuit > 0)
            end if
            call coil_alignment(sf, direct, align)
            if (align < 0) call sf_direct_field_flip(direct)
            allocate (coils, source=direct)
            return
        end if
        call mgrid_read(trim(mgrid_file), grid, local, message)
        if (local /= 0) call fail('mgrid: '//trim(message))
        if (mod(nfp, grid%nfp) /= 0) call fail('mgrid: the field periods of the grid do not divide nfp')
        call mgrid_basis_init(grid_field%basis, grid%b, grid%nfp, grid%rmin, grid%rmax, &
            grid%zmin, grid%zmax, grid%unit_scale(), mgrid_degree, local)
        if (local /= 0) call fail('mgrid: invalid grid or mgrid_degree (1, 3 or 5)')
        call sf_mgrid_field_set_currents(grid_field, extcur(:grid%nextcur), local)
        if (local /= 0) call fail('mgrid: interpolant')
        call coil_alignment(sf, grid_field, align)
        if (align < 0) call sf_mgrid_field_set_currents(grid_field, -grid_field%extcur, local)
        allocate (coils, source=grid_field)
    end subroutine

    subroutine coil_alignment(sf, coils, align)
        type(sf_map_t), intent(in) :: sf
        class(sf_external_field_t), intent(in) :: coils
        real(dp), intent(out) :: align
        real(dp) :: x(3), b(3), jac, xc(3, sf%ntheta), bc(3, sf%ntheta), bp(3, sf%ntheta)
        integer :: i, local
        do i = 1, sf%ntheta
            call sf_map_point(sf, 1.0_dp, sf%theta(i), sf%phi(1), x, b, jac, local)
            xc(:, i) = [x(1)*cos(sf%phi(1)), x(1)*sin(sf%phi(1)), x(2)]
            bp(:, i) = [b(1)*cos(sf%phi(1)) - b(2)*sin(sf%phi(1)), &
                        b(1)*sin(sf%phi(1)) + b(2)*cos(sf%phi(1)), b(3)]
        end do
        call coils%field(xc, bc, local)
        align = sum(sum(bc*bp, dim=1)/(norm2(bc, dim=1)*norm2(bp, dim=1)))/sf%ntheta
    end subroutine

    subroutine direct_spline_fourier(sf, mp, nt)
        ! The direct flux map on the spline-Fourier basis
        ! (milca_spline_fourier_flux_map): u on the chart sf (the start map, or
        ! the solved inverse map with direct_chart = 'solved'), same elements,
        ! degree, modes and grid.
        type(sf_map_t), intent(inout) :: sf
        integer, intent(in) :: mp, nt
        type(sf_map_t) :: basis
        type(sf_map_report_t) :: sf_report
        type(sfu_map_t) :: fm
        type(sfu_report_t) :: report
        real(dp) :: current_edge, energy, mag, t0, t1, inverse, rz(2), u(2), du(2, 3)
        integer :: rate, count0, count1, i, j, k, local
        call system_clock(count0, rate)
        if (direct_chart == 'solved') then
            if (stationary) then
                call sf_pressure_continuation(sf, sf_report, solve_status)
            else
                call sf_map_solve(sf, tolerance, max_iterations, sf_report, solve_status, &
                    verbose=sf_verbose())
            end if
            if (solve_status /= SF_OK) call fail('spline_fourier: the chart solve did not converge')
            ! the free-boundary inverse map starts the direct map inside its Newton
            ! region; from the fixed-boundary chart the soft edge modes of u stall it
            if (free_boundary) call spline_fourier_free_boundary(sf, sf_report)
            print '(a,es24.15,a,i0)', 'direct: chart = solved inverse map, W ', &
                sf_report%energy, '  Newton ', sf_report%iterations
        else if (direct_chart /= 'initial') then
            error stop 'nested_equilibrium: direct_chart is initial or solved'
        end if
        call system_clock(count1)
        t0 = real(count1 - count0, dp)/rate
        call sf_map_init(basis, nfp, mp, nt, radial_elements, degree, angular_points(1), &
            angular_points(2), 0, status)
        if (status /= SF_OK) call fail('direct: basis')
        call sfu_init(fm, basis, sf, profile, phiedge, 1.0_dp, status)
        if (status /= SFU_OK) call fail('direct: chart')
        call sfu_start(fm)
        call sfu_solve(fm, tolerance, max_iterations, report, solve_status, verbose=sf_verbose())
        if (free_boundary .and. solve_status == SFU_OK) call direct_free_boundary(fm, sf, report)
        call system_clock(count1)
        t1 = real(count1 - count0, dp)/rate - t0
        if (solve_status /= SFU_OK) print '(a,i0)', 'direct: Newton status ', solve_status
        call sfu_energy(fm, energy, status, magnetic=mag)
        call sf_map_integrals(sf, volume, area, magnetic, kinetic, current_edge, status)
        magnetic = mag; kinetic = mag - energy
        ! inverse check on the solved chart: s(u(X(rho, theta, phi))) - rho^2
        inverse = -1
        if (direct_chart == 'solved') then
            inverse = 0
            do k = 0, 7
                do j = 0, 31
                    do i = 1, 20
                        call sfu_point(fm, i/20.0_dp, 2*pi*j/32, 2*pi*k/(8*nfp), u, du, local)
                        inverse = max(inverse, abs(sum(u**2) - (i/20.0_dp)**2))
                    end do
                end do
            end do
        end if
        raxis = 0
        do k = 0, 63
            call sfu_surface_point(fm, sf, 0.0_dp, 0.0_dp, 2*pi*k/(64*nfp), rz, local)
            if (local /= SFU_OK) call fail('direct: no zero of u (magnetic axis)')
            raxis = raxis + rz(1)/64
        end do
        print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,es24.15,a,f9.3,a,f9.3,a,es10.2)', 'direct: elements ', &
            radial_elements, '  degree ', degree, '  mpol ', mp, '  ntor ', nt, '  Newton ', &
            report%iterations, '  W ', energy, '  chart s ', t0, '  solve s ', t1, &
            '  max |s(u(X)) - rho^2| ', inverse
        print '(a,f8.3,a,f8.3,a,f8.3)', 'direct: seconds energy ', report%energy_s, '  Hessian ', &
            report%hessian_s, '  factor ', report%factor_s
        call result%create(run)
        call result%attribute('physical_model', trim(merge('free-boundary ', 'fixed-boundary', &
            free_boundary))//' nested ideal MHD, prescribed iota')
        call result%attribute('discretisation', 'spline_fourier')
        call result%attribute('direction', 'direct')
        call result%attribute('direct_chart', trim(direct_chart))
        call result%attribute('converged', merge('true ', 'false', solve_status == SFU_OK))
        call result%write('volume_p', volume, 'm^3', 'plasma volume')
        call result%write('aminor_p', sqrt(area/pi), 'm', 'sqrt of mean cross-section area / pi')
        call result%write('rmajor_p', volume/(2*pi*area), 'm', 'volume / (2 pi mean area)')
        call result%write('raxis_cc', raxis, 'm', 'toroidal mean of the axis major radius')
        call result%write('wb', magnetic/(4*pi**2), 'T^2 m^3', &
            'VMEC normalisation int B^2/2 dV / (2 pi)^2 (mu0 = 1)')
        call result%write('betatotal', kinetic/magnetic, '1', 'int p dV / int B^2/2 dV')
        call result%write('energy', energy, 'T^2 m^3', 'int (B^2/2 - mu0 p) dV')
        call result%write('force_residual', report%gradient/max(tiny(1.0_dp), &
            report%initial_gradient), '1', 'relative gradient l2')
        call result%write('iterations', real(report%iterations, dp), '1', 'Newton iterations')
        call result%write('inverse_check', inverse, '1', &
            'max |s(u(X(rho,theta,phi))) - rho^2| on the solved chart (-1: not computed)')
        call result%write('solve_seconds', t1, 's', 'direct map setup and Newton')
        call result%write('chart_seconds', t0, 's', 'chart solve (direct_chart = solved)')
        call result%close()
        call direct_export(fm, sf, energy, report, t0 + t1)
        if (solve_status /= SFU_OK) stop 1
    end subroutine

    subroutine direct_export(fm, sf, energy, report, seconds)
        ! MILCA_NESTED_EXPORT=DIR: axis, surfaces s = 0.25, 0.5, 1 (angle =
        ! arg u, the straight-field-line angle) and summary, as
        ! spline_fourier_export.
        type(sfu_map_t), intent(in) :: fm
        type(sf_map_t), intent(in) :: sf
        real(dp), intent(in) :: energy, seconds
        type(sfu_report_t), intent(in) :: report
        character(512) :: dir
        character(4), parameter :: levels(3) = ['0.25', '0.50', '1.00']
        real(dp), parameter :: svals(3) = [0.25_dp, 0.5_dp, 1.0_dp]
        real(dp) :: phi, bf(3), rz(2)
        integer :: length, uu, jj, q, l, st
        call get_environment_variable('MILCA_NESTED_EXPORT', dir, length)
        if (length == 0) return
        call execute_command_line('mkdir -p '//trim(dir))
        open (newunit=uu, file=trim(dir)//'/axis.txt', status='replace')
        write (uu, '(a)') '# phi R Z'
        do jj = 0, 63
            phi = 2*pi*jj/(nfp*64)
            call sfu_surface_point(fm, sf, 0.0_dp, 0.0_dp, phi, rz, st)
            write (uu, '(3es24.16)') phi, rz
        end do
        close (uu)
        do l = 1, 3
            open (newunit=uu, file=trim(dir)//'/surface_s'//levels(l)//'.txt', status='replace')
            write (uu, '(a)') '# phi angle R Z |B|'
            do jj = 0, 63
                phi = 2*pi*jj/(nfp*64)
                do q = 0, 127
                    call sfu_surface_point(fm, sf, svals(l), 2*pi*q/128, phi, rz, st, bf)
                    write (uu, '(5es24.16)') phi, 2*pi*q/128, rz, norm2(bf)
                end do
            end do
            close (uu)
        end do
        ! coordinate lines on phi = 0: rho = |u| and the straight-field-line
        ! angle arg u
        open (newunit=uu, file=trim(dir)//'/grid_phi0.txt', status='replace')
        write (uu, '(a)') '# rho angle R Z'
        do jj = 1, 20
            do q = 0, 255
                call sfu_surface_point(fm, sf, (jj/20.0_dp)**2, 2*pi*q/256, 0.0_dp, rz, st)
                if (st == SFU_OK) write (uu, '(4es24.16)') jj/20.0_dp, 2*pi*q/256, rz
            end do
        end do
        close (uu)
        open (newunit=uu, file=trim(dir)//'/summary.json', status='replace')
        write (uu, '(a,es24.16,a,i0,a,i0,a,f10.3,3a)') '{"energy_T2m3": ', energy, &
            ', "unknowns": ', count(.not. fm%fixed), ', "newton_steps": ', report%iterations, &
            ', "time_s": ', seconds, ', "converged": ', trim(merge('true ', 'false', &
            solve_status == SFU_OK)), '}'
        close (uu)
    end subroutine

    subroutine sf_pressure_continuation(sf, report, status)
        ! stationary = .true.: minimise at p = 0, then follow the branch of
        ! stationary points g(y(s), s) = 0 of p = s p_deck to s = 1 by Newton
        ! on g = 0 (sf_map_solve_stationary). A finite-pressure state that is
        ! a saddle of W (Mercier-unstable decks) is kept instead of being left
        ! along its unstable directions. Each stage starts from the exact
        ! tangent predictor y + ds dy/ds of the last state and may take 25
        ! Newton steps to 1e-6 (the final one to the tolerance). The pressure
        ! step halves on a failed stage and doubles (up to 1/4) after a fast
        ! one. report%negative is the inertia at the returned state.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(out) :: report
        integer, intent(out) :: status
        type(sf_map_report_t) :: stage
        real(dp), allocatable :: p0(:), y0(:, :, :), tangent(:, :, :), tangent0(:, :, :)
        real(dp) :: scale, step, gref, next, tol
        p0 = sf%pres
        sf%pres = 0
        call sf_map_solve(sf, tolerance, max_iterations, report, status, verbose=sf_verbose())
        gref = report%initial_gradient
        print '(a,i0,a,i0,es12.4)', 'spline_fourier stationary: p = 0 status ', status, &
            '  Newton ', report%iterations, report%gradient/gref
        if (status /= SF_OK) then
            sf%pres = p0
            return
        end if
        allocate (tangent, mold=sf%y)
        ! the tangent at p = 0 from the converged minimum
        call sf_map_solve_stationary(sf, tolerance, max_iterations, stage, status, &
            reference_gradient=gref, pressure_rate=p0, tangent=tangent)
        if (status /= SF_OK) then
            sf%pres = p0
            return
        end if
        scale = 0; step = 0.125_dp
        do while (scale < 1)
            y0 = sf%y
            tangent0 = tangent
            next = min(1.0_dp, scale + step)
            sf%y = y0 + (next - scale)*tangent0
            sf%pres = next*p0
            ! intermediate stages only have to stay on the branch
            tol = merge(tolerance, max(tolerance, 1e-6_dp), next >= 1)
            call sf_map_solve_stationary(sf, tol, min(max_iterations, 25), stage, status, &
                reference_gradient=gref, verbose=sf_verbose(), pressure_rate=p0, &
                tangent=tangent)
            if (status == SF_FOLDED) then
                ! the predictor folds: restart the stage from the last state
                sf%y = y0
                call sf_map_solve_stationary(sf, tol, min(max_iterations, 25), stage, &
                    status, reference_gradient=gref, verbose=sf_verbose(), &
                    pressure_rate=p0, tangent=tangent)
            end if
            report%iterations = report%iterations + stage%iterations
            report%factorizations = report%factorizations + stage%factorizations
            report%lambda_solves = report%lambda_solves + stage%lambda_solves
            report%folded_trials = report%folded_trials + stage%folded_trials
            report%indefinite_steps = report%indefinite_steps + stage%indefinite_steps
            report%energy_s = report%energy_s + stage%energy_s
            report%hessian_s = report%hessian_s + stage%hessian_s
            report%factor_s = report%factor_s + stage%factor_s
            report%fold_s = report%fold_s + stage%fold_s
            print '(a,f8.5,a,i0,a,i0,a,i0,a,i0)', 'spline_fourier stationary: p scale', &
                next, ' status ', status, '  Newton ', stage%iterations, &
                '  indefinite steps ', stage%indefinite_steps, '  negative directions ', &
                stage%negative
            if (status == SF_OK) then
                scale = next
                report%energy = stage%energy; report%gradient = stage%gradient
                report%indefinite = stage%indefinite
                report%negative = stage%negative
                report%inertia_reliable = stage%inertia_reliable
                if (stage%iterations <= 8) step = min(0.25_dp, 2*step)
            else
                sf%y = y0
                tangent = tangent0
                step = step/2
                if (step < 1.0_dp/1024) exit
            end if
        end do
        report%initial_gradient = gref
        sf%pres = p0
        if (scale < 1) status = SF_NOT_CONVERGED
    end subroutine

    function no_minimum(report) result(reason)
        ! the minimiser's diagnosis (sf_map_solve): no minimum, with the
        ! negative directions of the exact Hessian where it stopped
        type(sf_map_report_t), intent(in) :: report
        character(:), allocatable :: reason
        character(16) :: k
        write (k, '(i0)') report%negative
        reason = 'spline_fourier: no minimum, '//trim(k)//' negative directions'
        if (report%negative == 0) reason = reason//', the Newton step folds the map'
        reason = reason//' (stationary = .true. solves for the stationary point)'
    end function

    logical function sf_verbose()
        integer :: length
        call get_environment_variable('MILCA_SF_VERBOSE', length=length)
        sf_verbose = length > 0
    end function

    subroutine spline_fourier_export(sf, sf_report)
        ! MILCA_NESTED_EXPORT=DIR: the layout of benchmark_export (64 planes of
        ! one period; 128 angles on rho^2 = 0.25, 0.5 and the boundary).
        type(sf_map_t), intent(in) :: sf
        type(sf_map_report_t), intent(in) :: sf_report
        character(512) :: dir
        real(dp) :: x(3), b(3), jac, phi, v(10)
        integer :: length, u, j, q, l, local
        real(dp), parameter :: svals(3) = [0.25_dp, 0.5_dp, 1.0_dp]
        character(4), parameter :: names(3) = ['0.25', '0.50', '1.00']
        call get_environment_variable('MILCA_NESTED_EXPORT', dir, length)
        if (length == 0) return
        print '(a,i0,a,i0,a,i0,a,i0,a,f8.3,a,f8.3,a,f8.3)', 'benchmark: spline_fourier elements ', &
            sf%nelem, '  mpol ', sf%mpol, '  ntor ', sf%ntor, '  Newton ', sf_report%iterations, &
            '  seconds energy ', sf_report%energy_s, '  Hessian ', sf_report%hessian_s, &
            '  factor ', sf_report%factor_s
        call execute_command_line('mkdir -p '//trim(dir))
        open (newunit=u, file=trim(dir)//'/axis.txt', status='replace')
        write (u, '(a)') '# phi R Z'
        do j = 0, 63
            phi = 2*pi*j/(nfp*64)
            call sf_map_point(sf, 0.0_dp, 0.0_dp, phi, x, b, jac, local)
            write (u, '(3es24.16)') phi, x(1), x(2)
        end do
        close (u)
        do l = 1, 3
            open (newunit=u, file=trim(dir)//'/surface_s'//trim(names(l))//'.txt', &
                status='replace')
            write (u, '(a)') '# phi angle R Z |B|'
            do j = 0, 63
                phi = 2*pi*j/(nfp*64)
                do q = 0, 127
                    call sf_map_point(sf, sqrt(svals(l)), 2*pi*q/128, phi, x, b, jac, local)
                    write (u, '(5es24.16)') phi, 2*pi*q/128, x(1), x(2), norm2(b)
                end do
            end do
            close (u)
        end do
        ! the boundary on 256 x 128 points of one period with its tangents and
        ! field vector, the input of a virtual-casing evaluation of the field
        ! of the plasma current outside
        open (newunit=u, file=trim(dir)//'/boundary_field.txt', status='replace')
        write (u, '(a)') '# theta phi R Z R_theta R_phi Z_theta Z_phi B_R B_phi B_Z (m, T)'
        do j = 0, 127
            phi = 2*pi*j/(nfp*128)
            do q = 0, 255
                call sf_map_point(sf, 1.0_dp, 2*pi*q/256, phi, x, b, jac, local, v)
                write (u, '(11es24.16)') 2*pi*q/256, phi, v(1), v(5), v(3), v(4), v(7), &
                    v(8), b(1), b(2), b(3)
            end do
        end do
        close (u)
        ! coordinate lines on phi = 0: rho = sqrt(s) and the map's angle
        open (newunit=u, file=trim(dir)//'/grid_phi0.txt', status='replace')
        write (u, '(a)') '# rho angle R Z'
        do j = 1, 20
            do q = 0, 255
                call sf_map_point(sf, j/20.0_dp, 2*pi*q/256, 0.0_dp, x, b, jac, local)
                write (u, '(4es24.16)') j/20.0_dp, 2*pi*q/256, x(1), x(2)
            end do
        end do
        close (u)
        open (newunit=u, file=trim(dir)//'/summary.json', status='replace')
        write (u, '(a,es24.16,a,i0,a,i0,2a,2(a,es10.3),a)') '{"energy_T2m3": ', magnetic - kinetic, &
            ', "unknowns": ', count(.not. sf%fixed), ', "newton_steps": ', &
            sf_report%iterations, ', "converged": ', trim(merge('true ', 'false', &
            solve_status == SF_OK)), ', "boundary_correction_m": ', sf_report%boundary_step, &
            ', "newton_h": ', boundary_newton_h(sf_report), '}'
        close (u)
    end subroutine

    subroutine fail(reason)
        ! A state that cannot be solved or read back is a result, not a crash:
        ! write converged = false with the reason. The exit status tells
        ! scripts that there is no equilibrium.
        character(*), intent(in) :: reason
        print '(2a)', 'nested_equilibrium: ', reason
        call result%create(run)
        call result%attribute('physical_model', 'fixed-boundary nested ideal MHD')
        call result%attribute('converged', 'false')
        call result%attribute('failure', reason)
        call result%close()
        stop 1
    end subroutine

    subroutine benchmark_export()
        ! Diagnostic for cross-code benchmarks (benchmarks/flux-map-vs-vmec): with
        ! MILCA_NESTED_EXPORT=DIR the sizes, the force balance J X B - grad p
        ! on the measure of the flux map (milca_map_3d_force) are printed and
        ! axis.txt, surface_s0.25.txt, surface_s0.50.txt, surface_s1.00.txt,
        ! summary.json are written to DIR in the layout of
        ! benchmarks/label-qa/compare.py (64 cylindrical planes of one period,
        ! 128 reference angles).
        integer, parameter :: nout = 64, nray = 128
        real(dp), parameter :: levels(3) = [0.25_dp, 0.5_dp, 1.0_dp]
        character(4), parameter :: names(3) = ['0.25', '0.50', '1.00']
        character(512) :: dir
        type(flux_map_force_t) :: force
        real(dp) :: centre(2), direction(2), xi(2), point(3), values(EQ_VALUES), level, orientation
        real(dp) :: rays(2, nray)
        integer :: cells(nray)
        integer :: length, u, j, q, l, local, cell
        call get_environment_variable('MILCA_NESTED_EXPORT', dir, length)
        if (length == 0) return
        if (chart /= 'cylindrical') then
            print '(a)', 'benchmark: the export samples cylindrical planes, chart = cylindrical only'
            return
        end if
        print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,f5.1,a,i0,a,i0)', 'benchmark: degree ', degree, &
            '  boundary_nodes ', boundary_nodes, '  map_ntor ', ntor_level, '  cells ', &
            map%cells, '  coefficients ', map%ndof, '  unknowns ', count(.not. map%fixed), &
            '  sigma', map%sigma, '  Newton (first ladder) ', newton_total, &
            '  Newton (final solve) ', report%iterations
        orientation = benchmark_field_orientation()
        call map_3d_force(map, seed, flux_map_profiles, orientation, 10, force, local)
        if (local /= 0) call fail('benchmark: invalid map sample in force diagnostic')
        call flux_map_force_print(force, 'Lagrangian map')
        print '(a,5f10.3)', 'benchmark seconds: energy, Hessian, linear, symbolic, numeric ', &
            report%energy_s, report%hessian_s, report%factor_s, report%analysis_s, report%numeric_s
        print '(a,5i8)', 'benchmark counts: Hessians, factorizations, analyses, Krylov solves and steps ', &
            report%hessians, report%factorizations, report%analyses, report%krylov_solves, report%krylov_iterations
        call execute_command_line('mkdir -p '//trim(dir))
        centre = seed%centre
        open (newunit=u, file=trim(dir)//'/axis.txt', status='replace')
        write (u, '(a)') '# phi R Z'
        call locate(centre, cell, xi)
        if (cell == 0) error stop 'benchmark export: axis'
        do j = 0, nout - 1
            call map_3d_sample(map, seed, cell, xi, 2*pi*j/(nfp*nout), point, values, local)
            write (u, '(3es24.16)') point(3), point(1), point(2)
        end do
        close (u)
        do l = 1, 3
            level = levels(l)
            open (newunit=u, file=trim(dir)//'/surface_s'//names(l)//'.txt', status='replace')
            write (u, '(a)') '# phi angle R Z |B|'
            do q = 1, nray
                direction = seed%axes*[cos(2*pi*(q - 1)/nray), sin(2*pi*(q - 1)/nray)]
                if (l < 3) then
                    call locate(centre + sqrt(level)*direction, cells(q), rays(:, q))
                else
                    call mesh_edge(direction, cells(q), rays(:, q))
                end if
                if (cells(q) == 0) error stop 'benchmark export: surface point'
            end do
            do j = 0, nout - 1
                do q = 1, nray
                    call map_3d_sample(map, seed, cells(q), rays(:, q), 2*pi*j/(nfp*nout), &
                        point, values, local)
                    if (local /= 0) cycle
                    write (u, '(5es24.16)') point(3), 2*pi*(q - 1)/nray, point(1), point(2), &
                        norm2(values([EQ_BR, EQ_BZ, EQ_BPHI]))
                end do
            end do
            close (u)
        end do
        open (newunit=u, file=trim(dir)//'/summary.json', status='replace')
        ! the energy of the flux map and of the references: int (B^2/2 - mu0 p) dV
        write (u, '(a,es24.16,a,i0,a,i0,3a)') '{"energy_T2m3": ', magnetic - kinetic, &
            ', "unknowns": ', count(.not. map%fixed), ', "newton_steps": ', &
            max(newton_total, report%iterations), ', "converged": ', trim(merge('true ', 'false', converged)), '}'
        close (u)
    end subroutine

    subroutine mesh_edge(direction, cell, xi)
        ! The point of the reference mesh boundary on the ray from the centre
        ! along direction. The s = 1 surface is the image of the mesh boundary,
        ! which leaves the reference ellipse between the boundary nodes.
        real(dp), intent(in) :: direction(2)
        integer, intent(out) :: cell
        real(dp), intent(out) :: xi(2)
        real(dp) :: inside, outside, t, xi_t(2)
        integer :: k, cell_t
        inside = 0.5_dp; outside = 2
        call locate(seed%centre + inside*direction, cell, xi)
        if (cell == 0) return
        call locate(seed%centre + outside*direction, cell_t, xi_t)
        if (cell_t /= 0) then
            cell = 0
            return
        end if
        do k = 1, 60
            t = (inside + outside)/2
            call locate(seed%centre + t*direction, cell_t, xi_t)
            if (cell_t == 0) then
                outside = t
            else
                inside = t; cell = cell_t; xi = xi_t
            end if
        end do
    end subroutine

    real(dp) function benchmark_field_orientation() result(orientation)
        ! Match the frozen-in field independently of force balance.
        real(dp), parameter :: xi(2) = [0.3_dp, 0.2_dp], signs(2) = [1.0_dp, -1.0_dp]
        real(dp) :: b(3), j(3), f(3), point(3), values(EQ_VALUES), reference(3)
        real(dp) :: error(2), polarity(2), phi
        integer :: e, k, o, local

        error = 0
        do e = 1, map%cells, max(1, map%cells/50)
            do k = 0, 2
                phi = 2*pi*k/(nfp*3.7_dp)
                call map_3d_sample(map, seed, e, xi, phi, point, values, local)
                if (local /= 0) call fail('benchmark: cannot sample the frozen-in field')
                reference = values([EQ_BR, EQ_BPHI, EQ_BZ])
                do o = 1, 2
                    call map_3d_force_field(map, seed, flux_map_profiles, signs(o), e, xi, phi, b, j, f, local)
                    if (local /= 0) call fail('benchmark: force diagnostic requires a cylindrical chart')
                    if (e == 1 .and. k == 0) polarity(o) = sign(1.0_dp, b(2)*reference(2))
                    error(o) = max(error(o), norm2(polarity(o)*b - reference)/norm2(reference))
                end do
            end do
        end do
        print '(a,2es11.3)', 'benchmark field errors for the two orientations ', error
        o = minloc(error, dim=1)
        if (.not. error(o) < 1e-10_dp) call fail('benchmark: inconsistent magnetic field')
        orientation = signs(o)
    end function benchmark_field_orientation

    subroutine perturb_start()
        ! Diagnostic for convergence basins (benchmarks/flux-map-vs-vmec):
        ! MILCA_NESTED_START_SHIFT=d moves the interior of the start by
        ! d (1 - s) in R (the axis by d metres, the wall stays);
        ! MILCA_NESTED_START_ANGLE=a starts the boundary field-line angle with
        ! eta = a sin(theta) at the wall (the m = 1, n = 0 mode).
        character(64) :: value
        real(dp) :: shift, angle, s
        integer :: length, a, i
        call get_environment_variable('MILCA_NESTED_START_SHIFT', value, length)
        if (length > 0) then
            read (value, *) shift
            do a = 1, map%nodes
                if (map%boundary(a)) cycle
                s = sum(((map%reference(:, a) - seed%centre)/seed%axes)**2)
                map%x(1, 1, a) = map%x(1, 1, a) + shift*(1 - s)
            end do
        end if
        call get_environment_variable('MILCA_NESTED_START_ANGLE', value, length)
        if (length > 0 .and. map%nangle > 0) then
            read (value, *) angle
            do i = 1, size(map%angle_m)
                if (map%angle_m(i) == 1 .and. map%angle_n(i) == 0) map%angle(2*i) = angle
            end do
        end if
    end subroutine

    subroutine locate(y, cell, xi)
        ! cell and local coordinates of a reference point (0: not found)
        real(dp), intent(in) :: y(2)
        integer, intent(out) :: cell
        real(dp), intent(out) :: xi(2)
        integer :: e, local
        cell = 0
        do e = 1, map%cells
            call triangle_locate(map%reference(:, map%conn(:, e)), y, xi, local)
            if (local /= 0) cycle
            if (minval([xi, 1 - sum(xi)]) < -1e-10_dp) cycle
            cell = e
            return
        end do
    end subroutine

    subroutine flux_map_profiles(s, tau, gp, p)
        ! This force diagnostic needs only the first derivatives in s.
        real(dp), intent(in) :: s
        real(dp), intent(out) :: tau(3), gp(3), p(3)
        real(dp) :: iota_value, pressure_value, integral, iota_slope, pressure_slope

        call profile%evaluate(s, iota_value, pressure_value, integral, iota_slope, pressure_slope)
        tau = [phiedge/pi, 0.0_dp, 0.0_dp]
        gp = phiedge/(2*pi)*[iota_value, iota_slope, 0.0_dp]
        p = [pressure_value, pressure_slope, 0.0_dp]
    end subroutine

    subroutine mesh_ladder()
        ! Resolution ladder (docs/equilibrium-harness.md): each level starts from
        ! its own seed plus the correction of the solved coarser level and stops
        ! at the same absolute gradient relative to its uncorrected seed.
        steps = count(ladder_nodes > 0)
        do step = 1, steps + 1
            nodes = boundary_nodes; order = degree
            if (step <= steps) then
                nodes = ladder_nodes(step); order = ladder_degree(step)
            end if
            call ideal_seed_disk_mesh(mesh, nodes, order, status)
            if (status /= 0) error stop 'nested_equilibrium: disk mesh'
            call init_seed(status)
            if (status /= 0) call fail('the seed is not admitted (folded or invalid input)')
            reference = free_gradient()
            seed_x = map%x
            call perturb_start()
            if (step > 1) then
                call continue_fixed_level(coarse, coarse_seed)
            end if
            if (stationary .and. step == 1 .and. map%ntor > 0) then
                call tri_pressure_continuation()
            else
                call ideal_map_solve(map, tolerance, max_iterations, report, solve_status, &
                    reference_gradient=reference, stationary=stationary, verbose=talk_env(), &
                    model_agreement_damping=map%ntor > 0 .and. .not. prescribe_current)
            end if
            if (stationary .and. step <= steps .and. solve_status /= IDEAL_MAP_OK) &
                call fail('the coarse stationary solve did not converge')
            newton_total = newton_total + report%iterations
            coarse = map; coarse_seed = seed_x
        end do
    end subroutine

    subroutine tri_pressure_continuation()
        ! As sf_pressure_continuation: minimise at p = 0, then follow the
        ! stationary branch to the full pressure; the pressure step halves on
        ! a failed stage. Without it the stationary solve of a Mercier-unstable
        ! 3D deck (W7-X example of GVEC) stalls far from the branch.
        real(dp), allocatable :: p0(:, :), x0(:, :, :)
        real(dp) :: scale, stage_step
        integer :: total
        p0 = map%p
        map%p = 0
        call ideal_map_solve(map, tolerance, max_iterations, report, solve_status, &
            reference_gradient=reference, verbose=talk_env(), &
            model_agreement_damping=.not. prescribe_current)
        total = report%iterations
        print '(a,i0,a,i0)', 'stationary continuation: p = 0 status ', solve_status, &
            '  Newton ', report%iterations
        if (solve_status /= IDEAL_MAP_OK) then
            map%p = p0
            return
        end if
        scale = 0; stage_step = 0.25_dp
        do while (scale < 1)
            x0 = map%x
            map%p = min(1.0_dp, scale + stage_step)*p0
            call ideal_map_solve(map, tolerance, max_iterations, report, solve_status, &
                reference_gradient=reference, stationary=.true., verbose=talk_env())
            total = total + report%iterations
            print '(a,f8.5,a,i0,a,i0)', 'stationary continuation: p scale', &
                min(1.0_dp, scale + stage_step), ' status ', solve_status, '  Newton ', &
                report%iterations
            if (solve_status == IDEAL_MAP_OK) then
                scale = min(1.0_dp, scale + stage_step)
            else
                map%x = x0
                stage_step = stage_step/2
                if (stage_step < 1.0_dp/256) exit
            end if
        end do
        map%p = p0
        report%iterations = total
    end subroutine

    subroutine continue_fixed_level(start_map, start_seed)
        type(ideal_map_t), intent(in) :: start_map
        real(dp), intent(in) :: start_seed(:, :, :)
        integer :: local

        if (stationary) then
            ! A branch start needs both the solved geometry and the field angle.
            call ideal_map_prolong(map, start_map, local)
        else
            call ideal_map_prolong_correction(map, start_map, start_seed, local)
        end if
        if (local /= IDEAL_MAP_OK) call fail('the resolution level transfer failed')
    end subroutine

    subroutine free_boundary_setup()
        ! coil groups of the mgrid file and the coupling surface around the guess
        type(mgrid_t) :: grid
        real(dp), allocatable :: coils_inside(:, :)
        integer :: local
        if (degree < 2 .or. degree > 3) &
            call fail('the free boundary takes degree 2 or 3')
        call mgrid_read(trim(mgrid_file), grid, local, message)
        if (local /= 0) call fail('mgrid: '//trim(message))
        if (grid%nextcur > extcur_max) &
            call fail('mgrid: more coil groups than extcur holds')
        if (grid%kp > 1 .and. mod(nfp, grid%nfp) /= 0) &
            call fail('mgrid: the field periods of the grid do not divide nfp')
        call mgrid_basis_init(coil_basis, grid%b, grid%nfp, grid%rmin, grid%rmax, &
            grid%zmin, grid%zmax, grid%unit_scale(), mgrid_degree, local)
        if (local /= 0) call fail('mgrid: invalid grid or mgrid_degree (1, 3 or 5)')
        print '(a,3i5,a,i0,a,i0)', 'mgrid ir jz kp', grid%ir, grid%jz, grid%kp, &
            ', nfp ', grid%nfp, ', coil groups ', grid%nextcur
        call mgrid_current_nodes(coil_basis, extcur(:grid%nextcur), coils_inside)
        call fb_nested_geometry(boundary_input, nfp, coupling_margin, [grid%rmin, &
            grid%rmax, grid%zmin, grid%zmax], coils_inside, fb_centre, fb_axes, &
            fb_curve, margin_used, local, message)
        if (local /= 0) call fail(trim(message))
        fit_curve = fb_curve
        if (split_coils) then
            ! coils split off: Gamma_c only has to enclose the plasma current
            block
                real(dp) :: centre(2), axes(2), margin_wide
                real(dp), allocatable :: none(:, :)
                allocate (none(2, 0))
                call fb_nested_geometry(boundary_input, nfp, coupling_margin, [grid%rmin, &
                    grid%rmax, grid%zmin, grid%zmax], none, centre, axes, fb_curve, &
                    margin_wide, local, message)
                if (local /= 0) call fail(trim(message))
                print '(a,f6.3)', 'coils split off: coupling margin', margin_wide
            end block
        end if
        if (use_bem .or. split_coils .or. split_env() .or. &
            (use_x2 .and. ntor == 0)) then
            ! the fit holds on the coil-free region inside fit_curve
            call fb_nested_coil_flux(coil_basis, extcur(:grid%nextcur), fb_centre, &
                fit_curve, coil_flux, bem_f_vac, bem_f_spread, local)
            if (local /= 0) call fail('the coil flux fit inside Gamma_c failed')
            print '(a,es10.3,a,es12.4,a,es9.2)', 'coil flux fit misfit ', &
                coil_flux%misfit, ', F_vac (T m) ', bem_f_vac, ', R B_phi spread ', &
                bem_f_spread
        end if
        print '(a,2f9.4,a,2f8.4,a,f6.3)', 'reference disc centre', fb_centre, &
            ' half-widths', fb_axes, ', coupling margin', margin_used
        filament%source = fb_centre
        seed%profile = profile; seed%flux = phiedge
        seed%centre = fb_centre; seed%axes = fb_axes
        if (.not. profile%valid() .or. .not. single_signed()) &
            call fail('the frozen field needs an iota profile without zeros')
        circulation = 0
        if (prescribe_current) circulation = mu0*current_target(1.0_dp)
    end subroutine

    subroutine fb_level(nodes, first)
        ! Free boundary at the mesh of nodes boundary nodes and the current
        ! toroidal modes: coupling-surface operators and traces, the start
        ! from the guess (first) or from the solved level, and the solve.
        integer, intent(in) :: nodes
        logical, intent(in) :: first
        type(ideal_fb_t) :: next
        integer :: local
        seed%profile = profile
        if (use_bem) then
            call set_bem_orders(nodes)
            call bem_level(nodes, next)
        else if (use_x2) then
            call x2_level(nodes, next)
        else
            call shell_level(nodes, next)
        end if
        if (.not. next%f_vac > 0) call fail('the coil toroidal field is not positive;' &
            //' reverse extcur and the current for a negative toroidal flux')
        if (first) then
            call fb_nested_seed(next, boundary, fb_centre, fb_axes, local)
            if (local /= IDEAL_FB_OK) &
                call fail('the free-boundary seed is not admitted')
        else
            call fb_nested_transfer(next, fb, local)
            if (local /= IDEAL_FB_OK) call fail('the resolution level transfer failed')
            if (next%na0 > 0 .and. fb%na0 > 0) next%plasma%angle = fb%plasma%angle
        end if
        if (first .and. state_cached(next)) then
            call install_traces(next)
            call fb_nested_settle(next, local)
        else if (first) then
            if (prescribe_current) call seed_current(next)
            call interior_equilibrium(next)
            if (.not. prescribe_current) then
                ! prescribed iota: start from the circulation of the seeded plasma
                map = next%plasma
                circulation = mu0*edge_current(local)
                if (local /= 0) call fail('the edge current readback met a folded map')
                call install_traces(next)
            end if
            call fb_nested_settle(next, local)
            if (local /= IDEAL_FB_OK) &
                call fail('the free-boundary seed is not admitted')
            call state_store(next)
            if (split_env() .and. .not. (use_bem .or. use_x2)) call split_check(next)
        end if
        fb = next
        call fb_solve(max(tolerance, level_tolerance))
        block
            character(len=8) :: env
            integer :: n_env, st_env
            call get_environment_variable('MILCA_FB_FIRST_ONLY', env, n_env, st_env)
            if (first .and. st_env == 0 .and. n_env > 0) stop
        end block
    end subroutine

    logical function state_cached(next) result(found)
        type(ideal_fb_t), intent(inout) :: next
        character(len=512) :: path
        integer :: n_env, st_env, unit, io
        found = .false.
        call get_environment_variable('MILCA_FB_STATE', path, n_env, st_env)
        if (st_env /= 0 .or. n_env == 0) return
        inquire (file=trim(path), exist=found)
        if (.not. found) return
        open (newunit=unit, file=trim(path), form='unformatted', access='stream', &
            status='old', action='read', iostat=io)
        found = .false.
        if (io /= 0) return
        read (unit, iostat=io) next%plasma%x, next%plasma%b, next%plasma%p, circulation
        close (unit)
        found = io == 0
        if (found) print '(a)', 'state cache: loaded '//trim(path)
    end function

    subroutine state_store(next)
        type(ideal_fb_t), intent(in) :: next
        character(len=512) :: path
        integer :: n_env, st_env, unit
        logical :: there
        call get_environment_variable('MILCA_FB_STATE', path, n_env, st_env)
        if (st_env /= 0 .or. n_env == 0) return
        inquire (file=trim(path), exist=there)
        if (there) return
        open (newunit=unit, file=trim(path), form='unformatted', access='stream', &
            status='new', action='write')
        write (unit) next%plasma%x, next%plasma%b, next%plasma%p, circulation
        close (unit)
        print '(a)', 'state cache: stored '//trim(path)
    end subroutine

    logical function gauge_env()
        ! position gauge with the field angle; the transversal gauge of the
        ! seed interior is a testbed option only (it loses the edge current)
        integer :: n_env, st_env
        character(len=8) :: env
        call get_environment_variable('MILCA_TRANSVERSAL', env, n_env, st_env)
        gauge_env = .not. (st_env == 0 .and. n_env > 0)
    end function

    logical function split_env()
        integer :: n_env, st_env
        character(len=8) :: env
        call get_environment_variable('MILCA_SPLIT_CHECK', env, n_env, st_env)
        split_env = st_env == 0 .and. n_env > 0
    end function

    subroutine split_check(target)
        ! Reduced gradient (shell map, Phi~, multipliers exact at the plasma
        ! map) with the coil traces on Gamma_c against the coil split.
        type(ideal_fb_t), intent(in) :: target
        type(ideal_fb_t) :: one, two
        real(dp), allocatable :: g1(:), g2(:), d(:, :), l(:, :)
        real(dp) :: lag1, lag2
        integer :: local, np, k
        allocate (g1(target%n), g2(target%n))
        one = target
        two = target
        d = circulation*filament_drive; l = circulation*filament_load
        call ideal_fb_set_traces(two, d, l, target%f_vac, local)
        call ideal_fb_set_coil_split(two, coil_flux, local)
        if (local /= IDEAL_FB_OK) call fail('coil split set-up failed')
        do k = 1, 2
            call ideal_fb_solve_shell_map(one, local); call ideal_fb_solve_vacuum(one, local)
            call ideal_fb_solve_multipliers(one, local)
            call ideal_fb_solve_shell_map(two, local); call ideal_fb_solve_vacuum(two, local)
            call ideal_fb_solve_multipliers(two, local)
        end do
        call ideal_fb_gradient(one, g1, local, lag1)
        call ideal_fb_gradient(two, g2, local, lag2)
        np = target%np
        print '(a,4es12.4)', 'reduced plasma |g1| |g2| |g1-g2| cos:', norm2(g1(:np)), &
            norm2(g2(:np)), norm2(g1(:np) - g2(:np)), &
            dot_product(g1(:np), g2(:np))/(norm2(g1(:np))*norm2(g2(:np)))
        print '(a,2es12.4)', 'reduced rest |g1| |g2|:', norm2(g1(np+1:)), norm2(g2(np+1:))
        print '(a,2es22.14)', 'reduced L1 L2:', lag1, lag2
        call hvp_check(one, 'traces')
        call hvp_check(two, 'split ')
        call reduced_fd(one, 'traces')
        call reduced_fd(two, 'split ')
        stop
    end subroutine

    subroutine hvp_check(state, label)
        ! H v against the central difference of the gradient along v, per block.
        type(ideal_fb_t), intent(in) :: state
        character(*), intent(in) :: label
        type(ideal_fb_t) :: work
        integer, allocatable :: rp(:), ci(:)
        real(dp), allocatable :: val(:), v(:), hv(:), gp(:), gm(:), fd(:)
        real(dp) :: h
        integer :: i, p, local, np
        np = state%np
        work = state
        call ideal_fb_hessian(work, rp, ci, val)
        allocate (v(state%n), hv(state%n), gp(state%n), gm(state%n))
        v = [(sin(0.37_dp*i), i = 1, state%n)]
        v(np + 1:) = 0
        hv = 0
        do i = 1, state%n
            do p = rp(i), rp(i + 1) - 1
                hv(i) = hv(i) + val(p)*v(ci(p))
            end do
        end do
        h = 1.0e-6_dp
        call ideal_fb_step(work, v, h); call ideal_fb_gradient(work, gp, local)
        call ideal_fb_step(work, v, -2*h); call ideal_fb_gradient(work, gm, local)
        fd = (gp - gm)/(2*h)
        print '(a,a,2es12.4)', label, ' HVP plasma-direction: rel err plasma rows, rest rows', &
            norm2(fd(:np) - hv(:np))/norm2(fd(:np)), norm2(fd(np+1:) - hv(np+1:))/max(norm2(fd(np+1:)), 1e-300_dp)
    end subroutine

    subroutine reduced_fd(state, label)
        ! dE_red/dv by central differences (blocks re-solved) against g.v.
        type(ideal_fb_t), intent(in) :: state
        character(*), intent(in) :: label
        type(ideal_fb_t) :: work
        real(dp), allocatable :: v(:), g(:)
        real(dp) :: ep, em, e0, h
        integer :: i, local, np
        np = state%np
        allocate (v(state%n), g(state%n))
        v = 0
        v(:np) = [(sin(0.71_dp*i), i = 1, np)]
        work = state
        call ideal_fb_gradient(work, g, local, e0)
        do i = 4, 7
            h = 10.0_dp**(-i)
            work = state; call ideal_fb_step(work, v, h); call settle(work)
            call ideal_fb_gradient(work, g, local, ep)
            work = state; call ideal_fb_step(work, v, -h); call settle(work)
            call ideal_fb_gradient(work, g, local, em)
            work = state
            call ideal_fb_gradient(work, g, local, e0)
            print '(a,a,es9.1,2es16.8)', label, ' reduced dE/dv h, FD, g.v:', h, (ep - em)/(2*h), &
                dot_product(g(:np), v(:np))
        end do
    end subroutine

    subroutine settle(w)
        type(ideal_fb_t), intent(inout) :: w
        integer :: k, lo
        do k = 1, 2
            call ideal_fb_solve_shell_map(w, lo); call ideal_fb_solve_vacuum(w, lo)
            call ideal_fb_solve_multipliers(w, lo)
        end do
    end subroutine

    logical function talk_env()
        integer :: n_env, st_env
        character(len=8) :: env
        call get_environment_variable('MILCA_FB_TALK', env, n_env, st_env)
        talk_env = st_env == 0 .and. n_env > 0
    end function

    subroutine shell_level(nodes, next)
        ! shell to Gamma_c: mesh, per-n exterior and the coil traces
        integer, intent(in) :: nodes
        type(ideal_fb_t), intent(out) :: next
        real(dp), allocatable :: chain(:, :), d(:, :, :), l(:, :, :)
        real(dp) :: closure(1), f(1), spread(1)
        integer :: local
        call fb_nested_mesh(mesh, chain, fb_centre, fb_axes, fb_curve, nodes, degree, &
            local)
        if (local /= 0) call fail('the free-boundary mesh failed')
        seed%profile = profile
        call ideal_fb_init(next, mesh, chain, cylinder, seed, nfp, ntor_level, 0.0_dp, &
            circulation, local, nphi=max(1, 4*ntor_level + 1))
        if (local /= IDEAL_FB_OK) call fail('the free-boundary set-up failed')
        if (split_coils) then
            call ideal_fb_set_coil_split(next, coil_flux, local)
            if (local /= IDEAL_FB_OK) call fail('the coil split set-up failed')
            if (.not. any(abs(boundary(2:3, :, :)) > 0)) call ideal_fb_fix_vertical(next)
        else
            call ideal_fb_circuits_build(next, coil_basis, circuits, local)
            if (local /= IDEAL_FB_OK) &
                call fail('the coil field grid does not cover the coupling surface')
        end if
        allocate (d(next%nt, next%nmode, 1), l(next%nt, next%nmode, 1))
        call ideal_fb_drive_traces(next, filament, [1.0_dp], d, l, closure, f, spread, &
            local)
        if (local /= IDEAL_FB_OK) call fail('the plasma-current traces failed')
        filament_drive = d(:, :, 1); filament_load = l(:, :, 1)
        ! bound of the closure of the summed coil field: a coil inside Gamma_c
        ! (a toroidal current it encloses) shows as an n = 0 closure
        coil_closure = 0
        if (.not. split_coils) coil_closure = sum(abs(extcur(:circuits%ncircuit))*circuits%closure)
        call install_traces(next)
        print '(a,es12.4,a,es10.2,a,i0,a,i0)', 'F_vac (T m)', next%f_vac, &
            ', coil closure', coil_closure, ', unknowns ', next%n, ', modes ', &
            ntor_level
    end subroutine

    subroutine bem_level(nodes, next)
        ! sheet current on Gamma_p: the plasma mesh alone; an up-down
        ! symmetric deck (no rbs, zbc) holds the vertical position like
        ! VMEC with lasym = F
        integer, intent(in) :: nodes
        type(ideal_fb_t), intent(out) :: next
        integer :: local
        call fb_nested_plasma_mesh(mesh, fb_centre, fb_axes, nodes, degree, local)
        if (local /= 0) call fail('the plasma mesh failed')
        call ideal_fb_init_bem(next, mesh, cylinder, seed, nfp, bem_f_vac, &
            circulation, coil_flux, degree - 1, local, nphi=1)
        if (local /= IDEAL_FB_OK) call fail('the free-boundary set-up failed')
        if (.not. any(abs(boundary(2:3, :, :)) > 0)) call ideal_fb_fix_vertical(next)
        if (angle_mpol > 0 .and. ntor == 0) then
            call ideal_fb_enable_angle(next, angle_mpol, phiedge, fb_centre, fb_axes, local)
            if (local /= IDEAL_FB_OK) call fail('the field angle of the free boundary failed')
        end if
        print '(a,es12.4,a,i0)', 'F_vac (T m)', next%f_vac, ', unknowns ', next%n
    end subroutine

    subroutine x2_level(nodes, next)
        ! boundary integral equation on Gamma_p: the plasma mesh alone, the
        ! coil groups at extcur; an up-down symmetric axisymmetric deck holds
        ! the vertical position like VMEC with lasym = F
        integer, intent(in) :: nodes
        type(ideal_fb_t), intent(out) :: next
        real(dp), allocatable :: bc(:, :, :, :), bs(:, :, :, :)
        integer :: local, ncur
        call fb_nested_plasma_mesh(mesh, fb_centre, fb_axes, nodes, degree, local)
        if (local /= 0) call fail('the plasma mesh failed')
        ncur = coil_basis%nfield()
        ! axisymmetric: the exterior energy with the fitted coil flux
        if (ntor == 0) then
            call ideal_fb_init_nystrom(next, mesh, cylinder, seed, nfp, ntor_level, &
                coil_basis, extcur(:ncur), circulation, local, nphi=1, &
                coil_flux=coil_flux)
        else
            call ideal_fb_init_nystrom(next, mesh, cylinder, seed, nfp, ntor_level, &
                coil_basis, extcur(:ncur), circulation, local, &
                nphi=max(1, 4*ntor_level + 1))
        end if
        if (local /= IDEAL_FB_OK) call fail('the free-boundary set-up failed')
        ! R B_phi of the coils at the reference centre
        allocate (bc(3, 0:0, ncur, 1), bs(3, 0:0, ncur, 1))
        call coil_basis%sample(reshape(fb_centre, [2, 1]), nfp, 0, bc, bs, local)
        if (local /= IDEAL_FB_OK) call fail('the coil field does not cover the plasma')
        next%f_vac = fb_centre(1)*sum(extcur(:ncur)*bc(2, 0, :, 1))
        if (ntor_level == 0 .and. .not. any(abs(boundary(2:3, :, :)) > 0)) &
            call ideal_fb_fix_vertical(next)
        print '(a,es12.4,a,i0)', 'F_vac (T m)', next%f_vac, ', unknowns ', next%n
    end subroutine

    subroutine interior_equilibrium(target)
        ! The seed's interior in fixed-boundary equilibrium (position gauge,
        ! Gamma_p held), with a prescribed current matched there by the
        ! fixed-boundary Newton on iota: the free-boundary Newton then starts
        ! with the force imbalance on Gamma_p only and with the plasma's edge
        ! current equal to the vacuum circulation, instead of moving the whole
        ! plasma to relax the Winslow interior and a current sheet.
        type(ideal_fb_t), intent(inout) :: target
        integer :: local
        map = target%plasma
        ! transversal gauge with omega: the relabelling along the surfaces is a
        ! gauge instead of a soft material slide (18 instead of 43 free-boundary
        ! iterations at 48 boundary nodes; both gauges converge to the same
        ! volume under refinement)
        map%position_gauge = gauge_env()
        block
            character(len=16) :: env
            integer :: n_env, st_env
            call get_environment_variable('MILCA_GAUGE_WEIGHT', env, n_env, st_env)
            if (st_env == 0 .and. n_env > 0) read (env, *) map%gauge_weight
        end block
        seed%profile = profile
        call ideal_map_freeze(map, seed, local)
        if (local /= 0) call fail('the seed folded when frozen for its interior')
        reference = free_gradient()
        call ideal_map_solve(map, tolerance, max_iterations, report, local, &
            reference_gradient=reference)
        print '(a,i0,a,i0)', 'fixed-boundary interior of the seed: status ', local, &
            ', iterations ', report%iterations
        fb_solving = .false.
        if (prescribe_current) then
            solve_tolerance = tolerance
            call match_current(current_error)
        end if
        fb_solving = .true.
        target%plasma%x = map%x
        seed%profile = profile
        call ideal_map_freeze(target%plasma, seed, local)
        if (local /= 0) call fail('the seed folded when frozen with the matched iota')
    end subroutine

    subroutine seed_current(target)
        ! Iota of the seed matched to the prescribed current on the seed's
        ! geometry, where I(s_j) = A_j c_j + C_j is exact: the first solve then
        ! starts with the plasma current equal to the vacuum circulation.
        type(ideal_fb_t), intent(inout) :: target
        type(map_3d_loop_t), allocatable :: loops(:)
        real(dp), allocatable :: s(:), c(:), now(:), shifted(:)
        real(dp) :: unused1, unused2
        integer :: j, local, n
        n = iota_level
        s = iota_surfaces(n)
        allocate (loops(n), c(n), now(n), shifted(n))
        map = target%plasma
        do j = 1, n
            call map_3d_loop_setup(map, s(j), loops(j), local, elliptic=free_boundary)
            if (local /= 0) call fail('a current loop met a curved cell edge')
            call profile%evaluate(s(j), c(j), unused1, unused2)
        end do
        call set_iota(c); seed%profile = profile
        call measure(loops, now)
        call set_iota(c + 1); seed%profile = profile
        call measure(loops, shifted)
        do j = 1, n
            shifted(j) = c(j) + (current_target(s(j)) - now(j))/(shifted(j) - now(j))
        end do
        call set_iota(shifted)
        ! a seed whose current needs iota of both signs keeps its iota
        if (.not. single_signed()) call set_iota(c)
        seed%profile = profile
        call ideal_map_freeze(target%plasma, seed, local)
        if (local /= 0) call fail('the seed folded when frozen with the matched iota')
    end subroutine

    subroutine install_traces(target)
        ! vacuum traces: the coil groups at extcur plus the plasma current
        type(ideal_fb_t), intent(inout) :: target
        real(dp), allocatable :: d(:, :), l(:, :)
        real(dp) :: f
        integer :: k, local
        if (use_bem) then
            target%circulation = circulation
            call ideal_fb_bem_settle(target, local)
            if (local /= IDEAL_FB_OK) call fail('the sheet current is not finite')
            return
        end if
        if (use_x2) then
            target%circulation = circulation
            call ideal_fb_nystrom_settle(target, local)
            if (local /= IDEAL_FB_OK) call fail('the boundary integral equation failed')
            return
        end if
        d = circulation*filament_drive; l = circulation*filament_load; f = 0
        if (split_coils) f = bem_f_vac
        if (split_coils) then
            target%circulation = circulation
            call ideal_fb_set_traces(target, d, l, f, local)
            if (local /= IDEAL_FB_OK) call fail('the vacuum traces are not finite')
            return
        end if
        do k = 1, circuits%ncircuit
            d = d + extcur(k)*circuits%drive(:, :, k)
            l = l + extcur(k)*circuits%load(:, :, k)
            f = f + extcur(k)*circuits%f_vac(k)
        end do
        target%circulation = circulation
        call ideal_fb_set_traces(target, d, l, f, local)
        if (local /= IDEAL_FB_OK) call fail('the vacuum traces are not finite')
    end subroutine

    subroutine fb_solve(target)
        ! Newton on the free-boundary residual to the relative residual target.
        ! A solve that stalls has driven its Levenberg damping up; it is
        ! restarted from its last state with the damping reset while each
        ! restart lowers the residual by at least a quarter.
        real(dp), intent(in) :: target
        real(dp) :: last
        integer :: restart
        last = huge(1.0_dp)
        do restart = 0, 20
            call ideal_fb_solve(fb, 0.1_dp*target, max_iterations, fb_report, &
                solve_status, verbose=talk_env(), residual_tolerance=target)
            if (solve_status == IDEAL_FB_OK .or. solve_status == IDEAL_FB_FOLDED) exit
            if (.not. fb_report%residual < 0.75_dp*last) exit
            last = fb_report%residual
        end do
        map = fb%plasma
        print '(a,i0,a,i0,a,es10.3)', 'free-boundary solve: status ', solve_status, &
            ', iterations ', fb_report%iterations, ', residual ', fb_report%residual
    end subroutine

    subroutine match_circulation(error)
        ! Prescribed iota: the vacuum circulation c equals mu0 times the edge
        ! current of the solved plasma, so that no current sheet remains on
        ! Gamma_p. error: the relative change of c in the last update.
        ! The edge current responds to c through the plasma position with a
        ! gain near -1, so the fixed point c = mu0 I(c) is found by secants.
        real(dp), intent(out) :: error
        real(dp) :: defect, previous_c, previous_defect, next_c
        integer :: k, local
        error = 0
        previous_c = 0; previous_defect = 0
        do k = 1, max_current_iterations
            defect = mu0*edge_current(local) - circulation
            if (local /= 0) call fail('the edge current readback met a folded map')
            error = abs(defect)/max(abs(circulation + defect), tiny(1.0_dp))
            print '(a,i3,a,es12.4,a,es10.3)', 'circulation iteration ', k, ': ', &
                circulation, ' T m, relative defect ', error
            current_iterations = k
            if (error <= current_tolerance) exit
            next_c = circulation + defect
            if (k > 1 .and. abs(defect - previous_defect) > 0) next_c = circulation &
                - defect*(circulation - previous_c)/(defect - previous_defect)
            previous_c = circulation; previous_defect = defect
            circulation = next_c
            call install_traces(fb)
            call fb_solve(tolerance)
        end do
    end subroutine

    subroutine fb_current_jacobian(c, loops, measured, jacobian)
        ! current_jacobian with the free-boundary response: dg/dc_k on all
        ! unknowns (plasma rows only) and dx_k = -K^-1 dg/dc_k from the
        ! slide-gauged KKT matrix K of the solved state (ideal_fb_sensitivity).
        real(dp), intent(in) :: c(:), measured(:)
        type(map_3d_loop_t), intent(in) :: loops(:)
        real(dp), intent(out) :: jacobian(:, :)
        real(dp), allocatable :: rhs(:, :), dx(:, :), plus(:), minus(:), x0(:, :, :)
        real(dp), allocatable :: step(:, :, :)
        real(dp) :: ip(size(c)), im(size(c)), e(size(c)), h, length
        integer :: k, local, n
        n = size(c)
        allocate (rhs(fb%n, n), dx(fb%n, n), plus(fb%n), minus(fb%n))
        call set_iota(c + 1)
        seed%profile = profile
        call measure(loops, ip)
        jacobian = 0
        do k = 1, n
            jacobian(k, k) = ip(k) - measured(k)
        end do
        do k = 1, n
            e = 0; e(k) = 1
            call fb_frozen_gradient(c + e, plus)
            call fb_frozen_gradient(c - e, minus)
            rhs(:, k) = -(plus - minus)/2
        end do
        call fb_frozen_gradient(c, plus)
        call ideal_fb_sensitivity(fb, rhs, dx, local)
        if (local /= IDEAL_FB_OK) &
            call fail('the free-boundary sensitivity solve failed')
        map = fb%plasma
        x0 = map%x
        length = maxval(maxval(map%reference, dim=2) - minval(map%reference, dim=2))
        allocate (step(2, fb%nmode, fb%plasma%nodes))
        do k = 1, n
            step = reshape(dx(:fb%np, k), shape(step))
            h = 1e-6_dp*length/max(maxval(abs(step)), tiny(1.0_dp))
            map%x(1:2, :, :) = x0(1:2, :, :) + h*step
            call measure(loops, ip)
            map%x(1:2, :, :) = x0(1:2, :, :) - h*step
            call measure(loops, im)
            jacobian(:, k) = jacobian(:, k) + (ip - im)/(2*h)
        end do
        map%x = x0
    end subroutine

    subroutine fb_frozen_gradient(c, gradient)
        ! free-boundary residual with the plasma frozen at the iota values c
        real(dp), intent(in) :: c(:)
        real(dp), intent(out) :: gradient(:)
        integer :: local
        call set_iota(c)
        seed%profile = profile
        call ideal_map_freeze(fb%plasma, seed, local)
        if (local /= 0) call fail('the map folded when frozen in the current Jacobian')
        call ideal_fb_gradient(fb, gradient, local)
        if (local /= IDEAL_FB_OK) &
            call fail('the free-boundary residual met a folded map')
    end subroutine


    logical function single_signed()
        ! the seed's admission rule: iota without zeros on [0, 1]
        real(dp) :: value, first, unused1, unused2
        integer :: a
        call profile%evaluate(0.0_dp, first, unused1, unused2)
        single_signed = abs(first) > tiny(1.0_dp)
        do a = 1, 128
            call profile%evaluate(a/128.0_dp, value, unused1, unused2)
            single_signed = single_signed .and. value*first > 0
        end do
    end function

    real(dp) function min_abs_iota()
        ! smallest |iota| on the grid of the seed's iota admission
        real(dp) :: value, unused1, unused2
        integer :: a
        min_abs_iota = huge(1.0_dp)
        do a = 0, 128
            call profile%evaluate(a/128.0_dp, value, unused1, unused2)
            min_abs_iota = min(min_abs_iota, abs(value))
        end do
    end function

    subroutine raise_mesh(confirmed)
        ! mesh levels at the current toroidal modes until mesh_error is below
        ! mesh_tolerance; confirmed when the first refinement already is
        logical, intent(out) :: confirmed
        integer :: k, steps
        real(dp) :: last
        confirmed = .false.
        steps = 0; last = huge(1.0_dp)
        do k = 1, size(mesh_nodes)
            if (mesh_nodes(k) <= boundary_nodes) cycle
            call next_level(mesh_nodes(k), ntor_level)
            call refine_folded()
            mesh_error = change()
            steps = steps + 1
            print '(a,i4,a,es10.3)', 'boundary nodes ', boundary_nodes, ': mesh error ', &
                mesh_error
            if (iota_vanishes .or. mesh_error <= mesh_tolerance) exit
            ! a change that does not shrink is limited by another resolution
            if (mesh_error >= last) exit
            last = mesh_error
        end do
        ! a ladder at its finest level has nothing left to confirm
        confirmed = steps == 0 .or. (steps == 1 .and. mesh_error <= mesh_tolerance)
    end subroutine

    subroutine raise_modes(confirmed)
        ! toroidal levels + 2 at the current mesh until fourier_error is below
        ! fourier_tolerance; confirmed when the first one already is
        logical, intent(out) :: confirmed
        integer :: steps
        real(dp) :: last
        confirmed = .false.
        steps = 0; last = huge(1.0_dp)
        do while (ntor_level + 2 <= nmax)
            call next_level(boundary_nodes, ntor_level + 2)
            call refine_folded()
            fourier_error = change()
            steps = steps + 1
            print '(a,i3,a,es10.3)', 'toroidal modes ', ntor_level, ': fourier error ', &
                fourier_error
            if (iota_vanishes .or. fourier_error <= fourier_tolerance) exit
            ! a change that does not shrink is limited by another resolution
            if (fourier_error >= last) exit
            last = fourier_error
        end do
        ! a ladder at its finest level has nothing left to confirm
        confirmed = steps == 0 .or. (steps == 1 .and. fourier_error <= fourier_tolerance)
    end subroutine

    subroutine raise_iota(confirmed)
        ! iota polynomials of 2 more nodes on the solved map until iota_error is
        ! below iota_tolerance; confirmed when the first one already is
        logical, intent(out) :: confirmed
        integer :: steps
        real(dp) :: last
        confirmed = .false.
        steps = 0; last = huge(1.0_dp)
        do while (iota_level + 2 <= iota_nodes_max)
            previous_observed = observed
            iota_level = iota_level + 2
            call finish_level()
            call refine_folded()
            iota_error = change()
            steps = steps + 1
            print '(a,i3,a,es10.3)', 'iota nodes ', iota_level, ': iota error ', iota_error
            if (iota_vanishes .or. iota_error <= iota_tolerance) exit
            ! a change that does not shrink is limited by another resolution
            if (iota_error >= last) exit
            last = iota_error
        end do
        ! a ladder at its finest level has nothing left to confirm
        confirmed = steps == 0 .or. (steps == 1 .and. iota_error <= iota_tolerance)
    end subroutine

    subroutine next_level(nodes_next, modes_next)
        ! seed at the new resolution plus the correction of the solved level
        integer, value :: nodes_next
        integer, intent(in) :: modes_next
        logical :: continued
        ! a folded level is neither a reference for the change nor a start
        continued = .not. level_folded
        if (continued) then
            previous_map = map; previous_observed = observed
            if (allocated(seed_x)) previous_seed = seed_x
        end if
        boundary_nodes = nodes_next; ntor_level = modes_next
        call set_toroidal_level(ntor_level)
        if (free_boundary) then
            call fb_level(boundary_nodes, .false.)
            call finish_level()
            return
        end if
        call ideal_seed_disk_mesh(mesh, boundary_nodes, degree, status)
        if (status /= 0) error stop 'nested_equilibrium: disk mesh'
        call init_seed(status)
        if (status /= 0) call fail('the seed of a resolution level is not admitted')
        reference = free_gradient()
        seed_x = map%x
        if (continued) then
            call continue_fixed_level(previous_map, previous_seed)
        end if
        call ideal_map_solve(map, tolerance, max_iterations, report, solve_status, &
            reference_gradient=reference, stationary=stationary, verbose=talk_env(), &
            model_agreement_damping=map%ntor > 0 .and. .not. prescribe_current)
        call finish_level()
        ! The energy sees the map only at its quadrature points, and the
        ! continued start can reach a stationary point that folds between
        ! them (ideal_map_prolong_correction); the level is solved again from
        ! its injective Winslow seed.
        if (continued .and. level_folded) then
            print '(a,i4,a,i3,a)', 'boundary nodes ', boundary_nodes, ', toroidal modes ', &
                ntor_level, ': the continued map folds, solving from the seed'
            call init_seed(status)
            if (status /= 0) call fail('the seed of a resolution level is not admitted')
            reference = free_gradient()
            seed_x = map%x
            call ideal_map_solve(map, tolerance, max_iterations, report, solve_status, &
                reference_gradient=reference, stationary=stationary, verbose=talk_env(), &
                model_agreement_damping=map%ntor > 0 .and. .not. prescribe_current)
            call finish_level()
        end if
    end subroutine

    subroutine refine_folded()
        ! A level whose map folds at the volume-integral points does not
        ! resolve the map. A fold on a plane of the energy's toroidal
        ! quadrature lies between in-plane points and asks for a finer mesh;
        ! a fold only between those planes asks for more toroidal modes,
        ! whose 4 ntor + 1 planes follow. Each such level starts from its seed.
        logical :: in_plane
        do while (level_folded)
            in_plane = folds_on_energy_planes()
            print '(a,i4,a,i3,a,a)', 'boundary nodes ', boundary_nodes, ', toroidal modes ', &
                ntor_level, ': the solved map folds ', &
                merge('on a plane of the energy quadrature        ', &
                'between the planes of the energy quadrature', in_plane)
            if (in_plane) then
                if (.not. automatic_mesh .or. boundary_nodes >= mesh_nodes(size(mesh_nodes))) &
                    call fail('the solved map folds between the in-plane quadrature points' &
                    //' at the finest admitted mesh')
                call next_level(minval(mesh_nodes, mask=mesh_nodes > boundary_nodes), ntor_level)
            else
                if (.not. automatic_ntor .or. ntor_level + 2 > nmax) &
                    call fail('the solved map folds between the planes of the energy' &
                    //' quadrature at the most admitted toroidal modes')
                call next_level(boundary_nodes, ntor_level + 2)
            end if
        end do
    end subroutine

    logical function folds_on_energy_planes()
        ! a fold at the volume-integral points of a plane of the energy's
        ! toroidal quadrature
        integer, parameter :: nq = 8
        real(dp) :: x(nq), w(nq), xi(2), jac, magnetic, pressure, radius, along
        integer :: e, i, j, k, local
        call gauss_legendre(nq, x, w)
        x = (x + 1)/2
        folds_on_energy_planes = .true.
        do e = 1, map%cells
            do k = 1, map%nphi
                do j = 1, nq
                    do i = 1, nq
                        xi = [x(i)*(1 - x(j)), x(j)]
                        call chart_point(e, xi, map%phi(k), [0.0_dp, 0.0_dp], jac, magnetic, &
                            pressure, radius, along, local)
                        if (local /= 0) return
                    end do
                end do
            end do
        end do
        folds_on_energy_planes = .false.
    end function

    subroutine finish_level()
        ! the prescribed current and the observables of the solved level
        current_error = 0; current_iterations = 0; solve_tolerance = tolerance
        if (prescribe_current) then
            call match_current(current_error)
        else if (free_boundary) then
            call match_circulation(current_error)
        end if
        call observe(observed)
    end subroutine

    real(dp) function change()
        ! wb relative, raxis/aminor_p and iota on axis and edge
        change = max(abs(observed(1)/previous_observed(1) - 1), &
            maxval(abs(observed(2:) - previous_observed(2:))))
    end function

    subroutine set_bem_orders(nodes)
        !! Quadrature of the plasma-boundary single layer by mesh: at 16
        !! boundary nodes near/far Gauss orders 4/3 and 8 graded radial points
        !! leave the exact Solov'ev free boundary unchanged against 8/6/20
        !! (3.50e-4 against 3.48e-4 in volume) at 60 % of the time; finer
        !! meshes take the higher orders so the quadrature stays below the
        !! plasma discretisation.
        integer, intent(in) :: nodes
        character(16) :: env
        integer :: venv
        if (nodes > 0 .and. nodes <= 24) then
            sl_near_order = 4; sl_far_order = 3; sl_radial_n = 8
        else if (nodes > 0 .and. nodes <= 48) then
            sl_near_order = 6; sl_far_order = 4; sl_radial_n = 12
        else
            sl_near_order = 8; sl_far_order = 6; sl_radial_n = 20
        end if
        call get_environment_variable('MILCA_BEM_ORDERS', env, status=venv)
        if (venv == 0) read (env, *) sl_near_order, sl_far_order, sl_radial_n
        call get_environment_variable('MILCA_STEP_CAP', env, status=venv)
        if (venv == 0) read (env, *) step_cap_fraction
    end subroutine set_bem_orders

    subroutine reseed_loop(nodes, steps)
        !! Seeds again from the solved boundary at this mesh until wb and the
        !! axis change by less than reseed_tolerance between seeds (at most
        !! steps seeds).
        integer, intent(in) :: nodes, steps
        call observe(reseed_seen)
        level_tolerance = seed_tolerance
        do reseed_step = 1, steps
            call reseed_from_solution(reseed_move)
            if (reseed_move < reseed_tolerance) exit
            call fb_level(nodes, .true.)
            reseed_last = reseed_seen
            call observe(reseed_seen)
            ! wb relative, the axis relative to the minor radius
            reseed_change = max(abs(reseed_seen(1)/reseed_last(1) - 1), &
                                abs(reseed_seen(2) - reseed_last(2)))
            print '(a,i2,a,es10.3,a,es10.3)', 'reseed', reseed_step, &
                ': boundary moved', reseed_move, ', wb and axis changed', reseed_change
            if (reseed_change < reseed_tolerance) exit
        end do
        level_tolerance = 0
        call fb_solve(tolerance)
    end subroutine reseed_loop

    subroutine reseed_from_solution(move)
        !! The solved plasma boundary (its boundary nodes) as the new seed:
        !! least-squares Fourier series of R and Z in the geometric angle about
        !! the nodes' centroid (cosines of R, sines of Z; all four when the
        !! deck is up-down asymmetric), at most reseed_modes and half the
        !! nodes. move: the largest change of a node's seed position against
        !! the previous seed, relative to the minor radius.
        real(dp), intent(out) :: move
        real(dp), allocatable :: x(:, :), th(:), a(:, :), b(:, :), sv(:), work(:), old(:, :)
        real(dp) :: c(2), radius, value
        integer :: nb, i, m, mm, ncol, rank, info, lwork, a_node
        logical :: asym
        interface
            subroutine dgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, info)
                import :: dp
                integer, intent(in) :: m, n, nrhs, lda, ldb, lwork
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                real(dp), intent(out) :: s(*), work(*)
                real(dp), intent(in) :: rcond
                integer, intent(out) :: rank, info
            end subroutine dgelss
        end interface
        nb = count(fb%plasma%boundary)
        allocate (x(2, nb), th(nb))
        i = 0
        do a_node = 1, fb%plasma%nodes
            if (.not. fb%plasma%boundary(a_node)) cycle
            i = i + 1
            x(:, i) = fb%plasma%x(1:2, 1, a_node)
        end do
        c = sum(x, 2)/nb
        th = atan2(x(2, :) - c(2), x(1, :) - c(1))
        radius = sqrt(maxval(sum((x - spread(c, 2, nb))**2, 1)))
        asym = any(abs(boundary_input(2:3, :, :)) > 0)
        mm = min(reseed_modes, nb/2 - 1)
        ncol = mm + 1
        if (asym) ncol = 2*mm + 1
        allocate (a(nb, ncol), b(max(nb, ncol), 2), sv(ncol))
        do i = 1, nb
            a(i, 1:mm + 1) = cos([(m*th(i), m=0, mm)])
            if (asym) a(i, mm + 2:) = sin([(m*th(i), m=1, mm)])
        end do
        b(:nb, 1) = x(1, :)
        b(:nb, 2) = x(2, :)
        ! R in cosines (and sines), Z in sines (and cosines): two fits
        allocate (old(2, nb))
        do i = 1, nb
            old(:, i) = seed_point(th(i))
        end do
        lwork = -1
        allocate (work(1))
        call dgelss(nb, ncol, 1, a, nb, b(:, 1), max(nb, ncol), sv, -1.0_dp, rank, work, &
                    lwork, info)
        lwork = int(work(1))
        deallocate (work)
        allocate (work(lwork))
        block
            real(dp), allocatable :: ar(:, :), az(:, :), bz(:)
            ar = a
            call dgelss(nb, ncol, 1, ar, nb, b(:, 1), max(nb, ncol), sv, -1.0_dp, rank, &
                        work, lwork, info)
            ! Z: sines first (m = 1..mm), then cosines when asymmetric
            allocate (az(nb, ncol))
            do i = 1, nb
                az(i, 1) = 0
                az(i, 1:mm) = sin([(m*th(i), m=1, mm)])
                if (asym) az(i, mm + 1:) = cos([(m*th(i), m=0, mm)])
            end do
            bz = b(:, 2)
            call dgelss(nb, merge(ncol, mm, asym), 1, az, nb, bz, max(nb, ncol), sv, &
                        -1.0_dp, rank, work, lwork, info)
            deallocate (boundary_input)
            mpol = mm
            allocate (boundary_input(4, -ntor:ntor, 0:mpol), source=0.0_dp)
            boundary_input(1, 0, 0:mm) = b(1:mm + 1, 1)
            boundary_input(4, 0, 1:mm) = bz(1:mm)
            if (asym) then
                boundary_input(2, 0, 1:mm) = b(mm + 2:2*mm + 1, 1)
                boundary_input(3, 0, 0:mm) = bz(mm + 1:2*mm + 1)
            end if
        end block
        call set_toroidal_level(ntor_level)
        move = 0
        do i = 1, nb
            value = norm2(seed_point(th(i)) - old(:, i))
            move = max(move, value)
        end do
        move = move/radius
    end subroutine reseed_from_solution

    function seed_point(theta) result(p)
        !! (R, Z) of the present seed boundary at the angle theta (n = 0).
        real(dp), intent(in) :: theta
        real(dp) :: p(2)
        integer :: m
        p = 0
        do m = 0, ubound(boundary_input, 3)
            p(1) = p(1) + boundary_input(1, 0, m)*cos(m*theta) + boundary_input(2, 0, m)*sin(m*theta)
            p(2) = p(2) + boundary_input(3, 0, m)*cos(m*theta) + boundary_input(4, 0, m)*sin(m*theta)
        end do
    end function seed_point

    subroutine set_toroidal_level(modes)
        ! boundary padded with zero coefficients up to the map's modes
        integer, intent(in) :: modes
        integer :: local
        if (allocated(boundary)) deallocate (boundary)
        if (chart == 'deck') then
            ! the frame turns with the curve: the sections need the map's modes
            call deck_boundary_to_chart(boundary_input, ntor, nfp, deck_frame, deck_mpol, &
                modes, boundary, local)
            if (local /= 0) call fail('the boundary does not convert to the deck chart')
            return
        end if
        allocate (boundary(4, -modes:modes, 0:mpol), source=0.0_dp)
        boundary(:, -ntor:ntor, :) = boundary_input
    end subroutine

    subroutine observe(values)
        ! wb (relative), raxis relative to the minor radius, iota on axis and edge
        real(dp), intent(out) :: values(4)
        real(dp) :: v, a, w, k, r, i0, i1, unused1, unused2
        integer :: local
        call integrals(v, a, w, k, local)
        level_folded = local /= 0
        values = 0
        if (level_folded) return
        call axis_radius(r, local)
        if (local /= 0) call fail('the magnetic axis was not found')
        call profile%evaluate(0.0_dp, i0, unused1, unused2)
        call profile%evaluate(1.0_dp, i1, unused1, unused2)
        values = [w, r/sqrt(a/pi), i0, i1]
    end subroutine

    subroutine match_current(error)
        ! Prescribed enclosed toroidal current I(s), matched pointwise at the
        ! iota_level Chebyshev-Gauss surfaces s_j, which exclude the axis.
        ! Iota is the polynomial through its values c_j there, each level
        ! starting from the previous iota at the s_j. On a fixed map B on the
        ! surface s depends on iota(s) only, so I(s_j) = A_j c_j + C_j; with
        ! the map in equilibrium Newton solves F(c) = I(s; x(c), c) - I_target
        ! = 0 with dF/dc = diag(A) + (dI/dx) dx/dc, dx/dc = -H^-1 dg/dc
        ! (current_jacobian). error: the iota increment of the last step.
        real(dp), intent(out) :: error
        type(map_3d_loop_t), allocatable :: loops(:)
        real(dp), allocatable :: s(:), c(:), target(:), measured(:), step(:, :)
        real(dp), allocatable :: jacobian(:, :)
        real(dp), allocatable :: c0(:)
        real(dp) :: unused1, unused2, tau
        type(toroidal_profile_t) :: previous
        type(ideal_map_t) :: map0
        type(ideal_fb_t) :: fb0
        integer :: j, k, local, n, info, sign_attempt
        integer, allocatable :: pivot(:)
        n = iota_level
        s = iota_surfaces(n)
        allocate (loops(n), c(n), target(n), measured(n), step(n, 1), jacobian(n, n), &
            pivot(n))
        do j = 1, n
            call map_3d_loop_setup(map, s(j), loops(j), local, elliptic=free_boundary)
            if (local /= 0) call fail('a current loop met a curved cell edge')
            target(j) = current_target(s(j))
            call profile%evaluate(s(j), c(j), unused1, unused2)
        end do
        ! the map in equilibrium with the represented iota
        call set_iota(c)
        call resolve(local)
        if (local /= 0) call fail('the map folded when frozen with the represented iota')
        c0 = c; map0 = map
        if (fb_solving) fb0 = fb
        k = 0
        sign_attempt = 1
        do
            call measure(loops, measured)
            if (fb_solving) then
                call fb_current_jacobian(c, loops, measured, jacobian)
            else
                call current_jacobian(c, loops, measured, jacobian)
            end if
            step(:, 1) = target - measured
            call dgesv(n, 1, jacobian, n, pivot, step, n, info)
            if (info /= 0) call fail('the current Jacobian is singular')
            error = maxval(abs(step(:, 1)))
            print '(a,i3,a,es10.3)', 'current iteration ', k, ': iota increment ', error
            if (error <= current_tolerance .or. k == max_current_iterations) then
                ! a loosely solved map is solved fully and the step taken again
                if (solve_tolerance <= tolerance .or. k == max_current_iterations) exit
                solve_tolerance = tolerance
                if (fb_solving) then
                    call fb_solve(solve_tolerance)
                else
                    call ideal_map_solve(map, solve_tolerance, max_iterations, report, &
                        solve_status, reference_gradient=reference)
                end if
                cycle
            end if
            k = k + 1
            current_iterations = k
            ! The frozen map admits iota of one sign only (docs/ideal-seed-3d.md).
            ! A step may reverse that sign on every surface; one that would
            ! make iota change sign is halved until iota keeps one sign, which
            ! holds for a short enough step from the admitted c.
            previous = profile
            tau = 1
            do
                call set_iota(c + tau*step(:, 1))
                if (single_signed() .or. tau < epsilon(1.0_dp)) exit
                tau = tau/2
            end do
            if (tau < 1) print '(a,es10.3)', 'current iteration: step scaled by ', tau
            c = c + tau*step(:, 1)
            ! Iota within current_tolerance of zero has no resolved sign. The
            ! admitted iota form two components, iota > 0 and iota < 0, and
            ! the damped steps stay in one, so the other is searched from the
            ! mirrored start before the match is given up.
            if (.not. single_signed() .or. min_abs_iota() <= current_tolerance) then
                profile = previous
                print '(a,es10.3,a)', 'current iteration: the matched iota comes within ', &
                    current_tolerance, ' of zero'
                if (sign_attempt == 2) then
                    iota_vanishes = .true.
                    print '(a)', 'current iteration: on both signs, which the frozen map' &
                        //' does not admit'
                    exit
                end if
                sign_attempt = 2
                print '(a)', 'current iteration: starting from the iota of the other sign'
                c = -c0; map = map0
                if (fb_solving) fb = fb0
                call set_iota(c)
                solve_tolerance = tolerance
                call resolve(local)
                if (local /= 0) call fail('the map folded when frozen with the mirrored iota')
                cycle
            end if
            ! intermediate maps need only the accuracy of the iota increment
            solve_tolerance = max(tolerance, min(1e-4_dp, 1e-3_dp*error))
            call resolve(local)
            if (local /= 0) call fail('the map folded when frozen with the updated iota')
        end do
    end subroutine

    subroutine current_jacobian(c, loops, measured, jacobian)
        ! dI(s_j)/dc_k of the map in equilibrium. Fixed map: I(s_j) is affine in
        ! c_j alone, so one shift of every c by 1 gives the exact diagonal A.
        ! The energy gradient is quadratic in c, so dg/dc_k from the unit steps
        ! +-e_k is exact; the map's response dx_k = -H^-1 dg/dc_k
        ! (ideal_map_sensitivity) enters through a central difference of the
        ! loop integrals along dx_k, whose O(h^2) error changes only the rate of
        ! convergence, not the matched current.
        real(dp), intent(in) :: c(:), measured(:)
        type(map_3d_loop_t), intent(in) :: loops(:)
        real(dp), intent(out) :: jacobian(:, :)
        real(dp), allocatable :: dg(:, :), dx(:, :), plus(:), minus(:), x0(:, :, :)
        real(dp), allocatable :: angle0(:)
        real(dp) :: ip(size(c)), im(size(c)), e(size(c)), h, length
        integer :: k, local, n, ncoef
        n = size(c)
        ncoef = size(map%x)
        allocate (dg(map%ndof, n), dx(map%ndof, n), plus(map%ndof), minus(map%ndof))
        call set_iota(c + 1)
        seed%profile = profile
        call measure(loops, ip)
        jacobian = 0
        do k = 1, n
            jacobian(k, k) = ip(k) - measured(k)
        end do
        do k = 1, n
            e = 0; e(k) = 1
            call frozen_gradient(c + e, plus)
            call frozen_gradient(c - e, minus)
            dg(:, k) = (plus - minus)/2
        end do
        ! the map frozen with c again for its Hessian and the loop integrals
        call frozen_gradient(c, plus)
        call ideal_map_sensitivity(map, dg, dx, local)
        if (local /= 0) call fail('the map sensitivity solve failed')
        x0 = map%x
        if (map%nangle > 0) angle0 = map%angle
        length = maxval(maxval(map%reference, dim=2) - minval(map%reference, dim=2))
        do k = 1, n
            h = 1e-6_dp*length/max(maxval(abs(dx(:ncoef, k))), tiny(1.0_dp))
            call displace(x0, angle0, h, dx(:, k))
            call measure(loops, ip)
            call displace(x0, angle0, -h, dx(:, k))
            call measure(loops, im)
            jacobian(:, k) = jacobian(:, k) + (ip - im)/(2*h)
        end do
        map%x = x0
        if (map%nangle > 0) map%angle = angle0
    end subroutine

    subroutine frozen_gradient(c, gradient)
        ! energy gradient of the fixed map frozen with the iota values c
        real(dp), intent(in) :: c(:)
        real(dp), intent(out) :: gradient(:)
        real(dp) :: energy
        integer :: local
        call set_iota(c)
        seed%profile = profile
        call ideal_map_freeze(map, seed, local)
        if (local /= 0) call fail('the map folded when frozen in the current Jacobian')
        call ideal_map_energy(map, map%x, energy, local, gradient)
        if (local /= 0) call fail('the energy met a folded map in the current Jacobian')
    end subroutine

    subroutine displace(x0, angle0, t, direction)
        ! map coefficients and field-line angle moved by t along direction
        real(dp), intent(in) :: x0(:, :, :), t, direction(:)
        real(dp), allocatable, intent(in) :: angle0(:)
        integer :: ncoef
        ncoef = size(x0)
        map%x = x0 + t*reshape(direction(:ncoef), shape(x0))
        if (map%nangle > 0) map%angle = angle0 + t*direction(ncoef + 1:)
    end subroutine

    subroutine measure(loops, values)
        ! enclosed toroidal current (A) through the loops
        type(map_3d_loop_t), intent(in) :: loops(:)
        real(dp), intent(out) :: values(:)
        integer :: j, local
        do j = 1, size(loops)
            values(j) = map_3d_loop_integral(map, seed, loops(j), local)/mu0
            if (local /= 0) call fail('the current readback met a folded map')
        end do
    end subroutine

    subroutine sf_harmonic_start(sf)
        ! the projected per-plane Winslow map, which needs no axis and folds
        ! only through the projection (milca_spline_fourier_start)
        type(sf_map_t), intent(inout) :: sf
        real(dp) :: bound
        integer :: local, count0, count1, rate
        logical :: folded
        call system_clock(count0, rate)
        call sf_map_harmonic_start(sf, local)
        if (local /= SF_OK) call fail('spline_fourier: a section has no harmonic map')
        call sf_map_fold_check(sf, folded, bound)
        call system_clock(count1)
        print '(a,f7.2,a,es9.2)', 'spline_fourier: harmonic start map of every section in ', &
            real(count1 - count0, dp)/rate, ' s, Jacobian bound ', bound
        if (folded) call fail('spline_fourier: the projected harmonic start map folds; raise ' &
            //'radial_elements, map_mpol or map_ntor')
    end subroutine

    subroutine sf_guess_axis(sf, nt, raxis_n, zaxis_n)
        ! Per plane the point x0 that maximises min_theta (x_b - x0) x x_b',
        ! the Jacobian of the straight interpolation from x0 to the boundary
        ! x_b, on a 41 x 41 grid over the section and a 21 x 21 grid around
        ! the best node, then the cos and sin(-n nfp phi) coefficients of the axis.
        type(sf_map_t), intent(in) :: sf
        integer, intent(in) :: nt
        real(dp), intent(out) :: raxis_n(0:nt), zaxis_n(0:nt)
        integer, parameter :: ntheta = 128, ngrid = 41, nfine = 21
        real(dp) :: rb(ntheta), zb(ntheta), rt(ntheta), zt(ntheta), x(3), b(3), jac
        real(dp) :: r0(4*nt + 4), z0(4*nt + 4), phi, lo(2), hi(2), best, c(2), h(2), worst, orient
        integer :: np, i, j, k, a, local
        np = 4*nt + 4
        do j = 1, np
            phi = 2*pi*(j - 1)/(nfp*np)
            do i = 1, ntheta
                call sf_map_point(sf, 1.0_dp, 2*pi*(i - 1)/ntheta, phi, x, b, jac, local)
                rb(i) = x(1); zb(i) = x(2)
            end do
            rt = (cshift(rb, 1) - cshift(rb, -1))*ntheta/(4*pi)
            zt = (cshift(zb, 1) - cshift(zb, -1))*ntheta/(4*pi)
            orient = sign(1.0_dp, sum(rb*zt - zb*rt))
            lo = [minval(rb), minval(zb)]; hi = [maxval(rb), maxval(zb)]
            best = -huge(1.0_dp); c = 0.5_dp*(lo + hi)
            h = (hi - lo)/(ngrid - 1)
            do a = 1, 2
                k = merge(ngrid, nfine, a == 1)
                block
                    real(dp) :: base(2), trial(2)
                    integer :: p, q
                    base = merge(lo, c - h*(k - 1)/2, a == 1)
                    do p = 0, k - 1
                        do q = 0, k - 1
                            trial = base + h*[p, q]
                            worst = orient*minval((rb - trial(1))*zt - (zb - trial(2))*rt)
                            if (worst > best) then
                                best = worst; c = trial
                            end if
                        end do
                    end do
                end block
                h = 2*h/(nfine - 1)
            end do
            r0(j) = c(1); z0(j) = c(2)
        end do
        do k = 0, nt
            raxis_n(k) = 2*sum(r0*cos(k*2*pi*[(j - 1, j = 1, np)]/np))/np
            zaxis_n(k) = -2*sum(z0*sin(k*2*pi*[(j - 1, j = 1, np)]/np))/np
        end do
        raxis_n(0) = raxis_n(0)/2; zaxis_n(0) = 0
    end subroutine

    logical function vacuum_deck()
        ! zero pressure and a prescribed current that vanishes everywhere
        vacuum_deck = all(pressure == 0) .and. all(pressure_values == 0) .and. &
            prescribe_current .and. all(current == 0) .and. all(current_values == 0)
    end function

    subroutine sf_match_current(sf, sf_report, free)
        ! Prescribed enclosed toroidal current on the spline-Fourier map:
        ! iota is the polynomial through its values c_j at the Chebyshev-Gauss
        ! surfaces s_j (iota_nodes, 6 if not given), and F_j(c) = I(s_j) -
        ! I_target(s_j) = 0 is solved by Broyden's method on the map in
        ! equilibrium, from the exact fixed-map Jacobian diag(dI_j/diota_j)
        ! (sf_map_enclosed_current). Every step solves the map again, with the
        ! free boundary when free.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        logical, intent(in) :: free
        real(dp), allocatable :: s(:), c(:), target(:), measured(:), slope(:), g(:), g_old(:)
        real(dp), allocatable :: jac(:, :), step(:, :), dc(:)
        real(dp) :: unused1, unused2, error, full_tolerance, scale
        integer :: n, j, k, info, local, start_mpol
        integer, allocatable :: pivot(:)
        logical :: inexact
        n = merge(6, iota_nodes, iota_nodes < 2)
        full_tolerance = tolerance; inexact = .false.
        ! the gradient scale of the cold solve: a warm one starts near
        ! equilibrium, and relative to its own small gradient the free
        ! boundary that follows chased the roundoff floor (CTH-like deck)
        scale = sf_report%initial_gradient
        s = iota_surfaces(n)
        allocate (c(n), target(n), measured(n), slope(n), g(n), g_old(n), jac(n, n), step(n, 1), &
            dc(n), pivot(n))
        do j = 1, n
            target(j) = current_target(s(j))
            call profile%evaluate(s(j), c(j), unused1, unused2)
        end do
        call set_iota(c)
        call sf_map_set_profiles(sf, profile, phiedge)
        error = huge(1.0_dp)
        do k = 0, max_current_iterations
            if (k > 0) then
                if (free) then
                    ! warm from the last free boundary: no coarse start again.
                    ! The solve is only as tight as the last iota step asks
                    ! (1e-2 of it, at most 1e-4), and a full one, once the
                    ! step is within current_tolerance, ends the loop (else
                    ! it ran on to steps of 1e-8). The current misfit is no
                    ! measure: against a zero target 0.4 A gave 1e-4, and the
                    ! loop circled at 0.4 A.
                    start_mpol = free_mpol_start; free_mpol_start = 0
                    tolerance = max(full_tolerance, min(1e-4_dp, 1e-2_dp*error))
                    if (error <= current_tolerance) tolerance = full_tolerance
                    inexact = tolerance > full_tolerance
                    call spline_fourier_free_boundary(sf, sf_report)
                    tolerance = full_tolerance
                    free_mpol_start = start_mpol
                else
                    call sf_map_solve(sf, tolerance, max_iterations, sf_report, solve_status, &
                        verbose=sf_verbose(), gradient_scale=scale)
                    if (solve_status == SF_FOLDED) call fail('spline_fourier: the map folds ' &
                        //'with the iota of the prescribed current')
                end if
            end if
            do j = 1, n
                call sf_map_enclosed_current(sf, sqrt(s(j)), measured(j), slope(j), local)
                if (local /= SF_OK) call fail('spline_fourier: enclosed current')
            end do
            g = measured - target
            if (k == 0) then
                jac = 0
                do j = 1, n
                    jac(j, j) = slope(j)
                end do
            else
                ! Broyden's update from the last step dc
                jac = jac + matmul(reshape(g - g_old - matmul(jac, dc), [n, 1]), &
                    reshape(dc, [1, n]))/dot_product(dc, dc)
            end if
            current_iterations = k
            current_error = error
            if (error <= current_tolerance .and. .not. inexact) exit
            step(:, 1) = -g
            block
                real(dp) :: a(n, n)
                a = jac
                call dgesv(n, 1, a, n, pivot, step, n, info)
            end block
            if (info /= 0) call fail('spline_fourier: the current Jacobian is singular')
            dc = step(:, 1)
            error = maxval(abs(dc))
            print '(a,i3,a,es10.3,a,es10.3)', 'spline_fourier current iteration ', k, &
                ': largest current misfit (A) ', maxval(abs(g)), ', iota increment ', error
            g_old = g
            c = c + dc
            call set_iota(c)
            call sf_map_set_profiles(sf, profile, phiedge)
        end do
        if (error > current_tolerance) print '(a)', 'spline_fourier: the prescribed current ' &
            //'is not matched within max_current_iterations'
        iota_level = n
    end subroutine

    subroutine set_iota(c)
        ! the polynomial through the values c at the Chebyshev-Gauss surfaces,
        ! stored by its values and slopes on store_knots uniform knots
        real(dp), intent(in) :: c(:)
        real(dp) :: t(store_knots), value(store_knots), slope(store_knots)
        real(dp) :: w(size(c)), dw(size(c))
        integer :: k
        do k = 1, store_knots
            t(k) = real(k - 1, dp)/(store_knots - 1)
            call lagrange_weights(size(c), t(k), iota_surfaces(size(c)), w)
            call lagrange_deriv_weights(size(c), t(k), iota_surfaces(size(c)), dw)
            value(k) = dot_product(w, c); slope(k) = dot_product(dw, c)
        end do
        call profile%set_hermite_iota(t, value, slope)
    end subroutine

    pure function iota_surfaces(n) result(x)
        ! Chebyshev-Gauss surfaces, which exclude the axis
        integer, intent(in) :: n
        real(dp) :: x(n)
        integer :: k
        x = [((1 - cos((2*k - 1)*pi/(2*n)))/2, k=1, n)]
    end function

    real(dp) function current_target(t)
        ! prescribed enclosed toroidal current (A) at normalised toroidal flux t
        real(dp), intent(in) :: t
        real(dp) :: unused, extra
        integer :: k
        if (current_type == 'hermite') then
            call hermite_profile_evaluate(profile_knots(:n_knots), current_values(:n_knots), &
                current_slopes(:n_knots), t, current_target, unused)
        else
            current_target = sum(current*t**[(k, k=0, kmax)])
        end if
        if (allocated(bootstrap_knots)) then
            call hermite_profile_evaluate(bootstrap_knots, bootstrap_values, bootstrap_slopes, &
                t, extra, unused)
            current_target = current_target + extra
        end if
    end function

    subroutine admit_axisymmetric_current()
        ! On an axisymmetric boundary Ampere's law on the surface s gives
        ! mu0 I(s) = psi'(s) K(s) with K(s) = oint |grad s|/R dl > 0 and K ~ s
        ! near the axis, so iota = psi'/Phi' has the zeros of I(s)/s: a zero of
        ! I on (0, 1] or I'(0) = 0 makes iota vanish, which the frozen map does
        ! not admit. Sampled on the grid of the seed's iota admission.
        real(dp) :: slope, value
        integer :: a
        character(16) :: at
        slope = current_slope_axis()
        if (.not. abs(slope) > 0) call fail('on an axisymmetric boundary the prescribed' &
            //' current has dI/ds = 0 on the axis, so iota vanishes there, which the' &
            //' frozen map does not admit')
        do a = 1, 128
            value = current_target(a/128.0_dp)
            if (value*slope > 0) cycle
            write (at, '(f8.5)') a/128.0_dp
            call fail('on an axisymmetric boundary the prescribed current changes sign' &
                //' or vanishes by s = '//trim(adjustl(at))//', so iota does, which the' &
                //' frozen map does not admit')
        end do
    end subroutine

    real(dp) function current_slope_axis()
        ! dI/ds at s = 0 of the prescribed current
        real(dp) :: h, unused
        if (current_type == 'hermite') then
            h = profile_knots(2) - profile_knots(1)
            call seed_hermite_profile_jvp(-profile_knots(1)/h, h, current_values(1), &
                current_slopes(1), current_values(2), current_slopes(2), 1.0_dp, 0.0_dp, &
                0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, current_slope_axis, unused)
            current_slope_axis = current_slope_axis/h
        else
            current_slope_axis = current(1)
        end if
    end function

    subroutine init_seed(status)
        integer, intent(out) :: status

        ! every plane from the Winslow map of its cross-section
        if (angle_mpol >= 0) then
            call ideal_seed_3d_init(map, seed, mesh, boundary, nfp, phiedge, profile, &
                status, angle_mpol=angle_mpol, winslow=.true., chart=map_chart)
        else
            call ideal_seed_3d_init(map, seed, mesh, boundary, nfp, phiedge, profile, &
                status, winslow=.true., chart=map_chart)
        end if
        map%parallel_damping = parallel_damping
    end subroutine

    subroutine resolve(local)
        ! freeze the new iota on the solved map and solve again
        integer, intent(out) :: local
        seed%profile = profile
        if (fb_solving) then
            call ideal_map_freeze(fb%plasma, seed, local)
            if (local /= 0) return
            call fb_solve(solve_tolerance)
            return
        end if
        call ideal_map_freeze(map, seed, local)
        if (local /= 0) return
        ! the same absolute target as the first solve, relative to its seed
        call ideal_map_solve(map, solve_tolerance, max_iterations, report, solve_status, &
            reference_gradient=reference)
    end subroutine

    real(dp) function free_gradient()
        ! l2 norm of the free reduced energy gradient of the current map
        real(dp), allocatable :: gradient(:), reduced(:)
        real(dp) :: energy
        integer :: local
        allocate (gradient(map%ndof), reduced(map%nred))
        call ideal_map_energy(map, map%x, energy, local, gradient)
        if (local /= 0) call fail('the energy met a folded map')
        call ideal_map_reduce(map, gradient, reduced)
        where (map%fixed) reduced = 0
        free_gradient = norm2(reduced)
    end function

    logical function kind_ok(kind)
        character(*), intent(in) :: kind
        kind_ok = kind == 'power_series' .or. kind == 'hermite'
    end function

    integer function last(c)
        ! highest nonzero coefficient, at least the constant
        real(dp), intent(in) :: c(0:)
        do last = ubound(c, 1), 1, -1
            if (c(last) /= 0) return
        end do
    end function

    subroutine chart_point(e, xi, phi, tangent, jac, magnetic, pressure, radius, along, status)
        ! The solved map at master point xi of cell e and angle phi-hat, in any
        ! chart: jac = dV/d(xi, phi-hat), magnetic = B^2/2 jac, the pressure,
        ! the major radius and along = B . dX/dxi tangent. The energy density
        ! at p = 0 is |DX b|^2/(2 mu0 J) and its b-gradient DX^T B/mu0.
        integer, intent(in) :: e
        real(dp), intent(in) :: xi(2), phi, tangent(2)
        real(dp), intent(out) :: jac, magnetic, pressure, radius, along
        integer, intent(out) :: status
        real(dp) :: q(3), d(3, 3), ref(2), g(2, 2), chi, cg(2), b3, dcg(2), db3, b(3), &
                    pos(3), d1(3, 3), d2(3, 3, 3), d3(3, 3, 3, 3), gv(12), gb(3)
        status = 1
        call map_3d_coordinates(map, e, xi, phi, q, d, ref, g)
        call seed%evaluate(ref, chi, cg, b3, pressure)
        call ideal_seed_3d_angle_density(map, seed, ref, phi, dcg, db3)
        cg = matmul(transpose(g), cg + dcg)
        b = [-cg(2), cg(1), (b3 + db3)*(g(1, 1)*g(2, 2) - g(1, 2)*g(2, 1))]
        call map%chart%jet(q, pos, d1, d2, d3)
        call ideal_point_gradient_jets(d1, d2, d3, d, b, 0.0_dp, map%mu0, map%sigma, &
            magnetic, jac, gv)
        call ideal_point_field_gradient_jets(d1, d2, d3, d, b, 0.0_dp, map%mu0, map%sigma, gb)
        radius = hypot(pos(1), pos(2))
        along = map%mu0*dot_product(gb(1:2), tangent)
        if (.not. (jac > 0 .and. radius > 0)) return
        if (.not. all(ieee_is_finite([magnetic, along]))) return
        status = 0
    end subroutine

    subroutine integrals(volume, area, magnetic, kinetic, status)
        ! Gauss-Legendre on the collapsed reference triangle and the trapezoidal
        ! rule in phi, exact for the periodic Fourier dependence of the map.
        real(dp), intent(out) :: volume, area, magnetic, kinetic
        integer, intent(out) :: status
        integer, parameter :: nq = 8
        real(dp) :: x(nq), w(nq), xi(2), weight, phi, jac, sums(4), density, pressure, &
                    radius, along
        integer :: e, i, j, k, nphi, failed, local
        call gauss_legendre(nq, x, w)
        x = (x + 1)/2; w = w/2
        nphi = max(16, 4*map%ntor + 4)
        sums = 0; failed = 0
        !$omp parallel do collapse(2) schedule(static) &
        !$omp private(e,i,j,k,xi,weight,phi,jac,density,pressure,radius,along,local) &
        !$omp reduction(+:sums,failed)
        do e = 1, map%cells
            do k = 0, nphi - 1
                phi = 2*pi*k/(nfp*nphi)
                do j = 1, nq
                    do i = 1, nq
                        xi = [x(i)*(1 - x(j)), x(j)]
                        weight = w(i)*w(j)*(1 - x(j))
                        call chart_point(e, xi, phi, [0.0_dp, 0.0_dp], jac, density, &
                            pressure, radius, along, local)
                        failed = failed + local
                        if (local /= 0) cycle
                        sums = sums + weight*[jac, jac/radius, density, jac*pressure]
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        status = failed
        ! mean cross-section area = int dV/R / (2 pi)
        volume = 2*pi*sums(1)/nphi; area = sums(2)/nphi
        magnetic = 2*pi*sums(3)/nphi; kinetic = 2*pi*sums(4)/nphi
    end subroutine

    real(dp) function edge_current(status)
        ! (1/mu0) oint B.dl along the discrete wall at phi = 0, the enclosed
        ! toroidal current; Gauss-Legendre on every wall edge
        integer, intent(out) :: status
        integer, parameter :: ng = 8
        real(dp) :: centre(2), radius(2), xi(2)
        real(dp) :: corner(2, 3)
        real(dp) :: x(ng), w(ng), q(3), d(3, 3), ref(2), g(2, 2), tangent(2), along
        real(dp) :: sense, jac, density, pressure, major
        integer :: k, e, local, i, a
        centre = (maxval(map%reference, dim=2) + minval(map%reference, dim=2))/2
        radius = (maxval(map%reference(1, :)) - minval(map%reference(1, :)))/2
        ! the free boundary's reference disc is an ellipse
        if (free_boundary) radius = (maxval(map%reference, dim=2) &
            - minval(map%reference, dim=2))/2
        edge_current = 0; status = 1
        corner = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 3])
        call gauss_legendre(ng, x, w)
        x = (x + 1)/2; w = w/2
        do e = 1, map%cells
            do i = 1, 3
                a = mod(i, 3) + 1
                if (.not. (map%boundary(map%conn(i, e)) .and. map%boundary(map%conn(a, e)))) cycle
                ! a wall edge, not a chord between two wall nodes
                call map_3d_coordinates(map, e, (corner(:, i) + corner(:, a))/2, 0.0_dp, q, d, ref, g)
                if (abs(norm2((ref - centre)/radius) - 1) > 1e-3_dp) cycle
                tangent = corner(:, a) - corner(:, i)
                sense = sign(1.0_dp, (ref(1) - centre(1))*dot_product(g(2, :), tangent) &
                    - (ref(2) - centre(2))*dot_product(g(1, :), tangent))
                do k = 1, ng
                    xi = corner(:, i) + x(k)*tangent
                    call chart_point(e, xi, 0.0_dp, tangent, jac, density, pressure, major, &
                        along, local)
                    if (local /= 0) return
                    edge_current = edge_current + sense*w(k)*along
                end do
            end do
        end do
        edge_current = edge_current/mu0
        status = 0
    end function

    subroutine axis_radius(raxis, status)
        ! image of the centre of the reference disc (the label's O-point),
        ! averaged over the cylindrical angle
        real(dp), intent(out) :: raxis
        integer, intent(out) :: status
        real(dp) :: centre(2), xi(2), q(3), d(3, 3), ref(2), g(2, 2), weight, dphi
        real(dp) :: pos(3), d1(3, 3), d2(3, 3, 3), d3(3, 3, 3, 3), tangent(3)
        integer :: e, k, nphi, local
        centre = (maxval(map%reference, dim=2) + minval(map%reference, dim=2))/2
        status = 1
        do e = 1, map%cells
            call triangle_locate(map%reference(:, map%conn(:, e)), centre, xi, local)
            if (local /= 0) cycle
            if (minval([xi, 1 - sum(xi)]) < -1e-10_dp) cycle
            nphi = max(16, 4*map%ntor + 4)
            ! mean over the cylindrical angle, which the map displaces:
            ! dphi_cyl/dphi-hat = (X1 dX2 - X2 dX1)/R^2 along the axis
            raxis = 0; weight = 0
            do k = 0, nphi - 1
                call map_3d_coordinates(map, e, xi, 2*pi*k/(nfp*nphi), q, d, ref, g)
                call map%chart%jet(q, pos, d1, d2, d3)
                tangent = matmul(d1, d(:, 3))
                dphi = (pos(1)*tangent(2) - pos(2)*tangent(1))/(pos(1)**2 + pos(2)**2)
                raxis = raxis + hypot(pos(1), pos(2))*dphi; weight = weight + dphi
            end do
            raxis = raxis/weight
            status = 0
            return
        end do
    end subroutine
end program nested_equilibrium
