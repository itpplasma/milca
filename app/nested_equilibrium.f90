program nested_equilibrium
    ! Nested 3D equilibrium from a boundary, the toroidal flux and the
    ! profiles iota(s), p(s) in the normalized toroidal flux s, solved by the
    ! native map Newton (docs/nested-equilibrium-input.md). With free_boundary
    ! the boundary is the initial guess and the plasma sits in the vacuum field
    ! of coil groups tabulated in an mgrid file, scaled by extcur
    ! (milca_spline_fourier_free_boundary). Writes the solved state's global quantities
    ! for cross-code comparison.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_toroidal_profile, only: toroidal_profile_t, hermite_profile_evaluate
    use milca_result_io, only: run_t, result_file_t
    use milca_spline_fourier_wout, only: sf_write_wout
    use milca_steady_plasma, only: steady_profiles, ohmic_parallel, monotone_slopes, steady_fast_t, &
        steady_fast_source, steady_pressure_t
    use milca_fast_ions, only: fast_ion_profiles_t, fast_ion_read, fast_ion_add
    use milca_profile_geometry, only: interpolate
    use milca_profile_case, only: profile_case_t, profile_case_read
    use milca_profile_transport, only: observables, observable_name, composition
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_surfaces, bootstrap_parallel, bootstrap_enclosed
    use milca_neoclassical_chart, only: neoclassical_options_t, neoclassical_surface_t, neoclassical_parallel, &
        NEOCLASSICAL_OK
    use milca_equilibrium_chart, only: curve_chart_t
    use milca_hot_pressure, only: hot_pressure_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_curve, sf_map_set_profiles, &
        sf_map_set_pressure, sf_map_set_adiabatic, sf_map_set_boundary, sf_map_report_t, sf_map_point, &
        sf_map_eliminate_lambda, sf_map_integrals, sf_map_fold_check, sf_map_sheet, SF_OK, SF_FOLDED, &
        SF_NOT_CONVERGED, SF_NO_MINIMUM
    use milca_spline_fourier_free_boundary, only: sf_direct_field_t, sf_direct_field_read, &
        sf_direct_field_flip, sf_vacuum_t, sf_mgrid_field_t, sf_vacuum_export, &
        sf_external_field_t, sf_mgrid_field_set_currents
    use milca_spline_fourier_start, only: sf_map_start, sf_map_prolong, sf_map_resized
    use milca_nested_error, only: nested_band_t, nested_error_band
    use milca_refinement_band, only: refinement_band, settled_ratio, largest_ratio
    use milca_flux_map_error, only: sfu_quantities, sfu_distance
    use milca_spline_fourier_flux, only: sf_flux
    use milca_spline_fourier_surfaces, only: sf_surface_count
    use milca_ideal_flux_vmec, only: band_file, vmec_flux_t, vmec_force_error, &
        vmec_flux_complete_lambda
    use milca_map_spectrum, only: map_lowest
    use milca_nested_solver, only: nested_options_t, nested_reference, nested_fixed_boundary, &
        nested_smooth, nested_free_boundary, nested_flux_surface, nested_slice_start, &
        nested_vacuum, nested_newton_estimate, nested_unfold, nested_ladder
    use milca_nested_current, only: nested_match_current, nested_iota_surfaces
    use milca_makegrid_circuits, only: makegrid_circuits_read
    use milca_coil_growth, only: coil_slope_t, coil_growth_t, coil_growth, coil_symmetry
    use milca_rational_surfaces, only: rational_state_t, island_input_t, rational_surfaces, &
        rational_islands, follow_surfaces
    use milca_state_stability, only: state_mode_t, state_margin_t, state_stability, state_margin, scaled_state, &
        MARGIN_PRESSURE, MARGIN_CURRENT
    use milca_spline_fourier_sensitivity, only: sf_linear_t
    use milca_spline_fourier_flux_map, only: sfu_map_t, sfu_report_t, sfu_init, sfu_start, &
        sfu_solve, sfu_point, sfu_surface_point, sfu_energy, sfu_solve_free, sfu_circulation, &
        SFU_OK, SFU_NOT_CONVERGED, SFU_BAD_INPUT
    use milca_mgrid_basis, only: mgrid_basis_t, mgrid_basis_init
    use milca_mgrid_file, only: mgrid_t, mgrid_read
    implicit none
    ! Static program variables: the internal procedures passed as arguments
    ! then need no trampoline to reach them.
    save
    ! namelist storage: the toroidal modes a boundary and map need follow
    ! from the spectrum and fourier_tolerance, memory grows like map_ntor^2
    integer, parameter :: mmax = 64, nmax = 256, kmax = 32, knot_max = 1024
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    integer :: nfp, mpol, ntor, degree, max_iterations
    integer :: unit, ios, status, solve_status
    integer :: map_ntor
    ! iota of the current matching: polynomial through iota_nodes
    ! Chebyshev-Gauss surfaces
    integer :: iota_nodes, iota_level
    integer, parameter :: iota_nodes_max = 32
    logical :: automatic_mpol, automatic_ntor, automatic_mesh
    logical :: mesh_confirmed, modes_confirmed, converged
    logical :: iota_vanishes = .false.
    ! error bands from two more resolutions (milca_nested_error)
    logical :: error_band = .true.
    real(dp) :: fourier_tolerance, fourier_error, mesh_tolerance, mesh_error
    real(dp) :: observed(4), previous_observed(4)
    real(dp), allocatable :: boundary_input(:, :, :)
    real(dp) :: phiedge, tolerance
    real(dp) :: rbc(-nmax:nmax, 0:mmax), rbs(-nmax:nmax, 0:mmax)
    real(dp) :: zbc(-nmax:nmax, 0:mmax), zbs(-nmax:nmax, 0:mmax)
    real(dp) :: iota(0:kmax), pressure(0:kmax), current(0:kmax)
    ! adiabatic index (0: fixed pressure; > 0: p = K/V'^gamma with VMEC's mass normalisation)
    real(dp) :: gamma, mass_scale
    type(toroidal_profile_t) :: mass_profile
    ! bi-Maxwellian species: parallel pressure (Pa) where B = hot_critical_field (T), and
    ! T_perp/T_par
    real(dp) :: hot_pressure(0:kmax), hot_anisotropy, hot_critical_field
    type(hot_pressure_t), allocatable :: hot
    ! mass density [kg/m^3] of the lowest ideal mode with the symmetry of the map (0: not computed)
    real(dp) :: mass_density
    ! surfaces s with a sheet current: iota and the pressure (Pa) outside minus inside,
    ! added to the profiles above
    integer, parameter :: sheet_max = 32
    real(dp) :: sheet_s(sheet_max), sheet_iota(sheet_max), sheet_pressure(sheet_max)
    integer :: sheets
    ! halvings of the elements beside every sheet towards it (sf_map_init)
    integer :: sheet_halvings
    ! rho at equal shares of the elements, from 0 to 1 (sf_map_init, packing)
    real(dp) :: radial_breaks(0:512)
    real(dp), allocatable :: packing(:)
    character(16) :: iota_type, pressure_type, current_type
    integer :: n_knots
    real(dp) :: profile_knots(knot_max), iota_values(knot_max), iota_slopes(knot_max)
    real(dp) :: pressure_values(knot_max), pressure_slopes(knot_max)
    real(dp) :: current_values(knot_max), current_slopes(knot_max)
    logical :: prescribe_current
    ! smooth state of a plasma unstable within its field period: harmonics of the coarse minimum
    integer :: smooth_start(2)
    logical :: smooth
    integer :: max_current_iterations
    real(dp) :: current_tolerance, current_error
    integer :: current_iterations
    ! bootstrap: the current of the formula for quasi-symmetry adds to current(k), and
    ! the kinetic profiles, coefficients of s^k in m^-3 and eV, give the pressure
    logical :: bootstrap
    real(dp) :: density(0:kmax), electron_temperature(0:kmax), ion_temperature(0:kmax)
    real(dp) :: effective_charge, bootstrap_change, bootstrap_share
    ! drift kinetics at neoclassical_radii radii instead of the formula, for any field
    integer :: neoclassical_radii
    type(neoclassical_options_t) :: neoclassical
    type(neoclassical_surface_t), allocatable :: neoclassical_solved(:)
    real(dp), allocatable :: parallel_current(:)
    real(dp) :: neoclassical_change
    integer :: helicity, bootstrap_iterations
    type(bootstrap_plasma_t) :: plasma
    real(dp), allocatable :: bootstrap_knots(:), bootstrap_values(:), bootstrap_slopes(:)
    ! steady plasma: file with &profiles for transport, whose temperatures and density replace
    ! those above, and the enclosed current that a loop voltage completes (0: no voltage)
    character(512) :: transport_file
    real(dp) :: total_current, loop_voltage, transport_values(observables)
    ! largest iota of a tokamak that sawteeth leave on average (0: no limit)
    real(dp) :: sawtooth_iota
    type(profile_case_t) :: steady
    logical :: transport
    ! fast ions in the steady plasma: alpha particles of its fusion power, and the pressure (Pa)
    ! along and across the field of others at fast_rho = sqrt(s), 0 at the end of the list.
    ! hot_anisotropy and hot_critical_field shape their distribution along the surface. With
    ! hot_anisotropy = 1 the isotropic pressure (fast_parallel + fast_perpendicular)/2 acts.
    ! fast_ion_files: tables of neutral_beam or alpha_orbits with power, particles, current and
    ! pressure of such ions instead
    logical :: fast_alphas
    character(512) :: fast_ion_files(8)
    real(dp) :: fast_current
    real(dp) :: fast_rho(knot_max), fast_parallel(knot_max), fast_perpendicular(knot_max)
    type(steady_fast_t) :: fast
    type(steady_pressure_t) :: steady_pressure
    real(dp) :: volume, area, magnetic, kinetic, raxis
    real(dp) :: iota_axis, iota_edge, p_axis, unused
    type(run_t) :: run
    type(result_file_t) :: result
    type(toroidal_profile_t) :: profile
    character(256) :: message
    type(nested_options_t) :: options
    class(sf_external_field_t), allocatable :: coils
    ! Free boundary: coil groups of mgrid_file scaled by extcur, mgrid
    ! interpolation degree in (R, Z).
    integer, parameter :: extcur_max = 512
    logical :: free_boundary
    character(512) :: mgrid_file, wout_file
    ! external_sources: the external field from point sources and a z-axis
    ! wire evaluated directly (sf_direct_field_read) instead of mgrid_file
    character(512) :: external_sources
    ! coils_file: a MAKEGRID coils file evaluated by Biot-Savart instead of
    ! mgrid_file, coil group k at extcur(k) times its current column
    character(512) :: coils_file
    ! coil_growth_file: input of mhd_stability for an ideal mode, whose growth rate and its
    ! derivatives in the coils of coils_file are written with the equilibrium
    character(512) :: coil_growth_file
    ! stability_files: inputs of mhd_stability, each for one family of modes of the solved state,
    ! whose growth rates and their derivatives in profiles, flux and edge are written with it.
    ! stability_margin: for each of them also the factor of the pressure or the current at the
    ! marginal point of a fixed boundary
    character(512) :: stability_files(16)
    character(8) :: stability_margin(16)
    ! rational_n: toroidal numbers of the rational surfaces m iota = +-n, m <= rational_m, whose
    ! positions are written. island_widths: and the widths of their saturated islands, with the
    ! bootstrap current of the plasma and the heat diffusivity across over along the field
    integer :: rational_n(8), rational_m
    logical :: island_widths
    real(dp) :: island_conduction
    ! Further states with the pressure and the current of the solved one times these factors, each
    ! with its rational surfaces, islands and the modes of stability_files
    integer, parameter :: sequence_max = 200
    real(dp) :: sequence_pressure(sequence_max), sequence_current(sequence_max)
    type(sf_map_report_t) :: margin_report
    ! displaced_coils: MAKEGRID files with the coils of coils_file at other places. The equilibrium follows
    ! each of them from the solution, with growth rate and derivatives as for coil_growth_file
    character(512) :: displaced_coils(64)
    ! the symmetry of the displaced coils: a divisor of nfp (0: nfp), no stellarator symmetry
    integer :: displaced_nfp
    logical :: displaced_lasym
    ! symmetry_surfaces: s of the surfaces on which the deviation from the quasi-symmetry
    ! helicity is taken, written with the same derivatives
    real(dp) :: symmetry_surfaces(16)
    type(sf_vacuum_t) :: exterior
    real(dp) :: extcur(extcur_max)
    integer :: mgrid_degree
    ! Free boundary: exterior sources on the boundary with its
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
    ! prescribe_current with free_solver = 'trust':
    ! 'legendre' eliminates iota with lambda (Legendre transform W_I), so the
    ! fixed and the free boundary are each one solve, without the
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
    ! Free boundary closed by pressure balance ('pressure') or, for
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
    ! Radial B-splines times Fourier modes (docs/spline-fourier-map.md) with
    ! radial_elements, map_mpol poloidal modes and angular_points (theta, phi per
    ! period; 0: 4 m + 1).
    ! direction: 'inverse', the inverse map X(rho, theta, phi)
    ! from flux coordinates to space (docs/spline-fourier-map.md), or 'direct',
    ! the direct flux map u from space to the flux disc on the chart
    ! direct_chart: 'initial', the start map, or 'solved', the solved inverse
    ! map (docs/flux-map.md)
    character(8) :: direction, direct_chart
    integer :: radial_elements, map_mpol, angular_points(2)
    ! angle_elements > 0: the solve starts from one with the spline lambda on so many elements
    ! and keeps its angle (docs/spline-fourier-map.md#reference-angle)
    integer :: angle_elements
    ! start axis as VMEC's RAXIS_CC, ZAXIS_CS (cos/sin(-n nfp phi));
    ! all zero: the boundary centroid. A start that folds about a given axis
    ! is replaced by the harmonic start map, which has no axis.
    real(dp) :: raxis_cc(0:nmax), zaxis_cs(0:nmax)
    ! curve_c, curve_s: Cartesian cos and sin coefficients (x y z, harmonic of phi per turn) of a
    ! closed curve in whose normal planes the sections lie. rbc and zbs are then the
    ! coordinates along the normal, given by normal_c, normal_s, and across it.
    real(dp) :: curve_c(3, 0:nmax), curve_s(3, 0:nmax), normal_c(3, 0:nmax), normal_s(3, 0:nmax)
    logical :: along_curve
    type(curve_chart_t) :: curve
    ! axis guess of an imported deck: the start axis when the centroid axis folds
    real(dp) :: deck_raxis_cc(0:nmax), deck_zaxis_cs(0:nmax)
    namelist /nested_input/ nfp, mpol, ntor, rbc, rbs, zbc, zbs, phiedge, &
        iota, pressure, degree, tolerance, max_iterations, smooth_start, prescribe_current, current, max_current_iterations, &
        current_tolerance, iota_type, pressure_type, &
        current_type, n_knots, profile_knots, iota_values, iota_slopes, pressure_values, &
        pressure_slopes, current_values, current_slopes, map_ntor, fourier_tolerance, mesh_tolerance, &
        iota_nodes, free_boundary, mgrid_file, external_sources, coils_file, extcur, mgrid_degree, &
        vacuum_alpha, vacuum_sources, vacuum_tolerance, vacuum_stiffness_every, free_mpol_start, free_bordered, free_solver, &
            free_angle, free_closure, free_start, free_continuation, flux_surface_modes, &
        current_method, vacuum_method, vacuum_nystrom_grid, radial_elements, &
        map_mpol, angular_points, raxis_cc, zaxis_cs, direction, direct_chart, &
        deck_raxis_cc, deck_zaxis_cs, curve_c, curve_s, normal_c, normal_s, &
        bootstrap, density, electron_temperature, ion_temperature, effective_charge, helicity, wout_file, &
        neoclassical_radii, neoclassical, transport_file, total_current, sawtooth_iota, &
        fast_alphas, fast_ion_files, fast_rho, fast_parallel, fast_perpendicular, &
        stability_files, stability_margin, rational_n, rational_m, island_widths, island_conduction, &
        sequence_pressure, sequence_current, coil_growth_file, displaced_coils, displaced_nfp, displaced_lasym, &
        symmetry_surfaces, hot_pressure, hot_anisotropy, hot_critical_field, &
        mass_density, sheet_s, sheet_iota, sheet_pressure, sheet_halvings, error_band, angle_elements, &
        radial_breaks, gamma

    nfp = 1; mpol = 1; ntor = 0; phiedge = 1
    rbc = 0; rbs = 0; zbc = 0; zbs = 0; iota = 0; pressure = 0; gamma = 0
    hot_pressure = 0; hot_anisotropy = 1; hot_critical_field = 0; mass_density = 0
    sheet_s = -1; sheet_iota = 0; sheet_pressure = 0; sheet_halvings = 0; radial_breaks = 0
    ! near a resonance the free boundary amplifies the radial error of the
    ! edge field, which at 8 elements is 5x smaller at degree 5 than 3
    ! (docs/spline-fourier-map.md#free-boundary)
    degree = 5; tolerance = 1e-8_dp; max_iterations = 200
    smooth_start = 0
    prescribe_current = .false.; current = 0; max_current_iterations = 30
    current_tolerance = 1e-5_dp
    map_ntor = -1; fourier_tolerance = 1e-4_dp
    mesh_tolerance = 1e-4_dp
    iota_nodes = -1
    stability_files = ''; stability_margin = ''
    rational_n = 0; rational_m = 12; island_widths = .false.; island_conduction = 0
    sequence_pressure = huge(1.0_dp); sequence_current = huge(1.0_dp)
    wout_file = ''; coil_growth_file = ''; displaced_coils = ''; displaced_nfp = 0
    displaced_lasym = .false.; symmetry_surfaces = -1
    free_boundary = .false.; mgrid_file = ''; external_sources = ''; coils_file = ''; extcur = 0; mgrid_degree = 5
    vacuum_alpha = 0.6_dp; vacuum_sources = 0; vacuum_tolerance = 0; vacuum_stiffness_every = 1; free_mpol_start = 6
    free_bordered = .true.; free_solver = 'newton'; free_angle = 'frozen'
    current_method = 'legendre'
    free_closure = 'auto'; free_start = 'flux_surface'; free_continuation = .true.
    flux_surface_modes = 0
    vacuum_method = 'nystrom'; vacuum_nystrom_grid = 0
    iota_type = 'power_series'; pressure_type = 'power_series'; current_type = 'power_series'
    radial_elements = -1; map_mpol = -1; angle_elements = 0
    angular_points = 0; raxis_cc = 0; zaxis_cs = 0; deck_raxis_cc = 0; deck_zaxis_cs = 0
    curve_c = 0; curve_s = 0; normal_c = 0; normal_s = 0
    direction = 'inverse'; direct_chart = 'initial'
    bootstrap = .false.; density = 0; electron_temperature = 0; ion_temperature = 0
    effective_charge = 1; helicity = 0; neoclassical_radii = 0
    transport_file = ''; total_current = 0; loop_voltage = 0; sawtooth_iota = 0
    fast_alphas = .true.; fast_ion_files = ''; fast_current = 0; fast_rho = 0; fast_parallel = 0; fast_perpendicular = 0
    n_knots = 0; profile_knots = 0; iota_values = 0; iota_slopes = 0
    pressure_values = 0; pressure_slopes = 0; current_values = 0; current_slopes = 0
    call run%start('nested_equilibrium')
    call run%open_config(unit)
    ios = 0; message = ''
    if (run%has_config()) read (unit, nml=nested_input, iostat=ios, iomsg=message)
    call run%close_config(unit, 'nested_input', ios, message)
    if (run%argument_count() /= 0) error stop 'usage: nested_equilibrium [--config FILE]'
    if (nfp < 1 .or. mpol < 1 .or. mpol > mmax .or. ntor < 0 .or. ntor > nmax) &
        error stop 'nested_equilibrium: mpol, ntor or nfp out of range'
    if (.not. phiedge > 0 .or. .not. ieee_is_finite(phiedge)) &
        error stop 'nested_equilibrium: phiedge must be positive'
    if (.not. ieee_is_finite(gamma) .or. gamma < 0) &
        error stop 'nested_equilibrium: gamma must be finite and non-negative'
    if (.not. all([kind_ok(iota_type), kind_ok(pressure_type), kind_ok(current_type)])) &
        error stop 'nested_equilibrium: profile types are power_series or hermite'
    if (any([iota_type, pressure_type, current_type] == 'hermite') .and. &
        (n_knots < 2 .or. n_knots > knot_max)) &
        error stop 'nested_equilibrium: hermite profiles need 2 to 1024 knots'
    if (map_ntor > nmax .or. (map_ntor >= 0 .and. map_ntor < ntor)) &
        error stop 'nested_equilibrium: map_ntor below the boundary ntor or above 256'
    if (.not. fourier_tolerance > 0) error stop 'nested_equilibrium: fourier_tolerance'
    if (.not. mesh_tolerance > 0) error stop 'nested_equilibrium: mesh_tolerance'
    if (iota_nodes > iota_nodes_max .or. (iota_nodes >= 0 .and. iota_nodes < 2)) &
        error stop 'nested_equilibrium: iota_nodes from 2 to 32, or -1'
    transport = len_trim(transport_file) > 0
    if (bootstrap) call admit_bootstrap()
    if (transport .and. .not. bootstrap) &
        error stop 'nested_equilibrium: transport_file needs bootstrap'
    call admit_fast()
    if (sawtooth_iota > 0 .and. (ntor > 0 .or. .not. bootstrap)) &
        error stop 'nested_equilibrium: sawtooth_iota needs bootstrap and an axisymmetric boundary'
    if (abs(total_current) > 0 .and. .not. bootstrap) &
        error stop 'nested_equilibrium: total_current needs bootstrap'
    along_curve = any(curve_c /= 0) .or. any(curve_s /= 0)
    if (along_curve) call admit_curve()
    if (current_method /= 'legendre' .and. current_method /= 'iota_loop') &
        error stop 'nested_equilibrium: current_method is legendre or iota_loop'
    smooth = any(smooth_start > 0)
    if (smooth .and. (free_boundary .or. direction == 'direct' &
        .or. (prescribe_current .and. current_method /= 'legendre'))) error stop 'nested_equilibrium:' &
        //' smooth_start needs a fixed boundary, direction = inverse and current_method = legendre'
    if (free_boundary .and. len_trim(mgrid_file) == 0 .and. len_trim(external_sources) == 0 &
        .and. len_trim(coils_file) == 0) &
        error stop 'nested_equilibrium: free_boundary needs mgrid_file, coils_file or external_sources'
    call run%open_resolved(unit)
    write (unit, nml=nested_input)
    call run%close_resolved(unit)

    if (bootstrap .and. .not. transport) pressure = kinetic_pressure()

    ! boundary(1:4, n, m) = (rc, rs, zc, zs) of cos/sin(m theta - n nfp phi)
    allocate (boundary_input(4, -ntor:ntor, 0:mpol))
    boundary_input(1, :, :) = rbc(-ntor:ntor, 0:mpol)
    boundary_input(2, :, :) = rbs(-ntor:ntor, 0:mpol)
    boundary_input(3, :, :) = zbc(-ntor:ntor, 0:mpol)
    boundary_input(4, :, :) = zbs(-ntor:ntor, 0:mpol)
    profile%iota = iota(0:last(iota))
    ! the solver uses mu0 = 1 pressure units
    profile%pressure = mu0*pressure(0:last(pressure))
    if (iota_type == 'hermite') call profile%set_hermite_iota(profile_knots(:n_knots), &
        iota_values(:n_knots), iota_slopes(:n_knots))
    if (pressure_type == 'hermite') call profile%set_hermite_pressure( &
        profile_knots(:n_knots), mu0*pressure_values(:n_knots), mu0*pressure_slopes(:n_knots))
    sheets = count(sheet_s >= 0)
    packing = [0.0_dp, 1.0_dp]
    if (any(radial_breaks > 0)) packing = radial_breaks(:findloc(radial_breaks > 0, .true., 1, back=.true.) - 1)
    if (size(packing) > 2 .and. direction /= 'inverse') &
        error stop "nested_equilibrium: radial_breaks needs direction = 'inverse'"
    if (sheets > 0) then
        if (any(sheet_s(:sheets) < 0) .or. bootstrap .or. (free_boundary .and. .not. prescribe_current) .or. &
            direction /= 'inverse' .or. along_curve .or. &
            len_trim(wout_file) > 0 .or. any(abs(hot_pressure) > 0)) error stop 'nested_equilibrium:' &
            //" sheet_s needs a fixed boundary or prescribe_current, direction = 'inverse'," &
            //" no wout_file, bootstrap or hot_pressure"
        if (prescribe_current .and. (current_method /= 'legendre' .or. any(abs(sheet_iota) > 0) .or. &
            (free_boundary .and. free_solver /= 'trust'))) error stop 'nested_equilibrium:' &
            //" sheet_s with prescribe_current needs current_method = 'legendre', free_solver = 'trust'" &
            //" and no sheet_iota, since the current determines iota"
        call profile%set_steps(sheet_s(:sheets), sheet_iota(:sheets), mu0*sheet_pressure(:sheets))
        if (.not. profile%valid()) error stop 'nested_equilibrium: sheet_s increases between 0 and 1'
    end if
    if (any(abs(hot_pressure) > 0)) then
        allocate (hot)
        hot%profile = mu0*hot_pressure(0:last(hot_pressure))
        hot%anisotropy = hot_anisotropy; hot%critical_field = hot_critical_field
        if (.not. hot%valid()) error stop 'nested_equilibrium: hot_pressure needs' &
            //' hot_critical_field > 0 and hot_anisotropy > 0'
        if (direction /= 'inverse' .or. transport .or. neoclassical_radii > 0 .or. &
            len_trim(coil_growth_file) > 0) error stop 'nested_equilibrium: hot_pressure excludes' &
            //" direction = 'direct', transport_file, neoclassical_radii and coil_growth_file"
    end if
    if (mass_density > 0 .and. (direction /= 'inverse' .or. free_boundary .or. along_curve)) &
        error stop "nested_equilibrium: mass_density needs a fixed boundary and direction = 'inverse'"
    if (gamma > 0) then
        if (direction /= 'inverse' .or. bootstrap .or. len_trim(coil_growth_file) > 0 .or. &
            any(symmetry_surfaces >= 0)) error stop "nested_equilibrium: gamma > 0 needs direction = 'inverse'" &
            //' and no bootstrap, coil_growth_file or symmetry_surfaces'
        if (.not. rbc(0, 0) > 0) &
            error stop 'nested_equilibrium: gamma > 0 needs positive rbc(0, 0)'
        ! VMEC's mass normalisation: K(s) = mu0 P(s) (2 pi |phiedge| R00)^gamma
        mass_profile = profile
        mass_scale = (2*pi*abs(phiedge)*rbc(0, 0))**gamma
        if (allocated(mass_profile%pressure)) mass_profile%pressure = mass_scale*mass_profile%pressure
        if (allocated(mass_profile%pressure_values)) then
            mass_profile%pressure_values = mass_scale*mass_profile%pressure_values
            mass_profile%pressure_slopes = mass_scale*mass_profile%pressure_slopes
        end if
        if (allocated(mass_profile%pressure_step)) &
            mass_profile%pressure_step = mass_scale*mass_profile%pressure_step
    end if
    call profile%evaluate(0.0_dp, iota_axis, p_axis, unused)
    call profile%evaluate(1.0_dp, iota_edge, unused, unused)
    if (len_trim(wout_file) > 0 .and. direction /= 'inverse') &
        error stop "nested_equilibrium: wout_file needs direction = 'inverse'"
    select case (trim(vacuum_method))
    case ('sources', 'nystrom')
    case default
        call fail('vacuum_method must be sources or nystrom')
    end select
    options = nested_options_t(tolerance=tolerance, max_iterations=max_iterations, progress=.true., &
        verbose=sf_verbose(), trust=free_solver == 'trust', slice=free_angle == 'slice', &
        continuation=free_continuation .and. free_start == 'flux_surface', bordered=free_bordered, &
        mpol_start=free_mpol_start, angular_points=angular_points, &
        nystrom=vacuum_method == 'nystrom', nystrom_grid=vacuum_nystrom_grid, &
        sources=vacuum_sources, alpha=vacuum_alpha, misfit=vacuum_tolerance, &
        stiffness_every=vacuum_stiffness_every, surface_modes=flux_surface_modes)
    call spline_fourier_equilibrium()
contains

    subroutine spline_fourier_equilibrium()
        ! Cylindrical chart, stellarator symmetry. A resolution given as -1 is
        ! raised until the observables change by at most their tolerance.
        type(sf_map_t) :: sf
        type(sf_map_report_t) :: sf_report
        type(bootstrap_surface_t), allocatable :: surfaces(:)
        real(dp) :: current_edge, fold_bound
        if (direction /= 'inverse' .and. direction /= 'direct') &
            error stop 'nested_equilibrium: direction is inverse or direct'
        if (direction == 'direct' .and. prescribe_current) &
            error stop 'nested_equilibrium: direction = direct takes a prescribed iota, not prescribe_current'
        if (free_boundary .and. direction == 'direct' .and. direct_chart /= 'solved') &
            error stop 'nested_equilibrium: direct free_boundary needs direct_chart = solved'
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
            call sf_start(sf, radial_elements, harmonic=.true.)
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
        ! elements, until the error estimated from the last changes is within its tolerance. confirmed when
        ! the first one is, or when no further level reduces the change.
        logical, intent(in) :: modes
        logical, intent(out) :: confirmed
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        type(bootstrap_surface_t), allocatable, intent(inout) :: surfaces(:)
        real(dp), intent(inout) :: current_edge, fold_bound
        real(dp) :: error, before, target, ratio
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
            ratio = error/before; before = error
            ! where the changes shrink slowly, the rest is larger than the last one
            if (ratio < 1) error = refinement_band(0.0_dp, error, ratio)
            if (modes) fourier_error = error
            if (.not. modes) mesh_error = error
            if (error <= target .or. ratio >= 1 .or. solve_status /= SF_OK) exit
        end do
        confirmed = k == 1 .or. error > target
    end subroutine

    subroutine sf_start(sf, elements, harmonic)
        ! The start map at map_mpol, map_ntor and elements, without folds. A free lambda
        ! has no jump at a sheet, so its elements ignore the sheets.
        type(sf_map_t), intent(out) :: sf
        integer, intent(in) :: elements
        logical, intent(in) :: harmonic
        logical :: asymmetric
        integer :: nt
        nt = map_ntor
        asymmetric = maxval(abs(boundary_input(2:3, :, :))) > 0
        if (asymmetric .and. direction == 'direct') call fail('direction = direct needs a stellarator' &
            //' symmetric boundary')
        call sf_map_init(sf, nfp, map_mpol, nt, elements, degree, angular_points(1), &
            angular_points(2), 0, status, harmonic=harmonic, asymmetric=asymmetric, &
            interfaces=sqrt(sheet_s(:merge(sheets, 0, harmonic))), halvings=sheet_halvings, &
            packing=pack(packing, harmonic .or. packing <= 0 .or. packing >= 1))
        if (status /= SF_OK) call fail('spline_fourier: radial_elements >= 2' &
            //' in every region between sheets, degree >= 1, sheet_halvings >= 0, radial_breaks from 0 to 1')
        if (along_curve) then
            call sf_map_set_curve(sf, curve, status)
            if (status /= SF_OK) call fail('spline_fourier: curve')
        end if
        call sf_map_set_profiles(sf, profile, phiedge, hot)
        if (gamma > 0) then
            call sf_map_set_adiabatic(sf, gamma, mass_profile, status)
            if (status /= SF_OK) call fail('spline_fourier: adiabatic pressure')
        end if
        call sf_map_set_boundary(sf, boundary_input, ntor, status)
        if (status /= SF_OK) call fail('spline_fourier: boundary')
        call sf_map_start(sf, status, message, axis_r=raxis_cc, axis_z=zaxis_cs, &
            hint_r=deck_raxis_cc, hint_z=deck_zaxis_cs, progress=.true.)
        if (status /= SF_OK) call fail(trim(message))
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
        call sf_start(sf, radial_elements, harmonic=.true.)
        if (gscale > 0) then
            cold = sf
            call sf_map_prolong(last_level, sf, status)
            folded_map = status /= SF_OK
            if (.not. folded_map) call sf_map_fold_check(sf, folded_map, fold_bound)
            if (folded_map) then
                sf = cold; gscale = -1
            end if
        end if
        if (angle_elements > 0 .and. gscale < 0) then
            call sf_start(cold, angle_elements, harmonic=.false.)
            call nested_reference(cold, sf, options, sf_report, status)
            if (status /= SF_OK) call fail('spline_fourier: the solve on angle_elements ' &
                //'did not converge, no reference angle')
            gscale = sf_report%initial_gradient
        end if
        ! I_target(rho) at every radial point by the Legendre transform in iota.
        ! The polynomial through iota_nodes of the iota loop is wrong by 0.006
        ! on the edge of the QI deck however many nodes it has
        legendre = prescribe_current .and. current_method == 'legendre' .and. &
            (free_solver == 'trust' .or. .not. free_boundary)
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
        end if
        if (gscale < 0 .and. .not. smooth) call nested_ladder(sf, options, gscale)
        if (smooth) then
            call nested_smooth(sf, smooth_start, options, sf_report, solve_status)
        else if (gscale > 0) then
            call nested_fixed_boundary(sf, options, sf_report, solve_status, gscale)
        else
            call nested_fixed_boundary(sf, options, sf_report, solve_status)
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
        if (prescribe_current .and. .not. legendre) call match_current(sf, sf_report, .false.)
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
                call flux_surface_start(sf, sf_report, closed=free_start == 'flux_surface')
                if (prescribe_current .and. .not. legendre) call match_current(sf, sf_report, .false.)
            end if
            call spline_fourier_free_boundary(sf, sf_report)
            if (prescribe_current .and. .not. legendre) call match_current(sf, sf_report, .true.)
        case ('flux_surface')
            ! with pressure or current the exterior field is tangent to every
            ! boundary by construction, and only pressure balance closes it
            if (any(pressure /= 0) .or. any(pressure_values /= 0) .or. allocated(hot)) &
                call fail('free_closure = flux_surface needs zero pressure')
            call flux_surface_start(sf, sf_report, closed=.true.)
            if (prescribe_current .and. .not. legendre) &
                call match_current(sf, sf_report, .false.)
        case ('none')
        case default
            call fail('free_closure must be pressure or flux_surface')
        end select
        if (bootstrap) call bootstrap_loop(sf, sf_report, surfaces)
        ! the solved iota (current_iota) and adiabatic pressure (sf_map_adiabatic_pressure)
        if (legendre .or. gamma > 0) profile = sf%profile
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

    subroutine lowest_mode(sf)
        type(sf_map_t), intent(in) :: sf
        type(sf_map_t) :: frozen
        real(dp) :: lowest(1)
        integer :: status
        ! The ideal motion freezes iota, whatever determined it.
        frozen = sf
        if (allocated(frozen%current_target)) deallocate (frozen%current_target)
        call map_lowest(frozen, 2*magnetic/volume/raxis**2, lowest, status)
        if (status /= 0) call fail('lowest ideal mode not found')
        call result%write('lowest_growth_rate', sqrt(max(-lowest(1), 0.0_dp)/(mu0*mass_density)), '1/s', &
            'growth rate of the lowest ideal mode with the periods and symmetry of the map, adiabatic index 0')
        call result%write('lowest_frequency', sqrt(max(lowest(1), 0.0_dp)/(mu0*mass_density)), 'rad/s', &
            'its frequency where it is stable')
        print '(a,es12.5,a)', 'lowest ideal mode: growth rate ', &
            sqrt(max(-lowest(1), 0.0_dp)/(mu0*mass_density)), ' 1/s'
    end subroutine lowest_mode

    subroutine sf_result(sf, sf_report, surfaces, current_edge, fold_bound)
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(in) :: sf_report
        type(bootstrap_surface_t), allocatable, intent(in) :: surfaces(:)
        real(dp), intent(in) :: current_edge, fold_bound
        type(vmec_flux_t) :: flux
        real(dp) :: drift(2), radial_force(2)
        type(sf_map_t) :: neighbour
        real(dp) :: band_factor
        call profile%evaluate(0.0_dp, iota_axis, p_axis, unused)
        call profile%evaluate(1.0_dp, iota_edge, unused, unused)
        call result%create(run)
        call result%attribute('physical_model', trim(merge('free-boundary ', 'fixed-boundary', &
            free_boundary))//' nested ideal MHD, prescribed '//trim(merge('current', 'iota   ', &
            prescribe_current)))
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
            'error of wb (relative), raxis/aminor_p and iota on axis and edge' &
            //' from the last raises of the modes')
        if (automatic_mesh) call result%write('mesh_error', mesh_error, '1', &
            'the same error from the last raises of radial_elements')
        call result%write('volume_p', volume, 'm^3', 'plasma volume')
        call result%write('aminor_p', sqrt(area/pi), 'm', 'sqrt of mean cross-section area / pi')
        call result%write('rmajor_p', volume/(2*pi*area), 'm', 'volume / (2 pi mean area)')
        if (along_curve) then
            call result%write('axis_q1', raxis, 'm', 'mean distance of the axis from the curve along its normal')
        else
            call result%write('raxis_cc', raxis, 'm', 'toroidal mean of the axis major radius')
        end if
        call result%write('iotaf_axis', iota_axis, '1', 'rotational transform on axis')
        call result%write('iotaf_edge', iota_edge, '1', 'rotational transform at the edge')
        call result%write('wb', magnetic/(4*pi**2), 'T^2 m^3', &
            'VMEC normalisation int B^2/2 dV / (2 pi)^2 (mu0 = 1)')
        call result%write('betatotal', kinetic/magnetic, '1', 'int p dV / int B^2/2 dV')
        call result%write('energy', magnetic - kinetic, 'T^2 m^3', 'int (B^2/2 - mu0 p) dV')
        call result%write('ctor', current_edge, 'A', 'enclosed toroidal current at the edge')
        if (bootstrap) then
            call result%write('bootstrap_current', bootstrap_share, 'A', &
                'enclosed bootstrap current at the edge')
            call result%write('bootstrap_iterations', real(bootstrap_iterations, dp), '1', &
                'equilibria solved for the bootstrap current')
            call result%write('bootstrap_change', bootstrap_change, '1', &
                'largest change of the bootstrap current in the last update / its maximum')
            if (abs(total_current) > 0) call result%write('loop_voltage', loop_voltage, 'V', &
                'voltage along the torus that completes total_current')
            if (transport) call write_steady(surfaces)
            if (neoclassical_radii > 0) call result%write('neoclassical_change', &
                neoclassical_change, '1', 'largest change of bootstrap_parallel / its maximum if' &
                //' one drift-kinetic radius is left out')
            call result%write('s', surfaces%s, '1', 'normalised toroidal flux', dims='surface')
            call result%write('iota', surfaces%iota, '1', 'rotational transform', dims='surface')
            call result%write('toroidal_current', surface_current(surfaces), 'A', &
                'enclosed toroidal current', dims='surface')
            call result%write('bootstrap_parallel', parallel_current, &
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
        if (.not. along_curve) then
            call sf_flux(sf, sf_surface_count(sf), 1.0_dp, flux, anisotropic=.true.)
            call vmec_flux_complete_lambda(flux, drift, radial_force)
            call result%write('radial_current_drift', drift(merge(2, 1, radial_force(2) < &
                radial_force(1))), '1', 'radial particle drift from J^s, which is zero in an' &
                //' exact equilibrium / that from the gradient of |B|, largest on s = 0.1 to 0.9')
        end if
        if (maxval(abs(sf%pres)) > 0 .and. .not. along_curve) then
            call result%write('force_error', vmec_force_error(flux), '1', 'largest surface mean of' &
                //' |(J x B - grad p)_rho|/|dp/drho| on s = 0.1, 0.3, ..., 0.9')
        end if
        if (smooth) then
            call result%write('held_modes', real(sf_report%held, dp), '1', &
                'soft modes held at their amplitude in the coarser state')
            call result%write('held_force', sf_report%held_force, '1', &
                'force on the held modes, norm dual to the stiffness without pressure')
        end if
        if (mass_density > 0) call lowest_mode(sf)
        call result%write('hessian_indefinite', merge(1.0_dp, 0.0_dp, sf_report%negative > 0), &
            '1', '1 if the Hessian at the returned state has negative directions')
        call result%write('negative_directions', real(sf_report%negative, dp), '1', &
            'negative eigenvalues of the exact Hessian of min_lambda W at the returned state'// &
            ' (-1: not computed)')
        if (smooth) then
            call result%attribute('critical_point', 'smooth state with held soft modes')
        else
            call result%attribute('critical_point', trim(merge('minimum         ', &
                'stationary point', sf_report%negative == 0)))
        end if
        call result%write('fold_seconds', sf_report%fold_s, 's', 'fold checks of the trials')
        call result%write('energy_seconds', sf_report%energy_s, 's', 'energy, gradient, lambda')
        call result%write('hessian_seconds', sf_report%hessian_s, 's', 'Hessian assembly')
        call result%write('factor_seconds', sf_report%factor_s, 's', 'factorisation and solves')
        ! one of an earlier run belongs to another equilibrium
        if (len_trim(wout_file) > 0) call remove(band_file(trim(wout_file)))
        band_factor = -1
        if (error_band) call error_bands(sf, sf_report, neighbour, band_factor)
        if (sheets > 0) call sheet_currents(sf)
        if (len_trim(coil_growth_file) > 0 .or. any(symmetry_surfaces >= 0)) call coil_derivatives(sf, sf_report, &
            neighbour, band_factor)
        if (any(stability_files /= '')) call study_stability(sf, sf_report, neighbour, band_factor)
        if (any(rational_n > 0)) call study_surfaces(sf, neighbour, band_factor)
        if (any(min(sequence_pressure, sequence_current) < huge(1.0_dp))) call study_sequence(sf, sf_report)
        call result%close()
        if (len_trim(wout_file) > 0 .and. solve_status == SF_OK) then
            if (along_curve) then
                call sf_write_wout(sf, trim(wout_file), sf_surface_count(sf), status)
            else
                call sf_write_wout(sf, trim(wout_file), sf_surface_count(sf), status, flux=flux)
            end if
            if (status /= 0) call fail('wout_file: cannot write '//trim(wout_file))
        end if
        call spline_fourier_export(sf, sf_report)
    end subroutine

    subroutine error_bands(sf, sf_report, neighbour, factor)
        ! Distance of the results to those of the exact equilibrium. A band that cannot be
        ! computed leaves the results as they are, with the factor -1 (nested_error_band).
        type(sf_map_t), intent(in) :: sf
        type(sf_map_report_t), intent(in) :: sf_report
        type(sf_map_t), intent(out) :: neighbour
        real(dp), intent(out) :: factor
        type(nested_band_t) :: band
        character(*), parameter :: about = 'estimated error band of '
        real(dp) :: error(6)
        real(dp), allocatable :: fitted(:), circulation
        logical :: tangent
        integer :: ok, k
        factor = -1
        if (solve_status /= SF_OK) return
        tangent = free_boundary .and. free_closure == 'flux_surface'
        ! an unallocated argument is an absent one
        if (prescribe_current .and. .not. tangent) then
            if (free_boundary) circulation = mu0*current_target(1.0_dp)
            if (.not. allocated(sf%current_target)) &
                fitted = [(current_target(sf%rho(k)**2), k=1, sf%nrad)]
        end if
        if (free_boundary) then
            call nested_error_band(sf, options, sf_report%initial_gradient, band, ok, coils, &
                circulation, fitted, tangent, neighbour=neighbour, factor=factor)
        else
            call nested_error_band(sf, options, sf_report%initial_gradient, band, ok, &
                current=fitted, saddle=smooth, neighbour=neighbour, factor=factor)
        end if
        if (ok /= SF_OK) then
            call result%attribute('error_band', 'not available: no equilibrium at another resolution')
        else if (.not. band%converging) then
            call result%attribute('error_band', 'none: the resolution is too low, the changes do not shrink')
        else
            call result%attribute('error_band', 'estimated from two more resolutions')
        end if
        print '(2a)', 'error band: ', trim(merge(merge('estimated from two more resolutions ', &
            'none, the changes do not shrink     ', band%converging), &
            'no equilibrium at another resolution', ok == SF_OK))
        if (ok /= SF_OK) factor = -1
        if (ok /= SF_OK) return
        call result%write('error_ratio', band%ratio, '1', &
            'change of the flux surfaces in the second refinement / that in the first')
        if (len_trim(wout_file) > 0) &
            call sf_write_wout(neighbour, band_file(trim(wout_file)), sf_surface_count(neighbour), ok, factor)
        if (ok /= 0) call fail('wout_file: cannot write '//band_file(trim(wout_file)))
        if (.not. band%converging) return
        error = abs(band%corrected - band%value) + band%band
        call result%write('surfaces_error', band%surfaces, 'm', &
            'estimated root mean square distance of the flux surfaces from the exact ones')
        call result%write('wb_error', error(1)/(4*pi**2), 'T^2 m^3', about//'wb')
        call result%write('betatotal_error', (error(2) + band%value(2)/band%value(1)*error(1)) &
            /band%value(1), '1', about//'betatotal')
        call result%write('volume_p_error', error(3), 'm^3', about//'volume_p')
        call result%write('raxis_error', error(4), 'm', about//'the axis radius')
        call result%write('iotaf_axis_error', error(5), '1', about//'iotaf_axis')
        call result%write('iotaf_edge_error', error(6), '1', about//'iotaf_edge')
        print '(a,es9.2,a)', 'flux surfaces within ', band%surfaces, ' m root mean square'
    end subroutine

    subroutine remove(path)
        character(*), intent(in) :: path
        integer :: unit, ios
        open (newunit=unit, file=path, status='old', iostat=ios)
        if (ios == 0) close (unit, status='delete')
    end subroutine remove

    subroutine sheet_currents(sf)
        ! On every sheet 4 mpol + 1 angles in 4 ntor + 1 planes of a period
        type(sf_map_t), intent(in) :: sf
        real(dp), allocatable :: position(:, :), current(:, :), surface(:)
        real(dp) :: x(3), b(3), jac, rest, worst
        integer :: i, j, k, q, nt, np
        nt = 4*sf%mpol + 1; np = 4*sf%ntor + 1
        allocate (position(3, nt*np*sheets), current(3, nt*np*sheets), surface(nt*np*sheets))
        worst = 0; q = 0
        do k = 1, sheets
            do j = 1, np
                do i = 1, nt
                    q = q + 1
                    associate (theta => 2*pi*(i - 1)/nt, phi => 2*pi*(j - 1)/(nfp*np))
                        call sf_map_point(sf, sf%interfaces(k), theta, phi, x, b, jac, status)
                        if (status == SF_OK) call sf_map_sheet(sf, k, theta, phi, current(:, q), &
                            rest, status)
                        if (status /= SF_OK) call fail('sheet current: the map folds')
                        position(:, q) = [x(1), phi, x(2)]
                    end associate
                    surface(q) = sheet_s(k)
                    worst = max(worst, abs(rest))
                end do
            end do
        end do
        call result%write('sheet_surface', surface, '1', 'normalised toroidal flux of the sheet', &
            dims='sheet_point')
        call result%write('sheet_position', position, 'm, rad, m', 'R, phi, Z', dims='cylindrical,sheet_point')
        call result%write('sheet_current', current, 'A/m', 'sheet current K_R, K_phi, K_Z', &
            dims='cylindrical,sheet_point')
        call result%write('sheet_pressure_balance', worst, '1', &
            'largest jump of p + B^2/(2 mu0) relative to its mean')
        print '(2(a,es10.3))', 'sheet current: largest ', sqrt(maxval(sum(current**2, 1))), &
            ' A/m, violation of the pressure balance ', worst
    end subroutine

    subroutine admit_curve()
        integer :: k, n
        if (direction /= 'inverse' .or. free_boundary .or. bootstrap .or. len_trim(wout_file) > 0 .or. &
            len_trim(coil_growth_file) > 0 .or. any(symmetry_surfaces >= 0)) &
            error stop 'nested_equilibrium: curve_c needs a fixed boundary, direction = inverse and no' &
            //' bootstrap, wout_file, coil_growth_file or symmetry_surfaces'
        n = 0
        do k = 0, nmax
            if (any([curve_c(:, k), curve_s(:, k), normal_c(:, k), normal_s(:, k)] /= 0)) n = k
        end do
        call curve%init(curve_c(:, :n), curve_s(:, :n), nfp, status, normal_c(:, :n), normal_s(:, :n))
        if (status == 1) error stop 'nested_equilibrium: curve and normal do not repeat nfp times per turn'
        if (status /= 0) error stop 'nested_equilibrium: the curve stops or its normal is parallel to it'
    end subroutine

    subroutine admit_bootstrap()
        character(:), allocatable :: reason
        real(dp) :: main_ions, all_ions, pair, effective
        if (direction /= 'inverse') error stop 'nested_equilibrium: bootstrap needs direction = inverse'
        if (any(pressure /= 0) .or. any(pressure_values /= 0) .or. pressure_type /= 'power_series') &
            error stop 'nested_equilibrium: bootstrap takes the pressure from the kinetic profiles'
        if (last(density) + max(last(electron_temperature), last(ion_temperature)) > kmax) &
            error stop 'nested_equilibrium: the product of the kinetic profiles exceeds degree 32'
        if (transport) then
            if (any([density, electron_temperature, ion_temperature] /= 0)) error stop &
                'nested_equilibrium: transport_file holds the density and gives the temperatures'
            call profile_case_read(trim(transport_file), steady, reason)
            if (reason == '' .and. (steady%equilibrium /= '' .or. steady%table /= '' .or. &
                steady%density(1) <= 0)) reason = 'needs density and no equilibrium or table'
            if (reason == '' .and. steady%model%ohmic) &
                reason = 'total_current gives the ohmic heating, not model%ohmic'
            call composition(steady%model, main_ions, all_ions, pair, effective)
            if (reason == '' .and. neoclassical_radii > 0 .and. &
                (effective > steady%model%charge*(1 + 1.0e-12_dp) .or. steady%tungsten > 0)) &
                reason = 'neoclassical_radii holds a plasma of one ion species'
            if (reason /= '') then
                write (error_unit, '(a)') trim(transport_file)//': '//reason
                error stop 1
            end if
        else if (.not. (density(0) > 0 .and. electron_temperature(0) > 0 .and. ion_temperature(0) > 0 &
            .and. effective_charge >= 1)) then
            error stop 'nested_equilibrium: bootstrap needs density, temperatures and effective_charge >= 1'
        end if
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

    subroutine admit_fast()
        type(fast_ion_profiles_t) :: ions, more
        integer :: n, k, local
        n = count(fast_rho > 0)
        if (any(fast_ion_files /= '')) then
            if (.not. transport .or. n > 0 .or. any(steady%beam_power > 0)) error stop 'nested_equilibrium:' &
                //' fast_ion_files needs transport_file, without beam_power and fast_rho'
            call check_anisotropy()
            do k = 1, size(fast_ion_files)
                if (fast_ion_files(k) == '') cycle
                call fast_ion_read(trim(fast_ion_files(k)), more, local)
                if (local == 0 .and. allocated(ions%rho)) then
                    call fast_ion_add(ions, more, local)
                else if (local == 0) then
                    ions = more
                end if
                if (local /= 0) then
                    write (error_unit, '(a)') trim(fast_ion_files(k))
                    error stop 'nested_equilibrium: no table of fast ions, or other shells than the first'
                end if
            end do
            if (abs(ions%rho(0)) > 0 .or. abs(ions%rho(size(ions%volume)) - 1) > 1.0e-9_dp) &
                error stop 'nested_equilibrium: fast_ion_files have to reach from 0 to 1'
            fast = steady_fast_source(ions, fast_alphas, hot_anisotropy, hot_critical_field)
            return
        end if
        if (n == 0) then
            if (any(abs(fast_parallel) > 0) .or. any(abs(fast_perpendicular) > 0)) &
                error stop 'nested_equilibrium: fast_parallel and fast_perpendicular need fast_rho'
            fast%alphas = fast_alphas
            return
        end if
        if (.not. transport) error stop 'nested_equilibrium: fast_rho needs transport_file'
        if (n < 2 .or. any(fast_rho(2:n) <= fast_rho(:n - 1)) .or. any(fast_rho(n + 1:) > 0) .or. &
            any(fast_parallel < 0) .or. any(fast_perpendicular < 0)) error stop &
            'nested_equilibrium: fast_rho has to rise from above 0, with pressures of 0 or more'
        call check_anisotropy()
        fast = steady_fast_t(fast_alphas, hot_anisotropy, hot_critical_field, fast_rho(:n), &
            fast_parallel(:n), fast_perpendicular(:n))
    end subroutine

    subroutine check_anisotropy()
        if (abs(hot_anisotropy - 1) > 0 .and. .not. (hot_critical_field > 0 .and. &
            hot_anisotropy > 0)) error stop 'nested_equilibrium: hot_anisotropy needs hot_critical_field'
        if (abs(hot_anisotropy - 1) > 0 .and. (neoclassical_radii > 0 .or. &
            len_trim(coil_growth_file) > 0)) error stop 'nested_equilibrium: hot_anisotropy excludes' &
            //' neoclassical_radii and coil_growth_file'
    end subroutine

    subroutine bootstrap_update(sf, surfaces)
        ! the bootstrap current of the field of sf joins the prescribed current
        type(sf_map_t), intent(inout) :: sf
        type(bootstrap_surface_t), allocatable, intent(out) :: surfaces(:)
        real(dp), allocatable :: knots(:), values(:), slopes(:)
        real(dp), allocatable :: ohmic(:), ohmic_slopes(:)
        real(dp) :: pressure_change, limit, other
        integer :: k, local
        call bootstrap_surfaces(sf, surfaces, local)
        if (local /= 0) call fail('bootstrap: a surface average is not finite')
        pressure_change = 0
        if (transport) call transport_update(sf, pressure_change)
        if (neoclassical_radii > 0) then
            call neoclassical_parallel(sf, surfaces, plasma, neoclassical, neoclassical_radii, &
                parallel_current, neoclassical_change, neoclassical_solved, local)
            if (local /= NEOCLASSICAL_OK) call fail('bootstrap: the drift-kinetic solution failed')
        else
            parallel_current = bootstrap_parallel(surfaces, plasma, nfp)
        end if
        call bootstrap_enclosed(sf, surfaces, parallel_current, knots, values, slopes, helicity)
        bootstrap_share = values(size(values))
        if (allocated(fast%source)) then
            associate (o => fast%source)
                call bootstrap_enclosed(sf, surfaces, sqrt(surfaces%b2)*[(interpolate( &
                    (o%rho(:size(o%volume) - 1) + o%rho(1:))/2, o%current, sqrt(surfaces(k)%s)), &
                    k=1, size(surfaces))], knots, ohmic, ohmic_slopes, helicity, part=.true.)
            end associate
            fast_current = ohmic(size(ohmic))
            values = values + ohmic; slopes = slopes + ohmic_slopes
        end if
        if (abs(total_current) > 0) then
            call bootstrap_enclosed(sf, surfaces, ohmic_parallel(surfaces, plasma, nfp), knots, &
                ohmic, ohmic_slopes, helicity, part=.true.)
            loop_voltage = (total_current - prescribed_current(1.0_dp) - values(size(values))) &
                /ohmic(size(ohmic))
            values = values + loop_voltage*ohmic; slopes = slopes + loop_voltage*ohmic_slopes
        end if
        if (sawtooth_iota > 0) then
            ! Without helical field the enclosed current is proportional to iota
            do k = 1, size(surfaces)
                limit = surface_current(surfaces(k))*sawtooth_iota/abs(surfaces(k)%iota)
                other = prescribed_current(surfaces(k)%s)
                if (abs(values(k + 1) + other) > abs(limit)) then
                    values(k + 1) = limit - other; slopes(k + 1) = huge(1.0_dp)
                end if
            end do
            ! Other meshes, as those of the error band, read the limited current between the knots
            where (slopes > 0.1_dp*huge(1.0_dp)) slopes = monotone_slopes(knots, values)
        end if
        if (.not. all(ieee_is_finite(values))) call fail('bootstrap: the current is not finite')
        bootstrap_change = 1
        if (allocated(bootstrap_values)) bootstrap_change = &
            max(pressure_change, maxval(abs(values - bootstrap_values))/max(tiny(1.0_dp), &
            maxval(abs(values))))
        print '(a,i0,a,es14.6,a,es10.3)', 'bootstrap: equilibria ', bootstrap_iterations, &
            ', current (A) ', values(size(values)), ', change ', bootstrap_change
        bootstrap_knots = knots; bootstrap_values = values; bootstrap_slopes = slopes
        do k = 1, sf%nrad
            sf%current_target(k) = current_target(sf%rho(k)**2)
        end do
    end subroutine

    subroutine write_steady(surfaces)
        type(bootstrap_surface_t), intent(in) :: surfaces(:)
        character(12), parameter :: name(observables) = [character(12) :: 'te_axis', 'ti_axis', &
            'ne_axis', 'stored', 'fusion', 'heating', 'confinement'], unit(observables) = &
            [character(12) :: 'eV', 'eV', 'm^-3', 'J', 'W', 'W', 's']
        integer :: k
        do k = 1, observables
            call result%write('transport_'//trim(name(k)), transport_values(k), trim(unit(k)), &
                trim(observable_name(k)(:index(observable_name(k), '[') - 1)))
        end do
        if (allocated(fast%source)) then
            call result%write('fast_current', fast_current, 'A', &
                'enclosed current at the edge that fast_ion_files drive with the electrons they drag')
            call result%write('fast_heating', fast%source%inside(fast%source%electrons &
                + fast%source%ions + fast%source%thermal, steady%edge), 'W', &
                'their power to the plasma inside of the edge of the transport model')
        end if
        call result%write('fast_energy', steady_pressure%fast_energy, 'J', &
            'energy of the fast ions, 3/2 of their mean pressure, not part of transport_stored')
        call result%write('alpha_energy', steady_pressure%alpha_energy, 'J', &
            'share of the alpha particles in it')
        call result%write('fast_parallel', steady_pressure%parallel, 'Pa', &
            'surface average of the pressure of the fast ions along the field', dims='profile')
        call result%write('fast_perpendicular', steady_pressure%perpendicular, 'Pa', &
            'the same across the field', dims='profile')
        if (allocated(steady_pressure%hot)) then
            call result%write('fast_missed', steady_pressure%missed, '1', 'largest error of' &
                //' fast_perpendicular - fast_parallel in the equilibrium over its maximum')
            call result%write('firehose_margin', minval(surfaces%firehose), '1', &
                'smallest 1 - mu0 (p_par - p_perp)/B^2, negative where firehose modes grow')
            call result%write('mirror_margin', minval(surfaces%mirror), '1', &
                'smallest 1 + mu0 (dp_perp/dB)/B, negative where mirror modes grow')
        end if
        call result%write('profile_s', plasma%knots, '1', 'normalised toroidal flux', &
            dims='profile')
        call result%write('electron_density', plasma%values(:, 1), 'm^-3', 'electron density', &
            dims='profile')
        call result%write('ion_density', plasma%values(:, 1)*plasma%ion_share, 'm^-3', &
            'density of all thermal ions', dims='profile')
        call result%write('electron_temperature', plasma%values(:, 2), 'eV', &
            'electron temperature', dims='profile')
        call result%write('ion_temperature', plasma%values(:, 3), 'eV', 'ion temperature', &
            dims='profile')
    end subroutine

    subroutine transport_update(sf, change)
        ! steady density, temperatures and pressure on the surfaces of sf. change: that of the
        ! pressure over its maximum
        type(sf_map_t), intent(inout) :: sf
        real(dp), intent(out) :: change
        real(dp) :: before(sf%nrad)
        character(:), allocatable :: reason
        integer :: k
        call steady_profiles(steady, sf, helicity, loop_voltage, fast, plasma, steady_pressure, &
            transport_values, reason)
        if (reason /= '') call fail(trim(transport_file)//': '//reason)
        before = sf%pres
        associate (p => steady_pressure)
            call profile%set_hermite_pressure(plasma%knots, mu0*p%values, mu0*p%slopes)
            call sf_map_set_pressure(sf, plasma%knots, mu0*p%values, mu0*p%slopes)
            change = maxval(abs(sf%pres - before))/maxval(abs(sf%pres))
            if (.not. allocated(p%hot)) return
            ! Every later map, like those of the error band, starts with the last species
            hot = p%hot
            hot%profile = mu0*hot%profile
            if (allocated(sf%hot_pres)) then
                before = sf%hot_pres
            else
                before = 0
            end if
            sf%hot = hot
            sf%hot_pres = [(hot%at(sf%rho(k)**2), k=1, sf%nrad)]
            change = max(change, maxval(abs(sf%hot_pres - before))/maxval(abs(sf%pres)))
        end associate
    end subroutine

    subroutine bootstrap_loop(sf, sf_report, surfaces)
        ! Fixed point: the current of the solved equilibrium enters the next solve,
        ! which starts from the last map.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        type(bootstrap_surface_t), allocatable, intent(out) :: surfaces(:)
        options%continuation = .false.; options%mpol_start = 0
        do bootstrap_iterations = 1, max_current_iterations
            call bootstrap_update(sf, surfaces)
            if (bootstrap_change <= current_tolerance) return
            if (free_boundary) then
                call spline_fourier_free_boundary(sf, sf_report)
            else if (smooth) then
                call nested_smooth(sf, smooth_start, options, sf_report, solve_status)
            else
                call nested_fixed_boundary(sf, options, sf_report, solve_status, &
                    (sf_report%initial_gradient))
            end if
            if (solve_status /= SF_OK) call fail('bootstrap: the equilibrium with the updated' &
                //' current did not converge')
        end do
        call fail('bootstrap: the current did not settle within max_current_iterations')
    end subroutine

    subroutine study_stability(sf, sf_report, neighbour, factor)
        ! Modes of stability_files. factor > 0: band of a rate over its change with neighbour
        type(sf_map_t), intent(in) :: sf, neighbour
        type(sf_map_report_t), intent(in) :: sf_report
        real(dp), intent(in) :: factor
        type(state_mode_t) :: modes(size(stability_files)), other
        type(state_margin_t) :: margins(size(stability_files))
        type(sf_vacuum_t), allocatable :: outside
        character(:), allocatable :: reason
        real(dp) :: band(size(stability_files))
        integer :: k, n
        logical :: pressure_balance
        if (solve_status /= SF_OK .or. along_curve) &
            call fail('stability_files needs a converged state and no curve_c')
        pressure_balance = free_boundary .and. free_closure == 'pressure'
        if (free_boundary .and. .not. (pressure_balance .and. allocated(sf%current_target))) &
            call fail('stability_files with a free boundary needs free_closure = pressure and' &
                //' prescribe_current')
        n = findloc(stability_files /= '', .true., 1, back=.true.)
        band = -1
        do k = 1, n
            if (pressure_balance) then
                call state_stability(sf, trim(stability_files(k)), modes(k), reason, exterior)
            else
                call state_stability(sf, trim(stability_files(k)), modes(k), reason)
            end if
            if (len(reason) > 0) call fail(trim(stability_files(k))//': '//reason)
            print '(3a,es12.4,a,2i4)', 'stability of the state, ', trim(stability_files(k)), &
                ': growth rate', modes(k)%rate, ' 1/s, largest harmonic', modes(k)%m, modes(k)%n
            if (factor > 0) then
                call state_stability(neighbour, trim(stability_files(k)), other, reason, &
                    slopes=.false.)
                if (len(reason) == 0) band(k) = factor*abs(other%rate - modes(k)%rate)
            end if
            if (stability_margin(k) == '') cycle
            if (smooth .or. all(stability_margin(k) /= [character(8) :: 'pressure', 'current'])) &
                call fail('stability_margin is pressure or current without smooth_start')
            margin_report = sf_report
            if (allocated(outside)) deallocate (outside)
            if (pressure_balance) outside = exterior
            call state_margin(sf, trim(stability_files(k)), merge(MARGIN_PRESSURE, &
                MARGIN_CURRENT, stability_margin(k) == 'pressure'), solve_again, margins(k), reason, vac=outside)
            if (len(reason) > 0) call fail(trim(stability_files(k))//': '//reason)
            print '(5a,f9.5)', '  marginal at ', trim(merge('least ', '      ', margins(k)%open)), &
                ' the ', trim(stability_margin(k)), ' times', margins(k)%factor
        end do
        call write_stability(sf, modes(:n), margins(:n), band(:n), n)
    end subroutine study_stability

    subroutine study_surfaces(sf, neighbour, factor)
        ! Rational surfaces and islands of the state. factor > 0: band over the change with neighbour
        type(sf_map_t), intent(in) :: sf, neighbour
        real(dp), intent(in) :: factor
        type(sf_linear_t) :: linear
        type(rational_state_t) :: found, other
        character(*), parameter :: by = 'd rational_s / d ln of '
        character(:), allocatable :: reason
        integer :: k, ok
        logical :: outside
        if (solve_status /= SF_OK .or. along_curve) &
            call fail('rational_n needs a converged state and no curve_c')
        outside = free_boundary .and. free_closure == 'pressure' .and. allocated(sf%current_target)
        if (free_boundary .and. .not. outside) call fail('rational_n with a free boundary needs' &
            //' free_closure = pressure and prescribe_current')
        if (outside) then
            call linear%init(sf, ok, exterior)
        else
            call linear%init(sf, ok)
        end if
        if (ok /= 0) call fail('rational_n: the equilibrium has no regular Hessian')
        associate (n => pack(rational_n, rational_n > 0))
            if (outside) then
                call rational_surfaces(sf, n, rational_m, found, ok, linear, exterior)
            else
                call rational_surfaces(sf, n, rational_m, found, ok, linear)
            end if
            if (ok /= 0) call fail('rational_n: derivatives of the positions')
            if (factor > 0) call rational_surfaces(neighbour, n, rational_m, other, ok)
        end associate
        if (size(found%surface) == 0) then
            print '(a)', 'no rational surface of rational_n'
            return
        end if
        if (island_widths) then
            if (outside) then
                call rational_islands(sf, island_input(), found, reason)
            else
                call rational_islands(sf, island_input(), found, reason, linear)
            end if
            if (len(reason) > 0) print '(a)', reason
        end if
        associate (o => found%surface)
            print '(a)', '   m   n     rho  d rho/d ln p, I        width of the island'
            do k = 1, size(o)
                print '(2i4,f8.4,2es12.3,f10.4)', o(k)%m, o(k)%n, sqrt(o(k)%s), o(k)%slope%pressure/(2*sqrt(o(k)%s)), &
                    o(k)%slope%current/(2*sqrt(o(k)%s)), o(k)%width
            end do
            call result%write('rational_mode', reshape([(real(o(k)%m, dp), real(o(k)%n, dp), k=1, size(o))], &
                [2, size(o)]), '1', 'm and n, m iota + n = 0', dims='m_n,rational_surface')
            call result%write('rational_s', o%s, '1', 'normalised toroidal flux of the surface', &
                dims='rational_surface')
            call result%write('rational_shear', o%shear, '1', 'd iota / d s there', dims='rational_surface')
            call result%write('rational_ln_pressure', o%slope%pressure, '1', &
                by//'the pressure, current, flux and edge held', dims='rational_surface')
            call result%write('rational_ln_current', o%slope%current, '1', &
                by//trim(merge('the enclosed current', 'iota                ', prescribe_current)), &
                dims='rational_surface')
            call result%write('rational_ln_flux', o%slope%flux, '1', by//'phiedge', dims='rational_surface')
            call result%write('rational_current_profile', &
                reshape([(o(k)%slope%current_profile, k=1, size(o))], &
                [size(o(1)%slope%current_profile), size(o)]), trim(merge('1/A', '1  ', prescribe_current)), &
                'd rational_s / d enclosed current at the radial points, or / d coefficients of iota', &
                dims='current_coefficient,rational_surface')
            call result%write('rational_pressure_profile', &
                mu0*reshape([(o(k)%slope%pressure_profile, k=1, size(o))], &
                [size(o(1)%slope%pressure_profile), size(o)]), '1/Pa', 'd rational_s / d pressure: in' &
                //' its coefficients, or its values and then its slopes in s at the knots', &
                dims='pressure_coefficient,rational_surface')
            if (factor > 0) then
                if (size(other%surface) == size(o)) call result%write('rational_s_band', &
                    factor*abs(other%surface%s - o%s), '1', 'estimated error band of rational_s by the' &
                    //' resolution of the equilibrium', dims='rational_surface')
            end if
            if (.not. island_widths) return
            call result%write('island_width', o%width, '1', 'full width in rho of the saturated island,' &
                //' -1 without an answer', dims='rational_surface')
            call result%write('island_range', reshape([(o(k)%range, k=1, size(o))], [2, size(o)]), '1', &
                'range of island_width by the constants of the balance', dims='low_high,rational_surface')
            call result%write('island_seed', o%seed, '1', 'width from which the island grows, 0 if by itself', &
                dims='rational_surface')
            call result%write('island_overlapping', merge(1.0_dp, 0.0_dp, o%overlapping), '1', &
                '1 where the island reaches the next resonance, the axis or the edge', dims='rational_surface')
            if (.not. outside) call result%write('island_ln', reshape([(o(k)%width_ln, k=1, size(o))], &
                [3, size(o)]), '1', 'd island_width / d ln of pressure, current and phiedge', &
                dims='pressure_current_flux,rational_surface')
        end associate
    end subroutine study_surfaces

    type(island_input_t) function island_input() result(input)
        input%conduction = island_conduction
        if (bootstrap) input%plasma = plasma
        ! A stellarator needs harmonics n/nfp of the Boozer angles too
        if (ntor > 0) input%boozer = [24, 12]
    end function island_input

    subroutine study_sequence(sf, sf_report)
        ! States with scaled profiles at the fixed edge, each from the one before
        type(sf_map_t), intent(in) :: sf
        type(sf_map_report_t), intent(in) :: sf_report
        type(rational_state_t) :: before, now
        type(sf_map_t) :: map
        type(state_mode_t) :: mode
        character(:), allocatable :: reason, events(:)
        real(dp), allocatable :: factors(:, :), s(:, :), width(:, :), rate(:, :), number(:, :), more(:, :), iota(:, :)
        integer :: steps, modes, k, i, ok, last
        if (free_boundary .or. smooth .or. along_curve .or. solve_status /= SF_OK) &
            call fail('a sequence needs a converged state with a fixed boundary')
        steps = findloc(min(sequence_pressure, sequence_current) < huge(1.0_dp), .true., 1, back=.true.)
        if (any(sequence_pressure < 0)) call fail('sequence_pressure must not be negative')
        modes = count(stability_files /= '')
        if (any(stability_files(:modes) == '')) call fail('stability_files has gaps')
        if (modes == 0 .and. all(rational_n <= 0)) &
            call fail('a sequence needs rational_n or stability_files')
        allocate (factors(2, steps), s(0, steps), width(0, steps), number(2, 0), rate(modes, steps), iota(2, steps))
        factors(1, :) = merge(sequence_pressure(:steps), 1.0_dp, sequence_pressure(:steps) < huge(1.0_dp))
        factors(2, :) = merge(sequence_current(:steps), 1.0_dp, sequence_current(:steps) < huge(1.0_dp))
        map = sf; margin_report = sf_report; last = 0
        do k = 1, steps
            call scaled_state(sf, factors(1, k), factors(2, k), map)
            call solve_again(map, ok)
            if (ok /= SF_OK) call fail('sequence: no equilibrium at a factor, take smaller steps')
            print '(a,i0,2(a,f8.4))', 'state ', k, ': pressure times ', factors(1, k), ', current times ', &
                factors(2, k)
            iota(:, k) = [iota_of(map, 0.0_dp), iota_of(map, 1.0_dp)]
            print '(a,2f9.5)', '  iota on the axis and at the edge', iota(:, k)
            do i = 1, modes
                call state_stability(map, trim(stability_files(i)), mode, reason, slopes=.false.)
                if (len(reason) > 0) call fail(trim(stability_files(i))//': '//reason)
                rate(i, k) = mode%rate
                print '(3a,es12.4)', '  ', trim(stability_files(i)), ': growth rate [1/s]', mode%rate
            end do
            if (all(rational_n <= 0)) cycle
            call rational_surfaces(map, pack(rational_n, rational_n > 0), rational_m, now, ok)
            if (island_widths) then
                call rational_islands(map, island_input(), now, reason)
                if (len(reason) > 0) print '(2a)', '  ', reason
            end if
            if (k == 1) before = now
            if (k == 1) then
                now%surface%track = [(i, i=1, size(now%surface))]
                last = size(now%surface)
                allocate (character(96) :: events(0))
            else
                call follow_surfaces(before, now, last, events)
            end if
            if (last > size(s, 1)) then
                allocate (more(last, steps), source=-1.0_dp)
                more(:size(s, 1), :) = s; s = more
                more = -1
                more(:size(width, 1), :) = width; call move_alloc(more, width)
                allocate (more(2, last))
                more(:, :size(number, 2)) = number; call move_alloc(more, number)
            end if
            do i = 1, size(events)
                print '(2a)', '  ', trim(events(i))
            end do
            do i = 1, size(now%surface)
                associate (o => now%surface(i))
                    s(o%track, k) = o%s; width(o%track, k) = o%width
                    number(:, o%track) = [real(o%m, dp), real(o%n, dp)]
                    print '(a,i3,a,2i4,a,f8.4,a,f8.4)', '  surface', o%track, ', m n', o%m, o%n, ', rho', sqrt(o%s), &
                        ', width', o%width
                end associate
            end do
            before = now
        end do
        call result%write('sequence_factor', factors, '1', 'pressure and current over those of the state', &
            dims='pressure_current,sequence')
        call result%write('sequence_iota', iota, '1', 'iota on the axis and at the edge', &
            dims='axis_edge,sequence')
        if (modes > 0) call result%write('sequence_rate', rate, '1/s', 'stability_rate of each state', &
            dims='stability,sequence')
        if (last == 0) return
        call result%write('sequence_mode', number, '1', 'm and n of the surfaces met, m iota + n = 0', &
            dims='m_n,sequence_surface')
        call result%write('sequence_s', s, '1', 'their normalised toroidal flux, -1 where absent', &
            dims='sequence_surface,sequence')
        if (island_widths) call result%write('sequence_width', width, '1', 'full width in rho of their' &
            //' saturated islands, -1 without an answer', dims='sequence_surface,sequence')
    end subroutine study_sequence

    real(dp) function iota_of(map, s) result(iota)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: s
        real(dp) :: p, integral
        call map%profile%evaluate(s, iota, p, integral)
    end function iota_of

    subroutine solve_again(map, status, vac)
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        type(sf_vacuum_t), intent(inout), optional :: vac
        type(nested_options_t) :: near
        real(dp) :: circulation
        character(256) :: note
        if (present(vac)) then
            ! From the near state, not again through the coarse and the pressure-free one
            near = options
            near%continuation = .false.; near%mpol_start = 0
            circulation = vac%circulation
            call nested_free_boundary(map, coils, near, margin_report, status, note, vac, circulation)
            return
        end if
        call nested_fixed_boundary(map, options, margin_report, status, &
            (margin_report%initial_gradient))
    end subroutine solve_again

    subroutine write_stability(sf, modes, margins, band, n)
        type(sf_map_t), intent(in) :: sf
        integer, intent(in) :: n
        type(state_mode_t), intent(in) :: modes(n)
        type(state_margin_t), intent(in) :: margins(n)
        real(dp), intent(in) :: band(n)
        character(*), parameter :: rate = 'stability_rate', by = 'd stability_rate / d ln of '
        real(dp), allocatable :: p(:, :), c(:, :), edge(:, :, :)
        integer :: k, np, nc
        do k = 1, n
            call result%attribute(rate//'_input_'//achar(iachar('0') + k/10)//achar(iachar('0') &
                + mod(k, 10)), trim(modes(k)%problem)//' '//trim(stability_files(k)))
        end do
        call result%write(rate, modes%rate, '1/s', 'largest growth rate of each of' &
            //' stability_files, 0 if stable. Ballooning: sign(gamma^2) sqrt(|gamma^2|) of' &
            //' the most unstable surface', dims='stability')
        if (all(band >= 0)) call result%write(rate//'_band', band, '1/s', &
            'estimated error band of stability_rate by the resolution of the equilibrium', dims='stability')
        call result%write('stability_frequency', modes%frequency, '1/s', &
            'angular frequency of the mode', dims='stability')
        call result%write('stability_mode', reshape([(real(modes(k)%m, dp), real(modes(k)%n, dp), &
            k=1, n)], [2, n]), '1', 'largest harmonic exp(i(m theta + n phi))', dims='m_n,stability')
        call result%write('stability_surface', modes%surface, '1', 's of its resonance or of the' &
            //' ballooning mode, -1 without a resonance', dims='stability')
        call result%write('stability_force_error', modes%force_error, '1', &
            'force_error of the state in the flux coordinates of the modes', dims='stability')
        call result%write('stability_ln_pressure', modes%slope%pressure, '1/s', &
            by//'the pressure, current, flux and edge held', dims='stability')
        call result%write('stability_ln_hot_pressure', modes%slope%hot, '1/s', &
            by//'the anisotropic pressure alone', dims='stability')
        call result%write('stability_ln_current', modes%slope%current, '1/s', &
            by//trim(merge('the enclosed current', 'iota                ', prescribe_current)), &
            dims='stability')
        call result%write('stability_ln_flux', modes%slope%flux, '1/s', by//'phiedge', dims='stability')
        call result%write('stability_ln_density', modes%slope%density, '1/s', &
            by//'mass_density, resistivity held', dims='stability')
        call result%write('stability_ln_resistivity', modes%slope%resistivity, '1/s', &
            by//'resistivity', dims='stability')
        call result%write('stability_ln_conductance', modes%slope%conductance, '1/s', &
            by//'the conductance of wall and coils', dims='stability')
        np = 0; nc = 0
        do k = 1, n
            if (.not. allocated(modes(k)%slope%pressure_profile)) cycle
            np = size(modes(k)%slope%pressure_profile); nc = size(modes(k)%slope%current_profile)
        end do
        if (np > 0) then
            allocate (p(np, n), c(nc, n), edge(sf%nmode, 2, n), source=0.0_dp)
            do k = 1, n
                if (.not. allocated(modes(k)%slope%pressure_profile)) cycle
                p(:, k) = mu0*modes(k)%slope%pressure_profile; c(:, k) = modes(k)%slope%current_profile
                if (allocated(modes(k)%slope%edge)) edge(:, :, k) = modes(k)%slope%edge
            end do
            call result%write('stability_pressure_profile', p, '1/s/Pa', 'd stability_rate / d pressure: in' &
                //' its coefficients, or its values and then its slopes in s at the knots', &
                dims='pressure_coefficient,stability')
            call result%write('stability_current_profile', c, trim(merge('1/s/A', '1/s  ', prescribe_current)), &
                'd stability_rate / d enclosed current at stability_current_s, or / d iota as for the pressure', &
                dims='current_coefficient,stability')
            if (prescribe_current) call result%write('stability_current_s', sf%rho**2, '1', &
                'normalised flux of stability_current_profile', dims='current_coefficient')
            if (free_boundary) call result%write('stability_edge_current', modes%slope%edge_current, '1/s/A', &
                'd stability_rate / d current of the whole plasma in the vacuum field, added to that of' &
                //' stability_current_profile', dims='stability')
            if (.not. free_boundary) call result%write('stability_edge', edge, '1/s/m', &
                'd stability_rate / d R and Z coefficient of each harmonic of the edge', &
                dims='map_harmonic,r_z,stability')
        end if
        if (all(stability_margin(:n) == '')) return
        call result%write('stability_margin_factor', margins%factor, '1', 'factor of the pressure or' &
            //' current at the marginal point, 1 where stability_margin is not set', dims='stability')
        call result%write('stability_margin_open', merge(1.0_dp, 0.0_dp, margins%open), '1', &
            '1 where no marginal point was met up to stability_margin_factor', dims='stability')
        call result%write('stability_margin_change', merge(0.0_dp, margins%change, margins%open .or. &
            stability_margin(:n) == ''), '1', 'its change in the last step of the search', dims='stability')
        call result%write('stability_margin_ln_pressure', margins%slope%pressure, '1', &
            'd ln(stability_margin_factor) / d ln pressure', dims='stability')
        call result%write('stability_margin_ln_current', margins%slope%current, '1', &
            'd ln(stability_margin_factor) / d ln current', dims='stability')
        call result%write('stability_margin_ln_flux', margins%slope%flux, '1', &
            'd ln(stability_margin_factor) / d ln phiedge', dims='stability')
    end subroutine write_stability

    subroutine coil_derivatives(sf, sf_report, neighbour, factor)
        ! Growth rate, deviation from quasi-symmetry and their derivatives. With factor > 0 each result f has the band
        ! factor |f(neighbour) - f(sf)| (nested_error_band).
        type(sf_map_t), intent(in) :: sf, neighbour
        real(dp), intent(in) :: factor
        type(sf_map_report_t), intent(in) :: sf_report
        type(sf_linear_t) :: linear
        type(sf_linear_t) :: near
        type(sf_vacuum_t) :: outside
        type(coil_growth_t) :: growth, other
        type(coil_slope_t) :: slope, near_slope
        character(:), allocatable :: reason
        character(256) :: note
        character(*), parameter :: about = 'estimated error band of '
        real(dp), allocatable :: current(:), s(:)
        real(dp) :: error, near_error
        logical :: bands
        integer :: k, ok
        if (.not. (free_boundary .and. free_closure == 'pressure' .and. len_trim(coils_file) > 0 .and. &
            solve_status == SF_OK)) &
            call fail('coil_growth_file and symmetry_surfaces need a converged free boundary with' &
                //' pressure balance and coils_file')
        s = pack(symmetry_surfaces, symmetry_surfaces >= 0)
        if (any(s <= 0 .or. s >= 1)) call fail('symmetry_surfaces must lie between 0 and 1')
        select type (coils)
        type is (sf_direct_field_t)
            call linear%init(sf, ok, exterior)
            if (ok /= 0) call fail('derivatives in the coils: the equilibrium has no regular Hessian' &
                //' or no prescribed current')
            bands = factor > 0
            if (bands) then
                call nested_vacuum(neighbour, coils, options, outside, ok, note)
                if (ok == SF_OK) then
                    outside%hold_circulation = .true.
                    outside%circulation = mu0*current_target(1.0_dp)
                    call near%init(neighbour, ok, outside)
                end if
                bands = ok == 0
            end if
            current = coils%weight
            call result%write('coil_current', current, 'A', 'current of each coil', dims='coil')
            call result%write('coil_points', coils%coils%a, 'm', 'points of the coils', dims='xyz,point')
            call result%write('coil_first', [(real(coils%coils%first(k), dp), k=1, coils%coils%ncoil)], &
                '1', 'first point of each coil', dims='coil')
            if (size(s) > 0) then
                call coil_symmetry(linear, sf, exterior, coils, s, helicity, error, slope, ok)
                if (ok /= 0) call fail('symmetry_surfaces: derivative of the deviation')
                call result%write('symmetry_error', error, '1', &
                    'root mean square deviation from quasi-symmetry on symmetry_surfaces')
                call result%write('symmetry_coil_current', slope%current, '1', &
                    'd symmetry_error / d ln(current) of each coil', dims='coil')
                call result%write('symmetry_coil_points', slope%points, '1/m', &
                    'd symmetry_error / d point of the coils', dims='xyz,point')
                if (bands) call coil_symmetry(near, neighbour, outside, coils, s, helicity, near_error, near_slope, ok)
                if (bands .and. ok == 0) then
                    call result%write('symmetry_error_band', factor*abs(near_error - error), '1', about//'symmetry_error')
                    call result%write('symmetry_coil_current_band', factor*abs(near_slope%current - slope%current), &
                        '1', about//'symmetry_coil_current', dims='coil')
                    call result%write('symmetry_coil_points_band', factor*abs(near_slope%points - slope%points), &
                        '1/m', about//'symmetry_coil_points', dims='xyz,point')
                end if
            end if
            if (len_trim(coil_growth_file) == 0) return
            call coil_growth(linear, sf, exterior, coils, trim(coil_growth_file), growth, reason)
            if (len(reason) > 0) call fail('coil_growth_file: '//reason)
            call result%write('growth_rate', growth%rate, '1/s', &
                'largest growth rate of the mode family of coil_growth_file, 0 if stable')
            if (.not. growth%rate > 0) return
            call result%write('growth_mode', real([growth%m, growth%n], dp), '1', &
                'largest harmonic of the mode', dims='m_n')
            call result%write('growth_coil_current', growth%current, '1/s', &
                'd growth_rate / d ln(current) of each coil', dims='coil')
            call result%write('growth_coil_points', growth%points, '1/s/m', &
                'd growth_rate / d point of the coils', dims='xyz,point')
            if (bands) call coil_growth(near, neighbour, outside, coils, trim(coil_growth_file), other, reason)
            if (bands) bands = len(reason) == 0 .and. same_mode(growth, other)
            if (bands) then
                call result%write('growth_rate_band', factor*abs(other%rate - growth%rate), '1/s', about//'growth_rate')
                call result%write('growth_coil_current_band', factor*abs(other%current - growth%current), '1/s', &
                    about//'growth_coil_current', dims='coil')
                call result%write('growth_coil_points_band', factor*abs(other%points - growth%points), '1/s/m', &
                    about//'growth_coil_points', dims='xyz,point')
            end if
            if (len_trim(displaced_coils(1)) > 0) call follow_coils(linear, sf_report, coils, growth)
        end select
    end subroutine

    subroutine follow_coils(linear, sf_report, start, first)
        ! Growth rates and derivatives for each file of displaced_coils. The harmonics of the mode are
        ! those of the first state, found again by its largest one.
        type(sf_linear_t), intent(in) :: linear
        type(sf_map_report_t), intent(in) :: sf_report
        type(sf_direct_field_t), intent(in) :: start
        type(coil_growth_t), intent(in) :: first
        type(sf_map_t) :: whole
        type(sf_direct_field_t) :: field
        type(sf_vacuum_t) :: vac
        type(sf_linear_t) :: from, moved
        type(coil_growth_t) :: growth
        type(nested_options_t) :: grid
        character(:), allocatable :: reason
        real(dp), allocatable :: rate(:), points(:, :, :)
        integer :: k, files, ok, turns
        files = count(len_trim(displaced_coils) > 0)
        allocate (rate(files), points(3, start%coils%nseg, files))
        turns = 1
        if (displaced_nfp > 0) turns = nfp/displaced_nfp
        if (displaced_nfp < 0 .or. turns*max(1, displaced_nfp) /= merge(nfp, 1, displaced_nfp > 0)) &
            call fail('displaced_nfp must divide nfp')
        call nested_unfold(linear%map, turns, displaced_lasym, whole, ok)
        if (ok /= SF_OK) call fail('displaced_nfp and displaced_lasym: the state cannot be unfolded')
        ! the grid of the first exterior field, so that the first state stays a solution
        grid = options
        if (all(exterior%grid_run > 0)) grid%nystrom_grid = [1, turns]*exterior%grid_run
        call exterior_of(whole, start, grid, vac)
        call from%init(whole, ok, vac)
        if (ok /= 0) call fail('displaced_coils: the equilibrium has no regular Hessian')
        do k = 1, files
            call read_coils(trim(displaced_coils(k)), whole, field)
            if (field%coils%nseg /= start%coils%nseg .or. field%coils%ncoil /= start%coils%ncoil) &
                call fail('displaced_coils: other coils than coils_file in '//trim(displaced_coils(k)))
            call exterior_of(whole, field, grid, vac)
            moved = from
            call moved%follow(tolerance*sf_report%initial_gradient, ok, vac)
            if (ok /= SF_OK) call fail('displaced_coils: no equilibrium near the first one for ' &
                //trim(displaced_coils(k)))
            call coil_growth(moved, moved%map, vac, field, trim(coil_growth_file), growth, reason, turns)
            if (len(reason) > 0) call fail('displaced_coils: '//reason)
            if (.not. same_mode(growth, first)) &
                call fail('displaced_coils: another mode is the fastest in '//trim(displaced_coils(k)))
            rate(k) = growth%rate; points(:, :, k) = growth%points
        end do
        call result%write('displaced_growth_rate', rate, '1/s', &
            'growth rate for each file of displaced_coils', dims='file')
        call result%write('displaced_growth_coil_points', points, '1/s/m', &
            'its derivatives in the points of these coils', dims='xyz,point,file')
    end subroutine

    logical function same_mode(first, second)
        ! Both unstable with the same largest harmonic, where (m, n) and (-m, -n) are one
        type(coil_growth_t), intent(in) :: first, second
        same_mode = first%rate > 0 .and. second%rate > 0 .and. all([abs(first%m), abs(first%n), first%m*first%n] == &
            [abs(second%m), abs(second%n), second%m*second%n])
    end function same_mode

    subroutine exterior_of(map, field, grid, vac)
        ! The exterior of map in the coils of field at the prescribed plasma current
        type(sf_map_t), intent(in) :: map
        type(sf_direct_field_t), intent(in) :: field
        type(nested_options_t), intent(in) :: grid
        type(sf_vacuum_t), intent(out) :: vac
        character(256) :: note
        integer :: ok
        call nested_vacuum(map, field, grid, vac, ok, note)
        if (ok /= SF_OK) call fail('displaced_coils: '//trim(note))
        vac%hold_circulation = .true.
        vac%circulation = mu0*current_target(1.0_dp)
        call vac%rebase(map)
    end subroutine

    subroutine spline_fourier_free_boundary(sf, sf_report)
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        call external_coils(sf)
        if (allocated(sf%current_target)) then
            ! the circulation is the edge current (circulation mu0 I, as
            ! sf_map_enclosed_current)
            call nested_free_boundary(sf, coils, options, sf_report, solve_status, message, exterior, &
                circulation=mu0*current_target(1.0_dp))
        else
            call nested_free_boundary(sf, coils, options, sf_report, solve_status, message, exterior)
        end if
        ! the exported state stays for diagnosis, but it is no equilibrium
        if (solve_status == SF_OK .or. solve_status == SF_NOT_CONVERGED) call export_vacuum(exterior)
        if (len_trim(message) > 0) call fail(trim(message))
    end subroutine

    subroutine flux_surface_start(sf, sf_report, closed)
        ! The boundary becomes the flux surface of the coil field (closed) or
        ! stays the one of the deck, in the slice angle.
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        logical, intent(in) :: closed
        real(dp), allocatable :: r(:, :), z(:, :), left(:, :)
        if (closed) then
            call external_coils(sf)
            call nested_flux_surface(sf, coils, options, sf_report, solve_status, message, r, z, left)
        else
            call nested_slice_start(sf, options, sf_report, solve_status, message, r, z, left)
        end if
        if (len_trim(message) > 0) call fail(trim(message))
        call flux_surface_export(r, z, left)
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

    subroutine direct_free_boundary(fm, sf, report, vac, ok)
        ! The direct map with the last slot of the chart sf free
        ! (sfu_solve_free), the exterior of nested_vacuum, the plasma current
        ! held per solve and corrected by secant steps as in
        ! spline_fourier_free_boundary.
        type(sfu_map_t), intent(inout) :: fm
        type(sf_map_t), intent(inout) :: sf
        type(sfu_report_t), intent(inout) :: report
        type(sf_vacuum_t), intent(out) :: vac
        integer, intent(out) :: ok
        type(sf_map_t) :: start
        real(dp) :: gamma_old, gamma_new, f_new, gamma_prev, f_prev, gscale
        integer :: k, pass
        ! with vacuum_tolerance, the sources are refined on the solved
        ! boundary and the solve repeated until its misfit is within it
        start = sf
        do pass = 1, 3
            call external_coils(sf)
            call nested_vacuum(sf, coils, options, vac, ok, message)
            if (ok /= SF_OK) return
            vac%hold_circulation = .true.
            ! the Schur complement is solved by LU: Newton takes the exact dF/dc
            vac%symmetric = .false.
            call sfu_circulation(fm, sf, vac%circulation, ok)
            message = 'direct: wall circulation'
            if (ok /= SFU_OK) return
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
                call sfu_circulation(fm, sf, gamma_new, ok)
                if (ok /= SFU_OK) return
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

    subroutine external_coils(sf)
        ! The coil field: the groups of mgrid_file at extcur, or the sources
        ! of external_sources. The import may reverse B (theta flip for a
        ! negative toroidal flux); B -> -B with all coil currents reversed is
        ! the same equilibrium. Read once.
        type(sf_map_t), intent(in) :: sf
        type(sf_mgrid_field_t) :: grid_field
        type(sf_direct_field_t) :: direct
        type(mgrid_t) :: grid
        real(dp) :: align
        integer :: local
        if (allocated(coils)) return
        if (len_trim(external_sources) > 0 .or. len_trim(coils_file) > 0) then
            if (len_trim(external_sources) > 0) then
                call sf_direct_field_read(direct, trim(external_sources), local)
                if (local /= 0) call fail('external_sources: cannot read '//trim(external_sources))
            end if
            if (len_trim(coils_file) > 0) then
                call read_coils(trim(coils_file), sf, direct, align)
            else
                call coil_alignment(sf, direct, align)
                if (align < 0) call sf_direct_field_flip(direct)
            end if
            allocate (coils, source=direct)
        else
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
        end if
        print '(a,f8.4)', 'spline_fourier free boundary: mean B . B_coil / |B| |B_coil| at the edge ', &
            align
    end subroutine

    subroutine read_coils(file, sf, field, along)
        ! Coils of a MAKEGRID file at extcur, along the field of sf
        character(*), intent(in) :: file
        type(sf_map_t), intent(in) :: sf
        type(sf_direct_field_t), intent(inout) :: field
        real(dp), intent(out), optional :: along
        integer, allocatable :: circuit(:)
        real(dp), allocatable :: turns(:)
        real(dp) :: align
        integer :: local, ncircuit
        call makegrid_circuits_read(file, field%coils, circuit, turns, ncircuit, local)
        if (local /= 0) call fail('coils: cannot read '//file)
        if (ncircuit > extcur_max) call fail('more coil groups than extcur in '//file)
        field%weight = turns*merge(extcur(max(1, circuit)), 0.0_dp, circuit > 0)
        call coil_alignment(sf, field, align)
        if (align < 0) call sf_direct_field_flip(field)
        if (present(along)) along = align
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
        type(sf_map_report_t) :: sf_report
        type(sfu_map_t) :: fm
        type(sfu_report_t) :: report
        type(sf_vacuum_t) :: vac
        real(dp) :: energy, t0, t1, inverse, u(2), du(2, 3), q(4)
        integer :: rate, count0, count1, i, j, k, local
        call system_clock(count0, rate)
        if (direct_chart == 'solved') then
            call nested_fixed_boundary(sf, options, sf_report, solve_status)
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
        call direct_solve(sf, mp, nt, fm, report, vac, local)
        if (local /= SFU_OK) call fail(trim(message))
        if (free_boundary) call export_vacuum(vac)
        call system_clock(count1)
        t1 = real(count1 - count0, dp)/rate - t0
        if (solve_status /= SFU_OK) print '(a,i0)', 'direct: Newton status ', solve_status
        call sfu_quantities(fm, sf, q, area, local)
        if (local /= SFU_OK) call fail('direct: no zero of u (magnetic axis)')
        magnetic = q(1); kinetic = q(2); volume = q(3); raxis = q(4); energy = q(1) - q(2)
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
        print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,es24.15,a,f9.3,a,f9.3,a,es10.2)', 'direct: elements ', &
            radial_elements, '  degree ', degree, '  mpol ', mp, '  ntor ', nt, '  Newton ', &
            report%iterations, '  W ', energy, '  chart s ', t0, '  solve s ', t1, &
            '  max |s(u(X)) - rho^2| ', inverse
        print '(a,f8.3,a,f8.3,a,f8.3)', 'direct: seconds energy ', report%energy_s, '  Hessian ', &
            report%hessian_s, '  factor ', report%factor_s
        call result%create(run)
        call result%attribute('physical_model', trim(merge('free-boundary ', 'fixed-boundary', &
            free_boundary))//' nested ideal MHD, prescribed iota')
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
        if (error_band .and. solve_status == SFU_OK) call direct_error_bands(fm, sf, q)
        call result%close()
        call direct_export(fm, sf, energy, report, t0 + t1)
        if (solve_status /= SFU_OK) stop 1
    end subroutine

    subroutine direct_solve(chart, mp, nt, fm, report, vac, ok)
        ! The direct map with mp and nt harmonics on the chart, whose edge moves in free boundary. Sets solve_status.
        type(sf_map_t), intent(inout) :: chart
        integer, intent(in) :: mp, nt
        type(sfu_map_t), intent(out) :: fm
        type(sfu_report_t), intent(out) :: report
        type(sf_vacuum_t), intent(out) :: vac
        integer, intent(out) :: ok
        type(sf_map_t) :: basis
        message = 'direct: basis'
        call sf_map_init(basis, nfp, mp, nt, chart%elements, degree, chart%ntheta, chart%nphi, 0, ok)
        if (ok /= SF_OK) return
        message = 'direct: chart'
        call sfu_init(fm, basis, chart, profile, phiedge, 1.0_dp, ok)
        if (ok /= SFU_OK) return
        call sfu_start(fm)
        call sfu_solve(fm, tolerance, max_iterations, report, solve_status, verbose=sf_verbose())
        if (free_boundary .and. solve_status == SFU_OK) call direct_free_boundary(fm, chart, report, vac, ok)
    end subroutine

    subroutine direct_error_bands(fm, chart, q)
        ! Bands of the results q (sfu_quantities) from the solves in two poorer spaces. The given map stays the result.
        ! A chart with a fixed edge keeps the harmonics that the edge needs.
        type(sfu_map_t), intent(in) :: fm
        type(sf_map_t), intent(in) :: chart
        real(dp), intent(in) :: q(4)
        character(*), parameter :: about = 'estimated error band of '
        type(sf_map_t) :: charts(0:2)
        type(sfu_map_t) :: maps(0:2)
        type(sfu_report_t) :: report
        type(sf_vacuum_t) :: vac
        real(dp) :: v(4, 0:2), distance(2), ratio, error(4), section
        integer :: k, ok, solved, mp, nt
        solved = solve_status
        charts(0) = chart; maps(0) = fm; v(:, 0) = q
        do k = 1, 2
            mp = maps(k - 1)%b%mpol - 2; nt = max(maps(k - 1)%b%ntor - 1, min(maps(k - 1)%b%ntor, 1))
            ok = SFU_BAD_INPUT
            if (mp < 1) exit
            call sf_map_resized(charts(k - 1), .false., charts(k), ok, harmonics=free_boundary)
            if (ok == SF_OK) call direct_solve(charts(k), mp, nt, maps(k), report, vac, ok)
            if (ok == SFU_OK) ok = solve_status
            if (ok == SFU_OK) call sfu_quantities(maps(k), charts(k), v(:, k), section, ok)
            if (ok == SFU_OK) call sfu_distance(maps(k - 1), charts(k - 1), maps(k), charts(k), distance(k), ok)
            if (ok /= SFU_OK) exit
        end do
        solve_status = solved
        if (ok /= SFU_OK) then
            call result%attribute('error_band', 'not available: no equilibrium at two coarser resolutions')
            print '(a)', 'error band: no equilibrium at two coarser resolutions'
            return
        end if
        ratio = settled_ratio(distance(2), distance(1))
        call result%write('error_ratio', ratio, '1', &
            'change of the flux surfaces in the second refinement / that in the first')
        if (ratio > largest_ratio) then
            call result%attribute('error_band', 'none: the resolution is too low, the changes do not shrink')
            print '(a,f6.2)', 'error band: none, the changes do not shrink, ratio', ratio
            return
        end if
        call result%attribute('error_band', 'estimated from two coarser resolutions')
        error = refinement_band(v(:, 1) - v(:, 2), v(:, 0) - v(:, 1), ratio)
        distance(1) = refinement_band(0.0_dp, distance(1), ratio)
        call result%write('surfaces_error', distance(1), 'm', &
            'estimated root mean square distance of the flux surfaces from the exact ones')
        call result%write('wb_error', error(1)/(4*pi**2), 'T^2 m^3', about//'wb')
        call result%write('betatotal_error', (error(2) + q(2)/q(1)*error(1))/q(1), '1', about//'betatotal')
        call result%write('volume_p_error', error(3), 'm^3', about//'volume_p')
        call result%write('raxis_error', error(4), 'm', about//'the axis radius')
        print '(a,es9.2,a)', 'flux surfaces within ', distance(1), ' m root mean square'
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

    function no_minimum(report) result(reason)
        ! the minimiser's diagnosis (sf_map_solve): no minimum, with the
        ! negative directions of the exact Hessian where it stopped
        type(sf_map_report_t), intent(in) :: report
        character(:), allocatable :: reason
        character(16) :: k
        write (k, '(i0)') report%negative
        reason = 'spline_fourier: no minimum, '//trim(k)//' negative directions'
        if (report%negative == 0) reason = reason//', the Newton step folds the map'
        reason = reason//' (smooth_start gives the smooth state)'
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
            ', "newton_h": ', nested_newton_estimate(sf_report), '}'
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


    real(dp) function change()
        ! wb relative, raxis/aminor_p and iota on axis and edge
        change = max(abs(observed(1)/previous_observed(1) - 1), &
            maxval(abs(observed(2:) - previous_observed(2:))))
    end function

    logical function vacuum_deck()
        ! zero pressure and a prescribed current that vanishes everywhere
        vacuum_deck = all(pressure == 0) .and. all(pressure_values == 0) .and. .not. allocated(hot) .and. &
            prescribe_current .and. all(current == 0) .and. all(current_values == 0)
    end function

    subroutine match_current(sf, sf_report, free)
        ! nested_match_current on iota_nodes surfaces (6 if not given)
        type(sf_map_t), intent(inout) :: sf
        type(sf_map_report_t), intent(inout) :: sf_report
        logical, intent(in) :: free
        type(sf_vacuum_t) :: vac
        real(dp), allocatable :: target(:)
        integer :: j
        iota_level = merge(6, iota_nodes, iota_nodes < 2)
        target = nested_iota_surfaces(iota_level)
        target = [(current_target(target(j)), j=1, iota_level)]
        if (free) then
            call nested_match_current(sf, target, options, current_tolerance, max_current_iterations, &
                sf_report, solve_status, message, current_iterations, current_error, coils, vac)
            if (current_iterations > 0) call export_vacuum(vac)
        else
            call nested_match_current(sf, target, options, current_tolerance, max_current_iterations, &
                sf_report, solve_status, message, current_iterations, current_error)
        end if
        if (len_trim(message) > 0) call fail(trim(message))
        profile = sf%profile
    end subroutine

    real(dp) function current_target(t)
        ! enclosed toroidal current (A) at normalised toroidal flux t
        real(dp), intent(in) :: t
        real(dp) :: unused, extra
        current_target = prescribed_current(t)
        if (allocated(bootstrap_knots)) then
            call hermite_profile_evaluate(bootstrap_knots, bootstrap_values, bootstrap_slopes, &
                t, extra, unused)
            current_target = current_target + extra
        end if
    end function

    real(dp) function prescribed_current(t) result(value)
        real(dp), intent(in) :: t
        real(dp) :: unused
        integer :: k
        if (current_type == 'hermite') then
            call hermite_profile_evaluate(profile_knots(:n_knots), current_values(:n_knots), &
                current_slopes(:n_knots), t, value, unused)
        else
            value = sum(current*t**[(k, k=0, kmax)])
        end if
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

end program nested_equilibrium
