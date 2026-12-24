program nested_equilibrium
    ! Nested 3D equilibrium from a boundary, the toroidal flux and the
    ! profiles iota(s), p(s) in the normalized toroidal flux s, solved by the
    ! native map Newton (docs/nested-equilibrium-input.md). With free_boundary
    ! the boundary is the initial guess and the plasma sits in the vacuum field
    ! of coil groups tabulated in an mgrid file, scaled by extcur
    ! (milca_spline_fourier_free_boundary). Writes the solved state's global quantities
    ! for cross-code comparison.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_toroidal_profile, only: toroidal_profile_t, hermite_profile_evaluate
    use milca_result_io, only: run_t, result_file_t
    use milca_spline_fourier_wout, only: sf_write_wout
    use fortnum_polynomial, only: lagrange_weights, lagrange_deriv_weights
    use milca_spline_fourier_map, only: sf_map_enclosed_current
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_surfaces, bootstrap_parallel, bootstrap_enclosed
    use milca_spline_fourier_map, only: sf_relaxed_status
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_set_boundary, sf_map_initial, sf_map_solve, sf_map_report_t, sf_map_point, &
        sf_map_solve_stationary, sf_map_energy, sf_map_eliminate_lambda, &
        sf_map_integrals, sf_map_centroid_axis, sf_map_fold_check, sf_map_free_boundary, sf_map_wave, SF_OK, SF_FOLDED, SF_R, SF_Z, &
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
    ! Chebyshev-Gauss surfaces, stored as a Hermite profile on store_knots
    integer :: iota_nodes, iota_level
    integer, parameter :: store_knots = 129, iota_nodes_max = 32
    logical :: automatic_mpol, automatic_ntor, automatic_mesh
    logical :: mesh_confirmed, modes_confirmed, converged
    logical :: iota_vanishes = .false.
    real(dp) :: fourier_tolerance, fourier_error, mesh_tolerance, mesh_error
    real(dp) :: observed(4), previous_observed(4)
    real(dp), allocatable :: boundary_input(:, :, :)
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
    real(dp) :: current_tolerance, current_error
    integer :: current_iterations
    ! bootstrap: the current of the formula for quasi-symmetry adds to current(k), and
    ! the kinetic profiles, coefficients of s^k in m^-3 and eV, give the pressure
    logical :: bootstrap
    real(dp) :: density(0:kmax), electron_temperature(0:kmax), ion_temperature(0:kmax)
    real(dp) :: effective_charge, bootstrap_change
    integer :: helicity, bootstrap_iterations
    type(bootstrap_plasma_t) :: plasma
    real(dp), allocatable :: bootstrap_knots(:), bootstrap_values(:), bootstrap_slopes(:)
    real(dp) :: volume, area, magnetic, kinetic, raxis
    real(dp) :: iota_axis, iota_edge, p_axis, unused
    type(run_t) :: run
    type(result_file_t) :: result
    type(toroidal_profile_t) :: profile
    character(256) :: message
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
    ! radial_elements, map_mpol poloidal modes, lambda_form 'spline' or
    ! 'harmonic' and angular_points (theta, phi per period; 0: 4 m + 1).
    character(16) :: lambda_form
    ! direction: 'inverse', the inverse map X(rho, theta, phi)
    ! from flux coordinates to space (docs/spline-fourier-map.md), or 'direct',
    ! the direct flux map u from space to the flux disc on the chart
    ! direct_chart: 'initial', the start map, or 'solved', the solved inverse
    ! map (docs/flux-map.md)
    character(8) :: direction, direct_chart
    integer :: radial_elements, map_mpol, angular_points(2)
    ! start axis as VMEC's RAXIS_CC, ZAXIS_CS (cos/sin(-n nfp phi));
    ! all zero: the boundary centroid. A start that folds about a given axis
    ! is replaced by the harmonic start map, which has no axis.
    real(dp) :: raxis_cc(0:nmax), zaxis_cs(0:nmax)
    ! axis guess of an imported deck: the start axis when the centroid axis folds
    real(dp) :: deck_raxis_cc(0:nmax), deck_zaxis_cs(0:nmax)
    namelist /nested_input/ nfp, mpol, ntor, rbc, rbs, zbc, zbs, phiedge, &
        iota, pressure, degree, tolerance, max_iterations, stationary, prescribe_current, current, max_current_iterations, &
        current_tolerance, iota_type, pressure_type, &
        current_type, n_knots, profile_knots, iota_values, iota_slopes, pressure_values, &
        pressure_slopes, current_values, current_slopes, map_ntor, fourier_tolerance, mesh_tolerance, &
        iota_nodes, free_boundary, mgrid_file, external_sources, coils_file, extcur, mgrid_degree, &
        vacuum_alpha, vacuum_sources, vacuum_tolerance, vacuum_stiffness_every, free_mpol_start, free_bordered, free_solver, &
            free_angle, free_closure, free_start, free_continuation, flux_surface_modes, &
        current_method, vacuum_method, vacuum_nystrom_grid, radial_elements, &
        map_mpol, lambda_form, angular_points, raxis_cc, zaxis_cs, direction, direct_chart, &
        deck_raxis_cc, deck_zaxis_cs, &
        bootstrap, density, electron_temperature, ion_temperature, effective_charge, helicity, wout_file

    nfp = 1; mpol = 1; ntor = 0; phiedge = 1
    rbc = 0; rbs = 0; zbc = 0; zbs = 0; iota = 0; pressure = 0
    ! near a resonance the free boundary amplifies the radial error of the
    ! edge field, which at 8 elements is 5x smaller at degree 5 than 3
    ! (docs/spline-fourier-map.md#free-boundary)
    degree = 5; tolerance = 1e-8_dp; max_iterations = 200
    stationary = .false.
    prescribe_current = .false.; current = 0; max_current_iterations = 30
    current_tolerance = 1e-5_dp
    map_ntor = -1; fourier_tolerance = 1e-4_dp
    mesh_tolerance = 1e-4_dp
    iota_nodes = -1
    wout_file = ''
    free_boundary = .false.; mgrid_file = ''; external_sources = ''; coils_file = ''; extcur = 0; mgrid_degree = 5
    vacuum_alpha = 0.6_dp; vacuum_sources = 0; vacuum_tolerance = 0; vacuum_stiffness_every = 1; free_mpol_start = 6
    free_bordered = .true.; free_solver = 'newton'; free_angle = 'frozen'
    current_method = 'legendre'
    free_closure = 'auto'; free_start = 'flux_surface'; free_continuation = .true.
    flux_surface_modes = 0
    vacuum_method = 'nystrom'; vacuum_nystrom_grid = 0
    iota_type = 'power_series'; pressure_type = 'power_series'; current_type = 'power_series'
    radial_elements = -1; map_mpol = -1; lambda_form = 'harmonic'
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
    profile%iota = iota(0:last(iota))
    ! the solver uses mu0 = 1 pressure units
    profile%pressure = mu0*pressure(0:last(pressure))
    if (iota_type == 'hermite') call profile%set_hermite_iota(profile_knots(:n_knots), &
        iota_values(:n_knots), iota_slopes(:n_knots))
    if (pressure_type == 'hermite') call profile%set_hermite_pressure( &
        profile_knots(:n_knots), mu0*pressure_values(:n_knots), mu0*pressure_slopes(:n_knots))
    call profile%evaluate(0.0_dp, iota_axis, p_axis, unused)
    call profile%evaluate(1.0_dp, iota_edge, unused, unused)
    if (len_trim(wout_file) > 0 .and. direction /= 'inverse') &
        error stop "nested_equilibrium: wout_file needs direction = 'inverse'"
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
        if (asymmetric .and. direction == 'direct') call fail('direction = direct needs a stellarator' &
            //' symmetric boundary')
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
        if (direction /= 'inverse' .or. &
            lambda_form /= 'harmonic' .or. stationary) &
            error stop 'nested_equilibrium: bootstrap needs direction = inverse'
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
            call sf_map_free_boundary(sf)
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
        integer :: local, k
        integer, allocatable :: mode(:)
        call sf_map_init(coarse, nfp, max(free_mpol_start, sf%mpol - 4), sf%ntor, radial_elements, &
            degree, angular_points(1), angular_points(2), 0, local, harmonic=sf%harmonic, asymmetric=sf%asymmetric)
        if (local /= SF_OK) return
        call sf_map_set_profiles(coarse, profile, phiedge)
        mode = [(findloc(sf%m == coarse%m(k) .and. sf%n == coarse%n(k) .and. sf%odd == coarse%odd(k), &
            .true., 1), k=1, coarse%nmode)]
        coarse%y = sf%y(:, mode, :)
        call spline_fourier_free_boundary(coarse, sf_report)
        sf%y(:, mode, :) = coarse%y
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
            if (sf_report%at_floor .and. sf_report%gradient <= sqrt(tolerance)*gscale .and. &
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
        real(dp), allocatable :: r(:, :), z(:, :)
        real(dp) :: align, flux
        integer :: local, mc, nc, nt, np, rung, mk, nk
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
                allocate (r(nt, np), z(nt, np))
                call sample_boundary(sf, r, z)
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
        real(dp), allocatable :: r(:, :), z(:, :)
        integer :: nt, np
        nt = 4*max(20, 2*sf%mpol + 4); np = 4*max(12, 2*sf%ntor + 4)
        allocate (r(nt, np), z(nt, np))
        call sample_boundary(sf, r, z)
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
        real(dp) :: weight, bound, axis_r(0:sf%ntor), axis_z(0:sf%ntor), &
            other_r(0:sf%ntor), other_z(0:sf%ntor)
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
            call sf_map_centroid_axis(sf, axis_r, axis_z, other_r, other_z)
            call sf_map_initial(sf, axis_r, axis_z, local, raxis_sin=other_r, zaxis_cos=other_z)
            if (local /= SF_OK) call fail('slice angle: initial map')
            call sf_map_fold_check(sf, folded, bound)
            if (folded) then
                call sf_map_initial(sf, axis_r, axis_z, local, straight=.true., raxis_sin=other_r, &
                    zaxis_cos=other_z)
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

    subroutine sample_boundary(sf, r, z)
        ! The boundary at theta_i = 2 pi (i - 1)/nt, phi_j = 2 pi (j - 1)/(nfp np).
        type(sf_map_t), intent(in) :: sf
        real(dp), intent(out) :: r(:, :), z(:, :)
        real(dp) :: theta, phi
        integer :: i, j, k
        do j = 1, size(r, 2)
            phi = 2*pi*(j - 1)/(sf%nfp*size(r, 2))
            do i = 1, size(r, 1)
                theta = 2*pi*(i - 1)/size(r, 1)
                r(i, j) = sum(sf%y(sf%nbasis, :, SF_R)*sf_map_wave(sf, [(k, k=1, sf%nmode)], SF_R, theta, phi))
                z(i, j) = sum(sf%y(sf%nbasis, :, SF_Z)*sf_map_wave(sf, [(k, k=1, sf%nmode)], SF_Z, theta, phi))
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


    real(dp) function change()
        ! wb relative, raxis/aminor_p and iota on axis and edge
        change = max(abs(observed(1)/previous_observed(1) - 1), &
            maxval(abs(observed(2:) - previous_observed(2:))))
    end function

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
