program edge_divertor_main
    ! MILCA runner of the divertor wall-load cases (docs/edge-divertor.md):
    ! field, closed wall mesh with tagged targets, connection lengths and the
    ! B1 background of the open flux tubes on a cylindrical grid, and Monte
    ! Carlo thermal test ions with drifts, collisions and sheath to the
    ! targets. Kind 'solovev': Solov'ev tokamak with one ('single') or two
    ! ('double') X-points; kind 'coils': vacuum field of filament coils
    ! (Fourier coil file with field-period and stellarator symmetry),
    ! interpolated on a grid, with model plates that follow an island
    ! O-point line, or a closed OBJ vessel; kind 'gs_free': the free-boundary
    ! Grad-Shafranov flux of a gs_free mesh file, interpolated on a grid.
    ! Reads a case file, writes output/edge_divertor.nc
    ! and <csv_dir>/<case_id>.csv, <case_id>_lc.csv (connection lengths on
    ! the background grid planes) and <case_id>_summary.csv.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_dk_collop, only: collop_qe
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_coils_3d, only: coil_mu0
    use milca_edge_divertor_coils, only: coil_condition_t, coil_fit, divertor_conditions
    use milca_edge_solovev, only: edge_solovev_t, solovev_fit, solovev_q, solovev_jet, &
        SOLOVEV_SN, SOLOVEV_DN, SOLOVEV_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_edge_plates, only: mesh_add_line_plate
    use milca_edge_obj_mesh, only: mesh_add_obj
    use milca_edge_fieldline, only: fieldline_axis, LINE_HIT
    use milca_edge_grid_field, only: edge_grid_field_t, grid_field_build
    use milca_grad_shafranov, only: gs_state_t
    use milca_edge_gs_field, only: gs_mesh_read, gs_mesh_grid_field
    use milca_edge_coil_field, only: edge_coil_field_t
    use milca_coil_fourier, only: coil_fourier_read, coil_fourier_expand
    use milca_edge_background, only: b1_t, b1_tube_t, b1_setup, b1_tube, B1_OK
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_build, bg3d_core, bg3d_eval, bg3d_label, &
        rho_cap, BG3D_OK, BG_N, BG_T, BG_RHO, BG_NF
    use milca_edge_atomic_fits, only: yamamura_tawara, reflection_kra20
    use milca_edge_cells, only: edge_cells_t, cells_build, cell_centre, cell_volume
    use milca_edge_impurity_surface, only: imp_wall_t, WALL_DATA_SET
    use milca_edge_orbit, only: orbit_space_t
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_volume_source_t, &
        mc_result_t, mc_run, mc_volume_source, mc_wall_source_t, mc_wall_source, &
        mc_recycling_source_t, mc_recycling_source, CELL_NUMBER, CELL_IONISED, MC_IONISED, &
        MC_OK, MC_CORE, &
        MC_TIME, MC_LOST, TRI_COUNT, TRI_ENERGY, TRI_COS, TRI_YIELD, TRI_ELECTRON, &
        TRI_DEPOSIT, TRI_ENERGY2
    use milca_edge_atomic_data, only: ATOMIC_OK, ATOMIC_REFLECTION_N, ATOMIC_REFLECTION_E
    use milca_edge_atomic_readers, only: atomic_read_adf11
    use milca_edge_impurity_mc, only: RATES_DATA
    use milca_fusion_reactivity_leaves, only: dt_reactivity
    use milca_edge_wall_3d, only: wall3d_t, wall3d_result_t, wall3d_run, wall3d_flux, W3D_OK, &
        END_CORE, END_CONFINED, END_LOST
    use milca_result_io, only: run_t, result_file_t, runtime_git
    implicit none
    integer, parameter :: nmax = 64
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    type(run_t) :: run
    type(result_file_t) :: out
    ! &benchmark_case
    character(len=8) :: case_id = ''
    character(len=256) :: title = '', observables = '', reference = ''
    ! &background: upstream B1 parameters; the test ions are this species
    character(len=16) :: species = 'D+'
    real(dp) :: mass_kg = 3.3435837768e-27_dp, charge_number = 1, density_m3 = 1e19_dp, &
        coulomb_log = 15, source_m3_s = 1e22_dp, q_sep_w_m2 = 1e8_dp, lambda_n_m = 0.02_dp, &
        lambda_q_m = 0.005_dp
    ! &geometry: field and wall; wall_tag(k) tags the segment k -> k+1 of the
    ! closed polygon (wall_r, wall_z), tag_names names the tags
    character(len=16) :: kind = 'solovev', null_kind = 'single'
    real(dp) :: r0_m = 1.65_dp, b0_t = 2.5_dp, eps = 0.32_dp, kappa = 1.7_dp, delta = 0.33_dp, &
        solovev_a = 0, x_lower(2) = -1, x_upper(2) = -1, psi_up = 0, q95 = 4
    ! divertor coils: circular coils at (div_coil_r, div_coil_z) [m] shape
    ! the lower null into divertor = 'snowflake', 'split' (second null at
    ! null2_m), 'xdivertor' (second null at null2_m on psin = 1 + null2_dpsin)
    ! or 'superx' (separatrix through (leg_r, leg_z)); zero_current sets A so
    ! that the current density vanishes at the radius of the lower null;
    ! coil_lambda weighs the squared currents in the fit
    character(len=16) :: divertor = 'standard'
    real(dp) :: div_coil_r(nmax) = -1, div_coil_z(nmax) = 0, null2_m(2) = 0, &
        null2_dpsin = 0, leg_r(8) = -1, leg_z(8) = 0, coil_lambda = 1e-6_dp
    logical :: zero_current = .false.
    real(dp) :: wall_r(nmax) = -1, wall_z(nmax) = 0, target_ds_m = 0.01_dp
    integer :: wall_tag(nmax) = 1, mesh_nphi = 360
    character(len=16) :: tag_names(8) = ''
    ! coils: Fourier coil file, base currents [A], points per coil, field
    ! periods and stellarator symmetry (a relative path is looked up next to
    ! the case file, then in MILCA_COIL_DATA_DIR); currents scaled to |B| = b_axis_t on
    ! the magnetic axis at phi = 0 (found from axis_guess_m) if positive;
    ! field grid nodes (R, phi per period, Z) over field_box_m (R1, R2, Z1, Z2);
    ! expand_coils = .false.: the file lists every coil, one current each;
    ! field_grid = .false.: direct Biot-Savart sum instead of the grid, for
    ! coils that pass through the field box
    character(len=256) :: coil_file = ''
    real(dp) :: coil_currents(nmax) = 0, b_axis_t = -1, axis_guess_m(2) = 0, &
        field_box_m(4) = 0
    integer :: coil_points = 160, field_periods = 1, field_nodes(3) = [64, 48, 64]
    logical :: stellsym = .false., expand_coils = .true., field_grid = .true.
    ! gs_free: mesh file of gs_free (flux measured from the separatrix) with
    ! B_phi = r0_m b0_t/R, sampled on field_nodes(1) x field_nodes(3) nodes
    ! of field_box_m, which must lie inside the FEM-BEM interface
    character(len=256) :: gs_mesh = ''
    ! closed vessel from an OBJ file instead of the revolved polygon, tag
    ! wall_obj_tag, refined to triangles of edges below wall_obj_ds_m
    character(len=256) :: wall_obj = ''
    real(dp) :: wall_obj_ds_m = 0.01_dp
    integer :: wall_obj_tag = 2
    ! plate following the island O-point line found from plate_guide_m at
    ! phi = 0 (map over plate_map_periods periods), plate_offset_m beyond it,
    ! half width plate_half_width_m, phi in plate_phi_deg; tag plate_tag
    real(dp) :: plate_guide_m(2) = -1, plate_offset_m = 0.03_dp, plate_half_width_m = 0.25_dp, &
        plate_phi_deg(2) = [-20.0_dp, 20.0_dp]
    integer :: plate_map_periods = 1, plate_nw = 50, plate_nphi = 40, plate_tag = 2
    ! &acceptance (read for the record)
    real(dp) :: rel_tol = 0.01_dp, mc_sigma = 4
    ! &milca: background grid and Monte Carlo
    integer :: grid_nodes(3) = [60, 4, 100], markers = 20000
    real(dp) :: grid_r_m(2) = -1, grid_z_m(2) = 0, dphi = 2*pi/720, lmax_m = 300, &
        l_closed_m = 30, dt_factor = 0.05_dp, rho_birth_m = 0.05_dp, delta_core_m = 0, &
        step_length_m = 1, t_max_s = 0.01_dp
    logical :: collisions = .true.
    integer(int64) :: seed = 1
    character(len=256) :: csv_dir = 'output'
    ! &loads, optional: loads by cause on the same wall (docs/wall-loads.md).
    ! Density and temperature at the label core_x (0 axis, 1 boundary of the
    ! closed region), D-T fusion power (0: from the profiles), power of
    ! thermal ions and electrons to the wall, power radiated from the closed
    ! region with the share of a layer edge_layer_m inside its boundary, and
    ! the time for which alpha particles are followed. load_markers is the
    ! number of neutrons and of photons, markers that of the ions
    real(dp) :: core_x(32) = -1, core_density_m3(32) = 0, core_temperature_ev(32) = 0, &
        tritium_fraction = 0.5_dp, fusion_power_w = 0, thermal_power_w = 0, &
        radiated_power_w = 0, radiated_edge_share = 0, edge_layer_m = 0.1_dp, &
        alpha_time_s = 1e-3_dp, alpha_step_m = 0.1_dp
    integer :: load_cells(3) = [60, 1, 100], load_markers = 100000, alpha_markers = 2000, &
        core_turns = 30
    logical :: gyration = .true.
    character(len=2) :: wall_element = 'W'
    real(dp) :: wall_mass_amu = 183.84_dp
    ! A light impurity with impurity_share of the ions that reach the wall.
    ! erosion_markers > 0: sputtered wall atoms are followed for
    ! erosion_time_s with the rates of the ADF11 files (scd, acd)
    character(len=2) :: impurity_element = ''
    real(dp) :: impurity_mass_amu = 0, impurity_charge = 0, impurity_nuclear = 0, &
        impurity_share = 0, wall_binding_ev = 8.68_dp, wall_density_m3 = 6.31e28_dp, &
        d_perp_m2_s = 1, erosion_time_s = 1e-2_dp
    integer :: erosion_markers = 0, wall_nuclear = 74
    ! neutral_markers > 0: the share recycling of the ions leaves the wall
    ! as atoms, followed until they are ionised, with ADF11 files (scd, ccd)
    integer :: neutral_markers = 0
    real(dp) :: recycling = 1
    character(len=256) :: hydrogen_ionisation_file = '', hydrogen_exchange_file = ''
    character(len=256) :: ionisation_file = '', recombination_file = ''
    namelist /loads/ core_x, core_density_m3, core_temperature_ev, tritium_fraction, &
        fusion_power_w, thermal_power_w, radiated_power_w, radiated_edge_share, edge_layer_m, &
        alpha_time_s, alpha_step_m, load_cells, load_markers, alpha_markers, core_turns, &
        gyration, wall_element, wall_mass_amu, impurity_element, impurity_mass_amu, &
        impurity_charge, impurity_nuclear, impurity_share, erosion_markers, wall_nuclear, &
        wall_binding_ev, wall_density_m3, ionisation_file, recombination_file, d_perp_m2_s, &
        erosion_time_s, neutral_markers, hydrogen_ionisation_file, hydrogen_exchange_file, &
        recycling
    namelist /benchmark_case/ case_id, title, observables, reference
    namelist /background/ species, mass_kg, charge_number, density_m3, coulomb_log, &
        source_m3_s, q_sep_w_m2, lambda_n_m, lambda_q_m
    namelist /geometry/ divertor, div_coil_r, div_coil_z, null2_m, null2_dpsin, leg_r, leg_z, &
        coil_lambda, zero_current, kind, null_kind, r0_m, b0_t, eps, kappa, delta, solovev_a, x_lower, &
        x_upper, psi_up, q95, wall_r, wall_z, wall_tag, tag_names, target_ds_m, mesh_nphi, &
        coil_file, coil_currents, coil_points, field_periods, stellsym, expand_coils, &
        b_axis_t, axis_guess_m, field_box_m, field_nodes, field_grid, gs_mesh, wall_obj, wall_obj_ds_m, &
        wall_obj_tag, plate_guide_m, plate_offset_m, plate_half_width_m, &
        plate_phi_deg, plate_map_periods, plate_nw, plate_nphi, plate_tag
    namelist /acceptance/ rel_tol, mc_sigma
    namelist /milca/ grid_nodes, grid_r_m, grid_z_m, dphi, lmax_m, l_closed_m, markers, &
        dt_factor, seed, rho_birth_m, delta_core_m, step_length_m, collisions, t_max_s, &
        csv_dir
    character(len=:), allocatable :: commit, tree
    integer :: unit, csv, ios
    type(edge_solovev_t), target :: sv
    type(edge_grid_field_t), target :: gf
    type(edge_coil_field_t), target :: cf
    real(dp) :: axis(2) = 0, iota_axis = 0, guide(2) = 0
    class(edge_field_t), pointer :: field
    type(edge_mesh_t), target :: mesh
    type(edge_bg3d_t), target :: bg
    logical :: with_loads
    type(b1_t) :: b
    type(wall3d_t) :: wc
    type(wall3d_result_t) :: res
    real(dp) :: q95_out

    call run%start('edge_divertor')
    call read_group('benchmark_case')
    call read_group('background')
    call read_group('geometry')
    call read_group('acceptance')
    call read_group('milca')
    with_loads = run%has_config()
    if (with_loads) with_loads = has_group(run%config_path, '&loads')
    if (with_loads) call read_group('loads')
    if (run%argument_count() /= 0) error stop 'usage: edge_divertor --config CASE'
    call run%open_resolved(unit)
    write (unit, nml=benchmark_case)
    write (unit, nml=background)
    write (unit, nml=geometry)
    write (unit, nml=acceptance)
    write (unit, nml=milca)
    if (with_loads) write (unit, nml=loads)
    call run%close_resolved(unit)
    call out%create(run)
    call runtime_git(commit, tree, 'edge_divertor')
    call execute_command_line('mkdir -p '//trim(csv_dir))

    select case (trim(kind))
    case ('solovev')
        call setup_solovev()
        field => sv
    case ('coils')
        call setup_coils()
        field => gf
        if (.not. field_grid) field => cf
    case ('gs_free')
        call setup_gs_free()
        field => gf
    case default
        error stop 'edge_divertor: kind is solovev, coils or gs_free'
    end select
    call setup_mesh()
    b = b1_t(n_sep=density_m3, q_sep=q_sep_w_m2, lambda_n=lambda_n_m, lambda_q=lambda_q_m, &
        m_i=mass_kg, lnlambda=coulomb_log)
    call build_background()
    wc = wall3d_t(mass=mass_kg, charge_number=charge_number, n_sep=density_m3, &
        lambda_n=lambda_n_m, source=source_m3_s, coulomb_log=coulomb_log, &
        rho_birth=rho_birth_m, delta_core=delta_core_m, step_length=step_length_m, &
        collisions=collisions, t_max=t_max_s)
    call wall3d_run(wc, field, mesh, bg, markers, dt_factor, seed, res, ios)
    if (ios /= W3D_OK .or. res%stuck > 0) error stop 'edge_divertor: Monte Carlo'
    call write_results()
    if (with_loads) call loads_by_cause()
    call out%close()

contains

    logical function has_group(path, group) result(there)
        character(*), intent(in) :: path, group
        character(len=256) :: line
        integer :: u, st
        there = .false.
        open (newunit=u, file=path, status='old', action='read')
        do
            read (u, '(a)', iostat=st) line
            if (st /= 0) exit
            there = there .or. index(adjustl(line), group) == 1
        end do
        close (u)
    end function has_group

    subroutine read_group(group)
        character(*), intent(in) :: group
        integer :: ios
        character(len=256) :: msg
        ios = 0; msg = ''
        call run%open_config(unit)
        if (run%has_config()) then
            select case (group)
            case ('benchmark_case')
                read (unit, nml=benchmark_case, iostat=ios, iomsg=msg)
            case ('background')
                read (unit, nml=background, iostat=ios, iomsg=msg)
            case ('geometry')
                read (unit, nml=geometry, iostat=ios, iomsg=msg)
            case ('acceptance')
                read (unit, nml=acceptance, iostat=ios, iomsg=msg)
            case ('loads')
                read (unit, nml=loads, iostat=ios, iomsg=msg)
            case default
                read (unit, nml=milca, iostat=ios, iomsg=msg)
            end select
        end if
        call run%close_config(unit, group, ios, msg)
    end subroutine read_group

    ! Solov'ev shape with the X-points of Cerfon and Freidberg (2010) unless
    ! given; psi0 from the requested q95.
    subroutine setup_solovev()
        real(dp) :: xl(2), xu(2), q
        integer :: st
        xl = x_lower
        if (xl(1) < 0) xl = [1 - 1.1_dp*delta*eps, -1.1_dp*kappa*eps]
        xu = x_upper
        if (xu(1) < 0) xu = [xl(1), -xl(2)]
        sv%r0 = r0_m
        sv%b0 = b0_t
        sv%a = solovev_a
        if (zero_current) sv%a = -xl(1)**2/(1 - xl(1)**2)
        sv%psi0 = 1
        select case (trim(null_kind))
        case ('single')
            call solovev_fit(sv, SOLOVEV_SN, eps, kappa, delta, xl, xu, 0.0_dp, st)
        case ('double')
            call solovev_fit(sv, SOLOVEV_DN, eps, kappa, delta, xl, xu, psi_up, st)
        case default
            error stop 'edge_divertor: null_kind is single or double'
        end select
        if (st /= SOLOVEV_OK) error stop 'edge_divertor: Solov''ev fit'
        if (trim(divertor) /= 'standard') call setup_divertor_coils(xl)
        ! q is proportional to 1/psi0 for A = 0; iterate otherwise
        do st = 1, 20
            call solovev_q(sv, 0.95_dp, 512, q, ios)
            if (ios /= SOLOVEV_OK) error stop 'edge_divertor: q95'
            if (abs(q/q95 - 1) < 1e-12_dp) exit
            sv%psi0 = sv%psi0*q/q95
        end do
        q95_out = q
    end subroutine setup_solovev

    ! Divertor coil currents for the requested shape (weight 1e4 on the null
    ! and leg conditions, 1 on the plasma shape).
    subroutine setup_divertor_coils(xl)
        real(dp), intent(in) :: xl(2)
        type(coil_condition_t), allocatable :: cond(:)
        real(dp) :: legs(2, 8)
        integer :: n, nl, st
        n = count(div_coil_r > 0)
        nl = count(leg_r > 0)
        if (n == 0) error stop 'edge_divertor: divertor coils'
        select case (trim(divertor))
        case ('snowflake', 'split', 'xdivertor', 'superx')
        case default
            error stop 'edge_divertor: divertor is standard, snowflake, split, xdivertor or superx'
        end select
        allocate (sv%coil(3, n))
        sv%coil(1, :) = div_coil_r(:n)/r0_m
        sv%coil(2, :) = div_coil_z(:n)/r0_m
        legs(1, :nl) = leg_r(:nl)/r0_m
        legs(2, :nl) = leg_z(:nl)/r0_m
        call divertor_conditions(trim(divertor), eps, kappa, delta, xl, null2_m/r0_m, &
            null2_dpsin*(sv%psi_x - sv%psi_axis), legs(:, :nl), 1e4_dp, cond)
        call coil_fit(sv, cond, coil_lambda, xl, st)
        if (st /= SOLOVEV_OK) error stop 'edge_divertor: divertor coil fit'
    end subroutine setup_divertor_coils

    ! Coil field on its grid, magnetic axis and iota on axis, scaled to
    ! b_axis_t.
    subroutine setup_coils()
        real(dp), allocatable :: c(:, :, :)
        real(dp) :: b(3)
        integer :: st, nb
        call coil_fourier_read(relative_to_case(coil_file), c, st)
        if (st /= 0) error stop 'edge_divertor: coil file'
        nb = size(c, 3)
        if (expand_coils) then
            call coil_fourier_expand(c, coil_currents(1:nb), coil_points, field_periods, &
                stellsym, cf%coils, cf%current, st)
        else
            call coil_fourier_expand(c, coil_currents(1:nb), coil_points, 1, .false., &
                cf%coils, cf%current, st)
        end if
        if (st /= 0) error stop 'edge_divertor: coils'
        cf%periods = field_periods
        if (field_grid) then
            call grid_field_build(gf, cf, field_box_m(1:2), field_box_m(3:4), field_nodes(1), &
                field_nodes(2), field_nodes(3), st)
            if (st /= 0) error stop 'edge_divertor: field grid'
        end if
        if (field_grid) then
            call fieldline_axis(gf, axis_guess_m, 0.0_dp, 72, axis, iota_axis, st)
        else
            call fieldline_axis(cf, axis_guess_m, 0.0_dp, 72, axis, iota_axis, st)
        end if
        if (st /= LINE_HIT) error stop 'edge_divertor: magnetic axis'
        if (b_axis_t > 0) then
            call cf%eval([axis(1), 0.0_dp, axis(2)], b, st)
            cf%current = cf%current*b_axis_t/norm2(b)
            if (field_grid) call grid_field_build(gf, cf, field_box_m(1:2), field_box_m(3:4), &
                field_nodes(1), field_nodes(2), field_nodes(3), st)
        end if
    end subroutine setup_coils

    ! Free-boundary flux of gs_free: (B_R, B_phi, B_Z) on the grid nodes,
    ! B_phi = r0_m b0_t/R; magnetic axis from axis_guess_m.
    subroutine setup_gs_free()
        type(gs_state_t) :: gs
        integer :: st
        call gs_mesh_read(relative_to_case(gs_mesh), gs, st)
        if (st /= 0) error stop 'edge_divertor: gs_mesh'
        call gs_mesh_grid_field(gs, field_box_m, field_nodes(1), field_nodes(3), r0_m*b0_t, gf, st)
        if (st /= 0) error stop 'edge_divertor: field_box_m outside the gs_free mesh'
        call fieldline_axis(gf, axis_guess_m, 0.0_dp, 72, axis, iota_axis, st)
        if (st /= LINE_HIT) error stop 'edge_divertor: magnetic axis'
    end subroutine setup_gs_free

    ! A relative path names a file next to the case file or, if there is
    ! none, in MILCA_COIL_DATA_DIR (default ~/.cache/milca/coil-data, filled
    ! by tools/fetch_coil_data.sh).
    function relative_to_case(path) result(full)
        character(*), intent(in) :: path
        character(len=:), allocatable :: full
        character(len=1024) :: dir
        integer :: k, n
        logical :: there
        full = trim(path)
        if (full(1:1) == '/') return
        k = index(run%config_path, '/', back=.true.)
        if (k > 0) full = run%config_path(1:k)//trim(path)
        inquire (file=full, exist=there)
        if (there) return
        call get_environment_variable('MILCA_COIL_DATA_DIR', dir, n)
        if (n == 0) then
            call get_environment_variable('HOME', dir, n)
            dir = trim(dir)//'/.cache/milca/coil-data'
        end if
        full = trim(dir)//'/'//trim(path)
    end function relative_to_case

    ! Closed wall: the OBJ vessel, or the polygon revolved about z, whose
    ! target segments (tag > 1) are split into pieces of at most target_ds_m.
    subroutine setup_mesh()
        integer :: n, k, m, j
        real(dp) :: unused
        real(dp) :: p(2, 2)
        n = count(wall_r > 0)
        if (len_trim(wall_obj) > 0) then
            call mesh_add_obj(mesh, wall_obj_tag, relative_to_case(wall_obj), wall_obj_ds_m, k)
            if (k /= 0) error stop 'edge_divertor: OBJ vessel'
            n = 0
        else if (n < 3) then
            error stop 'edge_divertor: wall polygon'
        end if
        do k = 1, n
            p(:, 1) = [wall_r(k), wall_z(k)]
            j = merge(1, k + 1, k == n)
            p(:, 2) = [wall_r(j), wall_z(j)]
            m = 1
            if (wall_tag(k) > 1) m = max(1, ceiling(norm2(p(:, 2) - p(:, 1))/target_ds_m))
            call mesh_add_revolution(mesh, wall_tag(k), reshape([((p(:, 1) + (p(:, 2) - &
                p(:, 1))*j/real(m, dp)), j=0, m)], [2, m + 1]), 0.0_dp, 2*pi, mesh_nphi)
        end do
        if (plate_guide_m(1) > 0) then
            call fieldline_axis(field, plate_guide_m, 0.0_dp, 72, guide, unused, k, &
                map_periods=plate_map_periods)
            if (k /= LINE_HIT) error stop 'edge_divertor: island O-point'
            call mesh_add_line_plate(mesh, plate_tag, field, guide, axis, &
                plate_phi_deg(1)*pi/180, plate_phi_deg(2)*pi/180, plate_nphi, plate_offset_m, &
                plate_half_width_m, plate_nw, stellsym, k)
            if (k /= 0) error stop 'edge_divertor: plate'
        end if
        call mesh_finalize(mesh, 64)
    end subroutine setup_mesh

    subroutine build_background()
        real(dp), allocatable :: r(:), z(:)
        real(dp) :: lo(2), hi(2)
        integer :: k, st
        lo = [grid_r_m(1), grid_z_m(1)]
        hi = [grid_r_m(2), grid_z_m(2)]
        if (lo(1) < 0) then
            if (len_trim(wall_obj) > 0) error stop 'edge_divertor: grid_r_m, grid_z_m'
            lo = [minval(wall_r, mask=wall_r > 0), minval(wall_z, mask=wall_r > 0)]
            hi = [maxval(wall_r, mask=wall_r > 0), maxval(wall_z, mask=wall_r > 0)]
        end if
        r = [(lo(1) + (hi(1) - lo(1))*k/real(grid_nodes(1) - 1, dp), k=0, grid_nodes(1) - 1)]
        z = [(lo(2) + (hi(2) - lo(2))*k/real(grid_nodes(3) - 1, dp), k=0, grid_nodes(3) - 1)]
        call bg3d_build(bg, field, mesh, b, r, z, grid_nodes(2), dphi, lmax_m, l_closed_m, st)
        if (st /= BG3D_OK) error stop 'edge_divertor: background'
        call b1_setup(b, st)
    end subroutine build_background

    subroutine write_results()
        real(dp), allocatable :: sp(:, :), rows(:, :)
        real(dp) :: g(4), x(3), nrm(3), bb(3), inc, c_st, sh, total, esum, tot_g, rho, lp, lm
        real(dp), allocatable :: fl(:, :)
        integer, allocatable :: first_tri(:)
        logical :: open
        type(b1_tube_t) :: tube
        integer :: t, k, st, i, j, ntag
        character(len=16) :: name
        ntag = mesh%ntag
        ! strips: count, energy, energy^2 (time not needed)
        allocate (sp(5, mesh%nstrip))
        sp = 0
        do t = 1, mesh%ntri
            if (mesh%strip(t) > 0) sp(:, mesh%strip(t)) = sp(:, mesh%strip(t)) + res%tri(:, t)
        end do
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'.csv', status='replace', &
            action='write')
        write (csv, '(a)') '# code: MILCA edge_divertor', '# code_revision: '//commit// &
            merge(' (dirty)', '        ', tree /= 'clean'), '# case_file: '//run%config_path, &
            '# case_id: '//trim(case_id)
        write (csv, '(a,i0,a,es12.5,a,es10.3,a)') '# markers ', res%markers, &
            '; source rate ', res%source_rate, ' +- ', res%source_rate_se, &
            ' 1/s (the flux standard errors exclude its error)'
        write (csv, '(a)') '# per strip of the revolved wall: profile coordinate s from the '// &
            'first corner of the segment run; Monte Carlo ion flux densities, and for '// &
            'targets the B1 fluid flux densities, the incidence and the target-to-target '// &
            'connection length of the line 1 mm in front of the strip midpoint', &
            'surface,s_lo_m,s_hi_m,r_m,z_m,phi_rad,particle_flux_m2_s,err_particle_flux_m2_s,'// &
            'energy_flux_W_m2,err_energy_flux_W_m2,b1_particle_flux_m2_s,'// &
            'b1_ion_energy_flux_W_m2,b1_energy_flux_W_m2,incidence,connection_length_m'
        allocate (rows(12, mesh%nstrip))
        sh = b%phi_sheath + b%gamma_i
        allocate (fl(5, mesh%nstrip), first_tri(mesh%nstrip))
        first_tri = 0
        do t = mesh%ntri, 1, -1
            if (mesh%strip(t) > 0) first_tri(mesh%strip(t)) = t
        end do
        ! B1 fluid load on target strips (tag > 1): tube label and length of
        ! the line through the strip midpoint, 1 mm in front of the wall
        !$omp parallel do schedule(dynamic) private(t, nrm, x, bb, st, inc, rho, lp, lm, open, &
        !$omp tube, c_st)
        do k = 1, mesh%nstrip
            fl(:, k) = 0
            if (mesh%strip_tag(k) <= 1) cycle
            t = first_tri(k)
            nrm = mesh%normal(:, t)
            x = [mesh%strip_rz(1, k)*cos(mesh%strip_phi(k)), &
                mesh%strip_rz(1, k)*sin(mesh%strip_phi(k)), mesh%strip_rz(2, k)]
            if (.not. inside_point(x + 1e-3_dp*nrm)) nrm = -nrm
            x = x + 1e-3_dp*nrm
            call field%eval(x, bb, st)
            if (st /= FIELD_OK) cycle
            inc = abs(dot_product(bb, nrm))/norm2(bb)
            fl(4, k) = inc
            call bg3d_label(bg, field, mesh, x, rho, lp, lm, open)
            fl(5, k) = lp + lm
            if (.not. open) cycle
            call b1_tube(b, min(rho, rho_cap(b)), max((lp + lm)/2, 1e-3_dp), tube, st)
            if (st /= B1_OK) cycle
            c_st = sqrt(2*tube%t_t/mass_kg)
            fl(1, k) = tube%n_t*c_st*inc
            fl(2, k) = fl(1, k)*sh*tube%t_t
            fl(3, k) = tube%q*inc
        end do
        !$omp end parallel do
        do k = 1, mesh%nstrip
            call wall3d_flux(res, sp(:, k), g(1), g(2), g(3), g(4))
            g = g/mesh%strip_area(k)
            rows(:, k) = [real(mesh%strip_tag(k), dp), mesh%s_lo(k), mesh%s_hi(k), &
                mesh%strip_rz(:, k), g, fl(1:3, k)]
            name = tag_names(mesh%strip_tag(k))
            write (csv, '(a,14(",",g0))') trim(name), mesh%s_lo(k), mesh%s_hi(k), &
                mesh%strip_rz(:, k), mesh%strip_phi(k), g, fl(:, k)
        end do
        close (csv)
        call out%write('divertor_strips', rows, 'mixed', 'tag, s_lo [m], s_hi [m], R [m], '// &
            'Z [m], particle flux density [m^-2 s^-1], error, energy flux density [W/m^2], '// &
            'error, B1 particle flux density, B1 ion energy flux density, B1 energy flux '// &
            'density', dims='strip_column,strip', status='sampled')
        ! connection lengths on the grid planes
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_lc.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'phi_rad,r_m,z_m,l_plus_m,l_minus_m,rho_m,open,inside'
        do k = 1, size(bg%lplus, 2)
            do j = 1, size(bg%z)
                do i = 1, size(bg%r)
                    write (csv, '(g0,5(",",g0),2(",",i0))') bg%phi(k), bg%r(i), bg%z(j), &
                        bg%lplus(i, k, j), bg%lminus(i, k, j), bg%rho(i, k, j), &
                        merge(1, 0, bg%open(i, k, j)), merge(1, 0, bg%inside(i, k, j))
                end do
            end do
        end do
        close (csv)
        ! summary: share of the source per surface, energy balance
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_summary.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'quantity,value,error'
        if (trim(kind) == 'solovev') then
            write (csv, '(a,2(",",g0))') 'q95', q95_out, 0.0_dp
            write (csv, '(a,2(",",g0))') 'psi0_Wb_rad', sv%psi0, 0.0_dp
            write (csv, '(a,2(",",g0))') 'axis_r_m', sv%axis(1), 0.0_dp
            write (csv, '(a,2(",",g0))') 'axis_z_m', sv%axis(2), 0.0_dp
            write (csv, '(a,2(",",g0))') 'xpoint_r_m', sv%xpoint(1), 0.0_dp
            write (csv, '(a,2(",",g0))') 'xpoint_z_m', sv%xpoint(2), 0.0_dp
            if (allocated(sv%coil)) then
                do i = 1, size(sv%coil, 2)
                    write (csv, '(a,i0,a,2(",",g0))') 'divertor_coil_', i, '_current_A', &
                        sv%coil(3, i)*sv%psi0/(coil_mu0*r0_m), 0.0_dp
                end do
            end if
        else
            write (csv, '(a,2(",",g0))') 'iota_axis', iota_axis, 0.0_dp
            write (csv, '(a,2(",",g0))') 'axis_r_m', axis(1), 0.0_dp
            write (csv, '(a,2(",",g0))') 'axis_z_m', axis(2), 0.0_dp
            write (csv, '(a,2(",",g0))') 'plate_guide_r_m', guide(1), 0.0_dp
            write (csv, '(a,2(",",g0))') 'plate_guide_z_m', guide(2), 0.0_dp
        end if
        if (trim(null_kind) == 'double') write (csv, '(a,2(",",g0))') &
            'separatrix_gap_outer_midplane_m', midplane(psi_up) - midplane(0.0_dp), 0.0_dp
        write (csv, '(a,2(",",g0))') 'source_rate_s', res%source_rate, res%source_rate_se
        write (csv, '(a,2(",",g0))') 'sheath_drop_T', b%phi_sheath, 0.0_dp
        total = res%markers
        esum = 0
        tot_g = 0
        do k = 1, ntag
            g(1) = sum(res%tri(1, :), mask=mesh%tag == k)
            g(2) = sum(res%tri(2, :), mask=mesh%tag == k)
            esum = esum + g(2)
            tot_g = tot_g + g(1)
            write (csv, '(a,2(",",g0))') 'fraction_'//trim(tag_names(k)), g(1)/total, &
                sqrt(max(0.0_dp, g(1)*(1 - g(1)/total)))/total
            write (csv, '(a,2(",",g0))') 'energy_per_ion_eV_'//trim(tag_names(k)), &
                g(2)/max(g(1), 1.0_dp)/collop_qe, 0.0_dp
        end do
        do k = END_CORE, END_LOST
            name = merge('core    ', 'confined', k == END_CORE)
            if (k == END_LOST) name = 'lost'
            tot_g = tot_g + res%other(1, k)
            esum = esum + res%other(2, k)
            write (csv, '(a,2(",",g0))') 'fraction_'//trim(name), res%other(1, k)/total, &
                sqrt(res%other(1, k)*(1 - res%other(1, k)/total))/total
        end do
        write (csv, '(a,2(",",g0))') 'particle_balance', tot_g/total - 1, 0.0_dp
        write (csv, '(a,2(",",g0))') 'energy_out_over_birth', esum/res%birth_energy, 0.0_dp
        close (csv)
    end subroutine write_results

    ! Thermal particles, alpha particles, neutrons and radiation on the
    ! strips of the wall, all by milca_plasma_mc.
    subroutine loads_by_cause()
        integer, parameter :: ncause = 6
        character(len=9), parameter :: names(ncause) = [character(len=9) :: 'ion', 'electron', &
            'alpha', 'neutron', 'radiation', 'impurity']
        ! run and source of each cause
        integer, parameter :: of(ncause) = [1, 1, 2, 3, 4, 5]
        real(dp), parameter :: mev = 1.602176634e-13_dp, alpha_energy = 3.52_dp*mev, &
            neutron_energy = 14.08_dp*mev, alpha_mass = 6.6446573450e-27_dp, &
            neutron_mass = 1.67492750056e-27_dp, amu = 1.66053906660e-27_dp
        type(edge_cells_t) :: cells
        type(orbit_space_t) :: space
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: ion, alpha, ray, light_ion
        type(mc_control_t) :: control
        type(mc_volume_source_t) :: births
        type(mc_result_t) :: r(5)
        real(dp), allocatable :: fusion(:), light(:), thermal(:), tri(:, :, :), strip(:, :, :), &
            total(:, :)
        real(dp) :: f(BG_NF), x(3), rate, slope, scale, layer(2), born(5), share
        integer :: nx, k, t, st, c
        nx = count(core_x >= 0)
        call bg3d_core(bg, field, core_x(:nx), core_density_m3(:nx), &
            core_temperature_ev(:nx)*collop_qe, core_turns, st)
        if (st /= BG3D_OK) error stop 'edge_divertor: core profiles'
        call cells_build(cells, bg%r([1, size(bg%r)]), bg%z([1, size(bg%z)]), load_cells(1), &
            load_cells(3), load_cells(2)*max(field%periods, 1))
        allocate (fusion(cells%n), light(cells%n), thermal(cells%n), source=0.0_dp)
        layer = 0
        do k = 1, cells%n
            x = cell_centre(cells, k)
            if (.not. inside_point(x)) cycle
            call bg3d_eval(bg, x, f)
            if (f(BG_RHO) >= 0) then
                if (f(BG_RHO) <= rho_birth_m) thermal(k) = exp(-f(BG_RHO)/lambda_n_m)
                cycle
            end if
            ! below 0.2 keV outside of the fit and without fusion
            if (f(BG_T) > 200*collop_qe) then
                call dt_reactivity(f(BG_T)/(1e3_dp*collop_qe), rate, slope)
                fusion(k) = tritium_fraction*(1 - tritium_fraction)*f(BG_N)**2*rate
            end if
            ! bremsstrahlung, and line radiation of a layer at the edge
            light(k) = f(BG_N)**2*sqrt(max(f(BG_T), 0.0_dp))
            layer(1) = layer(1) + light(k)*cell_volume(cells, k)
            if (f(BG_RHO) > -edge_layer_m) layer(2) = layer(2) + cell_volume(cells, k)
        end do
        light = light*(1 - radiated_edge_share)/max(layer(1), tiny(1.0_dp))
        do k = 1, cells%n
            if (.not. inside_point(cell_centre(cells, k))) cycle
            call bg3d_eval(bg, cell_centre(cells, k), f)
            if (f(BG_RHO) < 0 .and. f(BG_RHO) > -edge_layer_m) &
                light(k) = light(k) + radiated_edge_share/max(layer(2), tiny(1.0_dp))
        end do
        light = light*radiated_power_w/neutron_energy
        rate = sum([(fusion(k)*cell_volume(cells, k), k=1, cells%n)])*(alpha_energy + &
            neutron_energy)
        if (fusion_power_w > 0 .and. rate > 0) then
            fusion = fusion*fusion_power_w/rate
            rate = fusion_power_w
        end if

        space%field => field
        space%mesh => mesh
        plasma%bg => bg
        plasma%coulomb_log = coulomb_log
        plasma%mass = [mass_kg]; plasma%charge = [charge_number]
        plasma%share = [1/charge_number]
        control%seed = seed
        born = 0
        ! neutrons and photons: straight lines from the cells
        ray%mass = neutron_mass
        control%markers = load_markers; control%t_max = 1e-5_dp; control%dt_factor = 1
        control%step_length = 100
        call mc_volume_source(births, cells, fusion, neutron_energy, 0.0_dp)
        born(3) = births%rate*neutron_energy
        call mc_run(space, plasma, ray, births, control, r(3))
        control%seed = seed + 1
        call mc_volume_source(births, cells, light, neutron_energy, 0.0_dp)
        born(4) = births%rate*neutron_energy
        call mc_run(space, plasma, ray, births, control, r(4))
        ! alpha particles
        space%gyro = gyration
        alpha%mass = alpha_mass
        alpha%wall = [(target_of('He', 2.0_dp, 4.0026_dp), k=1, mesh%ntag)]
        control%seed = seed + 2
        control%markers = alpha_markers; control%dt_factor = 0.05_dp
        control%step_length = alpha_step_m/control%dt_factor; control%t_max = alpha_time_s
        control%thermal_factor = 1.5_dp
        call mc_volume_source(births, cells, fusion, alpha_energy, 2.0_dp)
        born(2) = births%rate*alpha_energy
        call mc_run(space, plasma, alpha, births, control, r(2))
        ! thermal ions, electrons with 2 T for each of them
        space%bg => bg
        ion%mass = mass_kg
        ion%sheath_drop = b%phi_sheath
        ! the yield knows the nucleus, here that of a hydrogen isotope
        ion%wall = [(target_of(species(1:1), 1.0_dp, mass_kg/amu), k=1, mesh%ntag)]
        control%seed = seed + 3
        control%markers = markers; control%dt_factor = dt_factor
        control%step_length = step_length_m; control%t_max = t_max_s
        control%thermal_factor = 0; control%core_depth = delta_core_m
        call mc_volume_source(births, cells, thermal, 0.0_dp, charge_number)
        call mc_run(space, plasma, ion, births, control, r(1))
        r(5) = r(1)
        r(5)%tri = 0
        share = 0
        if (impurity_share > 0) then
            share = impurity_share
            light_ion = ion
            light_ion%mass = impurity_mass_amu*amu
            light_ion%thermal_force = .true.
            light_ion%wall = [(target_of(impurity_element, impurity_nuclear, impurity_mass_amu), &
                k=1, mesh%ntag)]
            births%charge = impurity_charge
            control%seed = seed + 4
            call mc_run(space, plasma, light_ion, births, control, r(5))
        end if
        do k = 1, size(r)
            if (r(k)%status /= MC_OK) error stop 'edge_divertor: loads'
        end do
        call rescale(r(5), share)
        scale = 0
        do k = 1, 5, 4
            scale = scale + sum(r(k)%tri(TRI_ENERGY, :)) + sum(r(k)%tri(TRI_ELECTRON, :))
        end do
        scale = thermal_power_w/max(scale, tiny(1.0_dp))
        call rescale(r(1), scale)
        call rescale(r(5), scale)
        born([1, 5]) = thermal_power_w

        ! power, its square per marker, particles, cosine and sputtered atoms
        allocate (tri(5, ncause, mesh%ntri), strip(5, ncause, mesh%nstrip), &
            total(ncause, mesh%ntag))
        do c = 1, ncause
            associate (q => r(of(c))%tri)
                tri(1, c, :) = q(TRI_ENERGY, :)
                tri(2, c, :) = q(TRI_ENERGY2, :)
                tri(3, c, :) = q(TRI_COUNT, :)
                tri(4, c, :) = abs(q(TRI_COS, :))
                tri(5, c, :) = q(TRI_YIELD, :)
            end associate
        end do
        tri(1, 2, :) = r(1)%tri(TRI_ELECTRON, :) + r(5)%tri(TRI_ELECTRON, :)
        tri(2:5, 2, :) = 0
        strip = 0
        total = 0
        do t = 1, mesh%ntri
            if (mesh%strip(t) > 0) strip(:, :, mesh%strip(t)) = strip(:, :, mesh%strip(t)) + &
                tri(:, :, t)
            total(:, mesh%tag(t)) = total(:, mesh%tag(t)) + tri(1, :, t)
        end do
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_loads.csv', &
            status='replace', action='write')
        write (csv, '(a)') '# code: MILCA edge_divertor', '# code_revision: '//commit// &
            merge(' (dirty)', '        ', tree /= 'clean'), '# case_file: '//run%config_path, &
            '# per strip and cause: power density with standard error, particle flux density, '// &
            'mean energy, mean cosine to the normal, sputtered atoms of '//trim(wall_element)
        write (csv, '(a)') 'surface,s_lo_m,s_hi_m,r_m,z_m,phi_rad,area_m2,cause,power_W_m2,'// &
            'err_power_W_m2,particle_flux_m2_s,energy_eV,cosine,sputtered_m2_s'
        do k = 1, mesh%nstrip
            do c = 1, ncause
                associate (q => strip(:, c, k), a => mesh%strip_area(k))
                    write (csv, '(a,6(",",g0),",",a,6(",",g0))') &
                        trim(tag_names(mesh%strip_tag(k))), mesh%s_lo(k), &
                        mesh%s_hi(k), mesh%strip_rz(:, k), mesh%strip_phi(k), a, &
                        trim(names(c)), q(1)/a, sqrt(q(2))/a, merge(q(3), 0.0_dp, c /= 5)/a, &
                        merge(q(1)/max(q(3), tiny(1.0_dp))/collop_qe, 0.0_dp, c /= 5), &
                        q(4)/max(q(3), tiny(1.0_dp)), q(5)/a
                end associate
            end do
        end do
        close (csv)
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_loads_summary.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'cause,surface,power_W,share_of_the_source,peak_W_m2,err_peak_W_m2,'// &
            'sputtered_s'
        do c = 1, ncause
            do t = 1, mesh%ntag
                associate (q => strip(1, c, :)/mesh%strip_area)
                    k = maxloc(q, 1, mask=mesh%strip_tag == t)
                    if (k == 0) cycle
                    write (csv, '(a,",",a,5(",",g0))') trim(names(c)), trim(tag_names(t)), &
                        total(c, t), total(c, t)/max(born(of(c)), tiny(1.0_dp)), q(k), &
                        sqrt(strip(2, c, k))/mesh%strip_area(k), &
                        sum(tri(5, c, :), mask=mesh%tag == t)
                end associate
            end do
        end do
        write (csv, '(a,5(",",g0))') 'fusion_power,all', rate, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp
        write (csv, '(a,5(",",g0))') 'alpha_confined,plasma', r(2)%ends(2, MC_TIME), &
            r(2)%ends(2, MC_TIME)/max(born(2), tiny(1.0_dp)), 0.0_dp, 0.0_dp, 0.0_dp
        close (csv)
        if (neutral_markers > 0) call neutrals(space, plasma, control, cells, r(1))
        if (erosion_markers > 0) call erosion(space, plasma, control, r([1, 2, 5]), &
            [mass_kg/amu, 4.0026_dp, impurity_mass_amu])
    end subroutine loads_by_cause

    ! Atoms from the ions of the run r on the wall until they are ionised:
    ! density and what the plasma receives per volume, for a fluid model.
    subroutine neutrals(space, plasma, control0, cells, r)
        type(orbit_space_t), intent(in) :: space
        type(mc_plasma_t), intent(in) :: plasma
        type(mc_control_t), intent(in) :: control0
        type(edge_cells_t), intent(in) :: cells
        type(mc_result_t), intent(in) :: r
        real(dp), parameter :: amu = 1.66053906660e-27_dp
        type(mc_control_t) :: control
        type(mc_particle_t) :: atom
        type(mc_recycling_source_t) :: source
        type(mc_result_t) :: res
        type(imp_wall_t) :: wall
        real(dp) :: x(3), f(BG_NF), inner
        integer :: k, st(4)
        control = control0
        control%markers = neutral_markers
        control%seed = seed + 6
        control%t_max = 1
        control%core_depth = huge(1.0_dp)
        control%until_ionised = .true.
        ! 5 mm per step
        control%dt_factor = 1
        control%step_length = 5e-3_dp
        call reflection_kra20(wall%r_n_data, ATOMIC_REFLECTION_N, species(1:1), charge_number, &
            mass_kg/amu, trim(wall_element), real(wall_nuclear, dp), wall_mass_amu, st(1))
        call reflection_kra20(wall%r_e_data, ATOMIC_REFLECTION_E, species(1:1), charge_number, &
            mass_kg/amu, trim(wall_element), real(wall_nuclear, dp), wall_mass_amu, st(2))
        ! the fit covers heavy walls, on others every atom is released slow
        if (all(st(:2) == ATOMIC_OK)) wall%reflection = WALL_DATA_SET
        atom%mass = mass_kg
        atom%nuclear = 1
        atom%recycling = recycling
        atom%wall = [(wall, k=1, mesh%ntag)]
        atom%rates%kind = RATES_DATA
        allocate (atom%rates%ionisation_data(0:0), atom%rates%recombination_data(1:1), &
            atom%exchange_data)
        call atomic_read_adf11(hydrogen_ionisation_file, 1, atom%rates%ionisation_data(0), st(3))
        call atomic_read_adf11(hydrogen_exchange_file, 1, atom%exchange_data, st(4))
        if (any(st(3:) /= ATOMIC_OK)) error stop 'edge_divertor: data of hydrogen'
        call mc_recycling_source(source, mesh, r, atom%wall, recycling, atom%release_energy)
        call mc_run(space, plasma, atom, source, control, res, cells)
        if (res%status /= MC_OK) error stop 'edge_divertor: neutrals'
        inner = 0
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_neutrals.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'r_m,z_m,phi_rad,volume_m3,atoms_m3,ions_m3_s,parallel_force_N_m3,'// &
            'ion_heating_W_m3'
        do k = 1, cells%n
            if (.not. res%cell(CELL_NUMBER, k) > 0) cycle
            x = cell_centre(cells, k)
            call bg3d_eval(bg, x, f)
            if (f(BG_RHO) < 0) inner = inner + res%cell(CELL_IONISED, k)
            write (csv, '(g0,7(",",g0))') hypot(x(1), x(2)), x(3), atan2(x(2), x(1)), &
                cell_volume(cells, k), res%cell(:, k)/cell_volume(cells, k)
        end do
        close (csv)
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_neutrals_summary.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'quantity,value'
        write (csv, '(a,",",g0)') 'ions_to_the_wall_s', sum(r%tri(TRI_COUNT, :)), &
            'atoms_from_the_wall_s', res%launched, 'ionised_s', res%ends(1, MC_IONISED), &
            'pumped_s', sum(res%tri(TRI_DEPOSIT, :)), &
            'end_of_time_s', res%ends(1, MC_TIME), &
            'share_ionised_in_the_closed_region', inner/max(res%launched, tiny(1.0_dp)), &
            'power_of_atoms_to_the_wall_W', sum(res%tri(TRI_ENERGY, :)), &
            'atoms_in_the_vessel', sum(res%cell(CELL_NUMBER, :))
        close (csv)
    end subroutine neutrals

    subroutine rescale(r, factor)
        type(mc_result_t), intent(inout) :: r
        real(dp), intent(in) :: factor
        r%tri(:TRI_DEPOSIT, :) = r%tri(:TRI_DEPOSIT, :)*factor
        r%tri(TRI_DEPOSIT + 1:, :) = r%tri(TRI_DEPOSIT + 1:, :)*factor**2
    end subroutine rescale

    ! The atoms that the runs r sputtered, until they are back on the wall or
    ! delta_core_m inside of the closed region.
    subroutine erosion(space0, plasma, control0, r, m1)
        type(orbit_space_t), intent(in) :: space0
        type(mc_plasma_t), intent(in) :: plasma
        type(mc_control_t), intent(in) :: control0
        type(mc_result_t), intent(in) :: r(:)
        real(dp), intent(in) :: m1(:)
        real(dp), parameter :: amu = 1.66053906660e-27_dp, year = 3.15576e7_dp
        type(orbit_space_t) :: space
        type(mc_control_t) :: control
        type(mc_particle_t) :: atom
        type(mc_wall_source_t) :: source
        type(mc_result_t) :: res
        real(dp), allocatable :: strip(:, :)
        real(dp) :: net
        integer :: k, t, st(2)
        space = space0
        space%gyro = .true.
        space%sheath_drop = b%phi_sheath
        space%ion_mass = mass_kg
        control = control0
        control%markers = erosion_markers
        control%seed = seed + 5
        control%t_max = erosion_time_s
        control%dt_factor = 0.05_dp
        ! 1 cm per step at the thermal speed of the sputtered atoms
        control%step_length = 0.2_dp
        atom%mass = wall_mass_amu*amu
        atom%nuclear = wall_nuclear
        atom%thermal_force = .true.
        atom%d_perp = d_perp_m2_s
        atom%wall = [(target_of(wall_element, real(wall_nuclear, dp), wall_mass_amu), &
            k=1, mesh%ntag)]
        atom%wall%self = .true.
        atom%rates%kind = RATES_DATA
        allocate (atom%rates%ionisation_data(0:wall_nuclear - 1), &
            atom%rates%recombination_data(1:wall_nuclear))
        do k = 1, wall_nuclear
            call atomic_read_adf11(ionisation_file, k, atom%rates%ionisation_data(k - 1), st(1))
            call atomic_read_adf11(recombination_file, k, atom%rates%recombination_data(k), st(2))
            if (any(st /= ATOMIC_OK)) error stop 'edge_divertor: ADF11 file'
        end do
        call mc_wall_source(source, r, m1, wall_mass_amu, wall_binding_ev)
        call mc_run(space, plasma, atom, source, control, res)
        if (res%status /= MC_OK) error stop 'edge_divertor: erosion'
        allocate (strip(3, mesh%nstrip), source=0.0_dp)
        do t = 1, mesh%ntri
            if (mesh%strip(t) == 0) cycle
            strip(:, mesh%strip(t)) = strip(:, mesh%strip(t)) + [sum([(r(k)%tri(TRI_YIELD, t), &
                k=1, size(r))]), res%tri(TRI_YIELD, t), res%tri(TRI_DEPOSIT, t)]
        end do
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_erosion.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'surface,s_lo_m,s_hi_m,r_m,z_m,phi_rad,area_m2,gross_m2_s,self_m2_s,'// &
            'deposited_m2_s,net_m2_s,net_mm_per_year'
        do k = 1, mesh%nstrip
            associate (a => mesh%strip_area(k))
                net = (strip(1, k) + strip(2, k) - strip(3, k))/a
                write (csv, '(a,11(",",g0))') trim(tag_names(mesh%strip_tag(k))), mesh%s_lo(k), &
                    mesh%s_hi(k), mesh%strip_rz(:, k), mesh%strip_phi(k), a, strip(:, k)/a, net, &
                    net/wall_density_m3*1e3_dp*year
            end associate
        end do
        close (csv)
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_erosion_summary.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'quantity,atoms_s,share_of_the_sputtered_atoms'
        net = max(res%launched + res%sputtered, tiny(1.0_dp))
        write (csv, '(a,2(",",g0))') 'sputtered_by_plasma', res%launched, res%launched/net
        write (csv, '(a,2(",",g0))') 'sputtered_by_wall_ions', res%sputtered, res%sputtered/net
        write (csv, '(a,2(",",g0))') 'roulette', res%roulette, res%roulette/net
        write (csv, '(a,2(",",g0))') 'deposited', sum(res%tri(TRI_DEPOSIT, :)), &
            sum(res%tri(TRI_DEPOSIT, :))/net
        write (csv, '(a,2(",",g0))') 'returned_before_leaving_the_wall', res%prompt, res%prompt/net
        write (csv, '(a,2(",",g0))') 'crossed_the_boundary', res%penetrated, res%penetrated/net
        write (csv, '(a,2(",",g0))') 'reached_the_core', res%ends(1, MC_CORE), &
            res%ends(1, MC_CORE)/net
        write (csv, '(a,2(",",g0))') 'error_reached_the_core', sqrt(res%ends(3, MC_CORE)), &
            sqrt(res%ends(3, MC_CORE))/net
        write (csv, '(a,2(",",g0))') 'end_of_time', res%ends(1, MC_TIME), res%ends(1, MC_TIME)/net
        write (csv, '(a,2(",",g0))') 'lost', res%ends(1, MC_LOST), res%ends(1, MC_LOST)/net
        close (csv)
    end subroutine erosion

    ! Physical sputtering of the wall by an ion, absorbed on impact.
    function target_of(symbol, z, m) result(w)
        character(*), intent(in) :: symbol
        real(dp), intent(in) :: z, m
        type(imp_wall_t) :: w
        integer :: st
        call yamamura_tawara(w%y_data, symbol, z, m, trim(wall_element), wall_mass_amu, st)
        if (st /= 0) error stop 'edge_divertor: no sputtering data for wall_element'
        w%yield = WALL_DATA_SET
        w%m_impurity = m; w%m_wall = wall_mass_amu
        w%self = .false.
    end function target_of

    ! Outer-midplane radius [m] of the surface psi = p (bisection outward
    ! from the axis).
    real(dp) function midplane(p)
        real(dp), intent(in) :: p
        real(dp) :: lo, hi, mid, jet(6)
        integer :: it
        lo = sv%axis(1)
        hi = sv%r0*(1 + 2*eps)
        do it = 1, 200
            mid = (lo + hi)/2
            call solovev_jet(sv, [mid, sv%axis(2)]/sv%r0, jet)
            if (jet(1) < p) then
                lo = mid
            else
                hi = mid
            end if
        end do
        midplane = mid
    end function midplane


    logical function inside_point(x)
        use milca_edge_targets, only: mesh_inside
        real(dp), intent(in) :: x(3)
        inside_point = mesh_inside(mesh, x)
    end function inside_point
end program edge_divertor_main
