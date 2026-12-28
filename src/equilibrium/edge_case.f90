!> Geometry of a device from the axis to the wall, shared by the edge applications
!> (docs/edge-divertor.md): the namelist group &geometry, the field and the closed
!> wall with tagged targets. Kind 'solovev': Solov'ev tokamak with one ('single') or two
!> ('double') X-points; kind 'coils': vacuum field of filament coils
!> (Fourier coil file with field-period and stellarator symmetry),
!> interpolated on a grid, with model plates that follow an island
!> O-point line, or a closed OBJ vessel; kind 'gs_free': the free-boundary
!> Grad-Shafranov flux of a gs_free mesh file, interpolated on a grid; kind 'geqdsk':
!> the flux of a G-EQDSK file.
!> A program holds one device, so the module does.
module milca_edge_case
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, edge_sum_field_t
    use milca_edge_divertor_coils, only: coil_condition_t, coil_fit, divertor_conditions
    use milca_edge_solovev, only: edge_solovev_t, solovev_fit, solovev_q, SOLOVEV_SN, &
        SOLOVEV_DN, SOLOVEV_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_edge_plates, only: mesh_add_line_plate
    use milca_edge_obj_mesh, only: mesh_add_obj
    use milca_edge_fieldline, only: fieldline_axis, LINE_HIT
    use milca_edge_grid_field, only: edge_grid_field_t, grid_field_build
    use milca_grad_shafranov, only: gs_state_t
    use milca_edge_gs_field, only: gs_mesh_read, gs_mesh_grid_field, geqdsk_grid_field
    use milca_edge_coil_field, only: edge_coil_field_t
    use milca_coils_3d, only: coil_set_from_polylines
    use milca_coil_fourier, only: coil_fourier_read, coil_fourier_expand
    implicit none
    private
    public :: geometry_read, geometry_write, geometry_setup
    public :: field, mesh, sv, axis, iota_axis, guide, kind, null_kind, r0_m, eps, psi_up, &
        q95_out, tag_names, wall_obj, wall_r, wall_z

    integer, parameter :: nmax = 64
    real(dp), parameter :: pi = acos(-1.0_dp)
    character(len=:), allocatable :: case_path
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
    ! geqdsk: G-EQDSK file, with B_phi = r0_m b0_t/R as outside of the plasma. The grid
    ! of the file must contain the wall. geqdsk_per_turn: flux in Wb, not Wb/rad
    character(len=256) :: geqdsk_file = ''
    logical :: geqdsk_per_turn = .false.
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
    ! perturbation of a 'solovev' tokamak: rows of saddle_count coils between the points
    ! (R1, Z1, R2, Z2) of saddle_rz_m that cover the share saddle_fill of the torus, with
    ! currents saddle_current_a cos(saddle_n phi - phase). Their field is sampled on
    ! field_nodes in the box field_box_m
    real(dp) :: saddle_rz_m(4, 4) = 0, saddle_phase_deg(4) = 0, saddle_current_a = 0, &
        saddle_fill = 0.8_dp
    integer :: saddle_n = 3, saddle_count = 6
    namelist /geometry/ divertor, div_coil_r, div_coil_z, null2_m, null2_dpsin, leg_r, leg_z, &
        coil_lambda, zero_current, kind, null_kind, r0_m, b0_t, eps, kappa, delta, solovev_a, &
        x_lower, x_upper, psi_up, q95, wall_r, wall_z, wall_tag, tag_names, target_ds_m, &
        mesh_nphi, coil_file, coil_currents, coil_points, field_periods, stellsym, expand_coils, &
        b_axis_t, axis_guess_m, field_box_m, field_nodes, field_grid, gs_mesh, wall_obj, &
        geqdsk_file, geqdsk_per_turn, &
        wall_obj_ds_m, saddle_rz_m, saddle_phase_deg, saddle_current_a, saddle_n, saddle_count, &
        saddle_fill, &
        wall_obj_tag, plate_guide_m, plate_offset_m, plate_half_width_m, &
        plate_phi_deg, plate_map_periods, plate_nw, plate_nphi, plate_tag
    type(edge_solovev_t), target :: sv
    type(edge_grid_field_t), target :: gf
    type(edge_coil_field_t), target :: cf
    type(edge_sum_field_t), target :: perturbed
    real(dp) :: axis(2) = 0, iota_axis = 0, guide(2) = 0
    class(edge_field_t), pointer :: field => null()
    type(edge_mesh_t), target :: mesh
    real(dp) :: q95_out = 0
contains

    subroutine geometry_read(unit, status, message)
        integer, intent(in) :: unit
        integer, intent(out) :: status
        character(*), intent(inout) :: message
        read (unit, nml=geometry, iostat=status, iomsg=message)
    end subroutine geometry_read

    subroutine geometry_write(unit)
        integer, intent(in) :: unit
        write (unit, nml=geometry)
    end subroutine geometry_write

    !> Field and wall. path is that of the case file, next to which files are found.
    subroutine geometry_setup(path)
        character(*), intent(in) :: path
        case_path = path
        select case (trim(kind))
        case ('solovev')
            call setup_solovev()
            field => sv
            if (abs(saddle_current_a) > 0) then
                call setup_saddles()
                perturbed%a => sv
                perturbed%b => gf
                perturbed%periods = gf%periods
                field => perturbed
            end if
        case ('coils')
            call setup_coils()
            field => gf
            if (.not. field_grid) field => cf
        case ('gs_free')
            call setup_gs_free()
            field => gf
        case ('geqdsk')
            call setup_geqdsk()
            field => gf
        case default
            error stop 'geometry: kind is solovev, coils, gs_free or geqdsk'
        end select
        call setup_mesh()
    end subroutine geometry_setup

    ! Solov'ev shape with the X-points of Cerfon and Freidberg (2010) unless
    ! given; psi0 from the requested q95.
    subroutine setup_solovev()
        real(dp) :: xl(2), xu(2), q
        integer :: st, stq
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
            error stop 'geometry: null_kind is single or double'
        end select
        if (st /= SOLOVEV_OK) error stop 'geometry: Solov''ev fit'
        if (trim(divertor) /= 'standard') call setup_divertor_coils(xl)
        ! q is proportional to 1/psi0 for A = 0; iterate otherwise
        do st = 1, 20
            call solovev_q(sv, 0.95_dp, 512, q, stq)
            if (stq /= SOLOVEV_OK) error stop 'geometry: q95'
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
        if (n == 0) error stop 'geometry: divertor coils'
        select case (trim(divertor))
        case ('snowflake', 'split', 'xdivertor', 'superx')
        case default
            error stop 'geometry: divertor is standard, snowflake, split, xdivertor or superx'
        end select
        allocate (sv%coil(3, n))
        sv%coil(1, :) = div_coil_r(:n)/r0_m
        sv%coil(2, :) = div_coil_z(:n)/r0_m
        legs(1, :nl) = leg_r(:nl)/r0_m
        legs(2, :nl) = leg_z(:nl)/r0_m
        call divertor_conditions(trim(divertor), eps, kappa, delta, xl, null2_m/r0_m, &
            null2_dpsin*(sv%psi_x - sv%psi_axis), legs(:, :nl), 1e4_dp, cond)
        call coil_fit(sv, cond, coil_lambda, xl, st)
        if (st /= SOLOVEV_OK) error stop 'geometry: divertor coil fit'
    end subroutine setup_divertor_coils

    subroutine setup_saddles()
        integer, parameter :: arc = 16
        real(dp) :: pts(3, 2*arc, 4*saddle_count), a, c, x(2)
        integer :: row, k, j, n, st
        allocate (cf%current(4*saddle_count))
        n = 0
        do row = 1, 4
            if (.not. saddle_rz_m(1, row) > 0) cycle
            do k = 1, saddle_count
                n = n + 1
                c = 2*pi*(k - 1)/saddle_count
                cf%current(n) = saddle_current_a*cos(saddle_n*c - saddle_phase_deg(row)*pi/180)
                do j = 1, 2*arc
                    a = saddle_fill*2*pi/saddle_count*((min(j, 2*arc + 1 - j) - 1)/ &
                        real(arc - 1, dp) - 0.5_dp)
                    x = saddle_rz_m(merge(1, 3, j <= arc):merge(2, 4, j <= arc), row)
                    pts(:, j, n) = [x(1)*cos(c + a), x(1)*sin(c + a), x(2)]
                end do
            end do
        end do
        cf%current = cf%current(:n)
        call coil_set_from_polylines(cf%coils, [(2*arc, k=1, n)], &
            reshape(pts(:, :, :n), [3, 2*arc*n]), status=st)
        if (st /= 0) error stop 'geometry: saddle coils'
        cf%periods = common(saddle_n, saddle_count)
        call grid_field_build(gf, cf, field_box_m(1:2), field_box_m(3:4), field_nodes(1), &
            field_nodes(2), field_nodes(3), st)
        if (st /= 0) error stop 'geometry: field grid of the saddle coils'
    contains
        pure recursive integer function common(p, q) result(g)
            integer, intent(in) :: p, q
            g = p
            if (q > 0) g = common(q, mod(p, q))
        end function common
    end subroutine setup_saddles

    ! Coil field on its grid, magnetic axis and iota on axis, scaled to
    ! b_axis_t.
    subroutine setup_coils()
        real(dp), allocatable :: c(:, :, :)
        real(dp) :: b(3)
        integer :: st, nb
        call coil_fourier_read(relative_to_case(coil_file), c, st)
        if (st /= 0) error stop 'geometry: coil file'
        nb = size(c, 3)
        if (expand_coils) then
            call coil_fourier_expand(c, coil_currents(1:nb), coil_points, field_periods, &
                stellsym, cf%coils, cf%current, st)
        else
            call coil_fourier_expand(c, coil_currents(1:nb), coil_points, 1, .false., &
                cf%coils, cf%current, st)
        end if
        if (st /= 0) error stop 'geometry: coils'
        cf%periods = field_periods
        if (field_grid) then
            call grid_field_build(gf, cf, field_box_m(1:2), field_box_m(3:4), field_nodes(1), &
                field_nodes(2), field_nodes(3), st)
            if (st /= 0) error stop 'geometry: field grid'
        end if
        if (field_grid) then
            call fieldline_axis(gf, axis_guess_m, 0.0_dp, 72, axis, iota_axis, st)
        else
            call fieldline_axis(cf, axis_guess_m, 0.0_dp, 72, axis, iota_axis, st)
        end if
        if (st /= LINE_HIT) error stop 'geometry: magnetic axis'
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
        if (st /= 0) error stop 'geometry: gs_mesh'
        call gs_mesh_grid_field(gs, field_box_m, field_nodes(1), field_nodes(3), r0_m*b0_t, gf, st)
        if (st /= 0) error stop 'geometry: field_box_m outside the gs_free mesh'
        call fieldline_axis(gf, axis_guess_m, 0.0_dp, 72, axis, iota_axis, st)
        if (st /= LINE_HIT) error stop 'geometry: magnetic axis'
    end subroutine setup_gs_free

    subroutine setup_geqdsk()
        integer :: st
        call geqdsk_grid_field(relative_to_case(geqdsk_file), geqdsk_per_turn, r0_m*b0_t, gf, &
            axis_guess_m, st)
        if (st /= 0) error stop 'geometry: geqdsk_file'
        call fieldline_axis(gf, axis_guess_m, 0.0_dp, 72, axis, iota_axis, st)
        if (st /= LINE_HIT) error stop 'geometry: magnetic axis'
    end subroutine setup_geqdsk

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
        k = index(case_path, '/', back=.true.)
        if (k > 0) full = case_path(1:k)//trim(path)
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
            if (k /= 0) error stop 'geometry: OBJ vessel'
            n = 0
        else if (n < 3) then
            error stop 'geometry: wall polygon'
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
            if (k /= LINE_HIT) error stop 'geometry: island O-point'
            call mesh_add_line_plate(mesh, plate_tag, field, guide, axis, &
                plate_phi_deg(1)*pi/180, plate_phi_deg(2)*pi/180, plate_nphi, plate_offset_m, &
                plate_half_width_m, plate_nw, stellsym, k)
            if (k /= 0) error stop 'geometry: plate'
        end if
        call mesh_finalize(mesh, 64)
    end subroutine setup_mesh
end module milca_edge_case
