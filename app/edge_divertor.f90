program edge_divertor_main
    ! MILCA runner of the divertor wall-load cases (docs/edge-divertor.md):
    ! field, closed wall mesh with tagged targets, connection lengths and the
    ! B1 background of the open flux tubes on a cylindrical grid, and Monte
    ! Carlo thermal test ions with drifts, collisions and sheath to the
    ! targets. Kind 'solovev': Solov'ev tokamak with one ('single') or two
    ! ('double') X-points. Reads a case file, writes output/edge_divertor.nc
    ! and <csv_dir>/<case_id>.csv, <case_id>_lc.csv (connection lengths on
    ! the plane phi = 0) and <case_id>_summary.csv.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_dk_collop, only: collop_qe
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_edge_solovev, only: edge_solovev_t, solovev_fit, solovev_q, solovev_jet, &
        SOLOVEV_SN, SOLOVEV_DN, SOLOVEV_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_edge_background, only: b1_t, b1_tube_t, b1_setup, b1_tube, b1_upstream, B1_OK
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_build, bg3d_label, BG3D_OK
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
    real(dp) :: wall_r(nmax) = -1, wall_z(nmax) = 0, target_ds_m = 0.01_dp
    integer :: wall_tag(nmax) = 1, mesh_nphi = 360
    character(len=16) :: tag_names(8) = ''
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
    namelist /benchmark_case/ case_id, title, observables, reference
    namelist /background/ species, mass_kg, charge_number, density_m3, coulomb_log, &
        source_m3_s, q_sep_w_m2, lambda_n_m, lambda_q_m
    namelist /geometry/ kind, null_kind, r0_m, b0_t, eps, kappa, delta, solovev_a, x_lower, &
        x_upper, psi_up, q95, wall_r, wall_z, wall_tag, tag_names, target_ds_m, mesh_nphi
    namelist /acceptance/ rel_tol, mc_sigma
    namelist /milca/ grid_nodes, grid_r_m, grid_z_m, dphi, lmax_m, l_closed_m, markers, &
        dt_factor, seed, rho_birth_m, delta_core_m, step_length_m, collisions, t_max_s, &
        csv_dir
    character(len=:), allocatable :: commit, tree
    integer :: unit, csv, ios
    type(edge_solovev_t), target :: sv
    class(edge_field_t), pointer :: field
    type(edge_mesh_t) :: mesh
    type(edge_bg3d_t) :: bg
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
    if (run%argument_count() /= 0) error stop 'usage: edge_divertor --config CASE'
    call run%open_resolved(unit)
    write (unit, nml=benchmark_case)
    write (unit, nml=background)
    write (unit, nml=geometry)
    write (unit, nml=acceptance)
    write (unit, nml=milca)
    call run%close_resolved(unit)
    call out%create(run)
    call runtime_git(commit, tree, 'edge_divertor')
    call execute_command_line('mkdir -p '//trim(csv_dir))

    select case (trim(kind))
    case ('solovev')
        call setup_solovev()
        field => sv
    case default
        error stop 'edge_divertor: kind is solovev'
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
    call out%close()

contains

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
        ! q is proportional to 1/psi0 for A = 0; iterate otherwise
        do st = 1, 20
            call solovev_q(sv, 0.95_dp, 512, q, ios)
            if (ios /= SOLOVEV_OK) error stop 'edge_divertor: q95'
            if (abs(q/q95 - 1) < 1e-12_dp) exit
            sv%psi0 = sv%psi0*q/q95
        end do
        q95_out = q
    end subroutine setup_solovev

    ! Closed wall: the polygon revolved about z; target segments (tag > 1)
    ! are split into pieces of at most target_ds_m.
    subroutine setup_mesh()
        integer :: n, k, m, j
        real(dp) :: p(2, 2)
        n = count(wall_r > 0)
        if (n < 3) error stop 'edge_divertor: wall polygon'
        do k = 1, n
            p(:, 1) = [wall_r(k), wall_z(k)]
            j = merge(1, k + 1, k == n)
            p(:, 2) = [wall_r(j), wall_z(j)]
            m = 1
            if (wall_tag(k) > 1) m = max(1, ceiling(norm2(p(:, 2) - p(:, 1))/target_ds_m))
            call mesh_add_revolution(mesh, wall_tag(k), reshape([((p(:, 1) + (p(:, 2) - &
                p(:, 1))*j/real(m, dp)), j=0, m)], [2, m + 1]), 0.0_dp, 2*pi, mesh_nphi)
        end do
        call mesh_finalize(mesh, 64)
    end subroutine setup_mesh

    subroutine build_background()
        real(dp), allocatable :: r(:), z(:)
        real(dp) :: lo(2), hi(2)
        integer :: k, st
        lo = [grid_r_m(1), grid_z_m(1)]
        hi = [grid_r_m(2), grid_z_m(2)]
        if (lo(1) < 0) then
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
        real(dp) :: g(4), x(3), nrm(3), bb(3), inc, c_st, sh, gf, qf, qi, total, esum, tot_g, &
            rho, lp, lm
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
            'first corner of the segment run; Monte Carlo ion flux densities and the B1 '// &
            'fluid flux densities at the strip midpoint', &
            'surface,s_lo_m,s_hi_m,r_m,z_m,particle_flux_m2_s,err_particle_flux_m2_s,'// &
            'energy_flux_W_m2,err_energy_flux_W_m2,b1_particle_flux_m2_s,'// &
            'b1_ion_energy_flux_W_m2,b1_energy_flux_W_m2,incidence'
        allocate (rows(12, mesh%nstrip))
        sh = b%phi_sheath + b%gamma_i
        do k = 1, mesh%nstrip
            call wall3d_flux(res, sp(:, k), g(1), g(2), g(3), g(4))
            g = g/mesh%strip_area(k)
            ! B1 fluid load: tube label and length at the strip midpoint, 1 mm
            ! inside the wall
            t = findloc(mesh%strip, k, dim=1)
            nrm = mesh%normal(:, t)
            x = [mesh%strip_rz(1, k), 0.0_dp, mesh%strip_rz(2, k)]
            call fix_normal(x, nrm)
            x = x + 1e-3_dp*nrm
            call field%eval(x, bb, st)
            inc = abs(dot_product(bb, nrm))/norm2(bb)
            gf = 0
            qf = 0
            qi = 0
            call bg3d_label(bg, field, mesh, x, rho, lp, lm, open)
            if (open .and. st == FIELD_OK) then
                call b1_tube(b, rho, max((lp + lm)/2, 1e-3_dp), tube, st)
                if (st == B1_OK) then
                    c_st = sqrt(2*tube%t_t/mass_kg)
                    gf = tube%n_t*c_st*inc
                    qi = gf*sh*tube%t_t
                    qf = tube%q*inc
                end if
            end if
            rows(:, k) = [real(mesh%strip_tag(k), dp), mesh%s_lo(k), mesh%s_hi(k), &
                mesh%strip_rz(:, k), g, gf, qi, qf]
            name = tag_names(mesh%strip_tag(k))
            write (csv, '(a,12(",",g0))') trim(name), mesh%s_lo(k), mesh%s_hi(k), &
                mesh%strip_rz(:, k), g, gf, qi, qf, inc
        end do
        close (csv)
        call out%write('divertor_strips', rows, 'mixed', 'tag, s_lo [m], s_hi [m], R [m], '// &
            'Z [m], particle flux density [m^-2 s^-1], error, energy flux density [W/m^2], '// &
            'error, B1 particle flux density, B1 ion energy flux density, B1 energy flux '// &
            'density', dims='strip_column,strip', status='sampled')
        ! connection lengths on the plane phi = 0
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_lc.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'r_m,z_m,l_plus_m,l_minus_m,rho_m,open,inside'
        do j = 1, size(bg%z)
            do i = 1, size(bg%r)
                write (csv, '(g0,4(",",g0),2(",",i0))') bg%r(i), bg%z(j), bg%lplus(i, 1, j), &
                    bg%lminus(i, 1, j), bg%rho(i, 1, j), merge(1, 0, bg%open(i, 1, j)), &
                    merge(1, 0, bg%inside(i, 1, j))
            end do
        end do
        close (csv)
        ! summary: share of the source per surface, energy balance
        open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'_summary.csv', &
            status='replace', action='write')
        write (csv, '(a)') 'quantity,value,error'
        write (csv, '(a,2(",",g0))') 'q95', q95_out, 0.0_dp
        write (csv, '(a,2(",",g0))') 'psi0_Wb_rad', sv%psi0, 0.0_dp
        write (csv, '(a,2(",",g0))') 'axis_r_m', sv%axis(1), 0.0_dp
        write (csv, '(a,2(",",g0))') 'axis_z_m', sv%axis(2), 0.0_dp
        write (csv, '(a,2(",",g0))') 'xpoint_r_m', sv%xpoint(1), 0.0_dp
        write (csv, '(a,2(",",g0))') 'xpoint_z_m', sv%xpoint(2), 0.0_dp
        if (trim(null_kind) == 'double') write (csv, '(a,2(",",g0))') &
            'separatrix_gap_outer_midplane_m', midplane(psi_up) - midplane(0.0_dp), 0.0_dp
        write (csv, '(a,2(",",g0))') 'source_rate_s', res%source_rate, res%source_rate_se
        call b1_upstream(b, 0.0_dp, gf, qf)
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
                sqrt(g(1)*(1 - g(1)/total))/total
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

    ! Normal at phi = 0 of a revolved strip from its first triangle, which
    ! spans 0 <= phi <= 2 pi/mesh_nphi, turned into the plasma.
    subroutine fix_normal(x, nrm)
        real(dp), intent(in) :: x(3)
        real(dp), intent(inout) :: nrm(3)
        real(dp) :: ph, c, s, n2(3)
        n2 = nrm
        ph = pi/mesh_nphi
        c = cos(ph)
        s = sin(ph)
        nrm = [c*n2(1) + s*n2(2), -s*n2(1) + c*n2(2), n2(3)]
        if (.not. inside_point(x + 1e-3_dp*nrm)) nrm = -nrm
    end subroutine fix_normal

    logical function inside_point(x)
        use milca_edge_targets, only: mesh_inside
        real(dp), intent(in) :: x(3)
        inside_point = mesh_inside(mesh, x)
    end function inside_point
end program edge_divertor_main
