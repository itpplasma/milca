program edge_wall_losses_main
    ! MILCA runner of the thermal wall-load benchmark cases
    ! (docs/edge-wall-loads.md): floating-sheath sample (kind 'sheath'),
    ! thermal test ions between absorbing walls in a slab ('slab') and on the
    ! end plates of a cylinder ('cylinder'), on the limiter, wall and core
    ! boundary of a torus ('torus') and the collisionless prompt loss in the
    ! torus ('torus_prompt'), and in the B1 torus background with its electric
    ! field, flow and sheath ('torus_b1'). Reads a case file, writes
    ! output/edge_wall_losses.nc and <csv_dir>/<case_id>.csv.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_species, only: electron_mass_si
    use milca_dk_collop, only: collop_species_t, collop_qe, collop_nuhat, collop_vth
    use milca_edge_background_leaves, only: sheath_floating
    use milca_edge_wall_slab, only: wall_slab_t, wall_slab_solve, WALL_SLAB_OK
    use milca_edge_wall_mc, only: wall_mc_t, wall_mc_slab, wall_mc_trace, wall_mc_marker_rng, &
        wall_mc_sheath, WALL_MC_OK
    use milca_edge_wall_torus, only: wall_torus_t, wall_torus_result_t, wall_torus_run, &
        wall_torus_flux, wall_torus_profile, wall_logarithm, wall_b1_logarithm, &
        wall_torus_background_t, wall_torus_b1_build, &
        TORUS_OK, TORUS_LIMITER_MINUS, TORUS_LIMITER_PLUS, TORUS_WALL, TORUS_CORE, &
        TORUS_CONFINED, TORUS_BORN, TORUS_LARMOR
    use milca_edge_background, only: b1_t, b1_tube_t, b1_setup, b1_tube, B1_OK, B1_TORUS
    use fortnum_rng, only: rng_t, rng_uniform
    use fortnum_quadrature, only: gauss_legendre
    use milca_result_io, only: run_t, result_file_t, runtime_git
    implicit none
    integer, parameter :: nmax = 64
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    type(run_t) :: run
    type(result_file_t) :: out
    ! &benchmark_case
    character(len=8) :: case_id = ''
    character(len=256) :: title = '', observables = '', reference = ''
    ! &background: the test ions are this species. coulomb_log = 0: from density and temperature
    character(len=16) :: species = 'D+'
    real(dp) :: mass_kg = 3.3435837768e-27_dp, charge_number = 1, density_m3 = 1e19_dp, &
        temperature_ev = 20, coulomb_log = 0, source_m3_s = 1e22_dp
    ! &geometry
    character(len=16) :: kind = 'slab'
    real(dp) :: half_length_m = 5, r_lcfs_m = 0.05_dp, r_wall_m = 0.15_dp, &
        lambda_n_m = 0.02_dp, lambda_t_m = 0.03_dp, r0_m = 1, safety_factor = 3, b0_t = 1, &
        prompt_time_s = -1, r_core_m = -1, q_sep_w_m2 = 1e8_dp, lambda_q_m = 0.01_dp
    integer :: radial_bins = 15, poloidal_bins = 12
    ! &scan
    real(dp) :: nustar(nmax) = -1, tau_ratio(nmax) = -1
    ! &acceptance (read for the record; compare.py applies it)
    real(dp) :: rel_tol = 0.01_dp, mc_sigma = 4
    ! &milca: resolution of the MILCA runs
    integer :: ordinates = 64, ordinates_check = 96, order = 5, markers = 200000, &
        sheath_markers = 4000000, background_nodes(3) = [21, 64, 129]
    real(dp) :: dt_factor = 0.02_dp, mc_max_nustar = 30
    integer(int64) :: seed = 1
    character(len=256) :: csv_dir = 'output'
    real(dp) :: speed_edges(0:8) = [0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.5_dp, 3.0_dp, &
        4.0_dp, 5.0_dp]
    namelist /benchmark_case/ case_id, title, observables, reference
    namelist /background/ species, mass_kg, charge_number, density_m3, temperature_ev, &
        coulomb_log, source_m3_s
    namelist /geometry/ kind, half_length_m, r_lcfs_m, r_wall_m, lambda_n_m, lambda_t_m, &
        radial_bins, r0_m, safety_factor, b0_t, poloidal_bins, prompt_time_s, r_core_m, &
        q_sep_w_m2, lambda_q_m
    namelist /scan/ nustar, tau_ratio
    namelist /acceptance/ rel_tol, mc_sigma
    namelist /milca/ ordinates, ordinates_check, order, markers, sheath_markers, dt_factor, &
        mc_max_nustar, seed, csv_dir, speed_edges, background_nodes
    character(len=:), allocatable :: commit, tree
    character(len=64) :: sha
    integer :: unit, csv, ios

    call run%start('edge_wall_losses')
    call read_group('benchmark_case')
    call read_group('background')
    call read_group('geometry')
    call read_group('scan')
    call read_group('acceptance')
    call read_group('milca')
    if (run%argument_count() /= 0) error stop 'usage: edge_wall_losses --config CASE'
    call run%open_resolved(unit)
    write (unit, nml=benchmark_case)
    write (unit, nml=background)
    write (unit, nml=geometry)
    write (unit, nml=scan)
    write (unit, nml=acceptance)
    write (unit, nml=milca)
    call run%close_resolved(unit)
    call out%create(run)
    call runtime_git(commit, tree, 'edge_wall_losses')
    call execute_command_line('mkdir -p '//trim(csv_dir))
    ! sha256 of the case file, from whichever tool the host has
    sha = 'unavailable'
    call execute_command_line('(sha256sum "'//run%config_path//'" 2>/dev/null || shasum -a 256 "'// &
        run%config_path//'") | cut -c1-64 > output/.case.sha', exitstat=ios)
    open (newunit=unit, file='output/.case.sha', status='old', action='read', iostat=ios)
    if (ios == 0) then
        read (unit, '(a)', iostat=ios) sha
        close (unit, status='delete')
    end if
    open (newunit=csv, file=trim(csv_dir)//'/'//trim(case_id)//'.csv', status='replace', &
        action='write')
    write (csv, '(a)') '# code: MILCA edge_wall_losses', '# code_revision: '//commit// &
        merge(' (dirty)', '        ', tree /= 'clean'), '# case_file: '//run%config_path, &
        '# case_file_sha256: '//trim(sha), '# case_id: '//trim(case_id), &
        '# convention_deviations: none'
    select case (trim(kind))
    case ('sheath')
        call sheath_case()
    case ('slab')
        call slab_case()
    case ('cylinder')
        call cylinder_case()
    case ('torus')
        call torus_case()
    case ('torus_prompt')
        call torus_prompt_case()
    case ('torus_b1')
        call torus_b1_case()
    case default
        error stop 'edge_wall_losses: kind is sheath, slab, cylinder, torus, torus_prompt or torus_b1'
    end select
    call out%close()
    close (csv)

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
            case ('scan')
                read (unit, nml=scan, iostat=ios, iomsg=msg)
            case ('acceptance')
                read (unit, nml=acceptance, iostat=ios, iomsg=msg)
            case default
                read (unit, nml=milca, iostat=ios, iomsg=msg)
            end select
        end if
        call run%close_config(unit, group, ios, msg)
    end subroutine read_group

    function test_species(n, t_ev) result(sp)
        real(dp), intent(in) :: n, t_ev
        type(collop_species_t) :: sp
        sp = collop_species_t(m=mass_kg, z=charge_number, n=n, t=t_ev*collop_qe)
    end function test_species

    ! Floating sheath: analytic drop and gamma_e, Monte Carlo electrons.
    subroutine sheath_case()
        integer :: k, nk
        real(dp) :: phi, g_e, g_i, g, f, f_se, e, e_se
        real(dp), allocatable :: rows(:, :)
        nk = count(tau_ratio > 0)
        allocate (rows(9, nk))
        write (csv, '(a,i0)') '# markers: ', sheath_markers
        write (csv, '(a)') '# units: sheath_drop and gamma in T_e; fraction 1', &
            'tau_ratio,mass_ratio,sheath_drop,gamma_e,gamma_i,gamma,'// &
            'mc_fraction,se_mc_fraction,mc_gamma_e,se_mc_gamma_e,status'
        do k = 1, nk
            call sheath_floating(electron_mass_si/mass_kg, tau_ratio(k), phi, g_e, g_i, g)
            call wall_mc_sheath(phi, sheath_markers, seed + k, f, f_se, e, e_se)
            rows(:, k) = [tau_ratio(k), phi, g_e, g_i, g, f, f_se, e, e_se]
            write (csv, '(g0,9(",",g0),",sampled")') tau_ratio(k), &
                mass_kg/electron_mass_si, phi, g_e, g_i, g, f, f_se, e, e_se
        end do
        call out%write('sheath', rows, '1', 'tau, drop, gamma_e, gamma_i, gamma, MC fraction, '// &
            'se, MC gamma_e, se', dims='sheath_column,tau_case', status='sampled')
    end subroutine sheath_case

    ! Slab scan in nu* = 2 l nuhat/v_t: continuum at two pitch resolutions
    ! (error = their difference) and Monte Carlo at dt and dt/2,
    ! extrapolated linearly (error = standard error of the extrapolation).
    subroutine slab_case()
        type(collop_species_t) :: sp
        type(wall_slab_t) :: c, c2
        type(wall_mc_t) :: m1, m2
        real(dp) :: lam, l, tau, tau_err, en, en_err
        real(dp), allocatable :: rows(:, :)
        integer :: k, nk, status
        sp = test_species(density_m3, temperature_ev)
        lam = collop_vth(sp)/collop_nuhat(sp, sp, wall_logarithm(sp, coulomb_log))
        nk = count(nustar > 0)
        allocate (rows(12, nk))
        rows = -1
        write (csv, '(a,es22.15,a,es22.15)') '# nuhat_s: ', collop_nuhat(sp, sp, wall_logarithm(sp, coulomb_log)), &
            ' vth_m_s: ', collop_vth(sp)
        write (csv, '(a,i0,a,i0,a,i0,a,f6.3,a,i0)') '# continuum: ordinates ', ordinates, &
            ' (check ', ordinates_check, '), element order ', order, '; monte_carlo: dt_factor ', &
            dt_factor, ' and half, markers ', markers
        write (csv, '(a)') '# units: tau_nuhat = tau*nuhat; energy in T; q_wall in W/m^2 per plate', &
            'method,nustar,half_length_m,tau_nuhat,err_tau_nuhat,energy_T,err_energy_T,'// &
            'q_wall_W_m2,err_q_wall_W_m2,d_eff_vth_lambda,status'
        do k = 1, nk
            l = nustar(k)*lam/2
            call wall_slab_solve(sp, wall_logarithm(sp, coulomb_log), l, speed_edges, order, ordinates, c, status)
            if (status /= WALL_SLAB_OK) error stop 'edge_wall_losses: continuum solve failed'
            call wall_slab_solve(sp, wall_logarithm(sp, coulomb_log), l, speed_edges, order, ordinates_check, c2, &
                status)
            if (status /= WALL_SLAB_OK) error stop 'edge_wall_losses: continuum solve failed'
            tau = c2%tau*c2%nuhat
            tau_err = abs(c2%tau - c%tau)*c2%nuhat
            en = c2%energy
            en_err = abs(c2%energy - c%energy)
            rows(1:7, k) = [nustar(k), l, tau, tau_err, en, en_err, c2%d_eff/(c2%vth*lam)]
            call slab_row('continuum', 'candidate', nustar(k), l, tau, tau_err, en, en_err, &
                c2%d_eff/(c2%vth*lam))
            if (nustar(k) > mc_max_nustar) cycle
            call wall_mc_slab(nustar(k)/2, 1.0_dp, markers, dt_factor, seed + 2*k, m1, status)
            if (status /= WALL_MC_OK .or. m1%stuck > 0) error stop 'edge_wall_losses: Monte Carlo'
            call wall_mc_slab(nustar(k)/2, 1.0_dp, markers, dt_factor/2, seed + 2*k + 1, m2, &
                status)
            if (status /= WALL_MC_OK .or. m2%stuck > 0) error stop 'edge_wall_losses: Monte Carlo'
            tau = 2*m2%tau - m1%tau
            tau_err = sqrt(4*m2%tau_se**2 + m1%tau_se**2)
            en = 2*m2%energy - m1%energy
            en_err = sqrt(4*m2%energy_se**2 + m1%energy_se**2)
            rows(8:11, k) = [tau, tau_err, en, en_err]
            call slab_row('monte_carlo', 'sampled', nustar(k), l, tau, tau_err, en, en_err, -1.0_dp)
        end do
        call out%write('slab', rows, 'mixed', 'nu*, l [m], continuum tau nuhat, err, energy [T], '// &
            'err, D/(v_t lambda); Monte Carlo tau nuhat, se, energy, se; unused', &
            dims='slab_column,nustar_case', status='candidate')
    end subroutine slab_case

    ! q_wall per plate = S l <E>
    subroutine slab_row(method, status_text, nus, l, tau, tau_err, en, en_err, d)
        character(*), intent(in) :: method, status_text
        real(dp), intent(in) :: nus, l, tau, tau_err, en, en_err, d
        real(dp) :: q, q_err
        q = source_m3_s*l*en*temperature_ev*collop_qe
        q_err = source_m3_s*l*en_err*temperature_ev*collop_qe
        write (csv, '(a,9(",",g0),",",a)') method, nus, l, tau, tau_err, en, en_err, q, &
            q_err, d, status_text
    end subroutine slab_row

    ! Cylinder r < r_wall with end plates z = -/+ l, uniform in z: n(r) and
    ! T(r) flat inside r_lcfs and exponential outside, source S n(r)/n(0).
    ! Each radius is the slab at nu*(r); radial bins of the plate are
    ! averaged with three Gauss points (continuum) or tallied (Monte Carlo).
    subroutine cylinder_case()
        type(collop_species_t) :: sp
        type(wall_slab_t) :: c, c2
        type(wall_mc_t) :: mc
        type(rng_t) :: g
        real(dp) :: xg(3), wg(3), r, area, lo, hi, q, q_err, gam, s_tot, u, t, e, w, nu_r
        real(dp), allocatable :: tally(:, :), qc(:, :), cdf(:), rr(:)
        integer :: b, j, status, mk, nb
        logical :: ok
        nb = radial_bins
        allocate (tally(2, nb), qc(3, nb))
        call gauss_legendre(3, xg, wg)
        write (csv, '(a,i0,a,i0,a,i0)') '# continuum: ordinates ', ordinates, ' (check ', &
            ordinates_check, '), 3 Gauss points per bin; monte_carlo markers ', markers
        write (csv, '(a)') '# units: radii m; flux density m^-2 s^-1 and W/m^2 per plate', &
            'method,r_lo_m,r_hi_m,particle_flux_m2_s,energy_flux_W_m2,err_energy_flux_W_m2,'// &
            'nustar_mid,status'
        do b = 1, nb
            lo = r_wall_m*(b - 1)/nb
            hi = r_wall_m*b/nb
            area = pi*(hi**2 - lo**2)
            qc(:, b) = 0
            do j = 1, 3
                r = lo + (hi - lo)*(xg(j) + 1)/2
                sp = test_species(profile(r, lambda_n_m)*density_m3, &
                    profile(r, lambda_t_m)*temperature_ev)
                call wall_slab_solve(sp, wall_logarithm(sp, coulomb_log), half_length_m, speed_edges, order, &
                    ordinates, c, status)
                if (status /= WALL_SLAB_OK) error stop 'edge_wall_losses: continuum solve failed'
                call wall_slab_solve(sp, wall_logarithm(sp, coulomb_log), half_length_m, speed_edges, order, &
                    ordinates_check, c2, status)
                if (status /= WALL_SLAB_OK) error stop 'edge_wall_losses: continuum solve failed'
                w = wg(j)*(hi - lo)/2*2*pi*r/area
                ! per plate: S(r) l <E>
                gam = source_m3_s*profile(r, lambda_n_m)*half_length_m
                qc(1, b) = qc(1, b) + w*gam
                qc(2, b) = qc(2, b) + w*gam*c2%energy*sp%t
                qc(3, b) = qc(3, b) + w*gam*abs(c2%energy - c%energy)*sp%t
            end do
            sp = test_species(profile((lo + hi)/2, lambda_n_m)*density_m3, &
                profile((lo + hi)/2, lambda_t_m)*temperature_ev)
            write (csv, '(a,6(",",g0),",candidate")') 'continuum', lo, hi, qc(1:3, b), &
                2*half_length_m*collop_nuhat(sp, sp, wall_logarithm(sp, coulomb_log))/collop_vth(sp)
        end do
        ! Monte Carlo: birth radius from the cumulative source on a fine grid.
        allocate (rr(0:4000), cdf(0:4000))
        rr = [(r_wall_m*j/4000.0_dp, j=0, 4000)]
        cdf(0) = 0
        do j = 1, 4000
            r = (rr(j) + rr(j - 1))/2
            cdf(j) = cdf(j - 1) + profile(r, lambda_n_m)*2*pi*r*(rr(j) - rr(j - 1))
        end do
        s_tot = source_m3_s*2*half_length_m*cdf(4000)
        cdf = cdf/cdf(4000)
        tally = 0
        mc%markers = markers
        !$omp parallel do schedule(dynamic, 64) private(g, u, j, r, sp, nu_r, t, e, ok, b) &
        !$omp reduction(+:tally)
        do mk = 1, markers
            call wall_mc_marker_rng(seed, mk, g)
            call rng_uniform(g, u)
            j = max(1, min(4000, count(cdf < u)))
            r = rr(j - 1) + (rr(j) - rr(j - 1))*(u - cdf(j - 1))/(cdf(j) - cdf(j - 1))
            sp = test_species(profile(r, lambda_n_m)*density_m3, &
                profile(r, lambda_t_m)*temperature_ev)
            nu_r = 2*half_length_m*collop_nuhat(sp, sp, wall_logarithm(sp, coulomb_log))/collop_vth(sp)
            call wall_mc_trace(nu_r/2, 1.0_dp, dt_factor, g, t, e, ok)
            if (.not. ok) cycle
            b = min(nb, int(r/r_wall_m*nb) + 1)
            ! energy in J; both plates together
            tally(:, b) = tally(:, b) + [e*sp%t, (e*sp%t)**2]
        end do
        !$omp end parallel do
        do b = 1, nb
            lo = r_wall_m*(b - 1)/nb
            hi = r_wall_m*b/nb
            area = pi*(hi**2 - lo**2)
            ! each marker carries s_tot/markers per second, half to each plate
            q = s_tot/markers*tally(1, b)/(2*area)
            q_err = s_tot/markers*sqrt(max(tally(2, b) - tally(1, b)**2/markers, 0.0_dp))/ &
                (2*area)
            write (csv, '(a,6(",",g0),",sampled")') 'monte_carlo', lo, hi, qc(1, b), q, &
                q_err, -1.0_dp
        end do
        call out%write('cylinder_continuum', qc, 'mixed', 'per bin: particle flux density, '// &
            'energy flux density [W/m^2], error', dims='cylinder_column,radial_bin', &
            status='candidate')
    end subroutine cylinder_case

    ! Torus with a poloidal limiter. Per nu* at the last closed surface (the
    ! density scaled to it): Monte Carlo at dt and dt/2, extrapolated per bin,
    ! and per limiter radial bin the limit without drifts and mirror force,
    ! the slab at nu*(r) with half length L(r): particle flux S(r) pi r0 per
    ! face, energy flux times the continuum energy per lost ion.
    subroutine torus_case()
        type(wall_torus_t) :: c
        type(wall_torus_result_t) :: m1, m2
        type(collop_species_t) :: sp
        type(wall_slab_t) :: s1, s2
        real(dp) :: xg(3), wg(3), nus, lsep, g1(4), g2(4), val(4), r, w, gam, lo, hi, lim(3)
        real(dp), allocatable :: rows(:, :)
        integer :: k, nk, b, j, status, nrow
        character(len=*), parameter :: names(4) = [character(len=13) :: 'limiter_minus', &
            'limiter_plus', 'wall', 'core']
        c = torus_config()
        lsep = half_connection(r_lcfs_m)
        nk = max(1, count(nustar > 0))
        allocate (rows(8, nk*(4*radial_bins + 2*poloidal_bins)))
        nrow = 0
        call gauss_legendre(3, xg, wg)
        write (csv, '(a,i0,a,f6.3,a,i0,a,i0,a)') '# monte_carlo: markers ', markers, &
            ', dt_factor ', dt_factor, ' and half, extrapolated; slab_limit: continuum, '// &
            'ordinates ', ordinates, ' (check ', ordinates_check, '), 3 Gauss points per bin'
        write (csv, '(a)') '# units: lo, hi in m on the limiter faces (radius) and in rad '// &
            'on wall and core (poloidal angle); flux density m^-2 s^-1; energy flux W/m^2', &
            'method,nustar_sep,surface,lo,hi,particle_flux_m2_s,err_particle_flux_m2_s,'// &
            'energy_flux_W_m2,err_energy_flux_W_m2,status'
        do k = 1, nk
            if (count(nustar > 0) > 0) then
                ! The logarithm depends on the density that gives nustar
                do j = 1, 20
                    sp = test_species(c%n_sep, temperature_ev)
                    c%n_sep = c%n_sep*nustar(k)/(2*lsep*collop_nuhat(sp, sp, wall_logarithm(sp, coulomb_log))/ &
                        collop_vth(sp))
                end do
            end if
            sp = test_species(c%n_sep, temperature_ev)
            nus = 2*lsep*collop_nuhat(sp, sp, wall_logarithm(sp, coulomb_log))/collop_vth(sp)
            call wall_torus_run(c, markers, dt_factor, seed + 2*k, m1, status)
            if (status /= TORUS_OK .or. m1%stuck > 0) error stop 'edge_wall_losses: torus'
            call wall_torus_run(c, markers, dt_factor/2, seed + 2*k + 1, m2, status)
            if (status /= TORUS_OK .or. m2%stuck > 0) error stop 'edge_wall_losses: torus'
            do b = 1, size(m1%surface)
                if (m1%surface(b) > TORUS_CORE) cycle
                call wall_torus_flux(m1, b, g1(1), g1(2), g1(3), g1(4))
                call wall_torus_flux(m2, b, g2(1), g2(2), g2(3), g2(4))
                val = [2*g2(1) - g1(1), hypot(2*g2(2), g1(2)), 2*g2(3) - g1(3), &
                    hypot(2*g2(4), g1(4))]
                write (csv, '(a,",",g0,",",a,6(",",g0),",sampled")') 'monte_carlo', nus, &
                    trim(names(m1%surface(b))), m1%lo(b), m1%hi(b), val
                nrow = nrow + 1
                rows(:, nrow) = [nus, real(m1%surface(b), dp), m1%lo(b), m1%hi(b), val]
            end do
            do b = 1, radial_bins
                lo = r_lcfs_m + (r_wall_m - r_lcfs_m)*(b - 1)/radial_bins
                hi = r_lcfs_m + (r_wall_m - r_lcfs_m)*b/radial_bins
                lim = 0
                do j = 1, 3
                    r = lo + (hi - lo)*(xg(j) + 1)/2
                    sp = test_species(c%n_sep*wall_torus_profile(c, r, lambda_n_m), &
                        temperature_ev*wall_torus_profile(c, r, lambda_t_m))
                    call wall_slab_solve(sp, wall_logarithm(sp, coulomb_log), half_connection(r), speed_edges, &
                        order, ordinates, s1, status)
                    if (status /= WALL_SLAB_OK) error stop 'edge_wall_losses: continuum solve'
                    call wall_slab_solve(sp, wall_logarithm(sp, coulomb_log), half_connection(r), speed_edges, &
                        order, ordinates_check, s2, status)
                    if (status /= WALL_SLAB_OK) error stop 'edge_wall_losses: continuum solve'
                    ! average over the annulus: weight r dr/int r dr
                    w = wg(j)*(hi - lo)/2*2*r/(hi**2 - lo**2)
                    gam = source_m3_s*wall_torus_profile(c, r, lambda_n_m)*pi*r0_m
                    lim = lim + w*gam*[1.0_dp, s2%energy*sp%t, abs(s2%energy - s1%energy)*sp%t]
                end do
                do j = TORUS_LIMITER_MINUS, TORUS_LIMITER_PLUS
                    write (csv, '(a,",",g0,",",a,6(",",g0),",candidate")') 'slab_limit', nus, &
                        trim(names(j)), lo, hi, lim(1), 0.0_dp, lim(2), lim(3)
                    nrow = nrow + 1
                    rows(:, nrow) = [nus, real(j + 10, dp), lo, hi, lim(1), 0.0_dp, lim(2:3)]
                end do
            end do
        end do
        call out%write('torus', rows(:, 1:nrow), 'mixed', 'nu*_sep, surface (1 limiter -phi, '// &
            '2 limiter +phi, 3 wall, 4 core; +10 slab limit), lo, hi, particle flux density '// &
            '[m^-2 s^-1], error, energy flux density [W/m^2], error', &
            dims='torus_column,torus_row', status='sampled')
    end subroutine torus_case

    ! Collisionless prompt loss without drifts (b0_t large): the fraction of
    ! the ions born in each radial bin still confined after prompt_time_s.
    subroutine torus_prompt_case()
        type(wall_torus_t) :: c
        type(wall_torus_result_t) :: m
        real(dp), allocatable :: rows(:, :)
        real(dp) :: nb, f, f_se
        integer :: j, born, conf, status
        if (prompt_time_s <= 0) error stop 'edge_wall_losses: torus_prompt needs prompt_time_s'
        c = torus_config()
        c%n_sep = 0
        c%t_max = prompt_time_s
        call wall_torus_run(c, markers, dt_factor, seed, m, status)
        if (status /= TORUS_OK .or. m%stuck > 0) error stop 'edge_wall_losses: torus'
        allocate (rows(5, radial_bins))
        write (csv, '(a,i0,a,f6.3)') '# monte_carlo: markers ', markers, ', dt_factor ', dt_factor
        write (csv, '(a)') '# units: radii m; epsilon = r/r0 at the bin centre; fraction 1', &
            'method,r_lo_m,r_hi_m,epsilon_mid,confined_fraction,err_confined_fraction,status'
        born = findloc(m%surface, TORUS_BORN, dim=1) - 1
        conf = findloc(m%surface, TORUS_CONFINED, dim=1) - 1
        do j = 1, radial_bins
            nb = m%s(1, born + j)
            f = m%s(1, conf + j)/nb
            f_se = sqrt(f*(1 - f)/nb)
            rows(:, j) = [m%lo(born + j), m%hi(born + j), &
                (m%lo(born + j) + m%hi(born + j))/(2*r0_m), f, f_se]
            write (csv, '(a,5(",",g0),",sampled")') 'monte_carlo', rows(:, j)
        end do
        call out%write('torus_prompt', rows, 'mixed', 'per radial bin: r_lo [m], r_hi [m], '// &
            'epsilon, confined fraction, standard error', dims='prompt_column,radial_bin', &
            status='sampled')
    end subroutine torus_prompt_case

    function torus_config() result(c)
        type(wall_torus_t) :: c
        c = wall_torus_t(r0=r0_m, qs=safety_factor, b0=b0_t, r_lcfs=r_lcfs_m, &
            r_wall=r_wall_m, mass=mass_kg, charge_number=charge_number, n_sep=density_m3, &
            t_sep=temperature_ev*collop_qe, lambda_n=lambda_n_m, lambda_t=lambda_t_m, &
            coulomb_log=coulomb_log, source=source_m3_s, radial_bins=radial_bins, &
            poloidal_bins=poloidal_bins, r_core=r_core_m)
    end function torus_config

    ! B1 torus background (n_sep = density_m3, q_sep_w_m2, lambda_n_m,
    ! lambda_q_m; T_e = T_i from the two-point model) with its potential,
    ! flow and sheath drop; source S0 n_u(r)/n_sep. Monte Carlo at dt and dt/2,
    ! extrapolated per bin, as in torus_case; energies against the grounded
    ! wall. The Larmor rows give the share of each limiter face hit within
    ! one Larmor radius of the limiter edge.
    subroutine torus_b1_case()
        type(wall_torus_t) :: c
        type(wall_torus_background_t) :: bg
        type(wall_torus_result_t) :: m1, m2
        type(b1_t) :: b
        type(b1_tube_t) :: tube
        real(dp) :: g1(4), g2(4), val(4), f, f_se
        real(dp), allocatable :: rows(:, :)
        integer :: k, status, nrow, face, n1
        character(len=*), parameter :: names(4) = [character(len=13) :: 'limiter_minus', &
            'limiter_plus', 'wall', 'core']
        c = torus_config()
        b = b1_t(geometry=B1_TORUS, b0=b0_t, r0=r0_m, qs=safety_factor, r_wall=r_wall_m, &
            rho_lcfs=r_lcfs_m, n_sep=density_m3, q_sep=q_sep_w_m2, lambda_n=lambda_n_m, &
            lambda_q=lambda_q_m, m_i=mass_kg, lnlambda=coulomb_log)
        if (.not. coulomb_log > 0) then
            call wall_b1_logarithm(b, half_connection(r_lcfs_m), b%lnlambda, status)
            if (status /= B1_OK) error stop 'edge_wall_losses: Coulomb logarithm of B1'
        end if
        call b1_setup(b, status)
        if (status /= B1_OK) error stop 'edge_wall_losses: B1 setup'
        call b1_tube(b, 0.0_dp, half_connection(r_lcfs_m), tube, status)
        if (status /= B1_OK) error stop 'edge_wall_losses: B1 tube'
        call wall_torus_b1_build(c, b, background_nodes(1), background_nodes(2), &
            background_nodes(3), bg, status)
        if (status /= TORUS_OK) error stop 'edge_wall_losses: B1 background'
        call wall_torus_run(c, markers, dt_factor, seed, m1, status, bg)
        if (status /= TORUS_OK .or. m1%stuck > 0) error stop 'edge_wall_losses: torus'
        call wall_torus_run(c, markers, dt_factor/2, seed + 1, m2, status, bg)
        if (status /= TORUS_OK .or. m2%stuck > 0) error stop 'edge_wall_losses: torus'
        write (csv, '(a,3(es12.5,a))') '# B1 at the last closed surface: T_u ', &
            tube%t_u/collop_qe, ' eV, T_t ', tube%t_t/collop_qe, ' eV, sheath drop ', &
            b%phi_sheath, ' T_e'
        write (csv, '(a,3(i0,a),i0,a,f6.3,a)') '# background nodes (r, theta, phi) ', &
            background_nodes(1), ', ', background_nodes(2), ', ', background_nodes(3), &
            '; monte_carlo: markers ', markers, ', dt_factor ', dt_factor, &
            ' and half, extrapolated'
        n1 = findloc(m2%surface, TORUS_LARMOR, dim=1) - 1
        do face = 1, 2
            f = m2%s(1, n1 + face)/sum(m2%s(1, :), mask=m2%surface == face)
            f_se = sqrt(f*(1 - f)/sum(m2%s(1, :), mask=m2%surface == face))
            write (csv, '(a,a,a,f8.5,a,f8.5,a,f8.5)') '# Larmor edge share, ', &
                trim(names(face)), ': particles ', f, ' +- ', f_se, ', energy ', &
                m2%s(2, n1 + face)/sum(m2%s(2, :), mask=m2%surface == face)
        end do
        write (csv, '(a)') '# energies against the grounded wall (kinetic plus Z e Phi); '// &
            'units: lo, hi in m (limiter) and rad (wall, core); m^-2 s^-1; W/m^2', &
            'method,nustar_sep,surface,lo,hi,particle_flux_m2_s,err_particle_flux_m2_s,'// &
            'energy_flux_W_m2,err_energy_flux_W_m2,status'
        allocate (rows(7, size(m1%surface)))
        nrow = 0
        do k = 1, size(m1%surface)
            if (m1%surface(k) > TORUS_CORE) cycle
            call wall_torus_flux(m1, k, g1(1), g1(2), g1(3), g1(4))
            call wall_torus_flux(m2, k, g2(1), g2(2), g2(3), g2(4))
            val = [2*g2(1) - g1(1), hypot(2*g2(2), g1(2)), 2*g2(3) - g1(3), &
                hypot(2*g2(4), g1(4))]
            write (csv, '(a,",",g0,",",a,6(",",g0),",sampled")') 'monte_carlo', -1.0_dp, &
                trim(names(m1%surface(k))), m1%lo(k), m1%hi(k), val
            nrow = nrow + 1
            rows(:, nrow) = [real(m1%surface(k), dp), m1%lo(k), m1%hi(k), val]
        end do
        call out%write('torus_b1', rows(:, 1:nrow), 'mixed', 'surface (1 limiter -phi, '// &
            '2 limiter +phi, 3 wall, 4 core), lo, hi, particle flux density [m^-2 s^-1], '// &
            'error, energy flux density [W/m^2], error', dims='torus_column,torus_row', &
            status='sampled')
    end subroutine torus_b1_case

    ! Half length of a field line between the limiter faces at radius r
    ! without toroidicity: pi r0 sqrt(1 + (r/(q r0))^2) (docs/edge-background.md).
    pure real(dp) function half_connection(r)
        real(dp), intent(in) :: r
        half_connection = pi*r0_m*sqrt(1 + (r/(safety_factor*r0_m))**2)
    end function half_connection

    pure real(dp) function profile(r, decay)
        real(dp), intent(in) :: r, decay
        profile = exp(-max(r - r_lcfs_m, 0.0_dp)/decay)
    end function profile
end program edge_wall_losses_main
