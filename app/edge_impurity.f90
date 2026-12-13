program edge_impurity_main
    ! Trace impurities on a prescribed slab background file (docs/edge-impurities.md):
    ! the background ions sputter the targets, the impurity atoms and ions are
    ! followed through the background to the walls and open boundaries, and
    ! output/edge_impurity.nc receives densities, flux, mean velocity and
    ! parallel temperature by charge state, the wall loads, erosion and
    ! deposition per element, the ledger, standard errors, the effect of the
    ! stated data uncertainty and what is needed to repeat the run.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_edge_atomic_data, only: atomic_data_t, atomic_provenance_text, ATOMIC_OK
    use milca_edge_atomic_fits, only: bohdansky, yamamura_tawara, reflection_kra20
    use milca_edge_atomic_data, only: ATOMIC_REFLECTION_N, ATOMIC_REFLECTION_E, ATOMIC_RATE
    use milca_edge_atomic_readers, only: atomic_read_adf11, atomic_read_milca
    use milca_edge_impurity_surface, only: WALL_DATA_NONE, WALL_DATA_CONSTANT, WALL_DATA_SET
    use milca_edge_impurity_mc
    use milca_edge_impurity_file, only: imp_file_t, imp_file_read
    use milca_mhd_perturbation_n, only: sha256_file
    use milca_result_io, only: run_t, result_file_t
    implicit none
    integer, parameter :: zmax = 92
    type(run_t) :: run
    type(result_file_t) :: out
    type(imp_file_t) :: f
    type(imp_config_t) :: cfg
    type(imp_source_t), allocatable :: src(:)
    type(imp_result_t) :: r
    type(imp_data_effect_t) :: eff
    character(len=:), allocatable :: message
    character(len=64) :: sha
    character(len=512) :: background_file = ''
    ! rates = 'data': ADF11 iso-nuclear files (rate_format 'adf11') or one
    ! MILCA table per charge state (rate_format 'milca')
    character(len=512) :: ionisation_file = '', recombination_file = ''
    character(len=512) :: ionisation_files(0:zmax) = '', recombination_files(0:zmax) = ''
    character(len=8) :: rate_format = 'adf11'
    character(len=8) :: impurity = 'C', background_ion = 'D', wall_material = 'C'
    character(len=24) :: yield_fit = 'three_parameter', reflection = 'none', &
        force_model = 'fluid', impact_energy = 'mean', rates = 'constant', targets = 'both', &
        prompt_return = 'off'
    real(dp) :: z_nuclear = 6, m_z = 12.011_dp, z_background = 1, m_i = 2.014_dp, &
        m_wall = 12.011_dp, z_wall = 6, e_bind = 7.4_dp, lnlambda = 15, r_n = 0, r_e = 0, &
        d_perp = 1, v_pinch = 0, atomic_density = 1.13e29_dp, t_max = 1, dt_factor = 0.05_dp, &
        leak_plane = -1, rate_t_ref = 1, ds_max = 0, path_bins = 0.5_dp
    real(dp) :: ionisation(0:zmax) = 0, recombination(0:zmax) = 0, &
        ionisation_exponent(0:zmax) = 0, recombination_exponent(0:zmax) = 0
    real(dp) :: impact_energy_edges(64) = -1
    integer :: markers = 20000, nbins = 40, batches = 32, impact_cos_bins = 10, zn, n, &
        unit, ios, status
    integer(int64) :: seed = 1
    logical :: data_effect = .false.
    character(len=256) :: iomsg
    namelist /edge_impurity/ background_file, impurity, z_nuclear, m_z, background_ion, &
        z_background, m_i, wall_material, z_wall, m_wall, e_bind, atomic_density, yield_fit, &
        reflection, r_n, r_e, force_model, lnlambda, impact_energy, rates, ionisation, &
        recombination, ionisation_exponent, recombination_exponent, rate_t_ref, d_perp, &
        v_pinch, targets, markers, seed, t_max, dt_factor, ds_max, path_bins, nbins, batches, leak_plane, &
        impact_energy_edges, impact_cos_bins, data_effect, rate_format, ionisation_file, &
        recombination_file, ionisation_files, recombination_files, prompt_return

    call run%start('edge_impurity')
    ios = 0; iomsg = ''
    call run%open_config(unit)
    if (run%has_config()) read (unit, nml=edge_impurity, iostat=ios, iomsg=iomsg)
    call run%close_config(unit, 'edge_impurity', ios, iomsg)
    if (run%argument_count() /= 0) error stop 'usage: edge_impurity [--config FILE]'
    zn = nint(z_nuclear)
    if (zn < 1 .or. zn > zmax .or. abs(zn - z_nuclear) > 0) error stop &
        'edge_impurity: z_nuclear is an integer in 1..92'
    if (len_trim(background_file) == 0) error stop 'edge_impurity: background_file is required'
    call run%open_resolved(unit)
    write (unit, nml=edge_impurity)
    call run%close_resolved(unit)

    call imp_file_read(trim(background_file), f, status, message)
    if (status /= 0) error stop 'edge_impurity: '//message
    call sha256_file(trim(background_file), sha, status)
    if (status /= 0) error stop 'edge_impurity: cannot hash the background file'
    call configure()
    call imp_run(cfg, f%background, src, markers, r)
    ! bad input returns before any tally exists: no result to write
    if (r%status == IMP_BAD_INPUT) error stop 'edge_impurity: input rejected by the impurity engine &
        &(bounds of the rate arrays, sources, bins, step and path limits)'
    if (r%status /= IMP_OK) print '(a,i0)', 'edge_impurity: run status ', r%status
    ! a self-sputtering cascade without steady state returns no result
    ! (Stangeby 2000, p. 117): the output then holds the run record only
    if (r%status == IMP_NO_STEADY_STATE) then
        call write_result()
        print '(a)', 'edge_impurity: no steady state (self-sputtering multiplication >= 1), '// &
            'no result written'
        stop
    end if
    if (data_effect) call imp_data_effect(cfg, f%background, src, markers, eff)
    call write_result()
    print '(a,es11.3,a,es11.3,a,es11.3)', 'edge_impurity: launched ', r%launched, &
        ' s^-1 m^-1, deposited ', r%deposited, ', leaked ', sum(r%leaked)

contains

    subroutine configure()
        integer :: s1, i, j
        real(dp) :: dx
        cfg%z_nuclear = z_nuclear; cfg%m_z = m_z; cfg%m_i = m_i; cfg%lnlambda = lnlambda
        select case (trim(force_model))
        case ('fluid'); cfg%force_model = FORCE_FLUID
        case ('kinetic'); cfg%force_model = FORCE_KINETIC
        case default; error stop 'edge_impurity: force_model is fluid or kinetic'
        end select
        select case (trim(impact_energy))
        case ('mean'); cfg%impact_energy = IMPACT_MEAN
        case ('flux_maxwell'); cfg%impact_energy = IMPACT_FLUX_MAXWELL
        case default; error stop 'edge_impurity: impact_energy is mean or flux_maxwell'
        end select
        ! B1 slab: open boundary at x_low, side wall at x_high
        cfg%cross_field = .true.
        cfg%x_low = f%x_low; cfg%x_high = f%x_high
        cfg%x_low_side = SIDE_OPEN; cfg%x_high_side = SIDE_WALL
        cfg%d_perp = d_perp; cfg%v_pinch = v_pinch
        cfg%sheath_drop = f%sheath_drop
        ! prompt return of ions born near a wall, in the field of the file
        select case (trim(prompt_return))
        case ('off'); cfg%prompt = PROMPT_OFF
        case ('field_free'); cfg%prompt = PROMPT_FIELD_FREE
        case ('presheath'); cfg%prompt = PROMPT_PRESHEATH
        case default; error stop 'edge_impurity: prompt_return is off, field_free or presheath'
        end select
        cfg%b_field = f%b_field
        cfg%nbins = nbins; cfg%batches = batches; cfg%t_max = t_max; cfg%dt_factor = dt_factor
        ! path per ion step at most ds_max (m) and at most path_bins times the
        ! bin width along the field line; 0 switches a limit off, negative
        ! values are rejected. Where the mean free path spans many bins the
        ! path limit, not the step factor, sets the accuracy of the profile.
        if (path_bins < 0) error stop 'edge_impurity: path_bins is >= 0'
        if (ds_max /= 0) cfg%ds_max = ds_max
        if (path_bins > 0 .and. nbins > 0) &
            cfg%ds_max = min(cfg%ds_max, path_bins*f%background%length/nbins)
        cfg%seed = seed; cfg%zeta_ref = leak_plane; cfg%impact_cos_bins = impact_cos_bins
        n = count(impact_energy_edges >= 0)
        if (n > 0) cfg%impact_energy_edges = impact_energy_edges(:n)
        select case (trim(rates))
        case ('frozen')
            cfg%rates%kind = RATES_FROZEN
        case ('constant')
            cfg%rates%kind = RATES_CONSTANT
            ! indexed by the charge state from 0, as the engine expects
            allocate (cfg%rates%ionisation(0:zn), cfg%rates%recombination(0:zn), &
                cfg%rates%ionisation_exponent(0:zn), cfg%rates%recombination_exponent(0:zn))
            cfg%rates%ionisation(0:zn) = ionisation(0:zn)
            cfg%rates%recombination(0:zn) = recombination(0:zn)
            cfg%rates%ionisation_exponent(0:zn) = ionisation_exponent(0:zn)
            cfg%rates%recombination_exponent(0:zn) = recombination_exponent(0:zn)
            cfg%rates%t_ref = rate_t_ref
        case ('data')
            call rate_datasets()
        case default
            error stop 'edge_impurity: rates is frozen, constant or data'
        end select
        ! wall: impurity on the wall material, the same at targets and side wall
        cfg%target_wall%m_impurity = m_z; cfg%target_wall%m_wall = m_wall
        cfg%target_wall%e_bind = e_bind
        cfg%target_wall%self = trim(impurity) == trim(wall_material)
        select case (trim(reflection))
        case ('none')
            cfg%target_wall%reflection = WALL_DATA_NONE
        case ('constant')
            cfg%target_wall%reflection = WALL_DATA_CONSTANT
            cfg%target_wall%r_n = r_n; cfg%target_wall%r_e = r_e
        case ('fit')
            cfg%target_wall%reflection = WALL_DATA_SET
            call reflection_kra20(cfg%target_wall%r_n_data, ATOMIC_REFLECTION_N, trim(impurity), &
                z_nuclear, m_z, trim(wall_material), z_wall, m_wall, s1)
            if (s1 /= ATOMIC_OK) error stop 'edge_impurity: no reflection fit for this pair'
            call reflection_kra20(cfg%target_wall%r_e_data, ATOMIC_REFLECTION_E, trim(impurity), &
                z_nuclear, m_z, trim(wall_material), z_wall, m_wall, s1)
        case default
            error stop 'edge_impurity: reflection is none, constant or fit'
        end select
        cfg%target_wall%yield = WALL_DATA_SET
        call yield(cfg%target_wall%y_data, impurity, z_nuclear, m_z)
        cfg%side_wall = cfg%target_wall
        ! wall elements: the target strips, which must tile [x_low, x_high]
        n = count(f%strip_end == 1)
        cfg%nx_bins = n
        dx = (f%x_high - f%x_low)/n
        do i = 1, size(f%strip_end)
            j = nint((f%strip_x0(i) - f%x_low)/dx)
            if (abs(f%strip_x0(i) - (f%x_low + j*dx)) > 1e-9_dp*dx .or. &
                abs(f%strip_x1(i) - f%strip_x0(i) - dx) > 1e-9_dp*dx) &
                error stop 'edge_impurity: target strips of unequal width'
        end do
        ! sources: sputtering of each strip of the chosen targets by the
        ! background ions
        allocate (src(0))
        do i = 1, size(f%strip_end)
            select case (trim(targets))
            case ('both')
            case ('low'); if (f%strip_end(i) /= 1) cycle
            case ('high'); if (f%strip_end(i) /= 2) cycle
            case default; error stop 'edge_impurity: targets is low, high or both'
            end select
            src = [src, imp_source_t()]
            associate (p => src(size(src)))
                p%kind = SOURCE_TARGET_SPUTTER
                p%wall = merge(WALL_LOW, WALL_HIGH, f%strip_end(i) == 1)
                p%x = f%strip_x0(i); p%x_width = f%strip_x1(i) - f%strip_x0(i)
                p%flux = f%strip_flux(i); p%m_projectile = m_i
                call yield(p%yield, background_ion, z_background, m_i)
            end associate
        end do
    end subroutine configure

    ! Effective rate coefficients S_Z (Z = 0..Z_N-1) and alpha_Z (Z = 1..Z_N)
    ! through the atomic-data interface. In ADF11 files both the scd and the
    ! acd blocks are labelled by the charge Z1 of the more highly charged
    ! ion: block Z1 = Z + 1 of scd ionises charge Z, block Z1 = Z of acd
    ! recombines charge Z.
    subroutine rate_datasets()
        integer :: z, s1
        cfg%rates%kind = RATES_DATA
        allocate (cfg%rates%ionisation_data(0:zn), cfg%rates%recombination_data(0:zn))
        do z = 0, zn
            if (z < zn) then
                select case (trim(rate_format))
                case ('adf11')
                    call atomic_read_adf11(trim(ionisation_file), z + 1, &
                        cfg%rates%ionisation_data(z), s1)
                case ('milca')
                    call atomic_read_milca(trim(ionisation_files(z)), cfg%rates%ionisation_data(z), s1)
                case default
                    error stop 'edge_impurity: rate_format is adf11 or milca'
                end select
                call require_rate(s1, cfg%rates%ionisation_data(z), 'ionisation', z)
                if (trim(rate_format) == 'adf11') then
                    call stamp_hash(cfg%rates%ionisation_data(z), ionisation_file)
                else
                    call stamp_hash(cfg%rates%ionisation_data(z), ionisation_files(z))
                end if
            end if
            if (z > 0) then
                if (trim(rate_format) == 'adf11') then
                    call atomic_read_adf11(trim(recombination_file), z, &
                        cfg%rates%recombination_data(z), s1)
                else
                    call atomic_read_milca(trim(recombination_files(z)), &
                        cfg%rates%recombination_data(z), s1)
                end if
                call require_rate(s1, cfg%rates%recombination_data(z), 'recombination', z)
                if (trim(rate_format) == 'adf11') then
                    call stamp_hash(cfg%rates%recombination_data(z), recombination_file)
                else
                    call stamp_hash(cfg%rates%recombination_data(z), recombination_files(z))
                end if
            end if
        end do
    end subroutine

    subroutine require_rate(s1, d, what, z)
        integer, intent(in) :: s1, z
        type(atomic_data_t), intent(in) :: d
        character(*), intent(in) :: what
        character(len=16) :: text, code
        write (text, '(i0)') z
        write (code, '(i0)') s1
        if (s1 /= ATOMIC_OK) error stop 'edge_impurity: cannot read the '//what// &
            ' rate coefficient of charge '//trim(text)//' (data status '//trim(code)//')'
        if (d%quantity /= ATOMIC_RATE) error stop 'edge_impurity: the '//what// &
            ' dataset of charge '//trim(text)//' is not a rate coefficient'
    end subroutine

    ! A dataset that states neither version nor hash (an ADF11 file without
    ! a provenance manifest) is identified by the SHA-256 of the file read.
    subroutine stamp_hash(d, path)
        type(atomic_data_t), intent(inout) :: d
        character(*), intent(in) :: path
        character(len=64) :: h
        integer :: s1
        if (len_trim(d%provenance%version) > 0 .or. len_trim(d%provenance%sha256) > 0) return
        call sha256_file(trim(path), h, s1)
        if (s1 /= 0) error stop 'edge_impurity: cannot hash the rate file '//trim(path)
        d%provenance%sha256 = h
    end subroutine

    ! Sputtering yield of a projectile on the wall material.
    subroutine yield(d, projectile, z1, m1)
        type(atomic_data_t), intent(out) :: d
        character(*), intent(in) :: projectile
        real(dp), intent(in) :: z1, m1
        integer :: s1
        select case (trim(yield_fit))
        case ('three_parameter')
            call bohdansky(d, trim(projectile), trim(wall_material), s1)
        case ('yamamura_tawara')
            call yamamura_tawara(d, trim(projectile), z1, m1, trim(wall_material), m_wall, s1)
        case default
            error stop 'edge_impurity: yield_fit is three_parameter or yamamura_tawara'
        end select
        if (s1 /= ATOMIC_OK) error stop 'edge_impurity: no yield fit for '//trim(projectile)// &
            ' -> '//trim(wall_material)
    end subroutine

    subroutine write_result()
        character(len=*), parameter :: groups = 'target_low,target_high,side_x_low,side_x_high', &
            leaks = 'end_low,end_high,side_x_low,side_x_high,volume'
        character(len=32) :: text
        integer :: z
        call out%create(run)
        call out%attribute('background_file', trim(background_file))
        call out%attribute('background_sha256', sha)
        call out%attribute('background_schema', 'milca-edge-background-v1')
        call out%attribute('background_geometry', 'slab')
        call out%attribute('wall_groups', groups)
        call out%attribute('leak_boundaries', leaks)
        call out%attribute('force_model', trim(force_model)//': '//trim(force_text()))
        call out%attribute('impact_energy_model', trim(impact_text()))
        call out%attribute('prompt_return', trim(prompt_text()))
        call out%attribute('reflected_energy', 'all reflected atoms leave with E R_E/R_N '// &
            '(Krasheninnikov et al. 2020, Eq. 3.1), cosine direction')
        call out%attribute('sputtered_energy', 'Thompson E/(E + E_B)^3 up to E_max '// &
            '(Stangeby 2000, Eqs. 3.12-3.13), cosine direction')
        if (trim(rates) == 'data') then
            call out%attribute('rates', 'data: effective rate coefficients K(T_e, n_e) from the '// &
                'datasets data_rate_*; queries outside a dataset range give no transition and '// &
                'are counted per rate in rate_queries_out_of_range')
            do z = 0, zn
                write (text, '(i0)') z
                if (z < zn) call out%attribute('data_rate_ionisation_'//trim(text), &
                    atomic_provenance_text(cfg%rates%ionisation_data(z)))
                if (z > 0) call out%attribute('data_rate_recombination_'//trim(text), &
                    atomic_provenance_text(cfg%rates%recombination_data(z)))
            end do
        else
            call out%attribute('rates', trim(rates)//' rate coefficients from the configuration')
        end if
        call out%attribute('data_yield_background_ions', atomic_provenance_text(src(1)%yield))
        call out%attribute('data_yield_impurity', atomic_provenance_text(cfg%target_wall%y_data))
        if (cfg%target_wall%reflection == WALL_DATA_SET) then
            call out%attribute('data_reflection_n', atomic_provenance_text(cfg%target_wall%r_n_data))
            call out%attribute('data_reflection_e', atomic_provenance_text(cfg%target_wall%r_e_data))
        else
            call out%attribute('data_reflection', trim(reflection)//' (configuration)')
        end if
        write (text, '(i0)') seed
        call out%attribute('seed', trim(text))
        call out%attribute('ion_step', trim(step_text()))
        write (text, '(i0)') r%status
        call out%attribute('run_status', trim(text))
        call out%attribute('statistics', 'standard errors from independent batches; '// &
            'repeating the run with this record gives identical results')
        if (r%status == IMP_NO_STEADY_STATE) then
            call out%attribute('result', 'none: the self-sputtering multiplication reaches or '// &
                'exceeds one, no steady state exists')
            call out%close()
            return
        end if
        call out%write('lnlambda', lnlambda, '1', 'Coulomb logarithm of every collision time')
        call out%write('markers', real(r%markers, dp), '1', 'markers followed')
        call out%write('source_rate', r%rate, 's^-1 m^-1', 'impurity atoms launched by the sources')
        call out%write('queries_out_of_range', real(r%out_of_range, dp), '1', &
            'data queries outside the stated range, rates and surface data')
        call out%write('rate_queries_out_of_range', real(r%rate_out_of_range, dp), '1', &
            'rate queries outside the dataset range by charge state, ionisation (1) and '// &
            'recombination (2)', dims='charge,rate_process')
        call out%write('surface_queries_out_of_range', real(r%surface_out_of_range, dp), '1', &
            'yield and reflection queries outside the dataset range')
        call out%write('zeta', r%zeta, 'm', 'bin centre along b from the low target', dims='zeta')
        call out%write('x', r%x, 'm', 'bin centre across B', dims='x')
        call moment('density', r%density, r%density_se, 'm^-3', 'impurity density by charge state')
        call moment('flux', r%flux, r%flux_se, 'm^-2 s^-1', 'flux density along b by charge state')
        call moment('velocity', r%velocity, r%velocity_se, 'm/s', 'mean velocity along b')
        call moment('temperature', r%temperature, r%temperature_se, 'eV', &
            'parallel temperature m_z var(v_b)')
        call element('impacts', r%impacts, 'm^-2 s^-1', 'impurity impacts')
        call element('deposition', r%deposition, 'm^-2 s^-1', 'deposited impurities')
        call element('deposition_se', r%deposition_se, 'm^-2 s^-1', 'standard error')
        call element('deposition_prompt', r%deposition_prompt, 'm^-2 s^-1', &
            'deposited impurities that returned within their first gyration')
        call element('deposition_prompt_se', r%deposition_prompt_se, 'm^-2 s^-1', 'standard error')
        call element('gross_erosion_background', r%gross_background, 'm^-2 s^-1', &
            'atoms sputtered by background ions')
        call element('gross_erosion_impurity', r%gross_impurity, 'm^-2 s^-1', &
            'atoms sputtered by impurities')
        call element('gross_erosion_impurity_se', r%gross_impurity_se, 'm^-2 s^-1', 'standard error')
        call element('net_erosion', r%net_erosion, 'm^-2 s^-1', 'gross erosion - deposition')
        call element('recession_rate', r%net_erosion/atomic_density, 'm/s', &
            'surface recession for the atomic density of the wall')
        call element('energy_flux', r%energy_flux, 'W/m^2', 'energy carried to the wall by impurities')
        call out%write('impact_cos', r%impact_cos_dist, 'm^-2 s^-1', &
            'impacts by uniform bins of cos theta on [0, 1]', dims='cos_bin,x,wall_group')
        call out%write('impact_cos_se', r%impact_cos_dist_se, 'm^-2 s^-1', 'standard error', &
            dims='cos_bin,x,wall_group')
        if (allocated(cfg%impact_energy_edges)) then
            call out%write('impact_energy_edges', cfg%impact_energy_edges, 'eV', 'bin edges', &
                dims='energy_edge')
            call out%write('impact_energy', r%impact_energy_dist, 'm^-2 s^-1', &
                'impacts by energy bin', dims='energy_bin,x,wall_group')
            call out%write('impact_energy_se', r%impact_energy_dist_se, 'm^-2 s^-1', &
                'standard error', dims='energy_bin,x,wall_group')
        end if
        call out%write('launched', r%launched, 's^-1 m^-1', 'launched by the sources')
        call out%write('sputtered', r%sputtered, 's^-1 m^-1', 'released by impurity sputtering')
        call out%write('roulette', r%roulette, 's^-1 m^-1', 'weight balance of Russian roulette')
        call out%write('deposited', r%deposited, 's^-1 m^-1', 'deposited')
        call out%write('deposited_prompt', r%deposited_prompt, 's^-1 m^-1', 'deposited promptly')
        call out%write('prompt_rho_ratio', r%prompt_rho_ratio, '1', 'largest Larmor radius at '// &
            'ionisation over the distance to an absorbing wall other than the nearest one')
        call out%write('leaked', r%leaked, 's^-1 m^-1', 'leaked through open boundaries', &
            dims='leak_boundary')
        call out%write('in_flight', r%in_flight, 's^-1 m^-1', 'in flight at t_max')
        call out%write('reflections', r%reflections, 's^-1 m^-1', 'reflection events')
        call out%write('recombined', r%recombined, 's^-1 m^-1', 'recombination events to atoms')
        call out%write('ledger_residual', r%launched + r%sputtered + r%roulette - r%deposited &
            - sum(r%leaked) - r%in_flight, 's^-1 m^-1', &
            'launched + sputtered + roulette - deposited - leaked - in flight')
        if (leak_plane >= 0) then
            call out%write('leak_flux', r%leak, 's^-1 m^-1', 'one-way flux through the plane')
            call out%write('leak_flux_se', r%leak_se, 's^-1 m^-1', 'standard error')
        end if
        if (data_effect) then
            call out%write('yield_uncertainty_factor', eff%yield_factor, '1', &
                'largest stated factor of the sputtering yields')
            call out%write('reflection_uncertainty_factor', eff%reflection_factor, '1', &
                'largest stated factor of R_N and R_E')
            call effect('yield_low', eff%yield_low)
            call effect('yield_high', eff%yield_high)
            call effect('reflection_low', eff%reflection_low)
            call effect('reflection_high', eff%reflection_high)
        end if
        call out%close()
    end subroutine write_result

    subroutine moment(name, v, se, units, long)
        character(*), intent(in) :: name, units, long
        real(dp), intent(in) :: v(:, :, :), se(:, :, :)
        call out%write(name, v, units, long//', charge 0..Z_N', dims='zeta,x,charge')
        call out%write(name//'_se', se, units, 'standard error', dims='zeta,x,charge')
    end subroutine

    subroutine element(name, v, units, long)
        character(*), intent(in) :: name, units, long
        real(dp), intent(in) :: v(:, :)
        call out%write(name, v, units, long//' per wall element', dims='x,wall_group')
    end subroutine

    ! Gross erosion and leakage of a run with scaled data, and its status.
    subroutine effect(name, e)
        character(*), intent(in) :: name
        type(imp_result_t), intent(in) :: e
        character(len=16) :: text
        write (text, '(i0)') e%status
        call out%attribute('run_status_'//name, trim(text))
        ! a self-sputtering cascade without steady state returns no result
        if (e%status == IMP_NO_STEADY_STATE) return
        call out%write('gross_erosion_impurity_'//name, e%gross_impurity, 'm^-2 s^-1', &
            'gross erosion by impurities, data scaled ('//name//')', dims='x,wall_group')
        call out%write('gross_erosion_background_'//name, e%gross_background, 'm^-2 s^-1', &
            'gross erosion by background ions, data scaled ('//name//')', dims='x,wall_group')
        call out%write('leaked_'//name, e%leaked, 's^-1 m^-1', 'leaked, data scaled ('//name//')', &
            dims='leak_boundary')
    end subroutine

    function force_text() result(t)
        character(len=:), allocatable :: t
        if (cfg%force_model == FORCE_FLUID) then
            t = 'Stangeby (2000), Eq. 6.21 without the pressure term; alpha_e = 0.71 Z^2 (Eq. 6.27), '// &
                'beta_i of Eq. 6.28, tau_s of Eq. 6.35; velocity diffusion kT_i/(m_z tau_s)'
        else
            t = 'Homma and Hatayama (2012), Eqs. 5-6, friction and thermal force from the '// &
                'Rosenbluth potentials with the 13-moment heat-flux correction; Landau diffusion '// &
                'of the Maxwellian background; electron thermal force 0.71 Z^2 and Z e E added'
        end if
    end function

    function prompt_text() result(t)
        character(len=:), allocatable :: t
        select case (cfg%prompt)
        case (PROMPT_OFF)
            t = 'off: ions born near a wall are not followed on their gyro-orbit'
        case (PROMPT_FIELD_FREE)
            t = 'field_free: first gyration of ions born from atoms in the uniform B of the '// &
                'file, no near-wall field; impact with Z e|dphi_sheath|'
        case default
            t = 'presheath: first gyration in B and the magnetic pre-sheath field, drop '// &
                'T_e ln(cos psi) linear over c_s/omega_ci, c_s = ((kT_e + kT_i)/m_i)^(1/2) at '// &
                'the target, rest of the floating drop in a Debye layer of zero width '// &
                '(Stangeby 2000, Eqs. 2.106-2.111)'
        end select
        if (cfg%prompt /= PROMPT_OFF) t = t//'; prompt means that the orbit reaches the wall '// &
            'within the first gyration (2 pi/omega_c) after ionisation of the atom, including '// &
            'ions streaming along B into a target within that time; only the nearest absorbing '// &
            'wall is tested (prompt_rho_ratio); ions that do not return continue from their '// &
            'guiding centre with their parallel velocity'
    end function

    function impact_text() result(t)
        character(len=:), allocatable :: t
        if (cfg%impact_energy == IMPACT_MEAN) then
            t = 'mean: E_0 = 2 kT_i + e|dphi_sheath| (Stangeby 2000, p. 97), normal incidence'
        else
            t = 'flux_maxwell: one-way Maxwellian at T_i shifted by e|dphi_sheath| '// &
                '(Stangeby 2000, pp. 97, 118), normal incidence'
        end if
    end function

    function step_text() result(t)
        character(len=:), allocatable :: t
        character(len=32) :: a, b
        write (a, '(es12.5)') cfg%dt_factor
        if (cfg%ds_max < huge(1.0_dp)) then
            write (b, '(es12.5)') cfg%ds_max
            t = trim(adjustl(a))//' tau_s, path at most '//trim(adjustl(b))//' m per step'
        else
            t = trim(adjustl(a))//' tau_s, no path limit'
        end if
    end function step_text

end program edge_impurity_main
