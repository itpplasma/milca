!> Monte Carlo trace-impurity transport on a prescribed background
!> (docs/edge-impurities.md).
!>
!> Markers are impurity atoms (charge 0) or ions (charge Z) on one open
!> field line, coordinate zeta along b in [0, l], optionally with a
!> cross-field coordinate x (2D slab, side walls parallel to B, targets
!> inclined at psi to the field). Ions move along b under one of two
!> collision models:
!> - fluid force model: the mean force of Stangeby (2000), Eq. 6.21 without
!>   the pressure-gradient term, F = m_z (v_i - v)/tau_s + Z e E + alpha_e
!>   d(kT_e)/ds + beta_i d(kT_i)/ds, with velocity diffusion T_i/(m_z
!>   tau_s), so the stationary velocity distribution in a uniform stagnant
!>   background is the Maxwellian at T_i. With coefficients frozen over a
!>   step the pair (zeta, v) is advanced by its exact Gaussian law;
!> - kinetic model: friction and thermal force of Homma and Hatayama (2012),
!>   Eqs. 5-6, on the three-dimensional test velocity, with the Landau
!>   diffusion tensor of the Maxwellian background (Euler-Maruyama), plus
!>   Z e E and the electron thermal force.
!> Ions diffuse across the field with D(x) = D_0 + D_1 (x - x_ref) and a
!> pinch v_p in Fick form: dx = (v_p + D') dt + sqrt(2 D dt) N. Charge
!> states change at the rates n_e S_Z and n_e alpha_Z without change of
!> velocity; atoms fly straight until ionised. A wall impact returns R_N,
!> R_E and the yield of sputtering by the impurity; reflected particles
!> leave as atoms, sputtered atoms are launched as children of weight w Y.
!> Optionally an ion just born from an atom near a wall is followed on its
!> first gyration in B, with or without the magnetic pre-sheath field of
!> the target (Stangeby 2000, Eqs. 2.106-2.111), and deposited promptly if
!> that orbit reaches the wall.
!>
!> Tallies are per second for the source rates of the run: densities by
!> charge state (time spent per bin), one-way flux through zeta_ref, wall
!> impacts, deposition and gross erosion per wall element, ensemble moments
!> at snapshot times, the generation weights of self-sputtering and the
!> ledger launched + sputtered + roulette = deposited + leaked + in flight,
!> which closes to rounding. Standard errors come from independent batches.
module milca_edge_impurity_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_split, rng_uniform, rng_normal
    use fortnum_status, only: fortnum_status_t
    use milca_species, only: elementary_charge_si
    use milca_edge_atomic_data, only: atomic_data_t, atomic_eval, ATOMIC_OK
    use milca_edge_impurity_leaves, only: impurity_force_coefficients, impurity_collision_times, &
        impurity_ou_step, impurity_ou_step_series, impurity_landau_coefficients, &
        impurity_landau_coefficients_series, impurity_kinetic_force, &
        impurity_kinetic_force_series, impact_energy, presheath_layer, impurity_fluid_force, &
        impurity_kinetic_force_vector, impurity_landau_rate, impurity_impact_energy, &
        impurity_power_rate, exponential_depth, polar_direction, impurity_speed, &
        impurity_thermal_speed, impurity_ou_noise, impurity_ou_conditional, &
        impurity_ou_conditional_series, impurity_landau_kick, impurity_kinetic_temperature, &
        flux_parallel_speed
    use milca_edge_impurity_background, only: imp_background_t, imp_state_t, imp_background_eval, &
        amu_si, epsilon0_si
    use milca_edge_impurity_surface, only: imp_wall_t, wall_response, sample_thompson, &
        sample_cosine, emission_energy_max, prompt_return, prompt_orbit, flux_maxwell_yield, &
        sample_flux_maxwell_tail, WALL_DATA_SET
    implicit none
    private
    public :: imp_rates_t, imp_source_t, imp_config_t, imp_result_t, imp_run, imp_rate_eval, &
        imp_prompt_fraction, imp_data_effect_t, imp_data_effect, marker_rng
    real(dp), parameter :: qe = elementary_charge_si, pi = 4*atan(1.0_dp)
    ! optical depths below this count as used up (rounding of the event step)
    real(dp), parameter :: depth_rounding = 1e-12_dp

    integer, parameter, public :: FORCE_FLUID = 1, FORCE_KINETIC = 2
    integer, parameter, public :: END_TARGET = 1, END_REFLECT = 2, END_OPEN = 3
    integer, parameter, public :: SIDE_REFLECT = 1, SIDE_OPEN = 2, SIDE_WALL = 3
    integer, parameter, public :: SOURCE_ION = 1, SOURCE_NEUTRAL = 2, SOURCE_TARGET_SPUTTER = 3
    integer, parameter, public :: ENERGY_MONO = 1, ENERGY_MAXWELL = 2, ENERGY_THOMPSON = 3, &
        ENERGY_VELOCITY = 4, ENERGY_FLUX_MAXWELL = 5
    integer, parameter, public :: DIRECTION_NORMAL = 1, DIRECTION_COSINE = 2, &
        DIRECTION_ISOTROPIC = 3
    integer, parameter, public :: RATES_FROZEN = 0, RATES_CONSTANT = 1, RATES_DATA = 2
    ! impact energy of background ions: the mean 2 kT_i + e|dphi|, or the
    ! flux-weighted Maxwellian at T_i shifted by e|dphi|
    integer, parameter, public :: IMPACT_MEAN = 1, IMPACT_FLUX_MAXWELL = 2
    ! prompt return of ions born near a wall: not followed, gyro-orbit
    ! without a near-wall field, or with the magnetic pre-sheath layer
    integer, parameter, public :: PROMPT_OFF = 0, PROMPT_FIELD_FREE = 1, PROMPT_PRESHEATH = 2
    integer, parameter, public :: IMP_OK = 0, IMP_BAD_INPUT = 1, IMP_DATA_RANGE = 2, &
        IMP_NO_STEADY_STATE = 3
    ! ledger slots of leakage: low end, high end, low x side, high x side,
    ! prescribed volume loss
    integer, parameter, public :: LEAK_LOW = 1, LEAK_HIGH = 2, LEAK_X_LOW = 3, LEAK_X_HIGH = 4, &
        LEAK_VOLUME = 5
    ! wall element groups: low target, high target, low side, high side
    integer, parameter, public :: WALL_LOW = 1, WALL_HIGH = 2, WALL_X_LOW = 3, WALL_X_HIGH = 4

    !> Effective ionisation (Z -> Z+1) and recombination (Z -> Z-1) rate
    !> coefficients in m^3/s for Z = 0..Z_N: constants, k (T_e/t_ref)^p, or
    !> atomic datasets k(T_e, n_e).
    type :: imp_rates_t
        integer :: kind = RATES_FROZEN
        real(dp), allocatable :: ionisation(:), recombination(:)
        real(dp), allocatable :: ionisation_exponent(:), recombination_exponent(:)
        real(dp) :: t_ref = 1
        type(atomic_data_t), allocatable :: ionisation_data(:), recombination_data(:)
    end type

    type :: imp_source_t
        integer :: kind = SOURCE_ION
        ! particles per second per m^2 of flux-tube cross-section (1D) or per
        ! metre in y (slab); for target sputtering the rate follows from the
        ! flux, the yield and, in the slab, the strip width x_width
        real(dp) :: rate = 1
        real(dp) :: zeta = 0, x = 0
        ! line sources: uniform over [zeta, zeta + zeta_width], [x, x + x_width]
        real(dp) :: zeta_width = 0, x_width = 0
        ! launch target of neutrals and sputtered atoms (WALL_LOW or WALL_HIGH),
        ! 0 for a point source at zeta
        integer :: wall = 0
        integer :: charge = 1
        integer :: energy = ENERGY_MAXWELL, direction = DIRECTION_ISOTROPIC
        ! mono energy or incident energy (eV), temperature (eV), velocity along b
        real(dp) :: e0 = 0, temperature = 0, velocity = 0
        ! target sputtering by background ions: ion flux density on the target
        ! (m^-2 s^-1), projectile mass (amu) and yield dataset; E_0 = 2 kT_i
        ! + e|dphi| at the target (Stangeby 2000, p. 97)
        real(dp) :: flux = 0, m_projectile = 2.014_dp
        type(atomic_data_t) :: yield
    end type

    type :: imp_config_t
        real(dp) :: z_nuclear = 6, m_z = 12.011_dp, m_i = 2.014_dp, lnlambda = 15
        integer :: force_model = FORCE_FLUID
        integer :: low_end = END_TARGET, high_end = END_TARGET
        ! angle psi between B and the target normal
        real(dp) :: psi = 0
        logical :: cross_field = .false.
        real(dp) :: x_low = 0, x_high = 1
        integer :: x_low_side = SIDE_REFLECT, x_high_side = SIDE_REFLECT
        real(dp) :: d_perp = 0, d_perp_slope = 0, x_ref = 0, v_pinch = 0
        ! prescribed loss of ions at x < x_loss with time loss_time (s), e.g.
        ! parallel loss in a scrape-off layer of a radial model; 0 = none
        real(dp) :: x_loss = 0, loss_time = 0
        type(imp_rates_t) :: rates
        type(imp_wall_t) :: target_wall, side_wall
        ! normalised floating sheath drop e dphi/T_e at the targets; only its
        ! magnitude enters (the wall is negative with respect to the plasma)
        real(dp) :: sheath_drop = 0
        integer :: impact_energy = IMPACT_MEAN
        ! prompt return (PROMPT_*) of atoms ionised near an absorbing wall,
        ! with the field magnitude b_field (T) along b
        integer :: prompt = PROMPT_OFF
        real(dp) :: b_field = 0
        ! data scaling for the effect of data uncertainty (imp_data_effect):
        ! every sputtering yield, and R_N and R_E together (R_N at most 1)
        real(dp) :: yield_scale = 1, reflection_scale = 1
        ! impact distributions per wall element: energy bin edges (eV,
        ! increasing; none = no energy distribution) and uniform bins in cos
        ! theta on [0, 1], theta the angle to the wall normal
        real(dp), allocatable :: impact_energy_edges(:)
        integer :: impact_cos_bins = 10
        ! velocity diffusion on (off gives the deterministic mean motion)
        logical :: diffusion = .true.
        ! step: dt_factor tau_s, at most dt_max; ions at most ds_max (m) of
        ! path per step (speed max(|v|, |v_b|, (kT_i/m_z)^(1/2))), which
        ! matters when the mean free path spans many bins; atoms at most
        ! neutral_step (m) between rate updates; histories end at t_max
        ! (in flight)
        real(dp) :: dt_factor = 0.05_dp, dt_max = huge(1.0_dp), neutral_step = huge(1.0_dp)
        real(dp) :: ds_max = huge(1.0_dp)
        real(dp) :: t_max = 1
        ! tallies: density bins along zeta and x, one-way flux plane
        integer :: nbins = 100, nx_bins = 1, batches = 32
        real(dp) :: zeta_ref = -1
        real(dp), allocatable :: snapshot_times(:)
        ! weight windows: ln of the importance on nbins+1 uniform zeta nodes
        real(dp), allocatable :: ln_importance(:)
        integer :: max_generation = 200
        real(dp) :: weight_floor = 1e-3_dp
        integer(int64) :: seed = 1
    end type

    type :: imp_result_t
        ! out_of_range: all data queries outside the stated range; split into
        ! rate_out_of_range(z, 1) ionisation and (z, 2) recombination of
        ! charge z, and surface_out_of_range (yields and reflection)
        integer :: status = IMP_BAD_INPUT, markers = 0, out_of_range = 0, surface_out_of_range = 0
        integer, allocatable :: rate_out_of_range(:, :)
        ! impact-energy model of background ions used (IMPACT_*)
        integer :: impact_energy = 0
        real(dp) :: rate = 0
        real(dp), allocatable :: zeta(:), x(:)
        ! density (nbins, nx_bins, 0:Z_N) in m^-3 and its standard error
        real(dp), allocatable :: density(:, :, :), density_se(:, :, :)
        ! per bin and charge state: flux density along b (m^-2 s^-1), mean
        ! velocity along b (m/s) and parallel temperature m_z var(v_b) (eV),
        ! with standard errors; velocity and temperature are 0 in empty bins
        real(dp), allocatable :: flux(:, :, :), flux_se(:, :, :), velocity(:, :, :), &
            velocity_se(:, :, :), temperature(:, :, :), temperature_se(:, :, :)
        ! one-way flux density through zeta_ref (m^-2 s^-1)
        real(dp) :: leak = 0, leak_se = 0
        ! ledger (s^-1 per unit cross-section)
        real(dp) :: launched = 0, sputtered = 0, deposited = 0, deposited_prompt = 0, &
            leaked(5) = 0, in_flight = 0, roulette = 0, reflections = 0, recombined = 0
        ! prompt return: largest ratio of the Larmor radius at birth to the
        ! distance to an absorbing wall other than the nearest one (the
        ! check of the nearest wall alone needs it small)
        real(dp) :: prompt_rho_ratio = 0
        ! atoms ionised (s^-1) and the mean and standard error of the
        ! ionisation position zeta (m), and of x
        real(dp) :: ionised = 0, ionisation_zeta = 0, ionisation_zeta_se = 0
        ! wall elements (nx_bins or 1, 4 groups): impacts, deposition, gross
        ! erosion by impurities and by background ions, energy flux, per m^2
        ! of wall and s; standard errors of deposition and gross erosion;
        ! the part of the deposition that returned promptly and its error
        real(dp), allocatable :: impacts(:, :), deposition(:, :), gross_impurity(:, :), &
            gross_background(:, :), energy_flux(:, :), deposition_se(:, :), gross_impurity_se(:, :), &
            net_erosion(:, :), deposition_prompt(:, :), deposition_prompt_se(:, :)
        ! snapshots (time, quantity): weight, <zeta>, var zeta, <v_b>, var v_b,
        ! <x>, var x, with standard errors; charge fractions (time, 0:Z_N)
        real(dp), allocatable :: snapshot(:, :), snapshot_se(:, :), charge_fraction(:, :), &
            charge_fraction_se(:, :)
        ! impacts per m^2 of wall and s by energy bin and by cos theta bin
        ! (bin, nx_bins or 1, 4 groups) and their standard errors; atoms and
        ! kinetic ions by their velocity, ions of the fluid model along B at
        ! the targets (cos psi) and grazing at the side walls (B parallel)
        real(dp), allocatable :: impact_energy_dist(:, :, :), impact_energy_dist_se(:, :, :), &
            impact_cos_dist(:, :, :), impact_cos_dist_se(:, :, :)
        ! self-sputtering generation weights and multiplication estimate
        real(dp), allocatable :: generation(:)
        real(dp) :: multiplication = 0
    end type

    !> Effect of data uncertainty: runs with every sputtering yield, and with
    !> R_N and R_E, scaled by 1/f and f, f the largest uncertainty factor of
    !> the datasets of that class (1 when none is stated), with the seed of
    !> the nominal run, so that the spread of an observable (gross erosion,
    !> leakage) between them is the data effect, separate from its standard
    !> error. Constant wall data carry no stated uncertainty.
    type :: imp_data_effect_t
        real(dp) :: yield_factor = 1, reflection_factor = 1
        type(imp_result_t) :: yield_low, yield_high, reflection_low, reflection_high
    end type

    type :: marker_t
        ! weight w and the launch weight w_launch of the source marker
        real(dp) :: zeta = 0, x = 0, v(3) = 0, t = 0, w = 1, depth = 0, w_launch = 1
        integer :: z = 0, generation = 0
    end type

    ! accumulator layout per batch
    integer, parameter :: nsnapq = 7
    ! Tallies per batch; a batch is followed by one thread in marker order,
    ! so the results do not depend on the thread count or schedule.
    type :: acc_t
        real(dp), allocatable :: dens(:, :, :, :), vel(:, :, :, :), vsq(:, :, :, :), wall(:, :, :, :), snap(:, :, :), snapz(:, :, :), &
            gen(:, :), ledger(:, :), leak(:), ion_pos(:, :), hist_e(:, :, :, :), hist_c(:, :, :, :), &
            rho_ratio(:)
        ! rate queries out of range (0:Z_N, process, batch), surface queries
        integer, allocatable :: rate_oor(:, :, :), surface_oor(:), runaway(:)
    end type
contains

    !> n_e S_Z and n_e alpha_Z (1/s) at the background state; status(1)
    !> (ionisation) and status(2) (recombination) /= 0 when the dataset
    !> rejects the query.
    subroutine imp_rate_eval(r, z, zn, st, s_rate, a_rate, status)
        type(imp_rates_t), intent(in) :: r
        integer, intent(in) :: z, zn
        type(imp_state_t), intent(in) :: st
        real(dp), intent(out) :: s_rate, a_rate
        integer, intent(out) :: status(2)
        real(dp) :: d1, d2, k
        integer :: s1
        status = 0
        s_rate = 0; a_rate = 0
        select case (r%kind)
        case (RATES_CONSTANT)
            if (z < zn) then
                k = r%ionisation(z)
                if (allocated(r%ionisation_exponent)) &
                    call impurity_power_rate(r%ionisation(z), st%te, r%t_ref, r%ionisation_exponent(z), k)
                s_rate = st%n*k
            end if
            if (z > 0) then
                k = r%recombination(z)
                if (allocated(r%recombination_exponent)) call impurity_power_rate(r%recombination(z), &
                    st%te, r%t_ref, r%recombination_exponent(z), k)
                a_rate = st%n*k
            end if
        case (RATES_DATA)
            if (z < zn) then
                call atomic_eval(r%ionisation_data(z), st%te, st%n, k, d1, d2, s1)
                if (s1 /= ATOMIC_OK) status(1) = s1
                s_rate = st%n*k
            end if
            if (z > 0) then
                call atomic_eval(r%recombination_data(z), st%te, st%n, k, d1, d2, s1)
                if (s1 /= ATOMIC_OK) status(2) = s1
                a_rate = st%n*k
            end if
        end select
    end subroutine

    !> Rate arrays and datasets are indexed by the charge state 0..Z_N.
    logical function rates_indexed(r, zn) result(ok)
        type(imp_rates_t), intent(in) :: r
        integer, intent(in) :: zn
        ok = .false.
        select case (r%kind)
        case (RATES_CONSTANT)
            if (.not. (allocated(r%ionisation) .and. allocated(r%recombination))) return
            if (lbound(r%ionisation, 1) /= 0 .or. ubound(r%ionisation, 1) < zn - 1) return
            if (lbound(r%recombination, 1) /= 0 .or. ubound(r%recombination, 1) < zn) return
            if (allocated(r%ionisation_exponent)) then
                if (lbound(r%ionisation_exponent, 1) /= 0 .or. &
                    ubound(r%ionisation_exponent, 1) < zn - 1) return
            end if
            if (allocated(r%recombination_exponent)) then
                if (lbound(r%recombination_exponent, 1) /= 0 .or. &
                    ubound(r%recombination_exponent, 1) < zn) return
            end if
            ! power laws in T_e/t_ref need a positive reference temperature
            if ((allocated(r%ionisation_exponent) .or. allocated(r%recombination_exponent)) &
                .and. .not. r%t_ref > 0) return
        case (RATES_DATA)
            if (.not. (allocated(r%ionisation_data) .and. allocated(r%recombination_data))) return
            if (lbound(r%ionisation_data, 1) /= 0 .or. ubound(r%ionisation_data, 1) < zn - 1) return
            if (lbound(r%recombination_data, 1) /= 0 .or. ubound(r%recombination_data, 1) < zn) return
        end select
        ok = .true.
    end function

    subroutine imp_run(cfg, bg, sources, markers, res)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(imp_source_t), intent(in) :: sources(:)
        integer, intent(in) :: markers
        type(imp_result_t), intent(out) :: res
        type(acc_t) :: tot
        real(dp), allocatable :: rates(:), scale(:)
        integer, allocatable :: first(:)
        integer :: zn, nsnap, nb, nxb, m, k, isrc, ng, b, ntot
        type(rng_t) :: g
        real(dp) :: total

        res%status = IMP_BAD_INPUT
        zn = nint(cfg%z_nuclear)
        if (markers < cfg%batches .or. cfg%batches < 2 .or. cfg%batches > 64 .or. &
            size(sources) < 1) return
        if (.not. (bg%length > 0 .and. cfg%nbins > 0 .and. cfg%nx_bins > 0)) return
        if (cfg%cross_field .and. .not. cfg%x_high > cfg%x_low) return
        if (.not. cfg%ds_max > 0) return
        if (allocated(cfg%ln_importance)) then
            if (size(cfg%ln_importance) /= cfg%nbins + 1) return
        end if
        if (allocated(cfg%impact_energy_edges)) then
            if (size(cfg%impact_energy_edges) < 2) return
            if (any(cfg%impact_energy_edges(2:) <= cfg%impact_energy_edges(:size(cfg%impact_energy_edges) - 1))) &
                return
        end if
        if (.not. rates_indexed(cfg%rates, zn)) return
        if (cfg%prompt /= PROMPT_OFF) then
            if (.not. cfg%b_field > 0) return
            ! the pre-sheath drop T_e ln(cos psi) must fit into the floating
            ! drop (Stangeby 2000, Eq. 2.106), leaving a Debye drop >= 0
            if (cfg%prompt == PROMPT_PRESHEATH) then
                if (.not. cos(cfg%psi) > 0) return
                if (abs(cfg%sheath_drop) + log(cos(cfg%psi)) < 0) return
            end if
        end if
        nsnap = 0
        if (allocated(cfg%snapshot_times)) nsnap = size(cfg%snapshot_times)
        nb = cfg%batches; nxb = cfg%nx_bins; ng = cfg%max_generation

        ! source rates and stratified marker numbers
        allocate (rates(size(sources)), scale(size(sources)), first(size(sources) + 1))
        do isrc = 1, size(sources)
            rates(isrc) = source_rate(cfg, bg, sources(isrc))
            if (.not. rates(isrc) >= 0) return
        end do
        total = sum(rates)
        if (.not. total > 0) return
        first(1) = 1
        do isrc = 1, size(sources)
            first(isrc + 1) = first(isrc) + max(nb, nint(markers*rates(isrc)/total))
            scale(isrc) = rates(isrc)/(first(isrc + 1) - first(isrc))
        end do

        call acc_alloc(tot, cfg%nbins, nxb, zn, nsnap, nb, ng)
        allocate (tot%hist_e(max(n_energy_bins(cfg), 0), nxb, 4, nb), &
            tot%hist_c(max(cfg%impact_cos_bins, 0), nxb, 4, nb))
        tot%hist_e = 0; tot%hist_c = 0
        ntot = first(size(sources) + 1) - 1
        !$omp parallel do schedule(dynamic, 1) private(g, m, isrc, k)
        do b = 1, nb
            do m = b, ntot, nb
                isrc = 1
                do k = 1, size(sources)
                    if (m >= first(k)) isrc = k
                end do
                call marker_rng(cfg%seed, m, g)
                call history(cfg, bg, sources(isrc), scale(isrc), b, g, tot)
            end do
        end do
        !$omp end parallel do

        call finish(cfg, bg, sources, rates, tot, zn, nsnap, first(size(sources) + 1) - 1, res)
    end subroutine imp_run

    !> Runs for the effect of data uncertainty (imp_data_effect_t).
    subroutine imp_data_effect(cfg, bg, sources, markers, eff)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(imp_source_t), intent(in) :: sources(:)
        integer, intent(in) :: markers
        type(imp_data_effect_t), intent(out) :: eff
        type(imp_config_t) :: c
        integer :: i
        eff%yield_factor = 1; eff%reflection_factor = 1
        do i = 1, size(sources)
            if (sources(i)%kind == SOURCE_TARGET_SPUTTER) &
                eff%yield_factor = max(eff%yield_factor, sources(i)%yield%provenance%uncertainty_factor)
        end do
        associate (t => cfg%target_wall, s => cfg%side_wall)
            if (t%yield == WALL_DATA_SET) eff%yield_factor = max(eff%yield_factor, &
                t%y_data%provenance%uncertainty_factor)
            if (s%yield == WALL_DATA_SET) eff%yield_factor = max(eff%yield_factor, &
                s%y_data%provenance%uncertainty_factor)
            if (t%reflection == WALL_DATA_SET) eff%reflection_factor = max(eff%reflection_factor, &
                t%r_n_data%provenance%uncertainty_factor, t%r_e_data%provenance%uncertainty_factor)
            if (s%reflection == WALL_DATA_SET) eff%reflection_factor = max(eff%reflection_factor, &
                s%r_n_data%provenance%uncertainty_factor, s%r_e_data%provenance%uncertainty_factor)
        end associate
        c = cfg
        c%yield_scale = cfg%yield_scale/eff%yield_factor
        call imp_run(c, bg, sources, markers, eff%yield_low)
        c%yield_scale = cfg%yield_scale*eff%yield_factor
        call imp_run(c, bg, sources, markers, eff%yield_high)
        c = cfg
        c%reflection_scale = cfg%reflection_scale/eff%reflection_factor
        call imp_run(c, bg, sources, markers, eff%reflection_low)
        c%reflection_scale = cfg%reflection_scale*eff%reflection_factor
        call imp_run(c, bg, sources, markers, eff%reflection_high)
    end subroutine

    !> Fraction of ions that return promptly to a wall parallel to B (field
    !> b_field in T, no electric field, no collisions): atoms of mass m_z
    !> (amu) leave along the wall normal with speed v0, fly straight until
    !> ionised at the rate n_e S_0 (1/s), and the ion of charge z keeps v0
    !> (charge changes leave the velocity unchanged); it returns iff its
    !> gyro-orbit reaches the wall (prompt_return). Mean and standard error.
    subroutine imp_prompt_fraction(z, m_z, b_field, v0, ionisation_rate, markers, seed, f, se)
        real(dp), intent(in) :: z, m_z, b_field, v0, ionisation_rate
        integer, intent(in) :: markers
        integer(int64), intent(in) :: seed
        real(dp), intent(out) :: f, se
        type(rng_t) :: g
        real(dp) :: u, h, omega, t_ret, hits
        logical :: back
        integer :: m
        omega = z*qe*b_field/(m_z*amu_si)
        hits = 0
        !$omp parallel do private(g, u, h, back, t_ret) reduction(+:hits)
        do m = 1, markers
            call marker_rng(seed, m, g)
            call rng_uniform(g, u)
            call exponential_depth(u, h)
            h = h*v0/ionisation_rate
            ! wall frame of prompt_return: B along e_z, normal along e_y
            call prompt_return(h, [0.0_dp, v0, 0.0_dp], omega, back, t_ret)
            if (back) hits = hits + 1
        end do
        !$omp end parallel do
        f = hits/markers
        se = sqrt(f*(1 - f)/markers)
    end subroutine

    ! Rate of a source per unit cross-section (s^-1 m^-2).
    real(dp) function source_rate(cfg, bg, src) result(rate)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(imp_source_t), intent(in) :: src
        real(dp) :: y
        type(imp_state_t) :: st
        integer :: s1
        if (src%kind /= SOURCE_TARGET_SPUTTER) then
            rate = src%rate
            return
        end if
        call target_state(bg, src%wall, src%x + src%x_width/2, st)
        call background_yield(cfg, src, st, y, s1)
        rate = -1
        if (s1 /= ATOMIC_OK) return
        ! the flux tube of unit cross-section meets 1/cos(psi) of target; in
        ! the slab the rate is per metre in y over the strip of width x_width
        rate = src%flux*y/cos(cfg%psi)
        if (cfg%cross_field) rate = rate*src%x_width
    end function

    !> Yield of the background ions of a target-sputtering source at the
    !> target state st: at the mean impact energy, or averaged over the
    !> flux-weighted Maxwellian.
    subroutine background_yield(cfg, src, st, y, status)
        type(imp_config_t), intent(in) :: cfg
        type(imp_source_t), intent(in) :: src
        type(imp_state_t), intent(in) :: st
        real(dp), intent(out) :: y
        integer, intent(out) :: status
        real(dp) :: e0, d1, d2, x0, tail
        if (cfg%impact_energy == IMPACT_FLUX_MAXWELL) then
            call flux_maxwell_yield(src%yield, st%ti, abs(cfg%sheath_drop)*st%te, y, x0, tail, status)
        else
            call impact_energy(st%ti, st%te, -abs(cfg%sheath_drop), 1.0_dp, e0)
            call atomic_eval(src%yield, e0, 0.0_dp, y, d1, d2, status)
        end if
        y = y*cfg%yield_scale
    end subroutine

    subroutine target_state(bg, wall, x, st)
        type(imp_background_t), intent(in) :: bg
        integer, intent(in) :: wall
        real(dp), intent(in) :: x
        type(imp_state_t), intent(out) :: st
        call imp_background_eval(bg, merge(bg%length, 0.0_dp, wall == WALL_HIGH), st, x)
    end subroutine

    !> Independent random stream of marker m.
    subroutine marker_rng(seed, m, g)
        integer(int64), intent(in) :: seed
        integer, intent(in) :: m
        type(rng_t), intent(out) :: g
        type(rng_t) :: root
        type(fortnum_status_t) :: st
        call rng_seed(root, seed, st)
        call rng_split(root, int(m, int64), g, st)
    end subroutine

    ! One source marker and all its split copies and sputtered children.
    subroutine history(cfg, bg, src, scale, batch, g, acc)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(imp_source_t), intent(in) :: src
        real(dp), intent(in) :: scale
        integer, intent(in) :: batch
        type(rng_t), intent(inout) :: g
        type(acc_t), intent(inout) :: acc
        type(marker_t), allocatable :: stack(:)
        type(marker_t) :: p
        integer :: nstack, isnap, s1
        real(dp) :: w0

        ! after a runaway cascade the run has no steady state and returns no
        ! result; the rest of the batch is not followed (per batch, so the
        ! outcome does not depend on the number of threads)
        if (acc%runaway(batch) > 0) return
        allocate (stack(16))
        nstack = 0
        call launch(cfg, bg, src, g, p, s1)
        if (s1 /= ATOMIC_OK) acc%surface_oor(batch) = acc%surface_oor(batch) + 1
        ! launch weight: one, or the yield ratio of a sampled impact energy
        p%w = scale*p%w
        p%w_launch = p%w
        acc%ledger(1, batch) = acc%ledger(1, batch) + p%w
        w0 = 0
        if (allocated(cfg%ln_importance)) w0 = p%w*exp(ln_importance(cfg, p%zeta, bg%length))
        do
            ! the first snapshot at or after the marker's time
            isnap = 1
            if (allocated(cfg%snapshot_times)) then
                do while (isnap <= size(cfg%snapshot_times))
                    if (cfg%snapshot_times(isnap) >= p%t) exit
                    isnap = isnap + 1
                end do
            end if
            call follow(cfg, bg, p, w0, isnap, batch, g, acc, stack, nstack)
            if (acc%runaway(batch) > 0) then
                ! the stack is followed depth first, so a cascade that does
                ! not converge reaches the generation limit early; the
                ! remaining tree grows by 1 + R_N per generation and is
                ! dropped, its weight booked as removed by roulette
                acc%ledger(10, batch) = acc%ledger(10, batch) - sum(stack(:nstack)%w)
                exit
            end if
            if (nstack == 0) exit
            p = stack(nstack)
            nstack = nstack - 1
        end do
    end subroutine history

    ! Weight windows: the target weight at zeta is w0 exp(-ln I(zeta)), with
    ! w0 putting the launch weight on target; ln I is linear between nodes.
    real(dp) function ln_importance(cfg, zeta, length) result(li)
        type(imp_config_t), intent(in) :: cfg
        real(dp), intent(in) :: zeta, length
        real(dp) :: u
        integer :: i, n
        n = size(cfg%ln_importance) - 1
        u = min(max(zeta/length, 0.0_dp), 1.0_dp)*n
        i = min(int(u), n - 1)
        li = cfg%ln_importance(i + 1) + (u - i)*(cfg%ln_importance(i + 2) - cfg%ln_importance(i + 1))
    end function

    ! status: of the yield query at a sampled impact energy (ATOMIC_OK
    ! when there is none)
    subroutine launch(cfg, bg, src, g, p, status)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(imp_source_t), intent(in) :: src
        type(rng_t), intent(inout) :: g
        type(marker_t), intent(out) :: p
        integer, intent(out) :: status
        type(imp_state_t) :: st
        real(dp) :: speed, e, d(3), u, c, emax, e0, mz, y_eff, x0, tail, y, d1, d2
        integer :: k, s1
        status = ATOMIC_OK
        mz = cfg%m_z*amu_si
        call rng_uniform(g, u)
        p%x = src%x + src%x_width*u
        p%t = 0
        p%generation = 0
        select case (src%kind)
        case (SOURCE_ION)
            p%z = src%charge
            call rng_uniform(g, u)
            p%zeta = src%zeta + src%zeta_width*u
            select case (src%energy)
            case (ENERGY_VELOCITY)
                p%v = [0.0_dp, 0.0_dp, src%velocity]
            case (ENERGY_MONO)
                call impurity_speed(src%e0, qe, mz, speed)
                call rng_uniform(g, u)
                p%v = [0.0_dp, 0.0_dp, merge(speed, -speed, u < 0.5_dp .or. &
                    src%direction == DIRECTION_NORMAL)]
            case (ENERGY_FLUX_MAXWELL)
                ! flux through a plane normal to b at temperature T: parallel
                ! speed flux weighted, both directions with equal weight;
                ! perpendicular components Maxwellian
                call impurity_thermal_speed(src%temperature, qe, mz, speed)
                call rng_normal(g, p%v(1))
                call rng_normal(g, p%v(2))
                call rng_uniform(g, u)
                call flux_parallel_speed(u, speed, p%v(3))
                call rng_uniform(g, u)
                p%v = [p%v(1)*speed, p%v(2)*speed, merge(p%v(3), -p%v(3), u < 0.5_dp)]
            case default
                do k = 1, 3
                    call rng_normal(g, p%v(k))
                end do
                call impurity_thermal_speed(src%temperature, qe, mz, speed)
                p%v = p%v*speed
            end select
        case default
            p%z = 0
            if (src%kind == SOURCE_TARGET_SPUTTER) then
                call target_state(bg, src%wall, src%x + src%x_width/2, st)
                call impact_energy(st%ti, st%te, -abs(cfg%sheath_drop), 1.0_dp, e0)
                if (cfg%impact_energy == IMPACT_FLUX_MAXWELL) then
                    ! impact energy from the part of the distribution above
                    ! threshold, weight Y(E) S(x0)/Y_eff (mean one)
                    call flux_maxwell_yield(src%yield, st%ti, abs(cfg%sheath_drop)*st%te, y_eff, &
                        x0, tail, s1)
                    call sample_flux_maxwell_tail(g, x0, e)
                    e0 = st%ti*e + abs(cfg%sheath_drop)*st%te
                    call atomic_eval(src%yield, e0, 0.0_dp, y, d1, d2, status)
                    p%w = merge(y*tail/y_eff, 0.0_dp, y_eff > 0)
                end if
                emax = emission_energy_max(src%m_projectile, cfg%target_wall%m_wall, &
                    cfg%target_wall%e_bind, e0, .false.)
                call sample_thompson(g, emax, cfg%target_wall%e_bind, e)
                call sample_cosine(g, d)
            else
                select case (src%energy)
                case (ENERGY_THOMPSON)
                    emax = emission_energy_max(src%m_projectile, cfg%target_wall%m_wall, &
                        cfg%target_wall%e_bind, src%e0, cfg%target_wall%self)
                    call sample_thompson(g, emax, cfg%target_wall%e_bind, e)
                case default
                    e = src%e0
                end select
                select case (src%direction)
                case (DIRECTION_NORMAL)
                    d = [0.0_dp, 0.0_dp, 1.0_dp]
                case (DIRECTION_COSINE)
                    call sample_cosine(g, d)
                case default
                    ! isotropic: cos theta uniform on [-1, 1] at a point, on
                    ! [0, 1] from a wall
                    call rng_uniform(g, u)
                    c = merge(2*u - 1, u, src%wall == 0)
                    call rng_uniform(g, u)
                    call polar_direction(c, u, d(1), d(2), d(3))
                end select
            end if
            call impurity_speed(e, qe, mz, speed)
            if (src%kind == SOURCE_NEUTRAL .and. src%wall == 0) then
                call rng_uniform(g, u)
                p%zeta = src%zeta + src%zeta_width*u
                p%v = speed*[d(1), d(2), d(3)]
            else
                call wall_launch(cfg, bg, merge(src%wall, WALL_LOW, src%wall /= 0), speed, d, p)
            end if
        end select
        call rng_uniform(g, u)
        call exponential_depth(u, p%depth)
    end subroutine launch

    ! Atom leaving a target with speed along the wall-frame direction d
    ! (d(3) along the normal into the plasma); a target inclined at psi has
    ! the normal (-sin psi, 0, cos psi) in (x, y, b) at the low end and its
    ! negative at the high end.
    subroutine wall_launch(cfg, bg, wall, speed, d, p)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        integer, intent(in) :: wall
        real(dp), intent(in) :: speed, d(3)
        type(marker_t), intent(inout) :: p
        real(dp) :: n(3), t1(3), sg
        sg = merge(-1.0_dp, 1.0_dp, wall == WALL_HIGH .or. wall == WALL_X_HIGH)
        select case (wall)
        case (WALL_LOW, WALL_HIGH)
            n = sg*[-sin(cfg%psi), 0.0_dp, cos(cfg%psi)]
            t1 = [cos(cfg%psi), 0.0_dp, sin(cfg%psi)]
            p%zeta = merge(bg%length, 0.0_dp, wall == WALL_HIGH)
        case default
            n = sg*[1.0_dp, 0.0_dp, 0.0_dp]
            t1 = [0.0_dp, 0.0_dp, 1.0_dp]
            p%x = merge(cfg%x_high, cfg%x_low, wall == WALL_X_HIGH)
        end select
        p%v = speed*(d(1)*t1 + d(2)*[0.0_dp, 1.0_dp, 0.0_dp] + d(3)*n)
        p%z = 0
    end subroutine

    ! Follow one marker until it ends; split copies and sputtered children
    ! go to the stack.
    subroutine follow(cfg, bg, p, w0, isnap0, batch, g, acc, stack, nstack)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(marker_t), intent(inout) :: p
        real(dp), intent(in) :: w0
        integer, intent(in) :: isnap0, batch
        type(rng_t), intent(inout) :: g
        type(acc_t), intent(inout) :: acc
        type(marker_t), allocatable, intent(inout) :: stack(:)
        integer, intent(inout) :: nstack
        type(imp_state_t) :: st
        real(dp) :: mz, h, t_next, zeta0, x0, v0, f, s_rate, a_rate, u, wt, ratio
        integer :: isnap, zn, nsplit, k, wall_hit, rate_status(2)
        logical :: ended, born, returned

        mz = cfg%m_z*amu_si
        zn = nint(cfg%z_nuclear)
        isnap = isnap0
        do
            ! snapshot at its time
            if (allocated(cfg%snapshot_times)) then
                do while (isnap <= size(cfg%snapshot_times))
                    if (cfg%snapshot_times(isnap) > p%t) exit
                    call record_snapshot(p, isnap, batch, acc)
                    isnap = isnap + 1
                end do
                t_next = cfg%t_max
                if (isnap <= size(cfg%snapshot_times)) t_next = min(t_next, cfg%snapshot_times(isnap))
            else
                t_next = cfg%t_max
            end if
            if (p%t >= cfg%t_max) then
                acc%ledger(9, batch) = acc%ledger(9, batch) + p%w
                return
            end if
            call imp_background_eval(bg, min(max(p%zeta, 0.0_dp), bg%length), st, p%x)
            call imp_rate_eval(cfg%rates, p%z, zn, st, s_rate, a_rate, rate_status)
            where (rate_status /= 0) acc%rate_oor(p%z, :, batch) = acc%rate_oor(p%z, :, batch) + 1
            zeta0 = p%zeta; x0 = p%x; v0 = p%v(3)
            if (p%z == 0) then
                call neutral_step(cfg, bg, p, s_rate, t_next - p%t, h, wall_hit)
            else
                call ion_step(cfg, st, p, t_next - p%t, s_rate + a_rate, g, h)
                wall_hit = 0
            end if
            ! time spent, binned at the midpoint; velocity moments along b by
            ! the trapezoidal rule over the step. A step that ends beyond an
            ! absorbing or open boundary counts with the fraction f of the
            ! straight path inside the domain.
            f = inside_fraction(cfg, bg, zeta0, x0, p)
            call tally_density(cfg, bg, zeta0 + f*(p%zeta - zeta0)/2, x0 + f*(p%x - x0)/2, p%z, &
                p%w*h*f, [2*v0 + f*(p%v(3) - v0), v0**2 + (v0 + f*(p%v(3) - v0))**2]/2, batch, acc)
            if (cfg%zeta_ref >= 0) then
                if (zeta0 < cfg%zeta_ref .and. p%zeta >= cfg%zeta_ref) &
                    acc%leak(batch) = acc%leak(batch) + p%w
            end if
            p%t = p%t + h
            ! prescribed volume loss of ions, as a weight reduction
            if (cfg%loss_time > 0 .and. p%z > 0 .and. cfg%cross_field) then
                if ((x0 + p%x)/2 < cfg%x_loss) then
                    acc%ledger(13, batch) = acc%ledger(13, batch) + p%w*(1 - exp(-h/cfg%loss_time))
                    p%w = p%w*exp(-h/cfg%loss_time)
                end if
            end if
            ! charge-state change by optical depth
            born = .false.
            if (cfg%rates%kind /= RATES_FROZEN .and. wall_hit == 0) then
                p%depth = p%depth - (s_rate + a_rate)*h
                ! a step that was ended at the event leaves a rounding residue
                if (p%depth <= depth_rounding .and. s_rate + a_rate > 0) then
                    call rng_uniform(g, u)
                    if (u*(s_rate + a_rate) < s_rate) then
                        if (p%z == 0) acc%ion_pos(:, batch) = acc%ion_pos(:, batch) + &
                            p%w*[1.0_dp, p%zeta, p%zeta**2]
                        born = p%z == 0
                        p%z = p%z + 1
                    else
                        p%z = p%z - 1
                        if (p%z == 0) then
                            acc%ledger(11, batch) = acc%ledger(11, batch) + p%w
                            if (cfg%force_model == FORCE_FLUID) call perp_velocity(g, st%ti, mz, p%v)
                        end if
                    end if
                    call rng_uniform(g, u)
                    call exponential_depth(u, p%depth)
                end if
            end if
            ! an ion just born from an atom near a wall may return to it
            ! within its first gyration
            if (born .and. cfg%prompt /= PROMPT_OFF) then
                call prompt_check(cfg, bg, p, batch, g, acc, stack, nstack, returned, ended)
                if (ended) return
                ! a reflected atom leaves the wall in the next step
                if (returned) cycle
            end if
            ! boundaries
            call boundaries(cfg, bg, p, wall_hit, batch, g, acc, stack, nstack, ended)
            if (ended) return
            ! weight window
            if (allocated(cfg%ln_importance)) then
                wt = w0*exp(-ln_importance(cfg, p%zeta, bg%length))
                ratio = p%w/wt
                if (ratio > 2) then
                    nsplit = min(int(ratio), 1000)
                    p%w = p%w/nsplit
                    do k = 2, nsplit
                        call push(stack, nstack, p)
                    end do
                else if (ratio < 0.5_dp) then
                    call rng_uniform(g, u)
                    if (u < ratio) then
                        acc%ledger(10, batch) = acc%ledger(10, batch) + (wt - p%w)
                        p%w = wt
                    else
                        acc%ledger(10, batch) = acc%ledger(10, batch) - p%w
                        return
                    end if
                end if
            end if
        end do
    end subroutine follow

    ! Perpendicular velocity of an ion that recombines to an atom under the
    ! fluid model (which tracks only v_b): Maxwellian at T_i.
    subroutine perp_velocity(g, ti, mz, v)
        type(rng_t), intent(inout) :: g
        real(dp), intent(in) :: ti, mz
        real(dp), intent(inout) :: v(3)
        real(dp) :: vt
        integer :: k
        do k = 1, 2
            call rng_normal(g, v(k))
        end do
        call impurity_thermal_speed(ti, qe, mz, vt)
        v(1:2) = v(1:2)*vt
    end subroutine

    subroutine push(stack, nstack, p)
        type(marker_t), allocatable, intent(inout) :: stack(:)
        integer, intent(inout) :: nstack
        type(marker_t), intent(in) :: p
        type(marker_t), allocatable :: tmp(:)
        if (nstack == size(stack)) then
            allocate (tmp(2*size(stack)))
            tmp(:nstack) = stack(:nstack)
            call move_alloc(tmp, stack)
        end if
        nstack = nstack + 1
        stack(nstack) = p
    end subroutine

    ! Straight flight of an atom over one step; wall_hit is the wall group
    ! reached (0 if none). The ionisation event is reached exactly for a
    ! rate that is constant over the step.
    subroutine neutral_step(cfg, bg, p, s_rate, dt_left, h, wall_hit)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(marker_t), intent(inout) :: p
        real(dp), intent(in) :: s_rate, dt_left
        real(dp), intent(out) :: h
        integer, intent(out) :: wall_hit
        real(dp) :: zdot, xdot, speed, th
        wall_hit = 0
        speed = norm2(p%v)
        xdot = p%v(1)
        zdot = p%v(3) - tan(cfg%psi)*xdot
        h = dt_left
        if (speed > 0) h = min(h, cfg%neutral_step/speed)
        if (s_rate > 0) h = min(h, p%depth/s_rate)
        if (zdot < 0) then
            th = -p%zeta/zdot
            if (th < h) then
                h = th; wall_hit = WALL_LOW
            end if
        else if (zdot > 0) then
            th = (bg%length - p%zeta)/zdot
            if (th < h) then
                h = th; wall_hit = WALL_HIGH
            end if
        end if
        if (cfg%cross_field) then
            if (xdot < 0) then
                th = (cfg%x_low - p%x)/xdot
                if (th < h) then
                    h = th; wall_hit = WALL_X_LOW
                end if
            else if (xdot > 0) then
                th = (cfg%x_high - p%x)/xdot
                if (th < h) then
                    h = th; wall_hit = WALL_X_HIGH
                end if
            end if
        end if
        h = max(h, 0.0_dp)
        p%zeta = p%zeta + zdot*h
        if (cfg%cross_field) p%x = p%x + xdot*h
        select case (wall_hit)
        case (WALL_LOW); p%zeta = 0
        case (WALL_HIGH); p%zeta = bg%length
        case (WALL_X_LOW); p%x = cfg%x_low
        case (WALL_X_HIGH); p%x = cfg%x_high
        end select
    end subroutine neutral_step

    ! One step of an ion along b and across the field.
    subroutine ion_step(cfg, st, p, dt_left, rate, g, h)
        type(imp_config_t), intent(in) :: cfg
        type(imp_state_t), intent(in) :: st
        type(marker_t), intent(inout) :: p
        real(dp), intent(in) :: dt_left, rate
        type(rng_t), intent(inout) :: g
        real(dp), intent(out) :: h
        real(dp) :: mz, zq, tau_s, tau_par, tau_t, mu, alpha_e, beta_i, f_other, veq, sigma
        real(dp) :: a, decay, disp, var_v, cov, var_s, cond, n1, n2, noise_v, noise_s, dzeta, dv, d, dd
        real(dp) :: s_par, s_perp
        real(dp) :: u(3), umag, vtb, x, f0c, ftc, ut(3), grad(3), force(3), a_n, d_par, d_perp
        real(dp) :: gam, e1(3), e2(3), uh(3), v3_old, nn(3)
        integer :: k

        mz = cfg%m_z*amu_si
        zq = real(p%z, dp)
        call impurity_collision_times(cfg%m_z, cfg%m_i, st%ti, st%ti, st%n, zq, cfg%lnlambda, &
            tau_s, tau_par, tau_t)
        call impurity_force_coefficients(zq, cfg%m_z, cfg%m_i, mu, alpha_e, beta_i)
        h = min(cfg%dt_factor*tau_s, cfg%dt_max, dt_left)
        if (cfg%ds_max < huge(1.0_dp)) then
            call impurity_thermal_speed(st%ti, qe, mz, sigma)
            h = min(h, cfg%ds_max/max(norm2(p%v), abs(st%v_b), sigma))
        end if
        ! end the step at a charge change, so events are timed exactly for
        ! rates that are constant over the step
        if (rate > 0) h = min(h, p%depth/rate)
        if (cfg%force_model == FORCE_FLUID) then
            call impurity_fluid_force(zq, alpha_e, beta_i, qe, st%e_b, st%dte, st%dti, st%v_b, &
                tau_s, mz, f_other, veq)
            call impurity_thermal_speed(st%ti, qe, mz, sigma)
            a = h/tau_s
            if (a < 0.1_dp) then
                call impurity_ou_step_series(a, decay, disp, var_v, cov, var_s)
                call impurity_ou_conditional_series(a, cond)
            else
                call impurity_ou_step(a, decay, disp, var_v, cov, var_s)
                call impurity_ou_conditional(a, cond)
            end if
            dzeta = veq*h + tau_s*(p%v(3) - veq)*disp
            dv = (veq - p%v(3)) + (p%v(3) - veq)*decay
            if (cfg%diffusion) then
                call rng_normal(g, n1)
                call rng_normal(g, n2)
                call impurity_ou_noise(sigma, tau_s, var_v, cov, cond, n1, n2, noise_v, noise_s)
                dv = dv + noise_v
                dzeta = dzeta + noise_s
            end if
            p%zeta = p%zeta + dzeta
            p%v(3) = p%v(3) + dv
        else
            ! Homma and Hatayama (2012), Eqs. 5-6, and the Landau diffusion
            u = p%v - [0.0_dp, 0.0_dp, st%v_b]
            umag = norm2(u)
            vtb = sqrt(2*qe*st%ti/(cfg%m_i*amu_si))
            x = max(umag/vtb, 1e-8_dp)
            if (x < 0.5_dp) then
                call impurity_kinetic_force_series(x, st%n, qe*st%ti, cfg%m_i*amu_si, mz, zq*qe, &
                    qe, cfg%lnlambda, epsilon0_si, f0c, ftc)
                call impurity_landau_coefficients_series(x, cfg%m_z/cfg%m_i, a_n, d_par, d_perp)
            else
                call impurity_kinetic_force(x, st%n, qe*st%ti, cfg%m_i*amu_si, mz, zq*qe, &
                    qe, cfg%lnlambda, epsilon0_si, f0c, ftc)
                call impurity_landau_coefficients(x, cfg%m_z/cfg%m_i, a_n, d_par, d_perp)
            end if
            ut = u/vtb
            grad = [0.0_dp, 0.0_dp, qe*st%dti]
            call impurity_kinetic_force_vector(ut(1), ut(2), ut(3), grad(1), grad(2), grad(3), &
                f0c, ftc, force(1), force(2), force(3))
            ! electron thermal force and E_par as in the fluid model (the ion
            ! thermal force is kinetic here: beta_i = 0; v_eq is not used)
            call impurity_fluid_force(zq, alpha_e, 0.0_dp, qe, st%e_b, st%dte, 0.0_dp, 0.0_dp, &
                1.0_dp, mz, f_other, veq)
            force(3) = force(3) + f_other
            v3_old = p%v(3)
            p%v = p%v + force/mz*h
            if (cfg%diffusion) then
                call impurity_landau_rate(zq*qe, qe, cfg%lnlambda, st%n, epsilon0_si, mz, gam)
                if (umag > 0) then
                    uh = u/umag
                else
                    uh = [0.0_dp, 0.0_dp, 1.0_dp]
                end if
                ! an orthonormal pair perpendicular to uh
                if (abs(uh(3)) < 0.9_dp) then
                    e1 = [uh(2), -uh(1), 0.0_dp]
                else
                    e1 = [0.0_dp, uh(3), -uh(2)]
                end if
                e1 = e1/norm2(e1)
                e2 = [uh(2)*e1(3) - uh(3)*e1(2), uh(3)*e1(1) - uh(1)*e1(3), uh(1)*e1(2) - uh(2)*e1(1)]
                do k = 1, 3
                    call rng_normal(g, nn(k))
                end do
                call impurity_landau_kick(gam, d_par, d_perp, vtb, h, s_par, s_perp)
                p%v = p%v + s_par*nn(1)*uh + s_perp*(nn(2)*e1 + nn(3)*e2)
            end if
            p%zeta = p%zeta + (v3_old + p%v(3))/2*h
        end if
        if (cfg%cross_field) then
            d = cfg%d_perp + cfg%d_perp_slope*(p%x - cfg%x_ref)
            dd = cfg%d_perp_slope
            p%x = p%x + (cfg%v_pinch + dd)*h
            if (d > 0) then
                call rng_normal(g, n1)
                p%x = p%x + sqrt(2*d*h)*n1
            end if
        end if
    end subroutine ion_step

    subroutine boundaries(cfg, bg, p, wall_hit, batch, g, acc, stack, nstack, ended)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(marker_t), intent(inout) :: p
        integer, intent(in) :: wall_hit, batch
        type(rng_t), intent(inout) :: g
        type(acc_t), intent(inout) :: acc
        type(marker_t), allocatable, intent(inout) :: stack(:)
        integer, intent(inout) :: nstack
        logical, intent(out) :: ended
        integer :: hit
        ended = .false.
        hit = wall_hit
        if (hit == 0) then
            if (p%zeta <= 0) then
                select case (cfg%low_end)
                case (END_REFLECT)
                    p%zeta = -p%zeta; p%v(3) = -p%v(3)
                case (END_OPEN)
                    acc%ledger(5, batch) = acc%ledger(5, batch) + p%w; ended = .true.; return
                case default
                    p%zeta = 0; hit = WALL_LOW
                end select
            else if (p%zeta >= bg%length) then
                select case (cfg%high_end)
                case (END_REFLECT)
                    p%zeta = 2*bg%length - p%zeta; p%v(3) = -p%v(3)
                case (END_OPEN)
                    acc%ledger(6, batch) = acc%ledger(6, batch) + p%w; ended = .true.; return
                case default
                    p%zeta = bg%length; hit = WALL_HIGH
                end select
            end if
        end if
        if (hit == 0 .and. cfg%cross_field) then
            if (p%x <= cfg%x_low) then
                select case (cfg%x_low_side)
                case (SIDE_REFLECT)
                    p%x = 2*cfg%x_low - p%x; p%v(1) = -p%v(1)
                case (SIDE_OPEN)
                    acc%ledger(7, batch) = acc%ledger(7, batch) + p%w; ended = .true.; return
                case default
                    p%x = cfg%x_low; hit = WALL_X_LOW
                end select
            else if (p%x >= cfg%x_high) then
                select case (cfg%x_high_side)
                case (SIDE_REFLECT)
                    p%x = 2*cfg%x_high - p%x; p%v(1) = -p%v(1)
                case (SIDE_OPEN)
                    acc%ledger(8, batch) = acc%ledger(8, batch) + p%w; ended = .true.; return
                case default
                    p%x = cfg%x_high; hit = WALL_X_HIGH
                end select
            end if
        else if (hit == WALL_X_LOW .or. hit == WALL_X_HIGH) then
            ! an atom that reaches an open or reflecting side
            select case (merge(cfg%x_low_side, cfg%x_high_side, hit == WALL_X_LOW))
            case (SIDE_REFLECT)
                p%v(1) = -p%v(1); return
            case (SIDE_OPEN)
                acc%ledger(merge(7, 8, hit == WALL_X_LOW), batch) = &
                    acc%ledger(merge(7, 8, hit == WALL_X_LOW), batch) + p%w
                ended = .true.; return
            end select
        else if (hit == WALL_LOW .or. hit == WALL_HIGH) then
            select case (merge(cfg%low_end, cfg%high_end, hit == WALL_LOW))
            case (END_REFLECT)
                p%v(3) = -p%v(3); return
            case (END_OPEN)
                acc%ledger(merge(5, 6, hit == WALL_LOW), batch) = acc%ledger(merge(5, 6, hit == WALL_LOW), batch) + p%w
                ended = .true.; return
            end select
        end if
        if (hit /= 0) call impact(cfg, bg, p, hit, batch, g, acc, stack, nstack, ended)
    end subroutine boundaries

    ! Impact on a wall element: energy, reflection, deposition and
    ! sputtering by the impurity.
    subroutine impact(cfg, bg, p, hit, batch, g, acc, stack, nstack, ended, e_orbit)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(marker_t), intent(inout) :: p
        integer, intent(in) :: hit, batch
        type(rng_t), intent(inout) :: g
        type(acc_t), intent(inout) :: acc
        type(marker_t), allocatable, intent(inout) :: stack(:)
        integer, intent(inout) :: nstack
        logical, intent(out) :: ended
        ! impact energy (eV) of an ion that returned promptly on its orbit
        real(dp), intent(in), optional :: e_orbit
        type(imp_state_t) :: st
        type(imp_wall_t) :: wall
        type(marker_t) :: child
        real(dp) :: mz, e, r_n, r_e, y, u, d(3), emax, ec, wc, dphi, e_kin, e_fl, speed
        integer :: status, ix, gen

        mz = cfg%m_z*amu_si
        ended = .false.
        call imp_background_eval(bg, p%zeta, st, p%x)
        if (hit == WALL_LOW .or. hit == WALL_HIGH) then
            wall = cfg%target_wall
        else
            wall = cfg%side_wall
        end if
        ! potential drop crossed to the wall: the floating drop |drop| T_e at
        ! targets; side walls carry no sheath of the background in B1
        dphi = abs(cfg%sheath_drop)*st%te
        if (hit == WALL_X_LOW .or. hit == WALL_X_HIGH) dphi = 0
        call impurity_impact_energy(mz, p%v(1), p%v(2), p%v(3), qe, st%ti, real(p%z, dp), dphi, &
            e_kin, e_fl)
        ! fluid-force ions: parallel energy plus the mean perpendicular energy
        ! kT_i of the Maxwellian ensemble; neutrals and kinetic ions: full
        e = e_kin
        if (p%z /= 0 .and. cfg%force_model == FORCE_FLUID) e = e_fl
        if (present(e_orbit)) e = e_orbit
        call wall_response(wall, e, r_n, r_e, y, status)
        y = y*cfg%yield_scale
        if (r_n > 0) then
            r_e = r_e*min(cfg%reflection_scale, 1/r_n)
            r_n = r_n*min(cfg%reflection_scale, 1/r_n)
        end if
        if (status /= 0) acc%surface_oor(batch) = acc%surface_oor(batch) + 1
        ! targets are binned across the field, side walls are one element each
        ix = 1
        if (hit == WALL_LOW .or. hit == WALL_HIGH) ix = x_bin(cfg, p%x)
        acc%wall(ix, hit, 1, batch) = acc%wall(ix, hit, 1, batch) + p%w
        acc%wall(ix, hit, 4, batch) = acc%wall(ix, hit, 4, batch) + p%w*e*qe
        call tally_impact(cfg, p, hit, e, ix, batch, acc, present(e_orbit))
        ! sputtering by the impurity, as a child of weight w Y; the ledger
        ! records the physical weight, roulette the weight it adds or removes
        if (y > 0) then
            acc%wall(ix, hit, 3, batch) = acc%wall(ix, hit, 3, batch) + p%w*y
            gen = p%generation + 1
            wc = p%w*y
            if (gen > cfg%max_generation) then
                ! a cascade that is not converging (children above the weight
                ! floor beyond the generation limit) has no steady state
                if (wc > cfg%weight_floor*p%w_launch) acc%runaway(batch) = acc%runaway(batch) + 1
                acc%ledger(2, batch) = acc%ledger(2, batch) + wc
                acc%ledger(10, batch) = acc%ledger(10, batch) - wc
            else
                acc%gen(gen, batch) = acc%gen(gen, batch) + wc
                acc%ledger(2, batch) = acc%ledger(2, batch) + wc
                if (wc < cfg%weight_floor*p%w_launch) then
                    ! Russian roulette on light children
                    call rng_uniform(g, u)
                    if (u < wc/(cfg%weight_floor*p%w_launch)) then
                        acc%ledger(10, batch) = acc%ledger(10, batch) + (cfg%weight_floor*p%w_launch - wc)
                        wc = cfg%weight_floor*p%w_launch
                    else
                        acc%ledger(10, batch) = acc%ledger(10, batch) - wc
                        wc = 0
                    end if
                end if
            end if
            if (wc > 0 .and. gen <= cfg%max_generation) then
                child%t = p%t
                child%w_launch = p%w_launch
                child%generation = gen
                child%w = wc
                child%x = p%x
                emax = emission_energy_max(cfg%m_z, wall%m_wall, wall%e_bind, e, wall%self)
                if (emax > 0) then
                    call sample_thompson(g, emax, wall%e_bind, ec)
                    call sample_cosine(g, d)
                    call impurity_speed(ec, qe, mz, speed)
                    call wall_launch(cfg, bg, hit, speed, d, child)
                    call rng_uniform(g, u)
                    call exponential_depth(u, child%depth)
                    call push(stack, nstack, child)
                else
                    ! no energy to leave: the atom is redeposited at once
                    acc%ledger(3, batch) = acc%ledger(3, batch) + wc
                    acc%wall(ix, hit, 2, batch) = acc%wall(ix, hit, 2, batch) + wc
                end if
            end if
        end if
        call rng_uniform(g, u)
        if (u < r_n) then
            acc%ledger(12, batch) = acc%ledger(12, batch) + p%w
            ec = e*r_e/r_n
            call sample_cosine(g, d)
            call impurity_speed(ec, qe, mz, speed)
            call wall_launch(cfg, bg, hit, speed, d, p)
            call rng_uniform(g, u)
            call exponential_depth(u, p%depth)
        else
            acc%ledger(3, batch) = acc%ledger(3, batch) + p%w
            acc%wall(ix, hit, 2, batch) = acc%wall(ix, hit, 2, batch) + p%w
            if (present(e_orbit)) then
                acc%ledger(4, batch) = acc%ledger(4, batch) + p%w
                acc%wall(ix, hit, 5, batch) = acc%wall(ix, hit, 5, batch) + p%w
            end if
            ended = .true.
        end if
    end subroutine impact

    ! Prompt return of an ion just born at p from an atom: its orbit in B
    ! (and, for PROMPT_PRESHEATH at a target, in the pre-sheath field) is
    ! followed for one gyration from the nearest absorbing wall. An ion that
    ! reaches the wall impacts there with its orbit energy plus Z e times
    ! the drop that remains at the wall (the Debye drop with the pre-sheath
    ! layer, the floating drop without, none at side walls, which carry no
    ! sheath); its time on the orbit is tallied at the midpoint. Ions that
    ! do not return continue from their guiding centre, the birth point
    ! shifted perpendicular to b by the gyration offset, with their
    ! velocity.
    subroutine prompt_check(cfg, bg, p, batch, g, acc, stack, nstack, returned, ended)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(marker_t), intent(inout) :: p
        integer, intent(in) :: batch
        type(rng_t), intent(inout) :: g
        type(acc_t), intent(inout) :: acc
        type(marker_t), allocatable, intent(inout) :: stack(:)
        integer, intent(inout) :: nstack
        logical, intent(out) :: returned, ended
        type(imp_state_t) :: st
        real(dp) :: h, hk, n(3), nk(3), e1(3), e2(3), e3(3), mz, omega, a0, width, dphi, period
        real(dp) :: v_mps, field, v_ds, t_ret, u(3), d(3), dl(3), cpsi, spsi, zeta_b, x_b, v3_b
        real(dp) :: e_kin, e_fl, h2, rho
        integer :: hit, k
        returned = .false.; ended = .false.
        mz = cfg%m_z*amu_si
        cpsi = cos(cfg%psi); spsi = sin(cfg%psi)
        omega = p%z*qe*cfg%b_field/mz
        ! nearest absorbing wall: height above it and its normal in (x, y, b);
        ! h2 the distance to the next one
        hit = 0; h = huge(1.0_dp); h2 = huge(1.0_dp)
        do k = WALL_LOW, WALL_X_HIGH
            select case (k)
            case (WALL_LOW)
                if (cfg%low_end /= END_TARGET) cycle
                hk = p%zeta*cpsi; nk = [-spsi, 0.0_dp, cpsi]
            case (WALL_HIGH)
                if (cfg%high_end /= END_TARGET) cycle
                hk = (bg%length - p%zeta)*cpsi; nk = [spsi, 0.0_dp, -cpsi]
            case (WALL_X_LOW)
                if (.not. cfg%cross_field .or. cfg%x_low_side /= SIDE_WALL) cycle
                hk = p%x - cfg%x_low; nk = [1.0_dp, 0.0_dp, 0.0_dp]
            case default
                if (.not. cfg%cross_field .or. cfg%x_high_side /= SIDE_WALL) cycle
                hk = cfg%x_high - p%x; nk = [-1.0_dp, 0.0_dp, 0.0_dp]
            end select
            if (hk < h) then
                h2 = h
                h = hk; n = nk; hit = k
            else
                h2 = min(h2, hk)
            end if
        end do
        rho = norm2(p%v(1:2))/abs(omega)
        if (h2 < huge(1.0_dp)) acc%rho_ratio(batch) = max(acc%rho_ratio(batch), rho/max(h2, tiny(1.0_dp)))
        if (hit == 0 .or. .not. h > 0) then
            call to_guiding_centre()
            return
        end if
        a0 = 0; width = 0; dphi = 0
        if (hit == WALL_LOW .or. hit == WALL_HIGH) then
            call imp_background_eval(bg, merge(0.0_dp, bg%length, hit == WALL_LOW), st, p%x)
            if (cfg%prompt == PROMPT_PRESHEATH) then
                call presheath_layer(st%te, st%ti, cfg%m_i*amu_si, cfg%b_field, qe, cpsi, &
                    abs(cfg%sheath_drop), v_mps, width, field, v_ds)
                a0 = p%z*qe*field/mz
                dphi = abs(v_ds)
            else
                dphi = abs(cfg%sheath_drop)*st%te
            end if
        end if
        ! no return possible beyond the largest excursion in one gyration
        period = 2*pi/abs(omega)
        if (h > norm2(p%v)*period + a0*period**2/2) then
            call to_guiding_centre()
            return
        end if
        ! frame: e3 along b, e1 along the part of the normal across b
        e3 = [0.0_dp, 0.0_dp, 1.0_dp]
        if (norm2(n(1:2)) > 1e-12_dp) then
            e1 = [n(1), n(2), 0.0_dp]/norm2(n(1:2))
        else
            e1 = [1.0_dp, 0.0_dp, 0.0_dp]
        end if
        e2 = [e3(2)*e1(3) - e3(3)*e1(2), e3(3)*e1(1) - e3(1)*e1(3), e3(1)*e1(2) - e3(2)*e1(1)]
        call prompt_orbit(h, [dot_product(p%v, e1), dot_product(p%v, e2), p%v(3)], &
            dot_product(n, e1), n(3), omega, a0, width, returned, t_ret, u, d)
        if (.not. returned) then
            call to_guiding_centre()
            return
        end if
        ! displacement in (x, y, b); zeta is the distance along b from the
        ! low target at fixed x
        dl = d(1)*e1 + d(2)*e2 + d(3)*e3
        zeta_b = p%zeta; x_b = p%x; v3_b = p%v(3)
        p%v = u(1)*e1 + u(2)*e2 + u(3)*e3
        select case (hit)
        case (WALL_LOW); p%zeta = 0
        case (WALL_HIGH); p%zeta = bg%length
        case default
            p%zeta = min(max(p%zeta + dl(3) - tan(cfg%psi)*dl(1), 0.0_dp), bg%length)
        end select
        select case (hit)
        case (WALL_X_LOW); p%x = cfg%x_low
        case (WALL_X_HIGH); p%x = cfg%x_high
        case default
            if (cfg%cross_field) p%x = min(max(p%x + dl(1), cfg%x_low), cfg%x_high)
        end select
        call tally_density(cfg, bg, (zeta_b + p%zeta)/2, (x_b + p%x)/2, p%z, p%w*t_ret, &
            [(v3_b + p%v(3))/2, (v3_b**2 + p%v(3)**2)/2], batch, acc)
        p%t = p%t + t_ret
        call impurity_impact_energy(mz, p%v(1), p%v(2), p%v(3), qe, 0.0_dp, real(p%z, dp), dphi, &
            e_kin, e_fl)
        call impact(cfg, bg, p, hit, batch, g, acc, stack, nstack, ended, e_kin)
    contains
        ! Gyration centre of the birth velocity for dv/dt = omega v x b
        ! (gyro_displacement): offset (v_y, -v_x, 0)/omega in (x, y, b);
        ! zeta is measured along b at fixed x from the low target, which is
        ! inclined by psi.
        subroutine to_guiding_centre()
            real(dp) :: off(2)
            off = [p%v(2), -p%v(1)]/omega
            p%zeta = min(max(p%zeta - tan(cfg%psi)*off(1), 0.0_dp), bg%length)
            if (cfg%cross_field) p%x = min(max(p%x + off(1), cfg%x_low), cfg%x_high)
        end subroutine
    end subroutine prompt_check

    integer function x_bin(cfg, x) result(ix)
        type(imp_config_t), intent(in) :: cfg
        real(dp), intent(in) :: x
        ix = 1
        if (cfg%cross_field) ix = min(max(int((x - cfg%x_low)/(cfg%x_high - cfg%x_low)*cfg%nx_bins) &
            + 1, 1), cfg%nx_bins)
    end function

    ! Fraction of the straight path from (zeta0, x0) to the marker inside
    ! the domain, 1 unless the step ends beyond an end or side that is not
    ! reflecting.
    real(dp) function inside_fraction(cfg, bg, zeta0, x0, p) result(f)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        real(dp), intent(in) :: zeta0, x0
        type(marker_t), intent(in) :: p
        f = 1
        if (p%zeta < 0 .and. cfg%low_end /= END_REFLECT .and. zeta0 > 0) &
            f = min(f, zeta0/(zeta0 - p%zeta))
        if (p%zeta > bg%length .and. cfg%high_end /= END_REFLECT .and. zeta0 < bg%length) &
            f = min(f, (bg%length - zeta0)/(p%zeta - zeta0))
        if (.not. cfg%cross_field) return
        if (p%x < cfg%x_low .and. cfg%x_low_side /= SIDE_REFLECT .and. x0 > cfg%x_low) &
            f = min(f, (x0 - cfg%x_low)/(x0 - p%x))
        if (p%x > cfg%x_high .and. cfg%x_high_side /= SIDE_REFLECT .and. x0 < cfg%x_high) &
            f = min(f, (cfg%x_high - x0)/(p%x - x0))
    end function

    ! Weight times time wt in a bin, with the step means of v_b and v_b^2.
    subroutine tally_density(cfg, bg, zeta, x, z, wt, vmean, batch, acc)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        real(dp), intent(in) :: zeta, x, wt, vmean(2)
        integer, intent(in) :: z, batch
        type(acc_t), intent(inout) :: acc
        integer :: iz, ix
        iz = min(max(int(zeta/bg%length*cfg%nbins) + 1, 1), cfg%nbins)
        ix = x_bin(cfg, x)
        acc%dens(iz, ix, z, batch) = acc%dens(iz, ix, z, batch) + wt
        acc%vel(iz, ix, z, batch) = acc%vel(iz, ix, z, batch) + wt*vmean(1)
        acc%vsq(iz, ix, z, batch) = acc%vsq(iz, ix, z, batch) + wt*vmean(2)
    end subroutine

    subroutine record_snapshot(p, k, batch, acc)
        type(marker_t), intent(in) :: p
        integer, intent(in) :: k, batch
        type(acc_t), intent(inout) :: acc
        acc%snap(k, :, batch) = acc%snap(k, :, batch) + p%w*[1.0_dp, p%zeta, p%zeta**2, p%v(3), &
            p%v(3)**2, p%x, p%x**2]
        acc%snapz(k, p%z, batch) = acc%snapz(k, p%z, batch) + p%w
    end subroutine

    subroutine acc_alloc(a, nbins, nx, zn, nsnap, nb, ng)
        type(acc_t), intent(out) :: a
        integer, intent(in) :: nbins, nx, zn, nsnap, nb, ng
        allocate (a%dens(nbins, nx, 0:zn, nb), a%vel(nbins, nx, 0:zn, nb), a%vsq(nbins, nx, 0:zn, nb), &
            a%wall(nx, 4, 5, nb), a%snap(nsnap, nsnapq, nb), &
            a%snapz(nsnap, 0:zn, nb), a%gen(ng, nb), a%ledger(13, nb), a%leak(nb), a%ion_pos(3, nb), &
            a%rate_oor(0:zn, 2, nb), a%surface_oor(nb), a%runaway(nb), a%rho_ratio(nb))
        a%rho_ratio = 0
        a%dens = 0; a%vel = 0; a%vsq = 0; a%wall = 0; a%snap = 0; a%snapz = 0; a%gen = 0; a%ledger = 0; a%leak = 0
        a%ion_pos = 0; a%rate_oor = 0; a%surface_oor = 0; a%runaway = 0
    end subroutine

    integer function n_energy_bins(cfg) result(n)
        type(imp_config_t), intent(in) :: cfg
        n = 0
        if (allocated(cfg%impact_energy_edges)) n = size(cfg%impact_energy_edges) - 1
    end function

    ! Impact energy (eV) and cos theta to the normal of the element.
    subroutine tally_impact(cfg, p, hit, e, ix, batch, acc, orbit)
        type(imp_config_t), intent(in) :: cfg
        type(marker_t), intent(in) :: p
        integer, intent(in) :: hit, ix, batch
        real(dp), intent(in) :: e
        ! the ion arrives on a resolved orbit with velocity p%v
        logical, intent(in) :: orbit
        type(acc_t), intent(inout) :: acc
        real(dp) :: c, v
        integer :: k, n
        n = n_energy_bins(cfg)
        if (n > 0) then
            if (e >= cfg%impact_energy_edges(1) .and. e < cfg%impact_energy_edges(n + 1)) then
                k = 1
                do while (e >= cfg%impact_energy_edges(k + 1))
                    k = k + 1
                end do
                acc%hist_e(k, ix, hit, batch) = acc%hist_e(k, ix, hit, batch) + p%w
            end if
        end if
        if (cfg%impact_cos_bins < 1) return
        v = norm2(p%v)
        if (p%z /= 0 .and. cfg%force_model == FORCE_FLUID .and. .not. orbit) then
            ! along B at the targets, B parallel to the side walls
            c = merge(cos(cfg%psi), 0.0_dp, hit == WALL_LOW .or. hit == WALL_HIGH)
        else if (.not. v > 0) then
            c = 1
        else if (hit == WALL_LOW .or. hit == WALL_HIGH) then
            ! target normal (-sin psi, 0, cos psi) in (x, y, b)
            c = abs(-sin(cfg%psi)*p%v(1) + cos(cfg%psi)*p%v(3))/v
        else
            c = abs(p%v(1))/v
        end if
        k = min(int(c*cfg%impact_cos_bins) + 1, cfg%impact_cos_bins)
        acc%hist_c(k, ix, hit, batch) = acc%hist_c(k, ix, hit, batch) + p%w
    end subroutine

    ! Batch means and standard errors; per-batch sums are nb times a batch
    ! estimate of the total.
    subroutine batch_stats(x, nb, mean, se)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: nb
        real(dp), intent(out) :: mean, se
        real(dp) :: est(nb)
        est = x*nb
        mean = sum(est)/nb
        se = sqrt(max(sum((est - mean)**2), 0.0_dp)/(nb*(nb - 1.0_dp)))
    end subroutine

    subroutine finish(cfg, bg, sources, rates, tot, zn, nsnap, nm, res)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(imp_source_t), intent(in) :: sources(:)
        real(dp), intent(in) :: rates(:)
        type(acc_t), intent(in) :: tot
        integer, intent(in) :: zn, nsnap, nm
        type(imp_result_t), intent(inout) :: res
        integer :: nb, nx, i, j, k, q
        real(dp) :: dz, dx, wall_area, w, wse, m, mse, est(cfg%batches), y, ledger(13)
        type(imp_state_t) :: st
        integer :: s1

        nb = cfg%batches; nx = cfg%nx_bins
        res%markers = nm
        res%rate = sum(rates)
        allocate (res%rate_out_of_range(0:zn, 2))
        res%rate_out_of_range(:, :) = sum(tot%rate_oor, dim=3)
        res%surface_out_of_range = sum(tot%surface_oor)
        res%out_of_range = sum(res%rate_out_of_range) + res%surface_out_of_range
        dz = bg%length/cfg%nbins
        dx = 1
        if (cfg%cross_field) dx = (cfg%x_high - cfg%x_low)/nx
        allocate (res%zeta(cfg%nbins), res%x(nx))
        res%zeta = [((i - 0.5_dp)*dz, i = 1, cfg%nbins)]
        res%x = [(cfg%x_low + (i - 0.5_dp)*dx, i = 1, nx)]
        allocate (res%density(cfg%nbins, nx, 0:zn), res%density_se(cfg%nbins, nx, 0:zn))
        do k = 0, zn
            do j = 1, nx
                do i = 1, cfg%nbins
                    call batch_stats(tot%dens(i, j, k, :), nb, m, mse)
                    res%density(i, j, k) = m/(dz*dx)
                    res%density_se(i, j, k) = mse/(dz*dx)
                end do
            end do
        end do
        call velocity_moments(cfg, tot, zn, dz*dx, res)
        call batch_stats(tot%leak, nb, res%leak, res%leak_se)
        res%leak = res%leak/merge(dx*nx, 1.0_dp, cfg%cross_field)
        res%leak_se = res%leak_se/merge(dx*nx, 1.0_dp, cfg%cross_field)
        ! ledger
        do i = 1, 13
            ledger(i) = sum(tot%ledger(i, :))
        end do
        res%launched = ledger(1); res%sputtered = ledger(2)
        res%deposited = ledger(3); res%deposited_prompt = ledger(4)
        res%prompt_rho_ratio = maxval(tot%rho_ratio)
        res%leaked(1:4) = ledger(5:8); res%leaked(5) = ledger(13)
        res%in_flight = ledger(9)
        res%ionised = sum(tot%ion_pos(1, :))
        if (res%ionised > 0) then
            est = tot%ion_pos(2, :)/max(tot%ion_pos(1, :), tiny(1.0_dp))
            res%ionisation_zeta = sum(tot%ion_pos(2, :))/res%ionised
            res%ionisation_zeta_se = sqrt(sum((est - res%ionisation_zeta)**2)/(nb*(nb - 1.0_dp)))
        end if
        res%roulette = ledger(10); res%recombined = ledger(11)
        res%reflections = ledger(12)
        ! wall elements per m^2 of wall
        allocate (res%impacts(nx, 4), res%deposition(nx, 4), res%gross_impurity(nx, 4), &
            res%gross_background(nx, 4), res%energy_flux(nx, 4), res%deposition_se(nx, 4), &
            res%gross_impurity_se(nx, 4), res%deposition_prompt(nx, 4), res%deposition_prompt_se(nx, 4))
        allocate (res%impact_energy_dist(size(tot%hist_e, 1), nx, 4), &
            res%impact_energy_dist_se(size(tot%hist_e, 1), nx, 4), &
            res%impact_cos_dist(size(tot%hist_c, 1), nx, 4), res%impact_cos_dist_se(size(tot%hist_c, 1), nx, 4))
        res%gross_background = 0
        do k = 1, 4
            ! target element: dx/cos(psi) per unit y (1D: per unit flux-tube
            ! cross-section); side wall: the line length per unit y
            if (k <= 2) then
                wall_area = dx/cos(cfg%psi)
            else
                wall_area = bg%length
            end if
            do j = 1, nx
                call batch_stats(tot%wall(j, k, 1, :), nb, m, mse); res%impacts(j, k) = m/wall_area
                call batch_stats(tot%wall(j, k, 2, :), nb, m, mse)
                res%deposition(j, k) = m/wall_area; res%deposition_se(j, k) = mse/wall_area
                call batch_stats(tot%wall(j, k, 3, :), nb, m, mse)
                res%gross_impurity(j, k) = m/wall_area; res%gross_impurity_se(j, k) = mse/wall_area
                call batch_stats(tot%wall(j, k, 4, :), nb, m, mse); res%energy_flux(j, k) = m/wall_area
                call batch_stats(tot%wall(j, k, 5, :), nb, m, mse)
                res%deposition_prompt(j, k) = m/wall_area; res%deposition_prompt_se(j, k) = mse/wall_area
                do i = 1, size(tot%hist_e, 1)
                    call batch_stats(tot%hist_e(i, j, k, :), nb, m, mse)
                    res%impact_energy_dist(i, j, k) = m/wall_area
                    res%impact_energy_dist_se(i, j, k) = mse/wall_area
                end do
                do i = 1, size(tot%hist_c, 1)
                    call batch_stats(tot%hist_c(i, j, k, :), nb, m, mse)
                    res%impact_cos_dist(i, j, k) = m/wall_area
                    res%impact_cos_dist_se(i, j, k) = mse/wall_area
                end do
            end do
        end do
        ! gross erosion by background ions: flux Y(E_0) on the sputtered target,
        ! in the slab on the part of each element covered by the source strip
        do i = 1, size(sources)
            if (sources(i)%kind /= SOURCE_TARGET_SPUTTER) cycle
            call target_state(bg, sources(i)%wall, sources(i)%x + sources(i)%x_width/2, st)
            call background_yield(cfg, sources(i), st, y, s1)
            do j = 1, nx
                w = 1
                if (cfg%cross_field) w = max(0.0_dp, min(res%x(j) + dx/2, sources(i)%x + &
                    sources(i)%x_width) - max(res%x(j) - dx/2, sources(i)%x))/dx
                res%gross_background(j, sources(i)%wall) = res%gross_background(j, sources(i)%wall) &
                    + w*sources(i)%flux*y
            end do
        end do
        ! net erosion = gross erosion (background ions and impurities) - deposition
        res%net_erosion = res%gross_background + res%gross_impurity - res%deposition
        ! snapshots
        allocate (res%snapshot(nsnap, nsnapq), res%snapshot_se(nsnap, nsnapq), &
            res%charge_fraction(nsnap, 0:zn), res%charge_fraction_se(nsnap, 0:zn))
        do k = 1, nsnap
            call batch_stats(tot%snap(k, 1, :), nb, w, wse)
            res%snapshot(k, 1) = w; res%snapshot_se(k, 1) = wse
            if (.not. w > 0) cycle
            ! ratio estimators per batch for means and variances
            do q = 2, nsnapq, 2
                est = tot%snap(k, q, :)/max(tot%snap(k, 1, :), tiny(1.0_dp))
                res%snapshot(k, q) = sum(tot%snap(k, q, :))/sum(tot%snap(k, 1, :))
                res%snapshot_se(k, q) = sqrt(sum((est - res%snapshot(k, q))**2)/(nb*(nb - 1.0_dp)))
                est = tot%snap(k, q + 1, :)/max(tot%snap(k, 1, :), tiny(1.0_dp)) - &
                    (tot%snap(k, q, :)/max(tot%snap(k, 1, :), tiny(1.0_dp)))**2
                res%snapshot(k, q + 1) = sum(tot%snap(k, q + 1, :))/sum(tot%snap(k, 1, :)) &
                    - res%snapshot(k, q)**2
                res%snapshot_se(k, q + 1) = sqrt(sum((est - res%snapshot(k, q + 1))**2)/ &
                    (nb*(nb - 1.0_dp)))
            end do
            do j = 0, zn
                est = tot%snapz(k, j, :)/max(tot%snap(k, 1, :), tiny(1.0_dp))
                res%charge_fraction(k, j) = sum(tot%snapz(k, j, :))/sum(tot%snap(k, 1, :))
                res%charge_fraction_se(k, j) = sqrt(sum((est - res%charge_fraction(k, j))**2)/ &
                    (nb*(nb - 1.0_dp)))
            end do
        end do
        ! generations
        allocate (res%generation(0:cfg%max_generation))
        res%generation(0) = res%launched
        res%generation(1:) = sum(tot%gen, dim=2)
        if (res%launched + res%sputtered > 0) res%multiplication = res%sputtered/(res%launched + res%sputtered)
        res%status = IMP_OK
        res%impact_energy = cfg%impact_energy
        if (res%out_of_range > 0) res%status = IMP_DATA_RANGE
        if (sum(tot%runaway) > 0) res%status = IMP_NO_STEADY_STATE
    end subroutine finish

    ! Flux density, mean velocity and parallel temperature per bin and charge
    ! state from the batch sums of w h, w h v_b and w h v_b^2 (volume dv of a
    ! bin). The standard errors of the ratios u = A/B and T = m_z (C/B - u^2)
    ! are those of their linearisations in the batch sums.
    subroutine velocity_moments(cfg, tot, zn, dv, res)
        type(imp_config_t), intent(in) :: cfg
        type(acc_t), intent(in) :: tot
        integer, intent(in) :: zn
        real(dp), intent(in) :: dv
        type(imp_result_t), intent(inout) :: res
        real(dp) :: a, b, c, u, mz, m, mse, r(cfg%batches), dt_dw, dt_dwv, dt_dwv2
        integer :: i, j, k, nb
        nb = cfg%batches
        mz = cfg%m_z*amu_si
        allocate (res%flux, res%flux_se, res%velocity, res%velocity_se, res%temperature, &
            res%temperature_se, mold=res%density)
        res%velocity = 0; res%velocity_se = 0; res%temperature = 0; res%temperature_se = 0
        do k = 0, zn
            do j = 1, size(res%density, 2)
                do i = 1, size(res%density, 1)
                    call batch_stats(tot%vel(i, j, k, :), nb, m, mse)
                    res%flux(i, j, k) = m/dv; res%flux_se(i, j, k) = mse/dv
                    b = sum(tot%dens(i, j, k, :))
                    if (.not. b > 0) cycle
                    a = sum(tot%vel(i, j, k, :)); c = sum(tot%vsq(i, j, k, :))
                    u = a/b
                    res%velocity(i, j, k) = u
                    r = (tot%vel(i, j, k, :) - u*tot%dens(i, j, k, :))/b
                    res%velocity_se(i, j, k) = sqrt(nb*sum((r - sum(r)/nb)**2)/(nb - 1.0_dp))
                    call impurity_kinetic_temperature(mz, b, a, c, qe, res%temperature(i, j, k), &
                        dt_dw, dt_dwv, dt_dwv2)
                    r = dt_dw*tot%dens(i, j, k, :) + dt_dwv*tot%vel(i, j, k, :) + &
                        dt_dwv2*tot%vsq(i, j, k, :)
                    res%temperature_se(i, j, k) = sqrt(nb*sum((r - sum(r)/nb)**2)/(nb - 1.0_dp))
                end do
            end do
        end do
    end subroutine velocity_moments
end module milca_edge_impurity_mc
