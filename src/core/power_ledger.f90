module milca_power_ledger
    !! One account of the energy, power, particles and reactions of a plasma
    !! (docs/power-ledger.md). Every quantity has one definition and one name. The balances are
    !! rows of a matrix over the entries, and powers, times and gains that exist in several
    !! conventions are quotients of two such rows, one entry per convention.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    implicit none
    private
    public :: power_ledger_t, quantity_t, entry_t, entry_of, entry_find, balance_row, balance_name
    public :: reaction, particle, density_averages, at_two_thirds
    public :: operator(/), operator(-)

    ! Energies [MJ]
    integer, parameter, public :: W_THERMAL = 1, W_FAST = 2, W_DIAMAGNETIC = 3
    ! Power from outside [MW]
    integer, parameter, public :: P_BEAM = 4, P_ELECTRON_CYCLOTRON = 5, P_ION_CYCLOTRON = 6, &
        P_OTHER = 7, P_OHMIC = 8, P_SHINE = 9, P_MISSED = 10, P_UNABSORBED = 11, &
        P_FAST_BORN = 12, P_DIRECT = 13
    ! Power of the fast ions [MW]
    integer, parameter, public :: P_PROMPT = 14, P_COLLISIONAL = 15, P_EXCHANGE = 16, &
        P_FAST_LOST = 17, P_TO_ELECTRONS = 18, P_TO_IONS = 19, P_THERMALISED = 20, DW_FAST = 21
    ! Power of the thermal plasma [MW]
    integer, parameter, public :: P_BREMSSTRAHLUNG = 22, P_LINE = 23, P_SYNCHROTRON = 24, &
        P_RADIATED = 25, P_ATOMS = 26, P_TRANSPORT = 27, DW_THERMAL = 28, DW_DIAMAGNETIC = 29
    ! Fusion [MW]
    integer, parameter, public :: P_FUSION = 30, P_CHARGED = 31, P_NEUTRON = 32, &
        P_CHARGED_THERMAL = 33
    ! Loss power in its conventions [MW], calculated
    integer, parameter, public :: LOSS_THERMAL = 34, LOSS_REDUCED = 35, LOSS_CONFINED = 36, &
        LOSS_INPUT = 37, LOSS_ABSORBED = 38, LOSS_DIAMAGNETIC = 39
    ! Energy confinement time in its conventions [s], calculated
    integer, parameter, public :: TAU_THERMAL = 40, TAU_REDUCED = 41, TAU_INPUT = 42, &
        TAU_ABSORBED = 43, TAU_DIAMAGNETIC = 44, TAU_CONFINED = 45
    ! Gain with each denominator, calculated
    integer, parameter, public :: GAIN_AUXILIARY = 46, GAIN_INPUT = 47, GAIN_ABSORBED = 48, &
        GAIN_STEADY = 49, GAIN_THERMAL = 50
    integer, parameter, public :: NEUTRON_RATE = 51
    ! Electron density [m^-3]
    integer, parameter, public :: DENSITY_LINE = 52, DENSITY_CHORD = 53, DENSITY_VOLUME = 54, &
        DENSITY_CENTRE = 55
    ! Shape of the plasma
    integer, parameter, public :: MINOR_VOLUME = 56, MINOR_FLUX = 57, MINOR_WIDTH = 58, &
        ELONGATION_VOLUME = 59, ELONGATION_HEIGHT = 60, IOTA_VACUUM = 61, IOTA_PLASMA = 62
    ! Measured or calculated confinement time over that of a law
    integer, parameter, public :: FACTOR_IPB98 = 63, FACTOR_IPB98_REDUCED = 64, &
        FACTOR_ISS95 = 65, FACTOR_ISS04 = 66, FACTOR_CONFIGURATION = 67
    ! Sums whose parts are not known, see ORIGIN_CONTAINED
    integer, parameter, public :: W_TOTAL = 68, DW_TOTAL = 69, P_FAST_HEAT = 70

    !> Reactions D(t,n)4He, D(d,n)3He, D(d,p)T, 3He(d,p)4He and the origin of the reacting pair
    integer, parameter, public :: CHANNEL_DT = 1, CHANNEL_DDN = 2, CHANNEL_DDP = 3, &
        CHANNEL_DHE3 = 4, channels = 4
    integer, parameter, public :: PAIR_THERMAL = 1, PAIR_BEAM_TARGET = 2, PAIR_BEAM_BEAM = 3, &
        pairs = 3
    !> Ions and the terms of their balance, fuelled: atoms, pellets and what the wall returns
    integer, parameter, public :: ION_H = 1, ION_D = 2, ION_T = 3, ION_HE3 = 4, &
        ION_HE4 = 5, ions = 5
    integer, parameter, public :: FLOW_FUELLED = 1, FLOW_INJECTED = 2, FLOW_BORN = 3, &
        FLOW_BURNT = 4, FLOW_LOST = 5, &
        FLOW_RATE = 6, flows = 6
    integer, parameter :: single = 70, first_particle = single + channels*pairs
    integer, parameter, public :: entries = first_particle + ions*flows

    !> Where a value comes from. A remainder closes a balance by construction, so that this
    !! balance tests nothing. Neglected counts as zero, and so does a part contained in the sum of
    !! container_of. What treats the part unlike the sum is then not known.
    integer, parameter, public :: ORIGIN_UNKNOWN = 0, ORIGIN_GIVEN = 1, ORIGIN_CALCULATED = 2, &
        ORIGIN_REMAINDER = 3, &
        ORIGIN_NEGLECTED = 4, ORIGIN_CONTAINED = 5
    character(10), parameter, public :: origin_name(0:5) = [character(10) :: 'unknown', 'given', &
        'calculated', 'remainder', 'neglected', 'contained']

    integer, parameter, public :: BALANCE_EXTERNAL = 1, BALANCE_FAST = 2, BALANCE_THERMAL = 3, &
        BALANCE_FUSION = 4, BALANCE_CHARGED = 5, BALANCE_NEUTRON = 6, balances = 6 + 3*ions
    !> Open: a value is missing. Trivial: one of the values is the remainder of this balance, the
    !> first complete one that holds it
    integer, parameter, public :: VERDICT_CLOSED = 0, VERDICT_VIOLATED = 1, VERDICT_OPEN = 2, &
        VERDICT_TRIVIAL = 3

    !> Energy of a reaction in MeV, all and of its neutron, from the atomic masses and the recoil of
    !! two bodies at rest before. The D-T neutron has the customary 14.07 MeV of the other modules,
    !! the masses give 14.03, so that alpha particles get 3.52 instead of 3.56 MeV
    real(dp), parameter, public :: reaction_energy(channels) = [17.59_dp, 3.269_dp, 4.033_dp, &
        18.353_dp]
    real(dp), parameter, public :: neutron_energy(channels) = [14.07_dp, 2.449_dp, 0.0_dp, 0.0_dp]
    !> Entries that LOSS_REDUCED defines, and with it the share of the line radiation
    integer, parameter :: shared(*) = [LOSS_REDUCED, TAU_REDUCED, FACTOR_IPB98_REDUCED]
    !> Nuclei per reaction used up and made, (ion, reaction)
    integer, parameter :: used(ions, channels) = reshape([0, 1, 1, 0, 0, 0, 2, 0, 0, 0, &
        0, 2, 0, 0, 0, 0, 1, 0, 1, 0], [ions, channels])
    integer, parameter :: made(ions, channels) = reshape([0, 0, 0, 0, 1, 0, 0, 0, 1, 0, &
        1, 0, 1, 0, 0, 1, 0, 0, 0, 1], [ions, channels])
    integer, parameter :: neutrons(channels) = [1, 1, 0, 0]
    real(dp), parameter :: mev = 1.602176634e-19_dp !! 1 MeV in MJ

    type :: entry_t
        character(24) :: name = ''
        character(8) :: unit = ''
        character(16) :: group = '' !! quantities that differ by their definition alone
        character(120) :: text = ''
    end type entry_t

    type :: quantity_t
        !! Value that keeps its definition. Quotient and difference of unlike ones stop.
        real(dp) :: value = 0
        integer :: entry = 0
        real(dp) :: boundary = 1
        real(dp) :: line_share = 0 !! Of the ledger if the definition of the entry holds it
    end type quantity_t

    type :: power_ledger_t
        character(80) :: title = ''
        real(dp) :: value(entries) = 0
        integer :: origin(entries) = ORIGIN_UNKNOWN
        real(dp) :: line_share = 1.0_dp/3
            !! Share of the line radiation that LOSS_REDUCED leaves out
        real(dp) :: boundary = 1
            !! Root of the normalised toroidal flux of the surface around the account. Below 1 the
            !! energies and powers are those inside of it
    contains
        procedure :: set => ledger_set
        procedure :: no_beam => ledger_no_beam
        procedure :: set_thermal => ledger_set_thermal
        procedure :: get => ledger_get
        procedure :: derive => ledger_derive
        procedure :: change => ledger_change
        procedure :: balance => ledger_balance
        procedure :: closes => ledger_closes
        procedure :: write => ledger_write
        procedure :: read => ledger_read
    end type power_ledger_t

    interface operator(/)
        module procedure quotient
    end interface
    interface operator(-)
        module procedure difference
    end interface

contains

    elemental integer function reaction(channel, pair) result(at)
        !! Entry of the rate of a reaction [1/s]
        integer, intent(in) :: channel, pair
        at = single + (channel - 1)*pairs + pair
    end function reaction

    elemental integer function particle(ion, flow) result(at)
        !! Entry of a term of the particle balance [1/s]
        integer, intent(in) :: ion, flow
        at = first_particle + (ion - 1)*flows + flow
    end function particle

    pure function entry_of(at) result(e)
        integer, intent(in) :: at
        type(entry_t) :: e
        character(5), parameter :: channel(channels) = [character(5) :: 'dt', 'dd_n', 'dd_p', &
            'dhe3'], ion(ions) = [character(5) :: 'h', 'd', 't', 'he3', 'he4']
        character(11), parameter :: pair(pairs) = [character(11) :: 'thermal', 'beam_target', &
            'beam_beam'], flow(flows) = [character(11) :: 'fuelled', 'injected', 'born', 'burnt', &
            'lost', 'rate']
        integer :: k
        if (at > first_particle) then
            k = at - first_particle - 1
            e = entry_t(trim(ion(k/flows + 1))//'_'//flow(mod(k, flows) + 1), 's^-1', '', &
                'ions of this kind, electrons not counted')
            return
        else if (at > single) then
            k = at - single - 1
            e = entry_t(trim(channel(k/pairs + 1))//'_'//pair(mod(k, pairs) + 1), 's^-1', '', &
                'reactions in the plasma')
            return
        end if
        select case (at)
        case (W_THERMAL)
            e = entry_t('w_thermal', 'MJ', 'energy', '3/2 of the pressure of all thermal species')
        case (W_FAST)
            e = entry_t('w_fast', 'MJ', 'energy', 'kinetic energy of fast ions, all directions')
        case (W_DIAMAGNETIC)
            e = entry_t('w_diamagnetic', 'MJ', 'energy', &
                '3/2 of the perpendicular pressure: w_thermal + 3/2 of that of the fast ions')
        case (P_BEAM)
            e = entry_t('p_beam', 'MW', '', 'neutral beams at the entrance of the vessel')
        case (P_ELECTRON_CYCLOTRON)
            e = entry_t('p_electron_cyclotron', 'MW', '', 'waves leaving their launchers')
        case (P_ION_CYCLOTRON)
            e = entry_t('p_ion_cyclotron', 'MW', '', 'waves leaving their antennas')
        case (P_OTHER)
            e = entry_t('p_other', 'MW', '', 'other heating from outside')
        case (P_OHMIC)
            e = entry_t('p_ohmic', 'MW', '', 'j.E of the plasma current')
        case (P_SHINE)
            e = entry_t('p_shine', 'MW', '', 'beam that crossed the plasma')
        case (P_MISSED)
            e = entry_t('p_missed', 'MW', '', 'beam on a path outside of the plasma')
        case (P_UNABSORBED)
            e = entry_t('p_unabsorbed', 'MW', '', 'waves not absorbed by the plasma')
        case (P_FAST_BORN)
            e = entry_t('p_fast_born', 'MW', '', 'external power given to ions above the thermal')
        case (P_DIRECT)
            e = entry_t('p_direct', 'MW', '', 'external power given to thermal electrons and ions')
        case (P_PROMPT)
            e = entry_t('p_prompt', 'MW', '', 'fast ions lost on their first orbit')
        case (P_COLLISIONAL)
            e = entry_t('p_collisional', 'MW', '', 'fast ions lost later along their orbits')
        case (P_EXCHANGE)
            e = entry_t('p_exchange', 'MW', '', 'fast ions lost by charge exchange')
        case (P_FAST_LOST)
            e = entry_t('p_fast_lost', 'MW', '', &
                'fast ions lost, not split into prompt, collisional and exchange')
        case (P_TO_ELECTRONS)
            e = entry_t('p_to_electrons', 'MW', '', 'from fast ions to electrons')
        case (P_TO_IONS)
            e = entry_t('p_to_ions', 'MW', '', 'from fast ions to thermal ions')
        case (P_THERMALISED)
            e = entry_t('p_thermalised', 'MW', '', 'energy of fast ions when they become thermal')
        case (DW_FAST)
            e = entry_t('dw_fast', 'MW', '', 'd(w_fast)/dt')
        case (P_BREMSSTRAHLUNG)
            e = entry_t('p_bremsstrahlung', 'MW', '', 'inside of the separatrix')
        case (P_LINE)
            e = entry_t('p_line', 'MW', '', 'line radiation inside of the separatrix')
        case (P_SYNCHROTRON)
            e = entry_t('p_synchrotron', 'MW', '', 'after reflection at the wall')
        case (P_RADIATED)
            e = entry_t('p_radiated', 'MW', '', &
                'inside of the separatrix, not split into the three parts')
        case (P_ATOMS)
            e = entry_t('p_atoms', 'MW', '', 'thermal plasma to atoms, ionisation included')
        case (P_TRANSPORT)
            e = entry_t('p_transport', 'MW', 'loss power', &
                'conducted and convected through the boundary')
        case (DW_THERMAL)
            e = entry_t('dw_thermal', 'MW', '', 'd(w_thermal)/dt')
        case (DW_DIAMAGNETIC)
            e = entry_t('dw_diamagnetic', 'MW', '', 'd(w_diamagnetic)/dt')
        case (P_FUSION)
            e = entry_t('p_fusion', 'MW', '', 'all reactions, without reactions in the blanket')
        case (P_CHARGED)
            e = entry_t('p_charged', 'MW', '', 'charged products of all reactions at birth')
        case (P_NEUTRON)
            e = entry_t('p_neutron', 'MW', '', 'neutrons of all reactions')
        case (P_CHARGED_THERMAL)
            e = entry_t('p_charged_thermal', 'MW', '', &
                'heat to the thermal plasma by the products of thermal reactions')
        case (LOSS_THERMAL)
            e = entry_t('loss_thermal', 'MW', 'loss power', 'heat to the thermal plasma ' &
                //'- dw_thermal. Radiation stays in. ITPA database, IPB98, ITPA20')
        case (LOSS_REDUCED)
            e = entry_t('loss_reduced', 'MW', 'loss power', 'loss_thermal - bremsstrahlung ' &
                //'- synchrotron - line_share of the line radiation. ITER design')
        case (LOSS_CONFINED)
            e = entry_t('loss_confined', 'MW', 'loss power', 'absorbed + ohmic + charged ' &
                //'- dw_thermal - dw_fast. Fast ions lost count as loss of the plasma')
        case (LOSS_INPUT)
            e = entry_t('loss_input', 'MW', 'loss power', 'launched + ohmic - dw_thermal ' &
                //'- dw_fast, shine-through and fusion products not counted. TFTR')
        case (LOSS_ABSORBED)
            e = entry_t('loss_absorbed', 'MW', 'loss power', &
                'absorbed + ohmic + charged, dW/dt not subtracted. ISS95, ISS04')
        case (LOSS_DIAMAGNETIC)
            e = entry_t('loss_diamagnetic', 'MW', 'loss power', 'absorbed + ohmic + charged ' &
                //'- charge exchange - dw_diamagnetic. Orbit losses stay in. JET')
        case (TAU_THERMAL)
            e = entry_t('tau_thermal', 's', 'confinement', 'w_thermal/loss_thermal. ITPA')
        case (TAU_REDUCED)
            e = entry_t('tau_reduced', 's', 'confinement', 'w_thermal/loss_reduced. ITER design')
        case (TAU_INPUT)
            e = entry_t('tau_input', 's', 'confinement', '(w_thermal + w_fast)/loss_input. TFTR')
        case (TAU_ABSORBED)
            e = entry_t('tau_absorbed', 's', 'confinement', &
                'w_diamagnetic/loss_absorbed. ISS95, ISS04')
        case (TAU_DIAMAGNETIC)
            e = entry_t('tau_diamagnetic', 's', 'confinement', &
                'w_diamagnetic/loss_diamagnetic. JET')
        case (TAU_CONFINED)
            e = entry_t('tau_confined', 's', 'confinement', 'w_diamagnetic/loss_confined. W7-X')
        case (GAIN_AUXILIARY)
            e = entry_t('gain_auxiliary', '1', 'gain', &
                'p_fusion over launched power without ohmic. ITER, Q_sci')
        case (GAIN_INPUT)
            e = entry_t('gain_input', '1', 'gain', &
                'p_fusion over launched and ohmic power. Q_in of JET')
        case (GAIN_ABSORBED)
            e = entry_t('gain_absorbed', '1', 'gain', &
                'p_fusion over absorbed power without ohmic. Q_fuel')
        case (GAIN_STEADY)
            e = entry_t('gain_steady', '1', 'gain', 'p_fusion over absorbed + ohmic ' &
                //'- dw_thermal - dw_fast. Q_tot of JET')
        case (GAIN_THERMAL)
            e = entry_t('gain_thermal', '1', 'gain', 'power of thermal reactions over ' &
                //'loss_thermal - p_charged_thermal. Q_th of JET')
        case (NEUTRON_RATE)
            e = entry_t('neutron_rate', 's^-1', '', 'neutrons of all reactions')
        case (DENSITY_LINE)
            e = entry_t('density_line', 'm^-3', 'density', &
                'electrons, mean over the minor radius rho')
        case (DENSITY_CHORD)
            e = entry_t('density_chord', 'm^-3', 'density', &
                'electrons, mean over the chord of an interferometer')
        case (DENSITY_VOLUME)
            e = entry_t('density_volume', 'm^-3', 'density', 'electrons, mean over the volume')
        case (DENSITY_CENTRE)
            e = entry_t('density_centre', 'm^-3', 'density', 'electrons on the axis')
        case (MINOR_VOLUME)
            e = entry_t('minor_volume', 'm', 'minor radius', 'sqrt(V/(2 pi^2 R))')
        case (MINOR_FLUX)
            e = entry_t('minor_flux', 'm', 'minor radius', 'sqrt(toroidal flux/(pi B))')
        case (MINOR_WIDTH)
            e = entry_t('minor_width', 'm', 'minor radius', 'half of the width in the midplane')
        case (ELONGATION_VOLUME)
            e = entry_t('elongation_volume', '1', 'elongation', &
                'V/(2 pi^2 R minor_width^2). IPB98, ITPA20')
        case (ELONGATION_HEIGHT)
            e = entry_t('elongation_height', '1', 'elongation', 'height over width')
        case (IOTA_VACUUM)
            e = entry_t('iota_vacuum', '1', 'transform', &
                'at 2/3 of the minor radius, field of the coils alone')
        case (IOTA_PLASMA)
            e = entry_t('iota_plasma', '1', 'transform', &
                'at 2/3 of the minor radius, equilibrium with pressure and current')
        case (FACTOR_IPB98)
            e = entry_t('factor_ipb98', '1', 'factor', 'tau_thermal over IPB98(y,2) at ' &
                //'loss_thermal, density_chord, elongation_volume')
        case (FACTOR_IPB98_REDUCED)
            e = entry_t('factor_ipb98_reduced', '1', 'factor', 'tau_reduced over IPB98(y,2) ' &
                //'at loss_reduced. ITER design')
        case (FACTOR_ISS95)
            e = entry_t('factor_iss95', '1', 'factor', 'tau_confined of a state over ISS95 at ' &
                //'loss_confined')
        case (FACTOR_ISS04)
            e = entry_t('factor_iss04', '1', 'factor', 'tau_confined of a state over ISS04 at ' &
                //'loss_confined. f_ren of W7-X')
        case (FACTOR_CONFIGURATION)
            e = entry_t('factor_configuration', '1', 'factor', &
                'f_ren: mean of a configuration over ISS95, 1 for W7-AS with limiter')
        case (W_TOTAL)
            e = entry_t('w_total', 'MJ', 'energy', 'w_thermal + w_fast if they are not split')
        case (DW_TOTAL)
            e = entry_t('dw_total', 'MW', '', 'd(w_total)/dt')
        case (P_FAST_HEAT)
            e = entry_t('p_fast_heat', 'MW', '', 'fast ions to the thermal plasma, not ' &
                //'split into electrons, ions and thermalised')
        end select
    end function entry_of

    pure integer function entry_find(name) result(at)
        !! Entry with this name, 0 if there is none
        character(*), intent(in) :: name
        type(entry_t) :: e
        do at = 1, entries
            e = entry_of(at)
            if (e%name == name) return
        end do
        at = 0
    end function entry_find

    pure subroutine ledger_no_beam(self)
        !! Steady plasma with heat to the thermal electrons and ions only, in which D and T react
        class(power_ledger_t), intent(inout) :: self
        integer :: at(21), channel, k
        at(:11) = [P_BEAM, P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON, P_SHINE, P_MISSED, P_UNABSORBED, &
            P_FAST_BORN, P_ATOMS, W_FAST, reaction(CHANNEL_DT, PAIR_BEAM_TARGET), &
            reaction(CHANNEL_DT, PAIR_BEAM_BEAM)]
        at(12:20) = [((reaction(channel, k), k=1, pairs), channel=CHANNEL_DDN, CHANNEL_DHE3)]
        at(21) = particle(ION_HE4, FLOW_INJECTED)
        self%value(at) = 0; self%origin(at) = ORIGIN_NEGLECTED
        at(:3) = [DW_THERMAL, DW_FAST, DW_DIAMAGNETIC]
        self%value(at(:3)) = 0; self%origin(at(:3)) = ORIGIN_GIVEN
    end subroutine ledger_no_beam

    pure subroutine ledger_set_thermal(self, rate, all_channels)
        !! Thermal reactions [1/s] with the nuclei that they use and make. Without all_channels only
        !! D and T are known to react and the other channels keep their origin
        class(power_ledger_t), intent(inout) :: self
        real(dp), intent(in) :: rate(channels)
        logical, intent(in) :: all_channels
        integer :: k, ion
        do k = 1, merge(channels, 1, all_channels)
            call self%set(reaction(k, PAIR_THERMAL), rate(k))
        end do
        do ion = 1, ions
            if (.not. all_channels .and. all(used(ion, :1) + made(ion, :1) == 0)) cycle
            call self%set(particle(ion, FLOW_BURNT), dot_product(rate, real(used(ion, :), dp)))
            call self%set(particle(ion, FLOW_BORN), dot_product(rate, real(made(ion, :), dp)))
        end do
    end subroutine ledger_set_thermal

    pure integer function container_of(at) result(sum_)
        !! Entry that holds the sum if this part of it is not known, 0 if there is none
        integer, intent(in) :: at
        select case (at)
        case (P_BREMSSTRAHLUNG, P_LINE, P_SYNCHROTRON); sum_ = P_RADIATED
        case (P_PROMPT, P_COLLISIONAL, P_EXCHANGE); sum_ = P_FAST_LOST
        case (P_TO_ELECTRONS, P_TO_IONS, P_THERMALISED); sum_ = P_FAST_HEAT
        case (W_THERMAL, W_FAST); sum_ = W_TOTAL
        case (DW_THERMAL, DW_FAST); sum_ = DW_TOTAL
        case default; sum_ = 0
        end select
    end function container_of

    pure function lacking(self, row) result(lacks)
        !! Entries without which row.value is not known. A sum that is unknown is none: its parts
        !! are looked at instead.
        class(power_ledger_t), intent(in) :: self
        real(dp), intent(in) :: row(entries)
        logical :: lacks(entries)
        integer :: at, within
        lacks = abs(row) > 0 .and. self%origin == ORIGIN_UNKNOWN
        lacks([P_RADIATED, P_FAST_LOST, P_FAST_HEAT, W_TOTAL, DW_TOTAL]) = .false.
        do at = 1, entries
            if (.not. abs(row(at)) > 0 .or. self%origin(at) /= ORIGIN_CONTAINED) cycle
            within = container_of(at)
            lacks(at) = within == 0
            if (within > 0) lacks(at) = abs(row(within) - row(at)) > 0 .or. &
                self%origin(within) == ORIGIN_UNKNOWN
        end do
    end function lacking

    pure function unit_row(at, factor) result(row)
        integer, intent(in) :: at(:)
        real(dp), intent(in) :: factor
        real(dp) :: row(entries)
        row = 0; row(at) = factor
    end function unit_row

    pure function balance_row(k) result(row)
        !! Sources count as +1, losses as -1, so that row.value = 0
        integer, intent(in) :: k
        real(dp) :: row(entries)
        integer :: ion, channel
        row = 0
        select case (k)
        case (BALANCE_EXTERNAL)
            row([P_BEAM, P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON, P_OTHER]) = 1
            row([P_SHINE, P_MISSED, P_UNABSORBED, P_FAST_BORN, P_DIRECT]) = -1
        case (BALANCE_FAST)
            row([P_FAST_BORN, P_CHARGED]) = 1
            row([P_PROMPT, P_COLLISIONAL, P_EXCHANGE, P_FAST_LOST, P_TO_ELECTRONS, P_TO_IONS, &
                P_THERMALISED, P_FAST_HEAT, DW_FAST]) = -1
        case (BALANCE_THERMAL)
            row = heat_row()
            row([P_BREMSSTRAHLUNG, P_LINE, P_SYNCHROTRON, P_RADIATED, P_ATOMS, P_TRANSPORT, &
                DW_THERMAL]) = -1
        case (BALANCE_FUSION)
            row([P_CHARGED, P_NEUTRON]) = 1; row(P_FUSION) = -1
        case (BALANCE_CHARGED)
            row = reaction_row(mev*(reaction_energy - neutron_energy)); row(P_CHARGED) = -1
        case (BALANCE_NEUTRON)
            row = reaction_row(mev*neutron_energy); row(P_NEUTRON) = -1
        case default
            ion = (k - BALANCE_NEUTRON - 1)/3 + 1
            select case (mod(k - BALANCE_NEUTRON - 1, 3))
            case (0)
                row([particle(ion, FLOW_FUELLED), particle(ion, FLOW_INJECTED), particle(ion, &
                    FLOW_BORN)]) = 1
                row([particle(ion, FLOW_BURNT), particle(ion, FLOW_LOST), particle(ion, &
                    FLOW_RATE)]) = -1
            case (1)
                row = reaction_row([(real(made(ion, channel), dp), channel=1, channels)])
                row(particle(ion, FLOW_BORN)) = -1
            case (2)
                row = reaction_row([(real(used(ion, channel), dp), channel=1, channels)])
                row(particle(ion, FLOW_BURNT)) = -1
            end select
        end select
    end function balance_row

    pure function balance_name(k) result(name)
        integer, intent(in) :: k
        character(24) :: name
        character(8), parameter :: energy(6) = [character(8) :: 'external', 'fast', 'thermal', &
            'fusion', 'charged', 'neutron'], part(3) = [character(8) :: '', ' born', ' burnt']
        character(4), parameter :: ion(ions) = [character(4) :: 'H', 'D', 'T', 'He-3', 'He-4']
        if (k <= 6) then
            name = energy(k)
        else
            name = trim(ion((k - 7)/3 + 1))//trim(part(mod(k - 7, 3) + 1))
        end if
    end function balance_name

    pure function reaction_row(weight) result(row)
        real(dp), intent(in) :: weight(channels)
        real(dp) :: row(entries)
        integer :: channel, pair
        row = 0
        do channel = 1, channels
            row([(reaction(channel, pair), pair=1, pairs)]) = weight(channel)
        end do
    end function reaction_row

    pure function heat_row() result(row)
        !! Heat to the thermal plasma
        real(dp) :: row(entries)
        row = unit_row([P_DIRECT, P_OHMIC, P_TO_ELECTRONS, P_TO_IONS, P_THERMALISED, &
            P_FAST_HEAT], 1.0_dp)
    end function heat_row

    pure subroutine derived_rows(at, line_share, above, below)
        !! Entry at = (above.value)/(below.value), or above.value if below = 0
        integer, intent(in) :: at
        real(dp), intent(in) :: line_share
        real(dp), intent(out) :: above(entries), below(entries)
        real(dp) :: launched(entries), absorbed(entries)
        integer :: channel
        launched = unit_row([P_BEAM, P_ELECTRON_CYCLOTRON, P_ION_CYCLOTRON, P_OTHER], 1.0_dp)
        absorbed = launched - unit_row([P_SHINE, P_MISSED, P_UNABSORBED], 1.0_dp)
        above = 0; below = 0
        select case (at)
        case (LOSS_THERMAL); above = loss(LOSS_THERMAL)
        case (LOSS_REDUCED); above = loss(LOSS_REDUCED)
        case (LOSS_CONFINED); above = loss(LOSS_CONFINED)
        case (LOSS_INPUT); above = loss(LOSS_INPUT)
        case (LOSS_ABSORBED); above = loss(LOSS_ABSORBED)
        case (LOSS_DIAMAGNETIC); above = loss(LOSS_DIAMAGNETIC)
        case (TAU_THERMAL)
            above(W_THERMAL) = 1; below = loss(LOSS_THERMAL)
        case (TAU_REDUCED)
            above(W_THERMAL) = 1; below = loss(LOSS_REDUCED)
        case (TAU_INPUT)
            above([W_THERMAL, W_FAST, W_TOTAL]) = 1; below = loss(LOSS_INPUT)
        case (TAU_ABSORBED)
            above(W_DIAMAGNETIC) = 1; below = loss(LOSS_ABSORBED)
        case (TAU_DIAMAGNETIC)
            above(W_DIAMAGNETIC) = 1; below = loss(LOSS_DIAMAGNETIC)
        case (TAU_CONFINED)
            above(W_DIAMAGNETIC) = 1; below = loss(LOSS_CONFINED)
        case (GAIN_AUXILIARY)
            above(P_FUSION) = 1; below = launched
        case (GAIN_INPUT)
            above(P_FUSION) = 1; below = launched; below(P_OHMIC) = 1
        case (GAIN_ABSORBED)
            above(P_FUSION) = 1; below = absorbed
        case (GAIN_STEADY)
            above(P_FUSION) = 1; below = loss(LOSS_CONFINED); below(P_CHARGED) = 0
        case (GAIN_THERMAL)
            above(reaction([(channel, channel=1, channels)], PAIR_THERMAL)) = mev*reaction_energy
            below = loss(LOSS_THERMAL); below(P_CHARGED_THERMAL) = -1
        case (NEUTRON_RATE)
            above = reaction_row(real(neutrons, dp))
        end select
    contains
        pure function loss(which) result(row)
            integer, intent(in) :: which
            real(dp) :: row(entries)
            select case (which)
            case (LOSS_THERMAL, LOSS_REDUCED)
                row = heat_row(); row(DW_THERMAL) = -1
                if (which == LOSS_THERMAL) return
                row([P_BREMSSTRAHLUNG, P_SYNCHROTRON]) = -1; row(P_LINE) = -line_share
            case (LOSS_INPUT)
                row = launched; row(P_OHMIC) = 1
                row([DW_THERMAL, DW_FAST, DW_TOTAL]) = -1
            case default
                row = absorbed; row([P_OHMIC, P_CHARGED]) = 1
                if (which == LOSS_CONFINED) row([DW_THERMAL, DW_FAST, DW_TOTAL]) = -1
                if (which == LOSS_DIAMAGNETIC) row([P_EXCHANGE, DW_DIAMAGNETIC]) = -1
            end select
        end function loss
    end subroutine derived_rows

    pure subroutine ledger_set(self, at, value, origin)
        class(power_ledger_t), intent(inout) :: self
        integer, intent(in) :: at
        real(dp), intent(in) :: value
        integer, intent(in), optional :: origin !! calculated if absent
        self%value(at) = value; self%origin(at) = ORIGIN_CALCULATED
        if (present(origin)) self%origin(at) = origin
        if (any(self%origin(at) == [ORIGIN_UNKNOWN, ORIGIN_NEGLECTED, ORIGIN_CONTAINED])) &
            self%value(at) = 0
    end subroutine ledger_set

    function ledger_get(self, at) result(q)
        !! Value with its definition. An unknown one stops.
        class(power_ledger_t), intent(in) :: self
        integer, intent(in) :: at
        type(quantity_t) :: q
        type(entry_t) :: e
        if (self%origin(at) == ORIGIN_UNKNOWN) then
            e = entry_of(at)
            write (error_unit, '(a)') 'power ledger: '//trim(e%name)//' is unknown'
            error stop 1
        end if
        q = quantity_t(self%value(at), at, self%boundary)
        if (any(at == shared)) q%line_share = self%line_share
    end function ledger_get

    pure subroutine ledger_derive(self)
        !! Loss powers, confinement times, gains and neutrons for which all terms are known. A
        !! given value stays. One calculated earlier, of which a term is not known any more, goes.
        class(power_ledger_t), intent(inout) :: self
        real(dp) :: above(entries), below(entries), denominator
        logical :: found
        integer :: at
        do at = LOSS_THERMAL, NEUTRON_RATE
            call quotient_of(self, at, above, below, denominator, found)
            if (found) then
                call self%set(at, dot_product(above, self%value)/denominator)
            else if (self%origin(at) /= ORIGIN_GIVEN) then
                call self%set(at, 0.0_dp, ORIGIN_UNKNOWN)
            end if
        end do
    end subroutine ledger_derive

    pure subroutine quotient_of(self, at, above, below, denominator, found)
        !! found is F if a term is unknown or if nothing is lost, without which there is neither a
        !! gain nor a confinement time
        class(power_ledger_t), intent(in) :: self
        integer, intent(in) :: at
        real(dp), intent(out) :: above(entries), below(entries), denominator
        logical, intent(out) :: found
        call derived_rows(at, self%line_share, above, below)
        denominator = 1
        if (any(abs(below) > 0)) denominator = dot_product(below, self%value)
        found = denominator > 0 .and. self%origin(at) /= ORIGIN_GIVEN .and. &
            .not. (any(lacking(self, above)) .or. any(lacking(self, below)))
    end subroutine quotient_of

    pure function ledger_change(self, tangent) result(change)
        !! Changes of the derived entries for small changes of the others
        class(power_ledger_t), intent(in) :: self
        real(dp), intent(in) :: tangent(entries)
        real(dp) :: change(entries)
        real(dp) :: above(entries), below(entries), denominator
        logical :: found
        integer :: at
        change = tangent
        do at = LOSS_THERMAL, NEUTRON_RATE
            call quotient_of(self, at, above, below, denominator, found)
            if (found) change(at) = (dot_product(above, tangent) - self%value(at) &
                *dot_product(below, tangent))/denominator
        end do
    end function ledger_change

    pure subroutine ledger_balance(self, k, defect, relative, status, tolerance)
        !! Sources less losses, absolute and over the sum of all sources
        class(power_ledger_t), intent(in) :: self
        integer, intent(in) :: k
        real(dp), intent(out) :: defect, relative
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance !! 1e-12 if absent
        real(dp) :: term(entries), row(entries), limit
        logical :: free(entries)
        integer :: earlier
        limit = 1.0e-12_dp
        if (present(tolerance)) limit = tolerance
        row = balance_row(k); term = row*self%value
        defect = sum(term); relative = 0
        if (any(abs(term) > 0)) relative = defect/(sum(abs(term))/2)
        status = VERDICT_CLOSED
        if (.not. abs(relative) <= limit) status = VERDICT_VIOLATED
        if (status == VERDICT_CLOSED) then
            ! A remainder takes the freedom of one balance, so the next ones with it are tests
            free = abs(row) > 0 .and. self%origin == ORIGIN_REMAINDER
            do earlier = 1, k - 1
                if (.not. any(free)) exit
                row = balance_row(earlier)
                if (.not. any(lacking(self, row))) free = free .and. .not. abs(row) > 0
            end do
            if (any(free)) status = VERDICT_TRIVIAL
            row = balance_row(k)
        end if
        if (any(lacking(self, row))) status = VERDICT_OPEN
    end subroutine ledger_balance

    pure logical function ledger_closes(self, tolerance) result(closes)
        !! No balance with all of its terms is violated
        class(power_ledger_t), intent(in) :: self
        real(dp), intent(in), optional :: tolerance
        real(dp) :: defect, relative
        integer :: k, status
        closes = .true.
        do k = 1, balances
            call self%balance(k, defect, relative, status, tolerance)
            if (status == VERDICT_VIOLATED) closes = .false.
        end do
    end function ledger_closes

    subroutine ledger_write(self, unit, tolerance)
        !! One line per known entry: name, value, unit, origin. The balances follow as comments.
        class(power_ledger_t), intent(in) :: self
        integer, intent(in) :: unit
        real(dp), intent(in), optional :: tolerance
        character(8), parameter :: verdict(0:3) = [character(8) :: 'closed', 'VIOLATED', 'open', &
            'trivial']
        type(entry_t) :: e
        real(dp) :: defect, relative, row(entries)
        logical :: lacks(entries)
        integer :: at, k, status
        write (unit, '(a)') '# ledger '//trim(self%title)
        write (unit, '(a, es24.16e3)') 'line_share              ', self%line_share, &
            'boundary                ', self%boundary
        do at = 1, entries
            if (self%origin(at) == ORIGIN_UNKNOWN) cycle
            e = entry_of(at)
            write (unit, '(a24, es24.16e3, 2(1x, a))') e%name, self%value(at), e%unit, &
                trim(origin_name(self%origin(at)))
        end do
        write (unit, '(a)') '# balance: defect, over its sources, verdict, missing'
        do k = 1, balances
            row = balance_row(k)
            if (all(self%origin == ORIGIN_UNKNOWN .or. .not. abs(row) > 0)) cycle
            call self%balance(k, defect, relative, status, tolerance)
            lacks = lacking(self, row)
            write (unit, '(a, a12, 2es10.2, 1x, a)', advance='no') '# ', balance_name(k), &
                defect, relative, verdict(status)
            do at = 1, entries
                if (.not. lacks(at)) cycle
                e = entry_of(at)
                write (unit, '(1x, a)', advance='no') trim(e%name)
            end do
            write (unit, '(a)') ''
        end do
        write (unit, '(a)') '# end of ledger'
    end subroutine ledger_write

    subroutine ledger_read(self, unit, message)
        !! Reads what write has written and stops at its end. message is empty on success. An
        !! unknown name, another unit or origin and a repeated entry are errors.
        class(power_ledger_t), intent(out) :: self
        integer, intent(in) :: unit
        character(:), allocatable, intent(out) :: message
        character(256) :: line, name, unit_name, origin
        type(entry_t) :: e
        real(dp) :: value
        integer :: io, at, from
        logical :: started
        message = ''; started = .false.
        do
            read (unit, '(a)', iostat=io) line
            if (io /= 0) exit
            if (index(line, '# ledger ') == 1) then
                self%title = line(10:); started = .true.
                cycle
            end if
            ! The output of a program may stand around the ledger
            if (.not. started) cycle
            if (line == '# end of ledger') return
            if (line == '' .or. line(1:1) == '#') cycle
            if (index(line, 'line_share ') == 1) then
                read (line(11:), *, iostat=io) self%line_share
                if (io /= 0) message = trim(line)
            else if (index(line, 'boundary ') == 1) then
                read (line(9:), *, iostat=io) self%boundary
                if (io /= 0) message = trim(line)
            else
                unit_name = ''; origin = ''
                read (line, *, iostat=io) name, value, unit_name, origin
                if (io /= 0) then
                    message = trim(line)
                    return
                end if
                at = entry_find(trim(name))
                if (at == 0) then
                    message = trim(name)//' is no entry of the ledger'
                    return
                end if
                e = entry_of(at)
                from = findloc(origin_name, origin(:10), 1) - 1
                if (unit_name /= e%unit) message = trim(name)//' has the unit '//trim(e%unit)
                if (from < 0) message = trim(name)//': '//trim(origin)//' is no origin'
                if (self%origin(at) /= ORIGIN_UNKNOWN) message = trim(name)//' stands twice'
                if (message == '') call self%set(at, value, from)
            end if
            if (message /= '') return
        end do
        message = 'no end of the ledger'
        if (.not. started) message = 'no ledger'
    end subroutine ledger_read

    real(dp) function quotient(a, b) result(ratio)
        type(quantity_t), intent(in) :: a, b
        call require_same(a, b)
        ratio = a%value/b%value
    end function quotient

    real(dp) function difference(a, b) result(change)
        type(quantity_t), intent(in) :: a, b
        call require_same(a, b)
        change = a%value - b%value
    end function difference

    subroutine require_same(a, b)
        type(quantity_t), intent(in) :: a, b
        type(entry_t) :: e, f
        if (abs(a%boundary - b%boundary) > 1.0e-6_dp) then
            write (error_unit, '(a, 2f8.4)') 'power ledger: unlike boundaries', a%boundary, &
                b%boundary
            error stop 1
        end if
        if (abs(a%line_share - b%line_share) > 1.0e-3_dp .and. a%entry == b%entry) then
            write (error_unit, '(a, 2f8.4)') 'power ledger: unlike shares of the line radiation', &
                a%line_share, b%line_share
            error stop 1
        end if
        if (a%entry == b%entry .and. a%entry > 0) return
        e = entry_of(a%entry); f = entry_of(b%entry)
        write (error_unit, '(a)') 'power ledger: unlike definitions'
        write (error_unit, '(a)') '  '//trim(e%name)//': '//trim(e%text), &
            '  '//trim(f%name)//': '//trim(f%text)
        error stop 1
    end subroutine require_same

    pure subroutine density_averages(rho, density, volume, line, mean)
        !! Mean of a density over the minor radius and over the volume. Linear in rho between the
        !! nodes, which run from 0 to 1, volume: dV/drho at the nodes up to a factor. Simpson's
        !! rule integrates the product of two linear functions exactly.
        real(dp), intent(in) :: rho(:), density(:), volume(:)
        real(dp), intent(out) :: line, mean
        real(dp) :: step(size(rho) - 1), middle(size(rho) - 1), between(size(rho) - 1)
        integer :: n
        n = size(rho)
        step = rho(2:) - rho(:n - 1)
        middle = (density(2:) + density(:n - 1))/2; between = (volume(2:) + volume(:n - 1))/2
        line = sum(step*middle)/sum(step)
        mean = sum(step*(density(:n - 1)*volume(:n - 1) + 4*middle*between &
            + density(2:)*volume(2:)))/(6*sum(step*between))
    end subroutine density_averages

    pure real(dp) function at_two_thirds(rho, profile) result(value)
        !! Profile at 2/3 of the minor radius by the parabola through the nearest three nodes
        real(dp), intent(in) :: rho(:), profile(:)
        real(dp), parameter :: x = 2.0_dp/3
        integer :: k, i, j
        real(dp) :: weight
        k = min(max(minloc(abs(rho - x), 1), 2), size(rho) - 1)
        value = 0
        do i = k - 1, k + 1
            weight = 1
            do j = k - 1, k + 1
                if (j /= i) weight = weight*(x - rho(j))/(rho(i) - rho(j))
            end do
            value = value + weight*profile(i)
        end do
    end function at_two_thirds
end module milca_power_ledger
