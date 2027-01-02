module milca_operating_map
    !! Steady states of a burning plasma over density and temperature, their limits, the best of
    !! them and its derivatives (docs/operating-map.md). All laws come from the tables as one
    !! chain. A power law in the logarithms y of the quantities is linear,
    !!   y = middle + gain matmul delta,
    !! with the errors and changes delta. The state itself enters as changes of the quantities in
    !! STATE, so that a limit may depend on any of them.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_roots, only: root_brent, scalar_root_function_t
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_chain_case, only: chain_case_t
    use milca_fusion_channels, only: fuel_mixture_t, fuel_mixture, channels, isotopes, &
        channel_energy, channel_charged, channel_neutron, channel_helium
    use milca_fusion_reactivity_leaves, only: channel_rates, channel_rates_jvp
    use milca_knowledge, only: knowledge_t, name_length
    use milca_model_budget, only: model_budget_t
    use milca_model_chain, only: model_chain_t, given_t, NODE_GIVEN
    use milca_operating_map_leaves, only: profile_moments, profile_moments_jvp, &
        operating_balance, operating_balance_jvp
    use milca_operating_beams
    use milca_beam_fusion, only: fast_rule
    use milca_plasma_closures, only: bremsstrahlung_parts
    implicit none
    private
    public :: limit_t, map_options_t, moments_t, operating_t, operating_map_t, map_input
    public :: I_VOLUME, I_CONTENT, I_CHARGE, I_COOLING, I_CONFINED, I_SYNCHROTRON, I_OHMIC, &
        I_PEAK_N, I_FUEL

    character(name_length), parameter :: state(8) = [character(name_length) :: 'density', &
        'electron_temperature', 'heating_power', 'separatrix_power', 'neutron_power', &
        'fusion_power', 'stored_energy', 'beta']
    integer, parameter :: S_DENSITY = 1, S_TEMPERATURE = 2, S_HEATING = 3, S_SEPARATRIX = 4, &
        S_NEUTRON = 5, S_FUSION = 6, S_STORED = 7, S_BETA = 8
    character(name_length), parameter :: input(22) = [character(name_length) :: 'volume', &
        'magnetic_field', 'density_peaking', 'temperature_over_mean', 'temperature_ratio', &
        'impurity_concentration', 'impurity_charge', 'cooling_factor', 'helium_time_ratio', &
        'alpha_confined_fraction', 'synchrotron_power', 'confinement_time', 'auxiliary_power', &
        'ohmic_power', 'major_radius', 'minor_radius', 'hydrogen_amount', 'deuterium_amount', &
        'tritium_amount', 'helium3_amount', 'absorbed_beam_power', 'beam_energy']
    integer, parameter :: I_VOLUME = 1, I_FIELD = 2, I_PEAK_N = 3, I_PEAK_T = 4, I_RATIO = 5, &
        I_CONTENT = 6, I_CHARGE = 7, I_COOLING = 8, I_HELIUM = 9, I_CONFINED = 10, &
        I_SYNCHROTRON = 11, I_CONFINEMENT = 12, I_AUXILIARY = 13, I_OHMIC = 14, &
        I_FUEL(isotopes) = [17, 18, 19, 20], &
        I_BEAM_POWER = 21, I_BEAM_ENERGY = 22
    integer, parameter :: outputs = 10, nodes = 24, parameters = 29
    integer, parameter :: most = 50 !! passes of the iterations for laws that are no power laws
    real(dp), parameter :: mu0 = 1.25663706127e-6_dp, kev = 1.602176634e-16_dp

    type :: limit_t
        !! quantity <= share times bound, a quantity or the number value. least: >= instead
        character(name_length) :: quantity = '', bound = ''
        real(dp) :: value = 0, share = 1
        logical :: least = .false.
    end type limit_t

    type :: map_options_t
        real(dp) :: density(2) = [0.1_dp, 2.0_dp] !! range over the density of the case
        real(dp) :: temperature(2) = [1.0_dp, 40.0_dp] !! volume average [keV]
        integer :: points(2) = [60, 80]
        real(dp) :: line_share = 1
            !! Share of the line radiation that leaves before the heat counts in the confinement law
        real(dp) :: edge_temperature = 0, edge_density = 0 !! at the edge over the volume average
        real(dp) :: design_gain = 0, design_heating = 0 !! the installed heating if 0
        integer :: samples = 2000
        real(dp), allocatable :: size(:), field(:) !! factors of a scan
        real(dp) :: beam_shares(3, 3) = reshape([0, 0, 0, 1, 0, 0, 0, 0, 0]*1.0_dp, [3, 3])
            !! of the beam power at the full energy, a half and a third, for H, D and T
        real(dp) :: beam_width = 0.4_dp !! Gaussian births over the normalised minor radius
        character(256) :: profiles = ''
            !! Input of profile_transport for the second route, relative to the map's own file
    end type map_options_t

    type :: moments_t
        !! Volume averages over powers of the line averaged density: n, n T_e, n T_i,
        !! n^2 <sigma v>, bremsstrahlung at ions of Z_eff = 1, n^2, bremsstrahlung between
        !! electrons [W m^3], n^2 <sigma v> of D-D to neutrons and to protons and of D-He-3.
        !! d: derivatives in T, both peakings and T_i/T_e
        real(dp) :: value(10) = 0, d(10, 4) = 0
        type(beam_moments_t) :: beam
    end type moments_t

    type :: operating_t
        real(dp) :: density = 0, temperature = 0 !! line average, volume average of T_e
        real(dp) :: mean_density = 0 !! volume average
        real(dp) :: energy = 0, loss = 0, confinement = 0, fusion = 0, needed = 0, crossing = 0, &
            helium = 0, zeff = 0, bremsstrahlung = 0, line = 0, synchrotron = 0, beta = 0
            !! needed: external heating of the steady state [MW]
        real(dp) :: neutron = 0 !! power of the neutrons [MW]
        real(dp) :: fuel = 0 !! fuel ions per electron
        real(dp) :: rate(channels) = 0 !! reactions per second of each channel
        real(dp) :: beamed(channels) = 0, beam_power = 0, beam_particles = 0, fast = 0
            !! those of beam ions with the plasma, absorbed power [MW], ions [1/s], largest fast part
            !! of an isotope
        real(dp), allocatable :: y(:) !! logarithms of all quantities of the chain
        real(dp), allocatable :: used(:) !! logarithm of each quantity over its limit
        real(dp), allocatable :: d_needed(:), d_fusion(:), d_used(:, :)
            !! derivatives of needed, fusion [MW] and used in delta
        real(dp) :: growth = 0 !! of a deviation at fixed density and heating [1/s]
        logical :: exists = .false., allowed = .false.
    end type operating_t

    type :: operating_map_t
        type(knowledge_t) :: tables
        type(model_chain_t) :: chain
        type(map_options_t) :: options
        type(limit_t), allocatable :: limit(:)
        real(dp), allocatable :: middle(:), gain(:, :)
        integer, allocatable :: curved(:) !! nodes whose law is no power law
        integer :: at(size(state)) = 0, node(size(input)) = 0
        integer, allocatable, private :: limited(:, :)
        real(dp), private :: x(nodes) = 0, weight(nodes) = 0
        logical :: beamed = .false. !! absorbed_beam_power given
        type(beams_t) :: beams
        logical :: mixed = .false. !! amounts of the isotopes given, otherwise D-T of equal parts
        character(:), allocatable :: message
    contains
        procedure :: init => map_init
        procedure :: base => map_base
        procedure :: moments => map_moments
        procedure :: evaluate => map_evaluate
        procedure :: states => map_states
        procedure :: best => map_best
        procedure :: start_power => map_start_power
        procedure :: best_change => map_best_change
        procedure :: scaled => map_scaled
        procedure :: position => map_position
        procedure, private :: errors => map_errors
        procedure, private :: bend => map_bend
    end type operating_map_t

    type, extends(scalar_root_function_t) :: surplus_t
        !! Heating that a state needs less the given one, over the logarithm of the temperature
        class(operating_map_t), pointer :: map => null()
        real(dp), pointer :: base(:) => null()
        real(dp) :: density = 0, heating = 0
    contains
        procedure :: evaluate => surplus_evaluate
    end type surplus_t

contains

    subroutine map_input(file, options, limit, message)
        !! Reads the namelists map and limit. message is empty on success.
        character(*), intent(in) :: file
        type(map_options_t), intent(out) :: options
        type(limit_t), allocatable, intent(out) :: limit(:)
        character(:), allocatable, intent(out) :: message
        real(dp) :: density_range(2), temperature_range(2), line_share, edge_temperature, &
            edge_density, design_gain, design_heating, sizes(16), fields(16), value, share, &
            beam_shares(3, 3), beam_width
        integer :: points(2), samples, io, status
        logical :: least
        character(name_length) :: quantity, bound
        character(256) :: note, profiles
        namelist /map/ profiles, density_range, temperature_range, points, line_share, &
            edge_temperature, edge_density, design_gain, design_heating, samples, sizes, fields, &
            beam_shares, beam_width
        namelist /limit_of/ quantity, bound, value, share, least
        message = ''; allocate (limit(0))
        open (newunit=io, file=file, status='old', action='read', iostat=status, iomsg=note)
        if (status /= 0) then
            message = trim(note)
            return
        end if
        density_range = options%density; temperature_range = options%temperature
        points = options%points; line_share = options%line_share; samples = options%samples
        edge_temperature = 0; edge_density = 0; design_gain = 0; design_heating = 0
        sizes = 0; fields = 0; profiles = ''
        beam_shares = options%beam_shares; beam_width = options%beam_width
        read (io, nml=map, iostat=status, iomsg=note)
        if (status /= 0) message = 'map: '//trim(note)
        options%density = density_range; options%temperature = temperature_range
        options%points = points; options%line_share = line_share; options%samples = samples
        options%edge_temperature = edge_temperature; options%edge_density = edge_density
        options%design_gain = design_gain; options%design_heating = design_heating
        if (profiles /= '') options%profiles = file(:index(file, '/', back=.true.))//profiles
        options%size = pack(sizes, sizes > 0); options%field = pack(fields, fields > 0)
        options%beam_shares = beam_shares; options%beam_width = beam_width
        if (abs(sum(beam_shares) - 1) > 1.0e-6_dp .or. any(beam_shares < 0)) &
            message = 'map: beam_shares have to add up to 1'
        if (.not. beam_width > 0) message = 'map: beam_width has to be positive'
        if (any(points < 3)) message = 'map: at least 3 points'
        if (max(edge_density, edge_temperature) >= 1 .or. min(edge_density, edge_temperature) < 0) &
            message = 'map: edge values are parts of the volume average'
        rewind (io)
        do
            quantity = ''; bound = ''; value = 0; share = 1; least = .false.
            read (io, nml=limit_of, iostat=status, iomsg=note)
            if (status /= 0) exit
            limit = [limit, limit_t(quantity, bound, value, share, least)]
        end do
        if (.not. is_iostat_end(status)) message = 'limit_of: '//trim(note)
        close (io)
    end subroutine map_input

    subroutine map_init(self, directory, case, options, limit)
        !! message is empty on success
        class(operating_map_t), intent(out) :: self
        character(*), intent(in) :: directory
        type(chain_case_t), intent(in) :: case
        type(map_options_t), intent(in) :: options
        type(limit_t), intent(in) :: limit(:)
        type(model_budget_t) :: budget
        type(given_t), allocatable :: given(:)
        character(name_length), allocatable :: target(:)
        character(name_length) :: names(1)
        real(dp) :: amount(isotopes), mass
        integer, allocatable :: followed(:)
        integer :: k, i
        self%message = ''; self%options = options; self%limit = limit
        call self%tables%read(directory, [character(name_length) :: 'core', 'mhd', 'neoclassical', &
            'transport', 'edge', 'sources'])
        if (self%tables%message /= '') then
            self%message = self%tables%message
            return
        end if
        if (.not. any(case%given%name == 'density')) then
            self%message = 'the case needs a density'
            return
        end if
        ! A state quantity is no input: its error counts as zero, its value as a starting point
        allocate (given(0))
        do k = 1, size(case%given)
            if (any(state(2:) == case%given(k)%name)) cycle
            given = [given, case%given(k)]
            if (case%given(k)%name == 'density') given(size(given))%sigma = 0
        end do
        do k = 2, size(state)
            given = [given, given_t(state(k), 1.0_dp, 0.0_dp)]
        end do
        given%measured = .false.
        amount = 0; mass = 0
        do k = 1, size(given)
            i = findloc(input(I_FUEL), given(k)%name, 1)
            if (i > 0) amount(i) = given(k)%value
            if (given(k)%name == 'ion_mass') mass = given(k)%value
        end do
        self%mixed = sum(amount) > 0
        if (self%mixed .and. mass > 0) then
            ! The confinement laws take the mean mass number of the same ions
            associate (own => dot_product(amount, [1.0_dp, 2.0_dp, 3.0_dp, 3.0_dp])/sum(amount))
                if (abs(mass - own) > 0.05_dp) self%message = 'ion_mass contradicts the fuel'
            end associate
        end if
        target = [state, input(:I_FUEL(1) - 1), pack(input(I_FUEL), amount > 0)]
        self%beamed = any(given%name == 'absorbed_beam_power')
        if (self%beamed) then
            if (.not. self%mixed) self%message = 'beams need the amounts of the isotopes'
            if (.not. any(given%name == 'beam_energy')) self%message = 'beam_energy is missing'
            if (options%profiles /= '') self%message = &
                'beams with calculated profiles are an input of profile_transport'
            target = [target, input([I_BEAM_POWER, I_BEAM_ENERGY])]
        end if
        do k = 1, size(limit)
            target = [target, limit(k)%quantity]
            if (limit(k)%bound /= '') target = [target, limit(k)%bound]
            if (limit(k)%bound == '' .and. .not. limit(k)%value > 0) &
                self%message = 'the limit of '//trim(limit(k)%quantity)//' has no value'
        end do
        if (self%message /= '') return
        call self%chain%init(self%tables, case%configuration, target, given, case%chosen)
        if (self%chain%message == '') call self%chain%correlate(self%tables, case%correlated)
        if (self%chain%message == '') call self%chain%settle(self%middle)
        self%message = self%chain%message
        if (self%message /= '') return
        allocate (self%curved(0))
        do i = 1, size(self%chain%node)
            k = self%chain%node(i)%relation
            if (k == 0) cycle
            associate (r => self%tables%relation(k))
                if (any(r%kind == ['sum ', 'bump']) .or. abs(r%curvature) > 0) &
                    self%curved = [self%curved, i]
            end associate
        end do
        call self%chain%budget(budget)
        self%gain = budget%own_part
        do k = 1, size(state)
            self%at(k) = self%position(state(k))
        end do
        do k = 1, size(input)
            self%node(k) = self%position(input(k))
        end do
        allocate (self%limited(2, size(limit)))
        do k = 1, size(limit)
            self%limited(1, k) = self%position(limit(k)%quantity)
            names = limit(k)%bound
            self%limited(2, k) = 0
            if (names(1) /= '') self%limited(2, k) = self%position(names(1))
        end do
        ! The installed power, and the limit of the density on the way to it, are followed with one
        ! exponent each (map_best_change, map_start_power)
        followed = [self%node(I_AUXILIARY), pack(self%limited(2, :), limit%quantity == 'density')]
        do k = 1, size(followed)
            if (followed(k) == 0) cycle
            if (any(abs(self%gain(followed(k), self%curved)) > 0)) self%message = &
                'the law behind '//trim(self%tables%quantity(self%chain%node(followed(k))%quantity)%name) &
                //' is no power law, give a value instead'
        end do
        if (self%message /= '') return
        call gauss_legendre(nodes, self%x, self%weight)
        self%x = (1 + self%x)/2; self%weight = self%weight/2
        if (self%beamed) then
            allocate (self%beams%isotope(0), self%beams%part(0), self%beams%share(0))
            do i = 1, 3
                do k = 1, 3
                    if (.not. options%beam_shares(k, i) > 0) cycle
                    self%beams%isotope = [self%beams%isotope, i]
                    self%beams%part = [self%beams%part, real(k, dp)]
                    self%beams%share = [self%beams%share, options%beam_shares(k, i)]
                end do
            end do
            self%beams%width = options%beam_width; self%beams%rule = fast_rule()
            self%beams%density = densities(self)
        end if
    end subroutine map_init

    pure type(fuel_mixture_t) function mixture(self, y) result(mix)
        !! Of the amounts among the logarithms y, otherwise equal parts of D and T with D-T alone
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: y(:)
        real(dp) :: amount(isotopes)
        integer :: i
        if (self%mixed) then
            amount = 0
            do i = 1, isotopes
                if (self%node(I_FUEL(i)) > 0) amount(i) = exp(y(self%node(I_FUEL(i))))
            end do
            mix = fuel_mixture(amount)
        else
            mix%charge = 1; mix%square = 1; mix%pairs(1) = 0.25_dp
        end if
    end function mixture

    pure integer function map_position(self, name) result(at)
        !! Position of a quantity in the changes delta, 0 if the map does not need it
        class(operating_map_t), intent(in) :: self
        character(*), intent(in) :: name
        at = self%tables%find(name)
        if (at > 0) at = self%chain%position(at)
    end function map_position

    pure function map_base(self, delta) result(base)
        !! Logarithms of all quantities with the changes delta, still without the state
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: delta(:)
        real(dp) :: base(size(delta))
        real(dp) :: change(size(delta))
        change = delta
        change(self%at) = -self%middle(self%at)
        base = self%middle + matmul(self%gain, change)
    end function map_base

    pure function map_errors(self, base) result(error)
        !! Changes of the relations that are no power laws, as they entered BASE
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: base(:)
        real(dp) :: error(size(self%curved))
        real(dp) :: change(size(base))
        change = base - self%middle
        error = change(self%curved) - matmul(self%chain%power(self%curved, :), change)
    end function map_errors

    pure subroutine map_bend(self, error, y, gain, status)
        !! Newton iteration that brings Y from the power laws of the case to the laws themselves at
        !! fixed inputs and state. gain: (1 - A)^-1 there, by the formula of Sherman and Morrison
        !! for each changed row of A
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: error(:)
        real(dp), intent(inout) :: y(:)
        real(dp), intent(out) :: gain(:, :)
        integer, intent(out) :: status
        real(dp) :: left(size(error)), row(size(y)), slope(size(y)), r
        integer :: i, j, k, pass
        do pass = 1, most
            gain = self%gain
            do k = 1, size(self%curved)
                i = self%curved(k)
                call self%chain%residual(i, y, error(k), r, slope, status)
                if (status /= 0) return
                ! A sum with negative terms comes with another weight of its result
                left(k) = -r/slope(i)
                slope = -slope/slope(i); slope(i) = 0
                row = matmul(slope - self%chain%power(i, :), gain)
                slope = gain(:, i)/(1 - row(i))
                do j = 1, size(y)
                    gain(:, j) = gain(:, j) + slope*row(j)
                end do
            end do
            if (maxval(abs(left)) < 1.0e-12_dp) return
            y = y + matmul(gain(:, self%curved), left)
        end do
        status = 1
    end subroutine map_bend

    pure function map_scaled(self, length, field) result(delta)
        !! Changes of the inputs for a device of another size and field with the same shape and
        !! safety factor. Only given quantities change, the relations follow.
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: length, field
        real(dp) :: delta(ubound(self%middle, 1))
        character(name_length), parameter :: name(7) = [character(name_length) :: 'major_radius', &
            'minor_radius', 'volume', 'surface_area', 'plasma_current', 'magnetic_field', 'density']
        ! Density as B/R, at a fixed part of the Greenwald density
        real(dp), parameter :: power(2, 7) = reshape([1.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 3.0_dp, &
            0.0_dp, 2.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, -1.0_dp, 1.0_dp], [2, 7])
        integer :: k, at
        delta = 0
        do k = 1, size(name)
            at = self%position(name(k))
            if (at == 0) cycle
            if (self%chain%node(at)%kind == NODE_GIVEN) &
                delta(at) = power(1, k)*log(length) + power(2, k)*log(field)
        end do
    end function map_scaled

    pure subroutine map_moments(self, base, temperature, m, slopes)
        !! Averages for the shape edge + (peak - edge)(1 - x^2)^alpha of density and temperature
        !! over their volume averages, whose mean of 1 fixes alpha
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: base(:), temperature
        type(moments_t), intent(out) :: m
        logical, intent(in) :: slopes
        real(dp) :: peak(2), edge(2), alpha(2), power(2), f(2), df(2), v(6), dv(9), r, w, line, &
            dline, logarithm, rate(2), slope(2), rest(3), all(channels), shape(2, nodes), &
            dshape(2, nodes)
        integer :: i, k
        peak = exp(base(self%node([I_PEAK_N, I_PEAK_T]))); r = exp(base(self%node(I_RATIO)))
        edge = [self%options%edge_density, self%options%edge_temperature]
        ! A mean of 1 needs a peak above it, a flat profile has peak 1
        alpha = max(peak - 1, 0.0_dp)/(1 - edge)
        line = 0; dline = 0
        rest = 0
        do i = 1, nodes
            logarithm = log(1 - self%x(i)**2)
            power = exp(alpha*logarithm)
            f = edge + (peak - edge)*power
            df = power + (peak - edge)*power*logarithm/(1 - edge)
            shape(:, i) = f; dshape(:, i) = df
            w = 2*self%x(i)*self%weight(i)
            call bremsstrahlung_parts(1000*temperature*f(2), rate, slope)
            call profile_moments(f(1), temperature*f(2), r*temperature*f(2), rate(1), rate(2), &
                v(1), v(2), v(3), v(4), v(5), v(6))
            if (self%mixed) then
                call channel_rates(r*temperature*f(2), all(1), all(2), all(3), all(4))
                rest = all(2:)*f(1)**2
            end if
            m%value = m%value + w*[f(1), v, rest]
            line = line + self%weight(i)*f(1); dline = dline + self%weight(i)*df(1)
            if (.not. slopes) cycle
            do k = 1, 4
                associate (t => temperature)
                    select case (k)
                    case (1); call change(f, t, 0.0_dp, f(2), r*f(2), dv)
                    case (2); call change(f, t, df(1), 0.0_dp, 0.0_dp, dv)
                    case (3); call change(f, t, 0.0_dp, t*df(2), r*t*df(2), dv)
                    case (4); call change(f, t, 0.0_dp, 0.0_dp, t*f(2), dv)
                    end select
                end associate
                m%d(:, k) = m%d(:, k) + w*[merge(df(1), 0.0_dp, k == 2), dv]
            end do
        end do
        ! From the volume average of the density to its average along the minor radius
        m%value(:3) = m%value(:3)/line; m%value(4:) = m%value(4:)/line**2
        m%d(:3, :) = m%d(:3, :)/line; m%d(4:, :) = m%d(4:, :)/line**2
        m%d(:3, 2) = m%d(:3, 2) - m%value(:3)*dline/line
        m%d(4:, 2) = m%d(4:, 2) - 2*m%value(4:)*dline/line
        if (self%beamed) call beam_moments(self%beams, mixture(self, base), &
            exp(base(self%node(I_CONTENT))), exp(base(self%node(I_CHARGE))), &
            exp(base(self%node(I_BEAM_ENERGY))), temperature, r, self%x, self%weight, shape, dshape, &
            line, dline, slopes, m%beam)
    contains
        pure subroutine change(f, t, dn, dte, dti, dv)
            real(dp), intent(in) :: f(2), t, dn, dte, dti
            real(dp), intent(out) :: dv(9)
            real(dp) :: dall(channels)
            call profile_moments_jvp(f(1), t*f(2), r*t*f(2), rate(1), rate(2), dn, dte, dti, &
                1000*slope(1)*dte, 1000*slope(2)*dte, dv(1), dv(2), dv(3), dv(4), dv(5), dv(6))
            dv(7:) = 0
            if (.not. self%mixed) return
            call channel_rates_jvp(r*t*f(2), dti, dall(1), dall(2), dall(3), dall(4))
            dv(7:) = f(1)*(2*dn*all(2:) + f(1)*dall(2:))
        end subroutine change
    end subroutine map_moments

    pure subroutine map_evaluate(self, base, density, temperature, m, op, slopes, tau)
        !! Steady state with the helium of its own burn. tau: confinement time of another model
        !! instead of the law of the case
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: base(:), density, temperature
        type(moments_t), intent(in) :: m
        type(operating_t), intent(out) :: op
        logical, intent(in) :: slopes
        real(dp), intent(in), optional :: tau
        real(dp) :: p(parameters), out(outputs), dout(outputs), helium_slope(outputs), h, low, high, &
            step, dp_(parameters), one(parameters), sv(channels), dsv(channels), &
            dmix(isotopes), per(channels), dper(channels), dneutron, particles, dparticles, &
            linear(channels), square(channels), dlinear(channels), dsquare(channels), &
            along(directions), dfuel, jacobian(2, 2), content(2, 2), trace, determinant, &
            change(size(base)), state_change(size(state)), y(size(base)), &
            gain(size(base), size(base)), error(size(self%curved)), held(3:size(state)), before(3:size(state))
        type(fuel_mixture_t) :: mix
        type(beam_rates_t) :: beam
        integer :: i, j, pass, status
        op%density = density; op%temperature = temperature; op%mean_density = m%value(1)*density
        gain = self%gain; error = self%errors(base); before = 0
        y = base + gain(:, self%at(S_DENSITY))*log(density) &
            + gain(:, self%at(S_TEMPERATURE))*log(temperature)
        do pass = 1, most
            mix = mixture(self, y)
            sv = m%value([4, 8, 9, 10]); per = mix%pairs*sv
            linear = 0; square = 0; particles = 0
            if (self%beamed) then
                ! Beam ions of the full energy per volume and time
                op%beam_power = exp(y(self%node(I_BEAM_POWER)))
                op%beam_particles = op%beam_power*1.0e6_dp/(kev*exp(y(self%node(I_BEAM_ENERGY))))
                particles = op%beam_particles/exp(y(self%node(I_VOLUME)))
                beam = beam_rates(self%beams, m%beam, density, temperature)
                linear = particles*beam%linear/density**2; square = particles**2*beam%square/density**2
            end if
            associate (node => self%node, law => gain(self%node(I_CONFINEMENT), :))
                ! n, V, n T_e, n T_i, births of helium, bremsstrahlung at ions, n^2, helium, impurity,
                ! its charge and cooling, alpha share, helium ratio, tau at 1 MW, its exponent, rest,
                ! bremsstrahlung between electrons, energy of all reactions and of their charged
                ! particles, mean charge of the fuel and of its square, the same sums for the reactions
                ! linear in the fuel density and independent of it
                p = [density, exp(y(node(I_VOLUME))), m%value(2:3), sum(per*channel_helium), &
                    m%value(5:6), 0.0_dp, exp(y(node(I_CONTENT))), &
                    exp(y(node(I_CHARGE))), exp(y(node(I_COOLING))), exp(y(node(I_CONFINED))), &
                    exp(y(node(I_HELIUM)))/m%value(1), exp(y(node(I_CONFINEMENT))), &
                    -law(self%at(S_HEATING)), exp(y(node(I_SYNCHROTRON))), exp(y(node(I_OHMIC))), &
                    self%options%line_share, m%value(7), sum(per*channel_energy), &
                    sum(per*channel_charged), mix%charge, mix%square, sum(linear*channel_helium), &
                    sum(square*channel_helium), sum(linear*channel_energy), sum(square*channel_energy), &
                    sum(linear*channel_charged), sum(square*channel_charged)]
            end associate
            if (present(tau)) p(14:15) = [tau, 0.0_dp]
            high = (1 - p(9)*p(10))/2; low = 0
            if (high <= 0) then
                call none(op)
                return
            end if
            ! Births fall and losses rise with the helium content, so the root is unique
            h = min(0.02_dp, high/2)
            do i = 1, 60
                p(8) = h
                call balance(p, out)
                if (out(7) > 0) low = h
                if (out(7) <= 0) high = h
                one = 0; one(8) = 1
                call balance_change(p, one, helium_slope)
                step = -out(7)/helium_slope(7)
                if (h + step <= low .or. h + step >= high) step = (low + high)/2 - h
                h = h + step
                if (abs(step) < 1.0e-13_dp) exit
            end do
            p(8) = h
            call balance(p, out)
            op%energy = out(1); op%loss = out(2); op%confinement = out(3); op%fusion = out(4)
            op%needed = out(5); op%crossing = out(6); op%zeff = out(8); op%bremsstrahlung = out(9)
            op%line = out(10); op%synchrotron = p(16)
            op%helium = h
            op%fuel = (1 - 2*h - p(9)*p(10))/mix%charge
            op%rate = density**2*p(2)*(op%fuel**2*per + op%fuel*linear + square)
            op%neutron = kev/1.0e6_dp*sum(op%rate*channel_neutron)
            op%beta = 4*mu0*out(1)*1.0e6_dp/(3*p(2)*exp(2*y(self%node(I_FIELD))))
            held = log([op%loss, max(op%crossing, tiny(1.0_dp)), max(op%neutron, tiny(1.0_dp)), &
                max(op%fusion, tiny(1.0_dp)), op%energy, op%beta])
            op%y = y + matmul(gain(:, self%at(3:)), held)
            if (size(self%curved) == 0) exit
            if (pass > 1 .and. maxval(abs(held - before)) < 1.0e-11_dp) exit
            ! The tangent of the laws at this state replaces them, until the state stays
            before = held; y = op%y
            call self%bend(error, y, gain, status)
            if (status /= 0 .or. pass == most) then
                call none(op)
                return
            end if
            y = y - matmul(gain(:, self%at(3:)), held)
        end do
        if (self%beamed) then
            op%beamed = p(2)*particles*(op%fuel*beam%of_fast(:, 1) + particles*beam%of_fast(:, 2))
            op%fast = particles*beam%most/op%fuel
        end if
        op%exists = .true.
        allocate (op%used(size(self%limit)))
        do i = 1, size(self%limit)
            op%used(i) = op%y(self%limited(1, i)) - log(self%limit(i)%share)
            if (self%limited(2, i) > 0) op%used(i) = op%used(i) - op%y(self%limited(2, i))
            if (self%limited(2, i) == 0) op%used(i) = op%used(i) - log(self%limit(i)%value)
            if (self%limit(i)%least) op%used(i) = -op%used(i)
        end do
        op%allowed = all(op%used <= 0) .and. op%needed <= exp(y(self%node(I_AUXILIARY)))
        ! The beams are part of the heating
        if (self%beamed) op%allowed = op%allowed .and. op%needed >= op%beam_power .and. op%fast <= 1
        if (.not. slopes) return

        allocate (op%d_needed(size(base)), op%d_fusion(size(base)), &
            op%d_used(size(self%limit), size(base)))
        call balance_change(p, one, helium_slope)
        do j = 1, size(base)
            change = gain(:, j)
            ! Laws see the state itself, the balance below adds what follows from it
            if (any(self%at(3:) == j)) change = 0
            associate (node => self%node, shape => [merge(temperature, 0.0_dp, &
                j == self%at(S_TEMPERATURE)), exp(y(self%node([I_PEAK_N, I_PEAK_T, I_RATIO]))) &
                *change(self%node([I_PEAK_N, I_PEAK_T, I_RATIO]))])
                dmix = 0
                do i = 1, isotopes
                    if (node(I_FUEL(i)) > 0) dmix(i) = change(node(I_FUEL(i)))
                end do
                dsv = matmul(m%d([4, 8, 9, 10], :), shape)
                dper = mix%pairs*dsv + matmul(mix%dpairs, dmix)*sv
                dp_ = [merge(density, 0.0_dp, j == self%at(S_DENSITY)), &
                    p(2)*change(node(I_VOLUME)), &
                    matmul(m%d(2:3, :), shape), sum(dper*channel_helium), &
                    matmul(m%d(5:6, :), shape), 0.0_dp, p(9)*change(node(I_CONTENT)), &
                    p(10)*change(node(I_CHARGE)), p(11)*change(node(I_COOLING)), &
                    p(12)*change(node(I_CONFINED)), p(13)*change(node(I_HELIUM)) &
                    - p(13)/m%value(1)*dot_product(m%d(1, :), shape), &
                    p(14)*change(node(I_CONFINEMENT)), 0.0_dp, p(16)*change(node(I_SYNCHROTRON)), &
                    p(17)*change(node(I_OHMIC)), 0.0_dp, dot_product(m%d(7, :), shape), &
                    sum(dper*channel_energy), sum(dper*channel_charged), &
                    dot_product(mix%dcharge, dmix), dot_product(mix%dsquare, dmix), &
                    spread(0.0_dp, 1, 6)]
                dlinear = 0; dsquare = 0
                if (self%beamed) then
                    dparticles = change(node(I_BEAM_POWER)) - change(node(I_BEAM_ENERGY)) &
                        - change(node(I_VOLUME))
                    along = [shape, dmix, change(node(I_CONTENT)), change(node(I_CHARGE)), &
                        change(node(I_BEAM_ENERGY))]
                    dlinear = linear*dparticles + particles/density**2*matmul(beam%d(:, 1, :), along)
                    dsquare = 2*square*dparticles &
                        + (particles/density)**2*matmul(beam%d(:, 2, :), along)
                    if (j == self%at(S_DENSITY)) then
                        dlinear = dlinear - 2*linear + particles/density**2*beam%dn(:, 1)
                        dsquare = dsquare - 2*square + (particles/density)**2*beam%dn(:, 2)
                    end if
                    dp_(24:) = [sum(dlinear*channel_helium), sum(dsquare*channel_helium), &
                        sum(dlinear*channel_energy), sum(dsquare*channel_energy), &
                        sum(dlinear*channel_charged), sum(dsquare*channel_charged)]
                end if
            end associate
            if (present(tau)) dp_(14) = 0
            call balance_change(p, dp_, dout)
            if (j == self%at(S_TEMPERATURE)) then
                ! Energy and helium at fixed density: content(state) follows from
                ! [heating - needed, births - losses]. The excess is per line average of the density, the
                ! content per volume average
                jacobian = reshape([-dout(5), dout(7)/m%value(1), -helium_slope(5), &
                    helium_slope(7)/m%value(1)], [2, 2])
                content = reshape([dout(1), 0.0_dp, helium_slope(1), 1.0_dp], [2, 2])
                jacobian = matmul(jacobian, inverse(content))
                trace = jacobian(1, 1) + jacobian(2, 2)
                determinant = jacobian(1, 1)*jacobian(2, 2) - jacobian(1, 2)*jacobian(2, 1)
                op%growth = trace/2 + sqrt(max(trace**2/4 - determinant, 0.0_dp))
            end if
            ! Change of the fuel ions with the ash that follows
            dfuel = (2*dout(7)/helium_slope(7) - dp_(9)*p(10) - p(9)*dp_(10) - op%fuel*dp_(22))/p(22)
            dout = dout - helium_slope*dout(7)/helium_slope(7)
            op%d_needed(j) = dout(5); op%d_fusion(j) = dout(4)
            dneutron = 0
            if (op%neutron > 0) dneutron = dp_(2)/p(2) + 2*dp_(1)/p(1) + kev/1.0e6_dp*density**2*p(2) &
                *sum(channel_neutron*(2*op%fuel*dfuel*per + op%fuel**2*dper + dfuel*linear &
                + op%fuel*dlinear + dsquare))/op%neutron
            state_change = [0.0_dp, 0.0_dp, dout(2)/op%loss, dout(6)/op%crossing, dneutron, &
                dout(4)/max(op%fusion, tiny(1.0_dp)), dout(1)/op%energy, dout(1)/op%energy &
                - change(self%node(I_VOLUME)) - 2*change(self%node(I_FIELD))]
            change = change + matmul(gain(:, self%at), state_change)
            do i = 1, size(self%limit)
                op%d_used(i, j) = change(self%limited(1, i))
                if (self%limited(2, i) > 0) &
                    op%d_used(i, j) = op%d_used(i, j) - change(self%limited(2, i))
                if (self%limit(i)%least) op%d_used(i, j) = -op%d_used(i, j)
            end do
        end do
    contains
        pure subroutine none(op)
            type(operating_t), intent(out) :: op
            op%density = density; op%temperature = temperature; op%mean_density = m%value(1)*density
        end subroutine none
    end subroutine map_evaluate

    pure function inverse(a) result(b)
        real(dp), intent(in) :: a(2, 2)
        real(dp) :: b(2, 2)
        b = reshape([a(2, 2), -a(2, 1), -a(1, 2), a(1, 1)], [2, 2]) &
            /(a(1, 1)*a(2, 2) - a(1, 2)*a(2, 1))
    end function inverse

    pure subroutine balance(p, o)
        real(dp), intent(in) :: p(parameters)
        real(dp), intent(out) :: o(outputs)
        call operating_balance(p(1), p(2), p(3), p(4), p(5), p(6), p(7), p(8), p(9), p(10), &
            p(11), p(12), p(13), p(14), p(15), p(16), p(17), p(18), p(19), p(20), p(21), p(22), &
            p(23), p(24), p(25), p(26), p(27), p(28), p(29), &
            o(1), o(2), o(3), o(4), o(5), o(6), o(7), o(8), o(9), o(10))
    end subroutine balance

    pure subroutine balance_change(p, d, o)
        real(dp), intent(in) :: p(parameters), d(parameters)
        real(dp), intent(out) :: o(outputs)
        call operating_balance_jvp(p(1), p(2), p(3), p(4), p(5), p(6), p(7), p(8), p(9), p(10), &
            p(11), p(12), p(13), p(14), p(15), p(16), p(17), p(18), p(19), p(20), p(21), &
            p(22), p(23), p(24), p(25), p(26), p(27), p(28), p(29), d(1), d(2), d(3), &
            d(4), d(5), d(6), d(7), d(8), d(9), d(10), d(11), d(12), d(13), d(14), d(15), d(16), &
            d(17), d(18), d(19), d(20), d(21), d(22), d(23), d(24), &
            d(25), d(26), d(27), d(28), d(29), &
            o(1), o(2), o(3), o(4), o(5), o(6), o(7), o(8), o(9), o(10))
    end subroutine balance_change

    pure function between(range, points, k) result(value)
        !! Point k of equal steps of the logarithm
        real(dp), intent(in) :: range(2)
        integer, intent(in) :: points, k
        real(dp) :: value
        value = range(1)*(range(2)/range(1))**(real(k - 1, dp)/(points - 1))
    end function between

    pure function densities(self) result(range)
        class(operating_map_t), intent(in) :: self
        real(dp) :: range(2)
        range = self%options%density*exp(self%middle(self%at(S_DENSITY)))
    end function densities

    pure function surplus_evaluate(self, x) result(y)
        class(surplus_t), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp) :: y
        type(moments_t) :: m
        type(operating_t) :: op
        call self%map%moments(self%base, exp(x), m, .false.)
        call self%map%evaluate(self%base, self%density, exp(x), m, op, .false.)
        y = op%needed - self%heating
    end function surplus_evaluate

    subroutine map_states(self, base, density, heating, op, slopes)
        !! All steady states at a density [m^-3] with an external heating [MW], from cold to hot
        class(operating_map_t), intent(in), target :: self
        real(dp), intent(in), target :: base(:)
        real(dp), intent(in) :: density, heating
        type(operating_t), allocatable, intent(out) :: op(:)
        logical, intent(in) :: slopes
        type(surplus_t) :: f
        type(operating_t) :: new
        type(moments_t) :: m
        type(fortnum_status_t) :: status
        real(dp) :: x, before, last, value, root
        integer :: k
        allocate (op(0))
        f%map => self; f%base => base; f%density = density; f%heating = heating
        do k = 1, self%options%points(2)
            x = log(between(self%options%temperature, self%options%points(2), k))
            value = f%evaluate(x)
            if (k > 1) then
                if (last*value < 0) then
                    call root_brent(f, before, x, root, status, xtol=1.0e-13_dp)
                    if (status%code == FORTNUM_OK) then
                        call self%moments(base, exp(root), m, slopes)
                        call self%evaluate(base, density, exp(root), m, new, slopes)
                        op = [op, new]
                    end if
                end if
            end if
            before = x; last = value
        end do
    end subroutine map_states

    subroutine map_best(self, base, op, ignited, levels)
        !! State with the least external heating over fusion power inside of all limits, from a
        !! grid refined levels times about its best point, with allowed = F if there is none.
        !! ignited: no external heating is needed.
        !! Then op is the steady state without external heating with the largest fusion power. If
        !! none keeps the limits, op keeps them with needed < 0, a surplus to be radiated.
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: base(:)
        type(operating_t), intent(out) :: op
        logical, intent(out) :: ignited
        integer, intent(in) :: levels
        type(operating_t) :: new, surplus
        type(operating_t), allocatable :: steady(:)
        type(moments_t) :: m
        real(dp) :: range(2), n, t, step(2), centre(2), cost, shear
        integer :: i, j, k, level
        integer, parameter :: around = 4
        real(dp), parameter :: outside = 1.0e6_dp !! above every ratio of heating to fusion power
        range = densities(self); cost = huge(cost); ignited = .false.
        associate (points => self%options%points, hot => self%options%temperature)
            step = [log(range(2)/range(1))/(points(1) - 1), log(hot(2)/hot(1))/(points(2) - 1)]
            do j = 1, points(2)
                call self%moments(base, between(hot, points(2), j), m, .false.)
                do i = 1, points(1)
                    call try(between(range, points(1), i), between(hot, points(2), j))
                end do
            end do
            level = 0
            step = step/around
            do i = 1, 4*levels
                if (cost <= 0 .or. level == levels) exit
                centre = [op%density, op%temperature]
                shear = along(centre)
                do j = -around, around
                    t = centre(2)*exp(j*step(2))
                    call self%moments(base, t, m, .false.)
                    do k = -around, around
                        call try(centre(1)*exp(k*step(1) + shear*j*step(2)), t)
                    end do
                end do
                ! Along a limit the best point may lie beyond this window, which then moves on
                if (any(abs(log([op%density, op%temperature]/centre)) > (around - 0.5_dp)*step)) &
                    cycle
                level = level + 1; step = step/around
            end do
        end associate
        if (cost > 0) return
        ignited = .true.; surplus = op
        cost = 0; step(1) = log(range(2)/range(1))/(self%options%points(1) - 1)
        op = operating_t()
        do i = 1, self%options%points(1)
            call burn(between(range, self%options%points(1), i))
        end do
        if (.not. op%exists) then
            ! The allowed part of this curve may lie between two densities of the grid
            do i = -2*around, 2*around
                call burn(surplus%density*exp(i*step(1)/(2*around)))
            end do
            if (.not. op%exists) then
                op = surplus
                return
            end if
        end if
        do level = 1, levels
            n = op%density; step(1) = step(1)/around
            do i = -around, around
                call burn(n*exp(i*step(1)))
            end do
        end do
    contains
        real(dp) function along(centre)
            ! d ln n/d ln T on the limit next to the best point. Cost that falls slowly along a limit
            ! and steeply across it stops a search with the axes n and T before its optimum
            real(dp), intent(in) :: centre(2)
            type(moments_t) :: m
            type(operating_t) :: near
            integer :: k
            along = 0
            if (.not. op%allowed .or. size(self%limit) == 0) return
            call self%moments(base, centre(2), m, .true.)
            call self%evaluate(base, centre(1), centre(2), m, near, .true.)
            k = maxloc(near%used, 1)
            associate (slope => near%d_used(k, self%at([S_DENSITY, S_TEMPERATURE])))
                if (near%used(k) > -around*maxval(step*abs(slope)) .and. abs(slope(2)) < around*abs(slope(1))) &
                    along = -slope(2)/slope(1)
            end associate
        end function along

        subroutine try(density, temperature)
            real(dp), intent(in) :: density, temperature
            real(dp) :: merit
            call self%evaluate(base, density, temperature, m, new, .false.)
            if (.not. new%exists) return
            merit = new%needed/new%fusion
            ! The allowed region may be narrower than the grid, so the search first approaches it
            if (.not. new%allowed) merit = outside + max(maxval(new%used), &
                log(max(new%needed, tiny(1.0_dp))) - new%y(self%node(I_AUXILIARY)), missing(new))
            if (merit >= cost) return
            cost = merit; op = new
        end subroutine try

        real(dp) function missing(o)
            ! How far a state is from holding its beams
            type(operating_t), intent(in) :: o
            missing = -huge(missing)
            if (self%beamed) missing = max(log(o%beam_power/max(o%needed, tiny(1.0_dp))), &
                log(max(o%fast, tiny(1.0_dp))))
        end function missing

        subroutine burn(density)
            real(dp), intent(in) :: density
            call self%states(base, density, 0.0_dp, steady, .false.)
            do k = 1, size(steady)
                if (.not. steady(k)%allowed .or. steady(k)%fusion <= cost) cycle
                cost = steady(k)%fusion; op = steady(k)
            end do
        end subroutine burn
    end subroutine map_best

    subroutine map_best_change(self, base, op, slope, free)
        !! Derivative in delta of the least external heating over fusion power. At the best state
        !! the gradient over density and temperature vanishes together with those of the limits
        !! that hold it, with multipliers lambda. free: gradient left over
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: base(:)
        type(operating_t), intent(inout) :: op
        real(dp), allocatable, intent(out) :: slope(:)
        real(dp), intent(out) :: free
        real(dp), parameter :: touching = 1.0e-3_dp
        type(moments_t) :: m
        real(dp), allocatable :: rows(:, :), a(:, :), rhs(:), lambda(:)
        integer :: k, at(2)
        logical :: heated
        call self%moments(base, op%temperature, m, .true.)
        ! op is overwritten, so its density and temperature enter as copies
        call self%evaluate(base, (op%density), (op%temperature), m, op, .true.)
        at = self%at([S_DENSITY, S_TEMPERATURE])
        slope = (op%d_needed - op%needed/op%fusion*op%d_fusion)/op%fusion
        allocate (rows(size(base), 0))
        do k = 1, size(self%limit)
            if (op%used(k) > -touching) rows = reshape([rows, op%d_used(k, :)], &
                [size(base), size(rows, 2) + 1])
        end do
        heated = log(op%needed) - op%y(self%node(I_AUXILIARY)) > -touching
        if (heated) then
            rows = reshape([rows, op%d_needed/op%needed - self%gain(self%node(I_AUXILIARY), :)], &
                [size(base), size(rows, 2) + 1])
        end if
        if (self%beamed) then
            if (log(op%beam_power/op%needed) > -touching) rows = reshape([rows, &
                self%gain(self%node(I_BEAM_POWER), :) - op%d_needed/op%needed], &
                [size(base), size(rows, 2) + 1])
        end if
        select case (size(rows, 2))
        case (0)
        case (1)
            slope = slope - dot_product(slope(at), rows(at, 1))/sum(rows(at, 1)**2)*rows(:, 1)
        case default
            a = inverse(rows(at, :2)); rhs = slope(at)
            lambda = matmul(a, rhs)
            slope = slope - matmul(rows(:, :2), lambda)
        end select
        free = norm2(slope(at))
        slope(at) = 0
    end subroutine map_best_change

    subroutine map_start_power(self, base, goal, power, density, temperature)
        !! Least external heating [MW] that leads from a cold plasma through steady states to the
        !! state goal, and the pass where it is needed. Densities above their limit are closed.
        class(operating_map_t), intent(in) :: self
        real(dp), intent(in) :: base(:)
        type(operating_t), intent(in) :: goal
        real(dp), intent(out) :: power, density, temperature
        real(dp), allocatable :: needed(:, :), reach(:, :)
        type(moments_t) :: m
        type(operating_t) :: op
        real(dp) :: range(2), new, more, over
        integer :: i, j, k, at(2)
        logical :: changed
        range = densities(self)
        associate (points => self%options%points, hot => self%options%temperature)
            allocate (needed(points(1), points(2)), reach(points(1), points(2)))
            do j = 1, points(2)
                call self%moments(base, between(hot, points(2), j), m, .false.)
                do i = 1, points(1)
                    call self%evaluate(base, between(range, points(1), i), &
                        between(hot, points(2), j), m, op, .false.)
                    needed(i, j) = merge(max(op%needed, 0.0_dp), huge(1.0_dp), op%exists)
                    if (.not. op%exists) cycle
                    ! While the plasma heats up it absorbs the installed power, with which some
                    ! density limits rise
                    more = max(op%y(self%node(I_AUXILIARY)) - log(op%loss), 0.0_dp)
                    do k = 1, size(self%limit)
                        if (self%limit(k)%quantity /= 'density') cycle
                        over = op%used(k)
                        if (self%limited(2, k) > 0) over = over &
                            - more*self%gain(self%limited(2, k), self%at(S_HEATING))
                        if (over > 0) needed(i, j) = huge(1.0_dp)
                    end do
                end do
            end do
            ! The next lower density, which keeps the limit that the goal may touch
            at = 1 + [floor((points(1) - 1)*log(goal%density/range(1))/log(range(2)/range(1))), &
                nint((points(2) - 1)*log(goal%temperature/hot(1))/log(hot(2)/hot(1)))]
            at = min(max(at, 1), points)
            reach = huge(1.0_dp); reach(:, 1) = needed(:, 1)
            changed = .true.
            do while (changed)
                changed = .false.
                do j = 1, points(2)
                    do i = 1, points(1)
                        new = max(needed(i, j), minval(reach(max(1, i - 1):min(points(1), i + 1), &
                            max(1, j - 1):min(points(2), j + 1))))
                        if (new < reach(i, j)) then
                            reach(i, j) = new; changed = .true.
                        end if
                    end do
                end do
            end do
            power = reach(at(1), at(2))
            at = minloc(abs(needed - power))
            density = between(range, points(1), at(1)); temperature = between(hot, points(2), at(2))
        end associate
    end subroutine map_start_power
end module milca_operating_map
