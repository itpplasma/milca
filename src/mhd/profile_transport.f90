module milca_profile_transport
    !! Steady radial profiles of T_e, T_i and n_e on nested flux surfaces
    !! (docs/profile-transport.md). Finite volumes around the nodes rho_k: the flux of each
    !! interior face enters two cells with opposite signs, so the balances hold to rounding. The
    !! unknowns are the logarithms, solved by Newton's method in pseudo time with the exact
    !! Jacobian. The solution carries its derivatives in the logarithms of the model inputs.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_bootstrap_leaves, only: bootstrap_conductivity
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_ion
    use milca_beam_fusion, only: fast_rule_t, fast_yield_t, fast_rule, fast_target, fast_yield, &
        fast_pair_reactivity, fast_plasma_t, fast_slowing_t, fast_slowing, fast_rates_t, &
        fast_yields, fast_rates
    use milca_fusion_channels, only: fuel_mixture_t, fuel_mixture, charged_product, channels, &
        isotope_mass, isotopes, channel_energy, DEUTERIUM, TRITIUM, HELIUM3, CHANNEL_DT, CHANNEL_DHE3
    use milca_fusion_reactivity_leaves, only: channel_rates, channel_rates_jvp
    use milca_edge_cooling_rate, only: cooling_t, cooling_rate, cooling_rate_smooth, COOLING_CORONAL
    use milca_plasma_closures, only: spitzer_resistivity, bremsstrahlung
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport_leaves, only: flux_ion_gradient_jvp, flux_electron_gradient_jvp, &
        flux_electron_slab, flux_electron_slab_jvp, flux_local, flux_local_jvp, &
        flux_prescribed_jvp, flux_axisymmetric_jvp, flux_ripple_jvp, flux_convected_jvp, &
        flux_ion_gradient, flux_electron_gradient, flux_prescribed, flux_axisymmetric, &
        flux_ripple, flux_convected, power_densities, power_densities_jvp, charged_power, &
        charged_power_jvp
    implicit none
    private
    public :: profile_model_t, profile_input_t, profile_state_t, profile_solve, profile_adjoint
    public :: profile_observables, profile_fluxes, composition, profile_turbulence_t
    public :: profile_impurity_t, node_power, composition_t, profile_mixture, &
        profile_reactions, profile_beam_t, profile_beams, &
        profile_fast_ions, profile_fast_t, profile_fast_species_t
    !> For milca_profile_evolution
    public :: balances, edge_change, rows, band

    integer, parameter, public :: inputs = 24, observables = 7, terms = 6
    character(24), parameter, public :: input_name(inputs) = [character(24) :: &
        'electron heating', 'ion heating', 'density', 'edge T_e', 'edge T_i', 'ion threshold', &
        'ion stiffness', 'electron threshold', 'electron stiffness', 'residual turbulence', &
        'axisymmetric collisions', 'ripple collisions', 'prescribed diffusivity', &
        'electron-ion exchange', 'radiation', 'fusion reactivity', 'magnetic field', &
        'amount of hydrogen', 'amount of deuterium', 'amount of tritium', 'amount of helium-3', &
        'helium-4 ash', 'beam power', 'beam energy']
    character(24), parameter, public :: observable_name(observables) = [character(24) :: &
        'central T_e [eV]', 'central T_i [eV]', 'central n_e [m^-3]', 'stored energy [J]', &
        'fusion power [W]', 'heating power [W]', 'energy confinement [s]']
    character(24), parameter, public :: term_name(terms) = [character(24) :: 'ion gradient', &
        'electron gradient', 'prescribed', 'axisymmetric collisions', 'ripple collisions', &
        'convection']
    integer, parameter :: HEAT_E = 1, HEAT_I = 2, DENSITY = 3, EDGE_E = 4, EDGE_I = 5, &
        LIMIT_I = 6, STIFF_I = 7, LIMIT_E = 8, STIFF_E = 9, RESIDUAL = 10, AXISYMMETRIC = 11, &
        RIPPLE = 12, PRESCRIBED = 13, EXCHANGE = 14, RADIATION = 15, FUSION = 16, FIELD = 17, &
        AMOUNT = 17, ASH = 22, BEAM_POWER = 23, BEAM_ENERGY = 24 !! AMOUNT + k: isotope k of milca_fusion_channels

    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837e-31_dp, &
        amu = 1.66053907e-27_dp, eps0 = 8.8541878e-12_dp

    type :: profile_model_t
        real(dp) :: mass = 2.5_dp, charge = 1 !! main ion, mass in atomic units
        real(dp) :: zeff = 1, impurity_charge = 6 !! one impurity with mass number 2 Z
        !> Deuterium and tritium in equal parts over the main ions, with the D-T reaction alone
        real(dp) :: fuel = 0
        !> Amounts of H, D, T and He-3 instead of mass, charge and fuel (profile_mixture), with all
        !! four reactions, and He-4 over n_e next to the impurity
        real(dp) :: amount(isotopes) = 0
        real(dp) :: helium = 0
        real(dp) :: alpha_confined = 1 !! share of the charged fusion products that stays
        real(dp) :: cooling = 0 !! impurity fraction times cooling factor [W m^3]
        ! Turbulence, chi = q^nu T^(3/2) sqrt(m)/(e B)^2/R [stiffness (R/L_T - limit)_+ + residual]
        real(dp) :: q_exponent = 1.5_dp
        real(dp) :: stiffness_i = 1.2_dp, limit_i = 4.0_dp/3, limit_shear = 2
        real(dp) :: limit_reversed = 0 !! share of limit_shear with which negative shear raises the limit
        !> Factors on stiffness and threshold of milca_itg_lines, which replace the ion law above
        !! on a geometry with field lines, and the rise of R/L_Ti,crit per R/L_n there
        real(dp) :: line_stiffness = 1, line_limit = 1, line_density = 1.10_dp
        real(dp) :: line_electron = 1 !! factor on the electron-scale flux there
        real(dp) :: stiffness_e = 0.95_dp, limit_e = 5
        real(dp) :: residual_i = 0.14_dp, residual_e = 0.14_dp
        real(dp) :: electron_share = 0.5_dp !! chi_e over chi_i of the ion modes
        real(dp) :: diffusion_ratio = 0.2_dp, pinch = 0 !! D over chi_e, -R V/D
        real(dp) :: width = 0.05_dp !! rounding of the threshold in R/L_T
        ! Collisions: factor of the axisymmetric term, effective ripple to the power 3/2, toroidal
        ! harmonic of |B|/B over the inverse aspect ratio, E_r in units of T_i/(e a)
        real(dp) :: axisymmetric = 1, ripple = 0, harmonic = 1, electric = 2
        real(dp) :: chi_e = 0, chi_i = 0, diffusivity = 0 !! prescribed [m^2/s]
        real(dp) :: exchange = 1, bremsstrahlung = 1 !! factors of the classical rates
        !> Factor of the enthalpy 5/2 T that particles carry. 0 if chi is an effective one that holds it
        real(dp) :: convection = 1
        logical :: ohmic = .false.
    end type profile_model_t

    !> Heat of the electrons, of the ions and particle flux through the faces 1:n over
    !! n T_e c_s (rho_s/a)^2, without enthalpy, linear in the gradients -d ln(n, T_i, T_e)/drho
    type :: profile_turbulence_t
        real(dp), allocatable :: value(:, :), slope(:, :, :) !! (flux, face), (flux, gradient, face)
        real(dp), allocatable :: at(:, :) !! gradients of value
        real(dp), allocatable :: unit(:) !! V'/(a^3 B_r^2) [T^-2]
    end type profile_turbulence_t

    !> Trace impurity at the nodes 0:n: density over n_e and mean charge,
    !! held by the solver, which takes the radiation with its slope in T_e. pick: temperatures
    !! [eV] that choose the range of the fitted cooling factor, which jumps between its ranges.
    !! Without pick one range turns into the next, as a path through many states needs it
    type :: profile_impurity_t
        type(cooling_t) :: atom
        real(dp) :: mass = 0 !! atomic units
        real(dp), allocatable :: fraction(:), charge(:), pick(:)
        !> Time [s] that an ion stays before a neutral atom replaces it. Coronal equilibrium if 0
        real(dp) :: residence = 0
    end type profile_impurity_t

    !> Hydrogen or helium-3 ions of one energy that slow down where they are born. They heat, react
    !! with the thermal ions and count in the amount of their isotope
    type :: profile_beam_t
        integer :: isotope = DEUTERIUM
        real(dp) :: energy = 0 !! [keV]
        real(dp), allocatable :: births(:) !! at the nodes 0:n [m^-3 s^-1]
    end type profile_beam_t

    !> Fast ions of a given density and pressure at the nodes 0:n. They dilute the main ions, and with
    !! milca_profile_turbulence they are a species of the modes and press on the surfaces. Their
    !! power has to be part of the heating. fraction: density over n_e, held by the solver
    type :: profile_fast_species_t
        real(dp) :: mass = 2, charge = 1 !! mass in atomic units
        real(dp), allocatable :: fraction(:), pressure(:) !! [Pa]
        !> Their reactions with the thermal ions if allocated [1/(m^3 s)], (channel, node), held
        real(dp), allocatable :: reactions(:, :)
    end type profile_fast_species_t

    !> Allocated with the bounds 0:n. particles [m^-3 s^-1] counts if solve_density, otherwise
    !! density is held
    type :: profile_input_t
        real(dp), allocatable :: heat_e(:), heat_i(:), loss(:), density(:), particles(:)
        real(dp) :: edge_te = 0, edge_ti = 0 !! [eV]
        logical :: solve_density = .false.
        !> Factors (electrons, ions) of the closed collisional laws at the faces 1:n if allocated,
        !! the fluxes of a drift-kinetic solver over those of profile_fluxes
        real(dp), allocatable :: kinetic(:, :)
        !> eps_eff^(3/2) at the faces 1:n over model%ripple if allocated
        real(dp), allocatable :: ripple(:)
        !> Particle flow of a drift-kinetic solver over the density at the faces 1:n [m^3/s] if
        !! allocated, instead of the closed laws. Counts if solve_density
        real(dp), allocatable :: drift(:)
        !> Turbulence of milca_profile_turbulence in place of both gradient laws if allocated
        type(profile_turbulence_t), allocatable :: turbulence
        !> Second impurity next to that of the model, not part of model%zeff
        type(profile_impurity_t), allocatable :: impurity
        type(profile_fast_species_t), allocatable :: fast
        !> Set by profile_beams. Their births add to particles
        type(profile_beam_t), allocatable :: beam(:)
        type(fast_rule_t) :: rule
    end type profile_input_t

    !> Reactions [1/s] of fast ions with each other, and of the tritons and helium-3 ions of D-D
    !! while they slow down. share: largest part of an isotope that is fast
    type :: profile_fast_t
        real(dp) :: among(channels) = 0, burnt(channels) = 0, share = 0
    end type profile_fast_t

    !> Mass [u] and charge of the main ions, and the change of everything that composition gives
    type :: composition_t
        real(dp) :: mass = 0, charge = 0
        real(dp) :: dmass = 0, dcharge = 0, main = 0, ions = 0, pair = 0, zeff = 0
        real(dp) :: dpairs(channels) = 0, share(isotopes) = 0, dshare(isotopes) = 0
    end type composition_t

    type :: profile_state_t
        real(dp), allocatable :: u(:, :) !! ln T_e, ln T_i, ln n_e at the nodes 0:n
        real(dp), allocatable :: change(:, :, :) !! derivatives of u in the logarithms of the inputs
        real(dp), allocatable :: factor(:, :) !! factorised Jacobian
        integer, allocatable :: pivot(:)
        integer :: steps = 0, status = 1
        real(dp) :: defect = 0 !! largest error of a cell balance over the heating power
    end type profile_state_t

    interface
        subroutine dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, kl, ku, ldab
            real(dp), intent(inout) :: ab(ldab, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgbtrf
        subroutine dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, kl, ku, nrhs, ldab, ipiv(*), ldb
            real(dp), intent(in) :: ab(ldab, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgbtrs
    end interface
    !> Lowest density gradient -d ln n/drho in the runs behind the electron-scale flux, rounding
    real(dp), parameter :: slab_low = 0.1_dp, slab_width = 0.02_dp
    integer, parameter :: band = 5, rows = 3*band + 1
contains
    pure subroutine profile_mixture(model)
        !! Mass and charge of the main ions from the amounts of the isotopes
        type(profile_model_t), intent(inout) :: model
        type(fuel_mixture_t) :: mix
        if (.not. sum(model%amount) > 0) return
        mix = fuel_mixture(model%amount)
        model%mass = mix%mass; model%charge = mix%charge; model%fuel = 0
    end subroutine profile_mixture

    pure subroutine composition(model, main, ions, pair, zeff, input, nodes, dk, change)
        !! Densities over n_e of the main and of all ions, sum of n Z^2/(n_e mass), Z_eff.
        !! nodes: with the impurity and the fast ions of input, averaged over them. change: all of it along dk
        type(profile_model_t), intent(in) :: model
        real(dp), intent(out) :: main, ions, pair
        real(dp), intent(out), optional :: zeff
        type(profile_input_t), intent(in), optional :: input
        integer, intent(in), optional :: nodes(:)
        real(dp), intent(in), optional :: dk(inputs)
        type(composition_t), intent(out), optional :: change
        type(fuel_mixture_t) :: mix
        type(composition_t) :: d
        real(dp) :: impurity, trace, charge, light, z, top, g, slow, dimp, dz, dg, dslow, dh, excess, &
            total
        real(dp), parameter :: alpha = 4.0026_dp
        dz = 0; dg = 0; dslow = 0; dh = 0
        if (sum(model%amount) > 0) then
            ! z: mean charge of the main ions, g: mean square over mean, slow: mean of Z^2/mass
            mix = fuel_mixture(model%amount)
            z = mix%charge; g = mix%square/z; slow = mix%slowing
            d%mass = mix%mass; d%charge = z; d%share = mix%share
            if (present(dk)) then
                associate (by => dk(AMOUNT + 1:AMOUNT + isotopes))
                    dz = dot_product(mix%dcharge, by); d%dmass = dot_product(mix%dmass, by)
                    dg = dot_product(mix%dsquare, by)/z - g*dz/z
                    dslow = dot_product(mix%dslowing, by); d%dpairs = matmul(mix%dpairs, by)
                    d%dshare = matmul(mix%dshare, by)
                end associate
            end if
            d%dcharge = dz
        else
            ! Mean of 1/mass over the main ions, deuterium and tritium of 2.0141 and 3.0160 u in
            ! the fuel
            light = (1 - model%fuel)/model%mass + model%fuel*(1/2.0141_dp + 1/3.0160_dp)/2
            z = model%charge; g = z; slow = z**2*light
            d%mass = model%mass; d%charge = z
        end if
        if (present(dk)) dh = model%helium*dk(ASH)
        associate (zi => model%impurity_charge, h => model%helium)
            ! Z_eff counts the helium. What is left over the main ions is the impurity
            excess = model%zeff - g - 2*h*(2 - g)
            total = max(model%zeff, g + 2*h*(2 - g))
            impurity = 0; dimp = 0; top = 0
            if (excess > 0) then
                impurity = excess/(zi*(zi - g))
                dimp = (-dg - 2*dh*(2 - g) + 2*h*dg)/(zi*(zi - g)) + impurity*dg/(zi - g)
            else
                top = dg + 2*dh*(2 - g) - 2*h*dg
            end if
            main = (1 - zi*impurity - 2*h)/z
            d%main = (-zi*dimp - 2*dh)/z - main*dz/z
            ions = main + impurity + h
            d%ions = d%main + dimp + dh
            pair = main*slow + impurity*zi/2 + 4*h/alpha
            d%pair = d%main*slow + main*dslow + dimp*zi/2 + 4*dh/alpha
            d%zeff = top
            if (present(zeff)) zeff = total
            if (present(input)) then
                if (allocated(input%impurity)) then
                    associate (heavy => input%impurity)
                        trace = sum(heavy%fraction(nodes))/size(nodes)
                        charge = sum(heavy%charge(nodes))/size(nodes)
                        main = main - charge*trace/z
                        ions = ions + trace - charge*trace/z
                        pair = pair + trace*charge**2/heavy%mass - charge*trace*slow/z
                        if (present(zeff)) zeff = zeff + charge*trace*(charge - g)
                        d%main = d%main + charge*trace*dz/z**2
                        d%ions = d%ions + charge*trace*dz/z**2
                        d%pair = d%pair - charge*trace*(dslow - slow*dz/z)/z
                        d%zeff = d%zeff - charge*trace*dg
                    end associate
                end if
                if (allocated(input%fast)) then
                    associate (q => input%fast%charge)
                        ! Charge of the fast ions over that of the electrons
                        trace = q*sum(input%fast%fraction(nodes))/size(nodes)
                        main = main - trace/z
                        ions = ions - trace/z
                        pair = pair - trace*slow/z
                        if (present(zeff)) zeff = zeff + trace*(q - g)
                        d%main = d%main + trace*dz/z**2
                        d%ions = d%ions + trace*dz/z**2
                        d%pair = d%pair - trace*(dslow - slow*dz/z)/z
                        d%zeff = d%zeff - trace*dg
                    end associate
                end if
            end if
        end associate
        if (present(change)) change = d
    end subroutine composition

    pure real(dp) function collision_rate(mass, charge) result(rate)
        !! T^(3/2)/(tau n lnL), T in eV, tau = 12 pi^1.5 eps0^2 sqrt(m) T^1.5/(n Z^4 e^4 lnL) of
        !! the ions. That of the electrons is shorter by sqrt(2)
        real(dp), intent(in) :: mass, charge
        rate = charge*qe**2.5_dp/(12*pi**1.5_dp*eps0**2*sqrt(mass))
    end function collision_rate

    pure subroutine face_terms(g, model, input, j, s, ds, dk, flux, dflux)
        !! Fluxes (Q_e, Q_i [W], e Gamma [A]) of every term through face j and their change along
        !! ds of the state s = (T_e, T_i, n) at the nodes j - 1 and j and dk of the logarithms.
        !! Without solve_density a pinch holds the density and no particles flow.
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        integer, intent(in) :: j
        real(dp), intent(in) :: s(6), ds(6), dk(inputs)
        real(dp), intent(out) :: flux(3, terms), dflux(3, terms)
        real(dp), parameter :: o = 0
        integer :: i
        real(dp) :: h, area, scale, gyro, limit, dil, main, pair, eps, coll, colle, star, step
        real(dp) :: ripe, ripi, root, mass, lne, lni, dlne, dlni, enthalpy, denthalpy
        real(dp) :: gyro_i, stiff, base, dense, zeff, dcoll, dcolle, dstar, heavier, charge, ddil
        type(composition_t) :: d
        h = g%edge/g%n
        area = qe*g%area(j)/h; scale = g%major/(g%slope(j)*h)
        call composition(model, main, dil, pair, zeff, input, [j - 1, j], dk, d)
        mass = d%mass*amu; charge = d%charge; ddil = d%ions
        heavier = d%dmass/d%mass/2 !! of the root of the mass
        flux = 0; dflux = 0
        associate (te1 => s(1), ti1 => s(2), n1 => s(3), te2 => s(4), ti2 => s(5), n2 => s(6), &
                a1 => ds(1), b1 => ds(2), c1 => ds(3), a2 => ds(4), b2 => ds(5), c2 => ds(6), &
                m => model)
            gyro = g%q(j)**m%q_exponent*sqrt(mass/qe)/(g%field**2*g%major)
            limit = m%limit_i*(1 + m%limit_shear*max(g%shear(j), -m%limit_reversed*g%shear(j))/g%q(j))
            gyro_i = gyro; stiff = m%stiffness_i; base = m%residual_i; dense = 0
            if (allocated(g%line_limit)) then
                ! T_i = T_e in the runs behind the law, where 1 + T_i/T_e = 2
                gyro_i = sqrt(mass/qe)*g%line_strength(j)
                limit = m%line_limit*g%line_limit(j)/2
                stiff = m%line_stiffness; base = 0; dense = m%line_density
            end if
            if (allocated(input%turbulence)) then
                call local_turbulence(flux(:, 1), dflux(:, 1))
            else if (stiff > 0 .or. base > 0) then
                call flux_ion_gradient(te1, ti1, n1, te2, ti2, n2, area, scale, gyro_i, limit, &
                    stiff, base, m%width, m%electron_share, m%diffusion_ratio, &
                    m%pinch, dil, dense, flux(1, 1), flux(2, 1), flux(3, 1))
                call flux_ion_gradient_jvp(te1, ti1, n1, te2, ti2, n2, area, scale, gyro_i, limit, &
                    stiff, base, m%width, m%electron_share, m%diffusion_ratio, &
                    m%pinch, dil, dense, a1, b1, c1, a2, b2, c2, o, o, &
                    gyro_i*(heavier - 2*dk(FIELD)), limit*dk(LIMIT_I), stiff*dk(STIFF_I), &
                    base*dk(RESIDUAL), o, o, o, o, ddil, o, dflux(1, 1), dflux(2, 1), dflux(3, 1))
            end if
            if (allocated(input%turbulence)) then
                flux(:, 2) = 0
            else if (allocated(g%line_electron)) then
                associate (gyro_e => sqrt(me/qe)*m%line_electron*g%line_electron(1, j), &
                    p => g%line_electron(2:4, j), steep => 1/h)
                    call flux_electron_slab(te1, ti1, n1, te2, ti2, n2, area, steep, gyro_e, &
                        slab_low, p(1), p(2), p(3), zeff, slab_width, flux(1, 2), flux(2, 2), &
                        flux(3, 2))
                    call flux_electron_slab_jvp(te1, ti1, n1, te2, ti2, n2, area, steep, gyro_e, &
                        slab_low, p(1), p(2), p(3), zeff, slab_width, a1, b1, c1, a2, b2, c2, &
                        o, o, gyro_e*(dk(STIFF_E) - 2*dk(FIELD)), o, o, o, o, d%zeff, o, &
                        dflux(1, 2), dflux(2, 2), dflux(3, 2))
                end associate
            else if (m%stiffness_e > 0 .or. m%residual_e > 0) then
                call flux_electron_gradient(te1, ti1, n1, te2, ti2, n2, area, scale, gyro, &
                    m%limit_e, m%stiffness_e, m%residual_e, m%width, m%diffusion_ratio, m%pinch, &
                    flux(1, 2), flux(2, 2), flux(3, 2))
                call flux_electron_gradient_jvp(te1, ti1, n1, te2, ti2, n2, area, scale, gyro, &
                    m%limit_e, m%stiffness_e, m%residual_e, m%width, m%diffusion_ratio, m%pinch, &
                    a1, b1, c1, a2, b2, c2, o, o, gyro*(heavier - 2*dk(FIELD)), &
                    m%limit_e*dk(LIMIT_E), &
                    m%stiffness_e*dk(STIFF_E), m%residual_e*dk(RESIDUAL), o, o, o, &
                    dflux(1, 2), dflux(2, 2), dflux(3, 2))
            end if
            if (max(m%chi_e, m%chi_i, m%diffusivity) > 0) then
                call flux_prescribed(te1, ti1, n1, te2, ti2, n2, area, scale, m%chi_e, m%chi_i, &
                    m%diffusivity, m%pinch, dil, flux(1, 3), flux(2, 3), flux(3, 3))
                call flux_prescribed_jvp(te1, ti1, n1, te2, ti2, n2, area, scale, m%chi_e, &
                    m%chi_i, m%diffusivity, m%pinch, dil, a1, b1, c1, a2, b2, c2, o, o, &
                    m%chi_e*dk(PRESCRIBED), m%chi_i*dk(PRESCRIBED), &
                    m%diffusivity*dk(PRESCRIBED), o, ddil, dflux(1, 3), dflux(2, 3), dflux(3, 3))
            end if
            call coulomb_electron((n1 + n2)/2, (te1 + te2)/2, lne, (c1 + c2)/2, (a1 + a2)/2, dlne)
            call coulomb_ion(main*(n1 + n2)/2, (ti1 + ti2)/2, charge, lni, main*(c1 + c2)/2 &
                + d%main*(n1 + n2)/2, (b1 + b2)/2, dlni)
            if (lni > 1) dlni = dlni - 3*d%dcharge/charge
            eps = g%radius(j)/g%major
            coll = collision_rate(mass, charge**2*zeff)
            dcoll = coll*(2*d%dcharge/charge + d%zeff/zeff - heavier)
            if (m%axisymmetric > 0) then
                star = g%q(j)*g%major*sqrt(mass/qe)/eps**1.5_dp
                step = m%axisymmetric*g%q(j)**2*2*mass/(charge**2*qe*g%field**2)/eps**1.5_dp
                dstar = star*heavier
                call flux_axisymmetric(ti1, n1, ti2, n2, area, coll, star, step, eps, dil, &
                    lni, flux(2, 4))
                call flux_axisymmetric_jvp(ti1, n1, ti2, n2, area, coll, star, step, eps, dil, &
                    lni, b1, c1, b2, c2, o, dcoll, dstar, step*(dk(AXISYMMETRIC) - 2*dk(FIELD) &
                    + 2*heavier - 2*d%dcharge/charge), o, ddil, dlni, dflux(2, 4))
            end if
            if (m%ripple > 0) then
                ! Coefficients: nc_chi_e_1nu, nc_chi_i_1nu, nc_chi_i_sqrtnu of the tables
                colle = sqrt(2.0_dp)*collision_rate(me, zeff); dcolle = colle*d%zeff/zeff
                ripe = 21.45_dp*m%ripple/(g%field*g%major)**2
                ripi = 36*m%ripple/(charge*g%field*g%major)**2
                if (allocated(input%ripple)) then
                    ripe = ripe*input%ripple(j); ripi = ripi*input%ripple(j)
                end if
                root = 1.22_dp*m%harmonic**2*eps**1.5_dp/sqrt(g%field*g%major) &
                    *(g%radius(g%n)/m%electric)**1.5_dp
                call flux_ripple(te1, ti1, n1, te2, ti2, n2, area, ripe, ripi, root, colle, &
                    coll, dil, lne, lni, flux(1, 5), flux(2, 5), flux(3, 5))
                call flux_ripple_jvp(te1, ti1, n1, te2, ti2, n2, area, ripe, ripi, root, colle, &
                    coll, dil, lne, lni, a1, b1, c1, a2, b2, c2, o, &
                    ripe*(dk(RIPPLE) - 2*dk(FIELD)), &
                    ripi*(dk(RIPPLE) - 2*dk(FIELD) - 2*d%dcharge/charge), &
                    root*(dk(RIPPLE) - dk(FIELD)/2), dcolle, dcoll, ddil, dlne, dlni, &
                    dflux(1, 5), dflux(2, 5), dflux(3, 5))
            end if
            if (allocated(input%kinetic)) then
                do i = 1, 3
                    flux(i, 4:5) = flux(i, 4:5)*input%kinetic(mod(i - 1, 2) + 1, j)
                    dflux(i, 4:5) = dflux(i, 4:5)*input%kinetic(mod(i - 1, 2) + 1, j)
                end do
            end if
            ! The closed laws leave the enthalpy of the ripple flux to flux_convected, the
            ! drift-kinetic heat already holds it
            enthalpy = flux(3, 5); denthalpy = dflux(3, 5)
            if (allocated(input%drift)) then
                flux(3, 4:5) = [0.0_dp, qe*input%drift(j)*(n1 + n2)/2]
                dflux(3, 4:5) = [0.0_dp, qe*input%drift(j)*(c1 + c2)/2]
                enthalpy = 0; denthalpy = 0
            end if
            if (input%solve_density) then
                associate (gam => sum(flux(3, :5)), dgam => sum(dflux(3, :5)))
                    call flux_convected(te1, ti1, te2, ti2, gam, enthalpy, dil, flux(1, 6), &
                        flux(2, 6))
                    call flux_convected_jvp(te1, ti1, te2, ti2, gam, enthalpy, dil, a1, b1, &
                        a2, b2, dgam, denthalpy, ddil, dflux(1, 6), dflux(2, 6))
                    flux(1:2, 6) = model%convection*flux(1:2, 6)
                    dflux(1:2, 6) = model%convection*dflux(1:2, 6)
                end associate
            else
                flux(3, :) = 0; dflux(3, :) = 0
            end if
        end associate
    contains
        pure subroutine local_turbulence(f, df)
            real(dp), intent(out) :: f(3), df(3)
            real(dp) :: coef
            associate (t => input%turbulence, a => ds)
                coef = qe*t%unit(j)*sqrt(mass/qe)*model%line_stiffness
                associate (b => t%value(:, j), c => t%slope(:, :, j), x => t%at(:, j))
                    call flux_local(s(1), s(2), s(3), s(4), s(5), s(6), coef, 1/h, b(1), &
                        b(2), b(3), c(1, 1), c(1, 2), c(1, 3), c(2, 1), c(2, 2), c(2, 3), c(3, 1), &
                        c(3, 2), c(3, 3), x(1), x(2), x(3), f(1), f(2), f(3))
                    call flux_local_jvp(s(1), s(2), s(3), s(4), s(5), s(6), coef, 1/h, &
                        b(1), b(2), b(3), c(1, 1), c(1, 2), c(1, 3), c(2, 1), c(2, 2), c(2, 3), &
                        c(3, 1), c(3, 2), c(3, 3), x(1), x(2), x(3), a(1), a(2), a(3), a(4), a(5), &
                        a(6), coef*(dk(STIFF_I) - 2*dk(FIELD) + heavier), o, o, o, o, o, o, o, o, o, o, o, &
                        o, o, o, o, o, df(1), df(2), df(3))
                end associate
            end associate
        end subroutine local_turbulence
    end subroutine face_terms

    pure subroutine node_power(g, model, input, k, s, ds, dk, power, dpower, alpha, dalpha, dark, &
            ddark, rate, drate, yields, beamed)
        !! Power densities into (electrons, ions) at node k, alpha: from fusion alone, dark: lost by
        !! radiation. rate: reactions of each channel [m^-3 s^-1], beamed: those of fast ions.
        !! yields: beam_yields at this state, otherwise calculated here
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        integer, intent(in) :: k
        real(dp), intent(in) :: s(3), ds(3), dk(inputs)
        real(dp), intent(out) :: power(2), dpower(2), alpha, dalpha, dark, ddark
        real(dp), intent(out), optional :: rate(channels), drate(channels), beamed(channels)
        type(fast_yield_t), intent(in), optional :: yields(:)
        real(dp) :: into(2), dinto(2)
        real(dp) :: c(4), dc(4), p(4), dp_(4), main, ions, pair, ratio, lne, dlne, unused
        real(dp) :: zeff, seen, cooling, slope, dwell, heat(2), dheat(2), share(2), dshare(2), born, dborn, &
            born_rate(channels), dborn_rate(channels)
        type(fast_slowing_t) :: o
        type(composition_t) :: d
        integer :: i
        call composition(model, main, ions, pair, zeff, input, [k], dk, d)
        c = 0; dc = 0
        c(1) = model%exchange*3*me/amu*pair*qe*sqrt(2.0_dp)*collision_rate(me, 1.0_dp)
        seen = zeff
        ! The cooling factor of this impurity contains its bremsstrahlung
        if (allocated(input%impurity)) &
            seen = zeff - input%impurity%fraction(k)*input%impurity%charge(k)**2
        call bremsstrahlung(s(1), seen, c(2), dc(2))
        c(2) = model%bremsstrahlung*c(2); dc(2) = model%bremsstrahlung*dc(2)*ds(1)
        if (abs(d%zeff) > 0) then
            ! Linear in Z_eff
            call bremsstrahlung(s(1), seen + 1, slope, unused)
            dc(2) = dc(2) + (model%bremsstrahlung*slope - c(2))*d%zeff
        end if
        c(3) = model%cooling
        if (model%ohmic) then
            ! Resistivity of Spitzer, with the trapped particles of Redl et al. without collisions
            associate (z => zeff, x => g%trapped(k))
                ! Powers of T and the Coulomb logarithm follow in power_densities
                call bootstrap_conductivity(x, 0.0_dp, z, sqrt(z - 1), ratio)
                c(4) = g%current(k)**2*spitzer_resistivity(1.0_dp, z, 1.0_dp)/ratio
            end associate
        end if
        dc(1) = c(1)*(dk(EXCHANGE) + d%pair/pair)
        if (allocated(input%impurity)) then
            dwell = 0
            associate (heavy => input%impurity)
                if (allocated(heavy%pick)) then
                    call cooling_rate(heavy%atom, s(1), heavy%pick(k), COOLING_CORONAL, cooling, &
                        slope, unused)
                else
                    call cooling_rate_smooth(heavy%atom, s(1), merge(s(3)*heavy%residence, &
                        COOLING_CORONAL, heavy%residence > 0), cooling, slope, dwell)
                    if (.not. heavy%residence > 0) dwell = 0
                end if
                c(3) = c(3) + heavy%fraction(k)*cooling
                dc(3) = heavy%fraction(k)*(slope*ds(1) + dwell*ds(3)/s(3))
            end associate
        end if
        dc(2:3) = dc(2:3) + c(2:3)*dk(RADIATION)
        dc(4) = 2*c(4)*dk(FIELD)
        if (model%ohmic .and. abs(d%zeff) > 0) then
            dc(4) = dc(4) + c(4)*ohmic_slope(zeff, g%trapped(k))*d%zeff
        end if
        call coulomb_electron(s(3), s(1), lne, ds(3), ds(1), dlne)
        call power_densities(s(1), s(2), s(3), c(1), c(2), c(3), c(4), lne, p(1), p(2), p(3), p(4))
        call power_densities_jvp(s(1), s(2), s(3), c(1), c(2), c(3), c(4), lne, ds(1), ds(2), &
            ds(3), dc(1), dc(2), dc(3), dc(4), dlne, dp_(1), dp_(2), dp_(3), dp_(4))
        call reactions(model, main, s, ds, d, born_rate, dborn_rate)
        into = 0; dinto = 0
        if (present(beamed)) beamed = 0
        if (allocated(input%beam)) then
            if (present(yields)) then
                call beam_node(model, input, k, s, ds, dk, main, pair, d, yields, born_rate, &
                    dborn_rate, into, dinto, beamed)
            else
                call beam_node(model, input, k, s, ds, dk, main, pair, d, &
                    beam_yields(model, input, k, s), born_rate, dborn_rate, into, dinto, beamed)
            end if
        end if
        if (allocated(input%fast)) then
            if (allocated(input%fast%reactions)) then
                born_rate = born_rate + input%fast%reactions(:, k)
                if (present(beamed)) beamed = beamed + input%fast%reactions(:, k)
            end if
        end if
        heat = 0; dheat = 0
        do i = 1, size(charged_product)
            associate (f => charged_product(i))
                if (.not. born_rate(f%channel) > 0) cycle
                born = born_rate(f%channel)*1.0e3_dp*f%energy*qe*model%alpha_confined
                dborn = dborn_rate(f%channel)*1.0e3_dp*f%energy*qe*model%alpha_confined &
                    + born*dk(FUSION)
                o = fast_slowing(f%mass, f%charge, f%energy, 0.0_dp, around(s, pair, d), &
                    around_change(ds, d))
                call charged_power(s(1), born, 1.0e3_dp*f%energy, o%stop, o%electrons, o%ions, &
                    share(1), share(2))
                call charged_power_jvp(s(1), born, 1.0e3_dp*f%energy, o%stop, o%electrons, o%ions, &
                    ds(1), dborn, 0.0_dp, o%stop*2*d%pair/(3*pair), o%delectrons, o%dions, &
                    dshare(1), dshare(2))
                heat = heat + share; dheat = dheat + dshare
            end associate
        end do
        dark = input%loss(k) + p(2) + p(3)
        ddark = input%loss(k)*dk(RADIATION) + dp_(2) + dp_(3)
        power = [input%heat_e(k) - p(1) + heat(1) + p(4) - dark, input%heat_i(k) + p(1) + heat(2)] &
            + into
        dpower = [input%heat_e(k)*dk(HEAT_E) - dp_(1) + dheat(1) + dp_(4) - ddark, &
            input%heat_i(k)*dk(HEAT_I) + dp_(1) + dheat(2)] + dinto
        alpha = sum(heat); dalpha = sum(dheat)
        if (present(rate)) rate = born_rate
        if (present(drate)) drate = dborn_rate + born_rate*dk(FUSION)
    end subroutine node_power

    subroutine profile_beams(input, beam)
        !! Adds beams to the input
        type(profile_input_t), intent(inout) :: input
        type(profile_beam_t), intent(in) :: beam(:)
        integer :: i
        input%beam = beam; input%rule = fast_rule()
        do i = 1, size(beam)
            ! An assigned expression starts at 1
            associate (births => beam(i)%births)
                deallocate (input%beam(i)%births)
                allocate (input%beam(i)%births(0:size(births) - 1), source=births)
            end associate
        end do
    end subroutine profile_beams

    pure type(fast_plasma_t) function around(s, pair, d)
        !! The plasma of node values as milca_beam_fusion takes it
        real(dp), intent(in) :: s(3), pair
        type(composition_t), intent(in) :: d
        around = fast_plasma_t(s(1)/1000, s(2)/1000, s(3), d%share, d%charge, d%mass, pair)
    end function around

    pure type(fast_plasma_t) function around_change(ds, d)
        !! The change of around with that of the node values and of the composition
        real(dp), intent(in) :: ds(3)
        type(composition_t), intent(in) :: d
        around_change = fast_plasma_t(ds(1)/1000, ds(2)/1000, ds(3), d%dshare, d%dcharge, d%dmass, d%pair)
    end function around_change

    pure function beam_yields(model, input, k, s) result(y)
        !! Costly part of the beams at node k
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        integer, intent(in) :: k
        real(dp), intent(in) :: s(3)
        type(fast_yield_t) :: y(size(input%beam))
        type(composition_t) :: d
        real(dp) :: main, ions, pair
        call composition(model, main, ions, pair, input=input, nodes=[k], change=d)
        y = fast_yields(input%rule, input%beam%isotope, input%beam%energy, around(s, pair, d))
    end function beam_yields

    pure subroutine beam_node(model, input, k, s, ds, dk, main, pair, d, y, rate, drate, heat, &
            dheat, beamed)
        !! Heat [W/m^3] of the beams to (electrons, ions). Their ions leave the thermal plasma while
        !! they are fast: rate becomes the thermal rate of what is left with the reactions of the
        !! fast ions with it. Fast ions among themselves are left out (docs/beam-fusion.md)
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        integer, intent(in) :: k
        real(dp), intent(in) :: s(3), ds(3), dk(inputs), main, pair
        type(composition_t), intent(in) :: d
        type(fast_yield_t), intent(in) :: y(:)
        real(dp), intent(inout) :: rate(channels), drate(channels)
        real(dp), intent(out) :: heat(2), dheat(2)
        real(dp), intent(out), optional :: beamed(channels)
        type(fast_plasma_t) :: plasma, change
        type(fast_slowing_t) :: o
        type(fast_rates_t) :: more, dmore
        real(dp), dimension(size(input%beam)) :: births, dbirths, denergy
        real(dp) :: share(2), dshare(2), w, dw
        integer :: i
        heat = 0; dheat = 0
        plasma = around(s, pair, d)
        change = around_change(ds, d)
        do i = 1, size(input%beam)
            associate (beam => input%beam(i))
                births(i) = beam%births(k)
                ! The power is given, so the births fall with the energy
                dbirths(i) = births(i)*(dk(BEAM_POWER) - dk(BEAM_ENERGY))
                denergy(i) = beam%energy*dk(BEAM_ENERGY)
                if (.not. births(i) > 0) cycle
                o = fast_slowing(isotope_mass(beam%isotope), 1.0_dp, beam%energy, denergy(i), plasma, &
                    change)
                w = 1.0e3_dp*qe*births(i)*beam%energy; dw = w*dk(BEAM_POWER)
                call charged_power(s(1), w, 1.0e3_dp*beam%energy, o%stop, o%electrons, o%ions, &
                    share(1), share(2))
                call charged_power_jvp(s(1), w, 1.0e3_dp*beam%energy, o%stop, o%electrons, o%ions, &
                    ds(1), dw, 1.0e3_dp*denergy(i), o%stop*2*d%pair/(3*pair), o%delectrons, o%dions, &
                    dshare(1), dshare(2))
                heat = heat + share; dheat = dheat + dshare
            end associate
        end do
        if (.not. sum(model%amount) > 0) return
        call fast_rates(input%beam%isotope, input%beam%energy, births, denergy, dbirths, y, plasma, &
            change, more, dmore)
        rate = rate + main*more%linear + more%square
        drate = drate + d%main*more%linear + main*dmore%linear + dmore%square
        if (present(beamed)) beamed = main*more%of_fast(:, 1) + more%of_fast(:, 2)
    end subroutine beam_node

    pure real(dp) function ohmic_slope(z, trapped) result(slope)
        !! d ln(resistivity)/dZ, by central differences of a smooth fit within 1e-9
        real(dp), intent(in) :: z, trapped
        real(dp), parameter :: h = 1.0e-4_dp
        real(dp) :: ratio(2), at(2)
        integer :: i
        at = [max(z - h, 1.0_dp), z + h]
        do i = 1, 2
            call bootstrap_conductivity(trapped, 0.0_dp, at(i), sqrt(at(i) - 1), ratio(i))
            ratio(i) = spitzer_resistivity(1.0_dp, at(i), 1.0_dp)/ratio(i)
        end do
        slope = log(ratio(2)/ratio(1))/(at(2) - at(1))
    end function ohmic_slope

    pure subroutine reactions(model, main, s, ds, d, rate, drate)
        !! Thermal reactions of each channel [m^-3 s^-1]
        type(profile_model_t), intent(in) :: model
        real(dp), intent(in) :: main, s(3), ds(3)
        type(composition_t), intent(in) :: d
        real(dp), intent(out) :: rate(channels), drate(channels)
        type(fuel_mixture_t) :: mix
        real(dp) :: sv(channels), dsv(channels), pairs(channels), dpairs(channels)
        rate = 0; drate = 0
        pairs = 0; dpairs = 0
        if (sum(model%amount) > 0) then
            mix = fuel_mixture(model%amount)
            pairs = mix%pairs; dpairs = d%dpairs
        else
            pairs(1) = model%fuel**2/4
        end if
        if (.not. maxval(pairs) > 0) return
        call channel_rates(s(2)/1000, sv(1), sv(2), sv(3), sv(4))
        call channel_rates_jvp(s(2)/1000, ds(2)/1000, dsv(1), dsv(2), dsv(3), dsv(4))
        associate (n => main*s(3), dn => main*ds(3) + d%main*s(3))
            rate = pairs*n**2*sv
            drate = pairs*n*(2*dn*sv + n*dsv) + dpairs*n**2*sv
        end associate
    end subroutine reactions

    subroutine balances(g, model, input, u, r, jacobian, partial)
        !! r: outflow minus source of the cells 0:n-1 [W, W, A or 1], jacobian: its derivatives in u
        !! in band storage, partial: its derivatives in the logarithms of the inputs
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: u(3, 0:g%n)
        real(dp), intent(out) :: r(3, 0:g%n - 1), jacobian(rows, 3*g%n)
        real(dp), intent(out), optional :: partial(3, 0:g%n - 1, inputs)
        real(dp) :: s(6), ds(6), dk(inputs), flux(3, terms), dflux(3, terms), f(3), power(2), &
            dpower(2), alpha, dalpha, dark, ddark
        type(fast_yield_t), allocatable :: yields(:)
        integer :: j, k, i, p
        allocate (yields(0))
        r = 0; jacobian = 0
        if (present(partial)) partial = 0
        do j = 1, g%n
            s = exp([u(:, j - 1), u(:, j)])
            dk = 0
            do i = 1, 6
                ds = 0; ds(i) = s(i)
                call face_terms(g, model, input, j, s, ds, dk, flux, dflux)
                f = sum(dflux, 2)
                p = 3*(j - 1) + i
                if (p > 3*g%n) cycle
                call add(3*(j - 1), f, p)
                if (j < g%n) call add(3*j, -f, p)
            end do
            f = sum(flux, 2)
            r(:, j - 1) = r(:, j - 1) + f
            if (j < g%n) r(:, j) = r(:, j) - f
            if (.not. present(partial)) cycle
            do i = 1, inputs
                dk = 0; dk(i) = 1
                ds = 0
                ! The outermost node follows the edge values
                if (j == g%n) ds(4:6) = s(4:6)*edge_change(i)
                call face_terms(g, model, input, j, s, ds, dk, flux, dflux)
                f = sum(dflux, 2)
                partial(:, j - 1, i) = partial(:, j - 1, i) + f
                if (j < g%n) partial(:, j, i) = partial(:, j, i) - f
            end do
        end do
        do k = 0, g%n - 1
            s(:3) = exp(u(:, k))
            dk = 0
            if (allocated(input%beam)) yields = beam_yields(model, input, k, s(:3))
            do i = 1, 3
                ds = 0; ds(i) = s(i)
                call node_power(g, model, input, k, s(:3), ds(:3), dk, power, dpower, alpha, &
                    dalpha, dark, ddark, yields=yields)
                call add(3*k, [-g%volume(k)*dpower, 0.0_dp], 3*k + i)
            end do
            r(1:2, k) = r(1:2, k) - g%volume(k)*power
            if (input%solve_density) then
                r(3, k) = r(3, k) - qe*g%volume(k)*(input%particles(k) + beamed_in(k))
            else
                r(3, k) = u(3, k) - log(input%density(k))
                do p = max(1, 3*k - 2), min(3*g%n, 3*k + 6)
                    jacobian(2*band + 1 + 3*k + 3 - p, p) = merge(1.0_dp, 0.0_dp, p == 3*k + 3)
                end do
            end if
            if (.not. present(partial)) cycle
            do i = 1, inputs
                dk = 0; dk(i) = 1
                call node_power(g, model, input, k, s(:3), [0.0_dp, 0.0_dp, 0.0_dp], dk, power, &
                    dpower, alpha, dalpha, dark, ddark, yields=yields)
                partial(1:2, k, i) = partial(1:2, k, i) - g%volume(k)*dpower
                if (.not. input%solve_density) partial(3, k, i) = -merge(1, 0, i == DENSITY)
            end do
            if (input%solve_density) then
                partial(3, k, DENSITY) = partial(3, k, DENSITY) - qe*g%volume(k)*input%particles(k)
                partial(3, k, BEAM_POWER) = partial(3, k, BEAM_POWER) - qe*g%volume(k)*beamed_in(k)
                partial(3, k, BEAM_ENERGY) = partial(3, k, BEAM_ENERGY) &
                    + qe*g%volume(k)*beamed_in(k)
            end if
        end do
    contains
        pure real(dp) function beamed_in(k) result(born)
            integer, intent(in) :: k
            integer :: i
            born = 0
            if (.not. allocated(input%beam)) return
            do i = 1, size(input%beam)
                born = born + input%beam(i)%births(k)
            end do
        end function beamed_in

        subroutine add(row, value, column)
            integer, intent(in) :: row, column
            real(dp), intent(in) :: value(3)
            integer :: at, p_row
            do at = 1, 3
                p_row = 2*band + 1 + row + at - column
                jacobian(p_row, column) = jacobian(p_row, column) + value(at)
            end do
        end subroutine add
    end subroutine balances

    pure function edge_change(i) result(change)
        !! Derivatives of ln T_e, ln T_i, ln n_e at the edge in the logarithm of input i
        integer, intent(in) :: i
        real(dp) :: change(3)
        change = [merge(1.0_dp, 0.0_dp, i == EDGE_E), merge(1.0_dp, 0.0_dp, i == EDGE_I), &
            merge(1.0_dp, 0.0_dp, i == DENSITY)]
    end function edge_change

    subroutine profile_solve(g, model, input, centre, state, start)
        !! centre: temperature on the axis at the start [eV], which selects the state where
        !! several exist. start: ln T_e, ln T_i, ln n_e at the nodes instead.
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: centre
        type(profile_state_t), intent(out) :: state
        real(dp), intent(in), optional :: start(3, 0:g%n)
        integer, parameter :: max_steps = 400
        real(dp), parameter :: hottest = 5.0e5_dp !! [eV]
        real(dp) :: r(3, 0:g%n - 1), jacobian(rows, 3*g%n), partial(3, 0:g%n - 1, inputs)
        real(dp) :: du(3*g%n), inertia, dt, largest, main, ions, pair, power
        integer :: k, i, info, m, step
        m = 3*g%n
        allocate (state%u(3, 0:g%n), state%pivot(m))
        call composition(model, main, ions, pair)
        state%u(3, :) = log(input%density)
        if (allocated(input%impurity)) then
            ! Arrays allocated by the assignment of an expression count from 1
            associate (heavy => input%impurity)
                if (any([lbound(heavy%fraction), lbound(heavy%charge)] /= 0) &
                    .or. any([ubound(heavy%fraction), ubound(heavy%charge)] /= g%n)) return
                if (allocated(heavy%pick)) then
                    if (lbound(heavy%pick, 1) /= 0 .or. ubound(heavy%pick, 1) /= g%n) return
                end if
            end associate
        end if
        do k = 0, g%n
            associate (x => 1 - (g%rho(k)/g%edge)**2)
                state%u(1, k) = log(input%edge_te + max(0.0_dp, centre - input%edge_te)*x)
                state%u(2, k) = log(input%edge_ti + max(0.0_dp, centre - input%edge_ti)*x)
            end associate
        end do
        if (present(start)) state%u(:, :g%n - 1) = start(:, :g%n - 1)
        power = sum(g%volume*(input%heat_e + input%heat_i))
        if (allocated(input%beam)) then
            do i = 1, size(input%beam)
                power = power + sum(g%volume*input%beam(i)%births)*1.0e3_dp*qe*input%beam(i)%energy
            end do
        end if
        ! First step in pseudo time: a tenth of the energy content over the power
        dt = 0.15_dp*qe*(1 + ions)*sum(g%volume*exp(state%u(3, :) + state%u(1, :))) &
            /max(power, 1.0_dp)
        do step = 1, max_steps
            state%steps = step
            call balances(g, model, input, state%u, r, jacobian)
            do k = 0, g%n - 1
                do i = 1, merge(3, 2, input%solve_density)
                    inertia = g%volume(k)*qe*exp(state%u(3, k))/dt
                    if (i < 3) inertia = 1.5_dp*inertia*merge(1.0_dp, ions, i == 1) &
                        *exp(state%u(i, k))
                    jacobian(2*band + 1, 3*k + i) = jacobian(2*band + 1, 3*k + i) + inertia
                end do
            end do
            du = -reshape(r, [m])
            call dgbtrf(m, m, band, band, jacobian, rows, state%pivot, info)
            if (info /= 0) return
            call dgbtrs('N', m, band, band, 1, jacobian, rows, state%pivot, du, m, info)
            largest = maxval(abs(du))
            if (.not. ieee_is_finite(largest)) return
            ! A longer step leaves the transient, and the path to the steady state turns erratic
            if (largest > 0.5_dp) then
                dt = dt/4
                cycle
            end if
            state%u(:, :g%n - 1) = state%u(:, :g%n - 1) + reshape(du, [3, g%n])
            if (largest < 1.0e-11_dp .and. dt > 1.0e8_dp) exit
            dt = min(1.0e20_dp, dt*min(100.0_dp, 0.3_dp/max(largest, tiny(1.0_dp))))
        end do
        if (step > max_steps) return
        ! The threshold of the ion modes rises with T_i/T_e without bound, so a second state exists
        ! at any temperature. No term here holds for relativistic electrons or beyond.
        if (maxval(state%u(:2, :)) > log(hottest)) return
        call balances(g, model, input, state%u, r, jacobian, partial)
        call dgbtrf(m, m, band, band, jacobian, rows, state%pivot, info)
        if (info /= 0) return
        allocate (state%factor, source=jacobian)
        partial = -partial
        call dgbtrs('N', m, band, band, inputs, jacobian, rows, state%pivot, partial, m, info)
        allocate (state%change(3, 0:g%n, inputs))
        state%change(:, :g%n - 1, :) = partial
        do i = 1, inputs
            state%change(:, g%n, i) = edge_change(i)
        end do
        state%defect = maxval(abs(r(1:2, :)))/max(power, tiny(1.0_dp))
        state%status = 0
    end subroutine profile_solve

    subroutine profile_adjoint(g, model, input, state, seed, in_inputs, in_heat)
        !! Derivatives of the sum of seed times u over the nodes 0:n-1 in the logarithms of the
        !! inputs and in the heating (electrons, ions) of each node [1/(W/m^3)]
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        real(dp), intent(in) :: seed(3, 0:g%n - 1)
        real(dp), intent(out) :: in_inputs(inputs), in_heat(2, 0:g%n - 1)
        real(dp) :: r(3, 0:g%n - 1), jacobian(rows, 3*g%n), partial(3, 0:g%n - 1, inputs)
        real(dp) :: weight(3*g%n)
        integer :: i, info
        call balances(g, model, input, state%u, r, jacobian, partial)
        weight = reshape(seed, [3*g%n])
        call dgbtrs('T', 3*g%n, band, band, 1, state%factor, rows, state%pivot, weight, 3*g%n, info)
        do i = 1, inputs
            in_inputs(i) = -dot_product(weight, reshape(partial(:, :, i), [3*g%n]))
        end do
        do i = 0, g%n - 1
            in_heat(:, i) = weight(3*i + 1:3*i + 2)*g%volume(i)
        end do
    end subroutine profile_adjoint

    pure subroutine profile_observables(g, model, input, state, value, change)
        !! change: derivatives of the logarithms in the logarithms of the inputs
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        real(dp), intent(out) :: value(observables)
        real(dp), intent(out), optional :: change(observables, inputs)
        real(dp) :: s(3), ds(3), dk(inputs), power(2), dpower(2), alpha, dalpha, main, ions, pair
        real(dp) :: dark, ddark, dvalue(observables), rate(channels), drate(channels)
        type(composition_t) :: d
        integer :: i, k
        do i = 1, merge(inputs, 1, present(change))
            dk = 0; dk(i) = 1
            value = 0; dvalue = 0
            value(1:3) = exp(state%u(:, 0)); dvalue(1:3) = value(1:3)*state%change(:, 0, i)
            do k = 0, g%n
                s = exp(state%u(:, k)); ds = s*state%change(:, k, i)
                call composition(model, main, ions, pair, input=input, nodes=[k], dk=dk, change=d)
                call node_power(g, model, input, k, s, ds, dk, power, dpower, alpha, dalpha, dark, &
                    ddark, rate, drate)
                value(4) = value(4) + g%volume(k)*1.5_dp*qe*s(3)*(s(1) + ions*s(2))
                dvalue(4) = dvalue(4) + g%volume(k)*1.5_dp*qe*(ds(3)*(s(1) + ions*s(2)) &
                    + s(3)*(ds(1) + ions*ds(2) + d%ions*s(2)))
                value(5) = value(5) + g%volume(k)*sum(rate*channel_energy)*1.0e3_dp*qe
                dvalue(5) = dvalue(5) + g%volume(k)*sum(drate*channel_energy)*1.0e3_dp*qe
                value(6) = value(6) + g%volume(k)*(sum(power) + dark)
                dvalue(6) = dvalue(6) + g%volume(k)*(sum(dpower) + ddark)
            end do
            value(7) = value(4)/value(6)
            dvalue(7) = value(7)*(dvalue(4)/value(4) - dvalue(6)/value(6))
            if (.not. present(change)) return
            where (value > 0)
                change(:, i) = dvalue/value
            elsewhere
                change(:, i) = 0
            end where
        end do
    end subroutine profile_observables

    pure function profile_reactions(g, model, input, state, fast) result(rate)
        !! Reactions of each channel in the whole plasma [1/s], or those of the fast ions alone
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        logical, intent(in), optional :: fast
        real(dp) :: rate(channels)
        real(dp) :: power(2), dpower(2), alpha, dalpha, dark, ddark, here(channels), beamed(channels)
        integer :: k
        rate = 0
        do k = 0, g%n
            call node_power(g, model, input, k, exp(state%u(:, k)), spread(0.0_dp, 1, 3), &
                spread(0.0_dp, 1, inputs), power, dpower, alpha, dalpha, dark, ddark, here, &
                beamed=beamed)
            if (present(fast)) then
                if (fast) here = beamed
            end if
            rate = rate + g%volume(k)*here
        end do
    end function profile_reactions

    pure function profile_fast_ions(g, model, input, state) result(o)
        !! What the balance leaves out, for fast ions that stay and have no preferred direction
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        type(profile_fast_t) :: o
        type(composition_t) :: d
        type(fast_plasma_t) :: plasma
        type(fast_slowing_t) :: slow
        type(fast_yield_t), allocatable :: y(:)
        type(fast_yield_t) :: product
        type(fast_rule_t) :: rule
        real(dp), allocatable :: density(:), limit(:)
        real(dp) :: s(3), none(3), main, ions, pair, rate(channels), fuel(isotopes), power(2), &
            dpower(2), other(4)
        logical :: one(channels)
        integer :: k, i, j, c, beams
        beams = 0
        if (allocated(input%beam)) beams = size(input%beam)
        if (.not. sum(model%amount) > 0) return
        allocate (density(beams), limit(beams))
        none = 0; rule = fast_rule()
        do k = 0, g%n
            s = exp(state%u(:, k))
            call composition(model, main, ions, pair, input=input, nodes=[k], change=d)
            plasma = around(s, pair, d)
            call node_power(g, model, input, k, s, none, spread(0.0_dp, 1, inputs), power, dpower, &
                other(1), other(2), other(3), other(4), rate)
            fuel = 0
            if (beams > 0) y = beam_yields(model, input, k, s)
            do i = 1, beams
                associate (b => input%beam(i))
                    slow = fast_slowing(isotope_mass(b%isotope), 1.0_dp, b%energy, 0.0_dp, plasma, &
                        fast_plasma_t())
                    limit(i) = slow%critical; density(i) = b%births(k)*slow%time*y(i)%rest
                    fuel(b%isotope) = fuel(b%isotope) + density(i)
                end associate
            end do
            do i = 1, isotopes
                ! Also of an isotope that the amounts leave out
                if (fuel(i) > 0) o%share = max(o%share, fuel(i)/(main*s(3)*max(d%share(i), 1.0e-30_dp)))
            end do
            do i = 1, beams
                do j = 1, beams
                    do c = 1, channels
                        if (fast_target(c, input%beam(i)%isotope) /= input%beam(j)%isotope) cycle
                        ! Every pair comes twice
                        o%among(c) = o%among(c) + g%volume(k)*density(i)*density(j)/2 &
                            *fast_pair_reactivity(c, input%beam([i, j])%isotope, &
                            input%beam([i, j])%energy, s(2)/1000, limit([i, j]))
                    end do
                end do
            end do
            ! Tritons of D-D with deuterium, helium-3 ions of D-D with deuterium
            do i = 1, 2
                c = merge(CHANNEL_DT, CHANNEL_DHE3, i == 1)
                one = .false.; one(c) = .true.
                associate (f => charged_product(merge(3, 2, i == 1)), &
                    isotope => merge(TRITIUM, HELIUM3, i == 1), n => main*s(3)*d%share(DEUTERIUM) &
                    - fuel(DEUTERIUM))
                    slow = fast_slowing(isotope_mass(isotope), f%charge, f%energy, 0.0_dp, plasma, &
                        fast_plasma_t())
                    call fast_yield(rule, isotope, one, f%energy, s(2)/1000, slow%critical, product)
                    o%burnt(c) = o%burnt(c) + g%volume(k)*rate(f%channel)*slow%time*n*product%rate(c)
                end associate
            end do
        end do
    end function profile_fast_ions

    pure subroutine profile_fluxes(g, model, input, state, flux, source, radiated)
        !! flux(:, :, j): Q_e, Q_i [W], Gamma [1/s] of every term through face j. source(:, k):
        !! power [W] into electrons and ions of cell k. radiated: power lost by radiation [W]
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        real(dp), intent(out) :: flux(3, terms, g%n), source(2, 0:g%n), radiated
        real(dp) :: unused(3, terms), power(2), dpower(2), alpha, dalpha, dark, ddark
        integer :: j
        do j = 1, g%n
            call face_terms(g, model, input, j, &
                exp([state%u(:, j - 1), state%u(:, j)]), &
                spread(0.0_dp, 1, 6), spread(0.0_dp, 1, inputs), flux(:, :, j), unused)
        end do
        flux(3, :, :) = flux(3, :, :)/qe
        radiated = 0
        do j = 0, g%n
            call node_power(g, model, input, j, exp(state%u(:, j)), spread(0.0_dp, 1, 3), &
                spread(0.0_dp, 1, inputs), power, dpower, alpha, dalpha, dark, ddark)
            source(:, j) = g%volume(j)*power
            radiated = radiated + g%volume(j)*dark
        end do
    end subroutine profile_fluxes
end module milca_profile_transport
