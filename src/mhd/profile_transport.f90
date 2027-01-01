module milca_profile_transport
    !! Steady radial profiles of T_e, T_i and n_e on nested flux surfaces
    !! (docs/profile-transport.md). Finite volumes around the nodes rho_k: the flux of each
    !! interior face enters two cells with opposite signs, so the balances hold to rounding. The
    !! unknowns are the logarithms, solved by Newton's method in pseudo time with the exact
    !! Jacobian. The solution carries its derivatives in the logarithms of the model inputs.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_bootstrap_leaves, only: bootstrap_conductivity
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_fast, coulomb_ion
    use milca_edge_cooling_rate, only: cooling_t, cooling_rate, COOLING_CORONAL
    use milca_plasma_closures, only: spitzer_resistivity, bremsstrahlung
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport_leaves, only: flux_ion_gradient_jvp, flux_electron_gradient_jvp, &
        flux_electron_slab, flux_electron_slab_jvp, flux_local, flux_local_jvp, &
        flux_prescribed_jvp, flux_axisymmetric_jvp, flux_ripple_jvp, flux_convected_jvp, &
        flux_ion_gradient, flux_electron_gradient, flux_prescribed, flux_axisymmetric, &
        flux_ripple, flux_convected, power_densities, power_densities_jvp
    implicit none
    private
    public :: profile_model_t, profile_input_t, profile_state_t, profile_solve, profile_adjoint
    public :: profile_observables, profile_fluxes, composition, profile_turbulence_t
    public :: profile_impurity_t, node_power

    integer, parameter, public :: inputs = 17, observables = 7, terms = 6
    character(24), parameter, public :: input_name(inputs) = [character(24) :: &
        'electron heating', 'ion heating', 'density', 'edge T_e', 'edge T_i', 'ion threshold', &
        'ion stiffness', 'electron threshold', 'electron stiffness', 'residual turbulence', &
        'axisymmetric collisions', 'ripple collisions', 'prescribed diffusivity', &
        'electron-ion exchange', 'radiation', 'fusion reactivity', 'magnetic field']
    character(24), parameter, public :: observable_name(observables) = [character(24) :: &
        'central T_e [eV]', 'central T_i [eV]', 'central n_e [m^-3]', 'stored energy [J]', &
        'fusion power [W]', 'heating power [W]', 'energy confinement [s]']
    character(24), parameter, public :: term_name(terms) = [character(24) :: 'ion gradient', &
        'electron gradient', 'prescribed', 'axisymmetric collisions', 'ripple collisions', &
        'convection']
    integer, parameter :: HEAT_E = 1, HEAT_I = 2, DENSITY = 3, EDGE_E = 4, EDGE_I = 5, &
        LIMIT_I = 6, STIFF_I = 7, LIMIT_E = 8, STIFF_E = 9, RESIDUAL = 10, AXISYMMETRIC = 11, &
        RIPPLE = 12, PRESCRIBED = 13, EXCHANGE = 14, RADIATION = 15, FUSION = 16, FIELD = 17

    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837e-31_dp, &
        amu = 1.66053907e-27_dp, eps0 = 8.8541878e-12_dp

    type :: profile_model_t
        real(dp) :: mass = 2.5_dp, charge = 1 !! main ion, mass in atomic units
        real(dp) :: zeff = 1, impurity_charge = 6 !! one impurity with mass number 2 Z
        real(dp) :: fuel = 0 !! deuterium and tritium in equal parts over the main ions
        real(dp) :: alpha_confined = 1
        real(dp) :: cooling = 0 !! impurity fraction times cooling factor [W m^3]
        ! Turbulence, chi = q^nu T^(3/2) sqrt(m)/(e B)^2/R [stiffness (R/L_T - limit)_+ + residual]
        real(dp) :: q_exponent = 1.5_dp
        real(dp) :: stiffness_i = 1.2_dp, limit_i = 4.0_dp/3, limit_shear = 2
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
        logical :: ohmic = .false.
    end type profile_model_t

    !> Heat of the electrons, of the ions and particle flux through the faces 1:n over
    !! n T_e c_s (rho_s/a)^2, without enthalpy, linear in the gradients -d ln(n, T_i, T_e)/drho
    type :: profile_turbulence_t
        real(dp), allocatable :: value(:, :), slope(:, :, :) !! (flux, face), (flux, gradient, face)
        real(dp), allocatable :: at(:, :) !! gradients of value
        real(dp), allocatable :: unit(:) !! V'/(a^3 B_r^2) [T^-2]
    end type profile_turbulence_t

    !> Trace impurity in coronal equilibrium at the nodes 0:n: density over n_e and mean charge,
    !! held by the solver, which takes the radiation with its slope in T_e. pick: temperatures
    !! [eV] that choose the range of the fitted cooling factor, which jumps between its ranges
    type :: profile_impurity_t
        type(cooling_t) :: atom
        real(dp) :: mass = 0 !! atomic units
        real(dp), allocatable :: fraction(:), charge(:), pick(:)
    end type profile_impurity_t

    !> Allocated with the bounds 0:n. particles [m^-3 s^-1] counts if solve_density, otherwise
    !! density is held
    type :: profile_input_t
        real(dp), allocatable :: heat_e(:), heat_i(:), loss(:), density(:), particles(:)
        real(dp) :: edge_te = 0, edge_ti = 0 !! [eV]
        logical :: solve_density = .false.
        !> Factors (electrons, ions) of the closed collisional laws at the faces 1:n if allocated,
        !! the fluxes of a drift-kinetic solver over those of profile_fluxes
        real(dp), allocatable :: kinetic(:, :)
        !> Particle flow of a drift-kinetic solver over the density at the faces 1:n [m^3/s] if
        !! allocated, instead of the closed laws. Counts if solve_density
        real(dp), allocatable :: drift(:)
        !> Turbulence of milca_profile_turbulence in place of both gradient laws if allocated
        type(profile_turbulence_t), allocatable :: turbulence
        !> Second impurity next to that of the model, not part of model%zeff
        type(profile_impurity_t), allocatable :: impurity
    end type profile_input_t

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
    pure subroutine composition(model, main, ions, pair, zeff, input, nodes)
        !! Densities over n_e of the main and of all ions, sum of n Z^2/(n_e mass), Z_eff.
        !! nodes: with the impurity of input, averaged over them
        type(profile_model_t), intent(in) :: model
        real(dp), intent(out) :: main, ions, pair
        real(dp), intent(out), optional :: zeff
        type(profile_input_t), intent(in), optional :: input
        integer, intent(in), optional :: nodes(:)
        real(dp) :: impurity, trace, charge, light
        ! Mean of 1/mass over the main ions, deuterium and tritium of 2.0141 and 3.0160 u in the fuel
        light = (1 - model%fuel)/model%mass + model%fuel*(1/2.0141_dp + 1/3.0160_dp)/2
        associate (z => model%charge, zi => model%impurity_charge)
            impurity = 0
            if (model%zeff > z) impurity = (model%zeff - z)/(zi*(zi - z))
            main = (1 - zi*impurity)/z
            ions = main + impurity
            pair = main*z**2*light + impurity*zi/2
            if (present(zeff)) zeff = max(model%zeff, z)
            if (.not. present(input)) return
            if (.not. allocated(input%impurity)) return
            associate (heavy => input%impurity)
                trace = sum(heavy%fraction(nodes))/size(nodes)
                charge = sum(heavy%charge(nodes))/size(nodes)
                main = main - charge*trace/z
                ions = ions + trace - charge*trace/z
                pair = pair + trace*charge**2/heavy%mass - charge*trace*z*light
                if (present(zeff)) zeff = zeff + charge*trace*(charge - z)
            end associate
        end associate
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
        real(dp) :: gyro_i, stiff, base, dense, zeff
        h = g%edge/g%n
        area = qe*g%area(j)/h; scale = g%major/(g%slope(j)*h); mass = model%mass*amu
        call composition(model, main, dil, pair, zeff, input, [j - 1, j])
        flux = 0; dflux = 0
        associate (te1 => s(1), ti1 => s(2), n1 => s(3), te2 => s(4), ti2 => s(5), n2 => s(6), &
                a1 => ds(1), b1 => ds(2), c1 => ds(3), a2 => ds(4), b2 => ds(5), c2 => ds(6), &
                m => model)
            gyro = g%q(j)**m%q_exponent*sqrt(mass/qe)/(g%field**2*g%major)
            limit = m%limit_i*(1 + m%limit_shear*max(0.0_dp, g%shear(j))/g%q(j))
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
                    m%pinch, dil, dense, a1, b1, c1, a2, b2, c2, o, o, -2*gyro_i*dk(FIELD), &
                    limit*dk(LIMIT_I), stiff*dk(STIFF_I), base*dk(RESIDUAL), &
                    o, o, o, o, o, o, dflux(1, 1), dflux(2, 1), dflux(3, 1))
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
                        o, o, gyro_e*(dk(STIFF_E) - 2*dk(FIELD)), o, o, o, o, o, o, &
                        dflux(1, 2), dflux(2, 2), dflux(3, 2))
                end associate
            else if (m%stiffness_e > 0 .or. m%residual_e > 0) then
                call flux_electron_gradient(te1, ti1, n1, te2, ti2, n2, area, scale, gyro, &
                    m%limit_e, m%stiffness_e, m%residual_e, m%width, m%diffusion_ratio, m%pinch, &
                    flux(1, 2), flux(2, 2), flux(3, 2))
                call flux_electron_gradient_jvp(te1, ti1, n1, te2, ti2, n2, area, scale, gyro, &
                    m%limit_e, m%stiffness_e, m%residual_e, m%width, m%diffusion_ratio, m%pinch, &
                    a1, b1, c1, a2, b2, c2, o, o, -2*gyro*dk(FIELD), m%limit_e*dk(LIMIT_E), &
                    m%stiffness_e*dk(STIFF_E), m%residual_e*dk(RESIDUAL), o, o, o, &
                    dflux(1, 2), dflux(2, 2), dflux(3, 2))
            end if
            if (max(m%chi_e, m%chi_i, m%diffusivity) > 0) then
                call flux_prescribed(te1, ti1, n1, te2, ti2, n2, area, scale, m%chi_e, m%chi_i, &
                    m%diffusivity, m%pinch, dil, flux(1, 3), flux(2, 3), flux(3, 3))
                call flux_prescribed_jvp(te1, ti1, n1, te2, ti2, n2, area, scale, m%chi_e, &
                    m%chi_i, m%diffusivity, m%pinch, dil, a1, b1, c1, a2, b2, c2, o, o, &
                    m%chi_e*dk(PRESCRIBED), m%chi_i*dk(PRESCRIBED), &
                    m%diffusivity*dk(PRESCRIBED), o, o, dflux(1, 3), dflux(2, 3), dflux(3, 3))
            end if
            call coulomb_electron((n1 + n2)/2, (te1 + te2)/2, lne, (c1 + c2)/2, (a1 + a2)/2, dlne)
            call coulomb_ion(main*(n1 + n2)/2, (ti1 + ti2)/2, m%charge, lni, main*(c1 + c2)/2, &
                (b1 + b2)/2, dlni)
            eps = g%radius(j)/g%major
            coll = collision_rate(mass, m%charge**2*zeff)
            if (m%axisymmetric > 0) then
                star = g%q(j)*g%major*sqrt(mass/qe)/eps**1.5_dp
                step = m%axisymmetric*g%q(j)**2*2*mass/(m%charge**2*qe*g%field**2)/eps**1.5_dp
                call flux_axisymmetric(ti1, n1, ti2, n2, area, coll, star, step, eps, dil, &
                    lni, flux(2, 4))
                call flux_axisymmetric_jvp(ti1, n1, ti2, n2, area, coll, star, step, eps, dil, &
                    lni, b1, c1, b2, c2, o, o, o, step*(dk(AXISYMMETRIC) - 2*dk(FIELD)), o, o, &
                    dlni, dflux(2, 4))
            end if
            if (m%ripple > 0) then
                ! Coefficients: nc_chi_e_1nu, nc_chi_i_1nu, nc_chi_i_sqrtnu of the tables
                colle = sqrt(2.0_dp)*collision_rate(me, zeff)
                ripe = 21.45_dp*m%ripple/(g%field*g%major)**2
                ripi = 36*m%ripple/(m%charge*g%field*g%major)**2
                root = 1.22_dp*m%harmonic**2*eps**1.5_dp/sqrt(g%field*g%major) &
                    *(g%radius(g%n)/m%electric)**1.5_dp
                call flux_ripple(te1, ti1, n1, te2, ti2, n2, area, ripe, ripi, root, colle, &
                    coll, dil, lne, lni, flux(1, 5), flux(2, 5), flux(3, 5))
                call flux_ripple_jvp(te1, ti1, n1, te2, ti2, n2, area, ripe, ripi, root, colle, &
                    coll, dil, lne, lni, a1, b1, c1, a2, b2, c2, o, &
                    ripe*(dk(RIPPLE) - 2*dk(FIELD)), ripi*(dk(RIPPLE) - 2*dk(FIELD)), &
                    root*(dk(RIPPLE) - dk(FIELD)/2), o, o, o, dlne, dlni, &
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
                        a2, b2, dgam, denthalpy, o, dflux(1, 6), dflux(2, 6))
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
                        a(6), coef*(dk(STIFF_I) - 2*dk(FIELD)), o, o, o, o, o, o, o, o, o, o, o, &
                        o, o, o, o, o, df(1), df(2), df(3))
                end associate
            end associate
        end subroutine local_turbulence
    end subroutine face_terms

    pure subroutine node_power(g, model, input, k, s, ds, dk, power, dpower, alpha, dalpha, dark, &
            ddark)
        !! Power densities into (electrons, ions) at node k, alpha: from fusion alone, dark: lost by
        !! radiation
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        integer, intent(in) :: k
        real(dp), intent(in) :: s(3), ds(3), dk(inputs)
        real(dp), intent(out) :: power(2), dpower(2), alpha, dalpha, dark, ddark
        real(dp), parameter :: helium = 4.0015_dp, birth = 3.52e6_dp !! [u], [eV]
        real(dp) :: c(6), dc(6), p(6), dp_(6), main, ions, pair, ratio, lne, lni, dlne, dlni, unused
        real(dp) :: zeff, rate, slope
        call composition(model, main, ions, pair, zeff, input, [k])
        c = 0; dc = 0
        c(1) = model%exchange*3*me/amu*pair*qe*sqrt(2.0_dp)*collision_rate(me, 1.0_dp)
        call bremsstrahlung(s(1), zeff, c(2), dc(2))
        c(2) = model%bremsstrahlung*c(2); dc(2) = model%bremsstrahlung*dc(2)*ds(1)
        c(3) = model%cooling
        c(4) = 0.25_dp*(model%fuel*main)**2*3.52e6_dp*qe*model%alpha_confined
        ! Critical energy over T_e with equal Coulomb logarithms of electrons and ions
        c(5) = helium*amu/me*(0.75_dp*sqrt(pi)*me/amu*pair)**(2.0_dp/3)
        if (model%ohmic) then
            ! Resistivity of Spitzer, with the trapped particles of Redl et al. without collisions
            associate (z => zeff, x => g%trapped(k))
                ! Powers of T and the Coulomb logarithm follow in power_densities
                call bootstrap_conductivity(x, 0.0_dp, z, sqrt(z - 1), ratio)
                c(6) = g%current(k)**2*spitzer_resistivity(1.0_dp, z, 1.0_dp)/ratio
            end associate
        end if
        dc(1) = c(1)*dk(EXCHANGE)
        if (allocated(input%impurity)) then
            associate (heavy => input%impurity)
                call cooling_rate(heavy%atom, s(1), heavy%pick(k), COOLING_CORONAL, rate, slope, &
                    unused)
                c(3) = c(3) + heavy%fraction(k)*rate
                dc(3) = heavy%fraction(k)*slope*ds(1)
            end associate
        end if
        dc(2:3) = dc(2:3) + c(2:3)*dk(RADIATION)
        dc(4) = c(4)*dk(FUSION)
        dc(6) = 2*c(6)*dk(FIELD)
        call coulomb_electron(s(3), s(1), lne, ds(3), ds(1), dlne)
        call coulomb_fast(s(3), s(1), birth, helium, 2*model%charge, model%mass, lni, ds(3), &
            ds(1), 0.0_dp, dlni)
        call power_densities(s(1), s(2), s(3), c(1), c(2), c(3), c(4), c(5), c(6), lne, lni, &
            p(1), p(2), p(3), p(4), p(5), p(6))
        call power_densities_jvp(s(1), s(2), s(3), c(1), c(2), c(3), c(4), c(5), c(6), lne, lni, &
            ds(1), ds(2), ds(3), dc(1), dc(2), dc(3), dc(4), dc(5), dc(6), dlne, dlni, &
            dp_(1), dp_(2), dp_(3), dp_(4), dp_(5), dp_(6))
        dark = input%loss(k) + p(2) + p(3)
        ddark = input%loss(k)*dk(RADIATION) + dp_(2) + dp_(3)
        power = [input%heat_e(k) - p(1) + p(4) + p(6) - dark, input%heat_i(k) + p(1) + p(5)]
        dpower = [input%heat_e(k)*dk(HEAT_E) - dp_(1) + dp_(4) + dp_(6) - ddark, &
            input%heat_i(k)*dk(HEAT_I) + dp_(1) + dp_(5)]
        alpha = p(4) + p(5); dalpha = dp_(4) + dp_(5)
    end subroutine node_power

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
        integer :: j, k, i, p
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
            do i = 1, 3
                ds = 0; ds(i) = s(i)
                call node_power(g, model, input, k, s(:3), ds(:3), dk, power, dpower, alpha, &
                    dalpha, dark, ddark)
                call add(3*k, [-g%volume(k)*dpower, 0.0_dp], 3*k + i)
            end do
            r(1:2, k) = r(1:2, k) - g%volume(k)*power
            if (input%solve_density) then
                r(3, k) = r(3, k) - qe*g%volume(k)*input%particles(k)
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
                    dpower, alpha, dalpha, dark, ddark)
                partial(1:2, k, i) = partial(1:2, k, i) - g%volume(k)*dpower
                if (.not. input%solve_density) partial(3, k, i) = -merge(1, 0, i == DENSITY)
            end do
            if (input%solve_density) partial(3, k, DENSITY) = partial(3, k, DENSITY) &
                - qe*g%volume(k)*input%particles(k)
        end do
    contains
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
        real(dp) :: du(3*g%n), inertia, scale, dt, largest, main, ions, pair, power
        integer :: k, i, info, m, step
        m = 3*g%n
        allocate (state%u(3, 0:g%n), state%pivot(m))
        call composition(model, main, ions, pair)
        state%u(3, :) = log(input%density)
        if (allocated(input%impurity)) then
            ! Arrays allocated by the assignment of an expression count from 1
            associate (heavy => input%impurity)
                if (any([lbound(heavy%fraction), lbound(heavy%charge), lbound(heavy%pick)] /= 0) &
                    .or. any([ubound(heavy%fraction), ubound(heavy%charge), ubound(heavy%pick)] &
                    /= g%n)) return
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
            scale = min(1.0_dp, 0.5_dp/max(largest, tiny(1.0_dp)))
            state%u(:, :g%n - 1) = state%u(:, :g%n - 1) + scale*reshape(du, [3, g%n])
            if (largest < 1.0e-11_dp .and. dt > 1.0e8_dp) exit
            if (largest < 0.5_dp) dt = min(1.0e20_dp, dt*min(100.0_dp, max(1.5_dp, 0.3_dp/largest)))
            if (largest > 1) dt = dt/4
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
        real(dp), intent(out) :: value(observables), change(observables, inputs)
        real(dp) :: s(3), ds(3), dk(inputs), power(2), dpower(2), alpha, dalpha, main, ions, pair
        real(dp) :: dark, ddark, dvalue(observables)
        integer :: i, k
        do i = 1, inputs
            dk = 0; dk(i) = 1
            value = 0; dvalue = 0
            value(1:3) = exp(state%u(:, 0)); dvalue(1:3) = value(1:3)*state%change(:, 0, i)
            do k = 0, g%n
                s = exp(state%u(:, k)); ds = s*state%change(:, k, i)
                call composition(model, main, ions, pair, input=input, nodes=[k])
                call node_power(g, model, input, k, s, ds, dk, power, dpower, alpha, dalpha, dark, &
                    ddark)
                value(4) = value(4) + g%volume(k)*1.5_dp*qe*s(3)*(s(1) + ions*s(2))
                dvalue(4) = dvalue(4) + g%volume(k)*1.5_dp*qe*(ds(3)*(s(1) + ions*s(2)) &
                    + s(3)*(ds(1) + ions*ds(2)))
                value(5) = value(5) + g%volume(k)*alpha*5/model%alpha_confined
                dvalue(5) = dvalue(5) + g%volume(k)*dalpha*5/model%alpha_confined
                value(6) = value(6) + g%volume(k)*(sum(power) + dark)
                dvalue(6) = dvalue(6) + g%volume(k)*(sum(dpower) + ddark)
            end do
            value(7) = value(4)/value(6)
            dvalue(7) = value(7)*(dvalue(4)/value(4) - dvalue(6)/value(6))
            where (value > 0)
                change(:, i) = dvalue/value
            elsewhere
                change(:, i) = 0
            end where
        end do
    end subroutine profile_observables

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
