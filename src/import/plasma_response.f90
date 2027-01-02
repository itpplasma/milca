module milca_plasma_response
    !! Measurable numbers of one plasma as functions of the uncertain parts of its transport
    !! (docs/joint-posterior.md): strengths and thresholds of the turbulence, collisional losses, the edge,
    !! and a factor on the turbulent fluxes that depends on size, pressure and collisionality. The
    !! profiles are those of milca_profile_case.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_coulomb_logarithm, only: coulomb_electron
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_profile_case, only: profile_case_t, profile_case_build
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: profile_input_t, profile_state_t, profile_solve, profile_observables, &
        composition, profile_model_t, observables
    implicit none
    private
    public :: plasma_t, size_law_t, barrier_law_t, plasma_tokamak, plasma_from_case, plasma_response, size_factor, &
        barrier_factor

    !> Changes of the model. Logarithms of factors, except for the exponent of q, the share of the
    !! electrons in the heating and the drop of the density from the axis to rho = 1
    integer, parameter, public :: STRENGTH_I = 1, STRENGTH_E = 2, STRENGTH_RESIDUAL = 3, THRESHOLD_I = 4, &
        THRESHOLD_E = 5, COLLISIONS = 6, RIPPLE = 7, SAFETY = 8, EDGE = 9, SHARE = 10, CHARGE = 11, &
        WIDTH = 12, PEAK = 13, POWER = 14, DENSITY = 15, changes = 15
    !> Logarithms of the stored energy [J], of averages over the volume, values on the axis and at the radius
    !! `at` of the temperatures [eV], of the local numbers at rho = 0.5, and of fusion and heating power [W]
    integer, parameter, public :: ENERGY = 1, MEAN_E = 2, CENTRE_E = 3, MEAN_I = 4, CENTRE_I = 5, LOCAL_E = 6, &
        LOCAL_I = 7, GYRORADIUS = 8, PRESSURE = 9, COLLISIONALITY = 10, FUSION_POWER = 11, HEATING_POWER = 12, &
        EDGE_SHARE = 13, responses = 13

    !> Factor S on the turbulent fluxes at the local numbers of the plasma, all exponents 0 for local transport
    !! with small eddies: (rho_*/rho_0)^size (beta/beta_0)^beta (nu_*/nu_0)^collisions/(1 + (rho_*/rho_c)^3).
    !! The last factor follows global simulations of McMillan et al. 2010, doi:10.1103/PhysRevLett.105.155001
    type :: size_law_t
        real(dp) :: size = 0, beta = 0, collisions = 0
        real(dp) :: critical = 0 !! rho_c, 0: no reduction in small devices
        !> Logarithms of rho_*, beta and nu_* where the powers are 1
        real(dp) :: reference(3) = [-5.5_dp, -4.5_dp, -2.0_dp]
    end type size_law_t

    !> Factor on the pressure at the top of the edge barrier of a tokamak: (q/3)^(-safety) (n/n_G/0.5)^density
    !! beta_p^beta with the cylindrical q, the Greenwald density n_G and the poloidal beta of the whole plasma. A
    !! plasma with more energy is shifted outwards, which stabilises its edge. All 0: pressure of plasma_tokamak
    type :: barrier_law_t
        real(dp) :: safety = 0, density = 0, beta = 0
    end type barrier_law_t

    type :: plasma_t
        type(profile_case_t) :: case
        type(vmec_flux_t), allocatable :: eq
        type(profile_geometry_t) :: geometry !! of an equilibrium
        type(profile_input_t) :: input !! on it
        real(dp) :: at = 0.5_dp !! rho of LOCAL_E and LOCAL_I
        !> Tokamak from global numbers (plasma_tokamak): line average of the density [m^-3] and pressure at
        !! the top of the barrier [Pa], 0 otherwise
        real(dp) :: line_density = 0, barrier = 0
        !> Logarithms of q/3, of the density over half of the Greenwald density and of the energy [J] with beta_p = 1
        real(dp) :: safety = 0, filling = 0, unit_energy = 0
        real(dp) :: drop = 0.4_dp, share = 0.5_dp, heating = 0
    end type plasma_t

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi, qe = 1.602176634e-19_dp, amu = 1.66053907e-27_dp

contains

    pure function plasma_tokamak(current, field, density, heating, major, elongation, aspect, mass, cells) result(self)
        !! A tokamak with an edge barrier from its plasma current [A], field [T], line average of the density
        !! [m^-3], heating [W], major radius [m], elongation, inverse aspect ratio and mass of the ions [u]. What these
        !! numbers leave open has the centres of its usual range: half of the heat for the electrons, Z_eff = 2,
        !! heating within 0.3 of the radius, density 1 - 0.4 rho^2
        real(dp), intent(in) :: current, field, density, heating, major, elongation, aspect, mass
        integer, intent(in) :: cells
        type(plasma_t) :: self
        real(dp) :: a, bp, q
        a = aspect*major
        associate (c => self%case)
            c%major = major; c%minor = a; c%elongation = elongation; c%field = field; c%edge = 0.9_dp; c%cells = cells
            q = pi*a**2*field*(1 + elongation**2)/(mu0*major*current)
            c%iota(:2) = [1.0_dp, 1/q - 1]
            c%width_e = 0.3_dp; c%width_i = 0.3_dp
            c%model%mass = mass; c%model%zeff = 2; c%model%impurity_charge = 6
        end associate
        self%line_density = density; self%heating = heating
        ! Pressure of an edge barrier with the width 0.076 beta_p^0.5 of EPED and beta_N = 8.12 width^(3/4), the
        ! mean of the heights that MILCA calculates for ITER, JET, Alcator C-Mod and two DIII-D plasmas
        bp = mu0*current/(2*pi*a*sqrt((1 + elongation**2)/2))
        self%safety = log(q/3); self%filling = log(density/(0.5e14_dp*current/(pi*a**2)))
        self%unit_energy = log(1.5_dp*2*pi**2*major*a**2*elongation*bp**2/(2*mu0))
        self%barrier = (8.12_dp*0.076_dp**0.75_dp*current*1e-6_dp*field/(100*a)*bp**(-0.75_dp))**1.6_dp/(2*mu0)
    end function plasma_tokamak

    subroutine plasma_from_case(case, self, message)
        !! Any plasma of `profile_case_read`, with the closed laws of transport
        type(profile_case_t), intent(in) :: case
        type(plasma_t), intent(out) :: self
        character(:), allocatable, intent(out) :: message
        character(1024) :: reason
        integer :: st
        self%case = case
        if (case%kinetic_radii > 0 .or. case%mode_radii > 0 .or. case%tungsten > 0) then
            message = 'responses need the closed laws of transport'
            return
        end if
        if (case%equilibrium == '') then
            call profile_case_build(case, case%cells, self%geometry, self%input, message)
            return
        end if
        allocate (self%eq); reason = ''
        call vmec_flux_read(trim(case%equilibrium), 1.0_dp, self%eq, st, reason)
        if (st /= 0) then
            message = trim(case%equilibrium)//': '//trim(reason)
            return
        end if
        call profile_case_build(case, case%cells, self%geometry, self%input, message, self%eq, self%eq%state%nfp, self%eq%b0)
    end subroutine plasma_from_case

    subroutine plasma_response(self, change, law, value, good, level, full, top, height, first)
        !! value: the numbers of the steady plasma under `change`. The factor of `law` is that of the plasma that it
        !! produces, and so is the pressure of its barrier under `top`. level, height: ln of these factors. full: derivatives of ln T_e, ln T_i and ln n are in it
        type(plasma_t), intent(in) :: self
        real(dp), intent(in) :: change(changes)
        type(size_law_t), intent(in) :: law
        real(dp), intent(out) :: value(responses)
        logical, intent(out) :: good
        real(dp), intent(out), optional :: level
        type(profile_state_t), intent(out), optional :: full
        type(barrier_law_t), intent(in), optional :: top
        real(dp), intent(out), optional :: height
        real(dp), intent(in), optional :: first !! level to begin with: a burning plasma can have a cold state beside the hot one
        integer, parameter :: most = 60
        real(dp), parameter :: settled = 1e-9_dp
        type(profile_geometry_t) :: g
        type(profile_input_t) :: input
        type(profile_model_t) :: model
        type(profile_state_t) :: state
        real(dp), allocatable :: start(:, :)
        real(dp) :: outside, guess, x, e, f, e_old, f_old, next, now(changes)
        integer :: k
        value = 0; good = .false.; x = 0; if (present(first)) x = first
        e = 0; e_old = 0; f_old = 0; f = 0
        if (present(level)) level = 0
        if (present(height)) height = 0
        do k = 1, most
            now = change; now(EDGE) = change(EDGE) + e
            call prepare(self, now, g, input, model, outside, good)
            if (.not. good) return
            guess = self%case%centre
            if (self%barrier > 0) guess = 3*input%edge_te
            call balance(x, good)
            if (.not. good) return
            if (.not. present(top) .or. .not. self%barrier > 0) exit
            f = barrier_factor(top, self, value(ENERGY), change(DENSITY)) - e
            if (abs(f) < settled) exit
            next = e + f
            if (k > 1 .and. abs(f - f_old) > 0) next = e - f*(e - e_old)/(f - f_old)
            next = min(e + 1, max(e - 1, next))
            e_old = e; f_old = f; e = next
        end do
        good = abs(f) < settled
        if (present(level)) level = x
        if (present(height)) height = e
        if (present(full)) full = state
    contains
        subroutine balance(x, good)
            !! Zero of f = ln S - x from a first x. A larger factor cools the plasma and raises S in a small device,
            !! which slows a plain iteration down. A root between two signs is kept
            real(dp), intent(inout) :: x
            logical, intent(out) :: good
            real(dp) :: low, high, f, x_old, f_old, next
            integer :: k
            low = -huge(low); high = huge(high); x_old = 0; f_old = 0
            do k = 1, most
                call solve(x, good)
                if (.not. good) return
                f = size_factor(law, value(GYRORADIUS:COLLISIONALITY)) - x
                if (abs(f) < settled) return
                if (f > 0) then
                    low = x
                else
                    high = x
                end if
                next = x + f
                if (k > 1 .and. abs(f - f_old) > 0) next = x - f*(x - x_old)/(f - f_old)
                if (.not. (next > low .and. next < high)) then
                    next = x + f
                    if (low > -huge(low) .and. high < huge(high)) next = (low + high)/2
                end if
                next = min(x + 2, max(x - 2, next))
                x_old = x; f_old = f; x = next
            end do
            good = .false.
        end subroutine balance

        subroutine solve(x, fine)
            !! Plasma with exp(x) times the turbulence
            real(dp), intent(in) :: x
            logical, intent(out) :: fine
            type(profile_model_t) :: now
            now = model
            now%stiffness_i = model%stiffness_i*exp(x); now%line_stiffness = model%line_stiffness*exp(x)
            now%stiffness_e = model%stiffness_e*exp(x); now%line_electron = model%line_electron*exp(x)
            now%residual_i = model%residual_i*exp(x); now%residual_e = model%residual_e*exp(x)
            if (allocated(start)) then
                call profile_solve(g, now, input, guess, state, start)
                fine = state%status == 0
            else
                fine = .false.
            end if
            if (.not. fine) call profile_solve(g, now, input, guess, state)
            fine = state%status == 0
            if (.not. fine) return
            start = state%u
            call numbers(self, g, now, input, state, outside, value, fine)
        end subroutine solve
    end subroutine plasma_response

    pure real(dp) function size_factor(law, local) result(s)
        !! ln S at the logarithms of rho_*, beta and nu_*
        type(size_law_t), intent(in) :: law
        real(dp), intent(in) :: local(3)
        s = dot_product([law%size, law%beta, law%collisions], local - law%reference)
        if (law%critical > 0) s = s - log(1 + (exp(local(1))/law%critical)**3)
    end function size_factor

    pure real(dp) function barrier_factor(law, plasma, energy, denser) result(e)
        !! ln of the factor on the pressure of the barrier. energy: ln of the stored energy [J], denser: ln of the factor on
        !! the density
        type(barrier_law_t), intent(in) :: law
        type(plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: energy, denser
        e = -law%safety*plasma%safety + law%density*(plasma%filling + denser) + law%beta*(energy - plasma%unit_energy)
    end function barrier_factor

    subroutine prepare(self, change, g, input, model, outside, good)
        !! Geometry, sources and coefficients under `change`. outside: energy between the barrier and rho = 1
        type(plasma_t), intent(in) :: self
        real(dp), intent(in) :: change(changes)
        type(profile_geometry_t), intent(out) :: g
        type(profile_input_t), intent(out) :: input
        type(profile_model_t), intent(out) :: model
        real(dp), intent(out) :: outside
        logical, intent(out) :: good
        type(profile_case_t) :: case
        character(:), allocatable :: message
        real(dp) :: p, n0, n1, pressure, main, ions, pair, e
        model = self%case%model
        model%stiffness_i = model%stiffness_i*exp(change(STRENGTH_I))
        model%line_stiffness = model%line_stiffness*exp(change(STRENGTH_I))
        model%stiffness_e = model%stiffness_e*exp(change(STRENGTH_E))
        model%line_electron = model%line_electron*exp(change(STRENGTH_E))
        model%residual_i = model%residual_i*exp(change(STRENGTH_RESIDUAL))
        model%residual_e = model%residual_e*exp(change(STRENGTH_RESIDUAL))
        model%limit_i = model%limit_i*exp(change(THRESHOLD_I)); model%line_limit = model%line_limit*exp(change(THRESHOLD_I))
        model%limit_e = model%limit_e*exp(change(THRESHOLD_E))
        model%axisymmetric = model%axisymmetric*exp(change(COLLISIONS)); model%ripple = model%ripple*exp(change(RIPPLE))
        model%q_exponent = model%q_exponent + change(SAFETY)
        ! Z_eff - 1 is the amount of the impurity
        model%zeff = 1 + (model%zeff - 1)*exp(change(CHARGE))
        outside = 0; good = .true.
        if (.not. self%barrier > 0) then
            g = self%geometry; input = self%input
            input%heat_e = input%heat_e*exp(change(POWER)); input%heat_i = input%heat_i*exp(change(POWER))
            input%loss = input%loss*exp(change(POWER)); input%density = input%density*exp(change(DENSITY))
            input%edge_te = input%edge_te*exp(change(EDGE)); input%edge_ti = input%edge_ti*exp(change(EDGE))
            return
        end if
        case = self%case; e = case%edge
        p = self%drop + change(PEAK)
        n0 = self%line_density*exp(change(DENSITY))/(1 - p/3); n1 = n0*(1 - p*e**2)
        case%density(:2) = [n0, -n0*p]
        associate (s => min(0.98_dp, max(0.02_dp, self%share + change(SHARE))), total => self%heating*exp(change(POWER)))
            case%power_e = s*total; case%power_i = (1 - s)*total
        end associate
        case%width_e = case%width_e*exp(change(WIDTH)); case%width_i = case%width_i*exp(change(WIDTH))
        case%model = model
        call composition(model, main, ions, pair)
        pressure = self%barrier*exp(change(EDGE))
        case%edge_te = pressure/(n1*(1 + ions)*qe); case%edge_ti = case%edge_te
        ! Outside of the barrier the pressure falls linearly in rho to zero: mean over the volume
        ! integral_e^1 (1 - r)/(1 - e) 2 r dr = (1 - e)(1 + 2 e)/3
        outside = 1.5_dp*pressure*2*pi**2*case%major*case%minor**2*case%elongation*(1 - e)*(1 + 2*e)/3
        call profile_case_build(case, case%cells, g, input, message)
        good = message == ''
    end subroutine prepare

    subroutine numbers(self, g, model, input, state, outside, value, good)
        type(plasma_t), intent(in) :: self
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        real(dp), intent(in) :: outside
        real(dp), intent(out) :: value(responses)
        logical, intent(out) :: good
        real(dp) :: global(observables), volume, skin, te, ti, n, main, ions, pair, a, eps, q, &
            mean(2), lambda
        integer :: j
        call profile_observables(g, model, input, state, global)
        call composition(model, main, ions, pair, input=input, nodes=[g%n])
        volume = sum(g%volume); mean = matmul(exp(state%u(:2, :)), g%volume); skin = 0
        if (self%barrier > 0) then
            ! Linear fall to zero, as of the pressure
            skin = volume*(1 - g%edge**2)/g%edge**2
            mean = mean + exp(state%u(:2, g%n))*volume*(1 - g%edge)*(1 + 2*g%edge)/(3*g%edge**2)
        end if
        mean = mean/(volume + skin)
        value(ENERGY) = log(global(4) + outside)
        value([MEAN_E, MEAN_I]) = log(mean); value([CENTRE_E, CENTRE_I]) = log(global(:2))
        value(LOCAL_E) = at_radius(1, self%at); value(LOCAL_I) = at_radius(2, self%at)
        te = exp(at_radius(1, 0.5_dp)); ti = exp(at_radius(2, 0.5_dp)); n = exp(at_radius(3, 0.5_dp))
        j = min(g%n, max(1, nint(0.5_dp/g%edge*g%n + 0.5_dp)))
        q = g%q(j); a = g%radius(g%n)/(g%edge*(g%n - 0.5_dp)/g%n); eps = g%radius(j)/g%major
        ! Gyroradius at the speed of sound over the minor radius
        value(GYRORADIUS) = log(sqrt(model%mass*amu*te/qe)/(g%field*a))
        value(PRESSURE) = log(2*mu0*n*qe*(te + ions*ti)/g%field**2)
        ! Collision rate of the electrons over that of their bounces, Sauter et al. 1999
        call coulomb_electron(n, te, lambda)
        value(COLLISIONALITY) = log(6.921e-18_dp*q*g%major*n*model%zeff*lambda/(te**2*eps**1.5_dp))
        value(FUSION_POWER) = log(max(global(5), tiny(1.0_dp))); value(HEATING_POWER) = log(global(6))
        ! The energy that the temperatures at the top of the barrier hold
        value(EDGE_SHARE) = log((outside + 1.5_dp*qe*(exp(state%u(1, g%n)) + ions*exp(state%u(2, g%n))) &
            *sum(exp(state%u(3, :))*g%volume))/(global(4) + outside))
        good = all(ieee_is_finite(value))
    contains
        pure real(dp) function at_radius(k, rho) result(u)
            integer, intent(in) :: k
            real(dp), intent(in) :: rho
            real(dp) :: x
            integer :: i
            x = min(rho/g%edge, 1.0_dp)*g%n; i = min(g%n - 1, int(x))
            u = state%u(k, i) + (x - i)*(state%u(k, i + 1) - state%u(k, i))
        end function at_radius
    end subroutine numbers
end module milca_plasma_response
