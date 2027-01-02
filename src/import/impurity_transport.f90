module milca_impurity_transport
    !! Radial transport of a trace impurity on nested surfaces (docs/impurity-transport.md):
    !! neoclassical coefficients of milca_dk_moment with a radial electric field, added to a
    !! turbulent diffusivity and speed given at the faces, density without source and confinement.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coulomb_logarithm, only: coulomb_ion
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_electric
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_make_grid, COLLOP_OK, &
        COLLOP_FULL
    use milca_dk_moment, only: moment_table_t, moment_table, moment_collisions_t, &
        moment_collisions, moment_transport_scaled, moment_classical, MOMENT_OK
    use milca_dk_surface, only: surface_transport, surface_fluxes, SURFACE_OK
    use milca_edge_cooling_rate, only: cooling_t, cooling_charge, COOLING_CORONAL
    use milca_profile_geometry, only: profile_geometry_t, interpolate
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        composition
    use milca_profile_turbulence, only: turbulent_line_t, turbulent_species, &
        turbulent_quench, turbulent_surface
    use milca_gk_line, only: gk_species_t
    use milca_gk_turbulent_flux, only: gk_turbulent_flux
    implicit none
    private
    public :: impurity_surface_t, impurity_surface, impurity_circle, impurity_pair
    public :: impurity_coefficients, impurity_flow_t, impurity_flow, impurity_density
    public :: impurity_confinement, impurity_profile, impurity_turbulence
    integer, parameter, public :: IMPURITY_OK = 0, IMPURITY_BAD_INPUT = 1, &
        IMPURITY_SINGULAR = 2, IMPURITY_OUTSIDE = 3
    real(dp), parameter :: pi = acos(-1.0_dp), elementary = 1.602176634e-19_dp, &
        dalton = 1.66053906892e-27_dp

    !> One surface: arguments of surface_transport, d psi_t/d rho [T m^2 per radian], classical
    !! factor of moment_transport. With one angle the responses are tabulated, with two the
    !! monoenergetic form misses the flux of tungsten by up to a factor of two, and
    !! surface_transport takes its place.
    type :: impurity_surface_t
        type(moment_table_t) :: table
        real(dp), allocatable :: b(:, :)
        integer :: nper = 1, n_leg = 0
        real(dp) :: q = 0, i_over_g = 0, kappa = 0, psi_r = 0, geometric = 0
    end type impurity_surface_t

    !> Flow through the faces 1:n [1/s] = -conductance dn/drho + convection n
    type :: impurity_flow_t
        real(dp), allocatable :: conductance(:), convection(:)
    end type impurity_flow_t

    interface
        subroutine dgtsv(n, nrhs, dl, d, du, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, ldb
            real(dp), intent(inout) :: dl(*), d(*), du(*), b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgtsv
    end interface
contains
    subroutine impurity_surface(b, nper, q, i_over_g, kappa, psi_r, geometric, n_leg, self, status)
        !! b, nper, q, i_over_g, kappa and n_leg as in surface_transport
        real(dp), intent(in) :: b(:, :), q, i_over_g, kappa, psi_r, geometric
        integer, intent(in) :: nper, n_leg
        type(impurity_surface_t), intent(out) :: self
        integer, intent(out) :: status
        integer, parameter :: per_nu = 6 !! points per decade
        real(dp) :: none(0)
        integer :: k
        self%psi_r = psi_r; self%geometric = geometric
        self%b = b; self%nper = nper; self%n_leg = n_leg
        self%q = q; self%i_over_g = i_over_g; self%kappa = kappa
        status = IMPURITY_OK
        if (size(b, 2) > 1) return
        ! A field with one angle turns with the plasma
        call moment_table(b, nper, q, i_over_g, kappa, n_leg, [(abs(kappa)*10**(-7 &
            + k/real(per_nu, dp)), k=0, 14*per_nu)], none, self%table, status)
        status = merge(IMPURITY_OK, IMPURITY_SINGULAR, status == MOMENT_OK)
    end subroutine impurity_surface

    subroutine impurity_circle(g, face, inverse_aspect, self, status)
        !! Tokamak without an equilibrium: |B| = B0/(1 + inverse_aspect cos theta) at one face
        type(profile_geometry_t), intent(in) :: g
        integer, intent(in) :: face
        real(dp), intent(in) :: inverse_aspect
        type(impurity_surface_t), intent(out) :: self
        integer, intent(out) :: status
        integer, parameter :: points = 41, degrees = 60
        real(dp) :: b(points, 1), psi_r, gradient
        integer :: k
        b(:, 1) = [(1/(1 + inverse_aspect*cos(2*pi*(k - 1)/points)), k=1, points)]
        psi_r = g%field*g%radius(face)*g%slope(face)
        ! <|grad rho|^2> from V' <|grad rho|^2> with V' = 4 pi^2 R r r'
        gradient = g%area(face)/surface_slope(g, face)
        call impurity_surface(b, 1, g%q(face), 0.0_dp, 1/(g%q(face)*g%major), psi_r, &
            psi_r**2*gradient/(g%field*g%major*g%q(face))**2, degrees, self, status)
    end subroutine impurity_circle

    pure real(dp) function surface_slope(g, face)
        !! V' [m^3]
        type(profile_geometry_t), intent(in) :: g
        integer, intent(in) :: face
        surface_slope = 4*pi**2*g%major*g%radius(face)*g%slope(face)
    end function surface_slope

    subroutine impurity_pair(mass, impurity_mass, pair, status)
        !! Collisions of the main ion with the impurity, masses in u
        real(dp), intent(in) :: mass, impurity_mass
        type(moment_collisions_t), intent(out) :: pair
        integer, intent(out) :: status
        type(collop_grid_t) :: grid
        ! Refined towards zero for the drag of the slow impurity
        call collop_make_grid(5.0_dp, 5, 5, grid, status, &
            [0.0_dp, 0.2_dp, 0.7_dp, 1.6_dp, 3.0_dp, 5.0_dp])
        if (status == COLLOP_OK) call moment_collisions([mass, impurity_mass]*dalton, grid, pair, &
            status)
        status = merge(IMPURITY_OK, IMPURITY_BAD_INPUT, status == MOMENT_OK)
    end subroutine impurity_pair

    subroutine impurity_coefficients(surface, pair, charge, density, temperature, dln_n, dln_t, &
            dphi, impurity_charge, impurity, diffusion, speed, status, logarithm)
        !! <Gamma . grad rho>/n = -diffusion d ln n/d rho + speed [1/s] of an impurity with the
        !! density impurity [m^-3] and the temperature [eV] of the main ions. density, dln_n and
        !! dln_t: main ions, derivatives in rho. dphi: d Phi/d rho [V]. logarithm: Coulomb logarithm
        !! of all pairs, from the plasma if absent or 0.
        type(impurity_surface_t), intent(in) :: surface
        type(moment_collisions_t), intent(in) :: pair
        real(dp), intent(in) :: charge, density, temperature, dln_n, dln_t, dphi, &
            impurity_charge, impurity
        real(dp), intent(out) :: diffusion, speed
        integer, intent(out) :: status
        real(dp), intent(in), optional :: logarithm
        type(collop_species_t) :: species(2)
        real(dp) :: d(2, 2, 3, 3), lnlambda(2, 2), rate, phi_prime, light
        real(dp) :: gamma(2), energy(2), flow(2)
        integer :: st, steps
        diffusion = 0; speed = 0
        species = [collop_species_t(pair%mass(1), charge, density, temperature*elementary), &
            collop_species_t(pair%mass(2), impurity_charge, impurity, temperature*elementary)]
        ! ln(Z Z' sqrt(sum of n Z^2)) replaces ln(Z^3 sqrt(n)) of like ions
        call coulomb_ion(density, temperature, 1.0_dp, light)
        associate (z => species%z, screen => log(sum(species%n*species%z**2)/density)/2)
            lnlambda = light - screen - log(spread(z, 1, 2)*spread(z, 2, 2))
        end associate
        lnlambda = max(lnlambda, 1.0_dp)
        if (present(logarithm)) then
            if (logarithm > 0) lnlambda = logarithm
        end if
        call dk_ambipolar_electric(-dphi, surface%psi_r, surface%q, surface%i_over_g, &
            phi_prime, rate)
        if (size(surface%b, 2) == 1) then
            call moment_transport_scaled(surface%table, pair, species, lnlambda, d, st, &
                electric_rate=rate, geometric=surface%geometric)
            status = merge(IMPURITY_OK, IMPURITY_OUTSIDE, st == MOMENT_OK)
        else
            call surface_transport(surface%b, surface%nper, surface%q, surface%i_over_g, &
                surface%kappa, species, lnlambda, pair%grid, COLLOP_FULL, surface%n_leg, d, steps, &
                st, electric_rate=rate, drives=[.true., .true., .false.])
            if (st == SURFACE_OK) call moment_classical(surface%q, surface%kappa, pair, species, &
                lnlambda, surface%geometric, d, st)
            status = merge(IMPURITY_OK, IMPURITY_SINGULAR, st == MOMENT_OK)
        end if
        if (status /= IMPURITY_OK) return
        status = IMPURITY_BAD_INPUT
        call surface_fluxes(d, surface%q, surface%i_over_g, species, &
            [0.0_dp, 1.0_dp]/surface%psi_r, [0.0_dp, 0.0_dp], 0.0_dp, 0.0_dp, gamma, &
            energy, flow, st)
        if (st /= SURFACE_OK) return
        diffusion = -gamma(2)/impurity/surface%psi_r
        call surface_fluxes(d, surface%q, surface%i_over_g, species, &
            [dln_n, 0.0_dp]/surface%psi_r, [dln_t, dln_t]/surface%psi_r, phi_prime, 0.0_dp, gamma, &
            energy, flow, st)
        if (st /= SURFACE_OK) return
        speed = gamma(2)/impurity/surface%psi_r
        status = IMPURITY_OK
    end subroutine impurity_coefficients

    pure function impurity_flow(g, diffusion, speed, turbulent_diffusion, turbulent_speed) &
            result(flow)
        !! diffusion, speed [1/s] of impurity_coefficients and turbulent_diffusion [m^2/s],
        !! turbulent_speed [m/s] along the local minor radius, all at the faces 1:n
        type(profile_geometry_t), intent(in) :: g
        real(dp), intent(in) :: diffusion(:), speed(:), turbulent_diffusion(:), turbulent_speed(:)
        type(impurity_flow_t) :: flow
        integer :: j
        flow%conductance = [(surface_slope(g, j)*diffusion(j) + g%area(j)*turbulent_diffusion(j), &
            j=1, g%n)]
        flow%convection = [(surface_slope(g, j)*speed(j) + g%area(j)*g%slope(j) &
            *turbulent_speed(j), j=1, g%n)]
    end function impurity_flow

    pure function impurity_density(g, flow) result(density)
        !! Without source at the nodes 0:n, 1 at the outermost
        type(profile_geometry_t), intent(in) :: g
        type(impurity_flow_t), intent(in) :: flow
        real(dp) :: density(0:g%n)
        integer :: j
        density(g%n) = 1
        do j = g%n, 1, -1
            density(j - 1) = density(j)*exp(-g%edge/g%n*flow%convection(j)/flow%conductance(j))
        end do
    end function impurity_density

    subroutine impurity_profile(g, model, input, u, surfaces, face, pair, atom, dphi, &
            turbulent_diffusion, turbulent_speed, edge, density, gradient, status)
        !! Steady density [m^-3] without source of an impurity in coronal equilibrium, edge at the
        !! outermost node. u: ln T_e, ln T_i, ln n_e at the nodes, dphi: d Phi/d rho [V] at the
        !! faces face of the surfaces, turbulent coefficients at all faces as in impurity_flow.
        !! gradient: d ln n/d rho without flux and without turbulence at the faces face. Without
        !! faces the turbulent coefficients are all. The main ions are those that the impurity and
        !! the fast ions of input leave.
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        integer, intent(in) :: face(:)
        type(impurity_surface_t), intent(in) :: surfaces(:)
        type(moment_collisions_t), intent(in) :: pair
        type(cooling_t), intent(in) :: atom
        real(dp), intent(in) :: u(:, 0:), dphi(:), turbulent_diffusion(:), turbulent_speed(:), edge
        real(dp), intent(out) :: density(0:), gradient(:)
        integer, intent(out) :: status
        real(dp) :: diffusion(size(face)), speed, mean(3), slope(3), main(0:1), ions, unused, z, h, &
            x(g%n), rho(size(face)), d(g%n), v(g%n)
        integer :: i, j, k
        h = g%edge/g%n; rho = (face - 0.5_dp)*h; x = [((j - 0.5_dp)*h, j=1, g%n)]
        do k = 1, size(face)
            j = face(k)
            mean = exp((u(:, j - 1) + u(:, j))/2); slope = (u(:, j) - u(:, j - 1))/h
            do i = 0, 1
                call composition(model, main(i), ions, unused, input=input, nodes=[j - 1 + i])
            end do
            call cooling_charge(atom, mean(1), COOLING_CORONAL, z, unused)
            call impurity_coefficients(surfaces(k), pair, model%charge, sqrt(main(0)*main(1))*mean(3), &
                mean(2), slope(3) + log(main(1)/main(0))/h, slope(2), dphi(k), z, edge, diffusion(k), speed, status)
            if (status /= IMPURITY_OK) return
            gradient(k) = speed/diffusion(k)
        end do
        ! The gradient vanishes on the axis like rho, the diffusivity spans decades
        d = 0; v = 0; status = IMPURITY_OK
        do j = 1, merge(g%n, 0, size(face) > 0)
            d(j) = exp(interpolate(rho, log(diffusion), x(j)))
            v(j) = d(j)*x(j)*interpolate(rho, gradient/rho, x(j))
        end do
        density = edge*impurity_density(g, impurity_flow(g, d, v, turbulent_diffusion, &
            turbulent_speed))
    end subroutine impurity_profile

    subroutine impurity_turbulence(line, g, model, input, state, face, charge, mass, diffusion, &
            speed, status)
        !! turbulent_diffusion [m^2/s] and turbulent_speed [m/s] of impurity_flow at a face for a
        !! trace of the given charge and mass [u] at the temperature of the ions. Modes that line
        !! holds of a near state are followed. The speed holds convection and thermodiffusion
        type(turbulent_line_t), intent(inout) :: line
        type(profile_geometry_t), intent(in) :: g
        type(profile_model_t), intent(in) :: model
        type(profile_input_t), intent(in) :: input
        type(profile_state_t), intent(in) :: state
        integer, intent(in) :: face
        real(dp), intent(in) :: charge, mass
        real(dp), intent(out) :: diffusion, speed
        integer, intent(out) :: status
        real(dp), parameter :: trace = 1.0e-10_dp !! density over n_e
        type(gk_species_t) :: s(5)
        real(dp) :: x(3), flux(2, 3, 5), scale, beta
        integer :: count
        x = (state%u([3, 2, 1], face - 1) - state%u([3, 2, 1], face))*g%n/g%edge
        call turbulent_species(line, g, model, input, state, face, x, s(:4), count)
        count = count + 1
        s(count) = gk_species_t(charge, trace, s(1)%temperature, mass/model%mass, 0.0_dp, x(2), &
            sheared=s(1)%sheared)
        call turbulent_surface(line, g, model, input, state, face, x, beta)
        call gk_turbulent_flux(line%line, line%dl, line%turns, s(:count), flux(:, :, :count), &
            status, line%tracks, beta=beta, stellarator=line%stellarator)
        status = merge(IMPURITY_OK, IMPURITY_SINGULAR, status == 0)
        ! V' c_s (rho_s/a)^2/a [m^3/s] as in milca_profile_transport
        scale = line%unit*g%radius(face)*sqrt(model%mass*dalton/elementary)*model%line_stiffness &
            *((exp(state%u(1, face - 1)) + exp(state%u(1, face)))/2)**1.5_dp &
            *turbulent_quench(line, model, state, face)
        diffusion = scale*flux(1, 2, count)/trace/g%area(face)
        speed = scale*(flux(1, 1, count) + flux(1, 3, count)*x(2))/trace &
            /(g%area(face)*g%slope(face))
    end subroutine impurity_turbulence

    subroutine impurity_confinement(g, flow, time, status)
        !! Time [s] of the slowest decay with zero density at the outermost node
        type(profile_geometry_t), intent(in) :: g
        type(impurity_flow_t), intent(in) :: flow
        real(dp), intent(out) :: time
        integer, intent(out) :: status
        integer, parameter :: iterations = 200
        real(dp), parameter :: tolerance = 1.0e-10_dp
        real(dp) :: out(g%n), in(g%n), x(g%n), y(g%n, 1), low(g%n), main(g%n), up(g%n), peclet, last
        integer :: j, k, info
        ! Flow = out n_(j-1) - in n_j, exact for constant coefficients between the nodes, so that
        ! no density turns negative and the steady state is that of impurity_density
        do j = 1, g%n
            peclet = g%edge/g%n*flow%convection(j)/flow%conductance(j)
            in(j) = flow%conductance(j)*g%n/g%edge*bernoulli(peclet)
            out(j) = in(j)*exp(peclet)
        end do
        x = 1; time = 0
        status = IMPURITY_SINGULAR
        do k = 1, iterations
            main = out; main(2:) = main(2:) + in(:g%n - 1)
            low(:g%n - 1) = -out(:g%n - 1); up(:g%n - 1) = -in(:g%n - 1)
            y(:, 1) = x*g%volume(0:g%n - 1)
            call dgtsv(g%n, 1, low, main, up, y, g%n, info)
            if (info /= 0) return
            last = time
            time = sum(y(:, 1)*g%volume(0:g%n - 1))/sum(x*g%volume(0:g%n - 1))
            x = y(:, 1)/maxval(y(:, 1))
            if (abs(time - last) <= tolerance*time) then
                status = IMPURITY_OK
                return
            end if
        end do
    end subroutine impurity_confinement

    pure real(dp) function bernoulli(x)
        !! x/(exp(x) - 1)
        real(dp), intent(in) :: x
        if (abs(x) < 1.0e-4_dp) then
            bernoulli = 1 - x/2 + x**2/12
        else
            bernoulli = x/(exp(x) - 1)
        end if
    end function bernoulli
end module milca_impurity_transport
