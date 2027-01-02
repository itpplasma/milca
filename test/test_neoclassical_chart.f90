module boozer_field
    !! Surface with |B|(theta - turns phi), iota, G and I in Boozer angles of either handedness.
    !! The basis vectors have the dot products of these angles and belong to no torus.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    type, extends(flux_equilibrium_t) :: boozer_field_t
        real(dp) :: iota = 0, g = 0, i = 0, side = 1, ripple = 0
        integer :: turns = 0
    contains
        procedure :: evaluate
    end type boozer_field_t
contains
    subroutine evaluate(self, rho, theta, zeta, point)
        class(boozer_field_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: b, t
        t = self%side*theta - self%turns*zeta
        b = 1 + 0.1_dp*cos(t) + 0.03_dp*sin(2*t) + self%ripple*cos(self%side*theta)
        ! B along the third axis, e_phi + iota e_theta along B, sqrt(g) = psi' (G + iota I)/B^2
        point%xu(:, 2) = self%side*[1.0_dp, 0.0_dp, self%i/b]
        point%xu(:, 3) = [-self%iota, 0.0_dp, self%g/b]
        point%xu(:, 1) = [0.0_dp, -rho/b, 0.0_dp]
        point%psi1 = self%side*rho; point%iota = self%side*self%iota
    end subroutine evaluate
end module boozer_field

program test_neoclassical_chart
    ! With |B|(theta - N phi) the drift-kinetic equation is that of a tokamak with the transform
    ! iota - N and the component G + N I (docs/bootstrap-current.md). Both give the same <j . B>,
    ! also in angles of the other handedness and nearly so in an electric field.
    ! At moderate collisionality it agrees with the formula fitted to other drift-kinetic solutions.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use boozer_field, only: boozer_field_t
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, bootstrap_parallel
    use milca_neoclassical_chart, only: neoclassical_surfaces, neoclassical_options_t, &
        neoclassical_surface_t, neoclassical_geometry, NEOCLASSICAL_OK, NEOCLASSICAL_BAD_INPUT
    use milca_coulomb_logarithm, only: coulomb_ions
    use milca_dk_ambipolar, only: ambipolar_surface_t
    use milca_profile_geometry, only: profile_geometry_t, geometry_chart
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_fluxes, terms
    use milca_profile_kinetic, only: profile_solve_kinetic, kinetic_faces, KINETIC_OK
    implicit none
    integer, parameter :: n = 4
    type(boozer_field_t) :: tokamak, helical
    type(bootstrap_plasma_t) :: plasma
    type(bootstrap_surface_t), allocatable :: surface(:)
    type(neoclassical_options_t) :: options
    type(neoclassical_surface_t), allocatable :: s(:)
    type(neoclassical_surface_t) :: reference
    real(dp) :: rho(1), formula
    integer :: status
    character(16) :: which
    rho = 0.6_dp
    plasma = bootstrap_plasma_t(5e19_dp*[1.0_dp, -0.5_dp], 1500*[1.0_dp, -0.8_dp], &
        1200*[1.0_dp, -0.7_dp], 1.0_dp, 0)
    helical = boozer_field_t(iota=1.3_dp, g=8.0_dp, i=0.4_dp, turns=-n)
    tokamak = boozer_field_t(iota=1.3_dp + n, g=8.0_dp - n*0.4_dp, i=0.4_dp)
    options%ntheta = 11; options%nzeta = 11; options%legendre = 24; options%elements = 6
    call get_command_argument(1, which)
    select case (which)
    case ('symmetry'); call symmetry()
    case ('ambipolar'); call ambipolar()
    case ('ions'); call ions()
    case ('steady'); call steady_temperature()
    case ('speeds'); call speeds()
    case default; error stop 'unknown case'
    end select
contains
    subroutine symmetry()
        call solve(tokamak, 1, 0)
        reference = s(1)
        call bootstrap_chart_surfaces(tokamak, 1, 1.0_dp, rho, 65, 1, surface, status)
        formula = bootstrap_parallel(surface(1), plasma, 1)
        print '(a,2es14.6)', 'tokamak, drift kinetics and formula ', reference%parallel, formula
        if (abs(reference%parallel/formula - 1) > 0.05_dp) error stop 'formula'
        print '(a,2es14.6)', 'particle fluxes of electrons and ions ', reference%particle
        ! Momentum conservation makes them equal: 1.6 % apart with 4 elements of order 4 in speed,
        ! 0.06 % with 6 of order 5 and 0.02 % with 12.
        if (abs(reference%particle(2)/reference%particle(1) - 1) > 2e-3_dp) error stop 'ambipolar'
        tokamak%side = -1
        call solve(tokamak, 1, 0)
        call equal(1e-9_dp, 'other handedness')
        call classical(tokamak, 1, 0)
        call classical(helical, n, -1)
        ! One angle along the symmetry, then both
        call solve(helical, n, -1)
        call equal(1e-9_dp, 'helical field with its symmetry')
        helical%side = -1
        call solve(helical, n, 1)
        call equal(1e-9_dp, 'other handedness with its symmetry')
        helical%side = 1
        call solve(helical, n, 0)
        if (s(1)%asymmetry < 0.5_dp) error stop 'asymmetry'
        call equal(1e-6_dp, 'helical field without its symmetry')
        ! The drift in the electric field is incompressible, which costs the equivalence 0.4 % here.
        options%potential(2) = 3000
        call solve(helical, n, 0)
        print '(a,es10.2)', 'electric field ', s(1)%parallel/reference%parallel - 1
        if (abs(s(1)%parallel/reference%parallel - 1) > 0.02_dp) error stop 'electric field'
    end subroutine symmetry

    subroutine ions()
        ! One kind of ions as two halves is the same plasma. Deuterium with carbon at an effective
        ! charge of 2.5 against SFINCS (BSD, commit in docs/bootstrap-current.md) with 51 angles, 180
        ! Legendre polynomials and 10 speeds, whose last change with any of them is 0.3 %. One kind
        ! of ions with that charge differs, because like ions damp no flow that they share.
        real(dp), parameter :: other(4) = [2.2611e4_dp, 7.3452e16_dp, 2.9715e17_dp, -3.6993e16_dp]
        real(dp), parameter :: share = 0.05_dp !! of carbon in the electrons
        real(dp) :: density(2), one, deviation(4)
        ! 4e13 cm^-3 of deuterium at 3 keV and 2e12 cm^-3 of carbon at 0.5 keV give 16.196 by the
        ! NRL formula in its own units, whose constant 23 is 29.91 in m^-3 and 30 here
        if (abs(coulomb_ions(4e19_dp/3000 + 36*2e18_dp/500, 6.0_dp, 2.014_dp, 3000.0_dp, 12.011_dp, &
            500.0_dp) - 16.196_dp) > 0.1_dp) error stop 'Coulomb logarithm of unlike ions'
        density = 5e19_dp*[1.0_dp, -0.5_dp]
        options%elements = 0 ! Gauss points in speed
        call solve(tokamak, 1, 0)
        reference = s(1)
        options%ion_charge(:2) = 1
        options%ion_density(:2, 1) = 0.3_dp*density; options%ion_density(:2, 2) = 0.7_dp*density
        options%ion_temperature(:2, 1) = 1200*[1.0_dp, -0.7_dp]
        options%ion_temperature(:2, 2) = options%ion_temperature(:2, 1)
        call solve(tokamak, 1, 0)
        ! The solver stops at a residual of 1e-10. The common flow of the ions, which only the
        ! electrons damp, is known less well
        call equal(1e-6_dp, 'two halves of the ions')
        if (abs(s(1)%ion_particle(1)/s(1)%ion_particle(2)/(3.0_dp/7) - 1) > 1e-6_dp) &
            error stop 'share of each half'
        options%ion_charge(2) = 6; options%ion_mass(2) = 12.011_dp
        options%logarithms = 17; options%ntheta = 31; options%legendre = 60
        options%ion_density(:2, 1) = (1 - 6*share)*density; options%ion_density(:2, 2) = share*density
        ! A steep temperature of the ions shows its coefficient
        options%ion_temperature(:2, 1) = 2400*[1.0_dp, -0.95_dp]
        options%ion_temperature(:2, 2) = options%ion_temperature(:2, 1)
        call solve(tokamak, 1, 0)
        print '(a, 3es14.6)', 'charge through the surface, electrons, ions ', s(1)%particle(1), &
            s(1)%ion_charge, s(1)%ion_particle(2)
        if (abs(s(1)%ion_charge/s(1)%particle(1) - 1) > 5e-3_dp) error stop 'radial current'
        deviation = [s(1)%parallel, s(1)%particle(1), s(1)%ion_particle]/other - 1
        print '(a, 4f9.5)', 'deuterium and carbon over SFINCS, current and fluxes ', deviation
        if (any(abs(deviation) > 0.01_dp)) error stop 'deuterium and carbon'
        ! The formula with the collisions of deuterium with both kinds of ions, in both the Coulomb
        ! logarithms of the plasma. The fit misses by 10.5 % here. The limit only tells this from the
        ! 35 % with the effective charge to the fourth power.
        options%logarithms = 0
        call solve(tokamak, 1, 0)
        call bootstrap_chart_surfaces(tokamak, 1, 1.0_dp, rho, 65, 1, surface, status)
        plasma%z = 2.5_dp; plasma%ions = 1 - 5*share; plasma%ion = 2400*[1.0_dp, -0.95_dp]
        formula = bootstrap_parallel(surface(1), plasma, 1)
        print '(a, 2es14.6)', 'deuterium and carbon, drift kinetics and formula ', s(1)%parallel, formula
        if (abs(formula/s(1)%parallel - 1) > 0.15_dp) error stop 'formula for a mixture'
        ! The same pressure of one kind of ions
        options%logarithms = 17
        options%ion_charge = 0
        plasma%ion = plasma%ion*plasma%z*plasma%ions; plasma%ions = 0
        call solve(tokamak, 1, 0)
        one = s(1)%parallel
        print '(a, es14.6)', 'one kind of ions ', one
        if (abs(one/other(1) - 1) < 0.05_dp) error stop 'one kind'
        options%ion_charge(:2) = [1, 6]; options%ion_density(1, 1) = 1.01_dp*options%ion_density(1, 1)
        call neoclassical_surfaces(tokamak, 1, 1.0_dp, rho, plasma, options, s, status)
        if (status /= NEOCLASSICAL_BAD_INPUT) error stop 'plasma with a charge'
    end subroutine ions

    subroutine classical(field, nfp, helicity)
        ! |grad psi| = |B| in this field, which leaves (B0/(G q))^2 of the tokamak
        type(boozer_field_t), intent(in) :: field
        integer, intent(in) :: nfp, helicity
        type(ambipolar_surface_t) :: at
        real(dp) :: b0, asymmetry, geometric
        call neoclassical_geometry(field, nfp, 1.0_dp, rho(1), helicity, options, at, b0, &
            asymmetry, status, geometric)
        print '(a, 2es14.6)', 'classical factor ', geometric, (b0*tokamak%iota/tokamak%g)**2
        if (status /= NEOCLASSICAL_OK) error stop 'geometry'
        if (abs(geometric*(tokamak%g/(b0*tokamak%iota))**2 - 1) > 1e-10_dp) error stop 'classical'
    end subroutine classical

    subroutine speeds()
        ! 13 Gauss points against 40 of elements, which change by 3e-5 to 48 and 56, in an electric
        ! field: 1.4e-4. With scattering lumped at the Gauss points 7e-4.
        helical%ripple = 0.05_dp; options%potential(2) = 3000
        plasma%density = plasma%density/10
        options%elements = 10
        call solve(helical, n, 0)
        reference = s(1)
        options%elements = 0; options%speeds = 13
        call solve(helical, n, 0)
        print '(a, 5es10.2)', 'deviations of 13 speeds ', s(1)%parallel/reference%parallel - 1, &
            s(1)%particle/reference%particle - 1, s(1)%energy/reference%energy - 1
        if (any(abs([s(1)%parallel/reference%parallel, s(1)%particle/reference%particle, &
            s(1)%energy/reference%energy] - 1) > 2.5e-4_dp)) error stop 'speeds'
    end subroutine speeds

    subroutine ambipolar()
        ! Without symmetry the electric field that pitch-angle scattering alone finds leaves fluxes that
        ! differ by a factor of two under the full operator.
        helical%ripple = 0.05_dp; options%ambipolar = .true.
        options%legendre = 16; options%elements = 5
        call solve(helical, n, 0)
        print '(a,3es14.6)', 'ambipolar field and fluxes ', s(1)%potential, s(1)%particle
        if (abs(s(1)%particle(2)/s(1)%particle(1) - 1) > 3e-3_dp) error stop 'net radial current'
    end subroutine ambipolar

    subroutine steady_temperature()
        ! Ions without turbulence, heated in a tokamak: the drift-kinetic heat flux through a surface
        ! and the enthalpy of the particles carry the power deposited inside. Diffusion and the
        ! drift-kinetic flux carry the particles born inside.
        integer, parameter :: cells = 20, count = 2
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        type(neoclassical_surface_t) :: solved(count)
        real(dp) :: change, flux(3, terms, cells), source(2, 0:cells), radiated, inside, heat, t, &
            born, flow
        real(dp), parameter :: elementary = 1.602176634e-19_dp
        integer :: k, j, face(count)
        tokamak%side = 1
        call geometry_chart(tokamak, 1, 1.0_dp, 8.0_dp, cells, 0.9_dp, g, status)
        if (status /= 0) error stop 'averages'
        model = profile_model_t(mass=2.014_dp, stiffness_i=0, stiffness_e=0, residual_i=0, &
            residual_e=0, exchange=0, bremsstrahlung=0, chi_e=1, diffusivity=0.05_dp, pinch=0)
        allocate (input%heat_e(0:cells), input%heat_i(0:cells), source=1.0e-3_dp)
        allocate (input%loss(0:cells), source=0.0_dp)
        allocate (input%density(0:cells), source=5.0e19_dp)
        allocate (input%particles(0:cells), source=2.0e18_dp)
        input%solve_density = .true.
        input%heat_i = 4.0e3_dp; input%edge_te = 800; input%edge_ti = 800
        options%elements = 5
        face = kinetic_faces(cells, count)
        call profile_solve_kinetic(tokamak, 1, 1.0_dp, g, model, input, 2.0e3_dp, options, face, &
            3.0e-3_dp, state, solved, change, status)
        print '(a, i0, es10.2)', 'status and last change ', status, change
        if (status /= KINETIC_OK) error stop 'steady temperature'
        call profile_fluxes(g, model, input, state, flux, source, radiated)
        do k = 1, count
            j = face(k)
            inside = sum(source(2, :j - 1))
            t = exp(sum(state%u(2, j - 1:j))/2)
            born = sum(g%volume(:j - 1)*input%particles(:j - 1))
            flow = 4*acos(-1.0_dp)**2*g%major*g%radius(j)*g%slope(j)*solved(k)%particle(1)
            heat = 4*acos(-1.0_dp)**2*g%major*g%radius(j)*g%slope(j)*(solved(k)%energy(2) &
                - 2.5_dp*elementary*t*solved(k)%particle(2)) + 2.5_dp*elementary*t*born
            print '(a, 5es12.4)', 'rho, T_i [eV], power inside and through [W], factor', &
                (j - 0.5_dp)*0.9_dp/cells, t, inside, heat, input%kinetic(2, j)
            if (abs(heat/inside - 1) > 2.0e-2_dp) error stop 'power through the surface'
            print '(a, 3es12.4)', 'particles born inside, diffusion and drift-kinetic flux [1/s]', &
                born, flux(3, 3, j), flow
            if (abs((flux(3, 3, j) + flow)/born - 1) > 2.0e-3_dp) &
                error stop 'particles through the surface'
        end do
    end subroutine steady_temperature

    subroutine solve(field, nfp, helicity)
        type(boozer_field_t), intent(in) :: field
        integer, intent(in) :: nfp, helicity
        plasma%helicity = helicity
        call neoclassical_surfaces(field, nfp, 1.0_dp, rho, plasma, options, s, status)
        if (status /= NEOCLASSICAL_OK) error stop 'solution'
    end subroutine solve

    subroutine equal(tolerance, what)
        real(dp), intent(in) :: tolerance
        character(*), intent(in) :: what
        real(dp) :: error(5)
        error = abs([s(1)%parallel, s(1)%particle, s(1)%energy] &
            /[reference%parallel, reference%particle, reference%energy] - 1)
        print '(a,5es10.2)', what//': errors of the current and the fluxes ', error
        if (any(error > tolerance)) error stop 'symmetry'
    end subroutine equal
end program test_neoclassical_chart
