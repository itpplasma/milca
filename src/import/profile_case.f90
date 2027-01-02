module milca_profile_case
    !! Input &profiles of the steady profiles of temperature and density and their solution
    !! (docs/profile-transport.md), for profile_transport and for the steady plasma of
    !! nested_equilibrium (docs/steady-plasma.md)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_neoclassical_chart, only: neoclassical_options_t, neoclassical_surface_t, &
        neoclassical_geometry, NEOCLASSICAL_OK
    use milca_dk_ambipolar, only: ambipolar_surface_t
    use milca_dk_moment, only: moment_collisions_t
    use milca_edge_cooling_rate, only: cooling_t, cooling_species, cooling_charge, COOLING_CORONAL
    use milca_impurity_transport, only: impurity_surface_t, impurity_surface, impurity_circle, &
        impurity_pair, impurity_profile, impurity_turbulence, IMPURITY_OK
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse, geometry_chart, &
        geometry_table, interpolate
    use milca_fusion_channels, only: isotope_name, TRITIUM
    use milca_itg_lines, only: itg_faces
    use milca_profile_turbulence, only: profile_solve_turbulent, turbulent_line_t, &
        turbulent_lines, turbulent_ellipses, turbulent_rotation, TURBULENCE_OK, &
        TURBULENCE_NOT_SETTLED, TURBULENCE_FAILED
    use milca_profile_kinetic, only: profile_solve_kinetic, kinetic_faces, KINETIC_OK, &
        KINETIC_NO_LAW, KINETIC_NEGATIVE, KINETIC_NOT_SETTLED
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, inputs, profile_mixture, profile_beam_t, profile_beams
    implicit none
    private
    public :: profile_case_t, profile_case_read, profile_case_build, profile_case_solve
    integer, parameter :: columns = 11 !! of a table, the last one may be missing
    !> Impurities without electrons in the hot plasma
    character(2), parameter :: light(4) = [character(2) :: 'C', 'N', 'O', 'Ne']
    real(dp), parameter :: light_charge(4) = [6, 7, 8, 10]*1.0_dp, &
        light_mass(4) = [12.011_dp, 14.007_dp, 15.999_dp, 20.180_dp]

    type :: profile_case_t
        character(1024) :: equilibrium = '', table = ''
        !> Geometry from a VMEC file, a table or ellipses. Density and sources of the table count
        !! with each of them
        real(dp) :: major = 0, minor = 0, elongation = 1, field = 0, iota(10) = 0, edge = 1
        integer :: cells = 100
        logical :: solve_density = .false.
        !> Density as coefficients in s [m^-3], heating [W] and particles [1/s] in Gaussians of rho
        real(dp) :: density(10) = 0, power_e = 0, power_i = 0, width_e = 0.4_dp, width_i = 0.4_dp
        real(dp) :: particles = 0, width_n = 0.4_dp, edge_te = 100, edge_ti = 100
        real(dp) :: centre = 5.0e3_dp
        !> Temperatures at rho = 1 if the plasma goes on beyond edge < 1 (milca_steady_plasma)
        real(dp) :: boundary_te = 100, boundary_ti = 100
        !> Two beams: power [W] that ions receive in the plasma, full energy [keV], isotope, shares
        !! of the power at the full energy, its half and its third, width of the births in rho
        real(dp) :: beam_power(2) = 0, beam_energy(2) = 0, beam_width(2) = 0.4_dp
        real(dp) :: beam_shares(3, 2) = reshape([1, 0, 0, 1, 0, 0]*1.0_dp, [3, 2])
        character(4) :: beam_isotope(2) = 'D'
        type(profile_model_t) :: model
        !> Standard deviations of the logarithms: heating (2), density, edge temperatures (2),
        !! then the published range of thresholds, stiffness and collisional laws
        real(dp) :: spread_input(inputs) = [0.1_dp, 0.1_dp, 0.05_dp, 0.1_dp, 0.1_dp, 0.3_dp, &
            0.68_dp, 0.25_dp, 0.92_dp, 0.69_dp, 0.2_dp, 0.69_dp, 0.0_dp, 0.1_dp, 0.1_dp, &
            0.05_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
        !> Drift kinetics at kinetic_radii radii in place of the closed collisional laws
        integer :: kinetic_radii = 0, boozer(2) = [16, 12]
        real(dp) :: kinetic_tolerance = 1.0e-2_dp
        type(neoclassical_options_t) :: neoclassical
        !> Ion law from the field lines of the equilibrium (milca_itg_lines), for stellarators
        logical :: line_turbulence = .false.
        !> Turbulence from linear modes with kinetic electrons at mode_radii radii instead
        integer :: mode_radii = 0
        real(dp) :: mode_tolerance = 5.0e-3_dp
        !> Tungsten in coronal equilibrium (docs/impurity-transport.md) if tungsten > 0: density
        !! over n_e at the edge, uniform turbulent diffusivity [m^2/s], speed ~ rho [m/s] at rho = 1
        real(dp) :: tungsten = 0, tungsten_diffusion = 0, tungsten_speed = 0
        !> Light impurity of uniform density over n_e, fully ionised in the charge balance, which
        !! radiates as in coronal equilibrium or as ions that stay for impurity_residence [s]
        character(2) :: impurity = ''
        real(dp) :: impurity_fraction = 0, impurity_residence = 0
        !> Fast ions of a table of fast_ion_write, with their mass [u] and charge: power to the
        !! plasma, dilution, pressure and, with mode_radii, a species of the modes
        character(1024) :: fast_ions = ''
        real(dp) :: fast_mass = 2, fast_charge = 1
        real(dp) :: mode_beta = 1 !! factor on beta of the modes
        !> eps_eff^(3/2) over model%ripple as coefficients of powers of rho**2, uniform if all are 0
        real(dp) :: ripple_shape(10) = 0
        real(dp), allocatable :: rows(:, :) !! lines of table
        real(dp), allocatable :: fast(:, :) !! rho, density, pressure, power to electrons and ions
    end type profile_case_t
contains
    subroutine profile_case_read(path, self, message)
        !! message is empty if the input is complete
        character(*), intent(in) :: path
        type(profile_case_t), intent(out) :: self
        character(:), allocatable, intent(out) :: message
        character(1024) :: equilibrium, table, reason, fast_ions
        real(dp) :: major, minor, elongation, field, iota(10), edge, density(10), power_e, &
            power_i, width_e, width_i, particles, width_n, edge_te, edge_ti, centre, &
            spread_input(inputs), kinetic_tolerance, boundary_te, boundary_ti, tungsten, &
            tungsten_diffusion, tungsten_speed, mode_tolerance, beam_power(2), beam_energy(2), &
            beam_width(2), beam_shares(3, 2), fast_mass, fast_charge, mode_beta, ripple_shape(10)
        character(4) :: beam_isotope(2)
        character(2) :: impurity
        real(dp) :: impurity_fraction, impurity_residence
        integer :: cells, kinetic_radii, boozer(2), mode_radii, io, st
        logical :: solve_density, line_turbulence
        type(profile_model_t) :: model
        type(neoclassical_options_t) :: neoclassical
        namelist /profiles/ mode_radii, mode_tolerance, line_turbulence, kinetic_radii, boozer, &
            kinetic_tolerance, neoclassical, &
            equilibrium, table, major, minor, elongation, field, iota, edge, cells, &
            solve_density, density, power_e, power_i, width_e, width_i, particles, width_n, &
            edge_te, edge_ti, centre, model, spread_input, boundary_te, boundary_ti, &
            tungsten, tungsten_diffusion, tungsten_speed, beam_power, beam_energy, beam_width, &
            beam_shares, beam_isotope, fast_ions, fast_mass, fast_charge, mode_beta, impurity, &
            impurity_fraction, impurity_residence, ripple_shape
        ripple_shape = self%ripple_shape
        impurity = self%impurity; impurity_fraction = self%impurity_fraction
        impurity_residence = self%impurity_residence
        beam_power = self%beam_power; beam_energy = self%beam_energy; beam_width = self%beam_width
        beam_shares = self%beam_shares; beam_isotope = self%beam_isotope
        equilibrium = self%equilibrium; table = self%table; major = self%major
        minor = self%minor; elongation = self%elongation; field = self%field; iota = self%iota
        edge = self%edge; cells = self%cells; solve_density = self%solve_density
        density = self%density; power_e = self%power_e; power_i = self%power_i
        width_e = self%width_e; width_i = self%width_i; particles = self%particles
        width_n = self%width_n; edge_te = self%edge_te; edge_ti = self%edge_ti
        boundary_te = self%boundary_te; boundary_ti = self%boundary_ti
        centre = self%centre; model = self%model; spread_input = self%spread_input
        kinetic_radii = self%kinetic_radii; boozer = self%boozer
        kinetic_tolerance = self%kinetic_tolerance; neoclassical = self%neoclassical
        line_turbulence = self%line_turbulence; tungsten = self%tungsten
        tungsten_diffusion = self%tungsten_diffusion; tungsten_speed = self%tungsten_speed
        mode_radii = self%mode_radii; mode_tolerance = self%mode_tolerance
        fast_ions = self%fast_ions; fast_mass = self%fast_mass; fast_charge = self%fast_charge
        mode_beta = self%mode_beta
        message = ''
        open (newunit=io, file=path, status='old', action='read', iostat=st)
        if (st /= 0) then
            message = 'cannot open '//path
            return
        end if
        read (io, nml=profiles, iostat=st, iomsg=reason)
        close (io)
        if (st /= 0) then
            message = 'namelist profiles: '//trim(reason)
            return
        end if
        self = profile_case_t(equilibrium, table, major, minor, elongation, field, iota, edge, &
            cells, solve_density, density, power_e, power_i, width_e, width_i, particles, &
            width_n, edge_te, edge_ti, centre, boundary_te, boundary_ti, beam_power, beam_energy, beam_width, &
            beam_shares, beam_isotope, model, spread_input, &
            kinetic_radii, boozer, kinetic_tolerance, neoclassical, line_turbulence, &
            mode_radii, mode_tolerance, tungsten, tungsten_diffusion, tungsten_speed, impurity, &
            impurity_fraction, impurity_residence, fast_ions, fast_mass, &
            fast_charge, mode_beta, ripple_shape)
        if (cells < 8 .or. mod(cells, 2) /= 0) message = 'cells has to be even and at least 8'
        if (any(self%model%amount < 0)) message = 'amounts of the fuel cannot be negative'
        call profile_mixture(self%model)
        if (any(beam_power > 0)) then
            if (any(beam_power > 0 .and. beam_energy <= 0)) message = 'beam_energy is missing'
            if (.not. sum(self%model%amount) > 0) message = 'beams need model%amount'
            do io = 1, size(beam_power)
                if (findloc(isotope_name(:TRITIUM), beam_isotope(io), 1) == 0) &
                    message = 'beam_isotope is H, D or T'
                if (beam_power(io) > 0 .and. abs(sum(beam_shares(:, io)) - 1) > 1.0e-6_dp) &
                    message = 'beam_shares have to add up to 1'
            end do
        end if
        if (impurity /= '' .or. impurity_fraction > 0) then
            if (findloc(light, impurity, 1) == 0) message = 'impurity is C, N, O or Ne'
            if (.not. impurity_fraction > 0) message = 'impurity_fraction is missing'
            if (tungsten > 0) message = 'either impurity or tungsten'
            if (impurity_residence < 0) message = 'impurity_residence is a time in s or 0'
        end if
        if (min(edge_te, edge_ti) <= 0) message = 'the edge temperatures have to be positive'
        if (message == '' .and. table /= '') &
            call read_table(trim(table), self%rows, message)
        if (fast_ions == '' .or. message /= '') return
        if (solve_density) message = 'fast_ions needs a given density'
        if (message == '') call read_fast_ions(trim(fast_ions), self%fast, message)
    end subroutine profile_case_read

    subroutine profile_case_solve(self, geometry, data, state, message, eq, nfp, unit, face, &
            solved, change, tungsten)
        !! Steady state on geometry with the sources of profile_case_build. With kinetic_radii the
        !! drift-kinetic flux enters data, and solved are the solutions at the faces face.
        !! tungsten: density [m^-3] at the nodes, data%impurity then holds what the state feels.
        type(profile_case_t), intent(in) :: self
        type(profile_geometry_t), intent(in) :: geometry
        type(profile_input_t), intent(inout) :: data
        type(profile_state_t), intent(out) :: state
        character(:), allocatable, intent(out) :: message
        class(flux_equilibrium_t), intent(in), optional :: eq
        integer, intent(in), optional :: nfp
        real(dp), intent(in), optional :: unit
        integer, allocatable, intent(out), optional :: face(:)
        type(neoclassical_surface_t), allocatable, intent(out), optional :: solved(:)
        real(dp), intent(out), optional :: change
        real(dp), allocatable, intent(out), optional :: tungsten(:)
        integer, parameter :: tokamak_faces = 12, iterations = 60
        real(dp), parameter :: mass = 183.84_dp
        type(sfl_flux_t) :: chart
        type(neoclassical_surface_t) :: found(self%kinetic_radii)
        type(impurity_surface_t), allocatable :: surfaces(:)
        type(moment_collisions_t) :: pair
        type(cooling_t) :: atom
        type(turbulent_line_t) :: lines(self%mode_radii)
        integer :: faces(self%mode_radii)
        real(dp), dimension(self%mode_radii) :: d, v !! turbulent D and V of tungsten there
        real(dp), allocatable :: density(:), before(:, :)
        integer, allocatable :: at(:)
        integer :: step, k, st
        real(dp) :: last, settled
        message = ''; last = 0
        ! Change of ln T and ln n that the fluxes themselves leave
        settled = 1.0e-5_dp
        if (self%kinetic_radii > 0) settled = self%kinetic_tolerance
        if (self%mode_radii > 0) settled = self%mode_tolerance
        at = kinetic_faces(geometry%n, merge(self%kinetic_radii, tokamak_faces, &
            self%kinetic_radii > 0))
        if (self%kinetic_radii > 0) then
            if (.not. present(eq) .or. self%kinetic_radii < 2) then
                message = 'kinetic_radii has to be 2 or more, with equilibrium'
                return
            end if
            associate (m => self%boozer(1), n => self%boozer(2))
                call sfl_flux_init(chart, eq, SFL_BOOZER, nfp, 51, m, n, 4*m + 1, 4*n + 1, st)
            end associate
            if (st /= 0) then
                message = 'Boozer angles'
                return
            end if
        end if
        if (self%mode_radii > 0) call prepare_modes()
        if (message == '' .and. self%tungsten > 0) call prepare_tungsten()
        if (message /= '') return
        do step = 1, iterations
            call solve_plasma()
            if (message /= '' .or. self%tungsten <= 0) exit
            if (step > 1) then
                if (maxval(abs(state%u - before)) <= settled) exit
            end if
            call add_tungsten(.true.)
            ! With linear modes the plasma follows the tungsten first in the law of the last modes
            do k = 1, merge(iterations, 0, self%mode_radii > 0)
                if (message /= '') exit
                before = state%u
                call profile_solve(geometry, self%model, data, self%centre, state, before)
                if (state%status /= 0) message = 'no steady state found with tungsten'
                if (message /= '' .or. maxval(abs(state%u - before)) <= settled/10) exit
                call add_tungsten(.false.)
            end do
            if (message /= '') exit
            before = state%u
            if (step == iterations) message = 'the density of tungsten did not settle'
        end do
        if (present(face) .and. self%kinetic_radii > 0) face = at
        if (present(solved) .and. self%kinetic_radii > 0) solved = found
        if (present(change)) change = last
        if (present(tungsten) .and. allocated(density)) tungsten = density
    contains
        subroutine solve_plasma()
            if (self%mode_radii > 0) then
                call solve_modes()
                return
            end if
            if (self%kinetic_radii == 0) then
                call profile_solve(geometry, self%model, data, self%centre, state)
                if (state%status /= 0) message = 'no steady state found'
                return
            end if
            call profile_solve_kinetic(chart, nfp, unit, geometry, self%model, data, self%centre, &
                self%neoclassical, at, self%kinetic_tolerance, state, found, last, st)
            select case (st)
            case (KINETIC_OK)
            case (KINETIC_NO_LAW)
                message = 'drift kinetics in a stellarator needs model%ripple > 0'
            case (KINETIC_NEGATIVE)
                message = 'the drift-kinetic heat flux runs up a gradient'
            case (KINETIC_NOT_SETTLED)
                message = 'the drift-kinetic fluxes did not settle'
            case default
                message = 'no steady state with drift kinetics'
            end select
        end subroutine solve_plasma

        subroutine solve_modes()
            integer :: steps
            call profile_solve_turbulent(lines, geometry, self%model, data, self%centre, faces, &
                self%mode_tolerance, state, last, steps, st)
            select case (st)
            case (TURBULENCE_OK)
            case (TURBULENCE_NOT_SETTLED)
                message = 'the turbulent fluxes did not settle'
            case (TURBULENCE_FAILED)
                message = 'modes of the turbulence'
            case default
                message = 'no steady state with the turbulent fluxes'
            end select
        end subroutine solve_modes

        subroutine prepare_modes()
            if (self%kinetic_radii > 0 .or. self%mode_radii < 2) then
                message = 'mode_radii has to be 2 or more, without kinetic_radii'
                return
            end if
            ! Centres of equal intervals of rho
            faces = [(nint(0.5_dp + geometry%n*(k - 0.5_dp)/self%mode_radii), k=1, self%mode_radii)]
            st = 0
            if (present(eq)) then
                call turbulent_lines(eq, nfp, unit, geometry, faces, lines, st)
            else
                call turbulent_ellipses(geometry, faces, lines)
            end if
            if (st /= 0) then
                message = 'field line of the modes'
                return
            end if
            lines%magnetic = self%mode_beta
            if (.not. allocated(self%rows)) return
            associate (rows => self%rows, rho => geometry%rho)
                if (any(abs(rows(11, :)) > 0)) call turbulent_rotation(geometry, &
                    [(interpolate(rows(1, :), rows(11, :), rho(k)), k=0, geometry%n)], faces, lines)
            end associate
        end subroutine prepare_modes

        subroutine prepare_tungsten()
            type(ambipolar_surface_t) :: s
            real(dp) :: b0, asymmetry, geometric, rho
            integer :: k
            ! The neoclassical part in a stellarator needs the electric field of kinetic_radii
            if (self%kinetic_radii == 0 .and. self%model%ripple > 0) at = [integer ::]
            if (size(at) == 0 .and. self%mode_radii == 0 .and. self%tungsten_diffusion <= 0) then
                message = 'tungsten in a stellarator needs kinetic_radii, mode_radii or '// &
                    'tungsten_diffusion'
                return
            end if
            allocate (surfaces(size(at)))
            call cooling_species('W', atom, st)
            if (st == 0) call impurity_pair(self%model%mass, mass, pair, st)
            do k = 1, size(at)
                if (st /= IMPURITY_OK) exit
                rho = (at(k) - 0.5_dp)*self%edge/geometry%n
                if (self%kinetic_radii == 0) then
                    call impurity_circle(geometry, at(k), merge(self%minor*rho, &
                        geometry%radius(at(k)), self%minor > 0)/geometry%major, surfaces(k), st)
                else
                    call neoclassical_geometry(chart, nfp, unit, rho, 0, self%neoclassical, s, b0, &
                        asymmetry, st, geometric)
                    if (st == NEOCLASSICAL_OK) call impurity_surface(s%b, s%nper, s%q, &
                        s%i_over_g, s%kappa, s%psi_r, geometric, self%neoclassical%legendre, &
                        surfaces(k), st)
                end if
            end do
            if (st /= IMPURITY_OK) message = 'responses of tungsten on the surfaces'
        end subroutine prepare_tungsten

        subroutine add_tungsten(modes)
            ! Density of tungsten without source in the state, with new modes or the last ones
            logical, intent(in) :: modes
            real(dp) :: gradient(size(at)), dphi(size(at)), diffusion(geometry%n), &
                speed(geometry%n), rho(size(faces)), z, unused, x
            integer :: k
            dphi = 0
            if (self%kinetic_radii > 0) dphi = found%potential
            rho = (faces - 0.5_dp)*self%edge/geometry%n
            do k = 1, merge(size(faces), 0, modes)
                call cooling_charge(atom, (exp(state%u(1, faces(k) - 1)) &
                    + exp(state%u(1, faces(k))))/2, COOLING_CORONAL, z, unused)
                call impurity_turbulence(lines(k), geometry, self%model, data, state, faces(k), &
                    z, mass, d(k), v(k), st)
                if (st /= IMPURITY_OK) then
                    message = 'turbulent flux of tungsten'
                    return
                end if
            end do
            do k = 1, geometry%n
                x = (k - 0.5_dp)*self%edge/geometry%n
                diffusion(k) = self%tungsten_diffusion
                speed(k) = self%tungsten_speed*x
                if (size(faces) == 0) cycle
                diffusion(k) = interpolate(rho, d, x)
                speed(k) = x*interpolate(rho, v/rho, x)
            end do
            if (size(at) == 0 .and. minval(diffusion) <= 0) then
                message = 'no unstable modes that carry tungsten'
                return
            end if
            if (.not. allocated(density)) allocate (density(0:geometry%n))
            call impurity_profile(geometry, self%model, data, state%u, surfaces, at, pair, atom, dphi, &
                diffusion, speed, self%tungsten*exp(state%u(3, geometry%n)), density, gradient, st)
            if (st /= IMPURITY_OK) message = 'flux of tungsten'
            if (.not. allocated(data%impurity)) then
                allocate (data%impurity)
                data%impurity%atom = atom; data%impurity%mass = mass
                associate (n => geometry%n)
                    allocate (data%impurity%fraction(0:n), data%impurity%pick(0:n), &
                        data%impurity%charge(0:n))
                end associate
            end if
            associate (heavy => data%impurity)
                heavy%fraction(:) = density/exp(state%u(3, :))
                heavy%pick(:) = exp(state%u(1, :))
                heavy%charge(:) = density
                do k = 0, geometry%n
                    call cooling_charge(atom, heavy%pick(k), COOLING_CORONAL, heavy%charge(k), &
                        unused)
                end do
            end associate
        end subroutine add_tungsten
    end subroutine profile_case_solve

    subroutine profile_case_build(self, n, geometry, data, message, eq, nfp, unit)
        !! Geometry and sources on n cells. eq: nested equilibrium with the field in units of
        !! unit [T], otherwise the table or the ellipses of the input
        type(profile_case_t), intent(in) :: self
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: geometry
        type(profile_input_t), intent(out) :: data
        character(:), allocatable, intent(out) :: message
        class(flux_equilibrium_t), intent(in), optional :: eq
        integer, intent(in), optional :: nfp
        real(dp), intent(in), optional :: unit
        real(dp) :: major
        integer :: i, j, st
        message = ''
        allocate (data%heat_e(0:n), data%heat_i(0:n), data%loss(0:n), data%density(0:n), &
            data%particles(0:n), source=0.0_dp)
        if (present(eq)) then
            major = self%major
            if (major <= 0) major = axis_radius(eq, nfp)
            call geometry_chart(eq, nfp, unit, major, n, self%edge, geometry, st)
            if (st /= 0) message = 'averages over the flux surfaces'
            if (st == 0 .and. self%line_turbulence) call itg_faces(eq, nfp, unit, geometry, st)
            if (st /= 0 .and. message == '') message = 'field lines of the turbulence'
        else if (self%line_turbulence) then
            message = 'line_turbulence needs equilibrium'
        else if (allocated(self%rows)) then
            associate (rows => self%rows)
                call geometry_table(self%major, self%field, rows(1, :), rows(2, :), rows(3, :), &
                    rows(4, :), rows(5, :), n, self%edge, geometry)
            end associate
        else if (min(self%major, self%minor, self%field, abs(self%iota(1))) > 0) then
            call geometry_ellipse(self%major, self%minor, self%elongation, self%field, self%iota, &
                n, self%edge, geometry)
        else
            message = 'equilibrium, table or major, minor, field and iota are missing'
        end if
        if (message /= '') return
        if (allocated(self%rows)) then
            associate (rho => geometry%rho, rows => self%rows)
                data%density = [(interpolate(rows(1, :), rows(6, :), rho(j)), j=0, n)]
                data%heat_e = [(interpolate(rows(1, :), rows(7, :), rho(j)), j=0, n)]
                data%heat_i = [(interpolate(rows(1, :), rows(8, :), rho(j)), j=0, n)]
                data%loss = [(interpolate(rows(1, :), rows(9, :), rho(j)), j=0, n)]
                data%particles = [(interpolate(rows(1, :), rows(10, :), rho(j)), j=0, n)]
            end associate
        end if
        associate (rho => geometry%rho, volume => geometry%volume)
            if (self%density(1) > 0) data%density = [(dot_product(self%density, &
                [1.0_dp, rho(j)**[(2*i, i=1, 9)]]), j=0, n)]
            if (.not. all(data%density > 0)) message = 'the density has to be positive'
            data%heat_e = data%heat_e + self%power_e*shape_of(rho, volume, self%width_e)
            data%heat_i = data%heat_i + self%power_i*shape_of(rho, volume, self%width_i)
            data%particles = data%particles + self%particles*shape_of(rho, volume, self%width_n)
        end associate
        data%edge_te = self%edge_te; data%edge_ti = self%edge_ti
        data%solve_density = self%solve_density
        if (any(abs(self%ripple_shape) > 0)) then
            data%ripple = [(dot_product(self%ripple_shape, &
                [1.0_dp, ((j - 0.5_dp)*self%edge/n)**[(2*i, i=1, 9)]]), j=1, n)]
            if (any(data%ripple < 0)) message = 'ripple_shape is negative'
        end if
        if (any(self%beam_power > 0)) call add_beams()
        if (allocated(self%fast)) call add_fast_ions()
        if (self%impurity_fraction > 0) then
            allocate (data%impurity)
            i = findloc(light, self%impurity, 1)
            associate (o => data%impurity)
                call cooling_species(trim(self%impurity), o%atom, st)
                o%mass = light_mass(i); o%residence = self%impurity_residence
                allocate (o%fraction(0:n), source=self%impurity_fraction)
                allocate (o%charge(0:n), source=light_charge(i))
            end associate
        end if
    contains
        subroutine add_fast_ions()
            allocate (data%fast)
            associate (f => data%fast, r => self%fast, rho => geometry%rho)
                f%mass = self%fast_mass; f%charge = self%fast_charge
                allocate (f%fraction(0:n), f%pressure(0:n))
                do j = 0, n
                    f%fraction(j) = interpolate(r(1, :), r(2, :), rho(j))/data%density(j)
                    f%pressure(j) = interpolate(r(1, :), r(3, :), rho(j))
                    data%heat_e(j) = data%heat_e(j) + interpolate(r(1, :), r(4, :), rho(j))
                    data%heat_i(j) = data%heat_i(j) + interpolate(r(1, :), r(5, :), rho(j))
                end do
                if (any(f%charge*f%fraction >= 1)) message = 'more fast ions than electrons'
            end associate
        end subroutine add_fast_ions

        subroutine add_beams()
            type(profile_beam_t), allocatable :: beam(:)
            type(profile_beam_t) :: one
            integer :: m
            allocate (beam(0))
            do m = 1, size(self%beam_power)
                do i = 1, 3
                    if (.not. self%beam_power(m)*self%beam_shares(i, m) > 0) cycle
                    one%isotope = findloc(isotope_name, self%beam_isotope(m), 1)
                    one%energy = self%beam_energy(m)/i
                    if (allocated(one%births)) deallocate (one%births)
                    allocate (one%births(0:n))
                    one%births(:) = self%beam_power(m)*self%beam_shares(i, m) &
                        /(one%energy*1.602176634e-16_dp) &
                        *shape_of(geometry%rho, geometry%volume, self%beam_width(m))
                    beam = [beam, one]
                end do
            end do
            call profile_beams(data, beam)
        end subroutine add_beams
    end subroutine profile_case_build

    real(dp) function axis_radius(eq, nfp) result(major)
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        type(flux_point_t) :: p
        integer :: j
        major = 0
        do j = 1, 16
            call eq%evaluate(1.0e-3_dp, 0.0_dp, 2*acos(-1.0_dp)*j/(16*nfp), p)
            major = major + norm2(p%x(1:2))/16
        end do
    end function axis_radius

    subroutine read_table(path, rows, message)
        !! Columns: rho, V' [m^3], <|grad rho|^2> [m^-2], r [m], q, n_e, power densities into
        !! electrons, ions and out by radiation [W/m^3], particles [m^-3 s^-1], toroidal rotation
        !! [rad/s] (0 without this column)
        character(*), intent(in) :: path
        real(dp), allocatable, intent(out) :: rows(:, :)
        character(:), allocatable, intent(inout) :: message
        real(dp) :: row(columns)
        real(dp), allocatable :: grown(:, :)
        character(1024) :: line
        integer :: io, st
        allocate (rows(columns, 0))
        open (newunit=io, file=path, status='old', action='read', iostat=st)
        if (st /= 0) then
            message = 'cannot open '//path
            return
        end if
        do
            read (io, '(a)', iostat=st) line
            if (st /= 0) exit
            if (line == '' .or. adjustl(line(1:1)) == '#') cycle
            row = 0
            read (line, *, iostat=st) row
            if (st /= 0) read (line, *, iostat=st) row(:columns - 1)
            if (st /= 0) then
                message = path//': ten numbers per line'
                exit
            end if
            grown = reshape([rows, row], [columns, size(rows, 2) + 1])
            call move_alloc(grown, rows)
        end do
        close (io)
        if (message /= '') return
        if (size(rows, 2) < 2) then
            message = path//': two lines at least'
        else if (rows(1, 1) <= 0 .or. any(rows(1, 2:) <= rows(1, :size(rows, 2) - 1))) then
            message = path//': rho has to be positive and to rise'
        end if
    end subroutine read_table

    subroutine read_fast_ions(path, rows, message)
        !! Centres of the shells of fast_ion_write, density [m^-3], mean pressure [Pa] and the power
        !! to the electrons and the ions [W/m^3], that of the ions with the energy of those that join them
        character(*), intent(in) :: path
        real(dp), allocatable, intent(out) :: rows(:, :)
        character(:), allocatable, intent(inout) :: message
        real(dp) :: x(10)
        character(1024) :: line
        integer :: io, st
        allocate (rows(5, 0))
        open (newunit=io, file=path, status='old', action='read', iostat=st)
        if (st /= 0) then
            message = 'cannot open '//path
            return
        end if
        do
            read (io, '(a)', iostat=st) line
            if (st /= 0) exit
            if (line(1:1) == '#' .or. line(1:3) == 'rho') cycle
            read (line, *, iostat=st) x
            if (st /= 0) exit
            rows = reshape([rows, (x(1) + x(2))/2, x(8), (x(9) + 2*x(10))/3, x(4), x(5) + x(6)], &
                [5, size(rows, 2) + 1])
        end do
        close (io)
        if (st > 0 .or. size(rows, 2) < 2) message = path//' is no table of fast ions'
    end subroutine read_fast_ions

    pure function shape_of(rho, volume, width) result(density_of)
        !! Gaussian of unit integral over the volume
        real(dp), intent(in) :: rho(:), volume(:), width
        real(dp) :: density_of(size(rho))
        density_of = exp(-(rho/width)**2)
        density_of = density_of/sum(density_of*volume)
    end function shape_of
end module milca_profile_case
