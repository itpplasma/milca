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
    use milca_edge_cooling_rate, only: cooling_t, cooling_species, cooling_rate, COOLING_CORONAL
    use milca_impurity_transport, only: impurity_surface_t, impurity_surface, impurity_circle, &
        impurity_pair, impurity_profile, IMPURITY_OK
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse, geometry_chart, &
        geometry_table, interpolate
    use milca_itg_lines, only: itg_faces
    use milca_profile_turbulence, only: profile_solve_turbulent, turbulent_line_t, turbulent_lines, &
        turbulent_ellipses
    use milca_profile_kinetic, only: profile_solve_kinetic, kinetic_faces, KINETIC_OK, &
        KINETIC_NO_LAW, KINETIC_NEGATIVE, KINETIC_NOT_SETTLED
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, inputs
    implicit none
    private
    public :: profile_case_t, profile_case_read, profile_case_build, profile_case_solve
    integer, parameter :: columns = 10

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
        type(profile_model_t) :: model
        !> Standard deviations of the logarithms: heating (2), density, edge temperatures (2),
        !! then the published range of thresholds, stiffness and collisional laws
        real(dp) :: spread_input(inputs) = [0.1_dp, 0.1_dp, 0.05_dp, 0.1_dp, 0.1_dp, 0.3_dp, &
            0.68_dp, 0.25_dp, 0.92_dp, 0.69_dp, 0.2_dp, 0.69_dp, 0.0_dp, 0.1_dp, 0.1_dp, &
            0.05_dp, 0.0_dp]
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
        real(dp), allocatable :: rows(:, :) !! lines of table
    end type profile_case_t
contains
    subroutine profile_case_read(path, self, message)
        !! message is empty if the input is complete
        character(*), intent(in) :: path
        type(profile_case_t), intent(out) :: self
        character(:), allocatable, intent(out) :: message
        character(1024) :: equilibrium, table, reason
        real(dp) :: major, minor, elongation, field, iota(10), edge, density(10), power_e, &
            power_i, width_e, width_i, particles, width_n, edge_te, edge_ti, centre, &
            spread_input(inputs), kinetic_tolerance, boundary_te, boundary_ti, tungsten, &
            tungsten_diffusion, tungsten_speed, mode_tolerance
        integer :: cells, kinetic_radii, boozer(2), mode_radii, io, st
        logical :: solve_density, line_turbulence
        type(profile_model_t) :: model
        type(neoclassical_options_t) :: neoclassical
        namelist /profiles/ mode_radii, mode_tolerance, line_turbulence, kinetic_radii, boozer, &
            kinetic_tolerance, neoclassical, &
            equilibrium, table, major, minor, elongation, field, iota, edge, cells, &
            solve_density, density, power_e, power_i, width_e, width_i, particles, width_n, &
            edge_te, edge_ti, centre, model, spread_input, boundary_te, boundary_ti, &
            tungsten, tungsten_diffusion, tungsten_speed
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
            width_n, edge_te, edge_ti, centre, boundary_te, boundary_ti, model, spread_input, &
            kinetic_radii, boozer, kinetic_tolerance, neoclassical, line_turbulence, &
            mode_radii, mode_tolerance, tungsten, tungsten_diffusion, tungsten_speed)
        if (cells < 8 .or. mod(cells, 2) /= 0) message = 'cells has to be even and at least 8'
        if (min(edge_te, edge_ti) <= 0) message = 'the edge temperatures have to be positive'
        if (message == '' .and. table /= '') &
            call read_table(trim(table), self%rows, message)
    end subroutine profile_case_read

    subroutine profile_case_solve(self, geometry, data, state, message, eq, nfp, unit, face, &
            solved, change, tungsten)
        !! Steady state on geometry with the sources of profile_case_build. With kinetic_radii the
        !! drift-kinetic flux enters data, and solved are the solutions at the faces face.
        !! tungsten: density [m^-3] at the nodes, its radiation is then part of data%loss.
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
        type(sfl_flux_t) :: chart
        type(neoclassical_surface_t) :: found(self%kinetic_radii)
        type(impurity_surface_t), allocatable :: surfaces(:)
        type(moment_collisions_t) :: pair
        type(cooling_t) :: atom
        real(dp), allocatable :: base(:), density(:), rate(:)
        integer, allocatable :: at(:)
        integer :: step, st
        real(dp) :: last
        message = ''; last = 0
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
        if (self%tungsten > 0) call prepare_tungsten()
        if (message /= '') return
        base = data%loss
        do step = 1, iterations
            call solve_plasma()
            if (message /= '' .or. self%tungsten <= 0) exit
            call radiate()
            if (message /= '') exit
            ! The power that the next step loses differs by less than the balance has to be exact
            if (step > 1 .and. sum(abs(base + rate - data%loss)*geometry%volume) &
                <= 1.0e-4_dp*sum((data%heat_e + data%heat_i)*geometry%volume)) exit
            data%loss = base + rate
            if (step == iterations) message = 'the radiation of tungsten did not settle'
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
            type(turbulent_line_t) :: lines(self%mode_radii)
            integer :: faces(self%mode_radii), steps, k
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
                call turbulent_ellipses(self%elongation, geometry, faces, lines)
            end if
            if (st /= 0) then
                message = 'field line of the modes'
                return
            end if
            call profile_solve_turbulent(lines, geometry, self%model, data, self%centre, faces, &
                self%mode_tolerance, state, last, steps, st)
            if (st /= 0) message = 'the turbulent fluxes did not settle'
        end subroutine solve_modes

        subroutine prepare_tungsten()
            real(dp), parameter :: mass = 183.84_dp
            type(ambipolar_surface_t) :: s
            real(dp) :: b0, asymmetry, geometric, rho
            integer :: k
            ! The neoclassical part in a stellarator needs the electric field of kinetic_radii
            if (self%kinetic_radii == 0 .and. self%model%ripple > 0) at = [integer ::]
            if (size(at) == 0 .and. self%tungsten_diffusion <= 0) then
                message = 'tungsten in a stellarator needs kinetic_radii or tungsten_diffusion'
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

        subroutine radiate()
            ! Density of tungsten and what it radiates [W/m^3] in the state
            real(dp) :: gradient(size(at)), dphi(size(at)), diffusion(geometry%n), &
                speed(geometry%n), unused(2)
            integer :: k
            dphi = 0
            if (self%kinetic_radii > 0) dphi = found%potential
            diffusion = self%tungsten_diffusion
            speed = [(self%tungsten_speed*(k - 0.5_dp)*self%edge/geometry%n, k=1, geometry%n)]
            if (.not. allocated(density)) allocate (density(0:geometry%n), rate(0:geometry%n))
            call impurity_profile(geometry, self%model, state%u, surfaces, at, pair, atom, dphi, &
                diffusion, speed, self%tungsten*exp(state%u(3, geometry%n)), density, gradient, st)
            if (st /= IMPURITY_OK) message = 'flux of tungsten'
            do k = 0, geometry%n
                associate (t => exp(state%u(1, k)))
                    call cooling_rate(atom, t, t, COOLING_CORONAL, rate(k), unused(1), unused(2))
                end associate
                rate(k) = rate(k)*density(k)*exp(state%u(3, k))
            end do
        end subroutine radiate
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
        !! electrons, ions and out by radiation [W/m^3], particles [m^-3 s^-1]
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
            read (line, *, iostat=st) row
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

    pure function shape_of(rho, volume, width) result(density_of)
        !! Gaussian of unit integral over the volume
        real(dp), intent(in) :: rho(:), volume(:), width
        real(dp) :: density_of(size(rho))
        density_of = exp(-(rho/width)**2)
        density_of = density_of/sum(density_of*volume)
    end function shape_of
end module milca_profile_case
