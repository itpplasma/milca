module milca_plasma_evolution
    !! Profiles of temperature and density with the current that flows in them (docs/profile-evolution.md):
    !! resistivity and bootstrap current follow from the profiles, the ohmic heat and q from the current.
    !! The flux surfaces keep their shape and toroidal flux.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_chart_surfaces, bootstrap_parallel, neoclassical_conductivity
    use milca_current_diffusion, only: current_diffusion_t, current_diffusion_build, &
        current_diffusion_renew, current_diffusion_follow, current_diffusion_voltage
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_profile_case, only: profile_case_t
    use milca_profile_evolution, only: profile_step
    use milca_profile_geometry, only: profile_geometry_t
    use milca_profile_transport, only: profile_input_t, profile_state_t
    use milca_steady_plasma, only: steady_plasma_of
    implicit none
    private
    public :: plasma_current_t, plasma_current_begin, plasma_current_set, plasma_step, plasma_inductance

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi

    type :: plasma_current_t
        type(current_diffusion_t) :: diffusion
        type(bootstrap_surface_t), allocatable :: surface(:) !! at the faces of diffusion, from 1
        integer :: nfp = 1, helicity = 0
        logical :: bootstrap = .true.
        real(dp) :: field = 0 !! [T] on the axis
        !> Current density <J.B>/field without loop voltage at the faces [A/m^2], positive along the
        !! current of the equilibrium, and the factor on it
        real(dp), allocatable :: drive(:)
        real(dp) :: factor = 1
        !> Signs that the chart gives to the current of the equilibrium, to a loop voltage that drives
        !! it and to its <J.B>
        real(dp) :: sense = 1, along = 1, with_field = 1
        !> Power of the electric field at the nodes of the profiles [W/m^3]
        real(dp), allocatable :: heat(:)
        real(dp) :: current = 0, bootstrap_current = 0, driven_current = 0, edge_voltage = 0 !! [A], [V]
        real(dp) :: ohmic = 0 !! [W] in the whole plasma
    end type plasma_current_t
contains
    subroutine plasma_current_begin(eq, nfp, unit, cells, drive, held, inductance, self, current, &
            status)
        !! Current profile of the equilibrium, scaled to current [A] if that is positive. The field is in
        !! units of unit [T]. held: the current at the edge is given, otherwise the loop voltage there,
        !! less inductance [H] times the change of the current
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp, cells
        real(dp), intent(in) :: unit, drive(0:), inductance
        logical, intent(in) :: held
        type(plasma_current_t), intent(out) :: self
        real(dp), intent(inout) :: current
        integer, intent(out) :: status
        integer, parameter :: angles = 48
        real(dp) :: scale, total
        integer :: k
        self%nfp = nfp
        allocate (self%drive(0:cells), source=drive)
        ! The chart has no surface on the axis itself
        call bootstrap_chart_surfaces(eq, nfp, unit, [1.0e-3_dp, [(real(k, dp), k=1, cells)]]/cells, &
            angles, angles, self%surface, status)
        if (status /= 0) return
        self%field = sqrt(self%surface(1)%b2)
        ! The coefficients follow from the profiles
        call current_diffusion_build(eq, nfp, unit, [(1.0_dp, k=0, cells)], [(0.0_dp, k=0, cells)], &
            0.0_dp, held, self%diffusion, status, inductance, radial=.true.)
        if (status /= 0) return
        associate (d => self%diffusion)
            total = 2*pi/mu0*d%edge_current
            self%sense = sign(1.0_dp, total)
            self%along = self%sense*sign(1.0_dp, d%slope(cells)*d%psi_s)
            ! Of the current that (I/G)' = mu0 <J.B> V'/(4 pi^2 G^2) gives
            self%with_field = self%sense*sign(1.0_dp, d%g(cells)*d%volume(cells)*d%psi_s)
            if (current > 0) then
                status = 1
                if (.not. abs(total) > 0) return
                scale = current/abs(total)
                d%iota = (scale*(d%slope*d%iota + d%offset) - d%offset)/d%slope
                d%edge_current = scale*d%edge_current
            end if
            current = 2*pi/mu0*abs(d%edge_current)
        end associate
        status = 0
    end subroutine plasma_current_begin

    subroutine plasma_current_set(self, case, g, input, u, voltage)
        !! Equation of the current and its heat and q for the profiles u. voltage [V] at the edge
        !! of a current that is not held
        type(plasma_current_t), intent(inout) :: self
        type(profile_case_t), intent(in) :: case
        type(profile_geometry_t), intent(inout) :: g
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: u(3, 0:g%n), voltage
        real(dp), allocatable :: eta(:), driven(:)
        call coefficients(self, case, g, input, u, eta, driven)
        call current_diffusion_renew(self%diffusion, eta, driven, self%along*voltage)
        call effect(self, g)
    end subroutine plasma_current_set

    subroutine plasma_step(self, case, g, before, now, dt, current, voltage, state)
        !! One step of both, of order 2. before, now: input at its start and its end without the heat
        !! of the current. current [A] held at the edge at its end or voltage [V] there. self (but for
        !! its factor), g and state go from the start to the end
        type(plasma_current_t), intent(inout) :: self
        type(profile_case_t), intent(in) :: case
        type(profile_geometry_t), intent(inout) :: g
        type(profile_input_t), intent(in) :: before, now
        real(dp), intent(in) :: dt, current, voltage
        type(profile_state_t), intent(inout) :: state
        type(plasma_current_t) :: start
        type(profile_geometry_t) :: from, middle
        type(profile_input_t) :: first, last
        type(profile_state_t) :: old
        real(dp), allocatable :: eta(:), driven(:)
        integer :: pass, status
        start = self; old = state; from = g
        first = before; first%heat_e = first%heat_e + start%heat
        ! The first pass takes the profiles of the start for those of the end
        do pass = 1, 2
            call coefficients(self, case, g, now, state%u, eta, driven)
            self%diffusion = start%diffusion
            call current_diffusion_follow(self%diffusion, dt, eta, driven, self%along*voltage, &
                merge(self%sense*mu0/(2*pi)*current, start%diffusion%edge_current, &
                start%diffusion%current_held), status)
            call effect(self, g)
            middle = g
            middle%q = 2/(1/from%q + 1/g%q); middle%shear = (from%shear + g%shear)/2
            last = now; last%heat_e = last%heat_e + self%heat
            state = old
            if (status == 0) call profile_step(middle, case%model, first, last, dt, state)
            if (status /= 0) state%status = status
            if (state%status /= 0) return
        end do
        call plasma_current_set(self, case, g, now, state%u, voltage)
    end subroutine plasma_step

    subroutine coefficients(self, case, g, input, u, eta, driven)
        !! Resistivity and driven average <J_d.B> at the faces for the present current
        type(plasma_current_t), intent(inout) :: self
        type(profile_case_t), intent(in) :: case
        type(profile_geometry_t), intent(in) :: g
        type(profile_input_t), intent(in) :: input
        real(dp), intent(in) :: u(3, 0:g%n)
        real(dp), allocatable, intent(out) :: eta(:), driven(:)
        type(bootstrap_plasma_t) :: plasma
        real(dp), allocatable :: own(:)
        integer :: n
        n = size(self%diffusion%iota)
        self%surface%iota = at_faces(self%diffusion, self%diffusion%iota)
        self%surface%i = face_current(self%diffusion)
        plasma = steady_plasma_of(case, g, input, u, self%helicity)
        eta = 1/neoclassical_conductivity(self%surface, plasma, self%nfp)
        driven = self%factor*self%with_field*self%field*self%drive
        allocate (own(n + 1), source=0.0_dp)
        if (self%bootstrap) own(2:) = bootstrap_parallel(self%surface(2:), plasma, self%nfp)
        self%driven_current = self%sense*enclosed(self%diffusion, driven)
        self%bootstrap_current = self%sense*enclosed(self%diffusion, own)
        driven = driven + own
    end subroutine coefficients

    subroutine effect(self, g)
        !! Heat and q from the current
        type(plasma_current_t), intent(inout) :: self
        type(profile_geometry_t), intent(inout) :: g
        real(dp), allocatable :: voltage(:), inside(:), power(:)
        real(dp) :: s, x, slope, iota, last, next
        integer :: n, j, k
        n = size(self%diffusion%iota)
        allocate (voltage(0:n), inside(0:n), power(0:n), source=0.0_dp)
        voltage(:) = current_diffusion_voltage(self%diffusion)
        inside(:) = face_current(self%diffusion)
        ! V dI between two surfaces, which is the work on the whole current, summed from the axis
        do k = 1, n
            power(k) = power(k - 1) + self%along*self%sense*pi/mu0*(voltage(k - 1) + voltage(k)) &
                *(inside(k) - inside(k - 1))
        end do
        self%current = 2*pi/mu0*abs(inside(n))
        self%ohmic = power(n); self%edge_voltage = self%along*voltage(n)
        if (.not. allocated(self%heat)) allocate (self%heat(0:g%n))
        last = 0
        do j = 0, g%n
            x = g%edge*min(j + 0.5_dp, real(g%n, dp))/g%n
            k = min(int(x*n), n - 1)
            associate (b => self%diffusion%border)
                next = power(k) + (x**2 - b(k))/(b(k + 1) - b(k))*(power(k + 1) - power(k))
            end associate
            self%heat(j) = (next - last)/g%volume(j); last = next
        end do
        associate (y => self%diffusion%iota, at => self%diffusion%s)
            do j = 1, g%n
                s = (g%edge*(j - 0.5_dp)/g%n)**2
                k = max(1, min(n - 1, count(at <= s)))
                slope = (y(k + 1) - y(k))/(at(k + 1) - at(k))
                iota = y(k) + slope*(s - at(k))
                g%q(j) = 1/abs(iota); g%shear(j) = -2*s*slope/iota
            end do
        end associate
        ! Its heat enters through self%heat
        g%current = 0
    end subroutine effect

    pure function face_current(d) result(current)
        !! Enclosed current over 2 pi/mu0 at the faces [T m]
        type(current_diffusion_t), intent(in) :: d
        real(dp) :: current(size(d%iota) + 1)
        current = at_faces(d, d%slope*d%iota + d%offset)
        current(1) = 0
        if (d%current_held) current(size(current)) = d%edge_current
    end function face_current

    pure function at_faces(d, y) result(value)
        !! On lines through the centres, where y is known
        type(current_diffusion_t), intent(in) :: d
        real(dp), intent(in) :: y(:)
        real(dp) :: value(0:size(y)), x
        integer :: n, k, j
        n = size(y)
        do k = 0, n
            j = max(1, min(n - 1, k))
            x = (d%border(k) - d%s(j))/(d%s(j + 1) - d%s(j))
            value(k) = (1 - x)*y(j) + x*y(j + 1)
        end do
    end function at_faces

    pure real(dp) function enclosed(d, parallel) result(current)
        !! Current [A] inside the edge of the average parallel = <J.B> at the faces:
        !! (I/G)' = mu0 parallel V'/(4 pi^2 G^2)
        type(current_diffusion_t), intent(in) :: d
        real(dp), intent(in) :: parallel(0:)
        real(dp) :: density(0:size(d%iota))
        integer :: n
        n = size(d%iota)
        density = parallel*d%volume/d%faces**2
        current = pi*d%faces(n)*d%psi_s*sum(d%width*(density(:n - 1) + density(1:)))
    end function enclosed

    pure real(dp) function plasma_inductance(self, major) result(l)
        !! Normalised internal inductance li(3) = 4 W/(mu0 R I^2), W the energy of the poloidal field
        type(plasma_current_t), intent(in) :: self
        real(dp), intent(in) :: major !! [m]
        associate (d => self%diffusion)
            l = 8*pi**2*abs(d%psi_s)/mu0*sum(abs((d%slope*d%iota + d%offset)*d%iota)*d%width)
            l = l/(mu0*major*(2*pi/mu0*maxval(abs(face_current(d))))**2)
        end associate
    end function plasma_inductance
end module milca_plasma_evolution
