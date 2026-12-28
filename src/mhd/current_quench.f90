module milca_current_quench
    !! Decay of the plasma current after a thermal quench with conversion into runaway electrons
    !! (docs/disruption-runaways.md). On nested surfaces, A(s, t) the time integral of the toroidal
    !! electric field since the start, I the enclosed current:
    !!     I(s, t) = I(s, 0) + c(s) dA/ds,   j = dI/dS,   dA/dt = E = (j - j_r)/sigma(T),
    !! with the runaway current density j_r and T of milca_runaway_rates. Finite volumes in s, the
    !! L-stable TR-BDF2 method in time, derivatives of the discrete equations at their solution.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_current_diffusion, only: current_diffusion_t, current_diffusion_enclosed
    use milca_runaway_rates, only: quench_plasma_t, local_rates, thermal_conduction, &
        ARGUMENTS, RATES, AT_CURRENT, AT_RUNAWAY, AT_TEMPERATURE, AT_HYDROGEN, RATE_FIELD, RATE_RUNAWAY, RATE_TEMPERATURE
    implicit none
    private
    public :: quench_geometry_t, quench_cylinder, quench_surfaces, quench_profile, quench_flux
    public :: quench_result_t, current_quench_run

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi

    integer, parameter, public :: QUENCH_OK = 0, QUENCH_INVALID = 1, QUENCH_STALLED = 2
    !> Parameters: current [A], then the arguments 4 to 14 of local_rates, factor on the
    !> cross-section at fixed shape, 1/wall time [1/s], start values of the runaway current density
    !> [A/m^2] and of the temperature [eV], delta B/B of the stochastic field and diffusivity across
    !> the field [m^2/s] for the heat
    integer, parameter, public :: PAR_CURRENT = 1, PAR_HYDROGEN = 2, PAR_IMPURITY = 3, &
        PAR_TRITIUM = 4, PAR_PHOTONS = 5, PAR_FIELD = 6, PAR_RADIATION = 7, PAR_CONDUCTIVITY = 8, &
        PAR_AVALANCHE = 9, PAR_DREICER = 10, PAR_CRITICAL = 11, PAR_LOSS = 12, PAR_AREA = 13, &
        PAR_WALL = 14, PAR_SEED = 15, PAR_TEMPERATURE = 16, PAR_STOCHASTIC = 17, &
        PAR_ACROSS = 18, PARAMETERS = 18
    !> Outputs: time of the ohmic current from 80 to 20 % over 0.6 [s], largest and last runaway
    !> current [A], loop voltage on the axis when the ohmic current is at 99 % [V],
    !> after the temperature has found the balance of heating and radiation
    integer, parameter, public :: OUT_TIME = 1, OUT_RUNAWAY = 2, OUT_LAST = 3, OUT_VOLTAGE = 4, &
        OUTPUTS = 4

    !> Cells of equal size in s, the square of the normalised radius or the toroidal flux
    type :: quench_geometry_t
        real(dp) :: major_radius = 0, minor_radius = 0  !! [m], of a circle with the cross-section
        real(dp) :: field = 0, current = 0      !! [T], [A], of an equilibrium
        !> cross-section of the cells [m^2], (dI across a face)/(difference of A) [A m/(V s)], the
        !! last one between the last cell and the wall
        real(dp), allocatable :: s(:), area(:), link(:)
        real(dp) :: edge = 0                    !! link of the last half cell without the vacuum
        real(dp) :: outside = 0                 !! inductance of the wall per length [H/m]
        !> current density at the start over the current [1/m^2]
        real(dp), allocatable :: shape(:)
        real(dp), allocatable :: seed(:)    !! runaway current density at the start over PAR_SEED
    end type quench_geometry_t

    type :: quench_result_t
        integer :: status = QUENCH_INVALID
        !> At the accepted times: current, runaway current [A], loop voltage on the axis and at the
        !! wall [V], temperature on the axis [eV]
        real(dp), allocatable :: t(:), current(:), runaway(:), voltage(:), wall_voltage(:), &
            temperature(:)
        real(dp) :: output(OUTPUTS) = 0, gradient(OUTPUTS, PARAMETERS) = 0
        !> Joule heat, work on the runaway electrons and heat of the wall per length of the torus
        !! [J/m]
        real(dp) :: energy(3) = 0
        real(dp), allocatable :: profile(:), steps(:), a(:)
            !! last runaway current density, time steps, last A in the cells and at the wall
    end type quench_result_t

    !> Temperature at the edge for the heat conduction, the lowest of the model [eV]
    real(dp), parameter :: cold = 1
    integer, parameter :: kl = 5, ku = 3, ldab = 2*kl + ku + 1
    real(dp), parameter :: gamma = 2 - sqrt(2.0_dp), diagonal = gamma/2, weight = sqrt(2.0_dp)/4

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
            integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb, ipiv(*)
            real(dp), intent(in) :: ab(ldab, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgbtrs
    end interface

contains

    subroutine quench_cylinder(major_radius, minor_radius, elongation, wall_ratio, n, self)
        !! Elliptic surfaces of constant elongation
        real(dp), intent(in) :: major_radius, minor_radius, elongation, wall_ratio
        integer, intent(in) :: n
        type(quench_geometry_t), intent(out) :: self
        real(dp) :: c, h
        integer :: k
        h = 1.0_dp/n
        self%major_radius = major_radius; self%minor_radius = minor_radius*sqrt(elongation)
        self%s = [((k - 0.5_dp)*h, k=1, n)]
        allocate (self%area(n), source=pi*self%minor_radius**2*h)
        ! I = 2 pi kappa (1 + kappa^-2)/(2 mu0) r dA/dr = c s dA/ds
        c = 2*pi*(elongation + 1/elongation)/mu0
        self%link = [(c*k, k=1, n)]
        call close_geometry(self, c/h, wall_ratio)
    end subroutine quench_cylinder

    subroutine quench_surfaces(state, wall_ratio, self, status)
        !! Surfaces and current of any nested equilibrium, state from current_diffusion_build. The
        !! averages |G| = R B and V'/(4 pi^2) = R/B, ' = d/dpsi, give radius and field.
        type(current_diffusion_t), intent(in) :: state
        real(dp), intent(in) :: wall_ratio
        type(quench_geometry_t), intent(out) :: self
        integer, intent(out) :: status
        real(dp), allocatable :: current(:), face(:), volume(:)
        real(dp) :: h
        integer :: n, k
        n = size(state%s); h = 1.0_dp/n
        volume = [(state%volume(k - 1) + state%volume(k), k=1, n)]/2
        self%s = state%s
        self%major_radius = sum(sqrt(abs(state%g*volume)))/n
        self%field = sum(sqrt(abs(state%g/volume)))/n
        self%area = 2*pi*abs(state%psi_s)*h*sqrt(abs(volume/state%g))
        self%minor_radius = sqrt(sum(self%area)/pi)
        ! I = (2 pi/mu0) slope diota, |diota| = R dA/ds/|dpsi/ds|
        face = abs([(state%slope(k) + state%slope(k + 1), k=1, n - 1), &
            3*state%slope(n) - state%slope(n - 1)])/2
        self%link = face*2*pi*self%major_radius/(mu0*abs(state%psi_s)*h)
        call close_geometry(self, self%link(n), wall_ratio)
        current = current_diffusion_enclosed(state)
        self%current = current(n + 1)
        face = [0.0_dp, (current(k) + current(k + 1), k=1, n - 1), 2*current(n + 1)]/2
        if (abs(self%current) > 0) self%shape = (face(2:) - face(:n))/(self%current*self%area)
        status = merge(0, 1, all(self%link > 0) .and. all(self%area > 0))
    end subroutine quench_surfaces

    subroutine close_geometry(self, link, wall_ratio)
        !! Half a cell and the vacuum up to the wall in series, link: of a full cell at the edge
        type(quench_geometry_t), intent(inout) :: self
        real(dp), intent(in) :: link, wall_ratio
        integer :: n
        n = size(self%area)
        self%edge = 2*link
        self%link(n) = 1/(1/(2*link) + 2*log(wall_ratio)*n/link)
        self%outside = mu0/(2*pi)*max(log(8*self%major_radius/(self%minor_radius*wall_ratio)) - 2, &
            0.0_dp)
    end subroutine close_geometry

    subroutine quench_profile(self, inner, outer)
        !! Current density (1 - r^inner)^outer at the start, r^2 = s
        type(quench_geometry_t), intent(inout) :: self
        real(dp), intent(in) :: inner, outer
        integer, parameter :: fine = 64
        integer :: k, m, n
        n = size(self%s)
        self%shape = self%s
        do k = 1, n
            self%shape(k) = sum([((1 - ((k - 1 + (m - 0.5_dp)/fine)/n)**(inner/2))**outer, m=1, &
                fine)])
        end do
        self%shape = self%shape/dot_product(self%shape, self%area)
    end subroutine quench_profile

    pure real(dp) function quench_flux(geometry, current) result(a)
        !! Poloidal flux over 2 pi R between axis and wall that the decay of the whole current
        !! releases [V s/m]
        type(quench_geometry_t), intent(in) :: geometry
        real(dp), intent(in) :: current
        real(dp) :: enclosed
        integer :: k
        a = 0; enclosed = 0
        do k = 1, size(geometry%area)
            enclosed = enclosed + current*geometry%shape(k)*geometry%area(k)
            a = a + enclosed/geometry%link(k)
        end do
    end function quench_flux

    subroutine current_quench_run(geometry, plasma, par, duration, tolerance, result, steps)
        !! steps: sequence of time steps to repeat, otherwise the local error controls them
        type(quench_geometry_t), intent(in) :: geometry
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: par(PARAMETERS), duration, tolerance
        type(quench_result_t), intent(out) :: result
        real(dp), intent(in), optional :: steps(:)
        integer, parameter :: most = 20000
        real(dp), allocatable :: y(:), f(:), y1(:), f1(:), y2(:), f2(:), base(:), scale(:), err(:, &
            :)
        real(dp), allocatable :: s(:, :), fs(:, :), s1(:, :), fs1(:, :), s2(:, :), band(:, :), &
            fp(:, :)
        real(dp), allocatable :: log_(:, :), keep(:)
        integer, allocatable :: pivot(:)
        real(dp) :: t, dt, size_a, trial, ohmic(3), dohmic(PARAMETERS, 3), last(3)
        real(dp) :: field(2), dfield(PARAMETERS, 2), crossing(3), dcrossing(PARAMETERS, 3), &
            before(3), dbefore(PARAMETERS, 3)
        integer :: n, m, i, k, found
        logical :: ok
        n = size(geometry%area); m = 3*n + 1
        result%status = QUENCH_INVALID
        if (.not. allocated(geometry%shape)) return
        if (.not. (par(PAR_CURRENT) > 0 .and. par(PAR_HYDROGEN) > 0 .and. duration > 0)) return
        if (any(par([PAR_IMPURITY, PAR_TRITIUM, PAR_PHOTONS, PAR_WALL, PAR_SEED, &
            PAR_LOSS, PAR_STOCHASTIC, PAR_ACROSS]) < 0)) return
        if (.not. (par(PAR_TEMPERATURE) >= 1 .and. par(PAR_TEMPERATURE) <= 500)) return
        if (any(.not. par([PAR_CONDUCTIVITY, PAR_CRITICAL, PAR_AREA]) > 0)) return
        allocate (y(m), f(m), y1(m), f1(m), y2(m), f2(m), base(m), scale(m), err(m, 1), pivot(m))
        allocate (s(m, PARAMETERS), fs(m, PARAMETERS), s1(m, PARAMETERS), fs1(m, PARAMETERS))
        allocate (s2(m, PARAMETERS), band(ldab, m), fp(m, PARAMETERS), log_(6, 0:most), keep(most))
        y = 0; s = 0
        do i = 1, n
            s(3*i - 1, PAR_SEED) = 1
            if (allocated(geometry%seed)) s(3*i - 1, PAR_SEED) = geometry%seed(i)
            y(3*i - 1) = par(PAR_SEED)*s(3*i - 1, PAR_SEED)
            y(3*i) = log(par(PAR_TEMPERATURE)); s(3*i, PAR_TEMPERATURE) = 1/par(PAR_TEMPERATURE)
        end do
        size_a = par(PAR_CURRENT)/(geometry%link(n))
        result%status = QUENCH_OK
        t = 0; found = 0; crossing = 0; dcrossing = 0; k = 0
        result%output = 0; result%gradient = 0; result%energy = 0
        call rhs(y, f, band=band, fp=fp)
        fs = multiply(s) + fp
        call record(0)
        dt = 1.0e-3_dp*duration*sqrt(tolerance)
        do while (t < duration*(1 - 1.0e-12_dp))
            if (k == most) then
                result%status = QUENCH_STALLED; exit
            end if
            if (present(steps)) then
                if (k == size(steps)) exit
                dt = steps(k + 1)
            else
                dt = min(dt, duration - t)
            end if
            scale = tolerance
            do i = 1, n
                scale(3*i - 2) = tolerance*size_a
                scale(3*i - 1) = tolerance*max(abs(y(3*i - 1)), abs(dt*f(3*i - 1)), &
                    tiny(1.0_dp)/epsilon(1.0_dp))
            end do
            scale(m) = tolerance*size_a
            base = y + diagonal*dt*f
            y1 = y + gamma*dt*f
            call solve(base, y1, f1, ok)
            if (ok) then
                base = y + weight*dt*(f + f1)
                y2 = y + (y1 - y)/gamma
                call solve(base, y2, f2, ok)
            end if
            if (ok) then
                ! Embedded method of order 3 (Hosea and Shampine 1996), damped by the stage matrix
                err(:, 1) = dt*((weight - (1 - weight)/3)*f + (weight - (3*weight + 1)/3)*f1 &
                    + (diagonal - diagonal/3)*f2)
                call back(err)
                trial = sqrt(sum((err(:, 1)/scale)**2)/m)
            else
                trial = 100
            end if
            if (.not. present(steps) .and. .not. trial <= 1) then
                dt = dt*max(0.2_dp, 0.8_dp*trial**(-1.0_dp/3))
                if (dt < 1.0e-14_dp*duration) then
                    result%status = QUENCH_STALLED; exit
                end if
                cycle
            end if
            if (.not. ok) then
                result%status = QUENCH_STALLED; exit
            end if
            ! Tangents of both stages at their solutions
            call linearise(y1)
            s1 = s + diagonal*dt*(fs + fp)
            call back(s1)
            call rhs(y1, f1, band=band, fp=fp)
            fs1 = multiply(s1) + fp
            call linearise(y2)
            s2 = s + weight*dt*(fs + fs1) + diagonal*dt*fp
            call back(s2)
            k = k + 1; keep(k) = dt; t = t + dt
            call add_energy()
            last = ohmic
            before = last; dbefore = dohmic
            y = y2; f = f2; s = s2
            call rhs(y, f, band=band, fp=fp)
            fs = multiply(s) + fp
            call record(k)
            if (.not. present(steps)) dt = dt*min(3.0_dp, 0.8_dp*max(trial, 1.0e-6_dp)**(-1.0_dp/3))
        end do
        if (found == 3) then
            result%output(OUT_TIME) = (crossing(3) - crossing(2))/0.6_dp
            result%gradient(OUT_TIME, :) = (dcrossing(:, 3) - dcrossing(:, 2))/0.6_dp
        end if
        result%output(OUT_LAST) = log_(3, k)
        do i = 1, PARAMETERS
            result%gradient(OUT_LAST, i) = runaway_tangent(i)
        end do
        result%t = log_(1, :k); result%current = log_(2, :k); result%runaway = log_(3, :k)
        result%voltage = log_(4, :k); result%wall_voltage = log_(5, &
            :k); result%temperature = log_(6, :k)
        result%profile = y(2::3); result%steps = keep(:k)
        result%a = [y(1:m - 1:3), y(m)]

    contains

        subroutine rhs(state, rate, band, fp)
            !! d state/dt, its Jacobian in band storage and its derivatives in the parameters
            real(dp), intent(in) :: state(:)
            real(dp), intent(out) :: rate(:)
            real(dp), intent(out), optional :: band(:, :), fp(:, :)
            real(dp) :: u(ARGUMENTS), local(RATES), jac(RATES, ARGUMENTS), left, right, area, row(3)
            integer, parameter :: pick(3) = [RATE_FIELD, RATE_RUNAWAY, RATE_TEMPERATURE]
            integer :: c, r, at, up
            if (present(band)) band = 0
            if (present(fp)) fp = 0
            u(AT_HYDROGEN:) = par(PAR_HYDROGEN:PAR_LOSS)
            do c = 1, n
                at = 3*c - 2; up = merge(m, at + 3, c == n)
                area = geometry%area(c)*par(PAR_AREA)
                right = geometry%link(c)/area; left = 0
                if (c > 1) left = geometry%link(c - 1)/area
                u(AT_CURRENT) = par(PAR_CURRENT)*geometry%shape(c)/par(PAR_AREA) &
                    + right*(state(up) - state(at))
                if (c > 1) u(AT_CURRENT) = u(AT_CURRENT) - left*(state(at) - state(at - 3))
                u(AT_RUNAWAY) = state(at + 1); u(AT_TEMPERATURE) = state(at + 2)
                if (.not. present(band)) then
                    call local_rates(plasma, u, local)
                    rate(at:at + 2) = local(pick)
                    cycle
                end if
                call local_rates(plasma, u, local, jac)
                rate(at:at + 2) = local(pick)
                row = jac(pick, AT_CURRENT)
                do r = 1, 3
                    call put(at + r - 1, at, -(left + right)*row(r))
                    call put(at + r - 1, up, right*row(r))
                    if (c > 1) call put(at + r - 1, at - 3, left*row(r))
                    call put(at + r - 1, at + 1, jac(pick(r), AT_RUNAWAY))
                    call put(at + r - 1, at + 2, jac(pick(r), AT_TEMPERATURE))
                    fp(at + r - 1, PAR_CURRENT) = row(r)*geometry%shape(c)/par(PAR_AREA)
                    fp(at + r - 1, PAR_AREA) = -row(r)*u(AT_CURRENT)/par(PAR_AREA)
                    fp(at + r - 1, PAR_HYDROGEN:PAR_LOSS) = jac(pick(r), AT_HYDROGEN:)
                end do
            end do
            if (any(par([PAR_STOCHASTIC, PAR_ACROSS]) > 0)) call conduct(state, rate, band, fp)
            ! The wall carries I_w = (dA/dt)/R_w and the flux outside is that of I + I_w
            left = geometry%outside*geometry%link(n)*(state(m - 3) - state(m)) - state(m)
            rate(m) = par(PAR_WALL)*left
            if (.not. present(band)) return
            call put(m, m - 3, par(PAR_WALL)*geometry%outside*geometry%link(n))
            call put(m, m, -par(PAR_WALL)*(1 + geometry%outside*geometry%link(n)))
            fp(m, PAR_WALL) = left
        end subroutine rhs

        subroutine conduct(state, rate, band, fp)
            !! Heat conduction between the cells in d ln T/dt. |grad s|^2 averages to that of the
            !! current diffusion, so that the area over the distance of a face is mu0 link
            real(dp), intent(in) :: state(:)
            real(dp), intent(inout) :: rate(:)
            real(dp), intent(inout), optional :: band(:, :), fp(:, :)
            real(dp) :: u(ARGUMENTS), k(2, n), dk(2, 3, n), dp_k(2, 2, n), t(0:n), g, flux, share, &
                mean, slope
            integer :: c, i, at, side, other
            u = 0
            u(AT_HYDROGEN:) = par(PAR_HYDROGEN:PAR_LOSS)
            do c = 1, n
                u(AT_TEMPERATURE) = state(3*c)
                call thermal_conduction(plasma, u, pi*geometry%major_radius, par(PAR_STOCHASTIC), &
                    par(PAR_ACROSS), k(:, c), dk(:, :, c), dp_k(:, :, c))
            end do
            t(1:) = exp(state(3:m - 1:3)); t(0) = cold
            do c = 1, n
                at = 3*c
                do side = -1, 1, 2
                    other = c + side
                    if (other == 0) cycle
                    g = mu0*geometry%link(min(c, other))
                    if (other > n) then
                        g = mu0*geometry%edge; other = 0
                    end if
                    share = g/(geometry%area(c)*par(PAR_AREA)*k(2, c))
                    mean = k(1, c)
                    if (other > 0) mean = (k(1, c) + k(1, other))/2
                    flux = share*mean*(t(other) - t(c))
                    rate(at) = rate(at) + flux
                    if (.not. present(band)) cycle
                    slope = merge(0.5_dp, 1.0_dp, other > 0)*share*(t(other) - t(c))
                    call put(at, at, slope*dk(1, 1, c) - share*mean*t(c) - flux*dk(2, 1, c)/k(2, c))
                    fp(at, PAR_AREA) = fp(at, PAR_AREA) - flux/par(PAR_AREA)
                    do i = 1, 2
                        fp(at, PAR_HYDROGEN + i - 1) = fp(at, PAR_HYDROGEN + i - 1) &
                            + slope*dk(1, i + 1, c) - flux*dk(2, i + 1, c)/k(2, c)
                        fp(at, PAR_STOCHASTIC + i - 1) = fp(at, PAR_STOCHASTIC + i - 1) &
                            + slope*dp_k(1, i, c)
                        if (other == 0) cycle
                        fp(at, PAR_HYDROGEN + i - 1) = fp(at, PAR_HYDROGEN + i - 1) &
                            + slope*dk(1, i + 1, other)
                        fp(at, PAR_STOCHASTIC + i - 1) = fp(at, PAR_STOCHASTIC + i - 1) &
                            + slope*dp_k(1, i, other)
                    end do
                    if (other > 0) call put(at, 3*other, slope*dk(1, 1, other) &
                        + share*mean*t(other))
                end do
            end do
        end subroutine conduct

        subroutine put(row, column, value)
            integer, intent(in) :: row, column
            real(dp), intent(in) :: value
            band(kl + ku + 1 + row - column, column) = band(kl + ku + 1 + row - column, &
                column) + value
        end subroutine put

        function multiply(x) result(product)
            !! Jacobian in band times x
            real(dp), intent(in) :: x(:, :)
            real(dp) :: product(size(x, 1), size(x, 2))
            integer :: row, column
            product = 0
            do column = 1, m
                do row = max(1, column - ku), min(m, column + kl)
                    product(row, :) = product(row, :) + band(kl + ku + 1 + row - column, &
                        column)*x(column, :)
                end do
            end do
        end function multiply

        subroutine linearise(state)
            !! Factors of 1 - diagonal dt J
            real(dp), intent(in) :: state(:)
            real(dp) :: unused(m)
            integer :: info
            call rhs(state, unused, band=band, fp=fp)
            band = -diagonal*dt*band
            band(kl + ku + 1, :) = band(kl + ku + 1, :) + 1
            call dgbtrf(m, m, kl, ku, band, ldab, pivot, info)
            if (info /= 0) pivot(1) = 0
        end subroutine linearise

        subroutine back(x)
            real(dp), intent(inout) :: x(:, :)
            integer :: info
            if (pivot(1) == 0) return
            call dgbtrs('N', m, kl, ku, size(x, 2), band, ldab, pivot, x, m, info)
        end subroutine back

        subroutine solve(base, x, fx, ok)
            !! x = base + diagonal dt f(x) by Newton's method
            real(dp), intent(in) :: base(:)
            real(dp), intent(inout) :: x(:)
            real(dp), intent(out) :: fx(:)
            logical, intent(out) :: ok
            real(dp) :: change(m, 1), size_
            integer :: it
            ok = .false.
            do it = 1, 12
                if (any(abs(x(3:m - 1:3)) > 12)) return
                call rhs(x, fx)
                change(:, 1) = base + diagonal*dt*fx - x
                call linearise(x)
                if (pivot(1) == 0) return
                call back(change)
                x = x + change(:, 1)
                size_ = maxval(abs(change(:, 1))/scale)
                if (.not. size_ < 1.0e10_dp) return
                if (size_ < 1.0e-5_dp) then
                    ok = .true.
                    exit
                end if
            end do
            fx = (x - base)/(diagonal*dt)
        end subroutine solve

        subroutine record(step)
            !! Currents and voltages of the state, crossings of 80 and 20 %, largest values
            integer, intent(in) :: step
            real(dp), parameter :: levels(3) = [0.99_dp, 0.8_dp, 0.2_dp]
            real(dp) :: total, runaway, level, x, slope, value, d(PARAMETERS), area(n)
            integer :: p
            area = geometry%area*par(PAR_AREA)
            total = par(PAR_CURRENT) + geometry%link(n)*(y(m) - y(m - 3))
            runaway = dot_product(area, y(2::3))
            ohmic(1) = total - runaway
            ohmic(2) = geometry%link(n)*(f(m) - f(m - 3)) - dot_product(area, f(2::3))
            do p = 1, PARAMETERS
                d(p) = runaway_tangent(p)
                dohmic(p, 1) = geometry%link(n)*(s(m, p) - s(m - 3, p)) - d(p)
                if (p == PAR_CURRENT) dohmic(p, 1) = dohmic(p, 1) + 1
                dohmic(p, 2) = geometry%link(n)*(fs(m, p) - fs(m - 3, p)) - dot_product(area, &
                    fs(2::3, p))
                if (p == PAR_AREA) dohmic(p, 2) = dohmic(p, 2) - dot_product(geometry%area, f(2::3))
            end do
            log_(:, step) = [t, total, runaway, 2*pi*geometry%major_radius*f(1), &
                2*pi*geometry%major_radius*f(m), exp(y(3))]
            if (runaway > result%output(OUT_RUNAWAY) .or. step == 0) then
                result%output(OUT_RUNAWAY) = runaway; result%gradient(OUT_RUNAWAY, :) = d
            end if
            field(1) = field(2); field(2) = 2*pi*geometry%major_radius*f(1)
            dfield(:, 1) = dfield(:, 2); dfield(:, 2) = 2*pi*geometry%major_radius*fs(1, :)
            if (step == 0) return
            do while (found < 3)
                level = levels(found + 1)*par(PAR_CURRENT)
                if (ohmic(1) > level) return
                ! Root of the cubic through values and slopes at both ends
                x = (before(1) - level)/(before(1) - ohmic(1))
                do p = 1, 50
                    call hermite(before(1), before(2), ohmic(1), ohmic(2), x, value, slope)
                    value = (value - level)/slope
                    x = min(max(x - value, 0.0_dp), 1.0_dp)
                    if (abs(value) < 1.0e-13_dp) exit
                end do
                found = found + 1
                crossing(found) = t - dt + x*dt
                if (found == 1) result%output(OUT_VOLTAGE) = field(1) + x*(field(2) - field(1))
                do p = 1, PARAMETERS
                    call hermite(dbefore(p, 1), dbefore(p, 2), dohmic(p, 1), dohmic(p, 2), x, &
                        value, total)
                    if (p == PAR_CURRENT) value = value - level/par(PAR_CURRENT)
                    dcrossing(p, found) = -value/slope*dt
                    if (found == 1) result%gradient(OUT_VOLTAGE, p) = dfield(p, 1) &
                        + x*(dfield(p, 2) - dfield(p, 1)) - value/slope*(field(2) - field(1))
                end do
            end do
        end subroutine record

        pure subroutine hermite(v0, d0, v1, d1, x, value, slope)
            !! slope: derivative in x = (time in the step)/dt
            real(dp), intent(in) :: v0, d0, v1, d1, x
            real(dp), intent(out) :: value, slope
            real(dp) :: a, b
            a = 3*(v1 - v0) - dt*(2*d0 + d1); b = 2*(v0 - v1) + dt*(d0 + d1)
            value = v0 + x*(dt*d0 + x*(a + x*b))
            slope = dt*d0 + x*(2*a + 3*x*b)
        end subroutine hermite

        pure real(dp) function runaway_tangent(p) result(d)
            integer, intent(in) :: p
            d = par(PAR_AREA)*dot_product(geometry%area, s(2::3, p))
            if (p == PAR_AREA) d = d + dot_product(geometry%area, y(2::3))
        end function runaway_tangent

        subroutine add_energy()
            !! Integrals over the step with the quadrature of the method
            real(dp) :: part(3, 3)
            part(:, 1) = powers(y, f); part(:, 2) = powers(y1, f1); part(:, 3) = powers(y2, f2)
            result%energy = result%energy + dt*(weight*(part(:, 1) + part(:, &
                2)) + diagonal*part(:, 3))
        end subroutine add_energy

        function powers(state, rate) result(power)
            real(dp), intent(in) :: state(:), rate(:)
            real(dp) :: power(3), jump, area, density
            integer :: c, at, up
            power = 0
            do c = 1, n
                at = 3*c - 2; up = merge(m, at + 3, c == n)
                area = geometry%area(c)*par(PAR_AREA)
                jump = geometry%link(c)*(state(up) - state(at))
                if (c > 1) jump = jump - geometry%link(c - 1)*(state(at) - state(at - 3))
                density = par(PAR_CURRENT)*geometry%shape(c)/par(PAR_AREA) + jump/area
                power(1) = power(1) + area*(density - state(at + 1))*rate(at)
                power(2) = power(2) + area*state(at + 1)*rate(at)
            end do
            if (par(PAR_WALL) > 0) power(3) = rate(m)**2/(geometry%outside*par(PAR_WALL))
        end function powers
    end subroutine current_quench_run
end module milca_current_quench
