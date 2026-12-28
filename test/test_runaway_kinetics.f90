program test_runaway_kinetics
    ! Limits, conservation laws and published kinetic results of the distribution of runaway
    ! electrons (docs/runaway-kinetics.md). The program argument names the case.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_beliaev_budker, only: juttner_bb_coefficients, juttner_frequencies
    use milca_runaway_rates
    use milca_runaway_kinetics
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), rest = 510998.95_dp
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('frequencies'); call frequencies()
    case ('conductivity'); call conductivity()
    case ('trapped'); call trapped()
    case ('dreicer'); call dreicer()
    case ('avalanche'); call avalanche()
    case ('threshold'); call threshold()
    case ('radiation'); call radiation()
    case ('steps'); call steps()
    case ('cooling'); call cooling()
    case ('interpolation'); call interpolation()
    case default; error stop 'unknown case'
    end select
    print '(a)', 'PASS '//trim(name)
contains
    subroutine check(condition, message)
        logical, intent(in) :: condition
        character(*), intent(in) :: message
        if (.not. condition) error stop message
    end subroutine check

    subroutine close_to(value, reference, tolerance, message)
        real(dp), intent(in) :: value, reference, tolerance
        character(*), intent(in) :: message
        print '(a, 3es14.5)', message, value, reference, value/reference - 1
        call check(abs(value/reference - 1) < tolerance, message)
    end subroutine close_to

    pure type(kinetic_medium_t) function hydrogen(temperature, zeff) result(medium)
        !! Coulomb logarithms so large that they do not depend on the energy
        real(dp), intent(in) :: temperature, zeff
        medium%theta = temperature/rest; medium%zeff = zeff; medium%ne = 1
        medium%lam0 = 1.0e6_dp; medium%lamc = 1.0e6_dp
    end function hydrogen

    subroutine frequencies()
        !! Friction and deflection against the integrals of the Beliaev-Budker kernel
        real(dp), parameter :: p(4) = [0.05_dp, 0.3_dp, 1.0_dp, 5.0_dp], theta = 0.05_dp
        real(dp) :: nus(4), nud(4), norm, d(3, 3), a(3)
        integer :: i
        call juttner_frequencies(theta, p, nus, nud, norm)
        do i = 1, 4
            call juttner_bb_coefficients([0.0_dp, 0.0_dp, p(i)], theta, 32, d, a)
            call close_to(nus(i)*sqrt(1 + p(i)**2)*theta, d(3, 3), 1.0e-11_dp, 'friction')
            call close_to(nud(i)*p(i)**2/2, d(1, 1), 1.0e-11_dp, 'deflection')
        end do
    end subroutine frequencies

    subroutine conductivity()
        !! Braams and Karney, Phys. Fluids B 1, 1355 (1989), table of the conductivity over
        !! 4 pi eps0^2 T^1.5/(Z sqrt(m) e^2 ln), as in DREAM (MIT, commit 536ad443)
        real(dp), parameter :: theta(3) = [0.01_dp, 0.1_dp, 1.0_dp], z(2) = [1.0_dp, 10.0_dp]
        real(dp), parameter :: table(3, 2) = reshape([7.2736_dp, 6.2095_dp, 3.1347_dp, &
            10.9587_dp, 8.6631_dp, 3.7221_dp], [3, 2])
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: rates
        real(dp) :: field
        integer :: i, j
        call runaway_surface([1.0_dp], [1.0_dp], 0.3_dp, 1, surface)
        do i = 1, 3
            call kinetics_build(surface, theta(i)*rest, theta(i)*rest, &
                14*sqrt(2*theta(i)) + 30*theta(i), 1, grid)
            field = 1.0e-4_dp/theta(i)
            do j = 1, 2
                call kinetics_rates(grid, hydrogen(theta(i)*rest, z(j)), field, rates)
                ! 1.6e-3 on this grid, 4e-4 on half of the elements in size
                call close_to(rates%current/field/theta(i)**1.5_dp*z(j), table(i, j), &
                    2.0e-3_dp, 'conductivity')
            end do
        end do
    end subroutine conductivity

    subroutine trapped()
        !! For large charges the conductivity is that of Spitzer times 1 - f_t with
        !! f_t = 1 - 3/4 <b^2> int lambda d lambda/<sqrt(1 - lambda b)>, in every field
        integer, parameter :: n = 64, fine = 20000
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: rates
        real(dp) :: b(n, 0:2), angle(n), passing, lambda, straight
        integer :: i, k
        angle = [(2*pi*(i - 0.5_dp)/n, i=1, n)]
        b(:, 0) = 1
        b(:, 1) = 1/(1 + 0.2_dp*cos(angle))
        ! Several wells of different depth
        b(:, 2) = 1 + 0.1_dp*cos(angle) + 0.07_dp*cos(5*angle) + 0.03_dp*sin(3*angle)
        do k = 0, 2
            call runaway_surface(b(:, k), 1/b(:, k)**2, 0.3_dp, 1, surface)
            call kinetics_build(surface, 100.0_dp, 100.0_dp, 0.5_dp, 1, grid)
            call kinetics_rates(grid, hydrogen(100.0_dp, 1.0e4_dp), 1.0_dp, rates)
            if (k == 0) straight = rates%current
            passing = 0
            do i = 1, fine
                lambda = 1 - ((i - 0.5_dp)/fine)**2
                passing = passing + 0.75_dp*surface%b2*lambda*2*sqrt(1 - lambda)/fine &
                    /sum(surface%weight*sqrt(1 - lambda*surface%b))
            end do
            ! The order of 1/Z is 0.3/Z
            call close_to(rates%current/straight, passing, 1.0e-4_dp, 'trapped')
        end do
    end subroutine trapped

    subroutine dreicer()
        !! Rates of CODE with test-particle collisions at 5e19 m^-3, Z = 1: T [eV], E [V/m],
        !! rate [m^-3 s^-1], tests/physics/code_runaway of DREAM (MIT, commit 536ad443)
        real(dp), parameter :: table(3, 5) = reshape([100.0_dp, 4.51897422_dp, 6.37880406e18_dp, &
            500.0_dp, 1.03596063_dp, 6.64492787e17_dp, 1000.0_dp, 0.55560787_dp, &
            2.56284606e17_dp, 5000.0_dp, 0.11586114_dp, 3.67698233e14_dp, 1.0e4_dp, &
            0.08948493_dp, 1.00956197e16_dp], [3, 5])
        real(dp), parameter :: charge = 1.602176634e-19_dp, mass = 9.1093837e-31_dp, &
            light = 2.99792458e8_dp, eps0 = 8.8541878e-12_dp, density = 5.0e19_dp
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: rates
        type(kinetic_medium_t) :: medium
        real(dp) :: critical
        integer :: i
        call runaway_surface([1.0_dp], [1.0_dp], 0.01_dp, 1, surface)
        do i = 1, 5
            associate (t => table(1, i))
                critical = density*charge**3*(14.9_dp - log(density/1.0e20_dp)/2 + log(t/1000)) &
                    /(4*pi*eps0**2*mass*light**2)
                medium = hydrogen(t, 1.0_dp)
                medium%recoil = .false.
                call kinetics_build(surface, t, t, max(20*sqrt(2*medium%theta), 3.0_dp), 1, grid)
                call kinetics_rates(grid, medium, table(2, i)/critical, rates)
                call check(rates%status == 0, 'solution')
                call close_to(rates%primary*density*charge*critical/(mass*light), table(3, i), &
                    5.0e-3_dp, 'Dreicer')
            end associate
        end do
    end subroutine dreicer

    subroutine avalanche()
        !! Rosenbluth and Putvinski, Nucl. Fusion 37, 1355 (1997): growth
        !! sqrt(pi/(3 (Z + 5))) (E - 1)/ln for strong fields, for any largest momentum
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: rates
        real(dp) :: growth(2)
        integer :: i
        call runaway_surface([1.0_dp], [1.0_dp], 0.01_dp, 1, surface)
        do i = 1, 2
            call kinetics_build(surface, 10.0_dp, 10.0_dp, merge(30.0_dp, 80.0_dp, i == 1), 1, grid)
            call kinetics_rates(grid, hydrogen(10.0_dp, 10.0_dp), 300.0_dp, rates)
            ! Corrections of 1/sqrt(E) and smaller
            call close_to(rates%growth*1.0e6_dp, sqrt(pi/45)*299, 2.0e-2_dp, 'strong field')
            call kinetics_rates(grid, hydrogen(10.0_dp, 10.0_dp), 2.0_dp, rates)
            growth(i) = rates%growth
        end do
        call close_to(growth(1), growth(2), 2.0e-3_dp, 'largest momentum')
    end subroutine avalanche

    subroutine threshold()
        !! Hesslow et al., Plasma Phys. Control. Fusion 60, 074010 (2018): growth ends at the
        !! effective critical field with partial screening, synchrotron radiation and
        !! bremsstrahlung. At 5 critical fields and more the growth is that of Hesslow et al.,
        !! Nucl. Fusion 59, 084004 (2019), within the 20 % stated there
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: rates(3)
        type(quench_plasma_t) :: plasma
        real(dp), parameter :: over(3) = [0.9_dp, 1.1_dp, 5.0_dp]
        real(dp) :: u(ARGUMENTS), law(RATE_GROWTH), free, effective, tau
        integer :: i, status
        call quench_plasma_build('Ne', 1.0e19_dp, plasma, status)
        call runaway_surface([1.0_dp], [1.0_dp], 0.003_dp, 1, surface)
        call kinetics_build(surface, 5.0_dp, 5.0_dp, 20.0_dp, 1, grid)
        u = 1
        u([AT_RUNAWAY, AT_TRITIUM, AT_PHOTONS, AT_DREICER]) = 0
        u(AT_TEMPERATURE) = log(5.0_dp); u(AT_IMPURITY) = 0.3_dp; u(AT_FIELD) = 5.3_dp
        call runaway_threshold(plasma, u, free, effective)
        do i = 1, 3
            call kinetics_rates(grid, kinetics_medium(plasma, u), effective/free*over(i), rates(i))
        end do
        print *, rates%growth
        call check(rates(1)%growth < 2.0e-2_dp*rates(2)%growth, 'threshold')
        tau = 9.1093837e-31_dp*2.99792458e8_dp/(1.602176634e-19_dp*free)
        do i = 2, 3
            u(AT_CURRENT) = 1
            call local_rates(plasma, u, law)
            u(AT_CURRENT) = over(i)*effective/law(RATE_FIELD)
            call local_rates(plasma, u, law)
            ! At 1.1 without the excess near the threshold: 0.27
            call close_to(rates(i)%growth/tau, law(RATE_GROWTH), 0.2_dp, 'growth')
        end do
    end subroutine threshold

    subroutine interpolation()
        !! Dreicer rate of the current quench between its nodes against the kinetic equation, and
        !! its derivatives against differences. Neon with partial screening
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: direct
        type(kinetic_medium_t) :: medium
        type(quench_plasma_t) :: plasma, complete
        real(dp), parameter :: temperature(3) = [2.3_dp, 7.0_dp, 60.0_dp], &
            share(3) = [0.045_dp, 0.033_dp, 0.027_dp]
        integer, parameter :: vary(4) = [AT_CURRENT, AT_TEMPERATURE, AT_HYDROGEN, AT_IMPURITY]
        real(dp) :: u(ARGUMENTS), v(ARGUMENTS), law(RATES), jac(RATES, ARGUMENTS), up(RATES), &
            down(RATES), formula(RATES), free, effective, step
        integer :: i, k, status
        call quench_plasma_build('Ne', 1.0e19_dp, complete, status)
        u = 1
        u([AT_RUNAWAY, AT_TRITIUM, AT_PHOTONS]) = 0
        u(AT_IMPURITY) = 0.3_dp; u(AT_FIELD) = 5.3_dp
        plasma = complete
        call kinetics_dreicer(plasma, u, status)
        call check(status == 0, 'table')
        call runaway_surface([1.0_dp], [1.0_dp], 0.03_dp, 1, surface)
        do i = 1, 3
            u(AT_CURRENT) = 1; u(AT_TEMPERATURE) = log(temperature(i))
            call local_rates(plasma, u, law)
            call runaway_threshold(plasma, u, free, effective)
            medium = kinetics_medium(plasma, u)
            ! Field over that of Dreicer, E_c m c^2/T with the thermal logarithm
            u(AT_CURRENT) = share(i)*free*medium%lam0/medium%lamc/medium%theta/law(RATE_FIELD)
            call local_rates(plasma, u, law, jac)
            call local_rates(complete, u, formula)
            call kinetics_build(surface, temperature(i), temperature(i), &
                60*sqrt(medium%theta), 1, grid)
            call kinetics_rates(grid, medium, law(RATE_FIELD)/free, direct)
            print '(a, f8.5)', 'over the rate of complete screening', &
                law(RATE_RUNAWAY)/formula(RATE_RUNAWAY)
            ! n_e e c/tau_c
            call close_to(law(RATE_RUNAWAY), direct%primary*medium%ne*1.0e20_dp &
                *1.602176634e-19_dp**2*free/9.1093837e-31_dp, 0.1_dp, 'Dreicer rate')
            do k = 1, size(vary)
                step = 1.0e-5_dp*max(abs(u(vary(k))), 1.0e-3_dp)
                v = u; v(vary(k)) = u(vary(k)) + step
                call local_rates(plasma, v, up)
                v(vary(k)) = u(vary(k)) - step
                call local_rates(plasma, v, down)
                call close_to(jac(RATE_RUNAWAY, vary(k)), (up(RATE_RUNAWAY) - down(RATE_RUNAWAY)) &
                    /(2*step), 1.0e-6_dp, 'derivative')
            end do
        end do
    end subroutine interpolation

    subroutine radiation()
        !! Force of synchrotron radiation on a drifting hot distribution: the energy decreases by
        !! p_perp^2 and the parallel momentum by p_perp^2 p_par/gamma per radiation time
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(kinetic_medium_t) :: medium
        real(dp), allocatable :: start(:), f(:, :), change(:), energy(:), momentum(:)
        real(dp) :: field(2), rate, square, cross, p, h, w
        real(dp), parameter :: theta = 0.4_dp, dt = 1.0e-6_dp
        integer :: i, n, status
        call runaway_surface([1.0_dp], [1.0_dp], 0.3_dp, 1, surface)
        call kinetics_build(surface, 5.0e4_dp, theta*rest, 24.0_dp, 1, grid)
        n = surface%n
        start = kinetics_maxwell(grid, theta)
        allocate (f(0:grid%unknowns, 2), energy(0:grid%unknowns), momentum(0:grid%unknowns))
        energy(0) = 1; momentum(0) = 0
        do i = 1, grid%unknowns/n
            energy((i - 1)*n + 1:i*n) = sqrt(1 + grid%p(i)**2)
            momentum((i - 1)*n + 1:i*n) = grid%p(i)*surface%xi
        end do
        start = start*(1 + 0.1_dp*momentum)
        medium = hydrogen(theta*rest, 1.0_dp)
        medium%lam0 = 10; medium%lamc = 10
        do i = 1, 2
            medium%field = merge(0.0_dp, 10.0_dp, i == 1)
            f(:, i) = start; field = 0
            call kinetics_step(grid, [medium, medium], [dt, dt], field, f(:, i), status)
        end do
        change = pi*kinetics_mass(grid, f(:, 2) - f(:, 1))/dt
        ! eps0 B^2/(m n) over the critical field: tau_c over the time of radiation
        rate = 2*8.8541878e-12_dp*10.0_dp**2/(3*1.0e20_dp*9.1093837e-31_dp*10)
        square = 0; cross = 0; w = 0; h = 1.0e-3_dp
        do i = 1, 24000
            p = (i - 0.5_dp)*h
            w = w + p**2*exp(-sqrt(1 + p**2)/theta)
            square = square + p**4*exp(-sqrt(1 + p**2)/theta)
            cross = cross + p**6/sqrt(1 + p**2)*exp(-sqrt(1 + p**2)/theta)
        end do
        call close_to(dot_product(energy, change), -rate*2/3*square/w, 1.0e-3_dp, 'energy')
        call close_to(dot_product(momentum, change), -rate*0.1_dp*2/15*cross/w, 1.0e-3_dp, &
            'momentum')
    end subroutine radiation

    subroutine steps()
        !! Second order in time, conservation of particles, given current, relaxation to the
        !! Maxwellian of the background in a field with trapped electrons
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(kinetic_medium_t) :: medium(2)
        real(dp), allocatable :: f(:), maxwell(:)
        real(dp) :: field(2), time, current(3), target
        integer :: i, k, status
        call runaway_surface([1.0_dp, 0.9_dp, 0.8_dp, 0.85_dp], [1.0_dp, 1.0_dp, 1.2_dp, 1.0_dp], &
            0.1_dp, 1, surface)
        call kinetics_build(surface, 1.0e3_dp, 1.5e3_dp, 3.0_dp, 1, grid)
        medium = hydrogen(1.0e3_dp, 2.0_dp)
        time = medium(1)%theta**1.5_dp
        do k = 1, 3
            f = kinetics_maxwell(grid, 1.5e3_dp/rest)
            field = 5
            do i = 1, 2**(k + 1)
                call kinetics_step(grid, medium, spread(2*time/2**(k + 1), 1, 2), field, f, status)
            end do
            current(k) = kinetics_current(grid, f)
        end do
        print *, 'ratio of differences', (current(1) - current(2))/(current(2) - current(3))
        call check((current(1) - current(2))/(current(2) - current(3)) > 3.5_dp, 'order in time')
        call check(abs(kinetics_density(grid, f) - 1) < 1.0e-11_dp, 'conservation')
        target = 1.1_dp*current(3)
        call kinetics_step(grid, medium, spread(time, 1, 2), field, f, status, target)
        call close_to(kinetics_current(grid, f), target, 1.0e-6_dp, 'given current')
        field = 0
        do i = 1, 15
            call kinetics_step(grid, medium, spread(10*time, 1, 2), field, f, status)
        end do
        maxwell = kinetics_maxwell(grid, medium(1)%theta)
        print *, 'Maxwellian', maxval(abs(f - maxwell))/maxval(maxwell)
        ! 4e-4 on this grid, 8e-6 with elements of half the size
        call check(maxval(abs(f - maxwell)) < 1.0e-3_dp*maxval(maxwell), 'Maxwellian')
    end subroutine steps

    subroutine cooling()
        !! Hot tail of a thermal quench from 5 keV to 50 eV, exp(-t/1 ms), 3e19 m^-3, in the field
        !! 1 MA/m^2 over the resistivity of Spitzer, against DREAM (MIT, commit 536ad443): 400
        !! momenta and 30 pitches give 2.67e-5 with 200 and 1.83e-5 with 800 steps of first order,
        !! 1.56e-5 in the limit, half the momenta change them by 6 %
        real(dp), parameter :: charge = 1.602176634e-19_dp, mass = 9.1093837e-31_dp, &
            light = 2.99792458e8_dp, eps0 = 8.8541878e-12_dp, density = 3.0e19_dp
        integer, parameter :: n = 60
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(kinetic_medium_t) :: medium(2)
        type(quench_plasma_t) :: plasma
        real(dp), allocatable :: f(:)
        real(dp) :: dt, t, temperature, field(2), step(2), log_, critical, lost, more, &
            u(ARGUMENTS), runaway
        integer :: i, k, status
        call runaway_surface([1.0_dp], [1.0_dp], 0.1_dp, 1, surface)
        call kinetics_build(surface, 50.0_dp, 5.0e3_dp, 2.0_dp, 1, grid)
        f = kinetics_maxwell(grid, 5.0e3_dp/rest)
        dt = 12.0e-3_dp/n; lost = 0
        do i = 1, n
            do k = 1, 2
                t = (i - 1 + merge(1 - 1/sqrt(2.0_dp), 1.0_dp, k == 1))*dt
                temperature = 50 + 4950*exp(-t/1.0e-3_dp)
                log_ = 14.9_dp - log(density/1.0e20_dp)/2 + log(temperature/1000)
                critical = density*charge**3*log_/(4*pi*eps0**2*mass*light**2)
                medium(k) = hydrogen(temperature, 1.0_dp)
                medium(k)%recoil = .false.
                step(k) = dt*charge*critical/(mass*light)
                field(k) = 1.0e6_dp/(19012*temperature**1.5_dp/(log_*(0.58_dp + 0.74_dp &
                    /1.76_dp)))/critical
            end do
            call kinetics_step(grid, medium, step, field, f, status, lost=more)
            lost = lost + more
        end do
        call close_to(lost, 1.56e-5_dp, 0.1_dp, 'DREAM')
        ! The lost electrons are missing in the distribution
        call check(abs(1 - kinetics_density(grid, f) - lost) < 0.01_dp*lost, 'balance')
        ! Given current: all of it runs away in a fast thermal quench, nothing in a slow one with
        ! a high density of argon
        call quench_plasma_build('Ar', 1.0e19_dp, plasma, status)
        u = 1
        u(AT_CURRENT) = 1.0e6_dp; u(AT_TEMPERATURE) = log(5.0_dp); u(AT_HYDROGEN) = 0.3_dp
        u(AT_IMPURITY) = 0
        call kinetics_build(surface, 5.0_dp, 5.0e3_dp, 6.0_dp, 1, grid)
        call kinetics_cooling(grid, plasma, u, 5.0e3_dp, 2.0e-5_dp, 20, runaway, status)
        call check(status == 0, 'fast quench')
        call close_to(runaway, u(AT_CURRENT), 1.0e-2_dp, 'fast quench')
        u(AT_IMPURITY) = 0.5_dp
        call kinetics_cooling(grid, plasma, u, 5.0e3_dp, 3.0e-4_dp, 20, runaway, status)
        print '(a, es10.2)', 'slow quench', runaway
        call check(status == 0 .and. runaway < 1.0e-4_dp*u(AT_CURRENT), 'slow quench')
    end subroutine cooling
end program test_runaway_kinetics
