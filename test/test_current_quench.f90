program test_current_quench
    ! Limits, conservation laws and derivatives of the current quench with runaway electrons
    ! (docs/disruption-runaways.md). The program argument names the case.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use ideal_flux_charts, only: cylinder_t, twisted_t, rippled_t
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_current_diffusion, only: current_diffusion_t, current_diffusion_build, &
        current_diffusion_steps, current_diffusion_enclosed
    use milca_beliaev_budker, only: juttner_bb_coefficients
    use milca_runaway_rates
    use milca_current_quench
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi
    real(dp), parameter :: charge = 1.602176634e-19_dp, mass = 9.1093837e-31_dp, &
        light = 2.99792458e8_dp, eps0 = 8.8541878e-12_dp
    real(dp), parameter :: minor = 2, major = 6.2_dp, density = 1.0e20_dp
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('decay'); call decay()
    case ('diffusion'); call diffusion()
    case ('gain'); call gain()
    case ('energy'); call energy()
    case ('threshold'); call threshold()
    case ('friction'); call friction()
    case ('conversion'); call conversion()
    case ('derivative'); call derivative()
    case ('surfaces'); call surfaces()
    case ('sources'); call sources()
    case ('conduction'); call conduction()
    case default; error stop 'unknown case'
    end select
    print '(a)', 'PASS '//trim(name)
contains
    subroutine check(condition, message)
        logical, intent(in) :: condition
        character(*), intent(in) :: message
        if (.not. condition) error stop message
    end subroutine check

    subroutine setup(plasma, par)
        !! 15 MA with neon, no sources
        type(quench_plasma_t), intent(out) :: plasma
        real(dp), intent(out) :: par(PARAMETERS)
        integer :: status
        call quench_plasma_build('Ne', 1.0e19_dp, plasma, status)
        call check(status == 0, 'plasma')
        par = 1
        par([PAR_TRITIUM, PAR_PHOTONS, PAR_DREICER, PAR_WALL, PAR_SEED, PAR_LOSS, PAR_STOCHASTIC, &
            PAR_ACROSS]) = 0
        par(PAR_CURRENT) = 15.0e6_dp; par(PAR_FIELD) = 5.3_dp; par(PAR_TEMPERATURE) = 5
    end subroutine setup

    subroutine local_state(par, current, temperature, u)
        real(dp), intent(in) :: par(PARAMETERS), current, temperature
        real(dp), intent(out) :: u(ARGUMENTS)
        u(AT_CURRENT) = current; u(AT_RUNAWAY) = 0; u(AT_TEMPERATURE) = log(temperature)
        u(AT_HYDROGEN:) = par(PAR_HYDROGEN:PAR_LOSS)
    end subroutine local_state

    pure real(dp) function coulomb_log(ne, t)
        !! Sauter et al. 1999, (18d)
        real(dp), intent(in) :: ne, t
        coulomb_log = 31.3_dp - log(sqrt(ne)/t)
    end function coulomb_log

    subroutine pure_hydrogen(plasma, par, t)
        !! Complete screening, constant temperature
        type(quench_plasma_t), intent(out) :: plasma
        real(dp), intent(out) :: par(PARAMETERS)
        real(dp), intent(in) :: t
        call setup(plasma, par)
        plasma%partial_screening = .false.; plasma%hold_temperature = .true.
        par(PAR_IMPURITY) = 0; par(PAR_TEMPERATURE) = t
    end subroutine pure_hydrogen

    pure real(dp) function conductivity(t)
        !! Spitzer for charge 1 at density: 0.51 m_e/(n e^2 tau_e) of Braginskii, inverse
        real(dp), intent(in) :: t
        real(dp) :: tau
        tau = 12*pi**1.5_dp*eps0**2*sqrt(mass)*(charge*t)**1.5_dp &
            /(sqrt(2.0_dp)*density*charge**4*coulomb_log(density, t))
        conductivity = density*charge**2*tau/(0.51_dp*mass)
    end function conductivity

    subroutine decay()
        ! Without runaway electrons I ~ exp(-x1^2 g t/(mu0 sigma a^2)), x1 the first zero of J0,
        ! g = (1 + kappa^-2)/2, for an ideal wall on the plasma
        type(quench_plasma_t) :: plasma
        type(quench_geometry_t) :: geometry
        type(quench_result_t) :: result
        real(dp) :: par(PARAMETERS), rate, expected, kappa, error(2, 2)
        integer :: i, j, late, last
        call pure_hydrogen(plasma, par, 5.0_dp)
        par(PAR_AVALANCHE) = 0
        do j = 1, 2
            kappa = merge(1.0_dp, 1.8_dp, j == 1)
            expected = 2.404825557695773_dp**2*(1 + &
                kappa**(-2))/2/(mu0*minor**2*conductivity(5.0_dp))
            do i = 1, 2
                call quench_cylinder(major, minor, kappa, 1.0_dp, 20*2**i, geometry)
                call quench_profile(geometry, 2.0_dp, 1.0_dp)
                call current_quench_run(geometry, plasma, par, 4/expected, 1.0e-5_dp, result)
                call check(result%status == QUENCH_OK, 'run')
                last = size(result%t); late = count(result%t < 3/expected)
                rate = log(result%current(late)/result%current(last))/(result%t(last) - &
                    result%t(late))
                error(i, j) = rate/expected - 1
            end do
        end do
        print '(a, 4es11.3)', &
            'relative error of the decay rate, 40 and 80 cells, elongation 1 and 1.8', error
        ! 0.51 of Braginskii is rounded to two digits
        call check(all(abs(error(2, :)) < 0.01_dp), 'L/R decay')
        call check(all(abs(error(1, :) - error(2, :)) < 1.0e-3_dp), 'convergence')
    end subroutine decay

    subroutine diffusion()
        ! Internal benchmark: the linear current diffusion of milca_current_diffusion at the same
        ! resistivity on the chart of a cylinder with peaked current, without loop voltage at the
        ! edge
        type(quench_plasma_t) :: plasma
        type(quench_geometry_t) :: geometry
        type(quench_result_t) :: result
        type(current_diffusion_t) :: state
        type(cylinder_t) :: eq
        real(dp) :: par(PARAMETERS), time, sigma, error(2), start
        real(dp), allocatable :: enclosed(:)
        integer :: status, i, n
        call pure_hydrogen(plasma, par, 5.0_dp)
        par(PAR_AVALANCHE) = 0
        sigma = 19012*5.0_dp**1.5_dp/(1.00045_dp*coulomb_log(density, 5.0_dp))
        eq = cylinder_t(a=minor, r0=major, profile=8, safety=[1.0_dp, 1.5_dp])
        time = 0.1_dp*mu0*sigma*minor**2
        do i = 1, 2
            n = 25*2**i
            call current_diffusion_build(eq, 1, 5.3_dp, spread(1/sigma, 1, n + 1), spread(0.0_dp, &
                1, n + 1), 0.0_dp, .false., state, status)
            call check(status == 0, 'diffusion')
            call quench_surfaces(state, 1.0_dp, geometry, status)
            call check(status == 0, 'surfaces')
            start = geometry%current; par(PAR_CURRENT) = start
            call current_diffusion_steps(state, time, 400, status)
            enclosed = current_diffusion_enclosed(state)
            call current_quench_run(geometry, plasma, par, time, 1.0e-6_dp, result)
            call check(result%status == QUENCH_OK, 'run')
            error(i) = (result%current(size(result%t)) - enclosed(n + 1))/start
        end do
        print '(a, es11.4, a, f7.4, a, 2es10.2)', 'current', start, ' A decays to', &
            enclosed(n + 1)/start, ', difference to linear diffusion, 50 and 100 cells', error
        call check(abs(geometry%major_radius/major - 1) < 1.0e-6_dp, 'major radius of the averages')
        call check(abs(geometry%field/5.3_dp - 1) < 1.0e-6_dp, 'field of the averages')
        call check(abs(error(2)) < 2.0e-4_dp .and. abs(error(2)) < 0.4_dp*abs(error(1)), &
            'linear diffusion')
    end subroutine diffusion

    subroutine gain()
        ! Complete screening: d ln j_r/dt = k (E - E_c) - loss, so that ln(j_r/seed) =
        ! k (A - E_c t) - loss t holds in every cell with k = e/(m c lnLambda_c sqrt(5 + Z)) of Rosenbluth and Putvinski. For a
        ! small
        ! seed the whole flux of the current is consumed. Uniform current, wall at b:
        ! A = mu0 I/(4 pi) (1 + 2 ln(b/a)) on the axis
        type(quench_plasma_t) :: plasma
        type(quench_geometry_t) :: geometry
        type(quench_result_t) :: result
        real(dp) :: par(PARAMETERS), k, critical, log_c, u(ARGUMENTS), flux, error
        call pure_hydrogen(plasma, par, 5.0_dp)
        par(PAR_SEED) = 1.0e-30_dp; par(PAR_CURRENT) = 5.0e6_dp; par(PAR_LOSS) = 5
        call quench_cylinder(major, minor, 1.0_dp, 1.2_dp, 40, geometry)
        call quench_profile(geometry, 2.0_dp, 0.0_dp)
        call current_quench_run(geometry, plasma, par, 0.4_dp, 1.0e-6_dp, result)
        call check(result%status == QUENCH_OK, 'run')
        log_c = coulomb_log(density, 5.0_dp) + log(mass*light**2/(charge*5))/2
        k = charge/(mass*light*log_c*sqrt(6.0_dp))
        critical = density*charge**3*log_c/(4*pi*eps0**2*mass*light**2)
        error = maxval(abs((log(result%profile/par(PAR_SEED)) + par(PAR_LOSS)*0.4_dp) &
            /(k*(result%a(:40) - critical*0.4_dp)) - 1))
        flux = mu0*par(PAR_CURRENT)/(4*pi)*(1 + 2*log(1.2_dp))
        call local_state(par, 0.0_dp, 5.0_dp, u)
        print '(a, f8.3, a, es10.2, a, 2f8.4)', 'e-folds on the axis', &
            log(result%profile(1)/par(PAR_SEED)), &
            ', largest relative error of the identity', error, ', consumed and released flux', &
            result%a(1), flux
        ! 10 e-folds in steps of relative error 1e-6
        call check(error < 1.0e-4_dp, 'gain')
        ! The half cell next to the axis, h/2 of the flux inside the plasma
        call check(abs(quench_flux(geometry, par(PAR_CURRENT))/flux - 1) < 0.01_dp, 'released flux')
        call check(abs(result%a(1)/flux - 1) < 0.02_dp, 'consumed flux')
        call check(abs(runaway_folds(plasma, u, flux)/(k*flux) - 1) < 1.0e-5_dp, 'e-folds')
        ! Elongation 2 at fixed current: smaller by 2/(kappa + 1/kappa) = 0.8
        k = quench_flux(geometry, 1.0_dp)
        call quench_cylinder(major, minor, 2.0_dp, 1.2_dp, 40, geometry)
        call quench_profile(geometry, 2.0_dp, 0.0_dp)
        call check(abs(quench_flux(geometry, 1.0_dp)/k - 0.8_dp) < 1.0e-12_dp, 'elongation')
    end subroutine gain

    subroutine energy()
        ! Poynting's theorem: Joule heat, work on the runaway electrons and heat of the wall equal
        ! the
        ! loss of magnetic energy, sum of I^2/(2 link) inside and L (I + I_w)^2/2 outside the wall
        type(quench_plasma_t) :: plasma
        type(quench_geometry_t) :: geometry
        type(quench_result_t) :: result
        real(dp) :: par(PARAMETERS), lost, error(2), start(40), final(40), total
        integer :: i, j, n
        n = 40
        call setup(plasma, par)
        par(PAR_SEED) = 1.0e-3_dp; par(PAR_WALL) = 1/0.01_dp
        call quench_cylinder(major, minor, 1.4_dp, 1.1_dp, n, geometry)
        call quench_profile(geometry, 0.41_dp, 1.0_dp)
        do i = 1, 2
            call current_quench_run(geometry, plasma, par, 0.02_dp, 10.0_dp**(-2 - 2*i), result)
            call check(result%status == QUENCH_OK, 'run')
            do j = 1, n
                start(j) = par(PAR_CURRENT)*dot_product(geometry%shape(:j), geometry%area(:j))
                final(j) = start(j) + geometry%link(j)*(result%a(j + 1) - result%a(j))
            end do
            total = start(n) - result%a(n + 1)/geometry%outside
            lost = sum((start**2 - final**2)/(2*geometry%link)) + geometry%outside*(start(n)**2 - &
                total**2)/2
            error(i) = sum(result%energy)/lost - 1
        end do
        print '(a, 3es11.3, a, 2es10.2)', 'heat of plasma, runaway electrons and wall [J/m]', &
            result%energy, ', relative error of the sum, tolerance 1e-4 and 1e-6', error
        call check(all(result%energy > 1.0e-3_dp*lost), 'every share contributes')
        call check(abs(error(2)) < 1.0e-5_dp .and. abs(error(2)) < 0.2_dp*abs(error(1)), 'energy')
    end subroutine energy

    subroutine threshold()
        ! The effective critical field against the direct minimum over p of the field that solves
        ! the
        ! force balance U(p, E) = 0, (21) and (22) of Hesslow et al., PPCF 60, 074010 (2018), whose
        ! closed form (23) they state within 10 %. No growth at and below it
        type(quench_plasma_t) :: plasma
        real(dp) :: par(PARAMETERS), u(ARGUMENTS), rate(RATES), above(RATES), free, effective, &
            direct
        integer :: i
        call setup(plasma, par)
        do i = 1, 3
            par(PAR_IMPURITY) = 10.0_dp**(i - 2)
            call local_state(par, 0.0_dp, 5.0_dp, u)
            call runaway_threshold(plasma, u, free, effective)
            direct = free*minimum_field(plasma, u)
            print '(a, f5.1, a, 3f9.4)', 'n_Z/n_D', par(PAR_IMPURITY), &
                ': critical field of free electrons, effective, direct minimum', free, effective, &
                direct
            call check(abs(effective/direct - 1) < 0.1_dp, 'effective critical field')
            call check(effective > 2*free .or. i == 1, 'bound electrons raise the threshold')
            ! Current density with this field
            u(AT_CURRENT) = 1
            call local_rates(plasma, u, rate)
            u(AT_CURRENT) = 0.999_dp*effective/rate(RATE_FIELD)
            call local_rates(plasma, u, rate)
            u(AT_CURRENT) = u(AT_CURRENT)*1.001_dp/0.999_dp
            call local_rates(plasma, u, above)
            call check(rate(RATE_GROWTH) < 0 .and. above(RATE_GROWTH) > 0, 'sign of the growth')
        end do
    end subroutine threshold

    real(dp) function minimum_field(plasma, u) result(least)
        !! Smallest E/E_c with a root of U, for charge states of neon by their mean
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS)
        real(dp) :: p, low, high, e
        integer :: i, j
        least = huge(1.0_dp)
        do i = 1, 400
            p = 10**(-1 + 3*i/400.0_dp)
            low = 0.5_dp; high = 1000
            do j = 1, 60
                e = (low + high)/2
                if (force(plasma, u, p, e) > 0) then
                    high = e
                else
                    low = e
                end if
            end do
            least = min(least, high)
        end do
    end function minimum_field

    real(dp) function force(plasma, u, p, e)
        type(quench_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: u(ARGUMENTS), p, e
        real(dp) :: z, nz, ne, zeff, lnc, ln_a, ln_i, g, nus, nud, a, brems, syn, bound
        ! Mean charge of neon at 5 eV: 1.91 of the fit
        z = 1.91_dp; nz = u(AT_IMPURITY)
        ne = u(AT_HYDROGEN) + z*nz; zeff = (u(AT_HYDROGEN) + z**2*nz)/ne
        lnc = coulomb_log(ne*density, 5.0_dp) + log(mass*light**2/(5*charge))/2
        bound = plasma%zn - z
        ! Neon 1.91+ between the values of table 1 of J. Plasma Phys. 84, 905840605 and of table A1
        ! of PPCF 60, 074010 for 1+ and 2+
        ln_a = log(100.0_dp) + 0.91_dp*log(90.0_dp/100); ln_i = 8.0_dp - 0.91_dp*0.1_dp
        g = sqrt(1 + p**2)
        nus = 1 + (log(p)/2 + nz/ne*bound*(ln_i - 1 + log(p)))/lnc
        nud = 1 + zeff + (nz/ne*((plasma%zn**2 - z**2)*(ln_a + log(p)) - 2*bound**2/3) + log(p))/lnc
        nus = nus*g**2/p**3; nud = nud*g/p**3
        brems = p/(137.036_dp*lnc)*plasma%zn**2*nz/ne*(0.35_dp + 0.20_dp*log(p))
        syn = u(AT_FIELD)**2/(15.44_dp*lnc*ne)
        a = 2*e/(p*nud)
        force = e/tanh(a) - p*nud/2 - p*nus - brems - syn*p*g*2*(1/(a*tanh(a)) - 1/a**2)
        ! The first two terms are E (coth A - 1/A)
    end function force

    subroutine friction()
        ! Internal benchmark: E_c equals the friction of the relativistic Beliaev-Budker operator
        ! on an
        ! electron at the speed of light, per 4 pi (e^2/(4 pi eps0))^2 n lnLambda/(m c^2)
        type(quench_plasma_t) :: plasma
        real(dp) :: par(PARAMETERS), u(ARGUMENTS), free, effective, d(3, 3), a(3), log_c, unit, &
            force
        call pure_hydrogen(plasma, par, 100.0_dp)
        call local_state(par, 0.0_dp, 100.0_dp, u)
        call runaway_threshold(plasma, u, free, effective)
        call check(effective == free, 'complete screening')
        call juttner_bb_coefficients([0.0_dp, 0.0_dp, 200.0_dp], 100/510998.95_dp, 16, d, a)
        log_c = coulomb_log(density, 100.0_dp) + log(mass*light**2/(charge*100))/2
        unit = 4*pi*(charge**2/(4*pi*eps0))**2*density*log_c/(mass*light**2)
        force = friction_of(a, d)
        print '(a, 2f10.6)', 'critical field and friction [V/m]', free, force*unit/charge
        call check(abs(free*charge/(force*unit) - 1) < 2.0e-3_dp, 'friction at the speed of light')
    end subroutine friction

    pure real(dp) function friction_of(a, d)
        !! The drag -A, the diffusion of a cold background is of order T/(m c^2)
        real(dp), intent(in) :: a(3), d(3, 3)
        friction_of = -a(3) + 0*d(1, 1)
    end function friction_of

    subroutine conversion()
        ! Runaway current of the 15 MA case at 5 eV of table 2 in Hesslow et al., Nucl. Fusion 59,
        ! 084004
        ! (2019): 7.0 MA with neon, 1.1 MA with complete screening. And no runaway electrons without
        ! a source, a slower decay than any avalanche once E has reached the critical field
        type(quench_plasma_t) :: plasma
        type(quench_geometry_t) :: geometry
        type(quench_result_t) :: result
        real(dp) :: par(PARAMETERS), current(2), free, effective, u(ARGUMENTS)
        integer :: i, n
        call setup(plasma, par)
        plasma%hold_temperature = .true.
        call quench_cylinder(major, minor, 1.0_dp, 1.075_dp, 40, geometry)
        call quench_profile(geometry, 2.0_dp, 1.0_dp)
        call current_quench_run(geometry, plasma, par, 0.2_dp, 1.0e-3_dp, result)
        call check(result%status == QUENCH_OK .and. result%output(OUT_RUNAWAY) == 0, 'no source')
        call check(result%current(size(result%t)) < 1.0e-3_dp*par(PAR_CURRENT), 'everything decays')
        par(PAR_SEED) = 1.0e3_dp*charge*light
        do i = 1, 2
            plasma%partial_screening = i == 1
            call current_quench_run(geometry, plasma, par, 0.2_dp, 1.0e-4_dp, result)
            call check(result%status == QUENCH_OK, 'run')
            current(i) = result%output(OUT_RUNAWAY)
            call local_state(par, 0.0_dp, 5.0_dp, u)
            call runaway_threshold(plasma, u, free, effective)
            n = size(result%t)
            print '(a, 2f9.4)', 'late field and critical field [V/m]', &
                result%voltage(n)/(2*pi*major), effective
            ! A plateau of 1 MA decays within the L/R time of the critical field, below that field
            call check(abs(result%voltage(n)/(2*pi*major*effective) - 1) < merge(0.01_dp, 0.2_dp, &
                i == 1), 'field in the plateau')
        end do
        print '(a, 2f7.3, a)', 'runaway current, partial and complete screening', &
            current/1.0e6_dp, ' MA'
        call check(abs(current(1)/7.0e6_dp - 1) < 0.1_dp, 'partial screening')
        call check(abs(current(2)/1.1e6_dp - 1) < 0.15_dp, 'complete screening')
    end subroutine conversion

    subroutine sources()
        ! Shares of the seeds above a critical momentum p: tritium decays by the integral of the
        ! allowed
        ! spectrum, Compton scattering by the Klein-Nishina cross-section integrated over the
        ! angles, both by the midpoint rule here
        type(quench_plasma_t) :: plasma
        real(dp) :: par(PARAMETERS), u(ARGUMENTS), rate(RATES), p, energy, share, cross, x, c, cc, &
            dx, s, z
        integer :: i, k
        integer, parameter :: n = 2000
        call setup(plasma, par)
        call local_state(par, 5.0e5_dp, 8.0_dp, u)
        p = critical_momentum(plasma, u)
        energy = sqrt(1 + p**2) - 1
        share = 0
        do i = 1, n
            x = (i - 0.5_dp)/n
            if (x*18600 > energy*510998.95_dp) share = share + 105/16.0_dp*sqrt(x)*(1 - x)**2/n
        end do
        u(AT_TRITIUM) = 0.5_dp
        call local_rates(plasma, u, rate)
        z = rate(RATE_RUNAWAY)/(charge*light*0.5_dp*density*log(2.0_dp)/(12.32_dp*3.1557e7_dp))
        print '(a, f8.4, a, 2f9.5)', 'critical momentum', p, ', share of the tritium decays', z, &
            share
        call check(abs(z - share) < 2.0e-3_dp .and. share > 0.05_dp, 'tritium')
        u(AT_TRITIUM) = 0; u(AT_PHOTONS) = 1.0e18_dp
        call local_rates(plasma, u, rate)
        cross = 0
        do i = 1, n
            ! Photon energy x m c^2 on a logarithmic grid from the threshold to 100 MeV
            c = (energy + sqrt(energy**2 + 2*energy))/2
            dx = log(100/0.51099895_dp/c)/n; x = c*exp((i - 0.5_dp)*dx)
            cc = 1 - energy/(x*(x - energy))
            s = 0
            do k = 1, 200
                c = -1 + (cc + 1)*(k - 0.5_dp)/200
                z = 1/(1 + x*(1 - c))
                s = s + z**2*(z + 1/z - 1 + c**2)*(cc + 1)/200
            end do
            z = (log(x*0.51099895_dp) + 1.2_dp)/0.8_dp
            cross = cross + s*exp(1 - z - exp(-z))*x*dx
        end do
        ! pi r_0^2, normalisation of the spectrum 5.8577
        cross = cross*pi*(2.8179403e-15_dp)**2/5.8577_dp
        z = rate(RATE_RUNAWAY)/(charge*light*1.0e18_dp*density*(1 + plasma%zn))
        print '(a, 2es11.3)', 'mean Compton cross-section [m^2]', z, cross
        call check(abs(z/cross - 1) < 5.0e-3_dp .and. cross > 1.0e-30_dp, 'Compton')
    end subroutine sources

    subroutine conduction()
        !! Without current and radiation T - 1 eV of hydrogen decays as
        !! exp(-x1^2 g chi t/(3 a^2)), g = (1 + kappa^-2)/2. Along the field lines: flux of a
        !! Maxwellian that streams freely, and Braginskii's 3.16 T tau/m
        type(quench_plasma_t) :: plasma
        type(quench_geometry_t) :: geometry
        type(quench_result_t) :: result
        real(dp) :: par(PARAMETERS), expected, rate, u(ARGUMENTS), k(2), du(2, 3), dpar(2, 2), &
            chi, x, v, tau, error(2)
        real(dp), parameter :: kappa = 1.8_dp, length = 20, wander = 1.0e-3_dp, &
            temperature(2) = [3.0_dp, 3.0e3_dp]
        integer :: i, j, late, last
        call pure_hydrogen(plasma, par, 100.0_dp)
        plasma%hold_temperature = .false.
        par(PAR_CURRENT) = 1; par(PAR_RADIATION) = 0; par(PAR_ACROSS) = 7
        call quench_cylinder(major, minor, kappa, 1.1_dp, 80, geometry)
        call quench_profile(geometry, 2.0_dp, 1.0_dp)
        expected = 2.404825557695773_dp**2*(1 + kappa**(-2))/2*par(PAR_ACROSS)/(3*minor**2)
        call current_quench_run(geometry, plasma, par, 3/expected, 1.0e-5_dp, result)
        call check(result%status == QUENCH_OK, 'run')
        last = size(result%t); late = count(result%t < 2/expected)
        rate = log((result%temperature(late) - 1)/(result%temperature(last) - 1)) &
            /(result%t(last) - result%t(late))
        do i = 1, 2
            call local_state(par, 0.0_dp, temperature(i), u)
            call thermal_conduction(plasma, u, length, wander, 0.0_dp, k, du, dpar)
            if (i == 1) then
                tau = 12*pi**1.5_dp*eps0**2*sqrt(mass)*(charge*temperature(i))**1.5_dp &
                    /(sqrt(2.0_dp)*density*charge**4*coulomb_log(density, temperature(i)))
                chi = 3.16_dp*charge*temperature(i)*tau/mass
            else
                ! Energy (E - 2 T)^2/T^2 of the flux v_par length f, with energy E = v^2 and v_par
                ! from the angle, both in thermal units
                v = sqrt(2*charge*temperature(i)/mass); chi = 0
                do j = 1, 20000
                    x = 6*(j - 0.5_dp)/20000
                    chi = chi + 6.0_dp/20000*2/sqrt(pi)*x**3*exp(-x**2)*(x**2 - 2)**2*v*length
                end do
            end if
            error(i) = k(1)/(density*charge*wander**2*chi) - 1
        end do
        print '(a, es11.3, a, 2es11.3)', 'relative error of the cooling', rate/expected - 1, &
            ', of the collisional and free diffusivity', error
        call check(abs(rate/expected - 1) < 0.01_dp, 'cooling')
        call check(all(abs(error) < 0.05_dp), 'field lines')
    end subroutine conduction

    subroutine derivative()
        ! Outputs of the discrete equations with the same time steps, central differences
        type(quench_plasma_t) :: plasma
        type(quench_geometry_t) :: geometry
        type(quench_result_t) :: result, plus, minus
        real(dp) :: par(PARAMETERS), changed(PARAMETERS), step, difference, error, largest
        integer :: k, i
        call setup(plasma, par)
        par(PAR_TRITIUM) = 0.5_dp; par(PAR_PHOTONS) = 1.0e18_dp; par(PAR_DREICER) = 1
        par(PAR_SEED) = 1.0e-4_dp; par(PAR_WALL) = 20; par(PAR_LOSS) = 100
        par(PAR_STOCHASTIC) = 3.0e-3_dp; par(PAR_ACROSS) = 10
        call quench_cylinder(major, minor, 1.4_dp, 1.1_dp, 16, geometry)
        call quench_profile(geometry, 0.41_dp, 1.0_dp)
        call current_quench_run(geometry, plasma, par, 0.05_dp, 1.0e-3_dp, result)
        call check(result%status == QUENCH_OK .and. result%output(OUT_TIME) > 0, 'run')
        largest = 0
        do k = 1, PARAMETERS
            step = 1.0e-4_dp*par(k); changed = par
            changed(k) = par(k) + step
            call current_quench_run(geometry, plasma, changed, 0.05_dp, 1.0e-3_dp, plus, &
                result%steps)
            changed(k) = par(k) - step
            call current_quench_run(geometry, plasma, changed, 0.05_dp, 1.0e-3_dp, minus, &
                result%steps)
            do i = 1, OUTPUTS
                difference = (plus%output(i) - minus%output(i))/(2*step)
                error = abs(result%gradient(i, k) - difference)*par(k)/result%output(i)
                largest = max(largest, error)
                call check(error < 1.0e-6_dp, 'derivative')
            end do
        end do
        print '(a, es10.2)', 'largest error of a logarithmic derivative', largest
        call check(all(maxval(abs(result%gradient), 1) > 0), 'every parameter matters')
    end subroutine derivative

    subroutine surfaces()
        ! The symmetry enters only through surface averages: a helically twisted 3D chart of a
        ! cylinder
        ! gives the quench of the cylinder, and one field period that of the whole torus
        type(cylinder_t) :: plain
        type(twisted_t) :: twisted
        type(rippled_t) :: rippled
        type(quench_result_t) :: first, second
        plain = cylinder_t(a=minor, r0=major, profile=8, safety=[1.2_dp, 1.5_dp])
        twisted%a = minor; twisted%r0 = major; twisted%profile = 8; twisted%safety = [1.2_dp, &
            1.5_dp]
        twisted%k = 0.2_dp; twisted%nper = 2
        call quench_of(plain, 1, 5.3_dp, first)
        call quench_of(twisted, 2, 5.3_dp, second)
        print '(a, 2es13.5)', 'runaway current, cylinder and its 3D chart', &
            first%output(OUT_RUNAWAY), &
            second%output(OUT_RUNAWAY)
        call check(first%output(OUT_RUNAWAY) > 1.0e5_dp, 'runaway electrons')
        call check(all(abs(second%output/first%output - 1) < 1.0e-6_dp), '3D chart')
        call quench_of(rippled, 1, 3.0_dp, first)
        call quench_of(rippled, 2, 3.0_dp, second)
        print '(a, 2es13.5)', 'whole torus and one field period', first%output(OUT_VOLTAGE), &
            second%output(OUT_VOLTAGE)
        call check(first%output(OUT_VOLTAGE) > 1, 'quench')
        call check(all(abs(second%output - first%output) <= 1.0e-6_dp*abs(first%output)), &
            'field period')
    end subroutine surfaces

    subroutine quench_of(eq, periods, unit, result)
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: periods
        real(dp), intent(in) :: unit
        type(quench_result_t), intent(out) :: result
        type(quench_plasma_t) :: plasma
        type(quench_geometry_t) :: geometry
        type(current_diffusion_t) :: state
        real(dp) :: par(PARAMETERS)
        integer :: status
        integer, parameter :: n = 20
        call setup(plasma, par)
        par(PAR_SEED) = 1.0e-3_dp
        call current_diffusion_build(eq, periods, unit, spread(1.0_dp, 1, n + 1), spread(0.0_dp, &
            1, n + 1), 0.0_dp, .true., state, status)
        call check(status == 0, 'averages')
        call quench_surfaces(state, 1.1_dp, geometry, status)
        call check(status == 0 .and. abs(geometry%current) > 0, 'surfaces')
        par(PAR_CURRENT) = abs(geometry%current); par(PAR_FIELD) = geometry%field
        call current_quench_run(geometry, plasma, par, 0.05_dp, 1.0e-3_dp, result)
        call check(result%status == QUENCH_OK, 'run')
    end subroutine quench_of
end program test_current_quench
