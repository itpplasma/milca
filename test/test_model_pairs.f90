program test_model_pairs
    !! Pairs of models in the range where both hold (docs/verification-chain.md). The deviations
    !! and their explanation are in knowledge/verification.nml.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_surface_t
    use milca_current_drive, only: drive_response_t, drive_response
    use milca_bootstrap_leaves, only: bootstrap_conductivity
    use milca_bootstrap_current, only: bootstrap_plasma_t, bootstrap_surface_t, &
        bootstrap_parallel, neoclassical_conductivity
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_ion
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_t, collop_make_grid, &
        collop_build, COLLOP_FULL, COLLOP_TEST_PARTICLE
    use milca_dk_mono, only: mono_coefficients_t, mono_coefficients_3d, MONO_OK
    use milca_dk_surface, only: surface_coefficients, surface_transport, surface_fluxes, SURFACE_OK
    use fortnum_quadrature, only: gauss_legendre
    use milca_fusion_reactivity_leaves, only: bosch_hale_reactivity
    use milca_orbit_wells, only: well_t, orbit_wells_find, orbit_well_integrals
    use milca_plasma_closures, only: bremsstrahlung
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, profile_observables, inputs, observables
    use milca_qed_bremsstrahlung, only: nucleus_thermal_power, electron_energy_radiated
    use milca_qed_thermal, only: pair_energy_rate
    use milca_runaway_kinetics, only: runaway_surface_t, runaway_kinetics_t, kinetic_medium_t, &
        runaway_rates_t, runaway_surface, kinetics_build, kinetics_medium, kinetics_rates
    use milca_runaway_rates
    use milca_wells_ripple, only: wells_eps_eff
    implicit none
    save
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837e-31_dp, &
        amu = 1.66053907e-27_dp, light = 299792458.0_dp
    character(16) :: which
    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
    call get_command_argument(1, which)
    select case (which)
    case ('similarity'); call similarity()
    case ('fusion'); call fusion()
    case ('alpha'); call alpha()
    case ('radiation'); call radiation()
    case ('orbits'); call orbits()
    case ('current'); call current()
    case ('ripple'); call ripple()
    case ('avalanche'); call avalanche()
    case ('resistance'); call resistance()
    case default; error stop 'unknown case'
    end select
contains
    subroutine machine(length, field, density, temperature, model, time)
        !! B tau_E of a plasma whose length, field, density and temperature are the given multiples
        !! of those of a reference. The heat density follows n T/tau with tau B = const.
        real(dp), intent(in) :: length, field, density, temperature
        type(profile_model_t), intent(in) :: model
        real(dp), intent(out) :: time
        type(profile_geometry_t) :: g
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: value(observables), change(observables, inputs), power
        integer, parameter :: n = 40
        call geometry_ellipse(3*length, length, 1.6_dp, 2.5_dp*field, [1.0_dp, -0.7_dp], n, &
            0.9_dp, g)
        ! Gyro-Bohm: 1/tau = chi/length^2 with chi of T^1.5/(B^2 length)
        power = density*temperature**2.5_dp/(field**2*length**3)
        allocate (input%heat_e(0:n), input%heat_i(0:n), input%loss(0:n), source=0.0_dp)
        input%heat_e = 2.0e5_dp*power*exp(-(g%rho/0.4_dp)**2); input%heat_i = input%heat_e/2
        allocate (input%density(0:n)); input%density = 5.0e19_dp*density*(1 - 0.5_dp*g%rho**2)
        input%edge_te = 500*temperature; input%edge_ti = 400*temperature
        call profile_solve(g, model, input, 3.0e3_dp*temperature, state)
        if (state%status /= 0) error stop 'no steady state'
        call profile_observables(g, model, input, state, value, change)
        time = value(7)*2.5_dp*field
    end subroutine machine

    subroutine similarity()
        !! Plasmas with equal rho_*, beta, nu_* and shape have the same B tau_E
        !! At constant beta and nu_*, B tau_E falls with rho_*^-3 for gyro-Bohm transport and with
        !! rho_*^-2.69 for IPB98(y,2).
        type(profile_model_t) :: model
        real(dp) :: a, b, exact, mu, slope, law
        real(dp), parameter :: scale = 2
        model%bremsstrahlung = 0; model%ripple = 1.0e-3_dp
        call machine(1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, model, a)
        call machine(scale, scale**(-1.25_dp), scale**(-2), scale**(-0.5_dp), model, b)
        print '(a, 3f12.6)', 'B tau_E of similar plasmas and ratio ', a, b, b/a
        if (abs(b/a - 1) > 1.0e-3_dp) error stop 'similar plasmas'
        ! The Coulomb logarithm of the ions, near 17, grows by ln(2)/4 and raises the axisymmetric
        ! collisional loss in proportion
        model = profile_model_t(bremsstrahlung=0, stiffness_i=0, stiffness_e=0, residual_i=0, &
            residual_e=0, exchange=1.0e4_dp)
        call machine(1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, model, a)
        call machine(scale, scale**(-1.25_dp), scale**(-2), scale**(-0.5_dp), model, b)
        print '(a, 3f12.6)', 'collisions alone ', a, b, b/a
        if (abs(1 - b/a - log(scale)/4/17) > 0.004_dp) error stop 'similar collisional plasmas'
        model = profile_model_t(bremsstrahlung=0)
        model%axisymmetric = 0; model%ripple = 0; model%exchange = 0
        call machine(1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, model, a)
        call machine(scale, scale**(-1.25_dp), scale**(-2), scale**(-0.5_dp), model, b)
        exact = b/a - 1
        print '(a, es10.2)', 'without collisions ', exact
        if (abs(exact) > 1.0e-9_dp) error stop 'similar plasmas without collisions'
        model = profile_model_t(bremsstrahlung=0)
        mu = 1.1_dp
        call machine(1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, model, a)
        call machine(1.0_dp, mu, mu**(4.0_dp/3), mu**(2.0_dp/3), model, b)
        slope = -1.5_dp*log(b/a)/log(mu)
        ! IPB98(y,2): I^0.93 B^0.15 n^0.41 P^-0.69 with I of B and P of n T/tau
        law = -1.5_dp*(1 + (0.93_dp + 0.15_dp + 0.41_dp*4/3 - 0.69_dp*2)/(1 - 0.69_dp))
        print '(a, 2f9.4)', 'exponent of rho_*, solver and IPB98(y,2) ', slope, law
        if (abs(slope + 3) > 0.03_dp) error stop 'gyro-Bohm'
        if (abs(slope/law - 1) > 0.13_dp) error stop 'scaling law'
    end subroutine similarity

    subroutine fusion()
        !! 0-D fusion power, 1/16 (<sigma v>/T^2) E V <p>^2 F with F = <p^2>/<p>^2, against the
        !! profiles. The reactivity over T^2 is taken at the temperature averaged with p^2.
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        real(dp) :: value(observables), change(observables, inputs), volume, mean, square, hot, &
            rate, power, ratio(3), edge
        real(dp), allocatable :: p(:), t(:)
        integer, parameter :: n = 40
        integer :: k
        model%fuel = 1; model%bremsstrahlung = 0; model%exchange = 1.0e3_dp
        do k = 1, 3
            call geometry_ellipse(6.2_dp, 2.0_dp, 1.7_dp, 5.3_dp, [1.0_dp, -0.7_dp], n, 0.9_dp, g)
            if (allocated(input%loss)) deallocate (input%loss, input%density, input%heat_e, &
                input%heat_i)
            allocate (input%loss(0:n), source=0.0_dp)
            allocate (input%density(0:n), source=1.0e20_dp)
            allocate (input%heat_e(0:n), input%heat_i(0:n))
            input%heat_e = 2.0e4_dp*4**(k - 1)*exp(-(g%rho/0.4_dp)**2)
            input%heat_i = input%heat_e
            edge = 2.0e3_dp*k; input%edge_te = edge; input%edge_ti = edge
            call profile_solve(g, model, input, 1.0e4_dp, state)
            if (state%status /= 0) error stop 'no steady state'
            call profile_observables(g, model, input, state, value, change)
            t = exp(state%u(2, :)); p = 2*qe*input%density*t
            volume = sum(g%volume)
            mean = sum(g%volume*p)/volume; square = sum(g%volume*p**2)/volume
            hot = sum(g%volume*p**2*t)/sum(g%volume*p**2)
            ! Bosch and Hale 1992, table VII, cm^3/s
            call bosch_hale_reactivity(hot/1000, 1.17302e-9_dp, 1.51361e-2_dp, 7.51886e-2_dp, &
                4.60643e-3_dp, 1.35e-2_dp, -1.0675e-4_dp, 1.366e-5_dp, 34.3827_dp, 1124656.0_dp, &
                rate)
            power = 1.0e-6_dp*rate/(qe*hot)**2*17.59e6_dp*qe*volume*mean**2*(square/mean**2)/16
            ratio(k) = power/value(5)
            print '(a, f7.2, a, f8.4)', 'T_i [keV] ', hot/1000, &
                ', 0-D over profile fusion power ', ratio(k)
        end do
        if (any(abs(ratio - 1) > 0.12_dp)) error stop 'fusion power'
    end subroutine fusion

    subroutine alpha()
        !! Share of the alpha power to the ions in the profile solver against the friction on
        !! Maxwellian electrons and on ions at rest, int F_i/(F_i + F_e) dE from 0 to the birth energy
        use milca_profile_transport, only: node_power
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        real(dp), parameter :: birth = 3.52e6_dp, helium = 4.0015_dp, eps0 = 8.8541878128e-12_dp, &
            hbar = 1.054571817e-34_dp, n = 1.0e20_dp, zero(inputs) = 0
        real(dp), parameter :: charges(3) = [1, 1, 6], masses(3) = [2.0141_dp, 3.0160_dp, 12.0_dp]
        integer, parameter :: m = 4000
        real(dp) :: t, zeff, density(3), power(2), up(2), down(2), dpower(2), unused(2), all, other, &
            dark, ddark, share, speed, y, lne, lni, friction(3), electrons, error, slope, step
        integer :: i, j, k, l
        allocate (input%heat_e(0:0), input%heat_i(0:0), input%loss(0:0), source=0.0_dp)
        model%fuel = 1; model%exchange = 0; model%bremsstrahlung = 0
        error = 0
        do l = 1, 2
            zeff = l
            model%zeff = zeff
            density(3) = (zeff - 1)/30
            density(:2) = (1 - 6*density(3))/2
            do i = 1, 3
                t = 5.0e3_dp*2**(i - 1)
                call node_power(g, model, input, 0, [t, t, n], [0.0_dp, 0.0_dp, 0.0_dp], zero, power, &
                    dpower, all, other, dark, ddark)
                share = 0
                do k = 1, m
                    speed = sqrt(2*(k - 0.5_dp)/m*birth*qe/(helium*amu))
                    y = speed/sqrt(2*t*qe/me)
                    ! Coulomb logarithms of the NRL formulary
                    lne = 24 - log(sqrt(n*1.0e-6_dp)/t)
                    do j = 1, 3
                        associate (mu => helium*masses(j)/(helium + masses(j))*amu)
                            lni = log(sqrt(eps0*t/(n*qe))/max(2*charges(j)*qe**2/(4*pi*eps0*mu &
                                *speed**2), hbar/(2*mu*speed)))
                        end associate
                        friction(j) = density(j)*charges(j)**2*lni/(masses(j)*amu)
                    end do
                    electrons = lne/me*(erf(y) - 2*y/sqrt(pi)*exp(-y**2))
                    share = share + sum(friction)/(sum(friction) + electrons)/m
                end do
                print '(a, f4.1, a, f6.1, a, 2f8.4)', 'Z_eff ', zeff, ', T_e [keV] ', t/1000, &
                    ', share to the ions ', power(2)/all, share
                error = max(error, abs(power(2)/all/share - 1))
                ! Derivative in T_e
                step = 1.0e-4_dp*t
                call node_power(g, model, input, 0, [t + step, t, n], [0.0_dp, 0.0_dp, 0.0_dp], zero, &
                    up, unused, all, other, dark, ddark)
                call node_power(g, model, input, 0, [t - step, t, n], [0.0_dp, 0.0_dp, 0.0_dp], zero, &
                    down, unused, all, other, dark, ddark)
                call node_power(g, model, input, 0, [t, t, n], [1.0_dp, 0.0_dp, 0.0_dp], zero, power, &
                    dpower, all, other, dark, ddark)
                slope = (up(2) - down(2))/(2*step)
                if (abs(dpower(2)/slope - 1) > 1.0e-6_dp) error stop 'derivative of the ion heating'
            end do
        end do
        print '(a, es10.2)', 'largest deviation of the share ', error
        if (error > 0.03_dp) error stop 'alpha heating of ions'
    end subroutine alpha

    subroutine radiation()
        !! Bremsstrahlung law of the profile solver against Bethe-Heitler cross sections and
        !! electron-electron collisions, both averaged over relativistic Maxwellians
        real(dp), parameter :: unit = 7.2973525693e-3_dp*2.8179403262e-15_dp**2*me*light**3, &
            rest = me*light**2/(1.0e3_dp*qe), step = 1.0e-4_dp
        real(dp), parameter :: t(4) = [1.25_dp, 10.0_dp, 12.0_dp, 20.0_dp]
        real(dp) :: all, slope, between, at_ions(size(t)), pairs(size(t)), unused, up, down
        integer :: i
        !$omp parallel do schedule(dynamic)
        do i = 1, size(t)
            at_ions(i) = nucleus_thermal_power(t(i)/rest, 16, 10, 10, 40.0_dp)*unit
            pairs(i) = 0.5_dp*pair_energy_rate(t(i)/rest, 12, radiated)*unit
        end do
        do i = 1, size(t)
            call bremsstrahlung(1.0e3_dp*t(i), 1.0_dp, all, slope)
            call bremsstrahlung(1.0e3_dp*t(i), 0.0_dp, between, unused)
            call bremsstrahlung(1.0e3_dp*t(i)*(1 + step), 1.0_dp, up, unused)
            call bremsstrahlung(1.0e3_dp*t(i)*(1 - step), 1.0_dp, down, unused)
            print '(a, f6.2, a, 2es13.5, a, 2f9.5)', 'T_e [keV] ', t(i), &
                ', at ions and between electrons [W m^3] ', at_ions(i), pairs(i), ', law over them ', &
                (all - between)/at_ions(i), between/pairs(i)
            if (abs((all - between)/at_ions(i) - 1) > 0.003_dp) error stop 'at ions'
            ! The fit deviates by 2.5 % at 20 keV, the quadrature by 0.3 %. Of the total: 0.2 %
            if (abs(between/pairs(i) - 1) > 0.03_dp) error stop 'between electrons'
            ! Error step^2/6 of the third derivative
            if (abs((up - down)/(2.0e3_dp*t(i)*step)/slope - 1) > 1.0e-7_dp) error stop 'slope'
        end do
    end subroutine radiation

    real(dp) function radiated(s)
        real(dp), intent(in) :: s
        radiated = electron_energy_radiated(s, 8)
    end function radiated

    subroutine orbits()
        !! Trapped particles in |B|(theta - N phi) and in the tokamak with iota - N and G + N I
        type(boozer_surface_t) :: helical, tokamak
        type(well_t), allocatable :: a(:), b(:)
        real(dp), parameter :: field = 2, iota = 0.63_dp, g = 6, i0 = 0.2_dp
        integer, parameter :: n = 4
        real(dp) :: eta, error(3)
        integer :: k
        call circular(helical, iota, g, i0, field*[1.0_dp, -0.08_dp, 0.02_dp], &
            [0, 1, 2], [0, n, 2*n])
        call circular(tokamak, iota - n, g + n*i0, i0, field*[1.0_dp, -0.08_dp, 0.02_dp], &
            [0, 1, 2], [0, 0, 0])
        error = 0
        do k = 1, 3
            eta = 1/(field*(0.95_dp + 0.04_dp*k))
            call orbit_wells_find(helical, 0.0_dp, eta, -0.3_dp*pi, 0.9_dp*pi, 1024, a)
            call orbit_wells_find(tokamak, 0.0_dp, eta, -pi, pi, 1024, b)
            if (size(a) < 1 .or. size(b) < 1) error stop 'no wells'
            call orbit_well_integrals(helical, 0.0_dp, eta, 256, a(1))
            call orbit_well_integrals(tokamak, 0.0_dp, eta, 256, b(1))
            print '(a, 4f12.6)', 'bounce length and action [m] ', a(1)%tau_hat, b(1)%tau_hat, &
                a(1)%action_hat, b(1)%action_hat
            error(k) = max(abs(a(1)%tau_hat/b(1)%tau_hat + 1), &
                abs(a(1)%action_hat/b(1)%action_hat + 1))
        end do
        print '(a, 3es10.2)', 'deviations ', error
        if (any(error > 1.0e-9_dp)) error stop 'isomorphic tokamak'
    end subroutine orbits

    subroutine circular(surface, iota, g, i, b, m, n)
        !! Circular torus with the given harmonics of |B|
        type(boozer_surface_t), intent(out) :: surface
        real(dp), intent(in) :: iota, g, i, b(:)
        integer, intent(in) :: m(:), n(:)
        real(dp) :: zero(size(b))
        zero = 0
        surface%s = 0.5_dp; surface%iota = iota; surface%g_cov = g; surface%i_cov = i
        surface%psi_prime = b(1)*0.125_dp; surface%nper = 1; surface%chart = 1
        surface%m = m; surface%n = n; surface%bmn = b
        surface%rmn = zero; surface%zmn = zero; surface%rmn_s = zero; surface%zmn_s = zero
        surface%rmn(1) = 3
        where (m == 1 .and. n == 0)
            surface%rmn = 0.5_dp*sqrt(0.5_dp); surface%zmn = surface%rmn
            surface%rmn_s = surface%rmn; surface%zmn_s = surface%rmn
        end where
        surface%vmn = zero; surface%vmn_s = zero; surface%bmn_s = zero
        surface%rma = zero; surface%zma = zero; surface%vma = zero; surface%bma = zero
        surface%rma_s = zero; surface%zma_s = zero; surface%vma_s = zero; surface%bma_s = zero
    end subroutine circular

    subroutine drift_kinetics(eps, n, nt, legendre, o, plasma, jb, sigma, nue)
        !! Bootstrap current <j . B> and conductivity <j . B>/<E . B> of a circular surface with
        !! ions and electrons at 2 keV
        real(dp), intent(in) :: eps, n
        integer, intent(in) :: nt, legendre
        type(bootstrap_surface_t), intent(out) :: o
        type(bootstrap_plasma_t), intent(out) :: plasma
        real(dp), intent(out) :: jb, sigma, nue
        real(dp), parameter :: iota = 0.7_dp, g = 6, field = 2, te = 2.0e3_dp, psi_s = 0.25_dp
        real(dp) :: b(nt, 1), d(2, 2, 3, 3), b0, q, ig, kappa, lne, lni, i0, flow(2), unused(2), &
            more(2)
        type(collop_species_t) :: species(2)
        type(collop_grid_t) :: grid
        integer :: i, its, status
        i0 = iota*g*eps**2
        b(:, 1) = field/(1 + eps*cos([(2*pi*(i - 1)/nt, i=1, nt)]))
        call averages(b(:, 1), o)
        o%s = 0.5_dp; o%psi_s = psi_s; o%iota = iota; o%g = g; o%i = i0
        call surface_coefficients(b, iota, g, i0, b0, q, ig, kappa, status)
        call collop_make_grid(5.0_dp, 6, 5, grid, status)
        plasma = bootstrap_plasma_t(n*[1.25_dp, -0.5_dp], te*[1.4_dp, -0.8_dp], &
            te*[1.4_dp, -0.8_dp], 1.0_dp, 0)
        call coulomb_electron(n, te, lne)
        call coulomb_ion(n, te, 1.0_dp, lni)
        species = [collop_species_t(me, -1.0_dp, n, qe*te), &
            collop_species_t(2.014_dp*amu, 1.0_dp, n, qe*te)]
        call surface_transport(b, 1, q, ig, kappa, species, reshape([lne, lne, lne, lni], &
            [2, 2]), grid, COLLOP_FULL, legendre, d, its, status)
        if (status /= SURFACE_OK) error stop 'drift kinetics'
        call surface_fluxes(d, q, ig, species, -0.5_dp/psi_s*[1.0_dp, 1.0_dp], &
            -0.8_dp/psi_s*[1.0_dp, 1.0_dp], 0.0_dp, 0.0_dp, unused, more, flow, status)
        jb = b0*qe*n*(flow(2) - flow(1))
        ! E . B = field b^2: <j . B>/<E . B>
        call surface_fluxes(d, q, ig, species, [0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp], 0.0_dp, &
            1.0_dp, unused, more, flow, status)
        sigma = qe*n*(flow(2) - flow(1))/(o%b2/b0**2)
        nue = 6.921e-18_dp*(g + iota*i0)/iota*o%inverse*n*lne/te**2/o%eps**1.5_dp
    end subroutine drift_kinetics

    subroutine current()
        !! Bootstrap current and conductivity of the fitted formulas against the drift-kinetic
        !! equation from the banana to the Pfirsch-Schlueter regime of electrons
        integer, parameter :: points = 3
        real(dp) :: jb, sigma, ratio(points, 2), nue
        type(bootstrap_plasma_t) :: plasma
        type(bootstrap_surface_t) :: o
        integer :: k
        do k = 1, points
            call drift_kinetics(0.15_dp, 3.0e19_dp*10.0_dp**(0.75_dp*(k - 1)), 33, 60, o, &
                plasma, jb, sigma, nue)
            ratio(k, 1) = bootstrap_parallel(o, plasma, 1)/jb
            ratio(k, 2) = neoclassical_conductivity(o, plasma, 1)/sigma
            print '(a, es9.2, a, 2es11.3, 2f8.4)', 'nu_e* ', nue, &
                ', <j.B>, sigma and formulas over them ', jb, sigma, ratio(k, :)
        end do
        if (any(abs(ratio(:2, 1) - 1) > 0.03_dp)) error stop 'bootstrap current'
        if (any(abs(ratio(:, 2) - 1) > 0.04_dp)) error stop 'conductivity'
        ! The fit falls behind the solver beyond nu_e* = 1 (docs/verification-chain.md)
        if (abs(ratio(3, 1) - 1) > 0.12_dp) error stop 'bootstrap current at high collisionality'
    end subroutine current

    subroutine averages(b, o)
        !! Flux-surface averages in Boozer angles, weight 1/B^2, and the trapped fraction
        real(dp), intent(in) :: b(:)
        type(bootstrap_surface_t), intent(inout) :: o
        real(dp) :: total, lambda, top
        integer, parameter :: m = 20000
        integer :: k
        top = maxval(b)
        o%b2 = size(b)/sum(1/b**2); o%inverse = sum(1/b**3)/sum(1/b**2)
        o%eps = (top - minval(b))/(top + minval(b)); o%top = top
        total = 0
        do k = 1, m
            ! lambda = (1 - x^2)/top
            lambda = (1 - ((k - 0.5_dp)/m)**2)/top
            total = total + 2*(k - 0.5_dp)/m/top*lambda/m*sum(1/b**2)/sum(sqrt(1 - lambda*b)/b**2)
        end do
        o%trapped = 1 - 0.75_dp*o%b2*total
    end subroutine averages

    subroutine ripple()
        !! Radial diffusion of trapped particles without electric field: the line integral of the
        !! wells gives the limit nu -> 0 of the drift-kinetic coefficient,
        !!     D11 = 4 (2 eps_eff)^1.5/(9 pi nu) (r iota/(2 r0^2))^2
        !! in the units of milca_dk_mono (v = 1, G/Omega_0 = 1).
        real(dp), parameter :: iota = 0.63_dp, r0 = 3, r = 0.5_dp*sqrt(0.5_dp), field = 2, &
            helical(2) = [0.05_dp, 0.10_dp], rate(2) = [2.5e-4_dp, 6.25e-5_dp]
        integer, parameter :: nt = 21, nz = 21, legendre = 160
        type(boozer_surface_t) :: surface
        type(mono_coefficients_t) :: c
        real(dp) :: b(nt, nz), eps, eps32, limit, ratio(2)
        integer :: i, j, k, status
        eps = r/r0
        do j = 1, 2
            call circular(surface, iota, field*r0, 0.0_dp, field*[1.0_dp, -helical(j), -eps], &
                [0, 1, 1], [0, 4, 0])
            call wells_eps_eff(surface, r0, field, 0.3_dp, 60, 8, 16, 32, eps32, status)
            do k = 1, nz
                do i = 1, nt
                    b(i, k) = 1 - eps*cos(2*pi*(i - 1)/nt) &
                        - helical(j)*cos(2*pi*(i - 1)/nt - 2*pi*(k - 1)/nz)
                end do
            end do
            limit = 4*2**1.5_dp*eps32/(9*pi)*(r*iota/(2*r0**2))**2
            do k = 1, 2
                call mono_coefficients_3d(b, 4, 1/iota, 0.0_dp, iota/r0, rate(k), legendre, c, &
                    status)
                if (status /= MONO_OK) error stop 'drift kinetics'
                ratio(k) = abs(c%d11)*rate(k)/limit
            end do
            print '(a, f6.3, a, f8.5, a, 3f8.4)', 'helical ripple ', helical(j), ', effective ', &
                eps32**(2.0_dp/3), ', nu D11 over the limit ', ratio, 2*ratio(2) - ratio(1)
            ! The layer at the trapping boundary adds a term in sqrt(nu)
            if (abs(2*ratio(2) - ratio(1) - 1) > 0.10_dp) error stop 'effective ripple'
        end do
    end subroutine ripple

    subroutine avalanche()
        !! Growth of the runaway electrons in the current quench over that of the kinetic equation:
        !! 5 eV, 1e20 m^-3 of deuterium, without and with 1e20 m^-3 of neon, 5.3 T
        real(dp), parameter :: over(4) = [1.2_dp, 2.0_dp, 5.0_dp, 20.0_dp], neon(2) = [1e-4_dp, &
            1.0_dp]
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: kinetic
        type(quench_plasma_t) :: plasma
        real(dp) :: u(ARGUMENTS), law(RATE_GROWTH), free, effective, ratio(size(over), 2)
        integer :: i, k, status
        call quench_plasma_build('Ne', 1.0e19_dp, plasma, status)
        if (status /= 0) error stop 'neon'
        call runaway_surface([1.0_dp], [1.0_dp], 0.003_dp, 1, surface)
        call kinetics_build(surface, 5.0_dp, 5.0_dp, 20.0_dp, 1, grid)
        do k = 1, 2
            u = 1
            u([AT_RUNAWAY, AT_TRITIUM, AT_PHOTONS, AT_DREICER]) = 0
            u(AT_TEMPERATURE) = log(5.0_dp); u(AT_IMPURITY) = neon(k); u(AT_FIELD) = 5.3_dp
            call runaway_threshold(plasma, u, free, effective)
            do i = 1, size(over)
                call kinetics_rates(grid, kinetics_medium(plasma, u), effective/free*over(i), &
                    kinetic)
                u(AT_CURRENT) = 1
                call local_rates(plasma, u, law)
                u(AT_CURRENT) = over(i)*effective/law(RATE_FIELD)
                call local_rates(plasma, u, law)
                ratio(i, k) = law(RATE_GROWTH)*me*light/(qe*free)/kinetic%growth
            end do
            print '(a, es8.1, a, 4f8.4)', 'n_Ne/n_D ', neon(k), ', law over kinetic growth ', &
                ratio(:, k)
        end do
        ! The law is low in hydrogen (docs/runaway-kinetics.md#results). Without its term near the
        ! critical field the ratios at 1.2 are 0.29 and 0.41
        if (any(abs(ratio(:, 2) - 1) > 0.2_dp)) error stop 'avalanche with neon'
        if (any(abs(ratio(:, 1) - 1) > 0.3_dp)) error stop 'avalanche'
    end subroutine avalanche

    subroutine resistance()
        !! Conductivity without collisions of trapped electrons over that without trapped ones, for
        !! Z = 1 and a constant Coulomb logarithm: relativistic kinetic equation averaged over the
        !! orbits, the same with the collision operator of the drift-kinetic solver, response of the
        !! driven current, fitted formula, and the drift-kinetic solver extrapolated in the square
        !! root of the collision frequency
        integer, parameter :: n = 64, degrees = 11
        real(dp), parameter :: eps(3) = [0.03_dp, 0.1_dp, 0.3_dp], te = 10
        type(runaway_surface_t) :: surface
        type(runaway_kinetics_t) :: grid
        type(runaway_rates_t) :: rates
        type(bootstrap_surface_t) :: o
        type(kinetic_medium_t) :: medium
        type(bootstrap_plasma_t) :: none
        type(drive_response_t) :: response, every
        real(dp) :: b(n), straight, fitted, uniform, ratio(size(eps), 3), jb, sigma(2), nue(2), &
            limit
        integer :: i, k
        medium%theta = te*qe/(me*light**2); medium%ne = 1
        medium%lam0 = 1.0e6_dp; medium%lamc = medium%lam0
        do k = 0, size(eps)
            b = 1
            if (k > 0) b = 1/(1 + eps(k)*cos([(2*pi*(i - 0.5_dp)/n, i=1, n)]))
            call runaway_surface(b, 1/b**2, 0.03_dp, 2, surface)
            call kinetics_build(surface, te, te, 0.1_dp, 2, grid)
            call kinetics_rates(grid, medium, 1.0e-5_dp/medium%theta, rates)
            call drive_response(b, 1/b**2, medium%theta, 1.0_dp, 24, 5, 3, response)
            call drive_response(b, 1/b**2, medium%theta, 1.0_dp, 24, 5, (degrees + 1)/2, every)
            if (k == 0) then
                straight = rates%current; uniform = response%conductivity
                cycle
            end if
            call averages(b, o)
            call bootstrap_conductivity(o%trapped, 0.0_dp, 1.0_dp, 0.0_dp, fitted)
            ratio(k, :) = [rates%current/straight, banana(b/maxval(b), 1), &
                banana(b/maxval(b), degrees)]
            print '(a, f7.4, a, f8.5, a, 2f8.5, a, f7.4)', 'trapped fraction ', o%trapped, &
                ', conductivity ', ratio(k, 1), ', full operator with degree 1, all ', &
                ratio(k, 2:), ', formula ', fitted
            ! Both have the momentum returned in the first Legendre degree
            if (abs(ratio(k, 1)/ratio(k, 2) - 1) > 1.0e-3_dp) error stop 'two operators'
            if (abs(ratio(k, 1)/ratio(k, 3) - 1) > 0.03_dp) error stop 'higher degrees'
            print '(a, 2f8.5)', 'response of the driven current with degrees to 5 and to 11 ', &
                response%conductivity/uniform, every%conductivity/uniform
            ! At equal degrees only the bases differ, see test_current_drive for their errors
            if (abs(every%conductivity/uniform/ratio(k, 3) - 1) > 5.0e-4_dp) &
                error stop 'response of the driven current'
            if (abs(response%conductivity/uniform/ratio(k, 3) - 1) > 2.0e-3_dp) &
                error stop 'response of the driven current, higher degrees'
            if (fitted < ratio(k, 3) .or. fitted > 1.2_dp*ratio(k, 3)) error stop 'formula'
        end do
        do i = 1, 2
            call drift_kinetics(eps(3), 1.0e19_dp*4.0_dp**(1 - i), 49, 100, o, none, jb, sigma(i), &
                nue(i))
            ! In units of Spitzer: the formula without its factor
            call bootstrap_conductivity(o%trapped, nue(i), 1.0_dp, 0.0_dp, fitted)
            sigma(i) = sigma(i)*fitted/neoclassical_conductivity(o, none, 1)
        end do
        limit = (sqrt(nue(1))*sigma(2) - sqrt(nue(2))*sigma(1))/(sqrt(nue(1)) - sqrt(nue(2)))
        print '(a, 2es9.2, a, 3f8.4)', 'drift kinetics at nu_e* ', nue, ', limit ', sigma, limit
        if (abs(limit/ratio(3, 3) - 1) > 0.03_dp) error stop 'two kinetic equations'
    end subroutine resistance
    real(dp) function banana(b, degrees) result(ratio)
        !! Conductivity of a hydrogen plasma without collisions of trapped electrons over that
        !! without trapped ones, b = B/Bmax at points of equal weight 1/b^2. The full collision
        !! operator of the drift-kinetic solver, the momentum returned by the other electrons in
        !! Legendre degrees 1, 3, ... degrees. The distribution s^2 P(s), s^2 = 1 - lambda, is
        !! constant along the field line and odd in the parallel velocity.
        real(dp), intent(in) :: b(:)
        integer, intent(in) :: degrees
        integer, parameter :: modes = 14, points = 40
        type(collop_species_t) :: species(2)
        type(collop_grid_t) :: grid
        type(collop_t) :: full, test
        real(dp) :: s(points), ws(points), phi(points, modes), slope(points, modes), xi(points), &
            w(points), p(0:degrees, points), t(modes, 0:degrees), weight, lnl(2, 2), even, odd
        real(dp) :: same(modes, modes), turn(modes, modes), back(modes, modes, 0:degrees), &
            drive(modes)
        real(dp), allocatable :: a(:, :), right(:, :), x(:, :), push(:), first(:, :)
        integer, allocatable :: pivot(:)
        integer :: i, j, k, l, m, n, info
        species = [collop_species_t(me, -1.0_dp, 1.0e19_dp, qe*100), &
            collop_species_t(2.014_dp*amu, 1.0_dp, 1.0e19_dp, qe*100)]
        lnl = 15
        call collop_make_grid(6.0_dp, 8, 6, grid, info)
        call collop_build(species, lnl, grid, COLLOP_FULL, degrees, full, info)
        call collop_build(species, lnl, grid, COLLOP_TEST_PARTICLE, 1, test, info)
        n = grid%n
        call gauss_legendre(points, s, ws)
        s = (1 + s)/2; ws = ws/2
        do i = 1, points
            even = 1; odd = 2*s(i) - 1
            phi(i, 1) = s(i)**2; slope(i, 1) = 2*s(i)
            phi(i, 2) = s(i)**2*odd; slope(i, 2) = 2*s(i)*odd + 2*s(i)**2
            do m = 3, modes
                ! Chebyshev polynomials q = s^2 T_k(2 s - 1) by their recurrence
                phi(i, m) = 2*odd*phi(i, m - 1) - phi(i, m - 2)
                slope(i, m) = 2*odd*slope(i, m - 1) + 4*phi(i, m - 1) - slope(i, m - 2)
            end do
        end do
        same = 0; turn = 0; back = 0; drive = 0
        do k = 1, size(b)
            weight = (1/b(k)**2)/sum(1/b**2)
            xi = sqrt(1 - b(k)*(1 - s**2)); w = 2*ws*b(k)*s/xi   ! both signs
            p(0, :) = 1; p(1, :) = xi
            do l = 2, degrees
                p(l, :) = ((2*l - 1)*xi*p(l - 1, :) - (l - 1)*p(l - 2, :))/l
            end do
            do m = 1, modes
                do l = 1, degrees, 2
                    t(m, l) = (2*l + 1)/2.0_dp*sum(w*phi(:, m)*p(l, :))
                end do
                drive(m) = drive(m) + weight*b(k)*sum(w*xi*phi(:, m))
                do j = 1, modes
                    same(m, j) = same(m, j) + weight*sum(w*phi(:, m)*phi(:, j))/2
                    turn(m, j) = turn(m, j) + weight*sum(w*(1 - xi**2)*(xi/(b(k)*s))**2 &
                        *slope(:, m)*slope(:, j))/2
                end do
            end do
            do l = 1, degrees, 2
                back(:, :, l) = back(:, :, l) + weight*matmul(t(:, l:l), transpose(t(:, l:l)))
            end do
        end do
        ! (2 l + 1) times the matrices of the test particles are A + l (l + 1) B
        allocate (a(modes*n, modes*n), right(modes*n, 1), first(n, n), x(n, 1), pivot(modes*n))
        do m = 1, modes
            do j = 1, modes
                associate (block => a((m - 1)*n + 1:m*n, (j - 1)*n + 1:j*n))
                    block = same(m, j)*test%a(:n, :n, 0) + turn(m, j)/2 &
                        *(3*test%a(:n, :n, 1) - test%a(:n, :n, 0))
                    do l = 1, degrees, 2
                        block = block + back(m, j, l)*(full%a(:n, :n, l) - (test%a(:n, :n, 0) &
                            + l*(l + 1)/2.0_dp*(3*test%a(:n, :n, 1) - test%a(:n, :n, 0))) &
                            /(2*l + 1))
                    end do
                end associate
            end do
        end do
        push = grid%w*grid%x**3*exp(-grid%x**2)
        do m = 1, modes
            right((m - 1)*n + 1:m*n, 1) = drive(m)*push
        end do
        x = right
        call dgesv(modes*n, 1, a, modes*n, pivot, x, modes*n, info)
        ratio = -sum(x*right)
        first = full%a(:n, :n, 1); right = reshape(push, [n, 1])
        x = right
        call dgesv(n, 1, first, n, pivot, x, n, info)
        if (info /= 0) error stop 'full operator'
        ratio = ratio/(-sum(x*right)*4/9*size(b)/sum(1/b**2))
    end function banana
end program test_model_pairs
