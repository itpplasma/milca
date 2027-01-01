program discharge
    !! Neutrons of a discharge from its densities of thermal and fast ions and its temperatures,
    !! shared out to thermal, beam-target and beam-beam pairs:
    !!   benchmark_beam_discharge tftr-66887.csv
    !! Densities in 1e19 m^-3, temperatures and energies in keV.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_beam_fusion
    use milca_fusion_channels
    use milca_fusion_reactivity_leaves, only: channel_rates
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), full = 105, kev = 1.602176634e-16_dp
    !> R(x) = axis + (centre - axis) x^2 of the surfaces and radius of the last one [m], Fig. 3 and 6
    real(dp), parameter :: axis = 2.61_dp, centre = 2.445_dp, minor = 0.815_dp
    !> Power of the three energies: PPPL-2318 for 70 to 80 kV, and all at the full energy
    real(dp), parameter :: mixed(3) = [0.5_dp, 0.3_dp, 0.2_dp], whole(3) = [1.0_dp, 0.0_dp, 0.0_dp]
    integer, parameter :: points = 11, fine = 200
    real(dp) :: table(8, points, 2)
    character(256) :: file
    character(2) :: name
    integer :: io, i, k, status
    call get_command_argument(1, file)
    open (newunit=io, file=trim(file), status='old', action='read')
    read (io, *)
    do k = 1, 2
        do i = 1, points
            read (io, *, iostat=status) name, table(:, i, k)
            if (status /= 0) error stop 'table'
        end do
    end do
    close (io)
    print '(a)', 'case,energies,thermal,beam-target,beam-beam,total [1/s],power [MW],energy of fast ions [MJ],'// &
        'time of D at x = 0 [s],D at 0.5,T at 0,T at 0.5,ln Lambda_i = ln Lambda_e: D at 0,D at 0.5,T at 0,T at 0.5'
    call all_mixtures('D-D', table(:, :, 1), CHANNEL_DDN, [24.4_dp, 0.0_dp], 1.61_dp)
    call all_mixtures('D-T', table(:, :, 2), CHANNEL_DT, [13.0_dp, 11.4_dp], 1.73_dp)
contains
    subroutine all_mixtures(name, table, channel, power, published)
        ! published: energy of the beam ions of Table I [MJ], which fixes the mixture of the third
        character(*), intent(in) :: name
        real(dp), intent(in) :: table(:, :), power(2), published
        integer, intent(in) :: channel
        real(dp) :: low, high, content, part
        integer :: i
        call one(name, table, channel, power, mixed, 'three', content)
        call one(name, table, channel, power, whole, 'full', content)
        low = 0; high = 1
        do i = 1, 20
            part = (low + high)/2
            call one(name, table, channel, power, (1 - part)*mixed + part*whole, '', content)
            if (content < published) low = part
            if (content >= published) high = part
        end do
        call one(name, table, channel, power, (1 - part)*mixed + part*whole, 'published energy', content)
    end subroutine all_mixtures

    subroutine one(name, table, channel, power, share, energies, content)
        ! The fast ions are shared out to the energies as steady births of the given power, with
        ! the same place of birth for all. Their births follow from their density
        character(*), intent(in) :: name, energies
        real(dp), intent(in) :: table(:, :), power(2), share(3)
        integer, intent(in) :: channel
        real(dp), intent(out) :: content
        type(fast_rule_t) :: rule
        type(fast_plasma_t) :: p
        type(fast_slowing_t) :: s
        type(fast_yield_t) :: y
        type(fuel_mixture_t) :: mix
        real(dp) :: rate(3), x, v, dv, sv(channels), here(8), births(6), density(6), critical(6), &
            energy(6), mean(6), stored(6), total, heat, n_thermal(isotopes), w, time(2, 4)
        logical :: active(channels)
        integer :: isotope(6), i, j, k, target
        rule = fast_rule(); rate = 0; heat = 0; content = 0; time = 0
        isotope = [DEUTERIUM, DEUTERIUM, DEUTERIUM, TRITIUM, TRITIUM, TRITIUM]
        energy = full/[1, 2, 3, 1, 2, 3]
        births = [power(1)*share, power(2)*share]/energy
        active = .false.; active(channel) = .true.
        do i = 1, fine
            x = (i - 0.5_dp)/fine
            k = min(points - 1, 1 + int(x*(points - 1))); w = x*(points - 1) - (k - 1)
            here = (1 - w)*table(:, k) + w*table(:, k + 1)
            ! V = 2 pi^2 R(x) a^2 x^2
            v = 2*pi**2*minor**2
            dv = v*(2*x*axis + 4*x**3*(centre - axis))/fine
            n_thermal = [0.0_dp, here(3), here(4), 0.0_dp]
            mix = fuel_mixture(n_thermal)
            p = fast_plasma_t(here(7), here(8), here(2)*1.0e19_dp, mix%share, mix%charge, mix%mass)
            ! Fast ions slow other fast ions down almost like thermal ones
            p%pair = (here(3)/isotope_mass(DEUTERIUM) + here(4)/isotope_mass(TRITIUM) &
                + here(5)*power(1)/sum(power)/isotope_mass(DEUTERIUM) &
                + here(5)*power(2)/sum(power)/isotope_mass(TRITIUM) + here(6)*36/12)/here(2)
            call channel_rates(here(8), sv(1), sv(2), sv(3), sv(4))
            rate(1) = rate(1) + dv*1.0e38_dp*here(3)*merge(here(4), here(3)/2, channel == CHANNEL_DT) &
                *sv(channel)
            density = 0; mean = 0; stored = 0
            do j = 1, 6
                if (.not. births(j) > 0 .or. energy(j) <= 1.5_dp*here(8)) cycle
                s = fast_slowing(isotope_mass(isotope(j)), 1.0_dp, energy(j), 0.0_dp, p, fast_plasma_t())
                critical(j) = s%critical
                call fast_yield(rule, isotope(j), active, energy(j), here(8), s%critical, y)
                density(j) = births(j)*s%time*y%rest
                if (mod(j, 3) == 1 .and. (i == 1 .or. i == fine/2)) then
                    associate (at => merge(1, 2, i == 1))
                        time(at, 1 + j/3) = s%time*y%rest
                        time(at, 3 + j/3) = s%time*slowing_density(energy(j), 1.5_dp*here(8), &
                            here(7)*s%stop)
                    end associate
                end if
                mean(j) = y%rate(channel)/y%rest
                stored(j) = mean_energy(energy(j), here(8), s%critical)
            end do
            total = 1.0e19_dp*here(5)/sum(density)
            heat = heat + dv*total*sum(births*energy)*kev/1.0e6_dp
            density = density*total
            content = content + dv*sum(density*stored)*kev/1.0e6_dp
            do j = 1, 6
                if (.not. density(j) > 0) cycle
                target = fast_target(channel, isotope(j))
                if (target == 0) cycle
                rate(2) = rate(2) + dv*density(j)*1.0e19_dp*n_thermal(target)*mean(j)
                do k = 1, 6
                    if (isotope(k) /= target .or. .not. density(k) > 0) cycle
                    rate(3) = rate(3) + dv*density(j)*density(k)/2 &
                        *fast_pair_reactivity(channel, isotope([j, k]), energy([j, k]), here(8), &
                        critical([j, k]))
                end do
            end do
        end do
        if (energies == '') return
        print '(3a, 4(",", es10.3), 2(",", f6.2), 8(",", f6.3))', name, ',', energies, rate, &
            sum(rate), heat, content, time
    end subroutine one

    real(dp) function mean_energy(energy, t, critical)
        ! Of the ions between birth and 3/2 T with the density v^2/(v^3 + v_c^3) in speed
        real(dp), intent(in) :: energy, t, critical
        integer, parameter :: n = 400
        real(dp) :: v, w, sums(2)
        integer :: i
        sums = 0
        do i = 1, n
            v = sqrt(1.5_dp*t) + (sqrt(energy) - sqrt(1.5_dp*t))*(i - 0.5_dp)/n
            w = v**2/(v**3 + critical**1.5_dp)
            sums = sums + w*[1.0_dp, v**2]
        end do
        mean_energy = sums(2)/sums(1)
    end function mean_energy
end program discharge
