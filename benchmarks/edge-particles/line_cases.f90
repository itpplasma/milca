program line_cases
    ! Reference solutions of the one-dimensional particle cases of
    ! https://github.com/itpplasma/plasma-edge, cases/particles: each by the continuum and by
    ! Monte Carlo. Usage: benchmark_line_cases loss|charge INPUT MARKERS > reference.csv
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_species, only: qe => elementary_charge_si
    use milca_dk_collop, only: collop_species_t, collop_nuhat, collop_vth, COLLOP_TEST_PARTICLE
    use milca_edge_line_kinetic
    use milca_edge_wall_mc, only: wall_mc_t, wall_mc_slab
    use milca_edge_atomic_fits, only: shull_van_steenberg
    use milca_edge_impurity_background, only: imp_background_t, imp_profile_t, PROFILE_CONDUCTION, amu_si
    use milca_edge_impurity_mc
    use milca_edge_impurity_line
    implicit none
    character(len=256) :: mode, input
    integer :: markers
    call get_command_argument(1, mode)
    call get_command_argument(2, input)
    markers = nint(number_argument(3))
    select case (mode)
    case ('loss'); call loss()
    case ('charge'); call charge()
    case default; error stop 'usage: benchmark_line_cases loss|charge INPUT MARKERS'
    end select
contains

    real(dp) function number_argument(i) result(x)
        integer, intent(in) :: i
        character(len=64) :: word
        call get_command_argument(i, word)
        read (word, *) x
    end function number_argument

    !> Values behind a name of the input file, lines 'name value ... # unit, comment'.
    function values(name) result(x)
        character(*), intent(in) :: name
        real(dp), allocatable :: x(:)
        character(len=512) :: line, word
        real(dp) :: y(32)
        integer :: u, st, n
        open (newunit=u, file=input, status='old', action='read')
        do
            read (u, '(a)', iostat=st) line
            if (st /= 0) exit
            if (index(line, '#') > 0) line = line(:index(line, '#') - 1)
            read (line, *, iostat=st) word
            if (st /= 0) cycle
            if (word /= name) cycle
            do n = size(y), 1, -1
                read (line, *, iostat=st) word, y(:n)
                if (st == 0) exit
            end do
            x = y(:n)
            close (u)
            return
        end do
        print '(a)', 'missing in the input: '//name
        error stop 1
    end function values

    real(dp) function value(name)
        character(*), intent(in) :: name
        real(dp), allocatable :: x(:)
        x = values(name)
        value = x(1)
    end function value

    !> Time to the wall and energy at the sheath entrance. The error of the continuum is its
    !> change from the coarse resolution, the steps of the Monte Carlo are extrapolated from
    !> dt_factor 0.02 and 0.01.
    subroutine loss()
        type(collop_species_t) :: d
        type(wall_mc_t) :: m(2)
        real(dp), allocatable :: nustar(:), phi(:)
        real(dp) :: lnl, c(2, 3), mc(2), se(2)
        integer :: i, j, k, st
        nustar = values('collisionality'); phi = values('sheath_drop')
        lnl = value('coulomb_log')
        d = collop_species_t(value('mass_u')*amu_si, 1.0_dp, value('density_m3'), &
            value('temperature_ev')*qe)
        print '(a)', 'quantity,collisionality,sheath_drop,value,error,monte_carlo,monte_carlo_error'
        do i = 1, size(nustar)
            do j = 1, size(phi)
                do k = 1, 3
                    call loss_continuum(d, lnl, nustar(i), phi(j), k, c(:, k))
                end do
                call wall_mc_slab(nustar(i)/2, 1.0_dp, markers, 0.02_dp, 11_int64, m(1), st, phi(j))
                call wall_mc_slab(nustar(i)/2, 1.0_dp, 4*markers, 0.01_dp, 12_int64, m(2), st, phi(j))
                mc = [2*m(2)%tau - m(1)%tau, 2*m(2)%energy - m(1)%energy]
                se = [hypot(2*m(2)%tau_se, m(1)%tau_se), hypot(2*m(2)%energy_se, m(1)%energy_se)]
                call row('loss_time', nustar(i), phi(j), c(1, :), mc(1), se(1))
                call row('energy_per_ion', nustar(i), phi(j), c(2, :), mc(2), se(2))
            end do
        end do
    end subroutine loss

    subroutine row(name, nustar, phi, c, mc, se)
        character(*), intent(in) :: name
        real(dp), intent(in) :: nustar, phi, c(3), mc, se
        print '(a, 2(",", f0.2), 4(",", es13.6))', name, nustar, phi, c(3), abs(c(2) - c(3)), mc, se
    end subroutine row

    subroutine loss_continuum(d, lnl, nustar, phi, level, r)
        type(collop_species_t), intent(in) :: d
        real(dp), intent(in) :: lnl, nustar, phi
        integer, intent(in) :: level
        real(dp), intent(out) :: r(2)
        ! nodes of the line, Legendre degrees and order of the speed elements
        integer, parameter :: nodes(3) = [40, 80, 120], degrees(3) = [23, 31, 47], orders(3) = [4, 5, 6]
        type(line_operator_t) :: op
        type(line_case_t) :: c
        type(line_result_t) :: x
        real(dp), allocatable :: edges(:)
        real(dp) :: l, nuhat, low
        integer :: n, st, i
        nuhat = collop_nuhat(d, d, lnl)
        l = nustar/2*collop_vth(d)/nuhat
        ! an edge of the elements lies at the slowest ion that passes the sheath
        low = sqrt(phi)
        edges = [0.0_dp, 0.25_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.6_dp, 3.5_dp, 5.0_dp]
        if (phi > 0) edges(minloc(abs(edges(2:8) - low), 1) + 1) = low
        call line_operator_build(op, [d], reshape([lnl], [1, 1]), edges, orders(level), &
            degrees(level), COLLOP_TEST_PARTICLE, st)
        if (st /= LINE_KINETIC_OK) error stop 'operator'
        n = nodes(level)
        ! nodes denser towards the walls
        c%s = [(l*(1 - cos(acos(-1.0_dp)*i/n)), i=0, n)]
        allocate (c%b(n + 1), c%n(n + 1), c%t(n + 1), c%particles(n + 1))
        c%b = 1; c%n = d%n; c%t = d%t; c%phi = phi
        c%particles = d%n*nuhat ! one per ion and collision time
        call line_solve(op, c, x, st)
        if (st /= LINE_KINETIC_OK) error stop 'solution'
        r(1) = sum((x%n1(1:n) + x%n1(0:n - 1))*(c%s(2:) - c%s(:n)))/(4*l)
        r(2) = sum(x%gamma)/2
    end subroutine loss_continuum

    !> Carbon ions of charge 1 to 6 in front of a target.
    subroutine charge()
        integer, parameter :: nz = 6
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src
        type(imp_result_t) :: mc
        type(impurity_line_t) :: x(2)
        real(dp), allocatable :: edges(:)
        real(dp) :: interval(2), h, c(2)
        integer :: k, i, j, st, first, last
        bg%length = value('length_m'); bg%two_targets = .false.; bg%density = value('density_m3')
        bg%ti = imp_profile_t(kind=PROFILE_CONDUCTION, value=value('target_temperature_ev'), &
            q=value('heat_flux_w_m2'), kappa0=value('conductivity_w_m_ev'))
        bg%v0 = value('flow_m_s'); bg%s_v = value('flow_length_m')
        bg%e0 = value('field_v_m'); bg%s_e = value('flow_length_m')
        cfg%z_nuclear = nz; cfg%m_z = value('impurity_mass_u'); cfg%m_i = value('background_mass_u')
        cfg%lnlambda = value('coulomb_log')
        cfg%low_end = END_TARGET; cfg%high_end = END_OPEN
        cfg%rates%kind = RATES_DATA
        allocate (cfg%rates%ionisation_data(0:nz - 1), cfg%rates%recombination_data(0:nz))
        do k = 1, nz
            call shull_van_steenberg(cfg%rates%ionisation_data(k - 1), 'C', k - 1, .true., st)
            if (st /= 0) error stop 'ionisation'
            call shull_van_steenberg(cfg%rates%recombination_data(k), 'C', k - 1, .false., st)
            if (st /= 0) error stop 'recombination'
        end do
        ! atoms are not followed: a charge 1 keeps its charge
        cfg%rates%recombination_data(1)%sv = 0
        interval = values('source_m')
        src%rate = value('source_rate_m2_s'); src%zeta = interval(1); src%zeta_width = interval(2) - interval(1)
        src%temperature = value('source_temperature_ev')
        edges = values('bin_edges_m')
        call line(cfg, bg, src, 1, x(1)); call line(cfg, bg, src, 2, x(2))
        cfg%nbins = nint(bg%length/value('tally_bin_m'))
        cfg%ds_max = value('tally_bin_m')/2; cfg%seed = 7; cfg%t_max = 10; cfg%dt_factor = 0.02_dp
        call imp_run(cfg, bg, [src], markers, mc)
        if (mc%status /= IMP_OK) error stop 'Monte Carlo'
        print '(a, 2es10.2)', '# outflow over source - 1 of the continuum', x%balance
        print '(a)', 'quantity,charge,low_m,high_m,value,error,monte_carlo,monte_carlo_error'
        h = bg%length/cfg%nbins
        do k = 1, nz
            do i = 1, size(edges) - 1
                first = nint(edges(i)/h) + 1; last = nint(edges(i + 1)/h)
                do j = 1, 2
                    c(j) = sum(x(j)%w*x(j)%density(:, k), x(j)%z > edges(i) .and. x(j)%z < edges(i + 1))/ &
                        (edges(i + 1) - edges(i))
                end do
                ! a code that follows particles cannot resolve less
                if (c(2) < 1e-4_dp*maxval(x(2)%density)) cycle
                ! neighbouring bins see the same ions, so their errors add up
                call out('density_m3', k, edges(i:i + 1), c, sum(mc%density(first:last, 1, k))/(last - first + 1), &
                    sum(mc%density_se(first:last, 1, k))/(last - first + 1))
            end do
        end do
        do k = 1, nz
            if (x(2)%wall(1, k) < 1e-4_dp*src%rate) cycle
            call out('target_share', k, [0.0_dp, 0.0_dp], [(x(j)%wall(1, k)/src%rate, j=1, 2)], -1.0_dp, 0.0_dp)
        end do
        call out('leaked_share', 0, [bg%length, bg%length], [(sum(x(j)%wall(2, :))/src%rate, j=1, 2)], -1.0_dp, 0.0_dp)
        call out('target_share', 0, [0.0_dp, 0.0_dp], [(sum(x(j)%wall(1, :))/src%rate, j=1, 2)], &
            mc%deposition(1, 1)/src%rate, mc%deposition_se(1, 1)/src%rate)
        call out('target_energy_ev', 0, [0.0_dp, 0.0_dp], [(sum(x(j)%power(1, :))/sum(x(j)%wall(1, :))/qe, &
            j=1, 2)], -1.0_dp, 0.0_dp)
    end subroutine charge

    !> Continuum with elements of 1 cm at the target, growing to 20 cm, halved for level 2.
    subroutine line(cfg, bg, src, level, x)
        type(imp_config_t), intent(in) :: cfg
        type(imp_background_t), intent(in) :: bg
        type(imp_source_t), intent(in) :: src
        integer, intent(in) :: level
        type(impurity_line_t), intent(out) :: x
        real(dp), parameter :: v_edges(0:10) = [0.0_dp, 0.05_dp, 0.1_dp, 0.2_dp, 0.35_dp, 0.6_dp, 1.0_dp, &
            1.6_dp, 2.4_dp, 3.5_dp, 5.0_dp]
        real(dp), allocatable :: z(:), part(:)
        integer :: i, st
        z = [0.0_dp]
        do while (z(size(z)) < bg%length - 1e-9_dp)
            z = [z, min(bg%length, nint(100*(z(size(z)) + min(0.2_dp, max(0.01_dp, 0.1_dp*z(size(z))))))/100.0_dp)]
            ! no element crosses the ends of the source, of the flow or of an output interval
            part = [src%zeta, src%zeta + src%zeta_width, bg%s_v, values('bin_edges_m')]
            do i = 1, size(part)
                if (z(size(z) - 1) < part(i) - 1e-9_dp .and. z(size(z)) > part(i) + 1e-9_dp) z(size(z)) = part(i)
            end do
        end do
        if (level == 2) z = [0.0_dp, ((z(i) + z(i + 1))/2, z(i + 1), i=1, size(z) - 1)]
        call impurity_line_solve(bg, nint(cfg%z_nuclear), src%charge, cfg%m_z, cfg%m_i, cfg%lnlambda, &
            cfg%rates, src%rate, [src%zeta, src%zeta + src%zeta_width], src%temperature, &
            [cfg%low_end, cfg%high_end], z, 3, v_edges, 4, x, st)
        if (st /= IMP_LINE_OK) error stop 'continuum'
    end subroutine line

    !> The error is the change of the continuum on halved elements. A negative Monte Carlo value
    !> is none.
    subroutine out(name, charge, range, c, mc, se)
        character(*), intent(in) :: name
        integer, intent(in) :: charge
        real(dp), intent(in) :: range(2), c(2), mc, se
        write (*, '(a, ",", i0, 2(",", f0.3), 2(",", es13.6))', advance='no') name, charge, range, c(2), &
            abs(c(2) - c(1))
        if (mc < 0) print '(a)', ',,'
        if (.not. mc < 0) print '(2(",", es13.6))', mc, se
    end subroutine out
end program line_cases
