program test_edge_impurity_line
    ! Continuum solution of trace charge states on a field line (docs/edge-impurities.md)
    ! against an exact solution and against the Monte Carlo of the same equation.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_edge_impurity_background, only: imp_background_t, imp_profile_t, PROFILE_LINEAR, amu_si
    use milca_edge_impurity_mc
    use milca_edge_impurity_leaves, only: impurity_collision_times
    use milca_edge_impurity_line
    implicit none
    character(len=16) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('balance'); call balance()
    case ('chain'); call chain()
    case ('mirror'); call mirror()
    case default; error stop 'usage: test_edge_impurity_line balance|chain|mirror'
    end select
contains

    !> Uniform plasma with a flow and a field towards the target at z = 0, source in front of it, a
    !> reflecting far end. Behind the source no ions flow, and n = exp(z (v_b + tau Z e E/m)/D)
    !> times the Maxwellian is the exact solution, D = T tau/m, a few mean free paths behind the
    !> source. Halving the elements takes the error of T from 3.8e-4 to 4.5e-5 at order 3, the
    !> order 4 used here leaves 1.1e-5.
    subroutine balance()
        type(imp_background_t) :: bg
        type(imp_rates_t) :: rates
        type(impurity_line_t) :: r
        real(dp), parameter :: m = 12.011_dp, mi = 2.014_dp, lnl = 15, temp = 20, l = 1
        real(dp) :: tau, t1, t2, d, slope
        integer :: st, i, j, k
        bg%length = l; bg%two_targets = .false.; bg%density = 1e20_dp
        bg%ti%value = temp; bg%v0 = -3000; bg%e0 = -5
        call impurity_collision_times(m, mi, temp, temp, bg%density, 3.0_dp, lnl, tau, t1, t2)
        d = temp*qe*tau/(m*amu_si)
        slope = (bg%v0 + tau*3*qe*bg%e0/(m*amu_si))/d
        call impurity_line_solve(bg, 3, 3, m, mi, lnl, rates, 1e20_dp, [0.1_dp, 0.2_dp], temp, &
            [END_TARGET, END_REFLECT], [(l*i/40, i=0, 40)], 4, [0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, &
            2.6_dp, 3.3_dp, 4.1_dp, 5.1_dp, 6.5_dp], 5, r, st)
        call require(st == IMP_LINE_OK, 'solution')
        i = minloc(abs(r%z - 0.35_dp), 1); j = minloc(abs(r%z - 0.55_dp), 1)
        print '(a, 2es14.6)', 'slope of ln n [1/m], exact, continuum', slope, &
            log(r%density(j, 3)/r%density(i, 3))/(r%z(j) - r%z(i))
        print '(a, 3es12.4)', 'mean free path [m], balance, T/T_i - 1', sqrt(d*tau), r%balance, &
            r%temperature(j, 3)/temp - 1
        call require(abs(r%balance) < 1e-9_dp, 'outflow equals source')
        call require(abs(log(r%density(j, 3)/r%density(i, 3))/(r%z(j) - r%z(i))/slope - 1) &
            < 1e-5_dp, 'balance of friction, field and pressure')
        call require(abs(r%temperature(j, 3)/temp - 1) < 3e-5_dp, &
            'Maxwellian')
        do k = 1, 2
            call require(maxval(abs(r%density(:, k))) < 1e-9_dp*maxval(r%density), 'no other charge')
        end do
    end subroutine balance

    !> Uniform plasma at rest with the source around the middle of a line between two absorbing ends.
    !> By symmetry each half equals the solution with a reflecting end in the middle. The elements are
    !> the same, so only rounding is left.
    subroutine mirror()
        integer, parameter :: ne = 12, half = 3*ne
        type(imp_background_t) :: bg
        type(impurity_line_t) :: full, low, high
        real(dp), parameter :: l = 0.06_dp, v_edges(0:5) = [0.0_dp, 0.3_dp, 0.8_dp, 1.5_dp, 2.6_dp, 4.5_dp]
        real(dp) :: z(0:2*ne)
        integer :: e
        bg%two_targets = .false.; bg%density = 1e20_dp; bg%ti%value = 20
        z = [(2*l*e/(2*ne), e=0, 2*ne)]
        bg%length = 2*l
        call half_line(bg, [l/2, 3*l/2], 2e20_dp, [END_OPEN, END_OPEN], z, v_edges, full)
        bg%length = l
        call half_line(bg, [l/2, l], 1e20_dp, [END_OPEN, END_REFLECT], z(:ne), v_edges, low)
        call half_line(bg, [0.0_dp, l/2], 1e20_dp, [END_REFLECT, END_OPEN], z(:ne), v_edges, high)
        print '(a, 2es10.2)', 'largest deviation of the halves', &
            maxval(abs(low%density(:, 1)/full%density(:half, 1) - 1)), &
            maxval(abs(high%density(:, 1)/full%density(half + 1:, 1) - 1))
        call require(all(abs(low%density(:, 1)/full%density(:half, 1) - 1) < 1e-8_dp), 'reflection at the high end')
        call require(all(abs(high%density(:, 1)/full%density(half + 1:, 1) - 1) < 1e-8_dp), 'reflection at the low end')
        call require(abs(low%wall(1, 1)/full%wall(1, 1) - 1) < 1e-8_dp, 'outflow of the half')
    end subroutine mirror

    subroutine half_line(bg, source, rate, ends, edges, v_edges, x)
        type(imp_background_t), intent(in) :: bg
        real(dp), intent(in) :: source(2), rate, edges(0:), v_edges(0:)
        integer, intent(in) :: ends(2)
        type(impurity_line_t), intent(out) :: x
        type(imp_rates_t) :: rates
        integer :: st
        call impurity_line_solve(bg, 1, 1, 12.011_dp, 2.014_dp, 15.0_dp, rates, rate, source, 20.0_dp, &
            ends, edges, 3, v_edges, 4, x, st)
        call require(st == IMP_LINE_OK, 'solution')
    end subroutine half_line

    !> Carbon 1+ to 3+ with ionisation and recombination, flow, field and both thermal forces,
    !> mean free path comparable with the gradient lengths.
    subroutine chain()
        integer, parameter :: nz = 3, bins = 20
        type(imp_background_t) :: bg
        type(imp_config_t) :: cfg
        type(imp_source_t) :: src
        type(imp_result_t) :: mc
        type(impurity_line_t) :: r, fine
        real(dp), parameter :: l = 2
        real(dp) :: n(bins), chi, dev, wall
        integer :: i, k
        bg%length = l; bg%two_targets = .false.; bg%density = 3e19_dp
        bg%ti = imp_profile_t(kind=PROFILE_LINEAR, value=15.0_dp, s0=0.2_dp, s1=1.8_dp, gradient=15.0_dp)
        bg%v0 = -4000; bg%s_v = 0.8_dp; bg%e0 = -8; bg%s_e = 0.8_dp
        cfg%z_nuclear = nz
        cfg%low_end = END_TARGET; cfg%high_end = END_OPEN
        cfg%rates%kind = RATES_CONSTANT
        allocate (cfg%rates%ionisation(0:nz), cfg%rates%recombination(0:nz))
        cfg%rates%ionisation = [0.0_dp, 2e-15_dp, 7e-16_dp, 0.0_dp]
        cfg%rates%recombination = [0.0_dp, 0.0_dp, 4e-16_dp, 3e-16_dp]
        cfg%nbins = bins; cfg%dt_factor = 0.02_dp; cfg%ds_max = 0.02_dp; cfg%seed = 7
        src%rate = 1e20_dp; src%zeta = 0.1_dp; src%zeta_width = 0.3_dp; src%temperature = 5
        call solve(bg, cfg, src, 40, r); call solve(bg, cfg, src, 80, fine)
        call imp_run(cfg, bg, [src], 50000, mc)
        call require(mc%status == IMP_OK, 'Monte Carlo')
        call require(abs(r%balance) < 1e-9_dp, 'outflow equals source')
        do k = 1, nz
            do i = 1, bins
                n(i) = bin(r, l, bins, i, k)
                dev = abs(n(i)/bin(fine, l, bins, i, k) - 1)
                call require(dev < 1e-3_dp, 'resolution of the continuum')
            end do
            chi = sum(((mc%density(:, 1, k) - n)/mc%density_se(:, 1, k))**2)/bins
            print '(a, i2, 2(a, f8.4))', 'charge', k, ': chi^2 per bin', chi, ', largest relative error', &
                maxval(mc%density_se(:, 1, k)/n)
            ! 20 bins: chi^2 per bin below 2.3 with a probability of 0.999
            call require(chi < 2.3_dp, 'densities')
        end do
        wall = sum(r%wall(1, :))/src%rate
        dev = mc%deposition(1, 1)/src%rate
        print '(a, 2f9.5, es10.2)', 'share lost to the target, continuum, Monte Carlo', wall, dev, &
            mc%deposition_se(1, 1)/src%rate
        call require(abs(wall - dev) < 4*mc%deposition_se(1, 1)/src%rate, 'share of the target')
    end subroutine chain

    subroutine solve(bg, cfg, src, ne, x)
        type(imp_background_t), intent(in) :: bg
        type(imp_config_t), intent(in) :: cfg
        type(imp_source_t), intent(in) :: src
        integer, intent(in) :: ne
        type(impurity_line_t), intent(out) :: x
        real(dp), parameter :: v_edges(0:8) = [0.0_dp, 0.15_dp, 0.3_dp, 0.6_dp, 1.0_dp, 1.6_dp, &
            2.5_dp, 3.8_dp, 5.5_dp]
        integer :: e, st
        call impurity_line_solve(bg, nint(cfg%z_nuclear), src%charge, cfg%m_z, cfg%m_i, cfg%lnlambda, &
            cfg%rates, src%rate, [src%zeta, src%zeta + src%zeta_width], src%temperature, &
            [cfg%low_end, cfg%high_end], [(bg%length*e/ne, e=0, ne)], 3, v_edges, 4, x, st)
        call require(st == IMP_LINE_OK, 'solution')
    end subroutine solve

    !> Mean density of charge k in bin i of the line of length l.
    real(dp) function bin(x, l, bins, i, k)
        type(impurity_line_t), intent(in) :: x
        real(dp), intent(in) :: l
        integer, intent(in) :: bins, i, k
        logical :: in(size(x%z))
        in = x%z > l*(i - 1)/bins .and. x%z < l*i/bins
        bin = sum(pack(x%w*x%density(:, k), in))/(l/bins)
    end function bin

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'FAIL '//what
        error stop 1
    end subroutine require
end program test_edge_impurity_line
