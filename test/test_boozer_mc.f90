!> Checks of the fast ions in Boozer angles, docs/wall-loads.md. Usage: test_boozer_mc CASE WOUT.
program test_boozer_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_mc
    use milca_edge_divertor_leaves, only: gc_cart
    use milca_edge_test_collisions, only: landau_rates
    use milca_flux_chart, only: flux_point_t, flux_field, flux_jacobian
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        alpha_mass = 6.6446573450e-27_dp, deuteron = 3.3435837768e-27_dp, &
        electron = 9.1093837015e-31_dp
    type(vmec_flux_t) :: source
    type(sfl_flux_t) :: chart
    type(boozer_mc_field_t) :: f
    type(mc_plasma_t) :: ions
    type(mc_particle_t) :: alpha
    type(boozer_mc_control_t) :: control
    type(boozer_mc_end_t), allocatable :: ends(:)
    character(1024) :: which, path, reason
    ! field on the axis [T], and with it an energy whose orbits are thin
    real(dp), parameter :: energy = 2e4_dp*qe
    integer :: status
    call get_command_argument(1, which); call get_command_argument(2, path)
    call vmec_flux_read(trim(path), 1.0_dp, source, status, reason)
    if (status /= 0) error stop 'equilibrium'
    call sfl_flux_init(chart, source, SFL_BOOZER, source%state%nfp, 65, 14, 10, 57, 41, status)
    if (status /= 0) error stop 'Boozer angles'
    call boozer_mc_field(f, chart, source%state%nfp, source%b0, [32, 40, 32], status)
    if (status /= BOOZER_MC_OK) error stop 'field'
    alpha%mass = alpha_mass; alpha%nuclear = 2
    ions%mass = [deuteron]; ions%charge = [1.0_dp]; ions%share = [1.0_dp]
    select case (which)
    case ('drift'); call drift()
    case ('energy'); call conservation()
    case ('births'); call births()
    case ('slowing'); call slowing()
    case default; error stop 'unknown case'
    end select
contains
    ! The drift against gc_cart in the Cartesian field of the same equilibrium,
    ! whose Jacobian comes from differences of the chart.
    subroutine drift()
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: y(4, 1), d(4, 1), b(1), w(1), km, q(3), jac(3, 3), slope(3, 3), inverse(3, 3), &
            v(3), u_dot, bmod, rate(3), mine(3), field(3), u, scale, worst(3)
        type(flux_point_t) :: e
        integer :: i, k
        km = alpha_mass/(2*qe)
        worst = 0
        do i = 1, 60
            ! places and pitches spread over the plasma by irrational steps
            q = [0.3_dp + 0.65_dp*fraction_of(i*0.754877666_dp), &
                2*pi*fraction_of(i*0.569840291_dp), 2*pi*fraction_of(i*0.438447187_dp)]
            u = sqrt(2*energy/alpha_mass)*(2*fraction_of(i*0.618033989_dp) - 1)
            call chart%evaluate(q(1), q(2), q(3), e)
            field = flux_field(e)*source%b0
            bmod = norm2(field)
            w = km*(2*energy/alpha_mass - u**2)/(2*bmod)
            do k = 1, 3
                slope(:, k) = (8*(at(q, k, h) - at(q, k, -h)) - at(q, k, 2*h) + at(q, k, -2*h))/(12*h)
            end do
            inverse(1, :) = cross(e%xu(:, 2), e%xu(:, 3)); inverse(2, :) = cross(e%xu(:, 3), e%xu(:, 1))
            inverse(3, :) = cross(e%xu(:, 1), e%xu(:, 2)); inverse = inverse/flux_jacobian(e)
            jac = matmul(slope, inverse)
            call gc_cart(field(1), field(2), field(3), jac(1, 1), jac(1, 2), jac(1, 3), jac(2, 1), &
                jac(2, 2), jac(2, 3), jac(3, 1), jac(3, 2), jac(3, 3), 0.0_dp, 0.0_dp, 0.0_dp, u, &
                w(1), km, v(1), v(2), v(3), u_dot, bmod)
            y(:, 1) = [q(1)*cos(q(2)), q(1)*sin(q(2)), q(3), km*u/bmod]
            call boozer_mc_drift(f, km, w, y, d, b)
            mine = [d(1, 1)*cos(q(2)) + d(2, 1)*sin(q(2)), &
                (d(2, 1)*cos(q(2)) - d(1, 1)*sin(q(2)))/q(1), d(3, 1)]
            ! without the streaming along B, against the size of the drift
            rate = matmul(inverse, v - u*field/bmod)
            mine = mine - matmul(inverse, u*field/bmod)
            scale = norm2(v - u*field/bmod)*norm2(inverse(1, :))
            worst = max(worst, abs(mine - rate)/scale)
        end do
        print '(a,3es10.2)', 'r, theta, zeta over the drift: ', worst
        if (any(worst > 0.01_dp)) error stop 'drift'
    end subroutine drift

    function at(q, k, h) result(field)
        real(dp), intent(in) :: q(3), h
        integer, intent(in) :: k
        real(dp) :: field(3), p(3)
        type(flux_point_t) :: e
        p = q; p(k) = p(k) + h
        call chart%evaluate(p(1), p(2), p(3), e)
        field = flux_field(e)*source%b0
    end function at

    ! Without collisions the energy is constant, up to an error that falls with
    ! the tolerance of the steps, also for orbits through the axis.
    subroutine conservation()
        real(dp) :: change(2)
        integer :: k
        call flat(1e19_dp, 1e3_dp, [1.0_dp, 0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        control%markers = 64; control%collisions = .false.
        control%t_max = 300*2*pi/(f%variation*sqrt(2*energy/alpha_mass))
        do k = 1, 2
            control%tolerance = 10.0_dp**(-3 - 2*k)
            call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status)
            if (status /= BOOZER_MC_OK) error stop 'run'
            change(k) = maxval(abs(ends%energy/ends%born - 1))
        end do
        print '(a,2es10.2)', 'change of energy at the tolerances 1e-5, 1e-7: ', change
        if (change(1) > 1e-2_dp .or. change(2) > 0.1_dp*change(1)) error stop 'energy'
    end subroutine conservation

    ! Births at a uniform rate fill the volume, here that of the chart.
    subroutine births()
        real(dp) :: volume(20), inside, expected, r
        type(flux_point_t) :: e
        integer :: i, j, k
        call flat(1e19_dp, 1e3_dp, [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp])
        control%markers = 40000; control%collisions = .false.; control%t_max = 1e-12_dp
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status)
        if (status /= BOOZER_MC_OK) error stop 'run'
        volume = 0
        do i = 1, size(volume)
            r = (i - 0.5_dp)/size(volume)
            do j = 1, 24
                do k = 1, 24
                    call chart%evaluate(r, 2*pi*j/24, 2*pi*k/(24*source%state%nfp), e)
                    volume(i) = volume(i) + abs(flux_jacobian(e))
                end do
            end do
        end do
        expected = sum(volume(:10))/sum(volume)
        inside = count(ends%s < 0.25_dp)/real(size(ends), dp)
        print '(a,2f9.5)', 'born within r = 1/2, volume there: ', inside, expected
        if (abs(inside - expected) > 4*sqrt(expected*(1 - expected)/size(ends))) error stop 'births'
        inside = sum(ends%pitch**2)/size(ends)
        if (abs(inside - 1/3.0_dp) > 4*0.3_dp/sqrt(real(size(ends), dp))) error stop 'pitch'
    end subroutine births

    ! In a uniform plasma the mean energy falls with the drag of landau_rates
    ! and grows by its diffusion.
    subroutine slowing()
        real(dp), parameter :: density = 1e20_dp, temperature = 500
        real(dp) :: speed, rate, change, expected, spread, drag, par, perp, t(4), logarithm
        integer :: k, step
        integer, parameter :: steps = 2000
        call flat(density, temperature, [1.0_dp, 0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        logarithm = 15
        ions%coulomb_log = logarithm
        control%markers = 400; control%thermal_factor = 0; control%tolerance = 1e-6_dp
        control%t_max = 1e-3_dp
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status)
        if (status /= BOOZER_MC_OK) error stop 'run'
        speed = sqrt(2*energy/alpha_mass)
        do step = 1, steps
            rate = 0; spread = 0
            do k = 1, 2
                t(1) = merge(electron, deuteron, k == 1)
                t(2) = sqrt(2*temperature*qe/t(1))
                t(3) = 4*qe**4*density*logarithm/(4*pi*8.8541878128e-12_dp**2*alpha_mass**2)
                call landau_rates(speed, t(2), alpha_mass/t(1), t(3), drag, par, perp)
                rate = rate + drag; spread = spread + par + 2*perp
            end do
            ! d<v^2>/dt = 2 v drag + sum of the variances
            change = (2*speed*rate + spread)*control%t_max/steps
            speed = sqrt(speed**2 + change)
        end do
        expected = alpha_mass*speed**2/(2*energy)
        associate (x => pack(ends%energy/ends%born, ends%kind == END_TIME))
            spread = sqrt(sum((x - sum(x)/size(x))**2)/size(x)/size(x))
            print '(a,2f9.5,es10.2,i5)', 'energy left, drag, error, markers: ', sum(x)/size(x), &
                expected, spread, size(x)
            if (abs(sum(x)/size(x) - expected) > 4*spread + 0.002_dp) error stop 'slowing down'
            if (expected > 0.9_dp .or. size(x) < 200) error stop 'nothing tested'
        end associate
    end subroutine slowing

    subroutine flat(density, temperature, rate)
        real(dp), intent(in) :: density, temperature, rate(:)
        call boozer_mc_profiles(f, spread_over(density, size(rate)), &
            spread_over(temperature, size(rate)), rate, status)
        if (status /= BOOZER_MC_OK) error stop 'profiles'
    end subroutine flat

    pure function spread_over(x, n) result(y)
        real(dp), intent(in) :: x
        integer, intent(in) :: n
        real(dp) :: y(n)
        y = x
    end function spread_over

    pure real(dp) function fraction_of(x)
        real(dp), intent(in) :: x
        fraction_of = x - floor(x)
    end function fraction_of

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end program test_boozer_mc
