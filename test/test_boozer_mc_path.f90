!> Orbits over fixed steps with their derivatives, and the GPU against the CPU (docs/markers.md).
!> Usage: test_boozer_mc_path CASE WOUT.
program test_boozer_mc_path
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cubic_spline, only: cubic_spline_eval
    use fortnum_status, only: fortnum_status_t
    use fortnum_tensor_bspline, only: tensor_bspline_eval_grad
    use milca_boozer_mc
    use milca_boozer_mc_path
    use milca_boozer_mc_gpu
    use milca_boozer_mc_score, only: boozer_mc_loss_births
    use milca_flux_chart, only: flux_point_t, flux_jacobian
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        alpha_mass = 6.6446573450e-27_dp, energy = 2e4_dp*qe, km = alpha_mass/(2*qe)
    real(dp), parameter :: speed = sqrt(2*energy/alpha_mass)
    integer, parameter :: orbits = 96
    type(vmec_flux_t) :: source
    type(sfl_flux_t) :: chart
    type(boozer_mc_field_t) :: f
    real(dp) :: given(4, orbits), y0(4, orbits), w(orbits), h(orbits)
    character(1024) :: which, path, reason
    integer :: status
    call get_command_argument(1, which); call get_command_argument(2, path)
    call vmec_flux_read(trim(path), 1.0_dp, source, status, reason)
    if (status /= 0) error stop 'equilibrium'
    call sfl_flux_init(chart, source, SFL_BOOZER, source%state%nfp, 65, 14, 10, 57, 41, status)
    if (status /= 0) error stop 'Boozer angles'
    call boozer_mc_field(f, chart, source%state%nfp, source%b0, [32, 40, 32], status)
    if (status /= BOOZER_MC_OK) error stop 'field'
    call start()
    select case (which)
    case ('tables'); call tables()
    case ('order'); call order()
    case ('derivatives'); call derivatives()
    case ('losses'); call losses()
    case ('gpu_double'); call gpu(.false.)
    case ('gpu_single'); call gpu(.true.)
    case default; error stop 'unknown case'
    end select
contains
    ! Births spread over the plasma by irrational steps, h a tenth of the length over which
    ! |B| changes.
    subroutine start()
        real(dp) :: b(orbits), d(4, orbits)
        integer :: k
        do k = 1, orbits
            given(:, k) = [0.05_dp + 0.7_dp*fraction_of(k*0.754877666_dp), &
                2*pi*fraction_of(k*0.569840291_dp), 2*pi*fraction_of(k*0.438447187_dp), &
                2*fraction_of(k*0.618033989_dp) - 1]
        end do
        y0(1, :) = sqrt(given(1, :))*cos(given(2, :)); y0(2, :) = sqrt(given(1, :))*sin(given(2, :))
        y0(3, :) = given(3, :); y0(4, :) = 0; w = 0
        call boozer_mc_drift(f, km, w, y0, d, b)
        y0(4, :) = km*speed*given(4, :)/b
        w = km*speed**2*(1 - given(4, :)**2)/(2*b)
        h = 0.1_dp/(f%variation*speed)
    end subroutine start

    ! The polynomials of the cells against the splines they come from
    subroutine tables()
        type(boozer_mc_tables_t) :: t
        type(fortnum_status_t) :: fs
        real(dp) :: x(3, 1), v(2, 1), d(3, 2, 1), mine(2), b(0:5, 3), q(3), q_s(3), z, u(3), error(2)
        integer :: k, i, j, l, c, first(3), m
        call boozer_mc_tables(f, t)
        error = 0
        do k = 1, 400
            x(:, 1) = [fraction_of(k*0.754877666_dp), 2*pi*fraction_of(k*0.569840291_dp), &
                2*pi*fraction_of(k*0.438447187_dp)/f%nfp]
            call tensor_bspline_eval_grad(f%b, x, v, d, fs)
            u = x(:, 1)*t%per + [0.5_dp, 0.0_dp, 0.0_dp]
            c = min(int(u(1)) + 1, t%cells)
            first = [t%first(c), t%first_angle + int(u(2:))]
            u = u - [c - 1, int(u(2:))]
            do m = 0, 5
                b(m, 1) = sum(t%radial(:, m, c)*u(1)**[(i, i=0, 5)])
                b(m, 2) = sum(t%angular(:, m)*u(2)**[(i, i=0, 5)])
                b(m, 3) = sum(t%angular(:, m)*u(3)**[(i, i=0, 5)])
            end do
            mine = 0
            do l = 0, 5
                do j = 0, 5
                    do i = 0, 5
                        mine = mine + b(i, 1)*b(j, 2)*b(l, 3)*f%b%coef(:, first(1) + i, first(2) + j, &
                            first(3) + l)
                    end do
                end do
            end do
            error(1) = max(error(1), maxval(abs(mine - v(:, 1))))
            z = (x(1, 1)**2 - t%low(c))/t%width(c)
            call cubic_spline_eval(f%flux, x(1, 1)**2, q(:2), q_s(:2))
            call cubic_spline_eval(f%current, x(1, 1)**2, q(3:), q_s(3:))
            do i = 1, 3
                error(2) = max(error(2), abs(sum(t%profile(:, i, c)*z**[(j, j=0, 3)]) - q(i)))
            end do
        end do
        print '(a,2es10.2)', 'field and profiles of the tables: ', error
        if (any(error > 1e-12_dp*max(maxval(abs(f%b%coef)), 1.0_dp))) error stop 'tables'
    end subroutine tables

    ! Half the step divides the error by 2^5
    subroutine order()
        real(dp) :: y(4, orbits, 4), error(3)
        integer :: k, i
        do k = 1, 4
            i = merge(16, 2**(k - 1), k == 4)
            y(:, :, k) = y0
            call boozer_mc_path(f, km, w, 2*h/i, 40*i, y(:, :, k))
        end do
        do k = 1, 3
            error(k) = norm2(y(:3, :, k) - y(:3, :, 4))/sqrt(3.0_dp*orbits)
        end do
        print '(a,3es10.2,a,2f6.2)', 'error of the place: ', error, ', orders ', log(error(:2)/error(2:))/log(2.0_dp)
        if (abs(log(error(2)/error(3))/log(2.0_dp) - 5) > 0.5_dp) error stop 'order'
    end subroutine order

    ! JVP against differences and against the constant energy H = u^2 B^2/(2 km) + w B, VJP
    ! against the JVP
    subroutine derivatives()
        integer, parameter :: steps = 200
        real(dp), parameter :: e = 1e-4_dp
        real(dp) :: dx(6, orbits), dy(4, orbits), y(4, orbits), moved(4, orbits, 2), l(4, orbits), &
            g(6, orbits), product(2, orbits), size_of(6), worst(3), &
            dh(orbits, 2)
        integer :: k
        call directions(dx, l)
        y = y0
        call boozer_mc_path_jvp(f, km, w, h, steps, y, dx, dy)
        ! fourth order in e
        size_of = [1.0_dp, 1.0_dp, 1.0_dp, km*speed/f%weakest(1), km*speed**2/f%weakest(1), km]
        do k = 1, 2
            moved(:, :, k) = difference(dx, k*e, steps)
        end do
        worst(1) = maxval(abs((4*moved(:, :, 1) - moved(:, :, 2))/3 - dy)/ &
            (spread(size_of(:4), 2, orbits)*spread(maxval(abs(dy)/spread(size_of(:4), 2, orbits), 1), 1, 4)))
        ! energy per charge at both ends
        dh(:, 1) = energy_change(y0, dx(:4, :), dx(5, :), dx(6, :))
        dh(:, 2) = energy_change(y, dy, dx(5, :), dx(6, :))
        worst(2) = maxval(abs(dh(:, 2) - dh(:, 1)))/maxval(abs(dh(:, 1)))
        y = y0
        call boozer_mc_path_vjp(f, km, w, h, steps, y, l, g)
        product(1, :) = sum(l*dy, 1); product(2, :) = sum(g*dx, 1)
        worst(3) = maxval(abs(product(1, :) - product(2, :))/sum(abs(l*dy), 1))
        print '(a,3es10.2)', 'JVP against differences, energy, VJP against JVP: ', worst
        if (worst(1) > 1e-6_dp) error stop 'differences'
        if (worst(2) > 1e-6_dp) error stop 'energy'
        if (worst(3) > 1e-10_dp) error stop 'pairing'
    end subroutine derivatives

    ! Changes of all inputs, one size for each, and weights of the outputs. km changes alike for all
    ! orbits, since the CPU takes one.
    subroutine directions(dx, l)
        real(dp), intent(out) :: dx(6, orbits), l(4, orbits)
        integer :: k, i
        do k = 1, orbits
            dx(:, k) = [(2*fraction_of((6*k + i)*0.618033989_dp) - 1, i=1, 6)]
            l(:, k) = [(2*fraction_of((4*k + i)*0.754877666_dp) - 1, i=1, 4)]
        end do
        dx(4, :) = dx(4, :)*km*speed/f%weakest(1)
        dx(5, :) = dx(5, :)*km*speed**2/f%weakest(1)
        dx(6, :) = 0.3_dp*km
        l(4, :) = l(4, :)*f%weakest(1)/(km*speed)
    end subroutine directions

    function difference(dx, e, steps) result(d)
        real(dp), intent(in) :: dx(6, orbits), e
        integer, intent(in) :: steps
        real(dp) :: d(4, orbits), y(4, orbits, 2)
        integer :: k
        do k = 1, 2
            associate (x => merge(e, -e, k == 1))
                y(:, :, k) = y0 + x*dx(:4, :)
                call boozer_mc_path(f, km + x*dx(6, 1), w + x*dx(5, :), h, steps, y(:, :, k))
            end associate
        end do
        d = (y(:, :, 1) - y(:, :, 2))/(2*e)
    end function difference

    function energy_change(y, dy, dw, dkm) result(change)
        real(dp), intent(in) :: y(4, orbits), dy(4, orbits), dw(orbits), dkm(orbits)
        real(dp) :: change(orbits), x(3, 1), v(2, 1), d(3, 2, 1), r, db
        type(fortnum_status_t) :: fs
        integer :: k
        do k = 1, orbits
            r = hypot(y(1, k), y(2, k))
            x(:, 1) = [r, atan2(y(2, k), y(1, k)), y(3, k)]
            call tensor_bspline_eval_grad(f%b, x, v, d, fs)
            db = d(1, 1, 1)*(y(1, k)*dy(1, k) + y(2, k)*dy(2, k))/r &
                + d(2, 1, 1)*(y(1, k)*dy(2, k) - y(2, k)*dy(1, k))/r**2 + d(3, 1, 1)*dy(3, k)
            change(k) = y(4, k)*dy(4, k)*v(1, 1)**2/km + (y(4, k)**2*v(1, 1)/km + w(k))*db &
                + dw(k)*v(1, 1) - y(4, k)**2*v(1, 1)**2/(2*km**2)*dkm(k)
        end do
    end function energy_change

    ! The card against the CPU. Both take the same steps, so in double only rounding differs, which
    ! grows along the orbit. In single the rates carry a rounding of 6e-8 each.
    subroutine gpu(single)
        logical, intent(in) :: single
        integer, parameter :: steps = 200
        type(boozer_mc_gpu_t) :: g
        type(boozer_mc_control_t) :: control
        type(boozer_mc_end_t), allocatable :: cpu(:), card(:), coarse(:)
        type(mc_plasma_t) :: ions
        type(mc_particle_t) :: alpha
        real(dp) :: y(4, orbits, 2), dy(4, orbits, 2), dx(6, orbits), l(4, orbits), x(6, orbits, 2), &
            worst(3), bound, place(2), change(2), scale(6)
        integer :: lost, k, other, allowed, farther
        integer, allocatable :: count(:)
        real(dp), allocatable :: energies(:)
        call boozer_mc_gpu_init(g, f, single, status)
        if (status /= BOOZER_MC_OK) error stop 'no card'
        call directions(dx, l)
        y(:, :, 1) = y0; y(:, :, 2) = y0
        call boozer_mc_path_jvp(f, km, w, h, steps, y(:, :, 1), dx, dy(:, :, 1))
        call boozer_mc_gpu_jvp(g, km, w, h, steps, y(:, :, 2), dx, dy(:, :, 2), status)
        if (status /= 0) error stop 'jvp'
        scale = [1.0_dp, 1.0_dp, 1.0_dp, km*speed/f%weakest(1), km*speed**2/f%weakest(1), km]
        do k = 1, 4
            y(k, :, :) = y(k, :, :)/scale(k); dy(k, :, :) = dy(k, :, :)/scale(k)
        end do
        worst(1) = maxval(abs(y(:, :, 2) - y(:, :, 1)))
        worst(2) = maxval(maxval(abs(dy(:, :, 2) - dy(:, :, 1)), 1)/maxval(abs(dy(:, :, 1)), 1))
        y(:, :, 1) = y0; y(:, :, 2) = y0
        call boozer_mc_path_vjp(f, km, w, h, steps, y(:, :, 1), l, x(:, :, 1))
        call boozer_mc_gpu_vjp(g, km, w, h, steps, y(:, :, 2), l, x(:, :, 2), status)
        if (status /= 0) error stop 'vjp'
        do k = 1, 6
            x(k, :, :) = x(k, :, :)*scale(k)
        end do
        worst(3) = maxval(maxval(abs(x(:, :, 2) - x(:, :, 1)), 1)/maxval(abs(x(:, :, 1)), 1))
        ! 1200 rates of some ten roundings each
        bound = 12000*merge(real(epsilon(1.0), dp), epsilon(1.0_dp), single)
        print '(a,3es10.2)', 'place, JVP and VJP of the card: ', worst
        if (any(worst > bound)) error stop 'path'

        ! markers to their end
        control%collisions = .false.; control%tolerance = 1e-8_dp; control%edge = 0.8_dp
        control%t_max = 200*2*pi/(f%variation*speed)
        alpha%mass = alpha_mass
        g%lanes = 20 ! fewer than markers, so that threads take new ones
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, cpu, status, given)
        if (status /= BOOZER_MC_OK) error stop 'run'
        ! Twice the error per step, whose effect the rounding must not exceed. Chaotic orbits
        ! differ by anything, and in single by something else with every compiler. So the card
        ! may be farther from the CPU than the coarse steps in half of the orbits, and may give
        ! as many of them another fate, both within three standard errors. In double the
        ! rounding is far below the error per step.
        control%tolerance = 2e-8_dp
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, coarse, status, given)
        control%tolerance = 1e-8_dp
        call boozer_mc_gpu_run(g, f, alpha_mass, 2.0_dp, energy, control, card, status, given, steps=count)
        if (status /= BOOZER_MC_OK) error stop 'run on the card'
        lost = count_of(cpu%kind == END_LOST)
        other = count_of(cpu%kind /= card%kind); allowed = count_of(cpu%kind /= coarse%kind)
        place = [median(abs(sqrt(cpu%s_end) - sqrt(card%s_end))), &
            median(abs(sqrt(cpu%s_end) - sqrt(coarse%s_end)))]
        farther = count_of(abs(sqrt(cpu%s_end) - sqrt(card%s_end)) > &
            abs(sqrt(cpu%s_end) - sqrt(coarse%s_end)))
        change = [maxval(abs(cpu%energy/cpu%born - 1)), maxval(abs(card%energy/card%born - 1))]
        print '(a,3i4,2(a,2es10.2),a,2i7,a,i4)', 'lost, other fate on the card and by the step: ', &
            lost, other, allowed, ', r: ', place, ', energy: ', change, ', steps ', minval(count), maxval(count), &
            ', farther than by the step: ', farther
        if (lost < 5 .or. lost > orbits - 5) error stop 'nothing tested'
        if (single) then
            if (other - allowed > 3*sqrt(real(other + allowed, dp)) .or. &
                farther > orbits/2 + 1.5_dp*sqrt(real(orbits, dp))) error stop 'ends'
        else
            if (other > allowed .or. place(1) > control%tolerance) error stop 'ends'
        end if
        if (change(2) > 2*change(1)) error stop 'energy'

        ! births of a beam: each with its own energy and weight, over ten lengths of |B|
        energies = energy*[(1/real(1 + mod(k, 3), dp), k=1, orbits)]
        control%t_max = control%t_max/20
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, cpu, status, given, energies, energies)
        if (status /= BOOZER_MC_OK) error stop 'run of a beam'
        call boozer_mc_gpu_run(g, f, alpha_mass, 2.0_dp, energy, control, card, status, given, energies, energies)
        if (status /= BOOZER_MC_OK) error stop 'run of a beam on the card'
        ! the same births are lost, and their energy is exact to the error of both orbits
        place(1) = maxval(abs(boozer_mc_loss(cpu, control%t_max) - boozer_mc_loss(card, control%t_max)))
        print '(a,f8.5,a,es10.2)', 'beam, lost: ', sum(boozer_mc_loss(cpu, control%t_max)*[1, 0, 0, 0]), &
            ', difference on the card: ', place(1)
        if (place(1) > 1e-6_dp) error stop 'beam'
        call boozer_mc_gpu_free(g)
    end subroutine gpu

    ! Derivative of the losses with respect to the births, where the losses are known: all births
    ! outside of the edge, none later. The births have the volume of the chart.
    subroutine losses()
        integer, parameter :: points = 5, radii = 80, markers = 200000, batches = 40
        real(dp), parameter :: outer = 0.75_dp, d = 1e-4_dp
        type(boozer_mc_control_t) :: control
        type(boozer_mc_end_t), allocatable :: ends(:)
        type(mc_plasma_t) :: ions
        type(mc_particle_t) :: alpha
        type(flux_point_t) :: e
        real(dp), allocatable :: places(:, :)
        real(dp) :: volume(radii), profile(points), slope(points, 2), error(points, 2), &
            expected(points), change(points), spread_of(points), part(points, 2, batches), &
            part_error(points, 2, batches)
        integer :: i, j, k
        profile = [1.0_dp, 0.9_dp, 0.7_dp, 0.4_dp, 0.1_dp]
        call boozer_mc_profiles(f, [(1e20_dp, k=1, points)], [(1e4_dp, k=1, points)], profile, status)
        if (status /= BOOZER_MC_OK) error stop 'profiles'
        allocate (places(4, markers))
        call boozer_mc_births(f, control%seed, places)
        control%collisions = .false.; control%edge = outer**2; control%t_max = 1e-12_dp
        alpha%mass = alpha_mass
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status, places)
        if (status /= BOOZER_MC_OK) error stop 'run'
        call boozer_mc_loss_births(f, ends, control%t_max, slope, error)
        volume = 0
        do i = 1, radii
            do j = 1, 24
                do k = 1, 24
                    call chart%evaluate((i - 0.5_dp)/radii, 2*pi*j/24, &
                        2*pi*k/(24*source%state%nfp), e)
                    volume(i) = volume(i) + abs(flux_jacobian(e))
                end do
            end do
        end do
        do k = 1, points
            change = [(merge(d, 0.0_dp, i == k), i=1, points)]
            expected(k) = (outside(profile*exp(change), volume, outer) - &
                outside(profile*exp(-change), volume, outer))/(2*d)
        end do
        print '(a,f7.4)', 'lost: ', count_of(ends%kind == END_LOST)/real(markers, dp)
        print '(a,5f9.5)', 'derivative by the births: ', slope(:, 1), 'standard error:           ', &
            error(:, 1), 'known:                    ', expected
        ! the points are correlated, so each is tested alone: 4 standard errors are 3e-4 for all five
        if (any(abs(slope(:, 1) - expected) > 4*error(:, 1))) error stop 'derivative'
        ! standard error of a batch against the spread of the batches: their ratio has a standard
        ! error of 1/sqrt(2*(batches - 1)) = 0.11
        do k = 1, batches
            call boozer_mc_loss_births(f, ends((k - 1)*markers/batches + 1:k*markers/batches), &
                control%t_max, part(:, :, k), part_error(:, :, k))
        end do
        spread_of = [(sqrt(sum((part(k, 1, :) - sum(part(k, 1, :))/batches)**2)/(batches - 1)), &
            k=1, points)]/(sum(part_error(:, 1, :), 2)/batches)
        print '(a,5f6.2)', 'spread of batches over the standard error: ', spread_of
        if (any(abs(spread_of - 1) > 0.45_dp)) error stop 'standard error'
        ! births times a number change no share
        if (abs(sum(slope(:, 1))) > 1e-12_dp) error stop 'scale'
    end subroutine losses

    ! Share of the births outside of r = outer with the volume of equal steps of r
    pure real(dp) function outside(births, volume, outer)
        real(dp), intent(in) :: births(:), volume(:), outer
        real(dp) :: born(size(volume)), x
        integer :: m, l
        do m = 1, size(volume)
            x = (m - 0.5_dp)/size(volume)*(size(births) - 1); l = int(x) + 1
            born(m) = volume(m)*((l - x)*births(l) + (x - l + 1)*births(l + 1))
        end do
        outside = sum(born(nint(outer*size(volume)) + 1:))/sum(born)
    end function outside

    real(dp) function median(x)
        real(dp), intent(in) :: x(:)
        integer :: k
        do k = 1, size(x)
            median = x(k)
            if (count_of(x <= median) >= size(x)/2 .and. count_of(x < median) <= size(x)/2) return
        end do
    end function median

    pure integer function count_of(mask)
        logical, intent(in) :: mask(:)
        count_of = count(mask)
    end function count_of

    pure real(dp) function fraction_of(x)
        real(dp), intent(in) :: x
        fraction_of = x - floor(x)
    end function fraction_of
end program test_boozer_mc_path
