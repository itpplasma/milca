!> Ways of an atom and around the plasma for test_boozer_mc_path: short, but with what the real ones do
module test_boozer_mc_path_flights
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t, rng_uniform
    use milca_boozer_mc, only: boozer_mc_exchange_t, boozer_mc_outside_t
    implicit none
    integer :: flights(2) = 0

    type, extends(boozer_mc_exchange_t) :: hop_t
    contains
        procedure :: flight => hop
    end type
    type, extends(boozer_mc_outside_t) :: around_t
        real(dp) :: time = 0
    contains
        procedure :: flight => pass
    end type
contains
    subroutine hop(self, marker, place, speed, pitch, g, lost)
        class(hop_t), intent(in) :: self
        integer, intent(in) :: marker
        real(dp), intent(inout) :: place(3), pitch
        real(dp), intent(in) :: speed
        type(rng_t), intent(inout) :: g
        logical, intent(out) :: lost
        real(dp) :: u(4)
        integer :: k
        do k = 1, 4
            call rng_uniform(g, u(k))
        end do
        !$omp atomic
        flights(1) = flights(1) + 1
        lost = u(1) < 0.1_dp .or. .not. (speed > 0 .and. marker > 0 .and. size(self%atoms) > 1)
        place(:2) = place(:2)*(0.7_dp + 0.3_dp*u(2)); place(3) = place(3) + u(3)
        pitch = 2*u(4) - 1
    end subroutine hop

    subroutine pass(self, marker, place, along, w, speed, t, g, lost)
        class(around_t), intent(in) :: self
        integer, intent(in) :: marker
        real(dp), intent(inout) :: place(3), along, t
        real(dp), intent(in) :: w, speed
        type(rng_t), intent(inout) :: g
        logical, intent(out) :: lost
        real(dp) :: u
        call rng_uniform(g, u)
        !$omp atomic
        flights(2) = flights(2) + 1
        t = t + self%time*u
        lost = u < 0.2_dp .or. .not. (w >= 0 .and. speed >= abs(along) .and. marker > 0)
        ! 0.7 around the axis
        if (.not. lost) place(:2) = 0.95_dp*[0.7648421873_dp*place(1) - 0.6442176872_dp*place(2), &
            0.6442176872_dp*place(1) + 0.7648421873_dp*place(2)]
    end subroutine pass
end module test_boozer_mc_path_flights

!> Orbits over fixed steps with their derivatives, and the GPU against the CPU (docs/markers.md).
!> Usage: test_boozer_mc_path CASE WOUT.
program test_boozer_mc_path
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cubic_spline, only: cubic_spline_eval
    use fortnum_status, only: fortnum_status_t
    use fortnum_tensor_bspline, only: tensor_bspline_eval_grad
    use milca_boozer_mc
    use milca_boozer_orbit_leaves, only: orbit_turn, orbit_kick
    use milca_boozer_mc_path
    use milca_boozer_mc_midpoint
    use milca_boozer_mc_gpu
    use milca_boozer_mc_score, only: boozer_mc_loss_births
    use milca_flux_chart, only: flux_point_t, flux_jacobian
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    use test_boozer_mc_path_flights, only: hop_t, around_t, flights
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
    case ('kicks'); call kicks()
    case ('midpoint'); call midpoint(.true.); call midpoint(.false.)
    case ('midpoint_losses'); call midpoint_losses()
    case ('gpu_double'); call gpu(.false., 0); call gpu(.false., 12)
    case ('gpu_single'); call gpu(.true., 0); call gpu(.true., 12)
    case ('gpu_collisions_double'); call gpu_collisions(.false., 0); call gpu_collisions(.false., 125)
    case ('gpu_collisions_single'); call gpu_collisions(.true., 0); call gpu_collisions(.true., 125)
    case ('gpu_midpoint_double'); call gpu_midpoint(.false.)
    case ('gpu_midpoint_single'); call gpu_midpoint(.true.)
    case ('gpu_flights_double'); call gpu_flights(.false., 0); call gpu_flights(.false., 125)
    case ('gpu_flights_single'); call gpu_flights(.true., 0); call gpu_flights(.true., 125)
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

    ! The implicit midpoint rule: second order against the steps of fifth order, a symplectic map,
    ! its JVP against differences and its VJP against the JVP. With B_r the form is canonical up to
    ! B_r d(u I) u only, without it exactly
    subroutine midpoint(radial)
        logical, intent(in) :: radial
        integer, parameter :: steps = 100
        real(dp), parameter :: e = 1e-4_dp
        type(midpoint_field_t) :: m
        real(dp) :: y(4, orbits), fine(4, orbits), error(3), dx(6, orbits), dy(4, orbits), l(4, orbits), &
            g(6, orbits), moved(4, orbits, 2, 2), worst(3), map(4, 4, orbits), d0(4, 4), d1(4, 4), &
            form(4, 4), z(4), scale(4), product(2, orbits)
        integer :: k, j, i
        if (.not. radial) then
            call boozer_mc_field(f, chart, source%state%nfp, source%b0, [32, 40, 32], status, .false.)
            if (status /= BOOZER_MC_OK) error stop 'field without B_r'
            call start()
        end if
        call midpoint_field(f, m)
        fine = y0
        call boozer_mc_path(f, km, w, h/4, 160, fine)
        do k = 1, 3
            i = 2**(k - 1)
            y = y0
            call midpoint_path(m, km, w, h/i, 40*i, y, status)
            if (status /= BOOZER_MC_OK) error stop 'no step'
            error(k) = norm2(y(:3, :) - fine(:3, :))/sqrt(3.0_dp*orbits)
        end do
        print '(a,l2,a,3es10.2,a,2f6.2)', 'B_r', radial, ', error of the place: ', error, ', orders ', &
            log(error(:2)/error(2:))/log(2.0_dp)
        if (abs(log(error(2)/error(3))/log(2.0_dp) - 2) > 0.1_dp) error stop 'order'

        call directions(dx, l)
        y = y0
        call midpoint_path_jvp(m, km, w, h, steps, y, dx, dy, status)
        do k = 1, 2; do j = 1, 2
            moved(:, :, j, k) = y0 + merge(1, -1, j == 1)*k*e*dx(:4, :)
            call midpoint_path(m, km + merge(1, -1, j == 1)*k*e*dx(6, 1), &
                w + merge(1, -1, j == 1)*k*e*dx(5, :), h, steps, moved(:, :, j, k), status)
        end do; end do
        scale = [1.0_dp, 1.0_dp, 1.0_dp, km*speed/f%weakest(1)]
        fine = (8*(moved(:, :, 1, 1) - moved(:, :, 2, 1)) - (moved(:, :, 1, 2) - moved(:, :, 2, 2)))/(12*e)
        worst(1) = maxval(maxval(abs(fine - dy)/spread(scale, 2, orbits), 1)/ &
            maxval(abs(dy)/spread(scale, 2, orbits), 1))
        y = y0
        call midpoint_path_vjp(m, km, w, h, steps, y, l, g, status)
        product(1, :) = sum(l*dy, 1); product(2, :) = sum(g*dx, 1)
        worst(2) = maxval(abs(product(1, :) - product(2, :))/sum(abs(l*dy), 1))
        ! 2 dX dY + dP dzeta before and after
        form = 0
        form(1, 2) = 2; form(2, 1) = -2; form(4, 3) = 1; form(3, 4) = -1
        do j = 1, 4
            dx = 0; dx(j, :) = 1
            y = y0
            call midpoint_path_jvp(m, km, w, h, steps, y, dx, map(:, j, :), status)
        end do
        worst(3) = 0
        do k = 1, orbits
            call midpoint_canonical(m, km, y0(:, k), z, d0)
            call midpoint_canonical(m, km, y(:, k), z, d1)
            d0 = matmul(transpose(d0), matmul(form, d0))
            d1 = matmul(d1, map(:, :, k))
            worst(3) = max(worst(3), maxval(abs(matmul(transpose(d1), matmul(form, d1)) - d0))/ &
                maxval(abs(d1))**2)
        end do
        print '(a,3es10.2)', 'JVP against differences, VJP against JVP, symplectic form: ', worst
        if (worst(1) > 1e-5_dp) error stop 'differences'
        if (worst(2) > 1e-10_dp) error stop 'pairing'
        if (worst(3) > merge(1e-6_dp, 1e-10_dp, radial)) error stop 'symplectic form'
    end subroutine midpoint

    ! Ions to their end by the midpoint rule against the adaptive steps, and the error of the energy,
    ! which stays where it is in a run ten times as long
    subroutine midpoint_losses()
        type(boozer_mc_control_t) :: control
        type(boozer_mc_end_t), allocatable :: ends(:), exact(:)
        type(mc_plasma_t) :: ions
        type(mc_particle_t) :: alpha
        real(dp) :: length, error(2), late(orbits)
        integer :: k, other
        control%collisions = .false.; control%tolerance = 1e-9_dp; control%edge = 0.8_dp
        control%t_max = 20*2*pi/(f%variation*speed)
        alpha%mass = alpha_mass
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, exact, status, given)
        if (status /= BOOZER_MC_OK) error stop 'run'
        control%integrator = 'midpoint'
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status, given)
        if (status == BOOZER_MC_OK) error stop 'adaptive steps under another name'
        if (.not. allocated(ends)) allocate (ends(orbits))
        do k = 1, 2
            ends = boozer_mc_end_t()
            ends%born = energy
            control%step_length = merge(0.0_dp, length, k == 1)
            call midpoint_run(f, alpha_mass, 2.0_dp, control, given, ends, status, length)
            if (status /= BOOZER_MC_OK) error stop 'midpoint'
            error(k) = norm2(pack(ends%energy/ends%born - 1, ends%kind == END_TIME))/ &
                sqrt(real(count_of(ends%kind == END_TIME), dp))
            if (k == 1) then
                other = count_of(ends%kind /= exact%kind)
                late = merge(abs(ends%t - exact%t)*speed/length, 0.0_dp, ends%kind == END_LOST .and. &
                    exact%kind == END_LOST .and. exact%t < control%t_max/4)
            end if
            control%t_max = 10*control%t_max
        end do
        print '(a,2i4,a,f6.2,a,2es10.2)', 'lost, other fate: ', count_of(exact%kind == END_LOST), other, &
            ', time of early losses, steps: ', maxval(late), ', error of the energy, short and long: ', error
        if (count_of(exact%kind == END_LOST) < 10) error stop 'no losses'
        if (other > 2) error stop 'fate'
        if (maxval(late) > 2) error stop 'time of the loss'
        if (error(1) > 1.5e-3_dp .or. error(2) > 1.5_dp*error(1)) error stop 'energy'
    end subroutine midpoint_losses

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
    subroutine gpu(single, tail)
        logical, intent(in) :: single
        integer, intent(in) :: tail !! markers per thread left to the CPU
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
        g%tail = tail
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

    ! The midpoint rule on the card takes the steps of the CPU and iterates as often, so that in double
    ! only rounding differs.
    subroutine gpu_midpoint(single)
        logical, intent(in) :: single
        type(boozer_mc_gpu_t) :: g
        type(boozer_mc_control_t) :: control
        type(boozer_mc_end_t) :: cpu(orbits), card(orbits)
        real(dp) :: length, other_length, place(orbits), time(orbits), error(2)
        logical :: both(orbits)
        integer :: other
        call boozer_mc_gpu_init(g, f, single, status)
        if (status /= BOOZER_MC_OK) error stop 'no card'
        g%lanes = 20 ! fewer than orbits, so that threads take new ones
        control%collisions = .false.; control%edge = 0.8_dp; control%integrator = 'midpoint'
        control%t_max = 200*2*pi/(f%variation*speed)
        cpu%born = energy; card%born = energy
        call midpoint_run(f, alpha_mass, 2.0_dp, control, given, cpu, status, length)
        if (status /= BOOZER_MC_OK) error stop 'midpoint'
        call boozer_mc_gpu_midpoint(g, f, alpha_mass, 2.0_dp, control, given, card, status, other_length)
        if (status /= BOOZER_MC_OK) error stop 'midpoint on the card'
        other = count_of(cpu%kind /= card%kind)
        both = cpu%kind == card%kind
        place = abs(sqrt(card%s_end) - sqrt(cpu%s_end)); time = abs(card%t - cpu%t)*speed/length
        error = [norm2(pack(cpu%energy/energy - 1, cpu%kind == END_TIME))/sqrt(real(count_of(cpu%kind == END_TIME), dp)), &
            norm2(pack(card%energy/energy - 1, card%kind == END_TIME))/sqrt(real(count_of(card%kind == END_TIME), dp))]
        print '(a,2i4,a,2es10.2,a,es10.2,a,2es10.2)', 'lost, other fate: ', count_of(cpu%kind == END_LOST), other, &
            ', r at the end, median and largest: ', median(pack(place, both)), maxval(place, both), &
            ', time of the loss, steps: ', median(pack(time, both .and. cpu%kind == END_LOST)), &
            ', error of the energy, CPU and card: ', error
        if (length /= other_length) error stop 'steps'
        if (count_of(cpu%kind == END_LOST) < 10) error stop 'no losses'
        if (any(cpu%prompt .neqv. card%prompt .and. both)) error stop 'prompt'
        if (other > merge(3, 1, single)) error stop 'fate'
        if (median(pack(place, both)) > merge(1e-4_dp, 1e-8_dp, single)) error stop 'place'
        if (median(pack(time, both .and. cpu%kind == END_LOST)) > merge(1e-3_dp, 1e-9_dp, single)) &
            error stop 'time of the loss'
        if (error(2) > 1.2_dp*error(1)) error stop 'energy'
        call boozer_mc_gpu_free(g)
    end subroutine gpu_midpoint

    ! Moments of the kicks over the normal numbers. The straight kick has the mean (v + a h) e and the
    ! covariance h (D_par e e + D_perp (1 - e e)) of its velocity. The turned one agrees with it to
    ! first order in h, so half the time divides their difference by four.
    subroutine kicks()
        ! Gauss and Hermite, exact up to the power 9
        real(dp), parameter :: node(5) = [-2.8569700138728_dp, -1.3556261799743_dp, 0.0_dp, &
            1.3556261799743_dp, 2.8569700138728_dp], weight(5) = [0.0112574113277_dp, &
            0.2220759220056_dp, 0.5333333333333_dp, 0.2220759220056_dp, 0.0112574113277_dp]
        real(dp), parameter :: v = 1.3_dp, along = 0.5_dp, drag = -0.4_dp, par = 0.3_dp, perp = 0.7_dp
        real(dp) :: mean(4, 2, 2), exact(4), x(4), h, pitch, across, out(2), error(2)
        integer :: i, j, k, l, m
        pitch = along/v; across = sqrt(v**2 - along**2)
        mean = 0
        do l = 1, 2
            h = 0.02_dp/2**(l - 1)
            do i = 1, 5
                do j = 1, 5
                    do k = 1, 5
                        do m = 1, 2
                            if (m == 1) then
                                call orbit_kick(v, along, across, drag, par, perp, h, node(i), &
                                    node(j), node(k), out(1), out(2))
                            else
                                ! no angle without a kick across
                                call orbit_turn(v, along, across, drag, par, perp, h, node(i), &
                                    node(j), node(k) + 1e-9_dp, out(1), out(2))
                            end if
                            x = [out(2), out(1)**2, out(2)**2, out(1)**2*out(2)]
                            mean(:, m, l) = mean(:, m, l) + weight(i)*weight(j)*weight(k)*x
                        end do
                    end do
                end do
            end do
            if (l == 1) then
                ! <v_z>, <v^2>, <v_z^2>, <v^2 v_z> of a normal distribution
                associate (a => v + drag*h)
                    exact(1) = a*pitch
                    exact(2) = a**2 + h*(par + 2*perp)
                    exact(3) = a**2*pitch**2 + h*(par*pitch**2 + perp*(1 - pitch**2))
                    exact(4) = a*pitch*(exact(2) + 2*h*par)
                end associate
                error(1) = maxval(abs(mean(:, 1, 1) - exact))
            end if
        end do
        error(2) = norm2(mean(:, 2, 1) - mean(:, 1, 1))/norm2(mean(:, 2, 2) - mean(:, 1, 2))
        print '(a,es10.2,a,f6.3,a,es10.2)', 'moments of the straight kick: ', error(1), &
            ', ratio of the differences at half the time: ', error(2), ', difference: ', &
            norm2(mean(:, 2, 2) - mean(:, 1, 2))
        if (error(1) > 1e-10_dp) error stop 'moments'
        if (abs(error(2) - 4) > 0.1_dp) error stop 'order'
    end subroutine kicks

    ! Collisions and tally on the card against the CPU, with the same random numbers. Births of the
    ! plasma and given ones, each of the latter with its own energy and weight.
    subroutine gpu_collisions(single, tail)
        logical, intent(in) :: single
        integer, intent(in) :: tail !! markers per thread left to the CPU
        integer, parameter :: markers = 2000
        type(boozer_mc_gpu_t) :: g
        type(boozer_mc_control_t) :: control
        type(boozer_mc_end_t), allocatable :: cpu(:), card(:), coarse(:)
        type(boozer_mc_tally_t) :: sums(3)
        type(mc_plasma_t) :: ions
        type(mc_particle_t) :: alpha
        real(dp) :: place(2), change(2), z(2), part(2), rates(5, 4, 10)
        real(dp), allocatable :: energies(:)
        integer :: k, i, other(2), farther
        ions%mass = [3.3435837768e-27_dp, 1.9944735e-26_dp]; ions%charge = [1.0_dp, 6.0_dp]
        ions%share = [0.88_dp, 0.02_dp]
        alpha%mass = alpha_mass
        call boozer_mc_profiles(f, [3e19_dp, 2.8e19_dp, 2e19_dp, 1.2e19_dp, 5e18_dp], &
            [600.0_dp, 500.0_dp, 400.0_dp, 200.0_dp, 50.0_dp], [1.0_dp, 0.8_dp, 0.4_dp, 0.1_dp, 0.0_dp], &
            status, [500.0_dp, 450.0_dp, 380.0_dp, 220.0_dp, 60.0_dp])
        if (status /= BOOZER_MC_OK) error stop 'profiles'
        call boozer_mc_gpu_init(g, f, single, status)
        g%tail = tail
        if (status /= BOOZER_MC_OK) error stop 'no card'
        do k = 1, 3
            sums(k)%shells = 10; sums(k)%lowest = log(1e2_dp*qe); sums(k)%spacing = 1.5_dp
        end do
        do i = 1, 10
            rates(:, :, i) = reshape([(0.1_dp*i*fraction_of(k*0.618033989_dp), k=1, 20)], [5, 4])
        end do
        do k = 1, 3
            sums(k)%rate = rates
        end do

        ! some collisions long: orbits and sums to rounding
        control%markers = markers; control%tolerance = 1e-8_dp; control%edge = 0.8_dp
        control%t_max = 2*pi/(f%variation*speed)
        g%lanes = 300
        do k = 1, 3
            sums(k)%age = control%t_max*[0.0_dp, 0.3_dp, 0.31_dp, 1.0_dp]
        end do
        control%collision_steps = 4
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, cpu, status, tally=sums(1))
        if (status /= BOOZER_MC_OK) error stop 'run'
        call boozer_mc_gpu_run(g, f, alpha_mass, 2.0_dp, energy, control, card, status, ions=ions, &
            tally=sums(2))
        if (status /= BOOZER_MC_OK) error stop 'run on the card'
        place = [maxval(abs(cpu%s_end - card%s_end)), maxval(abs(cpu%energy - card%energy))/energy]
        change(1) = maxval(abs(cpu%energy/energy - 1))
        other(1) = count_of(cpu%kind /= card%kind .or. (cpu%prompt .neqv. card%prompt))
        control%tolerance = 2e-8_dp
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, coarse, status)
        if (status /= BOOZER_MC_OK) error stop 'coarse run'
        farther = count_of(abs(cpu%s_end - card%s_end) > abs(cpu%s_end - coarse%s_end))
        ! each quantity over its largest sum
        part = [maxval(abs(sum(sums(1)%shell, 4) - sum(sums(2)%shell, 4))/ spread(spread(max( &
            maxval(maxval(abs(sum(sums(1)%shell, 4)), 3), 2), tiny(1.0_dp)), 2, 10), 3, 3)), &
            max(maxval(abs(sums(1)%lost - sums(2)%lost)/maxval(sums(1)%lost)), &
            maxval(abs(sums(1)%alive(2, :, :) - sums(2)%alive(2, :, :)))/maxval(sums(1)%alive(2, :, :)))]
        print '(a,2es10.2,a,es10.2,a,2es10.2,3(a,i0))', 'short, s and energy: ', place, ' of a change ', &
            change(1), ', sums: ', part, ', other fate: ', other(1), ', lost: ', count_of(cpu%kind == END_LOST), &
            ', farther than by the step: ', farther
        if (change(1) < 1e-2_dp .or. count_of(cpu%kind == END_LOST) < 20) error stop 'nothing tested'
        ! In double rounding stays below the error of a hundred steps, of some hundreds. In single it
        ! moves the steps and with them the times of the collisions, so that the kicks of an orbit
        ! differ: by no more than with twice the error per step, in half of the orbits within three
        ! standard errors.
        if (single) then
            if (farther > markers/2 + 1.5_dp*sqrt(real(markers, dp))) error stop 'short'
        else
            if (any([place, part] > 1e-6_dp) .or. other(1) > 0) error stop 'short'
        end if

        ! Until they are slowed down or lost: the same births and random numbers, but orbits that part.
        ! The card may differ from the CPU as another error per step does.
        control%collision_steps = 32; control%tolerance = 1e-7_dp; control%t_max = 1.0_dp
        energies = energy*[(1/real(1 + mod(k, 3), dp), k=1, orbits*20)]
        do k = 1, 3
            sums(k)%age = [0.0_dp, 1e-3_dp, 1.0_dp]
        end do
        call long(ions, control, cpu, sums(1), energies)
        call boozer_mc_gpu_run(g, f, alpha_mass, 2.0_dp, energy, control, card, status, many(), &
            energies, energies, ions=ions, tally=sums(2))
        if (status /= BOOZER_MC_OK) error stop 'long run on the card'
        control%tolerance = 2e-7_dp
        call long(ions, control, coarse, sums(3), energies)
        other = [count_of(cpu%kind /= card%kind), count_of(cpu%kind /= coarse%kind)]
        ! energy given to the electrons and lost, in standard errors of the difference between batches
        z = [deviation(heat(sums(1), TALLY_ELECTRONS) - heat(sums(2), TALLY_ELECTRONS)), &
            deviation(sum(sums(1)%lost(2, 2, :, :), 1) - sum(sums(2)%lost(2, 2, :, :), 1))]
        ! births = given to the plasma + joined + lost, each sum from the card
        change(2) = abs(sum(sums(2)%shell(TALLY_ELECTRONS:TALLY_THERMAL, :, :, :)) + sum(sums(2)%lost(2, :, :, :)) &
            + sum(sums(2)%alive(2, 3, :)) - sum(energies**2))/sum(energies**2)
        print '(a,2i5,a,i0,a,2f6.2,a,es10.2)', 'long, other fate on the card and by the step: ', other, &
            ' of ', size(cpu), ', electrons and losses in standard errors: ', z, ', balance: ', change(2)
        print '(a,3f9.5)', 'share of the energy to electrons, ions, lost: ', &
            [sum(heat(sums(2), TALLY_ELECTRONS)), sum(heat(sums(2), TALLY_IONS)), &
            sum(sums(2)%lost(2, :, :, :))]/sum(energies**2)
        if (count_of(cpu%kind == END_THERMAL) < 200 .or. count_of(cpu%kind == END_LOST) < 200) &
            error stop 'nothing tested'
        if (other(1) - other(2) > merge(4*sqrt(real(sum(other), dp)), 0.0_dp, single)) error stop 'ends'
        if (any(abs(z) > 4)) error stop 'sums'
        if (change(2) > 1e-10_dp) error stop 'balance'
        call boozer_mc_gpu_free(g)
    end subroutine gpu_collisions

    ! Charge exchange and ways outside of the plasma, which the host does, against the CPU: one marker
    ! makes several of both, takes odd counts of random numbers and ends in either.
    subroutine gpu_flights(single, tail)
        logical, intent(in) :: single
        integer, intent(in) :: tail !! markers per thread left to the CPU
        integer, parameter :: markers = 3000
        type(boozer_mc_gpu_t) :: g
        type(boozer_mc_control_t) :: control
        type(boozer_mc_end_t), allocatable :: cpu(:), card(:), coarse(:)
        type(boozer_mc_tally_t) :: sums(3)
        type(mc_plasma_t) :: ions
        type(mc_particle_t) :: proton
        type(hop_t) :: hop
        type(around_t) :: around
        real(dp) :: place, part(3), z(2), balance
        integer :: k, other(2), farther
        ions%mass = [3.3435837768e-27_dp]; ions%charge = [1.0_dp]; ions%share = [1.0_dp]
        proton%mass = alpha_mass
        call boozer_mc_profiles(f, [3e19_dp, 2.8e19_dp, 2e19_dp, 1.2e19_dp, 5e18_dp], &
            [600.0_dp, 500.0_dp, 400.0_dp, 200.0_dp, 50.0_dp], [1.0_dp, 0.8_dp, 0.4_dp, 0.1_dp, 0.0_dp], &
            status)
        if (status /= BOOZER_MC_OK) error stop 'profiles'
        call boozer_mc_gpu_init(g, f, single, status)
        g%tail = tail
        if (status /= BOOZER_MC_OK) error stop 'no card'
        control%markers = markers; control%tolerance = 1e-8_dp; control%edge = 0.4_dp
        control%t_max = 6*pi/(f%variation*speed); control%collision_steps = 4
        g%lanes = 700
        ! some three charge exchanges per ion, more at the edge
        hop%atoms = [1.0_dp, 1.0_dp, 3.0_dp]
        hop%atoms = hop%atoms*3/(control%t_max*hop%rate(0.0_dp, speed))
        around%time = control%t_max/20
        do k = 1, 3
            sums(k)%shells = 10; sums(k)%age = control%t_max*[0.0_dp, 0.3_dp, 0.31_dp, 1.0_dp]
        end do
        call boozer_mc_run(f, ions, proton, 1.0_dp, energy, control, cpu, status, tally=sums(1), &
            exchange=hop, outside=around)
        if (status /= BOOZER_MC_OK) error stop 'run'
        flights = 0
        call boozer_mc_gpu_run(g, f, alpha_mass, 1.0_dp, energy, control, card, status, ions=ions, &
            tally=sums(2), exchange=hop, outside=around)
        if (status /= BOOZER_MC_OK) error stop 'run on the card'
        print '(a,2i6,a,2i6)', 'flights of atoms and outside: ', flights, ', lost in them: ', &
            count_of(card%kind == END_EXCHANGE), count_of(card%kind == END_LOST)
        if (any(flights < markers/4) .or. count_of(card%kind == END_EXCHANGE) < 100 .or. &
            count_of(card%kind == END_LOST) < 100) error stop 'nothing tested'
        control%tolerance = 2e-8_dp
        call boozer_mc_run(f, ions, proton, 1.0_dp, energy, control, coarse, status, tally=sums(3), &
            exchange=hop, outside=around)
        if (status /= BOOZER_MC_OK) error stop 'coarse run'
        place = maxval(abs(cpu%s_end - card%s_end))
        other = [count_of(cpu%kind /= card%kind .or. (cpu%prompt .neqv. card%prompt)), &
            count_of(cpu%kind /= coarse%kind .or. (cpu%prompt .neqv. coarse%prompt))]
        farther = count_of(abs(cpu%s_end - card%s_end) > abs(cpu%s_end - coarse%s_end))
        part = [maxval(abs(sum(sums(1)%shell(TALLY_NUMBER, :, :, :) - sums(2)%shell(TALLY_NUMBER, :, :, :), 3)))/ &
            maxval(sum(sums(1)%shell(TALLY_NUMBER, :, :, :), 3)), &
            maxval(abs(sums(1)%lost - sums(2)%lost))/maxval(sums(1)%lost), &
            maxval(abs(sums(1)%alive - sums(2)%alive))/maxval(sums(1)%alive)]
        z = [deviation(sum(sums(1)%lost(2, TALLY_EXCHANGE, :, :), 1) - sum(sums(2)%lost(2, TALLY_EXCHANGE, :, :), 1)), &
            deviation(sum(sums(1)%lost(2, TALLY_ORBIT, :, :), 1) - sum(sums(2)%lost(2, TALLY_ORBIT, :, :), 1))]
        balance = abs(sum(sums(2)%shell(TALLY_ELECTRONS:TALLY_THERMAL, :, :, :)) + sum(sums(2)%lost(2, :, :, :)) &
            + sum(sums(2)%alive(2, 4, :)) - markers*energy)/(markers*energy)
        print '(a,es10.2,a,3es10.2,a,2i5,a,i0,a,2f6.2,a,es10.2)', 's: ', place, ', sums: ', part, &
            ', other fate on the card and by the step: ', other, ', farther than by the step: ', farther, &
            ', losses in standard errors: ', z, ', balance: ', balance
        ! as in gpu_collisions: in double to rounding, in single as another error per step
        if (single) then
            if (other(1) - other(2) > 4*sqrt(real(sum(other), dp)) .or. any(abs(z) > 4)) error stop 'single'
        else
            if (any([place, part] > 1e-6_dp) .or. other(1) > 0) error stop 'double'
        end if
        if (balance > 1e-10_dp) error stop 'balance'
        call boozer_mc_gpu_free(g)
    end subroutine gpu_flights

    ! Births of start with their own energies, which are the weights as well, to the end
    subroutine long(ions, control, ends, sums, energies)
        type(mc_plasma_t), intent(in) :: ions
        real(dp), intent(in) :: energies(:)
        type(boozer_mc_control_t), intent(in) :: control
        type(boozer_mc_end_t), allocatable, intent(out) :: ends(:)
        type(boozer_mc_tally_t), intent(inout) :: sums
        type(mc_particle_t) :: alpha
        alpha%mass = alpha_mass
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status, many(), &
            energies, energies, sums)
        if (status /= BOOZER_MC_OK) error stop 'long run'
    end subroutine long

    function many() result(x)
        real(dp) :: x(4, orbits*20)
        integer :: k
        do k = 1, 20
            x(:, (k - 1)*orbits + 1:k*orbits) = given
        end do
    end function many

    pure function heat(sums, quantity) result(x)
        type(boozer_mc_tally_t), intent(in) :: sums
        integer, intent(in) :: quantity
        real(dp) :: x(sums%batches)
        x = sum(sum(sums%shell(quantity, :, :, :), 1), 1)
    end function heat

    pure real(dp) function deviation(x)
        real(dp), intent(in) :: x(:)
        deviation = sum(x)/sqrt(sum((x - sum(x)/size(x))**2)*size(x)/(size(x) - 1))
    end function deviation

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
