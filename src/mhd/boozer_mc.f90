!> Fast ions in the confined plasma, followed in Boozer angles
!> (docs/wall-loads.md, "Confined region").
!>
!> The guiding centre needs |B|, the radial covariant component B_r and the
!> profiles iota, G and I only (boozer_drift), r = sqrt(s). |B| and B_r/r are one
!> tensor B-spline over (r, theta, zeta). Rows beyond the axis, the values at
!> (r, theta + pi), keep them smooth there, and the orbit is stepped in
!> r cos(theta), r sin(theta) with Dormand and Prince's 5(4) pair at a given
!> error per step. Each thread evaluates the field for a set of markers
!> together. A marker that crosses s = 1 is lost. All output times follow from
!> one run, which keeps the time and the energy at the end of each marker.
module milca_boozer_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use fortnum_ode_rk54_device, only: rk54_state4_t, rk54_controls4_t, rk54_initialize4, &
        rk54_request4, rk54_supply4, RK54_DORMAND_PRINCE_TUNED, RK54_ACCEPTED, RK54_REJECTED
    use fortnum_rng, only: rng_t, rng_uniform
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval, tensor_bspline_eval_grad
    use milca_boozer_orbit_leaves, only: boozer_drift
    use milca_edge_background_3d, only: BG_NF, BG_N, BG_T
    use milca_edge_impurity_mc, only: marker_rng
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_collide
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: boozer_mc_field_t, boozer_mc_field, boozer_mc_profiles, boozer_mc_control_t, &
        boozer_mc_end_t, boozer_mc_run, boozer_mc_loss, boozer_mc_drift
    integer, parameter, public :: BOOZER_MC_OK = 0, BOOZER_MC_BAD_INPUT = 1, BOOZER_MC_CHART = 2
    integer, parameter, public :: END_TIME = 1, END_THERMAL = 2, END_LOST = 3
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> The field closer to the axis than r = axis is that at r = axis, so that
    !> the interpolation error is never divided by a smaller radius.
    !> markers advanced together, degree of the spline, rows beyond the axis
    integer, parameter :: lanes = 32, degree = 5, beyond = 6
    real(dp), parameter :: axis = 1e-3_dp, core = 0.05_dp
    !> collisions act after this share of the collision time, at most after
    !> collision_steps steps
    real(dp), parameter :: collision_share = 2e-3_dp
    integer, parameter :: collision_steps = 32
    !> longest step over the length in which |B| changes by its variation
    real(dp), parameter :: longest = 1

    type :: boozer_mc_field_t
        integer :: nfp = 1
        !> d psi/ds [Wb/rad], rate of change of |B| along the field [1/m]
        real(dp) :: psi_s = 0, variation = 0
        !> largest deviation of the covariant components from G and I, over G
        real(dp) :: deviation = 0
        real(dp), allocatable :: r(:)
        type(tensor_bspline_t) :: b
        !> iota and G [T m], and I over s
        type(cubic_spline_t) :: flux, current
        !> smallest |B| and dV/ds up to a factor at r
        real(dp), allocatable :: weakest(:), density(:)
        !> electron density [m^-3], temperature [J] and births over r
        logical :: plasma = .false.
        type(cubic_spline_t) :: profile
        real(dp), allocatable :: births(:)
    end type

    type :: boozer_mc_control_t
        integer :: markers = 1000
        integer(int64) :: seed = 1
        !> error per step in r and the angles, end of the run [s], energy of a
        !> thermal particle over T
        real(dp) :: tolerance = 1e-6_dp, t_max = 1, thermal_factor = 1.5_dp
        logical :: collisions = .true.
        !> s at which a marker is lost
        real(dp) :: edge = 1
    end type

    type :: boozer_mc_end_t
        integer :: kind = 0
        !> time [s], energy at the end and at birth [J], s, pitch and |B| at birth
        real(dp) :: t = 0, energy = 0, born = 0, s = 0, pitch = 0, b = 0
        !> s and Boozer angles at the end
        real(dp) :: s_end = 0, theta = 0, zeta = 0
    end type
contains

    !> Table of a chart in Boozer angles, the field in units of unit [T], on
    !> n(1) radii, n(2) and n(3) angles in one field period. Without radial the
    !> component B_r is left out, as in codes with B = I grad theta + G grad zeta.
    !> strength, |B| [T] at the same places, replaces that of the chart. A field whose
    !> deviation is above limit has no Boozer angles and is refused.
    subroutine boozer_mc_field(f, chart, nfp, unit, n, status, radial, strength, &
            limit)
        type(boozer_mc_field_t), intent(out) :: f
        class(flux_equilibrium_t), intent(in) :: chart
        integer, intent(in) :: nfp, n(3)
        real(dp), intent(in) :: unit
        integer, intent(out) :: status
        logical, intent(in), optional :: radial
        real(dp), intent(in), optional :: strength(:, :, :), limit
        real(dp), allocatable :: b(:, :, :, :), y(:, :, :, :), g(:, :), i(:, :), profile(:, :), &
            r(:), psi(:), theta(:), zeta(:), df(:, :, :), value(:, :), x(:, :)
        real(dp) :: field(3), change, deviation, most
        type(flux_point_t) :: e
        type(fortnum_status_t) :: fs
        integer :: j, k, l, m
        status = BOOZER_MC_BAD_INPUT
        if (nfp < 1 .or. minval(n) <= 2*beyond .or. mod(n(2), 2) /= 0) return
        f%nfp = nfp
        f%r = [((2*j - 1.0_dp)/(2*n(1) - 1), j=1, n(1))]
        theta = [(2*pi*(j - 1)/n(2), j=1, n(2))]
        zeta = [(2*pi*(j - 1)/(n(3)*nfp), j=1, n(3))]
        allocate (b(2, n(1), n(2), n(3)), g(n(2), n(3)), i(n(2), n(3)), profile(n(1), 3), &
            psi(n(1)), f%weakest(n(1)), f%density(n(1)))
        deviation = 0
        !$omp parallel do schedule(dynamic) private(k, l, e, field, g, i) &
        !$omp& reduction(max: deviation)
        do j = 1, n(1)
            do l = 1, n(3)
                do k = 1, n(2)
                    call chart%evaluate(f%r(j), theta(k), zeta(l), e)
                    field = flux_field(e)*unit
                    b(:, j, k, l) = [norm2(field), dot_product(field, e%xu(:, 1))/f%r(j)]
                    i(k, l) = dot_product(field, e%xu(:, 2))
                    g(k, l) = dot_product(field, e%xu(:, 3))
                end do
            end do
            profile(j, :) = [e%iota, sum(g)/size(g), sum(i)/size(i)]
            deviation = max(deviation, maxval(abs(g - profile(j, 2)))/abs(profile(j, 2)), &
                maxval(abs(i - profile(j, 3)))/abs(profile(j, 2)))
            psi(j) = e%psi1*unit/(2*f%r(j))
            f%weakest(j) = minval(b(1, j, :, :))
            f%density(j) = abs(profile(j, 2) + profile(j, 1)*profile(j, 3))* &
                sum(1/b(1, j, :, :)**2)/(n(2)*n(3))
        end do
        !$omp end parallel do
        f%deviation = deviation
        if (present(radial)) then
            if (.not. radial) b(2, :, :, :) = 0
        end if
        if (present(strength)) then
            if (any(shape(strength) /= n)) return
            b(1, :, :, :) = strength
        end if
        most = 0.02_dp
        if (present(limit)) most = limit
        status = BOOZER_MC_CHART
        if (.not. all(b(1, :, :, :) > 0) .or. f%deviation > most) return
        f%psi_s = psi(n(1))
        if (maxval(abs(psi - f%psi_s)) > 1e-6_dp*abs(f%psi_s)) return
        call regular_core(f%r, b(1, :, :, :))
        call regular_core(f%r, b(2, :, :, :))
        allocate (y(2, 1 - beyond:n(1), n(2), n(3)))
        y(:, 1:, :, :) = b
        do j = 1, beyond
            y(:, 1 - j, :, :) = cshift(b(:, j, :, :), n(2)/2, dim=2)
        end do
        r = [((2*j - 1.0_dp)/(2*n(1) - 1), j=1 - beyond, n(1))]
        call tensor_bspline_init(f%b, r, theta, zeta, y, degree, [.false., .true., .true.], &
            [0.0_dp, 2*pi, 2*pi/nfp], fs)
        if (fs%code /= FORTNUM_OK) return
        ! no current within the axis: I(0) = 0, which I/r in the drift needs
        call cubic_spline_init([0.0_dp, f%r**2], reshape([0.0_dp, profile(:, 3)], [n(1) + 1, 1]), &
            f%current, m)
        if (m /= 0) return
        call cubic_spline_init(f%r**2, profile(:, :2), f%flux, m)
        if (m /= 0) return
        ! root mean square of the change along the field over that of |B|
        allocate (x(3, n(2)*n(3)), value(2, n(2)*n(3)), df(3, 2, n(2)*n(3)))
        do j = n(1)/4, n(1), max(n(1)/8, 1)
            do l = 1, n(3)
                do k = 1, n(2)
                    x(:, k + n(2)*(l - 1)) = [f%r(j), theta(k), zeta(l)]
                end do
            end do
            call tensor_bspline_eval_grad(f%b, x, value, df, fs)
            change = norm2(value(1, :)*(profile(j, 1)*df(2, 1, :) + df(3, 1, :)))/ &
                abs(profile(j, 2) + profile(j, 1)*profile(j, 3))
            f%variation = max(f%variation, &
                change/norm2(value(1, :) - sum(value(1, :))/size(value, 2)))
        end do
        status = BOOZER_MC_OK
    end subroutine boozer_mc_field

    !> Below s = core the harmonics m of q = |B| or B_r/r in theta are r^m times a
    !> cubic in s fitted to the radii outside, as libneo does for the harmonics of an
    !> equilibrium file (s_to_rho_polyfit). |B| and B_r dr are regular at the axis
    !> only in this form, and the innermost surfaces of a file are noisy.
    subroutine regular_core(r, q)
        real(dp), intent(in) :: r(:)
        real(dp), intent(inout) :: q(:, :, :)
        integer, parameter :: degree = 3, window = 2*(degree + 1) + 2
        real(dp) :: v(window, 0:degree), tri(0:degree, 0:degree), x(size(r)), h(size(q, 2)), &
            c(0:degree)
        real(dp), allocatable :: inner(:, :, :)
        integer :: first, nt, m, part, j, k, l
        first = findloc(r**2 >= core, .true., 1)
        if (first == 1 .or. first + window - 1 > size(r)) return
        nt = size(q, 2)
        x = r**2/r(first)**2 - 1
        ! orthonormal columns of the powers of x on the window
        do j = 0, degree
            v(:, j) = x(first:first + window - 1)**j
            do k = 0, j - 1
                tri(k, j) = dot_product(v(:, k), v(:, j))
                v(:, j) = v(:, j) - tri(k, j)*v(:, k)
            end do
            tri(j, j) = norm2(v(:, j))
            v(:, j) = v(:, j)/tri(j, j)
        end do
        allocate (inner(first - 1, nt, size(q, 3)), source=0.0_dp)
        !$omp parallel do private(m, part, h, c, j, k)
        do l = 1, size(q, 3)
            do m = 0, nt/2 - 1
                do part = 0, merge(0, 1, m == 0)
                    h = [(cos(m*2*pi*(j - 1)/nt - part*pi/2), j=1, nt)]
                    c = merge(1, 2, m == 0)/real(nt, dp)*matmul(matmul(q(first:first + window - 1, &
                        :, l), h)*(r(first)/r(first:first + window - 1))**m, v)
                    do j = degree, 0, -1
                        c(j) = (c(j) - dot_product(tri(j, j + 1:), c(j + 1:)))/tri(j, j)
                    end do
                    do k = 1, first - 1
                        inner(k, :, l) = inner(k, :, l) + (r(k)/r(first))**m* &
                            (c(0) + x(k)*(c(1) + x(k)*(c(2) + x(k)*c(3))))*h
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        q(:first - 1, :, :) = inner
    end subroutine regular_core

    !> Electron density [m^-3], temperature [eV] and births, up to a factor, at
    !> equal distances of r = sqrt(s) from 0 to 1.
    subroutine boozer_mc_profiles(f, density, temperature, births, status)
        type(boozer_mc_field_t), intent(inout) :: f
        real(dp), intent(in) :: density(:), temperature(:), births(:)
        integer, intent(out) :: status
        integer :: k
        status = BOOZER_MC_BAD_INPUT
        if (size(density) < 4 .or. size(temperature) /= size(density) .or. &
            size(births) /= size(density)) return
        if (minval(density) < 0 .or. minval(temperature) <= 0 .or. minval(births) < 0 .or. &
            .not. maxval(births) > 0) return
        call cubic_spline_init([((k - 1.0_dp)/(size(density) - 1), k=1, size(density))], &
            reshape([density, temperature*qe], [size(density), 2]), f%profile, k)
        if (k /= 0) return
        f%births = births
        f%plasma = .true.
        status = BOOZER_MC_OK
    end subroutine boozer_mc_profiles

    !> Follow the markers until they are lost, slowed down or t_max is over.
    !> The plasma holds the ions, the density and the temperature belong to f.
    !> given holds s, theta, zeta and v_par/v of each birth, instead of births from
    !> the rate of f. Without collisions it needs no plasma.
    subroutine boozer_mc_run(f, ions, particle, charge, energy, control, ends, status, given)
        type(boozer_mc_field_t), intent(in) :: f
        type(mc_plasma_t), intent(in) :: ions
        type(mc_particle_t), intent(in) :: particle
        real(dp), intent(in) :: charge, energy !! charge number, energy at birth [J]
        type(boozer_mc_control_t), intent(in) :: control
        type(boozer_mc_end_t), allocatable, intent(out) :: ends(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: given(:, :)
        integer :: next
        status = BOOZER_MC_BAD_INPUT
        if (control%collisions .or. .not. present(given)) then
            if (.not. f%plasma .or. .not. allocated(ions%mass)) return
        end if
        if (.not. (particle%mass > 0 .and. charge > 0 .and. energy > 0 .and. control%markers > 0 &
            .and. control%tolerance > 0 .and. control%t_max > 0 .and. control%edge > 0 &
            .and. control%edge <= 1)) return
        if (present(given)) then
            if (size(given, 1) /= 4 .or. size(given, 2) < 1) return
            if (.not. (all(given(1, :) >= 0 .and. given(1, :) < control%edge) .and. &
                all(abs(given(4, :)) <= 1))) return
            allocate (ends(size(given, 2)))
        else
            allocate (ends(control%markers))
        end if
        next = 0
        !$omp parallel
        call follow(f, ions, particle, charge, energy, control, next, ends, given)
        !$omp end parallel
        status = BOOZER_MC_OK
    end subroutine boozer_mc_run

    !> The markers of one thread. next is the last marker taken by any thread.
    subroutine follow(f, ions, particle, charge, energy, control, next, ends, given)
        type(boozer_mc_field_t), intent(in) :: f
        type(mc_plasma_t), intent(in) :: ions
        type(mc_particle_t), intent(in) :: particle
        real(dp), intent(in) :: charge, energy
        type(boozer_mc_control_t), intent(in) :: control
        integer, intent(inout) :: next
        type(boozer_mc_end_t), intent(inout) :: ends(:)
        real(dp), intent(in), optional :: given(:, :)
        type(rk54_state4_t) :: s(lanes)
        type(rk54_controls4_t) :: step(lanes)
        type(rng_t) :: g(lanes)
        ! at the last collision: time, speed; mu/(Z e); time between collisions
        real(dp), dimension(lanes) :: since, last, w, pause, before
        ! time and place at the start of the step
        real(dp) :: from(4, lanes)
        real(dp) :: y(4, lanes), d(4, lanes), b(lanes), km, nu, background(BG_NF), &
            slope(3, BG_NF), v(3), speed, p(2), p_r(2), t
        integer, dimension(lanes) :: marker, wait
        integer :: active, k, request
        real(dp) :: edge
        logical :: fresh
        edge = sqrt(control%edge)
        km = particle%mass/(charge*qe)
        background = 0; slope = 0
        active = 0
        do k = 1, lanes
            call fill(k, fresh)
        end do
        do while (active > 0)
            call boozer_mc_drift(f, km, w(:active), y(:, :active), d(:, :active), b(:active))
            k = 1
            do while (k <= active)
                call rk54_supply4(s(k), step(k), d(:, k), t, y(:, k), request)
                if (request == RK54_REJECTED) call rk54_request4(s(k), step(k), t, y(:, k), request)
                if (request == RK54_ACCEPTED) then
                    call accepted()
                else
                    k = k + 1
                end if
            end do
        end do
    contains
        ! End, collision or next step of lane k after a step.
        subroutine accepted()
            if (hypot(y(1, k), y(2, k)) >= edge) then
                call cross_edge()
                ! collisionless since the last collision, so at its speed
                call finish(END_LOST)
                return
            end if
            wait(k) = wait(k) - 1
            if (wait(k) <= 0 .or. t - since(k) >= pause(k) .or. t >= control%t_max) then
                b(k) = strength(f, hypot(y(1, k), y(2, k)), atan2(y(2, k), y(1, k)), y(3, k))
                v(3) = y(4, k)*b(k)/km
                speed = sqrt(v(3)**2 + 2*w(k)*b(k)/km)
                if (control%collisions) then
                    ! the motion keeps the speed, the scheme up to its error
                    v(3) = v(3)*last(k)/speed
                    v(1) = sqrt(max(last(k)**2 - v(3)**2, 0.0_dp)); v(2) = 0
                    call cubic_spline_eval(f%profile, hypot(y(1, k), y(2, k)), p, p_r)
                    background(BG_N) = max(p(1), 0.0_dp)
                    background(BG_T) = max(p(2), 1e-3_dp*qe)
                    call mc_collide(ions, particle, charge, background, slope, &
                        [0.0_dp, 0.0_dp, b(k)], t - since(k), g(k), v, nu)
                    last(k) = norm2(v)
                    s(k)%y(4) = km*v(3)/b(k)
                    s(k)%stage = 1 ! the derivative has changed
                    w(k) = km*(last(k)**2 - v(3)**2)/(2*b(k))
                    call scales(k)
                    pause(k) = collision_share/max(nu, tiny(1.0_dp))
                else
                    last(k) = speed
                end if
                since(k) = t
                wait(k) = collision_steps
                if (control%collisions .and. particle%mass*last(k)**2/2 < &
                    control%thermal_factor*background(BG_T)) then
                    call finish(END_THERMAL)
                    return
                else if (t >= control%t_max) then
                    call finish(END_TIME)
                    return
                end if
            end if
            before(k) = t
            from(:, k) = s(k)%y
            call rk54_request4(s(k), step(k), t, y(:, k), request)
            k = k + 1
        end subroutine accepted

        ! Time and place where the step crosses the edge, on the cubic through both ends with
        ! their rates.
        subroutine cross_edge()
            real(dp) :: ends_y(4, 2), rates(4, 2), field(2), h, share, lower, upper, place(4)
            integer :: i
            ends_y(:, 1) = from(:, k); ends_y(:, 2) = y(:, k)
            call boozer_mc_drift(f, km, [w(k), w(k)], ends_y, rates, field)
            h = t - before(k)
            lower = 0; upper = 1
            do i = 1, 50
                share = (lower + upper)/2
                place = (1 - share)*ends_y(:, 1) + share*ends_y(:, 2) + share*(1 - share)*( &
                    (1 - share)*(h*rates(:, 1) - ends_y(:, 2) + ends_y(:, 1)) - &
                    share*(h*rates(:, 2) - ends_y(:, 2) + ends_y(:, 1)))
                if (hypot(place(1), place(2)) >= edge) then
                    upper = share
                else
                    lower = share
                end if
            end do
            t = before(k) + share*h
            y(:, k) = place
        end subroutine cross_edge

        ! Error and longest step of a lane at its speed.
        subroutine scales(lane)
            integer, intent(in) :: lane
            step(lane)%method = RK54_DORMAND_PRINCE_TUNED
            step(lane)%rtol = 0
            step(lane)%atol = control%tolerance*[1.0_dp, 1.0_dp, 1.0_dp, km*last(lane)/f%weakest(1)]
            step(lane)%hmin = 0
            step(lane)%hmax = longest/(f%variation*last(lane))
        end subroutine scales

        subroutine finish(kind)
            integer, intent(in) :: kind
            associate (e => ends(marker(k)))
                e%kind = kind; e%t = t; e%energy = particle%mass*last(k)**2/2
                e%s_end = y(1, k)**2 + y(2, k)**2
                e%theta = atan2(y(2, k), y(1, k)); e%zeta = y(3, k)
            end associate
            call fill(k, fresh)
            if (fresh) k = k + 1
        end subroutine finish

        ! Next marker in a lane, which has not moved yet, or the last lane if
        ! there is none.
        subroutine fill(lane, fresh)
            integer, intent(in) :: lane
            logical, intent(out) :: fresh
            integer :: m
            real(dp) :: pitch, start(4)
            !$omp atomic capture
            next = next + 1
            m = next
            !$omp end atomic
            fresh = m <= size(ends)
            if (.not. fresh) then
                if (lane > active) return
                s(lane) = s(active); step(lane) = step(active); g(lane) = g(active)
                y(:, lane) = y(:, active); d(:, lane) = d(:, active); w(lane) = w(active)
                marker(lane) = marker(active); since(lane) = since(active)
                last(lane) = last(active); pause(lane) = pause(active); wait(lane) = wait(active)
                before(lane) = before(active); from(:, lane) = from(:, active)
                active = active - 1
                return
            end if
            active = max(active, lane)
            marker(lane) = m
            call marker_rng(control%seed, m, g(lane))
            if (present(given)) then
                start(:3) = [sqrt(given(1, m))*cos(given(2, m)), sqrt(given(1, m))*sin(given(2, m)), &
                    given(3, m)]
                b(lane) = strength(f, sqrt(given(1, m)), given(2, m), given(3, m))
                pitch = given(4, m)
            else
                call birth(f, g(lane), start(1), start(2), start(3), b(lane))
                call rng_uniform(g(lane), pitch)
                pitch = 2*pitch - 1
            end if
            last(lane) = sqrt(2*energy/particle%mass)
            start(4) = km*last(lane)*pitch/b(lane)
            w(lane) = km*last(lane)**2*(1 - pitch**2)/(2*b(lane))
            call scales(lane)
            call rk54_initialize4(s(lane), 0.0_dp, start, step(lane)%hmax/4)
            y(:, lane) = start; before(lane) = 0; from(:, lane) = start
            since(lane) = 0; wait(lane) = 1; pause(lane) = 0
            ends(m) = boozer_mc_end_t(born=energy, s=start(1)**2 + start(2)**2, pitch=pitch, &
                b=b(lane))
        end subroutine fill
    end subroutine follow

    !> Rates d of y = (r cos(theta), r sin(theta), zeta, u = m v_par/(Z e B)) of
    !> guiding centres with w = mu/(Z e), and |B| there; km = m/(Z e).
    subroutine boozer_mc_drift(f, km, w, y, d, b)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: km, w(:), y(:, :)
        real(dp), intent(out) :: d(:, :), b(:)
        real(dp) :: p(3, size(w)), value(2, size(w)), slope(3, 2, size(w)), flux(3, size(w)), &
            flux_s(3, size(w))
        real(dp), dimension(size(w)) :: r, along, across
        type(fortnum_status_t) :: fs
        integer :: k
        r = max(hypot(y(1, :), y(2, :)), axis)
        p(1, :) = r
        p(2, :) = atan2(y(2, :), y(1, :))
        p(3, :) = y(3, :)
        call tensor_bspline_eval_grad(f%b, p, value, slope, fs)
        do k = 1, size(w)
            call cubic_spline_eval(f%flux, r(k)**2, flux(:2, k), flux_s(:2, k))
            call cubic_spline_eval(f%current, r(k)**2, flux(3:, k), flux_s(3:, k))
        end do
        call boozer_drift(r, y(4, :), w, km, value(1, :), slope(1, 1, :), slope(2, 1, :)/r, &
            slope(3, 1, :), value(2, :), slope(2, 2, :), slope(3, 2, :), flux(1, :), flux(2, :), &
            flux(3, :), flux_s(2, :), flux_s(3, :), f%psi_s, along, across, d(3, :), d(4, :))
        d(1, :) = along*cos(p(2, :)) - across*sin(p(2, :))
        d(2, :) = along*sin(p(2, :)) + across*cos(p(2, :))
        b = value(1, :)
    end subroutine boozer_mc_drift

    !> |B| at a place.
    real(dp) function strength(f, r, theta, zeta) result(b)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: r, theta, zeta
        real(dp) :: x(3, 1), value(2, 1)
        type(fortnum_status_t) :: fs
        x(:, 1) = [r, theta, zeta]
        call tensor_bspline_eval(f%b, x, value, fs)
        b = value(1, 1)
    end function strength

    !> Place of birth: s from births dV/ds, the angles from the volume 1/B^2.
    subroutine birth(f, g, x, y, zeta, b)
        type(boozer_mc_field_t), intent(in) :: f
        type(rng_t), intent(inout) :: g
        real(dp), intent(out) :: x, y, zeta, b
        real(dp) :: u(3), r, theta, largest
        largest = maxval(f%density)*maxval(f%births)
        do
            call rng_uniform(g, u(1)); call rng_uniform(g, u(2))
            r = sqrt(u(1))
            if (r > 0 .and. u(2)*largest <= at(f%r, f%density, r)*rate(f, r)) exit
        end do
        do
            call rng_uniform(g, u(1)); call rng_uniform(g, u(2)); call rng_uniform(g, u(3))
            theta = 2*pi*u(1)
            zeta = 2*pi*u(2)
            b = strength(f, r, theta, zeta)
            if (u(3)*b**2 <= (0.98_dp*at(f%r, f%weakest, r))**2) exit
        end do
        x = r*cos(theta); y = r*sin(theta)
    end subroutine birth

    pure real(dp) function rate(f, r)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: r
        real(dp) :: x
        integer :: k
        x = r*(size(f%births) - 1)
        k = min(int(x) + 1, size(f%births) - 1)
        rate = f%births(k) + (x - k + 1)*(f%births(k + 1) - f%births(k))
    end function rate

    ! linear between the radii of the table, which are equally spaced
    pure real(dp) function at(r, y, x)
        real(dp), intent(in) :: r(:), y(:), x
        real(dp) :: u
        integer :: k
        u = (x - r(1))/(r(2) - r(1))
        k = min(max(int(u) + 1, 1), size(r) - 1)
        u = max(u - k + 1, 0.0_dp)
        at = y(k) + u*(y(k + 1) - y(k))
    end function at

    !> Share of the markers and of their energy lost until t, with the standard
    !> errors: number, error, energy, error.
    pure function boozer_mc_loss(ends, t) result(loss)
        type(boozer_mc_end_t), intent(in) :: ends(:)
        real(dp), intent(in) :: t
        real(dp) :: loss(4), x(size(ends))
        integer :: n
        n = size(ends)
        x = merge(1.0_dp, 0.0_dp, ends%kind == END_LOST .and. ends%t <= t)
        loss(1) = sum(x)/n
        loss(2) = sqrt(sum((x - loss(1))**2)/max(n - 1, 1)/n)
        x = x*ends%energy/ends%born
        loss(3) = sum(x)/n
        loss(4) = sqrt(sum((x - loss(3))**2)/max(n - 1, 1)/n)
    end function boozer_mc_loss
end module milca_boozer_mc
