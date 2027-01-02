!> Orbits of boozer_mc without collisions by the implicit midpoint rule
!> (docs/markers.md, "Symplectic steps").
!>
!> The rule is applied in canonical coordinates z of the guiding centre, so that it is a
!> symplectic map and the error of the energy stays bounded in long runs. The unknown is the
!> place y = (r cos(theta), r sin(theta), zeta, u) in the middle of the step. Newton's method
!> starts from the cubic through the last four of them, so that most steps need the field at
!> one place only, with its second derivatives.
module milca_boozer_mc_midpoint
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use milca_boozer_mc, only: boozer_mc_field_t, boozer_mc_end_t, boozer_mc_control_t, &
        boozer_mc_axis, END_TIME, END_LOST, BOOZER_MC_OK, BOOZER_MC_BAD_INPUT, BOOZER_MC_STEP
    use milca_boozer_mc_path, only: boozer_mc_tables_t, boozer_mc_tables
    use milca_boozer_midpoint_leaves, only: boozer_canonical_batch, boozer_canonical_radial_batch
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: midpoint_field_t, midpoint_field, midpoint_run, midpoint_step, midpoint_path, midpoint_path_jvp, &
        midpoint_path_vjp, midpoint_canonical
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> orbits advanced together, width of the lines of the spline, iterations of a step, and how
    !> often the step of an orbit is halved if they do not converge
    integer, parameter :: lanes = 8, wide = 8, most = 15, halvings = 8
    !> Newton's step below which the next one is not needed, as its square is the error
    real(dp), parameter :: near = 1e-3_dp
    !> the same for derivatives and the last place
    real(dp), parameter :: exact = 1e-7_dp
    !> orbits and steps from which the length of the steps is chosen, and the smallest number of
    !> steps in 2 pi G/B, once around the torus, with a relative error of (2 pi/turn)^2/12 in the
    !> frequency of an oscillation of this length
    integer, parameter :: sample = 256, trial_steps = 1000, turn = 32

    !> The field for the kernel: lines of the spline in r, padded to wide, and the polynomials of
    !> the cells with the power in the second place.
    type :: midpoint_field_t
        logical :: radial = .false.
        integer :: cells = 0, angles(2) = 0, first_angle(2) = 0
        !> cells per unit of r, theta and zeta; d psi/ds [Wb/rad]
        real(dp) :: per(3) = 0, psi_s = 0
        integer, allocatable :: first(:)
        !> coefficients of |B| and, if radial, of B_r/r
        real(dp), allocatable :: c(:, :, :, :)
        !> B-spline, power, cell
        real(dp), allocatable :: weight(:, :, :), angular(:, :)
        !> iota, G, I and the integral of iota over s, power, cell, of (s - low)*inverse
        real(dp), allocatable :: surface(:, :, :), low(:), inverse(:)
    end type

    !> Arguments of the generated kernel, one row per orbit. Rows without an orbit hold numbers that
    !> do not stop it.
    type :: places_t
        real(dp) :: place(lanes, 8) = 1, b(lanes, 10) = 1, q(lanes, 10) = 0, flux(lanes, 9) = 1
    end type

    !> What the generated kernel gives for a group of orbits: z, its rates f, and the derivatives of
    !> both by y and of f by w and km
    type :: canonical_t
        real(dp) :: z(lanes, 4), f(lanes, 4), dz(lanes, 4, 4), df(lanes, 4, 4), fw(lanes, 4), &
            fk(lanes, 4), b(lanes)
    end type
contains

    subroutine midpoint_field(f, m)
        type(boozer_mc_field_t), intent(in) :: f
        type(midpoint_field_t), intent(out) :: m
        type(boozer_mc_tables_t) :: t
        integer :: i, j, k, n
        call boozer_mc_tables(f, t)
        n = t%cells
        m%cells = n; m%per = t%per; m%psi_s = f%psi_s
        m%angles = [f%b%axis(2)%n, f%b%axis(3)%n]
        m%first = t%first; m%first_angle = t%first_angle
        associate (c => f%b%coef)
            m%radial = maxval(abs(c(2, :, :, :))) > 0
            allocate (m%c(size(c, 2) + wide - 6, size(c, 3), size(c, 4), merge(2, 1, m%radial)), &
                source=0.0_dp)
            do k = 1, size(m%c, 4)
                m%c(:size(c, 2), :, :, k) = c(k, :, :, :)
            end do
        end associate
        allocate (m%weight(wide, 0:5, n), m%angular(6, 0:5), m%surface(4, 0:4, n), source=0.0_dp)
        m%angular = transpose(t%angular)
        m%low = t%low; m%inverse = 1/t%width
        do i = 1, n
            m%weight(:6, :, i) = transpose(t%radial(:, :, i))
            m%surface(:3, :3, i) = transpose(t%profile(:, :, i))
            if (i > 1) m%surface(4, 0, i) = sum(m%surface(4, :, i - 1))
            do j = 1, 4
                m%surface(4, j, i) = t%profile(j - 1, 1, i)*t%width(i)/j
            end do
        end do
    end subroutine midpoint_field

    !> Value, first and second derivatives (r, theta, zeta, rr, rt, rz, tt, tz, zz) of a field.
    pure subroutine jet(c, m1, m2, wr, wt, wz, per, v)
        integer, intent(in) :: m1, m2
        real(dp), intent(in) :: c(m1, m2, 6), wr(wide, 0:2), wt(6, 0:2), wz(6, 0:2), per(3)
        real(dp), intent(out) :: v(10)
        real(dp), dimension(wide) :: a, b, d, s, st, sz, stt, stz, szz
        integer :: i, k
        s = 0; st = 0; sz = 0; stt = 0; stz = 0; szz = 0
        do k = 1, 6
            !$omp simd simdlen(wide)
            do i = 1, wide
                a(i) = wt(1, 0)*c(i, 1, k) + wt(2, 0)*c(i, 2, k) + wt(3, 0)*c(i, 3, k) &
                    + wt(4, 0)*c(i, 4, k) + wt(5, 0)*c(i, 5, k) + wt(6, 0)*c(i, 6, k)
                b(i) = wt(1, 1)*c(i, 1, k) + wt(2, 1)*c(i, 2, k) + wt(3, 1)*c(i, 3, k) &
                    + wt(4, 1)*c(i, 4, k) + wt(5, 1)*c(i, 5, k) + wt(6, 1)*c(i, 6, k)
                d(i) = wt(1, 2)*c(i, 1, k) + wt(2, 2)*c(i, 2, k) + wt(3, 2)*c(i, 3, k) &
                    + wt(4, 2)*c(i, 4, k) + wt(5, 2)*c(i, 5, k) + wt(6, 2)*c(i, 6, k)
                s(i) = s(i) + wz(k, 0)*a(i)
                st(i) = st(i) + wz(k, 0)*b(i)
                stt(i) = stt(i) + wz(k, 0)*d(i)
                sz(i) = sz(i) + wz(k, 1)*a(i)
                stz(i) = stz(i) + wz(k, 1)*b(i)
                szz(i) = szz(i) + wz(k, 2)*a(i)
            end do
        end do
        v = 0
        do i = 1, wide
            v(1) = v(1) + wr(i, 0)*s(i)
            v(2) = v(2) + wr(i, 1)*s(i)
            v(3) = v(3) + wr(i, 0)*st(i)
            v(4) = v(4) + wr(i, 0)*sz(i)
            v(5) = v(5) + wr(i, 2)*s(i)
            v(6) = v(6) + wr(i, 1)*st(i)
            v(7) = v(7) + wr(i, 1)*sz(i)
            v(8) = v(8) + wr(i, 0)*stt(i)
            v(9) = v(9) + wr(i, 0)*stz(i)
            v(10) = v(10) + wr(i, 0)*szz(i)
        end do
        v(2:4) = v(2:4)*per
        v(5:10) = v(5:10)*[per(1)*per, per(2)*per(2:), per(3)*per(3)]
    end subroutine jet

    !> Horner for the splines of an axis that are not zero in a cell, with two derivatives in t.
    pure subroutine weights(n, p, t, w)
        integer, intent(in) :: n
        real(dp), intent(in) :: p(n, 0:5), t
        real(dp), intent(out) :: w(n, 0:2)
        integer :: i
        !$omp simd
        do i = 1, n
            w(i, 0) = p(i, 0) + t*(p(i, 1) + t*(p(i, 2) + t*(p(i, 3) + t*(p(i, 4) + t*p(i, 5)))))
            w(i, 1) = p(i, 1) + t*(2*p(i, 2) + t*(3*p(i, 3) + t*(4*p(i, 4) + t*5*p(i, 5))))
            w(i, 2) = 2*p(i, 2) + t*(6*p(i, 3) + t*(12*p(i, 4) + t*20*p(i, 5)))
        end do
    end subroutine weights

    !> Point, field and surface quantities of a lane for the generated kernel
    pure subroutine look_up(m, y, w, place, b, q, flux)
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: y(4), w
        real(dp), intent(out) :: place(8), b(10), q(10), flux(9)
        real(dp) :: r, t, wr(wide, 0:2), wt(6, 0:2), wz(6, 0:2), v(4), v1(4), v2(4)
        integer :: i, j, k, c
        r = sqrt(y(1)**2 + y(2)**2)
        place = [y(1), y(2), 1.0_dp, 0.0_dp, max(r, boozer_mc_axis), y(4), w, y(3)]
        if (r > 0) place(3:4) = y(:2)/r
        r = place(5)
        t = r*m%per(1) + 0.5_dp
        c = min(int(t) + 1, m%cells)
        t = t - c + 1
        i = m%first(c)
        call weights(wide, m%weight(:, :, c), t, wr)
        t = (r*r - m%low(c))*m%inverse(c)
        associate (p => m%surface)
            v = p(:, 0, c) + t*(p(:, 1, c) + t*(p(:, 2, c) + t*(p(:, 3, c) + t*p(:, 4, c))))
            v1 = (p(:, 1, c) + t*(2*p(:, 2, c) + t*(3*p(:, 3, c) + t*4*p(:, 4, c))))*m%inverse(c)
            v2 = (2*p(:, 2, c) + t*6*p(:, 3, c))*m%inverse(c)**2
        end associate
        flux = [v(1), v(2), v(3), v1(2), v1(3), v(4), v1(1), v2(2), v2(3)]
        t = atan2(y(2), y(1))*m%per(2)
        if (t < 0) t = t + m%angles(1)
        j = min(int(t), m%angles(1) - 1)
        call weights(6, m%angular, t - j, wt)
        t = y(3)*m%per(3)
        t = t - m%angles(2)*floor(t/m%angles(2))
        k = min(int(t), m%angles(2) - 1)
        call weights(6, m%angular, t - k, wz)
        j = j + m%first_angle(1); k = k + m%first_angle(2)
        call jet(m%c(i, j, k, 1), size(m%c, 1), size(m%c, 2), wr, wt, wz, m%per, b)
        q = 0
        if (m%radial) call jet(m%c(i, j, k, 2), size(m%c, 1), size(m%c, 2), wr, wt, wz, m%per, q)
    end subroutine look_up

    !> The kernel at y for the orbits with on. The others keep what o holds.
    pure subroutine evaluate(m, on, km, y, w, x, o)
        type(midpoint_field_t), intent(in) :: m
        logical, intent(in) :: on(lanes)
        real(dp), intent(in) :: km, y(lanes, 4), w(lanes)
        type(places_t), intent(inout) :: x
        type(canonical_t), intent(out) :: o
        integer :: l
        do l = 1, lanes
            if (on(l)) call look_up(m, y(l, :), w(l), x%place(l, :), x%b(l, :), x%q(l, :), &
                x%flux(l, :))
        end do
        if (m%radial) then
            call boozer_canonical_radial_batch(lanes, x%place, x%b, x%flux, x%q, o%z, o%f, o%dz, &
                o%df, o%fw, o%fk, km, m%psi_s)
        else
            call boozer_canonical_batch(lanes, x%place, x%b, x%flux, o%z, o%f, o%dz, o%df, o%fw, &
                o%fk, km, m%psi_s)
        end if
        o%b = x%b(:, 1)
    end subroutine evaluate

    !> Solves (dz - half df) x = rhs, or with the transpose. Without pivots: the matrix is near dz,
    !> which has 1 on the diagonal and G/psi_s at its end.
    pure subroutine solve(o, half, x, transposed)
        type(canonical_t), intent(in) :: o
        real(dp), intent(in) :: half(lanes)
        real(dp), intent(inout) :: x(lanes, 4)
        logical, intent(in) :: transposed
        real(dp) :: a(lanes, 4, 4), e(lanes)
        integer :: i, j, k, l
        do k = 1, 4; do i = 1, 4
            do l = 1, lanes
                a(l, i, k) = merge(o%dz(l, k, i) - half(l)*o%df(l, k, i), &
                    o%dz(l, i, k) - half(l)*o%df(l, i, k), transposed)
            end do
        end do; end do
        do k = 1, 3; do i = k + 1, 4
            do l = 1, lanes
                e(l) = a(l, i, k)/a(l, k, k)
                x(l, i) = x(l, i) - e(l)*x(l, k)
            end do
            do j = k + 1, 4
                do l = 1, lanes
                    a(l, i, j) = a(l, i, j) - e(l)*a(l, k, j)
                end do
            end do
        end do; end do
        do i = 4, 1, -1
            do j = i + 1, 4
                do l = 1, lanes
                    x(l, i) = x(l, i) - a(l, i, j)*x(l, j)
                end do
            end do
            do l = 1, lanes
                x(l, i) = x(l, i)/a(l, i, i)
            end do
        end do
    end subroutine solve

    !> Newton's step towards the middle y of the step from z0, z(y) - half f(y) = z0, for the orbits
    !> with on. move is half f at the new y, distance the length of the step with scale for that
    !> of u, infinite for an orbit that ran away.
    subroutine approach(m, on, km, w, half, z0, scale, y, move, distance, x, o)
        type(midpoint_field_t), intent(in) :: m
        logical, intent(in) :: on(lanes)
        real(dp), intent(in) :: km, w(lanes), half(lanes), z0(lanes, 4), scale(lanes)
        real(dp), intent(inout) :: y(lanes, 4), move(lanes, 4), distance(lanes)
        type(places_t), intent(inout) :: x
        type(canonical_t), intent(out) :: o
        real(dp) :: dy(lanes, 4), e
        integer :: i, l
        call evaluate(m, on, km, y, w, x, o)
        do i = 1, 4
            do l = 1, lanes
                dy(l, i) = z0(l, i) - o%z(l, i) + half(l)*o%f(l, i)
            end do
        end do
        call solve(o, half, dy, .false.)
        do i = 1, 4
            do l = 1, lanes
                e = half(l)*(o%f(l, i) + o%df(l, i, 1)*dy(l, 1) + o%df(l, i, 2)*dy(l, 2) &
                    + o%df(l, i, 3)*dy(l, 3) + o%df(l, i, 4)*dy(l, 4))
                move(l, i) = merge(e, move(l, i), on(l))
                y(l, i) = merge(y(l, i) + dy(l, i), y(l, i), on(l))
            end do
        end do
        do l = 1, lanes
            if (.not. on(l)) cycle
            distance(l) = max(abs(dy(l, 1)), abs(dy(l, 2)), abs(dy(l, 3)), abs(dy(l, 4))/scale(l))
            if (y(l, 1)**2 + y(l, 2)**2 < 1.5_dp) cycle
            distance(l) = huge(1.0_dp)
            y(l, :) = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
        end do
    end subroutine approach

    !> The middles y of a step of all orbits with on, which keep it if the method fails.
    subroutine middle(m, km, w, half, z0, scale, y, move, on, x, o)
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: km, w(lanes), half(lanes), z0(lanes, 4), scale(lanes)
        real(dp), intent(inout) :: y(lanes, 4)
        real(dp), intent(out) :: move(lanes, 4)
        logical, intent(inout) :: on(lanes)
        type(places_t), intent(inout) :: x
        type(canonical_t), intent(out) :: o
        real(dp) :: distance(lanes)
        integer :: n
        move = 0; distance = 0
        do n = 1, most
            call approach(m, on, km, w, half, z0, scale, y, move, distance, x, o)
            on = distance > exact
            if (.not. any(on)) exit
        end do
    end subroutine middle

    !> z at y for one orbit, with its derivatives dz by y.
    subroutine midpoint_canonical(m, km, y, z, dz)
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: km, y(4)
        real(dp), intent(out) :: z(4), dz(4, 4)
        type(places_t) :: x
        type(canonical_t) :: o
        integer :: l
        call evaluate(m, [(l == 1, l=1, lanes)], km, spread(y, 1, lanes), &
            spread(0.0_dp, 1, lanes), x, o)
        z = o%z(1, :); dz = o%dz(1, :, :)
    end subroutine midpoint_canonical

    !> The births given (s, theta, zeta, v_par/v) with the energies born [J] in ends until they
    !> cross control%edge or control%t_max is over, without collisions. length [m] is that of a
    !> step along the field, chosen from control%energy_error if control%step_length is 0.
    subroutine midpoint_run(f, mass, charge, control, given, ends, status, length)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: mass, charge !! [kg], charge number
        type(boozer_mc_control_t), intent(in) :: control
        real(dp), intent(in) :: given(:, :)
        type(boozer_mc_end_t), intent(inout) :: ends(:)
        integer, intent(out) :: status
        real(dp), intent(out) :: length
        type(midpoint_field_t) :: m
        call midpoint_step(f, mass, charge, control, given, ends, status, length, m)
        if (status == BOOZER_MC_OK) call follow_all(f, m, mass, mass/(charge*qe), control, length, &
            huge(1), given, ends, status)
    end subroutine midpoint_run

    !> The length of the steps of midpoint_run, and the field for them.
    subroutine midpoint_step(f, mass, charge, control, given, ends, status, length, m)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: mass, charge, given(:, :)
        type(boozer_mc_control_t), intent(in) :: control
        type(boozer_mc_end_t), intent(in) :: ends(:)
        integer, intent(out) :: status
        real(dp), intent(out) :: length
        type(midpoint_field_t), intent(out) :: m
        type(boozer_mc_end_t), allocatable :: trial(:)
        real(dp), allocatable :: error(:)
        real(dp) :: km, change, rms, longest
        integer, allocatable :: chosen(:)
        integer :: n
        status = BOOZER_MC_BAD_INPUT
        length = control%step_length
        if (size(given, 1) /= 4 .or. size(given, 2) /= size(ends) .or. size(ends) < 1) return
        if (.not. (mass > 0 .and. charge > 0 .and. control%t_max > 0 .and. control%edge > 0 .and. &
            control%edge <= 1 .and. length >= 0 .and. control%energy_error > 0)) return
        if (control%collisions .or. .not. all(ends%born > 0)) return
        if (.not. (all(given(1, :) >= 0) .and. all(abs(given(4, :)) <= 1))) return
        call midpoint_field(f, m)
        status = BOOZER_MC_OK
        if (length > 0) return
        km = mass/(charge*qe)
        ! spread by irrational steps, as the births may come in an order or in copies
        chosen = [(1 + int(size(ends)*modulo(n*0.618033988749895_dp, 1.0_dp)), n=1, sample)]
        if (size(ends) <= sample) chosen = [(n, n=1, size(ends))]
        longest = 2*pi*abs(f%surfaces(2, 0, 1))/(turn*maxval(f%weakest))
        length = min(longest, 0.25_dp/f%variation)
        do n = 1, 8 ! the error of H is of second order in the step
            trial = ends(chosen)
            trial%kind = 0
            call follow_all(f, m, mass, km, control, length, trial_steps, given(:, chosen), &
                trial, status)
            if (status /= BOOZER_MC_OK) then
                length = length/2
                cycle
            end if
            error = pack(trial%energy/trial%born - 1, trial%kind == END_TIME)
            if (size(error) < 1) exit
            rms = norm2(error)/sqrt(real(size(error), dp))
            change = min(max(sqrt(control%energy_error/max(rms, tiny(1.0_dp))), 0.25_dp), 2.0_dp)
            if (abs(change - 1) < 0.1_dp) exit
            if (change > 1 .and. length >= longest) exit
            length = min(length*change, longest)
        end do
        status = BOOZER_MC_OK
    end subroutine midpoint_step

    !> The births in ends to their end, for at most steps steps of the given length [m].
    subroutine follow_all(f, m, mass, km, control, length, steps, given, ends, status)
        type(boozer_mc_field_t), intent(in) :: f
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: mass, km, length, given(:, :)
        type(boozer_mc_control_t), intent(in) :: control
        integer, intent(in) :: steps
        type(boozer_mc_end_t), intent(inout) :: ends(:)
        integer, intent(out) :: status
        integer :: next
        next = 0; status = BOOZER_MC_OK
        !$omp parallel reduction(max: status)
        call follow(f, m, mass, km, control, length, steps, given, ends, next, status)
        !$omp end parallel
    end subroutine follow_all

    !> The orbits of one thread. next is the last birth taken by any thread.
    subroutine follow(f, m, mass, km, control, length, steps, given, ends, next, status)
        type(boozer_mc_field_t), intent(in) :: f
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: mass, km, length, given(:, :)
        type(boozer_mc_control_t), intent(in) :: control
        integer, intent(in) :: steps
        type(boozer_mc_end_t), intent(inout) :: ends(:)
        integer, intent(inout) :: next, status
        type(places_t) :: x
        type(canonical_t) :: o
        ! middle of the last step, changes of it over the last three steps, canonical coordinates
        ! at the end of the step
        real(dp) :: y(lanes, 4), past(lanes, 4, 3), z(lanes, 4)
        real(dp) :: guess(lanes, 4), move(lanes, 4), cross, dot
        real(dp), dimension(lanes) :: w, half, scale, swept, distance
        ! steps done and to do, iterations of this one, halvings of the step, turning points
        integer, dimension(lanes) :: marker, age, last, tries, halved, turns
        logical :: used(lanes)
        integer :: l
        used = .false.; y = 0; guess = 0; move = 0; z = 0; w = 0; half = 0; scale = 1; distance = 0
        do l = 1, lanes
            call take(l)
        end do
        do while (any(used))
            ! every orbit goes on with its next step as soon as the last one is solved
            call approach(m, used, km, w, half, z, scale, guess, move, distance, x, o)
            do l = 1, lanes
                if (.not. used(l)) cycle
                tries(l) = tries(l) + 1
                if (distance(l) > near) then
                    if (tries(l) < most .and. distance(l) < huge(1.0_dp)) cycle
                    ! again from its birth with half the step
                    if (halved(l) < halvings) then
                        call start(l, marker(l), halved(l) + 1)
                    else
                        status = BOOZER_MC_STEP
                        call take(l)
                    end if
                    cycle
                end if
                associate (e => ends(marker(l)))
                    if (e%prompt) then
                        cross = y(l, 1)*guess(l, 2) - y(l, 2)*guess(l, 1)
                        dot = y(l, 1)*guess(l, 1) + y(l, 2)*guess(l, 2)
                        swept(l) = swept(l) + atan2(cross, dot)
                        if (y(l, 4)*guess(l, 4) < 0) turns(l) = turns(l) + 1
                        e%prompt = abs(swept(l)) < 2*pi .and. turns(l) < 2
                    end if
                end associate
                if (sum(guess(l, :2)**2) >= control%edge) then
                    call lost(l)
                    call take(l)
                    cycle
                end if
                past(l, :, 3) = past(l, :, 2); past(l, :, 2) = past(l, :, 1)
                ! from birth to the first middle it is half a step
                past(l, :, 1) = merge(1, 2, age(l) > 0)*(guess(l, :) - y(l, :))
                y(l, :) = guess(l, :)
                z(l, :) = z(l, :) + 2*move(l, :)
                age(l) = age(l) + 1
                if (age(l) == last(l)) then
                    call alive(l)
                    call take(l)
                    cycle
                end if
                tries(l) = 0
                select case (age(l))
                case (1); guess(l, :) = y(l, :) + past(l, :, 1)
                case (2); guess(l, :) = y(l, :) + 2*past(l, :, 1) - past(l, :, 2)
                case default; guess(l, :) = y(l, :) + 3*(past(l, :, 1) - past(l, :, 2)) + past(l, :, 3)
                end select
            end do
        end do
    contains
        !> Next birth inside of the edge for a lane, or none.
        subroutine take(l)
            integer, intent(in) :: l
            integer :: k
            do
                !$omp atomic capture
                next = next + 1
                k = next
                !$omp end atomic
                used(l) = k <= size(ends)
                if (.not. used(l)) return
                if (given(1, k) < control%edge) exit
                associate (e => ends(k))
                    e%kind = END_LOST; e%energy = e%born; e%prompt = .true.
                    e%s = given(1, k); e%pitch = given(4, k)
                    e%s_end = e%s; e%theta = given(2, k); e%zeta = given(3, k)
                end associate
            end do
            call start(l, k, 0)
        end subroutine take

        subroutine start(l, k, halves)
            integer, intent(in) :: l, k, halves
            real(dp) :: speed, dz(4, 4), point(8), b(10), q(10), flux(9), time
            speed = sqrt(2*ends(k)%born/mass)
            y(l, :) = [sqrt(given(1, k))*cos(given(2, k)), sqrt(given(1, k))*sin(given(2, k)), &
                given(3, k), 0.0_dp]
            call look_up(m, y(l, :), 0.0_dp, point, b, q, flux)
            y(l, 4) = km*speed*given(4, k)/b(1)
            w(l) = km*speed**2*(1 - given(4, k)**2)/(2*b(1))
            scale(l) = km*speed/b(1)
            time = length*0.5_dp**halves/speed
            last(l) = max(ceiling(min(control%t_max/time, real(huge(1)/2, dp))), 1)
            time = min(time, control%t_max/last(l))
            last(l) = min(last(l), steps)
            half(l) = time/2
            marker(l) = k; age(l) = 0; tries(l) = 0; guess(l, :) = y(l, :); halved(l) = halves; swept(l) = 0; turns(l) = 0
            associate (e => ends(k))
                e%s = given(1, k); e%pitch = given(4, k); e%b = b(1); e%prompt = .true.
            end associate
            call midpoint_canonical(m, km, y(l, :), z(l, :), dz)
        end subroutine start

        !> Where the way from the last middle crosses the edge. The energy is that of the middle.
        subroutine lost(l)
            integer, intent(in) :: l
            real(dp) :: a, b, c, share, place(4)
            a = sum((guess(l, :2) - y(l, :2))**2)
            b = sum(y(l, :2)*(guess(l, :2) - y(l, :2)))
            c = control%edge - sum(y(l, :2)**2)
            share = c/(b + sqrt(b**2 + a*c))
            place = y(l, :) + share*(guess(l, :) - y(l, :))
            call ending(l, END_LOST, place, guess(l, :), &
                half(l)*merge(2*(age(l) + share) - 1, share, age(l) > 0))
        end subroutine lost

        subroutine alive(l)
            integer, intent(in) :: l
            real(dp) :: place(4)
            place = y(l, :) + past(l, :, 1)/2
            call midpoint_place(m, km, z(l, :), scale(l), place)
            call ending(l, END_TIME, place, place, 2*half(l)*age(l))
            ends(marker(l))%prompt = .false.
        end subroutine alive

        !> End at place and the time t, with the energy at the point of.
        subroutine ending(l, kind, place, of, t)
            integer, intent(in) :: l, kind
            real(dp), intent(in) :: place(4), of(4), t
            real(dp) :: point(8), b(10), q(10), flux(9)
            call look_up(m, of, w(l), point, b, q, flux)
            associate (e => ends(marker(l)))
                e%kind = kind; e%t = t
                e%energy = mass/km*((of(4)*b(1))**2/(2*km) + w(l)*b(1))
                e%s_end = sum(place(:2)**2); e%theta = atan2(place(2), place(1)); e%zeta = place(3)
            end associate
        end subroutine ending
    end subroutine follow

    !> y with the canonical coordinates z, from a place near it.
    subroutine midpoint_place(m, km, z, scale, y)
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: km, z(4), scale
        real(dp), intent(inout) :: y(4)
        type(places_t) :: x
        type(canonical_t) :: o
        real(dp) :: place(lanes, 4), move(lanes, 4)
        logical :: on(lanes)
        on = .false.; on(1) = .true.
        place = spread(y, 1, lanes)
        call middle(m, km, spread(0.0_dp, 1, lanes), spread(0.0_dp, 1, lanes), spread(z, 1, lanes), &
            spread(scale, 1, lanes), place, move, on, x, o)
        y = place(1, :)
    end subroutine midpoint_place

    !> y after the given number of steps h [s], one per orbit.
    subroutine midpoint_path(m, km, w, h, steps, y, status)
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: km, w(:), h(:)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        integer, intent(out) :: status
        call paths(m, km, w, h, steps, y, status)
    end subroutine midpoint_path

    !> The same with the change dy of y at the end from dx = (change of y at the start, dw, dkm).
    subroutine midpoint_path_jvp(m, km, w, h, steps, y, dx, dy, status)
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: km, w(:), h(:), dx(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: dy(:, :)
        integer, intent(out) :: status
        call paths(m, km, w, h, steps, y, status, dx, dy)
    end subroutine midpoint_path_jvp

    !> Products g(:, orbit) of the weights of y at the end with the derivatives of y at the end by
    !> (y at the start, w, km), backwards over the stored steps.
    subroutine midpoint_path_vjp(m, km, w, h, steps, y, weight, g, status)
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: km, w(:), h(:), weight(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: g(:, :)
        integer, intent(out) :: status
        call paths(m, km, w, h, steps, y, status, weight=weight, g=g)
    end subroutine midpoint_path_vjp

    !> Steps of the rule with their exact derivatives: with M = dz - half df of the middle,
    !>   M dy_m = dz_0 + half (fw dw + fk dkm),  dz_1 = 2 dz dy_m - dz_0,
    !> and the transpose of both.
    subroutine paths(m, km, w, h, steps, y, status, dx, dy, weight, g)
        type(midpoint_field_t), intent(in) :: m
        real(dp), intent(in) :: km, w(:), h(:)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: dx(:, :), weight(:, :)
        real(dp), intent(out), optional :: dy(:, :), g(:, :)
        integer :: low, high
        status = BOOZER_MC_OK
        !$omp parallel do schedule(dynamic) private(high) reduction(max: status)
        do low = 1, size(w), lanes
            high = min(low + lanes - 1, size(w))
            call group(low, high, status)
        end do
        !$omp end parallel do
    contains
        subroutine group(low, high, status)
            integer, intent(in) :: low, high
            integer, intent(inout) :: status
            type(places_t) :: x
            type(canonical_t) :: o
            real(dp), dimension(lanes, 4) :: z, place, move, t, back
            real(dp), dimension(lanes) :: half, moment, scale, dw, dkm, bw, bk
            real(dp) :: first(4, 4, lanes), end(4, 4), all(4)
            real(dp), allocatable :: middles(:, :, :)
            logical :: on(lanes), used(lanes)
            integer :: k, l, n, count
            count = high - low + 1
            used = [(l <= count, l=1, lanes)]
            half = 0; moment = 0; dw = 0; dkm = 0; z = 0; place = 0; t = 0; scale = 1
            half(:count) = h(low:high)/2; moment(:count) = w(low:high)
            if (present(dx)) then
                dw(:count) = dx(5, low:high); dkm(:count) = dx(6, low:high)
            end if
            do l = 1, count
                k = low + l - 1
                place(l, :) = y(:, k)
                call midpoint_canonical(m, km, y(:, k), all, first(:, :, l))
                z(l, :) = all
                if (present(dx)) t(l, :) = matmul(first(:, :, l), dx(:4, k))
            end do
            ! length of u from w, which is m v_perp^2/(2 B Z e), and u
            scale(:count) = max(abs(place(:count, 4)), sqrt(2*moment(:count)*km/5))
            if (present(g)) allocate (middles(lanes, 4, steps))
            do n = 1, steps
                on = used
                call middle(m, km, moment, half, z, scale, place, move, on, x, o)
                if (any(on)) status = BOOZER_MC_STEP
                z = z + 2*move
                if (present(g)) middles(:, :, n) = place
                if (present(dy)) then
                    call evaluate(m, used, km, place, moment, x, o)
                    do k = 1, 4
                        move(:, k) = t(:, k) + half*(o%fw(:, k)*dw + o%fk(:, k)*dkm)
                    end do
                    call solve(o, half, move, .false.)
                    do k = 1, 4
                        t(:, k) = 2*sum(o%dz(:, k, :)*move, 2) - t(:, k)
                    end do
                end if
            end do
            do l = 1, count
                k = low + l - 1
                y(:, k) = place(l, :)
                call midpoint_place(m, km, z(l, :), scale(l), y(:, k))
                call midpoint_canonical(m, km, y(:, k), all, end)
                if (present(dy)) then
                    all = t(l, :)
                    call small(end, all)
                    dy(:, k) = all
                end if
                if (present(g)) then
                    all = weight(:, k)
                    call small(transpose(end), all)
                    t(l, :) = all
                end if
            end do
            if (.not. present(g)) return
            bw = 0; bk = 0
            do n = steps, 1, -1
                call evaluate(m, used, km, middles(:, :, n), moment, x, o)
                do k = 1, 4
                    back(:, k) = 2*sum(o%dz(:, :, k)*t, 2)
                end do
                call solve(o, half, back, .true.)
                bw = bw + half*sum(o%fw*back, 2)
                bk = bk + half*sum(o%fk*back, 2)
                t = back - t
            end do
            do l = 1, count
                k = low + l - 1
                g(:4, k) = matmul(t(l, :), first(:, :, l))
                g(5:6, k) = [bw(l), bk(l)]
            end do
        end subroutine group
    end subroutine paths

    !> Solves a x = b in place, with pivots.
    pure subroutine small(a, b)
        real(dp), intent(in) :: a(4, 4)
        real(dp), intent(inout) :: b(4)
        real(dp) :: c(4, 5), row(5)
        integer :: i, k, p
        c(:, :4) = a; c(:, 5) = b
        do k = 1, 4
            p = k - 1 + maxloc(abs(c(k:, k)), 1)
            row = c(p, :); c(p, :) = c(k, :); c(k, :) = row/row(k)
            do i = 1, 4
                if (i /= k) c(i, :) = c(i, :) - c(i, k)*c(k, :)
            end do
        end do
        b = c(:, 5)
    end subroutine small
end module milca_boozer_mc_midpoint
