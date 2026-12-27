module milca_pellet
    ! Ablation of a frozen hydrogen pellet on a straight path through nested flux surfaces, the
    ! deposition of its atoms and the outward drift of the ablated cloud
    ! (docs/pellet-fuelling.md, equation numbers from there).
    ! Units: density 10^20 m^-3, temperature keV, atoms 10^20, lengths m, speed m/s, field T.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field, flux_jacobian
    use milca_flux_label, only: flux_label_t, flux_label_build, flux_table
    use milca_pellet_leaves, only: pellet_gain, pellet_start, pellet_start_jvp, &
        pellet_left, pellet_left_jvp, pellet_cooled, pellet_shift, pellet_shift_jvp
    implicit none
    private
    public :: pellet_t, pellet_plasma_t, pellet_chart_t, pellet_path_t, pellet_result_t
    public :: pellet_chart_build, pellet_path_build, pellet_ablate, pellet_displaced, &
        pellet_spread, pellet_cooling, pellet_speed, scaled_equilibrium_t

    real(dp), parameter :: twopi = 2*acos(-1.0_dp), dalton = 1.66053907e-27_dp
    real(dp), parameter, public :: deuterium = 2.014_dp
    integer, parameter :: tables = 100
    !> Inputs of the logarithmic derivatives: factors of the density and of the temperature,
    !> pellet radius, speed, ablation coefficient, mass number.
    integer, parameter, public :: pellet_inputs = 6
    !> Exponents of the inputs in the gain (1)
    real(dp), parameter :: gain_power(pellet_inputs) = &
        [1.0_dp/3, 5.0_dp/3, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]

    type :: pellet_t
        real(dp) :: radius = 1.5e-3_dp !! of the sphere of the same volume
        real(dp) :: speed = 300
        real(dp) :: mass = deuterium !! mean mass number
        real(dp) :: solid = 6.0e8_dp !! atoms in the solid [10^20 m^-3]
        !> Ablated deuterium [kg/s] at 2 keV, 10^20 m^-3 and 2 mm
        real(dp) :: coefficient = 39.0e-3_dp
        real(dp) :: field_exponent = 0 !! x of (2 T/B)^x
        real(dp) :: energy = 15.9e-3_dp !! to split and ionise the molecule [keV per atom]
    end type pellet_t

    !> Electron density and temperature, linear between nodes of the root of the toroidal flux
    type :: pellet_plasma_t
        real(dp), allocatable :: rho(:), density(:), temperature(:)
    contains
        procedure :: at => plasma_at
    end type pellet_plasma_t

    !> The equilibrium base with lengths times factor at the same field
    type, extends(flux_equilibrium_t) :: scaled_equilibrium_t
        class(flux_equilibrium_t), allocatable :: base
        real(dp) :: factor = 1
    contains
        procedure :: evaluate => scaled_evaluate
    end type scaled_equilibrium_t

    type :: pellet_chart_t
        type(flux_label_t) :: label
        logical :: axisymmetric = .false.
        real(dp) :: unit = 1 !! field [T] of the chart
        !> At the labels 0, 1/tables, ..., 1 of the chart: root of the normalised toroidal flux and
        !> enclosed volume
        real(dp) :: toroidal(0:tables) = 0, volume(0:tables) = 0
        !> Half of the horizontal width, area/(pi minor^2), volume/(2 pi area), field on the axis
        real(dp) :: minor = 0, elongation = 1, major = 0, field = 0
    end type pellet_chart_t

    !> The part of the path between the edge of the plasma and its exit, at an odd number of
    !> equidistant points.
    type :: pellet_path_t
        real(dp) :: step = 0
        !> Label of the chart, root of the toroidal flux, field
        real(dp), allocatable :: label(:), rho(:), field(:)
        !> Position and the displacement of the cloud for a unit of (8), along grad rho
        real(dp), allocatable :: x(:, :), out(:, :)
        real(dp) :: angle = 0 !! of the entry around the axis, 0 on the outside
    end type pellet_path_t

    type :: pellet_result_t
        real(dp) :: atoms = 0
        logical :: burnt = .false. !! no solid leaves the plasma
        !> Path to the end of the pellet or of the plasma, the label and rho there and the
        !> smallest rho before
        real(dp) :: depth = 0, label = 1, rho = 1, deepest = 1
        real(dp), allocatable :: left(:) !! atoms in the solid at the points of the path
        real(dp) :: shift = 0 !! displacement of the cloud, (8)
        !> Derivatives in the logarithms of the inputs
        real(dp) :: ddepth(pellet_inputs) = 0, drho(pellet_inputs) = 0, dshift(pellet_inputs) = 0
        real(dp), allocatable :: dleft(:, :)
    end type pellet_result_t
contains
    elemental real(dp) function pellet_speed(self) result(c)
        !! Ablated atoms per second of deuterium for the units of the leaves and a field of 2 T
        type(pellet_t), intent(in) :: self
        c = self%coefficient/(deuterium*dalton*1.0e20_dp) &
            /(2.0_dp**(5.0_dp/3)*2.0e-3_dp**(4.0_dp/3))
    end function pellet_speed

    elemental subroutine plasma_at(self, rho, n, t)
        class(pellet_plasma_t), intent(in) :: self
        real(dp), intent(in) :: rho
        real(dp), intent(out) :: n, t
        integer :: i
        real(dp) :: w
        do i = 2, size(self%rho) - 1
            if (rho < self%rho(i)) exit
        end do
        w = min(1.0_dp, max(0.0_dp, (rho - self%rho(i - 1))/(self%rho(i) - self%rho(i - 1))))
        n = (1 - w)*self%density(i - 1) + w*self%density(i)
        t = (1 - w)*self%temperature(i - 1) + w*self%temperature(i)
    end subroutine plasma_at

    subroutine scaled_evaluate(self, rho, theta, zeta, point)
        class(scaled_equilibrium_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        call self%base%evaluate(rho, theta, zeta, point)
        point%x = self%factor*point%x
        point%xu = self%factor*point%xu; point%xuu = self%factor*point%xuu
        point%psi1 = self%factor**2*point%psi1; point%psi2 = self%factor**2*point%psi2
    end subroutine scaled_evaluate

    subroutine pellet_chart_build(eq, nfp, unit, chart, axisymmetric)
        !! axisymmetric: the chart depends on zeta by a rotation only, work in one plane
        class(flux_equilibrium_t), intent(in), target :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit
        type(pellet_chart_t), intent(out) :: chart
        logical, intent(in), optional :: axisymmetric
        integer, parameter :: nt = 64
        type(flux_point_t) :: p
        real(dp) :: flux(0:2*tables), v(0:2*tables), a(0:2*tables), jac, r, bounds(2), width
        integer :: i, k, l, nz
        if (present(axisymmetric)) chart%axisymmetric = axisymmetric
        nz = merge(1, 16, chart%axisymmetric)
        call flux_label_build(eq, nfp, chart%label, chart%axisymmetric)
        chart%unit = unit
        flux = 0; v = 0; a = 0
        !$omp parallel do default(none) shared(eq, flux, v, a, nfp, nz) private(i, k, l, p, jac)
        do i = 1, 2*tables
            do l = 1, nz
                do k = 1, nt
                    call eq%evaluate(i/(2.0_dp*tables), twopi*k/nt, twopi*l/(nz*nfp), p)
                    jac = abs(flux_jacobian(p))*twopi**2/(nt*nz)
                    v(i) = v(i) + jac
                    a(i) = a(i) + jac/(twopi*norm2(p%x(:2)))
                end do
            end do
            flux(i) = p%psi1
        end do
        !$omp end parallel do
        do i = 1, tables
            associate (j => 2*i, h => 1/(6.0_dp*tables))
                chart%toroidal(i) = chart%toroidal(i - 1) &
                    + h*(flux(j - 2) + 4*flux(j - 1) + flux(j))
                chart%volume(i) = chart%volume(i - 1) + h*(v(j - 2) + 4*v(j - 1) + v(j))
            end associate
        end do
        chart%toroidal = sqrt(chart%toroidal/chart%toroidal(tables))
        a(0) = (sum(a(0:2*tables - 2:2)) + 4*sum(a(1::2)) + sum(a(2::2)))/(6*tables)
        width = 0
        do l = 1, nz
            bounds = [huge(1.0_dp), 0.0_dp]
            do k = 1, nt
                call eq%evaluate(1.0_dp, twopi*k/nt, twopi*l/(nz*nfp), p)
                r = norm2(p%x(:2))
                bounds = [min(bounds(1), r), max(bounds(2), r)]
            end do
            width = width + (bounds(2) - bounds(1))/(2*nz)
        end do
        chart%minor = width
        chart%elongation = 2*a(0)/(twopi*width**2)
        chart%major = chart%volume(tables)/(twopi*a(0))
        call eq%evaluate(1.0e-3_dp, 0.0_dp, 0.0_dp, p)
        chart%field = unit*norm2(flux_field(p))
    end subroutine pellet_chart_build

    subroutine pellet_path_build(chart, from, to, n, path, status)
        !! The line from the point from outside the plasma towards to, both Cartesian, with 2 n + 1
        !! points. status /= 0: from is inside or the line does not meet the plasma.
        type(pellet_chart_t), intent(in) :: chart
        real(dp), intent(in) :: from(3), to(3)
        integer, intent(in) :: n
        type(pellet_path_t), intent(out) :: path
        integer, intent(out) :: status
        integer, parameter :: scan = 400
        real(dp) :: along(3), length, s(0:scan), enter, leave
        logical :: in(0:scan)
        type(flux_point_t) :: p
        integer :: i, first, last
        status = 1
        if (norm2(to - from) <= 0 .or. n < 2) return
        along = (to - from)/norm2(to - from)
        length = norm2(from) + chart%label%size
        !$omp parallel do default(none) shared(s, in, chart, from, along, length) private(i)
        do i = 0, scan
            s(i) = length*i/scan
            in(i) = inside(s(i))
        end do
        !$omp end parallel do
        first = findloc(in, .true., 1) - 1
        if (first < 1) return
        last = first + findloc(in(first:), .false., 1) - 1
        if (last < first) return
        enter = bisect(s(first - 1), s(first)); leave = bisect(s(last), s(last - 1))
        path%step = (leave - enter)/(2*n)
        allocate (path%label(0:2*n), path%rho(0:2*n), path%field(0:2*n), path%x(3, 0:2*n), &
            path%out(3, 0:2*n))
        !$omp parallel do default(none) shared(path, chart, from, along, enter, n) private(i)
        do i = 0, 2*n
            path%x(:, i) = from + (enter + i*path%step)*along
            call sample(chart, path%x(:, i), path%label(i), path%rho(i), path%field(i), &
                path%out(:, i))
        end do
        !$omp end parallel do
        associate (x => path%x(:, 0))
            call chart%label%eq%evaluate(1.0e-6_dp, 0.0_dp, atan2(x(2), x(1)), p)
            path%angle = atan2(x(3) - p%x(3), norm2(x(:2)) - norm2(p%x(:2)))
        end associate
        status = 0
    contains
        logical function inside(at)
            real(dp), intent(in) :: at
            real(dp) :: u(3), miss
            type(flux_point_t) :: q
            call find(chart, from + at*along, u, q, miss)
            inside = miss < 1.0e-9_dp*chart%label%size
        end function inside
        real(dp) function bisect(outer, inner) result(b)
            real(dp), intent(in) :: outer, inner
            real(dp) :: a, c
            integer :: k
            a = outer; b = inner
            do k = 1, 40
                c = (a + b)/2
                if (inside(c)) then
                    b = c
                else
                    a = c
                end if
            end do
        end function bisect
    end subroutine pellet_path_build

    subroutine find(chart, x, u, point, miss)
        !! chart%label%find, in an axisymmetric field from the plane zeta = 0
        type(pellet_chart_t), intent(in) :: chart
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: u(3), miss
        type(flux_point_t), intent(out) :: point
        real(dp) :: turn
        if (.not. chart%axisymmetric) then
            call chart%label%find(x, u, point, miss)
            return
        end if
        turn = atan2(x(2), x(1))
        call chart%label%find([norm2(x(:2)), 0.0_dp, x(3)], u, point, miss)
        u(3) = u(3) + turn
        call chart%label%eq%evaluate(u(1), u(2), u(3), point)
    end subroutine find

    subroutine sample(chart, x, label, rho, field, out)
        type(pellet_chart_t), intent(in) :: chart
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: label, rho, field, out(3)
        type(flux_point_t) :: p
        real(dp) :: u(3), miss
        call find(chart, x, u, p, miss)
        label = u(1); rho = flux_table(chart%toroidal, u(1))
        field = chart%unit*norm2(flux_field(p))
        ! The normal has no limit on the axis, and the angles of a surface near a separatrix have
        ! few harmonics
        u(1) = min(max(u(1), 1.0e-2_dp), 0.9_dp)
        call chart%label%eq%evaluate(u(1), u(2), u(3), p)
        out = drive(chart, u)*normal(p)
    end subroutine sample

    real(dp) function drive(chart, start)
        !! Average (9) of the normal curvature along the field line through start
        ! Runge-Kutta steps in the length. g is linear in each of them and the logarithm exact.
        type(pellet_chart_t), intent(in) :: chart
        real(dp), intent(in) :: start(3)
        integer, parameter :: steps = 48
        real(dp), parameter :: si_pi = 1.8519370519824662_dp ! integral of sin(x)/x up to pi
        type(flux_point_t) :: p
        real(dp) :: u(3), k(3, 4), reach, h, g(0:steps), w(0:steps), low(2), high(2)
        integer :: i, side
        call chart%label%eq%evaluate(start(1), start(2), start(3), p)
        ! Half a turn around the axis. Without a rotational transform the line stays inside.
        reach = acos(-1.0_dp)*chart%major/max(abs(p%iota), 0.1_dp)
        h = reach/steps; w = 0; low = 0
        do i = 1, steps
            high = [i*h*(1 - log(i/real(steps, dp))), (i*h)**2*(1 - 2*log(i/real(steps, dp)))/4]
            w(i - 1) = w(i - 1) + i*(high(1) - low(1)) - (high(2) - low(2))/h
            w(i) = w(i) + (high(2) - low(2))/h - (i - 1)*(high(1) - low(1))
            low = high
        end do
        drive = 0
        do side = -1, 1, 2
            u = start
            do i = 0, steps
                g(i) = curvature(chart, u)
                if (i == steps) exit
                k(:, 1) = along(chart, u); k(:, 2) = along(chart, u + side*h/2*k(:, 1))
                k(:, 3) = along(chart, u + side*h/2*k(:, 2))
                k(:, 4) = along(chart, u + side*h*k(:, 3))
                u = u + side*h/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4))
            end do
            drive = drive + dot_product(w, g)/2
        end do
        drive = drive*acos(-1.0_dp)/(reach*si_pi)
    end function drive

    function along(chart, u) result(direction)
        !! d(rho, theta, zeta)/dl along the field
        type(pellet_chart_t), intent(in) :: chart
        real(dp), intent(in) :: u(3)
        real(dp) :: direction(3)
        type(flux_point_t) :: q
        call chart%label%eq%evaluate(u(1), u(2), u(3), q)
        direction = [0.0_dp, q%iota - q%lam(2), 1 + q%lam(1)]
        direction = direction/norm2(matmul(q%xu, direction))
    end function along

    real(dp) function curvature(chart, u)
        !! -major n . (b . grad) b with the unit vectors n along grad rho and b along the field
        type(pellet_chart_t), intent(in) :: chart
        real(dp), intent(in) :: u(3)
        type(flux_point_t) :: p
        real(dp) :: w(3), b(3, 2), h
        integer :: j
        h = 1.0e-4_dp*chart%major
        do j = 1, 2
            w = u + (2*j - 3)*h*along(chart, u)
            call chart%label%eq%evaluate(w(1), w(2), w(3), p)
            b(:, j) = unit_vector(matmul(p%xu, along(chart, w)))
        end do
        call chart%label%eq%evaluate(u(1), u(2), u(3), p)
        curvature = -chart%major*dot_product(normal(p), b(:, 2) - b(:, 1))/(2*h)
    end function curvature

    pure function normal(p) result(n)
        type(flux_point_t), intent(in) :: p
        real(dp) :: n(3)
        n = unit_vector(cross(p%xu(:, 2), p%xu(:, 3)))*sign(1.0_dp, flux_jacobian(p))
    end function normal

    pure function unit_vector(a) result(b)
        real(dp), intent(in) :: a(3)
        real(dp) :: b(3)
        b = a/norm2(a)
    end function unit_vector

    subroutine pellet_ablate(path, pellet, plasma, out, chart)
        !! Pellet on the path, (2) to (4). With the chart also the displacement (8) of the cloud.
        type(pellet_path_t), intent(in) :: path
        type(pellet_t), intent(in) :: pellet
        type(pellet_plasma_t), intent(in) :: plasma
        type(pellet_result_t), intent(out) :: out
        type(pellet_chart_t), intent(in), optional :: chart
        real(dp) :: used(0:ubound(path%rho, 1)), gain(0:ubound(path%rho, 1))
        real(dp) :: n, t, c, reach, datoms(pellet_inputs), dreach(pellet_inputs), one(6, 6)
        real(dp) :: a, b, mid, slope(3), tilt, h
        integer :: i, j, last, k
        last = ubound(path%rho, 1); h = path%step; c = pellet_speed(pellet)
        do i = 0, last
            call plasma%at(path%rho(i), n, t)
            call pellet_gain(n, t, path%field(i), pellet%field_exponent, gain(i))
        end do
        used(0) = 0
        do i = 2, last, 2
            used(i - 1) = used(i - 2) + h/12*(5*gain(i - 2) + 8*gain(i - 1) - gain(i))
            used(i) = used(i - 2) + h/3*(gain(i - 2) + 4*gain(i - 1) + gain(i))
        end do
        call pellet_start(pellet%radius, pellet%speed, pellet%solid, pellet%mass, c, deuterium, &
            out%atoms, reach)
        ! Columns of one: inputs of pellet_start_jvp r, v, solid, m, c, md
        one = 0
        one(1, 3) = pellet%radius; one(2, 4) = pellet%speed; one(5, 5) = c
        one(4, 6) = pellet%mass
        call pellet_start_jvp(pellet%radius, pellet%speed, pellet%solid, pellet%mass, c, &
            deuterium, one(1, :), one(2, :), one(3, :), one(4, :), one(5, :), one(6, :), &
            datoms, dreach)
        allocate (out%left(0:last), out%dleft(0:last, pellet_inputs), source=0.0_dp)
        do i = 0, last
            if (used(i) >= reach) exit
            call pellet_left(out%atoms, reach, used(i), out%left(i))
            call pellet_left_jvp(out%atoms, reach, used(i), datoms, dreach, gain_power*used(i), &
                out%dleft(i, :))
        end do
        out%burnt = used(last) >= reach
        out%depth = last*h; out%label = path%label(last); out%rho = path%rho(last)
        out%deepest = minval(path%rho)
        if (out%burnt) then
            j = 0
            do while (used(j + 2) < reach)
                j = j + 2
            end do
            ! Integral of the parabola through the gain at three points
            slope = parabola(gain(j:j + 2))
            a = 0; b = 2*h
            do k = 1, 60
                mid = (a + b)/2
                if (used(j) + mid*(slope(1) + mid*(slope(2)/2 + mid*slope(3)/3)) < reach) then
                    a = mid
                else
                    b = mid
                end if
            end do
            out%depth = j*h + b
            out%ddepth = (dreach - gain_power*reach)/(slope(1) + b*(slope(2) + b*slope(3)))
            slope = parabola(path%label(j:j + 2))
            out%label = slope(1) + b*(slope(2) + b*slope(3))
            slope = parabola(path%rho(j:j + 2))
            out%rho = slope(1) + b*(slope(2) + b*slope(3))
            out%drho = (slope(2) + 2*b*slope(3))*out%ddepth
            out%deepest = min(out%rho, minval(path%rho(:j)))
        end if
        if (.not. present(chart)) return
        call plasma%at(0.0_dp, n, t)
        ! The factor of the angle and its constants are those of the regression
        tilt = abs(abs(path%angle) - 1.665_dp) + 0.217_dp
        a = 1 - min(minval(path%rho), 0.999_dp)
        call pellet_shift(pellet%radius, pellet%speed, n, t, tilt, a, chart%minor, chart%major, &
            chart%field, chart%elongation, out%shift)
        call pellet_shift_jvp(pellet%radius, pellet%speed, n, t, tilt, a, chart%minor, &
            chart%major, chart%field, chart%elongation, one(1, :), one(2, :), &
            n*[1, 0, 0, 0, 0, 0], t*[0, 1, 0, 0, 0, 0], 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, out%dshift)
    contains
        pure function parabola(f) result(p)
            !! Coefficients of 1, y, y^2 through f at y = 0, h, 2 h
            real(dp), intent(in) :: f(3)
            real(dp) :: p(3)
            p = [f(1), (-3*f(1) + 4*f(2) - f(3))/(2*h), (f(1) - 2*f(2) + f(3))/(2*h**2)]
        end function parabola
    end subroutine pellet_ablate

    subroutine pellet_displaced(chart, path, shift, label)
        !! Labels of the points of the path after the displacement by shift along path%out, beyond
        !! the edge 1 + distance/minor.
        type(pellet_chart_t), intent(in) :: chart
        type(pellet_path_t), intent(in) :: path
        real(dp), intent(in) :: shift
        real(dp), intent(out) :: label(0:)
        type(flux_point_t) :: p
        real(dp) :: u(3), miss
        integer :: i
        !$omp parallel do default(none) shared(chart, path, shift, label) private(i, u, p, miss)
        do i = 0, ubound(label, 1)
            call find(chart, path%x(:, i) + shift*path%out(:, i), u, p, miss)
            label(i) = u(1) + merge(miss/chart%minor, 0.0_dp, miss > 1.0e-9_dp*chart%label%size)
        end do
        !$omp end parallel do
    end subroutine pellet_displaced

    pure subroutine pellet_spread(label, left, shells, lost)
        !! Atoms left(i - 1) - left(i) of each step, uniform in the label between its ends, in equal
        !! shells of the label in [0, 1] and beyond the edge. The sum is left(0) - left(last).
        real(dp), intent(in) :: label(0:), left(0:)
        real(dp), intent(out) :: shells(:), lost
        real(dp) :: low, high, atoms, part, edge
        integer :: i, k, n
        n = size(shells); shells = 0; lost = 0
        do i = 1, ubound(left, 1)
            atoms = left(i - 1) - left(i)
            low = n*min(label(i - 1), label(i)); high = n*max(label(i - 1), label(i))
            if (high - low < 1.0e-9_dp) high = low + 1.0e-9_dp
            edge = low
            do k = int(low) + 1, n
                part = (min(high, real(k, dp)) - edge)/(high - low)
                shells(k) = shells(k) + part*atoms
                edge = min(high, real(k, dp))
                if (high <= k) exit
            end do
            lost = lost + (high - edge)/(high - low)*atoms
        end do
    end subroutine pellet_spread

    subroutine pellet_cooling(chart, pellet, plasma, shells, rho, volume, density, temperature)
        !! rho at the outer edge of each shell, its volume, and density and temperature after the
        !! atoms are ionised and thermalised in it at the energy of the plasma, (7).
        type(pellet_chart_t), intent(in) :: chart
        type(pellet_t), intent(in) :: pellet
        type(pellet_plasma_t), intent(in) :: plasma
        real(dp), intent(in) :: shells(:)
        real(dp), intent(out) :: rho(:), volume(:), density(:), temperature(:)
        real(dp) :: n, t, inner
        integer :: i, m
        m = size(shells); inner = 0
        do i = 1, m
            rho(i) = flux_table(chart%toroidal, i/real(m, dp))
            volume(i) = flux_table(chart%volume, i/real(m, dp)) - inner
            inner = inner + volume(i)
            call plasma%at(flux_table(chart%toroidal, (i - 0.5_dp)/m), n, t)
            density(i) = n + shells(i)/volume(i)
            call pellet_cooled(n, t, shells(i)/volume(i), pellet%energy, temperature(i))
        end do
    end subroutine pellet_cooling

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_pellet
