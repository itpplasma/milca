module milca_flux_line
    ! Straight lines through nested flux surfaces: the points inside the plasma, integrals along
    ! the line and the deposition of what a line loses in shells of the flux label. Used by
    ! milca_pellet and milca_neutral_beam, the bundle of lines also by milca_ec_deposition.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_flux_chart, only: flux_point_t
    use milca_flux_label, only: flux_label_t
    implicit none
    private
    public :: flux_space_t, line_plasma_t, line_integral, line_spread, line_bundle, &
        line_direction

    !> Electron density [10^20 m^-3] and temperature [keV], linear between nodes of the root of the
    !> toroidal flux
    type :: line_plasma_t
        real(dp), allocatable :: rho(:), density(:), temperature(:)
    contains
        procedure :: at => plasma_at
    end type line_plasma_t

    type :: flux_space_t
        type(flux_label_t) :: label
        !> The chart depends on zeta by a rotation only and label has the plane zeta = 0
        logical :: axisymmetric = .false.
    contains
        procedure :: find => space_find
        procedure :: chord => space_chord
    end type flux_space_t
contains
    elemental subroutine plasma_at(self, rho, n, t)
        class(line_plasma_t), intent(in) :: self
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

    subroutine space_find(self, x, u, point, miss)
        !! label%find, in an axisymmetric field from the plane zeta = 0
        class(flux_space_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: u(3), miss
        type(flux_point_t), intent(out) :: point
        real(dp) :: turn
        if (.not. self%axisymmetric) then
            call self%label%find(x, u, point, miss)
            return
        end if
        turn = atan2(x(2), x(1))
        call self%label%find([norm2(x(:2)), 0.0_dp, x(3)], u, point, miss)
        u(3) = u(3) + turn
        call self%label%eq%evaluate(u(1), u(2), u(3), point)
    end subroutine space_find

    subroutine space_chord(self, from, to, along, enter, leave, status)
        !! The first part inside the plasma of the line from the point from outside towards to,
        !! both Cartesian: from + l along, enter < l < leave. status /= 0: from is inside or the
        !! line does not meet the plasma.
        class(flux_space_t), intent(in) :: self
        real(dp), intent(in) :: from(3), to(3)
        real(dp), intent(out) :: along(3), enter, leave
        integer, intent(out) :: status
        integer, parameter :: scan = 400
        real(dp) :: length, s(0:scan)
        logical :: in(0:scan)
        integer :: i, first, last
        status = 1; enter = 0; leave = 0; along = 0
        if (norm2(to - from) <= 0) return
        along = (to - from)/norm2(to - from)
        length = norm2(from) + self%label%size
        !$omp parallel do default(none) shared(s, in, self, from, along, length) private(i)
        do i = 0, scan
            s(i) = length*i/scan
            in(i) = inside(self, from + s(i)*along)
        end do
        !$omp end parallel do
        first = findloc(in, .true., 1) - 1
        if (first < 1) return
        last = first + findloc(in(first:), .false., 1) - 1
        if (last < first) return
        enter = bisect(s(first - 1), s(first)); leave = bisect(s(last), s(last - 1))
        status = 0
    contains
        real(dp) function bisect(outer, inner) result(b)
            real(dp), intent(in) :: outer, inner
            real(dp) :: a, c
            integer :: k
            a = outer; b = inner
            do k = 1, 40
                c = (a + b)/2
                if (inside(self, from + c*along)) then
                    b = c
                else
                    a = c
                end if
            end do
        end function bisect
    end subroutine space_chord

    logical function inside(self, x)
        class(flux_space_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp) :: u(3), miss
        type(flux_point_t) :: q
        ! the search is slow far from the plasma
        inside = .false.
        associate (b => self%label%bounds)
            if (any([norm2(x(:2)), x(3)] < b(1, :) .or. [norm2(x(:2)), x(3)] > b(2, :))) return
        end associate
        call self%find(x, u, q, miss)
        inside = miss < 1.0e-9_dp*self%label%size
    end function inside

    pure subroutine line_integral(f, h, total)
        !! Integral of f from the first point to each point, spacing h, an odd number of points
        real(dp), intent(in) :: f(0:), h
        real(dp), intent(out) :: total(0:)
        integer :: i
        total(0) = 0
        do i = 2, ubound(f, 1), 2
            total(i - 1) = total(i - 2) + h/12*(5*f(i - 2) + 8*f(i - 1) - f(i))
            total(i) = total(i - 2) + h/3*(f(i - 2) + 4*f(i - 1) + f(i))
        end do
    end subroutine line_integral

    pure subroutine line_spread(label, left, shells, lost)
        !! The loss left(i - 1) - left(i) of each step, uniform in the label between its ends, in
        !! equal shells of the label in [0, 1] and beyond the edge. The sum is
        !! left(0) - left(last).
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
    end subroutine line_spread

    pure function line_direction(phi, toroidal, poloidal) result(d)
        !! Cartesian unit vector at the toroidal angle phi: 0, 0 points to the axis of the torus,
        !! positive angles to larger phi and upwards
        real(dp), intent(in) :: phi, toroidal, poloidal
        real(dp) :: d(3), r, p
        r = -cos(poloidal)*cos(toroidal); p = cos(poloidal)*sin(toroidal)
        d = [r*cos(phi) - p*sin(phi), r*sin(phi) + p*cos(phi), sin(poloidal)]
    end function line_direction

    subroutine line_bundle(position, direction, radius, focus, rings, spokes, weight, x0, d0)
        !! Lines of a Gaussian beam of the 1/e^2 radius of the power radius at position, that meet
        !! at the distance focus along the axis, behind position if negative, and are parallel for
        !! 0. Gauss-Legendre rings in the enclosed power P = 1 - exp(-2 r^2/w^2) and, with weight
        !! 0, the central line as the last one.
        real(dp), intent(in) :: position(3), direction(3), radius, focus
        integer, intent(in) :: rings, spokes
        real(dp), allocatable, intent(out) :: weight(:), x0(:, :), d0(:, :)
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp) :: axis(3), e1(3), e2(3), offset(3), x(rings), w(rings), r, angle
        integer :: i, j, k, n
        axis = direction/norm2(direction)
        e1 = 0; e1(minloc(abs(axis), 1)) = 1
        e1 = e1 - axis*dot_product(axis, e1); e1 = e1/norm2(e1)
        e2 = [axis(2)*e1(3) - axis(3)*e1(2), axis(3)*e1(1) - axis(1)*e1(3), &
            axis(1)*e1(2) - axis(2)*e1(1)]
        n = 1
        if (radius > 0) n = rings*spokes + 1
        allocate (weight(n), x0(3, n), d0(3, n))
        weight(n) = 1; x0(:, n) = position; d0(:, n) = axis
        if (n == 1) return
        weight(n) = 0
        call gauss_legendre(rings, x, w)
        k = 0
        do i = 1, rings
            r = radius*sqrt(-log((1 - x(i))/2)/2)
            do j = 1, spokes
                k = k + 1
                angle = twopi*(j + 0.5_dp*mod(i, 2))/spokes
                offset = r*(cos(angle)*e1 + sin(angle)*e2)
                weight(k) = w(i)/2/spokes
                x0(:, k) = position + offset
                d0(:, k) = axis
                if (abs(focus) > 0) then
                    d0(:, k) = sign(1.0_dp, focus)*(focus*axis - offset)
                    d0(:, k) = d0(:, k)/norm2(d0(:, k))
                end if
            end do
        end do
    end subroutine line_bundle
end module milca_flux_line
