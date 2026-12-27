module milca_family_bounds
    ! Lower bound of the eigenvalues of a mode family for its table of harmonics
    ! (docs/stability-flux-coordinates.md, "Bounds for coupled harmonics").
    !
    ! With u the harmonics of the radial unknown, v those of the two others and z = (u', u, v)
    !     E(g2) = int z^H S z d rho + u(1)^H V u(1),   S = K + g2 M,
    ! V the energy of the vacuum. For any solution (U, P) of matrices with U invertible,
    ! u = U w and a Hermitian H(rho) add
    !     0 = int d(w^H H w) - w(1)^H H(1) w(1),
    ! as u = 0 on the core. If the matrix of the sum is positive definite at every rho in
    ! y = (w', w, v), and V - U^-H H U^-1 at the edge, then E > 0 and no eigenvalue lies below
    ! -g2. H = -(U^H P + P^H U)/2 with the flux P = dE/du' of the solution at a slightly
    ! smaller g2 makes it so: Newcomb's criterion for coupled harmonics.
    !
    ! S is a polynomial on each section, so are U and P on each cell. Positivity between the
    ! nodes follows from the norms of the Chebyshev coefficients, that is |T_k| <= 1.
    ! Not included: rounding, and the remainder of S beyond its last coefficient.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_lapack_chol, only: fortnum_zpotrf, fortnum_ztrtrs
    use fortnum_lapack_lu, only: fortnum_zgesv
    use milca_ideal_flux, only: flux_space_t, flux_equilibrium_t, flux_radial_form
    implicit none
    private
    public :: family_lower_bound

    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Degree of S on a section, and of U and P on a cell.
    integer, parameter :: ds = 8, du = 7, dg = 2*du + ds

    type :: section_t
        real(dp) :: from = 0, to = 0
        complex(dp), allocatable :: k(:, :, :), m(:, :, :)
    end type section_t
contains
    subroutine family_lower_bound(space, equilibrium, gam, mu, lambda, lower, status, tol)
        ! lower: no eigenvalue of the harmonics of space lies below it, whatever the radial
        ! shape. lambda < 0 is the lowest eigenvalue of the elements, an upper bound.
        ! tol: smallest relative distance that is tried. status 0: bound, 1: input, 2: no bound
        ! within 4^8 tol.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, lambda
        real(dp), intent(out) :: lower
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tol
        integer, parameter :: tries = 8
        type(section_t), allocatable :: sections(:)
        real(dp) :: step
        integer :: i
        lower = -huge(1.0_dp); status = 1
        if (.not. lambda < 0 .or. .not. space%edges(0) > 0) return
        if (allocated(space%potential_dof) .or. allocated(space%wall_decay)) return
        if (allocated(space%resonance)) return
        step = 1.0e-4_dp
        if (present(tol)) step = tol
        if (.not. step > 0) return
        allocate (sections(size(space%edges) - 1))
        do i = 1, size(sections)
            sections(i)%from = space%edges(i - 1); sections(i)%to = space%edges(i)
        end do
        status = 2
        do i = 0, tries
            if (positive(space, equilibrium, gam, mu, sections, -lambda*(1 + step), -lambda*(1 + step/2), step/100)) then
                lower = lambda*(1 + step); status = 0
                return
            end if
            step = 4*step
        end do
    end subroutine family_lower_bound

    subroutine expand(space, equilibrium, gam, mu, section, status)
        ! Chebyshev coefficients of K and M on a section
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu
        type(section_t), intent(inout) :: section
        integer, intent(out) :: status
        complex(dp), allocatable :: k(:, :, :), m(:, :, :)
        real(dp) :: t(0:ds), series(0:ds, 0:ds)
        integer :: j, l, n
        n = 4*space%nh
        t = [(cos(pi*(j + 0.5_dp)/(ds + 1)), j=0, ds)]
        do l = 0, ds
            series(:, l) = merge(1, 2, l == 0)*cos(l*pi*([(j, j=0, ds)] + 0.5_dp)/(ds + 1))/(ds + 1)
        end do
        ! Assignment alone would start the last index at 1.
        allocate (k(n, n, 0:ds), m(n, n, 0:ds), section%k(n, n, 0:ds), section%m(n, n, 0:ds))
        call flux_radial_form(space, equilibrium, gam, mu, (section%from + section%to)/2 &
            + (section%to - section%from)/2*t, k, m, status)
        section%k = combine(k, series); section%m = combine(m, series)
    end subroutine expand

    subroutine halve(sections, i)
        type(section_t), allocatable, intent(inout) :: sections(:)
        integer, intent(in) :: i
        type(section_t), allocatable :: next(:)
        integer :: j
        allocate (next(size(sections) + 1))
        do j = 1, size(sections)
            if (j == i) cycle
            associate (new => next(merge(j, j + 1, j < i)))
                new%from = sections(j)%from; new%to = sections(j)%to
                if (.not. allocated(sections(j)%k)) cycle
                call move_alloc(sections(j)%k, new%k)
                call move_alloc(sections(j)%m, new%m)
            end associate
        end do
        next(i)%from = sections(i)%from; next(i + 1)%to = sections(i)%to
        next(i)%to = (sections(i)%from + sections(i)%to)/2; next(i + 1)%from = next(i)%to
        call move_alloc(next, sections)
    end subroutine halve

    logical function positive(space, equilibrium, gam, mu, sections, g2, weaker, start)
        ! Whether E(g2) > 0 for every displacement, with (U, P) the solution at the rate weaker that
        ! vanishes a distance start of the plasma radius inside the core. A section is halved if
        ! the remainder of its polynomials spoils the proof, and stays so for the next rate.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, g2, weaker, start
        type(section_t), allocatable, intent(inout) :: sections(:)
        real(dp), parameter :: shortest = 1.0e-6_dp
        complex(dp), allocatable :: w(:, :), before(:, :), a(:, :), b(:, :), c(:, :), side(:, :)
        integer :: i, info
        logical :: rough
        positive = .false.
        allocate (before(space%nh, space%nh))
        i = 1
        do while (i <= size(sections))
            if (.not. allocated(sections(i)%k)) then
                call expand(space, equilibrium, gam, mu, sections(i), info)
                if (info /= 0) return
            end if
            if (i == 1) then
                call reduce(at(sections(1), weaker, -1.0_dp), a, b, c, side, info)
                if (info /= 0) return
                before = -a/(start*(1 - space%edges(0)))
            end if
            w = before
            if (part(sections(i), g2, weaker, -1.0_dp, 1.0_dp, 0, w, rough)) then
                before = w
                i = i + 1
            else
                if (.not. rough .or. sections(i)%to - sections(i)%from < shortest) return
                call halve(sections, i)
            end if
        end do
        if (allocated(space%vacuum)) then
            a = space%vacuum - before
            a = (a + conjg(transpose(a)))/2
            call fortnum_zpotrf('L', size(a, 1), a, size(a, 1), info)
            if (info /= 0) return
        end if
        positive = .true.
    end function positive

    recursive logical function part(section, g2, weaker, from, to, depth, w, rough) result(yes)
        ! The cell from..to, in [-1, 1], of a section. w = U^-H H U^-1 at its ends.
        type(section_t), intent(in) :: section
        real(dp), intent(in) :: g2, weaker, from, to
        integer, intent(in) :: depth
        complex(dp), intent(inout) :: w(:, :)
        logical, intent(out) :: rough
        integer, parameter :: deepest = 22
        yes = cell(section, g2, weaker, from, to, w, rough)
        if (yes .or. rough .or. depth == deepest) return
        yes = part(section, g2, weaker, from, (from + to)/2, depth + 1, w, rough)
        if (yes) yes = part(section, g2, weaker, (from + to)/2, to, depth + 1, w, rough)
    end function part

    logical function cell(section, g2, weaker, from, to, w, rough)
        ! rough: the remainder of S, which a shorter cell does not reduce, takes half of the margin.
        type(section_t), intent(in) :: section
        real(dp), intent(in) :: g2, weaker, from, to
        complex(dp), intent(inout) :: w(:, :)
        logical, intent(out) :: rough
        complex(dp), allocatable :: y(:, :, :), v(:, :, :), f(:, :), g(:, :, :), &
            t(:, :), r(:, :), last(:, :), h(:, :), dh(:, :), &
            u(:, :), edge(:, :)
        real(dp) :: nodes(0:du), points(0:dg), half, rest
        integer :: n, j, l, info
        n = size(w, 1); cell = .false.; rough = .false.
        half = (to - from)/2*(section%to - section%from)/2
        nodes = [(-cos(pi*j/du), j=0, du)]
        allocate (y(2*n, n, 0:du), v(2*n, 2*n, 0:du))
        y(:, :, 0) = 0
        do j = 1, n
            y(j, j, 0) = 1
        end do
        y(n + 1:, :, 0) = -w
        ! The best v of the solution is -v(w') w' - v(w) w
        call at_node(section, weaker, from, y(:, :, 0), v(:, :, 0), info)
        if (info /= 0) return
        do j = 1, du
            call gauss_step(section, weaker, place(nodes(j - 1)), place(nodes(j)), &
                y(:, :, j - 1), y(:, :, j), info)
            if (info /= 0) return
            call at_node(section, weaker, place(nodes(j)), y(:, :, j), v(:, :, j), info)
            if (info /= 0) return
        end do
        y = combine(y, lobatto(du)); v = combine(v, lobatto(du))
        ! U invertible on the whole cell
        f = y(:n, :, 0); u = reshape(y(:n, :, 1:), [n, n*du])
        call fortnum_solve(f, u, info)
        if (info /= 0) return
        rest = 0
        do l = 1, du
            rest = rest + norm2(abs(u(:, (l - 1)*n + 1:l*n)))
        end do
        if (.not. rest < 1) return
        points = [(-cos(pi*j/dg), j=0, dg)]
        allocate (g(4*n, 4*n, 0:dg))
        allocate (last(4*n, 4*n))
        last = section%k(:, :, ds) + g2*section%m(:, :, ds)
        !$omp parallel do default(shared) private(j, t, h, dh, f) if (n > 4)
        do j = 0, dg
            call transform(points(j), t, h, dh)
            f = matmul(conjg(transpose(t)), matmul(at(section, g2, place(points(j))), t))
            f(:n, n + 1:2*n) = f(:n, n + 1:2*n) + h
            f(n + 1:2*n, :n) = f(n + 1:2*n, :n) + h
            f(n + 1:2*n, n + 1:2*n) = f(n + 1:2*n, n + 1:2*n) + dh
            g(:, :, j) = (f + conjg(transpose(f)))/2
        end do
        !$omp end parallel do
        g = combine(g, lobatto(dg))
        r = g(:, :, 0)
        call fortnum_zpotrf('L', 4*n, r, 4*n, info)
        if (info /= 0) return
        ! What the coefficients of S beyond the last one can add
        rest = 0
        do j = 0, 2
            call transform(j - 1.0_dp, t, h, dh)
            rest = max(rest, scaled(matmul(conjg(transpose(t)), matmul(last, t))))
        end do
        rough = rest > 0.5_dp
        do l = 1, dg
            rest = rest + scaled(g(:, :, l))
            if (.not. rest < 1) return
        end do
        call transform(1.0_dp, t, h, dh)
        ! w = U^-H H U^-1
        u = t(:n, :n)
        edge = conjg(transpose(u)); f = h
        call fortnum_solve(edge, f, info)
        if (info /= 0) return
        edge = conjg(transpose(u)); h = conjg(transpose(f))
        call fortnum_solve(edge, h, info)
        if (info /= 0) return
        w = (h + conjg(transpose(h)))/2
        cell = .true.; rough = .false.
    contains
        pure real(dp) function place(x)
            real(dp), intent(in) :: x
            place = (from + to)/2 + (to - from)/2*x
        end function place

        subroutine transform(x, t, h, dh)
            ! z = t (w', w, v), with H and H' at x in [-1, 1]
            real(dp), intent(in) :: x
            complex(dp), allocatable, intent(out) :: t(:, :), h(:, :), dh(:, :)
            complex(dp), allocatable :: value(:, :), slope(:, :)
            integer :: i
            allocate (value(2*n, n), slope(2*n, n), t(4*n, 4*n))
            value = evaluate(y, x); slope = evaluate(y, x, 1/half)
            t = 0
            t(:n, :n) = value(:n, :); t(:n, n + 1:2*n) = slope(:n, :); t(n + 1:2*n, n + 1:2*n) = value(:n, :)
            t(2*n + 1:, :2*n) = -evaluate(v, x)
            do i = 2*n + 1, 4*n
                t(i, i) = 1
            end do
            h = matmul(conjg(transpose(value(:n, :))), value(n + 1:, :))
            h = -(h + conjg(transpose(h)))/2
            dh = matmul(conjg(transpose(slope(:n, :))), value(n + 1:, :)) &
                + matmul(conjg(transpose(value(:n, :))), slope(n + 1:, :))
            dh = -(dh + conjg(transpose(dh)))/2
        end subroutine transform

        real(dp) function scaled(a)
            ! Norm of L^-1 a L^-H for the factor L in r
            complex(dp), intent(in) :: a(:, :)
            complex(dp), allocatable :: b(:, :)
            integer :: ok
            b = a
            call fortnum_ztrtrs('L', 'N', 'N', 4*n, 4*n, r, 4*n, b, 4*n, ok)
            b = conjg(transpose(b))
            call fortnum_ztrtrs('L', 'N', 'N', 4*n, 4*n, r, 4*n, b, 4*n, ok)
            scaled = norm2(abs(b))
        end function scaled
    end function cell

    subroutine reduce(s, a, b, c, side, info)
        ! u'^H a u' + 2 Re u'^H b u + u^H c u of the best v = -side (u', u)
        complex(dp), intent(in) :: s(:, :)
        complex(dp), allocatable, intent(out) :: a(:, :), b(:, :), c(:, :), side(:, :)
        integer, intent(out) :: info
        complex(dp), allocatable :: f(:, :), rest(:, :)
        integer :: n
        n = size(s, 1)/4
        f = s(2*n + 1:, 2*n + 1:); side = s(2*n + 1:, :2*n)
        call fortnum_solve(f, side, info)
        if (info /= 0) return
        rest = s(:2*n, :2*n) - matmul(s(:2*n, 2*n + 1:), side)
        a = (rest(:n, :n) + conjg(transpose(rest(:n, :n))))/2
        b = rest(:n, n + 1:)
        c = (rest(n + 1:, n + 1:) + conjg(transpose(rest(n + 1:, n + 1:))))/2
    end subroutine reduce

    subroutine euler(section, rate2, x, h, side, info)
        ! d(u, p)/d rho = h (u, p) with p = a u' + b u, the Euler equation
        type(section_t), intent(in) :: section
        real(dp), intent(in) :: rate2, x
        complex(dp), allocatable, intent(out) :: h(:, :), side(:, :)
        integer, intent(out) :: info
        complex(dp), allocatable :: a(:, :), b(:, :), c(:, :), f(:, :)
        integer :: n, i
        call reduce(at(section, rate2, x), a, b, c, side, info)
        if (info /= 0) return
        n = size(a, 1)
        allocate (h(2*n, 2*n))
        h = 0
        h(:n, :n) = -b
        do i = 1, n
            h(i, n + i) = 1
        end do
        f = h(:n, :)
        call fortnum_solve(a, f, info)
        h(:n, :) = f
        h(n + 1:, :) = matmul(conjg(transpose(b)), f)
        h(n + 1:, :n) = h(n + 1:, :n) + c
    end subroutine euler

    subroutine at_node(section, rate2, x, y, v, info)
        ! v(w') = side(u') U and v(w) = side(u') U' + side(u) U
        type(section_t), intent(in) :: section
        real(dp), intent(in) :: rate2, x
        complex(dp), intent(in) :: y(:, :)
        complex(dp), intent(out) :: v(:, :)
        integer, intent(out) :: info
        complex(dp), allocatable :: h(:, :), side(:, :)
        integer :: n
        n = size(y, 2)
        call euler(section, rate2, x, h, side, info)
        if (info /= 0) return
        v(:, :n) = matmul(side(:, :n), y(:n, :))
        v(:, n + 1:) = matmul(side(:, :n), matmul(h(:n, :), y)) + matmul(side(:, n + 1:), y(:n, :))
    end subroutine at_node

    subroutine gauss_step(section, rate2, from, to, before, after, info)
        ! Three Gauss stages, order 6
        type(section_t), intent(in) :: section
        real(dp), intent(in) :: rate2, from, to
        complex(dp), intent(in) :: before(:, :)
        complex(dp), intent(out) :: after(:, :)
        integer, intent(out) :: info
        real(dp), parameter :: q = sqrt(15.0_dp), c(3) = 0.5_dp + [-q, 0.0_dp, q]/10, &
            b(3) = [5, 8, 5]/18.0_dp, a(3, 3) = reshape([5/36.0_dp, 5/36.0_dp + q/24, 5/36.0_dp + q/30, &
            2/9.0_dp - q/15, 2/9.0_dp, 2/9.0_dp + q/15, 5/36.0_dp - q/30, 5/36.0_dp - q/24, 5/36.0_dp], [3, 3])
        complex(dp), allocatable :: h(:, :), side(:, :), f(:, :), stage(:, :)
        real(dp) :: step
        integer :: i, j, n, row
        n = size(before, 1); step = (to - from)*(section%to - section%from)/2
        allocate (f(3*n, 3*n), stage(3*n, size(before, 2)))
        f = 0
        do i = 1, 3
            call euler(section, rate2, from + c(i)*(to - from), h, side, info)
            if (info /= 0) return
            row = (i - 1)*n
            do j = 1, 3
                f(row + 1:row + n, (j - 1)*n + 1:j*n) = -step*a(i, j)*h
            end do
            stage(row + 1:row + n, :) = matmul(h, before)
        end do
        do i = 1, 3*n
            f(i, i) = f(i, i) + 1
        end do
        call fortnum_solve(f, stage, info)
        after = before
        do i = 1, 3
            after = after + step*b(i)*stage((i - 1)*n + 1:i*n, :)
        end do
    end subroutine gauss_step

    subroutine fortnum_solve(a, b, info)
        ! b = a^-1 b, a is overwritten
        complex(dp), intent(inout) :: a(:, :), b(:, :)
        integer, intent(out) :: info
        integer :: pivot(size(a, 1))
        call fortnum_zgesv(size(a, 1), size(b, 2), a, size(a, 1), pivot, b, size(b, 1), info)
    end subroutine fortnum_solve

    function at(section, rate2, x) result(s)
        ! S = K + rate2 M at x in [-1, 1] of the section
        type(section_t), intent(in) :: section
        real(dp), intent(in) :: rate2, x
        complex(dp), allocatable :: s(:, :)
        s = evaluate(section%k, x) + rate2*evaluate(section%m, x)
    end function at

    pure function evaluate(c, x, slope) result(value)
        ! sum_k c(:, :, k) T_k(x), or slope times its derivative in x
        complex(dp), intent(in) :: c(:, :, 0:)
        real(dp), intent(in) :: x
        real(dp), intent(in), optional :: slope
        complex(dp) :: value(size(c, 1), size(c, 2))
        real(dp) :: t(0:ubound(c, 3)), d(0:ubound(c, 3))
        integer :: k
        t(0) = 1; d(0) = 0
        if (ubound(c, 3) > 0) then
            t(1) = x; d(1) = 1
        end if
        do k = 2, ubound(c, 3)
            t(k) = 2*x*t(k - 1) - t(k - 2)
            d(k) = 2*t(k - 1) + 2*x*d(k - 1) - d(k - 2)
        end do
        if (present(slope)) t = slope*d
        value = 0
        do k = 0, ubound(c, 3)
            value = value + t(k)*c(:, :, k)
        end do
    end function evaluate

    pure function lobatto(n) result(series)
        ! Coefficient l of the polynomial with values at -cos(pi j/n) is sum_j series(j, l) f_j.
        integer, intent(in) :: n
        real(dp) :: series(0:n, 0:n)
        integer :: j, l
        do l = 0, n
            do j = 0, n
                series(j, l) = 2*cos(l*pi*(n - j)/n)/n
                if (j == 0 .or. j == n) series(j, l) = series(j, l)/2
                if (l == 0 .or. l == n) series(j, l) = series(j, l)/2
            end do
        end do
    end function lobatto

    pure function combine(f, series) result(c)
        complex(dp), intent(in) :: f(:, :, 0:)
        real(dp), intent(in) :: series(0:, 0:)
        complex(dp), allocatable :: c(:, :, :)
        integer :: j, l
        allocate (c(size(f, 1), size(f, 2), 0:ubound(series, 2)), source=(0.0_dp, 0.0_dp))
        do l = 0, ubound(series, 2)
            do j = 0, ubound(f, 3)
                c(:, :, l) = c(:, :, l) + series(j, l)*f(:, :, j)
            end do
        end do
    end function combine
end module milca_family_bounds
