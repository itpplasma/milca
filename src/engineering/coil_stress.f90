module milca_coil_stress
    !! Forces, stored energy and stresses of the coils (docs/coil-stress.md): long cylinder of
    !! layers under the Lorentz force, D-shaped toroidal field coils without bending, coils of any
    !! shape by their inductances.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_mu0
    use milca_magnet_leaves, only: layer_stiffness, layer_stiffness_jvp, layer_stress, layer_stress_jvp, &
        layer_axial, layer_axial_jvp, bar_curvature
    use milca_conductor_field, only: lines_refined
    implicit none
    private
    public :: layered_cylinder_t, layered_cylinder, toroidal_load, solenoid_load, hoop_force, d_coil_t, d_coil, &
        line_energy

    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Inductance of a ring with a rectangular section from its line: too small by up to this times the square
    !! of the larger side over the radius, sides 0.05 to 0.3 m at 1 m (docs/coil-stress.md)
    real(dp), parameter :: ring_error = 0.022_dp

    !> n layers, layer i between the radii r(i) and r(i + 1). Stiffness in the plane and along the axis [Pa], force
    !! density load(1) + load(2) r + load(3)/r along the radius [N/m^3], axial force [N]
    type :: layered_cylinder_t
        real(dp), allocatable :: r(:), plane(:), axial(:), nu(:), load(:, :)
        real(dp) :: force = 0
    end type layered_cylinder_t

    !> Coil without bending between the radii inner and outer: half height of its straight leg and
    !! of the coil [m], length of its line [m], vertical force on the upper half of all coils [N],
    !! stored energy [J]. Derivatives in inner, outer and field times radius.
    type :: d_coil_t
        real(dp) :: leg = 0, height = 0, length = 0, force = 0, energy = 0
        real(dp) :: dforce(3) = 0, denergy(3) = 0
    end type d_coil_t

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
contains
    !> Stresses s(component, side, layer) [Pa]: radial, hoop, axial at the inner and outer side of a
    !! layer. No pressure inside and outside, layers joined to each other. With the changes d of the
    !! inputs ds are the changes of the stresses, from the derivative of the equations.
    subroutine layered_cylinder(c, s, strain, status, d, ds)
        type(layered_cylinder_t), intent(in) :: c
        real(dp), intent(out) :: s(:, :, :), strain
        integer, intent(out) :: status
        type(layered_cylinder_t), intent(in), optional :: d
        real(dp), intent(out), optional :: ds(:, :, :)
        real(dp) :: m(2*size(c%plane) + 1, 2*size(c%plane) + 1), x(2*size(c%plane) + 1, 1), &
            lu(2*size(c%plane) + 1, 2*size(c%plane) + 1), v(5), unit(3), rhs(2*size(c%plane) + 1, 1)
        integer :: n, i, k, side, nn, pivot(2*size(c%plane) + 1)
        n = size(c%plane); nn = 2*n + 1
        status = 1; s = 0; strain = 0
        if (present(ds)) ds = 0
        if (.not. (c%r(1) > 0 .and. all(c%r(2:) > c%r(:n)) .and. all(c%plane > 0) &
            .and. all(c%axial > 0))) return
        ! The equations are linear in the unknowns: the load gives the right-hand side, unit changes
        ! of the unknowns the columns
        m = 0; rhs = 0
        rhs(nn, 1) = c%force/(2*pi)
        do i = 1, n
            do side = 0, 1
                v = state(i, side, [0.0_dp, 0.0_dp, 0.0_dp])
                call add(rhs(:, 1), i, side, -v)
                do k = 1, 3
                    unit = 0; unit(k) = 1
                    v = state(i, side, unit) - v
                    call add(m(:, merge(nn, 2*i - 2 + k, k == 3)), i, side, v)
                    v = state(i, side, [0.0_dp, 0.0_dp, 0.0_dp])
                end do
            end do
        end do
        lu = m; x = rhs
        call dgesv(nn, 1, lu, nn, pivot, x, nn, status)
        if (status /= 0) return
        strain = x(nn, 1)
        do i = 1, n
            do side = 0, 1
                v = state(i, side, [x(2*i - 1, 1), x(2*i, 1), x(nn, 1)])
                s(:, side + 1, i) = v(2:4)
            end do
        end do
        if (.not. (present(d) .and. present(ds))) return
        rhs = 0
        rhs(nn, 1) = d%force/(2*pi)
        do i = 1, n
            do side = 0, 1
                call add(rhs(:, 1), i, side, -change(i, side, [0.0_dp, 0.0_dp, 0.0_dp]))
            end do
        end do
        call dgesv(nn, 1, m, nn, pivot, rhs, nn, status)
        do i = 1, n
            do side = 0, 1
                v = change(i, side, [rhs(2*i - 1, 1), rhs(2*i, 1), rhs(nn, 1)])
                ds(:, side + 1, i) = v(2:4)
            end do
        end do
    contains
        !> Place of the unknowns: b scales with r^2, so that all columns have the same size
        function state(l, at, y) result(w)
            integer, intent(in) :: l, at
            real(dp), intent(in) :: y(3)
            real(dp) :: w(5), k, po, r
            r = c%r(l + at)
            call layer_stiffness(c%plane(l), c%axial(l), c%nu(l), c%nu(l), k, po)
            call layer_stress(r, y(1), y(2)*c%r(l + 1)**2, y(3), k, po, c%nu(l), c%load(1, l), &
                c%load(2, l), c%load(3, l), w(1), w(2), w(3))
            call layer_axial(r, y(3), c%axial(l), c%nu(l), w(2), w(3), c%load(1, l), c%load(2, l), &
                c%load(3, l), w(4), w(5))
        end function state

        function change(l, at, dy) result(w)
            integer, intent(in) :: l, at
            real(dp), intent(in) :: dy(3)
            real(dp) :: w(5), k, po, dk, dpo, r, v0(5)
            r = c%r(l + at)
            v0 = state(l, at, [x(2*l - 1, 1), x(2*l, 1), x(nn, 1)])
            call layer_stiffness(c%plane(l), c%axial(l), c%nu(l), c%nu(l), k, po)
            call layer_stiffness_jvp(c%plane(l), c%axial(l), c%nu(l), c%nu(l), d%plane(l), d%axial(l), &
                d%nu(l), d%nu(l), dk, dpo)
            call layer_stress_jvp(r, x(2*l - 1, 1), x(2*l, 1)*c%r(l + 1)**2, x(nn, 1), k, po, c%nu(l), &
                c%load(1, l), c%load(2, l), c%load(3, l), d%r(l + at), dy(1), &
                dy(2)*c%r(l + 1)**2 + 2*x(2*l, 1)*c%r(l + 1)*d%r(l + 1), dy(3), dk, dpo, d%nu(l), d%load(1, l), &
                d%load(2, l), d%load(3, l), w(1), w(2), w(3))
            call layer_axial_jvp(r, x(nn, 1), c%axial(l), c%nu(l), v0(2), v0(3), c%load(1, l), &
                c%load(2, l), c%load(3, l), d%r(l + at), dy(3), d%axial(l), d%nu(l), w(2), w(3), &
                d%load(1, l), d%load(2, l), d%load(3, l), w(4), w(5))
        end function change

        !> Equations: radial stress at the inner surface, displacement (in stresses per length) and
        !! stress at each interface, stress at the outer surface, axial force
        subroutine add(row, l, at, w)
            real(dp), intent(inout) :: row(:)
            integer, intent(in) :: l, at
            real(dp), intent(in) :: w(5)
            integer :: e
            row(nn) = row(nn) + merge(w(5), -w(5), at == 1)
            if (at == 0) then
                e = 2*l - 2 ! interface below layer l
                if (l == 1) then
                    row(1) = row(1) + w(2)
                else
                    row(e) = row(e) - w(1)*c%plane(1)/c%r(1)
                    row(e + 1) = row(e + 1) - w(2)
                end if
            else if (l == n) then
                row(2*n) = row(2*n) + w(2)
            else
                row(2*l) = row(2*l) + w(1)*c%plane(1)/c%r(1)
                row(2*l + 1) = row(2*l + 1) + w(2)
            end if
        end subroutine add
    end subroutine layered_cylinder

    !> Force density of a layer that carries the current density j [A/m^2] along the axis, with the
    !! current within its inner radius r1: inward, from the smeared field of all coils
    pure function toroidal_load(j, r1, within) result(load)
        real(dp), intent(in) :: j, r1, within
        real(dp) :: load(3)
        load = [0.0_dp, -coil_mu0*j**2/2, -coil_mu0*j*(within/(2*pi) - j*r1**2/2)]
    end function toroidal_load

    !> Force density of a long solenoid between r1 and r2 with the field b in its bore
    pure function solenoid_load(b, r1, r2) result(load)
        real(dp), intent(in) :: b, r1, r2
        real(dp) :: load(3)
        load = b**2/(coil_mu0*(r2 - r1)**2)*[r2, -1.0_dp, 0.0_dp]
    end function solenoid_load

    !> Force per length [N/m] around a cylinder that holds a load between r1 and r2, integral of the
    !! hoop stress over all layers: that of load times r, by the balance of forces along the radius
    pure real(dp) function hoop_force(load, r1, r2) result(force)
        real(dp), intent(in) :: load(3), r1, r2
        force = load(1)*(r2**2 - r1**2)/2 + load(2)*(r2**3 - r1**3)/3 + load(3)*(r2 - r1)
    end function hoop_force

    !> Toroidal field coils of the shape without bending: constant tension, radius of curvature
    !! k r with k = ln(outer/inner)/2, closed by a straight leg. Fields of discrete coils are
    !! smeared around the torus.
    subroutine d_coil(inner, outer, field_radius, c)
        real(dp), intent(in) :: inner, outer, field_radius
        type(d_coil_t), intent(out) :: c
        real(dp) :: k, r0, i0, i1, di1, area, dk(2), dr0(2), darea_k, scale
        k = log(outer/inner)/2
        r0 = sqrt(inner*outer)
        call bessel(k, i0, i1)
        c%leg = pi*r0*k*i1
        c%height = half_height(r0, k)
        c%length = 2*c%leg + 2*pi*r0*k*i0
        scale = pi*field_radius**2/coil_mu0
        c%force = scale*2*k
        c%dforce = [-scale/inner, scale/outer, 2*c%force/field_radius]
        ! Integral of the height of the coil over the radius, divided by the radius
        area = 2*pi*r0*k*(k*(i0 + i1) - i1)
        c%energy = scale*area
        di1 = i0 - i1/k
        darea_k = area/k + 2*pi*r0*k*(i0 + i1 + k*(i1 + di1) - di1)
        dk = [-0.5_dp/inner, 0.5_dp/outer]
        dr0 = [0.5_dp*r0/inner, 0.5_dp*r0/outer]
        c%denergy(1:2) = scale*(darea_k*dk + area*dr0/r0)
        c%denergy(3) = 2*c%energy/field_radius
    end subroutine d_coil

    !> Modified Bessel functions of order 0 and 1 by their series, k below 2 for any torus
    pure subroutine bessel(k, i0, i1)
        real(dp), intent(in) :: k
        real(dp), intent(out) :: i0, i1
        real(dp) :: term
        integer :: m
        i0 = 0; i1 = 0; term = 1
        do m = 0, 40
            i0 = i0 + term
            i1 = i1 + term*k/(2*(m + 1))
            term = term*(k/2)**2/real(m + 1, dp)**2
        end do
    end subroutine bessel

    !> Height where the tangent is horizontal, by the trapezoidal rule with its end corrections
    pure real(dp) function half_height(r0, k) result(z)
        real(dp), intent(in) :: r0, k
        integer, parameter :: n = 200
        real(dp) :: a
        integer :: i
        z = 0
        do i = 0, n
            a = pi/2*i/n
            z = z + merge(0.5_dp, 1.0_dp, i == 0 .or. i == n)*cos(a)*exp(k*cos(a))
        end do
        ! Derivative of the integrand at pi/2 is -1, at 0 it vanishes
        z = r0*k*(z*pi/(2*n) + (pi/(2*n))**2/12)
    end function half_height

    !> Energy [J] of closed lines of current with a rectangular section: first(c) is the first
    !! point of coil c, x all points. Mutual terms between lines, own term with the length of
    !! Landreman, Hurwitz and Antonsen that replaces the section. error is relative: difference to twice
    !! as many points, and terms of second order in the section over the radius of curvature and over the
    !! distance of two lines
    subroutine line_energy(x, first, current, depth, width, energy, error)
        real(dp), intent(in) :: x(:, :), current(:), depth, width
        integer, intent(in) :: first(:)
        real(dp), intent(out) :: energy
        real(dp), intent(out), optional :: error
        real(dp) :: finer(3, 2*size(x, 2)), second(2), more
        call sum_lines(x, first, current, depth, width, energy, second)
        if (.not. present(error)) return
        call lines_refined(x, first, finer)
        call sum_lines(finer, 2*first - 1, current, depth, width, more, second)
        error = abs(more/energy - 1) + sum(abs(second))/energy
    end subroutine line_energy

    subroutine sum_lines(x, first, current, depth, width, energy, second)
        real(dp), intent(in) :: x(:, :), current(:), depth, width
        integer, intent(in) :: first(:)
        real(dp), intent(out) :: energy, second(2)
        real(dp) :: t(3, size(x, 2)), reg, b1, b2, a2, own, distance(3), h, pair, curvature, bent(3), &
            side(3, 2, size(x, 2)), r2
        integer :: c, n, i, j, k, coil(size(x, 2))
        call bar_curvature(0.1_dp*depth, 0.1_dp*width, depth/2, width/2, 0.0_dp, 0.0_dp, b1, b2, reg)
        do c = 1, size(current)
            n = first(c + 1) - first(c)
            do i = 0, n - 1
                coil(first(c) + i) = c
                t(:, first(c) + i) = (45*(at(i + 1) - at(i - 1)) - 9*(at(i + 2) - at(i - 2)) &
                    + at(i + 3) - at(i - 3))/60
                ! Directions of depth and width as in coil_self_field
                associate (along => t(:, first(c) + i), p => side(:, 1, first(c) + i), q => side(:, 2, first(c) + i))
                    p = at(i) - sum(x(:, first(c):first(c) + n - 1), dim=2)/n
                    p = p - dot_product(p, along)*along/dot_product(along, along)
                    p = p/norm2(p)
                    q = [along(2)*p(3) - along(3)*p(2), along(3)*p(1) - along(1)*p(3), along(1)*p(2) - along(2)*p(1)] &
                        /norm2(along)
                end associate
            end do
        end do
        energy = 0; second = 0
        !$omp parallel do schedule(dynamic, 16) reduction(+:energy, second) &
        !$omp private(c, n, h, a2, own, j, k, distance, pair, curvature, bent, r2)
        do i = 1, size(x, 2)
            c = coil(i)
            if (.not. abs(current(c)) > 0) cycle
            n = first(c + 1) - first(c)
            h = 2*pi/n
            a2 = dot_product(t(:, i), t(:, i))/h**2
            own = h*sqrt(a2)*log(64*a2/reg)
            bent = x(:, first(c) + modulo(i - first(c) + 1, n)) - 2*x(:, i) + x(:, first(c) + modulo(i - first(c) - 1, n))
            bent = bent - dot_product(bent, t(:, i))*t(:, i)/(h**2*a2)
            curvature = norm2(bent)/(h**2*a2)
            do j = 1, size(x, 2)
                distance = x(:, i) - x(:, j)
                if (coil(j) == c) then
                    if (j == i) cycle ! both parts cancel there
                    k = j - i
                    own = own + dot_product(t(:, i), t(:, j))/sqrt(dot_product(distance, distance) + reg) &
                        - h**2*a2/sqrt(2*(1 - cos(h*k))*a2 + reg)
                else
                    pair = current(c)*current(coil(j))*dot_product(t(:, i), t(:, j))/norm2(distance)
                    energy = energy + pair
                    ! Mean of 1/distance over both sections, from its second derivatives
                    r2 = dot_product(distance, distance)
                    second(1) = second(1) + pair/(24*r2**2)*sum([depth, width]**2*(3*matmul(distance, side(:, :, i))**2 &
                        + 3*matmul(distance, side(:, :, j))**2 - 2*r2))
                end if
            end do
            energy = energy + current(c)**2*own
            second(2) = second(2) + current(c)**2*abs(own)*ring_error*(curvature*max(depth, width))**2
        end do
        !$omp end parallel do
        energy = energy*coil_mu0/(8*pi); second = second*coil_mu0/(8*pi)
    contains
        pure function at(m) result(p)
            integer, intent(in) :: m
            real(dp) :: p(3)
            p = x(:, first(c) + modulo(m, n))
        end function at
    end subroutine sum_lines
end module milca_coil_stress
