module milca_vertical_stability
    !! Vertical instability, toroidal mode number n = 0, of an axisymmetric plasma that shifts
    !! rigidly by xi inside a resistive wall and coils (docs/vertical-stability.md):
    !!     M xi'' = F xi - m.I,   d(L I)/dt + R I = -m d xi/dt,
    !! F the destabilising force per shift of the outer field, m the change of the fluxes per shift.
    !! Growing solutions satisfy F - M g^2 - m.(L + R/g)^-1 m = 0. The plasma enters through its
    !! boundary and the surface current B_p/mu0 there, which has the field of the plasma outside and
    !! cancels the outer field inside. Fluxes are integrals over the full turn [V s].
    !! Boundary integrals of the toroidal harmonic n = 1: psi/R exp(i phi) is harmonic.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, toroidal_mode_nystrom_build, &
        toroidal_mode_nystrom_shape_derivatives, TMNYS_OK, TMNYS_SINGLE_LAYER, TMNYS_DOUBLE_LAYER
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_periodic_derivative
    use fortfem_axisymmetric_gs_kernel, only: gs_green, gs_green_gradient, gs_green_hessian
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field
    use milca_gs_coils, only: gs_circuit_set_t, gs_coil_t, gs_coil_filament_list, &
        gs_coil_make_freegs_filaments, gs_coil_rect, gs_coil_grid, gs_coil_filaments
    use milca_vertical_stability_leaves, only: section_point, section_point_jvp, &
        uniform_source, uniform_source_jvp, current_profile, current_profile_jvp
    implicit none
    private
    public :: vertical_plasma_t, vertical_wall_t, vertical_circuits_t, vertical_result_t
    public :: vertical_plasma_shape, vertical_plasma_chart, vertical_plasma_points, &
        vertical_circuits, vertical_stability_run

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi

    integer, parameter, public :: VERTICAL_OK = 0, VERTICAL_INVALID = 1, VERTICAL_SINGULAR = 2
    !> Parameters: elongation, triangularity, major and minor radius [m], poloidal beta,
    !> internal inductance, height of the plasma [m], gap between plasma and wall [m], wall
    !> resistance per square [Ohm], mass of the plasma [kg], current [A], voltage [V] and delay [s]
    !> of the active circuit
    integer, parameter, public :: PAR_ELONGATION = 1, PAR_TRIANGULARITY = 2, PAR_MAJOR = 3, &
        PAR_MINOR = 4, PAR_BETA = 5, PAR_INDUCTANCE = 6, PAR_HEIGHT = 7, PAR_GAP = 8, &
        PAR_SHEET = 9, PAR_MASS = 10, PAR_CURRENT = 11, PAR_VOLTAGE = 12, PAR_DELAY = 13, &
        PARAMETERS = 13
    !> Outputs: growth rate [1/s], stability margin, field index, largest shift that the active
    !> circuit can reverse [m]
    integer, parameter, public :: OUT_GROWTH = 1, OUT_MARGIN = 2, OUT_INDEX = 3, OUT_SHIFT = 4, &
        OUTPUTS = 4

    !> Boundary (R, Z) at equidistant angles, current per length k [A/m] and tangents
    type :: vertical_plasma_t
        real(dp), allocatable :: rz(:, :), k(:), drz(:, :, :), dk(:, :)
    end type vertical_plasma_t

    !> Closed thin wall: half width and half height are those of the plasma plus the gap, unless
    !> they are given. Exponent 2 is an ellipse, larger even numbers approach a rectangle.
    type :: vertical_wall_t
        logical :: present = .true.
        integer :: exponent = 2
        real(dp) :: centre = 0, height = 0, half_width = 0, half_height = 0, triangularity = 0
    end type vertical_wall_t

    !> Coils and plates as circular filaments with turns(filament, circuit)
    type :: vertical_circuits_t
        real(dp), allocatable :: r(:), z(:), radius(:), turns(:, :), resistance(:)
    end type vertical_circuits_t

    type :: vertical_result_t
        integer :: status = VERTICAL_INVALID
        real(dp) :: output(OUTPUTS) = 0, gradient(OUTPUTS, PARAMETERS) = 0
        !> F [N/m], F minus that of the currents without resistance, growth rate without wall and
        !> coils [1/s], L/R time of the currents in wall and coils that the shift induces [s]
        real(dp) :: force = 0, ideal = 0, inertial = 0, wall_time = 0
        !> Mean vertical field of the outer currents, weighted with the current [T]
        real(dp) :: field = 0
    end type vertical_result_t

    !> Curve with its boundary operators and tangents in the parameters
    type :: curve_t
        integer :: n = 0
        type(toroidal_mode_nystrom_t) :: op
        real(dp), allocatable :: d(:, :), drz(:, :, :), dt(:, :, :), l(:), dl(:, :), factors(:, :)
        integer, allocatable :: pivots(:)
    end type curve_t

    interface
        subroutine dgetrf(m, n, a, lda, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgetrf
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgetrs
        subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
        end subroutine dpotrf
        subroutine dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dpotrs
    end interface
contains
    subroutine vertical_plasma_shape(par, n, plasma, status)
        !! Elliptic or D-shaped boundary at n angles (n even). Its surface current is that of the
        !! equilibrium with the current density share R/R0 + (1 - share) R0/R and a ring with the
        !! part core of the current at the centre.
        real(dp), intent(in) :: par(PARAMETERS)
        integer, intent(in) :: n
        type(vertical_plasma_t), intent(out) :: plasma
        integer, intent(out) :: status
        type(curve_t) :: curve
        real(dp) :: k(n, 2), dk(n, PARAMETERS, 2), core, share, dcore(PARAMETERS), &
            dshare(PARAMETERS)
        integer :: p
        status = VERTICAL_INVALID
        if (.not. (all(par([PAR_ELONGATION, PAR_MINOR, PAR_CURRENT]) > 0) &
            .and. par(PAR_MAJOR) > par(PAR_MINOR) .and. abs(par(PAR_TRIANGULARITY)) < 1)) return
        call section(par(PAR_MAJOR), par(PAR_HEIGHT), par(PAR_MINOR), &
            par(PAR_ELONGATION)*par(PAR_MINOR), par(PAR_TRIANGULARITY), 2, &
            unit(PAR_MAJOR), unit(PAR_HEIGHT), unit(PAR_MINOR), &
            par(PAR_ELONGATION)*unit(PAR_MINOR) + par(PAR_MINOR)*unit(PAR_ELONGATION), &
            unit(PAR_TRIANGULARITY), n, plasma%rz, plasma%drz)
        call build_curve(plasma%rz, plasma%drz, curve, status)
        if (status /= VERTICAL_OK) return
        call current_profile(par(PAR_BETA), par(PAR_INDUCTANCE), core, share)
        do p = 1, PARAMETERS
            call current_profile_jvp(par(PAR_BETA), par(PAR_INDUCTANCE), delta(p, PAR_BETA), &
                delta(p, PAR_INDUCTANCE), dcore(p), dshare(p))
        end do
        call surface_current(1, k(:, 1), dk(:, :, 1))
        call surface_current(2, k(:, 2), dk(:, :, 2))
        plasma%k = par(PAR_CURRENT)*((1 - core)*k(:, 1) + core*k(:, 2))
        allocate (plasma%dk(n, PARAMETERS))
        do p = 1, PARAMETERS
            plasma%dk(:, p) = par(PAR_CURRENT)*((1 - core)*dk(:, p, 1) + core*dk(:, p, 2) &
                + dcore(p)*(k(:, 2) - k(:, 1))) + delta(p, PAR_CURRENT)*plasma%k/par(PAR_CURRENT)
        end do
        if (any(plasma%k <= 0)) status = VERTICAL_INVALID
    contains
        subroutine surface_current(kind, k, dk)
            !! Surface current of 1 A in total: psi is the particular solution of the uniform
            !! density (kind 1) or the ring (kind 2) plus R times a harmonic part
            !! that cancels it on the boundary
            integer, intent(in) :: kind
            real(dp), intent(out) :: k(:), dk(:, :)
            real(dp) :: a(n), da(n, PARAMETERS), g(n), dg(n, PARAMETERS), line(n), normal(2), &
                dnormal(2), slope(2), dslope(2), value, dvalue, total, dtotal, outward
            integer :: i, p
            do p = 1, PARAMETERS
                do i = 1, n
                    call source(kind, i, p, a(i), da(i, p), slope, dslope)
                end do
            end do
            call normal_slope(curve, a, da, g, dg)
            do p = 1, PARAMETERS
                do i = 1, n
                    call source(kind, i, p, value, dvalue, slope, dslope)
                    call normal_of(curve, i, p, normal, dnormal)
                    associate (r => plasma%rz(1, i), dr => plasma%drz(1, i, p))
                        outward = dot_product(normal, slope) + normal(1)*a(i)
                        k(i) = -outward/r - g(i)
                        dk(i, p) = -(dot_product(dnormal, slope) + dot_product(normal, dslope) &
                            + dnormal(1)*a(i) + normal(1)*da(i, p))/r + outward*dr/r**2 - dg(i, p)
                    end associate
                end do
            end do
            line = 2*pi/n*curve%l
            total = dot_product(line, k)
            do p = 1, PARAMETERS
                dtotal = dot_product(line, dk(:, p)) + 2*pi/n*dot_product(curve%dl(:, p), k)
                dk(:, p) = (dk(:, p) - k*dtotal/total)/total
            end do
            k = k/total
        end subroutine surface_current

        subroutine source(kind, i, p, trace, dtrace, slope, dslope)
            integer, intent(in) :: kind, i, p
            real(dp), intent(out) :: trace, dtrace, slope(2), dslope(2)
            if (kind == 1) then
                call uniform(i, p, trace, dtrace, slope, dslope)
            else
                call ring(i, p, trace, dtrace, slope, dslope)
            end if
        end subroutine source

        subroutine uniform(i, p, trace, dtrace, slope, dslope)
            integer, intent(in) :: i, p
            real(dp), intent(out) :: trace, dtrace, slope(2), dslope(2)
            call uniform_source(plasma%rz(1, i), plasma%rz(2, i), par(PAR_MAJOR), &
                par(PAR_HEIGHT), share, trace, slope(1), slope(2))
            call uniform_source_jvp(plasma%rz(1, i), plasma%rz(2, i), par(PAR_MAJOR), &
                par(PAR_HEIGHT), share, plasma%drz(1, i, p), plasma%drz(2, i, p), &
                delta(p, PAR_MAJOR), delta(p, PAR_HEIGHT), dshare(p), dtrace, dslope(1), dslope(2))
        end subroutine uniform

        subroutine ring(i, p, trace, dtrace, slope, dslope)
            integer, intent(in) :: i, p
            real(dp), intent(out) :: trace, dtrace, slope(2), dslope(2)
            real(dp) :: green, grad(4), hess(4, 4), move(4)
            associate (r => plasma%rz(1, i))
                call gs_green_hessian(r, plasma%rz(2, i), par(PAR_MAJOR), par(PAR_HEIGHT), green, &
                    grad, hess)
                move = [plasma%drz(:, i, p), delta(p, PAR_MAJOR), delta(p, PAR_HEIGHT)]
                trace = -green/r; slope = grad(:2); dslope = matmul(hess(:2, :), move)
                dtrace = -dot_product(grad, move)/r + green*move(1)/r**2
            end associate
        end subroutine ring
    end subroutine vertical_plasma_shape

    subroutine vertical_plasma_chart(eq, unit_field, edge, n, plasma, shape, status)
        !! Boundary of an axisymmetric nested equilibrium at rho = edge, magnetic field in units of
        !! unit_field [T], lengths in m. Changes of the equilibrium are not differentiated.
        !! shape: elongation, triangularity, major and minor radius, height, current in PAR_ order.
        class(flux_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: unit_field, edge
        integer, intent(in) :: n
        type(vertical_plasma_t), intent(out) :: plasma
        real(dp), intent(inout) :: shape(PARAMETERS)
        integer, intent(out) :: status
        type(flux_point_t) :: point
        real(dp) :: b(3), r, turned
        real(dp) :: rz(2, n), bp(n)
        integer :: i
        status = VERTICAL_INVALID
        do i = 1, n
            call eq%evaluate(edge, 2*pi*(i - 1)/n, 0.0_dp, point)
            b = flux_field(point)*unit_field
            r = norm2(point%x(:2))
            rz(:, i) = [r, point%x(3)]
            bp(i) = norm2([dot_product(b(:2), point%x(:2))/r, b(3)])
            ! The same surface a third of a radian further around the torus
            call eq%evaluate(edge, 2*pi*(i - 1)/n, 1.0_dp/3, point)
            turned = norm2([norm2(point%x(:2)) - r, point%x(3) - rz(2, i)])
            if (turned > 1.0e-6_dp*r) return
        end do
        call vertical_plasma_points(rz, bp, plasma, shape)
        status = VERTICAL_OK
    end subroutine vertical_plasma_chart

    subroutine vertical_plasma_points(rz, bp, plasma, shape)
        !! Boundary (R, Z) [m] and poloidal field [T] at equal steps of a smooth angle
        real(dp), intent(in) :: rz(:, :), bp(:)
        type(vertical_plasma_t), intent(out) :: plasma
        real(dp), intent(inout) :: shape(PARAMETERS)
        real(dp) :: t(2, size(bp))
        integer :: n
        n = size(bp)
        allocate (plasma%drz(2, n, PARAMETERS), plasma%dk(n, PARAMETERS), source=0.0_dp)
        plasma%rz = rz; plasma%k = bp/mu0
        t = transpose(matmul(toroidal_nystrom_periodic_derivative(n), transpose(rz)))
        associate (rr => plasma%rz(1, :), zz => plasma%rz(2, :))
            shape(PAR_MAJOR) = (maxval(rr) + minval(rr))/2
            shape(PAR_MINOR) = (maxval(rr) - minval(rr))/2
            shape(PAR_HEIGHT) = (maxval(zz) + minval(zz))/2
            shape(PAR_ELONGATION) = (maxval(zz) - minval(zz))/(maxval(rr) - minval(rr))
            shape(PAR_TRIANGULARITY) = (shape(PAR_MAJOR) - (rr(maxloc(zz, 1)) &
                + rr(minloc(zz, 1)))/2)/shape(PAR_MINOR)
        end associate
        shape(PAR_CURRENT) = 2*pi/n*sum(norm2(t, 1)*plasma%k)
        plasma%dk(:, PAR_CURRENT) = plasma%k/shape(PAR_CURRENT)
    end subroutine vertical_plasma_points

    subroutine vertical_circuits(set, resistivity, wire, circuits, status)
        !! Filaments of the coils of a coil table. resistivity [Ohm m] of each circuit, wire: radius
        !! [m] of coils that the table gives as filaments. Rectangles are cut into at least 3 by 3
        !! cells, with 0.2235 times the sum of the sides as geometric mean distance of a cell.
        type(gs_circuit_set_t), intent(in) :: set
        real(dp), intent(in) :: resistivity(:), wire
        type(vertical_circuits_t), intent(out) :: circuits
        integer, intent(out) :: status
        type(gs_coil_t) :: coil
        real(dp), allocatable :: r(:), z(:), w(:), turns(:, :)
        real(dp) :: area, radius
        integer :: c, j, nc
        nc = size(set%incidence, 2)
        status = VERTICAL_INVALID
        allocate (circuits%r(0), circuits%z(0), circuits%radius(0), circuits%turns(0, nc))
        allocate (circuits%resistance(nc), source=0.0_dp)
        if (size(resistivity) /= nc .or. any(resistivity <= 0)) return
        do c = 1, size(set%coils)
            coil = set%coils(c)
            if (coil%kind == gs_coil_grid) return
            if (coil%kind == gs_coil_filaments) then
                if (.not. wire > 0) return
                area = pi*wire**2; radius = wire*exp(-0.25_dp)
            else
                if (coil%kind == gs_coil_rect) call gs_coil_make_freegs_filaments(coil, &
                    max(coil%rect%dr, coil%rect%dz)/6)
            end if
            call gs_coil_filament_list(coil, r, z, w)
            if (coil%kind /= gs_coil_filaments) then
                area = coil%rect%dr*coil%rect%dz/size(r)
                associate (nz => count(abs(r - r(1)) <= 1.0e-9_dp*r(1)))
                    radius = 0.2235_dp*(coil%rect%dr*nz/size(r) + coil%rect%dz/nz)
                end associate
            end if
            if (any(r <= 0) .or. .not. area > 0) return
            allocate (turns(size(circuits%r) + size(r), nc))
            turns(:size(circuits%r), :) = circuits%turns
            do j = 1, nc
                turns(size(circuits%r) + 1:, j) = w*set%incidence(c, j)
                circuits%resistance(j) = circuits%resistance(j) &
                    + resistivity(j)*2*pi*sum(r*w**2)*set%incidence(c, j)**2/area
            end do
            call move_alloc(turns, circuits%turns)
            circuits%r = [circuits%r, r]; circuits%z = [circuits%z, z]
            circuits%radius = [circuits%radius, spread(radius, 1, size(r))]
        end do
        if (all(circuits%resistance > 0)) status = VERTICAL_OK
    end subroutine vertical_circuits

    subroutine vertical_stability_run(plasma, wall, circuits, active, frozen, par, nw, result)
        !! active: number of the circuit with the voltage par(PAR_VOLTAGE), 0 for none. frozen: the
        !! flux through the boundary moves with the plasma, otherwise its current density does.
        !! nw: angles on the wall, even.
        type(vertical_plasma_t), intent(in) :: plasma
        type(vertical_wall_t), intent(in) :: wall
        type(vertical_circuits_t), intent(in) :: circuits
        integer, intent(in) :: active, nw
        logical, intent(in) :: frozen
        real(dp), intent(in) :: par(PARAMETERS)
        type(vertical_result_t), intent(out) :: result
        type(curve_t) :: edge, shell
        real(dp), allocatable :: wall_rz(:, :), wall_drz(:, :, :)
        real(dp), allocatable :: m(:), dm(:, :), l(:, :), r(:), dr(:, :), y(:), dly(:, :), &
            line(:), dline(:, :), a(:, :), pull(:), dpull(:, :)
        real(dp), dimension(PARAMETERS) :: dforce, dvalue, dideal, dstart, growth_slope, dmean
        real(dp) :: value, start, mean, low, high, g, joule, step
        integer :: n, nc, ne, np, i, p, info, iteration
        logical :: ok
        n = size(plasma%k); nc = size(circuits%resistance); np = merge(n, 0, frozen)
        if (.not. (par(PAR_MASS) > 0 .and. par(PAR_CURRENT) > 0) .or. active > nc) return
        call build_curve(plasma%rz, plasma%drz, edge, result%status)
        if (result%status /= VERTICAL_OK) return
        ne = 0
        if (wall%present) then
            result%status = VERTICAL_INVALID
            if (.not. par(PAR_SHEET) > 0) return
            call build_wall(ok)
            if (.not. ok) return
            call build_curve(wall_rz, wall_drz, shell, result%status)
            if (result%status /= VERTICAL_OK) return
            ne = nw
        end if
        allocate (line(n), dline(n, PARAMETERS))
        line = 2*pi/n*edge%l*plasma%k
        do p = 1, PARAMETERS
            dline(:, p) = 2*pi/n*(edge%dl(:, p)*plasma%k + edge%l*plasma%dk(:, p))
        end do
        allocate (m(ne + nc + np), dm(ne + nc + np, PARAMETERS), y(ne + nc + np), r(ne + nc + np), &
            dr(ne + nc + np, PARAMETERS), dly(ne + nc + np, PARAMETERS), &
            l(ne + nc + np, ne + nc + np), pull(n), dpull(n, PARAMETERS))
        result%status = VERTICAL_SINGULAR
        call outer_field()
        if (.not. mean < 0) return
        call linkage()
        call inductance()
        ! No current without resistance hinders the shift, then all without their resistance
        start = result%force; dstart = dforce
        if (frozen) call balance(ne + nc + 1, 0.0_dp, 0.0_dp, start, dstart, ok)
        if (frozen .and. .not. ok) return
        result%inertial = sqrt(max(start, 0.0_dp)/par(PAR_MASS))
        value = result%force; dideal = dforce
        if (size(m) > 0) then
            call balance(1, 0.0_dp, 0.0_dp, value, dideal, ok)
            if (.not. ok) return
            if (ne + nc > 0) result%wall_time = (start - value)/dot_product(r, y**2)
        end if
        result%ideal = value
        result%output(OUT_INDEX) = result%force/(2*pi*mean)
        result%gradient(OUT_INDEX, :) = (dforce - result%force*dmean/mean)/(2*pi*mean)
        result%field = mean/par(PAR_CURRENT)
        result%status = VERTICAL_OK
        if (start <= 0) return
        result%output(OUT_MARGIN) = -value/start
        result%gradient(OUT_MARGIN, :) = (value*dstart/start - dideal)/start
        ! The balance falls with the growth rate: one root between 0 and that without a wall
        result%status = VERTICAL_SINGULAR
        high = result%inertial; low = 0; g = high
        if (result%wall_time > 0 .and. value < 0) &
            g = min(high, -start/value/result%wall_time)
        do iteration = 1, 200
            call balance(1, 1/g, g, value, dvalue, ok)
            if (.not. ok) return
            if (value > 0) low = g
            if (value <= 0) high = g
            step = value/(2*par(PAR_MASS)*g + dot_product(r, y**2)/g**2)
            if (abs(step) <= 1.0e-13_dp*g) exit
            g = g + step
            if (.not. (g > low .and. g < high)) g = merge((low + high)/2, sqrt(low*high), low <= 0)
        end do
        call balance(1, 1/g, g, value, dvalue, ok)
        growth_slope = dvalue/(2*par(PAR_MASS)*g + dot_product(r, y**2)/g**2)
        result%output(OUT_GROWTH) = g; result%gradient(OUT_GROWTH, :) = growth_slope
        result%status = VERTICAL_OK
        if (active < 1 .or. result%ideal >= 0) return
        ! Largest shift of the growing solution that the voltage turns around after the delay
        i = ne + active
        joule = dot_product(r, y**2)
        do p = 1, PARAMETERS
            dly(:, p) = dm(:, p) - dly(:, p) - dr(:, p)*y/g + r*y*growth_slope(p)/g**2
        end do
        call dpotrs('L', size(m), PARAMETERS, a, size(m), dly, size(m), info)
        result%output(OUT_SHIFT) = abs(y(i))*par(PAR_VOLTAGE)*exp(-g*par(PAR_DELAY))/joule
        do p = 1, PARAMETERS
            result%gradient(OUT_SHIFT, p) = result%output(OUT_SHIFT)*(dly(i, p)/y(i) &
                - (dot_product(dr(:, p), y**2) + 2*dot_product(r*y, dly(:, p)))/joule &
                - growth_slope(p)*par(PAR_DELAY) - g*delta(p, PAR_DELAY))
        end do
        result%gradient(OUT_SHIFT, PAR_VOLTAGE) = abs(y(i))*exp(-g*par(PAR_DELAY))/joule
    contains
        subroutine build_wall(ok)
            logical, intent(out) :: ok
            real(dp) :: width, half, centre, dwidth(PARAMETERS), dhalf(PARAMETERS), &
                dcentre(PARAMETERS), height, dheight(PARAMETERS)
            width = wall%half_width + par(PAR_GAP); half = wall%half_height + par(PAR_GAP)
            centre = wall%centre; height = wall%height
            dwidth = unit(PAR_GAP); dhalf = unit(PAR_GAP); dcentre = 0; dheight = 0
            if (.not. wall%half_width > 0) then
                width = width + par(PAR_MINOR); half = half + par(PAR_ELONGATION)*par(PAR_MINOR)
                centre = par(PAR_MAJOR); height = par(PAR_HEIGHT)
                dwidth = dwidth + unit(PAR_MINOR)
                dhalf = dhalf + par(PAR_ELONGATION)*unit(PAR_MINOR) &
                    + par(PAR_MINOR)*unit(PAR_ELONGATION)
                dcentre = unit(PAR_MAJOR); dheight = unit(PAR_HEIGHT)
            end if
            call section(centre, height, width, half, wall%triangularity, wall%exponent, &
                dcentre, dheight, dwidth, dhalf, spread(0.0_dp, 1, PARAMETERS), nw, &
                wall_rz, wall_drz)
            ok = all(wall_rz(1, :) > 0) .and. encloses(wall_rz, plasma%rz)
        end subroutine build_wall

        subroutine outer_field()
            !! Force per shift of the field of the outer currents, minus the field of the surface
            !! current inside the boundary, and the flux change of the shifted boundary
            real(dp) :: potential(n), dpotential(n, PARAMETERS), first(n), dfirst(n, PARAMETERS), &
                second(n), dsecond(n, PARAMETERS), across(n), dacross(n, PARAMETERS), rr(n)
            integer :: p
            rr = plasma%rz(1, :)
            call apply(edge, TMNYS_SINGLE_LAYER, plasma%k, plasma%dk, potential, dpotential)
            potential = -mu0*potential; dpotential = -mu0*dpotential
            call plane_slope(edge, 2, potential, dpotential, first, dfirst)
            call plane_slope(edge, 2, first, dfirst, second, dsecond)
            call plane_slope(edge, 1, potential, dpotential, across, dacross)
            result%force = 2*pi*sum(line*rr*second)
            mean = sum(line*(potential/rr + across))
            pull = 2*pi*rr*first
            do p = 1, PARAMETERS
                dforce(p) = 2*pi*sum(dline(:, p)*rr*second + line*plasma%drz(1, :, p)*second &
                    + line*rr*dsecond(:, p))
                dmean(p) = sum(dline(:, p)*(potential/rr + across) + line*(dpotential(:, p)/rr &
                    - potential*plasma%drz(1, :, p)/rr**2 + dacross(:, p)))
                dpull(:, p) = 2*pi*(plasma%drz(1, :, p)*first + rr*dfirst(:, p))
            end do
        end subroutine outer_field

        subroutine linkage()
            !! Changes of the fluxes per shift and resistances
            real(dp) :: change, dchange(PARAMETERS)
            integer :: i, p
            m = 0; dm = 0; r = 0; dr = 0
            !$omp parallel do default(none) private(i, p) &
            !$omp shared(ne, nw, wall_rz, wall_drz, shell, par, m, dm, r, dr)
            do i = 1, ne
                call shift_flux(wall_rz(:, i), wall_drz(:, i, :), m(i), dm(i, :))
                r(i) = par(PAR_SHEET)*nw*wall_rz(1, i)/shell%l(i)
                do p = 1, PARAMETERS
                    dr(i, p) = r(i)*(wall_drz(1, i, p)/wall_rz(1, i) - shell%dl(i, p)/shell%l(i) &
                        + delta(p, PAR_SHEET)/par(PAR_SHEET))
                end do
            end do
            !$omp end parallel do
            do i = 1, size(circuits%r)
                call shift_flux([circuits%r(i), circuits%z(i)], &
                    reshape([(0.0_dp, p=1, 2*PARAMETERS)], [2, PARAMETERS]), change, dchange)
                m(ne + 1:ne + nc) = m(ne + 1:ne + nc) + circuits%turns(i, :)*change
                do p = 1, PARAMETERS
                    dm(ne + 1:ne + nc, p) = dm(ne + 1:ne + nc, p) + circuits%turns(i, :)*dchange(p)
                end do
            end do
            r(ne + 1:ne + nc) = circuits%resistance
            if (.not. frozen) return
            m(ne + nc + 1:) = pull; dm(ne + nc + 1:, :) = dpull
        end subroutine linkage

        subroutine shift_flux(x, dx, change, dchange)
            real(dp), intent(in) :: x(2), dx(2, PARAMETERS)
            real(dp), intent(out) :: change, dchange(PARAMETERS)
            real(dp) :: green, grad(4), hess(4, 4)
            integer :: k, p
            change = 0; dchange = 0
            do k = 1, n
                call gs_green_hessian(x(1), x(2), plasma%rz(1, k), plasma%rz(2, k), green, &
                    grad, hess)
                change = change + line(k)*grad(4)
                do p = 1, PARAMETERS
                    dchange(p) = dchange(p) + dline(k, p)*grad(4) + line(k)*(dot_product( &
                        hess(4, :2), dx(:, p)) + dot_product(hess(4, 3:), plasma%drz(:, k, p)))
                end do
            end do
            change = 2*pi*mu0*change; dchange = 2*pi*mu0*dchange
        end subroutine shift_flux

        subroutine inductance()
            real(dp) :: filaments(size(circuits%r), size(circuits%r)), x(2)
            integer :: i, j
            l = 0
            if (ne > 0) call own_block(shell, l(:ne, :ne))
            do j = 1, size(circuits%r)
                x = [circuits%r(j), circuits%z(j)]
                do i = 1, ne
                    l(i, ne + 1:ne + nc) = l(i, ne + 1:ne + nc) &
                        + circuits%turns(j, :)*mutual(wall_rz(:, i), x)
                end do
                do i = 1, size(circuits%r)
                    if (i /= j) filaments(i, j) = mutual([circuits%r(i), circuits%z(i)], x)
                end do
                filaments(j, j) = mu0*x(1)*(log(8*x(1)/circuits%radius(j)) - 2)
                do i = 1, np
                    l(ne + 1:ne + nc, ne + nc + i) = l(ne + 1:ne + nc, ne + nc + i) &
                        + circuits%turns(j, :)*mutual(plasma%rz(:, i), x)
                end do
            end do
            l(ne + 1:ne + nc, ne + 1:ne + nc) = matmul(transpose(circuits%turns), &
                matmul(filaments, circuits%turns))
            do j = 1, np
                do i = 1, ne
                    l(i, ne + nc + j) = mutual(wall_rz(:, i), plasma%rz(:, j))
                end do
            end do
            if (frozen) call own_block(edge, l(ne + nc + 1:, ne + nc + 1:))
            do j = 1, size(m)
                do i = 1, j - 1
                    l(j, i) = l(i, j)
                end do
            end do
        end subroutine inductance

        subroutine balance(first, inverse, rate, value, dvalue, ok)
            !! value = F - M rate^2 - m.y with (L + inverse R) y = m for the currents from first on,
            !! derivatives at fixed rate. Leaves y, dly and the factors a.
            integer, intent(in) :: first
            real(dp), intent(in) :: inverse, rate
            real(dp), intent(out) :: value, dvalue(PARAMETERS)
            logical, intent(out) :: ok
            integer :: i, p, info
            value = result%force - par(PAR_MASS)*rate**2
            dvalue = dforce - unit(PAR_MASS)*rate**2
            ok = .true.
            if (size(m) == 0) return
            y = m; y(:first - 1) = 0
            a = l
            a(:, :first - 1) = 0; a(:first - 1, :) = 0
            do i = 1, size(m)
                a(i, i) = a(i, i) + inverse*r(i)
                if (i < first) a(i, i) = 1
            end do
            call dpotrf('L', size(m), a, size(m), info)
            ok = info == 0
            if (.not. ok) return
            call dpotrs('L', size(m), 1, a, size(m), y, size(m), info)
            call inductance_tangent()
            value = value - dot_product(m, y)
            do p = 1, PARAMETERS
                dvalue(p) = dvalue(p) - 2*dot_product(dm(:, p), y) &
                    + dot_product(y, dly(:, p)) + inverse*dot_product(dr(:, p), y**2)
            end do
        end subroutine balance

        subroutine inductance_tangent()
            !! dly(:, p) = (d L/d par(p)) y
            integer :: i, j, p
            real(dp) :: x(2), carried, change
            dly = 0
            if (ne > 0) call own_tangent(shell, y(:ne), dly(:ne, :))
            do p = 1, PARAMETERS
                do j = 1, size(circuits%r)
                    x = [circuits%r(j), circuits%z(j)]
                    carried = dot_product(circuits%turns(j, :), y(ne + 1:ne + nc))
                    do i = 1, ne
                        change = moved(wall_rz(:, i), x, wall_drz(:, i, p), [0.0_dp, 0.0_dp])
                        dly(i, p) = dly(i, p) + change*carried
                        dly(ne + 1:ne + nc, p) = dly(ne + 1:ne + nc, p) &
                            + circuits%turns(j, :)*change*y(i)
                    end do
                    do i = 1, np
                        change = moved(plasma%rz(:, i), x, plasma%drz(:, i, p), [0.0_dp, 0.0_dp])
                        dly(ne + nc + i, p) = dly(ne + nc + i, p) + change*carried
                        dly(ne + 1:ne + nc, p) = dly(ne + 1:ne + nc, p) &
                            + circuits%turns(j, :)*change*y(ne + nc + i)
                    end do
                end do
            end do
            if (.not. frozen) return
            call own_tangent(edge, y(ne + nc + 1:), dly(ne + nc + 1:, :))
            do p = 1, PARAMETERS
                do j = 1, np
                    do i = 1, ne
                        change = moved(wall_rz(:, i), plasma%rz(:, j), wall_drz(:, i, p), &
                            plasma%drz(:, j, p))
                        dly(i, p) = dly(i, p) + change*y(ne + nc + j)
                        dly(ne + nc + j, p) = dly(ne + nc + j, p) + change*y(i)
                    end do
                end do
            end do
        end subroutine inductance_tangent
    end subroutine vertical_stability_run

    subroutine section(centre, height, width, half, triangularity, exponent, dcentre, dheight, &
            dwidth, dhalf, dtriangularity, n, rz, drz)
        !! n points at equidistant angles with their tangents
        real(dp), intent(in) :: centre, height, width, half, triangularity
        real(dp), dimension(PARAMETERS), intent(in) :: dcentre, dheight, dwidth, dhalf, &
            dtriangularity
        integer, intent(in) :: exponent, n
        real(dp), allocatable, intent(out) :: rz(:, :), drz(:, :, :)
        real(dp) :: t, rho
        integer :: i, p
        allocate (rz(2, n), drz(2, n, PARAMETERS))
        do i = 1, n
            t = 2*pi*(i - 1)/n
            rho = (cos(t)**exponent + sin(t)**exponent)**(-1.0_dp/exponent)
            call section_point(t, rho, centre, height, width, half, triangularity, rz(1, i), &
                rz(2, i))
            do p = 1, PARAMETERS
                call section_point_jvp(t, rho, centre, height, width, half, triangularity, 0.0_dp, &
                    0.0_dp, dcentre(p), dheight(p), dwidth(p), dhalf(p), dtriangularity(p), &
                    drz(1, i, p), drz(2, i, p))
            end do
        end do
    end subroutine section

    pure logical function encloses(outer, inner)
        !! All points of inner have the winding number of the polygon outer
        real(dp), intent(in) :: outer(:, :), inner(:, :)
        real(dp) :: a(2), b(2), turn
        integer :: i, j
        encloses = .false.
        do j = 1, size(inner, 2)
            turn = 0
            do i = 1, size(outer, 2)
                a = outer(:, i) - inner(:, j)
                b = outer(:, modulo(i, size(outer, 2)) + 1) - inner(:, j)
                turn = turn + atan2(a(1)*b(2) - a(2)*b(1), dot_product(a, b))
            end do
            if (abs(turn) < pi) return
        end do
        encloses = .true.
    end function encloses

    subroutine build_curve(rz, drz, self, status)
        real(dp), intent(in) :: rz(:, :), drz(:, :, :)
        type(curve_t), intent(out) :: self
        integer, intent(out) :: status
        integer :: p, info
        self%n = size(rz, 2)
        status = VERTICAL_INVALID
        call toroidal_mode_nystrom_build(self%op, rz, 1, info)
        if (info /= TMNYS_OK) return
        self%d = toroidal_nystrom_periodic_derivative(self%n)
        self%drz = drz
        self%l = norm2(self%op%tangent, 1)
        allocate (self%dt, mold=drz)
        allocate (self%dl(self%n, PARAMETERS), self%pivots(self%n))
        do p = 1, PARAMETERS
            self%dt(:, :, p) = matmul(drz(:, :, p), transpose(self%d))
            self%dl(:, p) = sum(self%dt(:, :, p)*self%op%tangent, 1)/self%l
        end do
        self%factors = self%op%single
        call dgetrf(self%n, self%n, self%factors, self%n, self%pivots, info)
        if (info == 0) status = VERTICAL_OK
    end subroutine build_curve

    pure subroutine normal_of(self, i, p, normal, dnormal)
        !! Outward unit normal and its change with the parameter p
        type(curve_t), intent(in) :: self
        integer, intent(in) :: i, p
        real(dp), intent(out) :: normal(2), dnormal(2)
        normal = self%op%normal(:, i)
        dnormal = (self%op%orientation*[self%dt(2, i, p), -self%dt(1, i, p)] &
            - normal*self%dl(i, p))/self%l(i)
    end subroutine normal_of

    subroutine apply(self, which, x, dx, y, dy)
        !! y = single or double layer of x with tangents
        type(curve_t), intent(in) :: self
        integer, intent(in) :: which
        real(dp), intent(in) :: x(:), dx(:, :)
        real(dp), intent(out) :: y(:), dy(:, :)
        real(dp) :: jacobian(self%n, 2, self%n)
        integer :: info, p, k
        if (which == TMNYS_SINGLE_LAYER) then
            y = matmul(self%op%single, x); dy = matmul(self%op%single, dx)
        else
            y = matmul(self%op%double, x); dy = matmul(self%op%double, dx)
        end if
        if (.not. any(abs(self%drz) > 0)) return
        call toroidal_mode_nystrom_shape_derivatives(self%op, which, x, x, jac_right=jacobian, &
            status=info)
        if (info /= TMNYS_OK) error stop 'vertical_stability: shape derivative'
        do p = 1, PARAMETERS
            do k = 1, self%n
                dy(:, p) = dy(:, p) + matmul(jacobian(:, :, k), self%drz(:, k, p))
            end do
        end do
    end subroutine apply

    subroutine normal_slope(self, a, da, g, dg)
        !! g = da/dn on the inner side for a exp(i phi) harmonic inside: S g = (1/2 + K) a
        type(curve_t), intent(in) :: self
        real(dp), intent(in) :: a(:), da(:, :)
        real(dp), intent(out) :: g(:), dg(:, :)
        real(dp) :: y(self%n, 1), dy(self%n, PARAMETERS), still(self%n, PARAMETERS)
        integer :: info
        call apply(self, TMNYS_DOUBLE_LAYER, a, da, y(:, 1), dy)
        y(:, 1) = y(:, 1) + a/2; dy = dy + da/2
        call dgetrs('N', self%n, 1, self%factors, self%n, self%pivots, y, self%n, info)
        g = y(:, 1)
        still = 0
        call apply(self, TMNYS_SINGLE_LAYER, g, still, y(:, 1), dg)
        dg = dy - dg
        call dgetrs('N', self%n, PARAMETERS, self%factors, self%n, self%pivots, dg, self%n, info)
    end subroutine normal_slope

    subroutine plane_slope(self, axis, a, da, v, dv)
        !! Derivative of the harmonic function along R (axis 1) or Z (2) on the inner side
        type(curve_t), intent(in) :: self
        integer, intent(in) :: axis
        real(dp), intent(in) :: a(:), da(:, :)
        real(dp), intent(out) :: v(:), dv(:, :)
        real(dp) :: g(self%n), dg(self%n, PARAMETERS), along(self%n), dalong(self%n), &
            normal(2), dnormal(2)
        integer :: i, p
        call normal_slope(self, a, da, g, dg)
        along = matmul(self%d, a)
        do p = 1, PARAMETERS
            dalong = matmul(self%d, da(:, p))
            do i = 1, self%n
                call normal_of(self, i, p, normal, dnormal)
                associate (t => self%op%tangent(axis, i), l => self%l(i))
                    v(i) = normal(axis)*g(i) + t*along(i)/l**2
                    dv(i, p) = dnormal(axis)*g(i) + normal(axis)*dg(i, p) + (self%dt(axis, i, p) &
                        *along(i) + t*dalong(i) - 2*t*along(i)*self%dl(i, p)/l)/l**2
                end associate
            end do
        end do
    end subroutine plane_slope

    pure subroutine own_block(self, l)
        !! Inductances of the rings on a curve, one per angle
        type(curve_t), intent(in) :: self
        real(dp), intent(out) :: l(:, :)
        integer :: i, j
        do j = 1, self%n
            do i = 1, self%n
                l(i, j) = mu0*self%n*self%op%rz(1, i)*self%op%single(i, j)/self%l(j)
            end do
        end do
    end subroutine own_block

    subroutine own_tangent(self, y, change)
        type(curve_t), intent(in) :: self
        real(dp), intent(in) :: y(:)
        real(dp), intent(inout) :: change(:, :)
        real(dp) :: x(self%n), dx(self%n, PARAMETERS), flux(self%n), dflux(self%n, PARAMETERS)
        integer :: p
        x = y/self%l
        do p = 1, PARAMETERS
            dx(:, p) = -x*self%dl(:, p)/self%l
        end do
        call apply(self, TMNYS_SINGLE_LAYER, x, dx, flux, dflux)
        do p = 1, PARAMETERS
            change(:, p) = change(:, p) + mu0*self%n*(self%drz(1, :, p)*flux &
                + self%op%rz(1, :)*dflux(:, p))
        end do
    end subroutine own_tangent

    pure real(dp) function mutual(x, y)
        real(dp), intent(in) :: x(2), y(2)
        mutual = 2*pi*mu0*gs_green(x(1), x(2), y(1), y(2))
    end function mutual

    pure real(dp) function moved(x, y, dx, dy)
        !! Change of the mutual inductance
        real(dp), intent(in) :: x(2), y(2), dx(2), dy(2)
        real(dp) :: green, grad(4)
        moved = 0
        if (.not. (any(abs(dx) > 0) .or. any(abs(dy) > 0))) return
        call gs_green_gradient(x(1), x(2), y(1), y(2), green, grad)
        moved = 2*pi*mu0*dot_product(grad, [dx, dy])
    end function moved

    pure function unit(p) result(e)
        integer, intent(in) :: p
        real(dp) :: e(PARAMETERS)
        e = 0; e(p) = 1
    end function unit

    pure real(dp) function delta(p, q)
        integer, intent(in) :: p, q
        delta = merge(1.0_dp, 0.0_dp, p == q)
    end function delta
end module milca_vertical_stability
