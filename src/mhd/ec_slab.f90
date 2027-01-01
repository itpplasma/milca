module milca_ec_slab
    ! Full-wave solution for a cold magnetised plasma layered in one direction
    ! (docs/cyclotron-wave-conversion.md). Lengths are in units of the vacuum wave length
    ! over 2 pi, fields vary as exp(i (Ny y + Nz z) - i omega t), and the plasma starts at x = 0.
    ! The reflection matrix S of the layer follows from a Riccati equation that runs from the dense
    ! end to the vacuum. Around the upper hybrid resonance the path goes through complex x on the
    ! side that weak collisions select, so that the resonance absorbs without any damping put in.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init
    use fortnum_lapack_geev, only: fortnum_zgeev
    use fortnum_ode, only: ode_problem_t, ode_workspace_t, ode_solution_t, ode_integrate
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_ec_waves, only: ec_polarisation, EC_O_MODE, EC_X_MODE
    implicit none
    private
    public :: ec_slab_t, ec_slab, ec_slab_scatter, ec_slab_conversion, ec_slab_beam, ec_slab_rough
    public :: ec_slab_point, ec_cold_tensor, ec_vacuum_modes, ec_vacuum_mix, ec_mjolhus

    integer, parameter, public :: EC_SLAB_OK = 0, EC_SLAB_INPUT = 1, EC_SLAB_RESONANCE = 2, &
        EC_SLAB_STEPS = 3
    complex(dp), parameter :: i1 = (0.0_dp, 1.0_dp)

    !> X = (omega_p/omega)^2 and the vector Y = e B/(m omega) at the nodes x, cubic between them
    type :: ec_slab_t
        type(cubic_spline_t) :: profile
        real(dp) :: depth = 0 !! last node
        real(dp) :: damping = 0 !! collision frequency over omega
    end type ec_slab_t

    type :: path_t
        type(ec_slab_t), pointer :: slab => null()
        complex(dp) :: to_modes(4, 4), from_modes(4, 4), start, step, centre
        real(dp) :: ny, nz, turn = 0
        integer :: piece = 1
    end type path_t
contains
    subroutine ec_slab(x, density, field, slab, status)
        !! Layer from density(:) = X and field(3, :) = Y at the nodes x, x(1) = 0
        real(dp), intent(in) :: x(:), density(:), field(:, :)
        type(ec_slab_t), intent(out) :: slab
        integer, intent(out) :: status
        status = EC_SLAB_INPUT
        if (abs(x(1)) > 0 .or. any(density < 0)) return
        call cubic_spline_init(x, reshape([density, field(1, :), field(2, :), field(3, :)], &
            [size(x), 4]), slab%profile, status)
        if (status /= 0) status = EC_SLAB_INPUT
        slab%depth = x(size(x))
    end subroutine ec_slab

    subroutine ec_slab_point(slab, piece, x, density, field)
        !! X and Y at complex x on the cubic of a piece
        type(ec_slab_t), intent(in) :: slab
        integer, intent(in) :: piece
        complex(dp), intent(in) :: x
        complex(dp), intent(out) :: density, field(3)
        complex(dp) :: t, v(4)
        real(dp) :: h
        associate (p => slab%profile, i => piece)
            h = p%x(i + 1) - p%x(i); t = (x - p%x(i))/h
            v = p%y(i, :) + t**2*(3 - 2*t)*(p%y(i + 1, :) - p%y(i, :)) &
                + h*t*(1 - t)*((1 - t)*p%slope(i, :) - t*p%slope(i + 1, :))
        end associate
        density = v(1); field = v(2:4)
    end subroutine ec_slab_point

    pure function ec_cold_tensor(x, y, damping) result(eps)
        !! Dielectric tensor: u (1 + i nu/omega) + i u x Y = E and eps E = E - X u
        complex(dp), intent(in) :: x, y(3)
        real(dp), intent(in) :: damping
        complex(dp) :: eps(3, 3), c, q
        integer :: i, j
        c = 1 + i1*damping
        q = -x/(c*(c**2 - sum(y*y)))
        ! Inverse of c + i [. x Y]: (c^2 - Y Y - i c [. x Y])/(c (c^2 - Y^2))
        do j = 1, 3
            do i = 1, 3
                eps(i, j) = -q*y(i)*y(j)
            end do
            eps(j, j) = eps(j, j) + 1 + q*c**2
        end do
        eps(1, 2) = eps(1, 2) - i1*q*c*y(3); eps(2, 1) = eps(2, 1) + i1*q*c*y(3)
        eps(2, 3) = eps(2, 3) - i1*q*c*y(1); eps(3, 2) = eps(3, 2) + i1*q*c*y(1)
        eps(3, 1) = eps(3, 1) - i1*q*c*y(2); eps(1, 3) = eps(1, 3) + i1*q*c*y(2)
    end function ec_cold_tensor

    pure function system(eps, ny, nz) result(a)
        ! d/dx (E_y, E_z, H_y, H_z) from Maxwell's equations, E_x and H_x eliminated
        complex(dp), intent(in) :: eps(3, 3)
        real(dp), intent(in) :: ny, nz
        complex(dp) :: a(4, 4), ex(4), hx(4)
        ex = [-eps(1, 2), -eps(1, 3), cmplx(nz, 0, dp), cmplx(-ny, 0, dp)]/eps(1, 1)
        hx = [cmplx(-nz, 0, dp), cmplx(ny, 0, dp), (0.0_dp, 0.0_dp), (0.0_dp, 0.0_dp)]
        a(1, :) = ny*ex; a(1, 4) = a(1, 4) + 1
        a(2, :) = nz*ex; a(2, 3) = a(2, 3) - 1
        a(3, :) = ny*hx - eps(3, 1)*ex
        a(3, 1) = a(3, 1) - eps(3, 2); a(3, 2) = a(3, 2) - eps(3, 3)
        a(4, :) = nz*hx + eps(2, 1)*ex
        a(4, 1) = a(4, 1) + eps(2, 2); a(4, 2) = a(4, 2) + eps(2, 3)
        a = i1*a
    end function system

    pure subroutine ec_vacuum_modes(ny, nz, e, modes)
        !! Plane waves in vacuum with the power flux 1/2 along x: unit fields e(:, k) and
        !! (E_y, E_z, H_y, H_z) in modes(:, k), k = 1, 2 into the plasma and 3, 4 out of it, the
        !! field first along the layer, then in the plane of incidence
        real(dp), intent(in) :: ny, nz
        real(dp), intent(out) :: e(3, 4), modes(4, 4)
        real(dp) :: nx, n(3), h(3), t
        integer :: k
        nx = sqrt(1 - ny**2 - nz**2); t = hypot(ny, nz)
        do k = 1, 4
            n = [merge(nx, -nx, k <= 2), ny, nz]
            e(:, k) = [0.0_dp, 1.0_dp, 0.0_dp]
            if (t > 1.0e-12_dp) e(:, k) = [0.0_dp, -nz, ny]/t
            if (mod(k, 2) == 0) e(:, k) = cross(n, e(:, k))
            h = cross(n, e(:, k))
            modes(:, k) = [e(2, k), e(3, k), h(2), h(3)]/sqrt(nx)
        end do
    end subroutine ec_vacuum_modes

    subroutine ec_slab_scatter(slab, ny, nz, s, status, tolerance)
        !! Amplitudes S a of the reflected waves for the amplitudes a of the incident ones, both in
        !! the basis of ec_vacuum_modes. What is missing in |S a|^2 is absorbed at the resonance or
        !! leaves through the dense end.
        type(ec_slab_t), intent(in), target :: slab
        real(dp), intent(in) :: ny, nz
        complex(dp), intent(out) :: s(2, 2)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance
        type(path_t) :: path
        real(dp) :: e(3, 4), m(4, 4), tol, roots(64), side(64), radius, from, low
        integer :: k, j, count
        status = EC_SLAB_INPUT; s = 0
        if (ny**2 + nz**2 >= 1) return
        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        path%slab => slab; path%ny = ny; path%nz = nz
        call ec_vacuum_modes(ny, nz, e, m)
        path%from_modes = m; path%to_modes = inverse(m)
        call dense_end(path, s, status)
        if (status /= EC_SLAB_OK) return
        from = slab%depth
        do k = size(slab%profile%x) - 1, 1, -1
            path%piece = k
            call resonances(path, count, roots, side)
            do j = count, 1, -1
                low = slab%profile%x(k)
                radius = min(from - roots(j), (roots(j) - low)/merge(1, 2, j == 1))
                if (j > 1) radius = min(radius, (roots(j) - roots(j - 1))/2)
                radius = min(radius/2, 3.0_dp)
                if (radius < 1.0e-6_dp) then
                    status = EC_SLAB_RESONANCE ! on a node, where the continuation ends
                    return
                end if
                call run(from, roots(j) + radius)
                path%turn = side(j); path%centre = roots(j)
                path%start = radius; path%step = 1
                call integrate(path, s, tol, status)
                path%turn = 0
                if (status /= EC_SLAB_OK) return
                from = roots(j) - radius
            end do
            call run(from, slab%profile%x(k))
            if (status /= EC_SLAB_OK) return
            from = slab%profile%x(k)
        end do
    contains
        subroutine run(a, b)
            real(dp), intent(in) :: a, b
            if (status /= EC_SLAB_OK .or. .not. a > b) return
            path%start = a; path%step = b - a
            call integrate(path, s, tol, status)
        end subroutine run
    end subroutine ec_slab_scatter

    subroutine resonances(path, count, roots, side)
        ! Zeros of eps_xx in the piece and the sign of its slope. Collisions move the zero to
        ! Im x = -Im(eps_xx)/slope with Im(eps_xx) > 0, and the path passes on the other side.
        type(path_t), intent(in) :: path
        integer, intent(out) :: count
        real(dp), intent(out) :: roots(:), side(:)
        integer, parameter :: parts = 200
        real(dp) :: a, b, fa, fb, c, fc, h, low
        integer :: i, it
        count = 0
        associate (x => path%slab%profile%x, k => path%piece)
            low = x(k); h = (x(k + 1) - low)/parts
        end associate
        fb = value(low)
        do i = 1, parts
            a = low + (i - 1)*h; b = low + i*h
            fa = fb; fb = value(b)
            if (fa*fb >= 0 .or. count == size(roots)) cycle
            do it = 1, 60
                c = (a + b)/2; fc = value(c)
                if (fa*fc > 0) then
                    a = c
                else
                    b = c
                end if
            end do
            ! A change of sign through infinity is the cyclotron resonance, not a zero
            if (abs(value(b)) > 1 .or. abs(value(a)) > 1) cycle
            count = count + 1
            roots(count) = (a + b)/2; side(count) = sign(1.0_dp, fb - fa)
        end do
    contains
        real(dp) function value(x)
            real(dp), intent(in) :: x
            complex(dp) :: density, field(3), eps(3, 3)
            call ec_slab_point(path%slab, path%piece, cmplx(x, 0, dp), density, field)
            eps = ec_cold_tensor(density, field, 0.0_dp)
            value = real(eps(1, 1))
        end function value
    end subroutine resonances

    subroutine dense_end(path, s, status)
        ! The two waves that decay or leave behind the last node, where the plasma is uniform.
        ! Weak damping tells outgoing from incoming waves.
        type(path_t), intent(in) :: path
        complex(dp), intent(out) :: s(2, 2)
        integer, intent(out) :: status
        complex(dp) :: density, field(3), a(4, 4), w(4), v(4, 4), none(1, 4), work(64), up(2, 2)
        real(dp) :: rwork(8)
        integer :: k, j, order(4), info
        call ec_slab_point(path%slab, size(path%slab%profile%x) - 1, cmplx(path%slab%depth, 0, dp), &
            density, field)
        a = matmul(path%to_modes, matmul(system(ec_cold_tensor(density, field, &
            path%slab%damping + 1.0e-7_dp), path%ny, path%nz), path%from_modes))
        call fortnum_zgeev('N', 'V', 4, a, 4, w, none, 1, v, 4, work, size(work), rwork, info)
        status = merge(EC_SLAB_OK, EC_SLAB_INPUT, info == 0)
        order = [1, 2, 3, 4]
        do k = 1, 2
            j = k - 1 + minloc(real(w(order(k:))), 1)
            order([k, j]) = order([j, k])
        end do
        up = v(1:2, order(:2))
        up = reshape([up(2, 2), -up(2, 1), -up(1, 2), up(1, 1)], [2, 2]) &
            /(up(1, 1)*up(2, 2) - up(1, 2)*up(2, 1))
        s = matmul(v(3:4, order(:2)), up)
    end subroutine dense_end

    subroutine integrate(path, s, tol, status)
        type(path_t), intent(in) :: path
        complex(dp), intent(inout) :: s(2, 2)
        real(dp), intent(in) :: tol
        integer, intent(out) :: status
        type(ode_problem_t) :: problem
        type(ode_workspace_t) :: work
        type(ode_solution_t) :: solution
        type(fortnum_status_t) :: report
        problem%rhs => riccati
        problem%t0 = 0; problem%t1 = 1; problem%rtol = tol; problem%atol = tol
        problem%y0 = [real(s), aimag(s)]
        call ode_integrate(problem, work, solution, report, path)
        status = merge(EC_SLAB_OK, EC_SLAB_STEPS, report%code == FORTNUM_OK)
        associate (y => solution%y(:, solution%nsteps + 1))
            s = reshape(cmplx(y(:4), y(5:), dp), [2, 2])
        end associate
    end subroutine integrate

    subroutine riccati(t, y, dydt, ctx)
        ! dS/dx = A21 + A22 S - S A11 - S A12 S in the basis of the vacuum waves
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dydt(:)
        class(*), intent(in), optional :: ctx
        complex(dp) :: x, slope, a(4, 4), s(2, 2), ds(2, 2), density, field(3), turn
        real(dp), parameter :: pi = acos(-1.0_dp)
        select type (ctx)
        type is (path_t)
            if (abs(ctx%turn) > 0) then
                ! Half circle from the right to the left, below the axis for a falling eps_xx
                turn = ctx%start*exp(i1*pi*t*ctx%turn)
                x = ctx%centre + turn; slope = i1*pi*ctx%turn*turn
            else
                x = ctx%start + t*ctx%step; slope = ctx%step
            end if
            call ec_slab_point(ctx%slab, ctx%piece, x, density, field)
            a = slope*matmul(ctx%to_modes, matmul(system(ec_cold_tensor(density, field, &
                ctx%slab%damping), ctx%ny, ctx%nz), ctx%from_modes))
            s = reshape(cmplx(y(:4), y(5:), dp), [2, 2])
            ds = a(3:4, 1:2) + matmul(a(3:4, 3:4), s) - matmul(s, a(1:2, 1:2) &
                + matmul(a(1:2, 3:4), s))
            dydt = [real(ds), aimag(ds)]
        end select
    end subroutine riccati

    subroutine ec_slab_conversion(slab, ny, nz, mode, converted, reflected, status, tolerance)
        !! For a mode that comes from the vacuum: the power that is reflected in both modes,
        !! reflected(1) O and reflected(2) X, and the rest `converted`
        type(ec_slab_t), intent(in) :: slab
        real(dp), intent(in) :: ny, nz
        integer, intent(in) :: mode
        real(dp), intent(out) :: converted, reflected(2)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance
        complex(dp) :: s(2, 2), into(2, 2), out(2, 2), b(2)
        call ec_slab_scatter(slab, ny, nz, s, status, tolerance)
        converted = 0; reflected = 0
        if (status /= EC_SLAB_OK) return
        call ec_vacuum_mix(ny, nz, slab%profile%y(1, 2:4), into, out)
        b = matmul(conjg(transpose(out)), matmul(s, into(:, mode)))
        reflected = abs(b)**2
        converted = 1 - sum(reflected)
    end subroutine ec_slab_conversion

    subroutine ec_slab_beam(slab, ny, nz, waist, mode, converted, reflected, status, tolerance)
        !! ec_slab_conversion for a Gaussian beam with the central index (ny, nz), the radii
        !! waist(:) of the field at 1/e, first along the layer and across the beam, then in its
        !! plane of incidence, and everywhere the polarisation of its centre. 0 is a plane wave.
        type(ec_slab_t), intent(in) :: slab
        real(dp), intent(in) :: ny, nz, waist(2)
        integer, intent(in) :: mode
        real(dp), intent(out) :: converted, reflected(2)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance
        integer, parameter :: half = 16
        real(dp), parameter :: width = 4
        real(dp) :: e(3, 4), m(4, 4), n(3), axis(3), q(2), weight, total, lost(2)
        complex(dp) :: s(2, 2), into(2, 2), out(2, 2), b(2), field(3), a(2)
        integer :: i, j, k, last(2)
        converted = 0; reflected = 0; total = 0; lost = 0; status = EC_SLAB_INPUT
        if (ny**2 + nz**2 >= 1) return
        status = EC_SLAB_OK
        axis = [sqrt(1 - ny**2 - nz**2), ny, nz]
        field = ec_polarisation(mode, axis, slab%profile%y(1, 2:4))
        call ec_vacuum_modes(ny, nz, e, m)
        last = merge(half, 0, waist > 0)
        !$omp parallel do collapse(2) default(none) reduction(+:total, lost) &
        !$omp reduction(max:status) private(i, j, k, q, n, weight, s, into, out, b, a) &
        !$omp shared(last, waist, e, axis, field, slab, tolerance)
        do i = -last(1), last(1)
            do j = -last(2), last(2)
                ! The power of the spectrum is exp(-(waist q)^2/2)
                q = width*[i, j]/(half*max(waist, 1.0e-30_dp))
                where (last == 0) q = 0
                if (sum(q**2) >= 1) cycle
                n = q(1)*e(:, 1) + q(2)*e(:, 2) + sqrt(1 - sum(q**2))*axis
                if (n(1) <= 1.0e-3_dp) cycle
                weight = exp(-sum((waist*q)**2)/2)*dot_product(n, axis)
                call ec_slab_scatter(slab, n(2), n(3), s, k, tolerance)
                status = max(status, k)
                if (k /= EC_SLAB_OK) cycle
                call ec_vacuum_mix(n(2), n(3), slab%profile%y(1, 2:4), into, out)
                call basis(n, field, a)
                b = matmul(conjg(transpose(out)), matmul(s, a))
                total = total + weight; lost = lost + weight*abs(b)**2
            end do
        end do
        !$omp end parallel do
        if (.not. total > 0) status = EC_SLAB_INPUT
        if (status /= EC_SLAB_OK) return
        reflected = lost/total; converted = 1 - sum(reflected)
    contains
        subroutine basis(n_, field_, a_)
            ! Amplitudes of the part of the field that is across the wave n_
            real(dp), intent(in) :: n_(3)
            complex(dp), intent(in) :: field_(3)
            complex(dp), intent(out) :: a_(2)
            real(dp) :: e_(3, 4), m_(4, 4)
            call ec_vacuum_modes(n_(2), n_(3), e_, m_)
            a_ = [sum(e_(:, 1)*field_), sum(e_(:, 2)*field_)]
            a_ = a_/norm2(abs(a_))
        end subroutine basis
    end subroutine ec_slab_beam

    subroutine ec_slab_rough(slab, ny, nz, waist, slope, mode, converted, reflected, status, tolerance)
        !! ec_slab_beam for a cut-off layer that density fluctuations tilt across the field. The
        !! tangent of the tilt is normal with the deviation slope, the amplitude of the layer over
        !! the correlation length (Laqua et al. 1997). B is along z at the cut-off. Holds for
        !! fluctuations long against the wave.
        type(ec_slab_t), intent(in) :: slab
        real(dp), intent(in) :: ny, nz, waist(2), slope
        integer, intent(in) :: mode
        real(dp), intent(out) :: converted, reflected(2)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tolerance
        integer, parameter :: half = 20
        real(dp) :: angle, nx, power, back(2), weight, total
        integer :: i
        if (.not. slope > 0) then
            call ec_slab_beam(slab, ny, nz, waist, mode, converted, reflected, status, tolerance)
            return
        end if
        converted = 0; reflected = 0; total = 0; status = EC_SLAB_INPUT
        if (ny**2 + nz**2 >= 1) return
        nx = sqrt(1 - ny**2 - nz**2)
        ! Trapezoidal rule over 5 deviations, exact to rounding for a smooth conversion
        do i = -half, half
            angle = atan(5*slope*i/half)
            weight = exp(-12.5_dp*(real(i, dp)/half)**2)
            total = total + weight
            ! A tilt that turns the wave away from the layer converts nothing
            if (nx*cos(angle) - ny*sin(angle) <= 0) then
                reflected(mode) = reflected(mode) + weight; cycle
            end if
            call ec_slab_beam(slab, ny*cos(angle) + nx*sin(angle), nz, waist, mode, power, back, &
                status, tolerance)
            if (status /= EC_SLAB_OK) return
            converted = converted + weight*power; reflected = reflected + weight*back
        end do
        status = EC_SLAB_OK
        converted = converted/total; reflected = reflected/total
    end subroutine ec_slab_rough

    subroutine ec_vacuum_mix(ny, nz, y, into, out)
        !! Columns: amplitudes of the O and the X mode in the basis of ec_vacuum_modes, into the
        !! plasma and out of it, at the field y of its edge
        real(dp), intent(in) :: ny, nz, y(3)
        complex(dp), intent(out) :: into(2, 2), out(2, 2)
        real(dp) :: e(3, 4), m(4, 4), nx
        complex(dp) :: field(3)
        integer :: mode, k
        call ec_vacuum_modes(ny, nz, e, m)
        nx = sqrt(1 - ny**2 - nz**2)
        do mode = EC_O_MODE, EC_X_MODE
            field = ec_polarisation(mode, [nx, ny, nz], y)
            into(:, mode) = [(sum(e(:, k)*field), k=1, 2)]
            field = ec_polarisation(mode, [-nx, ny, nz], y)
            out(:, mode) = [(sum(e(:, k)*field), k=3, 4)]
        end do
    end subroutine ec_vacuum_mix

    pure real(dp) function ec_mjolhus(length, y, ny, nz, waist) result(t)
        !! Conversion of the O mode for a long gradient across B (Mjolhus 1984): length is k0 times
        !! the scale length of the density at the cut-off X = 1, y = |Y|, nz along B. With waist,
        !! k0 times the 1/e radius of the field, the mean over the plane waves of a round beam,
        !! exp(-(waist q)^2/2) in each direction q across it
        real(dp), intent(in) :: length, y, ny, nz
        real(dp), intent(in), optional :: waist
        real(dp) :: across, along, best, spread(2)
        across = acos(-1.0_dp)*length*sqrt(y/2); along = 2*(1 + y)*across
        best = sqrt(y/(1 + y)); spread = 1
        if (present(waist)) then
            if (waist > 0) spread = 1 + 2*[across, along*(1 - nz**2)]/waist**2
        end if
        t = exp(-across*ny**2/spread(1) - along*(best - abs(nz))**2/spread(2))/sqrt(product(spread))
    end function ec_mjolhus

    pure function inverse(a) result(b)
        ! Gauss-Jordan elimination with row exchange
        real(dp), intent(in) :: a(4, 4)
        real(dp) :: b(4, 4), m(4, 8), row(8)
        integer :: i, j, k
        m = 0; m(:, :4) = a
        do i = 1, 4
            m(i, 4 + i) = 1
        end do
        do i = 1, 4
            k = i - 1 + maxloc(abs(m(i:, i)), 1)
            row = m(k, :); m(k, :) = m(i, :); m(i, :) = row/row(i)
            do j = 1, 4
                if (j /= i) m(j, :) = m(j, :) - m(j, i)*m(i, :)
            end do
        end do
        b = m(:, 5:)
    end function inverse

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_ec_slab
