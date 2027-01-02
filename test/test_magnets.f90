module magnet_cases
    !! Superconductors against measured strands and cables, fields at conductors against
    !! Biot-Savart sums over many lines (docs/magnets.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_superconductor
    use milca_conductor_field
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines, coil_set_b_cart, coil_mu0
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'FAILED '//what
        error stop 1
    end subroutine check

    !> LHC strands at 1.9 K: at least 515 A at 10 T and 380 A at 9 T, in wires of 1.065 and 0.825 mm
    !! with 1.65 and 1.95 parts of copper (Evans and Bryant 2008, table 3.1). NbTi of ITER: 2900
    !! A/mm^2 at 5 T and 4.2 K, critical temperature 7.17 K at 5 T (Plant Description Document 2.1).
    subroutine strands
        type(superconductor_t) :: s
        real(dp) :: j(3), least(2), t, dt(3)
        integer :: status
        least = [515/(1.065e-3_dp**2/2.65_dp), 380/(0.825e-3_dp**2/2.95_dp)]*4/pi
        call superconductor('NbTi', s, status)
        call critical_current(s, 10.0_dp, 1.9_dp, 0.0_dp, j(1))
        call critical_current(s, 9.0_dp, 1.9_dp, 0.0_dp, j(2))
        call critical_current(s, 5.0_dp, 4.2_dp, 0.0_dp, j(3))
        call sharing_temperature(s, 5.0_dp, 0.0_dp, 1.0_dp, t, dt)
        print '(a, 2f9.1, a, 2f9.1)', 'NbTi at 1.9 K, 10 and 9 T: ', j(1:2)/1e6_dp, ' A/mm^2, at least', least/1e6_dp
        print '(a, f9.1, a, f7.3, a)', '4.2 K, 5 T: ', j(3)/1e6_dp, ' A/mm^2, critical temperature', t, ' K'
        ! Produced strands lie above the guaranteed value, here by less than twice the error
        call check(all(j(1:2) > least) .and. all(j(1:2) < (1 + 2*s%error)*least), 'NbTi at 1.9 K')
        call check(abs(j(3)/2.9e9_dp - 1) < s%error, 'NbTi at 4.2 K')
        call check(abs(t - 7.17_dp) < 0.03_dp, 'critical temperature of NbTi')
    end subroutine strands

    !> Temperatures at which the cable of the ITER central solenoid shares current, measured in
    !! SULTAN (Martovetsky et al., Table 2), 576 strands, with the strain of their equation (5).
    subroutine cable
        real(dp), parameter :: field(6) = [10.85_dp, 10.85_dp, 10.4_dp, 9.95_dp, 10.85_dp, 10.4_dp], &
            current(6) = [45.1_dp, 40.0_dp, 40.0_dp, 40.0_dp, 30.0_dp, 30.0_dp], &
            right(6) = [7.20_dp, 7.47_dp, 7.77_dp, 8.11_dp, 7.99_dp, 8.30_dp], &
            left(6) = [7.28_dp, 7.53_dp, 7.84_dp, 8.18_dp, 8.04_dp, 8.34_dp]
        type(superconductor_t) :: s
        real(dp) :: t(6), dt(3), strain
        integer :: k, status
        call superconductor('Nb3Sn', s, status)
        do k = 1, 6
            strain = -0.0059_dp - 1.25e-6_dp*current(k)*field(k)
            call sharing_temperature(s, field(k), strain, current(k)*1e3_dp/(576*pi/8*0.83e-3_dp**2), t(k), dt)
            print '(a, f6.2, a, f5.1, a, f8.5, a, f6.2, a, 2f6.2, a)', 'B', field(k), ' T, I', current(k), &
                ' kA, strain', strain, ': Tcs', t(k), ' K, measured', right(k), left(k), ' K'
        end do
        print '(a, f7.3, a)', 'largest deviation', maxval(abs(t - (right + left)/2)), ' K'
        call check(all(abs(t - (right + left)/2) < 0.2_dp), 'current-sharing temperature')
    end subroutine cable

    !> Derivatives against central differences, the current-sharing temperature against the
    !! current, the strain limits, a warning outside of the range.
    subroutine surface
        character(5), parameter :: names(3) = ['NbTi ', 'Nb3Sn', 'REBCO']
        real(dp), parameter :: at(3, 3) = reshape([6.0_dp, 4.5_dp, 0.0_dp, 11.0_dp, 6.0_dp, -0.004_dp, &
            18.0_dp, 20.0_dp, 0.0_dp], [3, 3]), h(3) = [1.0e-4_dp, 1.0e-4_dp, 1.0e-7_dp]
        type(superconductor_t) :: s
        real(dp) :: j, dj(3), up, down, x(3), t, dt(3), ts(2), unused(3), strain(2), error
        logical :: inside
        integer :: k, i, status
        do k = 1, 3
            call superconductor(trim(names(k)), s, status)
            call check(status == 0, 'name')
            call critical_current(s, at(1, k), at(2, k), at(3, k), j, dj, error, inside)
            call check(inside .and. abs(error - merge(0.3_dp, 0.1_dp, k == 2)) < 1e-12_dp, 'range')
            call superconductor(trim(names(k)), s, status, density=2.0e9_dp)
            call critical_current(s, merge(19.0_dp, 5 + 7.0_dp*(k - 1), k == 3), 4.2_dp, &
                merge(-0.0025_dp, 0.0_dp, k == 2), up)
            call check(abs(up/2.0e9_dp - 1) < 1e-12_dp, 'density of the own strand')
            call superconductor(trim(names(k)), s, status)
            do i = 1, 3
                x = at(:, k); x(i) = x(i) + h(i)
                call critical_current(s, x(1), x(2), x(3), up)
                x(i) = x(i) - 2*h(i)
                call critical_current(s, x(1), x(2), x(3), down)
                call check(abs(dj(i) - (up - down)/(2*h(i))) <= 1e-6_dp*(abs(dj(i)) + j/(1e6_dp*h(i))), &
                    'derivative of the critical current')
            end do
            call sharing_temperature(s, at(1, k), at(3, k), j, t, dt)
            call check(abs(t - at(2, k)) < 1e-9_dp, 'current-sharing temperature')
            call sharing_temperature(s, at(1, k), at(3, k), j*1.0001_dp, ts(1), unused)
            call sharing_temperature(s, at(1, k), at(3, k), j*0.9999_dp, ts(2), unused)
            call check(abs(dt(3)*2e-4_dp*j/(ts(1) - ts(2)) - 1) < 1e-5_dp, 'its derivative in j')
            call sharing_temperature(s, at(1, k) + 1e-3_dp, at(3, k), j, ts(1), unused)
            call sharing_temperature(s, at(1, k) - 1e-3_dp, at(3, k), j, ts(2), unused)
            call check(abs(dt(1)*2e-3_dp/(ts(1) - ts(2)) - 1) < 1e-5_dp, 'its derivative in the field')
        end do
        call critical_current(s, 23.0_dp, 20.0_dp, 0.0_dp, j, error=error, inside=inside)
        call check(.not. inside .and. error > 0.3_dp, 'error outside of the range')
        call superconductor('Nb3Sn', s, status)
        call critical_current(s, 12.0_dp, 5.0_dp, -0.006_dp, j)
        call critical_strain(s, 12.0_dp, 5.0_dp, j, strain)
        call check(abs(strain(1) + 0.006_dp) < 1e-9_dp .and. strain(2) > 0, 'strain limits')
        call critical_current(s, 12.0_dp, 5.0_dp, strain(2), up)
        call check(abs(up/j - 1) < 1e-9_dp, 'strain limit in tension')
        call critical_current(s, 25.0_dp, 10.0_dp, 0.0_dp, j)
        call check(abs(j) <= 0, 'no current beyond the critical surface')
    end subroutine surface

    !> Legs of a toroidal field: many coils that fill the ring have the field of Ampere's law, a
    !! thin leg that of a ring of lines, 16 thick legs that of 40 x 40 lines each in closed loops.
    subroutine legs
        type(peak_field_t) :: p, up, down
        real(dp), parameter :: x0(5) = [3.0_dp, 14.0_dp, 0.6_dp, 0.9_dp, 9.0e6_dp]
        real(dp) :: field, ring, x(5), sums(3)
        complex(dp) :: z
        integer :: i, n
        n = 400
        call leg_peak_field(n, 3.0_dp, 14.0_dp, 0.3_dp, 2*pi*2.85_dp/n, 1.0e5_dp, p)
        ring = coil_mu0*n*1e5_dp/(2*pi*3.15_dp)
        print '(a, f9.5, a, f9.5)', 'filled ring', p%field, ' T, Ampere', ring
        ! The gaps between rectangular legs, 10 % of the width in front, leave a ripple
        call check(abs(p%field/ring - 1) < 0.06_dp, 'filled ring')
        n = 12
        call leg_peak_field(n, 3.0_dp, 9.0_dp, 0.02_dp, 0.02_dp, 1.0e6_dp, p)
        ! 2 a sides of a square wire: field of the wire itself at the middle of the side plus the others
        z = cmplx(3.01_dp, 0.0_dp, dp)
        field = coil_mu0*1e6_dp*n/(2*pi)*real(z**(n - 1)/(z**n - 3.0_dp**n) - z**(n - 1)/(z**n - 9.0_dp**n)) &
            - coil_mu0*1e6_dp/(2*pi*0.01_dp)
        call leg_peak_field(1, 3.0_dp, 1.0e6_dp, 0.02_dp, 0.02_dp, 1.0e6_dp, up)
        print '(a, f9.5, a, f9.5)', 'thin legs', p%field, ' T, lines', field + up%field
        call check(abs(p%field/(field + up%field) - 1) < 2e-4_dp, 'thin legs')
        n = 16
        call leg_peak_field(n, x0(1), x0(2), x0(3), x0(4), x0(5), p)
        sums = [loops(n, x0, 10, p), loops(n, x0, 20, p), loops(n, x0, 40, p)]
        print '(a, f9.5, a, 3f9.5)', '16 legs', p%field, ' T, lines 10^2, 20^2, 40^2', sums
        ! The point lies half a cell in front of the lines: first order, which the ratio shows
        call check(abs((sums(2) - sums(1))/(sums(3) - sums(2)) - 2) < 0.05_dp, 'order of the sum')
        call check(abs(p%field/(2*sums(3) - sums(2)) - 1) < 1e-4_dp, 'thick legs')
        do i = 1, 5
            x = x0; x(i) = x0(i)*(1 + 1e-5_dp)
            call leg_peak_field(n, x(1), x(2), x(3), x(4), x(5), up)
            x(i) = x0(i)*(1 - 1e-5_dp)
            call leg_peak_field(n, x(1), x(2), x(3), x(4), x(5), down)
            call check(abs(p%slope(i) - (up%field - down%field)/(2e-5_dp*x0(i))) < 1e-5_dp*p%field/x0(i), &
                'derivative of the field at the legs')
        end do
    end subroutine legs

    !> Field at the place of p from rectangular loops of height 400 m, m x m lines in each leg
    real(dp) function loops(n, x, m, p) result(field)
        integer, intent(in) :: n, m
        real(dp), intent(in) :: x(5)
        type(peak_field_t), intent(in) :: p
        type(coil_set_t) :: set
        real(dp), allocatable :: pts(:, :), weight(:)
        real(dp) :: a, b, c, s, place(3), total(3)
        integer, allocatable :: npts(:)
        integer :: k, i, j, l, status
        allocate (pts(3, 4*n*m*m), npts(n*m*m), weight(n*m*m))
        npts = 4; weight = x(5)/m**2
        l = 0
        do k = 0, n - 1
            c = cos(2*pi*k/n); s = sin(2*pi*k/n)
            do i = 1, m
                do j = 1, m
                    a = x(3)*((i - 0.5_dp)/m - 0.5_dp); b = x(4)*((j - 0.5_dp)/m - 0.5_dp)
                    pts(:, l + 1) = [(x(1) + a)*c - b*s, (x(1) + a)*s + b*c, -200.0_dp]
                    pts(:, l + 2) = pts(:, l + 1) + [0.0_dp, 0.0_dp, 400.0_dp]
                    pts(:, l + 3) = [(x(2) - a)*c - b*s, (x(2) - a)*s + b*c, 200.0_dp]
                    pts(:, l + 4) = pts(:, l + 3) - [0.0_dp, 0.0_dp, 400.0_dp]
                    l = l + 4
                end do
            end do
        end do
        call coil_set_from_polylines(set, npts, pts, status=status)
        ! On a line between sub-conductors
        place = [x(1) + p%u*x(3)/2, nint(p%v*m/2)*x(4)/m, 0.0_dp]
        call coil_set_b_cart(set, weight, place, total)
        field = norm2(total)
    end function loops

    !> Circular coil of rectangular section against a sum over circles of straight pieces.
    subroutine circle
        real(dp) :: section(2), deviation(2), error
        type(peak_field_t) :: p
        real(dp) :: exact(2)
        integer :: k
        do k = 1, 2
            section = [0.2_dp, 0.3_dp]/2**(k - 1)
            call one(section, 240, p, error)
            exact = [bundle(section, 10, p), bundle(section, 20, p)]
            exact(1) = 2*exact(2) - exact(1)
            deviation(k) = p%field/exact(1) - 1
            print '(a, 2f6.3, a, f9.5, a, f9.5, a, es10.2, a, 2f6.2)', 'section', section, ' of a circle of 1 m:', &
                p%field, ' T, sum', exact(1), ', deviation', deviation(k), ' at', p%u, p%v
            print '(a, es10.2)', 'stated error', error
            call check(abs(deviation(k)) < 1.1_dp*error .and. error < 1.5_dp*abs(deviation(k)), 'stated error of a circle')
        end do
        ! Terms of second order in section over radius are neglected: (0.15)^2 = 2 % and (0.075)^2
        call check(abs(deviation(1)) < 0.02_dp .and. abs(deviation(2)) < 0.006_dp, 'circular coil')
        call check(p%u < 0, 'largest field inside of the circle')
        call check(abs(p%curvature - 1) < 1e-6_dp, 'curvature')
    contains
        subroutine one(size_, n, peak, error_)
            real(dp), intent(in) :: size_(2)
            integer, intent(in) :: n
            type(peak_field_t), intent(out) :: peak
            real(dp), intent(out) :: error_
            type(coil_set_t) :: set
            integer :: i, status
            call coil_set_from_polylines(set, [n], reshape([([cos(2*pi*i/n), sin(2*pi*i/n), 0.0_dp], i=1, n)], [3, n]), &
                status=status)
            call coil_peak_field(set, [1.0e6_dp], 1, size_(1), size_(2), peak)
            call coil_field_error(set, [1.0e6_dp], 1, size_(1), size_(2), peak, error_, status)
        end subroutine one

        real(dp) function bundle(size_, m, peak)
            real(dp), intent(in) :: size_(2)
            integer, intent(in) :: m
            type(peak_field_t), intent(in) :: peak
            integer, parameter :: n = 720
            type(coil_set_t) :: set
            real(dp), allocatable :: pts(:, :), weight(:)
            real(dp) :: r, z, b(3)
            integer :: i, j, k_, status
            allocate (pts(3, n*m*m), weight(m*m))
            do j = 1, m
                do k_ = 1, m
                    r = 1 + size_(1)*((j - 0.5_dp)/m - 0.5_dp); z = size_(2)*((k_ - 0.5_dp)/m - 0.5_dp)
                    do i = 1, n
                        pts(:, n*(m*(j - 1) + k_ - 1) + i) = [r*cos(2*pi*(i - 0.5_dp)/n), r*sin(2*pi*(i - 0.5_dp)/n), z]
                    end do
                    ! Uniform current density
                    weight(m*(j - 1) + k_) = 1.0e6_dp/m**2
                end do
            end do
            call coil_set_from_polylines(set, [(n, i=1, m*m)], pts, status=status)
            call coil_set_b_cart(set, weight, [1 + peak%u*size_(1)/2, 0.0_dp, peak%v*size_(2)/2], b)
            bundle = norm2(b)
        end function bundle
    end subroutine circle

    !> Two bent coils of unequal shape against a sum over lines, and the derivatives.
    subroutine coils
        integer, parameter :: n = 160, m = 16
        real(dp), parameter :: depth = 0.12_dp, width = 0.16_dp, h = 1e-4_dp
        type(coil_set_t) :: set
        type(peak_field_t) :: p, up, down, fine
        real(dp) :: current(2), b, x(4), slope, error
        integer :: i, status
        current = [1.0e6_dp, 1.3e6_dp]
        call make(n, 1.0_dp, set)
        call coil_peak_field(set, current, 1, depth, width, p)
        b = lines(8); b = 2*lines(16) - b
        print '(a, f9.5, a, f9.5, a, i0, 2f6.2, a, es10.3)', 'bent coil', p%field, ' T, sum', b, ' at ', p%node, &
            p%u, p%v, ', force per length', p%force
        call check(abs(p%field/b - 1) < 0.01_dp, 'bent coil')
        call coil_field_error(set, current, 1, depth, width, p, error, status)
        print '(a, 2es10.2, f6.3)', 'deviation, stated error, section over radius', p%field/b - 1, error, width*p%curvature
        call check(status == 0 .and. abs(p%field/b - 1) < error .and. error < 0.02_dp, 'stated error of a bent coil')
        ! Few points of the line: the error has to grow with that of the field
        call make(16, 1.0_dp, set)
        call coil_peak_field(set, current, 1, depth, width, up)
        call coil_field_error(set, current, 1, depth, width, up, error, status)
        print '(a, 2es10.2)', '16 points: deviation, stated error', up%field/b - 1, error
        call check(abs(up%field/b - 1) < 1.2_dp*error, 'stated error with few points')
        call make(2*n, 1.0_dp, set)
        call coil_peak_field(set, current, 1, depth, width, fine)
        call check(abs(fine%field/p%field - 1) < 1e-3_dp, 'points of the line')
        do i = 1, 4
            x = [depth, width, 1.0_dp, 1.0_dp]
            x(i) = x(i) + h
            call make(n, x(4), set)
            call coil_peak_field(set, x(3)*current, 1, x(1), x(2), up)
            x(i) = x(i) - 2*h
            call make(n, x(4), set)
            call coil_peak_field(set, x(3)*current, 1, x(1), x(2), down)
            slope = (up%field - down%field)/(2*h)
            call check(abs(p%slope(i) - slope) < 1e-5_dp*p%field/depth, 'derivative of the field at a coil')
        end do
    contains
        function curve(c, t, scale, frame) result(r)
            integer, intent(in) :: c
            real(dp), intent(in) :: t, scale
            real(dp), intent(out), optional :: frame(3, 3)
            real(dp) :: r(3), d(3)
            r = [(1 + 0.15_dp*cos(2*t))*cos(t), (1.2_dp + 0.1_dp*c*sin(t))*sin(t), 0.2_dp*c*sin(2*t) + 0.7_dp*(c - 1)]*scale
            if (.not. present(frame)) return
            d = [-(1 + 0.15_dp*cos(2*t))*sin(t) - 0.3_dp*sin(2*t)*cos(t), &
                (1.2_dp + 0.2_dp*c*sin(t))*cos(t), 0.4_dp*c*cos(2*t)]*scale
            frame(:, 3) = d/norm2(d)
        end function curve

        subroutine make(points, scale, out)
            integer, intent(in) :: points
            real(dp), intent(in) :: scale
            type(coil_set_t), intent(out) :: out
            integer :: j, c, status
            call coil_set_from_polylines(out, [points, points], reshape([((curve(c, 2*pi*j/points, scale), &
                j=0, points - 1), c=1, 2)], [3, 2*points]), status=status)
        end subroutine make

        !> q x q lines in coil 1 and one in coil 2
        real(dp) function lines(q)
            integer, intent(in) :: q
            integer, parameter :: points = 640
            type(coil_set_t) :: many
            real(dp), allocatable :: pts(:, :), weight(:)
            real(dp) :: r(3), f(3, 3), centre(3), place(3), field(3), t
            integer :: j, k, l, c, status
            allocate (pts(3, points*(q*q + 1)), weight(q*q + 1))
            centre = 0
            do j = 0, points - 1
                centre = centre + curve(1, 2*pi*j/points, 1.0_dp)/points
            end do
            weight(:q*q) = current(1)/q**2; weight(q*q + 1) = current(2)
            do j = 0, points
                t = merge(2*pi*(p%node - 1)/n, 2*pi*(j + 0.5_dp)/points, j == points)
                r = curve(1, t, 1.0_dp, f)
                f(:, 1) = r - centre
                f(:, 1) = f(:, 1) - dot_product(f(:, 1), f(:, 3))*f(:, 3)
                f(:, 1) = f(:, 1)/norm2(f(:, 1))
                f(:, 2) = [f(2, 3)*f(3, 1) - f(3, 3)*f(2, 1), f(3, 3)*f(1, 1) - f(1, 3)*f(3, 1), &
                    f(1, 3)*f(2, 1) - f(2, 3)*f(1, 1)]
                if (j == points) exit
                do k = 1, q
                    do l = 1, q
                        c = q*(k - 1) + l - 1
                        pts(:, points*c + j + 1) = r + f(:, 1)*depth*((k - 0.5_dp)/q - 0.5_dp) &
                            + f(:, 2)*width*((l - 0.5_dp)/q - 0.5_dp)
                    end do
                end do
                pts(:, points*q*q + j + 1) = curve(2, t, 1.0_dp)
            end do
            place = r + f(:, 1)*depth/2*p%u + f(:, 2)*width/2*p%v
            call coil_set_from_polylines(many, [(points, j=1, q*q + 1)], pts, status=status)
            call coil_set_b_cart(many, weight, place, field)
            lines = norm2(field)
        end function lines
    end subroutine coils

    !> The two models on the same device: 12 long racetrack coils around a torus. The straight legs
    !! are exact for an infinite length, the curved model for thin coils.
    subroutine racetrack
        integer, parameter :: n = 12, straight = 120, bend = 120
        type(coil_set_t) :: set
        type(peak_field_t) :: legs_, coil
        real(dp) :: pts(3, n*2*(straight + bend)), x, z, a, height
        real(dp), allocatable :: profile(:)
        integer :: k, i, l, status
        height = 20
        l = 0
        do k = 0, n - 1
            do i = 1, 2*(straight + bend)
                a = pi*(modulo(i - 1, straight + bend) - straight)/bend
                if (modulo(i - 1, straight + bend) < straight) then
                    x = -4; z = height*((modulo(i - 1, straight + bend))/real(straight, dp) - 0.5_dp)
                else
                    x = -4*cos(a); z = height/2 + 4*sin(a)
                end if
                if (i > straight + bend) then
                    x = -x; z = -z
                end if
                l = l + 1
                pts(:, l) = [(7 + x)*cos(2*pi*k/n), (7 + x)*sin(2*pi*k/n), z]
            end do
        end do
        call coil_set_from_polylines(set, [(2*(straight + bend), i=1, n)], pts, status=status)
        call leg_peak_field(n, 3.0_dp, 11.0_dp, 0.4_dp, 0.5_dp, 8.0e6_dp, legs_)
        call coil_peak_field(set, [(8.0e6_dp, i=1, n)], 1, 0.4_dp, 0.5_dp, coil, profile)
        print '(a, f9.5, a, f9.5, a, f9.5, a)', 'racetracks: straight legs', legs_%field, ' T, coils', &
            profile(straight/2 + 1), ' T at the middle of the leg,', coil%field, ' T where the bend begins'
        ! Neighbours as lines: (width^2 - depth^2)/(12 distance^2) = 0.3 % of their field
        call check(abs(legs_%field/profile(straight/2 + 1) - 1) < 0.003_dp, 'two models of racetrack coils')
        call check(coil%field > profile(straight/2 + 1), 'larger field at the bend')
    end subroutine racetrack
end module magnet_cases

program test_magnets
    use magnet_cases
    implicit none
    character(32) :: case
    call get_command_argument(1, case)
    select case (case)
    case ('strands'); call strands
    case ('cable'); call cable
    case ('surface'); call surface
    case ('legs'); call legs
    case ('circle'); call circle
    case ('coils'); call coils
    case ('racetrack'); call racetrack
    case default; error stop 'unknown case'
    end select
end program test_magnets
