module ic_waves_cases
    ! Ion cyclotron waves: susceptibility against its integral over time, tunnelling through a pair
    ! of cutoff and resonance, a wave oblique to field and plane, turning axes, a given field in a
    ! torus, energy (docs/ion-cyclotron-waves.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ic_dielectric
    use milca_ic_full_wave
    use milca_ic_passes
    use milca_ic_section
    implicit none
    private
    public :: tensor, budden, oblique, axes, torus, section, passes
    !> Electrons, deuterium and hydrogen without temperature for the tunnelling
    real(dp), parameter :: omega = 2*acos(-1.0_dp)*45.0e6_dp
    type(ic_species_t), parameter :: cold(3) = [ic_species_t(-1.0_dp, IC_ME), &
        ic_species_t(1.0_dp, 2.0_dp*IC_U), ic_species_t(1.0_dp, IC_U, collisions=1.0e-3_dp)]
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine require(ok, text)
        logical, intent(in) :: ok
        character(*), intent(in) :: text
        if (ok) return
        print '(2a)', 'FAIL ', text
        error stop 1
    end subroutine require

    subroutine tensor()
        !! The linear Vlasov equation integrated along the gyration, without harmonics or Bessel
        !! functions: chi = i X int dt e^{i t} <v F.D v' e^{-i k.(x - x')}> over a Gaussian of v
        type(ic_state_t) :: s
        complex(dp) :: a(3, 3), b(3, 3)
        real(dp) :: worst, error
        real(dp), parameter :: cases(7, 6) = reshape([ &
            0.48_dp, 2.0e-3_dp, 1.0_dp, 5.0_dp, 30.0_dp, 4.0_dp, 0.0_dp, &
            0.48_dp, 2.0e-3_dp, 7.0_dp, -5.0_dp, 30.0_dp, 4.0_dp, 0.0_dp, &
            1.02_dp, 1.0e-2_dp, 3.0_dp, 8.0_dp, 60.0_dp, 4.0_dp, 0.0_dp, &
            0.70_dp, 1.0e-2_dp, 0.4_dp, 6.0_dp, 150.0_dp, 9.0_dp, 0.0_dp, &
            0.49_dp, 1.0e-2_dp, 1.0_dp, 5.0_dp, 90.0_dp, 6.0_dp, 0.03_dp, &
            -900.0_dp, 0.1_dp, 1.0_dp, 9.0_dp, 50.0_dp, 1.0_dp, 0.0_dp], [7, 6])
        integer :: k
        worst = 0
        do k = 1, size(cases, 2)
            s = ic_state_t(1.0_dp, cases(1, k), cases(2, k), cases(3, k))
            a = ic_susceptibility(s, nint(cases(6, k)) + 4, cases(4, k), cases(5, k), nu=cases(7, k))
            b = orbits(s, cases(4, k), cases(5, k), cases(7, k))
            error = maxval(abs(a - b)/abs(b))
            print '(a, i2, es10.2)', 'case, deviation', k, error
            worst = max(worst, error)
        end do
        ! Every component by itself: those of the electrons across the field are far smaller than the
        ! one along it, and the integral keeps fewer digits of them
        call require(worst < 1.0e-6_dp, 'susceptibility')
    end subroutine tensor

    function orbits(s, npar, nperp, nu) result(chi)
        !! Trapezoidal rule in the time over omega. Gaussian decay makes it converge exponentially
        !! after the end point correction by a graded start
        type(ic_state_t), intent(in) :: s
        real(dp), intent(in) :: npar, nperp, nu !! nu: rate of collisions over omega
        complex(dp) :: chi(3, 3), mean(3), f, sum3
        real(dp) :: cov(3), d(3), k(3), t, w, last, back(3, 3), path(3, 3), a(3), u, h
        complex(dp), parameter :: im = (0, 1)
        integer :: i, j, l, m, q
        integer, parameter :: panels = 20000, nodes = 4
        real(dp), parameter :: x(nodes) = [-0.861136311594053_dp, -0.339981043584856_dp, &
            0.339981043584856_dp, 0.861136311594053_dp]
        real(dp), parameter :: g(nodes) = [0.347854845137454_dp, 0.652145154862546_dp, &
            0.652145154862546_dp, 0.347854845137454_dp]
        integer :: p, n1, n2
        cov = s%speed**2/2*[s%ratio, s%ratio, 1.0_dp] ! over c^2
        d = 1/cov ! -d ln f0/dv = d v
        k = [nperp, 0.0_dp, npar]
        last = 9/(abs(npar)*s%speed)*sqrt(2.0_dp)
        h = last/panels
        chi = 0
        do p = 1, panels
            do q = 1, nodes
                t = h*(p - 0.5_dp + x(q)/2); w = h*g(q)/2
                u = s%y*t
                ! v' = back v at the time -t, x - x' = path v
                back = reshape([cos(u), sin(u), 0.0_dp, -sin(u), cos(u), 0.0_dp, 0.0_dp, 0.0_dp, &
                    1.0_dp], [3, 3])
                path = reshape([sin(u)/s%y, (1 - cos(u))/s%y, 0.0_dp, -(1 - cos(u))/s%y, sin(u)/s%y, &
                    0.0_dp, 0.0_dp, 0.0_dp, t], [3, 3])
                a = matmul(k, path)
                mean = -im*cov*a
                f = exp((im - nu)*t - sum(a**2*cov)/2)*w
                do j = 1, 3
                    do i = 1, 3
                        sum3 = 0
                        ! F_j.d v' = d_j v'_j (1 - k.v') + v'_j (k.d v')
                        do l = 1, 3
                            sum3 = sum3 + d(j)*back(j, l)*second(i, l)
                            do m = 1, 3
                                do n1 = 1, 3
                                    n2 = m
                                    sum3 = sum3 + back(j, l)*k(n1)*back(n1, n2)*(d(n1) - d(j)) &
                                        *third(i, l, n2)
                                end do
                            end do
                        end do
                        chi(i, j) = chi(i, j) + im*s%x*f*sum3
                    end do
                end do
            end do
        end do
    contains
        complex(dp) function second(i, l)
            integer, intent(in) :: i, l
            second = mean(i)*mean(l)
            if (i == l) second = second + cov(i)
        end function second
        complex(dp) function third(i, l, m)
            integer, intent(in) :: i, l, m
            third = mean(i)*mean(l)*mean(m)
            if (i == l) third = third + cov(i)*mean(m)
            if (i == m) third = third + cov(i)*mean(l)
            if (l == m) third = third + cov(l)*mean(i)
        end function third
    end function orbits

    subroutine budden()
        !! Fast wave across the field through the hybrid resonance of two cold ions. The field of the
        !! electrons and of the majority is uniform, so that N^2 = R L/S has the form 1 + a/(x - b).
        !! From the side of the cutoff the exact solution for weak collisions transmits
        !! T = exp(-pi eta). The collisions of the minority are resolved by the mesh and equal in an
        !! integration of the scalar equation of this wave, which gives T and the lost power.
        real(dp), parameter :: shares(3) = [0.01_dp, 0.02_dp, 0.04_dp]
        real(dp) :: eta, direct(2), t, lost, empty(2), full(2), defect, slow(2)
        integer :: k
        do k = 1, 3
            call line(0.0_dp, empty, defect, slow(1))
            call line(shares(k), full, defect, slow(2))
            ! The fixed current of a sheet radiates a power proportional to 1/N at its place
            empty = empty*slow(1)/slow(2)
            t = full(1)/empty(1); lost = full(2)/empty(1)
            call scalar(shares(k), direct)
            eta = tunnel(shares(k))
            print '(a, f5.2, 5(a, f8.5), a, es8.1)', 'minority', shares(k), ': T', t, ' scalar', &
                direct(1), ' exact', exp(-eta), ', lost', lost, ' scalar', direct(2), ', defect', defect
            call require(abs(defect) < 1.0e-9_dp, 'energy')
            call require(abs(t - direct(1)) < 0.02_dp*direct(1), 'transmission of the scalar wave')
            call require(abs(lost - direct(2)) < 0.02_dp*direct(2), 'loss of the scalar wave')
            call require(abs(t - exp(-eta)) < 0.02_dp*eta*t, 'exact transmission')
        end do
    end subroutine budden

    pure real(dp) function field_at(x)
        !! Hydrogen resonates at x = 0
        real(dp), intent(in) :: x
        field_at = omega*IC_U/IC_E*(1 - x/3)
    end function field_at

    pure type(ic_state_t) function state_at(s, x, share) result(o)
        integer, intent(in) :: s
        real(dp), intent(in) :: x, share
        real(dp), parameter :: density = 5.0e19_dp
        o = ic_state(cold(s), omega, field_at(merge(x, 0.0_dp, s == 3)), &
            density*merge(1.0_dp, merge(share, 1 - share, s == 3), s == 1), 0.0_dp, 1.0_dp)
        o%ratio = 1
    end function state_at

    pure real(dp) function damping(x)
        real(dp), intent(in) :: x
        damping = 8000*max(0.0_dp, (abs(x) - 0.4_dp)/0.4_dp)**3
    end function damping

    pure complex(dp) function index2(x, share, lossy) result(n2)
        !! R L/S
        real(dp), intent(in) :: x, share
        logical, intent(in) :: lossy
        complex(dp) :: e(3, 3)
        integer :: s
        e = 0
        do s = 1, 3
            e = e + ic_cold(state_at(s, x, share), merge(cold(s)%collisions, 0.0_dp, lossy))
        end do
        n2 = ((1 + e(1, 1))**2 + e(1, 2)**2)/(1 + e(1, 1))
    end function index2

    real(dp) function tunnel(share)
        !! 2 int |k| dx between cutoff and resonance, pi eta of the exact solution
        real(dp), intent(in) :: share
        integer, parameter :: parts = 2000000
        integer :: k
        real(dp) :: n2
        tunnel = 0
        !$omp parallel do default(none) shared(share) private(k, n2) reduction(+:tunnel)
        do k = 1, parts
            n2 = real(index2(-0.2_dp + 0.2_dp*(k - 0.5_dp)/parts, share, .false.))
            if (n2 < 0) tunnel = tunnel + 2*sqrt(-n2)*omega/IC_C*0.2_dp/parts
        end do
        !$omp end parallel do
    end function tunnel

    subroutine scalar(share, result)
        !! E'' + k0^2 N^2 E = 0 from an outgoing wave, classical Runge-Kutta method
        real(dp), intent(in) :: share
        real(dp), intent(out) :: result(2)
        integer, parameter :: steps = 40000
        real(dp), parameter :: half = 0.25_dp, h = 2*half/steps, k0 = omega/IC_C
        complex(dp) :: y(2), k(2, 4), wave, in, back
        real(dp) :: x, lost
        integer :: i
        x = -half; wave = k0*sqrt(index2(x, share, .true.))
        y = [(1.0_dp, 0.0_dp), (0.0_dp, -1.0_dp)*wave]
        ! Flux -Im(E* E') along -x
        lost = -aimag(conjg(y(1))*y(2))
        do i = 1, steps
            k(:, 1) = slope(x, y)
            k(:, 2) = slope(x + h/2, y + h/2*k(:, 1))
            k(:, 3) = slope(x + h/2, y + h/2*k(:, 2))
            k(:, 4) = slope(x + h, y + h*k(:, 3))
            y = y + h/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4)); x = x + h
        end do
        wave = k0*sqrt(index2(x, share, .true.))
        in = (y(1) - y(2)/((0, 1)*wave))/2; back = (y(1) + y(2)/((0, 1)*wave))/2
        result(1) = lost/(real(wave)*abs(in)**2)
        result(2) = 1 - result(1) - abs(back/in)**2
    contains
        pure function slope(x, y) result(d)
            real(dp), intent(in) :: x
            complex(dp), intent(in) :: y(2)
            complex(dp) :: d(2)
            d = [y(2), -k0**2*index2(x, share, .true.)*y(1)]
        end function slope
    end subroutine scalar

    subroutine line(share, power, defect, slow)
        !! power(1): arriving at the absorber behind the layer, power(2): lost in the plasma, both
        !! for a fixed current of the antenna. slow: index at the antenna
        real(dp), intent(in) :: share
        real(dp), intent(out) :: power(2), defect, slow
        type(ic_plane_t) :: p
        type(ic_wave_t) :: wave
        integer, parameter :: n = 512, m = 2*n, inner = 160 !! up to 0.25 m
        real(dp), parameter :: length = 1.6_dp, h = length/m, centre = 1.0e4_dp, antenna = 0.3_dp
        real(dp) :: x, work
        integer :: i, s
        call ic_plane([centre - length/2, 0.0_dp], [length, 1.0_dp], [n, 1], cold, omega, 0.0_dp, p)
        p%region = IC_PLASMA
        do i = 1, m
            x = h*(i - 0.5_dp) - length/2
            p%b(:, i, 1) = [0.0_dp, 1.0_dp, 0.0_dp]
            p%state(:, i, 1) = [(state_at(s, x, share), s=1, 3)]
            p%loss(i, 1) = damping(x)
            p%current(3, i, 1) = exp(-((x - antenna)/0.01_dp)**2)
        end do
        call ic_solve(p, wave)
        call require(wave%status == 0, 'solution')
        defect = wave%defect
        ! For 1 W the current is 1/work of that given
        work = real(sum(conjg(wave%field(3, :, 1))*p%current(3, :, 1)))*h
        power = [sum(wave%power(4, :n, 1)), sum(wave%power(:3, n - inner:n + inner, 1))]*work**2
        slow = sqrt(real(index2(antenna, share, .false.)))
    end subroutine line

    subroutine oblique()
        !! A wave oblique to R, phi and Z in a uniform plasma with an oblique field: the equations
        !! in the plane return the field that the susceptibility from the orbits gives
        type(ic_species_t), parameter :: ion(1) = [ic_species_t(1.0_dp, 2*IC_U, 14)]
        integer, parameter :: m(2) = [3, -2], modes(2) = [16, 16]
        real(dp), parameter :: b(3) = [0.8_dp, -2.0_dp, 1.1_dp], far = 1.0e7_dp, k0 = omega/IC_C
        type(ic_plane_t) :: p
        type(ic_wave_t) :: wave
        type(ic_state_t) :: s
        complex(dp) :: d(3, 3), got(3), phase, current(3)
        real(dp) :: n(3), q(3, 3), side(2), at(2), error
        integer :: i, j, k, l
        side = [0.20_dp, 0.15_dp]
        call ic_plane([far, 0.0_dp], side, modes, ion, omega, 6.0_dp*k0*far, p)
        s = ic_state(ion(1), omega, norm2(b), 3.0e19_dp, 2.0e4_dp, 6.0e4_dp)
        p%region = IC_PLASMA; p%state(1, :, :) = s
        n = [2*pi*m(1)/(side(1)*k0), 6.0_dp, 2*pi*m(2)/(side(2)*k0)]
        do j = 1, 2*modes(2)
            do i = 1, 2*modes(1)
                p%b(:, i, j) = b
                at = side*([i, j] - 0.5_dp)/(2*modes)
                p%current(:, i, j) = [(1.0_dp, 0.0_dp), (0.3_dp, 0.4_dp), (-0.2_dp, 0.5_dp)] &
                    *exp((0, 1)*k0*(n(1)*at(1) + n(3)*at(2)))
            end do
        end do
        call ic_solve(p, wave)
        call require(wave%status == 0, 'solution')
        q = ic_frame(b/norm2(b), n)
        d = -matmul(q, matmul(orbits(s, dot_product(n, q(:, 3)), dot_product(n, q(:, 1)), 0.0_dp), &
            transpose(q)))
        do k = 1, 3
            d(k, k) = d(k, k) + sum(n**2) - 1
            do l = 1, 3
                d(k, l) = d(k, l) - n(k)*n(l)
            end do
        end do
        ! N x (N x E) + eps E = -i J, up to the scale to 1 W
        error = 0
        do j = 1, 2*modes(2), 7
            do i = 1, 2*modes(1), 7
                got = matmul(d, wave%field(:, i, j)); current = (0, 1)*p%current(:, i, j)
                phase = dot_product(current, got)/sum(abs(current)**2)
                error = max(error, maxval(abs(got - phase*current))/maxval(abs(got)), &
                    abs(aimag(phase))/abs(phase))
                call require(real(phase) > 0, 'sign of the current')
            end do
        end do
        print '(a, 2es10.2)', 'deviation, defect of the power', error, wave%defect
        call require(error < 1.0e-6_dp, 'field')
        call require(abs(wave%defect) < 1.0e-9_dp, 'energy')
    end subroutine oblique

    subroutine axes()
        !! Lossy vacuum knows no direction of the static field: components along a field that turns
        !! give the same wave as components along R, phi and Z
        integer, parameter :: modes(2) = [32, 32], m(2) = 2*modes
        real(dp), parameter :: corner(2) = [2.0_dp, -0.8_dp], side(2) = [2.0_dp, 1.6_dp]
        type(ic_plane_t) :: p
        type(ic_wave_t) :: fixed, turning
        real(dp) :: at(2), bump, error
        complex(dp) :: e(3), de(3, 2), up(3), down(3), none(3, 2)
        real(dp), parameter :: h = 1.0e-4_dp
        integer :: i, j
        call ic_plane(corner, side, modes, cold, 6*omega, 30.0_dp, p)
        ! The wave is gone at the ends of the box, where R jumps back
        p%loss = 20.0_dp
        do j = 1, m(2)
            do i = 1, m(1)
                at = side*(([i, j] - 0.5_dp)/m - 0.5_dp)
                p%current(:, i, j) = [(1.0_dp, 0.0_dp), (0.0_dp, 0.7_dp), (0.4_dp, 0.3_dp)] &
                    *exp(-sum((at - [0.1_dp, -0.1_dp])**2)/0.15_dp**2)
            end do
        end do
        call ic_solve(p, fixed)
        do j = 1, m(2)
            do i = 1, m(1)
                at = side*(([i, j] - 0.5_dp)/m - 0.5_dp)
                bump = exp(-sum(at**2)/0.32_dp**2)
                p%b(:, i, j) = [0.5_dp*bump, 1.0_dp, 0.8_dp*bump*(1 + at(1))]
            end do
        end do
        call ic_solve(p, turning)
        call require(fixed%status == 0 .and. turning%status == 0, 'solution')
        error = sqrt(sum(abs(turning%field - fixed%field)**2)/sum(abs(fixed%field)**2))
        print '(a, 3es10.2)', 'deviation, defects of the power', error, fixed%defect, turning%defect
        ! Differences of sixth order of the axes: h^6 f^(7)/140 is some 1e-5
        call require(error < 2.0e-5_dp, 'field')
        call require(max(abs(fixed%defect), abs(turning%defect)) < 1.0e-9_dp, 'energy')
        ! Field and slope between the points from the amplitudes
        at = corner + side*([30, 35] - 0.5_dp)/m
        call ic_field(p, turning, at, e, de)
        e = matmul(ic_axes(p%b(:, 30, 35)), e) - turning%field(:, 30, 35)
        call require(norm2(abs(e)) < 1.0e-12_dp*norm2(abs(turning%field(:, 30, 35))), 'amplitudes')
        do i = 1, 2
            call ic_field(p, turning, at + h*merge(1, 0, [1, 2] == i), up, none)
            call ic_field(p, turning, at - h*merge(1, 0, [1, 2] == i), down, none)
            call require(maxval(abs((up - down)/(2*h) - de(:, i))) < 1.0e-5_dp*maxval(abs(de)), 'slope')
        end do
    end subroutine axes

    subroutine torus()
        !! A given field in lossy vacuum close to the axis of the torus. Its current follows from
        !! curl curl E = grad div E - Laplacian E in Cartesian coordinates, and the equations in the
        !! plane return the field, so that every term with 1/R is checked
        integer, parameter :: modes(2) = [32, 32], m(2) = 2*modes, n = 5
        real(dp), parameter :: corner(2) = [0.4_dp, -0.8_dp], side(2) = [1.6_dp, 1.6_dp], &
            k0 = omega/IC_C, lossy = 0.5_dp, h = 2.0e-3_dp
        ! Derivatives of fourth order: first and second one
        real(dp), parameter :: first(-2:2) = [1, -8, 0, 8, -1]/(12*h), &
            second(-2:2) = [-1, 16, -30, 16, -1]/(12*h**2)
        type(ic_plane_t) :: p
        type(ic_wave_t) :: wave
        complex(dp) :: given(3, m(1), m(2)), d2(3, 3, 3), e(3), ratio
        real(dp) :: x(3), step(3), error
        integer :: i, j, k, l, a, b
        call ic_plane(corner, side, modes, cold, omega, real(n, dp), p)
        p%loss = lossy
        do j = 1, m(2)
            do i = 1, m(1)
                ! At phi = 0, where the Cartesian axes are R, phi and Z
                x = [corner(1) + side(1)*(i - 0.5_dp)/m(1), 0.0_dp, &
                    corner(2) + side(2)*(j - 0.5_dp)/m(2)]
                given(:, i, j) = field_of(x)
                d2 = 0 ! d2(:, a, b): derivative along a and b
                do a = 1, 3
                    do b = 1, 3
                        do k = -2, 2
                            step = 0; step(a) = k*h
                            if (a == b) then
                                d2(:, a, a) = d2(:, a, a) + second(k)*field_of(x + step)
                                cycle
                            end if
                            do l = -2, 2
                                step = 0; step(a) = k*h; step(b) = l*h
                                d2(:, a, b) = d2(:, a, b) + first(k)*first(l)*field_of(x + step)
                            end do
                        end do
                    end do
                end do
                do a = 1, 3
                    e(a) = sum([(d2(b, a, b) - d2(a, b, b), b=1, 3)])
                end do
                p%current(:, i, j) = (0, -1)*(e/k0**2 - cmplx(1.0_dp, lossy, dp)*given(:, i, j))
            end do
        end do
        call ic_solve(p, wave)
        call require(wave%status == 0, 'solution')
        ratio = sum(conjg(given)*wave%field)/sum(abs(given)**2)
        error = sqrt(sum(abs(wave%field/ratio - given)**2)/sum(abs(given)**2))
        print '(a, 3es10.2)', 'deviation, phase, defect of the power', error, aimag(ratio)/real(ratio), &
            wave%defect
        ! Differences: h^4 f^(6)/90 over f^(2) is 1e-6 for a width of 0.15 m
        call require(error < 1.0e-5_dp .and. real(ratio) > 0 .and. &
            abs(aimag(ratio)) < 1.0e-5_dp*real(ratio), 'field')
        call require(abs(wave%defect) < 1.0e-9_dp, 'energy')
    contains
        function field_of(x) result(e)
            !! Cartesian components at the place x of a field along R, phi, Z times exp(i n phi)
            real(dp), intent(in) :: x(3)
            complex(dp) :: e(3), c(3)
            real(dp) :: r, phi
            r = norm2(x(:2)); phi = atan2(x(2), x(1))
            c = [cmplx(1.0_dp, 0.2_dp, dp), (0.3_dp, -0.9_dp)*(1 + x(3)), (0.0_dp, 0.7_dp)*r] &
                *exp(-((r - 1.1_dp)**2 + (x(3) - 0.05_dp)**2)/0.15_dp**2 + (0, 1)*n*phi)
            e = [c(1)*cos(phi) - c(2)*sin(phi), c(1)*sin(phi) + c(2)*cos(phi), c(3)]
        end function field_of
    end subroutine torus

    subroutine section()
        !! Surfaces of Solov'ev: points, divergence, safety factor at the axis, volumes against
        !! samples of the plane, and the sum of a constant power over the shells
        type(ic_solovev_t), parameter :: g = ic_solovev_t(1.7_dp, 0.5_dp, 1.4_dp, 2.0_dp, 2.1_dp)
        real(dp), parameter :: h = 1.0e-4_dp
        type(ic_contour_t) :: c
        type(ic_plane_t) :: p
        type(ic_species_t), parameter :: one(1) = [ic_species_t(1.0_dp, IC_U)]
        real(dp) :: label, b(3), up(3), down(3), at(2), volume(2), part(1, 2), exact(2), x, step(2)
        real(dp), allocatable :: unit(:, :, :)
        integer :: i, k
        call g%contour(0.7_dp, 64, c)
        do i = 1, 64
            at = c%at(:, i)
            call g%place(at, label, b)
            call require(abs(label - 0.7_dp) < 1.0e-12_dp, 'label of the contour')
            ! Along the field to both sides in the plane
            step = h*b([1, 3])/norm2(b)
            call g%place(at + step, label, up); call g%place(at - step, label, down)
            call require(abs((norm2(up) - norm2(down))/(2*h) - c%slope(i)) < 1.0e-6_dp, &
                'slope of the field')
            ! Divergence of the field
            call g%place(at + [h, 0.0_dp], label, up); call g%place(at - [h, 0.0_dp], label, down)
            x = ((at(1) + h)*up(1) - (at(1) - h)*down(1))/(2*h*at(1))
            call g%place(at + [0.0_dp, h], label, up); call g%place(at - [0.0_dp, h], label, down)
            call require(abs(x + (up(3) - down(3))/(2*h)) < 1.0e-6_dp, 'divergence')
        end do
        ! q = int B_phi/(R B_p) dl/2 pi along a small surface, q(rho) - q(0) is of second order
        call g%contour(1.0e-3_dp, 64, c)
        x = 0
        do i = 1, 64
            k = mod(i, 64) + 1; b = (c%b(:, i) + c%b(:, k))/2; at = (c%at(:, i) + c%at(:, k))/2
            x = x + b(2)/(at(1)*norm2([b(1), b(3)]))*norm2(c%at(:, k) - c%at(:, i))/(2*pi)
        end do
        print '(a, f10.5)', 'safety factor at the axis', x
        ! Chords between 64 points change lengths and fields by pi^2/6/64^2 each
        call require(abs(x/g%safety - 1) < 3.0e-3_dp, 'safety factor')
        exact = 0
        do k = 1, 2000
            x = (k - 0.5_dp)/2000
            call g%contour(x, 64, c)
            i = merge(1, 2, x < 0.5_dp)
            exact(i) = exact(i) + sum(c%weight)/2000
        end do
        call ic_plane([0.9_dp, -0.9_dp], [1.5_dp, 1.8_dp], [64, 64], one, omega, 0.0_dp, p)
        allocate (unit(1, 128, 128), source=2.0_dp)
        call ic_shares(g, p, [0.0_dp, 0.5_dp, 1.0_dp], unit, volume, part)
        print '(a, 4f10.5)', 'volumes', volume, exact
        call require(all(abs(volume - exact) < 2.0e-4_dp*exact), 'volumes')
        call require(all(abs(part(1, :) - 2*volume) < 1.0e-12_dp), 'sum over the shells')
    end subroutine section

    subroutine passes()
        !! One pass through a hot resonance: the equation of second order against the full wave,
        !! from both sides. A minority at its gyrofrequency and, last, at the second harmonic. The
        !! bounds are the errors of the reduced model, from terms it leaves out
        real(dp), parameter :: shares(4) = [0.01_dp, 0.03_dp, 0.06_dp, 0.10_dp]
        type(ic_pass_t) :: pass
        real(dp) :: full(4), fast(5), all
        integer :: k, side, harmonic
        do k = 1, 4
            harmonic = merge(1, 2, k < 4)
            do side = 1, 2
                call hot(shares(k), harmonic, side, full, pass)
                fast(:4) = sum(pass%density(:, :, side), 2)*0.8_dp/size(pass%density, 2)
                fast(5) = pass%transmitted(side)
                all = sum(full(:3))
                print '(a, f5.2, 2i3, 2(a, 5f8.4), a, 2f8.4, es9.1)', 'minority, harmonic, side', &
                    shares(k), harmonic, side, ' full e D H all T', full(:3), all, full(4), &
                    ' reduced e D H converted T', fast, ' all, reflected, defect', sum(fast(:4)), &
                    pass%reflected(side), pass%defect
                call require(abs(pass%defect) < 2.0e-3_dp, 'balance of the reduced model')
                call require(abs(fast(5) - full(4)) < 0.025_dp, 'transmission')
                ! At the second harmonic the reduced model has no conversion, which takes up to a tenth
                call require(abs(fast(3) - full(3)) < merge(0.05_dp, 0.10_dp, k < 4) .or. side == 1 &
                    .and. k == 1, 'hydrogen')
                ! From large R the converted wave runs into the layer and is absorbed there. From small R
                ! it leaves the box. Electrons absorb on the whole line, which is longer in the full wave
                if (side == 1) call require(abs(sum(fast(2:4)) - sum(full(2:3))) < 0.05_dp, &
                    'absorbed by ions and converted')
            end do
            call bounces(pass)
        end do
    end subroutine passes

    subroutine bounces(pass)
        !! The sum over all passes against the wave followed from wall to wall
        type(ic_pass_t), intent(in) :: pass
        real(dp), parameter :: wall = 0.03_dp
        real(dp) :: share(size(pass%share, 1)), walls, flow(2), wave(2), back(2), followed(size(share)), lost
        integer :: i
        call ic_all_passes(pass, wall, share, walls, flow)
        wave = [1, 0]; followed = 0; lost = 0
        do i = 1, 2000
            followed = followed + matmul(pass%share, wave)
            back = pass%reflected*wave + pass%transmitted([2, 1])*wave([2, 1])
            lost = lost + wall*sum(back); wave = (1 - wall)*back
        end do
        print '(a, 5f9.5)', 'all passes: e D H converted, walls', share, walls
        call require(all(abs(share - followed) < 1.0e-10_dp) .and. abs(walls - lost) < 1.0e-10_dp, &
            'sum over the passes')
    end subroutine bounces

    subroutine hot(share, harmonic, side, full, pass)
        !! Powers to electrons, deuterium, hydrogen and to the wave behind the layer
        real(dp), intent(in) :: share
        integer, intent(in) :: harmonic, side
        real(dp), intent(out) :: full(4)
        type(ic_pass_t), intent(out) :: pass
        integer, parameter :: n = 512, m = 2*n, fine = 4000
        real(dp), parameter :: length = 1.6_dp, h = length/m, centre = 1.0e4_dp
        type(ic_species_t) :: ions(3)
        type(ic_plane_t) :: p
        type(ic_wave_t) :: wave
        type(ic_state_t) :: state(3, fine)
        type(ic_pass_t) :: other(2)
        real(dp) :: x, work, omega2, npar, in, major(fine), index(2)
        integer :: i, kind, sign
        omega2 = omega*harmonic; npar = 6.0_dp/harmonic; sign = merge(1, -1, side == 1)
        ions = [ic_species_t(-1.0_dp, IC_ME, 2), ic_species_t(1.0_dp, 2*IC_U, 5), &
            ic_species_t(1.0_dp, IC_U, 4)]
        do kind = 1, 2
            call ic_plane([centre - length/2, 0.0_dp], [length, 1.0_dp], [n, 1], ions, omega2, &
                npar*omega2/IC_C*centre, p)
            p%region = IC_PLASMA
            do i = 1, m
                x = h*(i - 0.5_dp) - length/2
                p%b(:, i, 1) = [0.0_dp, field_at(x), 0.0_dp]
                ! Without a layer the same wave arrives: nothing absorbs where electrons are cold
                p%state(:, i, 1) = states(x, merge(share, 0.0_dp, kind == 1), &
                    merge(1.0_dp, 1.0e-3_dp, kind == 1))
                p%loss(i, 1) = damping(x)*0.5_dp
                p%current(3, i, 1) = exp(-((x - sign*0.45_dp)/0.01_dp)**2)
            end do
            call ic_solve(p, wave)
            call require(wave%status == 0, 'solution')
            work = real(sum(conjg(wave%field(3, :, 1))*p%current(3, :, 1)))*h
            if (kind == 1) then
                ! Everywhere: in between, a hot wave carries power in the motion of the ions
                full(:3) = sum(wave%power(:3, :, 1), 2)*work**2
                full(4) = sum(wave%power(4, merge(1, n + 1, side == 1):merge(n, m, side == 1), 1))*work**2
            else
                in = sum(wave%power(:, merge(1, n + 1, side == 1):merge(n, m, side == 1), 1))*work**2
            end if
            do i = 1, fine
                x = (i - 0.5_dp)*0.8_dp/fine - 0.4_dp
                major(i) = centre + x
                state(:, i) = states(x, merge(share, 0.0_dp, kind == 1), merge(1.0_dp, 1.0e-3_dp, kind == 1))
            end do
            call ic_pass(ions, omega2, major, [(npar, i=1, fine)], state, 0.0_dp, other(kind))
            index(kind) = sqrt(real(other(kind)%index2(merge(fine, 1, side == 1))))
        end do
        pass = other(1)
        ! The fixed current of a sheet radiates a power proportional to 1/N at its place
        full = full/in*index(1)/index(2)
    contains
        function states(x, share, heat) result(s)
            real(dp), intent(in) :: x, share, heat
            type(ic_state_t) :: s(3)
            real(dp), parameter :: density = 5.0e19_dp, t = 3.0e3_dp
            s = [ic_state(ions(1), omega2, field_at(x), density, t*heat, t*heat), &
                ic_state(ions(2), omega2, field_at(x), density*(1 - share), t*heat, t*heat), &
                ic_state(ions(3), omega2, field_at(x), density*share, t, t)]
        end function states
    end subroutine hot
end module ic_waves_cases

program test_ic_waves
    use ic_waves_cases
    implicit none
    character(32) :: name
    call get_command_argument(1, name)
    select case (name)
    case ('tensor')
        call tensor()
    case ('budden')
        call budden()
    case ('oblique')
        call oblique()
    case ('axes')
        call axes()
    case ('torus')
        call torus()
    case ('section')
        call section()
    case ('passes')
        call passes()
    case default
        error stop 'unknown case'
    end select
    print '(2a)', 'PASS ', trim(name)
end program test_ic_waves
