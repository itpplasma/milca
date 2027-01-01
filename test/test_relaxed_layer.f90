program test_relaxed_layer
    ! Response of a cylinder to a force on its edge with the field frozen in and with a thin
    ! relaxed shell at the resonance (docs/resonance-range.md, shells), mu0 = a = 1.
    !   bessel   force-free field, open and shielded flux from Bessel functions
    !   chart    the same in a helically twisted angle, 25 coupled harmonics
    !   current  J.B/B^2 with a gradient at the resonance, against the equation of Newcomb
    !   pressure the same with a pressure gradient
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_equilibrium_t
    use milca_ideal_families, only: family_response
    use milca_relaxed_layer, only: relaxed_mesh, resonance_t
    use ideal_flux_charts, only: cylinder_t, twisted_t
    use fortnum_roots, only: root_brent
    use fortnum_status, only: fortnum_status_t
    implicit none
    ! Internal procedures are passed as arguments and need no trampoline with static host variables
    save
    real(dp), parameter :: alpha = 3.0_dp, kz = 2.0_dp
    character(16) :: mode
    !> Cylinder and harmonic of Newcomb's equation
    type(cylinder_t) :: cyl
    integer :: m = 1, n = 1, k
    !> The resonant harmonic
    integer :: m_res = 1, n_res = 1
    !> Directions in which the energy with the open resonance is negative
    integer :: below
    real(dp) :: r0
    call get_command_argument(1, mode)
    select case (mode)
    case ('bessel')
        call bessel()
    case ('chart')
        call chart()
    case ('current')
        m = 2; n = -1; m_res = m; n_res = n; r0 = 1.4_dp
        call profiles(3, 0.0_dp, 0.5_dp, 0.9_dp)
    case ('pressure')
        m = 2; n = -1; m_res = m; n_res = n; r0 = 2.0_dp
        do k = 1, 3
            call profiles(7, 0.02_dp*k, 0.1_dp, 0.95_dp)
        end do
    case default
        error stop 'usage: test_relaxed_layer bessel|chart|current|pressure'
    end select
    print '(a)', 'PASS relaxed layer ('//trim(mode)//')'
contains
    !> The edge energies differ by (2 pi)^2 F^2/(R0 (m^2 + k^2)) (psi'/psi) |D|^2 at the edge,
    !> psi = r b_r: the energy flux A x B1 through the edge, where only the field along the
    !> wave vector knows the solution inside.
    subroutine bessel()
        real(dp) :: rs, inner(0:1), outer(0:1), y(0:1), s(0:1), want, got, width
        real(dp) :: stiff(3), x(3)
        integer :: j
        type(fortnum_status_t) :: stat
        call root_brent(field, 0.5_dp, 0.99_dp, rs, stat, xtol=1e-14_dp)
        if (stat%code /= 0) error stop 'resonance'
        cyl = cylinder_t(a=1.0_dp, r0=1/kz, profile=4, alpha=alpha)
        s = branch(rs, .true.); y = branch(rs, .false.)
        inner = branch(1.0_dp, .true.); outer = branch(1.0_dp, .false.)
        outer = inner*y(0) - outer*s(0)
        want = (2*acos(-1.0_dp))**2*kz*field(1.0_dp)**2/(1 + kz**2) &
            *(inner(1)/inner(0) - outer(1)/outer(0))
        width = 0.08_dp
        do j = 1, 3
            x = response(cyl, rs, width, [1], [1], 1, 4, 1)
            stiff = 1/x
            got = stiff(2) - stiff(1)
            print '(a,es9.2,2es16.7,2es10.2)', &
                'width, open minus shielded, exact, error, of the shielded', width, got, want, got/want - 1, &
                (stiff(3) - stiff(1))/want
            ! At most 8e-6 and 6e-6 with cells that grow by 1.25
            if (abs(got/want - 1) > 2e-5_dp) error stop 'force-free cylinder'
            if (abs(stiff(3) - stiff(1)) > 2e-5_dp*abs(want)) error stop 'shielded cylinder'
            if (below /= 0) error stop 'force-free cylinder is stable'
            width = width/2
        end do
    end subroutine bessel

    !> The same with the angle theta and the geometric angle theta + k rho^2 sin(theta - 2 zeta), a
    !> chart with two field periods that couples the harmonics.
    subroutine chart()
        type(twisted_t) :: tw
        type(fortnum_status_t) :: stat
        integer, allocatable :: mm(:), nn(:)
        real(dp) :: rs, want(3), got(3), error(3, 2)
        integer :: w, j
        call root_brent(field, 0.5_dp, 0.99_dp, rs, stat, xtol=1e-14_dp)
        if (stat%code /= 0) error stop 'resonance'
        cyl = cylinder_t(a=1.0_dp, r0=1/kz, profile=4, alpha=alpha)
        tw%a = 1; tw%r0 = 1/kz; tw%profile = 4; tw%alpha = alpha; tw%k = 0.2_dp; tw%nper = 2
        want = 1/response(cyl, rs, 0.02_dp, [1], [1], 1, 4, 1) - 400
        do w = 1, 2
            mm = [((j, j=1 - 2*w, 1 + 2*w), k=-w, w)]
            nn = [((1 + 2*k, j=1 - 2*w, 1 + 2*w), k=-w, w)]
            got = 1/response(tw, rs, 0.02_dp, mm, nn, 2, 24, 16, untwist(mm, nn)) - 400
            error(:, w) = got/want - 1
            print '(a,i2,6es13.5,3es10.2)', &
                'window, energy shielded, open, frozen, exact, errors', w, &
                got, want, error(:, w)
        end do
        ! 0.04, 0.32 and 0.12 with one sideband, 7e-5, 7e-4 and 3e-3 with two
        if (any(abs(error(:, 2)) > min(5e-3_dp, abs(error(:, 1))/20))) error stop 'twisted chart'
    end subroutine chart

    !> Harmonics of D in the geometric angle, of which the first is (1, 1), from those in theta:
    !> averages of exp(i (m theta + n zeta) - i (m1 phi + n1 zeta)) with phi = theta +
    !> 0.2 sin(theta - 2 zeta)
    function untwist(m, n) result(t)
        integer, intent(in) :: m(:), n(:)
        complex(dp) :: t(77, size(m))
        real(dp), parameter :: twopi = 2*acos(-1.0_dp)
        real(dp) :: theta, zeta
        integer :: i, j, row, m1, n1
        t = 0
        do j = 0, 31
            do i = 0, 31
                theta = twopi*i/32; zeta = twopi*j/64
                do row = 1, size(t, 1)
                    m1 = 1 + modulo(row + 4, 11) - 5; n1 = 1 + 2*(modulo((row - 1)/11 + 3, 7) - 3)
                    t(row, :) = t(row, :) + exp(cmplx(0, (m - m1)*theta + (n - n1)*zeta &
                        - m1*0.2_dp*sin(theta - 2*zeta), dp))/1024
                end do
            end do
        end do
    end function untwist

    !> Cylinder with a gradient of J.B/B^2 and pressure at the resonance against the equation of
    !> Newcomb, (f xi')' = g xi. Shielded: only the smaller of the powers
    !> |r - rs|^(-1/2 -+ s) outside. Open: psi = (k r Bz + m Btheta) xi and psi' continuous at the resonance, the pressure
    !> constant in the shell with half of its difference at each face.
    subroutine profiles(profile, slope, lo, hi)
        integer, intent(in) :: profile
        real(dp), intent(in) :: slope, lo, hi
        type(fortnum_status_t) :: stat
        real(dp), parameter :: near = 1e-7_dp
        real(dp) :: rs, z(2), h(2), power, open, shielded, want, width, stiff(3), error(4), shift(4)
        integer :: j
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=profile, slope=slope)
        call root_brent(phase, lo, hi, rs, stat, xtol=1e-14_dp)
        if (stat%code /= 0) error stop 'resonance'
        h = newcomb(rs + near, .true.)
        power = sqrt(0.25_dp + h(2)*near**2/h(1))
        z = [1.0_dp, h(1)*(power - 0.5_dp)/near]
        call integrate(rs, rs + near, 1.0_dp, .true., z)
        shielded = z(2)/z(1)
        width = 0.08_dp
        do j = 1, size(error)
            h = newcomb(1e-3_dp, .true.)
            z = [1e-3_dp, h(1)]*1e-3_dp**(abs(m) - 2)
            z(2) = z(2)*(abs(m) - 1)
            call integrate(rs, 1e-3_dp, rs - width/2, .true., z)
            h = newcomb(rs - width/2, .true.) - newcomb(rs - width/2, .false.)
            z(2) = z(2) + h(2)*width/2*z(1)
            call integrate(rs, rs - width/2, rs - 1e-5_dp, .false., z)
            call cross(rs - 1e-5_dp, rs + 1e-5_dp, z)
            call integrate(rs, rs + 1e-5_dp, rs + width/2, .false., z)
            h = newcomb(rs + width/2, .true.) - newcomb(rs + width/2, .false.)
            z(2) = z(2) + h(2)*width/2*z(1)
            call integrate(rs, rs + width/2, 1.0_dp, .true., z)
            open = z(2)/z(1)
            want = (2*acos(-1.0_dp))**2/r0*(open - shielded)
            stiff = 1/response(cyl, rs, width, [m], [n], 1, 4, 1)
            error(j) = (stiff(2) - stiff(1))/want - 1
            shift(j) = (stiff(3) - stiff(1))/want
            print '(a,es9.2,2es16.7,2es10.2)', &
                'width, open minus shielded, Newcomb, error, of the shielded', width, &
                stiff(2) - stiff(1), want, error(j), shift(j)
            width = width/2
        end do
        ! The shell has one value of J.B/B^2 and of the pressure: an error of first order in the
        ! width for the open resonance, ratios 0.35 to 0.56, and of second order for the shielded
        ! one, ratios 0.24 to 0.34, for which the limit of a frozen field is the exact one
        if (any(abs(error(2:)) > 0.58_dp*abs(error(:3))) .or. abs(error(4)) > 2e-2_dp) &
            error stop 'equation of Newcomb'
        if (any(abs(shift(2:)) > 0.36_dp*abs(shift(:3))) .or. abs(shift(4)) > 3e-3_dp) &
            error stop 'shielded resonance'
        ! Tearing stable and unstable
        if (below /= merge(0, 1, profile == 3)) error stop 'stability'
    end subroutine profiles

    pure real(dp) function phase(r)
        real(dp), intent(in) :: r
        real(dp) :: b(3)
        b = fields(r)
        phase = m*b(1)/r + n*b(2)/r0
    end function phase

    pure function fields(r) result(b)
        !> Btheta, Bz and p' of the profiles 3 and 7 of cylinder_t
        real(dp), intent(in) :: r
        real(dp) :: b(3)
        b = [r, sqrt(9 - 2*r**2), 0.0_dp]
        if (cyl%profile == 7) b = [r/(1 + r**2), &
            sqrt(9 - cyl%slope*(1 - r**2) + 1/(1 + r**2)**2), -cyl%slope*r]
    end function fields

    function newcomb(r, pressure) result(fg)
        real(dp), intent(in) :: r
        logical, intent(in) :: pressure
        real(dp) :: fg(2), b(3), k, c, d
        b = fields(r); k = n/r0
        c = k**2*r**2 + m**2; d = k*r*b(2) + m*b(1)
        fg(1) = r*d**2/c
        if (.not. pressure) b(3) = 0
        fg(2) = 2*k**2*r**2/c*b(3) + d**2*(c - 1)/(c*r) &
            + 2*k**2*r/c**2*((k*r*b(2))**2 - (m*b(1))**2)
    end function newcomb

    subroutine integrate(rs, from, to, pressure, z)
        logical, intent(in) :: pressure
        real(dp), intent(in) :: rs, from, to
        real(dp), intent(inout) :: z(2)
        real(dp) :: r, h, k1(2), k2(2), k3(2), k4(2)
        r = from
        do while (r < to)
            h = min(2e-3_dp*min(abs(r - rs), r), to - r)
            k1 = rate(r, pressure, z); k2 = rate(r + h/2, pressure, z + h/2*k1)
            k3 = rate(r + h/2, pressure, z + h/2*k2); k4 = rate(r + h, pressure, z + h*k3)
            z = z + h/6*(k1 + 2*k2 + 2*k3 + k4)
            r = r + h
            if (to - r < 1e-14_dp) exit
        end do
    end subroutine integrate

    function rate(r, pressure, z) result(dz)
        logical, intent(in) :: pressure
        real(dp), intent(in) :: r, z(2)
        real(dp) :: dz(2), fg(2)
        fg = newcomb(r, pressure)
        dz = [z(2)/fg(1), fg(2)*z(1)]
    end function rate

    subroutine cross(left, right, z)
        real(dp), intent(in) :: left, right
        real(dp), intent(inout) :: z(2)
        real(dp) :: d, dd, psi, dpsi, fg(2)
        fg = newcomb(left, .false.); call wave(left, d, dd)
        psi = d*z(1); dpsi = dd*z(1) + d*z(2)/fg(1)
        psi = psi + (right - left)*dpsi
        fg = newcomb(right, .false.); call wave(right, d, dd)
        z(1) = psi/d; z(2) = fg(1)*(dpsi - dd*z(1))/d
    end subroutine cross

    subroutine wave(r, d, dd)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: d, dd
        real(dp), parameter :: h = 1e-6_dp
        d = r*phase(r); dd = ((r + h)*phase(r + h) - (r - h)*phase(r - h))/(2*h)
    end subroutine wave

    !> Displacement of the edge over a unit force, shielded, open and with the field frozen in
    function response(equilibrium, rs, width, m, n, nfp, ntheta, nzeta, edge) result(x)
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rs, width
        integer, intent(in) :: m(:), n(:), nfp, ntheta, nzeta
        complex(dp), intent(in), optional :: edge(:, :)
        real(dp) :: x(3)
        type(flux_space_t) :: space
        complex(dp) :: vacuum(size(m), size(m)), drive(size(m), 1)
        complex(dp), allocatable :: u(:, :)
        real(dp), allocatable :: edges(:)
        integer :: k, j, ok
        ! The assembly integrates over one of nfp field periods
        vacuum = 0; drive = 0; drive(1, 1) = -1.0_dp/nfp
        do k = 1, size(m)
            vacuum(k, k) = 400.0_dp/nfp
        end do
        if (present(edge)) then
            vacuum = 400*matmul(conjg(transpose(edge)), edge)/nfp
            vacuum = (vacuum + conjg(transpose(vacuum)))/2
            drive(:, 1) = -conjg(edge(1, :))/nfp
        end if
        call relaxed_mesh([rs], width, 1, edges)
        call flux_space_init(space, edges, 3, m, n, nfp, ntheta, nzeta, ok, vacuum=vacuum, &
            resonance=[resonance_t(findloc(m == m_res .and. n == n_res, .true., 1), rs)])
        if (ok /= 0) error stop 'space'
        call family_response(space, equilibrium, 0.0_dp, 1.0_dp, 1e-11_dp, drive, u, ok, below)
        if (ok /= 0) error stop 'response'
        x(2) = -nfp*real(dot_product(drive(:, 1), u(space%radial_dof(space%nr, :), 1)), dp)
        ! A force on the reconnected flux returns it to zero
        associate (flux => u(space%flux_dof(1), :))
            x(1) = x(2) - nfp*abs(flux(1))**2/real(flux(2), dp)
        end associate
        k = count(edges < rs)
        edges = [edges(:k), rs, edges(k + 1:)]
        do j = 1, 12
            edges = [edges(:k), rs - width/2**(j + 1), edges(k + 1), rs + width/2**(j + 1), &
                edges(k + 2:)]
            k = k + 1
        end do
        call flux_space_init(space, edges, 3, m, n, nfp, ntheta, nzeta, ok, vacuum=vacuum)
        if (ok /= 0) error stop 'space'
        call family_response(space, equilibrium, 0.0_dp, 1.0_dp, 1e-11_dp, drive, u, ok)
        if (ok /= 0) error stop 'response'
        x(3) = -nfp*real(dot_product(drive(:, 1), u(space%radial_dof(space%nr, :), 1)), dp)
    end function response

    pure real(dp) function field(r)
        real(dp), intent(in) :: r
        field = bessel_j1(alpha*r)/r + kz*bessel_j0(alpha*r)
    end function field

    !> alpha Z1(kappa r) + kz r kappa Z1'(kappa r), Z = J, Y, and its derivative in r
    pure function branch(r, regular) result(value)
        real(dp), intent(in) :: r
        logical, intent(in) :: regular
        real(dp) :: value(0:1), kappa, x, z1, dz1, d2z1
        kappa = sqrt(alpha**2 - kz**2); x = kappa*r
        if (regular) then
            z1 = bessel_j1(x); dz1 = (bessel_j0(x) - bessel_jn(2, x))/2
        else
            z1 = bessel_y1(x); dz1 = (bessel_y0(x) - bessel_yn(2, x))/2
        end if
        d2z1 = -dz1/x - (1 - 1/x**2)*z1
        value = [alpha*z1 + kz*x*dz1, kappa*(alpha*dz1 + kz*(dz1 + x*d2z1))]
    end function branch
end program test_relaxed_layer
