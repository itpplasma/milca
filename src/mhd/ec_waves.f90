module milca_ec_waves
    ! Electron cyclotron waves in geometric optics (docs/electron-cyclotron-waves.md): rays of the
    ! cold dispersion relation D(x, N) = 0 as a Hamiltonian system, absorption by a relativistic
    ! Maxwellian and the derivatives of both. The position is y with x = x(y), so that any chart of
    ! the plasma can be used, and N is the refractive index vector in Cartesian components.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_ode, only: ode_problem_t, ode_workspace_t, ode_solution_t, ode_integrate, &
        ode_integrate_jvp_multi
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_species, only: electron_mass_si, elementary_charge_si
    use milca_current_drive, only: drive_response_t
    use milca_shkarofsky, only: shkarofsky, SHKAROFSKY_TOP
    use milca_ec_wave_leaves
    implicit none
    private
    public :: ec_point_t, ec_medium_t, ec_ray_t, ec_wave_t
    public :: ec_dispersion, ec_absorption, ec_trace, ec_trace_tangent, ec_refract, ec_solve, &
        ec_solve_transposed, ec_rate, ec_kick, ec_vector_y, ec_polarisation, ec_across

    integer, parameter, public :: EC_O_MODE = 1, EC_X_MODE = 2
    integer, parameter, public :: EC_OK = 0, EC_MISSED = 1, EC_REFLECTED = 2, EC_RESONANCE = 3, &
        EC_UNFINISHED = 4
    !> State: y, N, optical depth, int rho dP and int rho^2 dP over the launched power
    integer, parameter, public :: EC_STATE = 9
    !> Logarithms of frequency, density, temperature and field as parameters of a tangent
    integer, parameter, public :: EC_SCALES = 4

    real(dp), parameter :: pi = acos(-1.0_dp), charge = elementary_charge_si, light = 299792458.0_dp
    real(dp), parameter :: mass = electron_mass_si, epsilon0 = 8.8541878188e-12_dp
    real(dp), parameter, public :: EC_REST_ENERGY = mass*light**2/charge ! eV
    integer, parameter :: nodes = 24

    !> The plasma at one position: dx/dy, B [T] and dB_i/dy_j, n_e [m^-3] and its gradient in y,
    !> T_e [eV] and its gradient, the flux label and the Cartesian position x [m].
    type :: ec_point_t
        real(dp) :: xy(3, 3) = 0, b(3) = 0, by(3, 3) = 0, density = 0, ny(3) = 0, temperature = 0
        real(dp) :: ty(3) = 0
        real(dp) :: rho = 0, x(3) = 0
        logical :: inside = .true.
    end type ec_point_t

    type, abstract :: ec_medium_t
        !> Scale length of the field and largest electron temperature [eV], for the step size
        real(dp) :: length = 1, hottest = 1.0e3_dp
    contains
        procedure(medium_evaluate), deferred :: evaluate
    end type ec_medium_t

    abstract interface
        subroutine medium_evaluate(self, y, point)
            import :: ec_medium_t, ec_point_t, dp
            class(ec_medium_t), intent(in) :: self
            real(dp), intent(in) :: y(3)
            type(ec_point_t), intent(out) :: point
        end subroutine medium_evaluate
    end interface

    type :: ec_wave_t
        real(dp) :: frequency = 0 !! Hz
        integer :: mode = EC_O_MODE
        real(dp) :: tolerance = 1.0e-7_dp !! Relative error of one step
        logical :: absorption = .true.
    end type ec_wave_t

    type :: ec_ray_t
        real(dp), allocatable :: t(:), z(:, :)
            !! Ray parameter with dx/dt = dD/dN and the state at the accepted steps
        real(dp) :: hamiltonian = 0 !! Largest |D|
        integer :: status = EC_UNFINISHED
        type(ode_solution_t), allocatable, private :: part(:)
        real(dp), private :: step = 0
    end type ec_ray_t

    type :: context_t
        class(ec_medium_t), pointer :: medium => null()
        type(ec_wave_t) :: wave
        real(dp), allocatable :: scales(:, :)
    end type context_t
contains
    subroutine ec_dispersion(mode, n, y, x, d, dn, dy, dx)
        !! D and its gradients in N, in the vector Y = e B/(2 pi m f) and in X = (f_p/f)^2.
        integer, intent(in) :: mode
        real(dp), intent(in) :: n(3), y(3), x
        real(dp), intent(out) :: d, dn(3), dy(3), dx
        if (mode == EC_O_MODE) then
            call ec_ordinary(n(1), n(2), n(3), y(1), y(2), y(3), x, d, dn(1), dn(2), dn(3), &
                dy(1), dy(2), dy(3), dx)
        else
            call ec_extraordinary(n(1), n(2), n(3), y(1), y(2), y(3), x, d, dn(1), dn(2), dn(3), &
                dy(1), dy(2), dy(3), dx)
        end if
    end subroutine ec_dispersion

    subroutine ec_absorption(x, y, npar, nperp, mu, rate, index, tangent, drate, &
            response, b, kick)
        !! Imaginary part rate and real part index of N_perp^2 in the hot plasma at fixed N_par, for
        !! the mode with the polarisation of the cold wave of index nperp. The power of a ray decays
        !! with d ln P/dt = -2 k rate, k the vacuum wave number. mu = m c^2/T_e. tangent(:, k) of
        !! (x, y, npar, nperp, mu) gives drate(k). kick: mean change of the response of the current
        !! per absorbed energy m c^2 at b = B/Bmax.
        real(dp), intent(in) :: x, y, npar, nperp, mu
        real(dp), intent(out) :: rate, index
        real(dp), intent(in), optional :: tangent(:, :)
        real(dp), intent(out), optional :: drate(:)
        type(drive_response_t), intent(in), optional :: response
        real(dp), intent(in), optional :: b
        real(dp), intent(out), optional :: kick
        integer, parameter :: harmonics = 3
        real(dp), parameter :: weakest = 60 ! exponent below which resonant electrons are ignored
        complex(dp) :: f(0:SHKAROFSKY_TOP)
        real(dp) :: h(6), a(6), e(6), z, g(0:5), gz(0:5), ga(0:5), r2, low, c(2, 0:2), match(2), &
            other, part, s
        complex(dp) :: q(2), c0, c1, c2, root, cold(6), field(3)
        real(dp), save :: xi(nodes) = -1, weight(nodes)
        real(dp), allocatable :: dh(:, :), da(:, :), de(:, :), dz(:), dpar(:), dg(:, :), none(:), &
            dc(:, :, :)
        integer :: n, k, i, count
        logical :: resonant
        !$omp threadprivate(xi, weight)
        count = 0
        if (present(tangent)) count = size(tangent, 2)
        rate = 0; index = nperp**2
        if (count > 0) drate = 0
        if (present(kick)) kick = 0
        if (x < 1.0e-9_dp .or. nperp < 1.0e-6_dp .or. abs(npar) > 0.999_dp) return
        resonant = .false.
        do n = 1, harmonics
            if (window(n)) resonant = .true.
        end do
        if (.not. resonant) return
        if (xi(1) < 0) then
            call gauss_legendre(nodes, xi, weight)
            xi = (1 + xi)/2; weight = weight/2
        end if
        h = [1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]; a = 0
        allocate (dh(count, 6), da(count, 6), de(count, 6), dz(count), dpar(count), &
            dg(count, 0:5), none(count))
        dh = 0; da = 0; none = 0
        if (count > 0) dpar = mu*npar*tangent(3, :) + npar**2/2*tangent(5, :)
        do n = -harmonics, harmonics
            z = mu*(1 - n*y)
            call shkarofsky(z, mu*npar**2/2, f)
            g = real(f(1:6))
            call hermitian(n, g, e)
            h = h + e
            if (count == 0) cycle
            gz = g - real(f(0:5))
            ga = real(f(0:5)) - 2*g + real(f(2:7))
            ! F_(1/2) is singular where resonant electrons rest, only n = 0 with z = mu needs
            ! F_(3/2)
            if (n /= 0) then
                gz(0) = 0; ga(0) = 0
            end if
            dz = (1 - n*y)*tangent(5, :) - mu*n*tangent(2, :)
            do i = 0, 5
                dg(:, i) = gz(i)*dz + ga(i)*dpar
            end do
            call hermitian_tangent(n, g, dg, de)
            dh = dh + de
        end do
        do n = 1, harmonics
            if (.not. window(n)) cycle
            ! gamma grows linearly along the resonance from its slow end, exp(-40) is left out
            part = min(1.0_dp, 20*(1 - npar**2)/(mu*max(abs(npar), 1.0e-6_dp)*sqrt(r2)))
            do i = 1, nodes
                s = merge(part*xi(i), 1 - part*xi(i), npar >= 0)
                call resonance(n, s, e)
                a = a + part*weight(i)*e
                if (count == 0) cycle
                call resonance_tangent(n, s, de)
                da = da + part*weight(i)*de
            end do
        end do
        call ec_quadratic(npar, nperp, h(1), h(2), h(3), h(4), h(5), h(6), a(1), a(2), a(3), a(4), &
            a(5), a(6), c(1, 0), c(2, 0), c(1, 1), c(2, 1), c(1, 2), c(2, 2))
        c0 = cmplx(c(1, 0), c(2, 0), dp); c1 = cmplx(c(1, 1), c(2, 1), dp)
        c2 = cmplx(c(1, 2), c(2, 2), dp)
        root = sqrt(c1**2 - 4*c2*c0)
        q = [root - c1, -root - c1]/(2*c2)
        ! The mode is the one with the electric field of the cold wave
        other = y
        if (abs(1 - y) < 1.0e-6_dp) other = 1 + 1.0e-6_dp
        cold = 0
        cold(1:2) = 1 - x/(1 - other**2); cold(3) = 1 - x; cold(4) = x*other/(1 - other**2)
        field = polarisation(cmplx(nperp**2, 0.0_dp, dp), cold)
        do k = 1, 2
            match(k) = abs(dot_product(field, polarisation(q(k), cmplx(h, a, dp))))
        end do
        k = maxloc(match, 1)
        rate = aimag(q(k)); index = real(q(k))
        if (present(kick)) kick = mean_kick(polarisation(q(k), cmplx(h, a, dp)), &
            sqrt(abs(q(k)))/nperp)
        if (count == 0) return
        allocate (dc(count, 2, 0:2))
        call ec_quadratic_jvp(npar, nperp, h(1), h(2), h(3), h(4), h(5), h(6), a(1), a(2), a(3), &
            a(4), a(5), a(6), tangent(3, :), tangent(4, :), dh(:, 1), dh(:, 2), dh(:, 3), &
            dh(:, 4), dh(:, 5), dh(:, 6), da(:, 1), da(:, 2), da(:, 3), da(:, 4), da(:, 5), &
            da(:, 6), dc(:, 1, 0), dc(:, 2, 0), dc(:, 1, 1), dc(:, 2, 1), dc(:, 1, 2), dc(:, 2, 2))
        drate = -aimag((cmplx(dc(:, 1, 0), dc(:, 2, 0), dp) + q(k)*(cmplx(dc(:, 1, 1), &
            dc(:, 2, 1), dp) + q(k)*cmplx(dc(:, 1, 2), dc(:, 2, 2), dp)))/(2*c2*q(k) + c1))
    contains
        function polarisation(q, eps) result(v)
            ! Unit electric field: the largest row of cofactors of N N - N^2 + epsilon
            complex(dp), intent(in) :: q, eps(6)
            complex(dp) :: v(3), m(3, 3), p(3, 3), s
            real(dp) :: length(3)
            integer :: i, j, l
            s = sqrt(q)
            m(1, 1) = eps(1) - npar**2; m(2, 2) = eps(2) - npar**2 - q; m(3, 3) = eps(3) - q
            m(1, 2) = (0, 1)*eps(4); m(1, 3) = s*(npar + eps(5)/nperp); m(2, 3) = (0, &
                1)*s*eps(6)/nperp
            m(2, 1) = -m(1, 2); m(3, 1) = m(1, 3); m(3, 2) = -m(2, 3)
            do i = 1, 3
                j = mod(i, 3) + 1; l = mod(j, 3) + 1
                p(:, i) = [m(j, 2)*m(l, 3) - m(j, 3)*m(l, 2), m(j, 3)*m(l, 1) - m(j, 1)*m(l, 3), &
                    m(j, 1)*m(l, 2) - m(j, 2)*m(l, 1)]
                length(i) = norm2(abs(p(:, i)))
            end do
            i = maxloc(length, 1)
            v = p(:, i)/length(i)
        end function polarisation

        real(dp) function mean_kick(v, stretch) result(mean)
            ! Average over the resonant electrons, weighted by the power that each takes from the
            ! field v. The response has a kink where electrons become trapped, xi = cut
            complex(dp), intent(in) :: v(3)
            real(dp), intent(in) :: stretch
            real(dp) :: cut(4), power, total, gain, e(6), s, ny, r, qa, qb, qc, disc, p, lam, u, &
                dp_, dlam, side
            integer :: n, i, j
            total = 0; gain = 0
            do n = 1, harmonics
                if (.not. window(n)) cycle
                ny = n*y; r = sqrt(r2)
                part = min(1.0_dp, 20*(1 - npar**2)/(mu*max(abs(npar), 1.0e-6_dp)*r))
                cut = [0.0_dp, 0.0_dp, 0.0_dp, part]
                ! u^2 = (1 - b) (gamma^2 - 1) with gamma = ny + npar u
                qa = (1 - b)*npar**2 - 1; qb = (1 - b)*ny*npar; qc = (1 - b)*(ny**2 - 1)
                disc = qb**2 - qa*qc
                if (disc > 0) then
                    do i = 1, 2
                        side = merge(1, -1, (i == 1) .eqv. (npar >= 0))
                        u = (-qb + side*sqrt(disc))/qa
                        s = (u*(1 - npar**2) - ny*npar + r)/(2*r)
                        if (npar < 0) s = 1 - s
                        cut(1 + i) = min(max(s, 0.0_dp), part)
                    end do
                end if
                do j = 1, 3
                    if (cut(j + 1) <= cut(j)) cycle
                    do i = 1, nodes
                        s = cut(j) + (cut(j + 1) - cut(j))*xi(i)
                        if (npar < 0) s = 1 - s
                        call resonance(n, s, e)
                        e(5:6) = e(5:6)*stretch
                        power = (cut(j + 1) - cut(j))*weight(i)*(e(1)*abs(v(1))**2 &
                            + e(2)*abs(v(2))**2 + e(3)*abs(v(3))**2 &
                            + 2*real(conjg(v(1))*((0, 1)*e(4)*v(2) + e(5)*v(3)) &
                            + conjg(v(2))*(0, 1)*e(6)*v(3)))
                        call ec_path(s, ny, npar, b, p, lam, u, dp_, dlam)
                        total = total + power
                        gain = gain + power*response%kick(p, lam, u, dp_, dlam)
                    end do
                end do
            end do
            mean = merge(gain/total, 0.0_dp, total > 0)
        end function mean_kick

        logical function window(n)
            ! Resonant electrons exist and the slowest of them is populated
            integer, intent(in) :: n
            window = .false.
            r2 = (n*y)**2 + npar**2 - 1
            if (r2 < 1.0e-14_dp) return
            low = (n*y - abs(npar)*sqrt(r2))/(1 - npar**2) ! smallest gamma
            window = mu*(low - 1) < weakest
        end function window

        subroutine hermitian(n, g, e)
            integer, intent(in) :: n
            real(dp), intent(in) :: g(0:5)
            real(dp), intent(out) :: e(6)
            select case (n)
            case (-3)
                call ec_hermitian_m3(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), g(5), &
                    e(1), e(2), e(3), e(4), e(5), e(6))
            case (-2)
                call ec_hermitian_m2(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), g(5), &
                    e(1), e(2), e(3), e(4), e(5), e(6))
            case (-1)
                call ec_hermitian_m1(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), g(5), &
                    e(1), e(2), e(3), e(4), e(5), e(6))
            case (0)
                call ec_hermitian_0(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), g(5), &
                    e(1), e(2), e(3), e(4), e(5), e(6))
            case (1)
                call ec_hermitian_1(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), g(5), &
                    e(1), e(2), e(3), e(4), e(5), e(6))
            case (2)
                call ec_hermitian_2(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), g(5), &
                    e(1), e(2), e(3), e(4), e(5), e(6))
            case (3)
                call ec_hermitian_3(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), g(5), &
                    e(1), e(2), e(3), e(4), e(5), e(6))
            end select
        end subroutine hermitian

        subroutine hermitian_tangent(n, g, dg, de)
            integer, intent(in) :: n
            real(dp), intent(in) :: g(0:5), dg(:, 0:)
            real(dp), intent(out) :: de(:, :)
            associate (dx => tangent(1, :), dy => tangent(2, :), dp1 => tangent(3, :), &
                dp2 => tangent(4, :), dm => tangent(5, :))
            select case (n)
            case (-3)
                call ec_hermitian_m3_jvp(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), &
                    g(5), dx, dy, dp1, dp2, dm, dg(:, 0), dg(:, 1), dg(:, 2), dg(:, 3), dg(:, 4), &
                    dg(:, 5), de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            case (-2)
                call ec_hermitian_m2_jvp(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), &
                    g(5), dx, dy, dp1, dp2, dm, dg(:, 0), dg(:, 1), dg(:, 2), dg(:, 3), dg(:, 4), &
                    dg(:, 5), de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            case (-1)
                call ec_hermitian_m1_jvp(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), &
                    g(5), dx, dy, dp1, dp2, dm, dg(:, 0), dg(:, 1), dg(:, 2), dg(:, 3), dg(:, 4), &
                    dg(:, 5), de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            case (0)
                call ec_hermitian_0_jvp(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), &
                    g(5), dx, dy, dp1, dp2, dm, dg(:, 0), dg(:, 1), dg(:, 2), dg(:, 3), dg(:, 4), &
                    dg(:, 5), de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            case (1)
                call ec_hermitian_1_jvp(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), &
                    g(5), dx, dy, dp1, dp2, dm, dg(:, 0), dg(:, 1), dg(:, 2), dg(:, 3), dg(:, 4), &
                    dg(:, 5), de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            case (2)
                call ec_hermitian_2_jvp(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), &
                    g(5), dx, dy, dp1, dp2, dm, dg(:, 0), dg(:, 1), dg(:, 2), dg(:, 3), dg(:, 4), &
                    dg(:, 5), de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            case (3)
                call ec_hermitian_3_jvp(x, y, npar, nperp, mu, g(0), g(1), g(2), g(3), g(4), &
                    g(5), dx, dy, dp1, dp2, dm, dg(:, 0), dg(:, 1), dg(:, 2), dg(:, 3), dg(:, 4), &
                    dg(:, 5), de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            end select
            end associate
        end subroutine hermitian_tangent

        subroutine resonance(n, s, e)
            integer, intent(in) :: n
            real(dp), intent(in) :: s
            real(dp), intent(out) :: e(6)
            select case (n)
            case (1)
                call ec_resonance_1(s, x, y, npar, nperp, mu, pi, e(1), e(2), e(3), e(4), e(5), &
                    e(6))
            case (2)
                call ec_resonance_2(s, x, y, npar, nperp, mu, pi, e(1), e(2), e(3), e(4), e(5), &
                    e(6))
            case (3)
                call ec_resonance_3(s, x, y, npar, nperp, mu, pi, e(1), e(2), e(3), e(4), e(5), &
                    e(6))
            end select
        end subroutine resonance

        subroutine resonance_tangent(n, s, de)
            integer, intent(in) :: n
            real(dp), intent(in) :: s
            real(dp), intent(out) :: de(:, :)
            associate (dx => tangent(1, :), dy => tangent(2, :), dp1 => tangent(3, :), &
                dp2 => tangent(4, :), dm => tangent(5, :))
            select case (n)
            case (1)
                call ec_resonance_1_jvp(s, x, y, npar, nperp, mu, pi, none, dx, dy, dp1, dp2, dm, &
                    none, de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            case (2)
                call ec_resonance_2_jvp(s, x, y, npar, nperp, mu, pi, none, dx, dy, dp1, dp2, dm, &
                    none, de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            case (3)
                call ec_resonance_3_jvp(s, x, y, npar, nperp, mu, pi, none, dx, dy, dp1, dp2, dm, &
                    none, de(:, 1), de(:, 2), de(:, 3), de(:, 4), de(:, 5), de(:, 6))
            end select
            end associate
        end subroutine resonance_tangent
    end subroutine ec_absorption

    subroutine ec_trace(medium, wave, y0, n0, ray)
        !! The ray from y0 with index n0 on D = 0 until it leaves the plasma.
        class(ec_medium_t), intent(in), target :: medium
        type(ec_wave_t), intent(in) :: wave
        real(dp), intent(in) :: y0(3), n0(3)
        type(ec_ray_t), intent(out) :: ray
        integer, parameter :: parts = 200
        type(ode_problem_t) :: problem
        type(ode_workspace_t) :: work
        type(ode_solution_t), allocatable :: part(:)
        type(ec_point_t) :: point
        type(context_t) :: context
        type(fortnum_status_t) :: status
        real(dp) :: z(EC_STATE), d, g(3), h(3), hx
        integer :: k, i, last
        logical :: left
        context%medium => medium; context%wave = wave
        ray%step = medium%length/10 ! |dx/dt| = 2 in vacuum
        z = 0; z(1:3) = y0; z(4:6) = n0
        problem%rhs => ray_rhs
        problem%rtol = wave%tolerance; problem%atol = wave%tolerance/10
        ! The resonance layer has the width length T_e/(m c^2), which a step must not jump over
        problem%hmax = min(ray%step, 1.5_dp*medium%length*medium%hottest/EC_REST_ENERGY)
        allocate (part(parts), ray%t(1), ray%z(EC_STATE, 1))
        ray%t = 0; ray%z(:, 1) = z
        ray%status = EC_UNFINISHED
        do k = 1, parts
            problem%t0 = (k - 1)*ray%step; problem%t1 = k*ray%step
            problem%y0 = z
            call ode_integrate(problem, work, part(k), status, context)
            last = part(k)%nsteps + 1
            left = .false.
            do i = 2, last
                z = part(k)%y(:, i)
                call medium%evaluate(z(1:3), point)
                left = .not. point%inside
                call ec_dispersion(wave%mode, z(4:6), ec_vector_y(point, wave), &
                    normalised_density(point, wave), d, g, h, hx)
                if (left) exit
                ray%hamiltonian = max(ray%hamiltonian, abs(d))
            end do
            if (left) then
                problem%t1 = crossing(i)
                call ode_integrate(problem, work, part(k), status, context)
                last = part(k)%nsteps + 1
                z = part(k)%y(:, last)
            end if
            ray%t = [ray%t, part(k)%t(2:last)]
            ray%z = reshape([ray%z, part(k)%y(:, 2:last)], [EC_STATE, size(ray%t)])
            if (left) then
                ray%status = EC_OK
            else if (status%code /= FORTNUM_OK .or. norm2(z(4:6)) > 10) then
                ray%status = EC_RESONANCE
            end if
            if (ray%status /= EC_UNFINISHED) exit
        end do
        ray%part = part(:min(k, parts))
    contains
        real(dp) function crossing(i) result(t)
            ! Last time inside between the steps i - 1 and i, from the cubic through both ends
            integer, intent(in) :: i
            type(ec_point_t) :: q
            real(dp) :: f0(EC_STATE), f1(EC_STATE), low, high, s, h
            integer :: it
            call ec_rate(medium, wave, part(k)%y(:, i - 1), f0)
            call ec_rate(medium, wave, part(k)%y(:, i), f1)
            h = part(k)%t(i) - part(k)%t(i - 1)
            low = 0; high = 1
            do it = 1, 50
                s = (low + high)/2
                associate (a => part(k)%y(1:3, i - 1), b => part(k)%y(1:3, i))
                    call medium%evaluate(a + s**2*(3 - 2*s)*(b - a) + h*s*(1 - s)*((1 - s)*f0(1:3) &
                        - s*f1(1:3)), q)
                end associate
                if (q%inside) then
                    low = s
                else
                    high = s
                end if
            end do
            t = part(k)%t(i - 1) + low*h
        end function crossing
    end subroutine ec_trace

    subroutine ec_rate(medium, wave, z, dz)
        !! Derivative of the state in the ray parameter
        class(ec_medium_t), intent(in), target :: medium
        type(ec_wave_t), intent(in) :: wave
        real(dp), intent(in) :: z(:)
        real(dp), intent(out) :: dz(:)
        type(context_t) :: context
        real(dp) :: none(EC_STATE, 0), nothing(EC_STATE, 0)
        context%medium => medium; context%wave = wave
        call ray_rate(context, z, none, dz, nothing)
    end subroutine ec_rate

    real(dp) function ec_kick(wave, point, n, response) result(kick)
        !! Mean change of the response of the current per absorbed energy m c^2
        type(ec_wave_t), intent(in) :: wave
        type(ec_point_t), intent(in) :: point
        real(dp), intent(in) :: n(3)
        type(drive_response_t), intent(in) :: response
        real(dp) :: y(3), par, rate, index
        y = ec_vector_y(point, wave)
        par = dot_product(n, y)/norm2(y)
        call ec_absorption(normalised_density(point, wave), norm2(y), par, &
            sqrt(max(sum(n**2) - par**2, 0.0_dp)), EC_REST_ENERGY/point%temperature, rate, index, &
            response=response, b=min(norm2(point%b)/response%bmax, 1.0_dp), kick=kick)
    end function ec_kick

    subroutine ec_trace_tangent(medium, wave, ray, dz0, dscale, dz)
        !! Derivative dz(:, k) of the final state of a traced ray in the directions dz0(:, k) of its
        !! first state and dscale(:, k) of the logarithms of frequency, density, temperature and
        !! field.
        class(ec_medium_t), intent(in), target :: medium
        type(ec_wave_t), intent(in) :: wave
        type(ec_ray_t), intent(in) :: ray
        real(dp), intent(in) :: dz0(:, :), dscale(:, :)
        real(dp), allocatable, intent(out) :: dz(:, :)
        type(ode_problem_t) :: problem
        type(context_t) :: context
        type(fortnum_status_t) :: status
        real(dp), allocatable :: next(:, :)
        integer :: k
        context%medium => medium; context%wave = wave; context%scales = dscale
        problem%rhs => ray_rhs
        dz = dz0
        do k = 1, size(ray%part)
            call ode_integrate_jvp_multi(problem, ray_rhs_tangent, dz, ray%part(k), next, status, &
                context)
            call move_alloc(next, dz)
        end do
    end subroutine ec_trace_tangent

    subroutine ec_refract(wave, point, normal, n_out, n_in, status, dfield, dscale, dnormal, &
        dn_out, &
            dn_in)
        !! Snell's law at the edge: n_in = n_out + kappa normal with D(n_in) = 0, normal the unit
        !! normal into the plasma. Tangents: field and density at the edge (dfield(1:3, k) in T and
        !! dfield(4, k) in m^-3), scales, normal and n_out.
        type(ec_wave_t), intent(in) :: wave
        type(ec_point_t), intent(in) :: point
        real(dp), intent(in) :: normal(3), n_out(3)
        real(dp), intent(out) :: n_in(3)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: dfield(:, :), dscale(:, :), dnormal(:, :), dn_out(:, :)
        real(dp), intent(out), optional :: dn_in(:, :)
        real(dp) :: y(3), x, d, g(3), h(3), hx, kappa, c, dy(3), dx, dk
        integer :: it, k
        y = ec_vector_y(point, wave); x = normalised_density(point, wave)
        c = dot_product(n_out, normal)
        n_in = n_out
        status = EC_REFLECTED
        if (c**2 <= x) return
        kappa = sqrt(c**2 - x) - c
        do it = 1, 30
            n_in = n_out + kappa*normal
            call ec_dispersion(wave%mode, n_in, y, x, d, g, h, hx)
            dk = -d/dot_product(g, normal)
            kappa = kappa + dk
            if (abs(dk) < 1.0e-14_dp) exit
        end do
        if (.not. abs(dk) < 1.0e-12_dp .or. dot_product(g, normal) <= 0) return
        status = EC_OK
        if (.not. present(dn_in)) return
        do k = 1, size(dn_in, 2)
            dy = y*(dscale(4, k) - dscale(1, k))
            dx = x*(dscale(2, k) - 2*dscale(1, k))
            if (norm2(point%b) > 0) dy = dy + dfield(1:3, k)*norm2(y)/norm2(point%b)
            if (point%density > 0) dx = dx + dfield(4, k)*x/point%density
            dn_in(:, k) = dn_out(:, k) + kappa*dnormal(:, k)
            dk = -(dot_product(g, dn_in(:, k)) + dot_product(h, dy) + hx*dx)/dot_product(g, normal)
            dn_in(:, k) = dn_in(:, k) + dk*normal
        end do
    end subroutine ec_refract

    subroutine ray_rhs(t, y, dydt, ctx)
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dydt(:)
        class(*), intent(in), optional :: ctx
        real(dp) :: none(EC_STATE, 0), nothing(EC_STATE, 0)
        associate (unused => t); end associate
        select type (ctx)
        type is (context_t)
            call ray_rate(ctx, y, none, dydt, nothing)
        end select
    end subroutine ray_rhs

    subroutine ray_rhs_tangent(t, y, s, dsdt, ctx)
        real(dp), intent(in) :: t, y(:), s(:, :)
        real(dp), intent(out) :: dsdt(:, :)
        class(*), intent(in), optional :: ctx
        real(dp) :: dydt(EC_STATE)
        associate (unused => t); end associate
        select type (ctx)
        type is (context_t)
            call ray_rate(ctx, y, s, dydt, dsdt)
        end select
    end subroutine ray_rhs_tangent

    subroutine ray_rate(self, z, s, dz, ds)
        ! dy/dt = (dx/dy)^-1 dD/dN, dN/dt = -(dx/dy)^-T dD/dy, d tau/dt = 2 k Im N_perp^2 and their
        ! tangents for the directions s of the state and self%scales of the parameters. Second
        ! derivatives of the plasma are central differences of its first ones along the direction.
        type(context_t), intent(in) :: self
        real(dp), intent(in) :: z(:), s(:, :)
        real(dp), intent(out) :: dz(:), ds(:, :)
        real(dp), parameter :: step = 1.0e-5_dp
        type(ec_point_t) :: p, up, down
        real(dp) :: y(3), x, d, g(3), h(3), hx, force(3), yy, par, perp, mu, rate, index, k0, decay
        real(dp) :: dyv(3), dx, dg(3), dh(3), dhx, dd, dforce(3), dpoint(3, 3), dby(3, 3), dny(3)
        real(dp) :: dyy, hs, dt, dk0, tangent(5, size(s, 2)), drate(size(s, 2)), dy_y(3, 3), dx_y(3)
        real(dp) :: ddens, dpar, factor, drho
        integer :: i
        call self%medium%evaluate(z(1:3), p)
        y = ec_vector_y(p, self%wave); x = normalised_density(p, self%wave)
        call ec_dispersion(self%wave%mode, z(4:6), y, x, d, g, h, hx)
        factor = field_factor(self%wave)
        dy_y = factor*p%by
        dx_y = density_factor(self%wave)*p%ny
        force = matmul(h, dy_y) + hx*dx_y
        dz = 0
        dz(1:3) = ec_solve(p%xy, g)
        dz(4:6) = -ec_solve_transposed(p%xy, force)
        k0 = 2*pi*self%wave%frequency/light
        yy = norm2(y); par = 0; perp = 0; rate = 0; mu = 0; decay = exp(-z(7))
        if (self%wave%absorption .and. x > 0 .and. yy > 0) then
            par = dot_product(z(4:6), y)/yy
            perp = sqrt(max(sum(z(4:6)**2) - par**2, 0.0_dp))
            mu = EC_REST_ENERGY/p%temperature
        end if
        if (size(s, 2) == 0) then
            if (mu > 0) call ec_absorption(x, yy, par, perp, mu, rate, index)
            dz(7) = 2*k0*rate
            dz(8:9) = [p%rho, p%rho**2]*decay*dz(7)
            return
        end if
        tangent = 0
        do i = 1, size(s, 2)
            hs = step/max(norm2(s(1:3, i)), 1.0e-30_dp)
            if (norm2(s(1:3, i)) > 0) then
                call self%medium%evaluate(z(1:3) + hs*s(1:3, i), up)
                call self%medium%evaluate(z(1:3) - hs*s(1:3, i), down)
            else
                up = p; down = p
            end if
            if (.not. (up%inside .and. down%inside)) then
                up = p; down = p
            end if
            dpoint = (up%xy - down%xy)/(2*hs)
            associate (scale => self%scales(:, i))
                dby = factor*((up%by - down%by)/(2*hs) + p%by*(scale(4) - scale(1)))
                dyv = factor*((up%b - down%b)/(2*hs) + p%b*(scale(4) - scale(1)))
                ddens = (up%density - down%density)/(2*hs) + p%density*(scale(2) - 2*scale(1))
                dny = (up%ny - down%ny)/(2*hs) + p%ny*(scale(2) - 2*scale(1))
                dt = (up%temperature - down%temperature)/(2*hs) + p%temperature*scale(3)
                dk0 = k0*scale(1)
            end associate
            drho = (up%rho - down%rho)/(2*hs)
            dx = density_factor(self%wave)*ddens; dny = density_factor(self%wave)*dny
            associate (dn => s(4:6, i))
                if (self%wave%mode == EC_O_MODE) then
                    call ec_ordinary_jvp(z(4), z(5), z(6), y(1), y(2), y(3), x, dn(1), dn(2), &
                        dn(3), dyv(1), dyv(2), dyv(3), dx, dd, dg(1), dg(2), dg(3), dh(1), dh(2), &
                        dh(3), dhx)
                else
                    call ec_extraordinary_jvp(z(4), z(5), z(6), y(1), y(2), y(3), x, dn(1), dn(2), &
                        dn(3), dyv(1), dyv(2), dyv(3), dx, dd, dg(1), dg(2), dg(3), dh(1), dh(2), &
                        dh(3), dhx)
                end if
                dforce = matmul(dh, dy_y) + matmul(h, dby) + dhx*dx_y + hx*dny
                ds(:, i) = 0
                ds(1:3, i) = ec_solve(p%xy, dg - matmul(dpoint, dz(1:3)))
                ds(4:6, i) = -ec_solve_transposed(p%xy, dforce + matmul(dz(4:6), dpoint))
                if (mu > 0) then
                    dyy = dot_product(y, dyv)/yy
                    dpar = (dot_product(dn, y) + dot_product(z(4:6), dyv))/yy - par*dyy/yy
                    tangent(:, i) = [dx, dyy, dpar, &
                        (dot_product(z(4:6), dn) - par*dpar)/max(perp, 1.0e-30_dp), &
                        -mu*dt/p%temperature]
                end if
            end associate
            ds(7, i) = dk0
            ds(8, i) = drho
        end do
        drate = 0
        if (mu > 0) call ec_absorption(x, yy, par, perp, mu, rate, index, tangent, drate)
        dz(7) = 2*k0*rate
        dz(8:9) = [p%rho, p%rho**2]*decay*dz(7)
        do i = 1, size(s, 2)
            dk0 = ds(7, i); drho = ds(8, i)
            ds(7, i) = 2*(k0*drate(i) + dk0*rate)
            ds(8, i) = decay*(drho*dz(7) + p%rho*(ds(7, i) - s(7, i)*dz(7)))
            ds(9, i) = decay*(2*p%rho*drho*dz(7) + p%rho**2*(ds(7, i) - s(7, i)*dz(7)))
        end do
    end subroutine ray_rate

    function ec_polarisation(mode, d, y) result(e)
        !! Unit field of a mode in the limit of low density for the unit direction d of the wave and
        !! the vector y = e B/(m omega). With e1 in the plane of d and B across d and e2 = b x d,
        !! theta the angle to B and k = cos theta/(Y sin^2 theta/2 + sqrt(Y^2 sin^4 theta/4 +
        !! cos^2 theta)) the O mode is (1, -i k) and the X mode (-i k, 1) before normalisation.
        integer, intent(in) :: mode
        real(dp), intent(in) :: d(3), y(3)
        complex(dp) :: e(3)
        real(dp) :: b(3), c, s, k, e1(3), e2(3), size_y
        size_y = norm2(y)
        b = y/size_y
        c = dot_product(b, d)
        e2 = cross(b, d); s = norm2(e2)
        if (s > 1.0e-12_dp) then
            e2 = e2/s
        else
            e2 = ec_across(d)
        end if
        e1 = cross(e2, d)
        k = c/(size_y*s**2/2 + sqrt((size_y*s**2/2)**2 + c**2))
        if (mode == EC_O_MODE) then
            e = e1 - (0, 1)*k*e2
        else
            e = e2 - (0, 1)*k*e1
        end if
        e = e/sqrt(1 + k**2)
    end function ec_polarisation

    pure function ec_across(d) result(e)
        !! Any unit vector across d
        real(dp), intent(in) :: d(3)
        real(dp) :: e(3)
        e = 0; e(minloc(abs(d), 1)) = 1
        e = cross(d, e)
        e = e/norm2(e)
    end function ec_across

    pure real(dp) function field_factor(wave)
        type(ec_wave_t), intent(in) :: wave
        field_factor = charge/(2*pi*mass*wave%frequency)
    end function field_factor

    pure real(dp) function density_factor(wave)
        type(ec_wave_t), intent(in) :: wave
        density_factor = charge**2/(epsilon0*mass*(2*pi*wave%frequency)**2)
    end function density_factor

    pure function ec_vector_y(point, wave) result(y)
        type(ec_point_t), intent(in) :: point
        type(ec_wave_t), intent(in) :: wave
        real(dp) :: y(3)
        !! e B/(m omega)
        y = field_factor(wave)*point%b
    end function ec_vector_y

    pure real(dp) function normalised_density(point, wave) result(x)
        type(ec_point_t), intent(in) :: point
        type(ec_wave_t), intent(in) :: wave
        x = density_factor(wave)*point%density
    end function normalised_density

    pure function ec_solve(a, b) result(x)
        !! x with a x = b
        real(dp), intent(in) :: a(3, 3), b(3)
        real(dp) :: x(3), c(3)
        c = cross(a(:, 2), a(:, 3))
        x = [dot_product(b, c), dot_product(b, cross(a(:, 3), a(:, 1))), &
            dot_product(b, cross(a(:, 1), a(:, 2)))]/dot_product(a(:, 1), c)
    end function ec_solve

    pure function ec_solve_transposed(a, b) result(x)
        real(dp), intent(in) :: a(3, 3), b(3)
        real(dp) :: x(3), c(3)
        c = cross(a(:, 2), a(:, 3))
        x = (b(1)*c + b(2)*cross(a(:, 3), a(:, 1)) + b(3)*cross(a(:, 1), a(:, 2))) &
            /dot_product(a(:, 1), c)
    end function ec_solve_transposed

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_ec_waves
