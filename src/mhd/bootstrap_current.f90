module milca_bootstrap_current
    ! Bootstrap current of a quasi-symmetric stellarator or tokamak on the surfaces of a
    ! spline-Fourier map (docs/bootstrap-current.md).
    ! Formula: Redl et al., Phys. Plasmas 28, 022502 (2021), as printed with the
    ! quasi-symmetry mapping in Landreman, Buller and Drevlak, Phys. Plasmas 29, 082501
    ! (2022), appendix, (A1)-(A16).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_polynomial, only: lagrange_weights
    use fortnum_quadrature, only: gauss_legendre
    use milca_coulomb_logarithm, only: coulomb_electron, coulomb_ion
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field, flux_jacobian, &
        flux_hot_t, flux_hot
    use milca_flux_label, only: flux_label_t, flux_label_build, flux_table
    use milca_bootstrap_leaves, only: bootstrap_l31, bootstrap_l32, bootstrap_alpha, &
        bootstrap_conductivity
    use milca_plasma_closure_leaves, only: spitzer_conductivity
    use milca_spline_fourier_leaves, only: sf_point_field
    use milca_spline_fourier_map, only: sf_map_t, radial_state, point_fields
    use milca_toroidal_profile, only: hermite_profile_evaluate
    implicit none
    private
    public :: bootstrap_plasma_t, bootstrap_surface_t, bootstrap_coefficients
    public :: bootstrap_surfaces, bootstrap_chart_surfaces, bootstrap_parallel, bootstrap_enclosed
    public :: bootstrap_ratio, bootstrap_vector, extremum, bootstrap_field_t, bootstrap_field_build
    public :: power_series, bootstrap_average, bootstrap_collisionality, neoclassical_conductivity
    public :: banana_width
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: elementary = 1.602176634e-19_dp, dalton = 1.66053906892e-27_dp

    !> Ascending coefficients in s of n_e [m^-3], T_e and T_i [eV]. One ion species of
    !> charge z with n_i = n_e/z. |B| depends on theta_B - helicity nfp phi_B.
    !> With impurities z is the effective charge and ions the density of all ions over n_e.
    type :: bootstrap_plasma_t
        real(dp), allocatable :: density(:), electron(:), ion(:)
        real(dp) :: z = 1
        integer :: helicity = 0
        real(dp) :: ions = 0 !! 1/z unless positive
        real(dp) :: ions_slope = 0 !! of ions in s, where the mixture changes with the radius
        !> Instead of ions: the density of all thermal ions over n_e and its slope in s on knots
        real(dp), allocatable :: ion_share(:), ion_slopes(:)
        !> Instead of the coefficients: (n_e, T_e, T_i) and their slopes in s on knots
        real(dp), allocatable :: knots(:), values(:, :), slopes(:, :)
    contains
        procedure :: at => bootstrap_plasma_at
        procedure :: share => bootstrap_plasma_share
    end type bootstrap_plasma_t

    !> Averages on one surface: s, d psi/d s with psi the toroidal flux over 2 pi [T m^2],
    !> iota, covariant components i, g of tau B along theta and phi averaged over the
    !> angles [T m], <B^2>, <1/B>, (Bmax - Bmin)/(Bmax + Bmin), trapped fraction. tau = 1 unless an
    !> anisotropic pressure h(s, B) (milca_hot_pressure) is there.
    type :: bootstrap_surface_t
        real(dp) :: s = 0, psi_s = 0, iota = 0, i = 0, g = 0, b2 = 0, inverse = 0
        real(dp) :: eps = 0, trapped = 0
        real(dp) :: top = 0 !! Bmax
        !> <tau B^2>, <B^2/tau>, <h_s>, <h_s/tau^2> [T^2], <1/tau^2>
        real(dp) :: weighted = 0, divided = 0, slope = 0, slope_divided = 0, inverse_square = 1
        !> Smallest tau and tau - 2 e h_ee, e = B^2/(2 mu0). Below 0 firehose and mirror modes grow
        real(dp) :: firehose = 1, mirror = 1
    end type bootstrap_surface_t

    !> k of the current (k . grad p) B at any point of a nested equilibrium.
    type :: bootstrap_field_t
        type(flux_label_t) :: label
        real(dp), allocatable :: ratio(:) ! at rho = 0, 1/n, ..., 1
    contains
        procedure :: at => bootstrap_field_at
    end type bootstrap_field_t
contains
    elemental subroutine bootstrap_coefficients(ft, nue, nui, z, l31, l32, alpha)
        !! (A2)-(A11), L34 = L31.
        real(dp), intent(in) :: ft, nue, nui, z
        real(dp), intent(out) :: l31, l32, alpha
        real(dp) :: root
        root = sqrt(z - 1)
        call bootstrap_l31(ft, nue, z, root, l31)
        call bootstrap_l32(ft, nue, z, root, l32)
        call bootstrap_alpha(ft, nui, z, alpha)
    end subroutine bootstrap_coefficients

    subroutine bootstrap_surfaces(map, surfaces, status)
        !! Averages at the radial points of the solved map, from its angular grid.
        type(sf_map_t), intent(in) :: map
        type(bootstrap_surface_t), allocatable, intent(out) :: surfaces(:)
        integer, intent(out) :: status
        ! On the heap: the stack of an OpenMP thread, 512 kB on macOS, is too small.
        real(dp), allocatable :: a(:, :, :), v(:, :, :), b(:, :), jac(:, :), tau(:, :), slope(:, :)
        real(dp) :: f(3), hot, change, h, he, hee
        integer :: r, i, j
        allocate (surfaces(map%nrad), a(map%nmode, 0:1, 3), v(map%ntheta, map%nphi, 10), &
            b(map%ntheta, map%nphi), jac(map%ntheta, map%nphi), tau(map%ntheta, map%nphi), &
            slope(map%ntheta, map%nphi))
        !$omp parallel do default(shared) private(a, v, b, jac, tau, slope, f, hot, change, h, &
        !$omp     he, hee, i, j)
        do r = 1, map%nrad
            call radial_state(map, r, a)
            call point_fields(map, a, v)
            associate (o => surfaces(r))
                o%s = map%rho(r)**2
                o%psi_s = map%phip(r)/(2*map%rho(r))
                o%iota = map%chip(r)/map%phip(r)
                tau = 1; slope = 0; hot = 0; change = 0
                if (allocated(map%hot)) call power_series(map%hot%profile, o%s, hot, change)
                do j = 1, map%nphi
                    do i = 1, map%ntheta
                        associate (u => v(i, j, :))
                            call sf_point_field(u(1), u(2), u(3), u(4), u(5), u(6), u(7), &
                                u(8), u(9), u(10), map%phip(r), map%chip(r), 0.0_dp, &
                                map%mu0, f(1), f(2), f(3))
                            jac(i, j) = u(1)*(u(2)*u(7) - u(3)*u(6))
                            b(i, j) = norm2(f)
                            if (allocated(map%hot)) then
                                call map%hot%parallel(1.0_dp, b(i, j)**2/(2*map%mu0), map%mu0, h, &
                                    he, hee)
                                tau(i, j) = 1 - hot*he; slope(i, j) = change*h
                                o%firehose = min(o%firehose, tau(i, j))
                                o%mirror = min(o%mirror, tau(i, j) - b(i, j)**2/map%mu0*hot*hee)
                            end if
                            o%i = o%i + tau(i, j)*(f(1)*u(3) + f(3)*u(7))/size(b)
                            o%g = o%g + tau(i, j)*(f(1)*u(4) + f(2)*u(1) + f(3)*u(8))/size(b)
                        end associate
                    end do
                end do
                call bootstrap_average(b, jac, o)
                if (allocated(map%hot)) call stress_average(b, jac, tau, slope, o)
            end associate
        end do
        !$omp end parallel do
        status = merge(0, 1, all(ieee_is_finite(surfaces%trapped)))
    end subroutine bootstrap_surfaces

    subroutine bootstrap_chart_surfaces(eq, nfp, unit, rho, ntheta, nphi, surfaces, status)
        !! Averages at rho = sqrt(s) of a flux chart with the magnetic field in units of unit [T],
        !! from ntheta x nphi angles of one field period. The formula does not depend on the
        !! handedness of the chart: psi_s, iota, i and the helicity change sign together.
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp, ntheta, nphi
        real(dp), intent(in) :: unit, rho(:)
        type(bootstrap_surface_t), allocatable, intent(out) :: surfaces(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b(:, :), jac(:, :), tau(:, :), slope(:, :)
        type(flux_point_t) :: p
        type(flux_hot_t) :: hot
        real(dp) :: f(3)
        logical :: anisotropic
        integer :: r, i, j
        allocate (surfaces(size(rho)), b(ntheta, nphi), jac(ntheta, nphi), tau(ntheta, nphi), &
            slope(ntheta, nphi))
        !$omp parallel do default(shared) private(b, jac, tau, slope, p, hot, f, anisotropic, i, j)
        do r = 1, size(rho)
            associate (o => surfaces(r))
                tau = 1; slope = 0; anisotropic = .false.
                do j = 1, nphi
                    do i = 1, ntheta
                        call eq%evaluate(rho(r), 2*pi*i/ntheta, 2*pi*j/(nphi*nfp), p)
                        jac(i, j) = flux_jacobian(p)
                        f = flux_field(p)
                        if (any(abs(p%hot) > 0)) then
                            anisotropic = .true.
                            hot = flux_hot(p, norm2(f), 1.0_dp)
                            tau(i, j) = hot%tau; slope(i, j) = unit**2*hot%slope/(2*rho(r))
                            o%firehose = min(o%firehose, hot%tau); o%mirror = min(o%mirror, hot%mirror)
                        end if
                        f = unit*f
                        o%i = o%i + tau(i, j)*dot_product(f, p%xu(:, 2))/size(b)
                        o%g = o%g + tau(i, j)*dot_product(f, p%xu(:, 3))/size(b)
                        b(i, j) = norm2(f)
                    end do
                end do
                o%s = rho(r)**2; o%psi_s = unit*p%psi1/(2*rho(r)); o%iota = p%iota
                call bootstrap_average(b, abs(jac), o)
                if (anisotropic) call stress_average(b, abs(jac), tau, slope, o)
            end associate
        end do
        !$omp end parallel do
        status = merge(0, 1, all(ieee_is_finite(surfaces%trapped)))
    end subroutine bootstrap_chart_surfaces

    subroutine bootstrap_average(b, jac, o)
        !! <B^2>, <1/B>, modulation of |B| and trapped fraction (A12) from |B| and the Jacobian.
        real(dp), intent(in) :: b(:, :), jac(:, :)
        type(bootstrap_surface_t), intent(inout) :: o
        integer, parameter :: nx = 48
        real(dp) :: x(nx), w(nx), top, bottom, volume, total, lambda
        integer :: q
        call gauss_legendre(nx, x, w)
        x = (1 + x)/2; w = w/2
        volume = sum(jac)
        o%b2 = sum(jac*b**2)/volume
        o%weighted = o%b2; o%divided = o%b2
        o%inverse = sum(jac/b)/volume
        top = extremum(b, maxloc(b)); bottom = extremum(b, minloc(b))
        o%top = top
        o%eps = (top - bottom)/(top + bottom)
        ! lambda = (1 - x^2)/Bmax, smooth at the trapping boundary.
        total = 0
        do q = 1, nx
            lambda = (1 - x(q)**2)/top
            total = total + w(q)*2*x(q)/top*lambda*volume &
                /sum(jac*sqrt(max(0.0_dp, 1 - lambda*b)))
        end do
        o%trapped = 1 - 0.75_dp*o%b2*total
    end subroutine bootstrap_average

    pure subroutine stress_average(b, jac, tau, slope, o)
        real(dp), intent(in) :: b(:, :), jac(:, :), tau(:, :), slope(:, :)
        type(bootstrap_surface_t), intent(inout) :: o
        real(dp) :: volume
        volume = sum(jac)
        o%weighted = sum(jac*tau*b**2)/volume; o%divided = sum(jac*b**2/tau)/volume
        o%slope = sum(jac*slope)/volume; o%slope_divided = sum(jac*slope/tau**2)/volume
        o%inverse_square = sum(jac/tau**2)/volume
    end subroutine stress_average

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    pure real(dp) function extremum(b, at) result(value)
        !! Extremum of a periodic grid function from the quadratic through the 3 x 3
        !! points around at. Along a ridge (helical symmetry) the quadratic is flat, and
        !! only its curved direction counts.
        real(dp), intent(in) :: b(:, :)
        integer, intent(in) :: at(2)
        real(dp) :: f(-1:1, -1:1), g(2), h(3), c(2), mean, split, angle, e
        integer :: i, j
        do j = -1, 1
            do i = -1, 1
                f(i, j) = b(modulo(at(1) + i - 1, size(b, 1)) + 1, &
                    modulo(at(2) + j - 1, size(b, 2)) + 1)
            end do
        end do
        g = [f(1, 0) - f(-1, 0), f(0, 1) - f(0, -1)]/2
        h = [f(1, 0) - 2*f(0, 0) + f(-1, 0), f(0, 1) - 2*f(0, 0) + f(0, -1), &
            (f(1, 1) - f(1, -1) - f(-1, 1) + f(-1, -1))/4]
        mean = (h(1) + h(2))/2; split = hypot((h(1) - h(2))/2, h(3))
        angle = atan2(2*h(3), h(1) - h(2))/2
        c = [g(1)*cos(angle) + g(2)*sin(angle), g(2)*cos(angle) - g(1)*sin(angle)]
        value = f(0, 0)
        do i = 1, 2
            e = mean + merge(split, -split, i == 1)
            if (abs(e) > 0.05_dp*(abs(mean) + split)) value = value - c(i)**2/(2*e)
        end do
    end function extremum

    elemental subroutine bootstrap_collisionality(surface, m, n, te, z, nue, qr)
        !! Electron collisionality (A13) and the factor q R/eps^1.5 of (10) in it and in (A14)
        type(bootstrap_surface_t), intent(in) :: surface
        real(dp), intent(in) :: m, n, te, z
        real(dp), intent(out) :: nue, qr
        real(dp) :: lne
        call coulomb_electron(n, te, lne)
        qr = abs((surface%g + surface%iota*surface%i)/(surface%iota - m)*surface%inverse) &
            /surface%eps**1.5_dp
        nue = 6.921e-18_dp*qr*n*z*lne/te**2
    end subroutine bootstrap_collisionality

    elemental real(dp) function bootstrap_parallel(surface, plasma, nfp) result(jb)
        !! <j . B> [T A/m^2] of (A1), positive along B for a right-handed (psi, theta, phi).
        type(bootstrap_surface_t), intent(in) :: surface
        type(bootstrap_plasma_t), intent(in) :: plasma
        integer, intent(in) :: nfp
        real(dp) :: n, te, ti, dn, dte, dti, ni, qr, nue, nui, l31, l32, alpha, m, lni, share, steeper
        jb = 0
        call plasma%at(surface%s, n, te, ti, dn, dte, dti)
        if (.not. (n > 0 .and. te > 0 .and. ti > 0)) return
        m = plasma%helicity*nfp
        ni = n/plasma%z
        ! (10), (A13)-(A16)
        call bootstrap_collisionality(surface, m, n, te, plasma%z, nue, qr)
        if (plasma%ions > 0) then
            ! Hydrogen with impurities: it collides with all ions, n_i Z^4 -> sum of n_b Z_b^2
            ! (docs/bootstrap-current.md)
            call coulomb_ion(n, ti, 1.0_dp, lni)
            nui = 4.90e-18_dp*qr*n*plasma%z*lni/ti**2
        else
            call coulomb_ion(ni, ti, plasma%z, lni)
            nui = 4.90e-18_dp*qr*ni*plasma%z**4*lni/ti**2
        end if
        call bootstrap_coefficients(surface%trapped, nue, nui, plasma%z, l31, l32, alpha)
        call plasma%share(surface%s, share, steeper)
        ni = n*share
        ! l31 multiplies the slope of the whole pressure, so a change of n_i/n_e counts with it
        jb = -(surface%g + m*surface%i)/(surface%iota - m)/surface%psi_s*elementary &
            *(l31*((n*te + ni*ti)*dn/n + n*ti*steeper) + n*(l31 + l32)*dte + ni*l31*(1 + alpha)*dti)
    end function bootstrap_parallel

    elemental real(dp) function banana_width(surface, plasma, nfp, mass) result(width)
        !! Width in rho = sqrt(s) of the banana orbits of ions with charge 1, mass [u] and the speed
        !! sqrt(2 T_i/mass), sqrt(eps) times their gyroradius in the field that closes the orbits
        !! (docs/resonance-range.md, eq. 11)
        type(bootstrap_surface_t), intent(in) :: surface
        type(bootstrap_plasma_t), intent(in) :: plasma
        integer, intent(in) :: nfp
        real(dp), intent(in) :: mass
        real(dp) :: n, te, ti, slope(3), m
        call plasma%at(surface%s, n, te, ti, slope(1), slope(2), slope(3))
        m = plasma%helicity*nfp
        width = sqrt(surface%eps*2*max(ti, 0.0_dp)*mass*dalton/elementary)*surface%inverse &
            *abs((surface%g + m*surface%i)/((surface%iota - m)*2*sqrt(surface%s)*surface%psi_s))
    end function banana_width

    elemental real(dp) function neoclassical_conductivity(surface, plasma, nfp) result(sigma)
        !! Along the field [S/m]: Spitzer with the trapped electrons of Redl et al.
        type(bootstrap_surface_t), intent(in) :: surface
        type(bootstrap_plasma_t), intent(in) :: plasma
        integer, intent(in) :: nfp
        real(dp) :: n, te, ti, slope(3), nue, qr, lne, ratio
        call plasma%at(surface%s, n, te, ti, slope(1), slope(2), slope(3))
        call bootstrap_collisionality(surface, real(plasma%helicity*nfp, dp), n, te, plasma%z, &
            nue, qr)
        call bootstrap_conductivity(surface%trapped, nue, plasma%z, sqrt(plasma%z - 1), ratio)
        call coulomb_electron(n, te, lne)
        call spitzer_conductivity(te, plasma%z, lne, sigma)
        sigma = sigma*ratio
    end function neoclassical_conductivity

    pure subroutine bootstrap_plasma_at(self, s, n, te, ti, dn, dte, dti)
        !! n_e, T_e, T_i and their slopes in s
        class(bootstrap_plasma_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: n, te, ti, dn, dte, dti
        if (.not. allocated(self%knots)) then
            call power_series(self%density, s, n, dn)
            call power_series(self%electron, s, te, dte)
            call power_series(self%ion, s, ti, dti)
            return
        end if
        associate (x => self%knots, v => self%values, d => self%slopes)
            call hermite_profile_evaluate(x, v(:, 1), d(:, 1), s, n, slope=dn)
            call hermite_profile_evaluate(x, v(:, 2), d(:, 2), s, te, slope=dte)
            call hermite_profile_evaluate(x, v(:, 3), d(:, 3), s, ti, slope=dti)
        end associate
    end subroutine bootstrap_plasma_at

    pure subroutine bootstrap_plasma_share(self, s, share, slope)
        !! Density of the thermal ions over n_e and its slope in s
        class(bootstrap_plasma_t), intent(in) :: self
        real(dp), intent(in) :: s
        real(dp), intent(out) :: share, slope
        share = 1/self%z; slope = self%ions_slope
        if (self%ions > 0) share = self%ions
        if (allocated(self%ion_share)) call hermite_profile_evaluate(self%knots, self%ion_share, &
            self%ion_slopes, s, share, slope=slope)
    end subroutine bootstrap_plasma_share

    elemental real(dp) function bootstrap_ratio(surface, plasma, nfp) result(c)
        !! c = <j . B>/(<B^2> dp/ds) [1/T], zero where the pressure is flat. The current
        !! c (dp/ds) B then has the average <j . B>.
        type(bootstrap_surface_t), intent(in) :: surface
        type(bootstrap_plasma_t), intent(in) :: plasma
        integer, intent(in) :: nfp
        real(dp) :: n, te, ti, dn, dte, dti, slope, share, steeper
        call plasma%at(surface%s, n, te, ti, dn, dte, dti)
        call plasma%share(surface%s, share, steeper)
        slope = elementary*(dn*(te + ti*share) + n*(dte + dti*share + ti*steeper))
        c = 0
        if (slope /= 0) c = bootstrap_parallel(surface, plasma, nfp)/(surface%b2*slope)
    end function bootstrap_ratio

    pure function bootstrap_vector(ratio, rho, xu) result(k)
        !! k = ratio grad s/|grad s|^2, s = rho^2, for the current (k . grad p) B of the island
        !! solvers. xu: derivatives of the position in (rho, theta, zeta); k has its basis.
        real(dp), intent(in) :: ratio, rho, xu(3, 3)
        real(dp) :: k(3), normal(3)
        normal = cross(xu(:, 2), xu(:, 3))
        k = ratio/(2*rho)*dot_product(xu(:, 1), normal)*normal/dot_product(normal, normal)
    end function bootstrap_vector

    subroutine bootstrap_field_build(eq, nfp, unit, plasma, field, status)
        !! eq has to outlive field. unit: field of eq [T].
        class(flux_equilibrium_t), intent(in), target :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit
        type(bootstrap_plasma_t), intent(in) :: plasma
        type(bootstrap_field_t), intent(out) :: field
        integer, intent(out) :: status
        integer, parameter :: n = 200
        type(bootstrap_surface_t), allocatable :: surfaces(:)
        integer :: j
        call bootstrap_chart_surfaces(eq, nfp, unit, [(j/real(n, dp), j=1, n)], 64, 32, surfaces, status)
        if (status /= 0) return
        allocate (field%ratio(0:n))
        field%ratio(1:) = bootstrap_ratio(surfaces, plasma, nfp)
        field%ratio(0) = field%ratio(1)
        call flux_label_build(eq, nfp, field%label)
    end subroutine bootstrap_field_build

    function bootstrap_field_at(self, x) result(k)
        !! Cylindrical components (R, phi, Z) at x = (R, Z, phi), zero outside the plasma.
        class(bootstrap_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp) :: k(3), u(3), miss
        type(flux_point_t) :: p
        k = 0
        call self%label%find([x(1)*cos(x(3)), x(1)*sin(x(3)), x(2)], u, p, miss)
        if (miss > 1.0e-9_dp*x(1)) return
        k = bootstrap_vector(flux_table(self%ratio, u(1)), u(1), p%xu)
        k = [k(1)*cos(x(3)) + k(2)*sin(x(3)), k(2)*cos(x(3)) - k(1)*sin(x(3)), k(3)]
    end function bootstrap_field_at

    subroutine bootstrap_enclosed(map, surfaces, jb, knots, current, slopes, helicity, part)
        !! Enclosed toroidal current I [A] and d I/d s of the parallel current
        !! jb = <j . B> at the radial points, s = 0 and s = 1. From mu0 j = curl B and
        !! grad p = j x B, with psi_s = d psi/d s,
        !!     d I/d s + mu0 p_s/<B^2> I = 2 pi psi_s <j . B>/<B^2>,
        !! solved with the integrating factor and the polynomial through the points of
        !! each element. With an anisotropic pressure I is the current of tau B and (4)
        !! with (5) of docs/steady-plasma.md takes the place of this equation. helicity: of |B|, as in
        !! bootstrap_plasma_t. part: jb is one of several currents that are added, and the current
        !! of the anisotropic pressure, which counts once, is left out.
        type(sf_map_t), intent(in) :: map
        type(bootstrap_surface_t), intent(in) :: surfaces(:)
        real(dp), intent(in) :: jb(:)
        real(dp), allocatable, intent(out) :: knots(:), current(:), slopes(:)
        integer, intent(in), optional :: helicity
        logical, intent(in), optional :: part
        real(dp), parameter :: mu0 = 4.0e-7_dp*pi
        real(dp) :: x(map%ngauss), w(map%ngauss), c(map%ngauss), primitive(map%ngauss, map%ngauss + 1)
        real(dp) :: rate(map%nrad), source(map%nrad), factor(map%nrad + 1), work(map%nrad)
        real(dp) :: unused(3), slope, h, edge(2), m, parallel, ratio, whole
        integer :: ng, nr, e, g, q, k
        ng = map%ngauss; nr = map%nrad
        m = 0
        if (present(helicity)) m = helicity*map%nfp
        whole = 1
        if (present(part)) whole = merge(0.0_dp, 1.0_dp, part)
        call gauss_legendre(ng, x, w)
        ! primitive(:, g): weights of the integral from the element start to point g or,
        ! for g = ng + 1, to its end, on [-1, 1].
        do g = 1, ng + 1
            h = 2
            if (g <= ng) h = 1 + x(g)
            primitive(:, g) = 0
            do q = 1, ng
                call lagrange_weights(ng, h*(1 + x(q))/2 - 1, x, c)
                primitive(:, g) = primitive(:, g) + w(q)*h/2*c
            end do
        end do
        do k = 1, nr
            call map%profile%evaluate(surfaces(k)%s, unused(1), unused(2), unused(3), &
                pressure_slope=slope)
            associate (o => surfaces(k))
                ratio = o%weighted/o%divided
                ! <tau^2 j . B>, whose second part vanishes for tau = 1
                parallel = jb(k)*ratio - whole*(o%g + m*o%i)/(o%iota - m)/(o%psi_s*mu0)*(slope*(1 - &
                    o%inverse_square*ratio) + o%slope - o%slope_divided*ratio)
                rate(k) = (slope + o%slope)/o%weighted
                source(k) = 2*pi*o%psi_s*parallel/o%weighted
            end associate
        end do
        call integrate(rate, work, h)
        factor = exp([work, h])
        call integrate(factor(:nr)*source, work, h)
        allocate (knots(nr + 2), current(nr + 2), slopes(nr + 2))
        knots = [0.0_dp, surfaces%s, 1.0_dp]
        current = [0.0_dp, work/factor(:nr), h/factor(nr + 1)]
        call lagrange_weights(ng, 1.0_dp, x, c)
        edge = [dot_product(c, rate(nr - ng + 1:)), dot_product(c, source(nr - ng + 1:))]
        slopes = [0.0_dp, source - rate*current(2:nr + 1), edge(2) - edge(1)*current(nr + 2)]
    contains
        subroutine integrate(f, value, total)
            !! Integral of f ds from 0 to the radial points and to 1.
            real(dp), intent(in) :: f(:)
            real(dp), intent(out) :: value(:), total
            real(dp) :: y(map%ngauss)
            total = 0
            do e = 1, map%nelem
                k = (e - 1)*ng
                y = f(k + 1:k + ng)*map%rho(k + 1:k + ng)*(map%breaks(e) - map%breaks(e - 1))
                value(k + 1:k + ng) = total + matmul(y, primitive(:, :ng))
                total = total + dot_product(y, primitive(:, ng + 1))
            end do
        end subroutine integrate
    end subroutine bootstrap_enclosed

    pure subroutine power_series(c, s, value, slope)
        !! c(1) + c(2) s + ... and its derivative
        real(dp), intent(in) :: c(:), s
        real(dp), intent(out) :: value, slope
        integer :: k
        value = 0; slope = 0
        do k = size(c), 1, -1
            slope = value + s*slope
            value = c(k) + s*value
        end do
    end subroutine power_series
end module milca_bootstrap_current
