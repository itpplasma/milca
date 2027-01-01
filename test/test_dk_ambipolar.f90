! Ambipolar radial electric field: root finding, stability, selection and
! the radial current against an independent energy convolution of
! monoenergetic coefficients (docs/ambipolar-electric-field.md).
module test_dk_ambipolar_cubic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use milca_dk_ambipolar, only: radial_current_t, AMBIPOLAR_OK
    implicit none
    ! Cubic current c (E - e1)(E - e2)(E - e3).
    real(dp), parameter :: c3 = 2e-12_dp, e1 = -5e3_dp

    type, extends(radial_current_t) :: cubic_current_t
        real(dp) :: e2 = 1e3_dp, e3 = 8e3_dp
        logical :: without_slope = .false.
    contains
        procedure :: at => cubic_at
    end type cubic_current_t
contains
    subroutine cubic_at(self, er, current, slope, status)
        class(cubic_current_t), intent(inout) :: self
        real(dp), intent(in) :: er
        real(dp), intent(out) :: current, slope
        integer, intent(out) :: status
        associate (e2 => self%e2, e3 => self%e3)
            current = c3*(er - e1)*(er - e2)*(er - e3)
            slope = c3*((er - e2)*(er - e3) + (er - e1)*(er - e3) + (er - e1)*(er - e2))
        end associate
        if (self%without_slope) slope = ieee_value(1.0_dp, ieee_quiet_nan)
        status = AMBIPOLAR_OK
    end subroutine cubic_at
end module test_dk_ambipolar_cubic

program test_dk_ambipolar
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_point_t, ambipolar_root_t, &
        ambipolar_current, ambipolar_roots, ambipolar_select, AMBIPOLAR_OK, ROOT_ION, &
        ROOT_UNSTABLE, ROOT_ELECTRON
    use test_dk_ambipolar_cubic, only: cubic_current_t, c3, e1
    use milca_dk_mono, only: mono_coefficients_t, mono_coefficients_3d, MONO_OK
    use milca_dk_collop, only: collop_species_t, collop_make_grid, COLLOP_OK, COLLOP_LORENTZ
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_icnts
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_dk_surface_device, only: dk_surface_geometry, DKS_OK
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), qe = 1.602176634e-19_dp, &
        eps0 = 8.8541878128e-12_dp, me = 9.1093837015e-31_dp, mp = 1.67262192369e-27_dp
    ! Synthetic surface: b = 1 - 0.12 cos(theta) - 0.04 cos(theta - 3 zeta)
    ! + 0.02 sin(2 theta - 3 zeta), B0 = 1 T, G = 6 T m, I = 0.3 T m, iota = 1.25.
    real(dp), parameter :: b0 = 1, g_cov = 6, i_cov = 0.3_dp, iota = 1.25_dp, &
        psi_r = 0.25_dp
    integer, parameter :: nt = 15, nz = 11, nper = 3, n_leg = 24
    real(dp) :: e2, e3
    character(32) :: check
    logical :: ok
    call get_command_argument(1, check)
    select case (trim(check))
    case ('cubic'); ok = cubic()
    case ('pair'); ok = pair()
    case ('convolution'); ok = convolution()
    case ('slope'); ok = slope()
    case ('icnts'); ok = icnts()
    case default
        error stop 'unknown ambipolar check'
    end select
    if (.not. ok) error stop 1
contains

    !> Three roots of a cubic current: kinds, accuracy, and selection of the
    !> stable root with the lower potential, whose difference is the exact
    !> integral of the cubic between the stable roots.
    logical function cubic() result(ok)
        type(ambipolar_root_t), allocatable :: roots(:)
        real(dp), allocatable :: er(:), current(:), slope(:)
        real(dp) :: potential(3), exact
        type(cubic_current_t) :: cubic_field
        integer :: i, status, selected
        e2 = 1e3_dp; e3 = 8e3_dp
        cubic_field = cubic_current_t(e2, e3)
        call ambipolar_roots(cubic_field, [(-15e3_dp + 2.5e3_dp*i, i=0, 12)], 1e-6_dp, &
            roots, er, current, slope, status)
        ok = status == AMBIPOLAR_OK .and. size(roots) == 3
        if (.not. ok) then
            print *, 'cubic: status', status, 'roots', size(roots)
            return
        end if
        ok = all(roots%kind == [ROOT_ION, ROOT_UNSTABLE, ROOT_ELECTRON])
        ok = ok .and. small('roots', maxval(abs(roots%er - [e1, e2, e3])), 1.0_dp, 1e-6_dp)
        call ambipolar_select(roots, er, current, slope, selected, potential, status)
        exact = antiderivative(e3) - antiderivative(e1)
        ok = ok .and. status == AMBIPOLAR_OK
        ok = ok .and. small('equal-area integral', abs(potential(3) - exact), abs(exact), &
            1e-12_dp)
        ! e2 lies nearer to e1 than the midpoint, so the integral is negative
        ! and the electron root has the lower potential.
        ok = ok .and. exact < 0 .and. selected == 3
        print '(a,3es14.6,a,i2,a,es12.4)', 'cubic roots', roots%er, ' selected', selected, &
            ' area', potential(3)
    end function cubic

    !> Two roots 600 V/m apart between scan points 2.5 kV/m apart, where J has
    !> equal signs: found by bisecting where |J| dips towards zero, with the
    !> same kinds. With the slope withheld (NaN, as at E_r = 0 of a surface),
    !> the roots and kinds follow from bisection and the bracket signs.
    logical function pair() result(ok)
        type(ambipolar_root_t), allocatable :: roots(:)
        real(dp), allocatable :: er(:), current(:), slope(:)
        integer :: i, status, pass
        type(cubic_current_t) :: pair_field
        e2 = 1e3_dp; e3 = 1.6e3_dp
        ok = .true.
        do pass = 1, 2
            pair_field = cubic_current_t(e2, e3, pass == 2)
            call ambipolar_roots(pair_field, [(-15e3_dp + 2.5e3_dp*i, i=0, 12)], 1e-6_dp, &
                roots, er, current, slope, status)
            ok = ok .and. status == AMBIPOLAR_OK .and. size(roots) == 3
            if (.not. ok) then
                print *, 'pair: pass', pass, 'status', status, 'roots', size(roots)
                return
            end if
            ok = ok .and. all(roots%kind == [ROOT_ION, ROOT_UNSTABLE, ROOT_ELECTRON])
            ok = ok .and. small('pair roots', maxval(abs(roots%er - [e1, e2, e3])), 1.0_dp, &
                1e-5_dp)
            print '(a,i2,a,3es14.6,a,i4)', 'pass', pass, ' roots', roots%er, ' points', size(er)
        end do
    end function pair

    real(dp) function antiderivative(x)
        real(dp), intent(in) :: x
        antiderivative = c3*(x**4/4 - (e1 + e2 + e3)*x**3/3 &
            + (e1*e2 + e1*e3 + e2*e3)*x**2/2 - e1*e2*e3*x)
    end function antiderivative

    !> Radial particle fluxes of ambipolar_current (energy-coupled Lorentz
    !> solver, SI flux leaves) against the energy convolution of Beidler et
    !> al. (2011), Eq. (4), of mono_coefficients_3d with the deflection
    !> frequency of their p. 2 written out here, at E_r = 0 and E_r = 3 kV/m.
    logical function convolution() result(ok)
        type(ambipolar_surface_t) :: s
        type(ambipolar_point_t) :: p
        real(dp) :: expected(2), er, part(2, 3), largest
        integer :: k, status
        call synthetic_surface(s, ok)
        if (.not. ok) return
        do k = 0, 1
            er = 3e3_dp*k
            call ambipolar_current(s, er, p, status)
            ok = ok .and. status == AMBIPOLAR_OK
            if (.not. ok) return
            call convolved_fluxes(s, er, part, ok)
            if (.not. ok) return
            expected = sum(part, 2)
            print '(a,f8.1,a,2es16.8,a,2es16.8)', 'E_r', er, ' Gamma', p%gamma_r, &
                ' convolution', expected
            ok = ok .and. small('electron flux', abs(p%gamma_r(1) - expected(1)), &
                abs(expected(1)), 1e-4_dp)
            ok = ok .and. small('ion flux', abs(p%gamma_r(2) - expected(2)), &
                abs(expected(2)), 1e-4_dp)
            print '(a,6es14.6)', 'parts      ', p%gamma_part
            print '(a,6es14.6)', 'convolution', part
            largest = maxval(abs(part))
            ok = small('parts of the drives', maxval(abs(p%gamma_part - part)), largest, 1e-4_dp)
            ok = ok .and. small('sum of Gamma', maxval(abs(sum(p%gamma_part, 2) - p%gamma_r)), &
                largest, 1e-12_dp)
            ok = ok .and. small('sum of Q', maxval(abs(sum(p%q_part, 2) - p%q_r)), &
                maxval(abs(p%q_part)), 1e-12_dp)
            if (.not. ok) return
        end do
    end function convolution

    !> dJ/dE_r of ambipolar_current against a central difference.
    logical function slope() result(ok)
        type(ambipolar_surface_t) :: s
        type(ambipolar_point_t) :: p, plus, minus
        real(dp), parameter :: er = 2e3_dp, h = 1.0_dp
        integer :: st(3)
        call synthetic_surface(s, ok)
        if (.not. ok) return
        call ambipolar_current(s, er, p, st(1))
        call ambipolar_current(s, er + h, plus, st(2))
        call ambipolar_current(s, er - h, minus, st(3))
        ok = all(st == AMBIPOLAR_OK)
        if (.not. ok) return
        print '(a,2es16.8)', 'slope, difference', p%slope, (plus%current - minus%current)/(2*h)
        ok = small('dJ/dE_r', abs(p%slope - (plus%current - minus%current)/(2*h)), &
            abs(p%slope), 1e-6_dp)
    end function slope

    !> D11* without electric field on the W7-X standard surface rho = 0.5 of
    !> the ICNTS benchmark (file w7x-sc1.bc of the SFINCS repository with a
    !> uniform mode table, path as second argument) inside the published code
    !> spread of Beidler et al. (2011), Fig. 17, widened by three digitisation
    !> standard deviations (benchmarks/ambipolar-w7x/icnts_fig17).
    logical function icnts() result(ok)
        integer, parameter :: np = 11
        real(dp), parameter :: nustar(np) = [6.379288367e-05_dp, 1.933454946e-4_dp, &
            6.411231098e-4_dp, 1.888972331e-3_dp, 6.326614416e-3_dp, 1.860878441e-2_dp, &
            6.295093271e-2_dp, 0.185160697_dp, 0.6263729174_dp, 1.106933357_dp, &
            1.879560888_dp]
        real(dp), parameter :: hi(np) = [6.231717858_dp, 2.013603076_dp, 0.6506387869_dp, &
            0.3167551239_dp, 0.1864675722_dp, 0.1864675722_dp, 0.2726435657_dp, &
            0.3500600734_dp, 0.5946520384_dp, 0.8522579524_dp, 1.521951665_dp]
        real(dp), parameter :: hi_sigma(np) = [0.1875862933_dp, 0.06056400338_dp, &
            0.01956107373_dp, 0.009522318575_dp, 0.005605836513_dp, 0.005605836513_dp, &
            0.00819626014_dp, 0.0105235509_dp, 0.01787754071_dp, 0.02562440069_dp, &
            0.04576986445_dp]
        real(dp), parameter :: lo(np) = [4.480487924_dp, 1.419082383_dp, 0.5489436522_dp, &
            0.2593497224_dp, 0.1250050603_dp, 0.1526741304_dp, 0.1979952059_dp, &
            0.2593497224_dp, 0.4494588188_dp, 0.6704488169_dp, 1.00009522_dp]
        real(dp), parameter :: lo_sigma(np) = [0.1348337695_dp, 0.04267489585_dp, &
            0.01650313715_dp, 0.007796638349_dp, 0.003758394687_dp, 0.004590064843_dp, &
            0.005952342583_dp, 0.007796638349_dp, 0.01351191681_dp, 0.02015678334_dp, &
            0.03007088287_dp]
        type(boozer_file_t) :: eq
        type(boozer_surface_t) :: surf
        type(mono_coefficients_t) :: c
        real(dp), allocatable :: b(:, :)
        real(dp) :: bmean, q, ig, kappa, psi, d11_star, nu, omega, unused
        real(dp), parameter :: s = 0.25008_dp
        character(1024) :: path
        integer :: k, status
        logical :: inside
        call get_command_argument(2, path)
        call load_boozer_file(trim(path), eq, status)
        ok = status == BOOZER_OK
        if (.not. ok) return
        call boozer_surface(eq, s, surf, status)
        call dk_surface_geometry(surf, 31, 31, b, bmean, q, ig, kappa, status)
        ok = status == DKS_OK
        if (.not. ok) return
        psi = surf%psi_prime*2*sqrt(s)/eq%d%a
        do k = 1, np
            call dk_ambipolar_icnts(0.0_dp, nustar(k), 0.0_dp, surf%g_cov, surf%i_cov, &
                abs(surf%iota), bmean, eq%d%R, psi, surf%iota, unused, nu, omega)
            call mono_coefficients_3d(b, eq%d%nper, q, ig, kappa, nu, 100, c, status)
            ok = ok .and. status == MONO_OK
            call dk_ambipolar_icnts(c%d11, nustar(k), 0.0_dp, surf%g_cov, surf%i_cov, &
                abs(surf%iota), bmean, eq%d%R, psi, surf%iota, d11_star, nu, omega)
            inside = d11_star >= lo(k) - 3*lo_sigma(k) .and. d11_star <= hi(k) + 3*hi_sigma(k)
            print '(a,es11.3,a,es12.4,a,2es12.4,l3)', 'nu*', nustar(k), ' D11*', d11_star, &
                ' published', lo(k), hi(k), inside
            ok = ok .and. inside
        end do
    end function icnts

    subroutine synthetic_surface(s, ok)
        type(ambipolar_surface_t), intent(out) :: s
        logical, intent(out) :: ok
        real(dp) :: theta, zeta
        integer :: i, j, status
        allocate (s%b(nt, nz))
        do j = 1, nz
            zeta = 2*pi*(j - 1)/(nz*nper)
            do i = 1, nt
                theta = 2*pi*(i - 1)/nt
                s%b(i, j) = 1 - 0.12_dp*cos(theta) - 0.04_dp*cos(theta - nper*zeta) &
                    + 0.02_dp*sin(2*theta - nper*zeta)
            end do
        end do
        s%nper = nper
        s%n_leg = n_leg
        s%model = COLLOP_LORENTZ
        s%q = 1/iota
        s%i_over_g = i_cov/g_cov
        s%kappa = iota*b0/(g_cov + iota*i_cov)
        s%psi_r = psi_r
        s%species = [collop_species_t(me, -1.0_dp, 2e19_dp, 800*qe), &
            collop_species_t(mp, 1.0_dp, 2e19_dp, 600*qe)]
        s%lnlambda = reshape([17.0_dp, 17.0_dp, 17.0_dp, 17.0_dp], [2, 2])
        s%dln_n = [-2.0_dp, -2.0_dp]
        s%dln_t = [-3.0_dp, -2.5_dp]
        call collop_make_grid(6.0_dp, 16, 6, s%grid, status)
        ok = status == COLLOP_OK
    end subroutine synthetic_surface

    !> Gamma_r = -n (2/sqrt(pi)) int sqrt(K) exp(-K) D(K) (A1 + K A2) dK with
    !> A1 = n'/n - Z e E_r/T - (3/2) T'/T, A2 = T'/T, D = (G m/(iota Z e B0))^2
    !> v^3 d11/psi_r^2, d11 of mono_coefficients_3d at nu = nu_D(v)/v and
    !> electric parameter Phi' G/((G + iota I) v), Phi' = -E_r/psi_r.
    !> part(species, drive): the terms of n', T' and E_r in A1 and A2, each alone.
    subroutine convolved_fluxes(s, er, part, ok)
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: er
        real(dp), intent(out) :: part(2, 3)
        logical, intent(out) :: ok
        integer, parameter :: panels = 12, points = 10
        real(dp) :: xg(points), wg(points), x, w, v, vt, nu, d11, cs, rate
        type(mono_coefficients_t) :: c
        integer :: a, k, i, status
        call gauss_legendre(points, xg, wg)
        rate = -er/psi_r*g_cov/(g_cov + iota*i_cov)
        part = 0
        ok = .true.
        do a = 1, 2
            associate (sp => s%species(a))
                vt = sqrt(2*sp%t/sp%m)
                cs = g_cov*sp%m/(iota*sp%z*qe*b0)
                do k = 1, panels
                    do i = 1, points
                        x = 0.5_dp*(k - 1 + (xg(i) + 1)/2)
                        w = 0.25_dp*wg(i)
                        v = vt*x
                        nu = deflection(s, a, v)/v
                        call mono_coefficients_3d(s%b, nper, s%q, s%i_over_g, s%kappa, nu, &
                            s%n_leg, c, status, omega_e=rate/v)
                        ok = status == MONO_OK
                        if (.not. ok) return
                        d11 = cs**2*v**3*c%d11/psi_r**2
                        part(a, :) = part(a, :) - sp%n*4/sqrt(pi)*w*x**2*exp(-x*x)*d11 &
                            *[s%dln_n(a), (x*x - 1.5_dp)*s%dln_t(a), -sp%z*qe*er/sp%t]
                    end do
                end do
            end associate
        end do
    end subroutine convolved_fluxes

    !> nu_D of species a at speed v off all species, Beidler et al. (2011)
    !> p. 2: nu0 [erf(y)(1 - 1/(2 y^2)) + exp(-y^2)/(sqrt(pi) y)], y^2 =
    !> m_b v^2/(2 T_b), nu0 = n_b (q_a q_b)^2 ln(Lambda)/(4 pi eps0^2 m_a^2 v^3).
    real(dp) function deflection(s, a, v) result(nu)
        type(ambipolar_surface_t), intent(in) :: s
        integer, intent(in) :: a
        real(dp), intent(in) :: v
        real(dp) :: y
        integer :: b
        nu = 0
        do b = 1, 2
            y = v*sqrt(s%species(b)%m/(2*s%species(b)%t))
            nu = nu + s%species(b)%n*(s%species(a)%z*s%species(b)%z*qe**2)**2 &
                *s%lnlambda(a, b)/(4*pi*eps0**2*s%species(a)%m**2*v**3) &
                *(erf(y)*(1 - 1/(2*y*y)) + exp(-y*y)/(sqrt(pi)*y))
        end do
    end function deflection

    logical function small(name, error, scale, tolerance) result(ok)
        character(*), intent(in) :: name
        real(dp), intent(in) :: error, scale, tolerance
        ok = error <= tolerance*max(scale, tiny(1.0_dp))
        if (.not. ok) print '(a,a,es12.4,a,es12.4)', name, ': relative error', &
            error/max(scale, tiny(1.0_dp)), ' > ', tolerance
    end function small
end program test_dk_ambipolar
