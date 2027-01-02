program test_bootstrap_current
    ! formula: <j . B> of the quasi-symmetric Redl formula against simsopt (MIT,
    !     https://github.com/hiddenSymmetries/simsopt, j_dot_B_Redl).
    ! conductivity: over that of Spitzer against calculate_L33 of TORAX (Apache-2.0,
    !     https://github.com/google-deepmind/torax, neoclassical/formulas/redl.py).
    ! average: surface averages and trapped fraction of B = b0 (1 + e cos theta) with
    !     Jacobian ~ 1 + w cos theta against adaptive quadrature (SciPy).
    ! chart: the averages of the same field from a flux chart, its formula in a left-handed
    !     chart, and k . grad p = c dp/ds of the vector k.
    ! extremum: largest value of B = 1 + 0.1 cos(theta - k phi) between grid points, k = 0, 1,
    !     and of a single peak.
    ! label: flux coordinates of points of a three-dimensional chart.
    ! current: tokamak with the enclosed current of a prescribed <j . B>. Ampere's law
    !     on the solved field returns the prescribed <j . B>.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_polynomial, only: lagrange_deriv_weights
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_spline_fourier_map
    use milca_spline_fourier_trust, only: sf_trust_solve
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t, &
        TR_CONVERGED
    use milca_flux_chart, only: flux_point_t
    use milca_bootstrap_leaves, only: bootstrap_conductivity
    use milca_flux_label, only: flux_label_t, flux_label_build
    use ideal_flux_charts, only: circle_t, rippled_t
    use milca_bootstrap_current
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4e-7_dp*pi
    character(16) :: case
    call get_command_argument(1, case)
    select case (case)
    case ('formula')
        call formula()
    case ('share')
        call share()
    case ('conductivity')
        call conductivity()
    case ('average')
        call average()
    case ('chart')
        call chart()
    case ('label')
        call label()
    case ('extremum')
        call ridge()
    case ('current')
        call current()
    case default
        error stop 'usage: test_bootstrap_current formula|share|conductivity|average|chart|label|extremum|current'
    end select
contains
    subroutine formula()
        ! Rows: s = 0.1, 0.5, 0.9. Columns: Z = 1 and 1.8 on a quasi-axisymmetric field,
        ! a quasi-helical field, collisional plasma with Z = 2.5.
        real(dp), parameter :: expected(3, 4) = reshape([ &
            4.157866526147e+06_dp, 7.477131805117e+06_dp, 2.925687964767e+06_dp, &
            4.139648458308e+06_dp, 7.013857126905e+06_dp, 2.203014333669e+06_dp, &
            3.640908285019e+05_dp, 7.973344040669e+05_dp, 7.855159168768e+05_dp, &
            4.396551199378e+01_dp, 3.475397397332e+01_dp, 1.145118066402e+00_dp], [3, 4])
        real(dp), parameter :: z(4) = [1.0_dp, 1.8_dp, 1.0_dp, 2.5_dp], &
            scale(4) = [1.0_dp, 1.0_dp, 1.0_dp, 0.02_dp], g(3) = [60.0_dp, 61.0_dp, 62.0_dp]
        integer, parameter :: helicity(4) = [0, 0, -1, 0], nfp(4) = [2, 2, 4, 2]
        type(bootstrap_surface_t) :: o(3)
        type(bootstrap_plasma_t) :: plasma
        real(dp) :: jb(3)
        integer :: c
        o%s = [0.1_dp, 0.5_dp, 0.9_dp]; o%psi_s = 8.5_dp; o%g = g
        o%iota = [0.42_dp, 0.43_dp, 0.45_dp]
        o%inverse = [10.0_dp, 10.2_dp, 10.4_dp]/g
        o%eps = [0.05_dp, 0.1_dp, 0.15_dp]; o%trapped = [0.3_dp, 0.45_dp, 0.55_dp]
        do c = 1, 4
            plasma = bootstrap_plasma_t(4.13e20_dp*[1, 0, 0, 0, 0, -1], &
                scale(c)*12e3_dp*[1, -1], scale(c)*9.6e3_dp*[1.0_dp, -0.9_dp], z(c), helicity(c))
            jb = bootstrap_parallel(o, plasma, nfp(c))
            print '(a,i2,3es20.12)', 'formula ', c, jb
            if (any(abs(jb/expected(:, c) - 1) > 1e-11_dp)) error stop 'formula'
        end do
    end subroutine formula

    subroutine share()
        ! With uniform temperatures only the slope of the whole pressure drives the current, whether it
        ! comes from n_e or from n_i/n_e. So the current over that slope does not change when fast ions
        ! take the place of some thermal ones. The collisionalities do not contain n_i/n_e.
        type(bootstrap_surface_t) :: o
        type(bootstrap_plasma_t) :: plasma
        real(dp), parameter :: n = 4e19_dp, te = 2e3_dp, ti = 3e3_dp, unit = 1.602176634e-19_dp
        real(dp) :: s, plain, diluted, slope, jb
        o%s = 0.3_dp; o%psi_s = 0.5_dp; o%iota = 0.6_dp; o%g = 3; o%inverse = 0.5_dp; o%eps = 0.15_dp
        o%trapped = 0.5_dp; o%b2 = 4
        plasma%knots = [0.0_dp, 1.0_dp]; plasma%z = 1.5_dp; plasma%ions = 0.8_dp
        plasma%values = reshape([n, n/2, te, te, ti, ti], [2, 3])
        plasma%slopes = reshape([-n/2, -n/2, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [2, 3])
        plain = bootstrap_ratio(o, plasma, 1)
        ! n_i/n_e = 0.5 + 0.3 s
        plasma%ion_share = [0.5_dp, 0.8_dp]; plasma%ion_slopes = [0.3_dp, 0.3_dp]
        diluted = bootstrap_ratio(o, plasma, 1)
        s = o%s; jb = bootstrap_parallel(o, plasma, 1)
        slope = unit*(-n/2*(te + (0.5_dp + 0.3_dp*s)*ti) + n*(1 - s/2)*0.3_dp*ti)
        print '(a, 3es20.12)', 'share ', plain, diluted, jb/(o%b2*slope)
        if (abs(diluted/plain - 1) > 1e-12_dp) error stop 'share: coefficient'
        if (abs(jb/(o%b2*slope)/plain - 1) > 1e-12_dp) error stop 'share: current'
    end subroutine share

    subroutine conductivity()
        ! trapped fraction, collisionality, effective charge
        real(dp), parameter :: ft(3) = [0.3_dp, 0.6_dp, 0.8_dp], nue(3) = [0.05_dp, 0.5_dp, 10.0_dp], &
            z(3) = [1.0_dp, 1.8_dp, 2.5_dp], expected(3) = [6.961584808316604e-1_dp, &
            5.356042382502201e-1_dp, 7.972705897091211e-1_dp]
        real(dp) :: ratio(3)
        call bootstrap_conductivity(ft, nue, z, sqrt(z - 1), ratio)
        print '(a,3es22.14)', 'conductivity ', ratio
        if (any(abs(ratio/expected - 1) > 1.0e-13_dp)) error stop 'conductivity'
    end subroutine conductivity

    subroutine average()
        ! |B| = b0 (1 + e cos theta) and Jacobian ~ 1 + w cos theta, e and w linear in rho.
        real(dp), parameter :: e_last = 0.2_dp, w_last = 0.3_dp
        real(dp), parameter :: inverse = 0.9896896369201713_dp, trapped = 0.5194014339356493_dp
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        type(bootstrap_surface_t), allocatable :: o(:)
        real(dp) :: boundary(4, 0:0, 0:1), major, tilt, b0, e, w
        integer :: status, r, k
        profile%iota = [0.0_dp]; profile%pressure = [0.0_dp]
        call sf_map_init(map, 1, 12, 0, 4, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= SF_OK) error stop 'average: resolution'
        major = map%rho(map%nrad)/w_last; tilt = e_last/map%rho(map%nrad)
        call sf_map_set_profiles(map, profile, 2.0_dp)
        boundary = 0
        boundary(1, 0, 0) = major; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 0, status)
        if (status == SF_OK) call sf_map_initial(map, [major], [0.0_dp], status)
        if (status /= SF_OK) error stop 'average: map'
        do k = 1, map%nmode
            map%y(1, k, SF_LAMBDA) = merge(tilt, 0.0_dp, map%m(k) == 1)
        end do
        b0 = 2/pi
        call bootstrap_surfaces(map, o, status)
        if (status /= 0) error stop 'average: status'
        do r = 1, map%nrad
            e = tilt*map%rho(r); w = map%rho(r)/major
            if (abs(o(r)%b2/b0**2/(1 + e**2/2 + e*w) - 1) > 1e-12_dp) error stop 'average: B^2'
            if (abs(o(r)%g/(b0*major*(1 + e*w/2)) - 1) > 1e-12_dp) error stop 'average: G'
            if (abs(o(r)%psi_s*pi - 1) > 1e-12_dp) error stop 'average: flux'
            if (abs(o(r)%eps/e - 1) > 1e-4_dp) error stop 'average: eps'
        end do
        associate (l => o(map%nrad))
            print '(a,2f14.10)', 'average: trapped fraction ', l%trapped, trapped
            if (abs(l%inverse*b0/inverse - 1) > 1e-10_dp) error stop 'average: 1/B'
            if (abs(l%trapped/trapped - 1) > 1e-4_dp) error stop 'average: trapped'
        end associate
    end subroutine average

    subroutine chart()
        real(dp), parameter :: rho(2) = [0.5_dp, 1.0_dp], unit = 2.0_dp
        real(dp), parameter :: inverse = 0.9896896369201713_dp, trapped = 0.5194014339356493_dp
        type(circle_t) :: eq
        type(flux_point_t) :: point
        type(bootstrap_surface_t), allocatable :: o(:), mirror(:)
        type(bootstrap_plasma_t) :: plasma
        type(bootstrap_field_t) :: field
        real(dp) :: e, w, grad(3), slope
        integer :: status, r
        eq%major = 1/0.3_dp; eq%tilt = 0.2_dp
        call bootstrap_chart_surfaces(eq, 1, unit, rho, 33, 1, o, status)
        if (status /= 0) error stop 'chart: status'
        do r = 1, 2
            e = eq%tilt*rho(r); w = rho(r)/eq%major
            if (abs(o(r)%b2/unit**2/(1 + e**2/2 + e*w) - 1) > 1e-12_dp) error stop 'chart: B^2'
            if (abs(o(r)%g/(unit*eq%major*(1 + e*w/2)) - 1) > 1e-12_dp) error stop 'chart: G'
            if (abs(o(r)%psi_s/(unit/2) - 1) > 1e-12_dp) error stop 'chart: flux'
        end do
        if (abs(o(2)%inverse*unit/inverse - 1) > 1e-10_dp) error stop 'chart: 1/B'
        if (abs(o(2)%trapped/trapped - 1) > 1e-4_dp) error stop 'chart: trapped'
        eq%iota = 0.4_dp
        plasma = bootstrap_plasma_t(1e20_dp*[1.0_dp, -0.5_dp], 4e3_dp*[1.0_dp, -0.9_dp], &
            3e3_dp*[1.0_dp, -0.8_dp], 1.5_dp, 0)
        call bootstrap_chart_surfaces(eq, 1, unit, rho, 33, 1, o, status)
        eq%side = -1
        call bootstrap_chart_surfaces(eq, 1, unit, rho, 33, 1, mirror, status)
        if (.not. any(abs(o%i) > 0.1_dp)) error stop 'chart: I'
        if (any(abs(bootstrap_parallel(mirror, plasma, 1)/bootstrap_parallel(o, plasma, 1) - 1) &
            > 1e-12_dp)) error stop 'chart: handedness'
        plasma%electron = [1e-13_dp, -1e-13_dp]; plasma%ion = plasma%electron
        if (.not. all(abs(bootstrap_parallel(o, plasma, 1)) < 1)) error stop 'chart: cold plasma'
        plasma%electron = 4e3_dp*[1.0_dp, -0.9_dp]; plasma%ion = 3e3_dp*[1.0_dp, -0.8_dp]
        ! dp/ds at s = 1/4 from the product rule
        slope = 1.602176634e-19_dp*1e20_dp*(-0.5_dp*(4e3_dp*0.775_dp + 3e3_dp*0.8_dp/1.5_dp) &
            + 0.875_dp*(-3.6e3_dp - 2.4e3_dp/1.5_dp))
        call eq%evaluate(rho(1), 0.7_dp, 0.3_dp, point)
        grad = [cos(0.7_dp)*cos(0.3_dp), cos(0.7_dp)*sin(0.3_dp), sin(0.7_dp)]
        grad = slope*2*rho(1)*grad
        e = dot_product(bootstrap_vector(bootstrap_ratio(mirror(1), plasma, 1), rho(1), point%xu), grad)
        e = e*mirror(1)%b2/bootstrap_parallel(o(1), plasma, 1)
        print '(a,2es10.2)', 'chart: error of <j . B> from k ', e - 1
        if (abs(e - 1) > 1e-12_dp) error stop 'chart: k'
        ! The same vector from the position of the point. The table of the ratio has 200 intervals.
        call bootstrap_field_build(eq, 1, unit, plasma, field, status)
        if (status /= 0) error stop 'chart: field'
        grad = bootstrap_vector(bootstrap_ratio(mirror(1), plasma, 1), rho(1), point%xu)
        grad = [grad(1)*cos(0.3_dp) + grad(2)*sin(0.3_dp), grad(2)*cos(0.3_dp) - grad(1)*sin(0.3_dp), grad(3)]
        e = maxval(abs(field%at([norm2(point%x(:2)), point%x(3), 0.3_dp]) - grad))/norm2(grad)
        print '(a,es10.2)', 'chart: error of k at a point ', e
        if (e > 1e-5_dp) error stop 'chart: k at a point'
        if (any(field%at([eq%major + 1.1_dp, 0.0_dp, 0.3_dp]) /= 0)) error stop 'chart: k outside'
    end subroutine chart

    subroutine label()
        ! Points of a three-dimensional chart and one outside its edge
        type(rippled_t) :: eq
        type(flux_label_t) :: labels
        type(flux_point_t) :: p, q
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: u(3), v(3), w(3), x(3), g(3), miss, error
        integer :: i, j
        call flux_label_build(eq, 2, labels)
        error = 0
        do i = 1, 200
            u = [modulo(0.618_dp*i, 1.0_dp), 2*pi*modulo(0.414_dp*i, 1.0_dp), 2*pi*modulo(0.732_dp*i, 1.0_dp)]
            call eq%evaluate(u(1), u(2), u(3), p)
            call labels%find(p%x, v, q, miss)
            error = max(error, abs(v(1) - u(1)), u(1)*abs(sin((v(2) - u(2))/2)), abs(sin((v(3) - u(3))/2)))
        end do
        print '(a,es10.2)', 'label: error of rho, theta, zeta ', error
        if (error > 1e-10_dp) error stop 'label: inside'
        call eq%evaluate(1.0_dp, 0.8_dp, 0.5_dp, p)
        u = [p%xu(2, 2)*p%xu(3, 3) - p%xu(3, 2)*p%xu(2, 3), p%xu(3, 2)*p%xu(1, 3) - p%xu(1, 2)*p%xu(3, 3), &
            p%xu(1, 2)*p%xu(2, 3) - p%xu(2, 2)*p%xu(1, 3)]
        call labels%find(p%x - 0.05_dp*u/norm2(u), v, q, miss)
        print '(a,2es24.16)', 'label: outside ', miss, v(1)
        if (miss < 0.049_dp .or. v(1) < 1 - 1e-12_dp) error stop 'label: outside'
        ! grad p against differences of rho between points h to each side in (R, phi, Z)
        call eq%evaluate(0.6_dp, 0.8_dp, 0.5_dp, p)
        x = [norm2(p%x(:2)), p%x(3), atan2(p%x(2), p%x(1))]
        do i = 1, 3
            do j = 1, 2
                w = 0; w(i) = h*(3 - 2*j)
                w = p%x + [w(1)*cos(x(3)) - w(2)*sin(x(3)), w(1)*sin(x(3)) + w(2)*cos(x(3)), w(3)]
                call labels%find(w, v, q, miss)
                u(j) = v(1)
            end do
            g(i) = p%pp*(u(1) - u(2))/(2*h)
        end do
        error = norm2(labels%pressure_gradient(x) - g)/norm2(g)
        print '(a,es10.2)', 'label: error of grad p ', error
        if (.not. error < 1e-6_dp) error stop 'label: grad p'
        x(1) = x(1) + 5
        if (any(labels%pressure_gradient(x) /= 0)) error stop 'label: grad p outside'
    end subroutine label

    subroutine ridge()
        ! The quadratic leaves 0.1 t**2 h**2/8 per angle, h = 2 pi/33, at the distance
        ! t <= h/2 from the grid point: at most 4.1e-6. Adding the two parabolas of a ridge
        ! gives 8e-5.
        integer, parameter :: n = 33
        real(dp) :: b(n, n), error
        integer :: i, j, k
        do k = 0, 2
            do j = 1, n
                do i = 1, n
                    associate (t => 2*pi*i/n - 0.09_dp, p => 2*pi*j/n - 0.05_dp)
                        b(i, j) = 1 + 0.1_dp*merge(cos(t)*cos(p), cos(t - k*p), k == 2)
                    end associate
                end do
            end do
            error = extremum(b, maxloc(b)) - 1.1_dp
            print '(a,i2,es10.2)', 'extremum: case, error ', k, error
            if (abs(error) > 8.2e-6_dp) error stop 'extremum'
        end do
    end subroutine ridge

    subroutine current()
        ! <j . B> = j0 (1 - s/2) <B^2>, peak beta 4 %. The error in the inner
        ! elements falls from 1.5e-4 to 3e-5 with 16 elements.
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        type(trust_region_options_t) :: options
        type(trust_region_result_t) :: result
        type(bootstrap_surface_t), allocatable :: o(:)
        real(dp), allocatable :: jb(:), knots(:), values(:), slopes(:), old(:)
        real(dp) :: boundary(4, 0:0, 0:1), d(8), di, dg, measured, error
        integer :: status, pass, k, e, g
        profile%iota = [0.4_dp]; profile%pressure = 0.02_dp*[1, -1]
        call sf_map_init(map, 1, 8, 0, 8, 5, 0, 0, 0, status, harmonic=.true.)
        if (status /= SF_OK) error stop 'current: resolution'
        call sf_map_set_profiles(map, profile, pi)
        boundary = 0
        boundary(1, 0, 0) = 3; boundary(1, 0, 1) = 1; boundary(4, 0, 1) = 1
        call sf_map_set_boundary(map, boundary, 0, status)
        if (status == SF_OK) call sf_map_initial(map, [3.0_dp], [0.0_dp], status)
        if (status /= SF_OK) error stop 'current: map'
        allocate (map%current_target(map%nrad))
        do k = 1, map%nrad
            map%current_target(k) = 6e5_dp*map%rho(k)**2
        end do
        options%gradient_tolerance = 1e-10_dp; options%max_iterations = 200
        do pass = 1, 30
            call sf_trust_solve(map, options=options, result=result, status=status)
            if (status /= SF_OK .or. result%status /= TR_CONVERGED) error stop 'current: solve'
            call bootstrap_surfaces(map, o, status)
            if (status /= 0) error stop 'current: status'
            jb = 3e5_dp*(1 - o%s/2)*o%b2
            call bootstrap_enclosed(map, o, jb, knots, values, slopes)
            error = 1
            if (allocated(old)) error = maxval(abs(values - old))/maxval(abs(values))
            if (error < 1e-9_dp) exit
            old = values
            map%current_target = values(2:map%nrad + 1)
        end do
        if (error > 1e-9_dp) error stop 'current: no fixed point'
        ! mu0 <j . B> = (G dI/dpsi - I dG/dpsi) <B^2>/(G + iota I)
        error = 0
        do e = 2, map%nelem - 1
            k = (e - 1)*map%ngauss
            do g = 1, map%ngauss
                call lagrange_deriv_weights(map%ngauss, o(k + g)%s, o(k + 1:k + map%ngauss)%s, d)
                associate (u => o(k + g), all => o(k + 1:k + map%ngauss))
                    di = dot_product(d, all%i)/u%psi_s; dg = dot_product(d, all%g)/u%psi_s
                    measured = (u%g*di - u%i*dg)*u%b2/(u%g + u%iota*u%i)/mu0
                    error = max(error, abs(measured/jb(k + g) - 1))
                end associate
            end do
        end do
        print '(a,i3,2es12.4)', 'current: passes, edge current (A), largest error ', pass, &
            values(size(values)), error
        if (error > 3e-4_dp) error stop 'current: Ampere'
    end subroutine current
end program test_bootstrap_current
