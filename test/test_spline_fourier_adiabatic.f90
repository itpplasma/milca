program test_spline_fourier_adiabatic
    ! Adiabatic pressure p(s) = K(s)/V'(s)^gamma in the spline-Fourier map
    ! (docs/spline-fourier-map.md#adiabatic-pressure):
    ! - gradient and exact band Hessian against central finite differences at
    !   gamma = 5/3, gamma = 1 (isothermal) and gamma = 1 + 1e-7;
    ! - positive-semidefinite stiffening of the Hessian over frozen pressure;
    ! - fixed-pressure equilibrium equivalence: with K = p* V'*^gamma at a solved
    !   fixed-pressure state, the adiabatic gradient vanishes there, and Newton
    !   from the cold start recovers the same equilibrium and pressure profile;
    ! - prescribed current (Legendre transform W_I) with adiabatic pressure;
    ! - trust-region solve (sf_trust_solve) and mass-continuation tangent
    !   (sf_trust_tangent) against finite differences of the solved state.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortopt_trust_region, only: trust_region_options_t, trust_region_result_t
    use milca_toroidal_profile, only: toroidal_profile_t
    use milca_spline_fourier_map, only: sf_map_t, sf_map_report_t, sf_map_init, &
        sf_map_set_profiles, sf_map_set_adiabatic, sf_map_adiabatic_pressure, &
        sf_map_set_boundary, sf_map_initial, sf_map_energy, sf_map_hessian, &
        sf_map_solve, sf_map_integrals, sf_map_dof, sf_map_border_width, &
        SF_OK, SF_R, SF_Z, SF_LAMBDA
    use milca_spline_fourier_trust, only: sf_trust_solve, sf_trust_tangent
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)

    call test_derivatives_and_equivalence(5.0_dp/3)
    call test_derivatives_and_equivalence(1.0_dp)
    call test_derivatives_and_equivalence(1.0_dp + 1.0e-7_dp)
    call test_prescribed_current_and_trust()
    print '(a)', 'PASS spline_fourier_adiabatic'
contains

    subroutine rotating_ellipse(map, profile, p0)
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t), intent(out) :: profile
        real(dp), intent(in) :: p0
        real(dp) :: boundary(4, -1:1, 0:1)
        integer :: st
        call sf_map_init(map, nfp=2, mpol=4, ntor=2, nelem=4, degree=3, ntheta=0, nphi=0, &
            ngauss=0, status=st, harmonic=.true.)
        if (st /= SF_OK) error stop 'rotating_ellipse init'
        boundary = 0
        boundary(1, 0, 0) = 3.0_dp
        boundary(1, 0, 1) = 0.7_dp
        boundary(4, 0, 1) = 0.7_dp
        boundary(1, 1, 1) = 0.12_dp
        boundary(4, 1, 1) = -0.12_dp
        profile%iota = [0.42_dp, 0.08_dp]
        profile%pressure = [p0, -p0]
        call sf_map_set_profiles(map, profile, 1.5_dp)
        call sf_map_set_boundary(map, boundary, 1, st)
        if (st /= SF_OK) error stop 'rotating_ellipse boundary'
        call sf_map_initial(map, [3.0_dp], [0.0_dp], st)
        if (st /= SF_OK) error stop 'rotating_ellipse initial'
    end subroutine

    subroutine test_derivatives_and_equivalence(gamma)
        real(dp), intent(in) :: gamma
        type(sf_map_t) :: map
        type(sf_map_report_t) :: report
        type(toroidal_profile_t) :: profile, mass_profile
        real(dp), allocatable :: y_cold(:, :, :), y_fixed(:, :, :), g_fixed(:, :, :), g_ad(:, :, :)
        real(dp), allocatable :: vp(:), p_fixed(:)
        real(dp) :: e_fixed, e_ad, e_back, vol, area, mag, kin_fixed, kin_ad, cur
        real(dp) :: p_eval, unused(2), err_p, err_y
        real(dp), parameter :: p0 = 2.0e-2_dp
        integer :: st, r

        call rotating_ellipse(map, profile, p0)
        y_cold = map%y

        ! 1. Solve at fixed pressure (gamma = 0)
        call sf_map_solve(map, 1.0e-11_dp, 60, report, st)
        if (st /= SF_OK) error stop 'fixed-pressure solve failed'
        y_fixed = map%y
        allocate (g_fixed(map%nbasis, map%nmode, 3), g_ad(map%nbasis, map%nmode, 3))
        call sf_map_energy(map, e_fixed, st, gradient=g_fixed)
        if (st /= SF_OK) error stop 'fixed-pressure energy failed'
        call sf_map_integrals(map, vol, area, mag, kin_fixed, cur, st)
        if (st /= SF_OK) error stop 'fixed-pressure integrals failed'

        ! Measure V'(s_r) at the fixed-pressure solution and set K_r = p*_r V'*_r^gamma
        allocate (vp(map%nrad), p_fixed(map%nrad))
        p_fixed = map%pres
        call sf_map_adiabatic_pressure(map, st, vp=vp)
        if (st /= SF_OK) error stop 'vp measurement failed'
        mass_profile = profile
        call sf_map_set_adiabatic(map, gamma, mass_profile, st)
        if (st /= SF_OK) error stop 'set_adiabatic failed'
        map%mass = p_fixed*vp**gamma

        ! 2. At the fixed-pressure equilibrium, the adiabatic gradient and kinetic integral match
        call sf_map_energy(map, e_ad, st, gradient=g_ad)
        if (st /= SF_OK) error stop 'adiabatic energy at fixed state failed'
        call sf_map_integrals(map, vol, area, mag, kin_ad, cur, st)
        if (st /= SF_OK) error stop 'adiabatic integrals failed'
        if (norm2(g_ad - g_fixed) > 1.0e-11_dp*max(1.0_dp, norm2(g_fixed))) &
            error stop 'adiabatic gradient differs at fixed-pressure state'
        if (abs(kin_ad - kin_fixed) > 1.0e-13_dp*abs(kin_fixed)) &
            error stop 'adiabatic kinetic integral differs at fixed-pressure state'

        ! 3. Check gradient and exact band Hessian against finite differences at the cold start
        map%y = y_cold
        call check_derivatives(map, gamma)

        ! 4. Newton from the cold start recovers the fixed-pressure equilibrium and p(s)
        map%y = y_cold
        call sf_map_solve(map, 1.0e-11_dp, 60, report, st)
        print '(a,f10.7,a,i0,a,i0)', 'adiabatic solve gamma=', gamma, &
            ' status=', st, ' iterations=', report%iterations
        if (st /= SF_OK) error stop 'adiabatic Newton solve failed'
        call sf_map_energy(map, e_back, st)
        if (st /= SF_OK) error stop 'adiabatic energy after solve failed'
        if (abs(e_back - e_ad) > 1.0e-11_dp*max(1.0_dp, abs(e_ad))) &
            error stop 'adiabatic energy does not match fixed-pressure state'
        err_y = maxval(abs(map%y - y_fixed))
        if (err_y > 1.0e-8_dp) error stop 'adiabatic map differs from fixed-pressure solution'
        err_p = maxval(abs(map%pres - p_fixed))/p0
        if (err_p > 1.0e-8_dp) error stop 'adiabatic pres(r) differs from p*'
        do r = 1, map%nrad
            call map%profile%evaluate(map%rho(r)**2, unused(1), p_eval, unused(2))
            if (abs(p_eval - p_fixed(r)) > 1.0e-8_dp*p0) &
                error stop 'adiabatic map%profile pressure differs from p*'
        end do
        call map%profile%evaluate(0.0_dp, unused(1), p_eval, unused(2))
        if (abs(p_eval - p0) > 1.0e-5_dp*p0) &
            error stop 'adiabatic axis pressure differs from p0'
    end subroutine

    subroutine check_derivatives(map, gamma)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: gamma
        type(sf_map_t) :: probe, frozen
        real(dp), allocatable :: g0(:, :, :), gp(:, :, :), gm(:, :, :), d(:, :, :)
        real(dp), allocatable :: ab(:, :), border(:, :), corner(:, :), hd(:, :, :), fd(:, :, :)
        real(dp), allocatable :: ab_f(:, :), border_f(:, :), corner_f(:, :), hdf(:, :, :)
        real(dp) :: e0, ep, em, h, slope, curv, stiff
        integer :: st, n, kd, nb, slot, k, f

        probe = map
        allocate (g0(map%nbasis, map%nmode, 3), gp(map%nbasis, map%nmode, 3), &
            gm(map%nbasis, map%nmode, 3), d(map%nbasis, map%nmode, 3))
        d = 0
        do f = 1, 3
            do k = 1, map%nmode
                do slot = 1, map%nbasis
                    if (.not. map%fixed(slot, k, f)) d(slot, k, f) = sin(1.3_dp*slot + 0.7_dp*k + 2.1_dp*f)
                end do
            end do
        end do
        d = d/norm2(d)

        call sf_map_energy(probe, e0, st, gradient=g0)
        if (st /= SF_OK) error stop 'check_derivatives e0'
        h = 1.0e-6_dp
        probe%y = map%y + h*d
        call sf_map_energy(probe, ep, st, gradient=gp)
        if (st /= SF_OK) error stop 'check_derivatives ep'
        probe%y = map%y - h*d
        call sf_map_energy(probe, em, st, gradient=gm)
        if (st /= SF_OK) error stop 'check_derivatives em'
        slope = abs((ep - em)/(2*h) - sum(g0*d))/max(1.0_dp, norm2(g0))
        if (slope > 1.0e-8_dp) error stop 'adiabatic gradient vs energy finite difference'

        n = map%nbasis*map%nband*map%nmode
        kd = (map%degree + 1)*map%nband*map%nmode - 1
        nb = sf_map_border_width(map)
        allocate (ab(kd + 1, n), border(n, nb), corner(nb, nb))
        call sf_map_hessian(map, ab, .false., border, corner)
        call apply_hessian(map, ab, border, corner, d, hd)
        fd = (gp - gm)/(2*h)
        curv = norm2(fd - hd)/max(1.0_dp, norm2(hd))
        print '(a,f10.7,2es11.3)', 'adiabatic derivatives gamma=', gamma, slope, curv
        if (curv > 1.0e-7_dp) error stop 'adiabatic Hessian vs gradient finite difference'

        ! Verify positive stiffening over frozen pressure at the same p(s_r)
        frozen = map
        call sf_map_adiabatic_pressure(frozen, st)
        if (st /= SF_OK) error stop 'frozen pressure eval'
        frozen%gamma = 0
        allocate (ab_f(kd + 1, n), border_f(n, nb), corner_f(nb, nb))
        call sf_map_hessian(frozen, ab_f, .false., border_f, corner_f)
        call apply_hessian(frozen, ab_f, border_f, corner_f, d, hdf)
        stiff = sum(d*(hd - hdf))
        if (.not. (stiff > 0)) error stop 'adiabatic term failed to stiffen Hessian'
    end subroutine

    subroutine apply_hessian(map, ab, border, corner, d, hd)
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: ab(:, :), border(:, :), corner(:, :), d(:, :, :)
        real(dp), allocatable, intent(out) :: hd(:, :, :)
        real(dp), allocatable :: x(:), xl(:), y(:), yl(:)
        integer :: n, kd, nb, slot, k, f, i, j, g
        n = size(ab, 2); kd = size(ab, 1) - 1; nb = size(corner, 1)
        allocate (x(n), xl(nb), y(n), yl(nb), hd(map%nbasis, map%nmode, 3))
        x = 0; xl = 0
        do f = 1, map%nband
            do k = 1, map%nmode
                do slot = 1, map%nbasis
                    x(sf_map_dof(map, slot, k, f)) = d(slot, k, f)
                end do
            end do
        end do
        do k = 1, map%nmode
            xl(k) = d(1, k, SF_LAMBDA)
        end do
        y = 0
        do j = 1, n
            y(j) = y(j) + ab(1, j)*x(j)
            do i = j + 1, min(n, j + kd)
                y(i) = y(i) + ab(1 + i - j, j)*x(j)
                y(j) = y(j) + ab(1 + i - j, j)*x(i)
            end do
        end do
        y = y + matmul(border, xl)
        yl = matmul(transpose(border), x) + matmul(corner, xl)
        hd = 0
        do f = 1, map%nband
            do k = 1, map%nmode
                do slot = 1, map%nbasis
                    g = sf_map_dof(map, slot, k, f)
                    if (.not. map%fixed(slot, k, f)) hd(slot, k, f) = y(g)
                end do
            end do
        end do
        do k = 1, map%nmode
            if (.not. map%fixed(1, k, SF_LAMBDA)) hd(1, k, SF_LAMBDA) = yl(k)
        end do
    end subroutine

    subroutine test_prescribed_current_and_trust()
        type(sf_map_t) :: map, plus, minus
        type(sf_map_report_t) :: report
        type(toroidal_profile_t) :: profile, mass_profile
        type(trust_region_options_t) :: opt
        type(trust_region_result_t) :: tres
        real(dp) :: boundary(4, 0:0, 0:1), eps, err_t
        real(dp), allocatable :: y_cold(:, :, :), y_fixed(:, :, :), vp(:), p_fixed(:)
        real(dp), allocatable :: dy(:, :, :), dmass(:)
        real(dp), parameter :: gamma = 5.0_dp/3, p0 = 2.0e-2_dp
        logical :: positive
        integer :: st

        call sf_map_init(map, nfp=1, mpol=4, ntor=0, nelem=4, degree=3, ntheta=0, nphi=0, &
            ngauss=0, status=st, harmonic=.true.)
        if (st /= SF_OK) error stop 'tokamak init'
        boundary = 0
        boundary(1, 0, 0) = 3.0_dp
        boundary(1, 0, 1) = 0.8_dp
        boundary(4, 0, 1) = 1.0_dp
        profile%iota = [0.5_dp]
        profile%pressure = [p0, -p0]
        call sf_map_set_profiles(map, profile, 2.0_dp)
        call sf_map_set_boundary(map, boundary, 0, st)
        if (st /= SF_OK) error stop 'tokamak boundary'
        call sf_map_initial(map, [3.0_dp], [0.0_dp], st)
        if (st /= SF_OK) error stop 'tokamak initial'
        allocate (map%current_target(map%nrad))
        map%current_target = 3.0e5_dp*map%rho**2*(2 - map%rho**2)
        y_cold = map%y

        ! Fixed-pressure prescribed-current reference
        call sf_map_solve(map, 1.0e-11_dp, 60, report, st)
        if (st /= SF_OK) error stop 'tokamak fixed solve'
        y_fixed = map%y
        allocate (vp(map%nrad), p_fixed(map%nrad))
        p_fixed = map%pres
        call sf_map_adiabatic_pressure(map, st, vp=vp)
        if (st /= SF_OK) error stop 'tokamak vp'

        mass_profile = profile
        call sf_map_set_adiabatic(map, gamma, mass_profile, st)
        if (st /= SF_OK) error stop 'tokamak set_adiabatic'
        map%mass = p_fixed*vp**gamma
        map%y = y_cold

        ! Solve with trust region from cold start
        opt%gradient_tolerance = 1.0e-11_dp
        opt%max_iterations = 60
        call sf_trust_solve(map, options=opt, result=tres, status=st)
        if (st /= SF_OK) error stop 'tokamak adiabatic trust solve'
        if (maxval(abs(map%y(:, :, SF_R:SF_Z) - y_fixed(:, :, SF_R:SF_Z))) > 1.0e-8_dp) &
            error stop 'tokamak adiabatic trust solution differs from fixed-pressure'
        if (maxval(abs(map%pres - p_fixed))/p0 > 1.0e-8_dp) &
            error stop 'tokamak adiabatic pressure differs from p*'

        ! Check sf_trust_tangent with respect to mass
        dmass = 0.2_dp*map%mass
        call sf_trust_tangent(map, dmass, dy, positive, st)
        if (st /= SF_OK .or. .not. positive) error stop 'tokamak adiabatic tangent'
        eps = 1.0e-4_dp
        plus = map; plus%mass = map%mass + eps*dmass
        call sf_trust_solve(plus, options=opt, result=tres, status=st)
        if (st /= SF_OK) error stop 'tokamak tangent plus'
        minus = map; minus%mass = map%mass - eps*dmass
        call sf_trust_solve(minus, options=opt, result=tres, status=st)
        if (st /= SF_OK) error stop 'tokamak tangent minus'
        err_t = maxval(abs((plus%y(:, :, SF_R:SF_Z) - minus%y(:, :, SF_R:SF_Z))/(2*eps) &
            - dy(:, :, SF_R:SF_Z)))/maxval(abs(dy(:, :, SF_R:SF_Z)))
        print '(a,es11.3)', 'adiabatic tangent error:', err_t
        if (err_t > 1.0e-5_dp) error stop 'adiabatic tangent vs finite difference'
    end subroutine
end program test_spline_fourier_adiabatic
