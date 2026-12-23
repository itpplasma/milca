program test_map_spectrum
    ! Hessian of the spline-Fourier map energy as second route to the ideal spectrum
    ! (docs/stability.md, M5), adiabatic index 0, fixed edge.
    ! torus: Solov'ev torus of Fu et al. (1992), n = 2, against the tokamak solver on the
    ! analytic equilibrium. torus and qa: the lowest map mode has the same quotient of
    ! energy and kinetic energy in the flux-coordinate energy density.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_bspline, only: bspline_workspace_t, bspline_init, bspline_set_knots, &
        bspline_eval_deriv
    use fortnum_status, only: fortnum_status_t
    use milca_ideal_seed_3d, only: toroidal_profile_t
    use milca_equilibrium_import, only: import_profile_t, spline_profile
    use milca_spline_fourier_map
    use milca_map_spectrum, only: map_lowest
    use milca_ideal_flux, only: flux_point, flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_vmec_state, only: vmec_state_set, spline_moments
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    character(16) :: case
    call get_command_argument(1, case)
    select case (case)
    case ('torus')
        call torus()
    case ('qa')
        call qa()
    case default
        error stop 'usage: test_map_spectrum torus|qa'
    end select
contains
    subroutine torus()
        ! R^2 = 1 + 2 r cos t, Z = E r sin t/R, q = q0 <R^-3>, R B_phi = 1.
        integer, parameter :: nt = 256, nk = 121, mpol = 12
        ! tokamak: test_toroidal_benchmarks solovev_1 at adiabatic index 0.
        real(dp), parameter :: a = 1.0_dp/3, elongation = 2, q0 = 0.3_dp, &
            psi = elongation*a**2/(2*q0), tokamak = 1.698230_dp**2
        type(sf_map_t) :: symmetric, map
        type(toroidal_profile_t) :: profile
        real(dp) :: t(nt), r(nk), s(nk), q(nk), major(nt), boundary(4, 0:0, 0:mpol)
        real(dp) :: h, edge, lowest, quotient
        integer :: i, m, status
        t = [(2*pi*i/nt, i = 1, nt)]
        r = [(a*real(i - 1, dp)/(nk - 1), i = 1, nk)]
        q = [(q0*sum((1 + 2*r(i)*cos(t))**(-1.5_dp))/nt, i = 1, nk)]
        ! Toroidal flux over 2 pi, d/dr = E r <R^-3>, by Simpson's rule between the knots.
        s(1) = 0; h = r(2)
        do i = 2, nk
            s(i) = s(i - 1) + elongation*h/6*(r(i - 1)*q(i - 1)/q0 + r(i)*q(i)/q0 &
                + 4*(r(i) - h/2)*sum((1 + 2*(r(i) - h/2)*cos(t))**(-1.5_dp))/nt)
        end do
        edge = s(nk); s = s/edge
        call set_profile(profile, s, 1/q, &
            2*psi**2/a**2*(1 + 1/elongation**2)*(1 - (r/a)**2))
        major = sqrt(1 + 2*a*cos(t))
        boundary = 0
        do m = 0, mpol
            boundary(1, 0, m) = 2*sum(major*cos(m*t))/nt
            boundary(4, 0, m) = 2*sum(elongation*a*sin(t)/major*sin(m*t))/nt
        end do
        boundary(1, 0, 0) = boundary(1, 0, 0)/2
        call solve(symmetric, profile, 2*pi*edge, 2, boundary, 0, 12)
        ! The axisymmetric state among the harmonics |n| <= 2.
        call create(map, profile, 2*pi*edge, 2, mpol, 1, 12)
        map%y = 0
        do i = 1, map%nmode
            do m = 1, symmetric%nmode
                if (map%m(i) == symmetric%m(m) .and. map%n(i) == 0) &
                    map%y(:, i, :) = symmetric%y(:, m, :)
            end do
        end do
        call compare(map, 1.0_dp, lowest, quotient)
        print '(a,3es16.8)', 'torus: map, flux energy, tokamak solver', lowest, quotient, -tokamak
        if (abs(lowest/tokamak + 1) > 1e-4_dp) error stop 'torus: eigenvalue'
        if (abs(quotient/lowest - 1) > 1e-5_dp) error stop 'torus: energy'
    end subroutine torus

    subroutine qa()
        ! Precise QA of Landreman and Paul (2022), boundary to 1e-3 m, volume-averaged
        ! beta 1 %, VMEC++ profiles, on two Fourier sets.
        real(dp), parameter :: b(4, 18) = reshape([ &
            0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.16357_dp, -0.12537_dp, &
            0.0_dp, 2.0_dp, 0.01153_dp, -0.01143_dp, 1.0_dp, -3.0_dp, 0.00118_dp, 0.00088_dp, &
            1.0_dp, -2.0_dp, 0.00612_dp, 0.00692_dp, 1.0_dp, -1.0_dp, 0.03696_dp, 0.03358_dp, &
            1.0_dp, 0.0_dp, 0.16588_dp, 0.21539_dp, 1.0_dp, 1.0_dp, -0.10888_dp, 0.08004_dp, &
            1.0_dp, 2.0_dp, -0.02129_dp, 0.01942_dp, 1.0_dp, 3.0_dp, -0.0023_dp, 0.00204_dp, &
            2.0_dp, -1.0_dp, 0.00003_dp, -0.00133_dp, 2.0_dp, 0.0_dp, 0.01583_dp, 0.01561_dp, &
            2.0_dp, 1.0_dp, 0.02547_dp, 0.00008_dp, 2.0_dp, 2.0_dp, 0.00359_dp, -0.00716_dp, &
            2.0_dp, 3.0_dp, 0.00202_dp, -0.00162_dp, 3.0_dp, 0.0_dp, 0.00068_dp, 0.00207_dp, &
            3.0_dp, 1.0_dp, 0.00013_dp, 0.00145_dp, 3.0_dp, 2.0_dp, 0.00012_dp, 0.00175_dp], &
            [4, 18])
        integer, parameter :: sets(2, 2) = reshape([8, 3, 10, 4], [2, 2])
        type(sf_map_t) :: map
        type(toroidal_profile_t) :: profile
        real(dp) :: boundary(4, -3:3, 0:3), s(5), lowest, quotient, gap(2)
        integer :: k
        s = [(0.25_dp*(k - 1), k = 1, 5)]
        call set_profile(profile, s, 0.413402_dp + 0.011717_dp*s + 0.000353_dp*s**2, &
            0.00994902_dp*(1 - s))
        boundary = 0
        do k = 1, size(b, 2)
            boundary(1, nint(b(2, k)), nint(b(1, k))) = b(3, k)
            boundary(4, nint(b(2, k)), nint(b(1, k))) = b(4, k)
        end do
        do k = 1, 2
            call solve(map, profile, 0.0838573_dp, 2, boundary, 3, 8, sets(:, k))
            call compare(map, 0.75_dp, lowest, quotient)
            print '(a,2i4,2es16.8)', 'qa: m, n, map, flux energy', sets(:, k), lowest, quotient
            gap(k) = abs(quotient - lowest)
        end do
        ! The field energy of the mode over its kinetic energy is of order 1.
        if (gap(2) > 1e-4_dp) error stop 'qa: energy'
        if (gap(2) > gap(1)/4) error stop 'qa: no convergence'
    end subroutine qa

    subroutine set_profile(profile, s, iota, pressure)
        type(toroidal_profile_t), intent(out) :: profile
        real(dp), intent(in) :: s(:), iota(:), pressure(:)
        type(import_profile_t) :: p
        logical :: ok
        p = spline_profile(s, iota, ok)
        if (.not. ok) error stop 'profile'
        call profile%set_hermite_iota(p%knots, p%values, p%slopes)
        p = spline_profile(s, pressure, ok)
        if (.not. ok) error stop 'profile'
        call profile%set_hermite_pressure(p%knots, p%values, p%slopes)
    end subroutine set_profile

    subroutine create(map, profile, phiedge, nfp, mpol, ntor, elements)
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t), intent(in) :: profile
        real(dp), intent(in) :: phiedge
        integer, intent(in) :: nfp, mpol, ntor, elements
        integer :: status
        call sf_map_init(map, nfp, mpol, ntor, elements, 3, 0, 0, 0, status, harmonic=.true.)
        if (status /= SF_OK) error stop 'resolution'
        call sf_map_set_profiles(map, profile, phiedge)
    end subroutine create

    subroutine solve(map, profile, phiedge, nfp, boundary, nb, elements, set)
        type(sf_map_t), intent(out) :: map
        type(toroidal_profile_t), intent(in) :: profile
        integer, intent(in) :: nfp, nb, elements
        real(dp), intent(in) :: phiedge, boundary(:, -nb:, 0:)
        integer, intent(in), optional :: set(2)
        type(sf_map_report_t) :: report
        real(dp), allocatable :: r(:), z(:)
        integer :: status, mn(2)
        mn = [ubound(boundary, 3), nb]
        if (present(set)) mn = set
        call create(map, profile, phiedge, nfp, mn(1), mn(2), elements)
        call sf_map_set_boundary(map, boundary, nb, status)
        if (status /= SF_OK) error stop 'boundary'
        allocate (r(0:mn(2)), z(0:mn(2)))
        call sf_map_centroid_axis(map, r, z)
        call sf_map_initial(map, r, z, status)
        if (status /= SF_OK) error stop 'initial map'
        call sf_map_solve(map, 1e-10_dp, 100, report, status)
        if (status /= SF_OK) error stop 'equilibrium'
    end subroutine solve

    subroutine compare(map, b0, lowest, quotient)
        ! lowest: lowest eigenvalue omega^2 mu0 rho of the map Hessian. quotient: the
        ! same quotient of its mode from the energy density in flux coordinates.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: b0
        real(dp), intent(out) :: lowest, quotient
        type(vmec_flux_t) :: state
        type(sf_map_t) :: mode
        type(flux_point_t) :: point
        real(dp), parameter :: step = 1e-3_dp, &
            stencil(-2:2) = [1.0_dp/12, -2.0_dp/3, 0.0_dp, 2.0_dp/3, -1.0_dp/12]
        real(dp) :: d(3, 0:3), jets(12), form(12, 12), mass(3, 3), along(3), at(3), x(3)
        real(dp) :: energy, kinetic, weight, jac, h(3), values(1)
        integer :: r, i, j, c, q, status
        mode = map
        call map_lowest(map, b0**2, values, status, mode%y)
        if (status /= 0) error stop 'eigenvalue'
        lowest = values(1)
        call flux_state(map, b0, state)
        energy = 0; kinetic = 0
        !$omp parallel do schedule(dynamic) reduction(+: energy, kinetic) default(shared) &
        !$omp private(r, i, j, c, q, status, d, jets, form, mass, along, &
        !$omp at, x, weight, jac, h, point)
        do r = 1, map%nrad
            ! The stencil stays in the element.
            h = step
            h(1) = min(step, 0.4_dp*(map%rho(r) - map%breaks(map%elem(r) - 1)), &
                0.4_dp*(map%breaks(map%elem(r)) - map%rho(r)))
            weight = map%wrad(r)*(2*pi)**2/(map%ntheta*map%nphi)
            do j = 1, map%nphi
                do i = 1, map%ntheta
                    at = [map%rho(r), map%theta(i), map%phi(j)]
                    d = 0
                    d(:, 0) = densities(map, mode, at)
                    do c = 1, 3
                        do q = -2, 2
                            if (q == 0) cycle
                            x = at; x(c) = x(c) + q*h(c)
                            d(:, c) = d(:, c) + stencil(q)/h(c)*densities(map, mode, x)
                        end do
                    end do
                    jets = reshape(d, [12])
                    call flux_point(state, at(1), at(2), at(3), 0.0_dp, 1.0_dp, form, mass, &
                        jac, status)
                    if (status /= 0) error stop 'flux_point'
                    call state%evaluate(at(1), at(2), at(3), point)
                    along = [0.0_dp, point%iota - point%lam(2), 1 + point%lam(1)]
                    energy = energy + weight*abs(jac)*dot_product(jets, matmul(form, jets))
                    ! Motion along B does not count, it is free at adiabatic index 0.
                    kinetic = kinetic + weight*abs(jac)*(dot_product(d(:, 0), &
                        matmul(mass, d(:, 0))) - dot_product(along, matmul(mass, d(:, 0)))**2 &
                        /dot_product(along, matmul(mass, along)))
                end do
            end do
        end do
        !$omp end parallel do
        quotient = energy/kinetic*b0**2
    end subroutine compare

    function densities(map, mode, at) result(d)
        ! sqrt(g) xi^i of the displacement of the label theta + lambda at fixed phi.
        type(sf_map_t), intent(in) :: map, mode
        real(dp), intent(in) :: at(3)
        real(dp) :: d(3), x(3), dx(3), b(3), jac, v(10), dv(10), jp
        integer :: status
        call sf_map_point(map, at(1), at(2), at(3), x, b, jac, status, v)
        call sf_map_point(mode, at(1), at(2), at(3), dx, b, jac, status, dv)
        jp = v(2)*v(7) - v(3)*v(6)
        d(1) = dv(1)*v(7) - dv(5)*v(3)
        d(2) = v(2)*dv(5) - v(6)*dv(1) - jp*dx(3)/(1 + v(9))
        d(3) = 0
        ! (rho, theta, phi) is left-handed.
        d = -v(1)*d
    end function densities

    subroutine flux_state(map, b0, state)
        ! The map on 801 surfaces as equilibrium of the flux-coordinate solver.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: b0
        type(vmec_flux_t), intent(out) :: state
        integer, parameter :: ns = 801
        type(bspline_workspace_t) :: ws
        type(fortnum_status_t) :: st
        real(dp) :: c(map%nbasis, map%nmode, 3), d(0:0, map%nbasis), s, unused
        real(dp), dimension(map%nmode, ns) :: rmnc, zmns, lmns
        integer :: j
        call sf_map_full(map, c)
        call bspline_init(ws, map%degree + 1, map%nelem + 1, st)
        call bspline_set_knots(ws, map%breaks, st)
        allocate (state%iota(1, ns), state%pres(1, ns), state%iota_m(1, ns), &
            state%pres_m(1, ns))
        lmns = 0
        do j = 1, ns
            s = (j - 1.0_dp)/(ns - 1)
            call bspline_eval_deriv(ws, sqrt(s), 0, d, st)
            rmnc(:, j) = matmul(d(0, :), c(:, :, SF_R))
            zmns(:, j) = matmul(d(0, :), c(:, :, SF_Z))
            if (j > 1) lmns(:, j) = sqrt((j - 1.5_dp)/(ns - 1))**map%m*map%y(1, :, SF_LAMBDA)
            call map%profile%evaluate(s, state%iota(1, j), state%pres(1, j), unused)
        end do
        call vmec_state_set(state%state, map%nfp, real(map%m, dp), real(map%n*map%nfp, dp), &
            rmnc, zmns, lmns, map%phiedge)
        state%r0 = 1; state%b0 = b0
        state%phis = -map%phiedge/(2*pi*b0)
        state%pres = state%pres/b0**2
        call spline_moments(state%state%sf, state%iota(1, :), state%iota_m(1, :))
        call spline_moments(state%state%sf, state%pres(1, :), state%pres_m(1, :))
    end subroutine flux_state
end program test_map_spectrum
