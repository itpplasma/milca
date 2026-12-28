program test_profile_turbulence
    !! Steady temperatures with the fluxes of linear modes (docs/profile-transport.md, (P13)): the
    !! modes at the gradients of the solution, computed here again from a gk_miller_line and in
    !! watts, carry the power deposited inside the surface
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_line, only: gk_species_t
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_gk_turbulent_flux, only: gk_turbulent_flux, gk_electron_scale
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, terms, &
        profile_fluxes
    use milca_profile_turbulence, only: profile_solve_turbulent, turbulent_line_t, &
        turbulent_ellipses
    implicit none
    save
    integer, parameter :: n = 20, faces(3) = [4, 10, 16], face = faces(2), points = 75
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, amu = 1.66053907e-27_dp, &
        me = 9.1093837e-31_dp, a = 1, major = 3, b0 = 2, edge = 0.9_dp, density = 4.0e19_dp
    type(profile_geometry_t) :: g
    type(profile_model_t) :: model
    type(profile_input_t) :: input
    type(profile_state_t) :: state
    type(turbulent_line_t) :: lines(3)
    type(gk_species_t) :: s(2)
    real(dp) :: line(8, points), dl, turns, stretch, x(3), t(2), flux(2, 3, 2), electrons, change, &
        carried(3, terms, n), source(2, 0:n), radiated, rho, area, unit, power(2), inside(2), error
    integer :: steps, status, j
    call geometry_ellipse(major, a, 1.0_dp, b0, [0.6_dp, -0.3_dp], n, edge, g)
    model%axisymmetric = 0; model%exchange = 0
    model%bremsstrahlung = 0; model%mass = 2
    allocate (input%heat_e(0:n), source=2.0e4_dp)
    allocate (input%heat_i(0:n), source=3.0e4_dp)
    allocate (input%loss(0:n), input%particles(0:n), source=0.0_dp)
    allocate (input%density(0:n), source=density*(1 - 0.3_dp*g%rho**2))
    input%edge_te = 800; input%edge_ti = 800
    call turbulent_ellipses(g, faces, lines)
    call profile_solve_turbulent(lines, g, model, input, 3.0e3_dp, faces, 0.005_dp, state, change, &
        steps, status)
    if (status /= 0) then
        print '(a, 2i4, es10.2)', 'status, steps, change', status, steps, change
        error stop 'no steady state with the fluxes of the modes'
    end if
    call profile_fluxes(g, model, input, state, carried, source, radiated)
    inside = sum(source(:, :face - 1), 2)
    ! Gradients over a and the parameters of the surface
    rho = (face - 0.5_dp)*edge/n
    x = (state%u([3, 2, 1], face - 1) - state%u([3, 2, 1], face))*n/edge
    t = (exp(state%u(:2, face - 1)) + exp(state%u(:2, face)))/2
    associate (q => 1/(0.6_dp - 0.3_dp*rho**2), dense => exp(sum(state%u(3, face - 1:face))/2))
        turns = 3
        call gk_miller_line(gk_miller_t(r=rho, major=major/a, q=q, shear=0.6_dp*rho**2*q), turns, &
            points, dl, line, stretch)
        s(1) = gk_species_t(1.0_dp, 1.0_dp, t(2)/t(1), 1.0_dp, x(1), x(2))
        s(2) = gk_species_t(-1.0_dp, 1.0_dp, 1.0_dp, me/(2*amu), x(1), x(3))
        ! n e^4 ln L/(4 pi eps0^2 m^2 v^3) at v = (2 T/m)^(1/2) with ln L = 17, over c_s/a
        s(2)%nu = dense*qe**4*17/(4*pi*8.8541878e-12_dp**2*sqrt(me)*(2*qe*t(1))**1.5_dp) &
            *a/sqrt(qe*t(1)/(2*amu))
        call gk_turbulent_flux(line, dl, turns, s, flux, status)
        if (status == 0) call gk_electron_scale(line, dl, turns, s, electrons, status)
        if (status /= 0) error stop 'modes'
        area = 4*pi**2*major*a*rho
        unit = area*dense*qe*t(1)*sqrt(qe*t(1)/(2*amu))*2*amu*t(1)/(qe*(b0*a)**2)/stretch
    end associate
    do j = 1, 2
        power(3 - j) = unit*sum(flux(2, :, j)*[1.0_dp, s(j)%fprim, s(j)%tprim])
    end do
    power(1) = power(1) + unit*electrons
    error = maxval(abs(power/inside - 1))
    print '(a, i0, a, 2f8.4, a, 2f8.4)', 'steps ', steps, ', power of the modes ', power/1e6_dp, &
        ' MW, deposited ', inside/1e6_dp
    print '(a, 2es10.2)', 'flux of the solver against the sources ', &
        sum(carried(:2, :, face), 2)/inside - 1
    ! The iteration ends at steps of 0.01 in the gradients, which change stiff fluxes by a few
    ! per cent
    if (error > 0.1_dp) error stop 'the modes do not carry the power'
end program test_profile_turbulence
