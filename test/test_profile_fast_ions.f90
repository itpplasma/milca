program test_profile_fast_ions
    !! Fast ions of a table in the profiles (docs/profile-transport.md, "Fast ions"): power, dilution and
    !! neutrality, temperature and gradients of their species, and the shift of the surfaces by
    !! their pressure against an exact solution. Tungsten without source feels the main ions that the
    !! fast ones leave, as in a plasma without fast ions of that density. The same input file gives
    !! the ripple at the faces
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_cooling_rate, only: cooling_t, cooling_species
    use milca_dk_moment, only: moment_collisions_t
    use milca_gk_line, only: gk_species_t
    use milca_impurity_transport, only: impurity_surface_t, impurity_circle, impurity_pair, impurity_profile, &
        IMPURITY_OK
    use milca_profile_case, only: profile_case_t, profile_case_read, profile_case_build
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
    use milca_profile_transport, only: profile_input_t, profile_state_t, composition, &
        node_power, inputs
    use milca_profile_turbulence, only: turbulent_line_t, turbulent_ellipses, turbulent_surface, &
        turbulent_species
    use milca_fast_ions, only: fast_ion_profiles_t, fast_ion_profiles, fast_ion_write
    implicit none
    integer, parameter :: shells = 400, cells = 200, face = 100
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, mu0 = 4.0e-7_dp*pi, &
        long = 100, kappa = 1.6_dp, q = 1.5_dp, field = 2, n0 = 4.0e19_dp, n1 = 0.3_dp, t0 = 4.0e3_dp, &
        nf = 3.0e18_dp, pf = 2.0e4_dp !! n_f = nf (1 - rho^2), p_f = pf (1 - rho^2)^2
    character(*), parameter :: path = 'test_profile_fast_ions.csv', deck = 'test_profile_fast_ions.nml'
    type(fast_ion_profiles_t) :: o
    type(profile_case_t) :: case
    type(profile_geometry_t) :: g
    type(profile_input_t) :: input
    character(:), allocatable :: message
    real(dp) :: mid(shells), edges(0:shells), total
    integer :: io, k, status
    edges = [(real(k, dp)/shells, k=0, shells)]
    mid = (edges(1:) + edges(:shells - 1))/2
    o = fast_ion_profiles(edges, 2*pi**2*long*kappa*(edges(1:)**2 - edges(:shells - 1)**2))
    o%density = nf*(1 - mid**2)
    ! p = (p_par + 2 p_perp)/3
    o%parallel = pf*(1 - mid**2)**2*2; o%perpendicular = pf*(1 - mid**2)**2/2
    o%electrons = 3.0e4_dp; o%ions = 1.0e4_dp; o%thermal = 2.0e3_dp
    call fast_ion_write(o, path, status)
    if (status /= 0) error stop 'table'
    open (newunit=io, file=deck, status='replace')
    write (io, '(a)') "&profiles fast_ions = '"//path//"', fast_mass = 3, fast_charge = 2, cells = 200,", &
        'major = 100, minor = 1, elongation = 1.6, field = 2, iota = 0.6666666666666667, edge = 0.9,', &
        'density = 4e19, -1.2e19, power_e = 0, power_i = 0, model%mass = 2, model%zeff = 1.5, ripple_shape = 1, 2, 5 /'
    close (io)
    call profile_case_read(deck, case, message)
    if (message == '') call profile_case_build(case, cells, g, input, message)
    if (message /= '') error stop 'case'
    total = sum(g%volume)
    call near('power to the electrons', sum(input%heat_e*g%volume), 3.0e4_dp*total, 1e-10_dp)
    call near('power to the ions', sum(input%heat_i*g%volume), 1.2e4_dp*total, 1e-10_dp)
    associate (rho => (g%rho(:cells - 1) + g%rho(1:))/2)
        call near('ripple at the faces', maxval(abs(input%ripple - 1 - 2*rho**2 - 5*rho**4)) + 1, 1.0_dp, 1e-12_dp)
    end associate
    call species()
    call tungsten()
    call surfaces()
    call fusion()
contains
    subroutine fusion()
        !! Reactions of the fast ions heat the plasma with the energies of their charged products:
        !! 3.52 MeV of D-T, 0.82 MeV of D-D with a neutron, 1.01 + 3.02 MeV with a proton, 3.67 +
        !! 14.68 MeV of D-He-3 (NRL formulary), which the table of the code rounds to 0.3 %
        real(dp), parameter :: rate(4) = [3.0e15_dp, 2.0e15_dp, 1.0e15_dp, 5.0e14_dp], &
            energy(4) = [3.52e6_dp, 0.82e6_dp, 4.03e6_dp, 18.35e6_dp], zero(inputs) = 0
        real(dp) :: power(2), before(2), slope(2), alpha, none, dark, counted(4), beamed(4)
        call node_power(g, case%model, input, face, [t0, t0, n0], [0.0_dp, 0.0_dp, 0.0_dp], zero, before, &
            slope, alpha, none, dark, none, counted)
        call require(all(abs(counted) <= 0), 'no fusion without reactions of fast ions')
        allocate (input%fast%reactions(4, 0:cells), source=0.0_dp)
        input%fast%reactions(:, face) = rate
        call node_power(g, case%model, input, face, [t0, t0, n0], [0.0_dp, 0.0_dp, 0.0_dp], zero, power, &
            slope, alpha, none, dark, none, counted, beamed=beamed)
        call near('heat of the reactions of fast ions', sum(power - before), qe*dot_product(rate, energy), 3e-3_dp)
        call near('their number', sum(counted), sum(rate), 1e-14_dp)
        call near('as those of fast ions', sum(beamed), sum(rate), 1e-14_dp)
    end subroutine fusion

    subroutine require(good, name)
        logical, intent(in) :: good
        character(*), intent(in) :: name
        if (.not. good) error stop name
    end subroutine require

    subroutine species()
        type(gk_species_t) :: s(4)
        type(turbulent_line_t) :: line(1)
        type(profile_state_t) :: state
        real(dp) :: x(3), rho, main, ions, pair, zeff, here(4), step, share, beta
        integer :: count
        call turbulent_ellipses(g, [face], line)
        allocate (state%u(3, 0:cells))
        state%u(1, :) = log(t0*(1 - g%rho**2)); state%u(2, :) = log(1.5_dp*t0*(1 - g%rho**2))
        state%u(3, :) = log(input%density)
        x = (state%u([3, 2, 1], face - 1) - state%u([3, 2, 1], face))*g%n/g%edge
        call turbulent_species(line(1), g, case%model, input, state, face, x, s, count)
        if (count /= 4) error stop 'number of species'
        rho = (face - 0.5_dp)*g%edge/g%n; step = g%edge/g%n
        share = nf*(1 - rho**2)/(n0*(1 - n1*rho**2))
        here = s%charge*s%density
        ! Interpolation between nodes and shells, second order in both
        call near('density of the fast ions', s(4)%density, share, 1e-4_dp)
        call near('their temperature', s(4)%temperature, pf*(1 - rho**2)/(nf*qe*t0*(1 - rho**2)), 1e-4_dp)
        call near('their density gradient', s(4)%fprim, 2*rho/(1 - rho**2), 1e-3_dp)
        call near('their temperature gradient', s(4)%tprim, 2*rho/(1 - rho**2), 1e-3_dp)
        call near('mass over the main ions', s(4)%mass, 1.5_dp, 1e-12_dp)
        call near('neutrality', 1 + sum(here), 1.0_dp, 1e-12_dp)
        call near('of the gradients', 1 + sum(here*s%fprim), 1.0_dp, 1e-12_dp)
        ! -mu_0 dp/drho/B^2 of the surface against the sum over the species, second order in the step
        call turbulent_surface(line(1), g, case%model, input, state, face, x, beta)
        call near('pressure gradient of all', line(1)%shape%pressure, &
            beta/2*sum(s%density*s%temperature*(s%fprim + s%tprim)), 1e-4_dp)
        ! Z_eff = sum n Z^2/n_e of the same species, without the fast ions 1.5
        call composition(case%model, main, ions, pair, zeff, input, [face - 1, face])
        call near('Z_eff', zeff, sum(pack(here*s%charge, s%charge > 0)), 1e-12_dp)
        call near('thermal ions', ions, s(1)%density + s(3)%density, 1e-12_dp)
        call near('rate of exchange', pair, s(1)%density/2 + s(3)%density*36/12, 1e-12_dp)
    end subroutine species

    subroutine tungsten()
        type(impurity_surface_t) :: one(1)
        type(moment_collisions_t) :: pair
        type(cooling_t) :: atom
        type(profile_input_t) :: with(2)
        real(dp), dimension(3, 0:cells) :: u, left
        real(dp) :: mass, none_d(cells), none_v(cells), density(0:cells, 3), slope(1)
        integer :: k
        with = input; deallocate (with(2)%fast)
        ! Up to a quarter of the charge on the axis
        with(1)%fast%fraction = 1.67_dp*with(1)%fast%fraction
        u(1, :) = log(t0*(1 - g%rho**2)); u(2, :) = u(1, :); u(3, :) = log(input%density)
        left = u
        ! Main ions of Z_eff = 1.5 with carbon: 1 - 6 (Z_eff - 1)/(6 (6 - 1)) of n_e without the fast ones
        left(3, :) = log(input%density*(1 - 2*with(1)%fast%fraction/(1 - 6*0.5_dp/30)))
        call cooling_species('W', atom, status)
        if (status == 0) call impurity_pair(2.0_dp, 183.84_dp, pair, status)
        if (status == 0) call impurity_circle(g, face, 0.15_dp, one(1), status)
        none_d = 1e-3_dp; none_v = 0
        do k = 1, 3
            if (status /= 0) error stop 'tungsten'
            call impurity_profile(g, case%model, with(min(k, 2)), merge(left, u, k == 2), one, [face], pair, atom, &
                [0.0_dp], none_d, none_v, 1.0e14_dp, density(:, k), slope, status)
            print '(a, es14.6)', 'dln n_W/drho without flux', slope
        end do
        ! Rounding of the density at two nodes over the step of 1/200 that divides their difference
        call near('tungsten in the ions left', log(density(0, 1)/density(cells, 1)), log(density(0, 2)/density(cells, 2)), 1e-9_dp)
        if (abs(log(density(0, 3)/density(0, 1))) < 0.05_dp) error stop 'the fast ions change nothing'
    end subroutine tungsten

    subroutine surfaces()
        !! psi = c (r^2 + a_3 x r^2), r^2 = x^2 + z^2/kappa^2, to first order in r/R with dp/dpsi and
        !! I dI/dpsi constant: dR_0/dr = -2 r (1 + S)/(R (6 + 2/kappa^2)), S = -mu_0 R^2 p'/c. Here the
        !! thermal pressure is uniform and that of the fast ions falls as 1 - rho^2
        type(turbulent_line_t) :: one(1)
        type(profile_state_t) :: state
        real(dp) :: c, s, r, beta, dpdr
        allocate (state%u(3, 0:cells), source=log(1.0e3_dp))
        state%u(3, :) = log(n0)
        input%fast%fraction = 1.0e-6_dp
        input%fast%pressure = pf*(1 - g%rho**2)
        call turbulent_ellipses(g, [face], one)
        one(1)%magnetic = 0.5_dp
        r = g%radius(face)
        call turbulent_surface(one(1), g, case%model, input, state, face, [0.0_dp, 0.0_dp, 0.0_dp], beta)
        c = one(1)%field/(2*q); dpdr = -2*pf*r; s = -mu0*long**2*dpdr/(2*c*r)/c
        call near('pressure gradient', one(1)%shape%pressure, -mu0*dpdr/one(1)%field**2, 2e-3_dp)
        call near('shift', one(1)%shape%shift, -r*(1 + s)/long/(3 + 1/kappa**2), 2e-3_dp)
        call near('beta of the modes', beta, mu0*n0*qe*1.0e3_dp/one(1)%field**2, 1e-10_dp)
    end subroutine surfaces

    subroutine near(what, value, expected, limit)
        character(*), intent(in) :: what
        real(dp), intent(in) :: value, expected, limit
        print '(a30, 2es15.7, es10.2)', what, value, expected, value/expected - 1
        if (.not. abs(value/expected - 1) <= limit) error stop 'differs'
    end subroutine near
end program test_profile_fast_ions
