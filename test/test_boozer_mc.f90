!> Checks of the fast ions in Boozer angles, docs/wall-loads.md. Usage: test_boozer_mc CASE WOUT.
program test_boozer_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cubic_spline, only: cubic_spline_eval
    use milca_booz_xform_file, only: booz_xform_strength
    use milca_boozer_mc
    use milca_boozer_mc_collide, only: collide_rates
    use milca_edge_divertor_leaves, only: gc_cart
    use milca_edge_test_collisions, only: landau_rates
    use milca_flux_chart, only: flux_point_t, flux_field, flux_jacobian
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_BOOZER
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    use netcdf
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, &
        alpha_mass = 6.6446573450e-27_dp, deuteron = 3.3435837768e-27_dp, &
        electron = 9.1093837015e-31_dp
    type(vmec_flux_t) :: source
    type(sfl_flux_t) :: chart
    type(boozer_mc_field_t) :: f
    type(mc_plasma_t) :: ions
    type(mc_particle_t) :: alpha
    type(boozer_mc_control_t) :: control
    type(boozer_mc_end_t), allocatable :: ends(:)
    character(1024) :: which, path, reason
    ! field on the axis [T], and with it an energy whose orbits are thin
    real(dp), parameter :: energy = 2e4_dp*qe
    integer :: status
    call get_command_argument(1, which); call get_command_argument(2, path)
    call vmec_flux_read(trim(path), 1.0_dp, source, status, reason)
    if (status /= 0) error stop 'equilibrium'
    call sfl_flux_init(chart, source, SFL_BOOZER, source%state%nfp, 65, 14, 10, 57, 41, status)
    if (status /= 0) error stop 'Boozer angles'
    call boozer_mc_field(f, chart, source%state%nfp, source%b0, [32, 40, 32], status)
    if (status /= BOOZER_MC_OK) error stop 'field'
    alpha%mass = alpha_mass; alpha%nuclear = 2
    ions%mass = [deuteron]; ions%charge = [1.0_dp]; ions%share = [1.0_dp]
    select case (which)
    case ('drift'); call drift()
    case ('energy'); call conservation()
    case ('births'); call births()
    case ('rates'); call rates()
    case ('slowing'); call slowing()
    case ('invariants'); call invariants()
    case ('booz_xform'); call booz_xform()
    case default; error stop 'unknown case'
    end select
contains
    ! The drift against gc_cart in the Cartesian field of the same equilibrium,
    ! whose Jacobian comes from differences of the chart.
    subroutine drift()
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: y(4, 1), d(4, 1), b(1), w(1), km, q(3), jac(3, 3), slope(3, 3), inverse(3, 3), &
            v(3), u_dot, bmod, rate(3), mine(3), field(3), u, scale, worst(3)
        type(flux_point_t) :: e
        integer :: i, k
        km = alpha_mass/(2*qe)
        worst = 0
        do i = 1, 60
            ! places and pitches spread over the plasma by irrational steps
            q = [0.3_dp + 0.65_dp*fraction_of(i*0.754877666_dp), &
                2*pi*fraction_of(i*0.569840291_dp), 2*pi*fraction_of(i*0.438447187_dp)]
            u = sqrt(2*energy/alpha_mass)*(2*fraction_of(i*0.618033989_dp) - 1)
            call chart%evaluate(q(1), q(2), q(3), e)
            field = flux_field(e)*source%b0
            bmod = norm2(field)
            w = km*(2*energy/alpha_mass - u**2)/(2*bmod)
            do k = 1, 3
                slope(:, k) = (8*(at(q, k, h) - at(q, k, -h)) - at(q, k, 2*h) + at(q, k, -2*h))/(12*h)
            end do
            inverse(1, :) = cross(e%xu(:, 2), e%xu(:, 3)); inverse(2, :) = cross(e%xu(:, 3), e%xu(:, 1))
            inverse(3, :) = cross(e%xu(:, 1), e%xu(:, 2)); inverse = inverse/flux_jacobian(e)
            jac = matmul(slope, inverse)
            call gc_cart(field(1), field(2), field(3), jac(1, 1), jac(1, 2), jac(1, 3), jac(2, 1), &
                jac(2, 2), jac(2, 3), jac(3, 1), jac(3, 2), jac(3, 3), 0.0_dp, 0.0_dp, 0.0_dp, u, &
                w(1), km, v(1), v(2), v(3), u_dot, bmod)
            y(:, 1) = [q(1)*cos(q(2)), q(1)*sin(q(2)), q(3), km*u/bmod]
            call boozer_mc_drift(f, km, w, y, d, b)
            mine = [d(1, 1)*cos(q(2)) + d(2, 1)*sin(q(2)), &
                (d(2, 1)*cos(q(2)) - d(1, 1)*sin(q(2)))/q(1), d(3, 1)]
            ! without the streaming along B, against the size of the drift
            rate = matmul(inverse, v - u*field/bmod)
            mine = mine - matmul(inverse, u*field/bmod)
            scale = norm2(v - u*field/bmod)*norm2(inverse(1, :))
            worst = max(worst, abs(mine - rate)/scale)
        end do
        print '(a,3es10.2)', 'r, theta, zeta over the drift: ', worst
        if (any(worst > 0.01_dp)) error stop 'drift'
    end subroutine drift

    function at(q, k, h) result(field)
        real(dp), intent(in) :: q(3), h
        integer, intent(in) :: k
        real(dp) :: field(3), p(3)
        type(flux_point_t) :: e
        p = q; p(k) = p(k) + h
        call chart%evaluate(p(1), p(2), p(3), e)
        field = flux_field(e)*source%b0
    end function at

    ! Without collisions the energy is constant, up to an error that falls with
    ! the tolerance of the steps, also for orbits through the axis.
    subroutine conservation()
        real(dp) :: change(2)
        integer :: k
        call flat(1e19_dp, 1e3_dp, [1.0_dp, 0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        control%markers = 64; control%collisions = .false.
        control%t_max = 300*2*pi/(f%variation*sqrt(2*energy/alpha_mass))
        do k = 1, 2
            control%tolerance = 10.0_dp**(-3 - 2*k)
            call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status)
            if (status /= BOOZER_MC_OK) error stop 'run'
            change(k) = maxval(abs(ends%energy/ends%born - 1))
        end do
        print '(a,2es10.2)', 'change of energy at the tolerances 1e-5, 1e-7: ', change
        if (change(1) > 1e-2_dp .or. change(2) > 0.1_dp*change(1)) error stop 'energy'
    end subroutine conservation

    ! Births at a uniform rate fill the volume, here that of the chart.
    subroutine births()
        real(dp) :: volume(20), inside, expected, r
        type(flux_point_t) :: e
        integer :: i, j, k
        call flat(1e19_dp, 1e3_dp, [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp])
        control%markers = 40000; control%collisions = .false.; control%t_max = 1e-12_dp
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status)
        if (status /= BOOZER_MC_OK) error stop 'run'
        volume = 0
        do i = 1, size(volume)
            r = (i - 0.5_dp)/size(volume)
            do j = 1, 24
                do k = 1, 24
                    call chart%evaluate(r, 2*pi*j/24, 2*pi*k/(24*source%state%nfp), e)
                    volume(i) = volume(i) + abs(flux_jacobian(e))
                end do
            end do
        end do
        expected = sum(volume(:10))/sum(volume)
        inside = count(ends%s < 0.25_dp)/real(size(ends), dp)
        print '(a,2f9.5)', 'born within r = 1/2, volume there: ', inside, expected
        if (abs(inside - expected) > 4*sqrt(expected*(1 - expected)/size(ends))) error stop 'births'
        inside = sum(ends%pitch**2)/size(ends)
        if (abs(inside - 1/3.0_dp) > 4*0.3_dp/sqrt(real(size(ends), dp))) error stop 'pitch'
    end subroutine births

    ! Friction, both diffusions and the Coulomb logarithm of protons in a hydrogen plasma, electrons
    ! and ions in turn, from mccc_coefs.h of ASCOT5 (github.com/itpplasma/ascot5 at 5d7ecde1, LGPL-3.0)
    ! compiled alone. Its friction has no part from the change of the logarithm with the speed:
    ! d ln(ln Lambda)/dv is c v/(v^2 + vt^2)/ln Lambda with c = 1 on electrons (b = hbar/(2 m v)) and
    ! c = 2 on ions (b = e^2/(4 pi eps0 m v^2)). The constants of both codes differ by 5e-6.
    subroutine rates()
        real(dp), parameter :: proton = 1.008_dp*1.66053906660e-27_dp, n(4) = [4e19_dp, 4e19_dp, 3e19_dp, 1e19_dp], &
            t(4) = [3000, 3000, 700, 100], beam(4) = [55e3_dp, 1e3_dp, 20e3_dp, 5e3_dp]
        real(dp), parameter :: ascot5(4, 2, 4) = reshape([ &
            -2.119947e7_dp, 3.750111e12_dp, 3.765103e12_dp, 17.060480_dp, &
            -3.868943e7_dp, 3.423872e12_dp, 6.105906e13_dp, 21.329564_dp, &
            -2.874556e6_dp, 3.771127e12_dp, 3.771401e12_dp, 17.055606_dp, &
            -2.214475e8_dp, 1.453374e14_dp, 1.658381e14_dp, 18.655415_dp, &
            -7.827869e7_dp, 5.358037e12_dp, 5.391451e12_dp, 15.751784_dp, &
            -7.375832e7_dp, 2.525687e12_dp, 7.089963e13_dp, 19.715452_dp, &
            -2.187558e8_dp, 4.278127e12_dp, 4.324909e12_dp, 14.360889_dp, &
            -8.924327e7_dp, 8.731238e11_dp, 4.321963e13_dp, 17.890910_dp], [4, 2, 4])
        real(dp) :: speed, vt, drag, par, perp, nu, change, worst(3)
        integer :: i, part
        ions%mass = [proton]
        worst = 0
        do i = 1, 4
            do part = 1, 2
                speed = sqrt(2*beam(i)*qe/proton); vt = sqrt(2*t(i)*qe/merge(electron, proton, part == 1))
                call collide_rates(ions, part, proton, 1.0_dp, n(i), t(i)*qe, speed, drag, par, perp, nu)
                associate (a => ascot5(:, part, i))
                    change = a(2)/2*part*speed/(speed**2 + vt**2)/a(4)
                    worst = max(worst, abs([drag/(a(1) + change), par/a(2), perp/a(3)] - 1))
                end associate
            end do
        end do
        print '(a,3es10.2)', 'friction, diffusion along and across against ASCOT5: ', worst
        if (any(worst > 1e-5_dp)) error stop 'rates of ASCOT5'
    end subroutine rates

    ! In a uniform plasma the mean energy falls with the drag of landau_rates
    ! and grows by its diffusion.
    subroutine slowing()
        real(dp), parameter :: density = 1e20_dp, temperature = 500
        real(dp) :: speed, rate, change, expected, spread, drag, par, perp, t(4), logarithm
        integer :: k, step
        integer, parameter :: steps = 2000
        call flat(density, temperature, [1.0_dp, 0.2_dp, 0.0_dp, 0.0_dp, 0.0_dp])
        logarithm = 15
        ions%coulomb_log = logarithm
        control%markers = 400; control%thermal_factor = 0; control%tolerance = 1e-6_dp
        control%t_max = 1e-3_dp
        call boozer_mc_run(f, ions, alpha, 2.0_dp, energy, control, ends, status)
        if (status /= BOOZER_MC_OK) error stop 'run'
        speed = sqrt(2*energy/alpha_mass)
        do step = 1, steps
            rate = 0; spread = 0
            do k = 1, 2
                t(1) = merge(electron, deuteron, k == 1)
                t(2) = sqrt(2*temperature*qe/t(1))
                t(3) = 4*qe**4*density*logarithm/(4*pi*8.8541878128e-12_dp**2*alpha_mass**2)
                call landau_rates(speed, t(2), alpha_mass/t(1), t(3), drag, par, perp)
                rate = rate + drag; spread = spread + par + 2*perp
            end do
            ! d<v^2>/dt = 2 v drag + sum of the variances
            change = (2*speed*rate + spread)*control%t_max/steps
            speed = sqrt(speed**2 + change)
        end do
        expected = alpha_mass*speed**2/(2*energy)
        associate (x => pack(ends%energy/ends%born, ends%kind == END_TIME))
            spread = sqrt(sum((x - sum(x)/size(x))**2)/size(x)/size(x))
            print '(a,2f9.5,es10.2,i5)', 'energy left, drag, error, markers: ', sum(x)/size(x), &
                expected, spread, size(x)
            if (abs(sum(x)/size(x) - expected) > 4*spread + 0.002_dp) error stop 'slowing down'
            if (expected > 0.9_dp .or. size(x) < 200) error stop 'nothing tested'
        end associate
    end subroutine slowing

    ! With |B| = a (1 - e r cos(theta)) and without B_r the energy and the toroidal momentum
    ! u G - chi are constant. On the orbit of a birth both give |B| and so cos(theta) at every r,
    ! and the orbit reaches s = 0.9 if |cos(theta)| <= 1 from the birth to there.
    subroutine invariants()
        integer, parameter :: nr = 32, nt = 40, nz = 32, births = 400, fine = 4000
        real(dp), parameter :: a = 2, e = 0.3_dp, edge = 0.9_dp, strong = 2e5_dp*qe
        real(dp) :: strength(nr, nt, nz), given(4, births), chi(0:fine), flux(2), flux_s(2), km, v, &
            u, w, b, h, momentum, cosine, r, largest, error, &
            widest
        integer :: i, j, k, first, wrong, lost, close_calls
        logical :: reached
        do j = 1, nt
            do i = 1, nr
                strength(i, j, :) = a*(1 - e*(2*i - 1)/(2*nr - 1)*cos(2*pi*(j - 1)/nt))
            end do
        end do
        call boozer_mc_field(f, chart, source%state%nfp, source%b0, [nr, nt, nz], status, &
            radial=.false., strength=strength)
        if (status /= BOOZER_MC_OK) error stop 'field'
        do k = 1, births
            given(:, k) = [0.05_dp + 0.8_dp*fraction_of(k*0.754877666_dp), &
                2*pi*fraction_of(k*0.569840291_dp), 2*pi*fraction_of(k*0.438447187_dp), &
                2*fraction_of(k*0.618033989_dp) - 1]
        end do
        km = alpha_mass/(2*qe); v = sqrt(2*strong/alpha_mass)
        control%collisions = .false.; control%edge = edge; control%tolerance = 1e-8_dp
        control%t_max = 1000*2*pi/(f%variation*v)
        call boozer_mc_run(f, ions, alpha, 2.0_dp, strong, control, ends, status, given)
        if (status /= BOOZER_MC_OK .or. size(ends) /= births) error stop 'run'
        ! chi = integral of iota psi' over s, trapezoidal rule
        chi(0) = 0
        do i = 1, fine
            call cubic_spline_eval(f%flux, (i - 0.5_dp)/fine, flux, flux_s)
            chi(i) = chi(i - 1) + flux(1)*f%psi_s/fine
        end do
        wrong = 0; lost = 0; close_calls = 0; error = 0; largest = 0
        do k = 1, births
            b = a*(1 - e*sqrt(given(1, k))*cos(given(2, k)))
            u = km*v*given(4, k)/b
            w = km*v**2*(1 - given(4, k)**2)/(2*b)
            h = km*v**2/2
            first = ceiling(given(1, k)*fine)
            call cubic_spline_eval(f%flux, given(1, k), flux, flux_s)
            momentum = u*flux(2) - (chi(first) - flux(1)*f%psi_s*(first - given(1, k)*fine)/fine)
            widest = 0
            do i = first, nint(edge*fine)
                r = sqrt(real(i, dp)/fine)
                call cubic_spline_eval(f%flux, r**2, flux, flux_s)
                u = (momentum + chi(i))/flux(2)
                ! u^2 B^2/(2 km) + w B = h
                b = 2*h/(w + sqrt(w**2 + 2*h*u**2/km))
                cosine = (1 - b/a)/(e*r)
                widest = max(widest, abs(cosine))
            end do
            reached = widest <= 1
            ! the error of the field decides
            if (abs(widest - 1) < 1e-4_dp) then
                close_calls = close_calls + 1
                cycle
            end if
            if (reached .neqv. ends(k)%kind == END_LOST) wrong = wrong + 1
            if (.not. reached) cycle
            lost = lost + 1
            error = max(error, abs(ends(k)%s_end - edge))
            largest = max(largest, abs(cos(ends(k)%theta) - cosine))
        end do
        print '(a,3i5,2es10.2)', 'lost by the invariants, others in the orbits, too close, errors '// &
            'of s and cos(theta) at the edge: ', lost, wrong, close_calls, error, largest
        if (close_calls > births/20) error stop 'too few tested'
        if (lost < 50 .or. lost > births - 50) error stop 'nothing tested'
        if (wrong > 0 .or. error > 1e-9_dp .or. largest > 5e-5_dp) error stop 'invariants'
    end subroutine invariants

    ! |B| of a file whose harmonics are polynomials in s over r^mod(m, 2).
    subroutine booz_xform()
        integer, parameter :: ns = 21, m(4) = [0, 1, 2, 3], n(4) = [0, 4, -4, 8]
        real(dp), parameter :: r(3) = [0.1_dp, 0.6_dp, 1.0_dp], theta(2) = [0.4_dp, 3.0_dp], &
            zeta(2) = [0.2_dp, 1.1_dp]
        real(dp), allocatable :: b(:, :, :)
        real(dp) :: expected, error
        integer :: surfaces(ns - 1), file, modes, pack, id(5), i, j, k, l
        surfaces = [(j, j=2, ns)]
        call ok(nf90_create('boozmn_test.nc', NF90_CLOBBER, file))
        call ok(nf90_def_dim(file, 'mn_modes', 4, modes))
        call ok(nf90_def_dim(file, 'comput_surfs', ns - 1, pack))
        call ok(nf90_def_var(file, 'ns_b', NF90_INT, id(1)))
        call ok(nf90_def_var(file, 'ixm_b', NF90_INT, [modes], id(2)))
        call ok(nf90_def_var(file, 'ixn_b', NF90_INT, [modes], id(3)))
        call ok(nf90_def_var(file, 'jlist', NF90_INT, [pack], id(4)))
        call ok(nf90_def_var(file, 'bmnc_b', NF90_DOUBLE, [modes, pack], id(5)))
        call ok(nf90_enddef(file))
        call ok(nf90_put_var(file, id(1), ns))
        call ok(nf90_put_var(file, id(2), m))
        call ok(nf90_put_var(file, id(3), n))
        call ok(nf90_put_var(file, id(4), surfaces))
        call ok(nf90_put_var(file, id(5), reshape([((harmonic(l, (j - 1.5_dp)/(ns - 1)), l=1, 4), &
            j=2, ns)], [4, ns - 1])))
        call ok(nf90_close(file))
        call booz_xform_strength('boozmn_test.nc', r, theta, zeta, b, status)
        if (status /= 0) error stop 'boozmn file'
        error = 0
        do k = 1, size(zeta)
            do j = 1, size(theta)
                do i = 1, size(r)
                    expected = sum([(harmonic(l, r(i)**2)*cos(m(l)*theta(j) - n(l)*zeta(k)), l=1, 4)])
                    error = max(error, abs(b(i, j, k) - expected))
                end do
            end do
        end do
        print '(a,es10.2)', '|B| of the file: ', error
        if (error > 1e-12_dp) error stop '|B| of the file'
    end subroutine booz_xform

    !> Harmonic l of the file, with m = l - 1.
    pure real(dp) function harmonic(l, s)
        integer, intent(in) :: l
        real(dp), intent(in) :: s
        harmonic = (1.0_dp/l + 0.3_dp*s - 0.2_dp*l*s**2 + 0.1_dp*s**3)*sqrt(s)**mod(l - 1, 2)
    end function harmonic

    subroutine ok(code)
        integer, intent(in) :: code
        if (code /= NF90_NOERR) error stop 'netCDF'
    end subroutine ok

    subroutine flat(density, temperature, rate)
        real(dp), intent(in) :: density, temperature, rate(:)
        call boozer_mc_profiles(f, spread_over(density, size(rate)), &
            spread_over(temperature, size(rate)), rate, status)
        if (status /= BOOZER_MC_OK) error stop 'profiles'
    end subroutine flat

    pure function spread_over(x, n) result(y)
        real(dp), intent(in) :: x
        integer, intent(in) :: n
        real(dp) :: y(n)
        y = x
    end function spread_over

    pure real(dp) function fraction_of(x)
        real(dp), intent(in) :: x
        fraction_of = x - floor(x)
    end function fraction_of

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end program test_boozer_mc
