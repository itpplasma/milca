module island_orbit_pendulum
    ! The pendulum oracle of test_island_diagnostics, I = r^2/2,
    ! H = I/2 + s (I - Is)^2/2 - eps cos(2 theta - phi - alpha), with
    ! B_phi = R so that (B_R, B_Z) is the section velocity. component 0 is
    ! B, 1 is dB/deps and 2 is dB/dalpha.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_equilibrium_state, only: field_jet_t, EQ_JET
    implicit none
    real(dp), parameter :: centre(2) = [10.0_dp, 0.0_dp], is = 0.25_dp, shear = 2
    type, extends(field_jet_t) :: pendulum_jet_t
        real(dp) :: eps = 1.0e-3_dp, alpha = 0.6_dp
        integer :: component = 0
    contains
        procedure :: sample => pendulum_sample
        procedure :: jet => pendulum_jet
    end type
contains
    subroutine pendulum_jet(field, point, jet, status)
        class(pendulum_jet_t), intent(in) :: field
        real(dp), intent(in) :: point(3)
        real(dp), intent(out) :: jet(3, EQ_JET)
        integer, intent(out) :: status
        real(dp) :: x, z, r2, c, s, amp, p(6), q(6), h(6), vt(6), ex(6), ez(6)
        jet = 0; status = 1
        x = point(1) - centre(1); z = point(2); r2 = x*x + z*z
        if (r2 < 0.2_dp**2 .or. r2 > 1.3_dp**2) return
        c = cos(point(3) + field%alpha); s = sin(point(3) + field%alpha)
        amp = field%eps; vt = 0
        select case (field%component)
        case (0)
            vt = [0.5_dp + shear*(r2/2 - is), shear*x, shear*z, shear, 0.0_dp, shear]
            jet(3, :3) = [point(1), 1.0_dp, 0.0_dp]
        case (1)
            amp = 1
        case (2)
            ! d/dalpha of (cos, sin) is (-sin, cos)
            c = -sin(point(3) + field%alpha); s = cos(point(3) + field%alpha)
        end select
        ! sin(2 theta - phi - alpha) r^2 = 2 x z cos - (x^2 - z^2) sin
        p = [2*x*z*c - (x*x - z*z)*s, 2*z*c - 2*x*s, 2*x*c + 2*z*s, -2*s, 2*c, 2*s]
        q = [1/r2**2, -4*x/r2**3, -4*z/r2**3, -4/r2**3 + 24*x*x/r2**4, &
             24*x*z/r2**4, -4/r2**3 + 24*z*z/r2**4]
        h = -2*amp*product_jet(p, q)
        ex = [x, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
        ez = [z, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
        jet(1, :) = product_jet(h, ex) - product_jet(vt, ez)
        jet(2, :) = product_jet(h, ez) + product_jet(vt, ex)
        status = 0
    end subroutine

    pure function product_jet(u, v) result(w)
        ! Second-order jet of u v in (value, x, z, xx, xz, zz).
        real(dp), intent(in) :: u(6), v(6)
        real(dp) :: w(6)
        w = [u(1)*v(1), u(2)*v(1) + u(1)*v(2), u(3)*v(1) + u(1)*v(3), &
             u(4)*v(1) + 2*u(2)*v(2) + u(1)*v(4), &
             u(5)*v(1) + u(2)*v(3) + u(3)*v(2) + u(1)*v(5), &
             u(6)*v(1) + 2*u(3)*v(3) + u(1)*v(6)]
    end function

    subroutine pendulum_sample(field, points, values, statuses)
        class(pendulum_jet_t), intent(in) :: field
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: values(:, :)
        integer, intent(out) :: statuses(:)
        real(dp) :: jet(3, EQ_JET), point(3)
        integer :: i
        values = 0
        do i = 1, size(points, 2)
            point = 0
            point(:size(points, 1)) = points(:, i)
            call field%jet(point, jet, statuses(i))
            values(:3, i) = jet(:, 1)
        end do
    end subroutine
end module

program test_island_orbit_derivative
    ! Parameter derivatives of island periodic orbits and residues against
    ! the analytic pendulum, against central differences of re-solved orbits
    ! of the helical-coil vacuum field, and the field-line map Jacobian
    ! against map_stability's centred map differences.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use island_orbit_pendulum, only: pendulum_jet_t, centre, is, shear
    use nn_vacuum_fixture, only: coils, make_coil, r0, ftor, current
    use milca_coil_jet_field, only: coil_jet_field_t
    use milca_island_diagnostics, only: equilibrium_lines
    use neo_island_measure, only: trace_options_t, field_line_trace, &
        map_stability
    use milca_island_sensitivity, only: island_orbit_derivative_t, &
        island_orbit_derivative
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    character(16) :: mode
    call get_command_argument(1, mode)
    select case (trim(mode))
    case ('pendulum')
        call pendulum_case()
    case ('coil')
        call make_coil()
        call coil_case([5.52_dp, 0.0_dp])
        call coil_case([6.7_dp, 0.0_dp])
    case ('scan')
        call make_coil()
        call coil_scan()
    case default
        error stop 'usage: test_island_orbit_derivative pendulum|coil|scan'
    end select
contains
    subroutine pendulum_case()
        type(pendulum_jet_t) :: field, tangents(2)
        type(trace_options_t) :: opt
        type(island_orbit_derivative_t) :: o, xp
        real(dp) :: r, theta, nu, rate, dx_alpha(2)
        opt%fixed_steps = 256; opt%root_tol = 1.0e-12_dp
        tangents(1)%component = 1; tangents(2)%component = 2
        r = sqrt(2*is); theta = field%alpha/2
        call island_orbit_derivative(field, tangents, centre + r*[cos(theta), &
            sin(theta)] + [0.002_dp, -0.003_dp], 0.0_dp, 2, opt, o)
        if (o%status /= 0) error stop 'pendulum O-point'
        nu = 8*pi*sqrt(shear*field%eps); rate = 2*pi*sqrt(shear/field%eps)
        dx_alpha = r/2*[-sin(theta), cos(theta)]
        print '(a,i0,5es12.4)', 'O newton/position/dx_alpha/dx_eps/dres_eps/dres_alpha ', &
            o%newton_steps, norm2(o%x - centre - r*[cos(theta), sin(theta)]), &
            norm2(o%dx(:, 2) - dx_alpha)/norm2(dx_alpha), norm2(o%dx(:, 1))*field%eps/r, &
            abs(o%dresidue(1)/(rate*sin(nu)) - 1), abs(o%dresidue(2))
        if (norm2(o%x - centre - r*[cos(theta), sin(theta)]) > 1.0e-8_dp) &
            error stop 'pendulum O position'
        if (norm2(o%dx(:, 2) - dx_alpha) > 1.0e-7_dp*norm2(dx_alpha)) &
            error stop 'O-point dx/dalpha'
        if (norm2(o%dx(:, 1))*field%eps > 1.0e-8_dp*r) error stop 'O-point dx/deps'
        if (abs(o%dresidue(1)/(rate*sin(nu)) - 1) > 1.0e-6_dp) &
            error stop 'O-point dresidue/deps'
        if (abs(o%dresidue(2)) > 1.0e-7_dp) error stop 'O-point dresidue/dalpha'
        if (abs(o%ddeterminant(1))*field%eps > 1.0e-9_dp) &
            error stop 'O-point determinant derivative'
        theta = (pi + field%alpha)/2
        call island_orbit_derivative(field, tangents, centre + r*[cos(theta), &
            sin(theta)], 0.0_dp, 2, opt, xp)
        if (xp%status /= 0) error stop 'pendulum X-point'
        print '(a,i0,2es12.4)', 'X newton/dres_eps/dres_alpha ', xp%newton_steps, &
            abs(xp%dresidue(1)/(-rate*sinh(nu)) - 1), abs(xp%dresidue(2))
        if (abs(xp%dresidue(1)/(-rate*sinh(nu)) - 1) > 1.0e-6_dp) &
            error stop 'X-point dresidue/deps'
        call island_orbit_derivative(field, tangents, centre, 0.0_dp, 2, opt, xp)
        if (xp%status /= 2) error stop 'domain failure accepted'
        call island_orbit_derivative(field, tangents, o%x, 0.0_dp, 0, opt, xp)
        if (xp%status /= 1) error stop 'zero turns accepted'
        print '(a)', 'PASS: periodic orbit and residue derivatives against the pendulum'
    end subroutine

    subroutine coil_fields(i, f, base, tangents)
        ! base: coil current i and vacuum F = R B_phi = f; tangents: d/di, d/df.
        real(dp), intent(in) :: i, f
        type(coil_jet_field_t), intent(out) :: base, tangents(2)
        base%coils = coils; base%currents = [i]; base%ftor = f
        tangents(1)%coils = coils; tangents(1)%currents = [1.0_dp]
        tangents(2)%coils = coils; tangents(2)%currents = [0.0_dp]
        tangents(2)%ftor = 1
    end subroutine

    subroutine coil_solve(i, f, seed, report)
        real(dp), intent(in) :: i, f, seed(2)
        type(island_orbit_derivative_t), intent(out) :: report
        type(coil_jet_field_t) :: base, tangents(2)
        type(trace_options_t) :: opt
        opt%fixed_steps = 256; opt%root_tol = 1.0e-12_dp
        call coil_fields(i, f, base, tangents)
        call island_orbit_derivative(base, tangents, seed, 0.0_dp, 1, opt, report)
        if (report%status /= 0) then
            print '(a,i0,a,i0,a,es10.2,a,2es23.15)', 'status ', report%status, &
                ' newton ', report%newton_steps, ' closure ', report%closure, &
                ' current/F ', i, f
            error stop 'coil periodic orbit'
        end if
    end subroutine

    subroutine coil_case(seed)
        real(dp), intent(in) :: seed(2)
        type(island_orbit_derivative_t) :: o, plus, minus
        type(coil_jet_field_t) :: base, tangents(2)
        type(trace_options_t) :: opt
        real(dp) :: jac(2, 2), finish(2), closure, kappa(2), h, ex(2:7), er(2:7)
        integer :: p, k, st
        call coil_solve(current, ftor, seed, o)
        ! The same discrete map without variational components closes at x.
        opt%fixed_steps = 256; opt%map_delta = 1.0e-5_dp
        call coil_fields(current, ftor, base, tangents)
        call field_line_trace(equilibrium_lines(base), o%x, 0.0_dp, 1.0_dp, opt, finish, st)
        call map_stability(equilibrium_lines(base), o%x, 0.0_dp, 1.0_dp, opt, jac, closure, st)
        if (st /= 0) error stop 'coil stability'
        print '(a,2f12.8,a,i0,a,es10.2,a,f12.8,a,es10.2,a,es10.2)', 'x ', o%x, &
            ' newton ', o%newton_steps, ' closure ', norm2(finish - o%x), &
            ' residue ', o%residue, ' DM vs centred map ', &
            maxval(abs(jac - o%jac))/maxval(abs(o%jac)), ' det-1 ', o%determinant - 1
        if (norm2(finish - o%x) > 1.0e-11_dp) error stop 'coil closure'
        if (maxval(abs(jac - o%jac)) > 1.0e-6_dp*maxval(abs(o%jac))) &
            error stop 'coil map Jacobian'
        kappa = [current, ftor]
        do p = 1, 2
            do k = 2, 7
                h = kappa(p)*10.0_dp**(-k)
                if (p == 1) then
                    call coil_solve(current + h, ftor, o%x, plus)
                    call coil_solve(current - h, ftor, o%x, minus)
                else
                    call coil_solve(current, ftor + h, o%x, plus)
                    call coil_solve(current, ftor - h, o%x, minus)
                end if
                ex(k) = norm2((plus%x - minus%x)/(2*h) - o%dx(:, p))/norm2(o%dx(:, p))
                er(k) = abs((plus%residue - minus%residue)/(2*h) - o%dresidue(p)) &
                    /abs(o%dresidue(p))
                print '(a,i0,a,es8.1,2(a,es10.3),a,es10.3)', 'parameter ', p, &
                    ' h/kappa ', 10.0_dp**(-k), ' kappa dx/dkappa ', &
                    norm2(o%dx(:, p))*kappa(p), ' rel. error x ', ex(k), &
                    ' residue ', er(k)
            end do
            ! Central differences converge as h^2 until the root tolerance
            ! dominates; one step of 10 from 1e-2 gains a factor 100.
            if (ex(3) > 0.02_dp*ex(2) .or. er(3) > 0.02_dp*er(2)) &
                error stop 'no second-order convergence of central differences'
            if (minval(ex) > 1.0e-8_dp .or. minval(er) > 1.0e-7_dp) &
                error stop 'orbit derivative against central differences'
        end do
        ! Scaling B leaves the field lines unchanged: I d/dI + F d/dF = 0.
        print '(a,2es10.2)', 'scale invariance x, residue ', &
            norm2(matmul(o%dx, kappa))/norm2(o%dx(:, 1)*kappa(1)), &
            abs(dot_product(o%dresidue, kappa))/abs(o%dresidue(1)*kappa(1))
        if (norm2(matmul(o%dx, kappa)) > 1.0e-9_dp*norm2(o%dx(:, 1)*kappa(1)) .or. &
            abs(dot_product(o%dresidue, kappa)) > 1.0e-9_dp*abs(o%dresidue(1)*kappa(1))) &
            error stop 'field-line scale invariance'
        print '(a)', 'PASS: coil periodic orbit derivatives against re-solved orbits'
    end subroutine

    subroutine coil_scan()
        ! O-point and residue against the coil current, with the exact
        ! derivative and the central difference (h = 1e-4 I) at each point.
        type(island_orbit_derivative_t) :: o, plus, minus
        real(dp) :: i, h, seed(2), fdx, fdr
        integer :: k
        seed = [5.52_dp, 0.0_dp]
        print '(a)', 'current_MA,R_m,Z_m,residue,dR_dI_m_per_MA,dR_dI_fd_m_per_MA,'// &
            'dres_dI_per_MA,dres_dI_fd_per_MA'
        do k = 0, 10
            i = current*(0.9_dp + 0.02_dp*k); h = 1.0e-4_dp*i
            call coil_solve(i, ftor, seed, o)
            call coil_solve(i + h, ftor, o%x, plus)
            call coil_solve(i - h, ftor, o%x, minus)
            fdx = (plus%x(1) - minus%x(1))/(2*h); fdr = (plus%residue - minus%residue)/(2*h)
            print '(f8.4,7(",",es23.15))', i*1.0e-6_dp, o%x, o%residue, &
                o%dx(1, 1)*1.0e6_dp, fdx*1.0e6_dp, o%dresidue(1)*1.0e6_dp, fdr*1.0e6_dp
            if (abs(fdx - o%dx(1, 1)) > 1.0e-6_dp*abs(o%dx(1, 1))) error stop 'scan dR/dI'
            if (abs(fdr - o%dresidue(1)) > 1.0e-6_dp*abs(o%dresidue(1))) &
                error stop 'scan dresidue/dI'
            seed = o%x
        end do
    end subroutine
end program
