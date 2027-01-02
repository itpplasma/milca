module circular_torus
    !! Concentric circles of radius a rho around R = r0 with iota = iota0 rho^(-shear).
    !! lambda = -(a rho/r0) sin(theta) gives B ~ 1/R up to (a/r0)^2
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    implicit none
    type, extends(flux_equilibrium_t) :: torus_t
        real(dp) :: a = 0.5_dp, r0 = 100, b0 = 2, iota0 = 0.7_dp, shear = 0
        real(dp) :: up = 1 !! direction of theta
        !> B is multiplied by 1 + 2 helical rho^2 cos(2 theta - periods zeta) for r0 >> a
        real(dp) :: helical = 0
        integer :: periods = 0
    contains
        procedure :: evaluate
    end type torus_t
contains
    subroutine evaluate(self, rho, theta, zeta, point)
        class(torus_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        real(dp) :: r, ct, st, cz, sz, h(3), v(3), wave(2)
        ct = cos(theta); st = sin(theta); cz = cos(zeta); sz = sin(zeta)
        r = self%r0 + self%a*rho*ct
        h = [cz, sz, 0.0_dp]; v = [0.0_dp, 0.0_dp, self%up]
        point%x = r*h + self%a*rho*st*v
        point%xu(:, 1) = self%a*(ct*h + st*v)
        point%xu(:, 2) = self%a*rho*(-st*h + ct*v)
        point%xu(:, 3) = r*[-sz, cz, 0.0_dp]
        point%xuu(:, 1, 2) = point%xu(:, 2)/rho
        point%xuu(:, 2, 2) = -rho*point%xu(:, 1)
        point%xuu(:, 1, 3) = self%a*ct*[-sz, cz, 0.0_dp]
        point%xuu(:, 2, 3) = -self%a*rho*st*[-sz, cz, 0.0_dp]
        point%xuu(:, 3, 3) = -r*h
        point%xuu(:, 2, 1) = point%xuu(:, 1, 2)
        point%xuu(:, 3, 1) = point%xuu(:, 1, 3)
        point%xuu(:, 3, 2) = point%xuu(:, 2, 3)
        point%psi1 = self%b0*self%a**2*rho; point%psi2 = self%b0*self%a**2
        point%iota = self%iota0*rho**(-self%shear)
        point%iota1 = -self%shear*point%iota/rho
        point%density = 1
        associate (e => self%a/self%r0)
            point%lam0(:2) = -e*st*[rho, 1.0_dp]
            point%lam([1, 3, 4]) = e*[-rho*ct, -ct, rho*st]
        end associate
        ! lambda = helical rho^2 sin(2 theta - periods zeta) more
        wave = self%helical*[cos(2*theta - self%periods*zeta), sin(2*theta - self%periods*zeta)]
        associate (n => self%periods)
            point%lam0 = point%lam0 + wave(2)*[rho**2, 2*rho, 2.0_dp]
            point%lam = point%lam + [2*rho**2*wave(1), -n*rho**2*wave(1), 4*rho*wave(1), &
                -4*rho**2*wave(2), 2*n*rho**2*wave(2), -2*n*rho*wave(1), -n**2*rho**2*wave(2)]
        end associate
    end subroutine evaluate
end module circular_torus

program test_itg_lines
    !! Turbulence laws of field lines (docs/profile-transport.md, "Stellarator turbulence")
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use circular_torus, only: torus_t
    use milca_gk_line, only: gk_line_t, gk_species_t, gk_line_setup, gk_line_root
    use milca_itg_lines, only: field_line, itg_line, itg_faces
    use milca_profile_turbulence, only: turbulent_line_t, turbulent_lines
    use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse, geometry_chart
    use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
        profile_solve, profile_observables, inputs, observables
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), qe = 1.602176634e-19_dp, me = 9.1093837e-31_dp
    character(16) :: which
    call get_command_argument(1, which)
    select case (which)
    case ('circular'); call circular()
    case ('faces'); call faces()
    case ('fluxes'); call fluxes()
    case ('tangent'); call tangent()
    case ('wells'); call wells()
    case default; error stop 'unknown case'
    end select
contains
    subroutine circular()
        !! r0 >> a: |grad x| = 1, B = B_r and both drifts are bad where
        !! cos(theta) + shear (theta - theta0) sin(theta) > 0, for every sense of field and angles
        type(torus_t) :: eq
        real(dp), parameter :: rho = 0.6_dp, turns = 3
        integer, parameter :: n = 3000, fine = 300000
        real(dp) :: fq, fs, gx, share, theta0, x, worst, line(8, 33), angle(33), twist(33), fields
        integer :: i, k, status
        worst = 0; fields = 0
        do i = 0, 31
            eq = torus_t(b0=2.0_dp*sign_of(i, 0), iota0=0.7_dp*sign_of(i, 1), up=sign_of(i, 2), &
                shear=0.8_dp*ibits(i, 3, 1))
            theta0 = pi*ibits(i, 4, 1)
            call itg_line(eq, rho, theta0, 0.3_dp, eq%a, abs(eq%b0), &
                turns*2*pi*eq%r0/eq%a/abs(eq%iota0*rho**(-eq%shear)), n, fq, fs, gx, status)
            if (status /= 0) error stop 'field line'
            share = 0
            do k = 1, fine
                x = turns*2*pi*((k - 0.5_dp)/fine - 0.5_dp)
                if (cos(theta0 + x) + eq%shear*x*sin(theta0 + x) > 0) share = share + 1.0_dp/fine
            end do
            worst = max(worst, abs(fq - share - 0.2_dp), abs(fs - share - 0.4_dp), abs(gx - 1))
            ! Fields of thin circles: B/B_r = |grad x| = 1, |grad y|^2 = 1 + shear^2 x^2 and both
            ! drifts a/r0 (cos + shear x sin) for grad y, a/r0 sin for grad x with
            ! grad x.grad y = shear x
            eq%r0 = 1.0e4_dp
            angle = [(turns*2*pi*(k - 17)/33.0_dp, k=1, 33)]
            call field_line(eq, rho, theta0, 0.3_dp, eq%a, abs(eq%b0), &
                turns*2*pi*eq%r0/eq%a/abs(eq%iota0*rho**(-eq%shear))/33, line, status)
            if (status /= 0) error stop 'fields of the line'
            twist = eq%shear*angle
            fields = max(fields, maxval(abs(line(1:2, :) - 1)), &
                maxval(abs(line(3, :)/(1 + twist**2) - 1)), &
                maxval(abs(line(5:6, :)*eq%r0/eq%a - spread(cos(theta0 + angle) &
                + twist*sin(theta0 + angle), 1, 2))/spread(1 + abs(twist), 1, 2)), &
                maxval(abs(line(4, :)*line(7, :)*eq%r0/eq%a - twist*sin(theta0 + angle))/(1 + abs(twist))), &
                maxval(abs(abs(line(4, :)) - abs(twist))/(1 + abs(twist))), &
                maxval(abs(abs(line(7:8, :)*eq%r0/eq%a) - spread(abs(sin(theta0 + angle)), 1, 2))))
        end do
        print '(a, es9.1)', 'fields at the points, 32 cases:    ', fields
        if (fields > 1.0e-3_dp) error stop 'fields'
        print '(a, es9.1)', 'averages along the line, 32 cases: ', worst
        ! Points n of the line, 14 changes of sign, and the inverse aspect ratio rho a/r0
        if (worst > 5.0e-3_dp) error stop 'averages'
    end subroutine circular

    subroutine wells()
        !! The points that turbulent_lines gives the line of a heliotron, 20 helical wells per turn,
        !! resolve an ion mode: omega differs by 2.5 % from that on a line four times finer, with half
        !! of the points by 13 %
        type(torus_t) :: eq
        type(profile_geometry_t) :: g
        type(turbulent_line_t) :: self(1)
        complex(dp) :: omega(2)
        real(dp), allocatable :: fine(:, :)
        integer :: status
        eq = torus_t(r0=3.3_dp, iota0=0.5_dp, helical=0.2_dp, periods=10)
        call geometry_chart(eq, eq%periods, 1.0_dp, eq%r0, 40, 0.9_dp, g, status)
        if (status == 0) call turbulent_lines(eq, eq%periods, 1.0_dp, g, [23], self, status)
        if (status /= 0) error stop 'line with helical wells'
        allocate (fine(8, 4*size(self(1)%line, 2)))
        call field_line(eq, 0.50625_dp, 0.0_dp, 0.0_dp, self(1)%minor, self(1)%field, &
            self(1)%dl/4, fine, status)
        if (status /= 0) error stop 'finer line with helical wells'
        omega = [mode(self(1)%line, self(1)%dl), mode(fine, self(1)%dl/4)]
        print '(a, i5, 4f9.5, es9.1)', 'points, modes, difference:  ', size(self(1)%line, 2), omega, &
            abs(omega(1)/omega(2) - 1)
        if (abs(omega(1)/omega(2) - 1) > 0.05_dp) error stop 'points along the line'
    end subroutine wells

    complex(dp) function mode(line, dl) result(omega)
        real(dp), intent(in) :: line(:, :), dl
        type(gk_line_t) :: t
        complex(dp) :: phi(size(line, 2))
        integer :: status
        t%dl = dl; t%bmag = line(1, :); t%wave2 = line(3, :)/line(1, :)**2
        t%curvature = line(5, :); t%gradb = line(6, :)
        call gk_line_setup(t, 14, 6, 10, 2)
        omega = (0.09_dp, 0.13_dp); phi = 0
        call gk_line_root(t, [gk_species_t(fprim=1.0_dp, tprim=3.0_dp), gk_species_t(charge=-1.0_dp, &
            mass=1/1836.0_dp, fprim=1.0_dp, tprim=3.0_dp, nu=0.1_dp)], 0.35_dp, 1.0e-7_dp, omega, phi, status)
        if (status /= 0 .or. aimag(omega) <= 0) error stop 'mode of the line'
    end function mode

    pure real(dp) function sign_of(i, bit)
        integer, intent(in) :: i, bit
        sign_of = 1 - 2*ibits(i, bit, 1)
    end function sign_of

    subroutine faces()
        !! Lines of 24 pi a stay at theta = 0 and pi, where H = 1 and 0, so that
        !!   threshold = 0.277 (1.4^-1.697 + 0.4^-1.697)/2,
        !!   strength = 0.857 (1.2^0.756 + 0.2^0.756)/2
        type(torus_t) :: eq
        type(profile_geometry_t) :: g
        real(dp) :: limit, strong, error(3)
        real(dp), parameter :: tesla = 1.7_dp
        integer :: status
        eq = torus_t(r0=1.0e4_dp)
        call geometry_chart(eq, 1, tesla, eq%r0, 40, 0.9_dp, g, status)
        if (status == 0) call itg_faces(eq, 1, tesla, g, status)
        if (status /= 0) error stop 'faces'
        limit = 0.277_dp*(1.4_dp**(-1.697_dp) + 0.4_dp**(-1.697_dp))/2*eq%r0/eq%a
        strong = 0.857_dp*(1.2_dp**0.756_dp + 0.2_dp**0.756_dp)/2/(eq%r0*(eq%b0*tesla)**2)
        ! Fit of the electron flux at rho = 0.5, between the faces 22 and 23: 0.4125,
        ! 2.4425, 1.125, -1.45
        error = [maxval(abs(g%line_limit(20:)/limit - 1)), &
            maxval(abs(g%line_strength(20:)/strong - 1)), &
            maxval(abs((5*g%line_electron(:, 22) + 13*g%line_electron(:, 23))/18 &
                /[0.4125_dp/(eq%a*(eq%b0*tesla)**2), 2.4425_dp, 1.125_dp, -1.45_dp] - 1))]
        print '(a, 3es9.1)', 'threshold, strength, electrons: ', error
        if (maxval(error) > 1.0e-3_dp) error stop 'coefficients of the faces'
    end subroutine faces

    subroutine plasma(field, n, g, model, input)
        !! Circles of radius 0.5 m around R = 5.5 m, density ~ exp(-0.6 rho)
        real(dp), intent(in) :: field
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: g
        type(profile_model_t), intent(out) :: model
        type(profile_input_t), intent(out) :: input
        integer :: j
        call geometry_ellipse(5.5_dp, 0.5_dp, 1.0_dp, field, [0.9_dp], n, 0.9_dp, g)
        allocate (g%line_limit(n), source=6.0_dp)
        allocate (g%line_strength(n), source=1.2_dp/(5.5_dp*field**2))
        allocate (g%line_electron(4, n))
        g%line_electron = spread([0.4_dp/(0.5_dp*field**2), 2.4_dp, 1.1_dp, -1.4_dp], 2, n)
        model%zeff = 1.5_dp
        allocate (input%heat_e(0:n), input%heat_i(0:n), input%density(0:n))
        allocate (input%loss(0:n), input%particles(0:n), source=0.0_dp)
        input%heat_e = [(2.0e5_dp*exp(-(g%rho(j)/0.3_dp)**2), j=0, n)]
        input%heat_i = input%heat_e/2
        input%density = [(6.0e19_dp*exp(-0.6_dp*g%rho(j)), j=0, n)]
        input%edge_te = 600; input%edge_ti = 500
    end subroutine plasma

    subroutine fluxes()
        !! Ions at large stiffness: -d ln T_i/drho = (a/R) 6 (1 + T_i/T_e)/2 + 1.10 0.6.
        !! Electrons: heat of the sources against
        !!   n T_e^2.5 m_e^0.5/(e B a)^2 0.4 w^2.4 (w/0.6 - 1)^1.1 (Z_eff T_e/T_i)^-1.4
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        integer, parameter :: n = 80
        real(dp) :: te(0:n), ti(0:n), h, w, power, heat, error(2)
        integer :: j
        call plasma(2.5_dp, n, g, model, input)
        model%line_stiffness = 1.0e3_dp; model%width = 1.0e-4_dp
        model%electron_share = 0; model%exchange = 0; model%axisymmetric = 0
        model%bremsstrahlung = 0
        call profile_solve(g, model, input, 3.0e3_dp, state)
        if (state%status /= 0) error stop 'no steady state'
        te = exp(state%u(1, :)); ti = exp(state%u(2, :)); h = g%edge/n
        error = 0; heat = input%heat_e(0)*g%volume(0)
        do j = 10, n
            error(1) = max(error(1), abs(log(ti(j - 1)/ti(j))/h &
                /(3*(1 + (ti(j - 1) + ti(j))/(te(j - 1) + te(j)))*0.5_dp/5.5_dp + 0.66_dp) - 1))
        end do
        do j = 1, n
            w = log(te(j - 1)/te(j))/h
            if (j > 1) heat = heat + input%heat_e(j - 1)*g%volume(j - 1)
            associate (t => (te(j - 1) + te(j))/2, ion => (ti(j - 1) + ti(j))/2, &
                    dens => (input%density(j - 1) + input%density(j))/2, r => (j - 0.5_dp)*h)
                power = 4*pi**2*5.5_dp*0.5_dp*r*dens*qe*t**2.5_dp*sqrt(me/qe)/(2.5_dp*0.5_dp)**2 &
                    *0.4_dp*w**2.4_dp*(w/0.6_dp - 1)**1.1_dp*(1.5_dp*t/ion)**(-1.4_dp)
            end associate
            error(2) = max(error(2), abs(power/heat - 1))
        end do
        print '(a, 2es9.1)', 'ion threshold, electron flux: ', error
        ! Excess over the threshold ~ 1/stiffness, rounding of the electron gradients by
        ! (0.02/2 w)^2, ratio of temperatures (T_1 - T_2)/T against ln(T_1/T_2)
        if (maxval(error) > 3.0e-3_dp) error stop 'fluxes'
    end subroutine fluxes

    subroutine tangent()
        !! Derivatives of the observables in density, edge, coefficients and field against central
        !! differences
        type(profile_geometry_t) :: g
        type(profile_model_t) :: model
        type(profile_input_t) :: input
        type(profile_state_t) :: state
        integer, parameter :: n = 20, tried(8) = [1, 3, 4, 5, 6, 7, 9, 17]
        real(dp), parameter :: h = 1.0e-4_dp
        real(dp) :: change(observables, inputs), other(observables, inputs), v(observables, 2), &
            value(observables), before(3, 0:n), f, worst, error
        integer :: i, k
        call plasma(2.5_dp, n, g, model, input)
        call profile_solve(g, model, input, 3.0e3_dp, state)
        if (state%status /= 0) error stop 'no steady state'
        call profile_observables(g, model, input, state, value, change)
        before = state%u; worst = 0
        do i = 1, size(tried)
            do k = 1, 2
                f = 1 + h*(2*k - 3)
                call plasma(merge(f, 1.0_dp, tried(i) == 17)*2.5_dp, n, g, model, input)
                select case (tried(i))
                case (1); input%heat_e = f*input%heat_e
                case (3); input%density = f*input%density
                case (4); input%edge_te = f*input%edge_te
                case (5); input%edge_ti = f*input%edge_ti
                case (6); model%line_limit = f
                case (7); model%line_stiffness = f
                case (9); model%line_electron = f
                end select
                call profile_solve(g, model, input, 0.0_dp, state, start=before)
                if (state%status /= 0) error stop 'no steady state'
                call profile_observables(g, model, input, state, v(:, k), other)
            end do
            error = maxval(abs(log(v([1, 2, 4], 2)/v([1, 2, 4], 1))/log((1 + h)/(1 - h)) &
                - change([1, 2, 4], tried(i))))
            print '(i3, 3f9.4, es10.1)', tried(i), change([1, 2, 4], tried(i)), error
            worst = max(worst, error)
        end do
        if (worst > 1.0e-5_dp) error stop 'tangent'
    end subroutine tangent
end program test_itg_lines
