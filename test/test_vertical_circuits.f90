!> Vertical instability with circuits (docs/vertical-stability.md) against its analytical limits.
!> Usage: test_vertical_circuits CASE, surfaces with the wout files of a stellarator without net
!> current and of a tokamak
program test_vertical_circuits
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_vertical_stability
    use milca_vertical_transform
    use milca_vertical_stability_leaves, only: ellipse_balance
    use milca_gs_coils, only: gs_circuit_set_t, gs_coil_filaments
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    implicit none
    save
    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi
    character(32) :: case
    call get_command_argument(1, case)
    select case (case)
    case ('derivative'); call derivative()
    case ('ellipse'); call ellipse()
    case ('field'); call outer_field()
    case ('shafranov'); call shafranov()
    case ('wall'); call wall_limits()
    case ('invariance'); call invariance()
    case ('shift'); call controllable()
    case ('closed'); call closed_derivative()
    case ('surfaces'); call surfaces()
    case default; error stop 'unknown case'
    end select
    print '(2a)', 'PASS ', trim(case)
contains
    function base() result(par)
        real(dp) :: par(PARAMETERS)
        par(PAR_ELONGATION) = 1.6_dp; par(PAR_TRIANGULARITY) = 0.3_dp; par(PAR_MAJOR) = 3
        par(PAR_MINOR) = 1; par(PAR_BETA) = 0.6_dp; par(PAR_INDUCTANCE) = 0.9_dp
        par(PAR_HEIGHT) = 0.1_dp; par(PAR_GAP) = 0.4_dp; par(PAR_SHEET) = 7.0e-7_dp/0.03_dp
        par(PAR_MASS) = 2.0e-5_dp
        par(PAR_CURRENT) = 3.0e6_dp; par(PAR_VOLTAGE) = 100; par(PAR_DELAY) = 1.0e-3_dp
    end function base

    subroutine check(name, got, want, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: got, want, tolerance
        print '(a, t44, 3es16.7)', name, got, want, got/want - 1
        if (.not. abs(got - want) <= tolerance*abs(want)) error stop 'value'
    end subroutine check

    type(vertical_result_t) function run(par, wall, circuits, active, frozen, n) result(result)
        real(dp), intent(in) :: par(PARAMETERS)
        type(vertical_wall_t), intent(in) :: wall
        type(vertical_circuits_t), intent(in) :: circuits
        integer, intent(in) :: active, n
        logical, intent(in) :: frozen
        type(vertical_plasma_t) :: plasma
        integer :: status
        call vertical_plasma_shape(par, n, plasma, status)
        if (status /= VERTICAL_OK) error stop 'plasma'
        call vertical_stability_run(plasma, wall, circuits, active, frozen, par, n, result)
        if (result%status /= VERTICAL_OK) error stop 'run'
    end function run

    !> Two coils above and below in series against each other
    function coils() result(circuits)
        type(vertical_circuits_t) :: circuits
        type(gs_circuit_set_t) :: set
        integer :: status
        allocate (set%coils(3), set%incidence(3, 2))
        set%incidence = 0
        set%coils(1)%rect%r = 3.5_dp; set%coils(1)%rect%z = 2.9_dp
        set%coils(2)%rect%r = 3.5_dp; set%coils(2)%rect%z = -2.9_dp
        set%coils(1:2)%rect%dr = 0.3_dp; set%coils(1:2)%rect%dz = 0.2_dp
        set%coils(1:2)%rect%turns = 20
        set%coils(3)%kind = gs_coil_filaments
        set%coils(3)%fil_r = [4.8_dp, 4.8_dp]; set%coils(3)%fil_z = [0.9_dp, 1.0_dp]
        set%coils(3)%fil_turns = [1.0_dp, 1.0_dp]
        set%incidence(:, 1) = [1, -1, 0]; set%incidence(3, 2) = 1
        call vertical_circuits(set, [2.0e-8_dp, 7.0e-7_dp], 0.05_dp, circuits, status)
        if (status /= VERTICAL_OK) error stop 'circuits'
    end function coils

    pure function empty() result(circuits)
        type(vertical_circuits_t) :: circuits
        allocate (circuits%r(0), circuits%z(0), circuits%radius(0), circuits%turns(0, 0), &
            circuits%resistance(0))
    end function empty

    !> Fourth-order differences: relative error of the step 1e-3 about 1e-10
    subroutine derivative()
        type(vertical_result_t) :: at, near
        type(vertical_wall_t) :: wall
        real(dp), parameter :: weight(4) = [1, -8, 8, -1]/12.0_dp, place(4) = [-2, -1, 1, 2]
        real(dp) :: par(PARAMETERS), moved(PARAMETERS), h, want(OUTPUTS), error, worst
        integer :: p, k, o, i
        wall%exponent = 4
        worst = 0
        do k = 1, 2
            par = base()
            at = run(par, wall, coils(), 1, k == 2, 32)
            do p = 1, PARAMETERS
                h = 1.0e-3_dp*max(abs(par(p)), merge(0.1_dp, 0.0_dp, p <= PAR_HEIGHT))
                want = 0
                do i = 1, 4
                    moved = par; moved(p) = par(p) + place(i)*h
                    near = run(moved, wall, coils(), 1, k == 2, 32)
                    want = want + weight(i)*near%output/h
                end do
                do o = 1, OUTPUTS
                    error = abs(at%gradient(o, p) - want(o))*max(abs(par(p)), h)/abs(at%output(o))
                    worst = max(worst, error)
                    if (error > 1.0e-6_dp) print '(2i4, 2es16.8)', o, p, at%gradient(o, p), want(o)
                end do
            end do
        end do
        print '(a, es10.2)', 'largest relative error', worst
        if (worst > 1.0e-6_dp) error stop 'derivative'
    end subroutine derivative

    !> Straight ellipse with uniform current: force and growth rate without conductors
    subroutine ellipse()
        type(vertical_result_t) :: at
        type(vertical_wall_t) :: wall
        real(dp) :: par(PARAMETERS), k, line
        integer :: i
        wall%present = .false.
        do i = 1, 2
            k = merge(1.3_dp, 1.8_dp, i == 1)
            par = straight(k)
            line = 2*pi*par(PAR_MAJOR)*mu0*par(PAR_CURRENT)**2/(pi*k)
            at = run(par, wall, empty(), 0, .false., 48)
            call check('force, shifted current', at%force/line, &
                (k**2 - k)/((1 + k**2)*(1 + k)), 1.0e-4_dp)
            at = run(par, wall, empty(), 0, .true., 48)
            call check('force, frozen flux', at%inertial**2*par(PAR_MASS)/line, &
                (k**2 - k)/(1 + k**2)**2, 1.0e-4_dp)
        end do
    end subroutine ellipse

    !> Aspect ratio 1000: toroidal terms of the order log(8 R/a) (a/R)
    function straight(k) result(par)
        real(dp), intent(in) :: k
        real(dp) :: par(PARAMETERS)
        par = base()
        par(PAR_TRIANGULARITY) = 0; par(PAR_MAJOR) = 1000; par(PAR_HEIGHT) = 0
        par(PAR_INDUCTANCE) = log(1.65_dp); par(PAR_ELONGATION) = k
    end function straight

    !> A given outer field psi = b R^2/2 + c (R^4 - 4 R^2 Z^2), with the surface current that
    !> cancels it inside a D of aspect ratio 2: force and index follow from the polynomial. In a
    !> slender ring
    !> they are 2 pi I B_Z n with n = -(R/B_Z) dB_Z/dR.
    subroutine outer_field()
        real(dp), parameter :: b = -0.3_dp, c = 0.004_dp
        integer, parameter :: n = 64
        real(dp) :: minor, par(PARAMETERS), slope(2), t(2, n), line(n), force, mean, rz(2, n), &
            index
        type(vertical_plasma_t) :: plasma
        type(vertical_result_t) :: at
        type(vertical_wall_t) :: wall
        integer :: status, i, round
        wall%present = .false.
        do round = 1, 2
            minor = merge(1.0_dp, 0.01_dp, round == 1)
            par = base()
            call surface(minor, rz, t)
            plasma = cancelling(rz, t, b, c)
            par(PAR_MAJOR) = 2; par(PAR_MINOR) = minor
            line = 2*pi/n*norm2(t, 1)*plasma%k
            par(PAR_CURRENT) = sum(line)
            force = 0; mean = 0
            do i = 1, n
                slope = [b + c*(4*rz(1, i)**2 - 8*rz(2, i)**2), 0.0_dp]
                force = force - 2*pi*line(i)*8*c*rz(1, i)**2
                mean = mean + line(i)*slope(1)
            end do
            call vertical_stability_run(plasma, wall, empty(), 0, .false., par, n, at)
            status = at%status
            if (status /= VERTICAL_OK) error stop 'run'
            call check('force of a given field', at%force, force, 1.0e-6_dp)
            call check('mean field', at%field, mean/par(PAR_CURRENT), 1.0e-6_dp)
        end do
        index = -8*c*2.0_dp**2/(b + 4*c*2.0_dp**2)
        call check('field index of a slender ring', at%output(OUT_INDEX), index, 1.0e-3_dp)
        call check('its force 2 pi I B n', at%force, 2*pi*par(PAR_CURRENT)*(b + 16*c)*index, &
            1.0e-3_dp)
    end subroutine outer_field

    subroutine surface(minor, rz, t)
        real(dp), intent(in) :: minor
        real(dp), intent(out) :: rz(:, :), t(:, :)
        integer :: i
        real(dp) :: angle
        do i = 1, size(rz, 2)
            angle = 2*pi*(i - 1)/size(rz, 2)
            rz(:, i) = [2 + minor*cos(angle + 0.2_dp*sin(angle)), 1.4_dp*minor*sin(angle)]
            t(:, i) = minor*[-sin(angle + 0.2_dp*sin(angle))*(1 + 0.2_dp*cos(angle)), &
                1.4_dp*cos(angle)]
        end do
    end subroutine surface

    !> Solves for the ring currents whose flux on the boundary is minus the given one
    function cancelling(rz, t, b, c) result(plasma)
        use fortfem_toroidal_mode_nystrom, only: toroidal_mode_nystrom_t, &
            toroidal_mode_nystrom_build
        real(dp), intent(in) :: rz(:, :), t(:, :), b, c
        type(vertical_plasma_t) :: plasma
        type(toroidal_mode_nystrom_t) :: op
        real(dp) :: a(size(rz, 2), size(rz, 2)), x(size(rz, 2), 1)
        integer :: pivots(size(rz, 2)), info, n
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine dgesv
        end interface
        n = size(rz, 2)
        call toroidal_mode_nystrom_build(op, rz, 1, info)
        if (info /= 0) error stop 'operator'
        a = mu0*op%single
        x(:, 1) = -(b*rz(1, :)/2 + c*(rz(1, :)**3 - 4*rz(1, :)*rz(2, :)**2))
        call dgesv(n, 1, a, n, pivots, x, n, info)
        if (info /= 0) error stop 'solve'
        plasma%rz = rz; plasma%k = x(:, 1)
        allocate (plasma%drz(2, n, PARAMETERS), plasma%dk(n, PARAMETERS), source=0.0_dp)
        if (abs(sum(norm2(t, 1))) <= 0) error stop 'tangent'
    end function cancelling

    !> Vertical field of the equilibrium of a slender ring
    subroutine shafranov()
        type(vertical_result_t) :: at
        type(vertical_wall_t) :: wall
        real(dp) :: par(PARAMETERS), want
        integer :: i
        wall%present = .false.
        do i = 1, 3
            par = base()
            par(PAR_ELONGATION) = 1; par(PAR_TRIANGULARITY) = 0; par(PAR_MAJOR) = 100
            par(PAR_BETA) = merge(0.0_dp, 0.7_dp, i == 1)
            par(PAR_INDUCTANCE) = merge(1.2_dp, log(1.65_dp), i == 3)
            at = run(par, wall, empty(), 0, .false., 32)
            want = -mu0*par(PAR_CURRENT)/(4*pi*par(PAR_MAJOR))*(log(8*par(PAR_MAJOR)) &
                + par(PAR_BETA) + par(PAR_INDUCTANCE)/2 - 1.5_dp)
            call check('Shafranov vertical field', at%field, want, 1.0e-3_dp)
        end do
    end subroutine shafranov

    !> Confocal wall of a straight ellipse whose flux moves with it
    subroutine wall_limits()
        type(vertical_result_t) :: at, slow
        real(dp) :: par(PARAMETERS), u(ELLIPSE_ARGUMENTS), rate, slope(ELLIPSE_ARGUMENTS), k, &
            e, radius, margin, low, high
        integer :: i
        k = 1.6_dp
        par = straight(k); par(PAR_GAP) = 0
        ! Marginal position of an ideal wall
        low = 0.05_dp; high = 0.6_dp
        do i = 1, 30
            e = (low + high)/2
            at = confocal(par, e)
            if (at%ideal > 0) low = e
            if (at%ideal <= 0) high = e
        end do
        call check('position of the marginal ideal wall', e, (k - 1)/(k + 1), 1.0e-3_dp)
        ! Ideal wall further out: no resistance
        par(PAR_SHEET) = 1.0e-12_dp
        e = 0.12_dp
        at = confocal(par, e)
        u = [k, 0.0_dp, e, sqrt(2*pi*par(PAR_MAJOR)*mu0*par(PAR_CURRENT)**2/(pi*k) &
            *k**2/(1 + k**2)**2/par(PAR_MASS)), 1.0e9_dp]
        call vertical_ellipse_growth(u, rate, slope)
        call check('growth with an ideal wall', at%output(OUT_GROWTH), rate, 1.0e-3_dp)
        u(ELLIPSE_TIME) = 0
        call vertical_ellipse_growth(u, rate, slope)
        call check('growth without a wall', at%inertial, rate, 1.0e-3_dp)
        ! Resistive wall inside the marginal position: rate in proportion to the resistance
        par(PAR_SHEET) = 1.0e-6_dp
        e = 0.5_dp
        at = confocal(par, e)
        margin = at%output(OUT_MARGIN)
        call check('margin with a confocal wall', margin, ellipse_margin(k, e), 1.0e-3_dp)
        call check('rate over 1/(margin wall time)', &
            at%output(OUT_GROWTH)*margin*at%wall_time, 1.0_dp, 2.0e-2_dp)
        par(PAR_SHEET) = 2.0e-6_dp
        slow = confocal(par, e)
        call check('twice the resistance', slow%output(OUT_GROWTH)/at%output(OUT_GROWTH), 2.0_dp, &
            1.0e-3_dp)
        call vertical_confocal_wall(k, (k + 1)/(2*sqrt(e)) + (k - 1)*sqrt(e)/2 - k, &
            u(ELLIPSE_WALL), radius)
        call check('confocal wall', u(ELLIPSE_WALL), e, 1.0e-12_dp)
        u(ELLIPSE_TIME) = mu0*radius/(2*par(PAR_SHEET))
        call vertical_ellipse_growth(u, rate, slope)
        call check('closed form with resistive wall', rate, slow%output(OUT_GROWTH), 1.0e-2_dp)
    end subroutine wall_limits

    type(vertical_result_t) function confocal(par, e) result(at)
        real(dp), intent(in) :: par(PARAMETERS), e
        type(vertical_wall_t) :: wall
        real(dp) :: k
        k = par(PAR_ELONGATION)
        wall%centre = par(PAR_MAJOR)
        wall%half_width = (k + 1)/(2*sqrt(e)) - (k - 1)*sqrt(e)/2
        wall%half_height = (k + 1)/(2*sqrt(e)) + (k - 1)*sqrt(e)/2
        at = run(par, wall, empty(), 0, .true., 48)
    end function confocal

    !> Minus the balance with an ideal wall over that without a wall
    pure real(dp) function ellipse_margin(k, e)
        real(dp), intent(in) :: k, e
        ellipse_margin = ((1 + e)/(1 - e)/k - 1)/(1 - 1/k)
    end function ellipse_margin

    !> Conservation of the balance under changes that leave the physics as it is: shift of
    !> everything along the axis, current with mass, length with resistance per square
    !> and inverse mass
    subroutine invariance()
        type(vertical_result_t) :: at, other
        type(vertical_wall_t) :: wall
        type(vertical_circuits_t) :: circuits
        real(dp) :: par(PARAMETERS), par2(PARAMETERS)
        integer :: k
        wall%exponent = 4; wall%centre = 3.1_dp; wall%half_width = 1.0_dp; wall%half_height = 1.6_dp
        par = base()
        circuits = coils()
        do k = 1, 2
            at = run(par, wall, circuits, 1, k == 2, 48)
            par2 = par; par2(PAR_HEIGHT) = par(PAR_HEIGHT) + 5
            wall%height = 5; circuits%z = circuits%z + 5
            other = run(par2, wall, circuits, 1, k == 2, 48)
            call check('shift, growth', other%output(OUT_GROWTH), at%output(OUT_GROWTH), 1.0e-10_dp)
            call check('shift, margin', other%output(OUT_MARGIN), at%output(OUT_MARGIN), 1.0e-10_dp)
            wall%height = 0; circuits%z = circuits%z - 5
            par2 = par; par2(PAR_CURRENT) = 2*par(PAR_CURRENT); par2(PAR_MASS) = 4*par(PAR_MASS)
            other = run(par2, wall, circuits, 1, k == 2, 48)
            call check('current, growth', other%output(OUT_GROWTH), at%output(OUT_GROWTH), &
                1.0e-10_dp)
            call check('current, shift', other%output(OUT_SHIFT), at%output(OUT_SHIFT)/2, &
                1.0e-10_dp)
            par2 = par
            par2([PAR_MAJOR, PAR_MINOR, PAR_HEIGHT, PAR_GAP, PAR_SHEET]) = &
                2*par([PAR_MAJOR, PAR_MINOR, PAR_HEIGHT, PAR_GAP, PAR_SHEET])
            par2(PAR_MASS) = par(PAR_MASS)/2
            wall%centre = 2*wall%centre; wall%half_width = 2*wall%half_width
            wall%half_height = 2*wall%half_height
            circuits%r = 2*circuits%r; circuits%z = 2*circuits%z
            circuits%radius = 2*circuits%radius; circuits%resistance = 2*circuits%resistance
            other = run(par2, wall, circuits, 1, k == 2, 48)
            call check('length, growth', other%output(OUT_GROWTH), at%output(OUT_GROWTH), &
                1.0e-10_dp)
            call check('length, index', other%output(OUT_INDEX), at%output(OUT_INDEX), 1.0e-10_dp)
            wall%centre = wall%centre/2; wall%half_width = wall%half_width/2
            wall%half_height = wall%half_height/2
            circuits = coils()
        end do
    end subroutine invariance

    !> One coil pair and a slender ring in a given field, without mass: the current V/R of the coils
    !> holds the plasma at the shift dZ, F dZ = m V/R, and the growth rate is
    !> R F/(m^2 - F L) with the inductance L of the pair
    subroutine controllable()
        use fortfem_axisymmetric_gs_kernel, only: gs_green, gs_green_gradient
        integer, parameter :: n = 32
        real(dp), parameter :: b = -0.3_dp, c = -1.6e-3_dp, rc = 2.3_dp, zc = 0.7_dp, &
            side = 0.02_dp
        type(vertical_result_t) :: at
        type(vertical_wall_t) :: wall
        type(vertical_circuits_t) :: circuits
        type(vertical_plasma_t) :: plasma
        type(gs_circuit_set_t) :: set
        real(dp) :: par(PARAMETERS), green, grad(4), m, l, rate, rz(2, n), t(2, n)
        integer :: status
        wall%present = .false.
        call surface(0.02_dp, rz, t)
        plasma = cancelling(rz, t, b, c)
        par = base()
        par(PAR_CURRENT) = 2*pi/n*sum(norm2(t, 1)*plasma%k); par(PAR_MASS) = 1.0e-12_dp
        allocate (set%coils(2), set%incidence(2, 1))
        set%coils%rect%r = rc; set%coils(1)%rect%z = zc; set%coils(2)%rect%z = -zc
        set%coils%rect%dr = side; set%coils%rect%dz = side; set%coils%rect%turns = 1
        set%incidence(:, 1) = [1, -1]
        call vertical_circuits(set, [2.0e-8_dp], 0.0_dp, circuits, status)
        if (status /= VERTICAL_OK) error stop 'circuits'
        call check('resistance', circuits%resistance(1), 2*2.0e-8_dp*2*pi*rc/side**2, 1.0e-3_dp)
        call vertical_stability_run(plasma, wall, circuits, 1, .false., par, n, at)
        if (at%status /= VERTICAL_OK) error stop 'run'
        call gs_green_gradient(rc, zc, 2.0_dp, 0.0_dp, green, grad)
        m = 2*2*pi*mu0*par(PAR_CURRENT)*grad(4)
        ! Ring of square section, geometric mean distance 0.4470 times the side
        l = 2*mu0*rc*(log(8*rc/(0.447_dp*side)) - 2) - 4*pi*mu0*gs_green(rc, zc, rc, -zc)
        rate = circuits%resistance(1)*at%force/(m**2 - at%force*l)
        ! A slender ring and coils of one filament, both within 1e-2
        call check('growth rate with one circuit', at%output(OUT_GROWTH), rate, 1.0e-2_dp)
        call check('controllable shift', at%output(OUT_SHIFT), abs(m)*par(PAR_VOLTAGE) &
            /circuits%resistance(1)/at%force*exp(-rate*par(PAR_DELAY)), 5.0e-3_dp)
    end subroutine controllable

    !> Closed form with external transform: threshold, circle, derivatives and root
    subroutine closed_derivative()
        real(dp) :: u(ELLIPSE_ARGUMENTS), moved(ELLIPSE_ARGUMENTS), rate, up, down, &
            slope(ELLIPSE_ARGUMENTS), unused(ELLIPSE_ARGUMENTS), h, value, k
        integer :: i, j
        do i = 1, 2
            u = [1.9_dp, 0.12_dp, merge(0.6_dp, 0.05_dp, i == 1), 3.0e5_dp, 2.0e-3_dp]
            call vertical_ellipse_growth(u, rate, slope)
            call ellipse_balance(u(1), u(2), u(3), rate*u(5), rate/u(4), value)
            if (abs(value) > 1.0e-12_dp .or. rate <= 0) error stop 'root'
            do j = 1, ELLIPSE_ARGUMENTS
                h = 1.0e-5_dp*u(j)
                moved = u; moved(j) = u(j) + h; call vertical_ellipse_growth(moved, up, unused)
                moved(j) = u(j) - h; call vertical_ellipse_growth(moved, down, unused)
                print '(a, 2es16.8)', 'derivative', slope(j), (up - down)/(2*h)
                if (abs(slope(j) - (up - down)/(2*h))*u(j) > 1.0e-8_dp*rate) &
                    error stop 'derivative'
            end do
        end do
        ! Fu: f = (k^2 - k)/(k^2 + 1), at every resistance of the wall
        k = 2
        do i = 1, 2
            u = [k, 0.4_dp + merge(-1.0e-6_dp, 1.0e-6_dp, i == 1), 0.4_dp, 1.0e5_dp, 1.0e-3_dp]
            call vertical_ellipse_growth(u, rate, slope)
            if ((rate > 0) .neqv. i == 1) error stop 'threshold'
        end do
        call check('threshold', vertical_ellipse_threshold(k, 1.0_dp), 0.4_dp, 1.0e-14_dp)
        call vertical_ellipse_growth([1.0_dp, 0.0_dp, 0.0_dp, 1.0e5_dp, 0.0_dp], rate, slope)
        if (rate > 0) error stop 'circle'
    end subroutine closed_derivative

    !> Share of the external transform: 1 without current in a stellarator, where one field period
    !> stands for the torus, 0 in a tokamak
    subroutine surfaces()
        type(vmec_flux_t) :: eq
        character(1024) :: file, reason
        real(dp) :: one(5), whole(5)
        integer :: status, i
        do i = 2, 3
            call get_command_argument(i, file)
            call vmec_flux_read(trim(file), 1.0_dp, eq, status, reason)
            if (status /= 0) error stop 'wout'
            call vertical_surface(eq, eq%state%nfp, eq%b0, one(1), one(2), one(3), one(4), &
                one(5), status)
            if (status /= 0) error stop 'surface'
            print '(a, 5f12.7)', 'elongation, share, transform, R, a', one
            if (i == 2) then
                call vertical_surface(eq, 1, eq%b0, whole(1), whole(2), whole(3), whole(4), &
                    whole(5), status)
                if (status /= 0) error stop 'surface'
                if (any(abs(whole - one) > 1.0e-6_dp*max(abs(one), 1.0e-3_dp))) then
                    print '(5es16.8)', whole - one
                    error stop 'period'
                end if
                call check('share without current', one(2), 1.0_dp, 1.0e-2_dp)
            else if (abs(one(2)) > 1.0e-8_dp) then
                error stop 'tokamak'
            end if
        end do
    end subroutine surfaces
end program test_vertical_circuits
