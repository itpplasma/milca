module spinning_vmec
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_ideal_flux_vmec, only: vmec_flux_t
    implicit none
    private
    public :: spinning_t
    !> The state of a VMEC file with the angular velocity spin (1 + rho - 2 rho^2)
    type, extends(flux_equilibrium_t) :: spinning_t
        type(vmec_flux_t) :: rest
        real(dp) :: spin = 0
    contains
        procedure :: evaluate => spinning_evaluate
    end type spinning_t
contains
    subroutine spinning_evaluate(self, rho, theta, zeta, point)
        class(spinning_t), intent(in) :: self
        real(dp), intent(in) :: rho, theta, zeta
        type(flux_point_t), intent(out) :: point
        call self%rest%evaluate(rho, theta, zeta, point)
        point%rotation = self%spin*[1 + rho - 2*rho**2, 1 - 4*rho, -4.0_dp]
    end subroutine spinning_evaluate
end module spinning_vmec

program test_vmec_flux_gradient
    ! Derivative of an ideal eigenvalue in the Fourier coefficients of a VMEC
    ! state with two field periods (docs/stability-flux-coordinates.md): one
    ! gradient against the derivative along the changed state itself and against
    ! differences of re-solved eigenvalues, for a change of every coefficient
    ! and for each group of data alone. The ballooning limit on one field line
    ! passes the same checks. The origins of both angles are moved off the symmetry
    ! planes, so that all modes of a state without stellarator symmetry take part. This
    ! leaves the eigenvalue unchanged. With a free edge the vacuum outside adds its energy,
    ! in the family n = 1 and in n = 0, whose field links the torus, without a wall, with
    ! an ideal and with a resistive one. The position of the ideal wall and the conductance of
    ! the resistive one are further parameters. Last with an opening in the wall and with coils.
    ! With the argument resistive the growth rate of a resistive and viscous plasma instead,
    ! with a fixed edge, then with a free one without and with walls.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux, only: flux_space_t, flux_space_init
    use milca_ideal_families, only: family_mode_t, family_lowest
    use milca_ideal_flux_gradient, only: flux_gradient_t, flux_eigenvalue_gradient, &
        flux_eigenvalue_jvp
    use milca_vacuum_family, only: vacuum_matrix
    use milca_resistive_wall, only: wall_growth
    use milca_resistive_families, only: resistive_modes
    use milca_resistive_gradient, only: resistive_growth_gradient
    use milca_coil_circuits, only: coil_circuits_t
    use milca_vacuum_gradient, only: vacuum_energy_gradient
    use milca_flux_chart, only: flux_point_t
    use spinning_vmec, only: spinning_t
    use milca_coils_3d, only: coil_set_t, coil_set_from_polylines
    use milca_local_ballooning, only: ballooning_t, local_ballooning, ballooning_gradient
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_set
    use milca_vmec_flux_gradient, only: vmec_gradient_t, vmec_flux_pullback
    implicit none
    integer, parameter :: ns = 21, half = 5, mn = 2*half, m(6) = [1, 0, 2, 1, 2, 3], n(6) = [-1, -1, -1, 1, 1, 1]
    character(8), parameter :: groups(6) = [character(8) :: 'R, Z', 'lambda', 'iota', &
        'pressure', 'flux', 'all']
    integer, parameter :: odd(mn) = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1]
    real(dp), parameter :: xm(mn) = [0, 1, 1, 1, 0, 0, 1, 1, 1, 0], &
        xn(mn) = [0, 0, 2, 2, 2, 0, 0, 2, 2, 2], gam = 5.0_dp/3, h = 2.5e-4_dp, &
        origin(2) = [0.7_dp, 0.4_dp]
    type :: data_t
        real(dp) :: r(mn, ns) = 0, z(mn, ns) = 0, l(mn, ns) = 0, iota(ns) = 0, p(ns) = 0, &
            flux = 0
    end type data_t
    type(data_t) :: base, change, symmetric
    type(flux_space_t) :: space
    type(family_mode_t) :: mode
    type(flux_gradient_t) :: points
    type(vmec_gradient_t) :: slope
    type(ballooning_t) :: line
    logical :: local = .false., free = .false., resistive = .false.
    character(16) :: mode_of_test = ''
    real(dp), parameter :: nu = 2e-3_dp
    real(dp) :: eta = 1e-3_dp, spin = 0, drift = 0, along_field = 0
    complex(dp) :: rate_near = (-0.057_dp, 0.67_dp), part = (1.0_dp, 0.0_dp)
    ! Rates of the displaced states, in the order of their use. The growth rate and the
    ! frequency are parts of the same ones.
    complex(dp), allocatable :: seen(:)
    integer :: used = 0
    integer, parameter :: grid(2) = [28, 20]
    real(dp), parameter :: rate = 0.2_dp
    integer, allocatable :: ms(:), ns_f(:)
    real(dp), allocatable :: surface(:, :)
    real(dp), allocatable :: conductance
    logical, allocatable :: kept(:, :)
    type(coil_circuits_t), allocatable :: circuits
    integer :: case = 0
        complex(dp) :: near(4) = [(-0.018_dp, 0.403_dp), (-0.02_dp, 0.874_dp), &
        (-0.093_dp, 0.663_dp), (-0.023_dp, 0.706_dp)]
    real(dp) :: along, product, fine, s
    integer :: j, ok
    do j = 1, ns
        s = (j - 1.0_dp)/(ns - 1)
        base%r(:half, j) = [3.0_dp, sqrt(s), 0.1_dp*sqrt(s), 0.0_dp, 0.05_dp*(1 - s)]
        base%z(:half, j) = [0.0_dp, sqrt(s), -0.1_dp*sqrt(s), 0.0_dp, 0.05_dp*(1 - s)]
        if (j > 1) base%l(4, j) = 0.1_dp*sqrt((j - 1.5_dp)/(ns - 1))
        base%iota(j) = 0.7_dp + 0.5_dp*s
        base%p(j) = 0.05_dp*(1 - s)**2
    end do
    base%flux = -0.5_dp
    symmetric = base
    call move(base%r); call move(base%z); call move(base%l)
    call get_command_argument(1, mode_of_test)
    if (mode_of_test == 'resistive') then
        call resistive_rate()
        print '(a)', 'flow, ion drift and parallel viscosity'
        spin = 0.05_dp; drift = 0.08_dp; along_field = 3e-3_dp
        call resistive_rate()
        print '(a)', 'PASS resistive growth rate'
        stop
    else if (mode_of_test == 'resistive-edge') then
        free = .true.
        do case = 1, 4
            ms = merge([1, 0, 2, 1, 2, 3], [0, 0, 1, 1, 2, 2], case < 4)
            ns_f = merge([-1, -1, -1, 1, 1, 1], [0, 2, 0, 2, 0, 2], case < 4)
            if (case > 1) surface = around(1.6_dp)
            if (case > 2) conductance = 3.0_dp
            rate_near = near(case)
            print '(a,i0)', 'free edge, case ', case
            call resistive_rate()
        end do
        print '(a)', 'PASS resistive growth rate with a free edge'
        stop
    end if
    call flux_space_init(space, [(j/8.0_dp, j=0, 8)], 3, m, n, 2, 20, 12, ok)
    if (ok /= 0) error stop 'space'
    call family_lowest(space, state(symmetric, .false.), gam, 1.0_dp, 1e-6_dp, mode)
    if (mode%status /= 0) error stop 'mode'
    fine = mode%lambda
    call family_lowest(space, state(base, .false.), gam, 1.0_dp, 1e-6_dp, mode)
    if (mode%status /= 0) error stop 'mode'
    print '(a,2es20.12)', 'eigenvalue, origins on and off the symmetry planes', fine, mode%lambda
    if (abs(mode%lambda/fine - 1) > 1e-7_dp) error stop 'moved origins change the eigenvalue'
    call flux_eigenvalue_gradient(space, state(base, .false.), gam, 1.0_dp, mode%lambda, &
        mode%x, points, ok)
    if (ok /= 0) error stop 'gradient'
    print '(a,es20.12)', 'eigenvalue', mode%lambda
    call compare()
    free = .true.
    do case = 1, 10
        ! (0, 0) has no displacement of the edge that a constant can represent
        ms = merge(m, [1, 0, 2, 1, 2, 3], any(case == [1, 2, 5, 7, 9]))
        ns_f = merge(n, [0, 2, 0, 2, 2, 2], any(case == [1, 2, 5, 7, 9]))
        if (allocated(conductance)) deallocate (conductance)
        if (any(case == [5, 6, 7, 8])) conductance = 3.0_dp
        if (any(case == [2, 4, 5, 6, 7, 8, 9])) then
            surface = around(1.6_dp)
        else if (allocated(surface)) then
            deallocate (surface)
        end if
        if (case == 7) then
            allocate (kept(grid(1), grid(2)), source=.true.)
            kept(:5, 4:9) = .false.
            circuits = windows()
        else if (case > 7) then
            if (case == 10) deallocate (kept)
            circuits%resistance = merge(0.05_dp, 0.0_dp, case == 8)
        end if
        call free_mode(state(base, .false.), mode)
        if (any(case == [6, 8])) then
            ! Stable without a wall: the energy only
            call vacuum_energy()
            if (case == 8) call two_modes()
            cycle
        end if
        call flux_eigenvalue_gradient(space, state(base, .false.), gam, 1.0_dp, mode%lambda, &
            mode%x, points, ok, vacuum_grid=grid, surface=surface, conductance=conductance, &
            kept=kept, circuits=circuits)
        if (ok /= 0) error stop 'free gradient'
        print '(a,i0,3(a,l1),a,es20.12,es10.2)', 'free edge, family ', modulo(ns_f(1), 2), &
            ', wall ', allocated(surface), ', coils ', allocated(circuits), ', resistive ', allocated(conductance), &
            ', eigenvalue, defect ', mode%lambda, points%defect
        if (abs(points%defect) > 1e-8_dp*abs(mode%lambda)) error stop 'energy of the vacuum'
        call compare()
        if (allocated(conductance)) call wall_conductance()
        if (allocated(points%wall) .and. .not. allocated(circuits)) call wall_position()
        call vacuum_energy()
    end do
    free = .false.
    local = .true.
    call local_ballooning(state(base, .false.), 0.6_dp, 0.7_dp, 0.4_dp, 12.0_dp, 120, 1.0_dp, &
        line, ok)
    if (ok /= 0) error stop 'field line'
    call ballooning_gradient(state(base, .false.), 0.6_dp, line, 12.0_dp, 120, 1.0_dp, points, ok)
    if (ok /= 0) error stop 'ballooning gradient'
    print '(a,es20.12,es10.2)', 'ballooning gamma^2, defect ', line%gamma2, points%defect
    call compare()
    print '(a)', 'PASS growth-rate gradient in the coefficients of a VMEC state'
contains
    subroutine move(c)
        ! cos(a + d) = cos(d) cos(a) - sin(d) sin(a) and sin(a + d) = cos(d) sin(a)
        ! - sin(d) (-cos(a)) with d = m theta0 - n zeta0.
        real(dp), intent(inout) :: c(:, :)
        integer :: k
        real(dp) :: d
        do k = 1, half
            d = xm(k)*origin(1) - xn(k)*origin(2)
            c(half + k, :) = -sin(d)*c(k, :)
            c(k, :) = cos(d)*c(k, :)
        end do
    end subroutine move

    subroutine resistive_rate()
        complex(dp) :: gamma
        complex(dp), allocatable :: field(:)
        real(dp), parameter :: d = 1e-3_dp
        real(dp) :: value(-2:2), start
        integer, allocatable :: points_of_edge(:)
        integer :: k
        if (free) points_of_edge = grid
        resistive = .true.
        if (.not. free) then
            call flux_space_init(space, [(j/8.0_dp, j=0, 8)], 3, m, n, 2, 20, 12, ok, &
                resistive=.true., viscous=.true.)
            if (ok /= 0) error stop 'resistive space'
        end if
        ! The search ends at an error of the square of the distance to its shift.
        do k = 1, 2
            call resistive_mode(state(base, .false.), gamma, field)
            rate_near = gamma*(1 + 1e-4_dp)
        end do
        seen = [complex(dp) ::]
        do k = 1, 2
            used = 0
            part = merge((1.0_dp, 0.0_dp), (0.0_dp, -1.0_dp), k == 1)
            if (k == 2 .and. abs(aimag(gamma)) < 1e-6_dp*abs(gamma)) exit
            call resistive_growth_gradient(space, spinning_t(state(base, .false.), spin), gam, 1.0_dp, eta, gamma, &
                field, points, ok, viscosity=nu, part=part, vacuum_grid=points_of_edge, &
                surface=surface, conductance=conductance, kept=kept, circuits=circuits, drift=drift, &
                parallel_viscosity=along_field)
            if (ok /= 0) error stop 'resistive gradient'
            print '(a,2es20.12,es10.2)', 'resistive growth rate, defect', gamma, points%defect
            call compare()
            if (allocated(conductance)) call wall_conductance()
            if (allocated(points%wall) .and. .not. allocated(circuits)) call wall_position()
            if (spin > 0) call flow_speed()
            start = eta
            do j = -2, 2
                eta = start*exp(j*d)
                value(j) = resolved(0.0_dp)
            end do
            eta = start
            fine = (8*(value(1) - value(-1)) - value(2) + value(-2))/(12*d)
            print '(a,2es20.12)', 'resistivity', points%resistivity, fine
            if (abs(points%resistivity - fine) > 1e-6_dp*abs(fine)) error stop 'resistivity'
        end do
    end subroutine resistive_rate

    subroutine flow_speed()
        real(dp), parameter :: d = 1e-3_dp
        real(dp) :: value(-2:2), start
        type(flux_point_t) :: e
        type(spinning_t) :: flowing
        integer :: k
        start = spin
        flowing = spinning_t(state(base, .false.), 1.0_dp)
        along = 0
        do k = 1, size(points%point)
            call flowing%evaluate(points%at(1, k), points%at(2, k), points%at(3, k), e)
            along = along + dot_product(points%point(k)%rotation, e%rotation)
        end do
        do k = -2, 2
            spin = start + k*d
            value(k) = resolved(0.0_dp)
        end do
        spin = start
        fine = (8*(value(1) - value(-1)) - value(2) + value(-2))/(12*d)
        print '(a,2es20.12)', 'flow speed', along, fine
        if (abs(along - fine) > 1e-6_dp*abs(fine)) error stop 'flow speed'
    end subroutine flow_speed

    subroutine resistive_mode(eq, gamma, field)
        type(vmec_flux_t), intent(in) :: eq
        complex(dp), intent(out) :: gamma
        complex(dp), allocatable, intent(out) :: field(:)
        complex(dp), allocatable :: x(:, :)
        complex(dp) :: rates(1)
        real(dp) :: residual(1)
        if (free) call free_space(eq)
        allocate (x(space%ndof, 1))
        call resistive_modes(space, spinning_t(eq, spin), gam, 1.0_dp, eta, rate_near, rates, x, residual, &
            ok, nu, drift, along_field)
        if (ok /= 0) error stop 'resistive mode'
        gamma = rates(1); field = x(:, 1)
    end subroutine resistive_mode

    subroutine free_mode(eq, mode)
        type(vmec_flux_t), intent(in) :: eq
        type(family_mode_t), intent(out) :: mode
        real(dp) :: growth, step
        call free_space(eq)
        if (allocated(conductance)) then
            call wall_growth(space, eq, gam, 1.0_dp, 1e-6_dp, mode, growth, step)
        else
            call family_lowest(space, eq, gam, 1.0_dp, 1e-6_dp, mode)
        end if
        if (mode%status /= 0) error stop 'free mode'
    end subroutine free_mode

    subroutine free_space(eq)
        type(vmec_flux_t), intent(in) :: eq
        complex(dp), allocatable :: vacuum(:, :), coupling(:, :)
        real(dp), allocatable :: decay(:)
        real(dp) :: skew
        call vacuum_matrix(eq, 2, ms, ns_f, grid(1), grid(2), 1.0_dp, .false., vacuum, skew, ok, &
            surface=surface, flux=resistive, conductance=conductance, coupling=coupling, &
            decay=decay, kept=kept, circuits=circuits)
        if (ok /= 0) error stop 'vacuum'
        call flux_space_init(space, [(j/8.0_dp, j=0, 8)], 3, ms, ns_f, 2, 20, 12, ok, &
            resistive=resistive, viscous=resistive, vacuum=vacuum, wall_coupling=coupling, &
            wall_decay=decay)
        if (ok /= 0) error stop 'free space'
    end subroutine free_space

    subroutine wall_conductance()
        ! Differences of order 4 in its logarithm, that of the coils with it
        real(dp), parameter :: d = 1e-2_dp
        real(dp) :: value(-2:2), start, ohm
        integer :: k
        start = conductance
        ohm = 0
        if (allocated(circuits)) ohm = circuits%resistance
        do k = -2, 2
            conductance = start*exp(k*d)
            if (allocated(circuits)) circuits%resistance = ohm*exp(-k*d)
            value(k) = resolved(0.0_dp)
        end do
        conductance = start
        if (allocated(circuits)) circuits%resistance = ohm
        fine = (8*(value(1) - value(-1)) - value(2) + value(-2))/(12*d)
        print '(a,2es20.12)', 'conductance', points%conductance, fine
        if (abs(points%conductance - fine) > 1e-6_dp*abs(fine)) error stop 'conductance'
    end subroutine wall_conductance

    function wall_shift() result(dx)
        ! A smooth displacement of the points of the wall, along and across it
        real(dp) :: dx(3, grid(1)*grid(2)), a, b
        integer :: i, k
        do k = 1, grid(2)
            do i = 1, grid(1)
                a = 2*acos(-1.0_dp)*(i - 1)/grid(1); b = 2*acos(-1.0_dp)*(k - 1)/grid(2)
                ! turned with the toroidal angle b/2 of the point
                dx(:, i + grid(1)*(k - 1)) = [(1 + cos(a + b))*cos(b/2) - sin(a)*sin(b/2), &
                    (1 + cos(a + b))*sin(b/2) + sin(a)*cos(b/2), 0.5_dp*sin(a - b) + cos(2*a)]
            end do
        end do
    end function wall_shift

    subroutine wall_position()
        real(dp), parameter :: d = 2e-3_dp
        real(dp) :: value(-2:2), start(3, grid(1)*grid(2)), dx(3, grid(1)*grid(2))
        integer :: k
        start = surface
        dx = wall_shift()
        do k = -2, 2
            surface = start + k*d*dx
            value(k) = resolved(0.0_dp)
        end do
        surface = start
        fine = (8*(value(1) - value(-1)) - value(2) + value(-2))/(12*d)
        along = sum(points%wall*dx)
        print '(a,2es20.12)', 'wall position', along, fine
        ! With a resistive plasma 1.1e-4 on this grid, 2.3e-5 on 40 x 28 points
        if (abs(along - fine) > merge(3e-4_dp, 1e-4_dp, resistive)*abs(fine)) &
            error stop 'wall position'
    end subroutine wall_position

    real(dp) function coil_change(slope) result(change)
        type(flux_gradient_t), intent(in) :: slope
        type(coil_set_t) :: moved, start
        moved = bent(1.0_dp); start = bent(0.0_dp)
        change = sum(slope%coils*(moved%a - start%a))
    end function coil_change

    function bent(step) result(coils)
        ! The ring shifted, tilted and bent, alike in both periods
        real(dp), intent(in) :: step
        type(coil_set_t) :: coils
        type(coil_circuits_t) :: rings
        real(dp) :: x(3, 96), a, b
        integer :: i, k
        rings = windows()
        do k = 0, 1
            b = 0.3_dp + k*acos(-1.0_dp)
            do i = 1, 48
                a = 2*acos(-1.0_dp)*(i - 1)/48
                x(:, i + 48*k) = rings%coils%a(:, i + 48*k) + step*[ &
                    (0.5_dp + cos(a))*cos(b) - (0.3_dp + sin(a))*sin(b), &
                    (0.5_dp + cos(a))*sin(b) + (0.3_dp + sin(a))*cos(b), 0.4_dp + 0.6_dp*cos(2*a)]
            end do
        end do
        call coil_set_from_polylines(coils, [48, 48], x, status=ok)
        if (ok /= 0) error stop 'bent coils'
    end function bent

    subroutine vacuum_energy()
        ! Its derivative at one displacement of the edge, whose share in an eigenvalue of
        ! the family n = 0 is small. With a resistive wall that of the energy at one growth rate,
        ! which the gradient returns times 1 - conductance/(2 rate^2).
        type(flux_gradient_t) :: part
        complex(dp) :: x(space%ndof), edge(size(ms))
        real(dp) :: lambda, value(-2:2), start(3, grid(1)*grid(2)), dx(3, grid(1)*grid(2))
        integer :: i, k
        lambda = 0
        if (allocated(conductance)) lambda = -rate**2
        edge = [(cmplx(1 + 0.2_dp*i, 0.5_dp - 0.3_dp*i, dp), i=1, size(ms))]
        x = 0; x(space%radial_dof(space%nr, :)) = edge
        call flux_eigenvalue_gradient(space, state(base, .false.), gam, 1.0_dp, lambda, x, part, &
            ok, vacuum_grid=grid, surface=surface, conductance=conductance, &
            kept=kept, circuits=circuits)
        if (ok /= 0) error stop 'vacuum gradient'
        points%at = part%at(:, size(part%point) - grid(1)*grid(2) + 1:)
        points%point = part%point(size(part%point) - grid(1)*grid(2) + 1:)
        if (allocated(part%wall) .and. (lambda < 0 .or. allocated(kept))) then
            start = surface
            dx = wall_shift()
            do k = -2, 2
                surface = start + k*2e-3_dp*dx
                value(k) = energy(0.0_dp, edge)
            end do
            surface = start
            fine = (8*(value(1) - value(-1)) - value(2) + value(-2))/(12*2e-3_dp)
            along = sum(part%wall*dx)/(1 - part%conductance/(2*rate**2))
            print '(a,2es20.12)', 'wall position, vacuum energy', along, fine
            ! 2.6e-4 on this grid, 2e-6 on 40 x 28 points, with openings and coils 1.2e-2 and 1.3e-3
            if (abs(along - fine) > merge(2e-2_dp, 4e-4_dp, allocated(kept))*abs(fine)) &
                error stop 'wall position in the energy'
        end if
        if (allocated(circuits)) then
            do k = -2, 2
                circuits%coils = bent(k*2e-3_dp)
                value(k) = energy(0.0_dp, edge)
            end do
            circuits%coils = bent(0.0_dp)
            fine = (8*(value(1) - value(-1)) - value(2) + value(-2))/(12*2e-3_dp)
            along = coil_change(part)/(1 - part%conductance/(2*rate**2))
            print '(a,2es20.12)', 'coil position, vacuum energy', along, fine
            ! 1.1e-3 to 4.6e-3 on this grid, 6e-7 to 2.6e-5 on 40 x 28 points
            if (abs(along - fine) > 6e-3_dp*abs(fine)) error stop 'coil position in the energy'
        end if
        do k = 1, 2
            change = direction(k)
            along = flux_eigenvalue_jvp(points, state(change, .true.)) &
                /(1 - part%conductance/(2*rate**2))
            fine = (8*(energy(h, edge) - energy(-h, edge)) - energy(2*h, edge) &
                + energy(-2*h, edge))/(12*h)
            print '(2a,2es20.12)', groups(k), ' vacuum energy', along, fine
            ! With openings and coils 1.8e-4 on this grid, 1.2e-5 on 40 x 28 points
            if (abs(along - fine) > merge(3e-4_dp, 5e-5_dp, allocated(circuits))*abs(fine)) error stop 'vacuum energy'
        end do
    end subroutine vacuum_energy

    subroutine two_modes()
        ! Re y^H W(gamma) x for two edge values and a complex rate, as in a resistive plasma
        complex(dp), parameter :: gamma = (0.2_dp, 0.3_dp)
        real(dp), parameter :: d = 2e-3_dp
        complex(dp) :: x(space%ndof), y(space%ndof), currents
        complex(dp), allocatable :: vacuum(:, :), coupling(:, :), left(:), right(:)
        real(dp), allocatable :: decay(:), wall(:, :), coils(:, :)
        real(dp) :: at(3, grid(1)*grid(2)), value(-1:1, 2), skew, start(3, grid(1)*grid(2)), &
            dx(3, grid(1)*grid(2)), outside
        type(flux_point_t) :: point(grid(1)*grid(2))
        type(flux_gradient_t) :: part
        integer :: i, k
        right = [(cmplx(1 + 0.2_dp*i, 0.5_dp - 0.3_dp*i, dp), i=1, size(ms))]
        left = [(cmplx(0.4_dp*i - 1, 0.3_dp + 0.1_dp*i, dp), i=1, size(ms))]
        x = 0; x(space%radial_dof(space%nr, :)) = right
        y = 0; y(space%radial_dof(space%nr, :)) = left
        call vacuum_energy_gradient(space, state(base, .false.), grid, 1.0_dp, y, x, gamma, at, point, &
            wall, outside, currents, ok, surface, conductance, kept, circuits, coils)
        if (ok /= 0) error stop 'gradient of two modes'
        start = surface; dx = wall_shift()
        do i = 1, 2
            do k = -1, 1
                if (i == 1) surface = start + k*d*dx
                if (i == 2) circuits%coils = bent(k*d)
                call vacuum_matrix(state(base, .false.), 2, ms, ns_f, grid(1), grid(2), 1.0_dp, &
                    .false., vacuum, skew, ok, surface=surface, conductance=conductance, &
                    coupling=coupling, decay=decay, kept=kept, circuits=circuits)
                if (ok /= 0) error stop 'moved conductors'
                value(k, i) = real(dot_product(left, matmul(vacuum, right)) - sum(conjg(matmul( &
                    conjg(transpose(coupling)), left))*matmul(conjg(transpose(coupling)), right) &
                    /(decay + gamma)), dp)
            end do
            surface = start; circuits%coils = bent(0.0_dp)
        end do
        part%coils = coils
        print '(a,2es20.12)', 'two modes, wall position', sum(wall*dx), (value(1, 1) - value(-1, 1))/(2*d)
        print '(a,2es20.12)', 'two modes, coil position', coil_change(part), (value(1, 2) - value(-1, 2))/(2*d)
        ! 1.5e-2 and 2.2e-3 on this grid, 1.3e-3 and 1.9e-5 on 40 x 28 points
        if (abs(2*d*sum(wall*dx)/(value(1, 1) - value(-1, 1)) - 1) > 2e-2_dp) error stop 'two modes, wall'
        if (abs(2*d*coil_change(part)/(value(1, 2) - value(-1, 2)) - 1) > 6e-3_dp) error stop 'two modes, coils'
    end subroutine two_modes

    real(dp) function energy(step, edge)
        real(dp), intent(in) :: step
        complex(dp), intent(in) :: edge(:)
        complex(dp), allocatable :: vacuum(:, :), coupling(:, :)
        real(dp), allocatable :: decay(:)
        real(dp) :: skew
        call vacuum_matrix(state(shifted(step), .false.), 2, ms, ns_f, grid(1), grid(2), 1.0_dp, &
            .false., vacuum, skew, ok, surface=surface, conductance=conductance, &
            coupling=coupling, decay=decay, &
            kept=kept, circuits=circuits)
        if (ok /= 0) error stop 'moved vacuum'
        energy = real(dot_product(edge, matmul(vacuum, edge)), dp)
        if (allocated(conductance)) energy = energy &
            - sum(abs(matmul(conjg(transpose(coupling)), edge))**2/(decay + rate))
    end function energy

    function windows() result(circuits)
        ! A ring facing the plasma in each period, outside the wall
        type(coil_circuits_t) :: circuits
        integer, parameter :: turns = 48
        real(dp) :: x(3, 2*turns), a, b
        integer :: i, k
        do k = 0, 1
            b = 0.3_dp + k*acos(-1.0_dp)
            do i = 1, turns
                a = 2*acos(-1.0_dp)*(i - 1)/turns
                x(:, i + k*turns) = [5*cos(b) - 0.8_dp*cos(a)*sin(b), &
                    5*sin(b) + 0.8_dp*cos(a)*cos(b), 0.8_dp*sin(a) + 0.2_dp]
            end do
        end do
        call coil_set_from_polylines(circuits%coils, [turns, turns], x, status=ok)
        if (ok /= 0) error stop 'coils'
        circuits%radius = 0.1_dp; circuits%resistance = 0.05_dp
    end function windows

    function around(radius) result(x)
        ! Torus around the plasma, points of one period
        real(dp), intent(in) :: radius
        real(dp) :: x(3, grid(1)*grid(2)), a, b
        integer :: i, k
        do k = 1, grid(2)
            do i = 1, grid(1)
                a = 2*acos(-1.0_dp)*(i - 1)/grid(1); b = acos(-1.0_dp)*(k - 1)/grid(2)
                x(:, i + grid(1)*(k - 1)) = [(3 + radius*cos(a))*cos(b), &
                    (3 + radius*cos(a))*sin(b), radius*sin(a)]
            end do
        end do
    end function around

    subroutine compare()
        integer :: k
        call vmec_flux_pullback(state(base, .false.), points, slope, ok)
        if (ok /= 0) error stop 'pullback'
        ! Beyond these cases only the change of everything at once, which saves most of the solves.
        do k = merge(6, 1, free .and. case > merge(1, 6, resistive)), size(groups)
            change = direction(k)
            along = flux_eigenvalue_jvp(points, state(change, .true.))
            product = sum(slope%rmnc*change%r) + sum(slope%zmns*change%z) + sum(slope%lmns*change%l) &
                + dot_product(slope%iota, change%iota) + dot_product(slope%pres, change%p) &
                + slope%phis*change%flux
            fine = difference()
            print '(a,3es20.12)', groups(k), product, along, fine
            if (abs(product - along) > 1e-11_dp*abs(along)) error stop 'transpose'
            ! The vacuum term is the derivative before discretisation: its error is 1e-5 on
            ! this grid and 1e-6 on 40 x 28 points.
            ! The eigenvalue is rounded at 1e-14, which the weights of the differences turn
            ! into at most 1.7e-14/h. The search for a resistive mode leaves 1e-13.
            ! With openings and coils it is 7e-4 here and 8e-5 there, for a resistive plasma
            ! 6.5e-5 and 6e-6.
            if (abs(product - fine) > merge(edge_error(), 1e-7_dp, free)*abs(fine) &
                + merge(1e-13_dp, 1.7e-14_dp, resistive)/h) error stop 'difference'
        end do
    end subroutine compare

    real(dp) function edge_error()
        edge_error = 5e-5_dp
        if (resistive) edge_error = 2e-4_dp
        if (allocated(circuits)) edge_error = 1e-3_dp
    end function edge_error

    real(dp) function difference() result(slope)
        ! Differences over h, 2h and 4h, extrapolated to order 6. At order 4 their error
        ! exceeds 1e-7 for the changes of lambda.
        real(dp) :: d(3)
        integer :: k
        d = [((resolved(2.0_dp**(k - 1)*h) - resolved(-2.0_dp**(k - 1)*h))/(2.0_dp**k*h), k=1, 3)]
        d(:2) = d(:2) + (d(:2) - d(2:))/3
        slope = d(1) + (d(1) - d(2))/15
    end function difference

    function state(d, tangent) result(eq)
        ! The change of a state is a state of the changes at zero density.
        type(data_t), intent(in) :: d
        logical, intent(in) :: tangent
        type(vmec_flux_t) :: eq
        call vmec_flux_set(eq, 2, xm, xn, reshape([d%r, d%z, d%l], [mn, ns, 3]), d%iota, d%p, &
            d%flux, odd)
        if (tangent) eq%density_s = 0
    end function state

    function direction(group) result(d)
        ! Smooth in the radius, with every mode at a size of its own.
        integer, intent(in) :: group
        type(data_t) :: d
        integer :: i, c
        real(dp) :: x, w
        do i = 1, ns
            x = (i - 1.0_dp)/(ns - 1)
            do c = 1, mn
                w = 1; if (xm(c) > 0) w = sqrt(x)
                if (any(group == [1, 6])) d%r(c, i) = w*(0.1_dp*c + 0.2_dp*x)
                if (any(group == [1, 6]) .and. c /= 1) d%z(c, i) = w*(0.3_dp - 0.05_dp*c*x)
                if (any(group == [2, 6]) .and. c > 1 .and. i > 1) then
                    if (xm(c) > 0) w = sqrt((i - 1.5_dp)/(ns - 1))
                    d%l(c, i) = w*(0.2_dp + 0.1_dp*c*x)
                end if
            end do
            if (any(group == [3, 6])) d%iota(i) = 0.4_dp - 0.3_dp*x**2
            if (any(group == [4, 6])) d%p(i) = 0.05_dp*(1 - x**2)
        end do
        if (any(group == [5, 6])) d%flux = -0.2_dp
    end function direction

    function shifted(step) result(d)
        real(dp), intent(in) :: step
        type(data_t) :: d
        d%r = base%r + step*change%r; d%z = base%z + step*change%z
        d%l = base%l + step*change%l; d%iota = base%iota + step*change%iota
        d%p = base%p + step*change%p; d%flux = base%flux + step*change%flux
    end function shifted

    real(dp) function resolved(step)
        real(dp), intent(in) :: step
        type(family_mode_t) :: moved
        type(ballooning_t) :: bent
        type(data_t) :: d
        complex(dp) :: gamma
        complex(dp), allocatable :: field(:)
        d = shifted(step)
        if (resistive) then
            used = used + 1
            if (used > size(seen)) then
                call resistive_mode(state(d, .false.), gamma, field)
                seen = [seen, gamma]
            end if
            resolved = real(part*seen(used), dp)
            return
        end if
        if (local) then
            call local_ballooning(state(d, .false.), 0.6_dp, 0.7_dp, 0.4_dp, 12.0_dp, 120, &
                1.0_dp, bent, ok)
            if (ok /= 0) error stop 're-solved line'
            resolved = bent%gamma2
            return
        end if
        if (free) then
            call free_mode(state(d, .false.), moved)
        else
            call family_lowest(space, state(d, .false.), gam, 1.0_dp, 1e-6_dp, moved)
        end if
        if (moved%status /= 0) error stop 're-solved mode'
        resolved = moved%lambda
    end function resolved
end program test_vmec_flux_gradient
