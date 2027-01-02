module heat_3d_case
    ! Analytic fields for the checks: circular surfaces about R0 with the
    ! rotational transform 1/(q0 + q2 r^2), optionally with the island flux
    ! eps r^2 cos(2 theta + phi), and a purely toroidal field.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, FIELD_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_field_aligned_mesh, only: fa_mesh_t, fa_grid_t, fa_build, fa_boxes, fa_cut, fa_from, &
        fa_onto, fa_toward, FA_OK
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), big = 1e60_dp
    type, extends(edge_field_t) :: circular_field_t
        real(dp) :: r0 = 3, f = 3, q0 = 1.5_dp, q2 = 1, eps = 0
        logical :: straight = .false.
        !> Ripple of short wavelength outside this minor radius, as next to a coil.
        real(dp) :: coil = huge(1.0_dp)
    contains
        procedure :: eval => circular_eval
    end type
    !> Toroidal field f/R and a uniform one b f/R0 across it along Z.
    type, extends(edge_field_t) :: slab_field_t
        real(dp) :: f = -40, b = 0.05_dp, r0 = 20
    contains
        procedure :: eval => slab_eval
    end type
contains
    subroutine slab_eval(self, x, b, status, jac)
        class(slab_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp) :: r2
        r2 = x(1)**2 + x(2)**2
        b = [-x(2)*self%f/r2, x(1)*self%f/r2, self%b*abs(self%f)/self%r0]
        status = FIELD_OK
        if (.not. present(jac)) return
        jac = 0
        jac(1, :2) = self%f*[2*x(1)*x(2), x(2)**2 - x(1)**2]/r2**2
        jac(2, :2) = self%f*[x(2)**2 - x(1)**2, -2*x(1)*x(2)]/r2**2
    end subroutine slab_eval

    subroutine circular_eval(self, x, b, status, jac)
        class(circular_field_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: r, phi, d, u, v, c(3), d3(3), y(3)
        integer :: i
        r = hypot(x(1), x(2)); phi = atan2(x(2), x(1))
        d = r - self%r0
        u = self%f/(self%r0*(self%q0 + self%q2*(d*d + x(3)**2)))
        v = u*x(3) - self%eps*2*(x(3)*cos(phi) + d*sin(phi))
        u = u*d + self%eps*2*(d*cos(phi) - x(3)*sin(phi))
        if (hypot(d, x(3)) > self%coil) then
            u = u + 40*sin(300*d); v = v + 40*cos(300*x(3))
        end if
        if (self%straight) then
            u = 0; v = 0
        end if
        c = [v, self%f, -u]/r
        b = [c(1)*cos(phi) - c(2)*sin(phi), c(1)*sin(phi) + c(2)*cos(phi), c(3)]
        status = FIELD_OK
        if (.not. present(jac)) return
        do i = 1, 3
            y = x; y(i) = x(i) + h
            call self%eval(y, c, status)
            y(i) = x(i) - h
            call self%eval(y, d3, status)
            jac(:, i) = (c - d3)/(2*h)
        end do
    end subroutine circular_eval

    subroutine circular_mesh(m, field, a, cells, planes, order)
        type(fa_mesh_t), intent(out) :: m
        type(circular_field_t), intent(in) :: field
        real(dp), intent(in) :: a
        integer, intent(in) :: cells, planes, order
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        integer :: i, st
        call mesh_add_revolution(wall, 1, reshape([(field%r0 + a*cos(2*pi*i/128), &
            a*sin(2*pi*i/128), i=0, 128)], [2, 129]), 0.0_dp, 2*pi, 180)
        call mesh_finalize(wall, 64)
        grid%r = spread([(field%r0 + a*(2*(i - 0.5_dp)/cells - 1), i=1, cells)], 2, 1)
        grid%z = grid%r - field%r0
        grid%planes = planes; grid%order = order
        call fa_build(m, field, wall, grid, st)
        if (st /= FA_OK) error stop 'mesh'
    end subroutine circular_mesh
end module heat_3d_case

program test_heat_3d
    use heat_3d_case
    use milca_heat_3d
    use milca_aligned_mesh, only: aligned_cells_t, aligned_build, aligned_onto, aligned_open, &
        aligned_rims, aligned_corners
    use milca_edge_cells, only: edge_cells_t, cells_quads, cells_read, cell_of, cell_empty, &
        cell_in_hole, cell_volume, cell_centre, cells_draw
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_cells, bg3d_eval, BG_NF
    use milca_edge_solovev, only: edge_solovev_t, solovev_fit, solovev_psin, SOLOVEV_SN, SOLOVEV_OK
    use edge_cells_grid, only: single_null_cells, CLOSED_CELL, OUTER_CELL, PRIVATE_CELL
    use milca_flow_3d
    use milca_transport_profiles, only: fa_label_t, label_build, radial_mesh, shell_mean, &
        wall_load, flute_factor
    use milca_charge_states_3d, only: impurity_t, charge_states_solve
    use milca_edge_impurity_leaves, only: impurity_force_coefficients, impurity_friction_time, &
        impurity_fluid_force
    use milca_edge_background, only: b1_t, b1_tube_t, b1_setup, b1_tube, B1_OK
    use milca_species, only: qe => elementary_charge_si
    implicit none
    character(32) :: check
    call get_command_argument(1, check)
    select case (check)
    case ('conservation')
        call conservation()
    case ('exchange_place')
        call exchange_place()
    case ('sonic')
        call sonic()
    case ('potential')
        call potential()
    case ('sheath')
        call plate_sheath()
    case ('spreading')
        call spreading()
    case ('conductivity')
        call conductivity()
    case ('diamagnetic')
        call diamagnetic()
    case ('closed_surface')
        call closed_surface()
    case ('rotation')
        call rotation()
    case ('viscosity')
        call viscosity()
    case ('wall_viscosity')
        call wall_viscosity()
    case ('drift')
        call drift()
    case ('drift_wall')
        call drift_wall()
    case ('surface_steps')
        call surface_steps()
    case ('drift_sheath')
        call drift_sheath()
    case ('charge_states')
        call charge_states()
        call fuel_in_fuel()
    case ('limits')
        call limits()
    case ('density_choices')
        call density_choices()
    case ('fast_ions')
        call fast_ions()
    case ('low_collisionality')
        call low_collisionality()
    case ('mixture')
        call mixture_in_plasma()
    case ('charge_drifts')
        call charge_drifts()
    case ('closure')
        call closure()
    case ('impurity_radius')
        call impurity_radius()
    case ('ripple')
        call ripple()
    case ('response')
        call response()
    case ('refactor')
        call refactor()
    case ('flute')
        call flute()
    case ('coupled')
        call coupled()
    case ('atoms')
        call atoms()
    case ('atom_line')
        call atom_line()
    case ('atoms_kinetic')
        call atoms_kinetic()
    case ('detachment')
        call detachment()
    case ('cold_node')
        call cold_node()
    case ('inner_surface')
        call inner_surface()
    case ('inner_drift')
        call inner_drift()
    case ('loads')
        call loads()
    case ('boxes')
        call boxes()
    case ('between_grids')
        call between_grids()
    case ('derivative')
        call derivative()
    case ('two_point')
        call two_point()
    case ('line')
        call line()
    case ('order')
        call order()
    case ('aligned')
        call aligned()
    case ('aligned_drift')
        call aligned_drift()
    case ('cells_file')
        call cells_of_file()
        call cells_of_single_null()
    case ('pollution')
        call pollution()
    case ('island')
        call island()
    case ('walk')
        call walk()
    case ('radius')
        call radius()
    case default
        error stop 'unknown check'
    end select
contains
    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'failed: '//what
        error stop 1
    end subroutine require

    ! Linear conduction without limits, exchange and loss at the wall.
    subroutine linear_model(model, m, chi_par, chi_perp)
        type(heat_model_t), intent(out) :: model
        type(fa_mesh_t), intent(in) :: m
        real(dp), intent(in) :: chi_par, chi_perp
        model%kap0 = chi_par*qe; model%power = 0; model%limit = big; model%length = big
        allocate (model%ln_n(m%n), source=0.0_dp)
        allocate (model%chi(2, m%n), source=chi_perp)
        allocate (model%heat(2, m%n), source=0.0_dp)
        allocate (model%fixed(m%n)); allocate (model%value(2, m%n), source=0.0_dp)
        model%fixed = .false.
    end subroutine linear_model

    ! Limiter tokamak in keV and 1e19 m^-3 with all terms.
    subroutine limiter(m, model, state, field, wall, finer, open)
        integer, intent(in), optional :: finer
        logical, intent(in), optional :: open
        type(fa_mesh_t), intent(out) :: m
        type(heat_model_t), intent(out) :: model
        type(heat_state_t), intent(out) :: state
        type(circular_field_t), intent(out) :: field
        type(edge_mesh_t), intent(out) :: wall
        type(fa_grid_t) :: grid
        integer :: i, st, k
        k = 1
        if (present(finer)) k = finer
        field%r0 = 1.65_dp; field%f = 4; field%q2 = 8; field%q0 = 1.2_dp
        field%periods = 0
        call mesh_add_revolution(wall, 1, reshape([1.2_dp, -0.5_dp, 2.1_dp, -0.5_dp, 2.1_dp, &
            0.5_dp, 1.2_dp, 0.5_dp, 1.2_dp, -0.5_dp], [2, 5]), 0.0_dp, 2*pi, 90)
        call mesh_finalize(wall, 32)
        grid%r = spread([(1.2_dp + 0.9_dp*(i - 0.5_dp)/(24*k), i=1, 24*k)], 2, 1)
        grid%z = spread([(-0.5_dp + (i - 0.5_dp)/(26*k), i=1, 26*k)], 2, 1)
        grid%planes = 12; grid%order = 2 + 2*k
        if (present(open)) allocate (grid%open(24*k, 26*k, 1), source=open)
        call fa_build(m, field, wall, grid, st)
        call require(st == FA_OK, 'limiter mesh')
        call heat_coulomb(model, 15.0_dp)
        model%ln_n = log(1e19_dp*(1 + m%x(3, :)))
        allocate (model%chi(2, m%n))
        model%chi(1, :) = 1; model%chi(2, :) = 0.5_dp + m%x(1, :)
        allocate (model%heat(2, m%n))
        do i = 1, m%n
            model%heat(:, i) = [2e6_dp, 1e6_dp]*m%vol(i)*exp(-((m%x(1, i) - 1.65_dp)**2 &
                + m%x(3, i)**2)/0.04_dp)
        end do
        model%decay = 0.05_dp
        allocate (state%y(2, m%n), source=log(100.0_dp))
    end subroutine limiter

    ! Every watt that enters leaves through the targets or the side wall. The
    ! volume and the cross sections are those of the torus.
    subroutine conservation()
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        real(dp) :: total
        integer :: st, l
        call limiter(m, model, state, field, wall)
        call require(abs(sum(m%vol)/(2*pi*1.65_dp*0.9_dp) - 1) < 1e-12_dp, 'volume')
        do l = 1, m%nlegs
            if (m%tri(l) > 0) cycle
            call require(abs(sum(m%weight(m%first(l):m%first(l + 1) - 1)) - 1) < 1e-12_dp, &
                'weights')
        end do
        call heat_solve(m, model, state, st, verbose=.true.)
        call require(st == HEAT_OK, 'solution')
        total = sum(model%heat)
        print '(a, 5es12.4)', 'P, target e, i, side e, i', total, sum(state%wall, dim=2), &
            state%side
        print '(a, 2es12.4)', 'exchange, defect', state%exchange, state%defect
        call require(abs(sum(state%wall) + sum(state%side) - total) < 1e-9_dp*total, 'balance')
        call require(minval(sum(state%wall, dim=2)) > 0, 'both species reach the wall')
        call require(abs(sum(model%heat(1, :)) - state%exchange - sum(state%wall(1, :)) &
            - state%side(1)) < 1e-9_dp*total, 'electron balance')
    end subroutine conservation

    ! Electrons and ions exchange heat outside r = 0.35 m only. What the electrons lose is the sum
    ! of 3 m_e n (Te - Ti)/(M tau_e) there, tau_e = 3.44e11 Te^(3/2)/(n ln Lambda) s, NRL Formulary.
    subroutine exchange_place()
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        logical, allocatable :: outside(:)
        real(dp), allocatable :: given(:)
        real(dp) :: lost
        integer :: st
        call limiter(m, model, state, field, wall)
        outside = hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) > 0.35_dp
        model%coupled = merge(1.0_dp, 0.0_dp, outside)
        call heat_solve(m, model, state, st)
        call require(st == HEAT_OK, 'solution')
        associate (te => exp(state%y(1, :)), ti => exp(state%y(2, :)), n => exp(model%ln_n))
            given = m%vol*3*model%mass(1)/model%mass(2)*n**2*qe*(te - ti)*15/ &
                (3.44e11_dp*te**1.5_dp)
        end associate
        lost = sum(model%heat(1, :)) - sum(state%wall(1, :)) - state%side(1)
        print '(a, 3es12.4)', 'lost by electrons, outside, everywhere', lost, &
            sum(given, mask=outside), sum(given)
        call require(abs(lost/sum(given, mask=outside) - 1) < 5e-3_dp, 'exchange outside')
        ! The case tells the two apart by ten times this tolerance.
        call require(abs(sum(given)/sum(given, mask=outside) - 1) > 5e-2_dp, 'exchange inside')
    end subroutine exchange_place

    ! Circular surfaces that touch the wall at r = 0.45 m: rho = r/0.45, the conductance
    ! between two radii is 2 pi^2 R0 (r2^2 - r1^2)/(rho2 - rho1)^2/0.45^2, and the full and
    ! the reduced balance give the temperature of a cylinder.
    subroutine radius()
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m, r
        type(heat_model_t) :: model, one
        type(heat_state_t) :: state, line
        type(fa_label_t) :: label
        integer, parameter :: n = 16
        real(dp) :: knots(n), f(n), exact(n - 1), minor, worst, drop(2)
        integer :: i, st, s
        logical :: ok
        call limiter(m, model, state, field, wall)
        model%ln_n = log(5e19_dp); model%chi = 1; model%decay = 0; model%heat = model%heat/10
        call label_build(label, m, field, wall, 1.0_dp, 1e7_dp, 3e4_dp, 0.05_dp, 200.0_dp, ok)
        call require(ok, 'radius')
        worst = 0
        do i = 1, m%n
            minor = hypot(m%x(1, i) - field%r0, m%x(3, i))
            ! The node nearest to the axis has rho = 0 wherever it lies in its cell.
            if (minor > 0.08_dp .and. minor < 0.4_dp) worst = max(worst, &
                abs(label%rho(i) - minor/0.45_dp))
        end do
        print '(a, 2f8.4)', 'largest error of rho, V_a/exact', worst, &
            label%volume/(2*pi**2*field%r0*0.45_dp**2)
        call require(worst < 0.03_dp, 'rho')
        knots = [(1.2_dp*(i - 1)/(n - 1), i=1, n)]
        call radial_mesh(r, m, label, knots)
        exact = 2*pi**2*field%r0*(knots(2:)**2 - knots(:n - 1)**2)/(knots(2) - knots(1))**2
        print '(a, 15f7.3)', 'conductance/exact', 2*r%c(1, 1::2)/exact
        call require(maxval(abs(2*r%c(1, 5:23:2)/exact(3:12) - 1)) < 0.05_dp, 'conductance')
        call heat_solve(m, model, state, st)
        call require(st == HEAT_OK, 'solution')
        one = model
        deallocate (one%ln_n, one%chi, one%heat)
        allocate (one%ln_n(n), source=log(5e19_dp))
        allocate (one%chi(2, n), source=1.0_dp)
        allocate (one%heat(2, n)); allocate (line%y(2, n), source=log(100.0_dp))
        do s = 1, 2
            call shell_mean(label%rho, m%vol, model%heat(s, :)/m%vol, knots, f)
            one%heat(s, :) = f*r%vol
        end do
        call require(abs(sum(one%heat)/sum(model%heat) - 1) < 1e-12_dp, 'heat')
        call heat_solve(r, one, line, st)
        call require(st == HEAT_OK, 'reduced solution')
        ! Te + Ti between the axis and r = 0.36 m: S/(n chi) sigma^2/4 Ein(r^2/sigma^2) for
        ! the source S exp(-r^2/sigma^2) in a cylinder, Ein(3.24) = 1.7627.
        call shell_mean(label%rho, m%vol, sum(exp(state%y), 1), knots, f)
        drop = [f(1) - f(11), sum(exp(line%y(:, 1)) - exp(line%y(:, 11)))]/ &
            (3e5_dp/(5e19_dp*qe)*0.01_dp*1.7627_dp)
        print '(a, 2f8.4)', 'temperature drop/exact, full and reduced', drop
        call require(maxval(abs(drop - 1)) < 0.05_dp, 'temperature drop')
    end subroutine radius

    ! The loads add up to the power of the legs and lie at the height where the legs end, up
    ! to a fraction of a cell of 0.038 m.
    subroutine loads()
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        real(dp), allocatable :: load(:, :), power(:, :)
        real(dp) :: ends(3), centre(3), total, third(2)
        integer :: l, t, st
        call limiter(m, model, state, field, wall)
        call heat_solve(m, model, state, st)
        call require(st == HEAT_OK, 'solution')
        allocate (load(3, wall%ntri))
        ! One direction only, because the ends of the two directions mirror each other.
        do l = 1, m%nlegs
            if (m%dir(l) < 0) state%wall(:, l) = 0
        end do
        ! The third row, in the program the ions, lies elsewhere: it grows with the height.
        power = reshape([(state%wall(:, l), sum(state%wall(:, l))*(m%xend(3, l) + 1), &
            l=1, m%nlegs)], [3, m%nlegs])
        call wall_load(m, power, field, wall, 5, load)
        total = sum(state%wall)
        ends = 0; centre = 0
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            ends = ends + sum(state%wall(:, l))/total*[m%xend(1, l)*[cos(m%xend(2, l)), &
                sin(m%xend(2, l))], m%xend(3, l)]
        end do
        do t = 1, wall%ntri
            centre = centre + sum(load(:2, t))/total*sum(wall%v(:, :, t), 2)/3
        end do
        third = [sum(load(3, :)*sum(wall%v(3, :, :), 1)/3)/sum(load(3, :)), &
            sum(power(3, :)*m%xend(3, :))/sum(power(3, :))]
        print '(a, es10.2, 8f8.4)', 'load', sum(load(:2, :))/total - 1, ends, centre, third
        call require(abs(sum(load(:2, :))/total - 1) < 1e-12_dp, 'power of the loads')
        call require(abs(sum(load(3, :))/sum(power(3, :)) - 1) < 1e-12_dp, 'third row')
        call require(abs(third(1) - third(2)) < 0.01_dp, 'place of the third row')
        call require(abs(ends(3) - centre(3)) < 0.01_dp, 'place of the loads')
    end subroutine loads

    ! A box per plane around the closed lines, and lines that a coarse step throws from the
    ! ripple of a coil into the plasma. Both leave the radius unchanged.
    subroutine boxes()
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(fa_grid_t) :: grid
        type(fa_label_t) :: label
        real(dp) :: worst, minor
        integer :: i, st
        logical :: ok
        field%r0 = 1.65_dp; field%f = 4; field%q2 = 8; field%q0 = 1.2_dp
        field%periods = 3; field%coil = 0.6_dp
        call mesh_add_revolution(wall, 1, reshape([1.2_dp, -0.7_dp, 2.4_dp, -0.7_dp, 2.4_dp, &
            0.7_dp, 1.2_dp, 0.7_dp, 1.2_dp, -0.7_dp], [2, 5]), 0.0_dp, 2*pi, 90)
        call mesh_finalize(wall, 32)
        grid%planes = 9; grid%shortest = 3
        call fa_boxes(grid, field, wall, [1.2_dp, -0.7_dp], [2.4_dp, 0.7_dp], [24, 24], &
            [1.65_dp, 0.0_dp], 100.0_dp, 0.1_dp)
        print '(a, 4f8.3)', 'box', minval(grid%r), maxval(grid%r), minval(grid%z), maxval(grid%z)
        call require(size(grid%r, 2) == 3 .and. abs(maxval(grid%z) - 0.55_dp) < 0.06_dp &
            .and. abs(maxval(grid%r) - 2.2_dp) < 0.06_dp, 'box')
        call fa_build(m, field, wall, grid, st)
        call require(st == FA_OK, 'mesh of boxes')
        call label_build(label, m, field, wall, 1.0_dp, 1e7_dp, 3e4_dp, 0.05_dp, 100.0_dp, ok)
        call require(ok, 'radius in boxes')
        worst = 0
        do i = 1, m%n
            minor = hypot(m%x(1, i) - field%r0, m%x(3, i))
            if (minor > 0.08_dp .and. minor < 0.4_dp) worst = max(worst, &
                abs(label%rho(i) - minor/0.45_dp))
        end do
        print '(a, f8.4)', 'largest error of rho', worst
        call require(worst < 0.03_dp, 'rho in boxes')
    end subroutine boxes

    ! Fields from a grid of half the cell size have an eighth of the error at the same places. A mean
    ! has half or a quarter. At the edge and across a jump they stay within the values around.
    subroutine between_grids()
        type(fa_mesh_t) :: m
        real(dp), parameter :: width = 0.1_dp
        real(dp), allocatable :: x(:, :), old(:, :), v(:, :)
        real(dp) :: worst(2)
        integer :: i, j, k, n
        logical :: same
        m%n = 400
        allocate (m%x(3, m%n), v(2, m%n))
        do i = 1, m%n
            m%x(:, i) = [1.5_dp + width*(0.5_dp + 0.3_dp*sin(7.0_dp*i)), 1.0_dp, &
                width*(0.5_dp + 0.3_dp*cos(11.0_dp*i))]
        end do
        do k = 1, 2
            n = 10*k
            ! The plane at phi = 2 holds other values.
            x = reshape([(([1.5_dp + width*(i - 0.5_dp)/n, 1.0_dp + j/(n*n), width*(modulo(j, n*n)/n &
                + 0.5_dp)/n], i=1, n), j=0, 2*n*n - 1, n)], [3, 2*n*n])
            old = reshape([(smooth(x(:, i)), merge(1.0_dp, 0.0_dp, x(1, i) > 1.55_dp), i=1, 2*n*n)], &
                [2, 2*n*n])
            call fa_from(m, x, old, v, same)
            worst(k) = maxval([(abs(v(1, i) - smooth(m%x(:, i))), i=1, m%n)])
            call require(.not. same .and. minval(v(2, :)) > -1e-12_dp .and. maxval(v(2, :)) < 1 + 1e-12_dp, &
                'range')
        end do
        print '(a, 2es10.2)', 'largest error', worst
        call require(worst(2) < worst(1)/6, 'order')
        m%n = size(x, 2); m%x = x
        deallocate (v); allocate (v(2, m%n))
        call fa_from(m, x, old, v, same)
        call require(same .and. maxval(abs(v - old)) < 1e-15_dp, 'same places')
    end subroutine between_grids

    pure real(dp) function smooth(x)
        real(dp), intent(in) :: x(3)
        smooth = x(2)*exp(10*(x(1) - 1.5_dp))*sin(25*x(3))
    end function smooth

    ! The Jacobian and the response in chi against differences.
    subroutine derivative()
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model, moved
        type(heat_state_t) :: state, up, down
        real(dp), allocatable :: dy(:, :, :), v(:, :), rp(:), rm(:), jv(:)
        real(dp), parameter :: h = 1e-4_dp, g = 1e-6_dp
        integer :: st, i, s
        logical :: ok
        call limiter(m, model, state, field, wall)
        allocate (v(2, m%n), rp(2*m%n), rm(2*m%n), jv(2*m%n), dy(2, m%n, 2))
        do i = 1, m%n
            state%y(:, i) = log(200.0_dp) + [sin(7.0_dp*i), cos(5.0_dp*i)]*0.1_dp
            v(:, i) = [cos(3.0_dp*i), sin(11.0_dp*i)]
        end do
        call directional(m, model, state%y, v, jv)
        call heat_residual(m, model, state%y + g*v, rp, ok)
        call heat_residual(m, model, state%y - g*v, rm, ok)
        print '(a, es10.2)', 'Jacobian', norm2((rp - rm)/(2*g) - jv)/norm2(jv)
        call require(norm2((rp - rm)/(2*g) - jv) < 1e-6_dp*norm2(jv), 'Jacobian')
        state%y = log(100.0_dp)
        call heat_solve(m, model, state, st)
        call heat_response(m, model, state, dy, st)
        do s = 1, 2
            up = state; down = state
            moved = model; moved%chi(s, :) = model%chi(s, :)*exp(h)
            call heat_solve(m, moved, up, st)
            moved%chi(s, :) = model%chi(s, :)*exp(-h)
            call heat_solve(m, moved, down, st)
            v = (up%y - down%y)/(2*h)
            print '(a, 2es10.2)', 'response', maxval(abs(v - dy(:, :, s))), maxval(abs(v))
            call require(maxval(abs(v - dy(:, :, s))) < 1e-5_dp*maxval(abs(v)), 'response')
        end do
    end subroutine derivative

    subroutine directional(m, model, y, v, jv)
        use fortsparse, only: csc_t, csc_matvec
        type(fa_mesh_t), intent(in) :: m
        type(heat_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :), v(:, :)
        real(dp), intent(out) :: jv(:)
        type(csc_t) :: jac
        real(dp) :: r(size(jv))
        logical :: ok
        call heat_residual(m, model, y, r, ok, jac=jac)
        jv = csc_matvec(jac, [v(1, :), v(2, :)])
    end subroutine directional

    ! Lines without shear along phi between plates at phi = pi -+ half.
    subroutine tube_mesh(m, r0, half, planes, step)
        type(fa_mesh_t), intent(out) :: m
        real(dp), intent(in) :: r0, half
        real(dp), intent(in), optional :: step    ! between the nodes across, else 0.1 mm
        integer, intent(in) :: planes
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        real(dp) :: h
        integer :: i, k, st
        h = 1e-4_dp
        if (present(step)) h = step
        field%r0 = r0; field%straight = .true.; field%periods = 1
        grid%planes = planes; grid%order = 4; grid%substeps = 20
        grid%r = spread([(r0 + h*(i - 2.5_dp), i=1, 4)], 2, 1)
        grid%z = spread([(h*(i - 2.5_dp), i=1, 4)], 2, 1)
        do k = 0, 1
            call mesh_add_plate(wall, r0, pi + (2*k - 1)*half)
        end do
        call mesh_add_revolution(wall, 1, reshape([r0 - 0.05_dp, -0.05_dp, r0 + 0.05_dp, &
            -0.05_dp, r0 + 0.05_dp, 0.05_dp, r0 - 0.05_dp, 0.05_dp, r0 - 0.05_dp, -0.05_dp], &
            [2, 5]), pi - half, pi + half, 200)
        call mesh_finalize(wall, 64)
        call fa_build(m, field, wall, grid, st)
        call require(st == FA_OK, 'tube mesh')
    end subroutine tube_mesh

    ! Isothermal flow with a uniform particle source between two plates: n (1 + M^2) = n0
    ! and n M = n0/2 x/L with the distance x from the middle, sonic at the plate. Per particle
    ! the pressure takes 2 (pi/4 - 1/2) T from each species, and the acceleration of new ions
    ! returns the rest beyond the kinetic energy (Te + Ti)/2 at the plate as heat of the ions.
    subroutine sonic()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(flow_state_t) :: state
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, rate = 1e23_dp
        real(dp) :: error(3, 3), x, xi, mach, cs, te, ti, n0, work
        integer :: c, i, st
        ! Three times the planes leave the plates half way between two of them.
        do c = 1, 3
            call tube_mesh(m, r0, half, 12*3**min(c, 2))
            if (c == 3) model%damping = 0.125_dp
            model%kap0 = 1e11_dp; model%power = 0; model%limit = 1e9_dp; model%length = 1e9_dp
            model%d = spread(1.0_dp, 1, m%n); model%eta = model%d
            model%chi = spread(model%d, 1, 2); model%push = 0*model%d
            model%source = rate*m%vol
            model%heat = spread(100*qe*model%source, 1, 2)
            state%y = spread([log(20.0_dp), log(20.0_dp), log(1e19_dp), 0.0_dp], 2, m%n)
            call flow_solve(m, model, state, st, verbose=.false.)
            call require(st == HEAT_OK, 'flow between plates')
            work = 2*(pi/4 - 0.5_dp)
            te = 100/(model%gamma(1) + work)
            ti = (100 + (work - 0.5_dp)*te)/(model%gamma(2) + 0.5_dp)
            call require(abs(state%defect(1))/(200*qe*rate*sum(m%vol)) < 1e-8_dp, 'energy')
            cs = sqrt(qe*(te + ti)/model%mass(2))
            n0 = 2*rate*r0*half/cs
            error(:, c) = 0
            do i = 1, m%n
                x = m%x(2, i) - pi
                xi = abs(x)/half
                mach = xi/(1 + sqrt(1 - xi**2))
                error(1, c) = max(error(1, c), abs(exp(state%y(1, i))/te - 1), &
                    abs(exp(state%y(2, i))/ti - 1))
                ! The slope of the profile is infinite at the plate.
                if (xi > 0.8_dp) cycle
                error(2, c) = max(error(2, c), abs(exp(state%y(3, i))*(1 + mach**2)/n0 - 1))
                error(3, c) = max(error(3, c), abs(state%y(4, i)*speed/cs - sign(mach, x) &
                    *sign(1.0_dp, m%b(2, i))))
            end do
            print '(a, i5, 3es11.3)', 'planes, error of T, n, M', m%n/16, error(:, c)
        end do
        print '(a, 3f6.2)', 'order', log(error(:, 1)/error(:, 2))/log(3.0_dp)
        call require(all(error(:, 2) < 0.03_dp), 'sonic flow')
        call require(all(error(:, 1)/error(:, 2) > 2.2_dp), 'order of the sonic flow')
        call require(all(error(2:, 3) < error(2:, 2)), 'sonic flow with less damping')
    end subroutine sonic

    ! Without net current electrons are in balance along the line, so between a hot middle and
    ! cold plates the potential is 5/2 Te of the sheath plus the integral of dpe/n + 0.71 dTe.
    subroutine potential()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(flow_state_t) :: state, fresh
        real(dp), parameter :: r0 = 100, half = 8.5_dp*2*pi/64
        real(dp) :: phi(9), te(9), n(9), exact
        integer :: i, k, st
        call tube_mesh(m, r0, half, 64)
        call heat_coulomb(model%heat_model_t, 15.0_dp)
        model%limit = 1e9_dp; model%length = 1e9_dp
        model%d = spread(1.0_dp, 1, m%n); model%eta = model%d; model%ds = model%d
        model%chi = spread(model%d, 1, 2); model%push = 0*model%d
        model%source = 2e23_dp*m%vol
        model%heat = spread(1e7_dp*m%vol, 1, 2)
        state%y = spread([log(50.0_dp), log(50.0_dp), log(1e19_dp), 0.0_dp, 1.0_dp], 2, m%n)
        call flow_solve(m, model, state, st, verbose=.false.)
        call require(st == HEAT_OK, 'potential between plates')
        phi = 0
        do i = 1, m%n
            ! The planes of the half from the plate to the middle.
            k = nint((pi - m%x(2, i))*64/(2*pi)) + 1
            if (k < 1 .or. k > 9) cycle
            phi(k) = phi(k) + volt*state%y(5, i)/16
            te(k) = exp(state%y(1, i)); n(k) = exp(state%y(3, i))
        end do
        exact = 0
        do k = 8, 1, -1
            exact = exact + 2*(n(k)*te(k) - n(k + 1)*te(k + 1))/(n(k) + n(k + 1)) + &
                0.71_dp*(te(k) - te(k + 1))
        end do
        print '(a, 6f9.3)', 'Te, potential at the plate and in the middle, drop, exact', &
            te(9), te(1), phi(9), phi(1), phi(1) - phi(9), exact
        call require(te(1) > 1.3_dp*te(9) .and. abs(phi(1) - phi(9) - exact) < 0.02_dp*exact, &
            'potential along the line')
        call require(phi(9) > 2.5_dp*0.8_dp*te(9) .and. phi(9) < 4.5_dp*te(9), 'sheath')
        call require(abs(state%defect(1)) < 1e-8_dp*sum(model%heat), 'power with a potential')
        ! The plasma with half the source again, from the solution instead of from the start.
        model%source = 0.5_dp*model%source
        fresh = state
        call flow_solve(m, model, fresh, st, verbose=.false.)
        call require(st == HEAT_OK, 'second plasma')
        call flow_solve(m, model, state, st, verbose=.false., begun=.true.)
        print '(a, 2i5, es10.2)', 'steps from the start, from the plasma, difference', &
            fresh%iterations, state%iterations, maxval(abs(state%y - fresh%y))
        call require(st == HEAT_OK .and. maxval(abs(state%y - fresh%y)) < 1e-6_dp, &
            'same plasma from another start')
        call require(state%iterations < fresh%iterations, 'shorter path')
        call thin_cells()
    end subroutine potential

    ! The cells at the plates are thin, a fiftieth of a step, and start with a potential too high by 2 Te.
    ! The current that is out of balance there heats the electrons however short the time step is,
    ! unless the potential first settles for the plasma at hand. The plasma has to come back.
    subroutine thin_cells()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(flow_state_t) :: state, before
        integer :: i, st
        call tube_mesh(m, 100.0_dp, 8.02_dp*2*pi/64, 64)
        call heat_coulomb(model%heat_model_t, 15.0_dp)
        model%limit = 0.3_dp; model%length = 10
        model%d = spread(1.0_dp, 1, m%n); model%eta = model%d; model%ds = 1e-3_dp*model%d
        model%chi = spread(model%d, 1, 2); model%push = 0*model%d
        model%source = 2e23_dp*m%vol
        model%heat = spread(1e7_dp*m%vol, 1, 2)
        state%y = spread([log(50.0_dp), log(50.0_dp), log(1e19_dp), 0.0_dp, 1.0_dp], 2, m%n)
        call flow_solve(m, model, state, st, verbose=.false.)
        call require(st == HEAT_OK, 'thin cells at the plates')
        before = state
        do i = 1, m%n
            if (any(m%tri > 0 .and. m%from == i)) &
                state%y(5, i) = state%y(5, i) + 2*exp(state%y(1, i))/volt
        end do
        call flow_solve(m, model, state, st, verbose=.false., begun=.true.)
        print '(a, 2i5, es10.2)', 'current out of balance at the plates, status, steps, difference', &
            st, state%iterations, maxval(abs(state%y - before%y))
        call require(st == HEAT_OK .and. maxval(abs(state%y - before%y)) < 1e-8_dp, &
            'current out of balance at the plates')
    end subroutine thin_cells

    ! A second matrix with entries that the first one lacks, then the first one again. A new
    ! factorisation solves each within the few iterations that rounding needs.
    subroutine refactor()
        use fortsparse, only: csc_sum_t
        use fortsparse, only: csc_matvec
        use milca_field_aligned_solver, only: fa_solver_t, solver_solve
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: heat
        type(heat_state_t) :: state
        type(flow_model_t) :: model
        type(csc_sum_t) :: jac(2)
        type(fa_solver_t) :: solver
        real(dp), allocatable :: y(:, :), r(:, :), x(:), found(:)
        integer :: i, k, before
        logical :: ok
        call limiter(m, heat, state, field, wall)
        call require(m%stored == 1, 'one plane')
        model%heat_model_t = heat
        model%d = 0.5_dp + m%x(1, :); model%eta = 0.3_dp*model%d; model%ds = 2*model%d
        model%source = 1e20_dp*m%vol; model%push = 0*m%vol
        model%ambipolar = 0.5_dp + 0*model%d; model%poloidal = 1.17_dp + 0*model%d
        allocate (y(5, m%n), r(5, m%n), x(5*m%n), found(5*m%n))
        do i = 1, m%n
            y(:, i) = [log(200.0_dp), log(150.0_dp), log(1e19_dp), 0.0_dp, 5.0_dp] + 0.1_dp* &
                [sin(7.0_dp*i), cos(5.0_dp*i), sin(3.0_dp*i), 5*cos(11.0_dp*i), sin(2.0_dp*i)]
        end do
        x = [(sin(13.0_dp*i), i=1, size(x))]
        do k = 1, 2
            model%drift = k - 1
            call flow_residual(m, model, y, r, ok, jac=jac(k), rate=1e5_dp)
        end do
        call require(size(jac(2)%a%val) > size(jac(1)%a%val), 'further entries')
        do i = 1, 3
            k = 1 + mod(i - 1, 2)
            solver%ready = .false.
            before = solver%steps
            call solver_solve(solver, m, jac(k)%a, csc_matvec(jac(k)%a, x), found, ok)
            print '(a, i3, es10.2)', 'iterations, error', solver%steps - before, &
                maxval(abs(found - x))
            call require(ok .and. solver%steps - before <= 3, 'factors of the matrix')
            call require(maxval(abs(found - x)) < 1e-4_dp, 'solution')
        end do
        call require(solver%factors == 3, 'three factorisations')
    end subroutine refactor

    ! Derivatives of a plasma with parallel stress and a Coulomb logarithm of its own in its
    ! coefficients, against plasmas solved with other coefficients. Of them, what probes in
    ! the plasma see. The error of the differences is step^2/6 of a third derivative of
    ! order one.
    subroutine response()
        use milca_edge_probes, only: probe_weights
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: heat
        type(heat_state_t) :: start
        type(flow_model_t) :: model, other
        type(flow_state_t) :: state, near(2)
        real(dp), parameter :: step = 0.03_dp
        character(9), parameter :: names(6) = [character(9) :: 'chi_e', 'chi_i', 'd', &
            'viscosity', 'power', 'density']
        real(dp), allocatable :: dy(:, :, :), leaves(:, :), exact(:, :), w(:, :)
        real(dp) :: g, worst(2), at(2), value(3)
        real(dp), allocatable :: uneven(:)
        integer, allocatable :: nodes(:)
        integer :: k, i, st
        logical :: ok
        call tube_mesh(m, 100.0_dp, 4.5_dp*2*pi/32, 32, step=0.02_dp)
        call heat_coulomb(model%heat_model_t, 15.0_dp)
        model%d = spread(1.0_dp, 1, m%n); model%eta = 0.3_dp*model%d; model%ds = 0.1_dp*model%d
        model%chi = spread(model%d, 1, 2); model%push = 0*model%d
        model%viscosity = 1.28_dp; model%length = 100
        allocate (model%log_ratio(m%n), source=1.0_dp)
        ! Heat and particles on one side of the tube only.
        uneven = 1 + (m%x(1, :) - 100)/maxval(abs(m%x(1, :) - 100))
        model%source = 2e23_dp*m%vol*uneven
        model%heat = spread(1e7_dp*m%vol*uneven, 1, 2)
        model%gauge = m%vol/sum(m%vol); model%aim = log(1.5e19_dp)
        state%y = spread([log(50.0_dp), log(50.0_dp), log(1e19_dp), 0.0_dp, 1.0_dp], 2, m%n)
        call flow_solve(m, model, state, st, tolerance=1e-9_dp, max_iterations=500)
        call require(st == HEAT_OK, 'plasma')
        allocate (dy(5, m%n, size(names)), leaves(m%nlegs, size(names)))
        call flow_response(m, model, state, names, dy, st, wall=leaves)
        call require(st == HEAT_OK, 'derivatives')
        do k = 1, size(names)
            do i = 1, 2
                g = exp((2*i - 3)*step)
                other = model
                select case (k)
                case (1); other%chi(1, :) = g*model%chi(1, :)
                case (2); other%chi(2, :) = g*model%chi(2, :)
                case (3); other%d = g*model%d; other%eta = g*model%eta
                case (4); other%eta = g*model%eta
                case (5); other%heat = g*model%heat
                case (6); other%aim = model%aim + log(g)
                end select
                near(i) = state
                call flow_solve(m, other, near(i), st, tolerance=1e-9_dp, max_iterations=500, &
                    begun=.true.)
                call require(st == HEAT_OK, 'plasma beside')
            end do
            exact = (near(2)%y - near(1)%y)/(2*step)
            worst(1) = maxval(abs(exact - dy(:, :, k)))/maxval(abs(exact))
            associate (ions => (near(2)%wall(3, :) - near(1)%wall(3, :))/(2*step))
                worst(2) = maxval(abs(ions - leaves(:, k)))/maxval(abs(ions))
            end associate
            print '(2a, 3es10.2)', 'largest derivative, its error, that of the wall: ', names(k), &
                maxval(abs(exact)), worst
            call require(all(worst < 3e-3_dp), 'derivative in '//names(k))
        end do
        call limiter(m, heat, start, field, wall)
        ! Between the nodes and next to the wall a linear function is met with its slopes.
        do i = 1, 40
            at = [1.21_dp + 0.021_dp*i, -0.49_dp + 0.98_dp*modulo(0.618_dp*i, 1.0_dp)]
            call probe_weights(m, at(1), at(2), nodes, w, ok)
            call require(ok, 'nodes around a probe')
            value = matmul(2 + 3*m%x(1, nodes) - 5*m%x(3, nodes), w)
            call require(all(abs(value - [2 + 3*at(1) - 5*at(2), 3.0_dp, -5.0_dp]) < 1e-9_dp), &
                'plane through the nodes')
        end do
    end subroutine response

    ! Circular surfaces with |grad psi| = R B_pol = F s/(R0 q(s)) at the minor radius s.
    subroutine flute()
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: heat
        type(heat_state_t) :: state
        real(dp), allocatable :: s(:), slope(:), exact(:), factor(:)
        call limiter(m, heat, state, field, wall)
        s = hypot(m%x(1, :) - field%r0, m%x(3, :))
        slope = s/(field%q0 + field%q2*s**2)
        exact = (slope(maxloc(m%x(1, :), 1, mask=s < 0.3_dp))/slope)**2
        factor = flute_factor(m, s < 0.3_dp, 5.0_dp)
        print '(a, 3es11.2)', 'smallest, largest factor, error', minval(factor), &
            maxval(factor), maxval(abs(factor/min(exact, 5.0_dp) - 1))
        call require(maxval(abs(factor/min(exact, 5.0_dp) - 1)) < 1e-10_dp, 'flute factor')
        call require(count(exact > 5) > 0 .and. count(exact < 0.95_dp) > 0, 'range')
    end subroutine flute

    ! Current of the pressure gradient in a torus of circular surfaces, large aspect ratio:
    ! div(b x grad(p)/B) = 2 p' sin(theta)/F closes along the field against the resistance, so
    ! phi = -2 (q R0)^2 p' sin(theta)/(F sigma) with F = R B_phi. It reverses with the field.
    subroutine diamagnetic()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), parameter :: r0 = 10, a = 1, te = 100
        real(dp) :: exact, slope, rho(2), sigma, sums(2)
        real(dp), allocatable :: y(:, :), phi(:)
        integer :: i, way
        do way = 1, -1, -2
            field%r0 = r0; field%f = 20*way; field%q0 = 1.3_dp; field%q2 = 0
            call circular_mesh(m, field, a, 28, 8, 6)
            call uniform_model(m, model)
            model%kap0(1) = 0.05_dp; model%drift = 1; model%ds = 1e-3_dp + 0*model%d
            allocate (y(5, m%n))
            do i = 1, m%n
                rho(1) = hypot(m%x(1, i) - r0, m%x(3, i))
                y(:, i) = [log(te), log(te), log(1e19_dp*(1.2_dp - rho(1)**2)), 0.0_dp, &
                    2.5_dp*te/volt]
            end do
            call current_balance(m, model, y, phi)
            sigma = 1.96_dp/3.2_dp*model%kap0(1)*te**1.5_dp
            sums = 0
            do i = 1, m%n
                rho = [m%x(1, i) - r0, m%x(3, i)]
                if (norm2(rho) > 0.5_dp*a) cycle
                slope = -2*norm2(rho)*1e19_dp*2*te*qe
                exact = -2*(field%q0*r0)**2*slope*rho(2)/norm2(rho)/(field%f*sigma)
                sums = sums + [phi(i)*rho(2), exact*rho(2)]
            end do
            print '(a, i3, f8.4)', 'potential of the diamagnetic current/exact', way, &
                sums(1)/sums(2)
            call require(abs(sums(1)/sums(2) - 1) < 0.05_dp, 'diamagnetic current')
            deallocate (y, phi)
        end do
    end subroutine diamagnetic

    ! The resistance along the field lets a plasma through closed surfaces at the rate of
    ! Pfirsch and Schlueter, n V = 2 q^2 p'/(sigma B^2) for all of the pressure, electrons and
    ! ions alike. A density that is uneven on the surface adds nothing: what E x B brings in,
    ! the magnetic drift of the electrons carries out. That of the ions has the other sign, so
    ! that they stay only since the current across the field is made of ions.
    subroutine closed_surface()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), parameter :: r0 = 10, a = 1, te = 100, uneven = 0.1_dp, &
            edge = 0.6_dp
        real(dp), allocatable :: y(:, :), phi(:), r(:, :)
        real(dp) :: x, z, out, exact, heat, sigma
        integer :: i, ti
        logical :: ok
        field%r0 = r0; field%f = 20; field%q0 = 1.3_dp; field%q2 = 0
        call circular_mesh(m, field, a, 28, 8, 6)
        do ti = 1, 2
            call uniform_model(m, model)
            model%kap0(1) = 1; model%drift = 1; model%d = 0; model%eta = 0; model%chi = 0
            model%tau0 = 0; model%ambipolar = 1 + 0*model%d; model%poloidal = 0*model%d
            allocate (y(5, m%n), r(5, m%n))
            do i = 1, m%n
                x = m%x(1, i) - r0; z = m%x(3, i)
                y(:, i) = [log(te), log(ti*te), log(1e19_dp*(1.2_dp - x**2 - z**2)) + uneven*z, &
                    0.0_dp, 2.5_dp*te/volt]
            end do
            call current_balance(m, model, y, phi)
            y(5, :) = phi/volt
            call flow_residual(m, model, y, r, ok)
            associate (inside => hypot(m%x(1, :) - r0, m%x(3, :)) < edge)
                out = sum(r(3, :), mask=inside)/(100*qe)
                heat = sum(r(2, :), mask=inside)/(2.5_dp*qe*ti*te)
            end associate
            sigma = 1.96_dp/3.2_dp*model%kap0(1)*te**1.5_dp
            exact = 2*field%q0**2*(2*edge*1e19_dp*(1 + ti)*te*qe)/(sigma*(field%f/r0)**2)* &
                1e19_dp*(1.2_dp - edge**2)*4*pi**2*r0*edge
            print '(a, i3, 2f9.4)', 'Ti/Te, ions and their heat through a surface/exact', ti, &
                out/exact, heat/exact
            call require(ok .and. abs(out/exact - 1) < 0.05_dp, 'ions through a closed surface')
            deallocate (y, r, phi)
        end do
    end subroutine closed_surface

    ! E x B turns a plasma on closed surfaces and lets none of it out. What leaves on the grid
    ! is written as a diffusivity.
    subroutine rotation()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), parameter :: r0 = 10, a = 1, edge = 0.62_dp, width = 0.1_dp, speed1 = 1e4_dp
        real(dp), allocatable :: y(:, :), r(:, :)
        real(dp) :: out(0:1), leak(2), rad
        integer :: i, k, c
        logical :: ok
        field%r0 = r0; field%f = 20; field%q0 = 1.3_dp; field%q2 = 0
        do c = 1, 2
            call circular_mesh(m, field, a, 28*c, 4, 4)
            call uniform_model(m, model)
            model%kap0 = 0; model%drift = 1; model%d = 0; model%eta = 0; model%chi = 0
            model%tau0 = 0; model%ds = 0; model%ambipolar = 0*model%d; model%poloidal = 0*model%d
            allocate (y(5, m%n), r(5, m%n))
            do k = 0, 1
                do i = 1, m%n
                    rad = hypot(m%x(1, i) - r0, m%x(3, i))
                    y(:, i) = [log(100.0_dp), log(100.0_dp), log(1e19_dp*(1.1_dp - &
                        tanh((rad - edge)/width))), 0.0_dp, k*speed1*(field%f/r0)*rad**2/(2*edge*volt)]
                end do
                call flow_residual(m, model, y, r, ok)
                call require(ok, 'turning plasma')
                out(k) = sum(r(3, :), mask=hypot(m%x(1, :) - r0, m%x(3, :)) < edge)/(100*qe)
            end do
            leak(c) = (out(1) - out(0))/(4*pi**2*r0*edge*1e19_dp/width)
            print '(a, i4, 2es12.3)', 'cells, diffusivity [m2/s] and its part of v h', 28*c, &
                leak(c), leak(c)/(speed1*2*a/(28*c))
            deallocate (y, r)
        end do
        ! A thousandth of an upstream scheme, v h/2, and less than half of the 0.3 m2/s taken for
        ! turbulence in a reactor. The scheme is of second order at least.
        call require(abs(leak(2)) < 5e-4_dp*speed1*2*a/56 .and. abs(leak(2)) < abs(leak(1))/4, &
            'turning plasma on closed surfaces')
    end subroutine rotation

    ! Impurity between two plates in a plasma at rest in the middle: the density of charge 2,
    ! made at a uniform rate, follows d n' = w n - S x. Then the ratios of the charges where
    ! ionisation and recombination are fast.
    subroutine charge_states()
        type(fa_mesh_t) :: m
        type(impurity_t) :: imp
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, rate = 1e18_dp
        integer, parameter :: steps = 20000
        real(dp), allocatable :: y(:, :), n(:, :), wall(:, :), plain(:, :), shared(:, :)
        real(dp) :: ref(0:steps), h, x, sound, error(2), k(4), at
        integer :: c, i, j
        logical :: ok
        h = r0*half/steps
        do c = 1, 2
            call tube_mesh(m, r0, half, 60*3**c)
            allocate (y(4, m%n), n(2, m%n), wall(2, m%nlegs))
            do i = 1, m%n
                y(:, i) = [(plasma((m%x(2, i) - pi)*r0, j), j=1, 4)]
                y(4, i) = y(4, i)*sign(1.0_dp, m%b(2, i))
            end do
            imp%length = spread(1e9_dp, 1, m%n); imp%d = spread(1.0_dp, 1, m%n)
            imp%source = rate*m%vol
            ! Every ion loses its second electron at once.
            imp%ionisation = spread([1e-8_dp], 2, m%n); imp%recombination = 0*imp%ionisation
            call charge_states_solve(m, imp, y, n, wall, ok)
            call require(ok, 'impurity between plates')
            call require(abs(sum(wall)/sum(imp%source) - 1) < 1e-6_dp, 'balance of the impurity')
            sound = sqrt(qe*sum(exp([(plasma(r0*half, i), i=1, 2)]))/3.3435837768e-27_dp)
            ref(steps) = rate*r0*half/sound
            do j = steps, 1, -1
                x = j*h
                k(1) = change(imp, rate, x, ref(j))
                k(2) = change(imp, rate, x - h/2, ref(j) - h/2*k(1))
                k(3) = change(imp, rate, x - h/2, ref(j) - h/2*k(2))
                k(4) = change(imp, rate, x - h, ref(j) - h*k(3))
                ref(j - 1) = ref(j) - h*(k(1) + 2*k(2) + 2*k(3) + k(4))/6
            end do
            error(c) = 0
            do i = 1, m%n
                at = abs(m%x(2, i) - pi)*r0
                if (at > 0.8_dp*r0*half) cycle
                error(c) = max(error(c), abs(n(2, i)/ref(nint(at/h)) - 1))
            end do
            print '(a, i5, 4es11.3)', 'planes, density in the middle, exact, error, charge 1', &
                m%n/16, maxval(n(2, :)), ref(0), error(c), maxval(n(1, :))
            if (c == 1) deallocate (y, n, wall)
        end do
        call require(error(2) < 0.02_dp .and. error(1)/error(2) > 2.5_dp, 'density of the impurity')
        imp%ionisation = spread([3e-12_dp], 2, m%n); imp%recombination = spread([1e-12_dp], 2, m%n)
        call charge_states_solve(m, imp, y, n, wall, ok)
        ! In front of the plates the ions leave before they reach the balance.
        error(1) = maxval(abs(n(2, :)/n(1, :)/3 - 1), mask=abs(m%x(2, :) - pi) < 0.8_dp*half)
        print '(a, es11.3)', 'coronal ratio of the charges, error', error(1)
        call require(ok .and. error(1) < 1e-3_dp, 'coronal ratio')
        ! The field follows from the electrons. Ions that stream freely do not see whether those
        ! belong to main ions or to an impurity. They are so thin that collisions do not matter, and
        ! their length of 10 m is long enough for the field to move them as much as the flow does.
        ! The rates are so large that their ratio alone sets the charges, whatever the density.
        imp%length = spread(10.0_dp, 1, m%n)
        y(3, :) = y(3, :) - 30
        imp%ionisation = 1e2_dp*exp(30.0_dp)*imp%ionisation
        imp%recombination = 1e2_dp*exp(30.0_dp)*imp%recombination
        plain = y
        plain(3, :) = y(3, :) + 2*cos((m%x(2, :) - pi)/half)
        call charge_states_solve(m, imp, plain, n, wall, ok)
        call require(ok, 'field of the main ions')
        imp%rich = plain(3, :) - y(3, :)
        allocate (shared, mold=n)
        call charge_states_solve(m, imp, y, shared, wall, ok)
        error(1) = maxval(abs(shared/n - 1))
        deallocate (imp%rich)
        call charge_states_solve(m, imp, y, shared, wall, ok)
        error(2) = maxval(abs(shared/n - 1))
        print '(a, 2es11.3)', 'electrons of an impurity instead of main ions, error, without', error
        call require(ok .and. error(1) < 1e-3_dp .and. error(2) > 0.3_dp, &
            'field of the electrons of an impurity')
        y(3, :) = y(3, :) + 30
        imp%ionisation = imp%ionisation/(1e2_dp*exp(30.0_dp))
        imp%recombination = imp%recombination/(1e2_dp*exp(30.0_dp))
        imp%length = spread(1e9_dp, 1, m%n)
        ! Where far more leave through a boundary beside the plasma than along the field, that
        ! loss n c_s balances the source in every node.
        imp%leak = 1e3_dp*m%vol; imp%sound = spread(2e4_dp, 1, m%n)
        call charge_states_solve(m, imp, y, n, wall, ok)
        error(1) = maxval(abs(sum(n, 1)*2e4_dp*1e3_dp/rate - 1))
        print '(a, es11.3)', 'density with a boundary beside, error', error(1)
        call require(ok .and. error(1) < 0.01_dp, 'loss beside the plasma')
        call charge_momentum()
        call charge_inertia()
        call charge_friction()
    end subroutine charge_states

    !> A strong field along the lines drives ions between two plates at one speed w, faster than the
    !> fuel. Each node then gives m w per ion that it makes, whatever the density.
    subroutine charge_momentum()
        type(fa_mesh_t) :: m
        type(impurity_t) :: imp
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, rate = 1e18_dp, te = 20, ti = 30, &
            own = 0.1_dp
        real(dp), allocatable :: y(:, :), n(:, :), wall(:, :), momentum(:, :)
        real(dp) :: mu, alpha, beta, tau, other, w, field, error
        integer :: l
        logical :: ok
        call tube_mesh(m, r0, half, 180)
        allocate (y(5, m%n), n(1, m%n), wall(1, m%nlegs), momentum(3, m%n))
        y(1, :) = log(te); y(2, :) = log(ti); y(3, :) = log(1e20_dp); y(4, :) = own
        ! More than forty times Ti between two planes: diffusion carries e^-40 of the flow back.
        y(5, :) = -40*ti*180/(2*half)*(m%x(2, :) - pi)*sign(1.0_dp, m%b(2, :))/volt
        imp%length = spread(1e12_dp, 1, m%n); imp%d = spread(0.0_dp, 1, m%n)
        imp%source = rate*m%vol
        allocate (imp%ionisation(0, m%n), imp%recombination(0, m%n))
        call charge_states_solve(m, imp, y, n, wall, ok, momentum=momentum)
        call impurity_force_coefficients(1.0_dp, imp%mass, imp%ion, mu, alpha, beta)
        call impurity_friction_time(imp%mass, imp%ion, ti, 1e20_dp, 1.0_dp, imp%coulomb_log, tau)
        error = 0
        do l = 1, m%nlegs
            if (m%tri(l) > 0) cycle
            ! Lines farther out are longer and have less of a field.
            field = abs(y(5, m%from(l)) - y(5, m%node(m%first(l))))*volt/m%length(l)
            call impurity_fluid_force(1.0_dp, alpha, beta, qe, field, 0.0_dp, 0.0_dp, own*speed, tau, &
                imp%mass*1.66053906892e-27_dp, other, w)
            error = max(error, abs(momentum(1, m%from(l))/(imp%mass*1.66053906892e-27_dp*w* &
                imp%source(m%from(l))) - 1))
        end do
        print '(a, 2es11.3)', 'momentum of ions with a speed of their own, error, speed over the fuel', &
            error, w/(own*speed)
        call require(ok .and. w > 1.5_dp*own*speed, 'speed of the ions')
        call require(error < 1e-6_dp, 'momentum of ions with a speed of their own')
        ! Nodes pass the energy on, and none of it appears or gets lost between them.
        call require(abs(sum(momentum(3, :))) <= 1e-9_dp*sum(abs(momentum(3, :))), 'kinetic energy')
        call require(all(momentum(2, :) > 0), 'mass that leaves')
    end subroutine charge_momentum

    !> Ions of charge 1 born at rest everywhere between two plates, where the fuel moves with the
    !> speed alpha x. Their exact speed is beta x with 2 tau beta^2 + beta = alpha: half of the force
    !> brings new ions to the speed of the others and half speeds all up on their way. The density
    !> is the source over beta, here twice that without inertia.
    subroutine charge_inertia()
        type(fa_mesh_t) :: m
        type(impurity_t) :: imp
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, rate = 1e18_dp, te = 50
        real(dp), allocatable :: y(:, :), n(:, :), wall(:, :), flight(:, :, :)
        real(dp) :: tau, alpha, beta, error(2), without
        logical, allocatable :: middle(:)
        integer :: c
        logical :: ok
        do c = 1, 2
            call tube_mesh(m, r0, half, 60*3**c)
            allocate (y(4, m%n), n(1, m%n), wall(1, m%nlegs), flight(2, 1, m%n))
            alpha = 1.9_dp*sqrt(2*qe*te/(imp%ion*1.66053906892e-27_dp))/(r0*half)
            call impurity_friction_time(imp%mass, imp%ion, te, 1e19_dp, 1.0_dp, imp%coulomb_log, tau)
            ! The fuel has as many ions as it takes for beta = alpha/2.
            y(3, :) = log(1e19_dp*tau*alpha)
            beta = alpha/2
            y(1:2, :) = log(te)
            y(4, :) = alpha*(m%x(2, :) - pi)*r0/speed*sign(1.0_dp, m%b(2, :))
            imp%length = spread(1e12_dp, 1, m%n); imp%d = spread(0.0_dp, 1, m%n)
            imp%source = rate*m%vol
            allocate (imp%ionisation(0, m%n), imp%recombination(0, m%n))
            ! Nothing comes back from the plates, where the ions are faster than their sound.
            middle = abs(m%x(2, :) - pi) < half/2
            call charge_states_solve(m, imp, y, n, wall, ok)
            call require(ok, 'ions without inertia')
            without = maxval(abs(n(1, :)*alpha/rate - 1), mask=middle)
            flight = 0
            call charge_states_solve(m, imp, y, n, wall, ok, flight=flight)
            call require(ok, 'ions with inertia')
            error(c) = maxval(abs(n(1, :)*beta/rate - 1), mask=middle)
            print '(a, i5, 2es11.3)', 'density of ions born at rest, planes, error, without inertia', &
                m%n/16, error(c), without
            deallocate (y, n, wall, flight, imp%ionisation, imp%recombination)
            call require(without < 0.02_dp, 'speed of the fuel without inertia')
        end do
        call require(error(2) < 0.02_dp .and. error(1) > 2*error(2), 'inertia of the ions')
    end subroutine charge_inertia

    !> Charges 1 and 2 in a uniform field E and almost no fuel. Charge 1 is born at rest, turns into
    !> charge 2 at the rate make, and both get lost at the rate lose. Friction on each other draws
    !> their speeds together at the rates a and b of the two and leaves the momentum of both alone.
    subroutine charge_friction()
        type(fa_mesh_t) :: m
        type(impurity_t) :: imp
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, amu = 1.66053906892e-27_dp, ti = 20, &
            lose = 1e5_dp, make = 2e5_dp, thin = 1e12_dp, many = 1e19_dp, field = 100, &
            eps0 = 8.8541878128e-12_dp
        real(dp), allocatable :: y(:, :), n(:, :), wall(:, :), flight(:, :, :), momentum(:, :)
        logical, allocatable :: middle(:)
        real(dp) :: u(2), exact(2), a, b, push, rub, error, sum_out, along, apart(2)
        integer :: c, i, k
        logical :: ok
        call tube_mesh(m, r0, half, 180)
        allocate (y(5, m%n), n(2, m%n), wall(2, m%nlegs), flight(2, 2, m%n), momentum(3, m%n))
        n = 0
        y(1:2, :) = log(ti); y(3, :) = log(thin); y(4, :) = 0
        y(5, :) = -field*r0*(m%x(2, :) - pi)*sign(1.0_dp, m%b(2, :))/volt
        imp%length = spread(1e12_dp, 1, m%n); imp%d = spread(0.0_dp, 1, m%n)
        ! Density many of charge 1 and twice as much of charge 2.
        imp%source = (lose + make)*many*m%vol
        imp%ionisation = spread([make/thin], 2, m%n); imp%recombination = 0*imp%ionisation
        imp%sound = spread(1e4_dp, 1, m%n); imp%leak = lose*m%vol/1e4_dp
        middle = abs(m%x(2, :) - pi) < half/2
        push = qe*field/(imp%mass*amu)
        do c = 1, 2
            imp%mutual = c == 2
            if (c == 1) flight = 0
            call charge_states_solve(m, imp, y, n, wall, ok, guess=n, momentum=momentum, flight=flight)
            call require(ok, 'charges that rub')
            ! Momentum per time and volume between Maxwellians of one temperature, over m (u - u').
            rub = merge(1.0_dp, 0.0_dp, c == 2)*4*sqrt(2*pi)/3*(2*qe**2/(4*pi*eps0))**2* &
                imp%coulomb_log*sqrt(imp%mass*amu/2)/(imp%mass*amu*(ti*qe)**1.5_dp)
            a = rub*2*many; b = rub*many
            ! (lose + make + a) u - a u' = push and (lose + b) u' - (lose + b) u = 2 push
            exact(1) = (push + a*2*push/(lose + b))/(lose + make)
            exact(2) = exact(1) + 2*push/(lose + b)
            error = 0
            do i = 1, m%n
                if (.not. middle(i)) cycle
                ! Charge 2 meets charge 1 at the rate lose + b, by ionisation and friction, and
                ! itself from the next cells at the rate along. What is lost has u(1) + 2 u(2).
                sum_out = momentum(1, i)/(imp%mass*amu*lose*many*m%vol(i))
                along = flight(1, 2, i) - lose - b
                u(1) = (flight(1, 2, i)*flight(2, 2, i) - along*sum_out/2)/(lose + b - along/2)
                u(2) = (sum_out - u(1))/2
                do k = 1, 2
                    error = max(error, abs(u(k)*sign(1.0_dp, m%b(2, i))/exact(k) - 1))
                end do
                error = max(error, abs(abs(sum_out)*lose/(5*push) - 1))
            end do
            apart(c) = exact(2) - exact(1)
            print '(a, 4es11.3)', 'two charges in a field, error of speeds and momentum, speeds, rate', error, &
                exact, a + b
            call require(error < 2e-3_dp, 'speeds of two charges')
        end do
        call require(apart(2) < 0.8_dp*apart(1), 'friction draws the charges together')
    end subroutine charge_friction

    !> A share of the fuel named impurity of its mass and charge, in a plasma of even pressure with
    !> uneven temperatures that flows to two plates and reaches the speed of sound there. It feels
    !> the forces of the fuel, which add up to zero, and stays the same share everywhere. Near the
    !> plates the rounded corner of the speed of sound counts.
    subroutine fuel_in_fuel()
        type(fa_mesh_t) :: m
        type(impurity_t) :: imp
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, long = r0*half, &
            share = 1e-3_dp
        real(dp), allocatable :: y(:, :), n(:, :), wall(:, :), once(:, :)
        real(dp) :: error(2), x, sound, change
        logical, allocatable :: middle(:)
        integer :: c, i
        logical :: ok
        do c = 1, 2
            call tube_mesh(m, r0, half, 60*3**c)
            allocate (y(4, m%n), n(1, m%n), wall(1, m%nlegs))
            imp%mass = imp%ion
            sound = sqrt(qe*(uneven(1, 1.0_dp) + uneven(2, 1.0_dp))/(imp%ion*1.66053906892e-27_dp))
            imp%length = spread(1e9_dp, 1, m%n); imp%d = spread(1.0_dp, 1, m%n)
            allocate (imp%ionisation(0, m%n), imp%recombination(0, m%n))
            if (allocated(imp%source)) deallocate (imp%source)
            allocate (imp%source(m%n))
            do i = 1, m%n
                x = (m%x(2, i) - pi)*r0/long
                y(:3, i) = log([uneven(1, x), uneven(2, x), even_pressure(x)])
                y(4, i) = sound*x/speed*sign(1.0_dp, m%b(2, i))
                change = (even_pressure(x + 1e-4_dp) - even_pressure(x - 1e-4_dp))/2e-4_dp
                imp%source(i) = share*m%vol(i)*sound/long*(even_pressure(x) + x*change)
            end do
            call charge_states_solve(m, imp, y, n, wall, ok)
            call require(ok, 'fuel in the fuel')
            middle = abs(m%x(2, :) - pi) < half/2
            error(c) = maxval(abs(n(1, :)/(share*exp(y(3, :))) - 1), mask=middle)
            if (c == 1) deallocate (y, n, wall, imp%ionisation, imp%recombination)
        end do
        print '(a, 2es11.3)', 'share of the fuel in itself, error', error
        call require(error(2) < 1e-3_dp .and. error(1) > 4*error(2), 'share of the fuel in itself')
        ! A logarithm of its own in every node.
        imp%coulomb_log = 12
        call charge_states_solve(m, imp, y, n, wall, ok)
        once = n
        imp%coulomb_log = 15; imp%log_ratio = spread(1.25_dp, 1, m%n)
        call charge_states_solve(m, imp, y, n, wall, ok)
        call require(ok .and. maxval(abs(n/once - 1)) < 1e-9_dp, 'logarithm of the nodes')
    end subroutine fuel_in_fuel

    !> Electrons (1) and ions (2) [eV] of fuel_in_fuel and its density, x1 = 1 at the plate.
    pure real(dp) function uneven(kind, x1)
        integer, intent(in) :: kind
        real(dp), intent(in) :: x1
        uneven = merge(30 - 10*x1**2, 50 - 30*x1**2, kind == 1)
    end function uneven

    pure real(dp) function even_pressure(x1)
        real(dp), intent(in) :: x1
        even_pressure = 8e21_dp/(uneven(1, x1) + uneven(2, x1))
    end function even_pressure

    ! A hot and moving node between others that are even. With the limits 1/(1 + x^2)^(1/2) the
    ! share of the heat of either species and of the stress that is left gives x, and 1/(1 + x)
    ! has to remain with the other form, and as much of the thermal force of the electrons.
    subroutine limits()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model, free
        real(dp), allocatable :: y(:, :), r(:, :)
        real(dp) :: full(3), smooth(3), harmonic(3), x(3), force(3)
        integer :: a, i
        logical :: ok
        call tube_mesh(m, 10.0_dp, 7.5_dp*2*pi/36, 36)
        call uniform_model(m, model)
        model%d = 0*model%d; model%eta = model%d; model%ds = model%d; model%chi = 0*model%chi
        model%tau0 = 0; model%link = 1
        allocate (y(5, m%n), r(5, m%n))
        a = minloc([(sum((m%x(:, i) - [m%x(1, 1), pi, 0.0_dp])**2), i=1, m%n)], 1)
        y = spread([log(40.0_dp), log(60.0_dp), log(1e19_dp), 0.0_dp, 0.0_dp], 2, m%n)
        y(:, a) = [log(60.0_dp), log(90.0_dp), log(1e19_dp/1.5_dp), 0.0_dp, 0.0_dp]
        call heat_coulomb(free%heat_model_t, 15.0_dp)
        model%tau0 = free%tau0; model%viscosity = 1.28_dp
        allocate (model%coupled(m%n), source=0.0_dp)
        free = model
        free%limit = 1e30_dp; free%stress_limit = 1e30_dp
        full = limited(m, free, y, a); smooth = limited(m, model, y, a)
        model%limit_form = 1
        harmonic = limited(m, model, y, a)
        x = sqrt((full/smooth)**2 - 1)
        print '(a, 3f9.4, a, 3f9.4)', 'flux over its limit', x, ' left', harmonic/full
        call require(all(x > 0.05_dp) .and. all(x < 50), 'limits in reach')
        call require(all(abs(harmonic/full*(1 + x) - 1) < 3e-4_dp), 'form of the limits')
        do i = 1, 3
            if (i == 2) model%limit_force = .true.
            if (i == 3) allocate (model%mixed(5, m%n), source=spread([1, 1, 1, 1, 0]*1.0_dp, 2, m%n))
            call flow_residual(m, model, y, r, ok)
            call require(ok, 'current of a hot node')
            force(i) = r(5, a)
        end do
        print '(a, 2f9.4)', 'thermal force left, electrons', (force(2) - force(3))/(force(1) - &
            force(3)), harmonic(1)/full(1)
        call require(abs((force(2) - force(3))/(force(1) - force(3))*full(1)/harmonic(1) - 1) < &
            3e-4_dp, 'limit of the thermal force')
        call heat_of_current()
    end subroutine limits

    !> Heat of the electrons with a given current that brings G = 0.71 T I, four times the free
    !> streaming F, against the conduction F x. The limits leave F x/(1 + abs(x)) - G, which rises
    !> with x everywhere. With a limit on G as well it is (F x - G)/(1 + abs(x)), nowhere below -G,
    !> and a plasma that asks for less has no steady state.
    subroutine heat_of_current()
        use milca_edge_transport_leaves, only: parallel_heat, leg_current
        real(dp), parameter :: mass = 9.1093837e-31_dp, n = log(1.4e18_dp), temp = log(24.0_dp), &
            long = 0.58_dp, limit = 0.2_dp, over = 4, steep = 1e4_dp
        real(dp) :: kap0, free, x, hot, warm, error, t(7, 3), q(5)
        integer :: i
        free = limit*exp(n)*qe*sqrt(qe*exp(temp)/mass)*exp(temp)
        ! A difference of 1/steep in ln T conducts the heat F.
        kap0 = steep*free*long/exp(3.5_dp*temp)
        error = 0
        do i = -40, 40
            x = i*0.05_dp
            hot = merge(1.0_dp, 0.0_dp, x > 0)
            warm = temp + x/steep
            call parallel_heat(n, n, warm, temp, kap0, 2.5_dp, qe, mass, limit, 1e30_dp, long, &
                1.0_dp, hot, 1.0_dp, q(1), q(2), q(3), q(4), q(5))
            ! The potential makes the current large against that of the thermal force.
            call leg_current(n, n, warm, temp, 100.0_dp, 0.0_dp, kap0, mass, 1e30_dp, long, &
                1.0_dp, qe, hot, 0.71_dp, limit, 1.0_dp, hot, &
                t(1, 1), t(2, 1), t(3, 1), t(4, 1), t(5, 1), t(6, 1), t(7, 1), &
                t(1, 2), t(2, 2), t(3, 2), t(4, 2), t(5, 2), t(6, 2), t(7, 2), &
                t(1, 3), t(2, 3), t(3, 3), t(4, 3), t(5, 3), t(6, 3), t(7, 3))
            ! Heat per current and temperature, 5/2 of it the enthalpy.
            error = max(error, abs(q(1)/free + over/0.71_dp*(t(1, 2)/(t(1, 1)*exp(temp + &
                hot*x/steep)) + 2.5_dp) - (x/(1 + abs(x)) - over)))
        end do
        print '(a, es11.3)', 'heat of electrons with a current, error over the free streaming', error
        call require(error < 1e-3_dp, 'heat of electrons with a current')
    end subroutine heat_of_current

    !> Density of the node at the plate and upstream density along the field. The plate then takes
    !> n c_s of the density n of the node, and the plasma 2 n T of both species less the pressure of
    !> the node, for slow and fast plasma alike. Along the field two cells at the same pressure
    !> exchange n u of the cell upstream.
    subroutine density_choices()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp) :: y(5), yp(5), z(2), f(8), fp(8), fm(8), df(8, 5), w(2), dw(2, 5), area, p, n, &
            error(3), lowest, slower, fast, last, jump(2)
        real(dp), allocatable :: plasma(:, :), out(:, :)
        integer, allocatable :: order(:)
        real(dp), parameter :: g = 1e-5_dp, u = 3e4_dp
        integer :: i, j, k, l, a, up
        logical :: ok, tried
        real(dp), allocatable :: old(:)
        call tube_mesh(m, 10.0_dp, 7.5_dp*2*pi/36, 36)
        call uniform_model(m, model)
        model%wall_momentum = .false.
        l = findloc(m%tri > 0, .true., 1)
        area = m%area(l)*m%bmean(l)/m%bend(l)
        error = 0; lowest = 1; slower = 0
        do i = 0, 4
            y = [log(30.0_dp), log(50.0_dp), log(2e19_dp), 3e4_dp*i, 90.0_dp]
            call target_state(model, m, l, y, z, f, df, w, dw, ok)
            call require(ok, 'plate with the density of the node')
            n = exp(y(3)); p = qe*sum(exp(z))
            error(1) = max(error(1), abs(f(3)/(area*n*sqrt(p/model%mass(2))) - 1))
            ! Flow faster than sound arrives slower by less than a tenth of the speed of sound.
            fast = y(4)/sqrt(p/model%mass(2)) - 1
            last = f(6)/(area*n*p) - (2 - qe*sum(exp(y(:2)))/p)
            if (fast < 0) error(2) = max(error(2), abs(last))
            if (fast > 0) slower = max(slower, fast - last, last - fast + 0.1_dp)
            do j = 1, 5
                yp = y; yp(j) = y(j) + g*merge(1e5_dp, 1.0_dp, j == 4)
                call target_state(model, m, l, yp, z, fp, df, w, dw, ok)
                yp(j) = 2*y(j) - yp(j)
                call target_state(model, m, l, yp, z, fm, df, w, dw, ok)
                call target_state(model, m, l, y, z, f, df, w, dw, ok)
                error(3) = max(error(3), maxval(abs((fp - fm)/(2*g*merge(1e5_dp, 1.0_dp, j == 4)) - &
                    df(:, j))/abs(f))*merge(1e5_dp, 1.0_dp, j == 4))
            end do
            model%wall_momentum = .true.
            call target_state(model, m, l, y, z, fp, df, w, dw, tried)
            lowest = min(lowest, fp(3)/f(3))
            model%wall_momentum = .false.
        end do
        print '(a, 3es10.2, a, f7.3)', 'density of the node at the plate, error of ions, momentum, slopes', &
            error, ' ions from the momentum over these', lowest
        call require(all(error(:2) < 1e-10_dp) .and. error(3) < 1e-7_dp .and. lowest < 0.8_dp, &
            'density of the node at the plate')
        print '(a, f7.3)', 'flow faster than sound, loss of speed at the plate over that of sound', slower
        call require(slower > 0 .and. slower < 0.1_dp, 'flow faster than sound at the plate')
        ! The same pressure everywhere, hence no flow from its difference.
        model%d = 0*model%d; model%eta = model%d; model%ds = model%d
        model%upstream_density = .true.
        allocate (plasma(5, m%n), out(5, m%n))
        do a = 1, m%n
            n = 1e19_dp*(1 + 0.5_dp*sin(3*m%x(2, a)))
            plasma(:, a) = [log(4e20_dp/n), log(6e20_dp/n), log(n), u/speed, 0.0_dp]
        end do
        call flow_residual(m, model, plasma, out, ok)
        call require(ok, 'upstream density')
        error = 0
        order = [(i, i=1, m%n)]
        do a = 1, m%n
            ! The neighbour upstream on the same line.
            up = minloc(merge(m%x(2, a) - m%x(2, :), huge(1.0_dp), m%x(2, :) < m%x(2, a) - 1e-9_dp .and. &
                hypot(m%x(1, :) - m%x(1, a), m%x(3, :) - m%x(3, a)) < 1e-6_dp), 1)
            if (up == a .or. any(m%tri > 0 .and. m%from == a) .or. &
                .not. m%x(2, up) < m%x(2, a) - 1e-9_dp) cycle
            n = (exp(plasma(3, a)) - exp(plasma(3, up)))*u*sum(m%area, mask=m%from == a)
            error(1) = max(error(1), abs(out(3, a)/(100*qe)/n - 1))
            order(a) = 0
        end do
        print '(a, es10.2, i6)', 'density upstream along the field, error, nodes', error(1), &
            count(order == 0)
        call require(count(order == 0) > m%n/2 .and. error(1) < 1e-3_dp, 'density upstream')
        ! Two flows that meet where the pressure falls: the momentum follows the flow without a jump, so
        ! that its largest change from step to step goes with the step.
        do k = 1, 2
            jump(k) = 0
            do i = 0, 200*k
                do a = 1, m%n
                    fast = merge(1.0_dp, -1.0_dp, m%x(2, a) < pi)
                    plasma(:, a) = [log(30.0_dp), log(30.0_dp), log(1e19_dp*(2.5_dp + 1.5_dp*fast)), &
                        sign(1.0_dp, m%b(2, a))*(fast*u + (i/(100.0_dp*k) - 1)*u)/speed, 0.0_dp]
                end do
                call flow_residual(m, model, plasma, out, ok)
                if (i > 0) jump(k) = max(jump(k), maxval(abs(out(4, :) - old)))
                old = out(4, :)
            end do
        end do
        print '(a, 2es10.2)', 'two flows that meet, largest change of the momentum per step and half a step', jump
        call require(jump(2) < 0.6_dp*jump(1), 'momentum where two flows meet')
        call pushed_ions()
        call speed_through_plate()
        call speed_with_drift()
        call heavy_gate()
    end subroutine density_choices

    !> Isothermal flow of a uniform source between two plates that take ions with the speed of
    !> sound c. The pressure in the middle over m c times the ions per area that arrive is 2. Where
    !> their momentum has the mean speed of cell and plate it is (3 + M)/2 with M of the last cell.
    subroutine speed_through_plate()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(flow_state_t) :: state
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, rate = 1e23_dp
        real(dp) :: over(3, 2), rest(3, 2), middle(3, 2), last(3, 2), cs, te, ti, far, near(2)
        integer :: c, k, a, st, i(2)
        do k = 1, 2
            ! Newton does not settle with the speed of the plate on five cells.
            do c = 3 - k, 3
                if (allocated(state%y)) deallocate (state%y)
                call tube_mesh(m, r0, half, 12*3**(c - 1))
                model%kap0 = 1e11_dp; model%power = 0; model%limit = 1e9_dp; model%length = 1e9_dp
                model%d = spread(1.0_dp, 1, m%n); model%eta = model%d
                model%chi = spread(model%d, 1, 2); model%push = 0*model%d
                model%source = rate*m%vol
                model%heat = spread(100*qe*model%source, 1, 2)
                model%wall_momentum = .false.; model%upstream_density = .true.
                model%mean_speed = k == 2
                ! The exact flow at the temperatures that the heat of 100 eV per ion gives.
                te = 100/(model%gamma(1) + pi/2 - 1)
                ti = (100 + (pi/2 - 1.5_dp)*te)/(model%gamma(2) + 0.5_dp)
                cs = sqrt(qe*(te + ti)/model%mass(2))
                allocate (state%y(4, m%n))
                do a = 1, m%n
                    near(1) = (m%x(2, a) - pi)/half
                    near(1) = near(1)/(1 + sqrt(max(0.0_dp, 1 - near(1)**2)))
                    state%y(:, a) = [log(te), log(ti), log(2*rate*r0*half/cs/(1 + near(1)**2)), &
                        near(1)*cs/speed*sign(1.0_dp, m%b(2, a))]
                end do
                call flow_solve(m, model, state, st, verbose=.false.)
                call require(st == HEAT_OK, 'flow to plates with the mean speed')
                cs = sqrt(qe*sum(exp(state%y(:2, 1)))/model%mass(2))
                ! Nodes of one line, the two next to the middle on both sides or on one.
                near = huge(near); i = 0; far = 0
                do a = 1, m%n
                    if (hypot(m%x(1, a) - m%x(1, 1), m%x(3, a) - m%x(3, 1)) > 1e-6_dp) cycle
                    if (abs(m%x(2, a) - pi) > far) last(c, k) = abs(state%y(4, a))*speed/cs
                    far = max(far, abs(m%x(2, a) - pi))
                    if (abs(m%x(2, a) - pi) < near(1) - 1e-9_dp) then
                        near = [abs(m%x(2, a) - pi), near(1)]; i = [a, i(1)]
                    else if (abs(m%x(2, a) - pi) < near(2) - 1e-9_dp) then
                        near(2) = abs(m%x(2, a) - pi); i(2) = a
                    end if
                end do
                middle(c, k) = sum(exp(state%y(3, i)))/2*cs/(rate*r0*half)
                over(c, k) = merge(2.0_dp, (3 + last(c, k))/2, k == 1)
                rest(c, k) = abs(middle(c, k)/over(c, k) - 1)
            end do
            print '(a, *(g0.4, 1x))', 'pressure in the middle over the momentum of sound ', &
                middle(3 - k:, k), 'M of the last cell', last(3 - k:, k), 'error of the balance', rest(3 - k:, k)
        end do
        call require(all(rest(2:, 1) < 1e-3_dp) .and. all(rest(:, 2) < 1e-3_dp), 'momentum through the plate')
        ! Both end at the exact flow, the mean speed with the root of the step.
        call require(all(abs(middle(2:, 2) - 2) < 0.75_dp*abs(middle(:2, 2) - 2)), 'order of the mean speed')
    end subroutine speed_through_plate

    !> The same choice for plasma that E x B brings to the plate or takes from it along with the flow.
    subroutine speed_with_drift()
        use fortsparse, only: csc_sum_t, csc_matvec
        type(slab_field_t) :: field
        type(fa_mesh_t) :: m
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        type(flow_model_t) :: model
        type(csc_sum_t) :: jac
        real(dp), parameter :: r0 = 20, half = 0.5_dp, t = 20, g = 0.5_dp, h = 1e-5_dp, mach = 0.3_dp
        real(dp), allocatable :: y(:, :), way(:, :), r(:, :), mean(:, :), up(:, :), down(:, :), out(:, :)
        real(dp) :: c, worst, slopes, arrive, kap0(2), share
        integer :: i, l, a, found
        logical :: ok
        field%periods = 0; field%r0 = r0
        call mesh_add_revolution(wall, 1, reshape([r0 - 0.3_dp, -half, r0 + 0.3_dp, -half, &
            r0 + 0.3_dp, half, r0 - 0.3_dp, half, r0 - 0.3_dp, -half], [2, 5]), 0.0_dp, 2*pi, 90)
        call mesh_finalize(wall, 32)
        grid%planes = 120; grid%order = 2
        grid%r = reshape([(r0 - 0.25_dp + (i - 0.5_dp)/10, i=1, 5)], [5, 1])
        grid%z = reshape([(-half + (i - 0.5_dp)*2*half/14, i=1, 14)], [14, 1])
        call fa_build(m, field, wall, grid, i)
        call require(i == FA_OK, 'slab')
        call uniform_model(m, model)
        model%wall_momentum = .false.; model%drift = 1
        kap0 = model%kap0
        model%kap0 = 1e13_dp; model%limit = 1e9_dp
        c = sqrt(2*qe*t/model%mass(2))
        allocate (y(5, m%n), way(5, m%n), r(5, m%n), mean(5, m%n), up(5, m%n), down(5, m%n), out(3, m%nlegs))
        do i = 1, m%n
            y(:, i) = [log(t), log(t), log(1e18_dp), mach*sign(1.0_dp, m%x(3, i)*m%b(3, i))*c/speed, &
                -g*field%b*c*field%f/m%x(1, i)*(m%x(1, i) - r0)/volt]
            way(:, i) = [(sin(real(7*l + 3*i, dp)), l=1, 5)]
        end do
        call flow_residual(m, model, y, r, ok, wall=out)
        call require(ok, 'plates with E x B')
        model%mean_speed = .true.
        call flow_residual(m, model, y, mean, ok)
        worst = 0; found = 0
        do a = 1, m%n
            arrive = sum(out(3, :), mask=m%from == a .and. m%tri > 0)
            if (.not. arrive > 0) cycle
            if (abs(m%x(1, a) - r0) > 0.15_dp) cycle
            found = found + 1
            ! E x B goes up. Along the field go 1 - g there and 1 + g below, in units of c.
            share = merge(1 - g, 1 + g, m%x(3, a) > 0)
            ! The share has a rounded corner at 0, a hundredth there.
            worst = max(worst, abs(2*abs(mean(4, a) - r(4, a))/(speed*model%mass(2)*c*arrive) - &
                (share - mach)))
        end do
        ! The slopes without corners, at which ends of a leg are equal or nothing drifts.
        model%kap0 = kap0
        y(1:3, :) = y(1:3, :) + way(1:3, :)/10
        y(5, :) = y(5, :) + way(5, :)/100
        call flow_residual(m, model, y, r, ok, jac=jac)
        call flow_residual(m, model, y + h*way, up, ok)
        call flow_residual(m, model, y - h*way, down, ok)
        r = transpose(reshape(csc_matvec(jac%a, reshape(transpose(way), [size(way)])), [m%n, 5]))
        slopes = maxval(maxval(abs((up - down)/(2*h) - r), 2)/maxval(abs(r), 2))
        print '(a, i4, 2es10.2)', 'mean speed through plates with E x B, cells, error of the momentum, slopes', &
            found, worst, slopes
        call require(found > 0 .and. worst < 2e-2_dp, 'mean speed with E x B')
        call require(slopes < 1e-7_dp, 'slopes with the mean speed')
    end subroutine speed_with_drift

    !> Ions that are pushed to more than the speed of sound between two plates. All of their momentum
    !> has to reach the plates, or they speed up without end and the wall takes more heat than they have:
    !> push + n T of both species in the middle = n T + n m c u in front of the plate.
    subroutine pushed_ions()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(flow_state_t) :: state
        real(dp), parameter :: half = 7.5_dp*2*pi/36, push = 4e5_dp
        real(dp) :: p(2), c, got, exact
        integer :: last, middle, st
        call tube_mesh(m, 10.0_dp, half, 36)
        call uniform_model(m, model)
        deallocate (model%ds)
        model%wall_momentum = .false.
        model%kap0 = 1e11_dp; model%power = 0; model%limit = 1e9_dp; model%length = 1e9_dp
        model%d = spread(1.0_dp, 1, m%n); model%eta = model%d; model%chi = spread(model%d, 1, 2)
        model%source = 1e23_dp*m%vol
        model%push = push*model%mass(2)*model%source*sign(1.0_dp, m%x(2, :) - pi)*sign(1.0_dp, m%b(2, :))
        model%heat = spread(100*qe*model%source, 1, 2)
        state%y = spread([log(20.0_dp), log(20.0_dp), log(1e19_dp), 0.0_dp], 2, m%n)
        call flow_solve(m, model, state, st, verbose=.false.)
        call require(st == HEAT_OK, 'ions pushed beyond the speed of sound')
        last = m%from(findloc(m%tri > 0, .true., 1))
        middle = minloc(abs(m%x(2, :) - pi), 1)
        p = [qe*exp(state%y(3, last))*sum(exp(state%y(:2, last))), &
            qe*exp(state%y(3, middle))*sum(exp(state%y(:2, middle)))]
        c = sqrt(qe*sum(exp(state%y(:2, last)))/model%mass(2))
        ! Per cross section of the tube, whose half has the length r0 half.
        exact = push*model%mass(2)*1e23_dp*10*half + p(2)
        got = p(1)*(1 + abs(state%y(4, last))*speed/c)
        print '(a, i4, 3f8.3)', 'ions pushed beyond the speed of sound, steps, u/c, momentum at the plate over the push', &
            state%iterations, abs(state%y(4, last))*speed/c, got/exact
        call require(abs(state%y(4, last))*speed > c .and. abs(got/exact - 1) < 0.1_dp, &
            'momentum of pushed ions')
    end subroutine pushed_ions

    !> E x B that is faster than sound takes fuel at two and three times the speed of sound c into a
    !> plate, with an impurity that doubles its mass. From one to the other each ion brings more of the
    !> kinetic energy of the fuel, whose speed is c x^2/(x + 1/10) for x c in the node. The impurity
    !> brings the same, with c times the share of the flow along the field. And the slopes of all
    !> balances.
    subroutine heavy_gate()
        use fortsparse, only: csc_sum_t, csc_matvec
        type(slab_field_t) :: field
        type(fa_mesh_t) :: m
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        type(flow_model_t) :: model
        type(csc_sum_t) :: jac
        real(dp), parameter :: r0 = 20, half = 0.5_dp, t = 20, h = 1e-5_dp
        real(dp), allocatable :: y(:, :), way(:, :), r(:, :), up(:, :), down(:, :), out(:, :, :)
        real(dp) :: c, exact, worst, slopes, g, kap0(2)
        integer :: i, l, k, found
        logical :: ok
        field%periods = 0; field%r0 = r0
        call mesh_add_revolution(wall, 1, reshape([r0 - 0.3_dp, -half, r0 + 0.3_dp, -half, &
            r0 + 0.3_dp, half, r0 - 0.3_dp, half, r0 - 0.3_dp, -half], [2, 5]), 0.0_dp, 2*pi, 90)
        call mesh_finalize(wall, 32)
        grid%planes = 120; grid%order = 2
        grid%r = reshape([(r0 - 0.25_dp + (i - 0.5_dp)/10, i=1, 5)], [5, 1])
        grid%z = reshape([(-half + (i - 0.5_dp)*2*half/14, i=1, 14)], [14, 1])
        call fa_build(m, field, wall, grid, i)
        call require(i == FA_OK, 'slab')
        call uniform_model(m, model)
        model%wall_momentum = .false.; model%drift = 1
        kap0 = model%kap0
        model%kap0 = 1e13_dp; model%limit = 1e9_dp
        model%heavy = spread(2.0_dp, 1, m%n)
        c = sqrt(qe*t/model%mass(2))
        allocate (y(5, m%n), way(5, m%n), r(5, m%n), up(5, m%n), down(5, m%n), out(3, m%nlegs, 3))
        do k = 1, 3
            g = merge(20.0_dp, 0.5_dp, k < 3)    ! speed of E x B over that of sound
            do i = 1, m%n
                y(:, i) = [log(t), log(t), log(1e18_dp), (4 - k)*sign(1.0_dp, m%x(3, i)*m%b(3, i))*c/speed, &
                    -g*field%b*c*field%f/m%x(1, i)*(m%x(1, i) - r0)/volt]
                way(:, i) = [(sin(real(7*l + 3*i, dp)), l=1, 5)]
            end do
            call flow_residual(m, model, y, r, ok, wall=out(:, :, k))
            call require(ok, 'impurity with E x B at the plates')
        end do
        ! The slopes without corners, at which ends of a leg are equal.
        model%kap0 = kap0
        y(1:3, :) = y(1:3, :) + way(1:3, :)/10
        ! Nor those of faces through which nothing drifts, where the upstream cell changes.
        y(5, :) = y(5, :) + way(5, :)/100
        call flow_residual(m, model, y, r, ok, jac=jac)
        call flow_residual(m, model, y + h*way, up, ok)
        call flow_residual(m, model, y - h*way, down, ok)
        r = transpose(reshape(csc_matvec(jac%a, reshape(transpose(way), [size(way)])), [m%n, 5]))
        slopes = maxval(maxval(abs((up - down)/(2*h) - r), 2)/maxval(abs(r), 2))
        worst = 0; found = 0
        exact = model%mass(2)*c**2/2*((9/3.1_dp)**2 - (4/2.1_dp)**2)
        do l = 1, m%nlegs
            ! E x B goes up, into the upper plate.
            if (.not. (m%tri(l) > 0 .and. m%xend(3, l) > 0)) cycle
            if (abs(m%x(1, m%from(l)) - r0) > 0.15_dp) cycle
            found = found + 1
            worst = max(worst, abs((out(2, l, 1)/out(3, l, 1) - out(2, l, 2)/out(3, l, 2))/exact - 1))
        end do
        print '(a, i4, 2es10.2)', 'impurity that E x B takes into a plate, legs, error of the energy, slopes', &
            found, worst, slopes
        call require(found > 0 .and. worst < 1e-2_dp, 'energy of an impurity at the plate')
        call require(slopes < 1e-7_dp, 'slopes with an impurity at the plate')
    end subroutine heavy_gate

    !> Factors of ions with few collisions on closed surfaces. That of the conduction times the
    !> banana to Pfirsch-Schlueter heat flux of Chang and Hinton is the flux 1.6 q^2 rho^2/tau of
    !> the Pfirsch-Schlueter regime at every collisionality, which it was made for. Shape of a
    !> circular surface, limits, derivatives, and heat and stress out of a slightly hotter node.
    subroutine low_collisionality()
        use milca_core_closure, only: closed_surface_t, surface_follow, neoclassical_ions
        use milca_edge_transport_leaves, only: slow_collisions
        type(circular_field_t) :: field
        type(closed_surface_t) :: surface
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model, free
        real(dp), parameter :: mass = 3.3435837768e-27_dp, eps0 = 8.8541878128e-12_dp, &
            n = 1e19_dp, eps = 0.25_dp, h = 1e-4_dp, ti(4) = [20.0_dp, 100.0_dp, 500.0_dp, 3000.0_dp], &
            nu(3) = [1.0_dp, 1e12_dp, 1e-12_dp], part(3) = [1.0_dp, 0.0_dp, -0.25_dp]
        real(dp), allocatable :: y(:, :), r(:, :, :)
        real(dp) :: f(3), up(3), down(3), dn(3), dt(3), d(3), g(3), t, t0, chi, k, flux(4), error, x
        integer :: i, a
        logical :: ok
        field%q0 = 2; field%q2 = 0
        call surface_follow(field, [field%r0, 0.0_dp], [field%r0*(1 + eps), 0.0_dp], 0.01_dp, &
            surface, ok)
        call require(ok, 'closed surface')
        print '(a, 2f10.6)', 'r/R and length of the line over exact', surface%slender/eps, &
            surface%connection/(field%q0*field%r0*sqrt(1 + (eps/field%q0)**2))
        call require(abs(surface%slender/eps - 1) < 1e-4_dp .and. abs(surface%connection/ &
            (field%q0*field%r0*sqrt(1 + (eps/field%q0)**2)) - 1) < 1e-4_dp, 'shape of a surface')
        do i = 1, 4
            t = ti(i)
            ! tau_i = t0 T^(3/2)/n with the logarithm of neoclassical_ions
            t0 = 12*pi**1.5_dp*eps0**2*sqrt(mass)*qe**1.5_dp/(qe**4*(30 - log(sqrt(n)/ &
                t**1.5_dp)))
            call neoclassical_ions(surface, mass, n, t, t, chi, k)
            call slow_collisions(log(n), log(t), surface%minor/surface%major, surface%q* &
                surface%major, t0, mass, qe, f(1), dn(1), dt(1), f(2), dn(2), dt(2), f(3), &
                dn(3), dt(3))
            flux(i) = f(1)*chi/(1.6_dp*surface%q**2*2*mass*t/(qe*(surface%average%g/ &
                surface%major)**2)*n/(t0*t**1.5_dp))
        end do
        print '(a, 4f9.5)', 'heat flux across the field over Pfirsch-Schlueter', flux
        ! Rozhansky rounds the coefficient 0.66 0.74^2/0.31 of Chang and Hinton at high
        ! collisionality to 1.17. The flux can only be lower, by no more than this share.
        call require(all(flux < 1 + 1e-5_dp .and. flux > 0.66_dp*0.74_dp**2/0.31_dp/1.17_dp - &
            1e-5_dp), 'heat flux at every collisionality')
        ! Collisionality 1 and far above and below it: t0 = len n/(T^(3/2) eps^(3/2) v nu).
        error = 0
        do i = 1, 3
            x = nu(i)
            t0 = 30*n/(1e3_dp*eps**1.5_dp*sqrt(2*qe*100/mass)*x)
            call factors(t0, 0.0_dp, 0.0_dp, f, dn, dt)
            print '(a, es9.1, 3f10.6)', 'collisionality, conduction, stress, heat flux in it', x, f
            if (i == 1) d = [f(1), 1/18.0_dp, 8/15.0_dp*((-0.17_dp + 1.05_dp*2**0.25_dp + &
                5.4_dp*eps**3)/(1 + 0.7_dp*2**0.25_dp + 2*eps**3) - 1)]
            if (i == 2) d = [1.6_dp*0.74_dp/1.17_dp, 1.0_dp, 8/15.0_dp*1.7_dp]
            if (i == 3) d = [1.6_dp*eps**1.5_dp/(0.66_dp + 1.88_dp*sqrt(eps) - 1.54_dp*eps), &
                0.0_dp, -8/15.0_dp*1.17_dp]
            call require(all(abs(f - d) < 1e-5_dp), 'limit of few or many collisions')
            call factors(t0, h, 0.0_dp, up, d, g); call factors(t0, -h, 0.0_dp, down, d, g)
            error = max(error, maxval(abs((up - down)/(2*h) - dn)))
            call factors(t0, 0.0_dp, h, up, d, g); call factors(t0, 0.0_dp, -h, down, d, g)
            error = max(error, maxval(abs((up - down)/(2*h) - dt)))
        end do
        print '(a, es9.1)', 'derivatives against differences', error
        call require(error < 1e-7_dp, 'derivatives of the factors')
        call tube_mesh(m, 10.0_dp, 7.5_dp*2*pi/36, 36)
        call uniform_model(m, model)
        model%d = 0*model%d; model%eta = model%d; model%ds = model%d; model%chi = 0*model%chi
        call heat_coulomb(model%heat_model_t, 15.0_dp)
        model%link = 1; model%viscosity = 1.28_dp; model%limit = 1e30_dp; model%stress_limit = 1e30_dp
        allocate (model%coupled(m%n), source=0.0_dp)
        allocate (y(5, m%n))
        a = minloc([(sum((m%x(:, i) - [m%x(1, 1), pi, 0.0_dp])**2), i=1, m%n)], 1)
        y = spread([log(40.0_dp), log(60.0_dp), log(1e19_dp), 0.0_dp, 0.0_dp], 2, m%n)
        y(2, a) = y(2, a) + 1e-3_dp
        free = model
        model%slow = .true.; model%surface = spread([0.3_dp, 3.0_dp], 2, m%n)
        call model%renew_weak(y(2, :), y(3, :))
        d = limited(m, model, y, a)/limited(m, free, y, a)
        print '(a, 2f9.5, a, 2f9.5)', 'heat and stress left', d(2:), ' factors', model%weak(:2, a)
        call require(all(abs(d(2:)/model%weak(:2, a) - 1) < 2e-3_dp) .and. &
            all(model%weak(:2, a) < 0.9_dp), 'factors in the plasma')
        ! The heat flux drives its part of the stress of a plasma at rest in crossed fields.
        deallocate (y)
        field%r0 = 1.65_dp; field%f = -4; field%q0 = 6
        call circular_mesh(m, field, 0.5_dp, 16, 8, 6)
        call uniform_model(m, model)
        model%viscosity = 1.28_dp; model%stress_limit = 1e30_dp; model%drift = 1
        allocate (y(5, m%n), r(5, m%n, 3))
        do i = 1, m%n
            y(:, i) = moving(m%x(1, i), m%x(3, i))
        end do
        allocate (model%weak(3, m%n), source=1.0_dp)
        do i = 1, 3
            model%weak(3, :) = part(i)
            call flow_residual(m, model, y, r(:, :, i), ok)
            call require(ok, 'stress of the heat flux')
        end do
        x = maxval(abs(r(4, :, 1) - r(4, :, 2)))
        error = maxval(abs(r(4, :, 3) - r(4, :, 2) + 0.25_dp*(r(4, :, 1) - r(4, :, 2))))/x
        print '(a, 2es10.2)', 'force of the heat flux and error of its share', x, error
        call require(x > 1e-6_dp*maxval(abs(r(4, :, 2))) .and. error < 1e-9_dp, &
            'share of the heat flux in the stress')
    end subroutine low_collisionality

    !> The factors at 1e19 m^-3 and 100 eV times 1 + more, r/R = 0.25 and a line of 30 m.
    subroutine factors(t0, more_n, more_t, f, dn, dt)
        use milca_edge_transport_leaves, only: slow_collisions
        real(dp), intent(in) :: t0, more_n, more_t
        real(dp), intent(out) :: f(3), dn(3), dt(3)
        call slow_collisions(log(1e19_dp) + more_n, log(100.0_dp) + more_t, 0.25_dp, 30.0_dp, t0, &
            3.3435837768e-27_dp, qe, f(1), dn(1), dt(1), f(2), dn(2), dt(2), f(3), dn(3), dt(3))
    end subroutine factors

    !> Heat of electrons and ions and stress out of the node a of the plasma y.
    function limited(m, model, y, a) result(f)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :)
        integer, intent(in) :: a
        type(flow_model_t) :: bare, one
        real(dp) :: f(3), moved(5, m%n), r(5, m%n), still(5, m%n)
        logical :: ok
        ! The current would bring heat of its own.
        one = model; one%link = 0
        bare = one; bare%kap0 = 0; bare%viscosity = 0
        call flow_residual(m, one, y, r, ok)
        call flow_residual(m, bare, y, still, ok)
        f(:2) = r(:2, a) - still(:2, a)
        bare = one; bare%viscosity = 0
        moved = y; moved(4, a) = 0.5_dp
        call flow_residual(m, one, moved, r, ok)
        call flow_residual(m, bare, moved, still, ok)
        f(3) = r(4, a) - still(4, a)
    end function limited

    ! An impurity in the fluid. Factors of the collisions against the coefficients of Braginskii
    ! for Z = 1 to 4 and for ions of the fuel under another name, which change nothing. With that
    ! name the balances of the plasma stay those without. A plasma at rest stays at rest where the
    ! pressure of all its particles is constant. Jacobian against differences.
    subroutine mixture_in_plasma()
        use fortsparse, only: csc_sum_t
        use fortsparse, only: csc_matvec
        use milca_charge_states_3d, only: mixture
        use milca_edge_atomic_data, only: ATOMIC_RATE, ATOMIC_POWER
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model, named, bare
        type(csc_sum_t) :: jac
        real(dp), parameter :: conduct(4) = [3.1616_dp, 4.890_dp, 6.064_dp, 6.920_dp], &
            resist(4) = [0.5129_dp, 0.4408_dp, 0.3965_dp, 0.3752_dp], &
            force(4) = [0.7110_dp, 0.9052_dp, 1.016_dp, 1.090_dp], share = 0.25_dp, &
            g = 1e-6_dp, eps = 1e-12_dp
        real(dp), allocatable :: y(:, :), yn(:, :), r0(:, :), r1(:, :), v(:, :), rp(:, :), &
            rm(:, :), jv(:, :), flux(:, :)
        logical, allocatable :: inner(:)
        real(dp) :: n(4), rich(2), mixed(5), error(6), t, ne, want
        integer :: z, i, l, k
        logical :: ok
        error = 0
        do z = 2, 4
            n = 0; n(z) = 1/eps
            call mixture(1.0_dp, n, 12.011_dp, 2.014_dp, rich, mixed)
            error(1) = max(error(1), abs(mixed(1)*z*conduct(1)/conduct(z) - 1))
            error(2) = max(error(2), abs(mixed(3)*z*resist(z)/resist(1) - 1))
            error(3) = max(error(3), abs(mixed(5)*force(1)/force(z) - 1))
        end do
        call mixture(0.8e19_dp, [0.2e19_dp], 2.014_dp, 2.014_dp, rich, mixed)
        print '(a, 3f8.4)', 'conduction, conductivity and thermal force against Braginskii', &
            error(:3)
        call require(all(error(:3) < 0.03_dp), 'collisions with an impurity')
        call require(all(abs(rich - log(1.25_dp)) < 1e-12_dp) .and. all(abs(mixed - [1.0_dp, 1.0_dp, &
            1.0_dp, 1.5625_dp, 1.0_dp]) < 1e-12_dp), 'ions of the fuel as impurity')
        field%r0 = 1.65_dp; field%f = -4; field%q0 = 6; field%q2 = 0
        call circular_mesh(m, field, 0.5_dp, 16, 8, 6)
        call uniform_model(m, model)
        ! The fuel alone carries the current across the field, which is next to none here.
        model%viscosity = 1.28_dp; model%ds = 1e-12_dp*model%d
        model%limit = 1e9_dp; model%stress_limit = 1e9_dp; model%length = 1e15_dp
        allocate (y(5, m%n), r0(5, m%n), r1(5, m%n))
        do i = 1, m%n
            y(:, i) = moving(m%x(1, i), m%x(3, i))
        end do
        ! Fuel of the density n/(1 + share) with the mass of all ions.
        named = model
        yn = y; yn(3, :) = y(3, :) - log(1 + share)
        named%mass(2) = (1 + share)*model%mass(2); named%ds = (1 + share)*model%ds
        allocate (named%rich(2, m%n), source=log(1 + share))
        allocate (named%mixed(5, m%n), source=1.0_dp)
        ! What goes with the mass of the fuel alone.
        named%mixed(4, :) = (1 + share)**3
        named%mixed(2, :) = 1/sqrt(1 + share); named%kap0(2) = sqrt(1 + share)*model%kap0(2)
        allocate (inner(m%n), source=.true.)
        do l = 1, m%nlegs
            if (m%tri(l) > 0) inner(m%from(l)) = .false.
        end do
        do k = 0, 1
            model%drift = k; named%drift = k
            call flow_residual(m, model, y, r0, ok)
            call require(ok, 'plasma')
            call flow_residual(m, named, yn, r1, ok)
            call require(ok, 'plasma with the other name')
            r1(3, :) = (1 + share)*r1(3, :)
            do i = 1, 5
                error(i) = maxval(abs(r1(i, :) - r0(i, :)), mask=inner)/ &
                    maxval(abs(r0(i, :)), mask=inner)
            end do
            print '(a, 5es10.2)', 'other name, error of the balances', error
            call require(all(error([1, 5]) < 1e-9_dp), 'other name')
            ! The drifts of the impurity are those of its own balance.
            call require(k > 0 .or. all(error < 1e-9_dp), 'other name without drifts')
        end do
        deallocate (y, r0, r1)
        ! Uneven shares between two plates, at rest.
        call tube_mesh(m, 10.0_dp, 7.5_dp*2*pi/36, 36)
        call uniform_model(m, model)
        deallocate (model%ds)
        model%d = 0*model%d; model%eta = model%d; model%chi = 0*model%chi
        allocate (y(4, m%n), r0(4, m%n), r1(4, m%n))
        allocate (model%rich(2, m%n), model%mixed(5, m%n), source=1.0_dp)
        do i = 1, m%n
            model%rich(:, i) = [0.3_dp, 0.1_dp]*(1 + sin(3*m%x(2, i)))
            y(:, i) = [log(20 + 5*cos(2*m%x(2, i))), log(30 + 9*sin(4*m%x(2, i))), 0.0_dp, 0.0_dp]
            y(3, i) = log(1e21_dp/sum(exp(y(:2, i) + model%rich(:, i))))
        end do
        call flow_residual(m, model, y, r1, ok)
        bare = model
        deallocate (bare%rich)
        call flow_residual(m, bare, y, r0, ok)
        inner = [(.true., i=1, m%n)]
        do l = 1, m%nlegs
            if (m%tri(l) > 0) inner(m%from(l)) = .false.
        end do
        do i = 3, 4
            error(i) = maxval(abs(r1(i, :)), mask=inner)/maxval(abs(r0(i, :)), mask=inner)
        end do
        print '(a, 2es10.2)', 'flow and force at constant pressure', error(3:4)
        call require(all(error(3:4) < 1e-10_dp), 'rest at constant pressure')
        ! Power that the charges take, and all derivatives with plates, current and drifts.
        call uniform_model(m, bare)
        model%heat_model_t = bare%heat_model_t; model%rich = 0.2_dp + 0*spread(model%d, 1, 2)
        allocate (model%mixed(5, m%n), source=0.8_dp)
        model%heavy = [(1.3_dp + 0.2_dp*sin(4.0_dp*i), i=1, m%n)]
        model%drag = reshape([(m%vol(i)*[0.3_dp*cos(3.0_dp*i), 1e-5_dp*(1.1_dp + sin(2.0_dp*i))], &
            i=1, m%n)], [2, m%n])
        model%limit_form = 1; model%limit_force = .true.
        model%wall_momentum = .false.; model%upstream_density = .true.
        model%d = bare%d; model%eta = bare%eta; model%ds = bare%ds; model%drift = 1
        deallocate (y, r0, r1)
        allocate (y(5, m%n), r0(5, m%n), r1(5, m%n), v(5, m%n), rp(5, m%n), rm(5, m%n), jv(5, m%n))
        do i = 1, m%n
            model%rich(:, i) = 0.2_dp + 0.1_dp*[sin(3.0_dp*i), cos(2.0_dp*i)]
            y(:, i) = [log(40.0_dp), log(50.0_dp), log(1e19_dp), 0.3_dp, 1.2_dp] + &
                0.05_dp*[(sin(7.0_dp*i + 3*k), k=1, 5)]
            v(:, i) = [(cos(5.0_dp*i + 2*k), k=1, 5)]
        end do
        ! The fuel carries its own momentum and the force of the impurity does work on it. Out of
        ! balance the power given and what the flow, the current and the force lack are the power
        ! into the walls.
        allocate (flux(3, m%nlegs))
        do k = 0, 1
            named = model
            if (k == 1) deallocate (named%drag, named%heavy)
            named%drift = 0; named%eta = 0*model%eta; named%wall_momentum = .true.
            call flow_residual(m, named, y, r0, ok, wall=flux)
            error(1 + k) = (sum(r0(1:2, :)) + sum(named%heat) + sum(y(4:5, :)*r0(4:5, :)) + &
                sum(named%push*speed*y(4, :)) - sum(r0(3, :)*(speed*y(4, :))**2)/(100*qe)* &
                named%mass(2)/2 - sum(flux(1:2, :)))/sum(flux(1:2, :))
        end do
        print '(a, 2es10.2)', 'power of a flow with an impurity, without, error', error(:2)
        call require(ok .and. all(abs(error(:2)) < 1e-10_dp), 'power of a flow with an impurity')
        call flow_residual(m, model, y, r0, ok)
        call require(ok, 'plasma between the plates')
        allocate (model%dirt)
        associate (dirt => model%dirt)
            allocate (dirt%line(2), dirt%continuum(2), dirt%ionisation(2), dirt%recombination(2))
            dirt%potential = [11.0_dp, 24.0_dp]
            call power_law(dirt%line(1), ATOMIC_POWER, 1e-32_dp, 0.5_dp, 0.1_dp)
            call power_law(dirt%line(2), ATOMIC_POWER, 2e-32_dp, 0.4_dp, 0.2_dp)
            call power_law(dirt%continuum(1), ATOMIC_POWER, 1e-33_dp, 0.3_dp, 0.0_dp)
            call power_law(dirt%continuum(2), ATOMIC_POWER, 2e-33_dp, 0.2_dp, 0.0_dp)
            call power_law(dirt%ionisation(1), ATOMIC_RATE, 1e-14_dp, 0.6_dp, 0.0_dp)
            call power_law(dirt%ionisation(2), ATOMIC_RATE, 3e-15_dp, 0.7_dp, 0.1_dp)
            call power_law(dirt%recombination(1), ATOMIC_RATE, 2e-15_dp, -0.5_dp, 0.0_dp)
            call power_law(dirt%recombination(2), ATOMIC_RATE, 1e-15_dp, -0.6_dp, 0.1_dp)
            dirt%n = spread([1e17_dp, 3e17_dp, 2e17_dp], 2, m%n)
        end associate
        call flow_residual(m, model, y, r1, ok, jac=jac)
        error(1) = 0
        do i = 1, m%n
            t = exp(y(1, i)); ne = exp(y(3, i) + model%rich(1, i))
            want = 1e17_dp*(1e-32_dp*t**0.5_dp*(ne/1e19_dp)**0.1_dp + qe*11*1e-14_dp*t**0.6_dp) + &
                3e17_dp*(2e-32_dp*t**0.4_dp*(ne/1e19_dp)**0.2_dp + 1e-33_dp*t**0.3_dp + qe*24* &
                3e-15_dp*t**0.7_dp*(ne/1e19_dp)**0.1_dp - qe*11*2e-15_dp*t**(-0.5_dp)) + &
                2e17_dp*(2e-33_dp*t**0.2_dp - qe*24*1e-15_dp*t**(-0.6_dp)*(ne/1e19_dp)**0.1_dp)
            error(1) = max(error(1), abs((r1(1, i) - r0(1, i))/(want*ne*m%vol(i)) - 1))
        end do
        print '(a, es10.2)', 'power of the charges, error', error(1)
        ! The other terms of the balance of the node are larger and take digits.
        call require(error(1) < 1e-6_dp, 'power of the charges')
        jv = transpose(reshape(csc_matvec(jac%a, [transpose(v)]), [m%n, 5]))
        call flow_residual(m, model, y + g*v, rp, ok)
        call flow_residual(m, model, y - g*v, rm, ok)
        do i = 1, 5
            error(i) = norm2((rp(i, :) - rm(i, :))/(2*g) - jv(i, :))/norm2(jv(i, :))
        end do
        print '(a, 5es10.2)', 'Jacobian with an impurity', error
        call require(all(error < 1e-5_dp), 'Jacobian with an impurity')
    end subroutine mixture_in_plasma

    ! Drifts of an ion of charge 1 and the mass of the fuel against those of the fuel. Those of
    ! the field go with 1/k. All ions made leave at the side, and no density is negative, also where
    ! the drifts carry a hundred times more than diffusion.
    subroutine charge_drifts()
        use fortsparse, only: csc_t, csc_matvec
        use milca_charge_states_3d, only: charge_drift
        use milca_field_aligned_solver, only: fa_solver_t
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(impurity_t) :: imp
        type(csc_t) :: a
        real(dp), allocatable :: y(:, :), r0(:, :), r1(:, :), one(:), three(:), cold(:), n(:, :), &
            wall(:, :), strength(:), first(:, :)
        type(fa_solver_t) :: solver
        logical, allocatable :: inner(:)
        real(dp) :: error(2, 2), lost, carried
        integer :: c, i
        logical :: ok
        field%r0 = 1.65_dp; field%f = -4; field%q0 = 6; field%q2 = 0
        do c = 1, 2
            call circular_mesh(m, field, 0.5_dp, 16*c, 8, 6)
            call uniform_model(m, model)
            allocate (y(5, m%n), r0(5, m%n), r1(5, m%n))
            do i = 1, m%n
                y(:, i) = moving(m%x(1, i), m%x(3, i))
            end do
            inner = hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) < 1.0_dp/3
            call flow_residual(m, model, y, r0, ok)
            model%drift = 1
            call flow_residual(m, model, y, r1, ok)
            r1 = (r1 - r0)/(100*qe)
            strength = spread(1.0_dp, 1, m%n)
            call charge_drift(m, model%mass(2), strength, y, 1, a)
            one = csc_matvec(a, exp(y(3, :)))
            call charge_drift(m, model%mass(2), strength, y, 3, a)
            three = csc_matvec(a, exp(y(3, :)))
            y(4, :) = 0; y(2, :) = log(1e-6_dp)
            call charge_drift(m, model%mass(2), strength, y, 1, a)
            cold = csc_matvec(a, exp(y(3, :)))
            error(1, c) = maxval(abs(one - r1(3, :)), mask=inner)/maxval(abs(r1(3, :)), mask=inner)
            error(2, c) = maxval(abs(3*(three - cold) - (one - cold)))/maxval(abs(one - cold))
            print '(a, i4, 2es10.2)', 'drifts of the charges, of the fuel and with the charge', &
                16*c, error(:, c)
            deallocate (y, r0, r1)
        end do
        call require(error(1, 2) < 0.03_dp .and. error(1, 1) > 3*error(1, 2), 'drifts of charge 1')
        call require(all(error(2, :) < 1e-5_dp), 'drifts with the charge')
        ! The drifts pile the ions up in front of the closed wall, in a layer that needs 32 cells.
        call circular_mesh(m, field, 0.5_dp, 32, 8, 6)
        strength = spread(1.0_dp, 1, m%n)
        allocate (y(5, m%n))
        do i = 1, m%n
            y(:, i) = moving(m%x(1, i), m%x(3, i))
        end do
        imp%length = spread(10.0_dp, 1, m%n); imp%d = spread(0.1_dp, 1, m%n)
        imp%source = 1e20_dp*m%vol*merge(1.0_dp, 0.0_dp, hypot(m%x(1, :) - 1.85_dp, m%x(3, :)) < &
            0.1_dp)
        allocate (imp%ionisation(2, m%n), source=1e-16_dp)
        allocate (imp%recombination(2, m%n), source=3e-17_dp)
        allocate (n(3, m%n), wall(3, m%nlegs))
        ! The lines close on themselves, so only the side of the wall takes ions.
        imp%drift = strength; imp%decay = 0.02_dp
        call charge_states_solve(m, imp, y, n, wall, ok)
        call require(ok, 'charges with drifts')
        lost = sum(matmul(n, m%side*imp%d))/imp%decay/sum(imp%source)
        print '(a, 2es10.2)', 'balance and lowest density', lost - 1, minval(n)/maxval(n)
        call require(abs(lost - 1) < 1e-3_dp, 'balance with drifts')
        call require(minval(n) > -1e-3_dp*maxval(n), 'positive densities')
        ! Nodes that share one density: no potential deep among them moves the ions outside. The
        ! second solution starts from the first and its factors.
        imp%core = hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) < 0.25_dp
        call charge_states_solve(m, imp, y, n, wall, ok, kept=solver)
        call require(ok, 'charges around a core')
        first = n
        where (hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) < 0.1_dp) y(5, :) = y(5, :) + 1
        call charge_states_solve(m, imp, y, n, wall, ok, first, solver)
        lost = sum(matmul(n, m%side*imp%d))/imp%decay/sum(imp%source)
        error(1, 1) = maxval(abs(n - first))/maxval(n)
        error(2, 1) = 0
        do i = 1, 3
            error(2, 1) = max(error(2, 1), maxval(n(i, :), mask=imp%core)/ &
                minval(n(i, :), mask=imp%core) - 1)
        end do
        print '(a, 3es10.2)', 'core: balance, change by its potential, spread', lost - 1, error(:, 1)
        call require(ok .and. abs(lost - 1) < 1e-3_dp, 'balance around a core')
        call require(error(1, 1) < 1e-4_dp .and. abs(error(2, 1)) < 1e-12_dp, 'core of one density')
        ! E x B across the plasma with surfaces in place of the wall. It carries forty times what
        ! diffusion does over the plasma, and as much as that from cell to cell.
        deallocate (imp%core)
        imp%passing = spread(1, 1, size(m%rim, 2))
        do i = 1, m%n
            y(5, i) = 10*(m%x(1, i) - 0.6_dp*m%x(3, i))/volt
        end do
        call charge_states_solve(m, imp, y, n, wall, ok, carried=carried)
        call require(ok, 'charges through surfaces')
        lost = (sum(matmul(n, m%side*imp%d))/imp%decay + carried)/sum(imp%source)
        print '(a, 2es10.2)', 'balance and lowest density with surfaces', lost - 1, minval(n)/maxval(n)
        call require(abs(lost - 1) < 1e-3_dp, 'balance with surfaces')
        call require(minval(n) > -1e-3_dp*maxval(n), 'positive densities with surfaces')
        call filled_cells()
    end subroutine charge_drifts

    !> E x B through a plasma of eight cells across, in which the charges change little from cell
    !> to cell and get lost slowly. A cell at the surface takes in ions by its own density and must
    !> not grow by itself: the densities are found for every direction of the flow.
    subroutine filled_cells()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(impurity_t) :: imp
        real(dp), allocatable :: y(:, :), n(:, :), wall(:, :), loss(:), momentum(:, :)
        real(dp), parameter :: speed_e = 40, angle = 2*pi/12    ! m/s
        real(dp) :: h, carried, balance, worst
        integer :: i, k, solved
        logical :: ok
        ! The flow changes by 2 h/R from one face of a cell to the next, less than the loss.
        field%r0 = 20; field%f = -20; field%q0 = 6; field%q2 = 0
        call circular_mesh(m, field, 0.5_dp, 8, 8, 6)
        h = 1/8.0_dp
        allocate (y(5, m%n), n(1, m%n), wall(1, m%nlegs))
        y(1:2, :) = 0; y(3, :) = log(1e19_dp); y(4, :) = 0
        ! So short a free path leaves nothing of the conduction along the field.
        imp%length = spread(1e-9_dp, 1, m%n)
        imp%d = spread(0.01_dp*speed_e*h, 1, m%n)
        imp%drift = spread(1.0_dp, 1, m%n)
        imp%passing = spread(1, 1, size(m%rim, 2))
        allocate (imp%ionisation(0, m%n), imp%recombination(0, m%n))
        loss = 0.03_dp*speed_e/h*m%vol
        imp%leak = loss; imp%sound = spread(1.0_dp, 1, m%n)
        imp%source = 1e18_dp*m%vol*exp(-((m%x(1, :) - field%r0 + 0.05_dp)**2 + (m%x(3, :) + 0.1_dp)**2)/0.5_dp)
        solved = 0; worst = 0
        do k = 1, 12
            do i = 1, m%n
                y(5, i) = speed_e*(cos(k*angle)*(m%x(1, i) - field%r0) + &
                    sin(k*angle)*m%x(3, i))/volt
            end do
            call charge_states_solve(m, imp, y, n, wall, ok, carried=carried)
            if (.not. ok) cycle
            solved = solved + 1
            balance = (sum(loss*n(1, :)) + carried)/sum(imp%source) - 1
            worst = max(worst, abs(balance), -minval(n)/maxval(n))
        end do
        print '(a, i4, es10.2)', 'directions with filled cells, balance and lowest density', solved, worst
        call require(solved == 12, 'charges in cells that the drifts fill')
        call require(worst < 1e-3_dp, 'balance in cells that the drifts fill')
        ! Without forces they keep the speed of the fuel through all of this.
        allocate (momentum(3, m%n))
        y(4, :) = 1e-3_dp
        call charge_states_solve(m, imp, y, n, wall, ok, momentum=momentum)
        call require(ok, 'drifts and flow')
        worst = maxval(abs(momentum(1, :)/(imp%mass*1.66053906892e-27_dp*1e-3_dp*speed*imp%source) - 1))
        print '(a, es10.2)', 'momentum of ions with the speed of the fuel in drifts, error', worst
        call require(ok .and. worst < 1e-3_dp, 'momentum in drifts')
        call require(abs(sum(momentum(3, :))) <= 1e-9_dp*sum(abs(momentum(3, :))), 'kinetic energy in drifts')
    end subroutine filled_cells

    ! Colder and thinner towards the plates, with a slow flow to them.
    pure real(dp) function plasma(x1, field1)
        real(dp), intent(in) :: x1
        integer, intent(in) :: field1
        real(dp) :: s1(4)
        s1 = [log(40 - x1**2/10), log(50 - x1**2/8), log(2e19_dp*(1 - (x1/20)**2)), &
            300*x1/speed]
        plasma = s1(field1)
    end function plasma

    real(dp) function change(imp, rate, x1, n1)
        type(impurity_t), intent(in) :: imp
        real(dp), intent(in) :: rate, x1, n1
        real(dp) :: te, ti, mu, alpha, beta, tau, other, field, w, d
        te = exp(plasma(x1, 1)); ti = exp(plasma(x1, 2))
        ! E = -(T_e n'/n + 1.71 T_e') of an electron fluid without current.
        field = te*(x1/200)/(1 - (x1/20)**2) + 1.71_dp*x1/5
        call impurity_force_coefficients(2.0_dp, imp%mass, imp%ion, mu, alpha, beta)
        call impurity_friction_time(imp%mass, imp%ion, ti, exp(plasma(x1, 3)), 2.0_dp, &
            imp%coulomb_log, tau)
        ! The gradient of T_i in the pressure of the impurity takes one from beta.
        call impurity_fluid_force(2.0_dp, alpha, beta - 1, qe, field, -x1/5, -x1/4, 300*x1, tau, &
            imp%mass*1.66053906892e-27_dp, other, w)
        d = tau*qe*ti/(imp%mass*1.66053906892e-27_dp)
        change = (w*n1 - rate*x1)/d
    end function change

    ! Current and heat of the electrons at the plate against the integrals over a Maxwellian
    ! whose electrons faster than the barrier reach the wall. The share yield of them comes back
    ! from rest at the wall with the energy of the barrier. Cold and hot ions, plates that draw
    ! electrons and ions.
    subroutine plate_sheath()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), parameter :: ratio(3) = [0.25_dp, 1.0_dp, 4.0_dp], yield(2) = [0.0_dp, 0.3_dp], &
            drop(3) = [1.5_dp, 3.0_dp, 5.0_dp], te = 20
        integer, parameter :: steps = 20000
        real(dp) :: y(5), z(2), f(8), df(8, 5), w(2), dw(2, 5), x, area, n, thermal, v, dv, &
            ions, flux, heat, error(2), low, high, density
        real(dp) :: many(2), fast(2)
        integer :: l, i, j, k, q
        logical :: ok
        call tube_mesh(m, 10.0_dp, 7.5_dp*2*pi/36, 36)
        call uniform_model(m, model)
        l = findloc(m%tri > 0, .true., 1)
        error = 0; low = 0; high = 0
        do k = 1, 3
            model%secondary = yield(min(k, 2))
            ! Last with an impurity, which brings electrons and ions of its own.
            many = merge([1.3_dp, 1.1_dp], [1.0_dp, 1.0_dp], k == 3)
            if (k == 3) model%rich = spread(log(many), 2, m%n)
            do j = 1, 3
                do i = 1, 3
                    y = [log(te), log(ratio(i)*te), log(1e19_dp), 2e4_dp, drop(j)*te]
                    call target_state(model, m, l, y, z, f, df, w, dw, ok, x)
                    call require(ok, 'state of the plate')
                    area = m%area(l)*m%bmean(l)/m%bend(l)
                    ions = f(3)/area
                    ions = many(1)*ions
                    n = ions/sqrt(qe*sum(many*exp(z))/model%mass(2))
                    thermal = sqrt(qe*exp(z(1))/model%mass(1))
                    flux = 0; heat = 0
                    dv = 10*thermal/steps
                    do q = 1, steps
                        v = sqrt(2*max(x, 0.0_dp))*thermal + (q - 0.5_dp)*dv
                        density = n*exp(-(v/thermal)**2/2)/(sqrt(2*pi)*thermal)*dv
                        flux = flux + v*density
                        heat = heat + v*density*(model%mass(1)*v**2/2 + qe*exp(z(1)))
                    end do
                    heat = heat - model%secondary*flux*x*qe*exp(z(1))
                    flux = (1 - model%secondary)*flux
                    low = min(low, f(5)/(qe*f(3))); high = max(high, f(5)/(qe*f(3)))
                    error = max(error, [abs(f(5)/(qe*area) - (ions - flux))/max(ions, flux), &
                        abs(f(1)/area/heat - 1)])
                end do
            end do
        end do
        ! Plasma three times as fast as sound keeps its flux and its momentum up to the wall, for
        ! which the heat has to be the same there. Slow plasma arrives with the speed of sound.
        model%secondary = 0; deallocate (model%rich)
        model%kap0 = 1e9_dp; model%limit = 1e9_dp
        thermal = sqrt(2*qe*te/model%mass(2))
        do k = 1, 2
            y = [log(te), log(te), log(1e19_dp), merge(3.0_dp, 0.5_dp, k == 1)*thermal, 3*te]
            call target_state(model, m, l, y, z, f, df, w, dw, ok, x)
            area = 1e19_dp*m%area(l)*m%bmean(l)/m%bend(l)
            fast(k) = f(3)/(area*merge(3*thermal, (1 + 0.5_dp**2)/2*thermal, k == 1))
        end do
        print '(a, 2f9.5)', 'flux of ions at three and half the speed of sound over the exact one', fast
        call require(all(abs(fast - 1) < 2e-3_dp), 'fast flow at the plate')
        print '(a, 4f9.4)', 'error of current and heat, current over that of the ions', error, &
            low, high
        call require(low < -1 .and. high > 0.3_dp, 'range of the currents')
        ! The rounding of the barrier, 0.0025/x, is the largest error.
        call require(all(error < 0.01_dp), 'electrons at the plate')
    end subroutine plate_sheath

    ! Without a potential no current flows: a plate that ions reach at 0.5 to 7 times the speed of
    ! sound takes as many electrons, each with gamma_e T. With a potential it has a state for any
    ! plasma with Te/Ti from 1/243 to 729, drawing electrons or ions. An undefined flow has none.
    subroutine fast_ions()
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), parameter :: mach(4) = [0.5_dp, 1.5_dp, 3.0_dp, 7.0_dp], g = 1e-5_dp
        real(dp) :: y(5), yp(5), z(2), f(8), fp(8), fm(8), df(8, 5), w(2), dw(2, 5), &
            other(8, 5), by, error(3), te, ti
        integer :: l, i, j, k, q, lost
        logical :: ok
        call tube_mesh(m, 10.0_dp, 7.5_dp*2*pi/36, 36)
        call uniform_model(m, model)
        deallocate (model%ds)
        l = findloc(m%tri > 0, .true., 1)
        error = 0
        do i = 1, size(mach)
            y = [log(2.0_dp), log(40.0_dp), log(1e19_dp), &
                mach(i)*sqrt(qe*42/model%mass(2)), 0.0_dp]
            call target_state(model, m, l, y, z, f, df, w, dw, ok)
            call require(ok, 'plate with fast ions')
            error(1) = max(error(1), abs(f(5)/(qe*f(3))))
            error(2) = max(error(2), abs(f(1)/(model%gamma(1)*qe*exp(z(1))*f(3)) - 1))
            do j = 1, 4
                by = merge(1e5_dp, 1.0_dp, j == 4)
                yp = y; yp(j) = y(j) + g*by
                call target_state(model, m, l, yp, z, fp, other, w, dw, ok)
                yp(j) = y(j) - g*by
                call target_state(model, m, l, yp, z, fm, other, w, dw, ok)
                error(3) = max(error(3), by*maxval(abs((fp(:3) - fm(:3))/(2*g*by) - df(:3, j))/f(:3)))
            end do
        end do
        ! At the speed of sound the ions at the plate still follow those at the node. Without that
        ! nothing holds the flow there, and Newton cycles in a large plasma.
        do i = 1, 30
            y(4) = sqrt(qe*sum(exp(z))/model%mass(2))
            call target_state(model, m, l, y, z, f, df, w, dw, ok)
        end do
        by = (df(8, 4) - f(8)/f(7)*df(7, 4))/(model%mass(2)*f(7))
        print '(a, f7.3)', 'slope of the speed at the plate in that at the node', by
        call require(by > 0.3_dp .and. by < 0.7_dp, 'flow at the speed of sound')
        y(4) = ieee_value(0.0_dp, ieee_quiet_nan)
        call target_state(model, m, l, y, z, f, df, w, dw, ok)
        call require(.not. ok, 'no state at a plate for an undefined flow')
        call uniform_model(m, model)
        lost = 0
        do i = 0, 6
            do j = 0, min(i + 5, 6)
                do k = -4, 4
                    do q = 0, 3
                        te = 0.5_dp*3.0_dp**i; ti = 0.5_dp*3.0_dp**j
                        y = [log(te), log(ti), log(1e19_dp), &
                            q*0.7_dp*sqrt(qe*ti/model%mass(2)), k*te]
                        call target_state(model, m, l, y, z, f, df, w, dw, ok)
                        if (.not. ok) lost = lost + 1
                    end do
                end do
            end do
        end do
        print '(a, 3es10.2, a, i0)', 'plate with fast ions, error of current, heat and slopes', &
            error, ', states without a result ', lost
        call require(all(error < [1e-12_dp, 1e-12_dp, 1e-6_dp]), 'current and heat of fast ions')
        call require(lost == 0, 'states of a plate')
    end subroutine fast_ions

    ! A flow u ~ B with a density or temperature constant on surfaces needs no sources. What the
    ! balance of the nodes shows instead is diffusion of the interpolation across the field. The
    ! positive weights of open lines smear what a leg takes by |u| h^2/(8 s), up to 1.8 m^2/s here.
    ! Both legs of a node do so with opposite signs, which leaves a part (h/width)^2/10 of it at most.
    subroutine spreading()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        real(dp), allocatable :: y(:, :), r(:, :)
        integer, parameter :: cells = 48
        real(dp), parameter :: u0 = 3e4_dp, minor = 0.5_dp, h = 2*minor/cells
        real(dp) :: added(5), top, below, d, curved, width, leg
        integer :: k, i, st
        logical :: ok, heated
        field%r0 = 1.65_dp; field%f = -4; field%q0 = 1.5_dp; field%q2 = 0
        call mesh_add_revolution(wall, 1, reshape([(field%r0 + minor*cos(2*pi*i/128), &
            minor*sin(2*pi*i/128), i=0, 128)], [2, 129]), 0.0_dp, 2*pi, 180)
        call mesh_finalize(wall, 64)
        grid%r = spread([(field%r0 + h*(i - 0.5_dp) - minor, i=1, cells)], 2, 1)
        grid%z = grid%r - field%r0
        grid%planes = 8
        allocate (grid%open(cells, cells, grid%planes), source=.true.)
        call fa_build(m, field, wall, grid, st)
        call require(st == FA_OK, 'mesh')
        call uniform_model(m, model)
        deallocate (model%ds)
        model%d = 0; model%eta = 0; model%chi = 0; model%kap0 = tiny(1.0_dp); model%tau0 = 0
        allocate (y(4, m%n), r(4, m%n))
        do k = 1, 5
            ! Density, heat, density with a given diffusivity to show that the sum finds it, and
            ! density and heat in a profile of the width of a cell.
            model%d = merge(0.01_dp, 0.0_dp, k == 3)
            width = merge(h, 0.15_dp, k > 3)
            heated = k == 2 .or. k == 5
            y(:2, :) = log(1e-3_dp); y(3, :) = log(1e19_dp)
            y(4, :) = u0/speed*norm2(m%b, 1)*1.65_dp/4
            do i = 1, m%n
                d = hypot(m%x(1, i) - 1.65_dp, m%x(3, i))/width
                y(merge(1, 3, heated), i) = y(merge(1, 3, heated), i) - d**2/2
            end do
            call flow_residual(m, model, y, r, ok)
            call require(ok, 'flow on surfaces')
            ! Least squares against the second derivatives across the field.
            top = 0; below = 0
            do i = 1, m%n
                d = hypot(m%x(1, i) - 1.65_dp, m%x(3, i))/width
                if (d*width > 0.35_dp) cycle
                curved = exp(-d**2/2)*(d**2 - 2)/width**2*m%vol(i)*1e19_dp
                top = top - merge(r(1, i)/(2.5_dp*qe*1e-3_dp), r(3, i)/(100*qe), heated)*curved
                below = below + curved**2
            end do
            added(k) = top/below
        end do
        leg = u0*h**2/(8*minval(m%length, mask=m%tri == 0))
        print '(a, 6es10.2)', 'diffusivity added to density and heat, with 0.01 given, '// &
            'width of a cell, |u| h^2/(8 s) [m^2/s]', added, leg
        ! At the share a, b of the way between two nodes the weights take 1 - W = (a (1 - a) kx^2 +
        ! b (1 - b) ky^2) h^2/2 from a wave k. Both legs together take <(1 - W)^2>/2 = 0.032 (k h)^4/8
        ! of its flow u/s. The fit weighs k^2 of the Gaussian as 3/width^2. The shortest leg makes this
        ! a bound. The interpolation of ln n changes the factor, not the order.
        call require(all(abs(added(:2)) < 0.096_dp*leg*(h/0.15_dp)**2) .and. &
            all(abs(added(4:)) < 0.096_dp*leg), 'diffusion of the interpolation')
        call require(abs((added(3) - added(1))/0.01_dp - 1) < 0.02_dp, 'diffusion given')
    end subroutine spreading

    ! Current across a toroidal field with a conductivity proportional to n, whatever the
    ! temperature does: div(e n dt grad(phi)) = 2 b e n dt for phi = a ln R + b Z^2.
    subroutine conductivity()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), allocatable :: y(:, :), r(:, :)
        real(dp), parameter :: n = 1e19_dp, a = 300, b = 500, per_ev = 2.5e-4_dp
        real(dp) :: error(2), x, z
        integer :: c, i
        logical :: ok
        field%r0 = 1.65_dp; field%f = -4; field%straight = .true.
        do c = 1, 2
            call circular_mesh(m, field, 0.5_dp, 16*c, 8, 6)
            call uniform_model(m, model)
            model%ds = 0; model%ds_per_ev = per_ev; model%link = 0
            allocate (y(5, m%n), r(5, m%n))
            do i = 1, m%n
                x = m%x(1, i); z = m%x(3, i)
                y(:, i) = [log(30*exp(4*z + 2*(x - 1.65_dp))), log(50.0_dp), log(n), 0.0_dp, &
                    (a*log(x) + b*z**2)/volt]
            end do
            call flow_residual(m, model, y, r, ok)
            call require(ok, 'current across the field')
            error(c) = 0
            do i = 1, m%n
                if (hypot(m%x(1, i) - 1.65_dp, m%x(3, i)) > 0.3_dp) cycle
                error(c) = max(error(c), abs(-r(5, i)/volt/(2*b*qe*n*per_ev*m%vol(i)) - 1))
            end do
            deallocate (y, r)
        end do
        print '(a, 2es11.2)', 'current across the field, error', error
        call require(error(2) < 0.01_dp, 'conductivity across the field')
    end subroutine conductivity

    ! Plasma between two circles without a wall in it. Three cells behind the inner one carry the
    ! flux to it, and the next three hold it. The faces to places beyond the outer one leak.
    subroutine ring_mesh(m, model, field, inner, outer, cells)
        type(fa_mesh_t), intent(out) :: m
        type(flow_model_t), intent(out) :: model
        type(circular_field_t), intent(in) :: field
        real(dp), intent(in) :: inner, outer
        integer, intent(in) :: cells
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        real(dp) :: far(cells, cells), normal(2, cells, cells, 1)
        real(dp), allocatable :: past(:)
        integer :: i, j, st
        real(dp) :: a
        a = outer + 0.1_dp
        call mesh_add_revolution(wall, 1, reshape([(field%r0 + 1.1_dp*a*cos(2*pi*i/128), &
            1.1_dp*a*sin(2*pi*i/128), i=0, 128)], [2, 129]), 0.0_dp, 2*pi, 180)
        call mesh_finalize(wall, 64)
        grid%r = spread([(field%r0 + a*(2*(i - 0.5_dp)/cells - 1), i=1, cells)], 2, 1)
        grid%z = grid%r - field%r0
        grid%planes = 16; grid%order = 4
        do j = 1, cells
            far(:, j) = hypot(grid%r(:, 1) - field%r0, grid%z(j, 1))
            normal(1, :, j, 1) = (grid%r(:, 1) - field%r0)/far(:, j)
            normal(2, :, j, 1) = grid%z(j, 1)/far(:, j)
        end do
        grid%keep = reshape(far < outer .and. far > inner - 6*(grid%r(2, 1) - grid%r(1, 1)), [cells, cells, 1])
        call fa_build(m, field, wall, grid, st)
        call require(st == FA_OK, 'ring')
        call uniform_model(m, model)
        past = (inner - hypot(m%x(1, :) - field%r0, m%x(3, :)))/(grid%r(2, 1) - grid%r(1, 1))
        model%core = past > 3; model%behind = past > 0
        model%gauge = linear_mean(m%vol*exp(-past**2), past)
        model%leak = fa_cut(m, reshape(far >= outer, [cells, cells, 1]), normal)
        model%deep = outer - hypot(m%x(1, :) - field%r0, m%x(3, :))
    end subroutine ring_mesh

    !> A cold dense node beside a hot thin one gains heat at any ratio of the densities, and
    !> on a smooth profile the particles carry 5/2 T each to second order in the spacing.
    subroutine cold_node()
        real(dp) :: f(2), ratio, h, err(2)
        integer :: k
        ratio = 2
        do k = 1, 12
            ! From the thin node at 100 eV to the dense one at 1e-3 eV, per qe.
            call cross_ions(0.0_dp, log(ratio), log(100.0_dp), log(1e-3_dp), 1.0_dp, f)
            call require(sum(f) > 0, 'heat flows from a cold dense node to a hot thin one')
            ratio = 2*ratio
        end do
        h = 0.2_dp
        do k = 1, 2
            ! n = exp(-s), T = exp(-2 s) around s = 0, with the flux 5/2 n T of the unit D.
            call cross_ions(h/2, -h/2, h, -h, 1/h, f)
            err(k) = abs(f(1)/2.5_dp - 1)
            h = h/2
        end do
        call require(err(1) < 0.05_dp .and. err(1) > 3.5_dp*err(2), 'order of the carried heat')
        ! Nor does an empty end of a leg give ions to the flow at the other one, up to 2.4 times
        ! the speed of sound, be it hotter, rich and heavy by an impurity, or with a flow of its own.
        do k = 1, 3
            h = 0.8_dp*k
            call require(empty_end(1.0_dp, 1.0_dp, h) < 0, 'ions out of an empty end')
            call require(empty_end(10.0_dp, 1.0_dp, h) < 0, 'ions out of an empty hot end')
            call require(empty_end(40.0_dp, 100.0_dp, h) < 0, &
                'ions out of an empty end with an impurity')
            call require(empty_end(10.0_dp, 1.0_dp, h, -0.5_dp) < 0, &
                'ions out of an empty end that flows away')
        end do
        ! Between similar ends at rest the flux is the share of the damping times c (n_a - n_b)/2.
        h = empty_end(1.0_dp, 1.0_dp, 0.0_dp, thin=0.02_dp, damping=0.125_dp)
        call require(abs(h/(0.125_dp*(exp(0.02_dp) - 1)/2) - 1) < 1e-5_dp, 'share of the damping')
        ! Legs of half the area start from either end.
        call require(abs(empty_plane()/(2*empty_end(40.0_dp, 100.0_dp, 0.9_dp)) - 1) < 0.01_dp, &
            'ions out of an empty plane with an impurity')
    end subroutine cold_node

    !> The same in the balance of the plasma: ions per area and n c_s out of a plane without fuel but
    !> with an impurity that is 100 times heavier and has 40 times the pressure per ion. The fuel
    !> beside it leaves with 0.9 c_s on both sides.
    real(dp) function empty_plane()
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), allocatable :: y(:, :), r(:, :)
        logical, allocatable :: empty(:)
        real(dp) :: sound
        integer :: a
        logical :: ok
        call tube_mesh(m, 10.0_dp, 7.5_dp*2*pi/36, 36)
        call uniform_model(m, model)
        deallocate (model%ds)
        model%d = 0*model%d; model%eta = model%d; model%chi = 0*model%chi
        sound = sqrt(2*50*qe/model%mass(2))
        a = minloc(abs(m%x(2, :) - pi), 1)
        empty = abs(m%x(2, :) - m%x(2, a)) < 1e-9_dp
        allocate (y(4, m%n), r(4, m%n))
        y(1:2, :) = log(50.0_dp); y(3, :) = log(1e19_dp)
        y(4, :) = sign(0.9_dp*sound/speed, m%x(2, :) - m%x(2, a))*sign(1.0_dp, m%b(2, :))
        allocate (model%rich(2, m%n), source=0.0_dp)
        allocate (model%mixed(5, m%n), model%heavy(m%n), source=1.0_dp)
        where (empty)
            y(3, :) = y(3, :) - 60
            y(4, :) = 0
            model%rich(1, :) = log(40.0_dp); model%rich(2, :) = log(40.0_dp)
            model%heavy = 100
        end where
        call flow_residual(m, model, y, r, ok)
        call require(ok, 'empty plane')
        empty_plane = r(3, a)/(100*qe*1e19_dp*sound*sum(m%area, mask=m%from == a))
        print '(a, es11.3)', 'ions out of an empty plane', empty_plane
    end function empty_plane

    !> Ions from the end a of a leg without particles to the end b in units of n c_s there, for the
    !> temperature (and ions per ion of the fuel) and the mass of a in units of those of b, and the
    !> flow of b away from a and that of a, 0 if absent, over c_s of b. Not empty but of the density
    !> exp(thin) if present, and with the share damping of the first-order part, 0 if absent.
    real(dp) function empty_end(hot, heavy, away, own, thin, damping)
        use milca_edge_transport_leaves, only: leg_flow
        real(dp), intent(in) :: hot, heavy, away
        real(dp), intent(in), optional :: own, thin, damping
        real(dp) :: t(9, 7), flow, ln_n, part
        flow = 0; ln_n = -700; part = 0
        if (present(thin)) ln_n = thin
        if (present(damping)) part = damping
        if (present(own)) flow = own
        call leg_flow(ln_n, 0.0_dp, log(hot/2), log(0.5_dp), log(hot/2), log(0.5_dp), flow, &
            away, 1.0_dp, 1.0_dp, (1 + heavy)/2, heavy, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, part, &
            t(1, 1), t(2, 1), t(3, 1), t(4, 1), t(5, 1), t(6, 1), t(7, 1), t(8, 1), &
            t(9, 1), t(1, 2), t(2, 2), t(3, 2), t(4, 2), t(5, 2), t(6, 2), t(7, 2), &
            t(8, 2), t(9, 2), t(1, 3), t(2, 3), t(3, 3), t(4, 3), t(5, 3), t(6, 3), &
            t(7, 3), t(8, 3), t(9, 3), t(1, 4), t(2, 4), t(3, 4), t(4, 4), t(5, 4), &
            t(6, 4), t(7, 4), t(8, 4), t(9, 4), t(1, 5), t(2, 5), t(3, 5), t(4, 5), &
            t(5, 5), t(6, 5), t(7, 5), t(8, 5), t(9, 5), t(1, 6), t(2, 6), t(3, 6), &
            t(4, 6), t(5, 6), t(6, 6), t(7, 6), t(8, 6), t(9, 6), t(1, 7), t(2, 7), &
            t(3, 7), t(4, 7), t(5, 7), t(6, 7), t(7, 7), t(8, 7), t(9, 7))
        empty_end = t(1, 1)
        print '(a, 5es11.3)', 'ions out of an empty end, heat and mass of it, flows', empty_end, &
            hot, heavy, away, flow
    end function empty_end

    !> Heat f of the ions from a node i to its neighbour a by diffusion with D = 1 and by
    !> conduction with chi = 3, per elementary charge.
    subroutine cross_ions(li, la, ti, ta, c, f)
        use milca_edge_transport_leaves, only: cross_flow, cross_heat
        real(dp), intent(in) :: li, la, ti, ta, c
        real(dp), intent(out) :: f(2)
        real(dp) :: u(11, 5), x(5), z(5)
        call cross_flow(li, la, la, ti, ta, ti, ta, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, c, &
            0.0_dp, 1.0_dp, 1.0_dp, &
            u(1, 1), u(2, 1), u(3, 1), u(4, 1), u(5, 1), u(6, 1), u(7, 1), u(8, 1), &
            u(9, 1), u(10, 1), u(11, 1), u(1, 2), u(2, 2), u(3, 2), u(4, 2), u(5, 2), &
            u(6, 2), u(7, 2), u(8, 2), u(9, 2), u(10, 2), u(11, 2), u(1, 3), u(2, 3), &
            u(3, 3), u(4, 3), u(5, 3), u(6, 3), u(7, 3), u(8, 3), u(9, 3), u(10, 3), &
            u(11, 3), u(1, 4), u(2, 4), u(3, 4), u(4, 4), u(5, 4), u(6, 4), u(7, 4), &
            u(8, 4), u(9, 4), u(10, 4), u(11, 4), &
            u(1, 5), u(2, 5), u(3, 5), u(4, 5), u(5, 5), u(6, 5), u(7, 5), u(8, 5), &
            u(9, 5), u(10, 5), u(11, 5))
        call cross_heat(li, ti, ta, ta, 3.0_dp, 1.0_dp, c, 0.0_dp, 0.0_dp, x(1), x(2), x(3), &
            x(4), x(5), z(1), z(2), z(3), z(4), z(5))
        f = [u(1, 4), x(1)]
    end subroutine cross_ions

    ! Power P per species through the inner circle and out of the outer one at r = a as
    ! b n c_s T S without particles: T(a) from that power and T(r) = T(a) + P ln(a/r)/(4 pi^2 R0
    ! chi n). Then the same temperatures everywhere and a leak of ions: n(r) = n(a) + G ln(a/r)/
    ! (4 pi^2 R0 D) with G = c n(a) c_s S. Exact for R0 >> a.
    subroutine inner_surface()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(flow_state_t) :: state
        real(dp), parameter :: r0 = 50, inner = 0.3_dp, outer = 0.5_dp, n0 = 1e19_dp, &
            power = 2e5_dp, leaks(2) = [3e-3_dp, 2e-2_dp]
        real(dp) :: area, t_out, t_in, sound, ratio, error(3, 2), got
        integer :: c, a, st
        field%r0 = r0; field%f = 100; field%q0 = 3; field%q2 = 0; field%periods = 0
        area = 4*pi**2*r0*outer
        do c = 1, 2
            call ring_mesh(m, model, field, inner, outer, 30*c)
            error(1, c) = sum(model%leak)/area - 1
            model%tau0 = 0; model%aim = log(n0); model%leaks = [0.0_dp, leaks(2)]
            deallocate (model%ds)
            model%heat = spread(merge(m%vol, 0.0_dp, model%core), 1, 2)
            model%heat = model%heat*power/sum(model%heat(1, :))
            if (allocated(state%y)) deallocate (state%y)
            allocate (state%y(4, m%n))
            state%y = spread([log(50.0_dp), log(50.0_dp), log(n0), 0.0_dp], 2, m%n)
            call flow_solve(m, model, state, st, 1e-9_dp)
            call require(st == HEAT_OK, 'heat through a ring')
            ! b n sqrt(2 e T/m) e T S = P.
            t_out = (power/(leaks(2)*n0*area*qe*sqrt(2*qe/model%mass(2))))**(2.0_dp/3)
            t_in = t_out + power*log(outer/inner)/(4*pi**2*r0*n0*qe)
            a = findloc(model%core, .true., 1)
            error(2, c) = maxval(abs(exp(matmul(state%y(:2, :), model%gauge))/t_in - 1))
            call require(all(abs(state%y(1, :) - state%y(1, a)) < 1e-9_dp .or. &
                .not. model%core), 'one temperature at the inner boundary')
            ! The stairs of the boundary drive a small flow, by which the electrons heat the ions.
            call require(abs(sum(state%side(:2)) - 2*power) < 1e-3_dp*power .and. &
                maxval(abs(state%side(:2) - power)) < 0.02_dp*power .and. &
                maxval(abs(state%inner(:2) - power)) < 1e-9_dp*power, 'power through a ring')
            ! One temperature everywhere.
            model%leaks = leaks(1)*[1.0_dp, 2.5_dp]
            model%chi = 1e6_dp
            call flow_solve(m, model, state, st, 1e-9_dp)
            call require(st == HEAT_OK, 'particles through a ring')
            sound = sqrt(qe*sum(exp(state%y(:2, a)))/model%mass(2))
            ratio = leaks(1)*sound*outer*log(outer/inner)
            got = state%inner(3)*(1 + ratio)/(leaks(1)*n0*sound*area)
            error(3, c) = got - 1
            call require(abs(state%side(3)/state%inner(3) - 1) < 1e-6_dp, 'particles leave')
            print '(a, i4, 3es11.2)', 'ring, error of area, T and particles', 30*c, error(:, c)
        end do
        call require(abs(error(1, 2)) < 3e-3_dp, 'area of the boundary')
        call require(all(abs(error(2:3, 2)) < 0.05_dp) .and. all(abs(error(2:3, 2)) < &
            0.7_dp*abs(error(2:3, 1))), 'ring')
    end subroutine inner_surface

    ! A potential d sin(theta) in a uniform plasma drives n d 2 pi^2 r (2 R0)/F through the circle
    ! of radius r, which is 4 pi n d R0/(r F) times the area in it (the integral
    ! of R/B d(phi) along it with R/B = R^2/F in a toroidal field), and brings
    ! 3/2 T per particle into the plasma. The derivatives of all terms against differences.
    subroutine inner_drift()
        use fortsparse, only: csc_sum_t
        use fortsparse, only: csc_matvec
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(csc_sum_t) :: jac
        real(dp), parameter :: r0 = 3, inner = 0.3_dp, height = 20, n0 = 1e19_dp, t0 = 80, &
            step = 1e-6_dp
        real(dp), allocatable :: y(:, :), r(:, :), up(:, :), down(:, :), v(:, :)
        real(dp) :: through(3), exact(2), gain(2), error(2), rate, off, h, hidden
        integer :: c, a, i, j
        logical :: ok
        field%r0 = r0; field%f = 6; field%q0 = 1e7_dp; field%q2 = 0; field%periods = 0
        do c = 1, 2
            call ring_mesh(m, model, field, inner, 0.5_dp, 40*c)
            model%drift = 1; model%ln_core = log(n0)
            model%ambipolar = 0*model%d; model%poloidal = 0*model%d
            ! Only E x B moves anything.
            model%link = 0; model%ds = 0
            allocate (y(5, m%n), r(5, m%n))
            do a = 1, m%n
                y(:, a) = [log(t0), log(t0), log(n0), 0.0_dp, height/volt*m%x(3, a)/inner]
            end do
            call flow_residual(m, model, y, r, ok, inner=through)
            call require(ok, 'ring with drifts')
            ! The cells around the axis up to the boundary, whose area replaces pi r^2.
            h = 1.2_dp/(40*c)
            hidden = h**2*count([((hypot(i - 0.5_dp, j - 0.5_dp)*h <= inner - 6*h, i=1, 20*c), &
                j=1, 20*c)])*4
            exact = n0*height*4*pi*r0/(inner*field%f)*(hidden + h**2*[count(model%core), &
                count(model%behind)])
            error(c) = abs(abs(through(3))/exact(1) - 1)
            a = findloc(model%core, .true., 1)
            ! The work of the pressure is that at the circle.
            gain = (2.5_dp*abs(through(3)) - abs(r(:2, a))/(qe*t0))/exact(2)
            print '(a, i4, 4es11.2)', 'flux by E x B, error, work and heat per particle', 40*c, &
                error(c), gain, through(1)/(through(3)*qe*t0)
            call require(all(abs(gain - 1) < 1e-9_dp) .and. &
                all(abs(abs(through(:2))/(qe*t0) - abs(r(:2, a))/(qe*t0) - exact(2)) < 1e-9_dp*exact(2)), 'heat with E x B')
            deallocate (y, r)
        end do
        call require(maxval(error) < 1e-10_dp, 'flux by E x B')
        field%q0 = 3
        call ring_mesh(m, model, field, inner, 0.5_dp, 24)
        model%drift = 1; model%ln_core = log(n0); model%leaks = [3e-3_dp, 2e-2_dp]
        model%ambipolar = 0*model%d; model%poloidal = 0*model%d
        model%passing = merge(1, 0, hypot(m%x(1, m%rim(1, :)) - r0, m%x(3, m%rim(1, :))) > 0.4_dp)
        allocate (y(5, m%n), r(5, m%n), up(5, m%n), down(5, m%n), v(5, m%n))
        do a = 1, m%n
            v(:, a) = [(sin(real(7*a + 3*i, dp)), i=1, 5)]
            y(:, a) = [log(t0), log(t0), log(n0), 0.1_dp, 0.3_dp] + 0.2_dp*[(sin(3*m%x(1, a) + &
                i*m%x(3, a)), i=1, 5)]
        end do
        rate = 0
        call flow_residual(m, model, y, r, ok, jac=jac)
        call flow_residual(m, model, y + step*v, up, ok)
        call flow_residual(m, model, y - step*v, down, ok)
        r = transpose(reshape(csc_matvec(jac%a, reshape(transpose(v), [5*m%n])), [m%n, 5]))
        up = (up - down)/(2*step)
        do i = 1, 5
            off = maxval(abs(up(i, :) - r(i, :)))/maxval(abs(up(i, :)))
            rate = max(rate, off)
            print '(a, i3, es11.2)', 'derivatives of equation', i, off
        end do
        call require(rate < 1e-5_dp, 'derivatives of the boundaries')
    end subroutine inner_drift

    ! Coefficients one, no sources, for tests of single terms.
    subroutine uniform_model(m, model)
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(out) :: model
        call heat_coulomb(model%heat_model_t, 15.0_dp)
        model%length = 1e9_dp
        model%d = spread(1.0_dp, 1, m%n); model%eta = model%d; model%ds = model%d
        model%chi = spread(model%d, 1, 2); model%push = 0*model%d
        model%source = 0*model%d; model%heat = 0*model%chi
    end subroutine uniform_model

    ! Potential [V] without net current out of any node, for given plasma.
    subroutine current_balance(m, model, y, phi)
        use fortsparse, only: csc_sum_t
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :)
        real(dp), allocatable, intent(out) :: phi(:)
        type(csc_sum_t) :: jac
        real(dp), allocatable :: r(:, :), full(:, :)
        integer :: j, k, info, pivot(m%n)
        logical :: ok
        allocate (r(5, m%n), full(m%n, m%n), source=0.0_dp)
        call flow_residual(m, model, y, r, ok, jac=jac)
        call require(ok, 'balance of the currents')
        do j = 1, m%n
            do k = jac%a%col_ptr(4*m%n + j), jac%a%col_ptr(4*m%n + j + 1) - 1
                if (jac%a%row_idx(k) > 4*m%n) full(jac%a%row_idx(k) - 4*m%n, j) = jac%a%val(k)
            end do
            ! Without a wall the level of the potential is free.
            full(j, j) = full(j, j)*(1 + 1e-9_dp)
        end do
        phi = -r(5, :)
        call dgesv(m%n, 1, full, m%n, pivot, phi, m%n, info)
        call require(info == 0, 'potential')
        phi = volt*(phi + y(5, :))
    end subroutine current_balance

    ! Drifts of the ions in a given plasma that moves near the speed of sound against the
    ! divergences of E x B, v = b x grad(phi)/B, and of the magnetic drifts, 2 dG/dZ/(e F) with
    ! the means G of a Maxwellian, for b = F/(R B) e_phi. The work on the pressure against the
    ! power that the current of both species takes.
    subroutine drift()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), allocatable :: y(:, :), r1(:, :), r0(:, :)
        real(dp) :: error(3, 3), top(3), exact(3), balance, limit, unit(3), a, &
            leak(2)
        integer :: c, i
        logical :: ok
        field%periods = 0
        field%r0 = 1.65_dp; field%f = -4; field%q0 = 6; field%q2 = 0
        ! The third time without the centrifugal force.
        do c = 1, 3
            call circular_mesh(m, field, 0.5_dp, 16*min(c, 2), 8, 6)
            call uniform_model(m, model)
            model%centrifugal = c < 3
            allocate (y(5, m%n), r1(5, m%n), r0(5, m%n))
            do i = 1, m%n
                y(:, i) = moving(m%x(1, i), m%x(3, i))
            end do
            call flow_residual(m, model, y, r0, ok)
            model%drift = 1
            call flow_residual(m, model, y, r1, ok)
            r1 = r1 - r0
            call require(ok, 'plasma with drifts')
            ! Heat, kinetic energy and the power of the current.
            balance = (sum(r1(1:2, :)) + sum(y(5, :)*r1(5, :)) + sum(y(4, :)*r1(4, :)) - &
                model%mass(2)*speed**2/(200*qe)*sum(y(4, :)**2*r1(3, :)))/ &
                sum(abs(y(5, :)*r1(5, :)))
            limit = 1e-13_dp*sum(abs(y(5, :)*r0(5, :)))/sum(abs(y(5, :)*r1(5, :)))
            error(:, c) = 0; top = 0; unit = [100*qe, model%mass(2)*speed**2, qe]
            do i = 1, m%n
                if (hypot(m%x(1, i) - 1.65_dp, m%x(3, i)) > 1.0_dp/3) cycle
                exact = divergences(m%x(1, i), m%x(3, i), model%mass(2)*speed**2/(2*qe), &
                        field, merge(1.0_dp, 0.0_dp, c < 3))/field%f
                error(:, c) = max(error(:, c), abs(r1([3, 4, 2], i)/unit/m%vol(i) - exact))
                top = max(top, abs(exact))
            end do
            error(:, c) = error(:, c)/top
            print '(a, i5, 4es11.2)', 'drifts, error of particles, momentum, heat, balance', &
                16*min(c, 2), error(:, c), balance
            call require(abs(balance) < max(limit, 1e-12_dp), 'power of the drifts')
            ! Cold ions have no heat to lose. Between cells of different density and flow the
            ! drifts bring them that of the relative motion, also where the drifts set in.
            model%drifting = min(max((hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) - 0.2_dp)/0.05_dp, &
                0.0_dp), 1.0_dp)
            do i = 1, m%n
                y(2:4, i) = [log(1e-2_dp), log(1e19_dp) - 9*mod(i, 2), 0.5_dp*(-1)**i*mod(i, 3)]
            end do
            call flow_residual(m, model, y, r1, ok)
            model%drift = 0
            call flow_residual(m, model, y, r0, ok)
            r1 = r1 - r0
            print '(a, 2es11.2)', 'heat that cold ions lose and gain', maxval(r1(2, :)), &
                maxval(-r1(2, :))
            call require(maxval(r1(2, :)) < 3e-3_dp*maxval(-r1(2, :)), 'heat of cold ions')
            ! The power balances also where the drifts set in.
            do i = 1, m%n
                y(:, i) = moving(m%x(1, i), m%x(3, i))
            end do
            call flow_residual(m, model, y, r0, ok)
            model%drift = 1
            call flow_residual(m, model, y, r1, ok)
            r1 = r1 - r0
            balance = (sum(r1(1:2, :)) + sum(y(5, :)*r1(5, :)) + sum(y(4, :)*r1(4, :)) - &
                model%mass(2)*speed**2/(200*qe)*sum(y(4, :)**2*r1(3, :)))/ &
                sum(abs(y(5, :)*r1(5, :)))
            print '(a, es11.2)', 'the same balance where the drifts set in', balance
            call require(abs(balance) < max(limit, 1e-12_dp), 'power of the drifts that set in')
            model%drift = 0
            ! Pressures that are constant on circles drive no net flow through them.
            do i = 1, m%n
                a = hypot(m%x(1, i) - 1.65_dp, m%x(3, i))
                y(:, i) = [log(1500 - 2500*a), log(1500 - 2500*a), log(3e19_dp - 3e19_dp*a), &
                    0.0_dp, 0.0_dp]
            end do
            call flow_residual(m, model, y, r0, ok)
            model%drift = 1
            call flow_residual(m, model, y, r1, ok)
            r1 = r1 - r0
            leak = [sum(r1(3, :), hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) < 0.225_dp), &
                sum(abs(r1(3, :)), hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) < 0.225_dp)]
            print '(a, 2es11.2)', 'net and total drift of particles inside a circle', leak
            call require(abs(leak(1)) < 3e-3_dp*leak(2), 'net drift through a circle')
            deallocate (y, r1, r0, model%drifting)
        end do
        call require(all(error(:, 2) < 0.03_dp .and. error(:, 1)/error(:, 2) > 3), 'drifts')
        call require(all(error(:, 3) < 0.03_dp), 'drifts without the centrifugal force')
    end subroutine drift

    ! Isothermal flow between two plates across Z with E x B at the speed V = g b c towards the
    ! upper one and a uniform source S. With the component b of the field and U = (b u + V)/(b c),
    ! of 1 and -1 at the plates, the momentum n (U (U - g) + 1) is the same everywhere. The
    ! plates then get n c b in the ratio (2 + g)/(2 - g), the density at a plate is that of the
    ! whole flux and particles leave at the rate S.
    subroutine drift_sheath()
        use fortsparse, only: csc_sum_t
        type(slab_field_t) :: field
        type(fa_mesh_t) :: m
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        type(flow_model_t) :: model
        type(csc_sum_t) :: jac
        real(dp), allocatable :: y(:, :), r(:, :), full(:, :), step(:), to_wall(:, :)
        integer, allocatable :: pivot(:)
        real(dp), parameter :: r0 = 20, half = 0.5_dp, t = 20, rate = 1e22_dp
        real(dp) :: c, error(2, 2, 2), g, total, x, u, peak, exact(2), h, way(2)
        integer :: i, j, k, l, it, case, sweep, rows, info
        logical :: ok
        c = sqrt(2*qe*t/(2.014_dp*1.66053906892e-27_dp))
        field%periods = 0; field%r0 = r0
        do case = 1, 2
            g = 0.4_dp*case
            do sweep = 1, 2
                wall = edge_mesh_t()
                call mesh_add_revolution(wall, 1, reshape([r0 - 0.3_dp, -half, r0 + 0.3_dp, -half, &
                    r0 + 0.3_dp, half, r0 - 0.3_dp, half, r0 - 0.3_dp, -half], [2, 5]), 0.0_dp, &
                    2*pi, 90)
                call mesh_finalize(wall, 32)
                grid = fa_grid_t()
                grid%planes = 120*3**(sweep - 1); grid%order = 2
                rows = 14*3**(sweep - 1)
                grid%r = reshape([(r0 - 0.25_dp + (i - 0.5_dp)/10, i=1, 5)], [5, 1])
                grid%z = reshape([(-half + (i - 0.5_dp)*2*half/rows, i=1, rows)], [rows, 1])
                call fa_build(m, field, wall, grid, i)
                call require(i == FA_OK, 'slab')
                call uniform_model(m, model)
                model%kap0 = 1e9_dp; model%power = 0; model%limit = 1e9_dp
                model%drift = 1; model%eta = 1e-6_dp*model%d
                model%d = model%eta; model%ds = model%eta
                model%source = rate*m%vol
                if (allocated(y)) deallocate (y, r, full, step, to_wall, pivot)
                allocate (y(5, m%n), r(5, m%n), full(2*m%n, 2*m%n), step(2*m%n), pivot(2*m%n), &
                    to_wall(3, m%nlegs))
                do i = 1, m%n
                    y(:, i) = [log(t), log(t), log(1e18_dp), 0.9_dp*m%x(3, i)/half*c/speed, &
                        -g*field%b*c*field%f/m%x(1, i)*(m%x(1, i) - r0)/volt]
                end do
                do it = 1, 200
                    call flow_residual(m, model, y, r, ok, jac=jac, rate=1e5_dp*0.7_dp**it)
                    call require(ok, 'plasma between plates')
                    full = 0
                    do j = 2*m%n + 1, 4*m%n
                        do k = jac%a%col_ptr(j), jac%a%col_ptr(j + 1) - 1
                            i = jac%a%row_idx(k)
                            if (i > 2*m%n .and. i <= 4*m%n) full(i - 2*m%n, j - 2*m%n) = jac%a%val(k)
                        end do
                    end do
                    step = -[r(3, :), r(4, :)]
                    call dgesv(2*m%n, 1, full, 2*m%n, pivot, step, 2*m%n, info)
                    call require(info == 0, 'step')
                    h = min(1.0_dp, 0.5_dp/maxval(abs(step)))
                    y(3, :) = y(3, :) + h*step(:m%n); y(4, :) = y(4, :) + h*step(m%n + 1:)
                    if (it > 60 .and. maxval(abs(step)) < 1e-9_dp) exit
                end do
                call require(it <= 200, 'flow with E x B between plates')
                call flow_residual(m, model, y, r, ok, wall=to_wall)
                ! Half of the E x B flow is missing in the columns at the sides.
                total = rate*sum(m%vol, abs(m%x(1, :) - r0) < 0.15_dp)
                way = 0
                do l = 1, m%nlegs
                    k = merge(1, 2, m%xend(3, l) > 0)
                    if (abs(m%x(1, m%from(l)) - r0) > 0.15_dp) cycle
                    if (m%tri(l) > 0) way(k) = way(k) + to_wall(3, l)
                end do
                exact = total*[2 + g, 2 - g]/4
                error(1, sweep, case) = maxval(abs(way - exact))/total
                error(2, sweep, case) = 0
                do i = 1, m%n
                    if (abs(m%x(1, i) - r0) > 0.15_dp) cycle
                    ! The flux is S (z - z0) with no flow at z0 = -g L/2, so that with x = z/L + g/2
                    ! x (U (U - g) + 1) = (2 - g^2/2) U.
                    x = m%x(3, i)/half + g/2
                    u = g*x + 2 - g**2/2
                    u = 2*x/(u + sqrt(max(u**2 - 4*x**2, 0.0_dp)))
                    ! The slope of the profile is infinite at the plate.
                    peak = rate*half/(field%b*c)*(2 - g**2/2)/(u*(u - g) + 1)
                    if (abs(u) > 0.5_dp) cycle
                    error(2, sweep, case) = max(error(2, sweep, case), abs(exp(y(3, i))/peak - 1))
                end do
                print '(a, i4, f5.1, 2f9.4, es11.2)', 'rows, g, fluxes, error of the density', rows, g, &
                    way/total, error(2, sweep, case)
            end do
        end do
        call require(all(error(1, :, :) < 3e-3_dp) .and. all(error(2, 2, :) < 0.08_dp), &
            'flow with E x B into the plates')
    end subroutine drift_sheath

    ! The magnetic drift 2 G/(e F) along Z at the wall, which no ion passes: a cell keeps what
    ! drifts through its open faces. A pressure that changes along the wall drives nothing into it.
    ! The same for an ion of an impurity with the charge 1.
    subroutine drift_wall()
        use fortsparse, only: csc_t, csc_matvec
        use milca_charge_states_3d, only: charge_drift
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        type(flow_model_t) :: model
        type(csc_t) :: a
        real(dp), allocatable :: y(:, :), r1(:, :), r0(:, :), one(:), exact(:)
        real(dp), parameter :: near = 1e-4_dp
        real(dp) :: h, g(-1:1), error(6, 2), lost(3), balance(2), top
        integer :: c, i, k
        logical :: ok_all(2)
        field%r0 = 1.65_dp; field%f = -4; field%q0 = 6; field%q2 = 0
        call mesh_add_revolution(wall, 1, reshape([1.15_dp, -0.5_dp, 2.15_dp, -0.5_dp, 2.15_dp, &
            0.5_dp, 1.15_dp, 0.5_dp, 1.15_dp, -0.5_dp], [2, 5]), 0.0_dp, 2*pi, 90)
        call mesh_finalize(wall, 32)
        grid%planes = 8; grid%order = 6
        do c = 1, 2
            grid%r = spread([(1.15_dp + (i - 0.5_dp)/(16*c), i=1, 16*c)], 2, 1)
            grid%z = grid%r - 1.65_dp
            call fa_build(m, field, wall, grid, i)
            call require(i == FA_OK, 'box')
            call uniform_model(m, model)
            h = 1.0_dp/(16*c)
            allocate (y(5, m%n), r1(5, m%n), r0(5, m%n), exact(m%n))
            do i = 1, m%n
                y(:, i) = at_rest(m%x(1, i), m%x(3, i))
                g = [(pressure(m%x(1, i), m%x(3, i) + k*near), k=-1, 1)]
                exact(i) = (g(1) - g(-1))/(2*near)
                do k = -1, 1, 2
                    if (.not. any(hypot(m%x(1, :) - m%x(1, i), m%x(3, :) - m%x(3, i) - k*h) < &
                        near)) exact(i) = exact(i) - k*g(0)/h
                end do
                exact(i) = 2*exact(i)/field%f*m%vol(i)
            end do
            call flow_residual(m, model, y, r0, ok_all(1))
            model%drift = 1
            call flow_residual(m, model, y, r1, ok_all(2))
            call require(all(ok_all), 'plasma at the wall')
            r1 = r1 - r0
            call charge_drift(m, model%mass(2), spread(1.0_dp, 1, m%n), y, 1, a)
            one = csc_matvec(a, exp(y(3, :)))
            ! Te = Ti, so that the current is that of twice the pressure.
            error(:3, c) = [maxval(abs(r1(3, :)/(100*qe) - exact)), maxval(abs(r1(5, :)/ &
                (volt*2*qe) - exact)), maxval(abs(one - exact))]/maxval(abs(exact))
            ! Surfaces in place of the wall let the drift pass, with the plasma of the node, half
            ! a cell away. Without them it would pile up with the flux that exact held so far.
            top = maxval(abs(exact))
            do i = 1, m%n
                exact(i) = (pressure(m%x(1, i), m%x(3, i) + near) - &
                    pressure(m%x(1, i), m%x(3, i) - near))/near/field%f*m%vol(i)
            end do
            model%passing = spread(1, 1, size(m%rim, 2))
            call flow_residual(m, model, y, r1, ok_all(2), side=lost)
            r1 = r1 - r0
            call charge_drift(m, model%mass(2), spread(1.0_dp, 1, m%n), y, 1, a, model%passing)
            one = csc_matvec(a, exp(y(3, :)))
            error(4:, c) = [maxval(abs(r1(3, :)/(100*qe) - exact)), maxval(abs(r1(5, :)/ &
                (volt*2*qe) - exact)), maxval(abs(one - exact))]/top
            ! Balances with E x B, a flow and Te /= Ti.
            do i = 1, m%n
                y(:, i) = y(:, i) + 0.2_dp*[(sin(3*m%x(1, i) + k*m%x(3, i)), k=1, 5)]
            end do
            model%drift = 0
            call flow_residual(m, model, y, r0, ok_all(1))
            model%drift = 1
            call flow_residual(m, model, y, r1, ok_all(2), side=lost)
            r1 = r1 - r0
            balance = [sum(r1(3, :))/(100*qe)/lost(3) - 1, (sum(r1(:2, :)) + &
                sum(y(5, :)*r1(5, :) + y(4, :)*r1(4, :) - model%mass(2)*(speed*y(4, :))**2/2* &
                r1(3, :)/(100*qe)))/sum(lost(:2)) - 1]
            print '(a, i4, 6es10.2)', 'drift at the wall and through a surface, error of ions, '// &
                'current, charges', 16*c, error(:, c)
            print '(a, 2es10.2)', 'balance of ions and energy', balance
            call require(maxval(abs(balance)) < 1e-9_dp, 'what the drifts carry through a surface')
            deallocate (model%passing)
            deallocate (y, r1, r0, exact)
        end do
        call require(all(error(:, 2) < 0.1_dp .and. error(:, 1)/error(:, 2) > 1.7_dp), &
            'drift at the wall')
    end subroutine drift_wall

    ! E x B along a surface that the grid meets in steps of three cells. The density falls across
    ! it. None of the flow crosses the surface, so that whole steps let out as much as they take in.
    subroutine surface_steps()
        use fortsparse, only: csc_t
        use milca_charge_states_3d, only: charge_drift
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(edge_mesh_t) :: wall
        type(fa_grid_t) :: grid
        type(flow_model_t) :: model
        type(csc_t) :: a
        integer, parameter :: cells = 24
        real(dp), parameter :: h = 1.0_dp/cells, normal(2) = [1, 3]/sqrt(10.0_dp)
        real(dp), allocatable :: y(:, :), up(:, :), down(:, :), past(:, :), flow(:, :), depth(:)
        integer, allocatable :: passing(:)
        logical, allocatable :: steps(:)
        real(dp) :: net(2, 2), part(3), most
        real(dp), allocatable :: down2(:, :)
        integer :: i, j, k
        logical :: ok(2)
        field%r0 = 200; field%f = -200; field%q0 = 50; field%q2 = 0; field%periods = 0
        call mesh_add_revolution(wall, 1, reshape([199.5_dp, -0.5_dp, 200.5_dp, -0.5_dp, 200.5_dp, &
            0.5_dp, 199.5_dp, 0.5_dp, 199.5_dp, -0.5_dp], [2, 5]), 0.0_dp, 2*pi, 90)
        call mesh_finalize(wall, 32)
        grid%planes = 8; grid%order = 4
        grid%r = spread([(199.5_dp + (i - 0.5_dp)*h, i=1, cells)], 2, 1)
        grid%z = grid%r - 200
        grid%keep = reshape([((distance(grid%r(i, 1), grid%z(j, 1), h) > 0, i=1, cells), j=1, cells)], &
            [cells, cells, 1])
        call fa_build(m, field, wall, grid, i)
        call require(i == FA_OK, 'box with steps')
        depth = distance(m%x(1, :), m%x(3, :), h)
        call uniform_model(m, model)
        model%drift = 1
        model%passing = [(0, i=1, size(m%rim, 2))]
        steps = [(.false., i=1, m%n)]
        do i = 1, size(m%rim, 2)
            associate (to => m%past(:2, i))
                if (minval(to) < 1 .or. maxval(to) > cells) cycle
                model%passing(i) = 1
                steps(m%rim(1, i)) = abs(m%x(3, m%rim(1, i)) - 0.5_dp*h) < 1.1_dp*h
            end associate
        end do
        allocate (y(5, m%n), up(5, m%n), down(5, m%n), down2(5, m%n), past(m%n, 2), flow(m%n, 2))
        do k = 1, 2
            if (k == 2) call fa_onto(m, spread(normal, 2, m%n), depth, model%beside, model%share)
            ! Half the difference of the flows of both directions leaves out the other drifts.
            do j = 1, 2
                do i = 1, m%n
                    y(:, i) = [log(3.0_dp), log(3.0_dp), log(1e19_dp) + 0.5_dp*depth(i)/h, 0.0_dp, &
                        (9 + (3 - 2*j)*0.15_dp*depth(i)/h)/volt]
                end do
                call flow_residual(m, model, y, up, ok(1))
                passing = model%passing; model%passing = 0
                call flow_residual(m, model, y, down, ok(2))
                model%passing = passing
                call require(all(ok), 'plasma with steps')
                flow(:, j) = up(3, :) - down(3, :)
                call charge_drift(m, model%mass(2), spread(1.0_dp, 1, m%n), y, 1, a, model%passing, &
                    past(:, j), model%beside, model%share)
                past(:, j) = past(:, j)*exp(y(3, :))
            end do
            net(:, k) = [sum(flow(:, 1) - flow(:, 2), steps)/sum(abs(flow(:, 1) - flow(:, 2)), steps), &
                sum(past(:, 1) - past(:, 2), steps)/sum(abs(past(:, 1) - past(:, 2)), steps)]
        end do
        print '(a, i4, 4es10.2)', 'net share of the ions along steps, state of the cell and surface', &
            count(steps), net
        call require(count(steps) == 9 .and. all(abs(net(:, 1)) > 0.05_dp), 'steps of three cells')
        ! E x B goes with R/B_phi, that is R^2, which changes by 2 (3 h)/R over a step.
        call require(all(abs(net(:, 2)) < 6*h/field%r0), 'no ions from a flow along the surface')
        ! What flows through the surface follows the density of the cell. If more came in than in
        ! proportion, an excess would feed itself, and if less went out, an empty cell would go on
        ! to lose ions.
        y(3, :) = log(1e19_dp)
        most = 0
        do i = 1, m%n
            if (.not. steps(i)) cycle
            do k = 1, 3
                up = y; up(3, i) = up(3, i) + (k - 2)*1e-3_dp
                call flow_residual(m, model, up, down, ok(1))
                passing = model%passing; model%passing = 0
                call flow_residual(m, model, up, down2, ok(2))
                model%passing = passing
                call require(all(ok), 'plasma with more ions in a cell')
                part(k) = down(3, i) - down2(3, i)
            end do
            most = max(most, abs((part(3) - part(1))/(2e-3_dp*part(2)) - 1))
        end do
        print '(a, es10.2)', 'flow through the surface against the ions of the cell, largest error', most
        call require(most < 1e-4_dp, 'flow through the surface follows the density of the cell')
    end subroutine surface_steps

    ! From the surface through x + 3 z = h/6 into the plasma at r = 200 + x.
    elemental real(dp) function distance(r, z, h)
        real(dp), intent(in) :: r, z, h
        distance = (h/6 - (r - 200) - 3*z)/sqrt(10.0_dp)
    end function distance

    function at_rest(x, z) result(y)
        real(dp), intent(in) :: x, z
        real(dp) :: y(5)
        y = moving(x, z)
        y(1) = y(2); y(4:5) = 0
    end function at_rest

    real(dp) function pressure(x, z)
        real(dp), intent(in) :: x, z
        real(dp) :: y(5)
        y = at_rest(x, z)
        pressure = exp(y(2) + y(3))
    end function pressure

    ! Force of the viscosity on a flow that varies along the field against
    ! B^(3/2) grad_par(eta/B^2 grad_par(B^(1/2) u)), from the stress p_par - p_perp of
    ! Braginskii, no force on u = B^(-1/2) and the energy of the flow as heat of the ions.
    subroutine viscosity()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), allocatable :: y(:, :), r1(:, :), r0(:, :), r2(:, :)
        real(dp) :: error(2), top, exact, heat, still, spin(3), tau
        integer :: c, i, kind
        logical :: ok
        field%r0 = 1.65_dp; field%f = -4; field%q0 = 2; field%q2 = 0
        do c = 1, 2
            call circular_mesh(m, field, 0.5_dp, 24*c, 12*c, 6)
            call uniform_model(m, model)
            model%tau0 = 4e10_dp; model%stress_limit = 1e9_dp
            allocate (y(5, m%n), r1(5, m%n), r0(5, m%n), r2(5, m%n))
            do kind = 1, 2
                do i = 1, m%n
                    y(:, i) = [log(100.0_dp), log(100.0_dp), log(1e19_dp), &
                        merge(0.1_dp*wave(m%x(1, i), m%x(3, i)), &
                        0.1_dp/sqrt(norm2(m%b(:, i))), kind == 1), 0.0_dp]
                end do
                model%viscosity = 0
                call flow_residual(m, model, y, r0, ok)
                model%viscosity = 1.28_dp
                call flow_residual(m, model, y, r1, ok)
                call require(ok, 'plasma with viscosity')
                r1 = r1 - r0
                if (kind == 1) then
                    ! Ions that stream freely over 10 m. n, Ti and with them the share are uniform.
                    model%length = 10
                    call flow_residual(m, model, y, r2, ok)
                    model%length = 1e9_dp
                    tau = 4e10_dp*sqrt(2*model%mass(2)/model%mass(1))*1e3_dp/1e19_dp
                    r2(4, :) = r2(4, :) - r0(4, :) - r1(4, :)/ &
                        (1 + 1.28_dp*tau*sqrt(100*qe/model%mass(2))/10)
                    call require(ok .and. maxval(abs(r2(4, :))) < 1e-6_dp*maxval(abs(r1(4, :))), &
                        'viscosity of streaming ions')
                end if
                if (kind == 2) then
                    still = maxval(abs(r1(4, :)/m%vol), hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) < 0.3_dp)/top
                    exit
                end if
                ! Residuals of the momentum count with the unit speed.
                heat = sum(r1(2, :)) + sum(y(4, :)*r1(4, :))
                error(c) = 0; top = 0
                do i = 1, m%n
                    if (hypot(m%x(1, i) - 1.65_dp, m%x(3, i)) > 0.3_dp) cycle
                    exact = -speed**2*stretch(field, 3, m%x(1, i), m%x(3, i))*1.28_dp* &
                        qe*4e10_dp*sqrt(2*model%mass(2)/model%mass(1))*1e5_dp
                    error(c) = max(error(c), abs(r1(4, i)/m%vol(i) - exact))
                    top = max(top, abs(exact))
                end do
                error(c) = error(c)/top
                heat = heat/sum(abs(r1(2, :)))
            end do
            print '(a, i5, 3es11.2)', 'viscosity, error of force, of B^(-1/2), of energy', &
                24*c, error(c), still, heat
            call require(abs(heat) < 1e-11_dp, 'heat of the viscosity')
            deallocate (y, r1, r0, r2)
        end do
        call require(error(2) < 0.05_dp .and. error(1)/error(2) > 3, 'force of the viscosity')
        call require(still < 1e-6_dp, 'viscosity of a flow without stretching')
        ! A plasma that rotates about the axis with V = om R e_phi, u = V . b and the potential
        ! of E = -V x B, B_R = Z F/(q0 R0 R), B_Z = -(R - R0) F/(q0 R0 R), has no stress. Without the flow across the field
        ! the first part alone remains.
        do c = 1, 2
            call circular_mesh(m, field, 0.5_dp, 24*c, 12*c, 6)
            allocate (y(5, m%n), r1(5, m%n), r0(5, m%n))
            do i = 1, m%n
                y(:, i) = [log(100.0_dp), log(100.0_dp), log(1e19_dp), 1e4_dp*m%x(1, i)* &
                    m%b(2, i)/norm2(m%b(:, i))/speed, -1e4_dp*field%f/(field%r0*field%q0)* &
                    ((m%x(1, i) - field%r0)**2 + m%x(3, i)**2)/2/volt]
            end do
            call uniform_model(m, model)
            model%tau0 = 4e10_dp
            do kind = 1, 3
                model%drift = min(kind - 1, 1); model%drift_stress = kind < 3
                model%viscosity = 0
                call flow_residual(m, model, y, r0, ok)
                model%viscosity = 1.28_dp
                call flow_residual(m, model, y, r1, ok)
                call require(ok, 'plasma that rotates')
                spin(kind) = maxval(abs((r1(4, :) - r0(4, :))/m%vol), &
                    hypot(m%x(1, :) - 1.65_dp, m%x(3, :)) < 0.3_dp)
            end do
            print '(a, i5, es11.2)', 'stress of a rotation with over without the flow across', &
                24*c, spin(2)/spin(1)
            deallocate (y, r1, r0)
        end do
        call require(spin(2) < 0.02_dp*spin(1), 'viscosity of a rotation')
        call require(abs(spin(3)/spin(1) - 1) < 1e-10_dp, 'stress of the flow along the field alone')
        ! 24 - ln(n^(1/2)/T) = 12.03 at 20 eV and 1e13 cm^-3, 23 - ln(n^(1/2)/T^(3/2)) = 9.68 at 3 eV,
        ! where n in cm^-3 [NRL Plasma Formulary].
        call heat_coulomb(model%heat_model_t, 15.0_dp)
        call require(abs(15/coulomb_ratio(model%tau0, log(20.0_dp), log(1e19_dp), .false.) - 12.03_dp) < &
            0.01_dp .and. abs(15/coulomb_ratio(model%tau0, log(3.0_dp), log(1e19_dp), .false.) - 9.68_dp) &
            < 0.01_dp, 'Coulomb logarithm')
    end subroutine viscosity

    ! Plasma between two plates whose flow rises in proportion to the distance from the middle and
    ! has the speed of sound at both plates, or 1.02 of it as the change to plasma that arrives
    ! faster is rounded over a twentieth. With a constant viscosity eta its stress is the same
    ! everywhere, up to the plate. It then pushes no node, heats every cell with eta (du/ds)^2 and
    ! takes the power eta u du/ds out of each plate. Without the stress on the last
    ! stretch the nodes next to the plates carry all of it.
    subroutine wall_viscosity()
        use fortsparse, only: csc_sum_t
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, t = 20
        real(dp), allocatable :: y(:, :), r1(:, :), r2(:, :)
        real(dp) :: cs, slope, eta, area, push, heat, power, last, over, pull
        type(csc_sum_t) :: jac(2)
        integer :: i, j, k
        logical :: ok
        call tube_mesh(m, r0, half, 36)
        call uniform_model(m, model)
        model%tau0 = 4e8_dp; model%stress_limit = 1e9_dp
        ! The plates are as warm as the plasma.
        model%kap0 = 1e13_dp; model%limit = 1e9_dp
        cs = sqrt(2*qe*t/model%mass(2)); last = maxval(m%x(2, :) - pi)/half
        over = 1
        do i = 1, 50
            over = 1 + (last*over - 1 + sqrt((last*over - 1)**2 + 0.0025_dp))/2
        end do
        slope = over*cs/(r0*half)
        eta = 1.28_dp*qe*model%tau0*sqrt(2*model%mass(2)/model%mass(1))*t**2.5_dp
        allocate (y(5, m%n), r1(5, m%n), r2(5, m%n))
        do i = 1, m%n
            y(:, i) = [log(t), log(t), log(1e19_dp), slope*r0*(m%x(2, i) - pi)/speed* &
                sign(1.0_dp, m%b(2, i)), 3*t/volt]
        end do
        call flow_residual(m, model, y, r1, ok)
        call require(ok, 'flow between plates')
        model%viscosity = 1.28_dp
        call flow_residual(m, model, y, r2, ok)
        call require(ok, 'viscous flow between plates')
        r2 = r2 - r1
        area = sum(m%vol)/(2*r0*half)
        push = maxval(abs(r2(4, :)))/speed/(eta*slope*area/16)
        heat = -sum(r2(2, :))/(eta*slope**2*sum(m%vol))
        ! The residuals of the momentum count with the unit speed.
        power = (sum(r2(2, :)) + sum(y(4, :)*r2(4, :)))/(2*eta*over*cs*slope*area)
        print '(a, 4es11.3)', 'force on a node over the stress, heat and power at the plates', &
            push, heat, power
        call require(push < 1e-5_dp, 'force of a constant stress')
        call require(abs(heat - 1) < 1e-6_dp, 'heat of a constant stress')
        call require(abs(power + 1) < 1e-6_dp, 'power of the stress at the plates')
        ! Plasma at rest far above the limit of the stress, which then pulls at both plates with the
        ! share alf of the ion pressure p. The slope for Newton is that of a held viscosity, alf p over
        ! the speed of sound. The tangent is next to nothing and throws the flow beyond it.
        model%stress_limit = 0.5_dp; model%tau0 = 4e14_dp; model%tangent = 0; model%wall_momentum = .false.
        y(4, :) = 0
        do i = 1, 2
            model%viscosity = merge(0.0_dp, 1.28_dp, i == 1)
            call flow_residual(m, model, y, r1, ok, jac=jac(i))
            call require(ok, 'plasma at rest between plates')
        end do
        pull = 0
        do i = 1, m%n
            do j = 1, 2
                associate (a => jac(j)%a)
                    do k = a%col_ptr(3*m%n + i), a%col_ptr(3*m%n + i + 1) - 1
                        if (a%row_idx(k) > 3*m%n .and. a%row_idx(k) <= 4*m%n) pull = pull + (2*j - 3)*a%val(k)
                    end do
                end associate
            end do
        end do
        pull = pull/speed**2/(2*area*0.5_dp*qe*1e19_dp*t/cs)
        print '(a, f9.6)', 'slope of the limited stress at the plates over that of a held viscosity', pull
        call require(abs(pull - 1) < 1e-3_dp, 'slope of the limited stress')
    end subroutine wall_viscosity

    ! Flow (1) times B^(1/2), its slope along the field over B^2 (2) and the slope of that
    ! times B^(3/2) (3) at a point.
    recursive real(dp) function stretch(field, level, r, z) result(g)
        type(circular_field_t), intent(in) :: field
        integer, intent(in) :: level
        real(dp), intent(in) :: r, z
        real(dp), parameter :: h = 1e-3_dp
        real(dp) :: b(3), size_b
        integer :: st
        call field%eval([r, 0.0_dp, z], b, st)
        size_b = norm2(b)
        if (level == 1) then
            g = sqrt(size_b)*0.1_dp*wave(r, z)
            return
        end if
        b = b/size_b/(2*h)
        g = b(1)*(stretch(field, level - 1, r + h, z) - stretch(field, level - 1, r - h, z)) + &
            b(3)*(stretch(field, level - 1, r, z + h) - stretch(field, level - 1, r, z - h))
        g = merge(g/size_b**2, g*size_b**1.5_dp, level == 2)
    end function stretch

    pure real(dp) function wave(r, z)
        real(dp), intent(in) :: r, z
        wave = sin(3*(r - 1.65_dp))*cos(2*z) + z
    end function wave

    pure function moving(r, z) result(y)
        real(dp), intent(in) :: r, z
        real(dp) :: y(5), a, b
        a = 3*(r - 1.65_dp); b = 3*z
        y = [log(100.0_dp + 20*a), log(150.0_dp - 30*b), log(1e19_dp*(2 + sin(a + 2*b))), &
            0.9_dp*cos(a - b), sin(2*a - b)]
    end function moving

    ! What leaves a volume, times F: particles, momentum in units of m speed and heat in eV,
    ! which is the energy without that of the flow. The plane is crossed with w = R B_phi/B^2,
    !   v_E = w/R (dphi/dZ, -dphi/dR),   and by the magnetic drifts with p/(e R) (dw/dZ, -dw/dR),
    ! where the circles of circular_field_t have B_p = F rho/(R0 q0 R).
    function divergences(r, z, k0, circles, ce) result(e)
        real(dp), intent(in) :: r, z, k0, ce
        type(circular_field_t), intent(in) :: circles
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: e(3), y(5), n, u, carried(3), field(2), dr(7), dz(7), way, grad(2), bend(7)
        y = moving(r, z); n = exp(y(3)); u = y(4)
        dr = (contents(r + h, z, k0, ce) - contents(r - h, z, k0, ce))/(2*h)
        dz = (contents(r, z + h, k0, ce) - contents(r, z - h, k0, ce))/(2*h)
        way = crossing(r, z, circles)/r
        grad = [crossing(r + h, z, circles) - crossing(r - h, z, circles), &
            crossing(r, z + h, circles) - crossing(r, z - h, circles)]/(2*h*r)
        field = [dr(7), dz(7)]    ! of the potential
        bend = grad(1)*dz - grad(2)*dr
        ! n, n u and p with E x B. It works against the pressure and keeps, without B_p, R u.
        carried = way*(dr(1:3)*field(2) - dz(1:3)*field(1)) + [n, n*u, n*exp(y(2))]*bend(7)
        e(1) = carried(1) + bend(4)
        e(2) = carried(2) + n*u*bend(7)/2 + bend(5)
        e(3) = 2.5_dp*carried(3) - way*(dr(3)*field(2) - dz(3)*field(1)) + bend(6) - &
            2*k0*u*bend(5) + k0*u**2*bend(4)
    end function divergences

    ! F R B_phi/B^2
    pure real(dp) function crossing(r, z, circles)
        real(dp), intent(in) :: r, z
        type(circular_field_t), intent(in) :: circles
        crossing = r**2/(1 + ((r - circles%r0)**2 + z**2)/(circles%r0*circles%q0)**2)
    end function crossing

    !> With ce = 0 instead of 1 without the centrifugal force. The heat e(3) above of a uniform
    !> flow is then that of ions at rest.
    function contents(rr, zz, k0, ce) result(g)
        real(dp), intent(in) :: rr, zz, k0, ce
        real(dp) :: g(7), v(5), t, k
        v = moving(rr, zz); t = exp(v(2)); k = k0*v(4)**2
        g = exp(v(3))*[1.0_dp, v(4), t, t + ce*k, v(4)*(2*t + ce*k), &
            2.5_dp*t**2 + (3 + 1.5_dp*ce)*t*k + ce*k**2, 0.0_dp]
        g(7) = volt*v(5)
    end function contents

    ! The Jacobian of the coupled equations against differences.
    subroutine coupled()
        use fortsparse, only: csc_sum_t
        use fortsparse, only: csc_matvec
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: heat
        type(heat_state_t) :: state
        type(flow_model_t) :: model
        type(csc_sum_t) :: jac
        real(dp), allocatable :: y(:, :), v(:, :), rp(:, :), rm(:, :), jv(:, :), lost(:, :)
        real(dp), parameter :: g = 1e-6_dp
        real(dp) :: side(3), w, beyond(2)
        integer :: i, e, nf
        logical :: ok
        logical, allocatable :: inner(:)
        call limiter(m, heat, state, field, wall)
        model%heat_model_t = heat
        model%d = 0.5_dp + m%x(1, :); model%eta = 0.3_dp*model%d
        model%viscosity = 1.28_dp
        model%source = 1e20_dp*m%vol; model%push = 0.1_dp*m%vol
        do nf = 4, 5
        if (nf == 5) then
            model%ds = 2*model%d; model%drift = 1
            ! The Jacobian leaves out how the flow across the field changes the stress.
            model%viscosity = 0
            model%ambipolar = 0.5_dp + 0*model%d; model%poloidal = 1.17_dp + 0*model%d
            deallocate (y, v, rp, rm, jv, lost)
        end if
        allocate (y(nf, m%n), v(nf, m%n), rp(nf, m%n), rm(nf, m%n), jv(nf, m%n), &
            lost(3, m%nlegs))
        do i = 1, m%n
            y(:4, i) = [log(200.0_dp), log(150.0_dp), log(1e19_dp), 0.0_dp] + 0.1_dp* &
                [sin(7.0_dp*i), cos(5.0_dp*i), sin(3.0_dp*i), 5*cos(11.0_dp*i)]
            v(:4, i) = [cos(3.0_dp*i), sin(11.0_dp*i), cos(13.0_dp*i), sin(17.0_dp*i)]
            if (nf == 5) y(5, i) = 5 + 0.1_dp*sin(2.0_dp*i)
            if (nf == 5) v(5, i) = cos(19.0_dp*i)
        end do
        call flow_residual(m, model, y, rp, ok, jac=jac, wall=lost, side=side)
        ! Particles that leave the nodes enter the wall.
        w = sum(rp(3, :)/(100*qe) + model%source)/(sum(lost(3, :)) + side(3))
        print '(a, es11.2)', 'balance of particles', w - 1
        call require(abs(w - 1) < 1e-10_dp, 'particles')
        if (nf == 5) then
            ! What the nodes lose beyond the power into the wall, which the drifts do not change:
            ! heat, kinetic energy and the power of the current.
            do e = 1, 2
                model%drift = 2 - e
                call flow_residual(m, model, y, rp, ok, wall=lost)
                beyond(e) = sum(rp(1:2, :)) + sum(y(5, :)*rp(5, :)) + sum(y(4, :)*rp(4, :)) - &
                    model%mass(2)*speed**2/(200*qe)*sum(y(4, :)**2*rp(3, :)) - sum(lost(:2, :))
            end do
            print '(a, es11.2)', 'power of the drifts with walls', &
                (beyond(1) - beyond(2))/sum(lost(:2, :))
            call require(abs(beyond(1) - beyond(2)) < 1e-11_dp*sum(lost(:2, :)), &
                'power of the drifts with walls')
            model%drift = 1
        end if
        jv = transpose(reshape(csc_matvec(jac%a, reshape(transpose(v), [nf*m%n])), [m%n, nf]))
        call flow_residual(m, model, y + g*v, rp, ok)
        call flow_residual(m, model, y - g*v, rm, ok)
        do e = 1, nf
            print '(a, i3, es11.2)', 'Jacobian of equation', e, &
                norm2((rp(e, :) - rm(e, :))/(2*g) - jv(e, :))/norm2(jv(e, :))
            call require(norm2((rp(e, :) - rm(e, :))/(2*g) - jv(e, :)) < 1e-6_dp* &
                norm2(jv(e, :)), 'Jacobian of the flow')
        end do
        end do
        deallocate (model%ds)
        deallocate (rp); allocate (rp(4, m%n))
        ! A uniform plasma at rest stays at rest where the field varies along the lines.
        y = spread([log(200.0_dp), log(150.0_dp), log(1e19_dp), 0.0_dp], 2, m%n)
        call flow_residual(m, model, y, rp, ok)
        rp(3, :) = rp(3, :)/(100*qe) + model%source
        rp(4, :) = rp(4, :)/speed + model%push
        inner = .not. m%side > 0
        do i = 1, m%nlegs
            if (m%tri(i) > 0) inner(m%from(i)) = .false.
        end do
        do e = 3, 4
            w = maxval(abs(rp(e, :)), mask=inner)/(1e19_dp*maxval(m%area) &
                *merge(speed, 350*qe, e == 3))
            print '(a, es11.2)', 'uniform plasma at rest', w
            call require(count(inner) > m%n/4 .and. w < 1e-10_dp, 'plasma at rest')
        end do
    end subroutine coupled

    ! Rate y0 (T/eV)^a (n/1e19 m^-3)^b.
    subroutine power_law(data, quantity, y0, a, b)
        use milca_edge_atomic_data, only: atomic_data_t, atomic_provenance_t, atomic_log_poly, &
            ATOMIC_OK
        type(atomic_data_t), intent(out) :: data
        integer, intent(in) :: quantity
        real(dp), intent(in) :: y0, a, b
        type(atomic_provenance_t) :: p
        integer :: st
        p%x_range = [1e-2_dp, 1e5_dp]; p%second_range = [1e10_dp, 1e24_dp]
        call atomic_log_poly(data, quantity, reshape([0.0_dp, a, b, 0.0_dp], [2, 2]), y0, &
            1e-19_dp, p, st)
        call require(st == ATOMIC_OK, 'rate')
    end subroutine power_law

    ! Exact derivatives with atoms and radiation, and what leaves the plasma at any state
    ! against what the wall, the radiation and the new ions take.
    subroutine atoms()
        use fortsparse, only: csc_sum_t
        use fortsparse, only: csc_matvec
        use milca_atoms_3d, only: atoms_t, impurity_radiation_t, ionisation_ev
        use milca_edge_atomic_data, only: ATOMIC_RATE, ATOMIC_POWER
        use milca_edge_cooling_rate, only: cooling_power_law
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: heat
        type(heat_state_t) :: state
        type(flow_model_t) :: model
        type(csc_sum_t) :: jac
        real(dp), allocatable :: y(:, :), v(:, :), rp(:, :), rm(:, :), jv(:, :), lost(:, :)
        real(dp), parameter :: g = 1e-6_dp
        real(dp) :: side(3), losses(5), w, u, given
        integer :: i, e, nf
        logical :: ok
        call limiter(m, heat, state, field, wall)
        model%heat_model_t = heat
        model%d = 0.5_dp + m%x(1, :); model%eta = 0.3_dp*model%d
        model%source = 1e20_dp*m%vol; model%push = 0*m%vol
        allocate (model%atoms, model%dirt)
        model%atoms%recycling = 0.9_dp; model%atoms%pump = 0.1_dp
        call power_law(model%atoms%ionisation, ATOMIC_RATE, 1e-15_dp, 0.6_dp, 0.1_dp)
        call power_law(model%atoms%recombination, ATOMIC_RATE, 1e-16_dp, -0.7_dp, 0.2_dp)
        call power_law(model%atoms%exchange, ATOMIC_RATE, 1e-14_dp, 0.4_dp, -0.1_dp)
        call power_law(model%atoms%line, ATOMIC_POWER, 1e-32_dp, 0.3_dp, -0.2_dp)
        call power_law(model%atoms%continuum, ATOMIC_POWER, 1e-34_dp, 0.5_dp, 0.1_dp)
        model%dirt%species = cooling_power_law(1e-33_dp, 0.5_dp)
        model%dirt%share = 0.01_dp*m%x(1, :)
        do nf = 5, 6
            if (nf == 6) then
                model%ds = 2*model%d
                ! Two surfaces in place of parts of the wall, one with a leak. Ions come in through
                ! some of their faces.
                model%drift = 1
                model%passing = merge(1, merge(2, 0, m%x(3, m%rim(1, :)) < -0.2_dp), &
                    m%x(3, m%rim(1, :)) > 0.2_dp)
                allocate (model%leak(m%n), source=0.0_dp)
                do i = 1, size(m%rim, 2)
                    if (model%passing(i) == 1) model%leak(m%rim(1, i)) = 0.01_dp
                end do
                model%leaks = [3e-3_dp, 2e-2_dp]
                call fa_onto(m, reshape([(0.0_dp, sign(1.0_dp, m%x(3, i)), i=1, m%n)], [2, m%n]), &
                    spread(0.01_dp, 1, m%n), model%beside, model%share)
                deallocate (y, v, rp, rm, jv, lost)
            end if
            allocate (y(nf, m%n), v(nf, m%n), rp(nf, m%n), rm(nf, m%n), jv(nf, m%n), &
                lost(3, m%nlegs))
            do i = 1, m%n
                y(:4, i) = [log(200.0_dp), log(150.0_dp), log(1e19_dp), 0.0_dp] + 0.1_dp* &
                    [sin(7.0_dp*i), cos(5.0_dp*i), sin(3.0_dp*i), 5*cos(11.0_dp*i)]
                v(:4, i) = [cos(3.0_dp*i), sin(11.0_dp*i), cos(13.0_dp*i), sin(17.0_dp*i)]
                y(5, i) = 5 + 0.1_dp*sin(2.0_dp*i)
                v(5, i) = cos(19.0_dp*i)
                y(nf, i) = log(1e17_dp) + 0.3_dp*sin(23.0_dp*i)
                v(nf, i) = cos(29.0_dp*i)
            end do
            call flow_residual(m, model, y, rp, ok, jac=jac)
            jv = transpose(reshape(csc_matvec(jac%a, reshape(transpose(v), [nf*m%n])), [m%n, nf]))
            call flow_residual(m, model, y + g*v, rp, ok)
            call flow_residual(m, model, y - g*v, rm, ok)
            do e = 1, nf
                print '(a, i3, es11.2)', 'Jacobian of equation', e, &
                    norm2((rp(e, :) - rm(e, :))/(2*g) - jv(e, :))/norm2(jv(e, :))
                call require(norm2((rp(e, :) - rm(e, :))/(2*g) - jv(e, :)) < 1e-6_dp* &
                    norm2(jv(e, :)), 'Jacobian with atoms')
            end do
            ! The energy of the flow holds up to its interpolation, which a uniform flow avoids.
            y(4, :) = 0.7_dp
            call flow_residual(m, model, y, rp, ok, wall=lost, side=side, losses=losses)
            call require(ok, 'residual')
            ! Ions and atoms leave through the wall only.
            given = sum(model%source)
            w = sum(rp([3, nf], :))/(100*qe) + given
            u = sum(lost(3, :))*(1 - model%atoms%recycling) + side(3) + losses(3) - &
                model%atoms%recycling*sum(side_ions(m, model, y))
            print '(a, 2es11.2)', 'balance of particles', w/u - 1, losses(3)/u
            call require(abs(w/u - 1) < 1e-10_dp .and. losses(3) > 0.01_dp*u, 'particles')
            ! Heat and motion lose what the wall, the light and the new ions take.
            w = sum(rp(:2, :)) + sum(model%heat)
            do i = 1, m%n
                u = speed*y(4, i)
                ! The residuals of particles and momentum change the kinetic energy.
                w = w + u*rp(4, i)/speed - model%mass(2)*u**2/2*(rp(3, i) + rp(nf, i))/(100*qe)
                if (nf == 6) w = w + y(5, i)*rp(5, i)
            end do
            u = sum(lost(:2, :)) + sum(side(:2)) + losses(1) + qe*ionisation_ev*losses(2) + &
                losses(4) + losses(5)
            print '(a, 5es11.2)', 'balance of energy   ', w/u - 1, losses([1, 4, 5])/u, &
                qe*ionisation_ev*losses(2)/u
            call require(abs(w/u - 1) < 1e-10_dp, 'energy')
        end do
        deallocate (model%passing, model%leak, model%beside, model%share)
        model%drift = 0
        call particles_for_fluid(m, model)
        model%atoms%carries = .false.
        call particles_for_fluid(m, model)
        call measured_density(m)
    end subroutine atoms

    ! With the sources of particles in place of those of the fluid each node gets what the
    ! particles give, less what recombination takes: ions, momentum and energy of the ions,
    ! and from the electrons 13.6 eV per ion and the light.
    subroutine particles_for_fluid(m, model)
        use fortsparse, only: csc_sum_t
        use fortsparse, only: csc_matvec
        use milca_atoms_kinetic_3d, only: atoms_correction
        use milca_atoms_3d, only: ionisation_ev
        use milca_edge_atomic_data, only: ATOMIC_RATE
        type(fa_mesh_t), intent(in) :: m
        type(flow_model_t), intent(inout) :: model
        type(flow_model_t) :: bare
        type(csc_sum_t) :: jac
        real(dp) :: mol(6, m%n), new, paid
        real(dp) :: y(6, m%n), r(6, m%n), v(6, m%n), rp(6, m%n), rm(6, m%n), jv(6, m%n), &
            r0(5, m%n), given(4, m%n), lost(3, m%nlegs), found(4), want(4), u, n, &
            te, ti, born, off(4), scale(4), match, ionised, spent, losses(5)
        integer :: i
        logical :: ok(2)
        do i = 1, m%n
            y(:, i) = [log(200.0_dp), log(150.0_dp), log(1e19_dp), 0.7_dp, 5.0_dp, log(1e17_dp)] &
                + 0.1_dp*[sin(7.0_dp*i), cos(5.0_dp*i), sin(3.0_dp*i), 5*cos(11.0_dp*i), &
                sin(2.0_dp*i), sin(23.0_dp*i)]
            given(:, i) = m%vol(i)*[1e17_dp*(2 + sin(4.0_dp*i)), 1e22_dp*(2 + cos(9.0_dp*i)), &
                3*sin(6.0_dp*i), 1e5_dp*cos(8.0_dp*i)]
        end do
        ! Ions made of molecules, in places more used than made, and the power for them.
        mol(:4, :) = given
        do i = 1, m%n
            mol(5:6, i) = m%vol(i)*[3e21_dp*(0.5_dp + cos(3.0_dp*i)), 1e4_dp*(2 + sin(5.0_dp*i))]
        end do
        ionised = sum(given(2, :))
        bare = model
        deallocate (bare%atoms)
        allocate (model%extra(4, m%n), model%more_atoms(m%n), model%broken(4, m%n))
        if (.not. allocated(model%atoms%molecule)) allocate (model%atoms%molecule(2))
        call power_law(model%atoms%molecule(1), ATOMIC_RATE, 2e-15_dp, 0.8_dp, 0.2_dp)
        call power_law(model%atoms%molecule(2), ATOMIC_RATE, 1e-15_dp, -0.3_dp, 0.0_dp)
        call power_law(model%atoms%molecule_exchange, ATOMIC_RATE, 3e-15_dp, 0.5_dp, 0.0_dp)
        call flow_residual(m, bare, y(:5, :), r0, ok(1), wall=lost)
        call atoms_correction(m, model%atoms, model%mass(2), speed, y, lost(3, :), mol, &
            model%more_atoms, model%extra, match, model%broken)
        model%held = y([3, 2, 6, 4], :)
        do i = 1, m%n
            n = exp(y(3, i)); te = exp(y(1, i))
            given(2, i) = match*given(1, i)*n*1e-15_dp*te**0.6_dp*(n/1e19_dp)**0.1_dp
        end do
        call require(abs(sum(given(2, :))/ionised - 1) < 1e-12_dp, 'number of new ions')
        call flow_residual(m, model, y, r, ok(2), losses=losses)
        call require(all(ok), 'residual with particles')
        off = 0; scale = 0; spent = -sum(given(4, :))
        do i = 1, m%n
            u = speed*y(4, i); n = exp(y(3, i)); te = exp(y(1, i)); ti = exp(y(2, i))
            born = m%vol(i)*n**2*1e-16_dp*te**(-0.7_dp)*(n/1e19_dp)**0.2_dp
            found = [(r(3, i) - r0(3, i))/(100*qe), (r(4, i) - r0(4, i))/speed, &
                r(2, i) - r0(2, i), r(1, i) - r0(1, i)]
            found(3) = found(3) + u*found(2) - model%mass(2)*u**2/2*found(1)
            new = mol(5, i); paid = mol(6, i) - qe*ionisation_ev*new
            want(:2) = [born - given(2, i) - new, born*model%mass(2)*u - given(3, i)]
            want(3) = born*(1.5_dp*qe*ti + model%mass(2)*u**2/2) - given(4, i)
            want(4) = -qe*ionisation_ev*want(1) + n*(match*given(1, i)*1e-32_dp*te**0.3_dp* &
                (n/1e19_dp)**(-0.2_dp) + m%vol(i)*n*1e-34_dp*sqrt(te)*(n/1e19_dp)**0.1_dp) + paid
            spent = spent + paid
            off = max(off, abs(found - want)); scale = max(scale, abs(want))
            ! The balance of the fluid atoms, zero in a solution, carries their flow.
            spent = spent + born*(1.5_dp*qe*ti + model%mass(2)*u**2/2)
            if (model%atoms%carries) spent = spent - model%mass(2)*u**2/2*r(6, i)/(100*qe)
        end do
        print '(a, 5es10.2)', 'sources of particles', off/scale, losses(4)/spent - 1
        call require(abs(losses(4)/spent - 1) < 1e-8_dp, 'energy left to the atoms')
        call require(all(off < 1e-8_dp*scale), 'sources of particles')
        do i = 1, m%n
            v(:, i) = [cos(3.0_dp*i), sin(11.0_dp*i), cos(13.0_dp*i), sin(17.0_dp*i), &
                cos(19.0_dp*i), cos(29.0_dp*i)]
        end do
        y = y + 0.1_dp*cshift(v, 1, 2)
        call flow_residual(m, model, y, r, ok(1), jac=jac)
        jv = transpose(reshape(csc_matvec(jac%a, reshape(transpose(v), [6*m%n])), [m%n, 6]))
        call flow_residual(m, model, y + 1e-6_dp*v, rp, ok(1))
        call flow_residual(m, model, y - 1e-6_dp*v, rm, ok(2))
        off = [(norm2((rp(i, :) - rm(i, :))/2e-6_dp - jv(i, :))/norm2(jv(i, :)), i=1, 4)]
        print '(a, 4es10.2)', 'Jacobian with particles', off
        call require(all(ok) .and. all(off < 1e-6_dp), 'Jacobian with particles')
        deallocate (model%extra, model%more_atoms, model%held, model%broken)
    end subroutine particles_for_fluid

    ! The density at a place of the surface rho = 1, here a circle around the axis of the nodes,
    ! follows from nodes beside it: exactly if ln n is linear in rho, and near the place only.
    subroutine measured_density(m)
        type(fa_mesh_t), intent(in) :: m
        real(dp) :: rho(m%n), w(m%n), centre(2), radius, place(2), far(2)
        integer :: i
        centre = [sum(m%vol*m%x(1, :)), sum(m%vol*m%x(3, :))]/sum(m%vol)
        rho = [(norm2(m%x([1, 3], i) - centre), i=1, m%n)]
        radius = 0.7_dp*maxval(rho); rho = rho/radius
        place = centre + [0.0_dp, radius]
        w = density_gauge(m, rho, place)
        far = [sum(w*(m%x(1, :) - place(1))), sum(w*(m%x(3, :) - place(2)))]
        print '(a, 4es10.2)', 'place of the density', sum(w*(43 - 5*(rho - 1))) - 43, far, radius
        call require(abs(sum(w*(43 - 5*(rho - 1))) - 43) < 1e-12_dp, 'density at rho = 1')
        call require(all(abs(far) < 0.05_dp*radius), 'place of the density')
    end subroutine measured_density

    ! Atoms between two plates of a uniform plasma at rest against the balance of diffusion
    ! and ionisation, N = F l/D cosh(x/l)/sinh(h/l) at the distance x from the middle.
    subroutine atom_line()
        use milca_atoms_3d, only: atoms_t, atoms_solve
        use milca_edge_atomic_data, only: ATOMIC_RATE
        type(fa_mesh_t) :: m
        type(atoms_t) :: gas
        real(dp), parameter :: r0 = 10, half = 7.5_dp*2*pi/36, &
            n = 1e18_dp, t = 10, flux = 1e21_dp, &
            mass = 3.3435837768e-27_dp
        real(dp), allocatable :: y(:, :), ions(:)
        real(dp) :: error(2), diffusivity, depth, exact, x
        integer :: c, i, l
        logical :: ok
        gas%limit = 1e9_dp; gas%side = 0; gas%recycling = 0.8_dp
        call power_law(gas%ionisation, ATOMIC_RATE, 5e-15_dp, 0.0_dp, 0.0_dp)
        call power_law(gas%exchange, ATOMIC_RATE, 1e-14_dp, 0.0_dp, 0.0_dp)
        diffusivity = qe*t/(mass*n*1.5e-14_dp)
        depth = sqrt(diffusivity/(n*5e-15_dp))
        do c = 1, 2
            call tube_mesh(m, r0, half, 12*3**c)
            if (c == 2) deallocate (y, ions)
            allocate (y(5, m%n), ions(m%nlegs), source=0.0_dp)
            y(1:2, :) = log(t); y(3, :) = log(n); y(5, :) = log(1e17_dp)
            do l = 1, m%nlegs
                if (m%tri(l) > 0) ions(l) = flux*m%area(l)
            end do
            call atoms_solve(m, gas, mass, 1e5_dp, y, ions, ok)
            call require(ok, 'density of the atoms')
            error(c) = 0
            do i = 1, m%n
                x = (m%x(2, i) - pi)*r0
                exact = 0.8_dp*flux*depth/diffusivity*cosh(x/depth)/sinh(r0*half/depth)
                error(c) = max(error(c), abs(exp(y(5, i))/exact - 1))
            end do
            print '(a, i5, es10.2)', 'atoms between plates', m%n/16, error(c)
        end do
        call require(error(2) < 0.015_dp .and. error(1) > 7*error(2), 'diffusion and ionisation')
    end subroutine atom_line

    ! Atoms from one wall of a box in a uniform plasma as fluid and as particles, whose walls
    ! return every atom. The mean depth compares both. With the temperature the ratio of
    ! ionisation to charge exchange grows and the depth in mean free paths falls.
    subroutine atoms_kinetic()
        use milca_atoms_3d, only: atoms_t, atoms_solve
        use milca_edge_atomic_data, only: ATOMIC_RATE
        use milca_edge_background_3d, only: BG_NF, BG_N, BG_T, edge_bg3d_t, bg3d_given
        use milca_edge_cells, only: edge_cells_t, cells_build, cell_volume
        use milca_edge_impurity_mc, only: RATES_CONSTANT
        use milca_edge_orbit, only: orbit_space_t
        use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_result_t, &
            mc_recycling_source_t, mc_run, MC_OK, MC_IONISED, CELL_NUMBER
        real(dp), parameter :: r0 = 5, half = 0.2_dp, width = 0.4_dp, n = 5e19_dp, &
            mass = 3.3435837768e-27_dp
        integer, parameter :: cells = 40, cases = 4
        ! T, ionisation, charge exchange. Hydrogen at 5e19 m^-3, rounded.
        real(dp), parameter :: rates(3, cases) = reshape([2.0_dp, 3.6e-17_dp, 0.95e-14_dp, &
            10.0_dp, 9.2e-15_dp, 1.76e-14_dp, 20.0_dp, 2.1e-14_dp, 2.3e-14_dp, &
            100.0_dp, 4.1e-14_dp, 4.2e-14_dp], [3, cases])
        type(circular_field_t), target :: field
        type(edge_mesh_t), target :: wall
        type(edge_bg3d_t), target :: bg
        type(fa_mesh_t) :: m
        type(fa_grid_t) :: grid
        type(atoms_t) :: gas
        type(orbit_space_t) :: space
        type(edge_cells_t) :: tally
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: atom
        type(mc_recycling_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp), allocatable :: y(:, :), give(:), ions(:)
        real(dp) :: values(BG_NF, 6, 4, 6), depth(2), ratio(cases), f(cells/2, 2)
        integer :: k, i, st
        logical :: ok
        field%r0 = r0; field%straight = .true.
        call mesh_add_revolution(wall, 1, reshape([r0 - width, -half, r0, -half, r0, half, &
            r0 - width, half, r0 - width, -half], [2, 5]), 0.0_dp, 2*pi, 720)
        call mesh_finalize(wall, 48)
        field%periods = 0
        grid%r = spread([(r0 - width + width*(i - 0.5_dp)/cells, i=1, cells)], 2, 1)
        grid%z = spread([(half*(2*(i - 0.5_dp)/cells - 1), i=1, cells)], 2, 1)
        grid%planes = 12; grid%order = 4
        call fa_build(m, field, wall, grid, st)
        call require(st == FA_OK, 'box')
        allocate (y(5, m%n), give(m%n), ions(m%nlegs), source=0.0_dp)
        give = merge(m%vol, 0.0_dp, m%x(1, :) > r0 - 0.7_dp*width/cells)
        give = give/sum(give)
        gas%pump = 0; gas%recycling = 0
        plasma%mass = [mass]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        allocate (atom%wall(1)); atom%recycling = 1; atom%release_energy = 3
        space%field => field; space%mesh => wall; plasma%bg => bg
        atom%mass = mass; atom%rates%kind = RATES_CONSTANT
        allocate (atom%rates%ionisation(0:1), atom%rates%recombination(0:1), source=0.0_dp)
        allocate (source%cdf(wall%ntri), source%side(wall%ntri), source%fast(wall%ntri), &
            source%e_fast(wall%ntri), source=0.0_dp)
        do k = 1, wall%ntri
            if (all(abs(hypot(wall%v(1, :, k), wall%v(2, :, k)) - r0) < 1e-9_dp)) &
                source%cdf(k) = 1
            source%side(k) = -sign(1.0_dp, wall%normal(1, k)*wall%v(1, 1, k) + &
                wall%normal(2, k)*wall%v(2, 1, k))
            if (k > 1) source%cdf(k) = source%cdf(k - 1) + source%cdf(k)
        end do
        source%cdf = source%cdf/source%cdf(wall%ntri)
        source%rate = 1
        call cells_build(tally, [r0 - width, r0], [-half, half], cells/2, 1, 1)
        control%markers = 10000; control%until_ionised = .true.; control%dt_factor = 0.1_dp
        control%step_length = 0.1_dp
        do k = 1, cases
            associate (t => rates(1, k), ionise => rates(2, k), exchange => rates(3, k))
                call power_law(gas%ionisation, ATOMIC_RATE, ionise, 0.0_dp, 0.0_dp)
                call power_law(gas%exchange, ATOMIC_RATE, exchange, 0.0_dp, 0.0_dp)
                y(1:2, :) = log(t); y(3, :) = log(n); y(4, :) = 0; y(5, :) = log(1e10_dp)
                gas%release = 3
                call atoms_solve(m, gas, mass, speed, y, ions, ok, give)
                call require(ok, 'fluid atoms')
                values = 0; values(BG_N, :, :, :) = n; values(BG_T, :, :, :) = t*qe
                call bg3d_given(bg, 2*pi, [(r0 - 1 + 0.3_dp*i, i=0, 5)], &
                    [(-0.5_dp + 0.2_dp*i, i=0, 5)], values, st)
                call require(st == 0, 'plasma')
                atom%rates%ionisation(0) = ionise
                atom%exchange = exchange; source%e_slow = 3
                call mc_run(space, plasma, atom, source, control, res, tally)
                call require(res%status == MC_OK, 'particles')
                f = 0
                do i = 1, m%n
                    st = min(int((r0 - m%x(1, i))/(2*width/cells)) + 1, cells/2)
                    f(st, 1) = f(st, 1) + exp(y(5, i))*m%vol(i)
                end do
                f(:, 2) = res%cell(CELL_NUMBER, cells/2:1:-1)
                ! mean depth of the atoms
                depth = [(sum(f(:, i)*[(st - 0.5_dp, st=1, cells/2)])/sum(f(:, i)), i=1, 2)]
                ratio(k) = depth(1)/depth(2)
                print '(f6.0, a, f6.2, a, 2f7.2, a, f6.3)', t, ' eV, mean free path', &
                    100*sqrt(qe*t/mass)/(n*(ionise + exchange)), ' cm, depth of fluid and '// &
                    'particles', 100*depth*2*width/cells, ' cm, ratio', ratio(k)
                call require(abs(res%ends(1, MC_IONISED) - 1) < 1e-3_dp, 'atoms return')
            end associate
        end do
        call require(abs(ratio(1) - 1) < 0.03_dp, 'atoms of many collisions')
        call require(maxval(abs(ratio(2:3) - 1)) < 0.12_dp, 'atoms above the threshold')
    end subroutine atoms_kinetic

    ! Rates of hydrogen, rounded fits to ADF11 of 1996 and 2012 between 1e19 and 1e21 m^-3:
    ! within 20 % for the light from 5 eV on, 30 % for the ionisation from 5 eV on.
    subroutine hydrogen(gas)
        use milca_atoms_3d, only: atoms_t
        use milca_edge_atomic_data, only: atomic_table, atomic_provenance_t, ATOMIC_RATE, &
            ATOMIC_POWER, ATOMIC_OK
        type(atoms_t), intent(inout) :: gas
        type(atomic_provenance_t) :: p
        real(dp) :: t(41), n(9), rate(41, 9), light(41, 9)
        integer :: i, k, st(2)
        t = [(0.5_dp*2000**((i - 1)/40.0_dp), i=1, 41)]
        n = [(10**(18 + (i - 1)/2.0_dp), i=1, 9)]
        do k = 1, 9
            rate(:, k) = 2.1e-14_dp*t**0.16_dp*exp(-13.6_dp/t)*(1 + sqrt(n(k)/1e21_dp))
            light(:, k) = 5.6e-32_dp*exp(-10.2_dp/t)/(1 + (n(k)/5e20_dp)**0.7_dp)
        end do
        call atomic_table(gas%ionisation, ATOMIC_RATE, t, n, rate, p, st(1))
        call atomic_table(gas%line, ATOMIC_POWER, t, n, light, p, st(2))
        call power_law(gas%recombination, ATOMIC_RATE, 6.4e-19_dp, -1.0_dp, 0.1_dp)
        call power_law(gas%exchange, ATOMIC_RATE, 7.2e-15_dp, 0.39_dp, 0.0_dp)
        call power_law(gas%continuum, ATOMIC_POWER, 1.2e-36_dp, -0.6_dp, 0.0_dp)
        call require(all(st == ATOMIC_OK), 'rates of hydrogen')
    end subroutine hydrogen

    ! One line with recycling and 2 % of a radiating impurity against the line model, whose
    ! layer in front of the target is a fit to other calculations with atoms: attached, in
    ! between, detached.
    subroutine detachment()
        use milca_divertor_detachment, only: detachment_t, detachment_result_t, &
            detachment_target, DETACHMENT_OK
        use milca_edge_cooling_rate, only: cooling_power_law
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(flow_state_t) :: state
        type(detachment_t) :: d
        type(detachment_result_t) :: exact
        integer, parameter :: cases = 3, planes = 108
        real(dp), parameter :: length = 10, half = 7.5_dp*2*pi/36, q = 5e7_dp, l0 = 1.2e-34_dp, &
            c = 0.02_dp, upstream(cases) = [3e19_dp, 5e19_dp, 8e19_dp]
        real(dp) :: tu, tt, found(3, cases), total, at_wall
        logical, allocatable :: closed(:)
        integer :: i, k, st, middle, plate
        call tube_mesh(m, length/(2*half), half, planes)
        ! Half of a line: with two plates one end detaches first and the solution loses its
        ! symmetry.
        closed = m%tri > 0 .and. m%x(2, m%from) < pi
        where (closed) m%area = 1e-9_dp*m%area
        plate = findloc(m%tri > 0 .and. .not. closed, .true., 1)
        plate = m%from(plate)
        allocate (model%gauge(m%n), source=0.0_dp)
        model%gauge(pack(m%from, closed)) = 1.0_dp/count(closed)
        middle = maxloc(model%gauge, 1)
        call heat_coulomb(model%heat_model_t, 13.0_dp)
        ! Strong exchange gives both species one temperature.
        model%limit = big; model%length = big; model%tau0 = model%tau0/300
        allocate (model%chi(2, m%n), source=1.0_dp)
        model%d = model%chi(1, :); model%eta = model%d; model%push = 0*model%d
        model%source = 1e20_dp*m%vol/sum(m%vol)
        model%heat = 0*model%chi
        do i = 1, m%n
            if (model%gauge(i) > 0) model%heat(:, i) = q/2*m%vol(i)*planes/(m%x(1, i)*2*pi)
        end do
        total = sum(model%heat)
        allocate (model%atoms, model%dirt)
        call hydrogen(model%atoms)
        model%atoms%recycling = 0.99_dp; model%atoms%side = 0
        model%dirt%species = cooling_power_law(l0, 1.0_dp); model%dirt%share = 0*model%d + c
        d%flux = q; d%length = length; d%length_divertor = length/4
        d%conductivity = sum(model%kap0); d%species = [cooling_power_law(l0, 1.0_dp)]
        d%share = [1.0_dp]; d%fixed = [0.0_dp]
        state%y = spread([log(40.0_dp), log(40.0_dp), log(3e19_dp), 0.0_dp, log(1e16_dp)], 2, m%n)
        do k = 1, cases
            model%aim = log(upstream(k)); d%density = upstream(k)
            call flow_solve(m, model, state, st, max_iterations=300)
            call require(st == HEAT_OK, 'line with atoms')
            call require(maxval(abs(state%defect/[total, sum(state%wall(3, :))])) < 1e-8_dp, &
                'balance of power and particles')
            call detachment_target(d, c, exact, st, coldest=0.3_dp)
            call require(st == DETACHMENT_OK, 'line model')
            tu = exp(state%y(1, middle)); tt = exp(state%y(1, plate))
            at_wall = sum(state%wall(1:2, :))/total
            found(:, k) = [tu/exact%upstream_temperature, tt/exact%target_temperature, &
                at_wall - exact%transmitted]
            print '(a, es8.1, 3(a, 2f7.2))', 'density', upstream(k), ', T upstream', tu, &
                exact%upstream_temperature, ', target', tt, exact%target_temperature, &
                ', power on it', at_wall, exact%transmitted
            print '(a, 5f7.3)', '   pressure of the plasma at the target over upstream, light '// &
                'of atoms, ionisation, impurity', &
                exp(state%y(3, plate))*(sum(exp(state%y(1:2, plate))) + model%mass(2)* &
                (speed*state%y(4, plate))**2/qe)/(2*upstream(k)*tu), &
                state%atoms(1)/total, qe*13.6_dp*state%atoms(2)/total, state%dirt/total
        end do
        ! The fit of the line model scatters by about these amounts. Its target is that of the
        ! sheath, here the cell in front of it.
        call require(maxval(abs(found(1, :) - 1)) < 0.03_dp, 'temperature upstream')
        call require(maxval(abs(found(2, :2) - 1)) < 0.2_dp, 'temperature of the target')
        call require(found(2, 3) < 2 .and. tt < 3, 'detached target')
        call require(maxval(abs(found(3, :))) < 0.08_dp, 'power on the target')
    end subroutine detachment

    ! Straight lines between two plates: the power enters half way, so the
    ! two-point model of docs/edge-background.md is the exact answer.
    subroutine two_point()
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        type(b1_t) :: b
        type(b1_tube_t) :: tube
        real(dp), parameter :: r0 = 100, q = 5e7_dp
        real(dp) :: half, tt, z(2), f(2), df(2, 3), error, share
        integer :: i, st, l
        logical :: ok
        half = 8.3_dp*2*pi/64
        call tube_mesh(m, r0, half, 64)
        call require(m%n == 17*16, 'planes between the plates')
        b = b1_t(n_sep=2e19_dp, q_sep=q, lambda_n=1.0_dp, lambda_q=1.0_dp, &
            m_i=3.3435837768e-27_dp, lnlambda=15.0_dp)
        call b1_setup(b, st)
        ! Both species share the conduction and the sheath of one fluid.
        call heat_coulomb(model, 15.0_dp)
        model%kap0 = model%kap0(1)/2; model%limit = big; model%length = big
        model%gamma = b%gamma/2; model%tau0 = 0
        call b1_tube(b, 0.0_dp, r0*half, tube, st)
        call require(st == B1_OK, 'two-point model')
        allocate (model%chi(2, m%n), source=0.0_dp)
        allocate (model%heat(2, m%n), source=0.0_dp)
        allocate (state%y(2, m%n), source=log(50.0_dp))
        ! The density follows from the pressure of the plasma at rest.
        tt = tube%t_t/qe
        model%ln_n = log(2e19_dp*tube%t_u/qe/(tt**3.5_dp + 3.5_dp*q*r0*(half &
            - abs(m%x(2, :) - pi))/(2*model%kap0(1)))**(2/7.0_dp))
        ! Two half tubes: q flows to either side from the middle plane.
        do i = 1, m%n
            if (abs(m%x(2, i) - pi) < 1e-9_dp) model%heat(:, i) = q*m%vol(i) &
                /(m%x(1, i)*2*pi/64)
        end do
        error = 0
        call heat_solve(m, model, state, st, verbose=.true.)
        call require(st == HEAT_OK, 'tube solution')
        do i = 1, m%n
            if (abs(m%x(2, i) - pi) > 1e-9_dp) cycle
            error = max(error, maxval(abs(exp(state%y(:, i))*qe/tube%t_u - 1)))
        end do
        share = 0
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            call wall_state(model, m, l, model%ln_n(m%from(l)), state%y(:, m%from(l)), z, f, df, &
                ok)
            share = share + sum(f)
            error = max(error, maxval(abs(exp(z)*qe/tube%t_t - 1)))
        end do
        print '(a, 2f8.2, es10.2)', 'two-point Tu, Tt, error', tube%t_u/qe, tube%t_t/qe, error
        call require(error < 1e-5_dp, 'temperatures of the two-point model')
        call require(abs(share/sum(model%heat) - 1) < 1e-9_dp, 'power')
    end subroutine two_point

    ! One line that radiates c L n^2 with L = l0 T and loses the power e s p per volume to its
    ! neighbours, against the integral over the temperature at constant pressure p.
    subroutine line()
        use milca_divertor_detachment, only: detachment_t, detachment_result_t, &
            detachment_target, DETACHMENT_OK, DETACHMENT_NO_LAYER
        use milca_edge_cooling_rate, only: cooling_power_law
        type(detachment_t) :: d
        type(detachment_result_t) :: exact
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        real(dp), parameter :: r0 = 100, q = 5e7_dp, l0 = 1.2e-34_dp, c = 0.03_dp
        real(dp) :: half, p, error(2), z(2), f(2), df(2, 3), arrived
        integer :: i, k, l, it, st
        logical :: ok
        ! The cells end at the plates on both meshes.
        half = 8.5_dp*2*pi/64
        call heat_coulomb(model, 15.0_dp)
        d%flux = q; d%density = 2e19_dp; d%length = r0*half; d%length_divertor = d%length/4
        d%loss = 400; d%conductivity = model%kap0(1); d%sheath = 7; d%layer = DETACHMENT_NO_LAYER
        d%mass = model%mass(2)
        d%species = [cooling_power_law(l0, 1.0_dp)]; d%share = [1.0_dp]; d%fixed = [0.0_dp]
        call detachment_target(d, c, exact, st, coldest=1.0_dp)
        call require(st == DETACHMENT_OK, 'line with radiation')
        p = d%density*exact%upstream_temperature
        model%kap0 = model%kap0(1)/2; model%limit = big; model%length = big; model%tau0 = 0
        model%gamma = d%sheath/2
        do k = 1, 2
            if (k == 2) deallocate (model%chi, model%heat, model%ln_n, state%y)
            call tube_mesh(m, r0, half, 64*3**(k - 1))
            allocate (model%chi(2, m%n), model%heat(2, m%n), source=0.0_dp)
            allocate (state%y(2, m%n), source=log(exact%upstream_temperature))
            model%ln_n = log(p) - state%y(1, :)
            ! Half of the losses belongs to each species. Density and radiation follow
            ! the temperature of the step before half way.
            do it = 1, 100
                model%ln_n = (model%ln_n + log(p) - state%y(1, :))/2
                do i = 1, m%n
                    model%heat(:, i) = -m%vol(i)*p/2*(c*l0*exp(model%ln_n(i)) + qe*d%loss)
                    if (abs(m%x(2, i) - pi) < 1e-9_dp) model%heat(:, i) = model%heat(:, i) + &
                        q*m%vol(i)/(m%x(1, i)*2*pi/(64*3**(k - 1)))
                end do
                call heat_solve(m, model, state, st)
                call require(st == HEAT_OK, 'line on the mesh')
                if (maxval(abs(log(p) - state%y(1, :) - model%ln_n)) < 1e-9_dp) exit
            end do
            error(k) = maxval(abs(exp(state%y(1, :))/exact%upstream_temperature - 1), &
                mask=abs(m%x(2, :) - pi) < 1e-9_dp)
            arrived = 0
            do l = 1, m%nlegs
                if (m%tri(l) == 0) cycle
                call wall_state(model, m, l, model%ln_n(m%from(l)), state%y(:, m%from(l)), z, &
                    f, df, ok)
                arrived = arrived + sum(f)
                error(k) = max(error(k), maxval(abs(exp(z)/exact%target_temperature - 1)))
            end do
            print '(a, 2i5, 5f8.3, es10.2)', 'steps, planes, Tu, Tt, shares, error', it, m%n/16, &
                exact%upstream_temperature, exact%target_temperature, exact%radiated, exact%lost, &
                exact%transmitted, error(k)
        end do
        call require(it < 100, 'density and radiation settled')
        ! In front of a cold plate n ~ x^(-2/7), whose sum over cells converges as h^(5/7), a
        ! factor of 2.2.
        call require(error(2) < 0.02_dp .and. error(1)/error(2) > 2, 'radiating line')
    end subroutine line

    ! Ions on a circular surface: B_phi = F/R, B_theta = r F/(R0 R q), so that q rises by
    ! 1/sqrt(1 - eps^2). Banana limit of the heat conduction, k and the trapped fraction.
    subroutine closure()
        use milca_core_closure, only: closed_surface_t, surface_follow, neoclassical_ions
        type(circular_field_t) :: field
        type(closed_surface_t) :: surface
        real(dp), parameter :: mass = 3.3435837768e-27_dp, eps0 = 8.8541878128e-12_dp
        real(dp), parameter :: eps = 0.01_dp, t = 1e4_dp, n = 1e16_dp
        real(dp) :: q, chi, k, exact(5), found(5), rate, ft
        logical :: ok
        field%q0 = 2; field%q2 = 0
        call surface_follow(field, [field%r0, 0.0_dp], [field%r0*(1 + eps), 0.0_dp], 0.01_dp, &
            surface, ok)
        call require(ok, 'closed surface')
        call neoclassical_ions(surface, mass, n, t, t, chi, k)
        q = field%q0/sqrt(1 - eps**2)
        rate = n*(30 - log(sqrt(n)/t**1.5_dp))*qe**4/(12*pi**1.5_dp*eps0**2*sqrt(mass)* &
            (qe*t)**1.5_dp)
        ! B = F/R sqrt(1 + (eps/q0)^2), whose integral over the line gives G + iota I.
        ft = 1.46_dp*sqrt(eps)
        exact = [q, field%r0*eps, field%f*(1 + (eps/field%q0)**2), ft, &
            q**2*2*mass*t/(qe*(field%f/field%r0)**2)*rate/eps**1.5_dp*(0.66_dp + 1.88_dp* &
            sqrt(eps) - 1.54_dp*eps)]
        found = [surface%q, surface%minor, surface%average%g, surface%average%trapped, chi]
        print '(a, 5f9.5, f8.4)', 'q, r, G, trapped fraction, conduction over exact and k', &
            found/exact, k
        call require(all(abs(found(:3)/exact(:3) - 1) < 1e-5_dp), 'surface')
        call require(abs(found(4)/exact(4) - 1) < 0.02_dp, 'trapped fraction')
        call require(abs(found(5)/exact(5) - 1) < 0.02_dp, 'heat conduction in the banana regime')
        ! 0.62/0.53 (1 - ft)/(1 - 0.31 ft - 0.25 ft^2) of Redl et al. without collisions
        call require(abs(k/(0.62_dp/0.53_dp*(1 - ft)/(1 - 0.31_dp*ft - 0.25_dp*ft**2)) - 1) < &
            0.02_dp, 'poloidal flow')
    end subroutine closure

    ! Trapped particles of a stellarator with a given conduction on nested surfaces, the
    ! coefficients of the core in turn with T, against the solver of the profiles.
    !> Impurity from a source at the axis of circular surfaces, which are treated as open lines:
    !> the fall of its density over the radius, dn/d ln r = -S/(4 pi^2 R_0 D), shows what the
    !> conduction along the field adds to D. Positive weights of 2 x 2 nodes added 290 D and 71 D.
    subroutine impurity_radius()
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        type(impurity_t) :: imp
        real(dp), allocatable :: y(:, :), n(:, :), lost(:, :), r(:)
        real(dp) :: slope(2), exact, x, z
        logical, allocatable :: ring(:)
        logical :: ok
        integer :: c
        do c = 1, 2
            call limiter(m, model, state, field, wall, c, open=.true.)
            r = hypot(m%x(1, :) - field%r0, m%x(3, :))
            allocate (y(4, m%n), n(1, m%n), lost(1, m%nlegs))
            y = spread([log(1000.0_dp), log(1000.0_dp), log(1e19_dp), 0.0_dp], 2, m%n)
            imp%length = spread(10.0_dp, 1, m%n); imp%d = spread(1.0_dp, 1, m%n)
            imp%source = m%vol*exp(-(r/0.05_dp)**2)
            imp%source = imp%source/sum(imp%source)
            allocate (imp%ionisation(0, m%n), imp%recombination(0, m%n))
            call charge_states_solve(m, imp, y, n, lost, ok)
            call require(ok, 'impurity in a torus')
            ring = r > 0.15_dp .and. r < 0.35_dp
            x = sum(log(r), mask=ring)/count(ring); z = sum(n(1, :), mask=ring)/count(ring)
            slope(c) = sum((log(r) - x)*(n(1, :) - z), mask=ring)/ &
                sum((log(r) - x)**2, mask=ring)
            deallocate (y, n, lost, imp%ionisation, imp%recombination)
        end do
        exact = -1/(4*pi**2*field%r0)
        print '(a, 2f8.4)', 'diffusivity over the given one', exact/slope
        call require(abs(exact/slope(2) - 1) < 0.02_dp, 'no diffusion across the field from d_k')
    end subroutine impurity_radius

    subroutine ripple()
        use milca_core_closure, only: ripple_t, ripple_conduction
        use milca_profile_geometry, only: profile_geometry_t, geometry_ellipse
        use milca_profile_transport, only: profile_model_t, profile_input_t, profile_state_t, &
            profile_solve
        type(circular_field_t) :: field
        type(edge_mesh_t) :: wall
        type(fa_mesh_t) :: m
        type(fa_label_t) :: label
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        type(ripple_t) :: r
        type(profile_geometry_t) :: g
        type(profile_model_t) :: closed
        type(profile_input_t) :: input
        type(profile_state_t) :: exact
        integer, parameter :: n = 200
        real(dp), parameter :: a = 0.36_dp, dens = 3e19_dp
        real(dp) :: q(2), chi(2), old, change, d, t(2), drop(2)
        integer :: i, j, it, st
        logical :: ok
        call limiter(m, model, state, field, wall, 2)
        call label_build(label, m, field, wall, 1.0_dp, 1e7_dp, 3e4_dp, 0.05_dp, 200.0_dp, ok)
        call require(ok, 'radius')
        r = ripple_t(3e-2_dp, 0.7_dp, 2.0_dp, field%r0, a, field%f/field%r0)
        q = [2e5_dp, 4e5_dp]
        closed%stiffness_i = 0; closed%stiffness_e = 0; closed%residual_i = 0
        closed%residual_e = 0; closed%axisymmetric = 0; closed%exchange = 0
        closed%bremsstrahlung = 0; closed%ripple = r%ripple; closed%harmonic = r%harmonic
        closed%electric = r%electric; closed%chi_e = 1; closed%chi_i = 1
        closed%mass = model%mass(2)/1.66053907e-27_dp
        call geometry_ellipse(field%r0, a, 1.0_dp, r%field, [0.5_dp], n, 1.0_dp, g)
        allocate (input%heat_e(0:n), source=q(1)); allocate (input%heat_i(0:n), source=q(2))
        allocate (input%loss(0:n), input%particles(0:n), source=0.0_dp)
        allocate (input%density(0:n), source=dens)
        input%edge_te = 500; input%edge_ti = 400
        call profile_solve(g, closed, input, 3e3_dp, exact)
        call require(exact%status == 0, 'profiles')
        ! The same temperatures in a ring at the edge, which passes all heat to the wall, and a
        ! smooth continuation outside, since the legs interpolate across several cells.
        model%ln_n = log(dens); model%decay = 0; model%tau0 = 0
        allocate (model%free(m%n), source=1.0_dp)
        allocate (model%fixed(m%n), model%value(2, m%n))
        do i = 1, m%n
            d = hypot(m%x(1, i) - field%r0, m%x(3, i))
            model%fixed(i) = d > 0.32_dp
            j = min(int(d/a*n), n - 1)
            t = d/a*n - j
            model%value(:, i) = (1 - t)*exact%u(:2, j) + t*exact%u(:2, j + 1)
            model%heat(:, i) = q*m%vol(i)
        end do
        state%y = 0*model%value + log(1000.0_dp)
        do it = 1, 80
            change = 0
            do i = 1, m%n
                if (model%fixed(i)) cycle
                d = max(hypot(m%x(1, i) - field%r0, m%x(3, i)), 1e-3_dp)
                t = exp(state%y(:, i))
                call ripple_conduction(r, d, model%mass(2), dens, t(1), t(2), chi)
                do j = 1, 2
                    old = model%chi(j, i)
                    model%chi(j, i) = old + (1 + chi(j) - old)/4
                    change = max(change, abs(model%chi(j, i)/old - 1))
                end do
            end do
            call heat_solve(m, model, state, st)
            call require(st == HEAT_OK, 'solution')
            if (change < 1e-4_dp) exit
        end do
        call require(it < 80, 'coefficients settled')
        drop = 0; t = 0
        do i = 1, m%n
            if (hypot(m%x(1, i) - field%r0, m%x(3, i)) > 0.3_dp) cycle
            drop = drop + m%vol(i)*(exp(state%y(:, i) - model%value(:, i)) - 1)
            t = t + m%vol(i)
        end do
        drop = drop/t
        call ripple_conduction(r, a/2, model%mass(2), dens, exp(exact%u(1, n/2)), &
            exp(exact%u(2, n/2)), chi)
        print '(a, 2f8.1, 2f8.3, 2es11.3, i4)', 'Te, Ti on the axis, chi, mean deviation', &
            exp(exact%u(:2, 0)), chi, drop, it
        call require(minval(chi) > 0.5_dp, 'trapped particles matter')
        call require(maxval(abs(drop)) < 0.01_dp, 'temperatures of the profile solver')
    end subroutine ripple

    subroutine mesh_add_plate(wall, r0, phi)
        use milca_edge_targets, only: mesh_add_triangles
        type(edge_mesh_t), intent(inout) :: wall
        real(dp), intent(in) :: r0, phi
        real(dp) :: p(3, 4), t(3, 3, 2)
        integer :: i
        p(1, :) = r0 + 0.05_dp*[-1, 1, 1, -1]; p(3, :) = 0.05_dp*[-1, -1, 1, 1]
        do i = 1, 4
            p(:2, i) = p(1, i)*[cos(phi), sin(phi)]
        end do
        t(:, :, 1) = p(:, [1, 2, 3]); t(:, :, 2) = p(:, [1, 3, 4])
        call mesh_add_triangles(wall, 1, t, [0, 0])
    end subroutine mesh_add_plate

    ! Manufactured T with a gradient along and across the field.
    subroutine order()
        real(dp) :: e(3), p
        integer :: k
        do k = 1, 3
            e(k) = manufactured(6*2**k, 4*2**k, 1e2_dp, 4)
        end do
        p = log(e(2)/e(3))/log(2.0_dp)
        print '(a, 3es11.3, f7.3)', 'errors, order', e, p
        call require(p > 1.8_dp .and. e(3) < 3e-3_dp, 'second order')
    end subroutine order

    ! The same solution without its dependence on phi on cells along the surfaces, which are straight
    ! or twisted. Where the temperature is constant on the surfaces, no heat flows along the field, so
    ! that an anisotropy of 1e8 may change nothing.
    subroutine aligned()
        real(dp) :: e(3), ratio, tilt
        integer :: k, c
        do c = 1, 3
            ratio = merge(1e8_dp, 1e2_dp, c == 3); tilt = merge(0.0_dp, 0.3_dp, c == 3)
            do k = 1, 3
                e(k) = on_surfaces(5*2**k, 16*2**k, ratio, merge(0.0_dp, 1.0_dp, c == 1), tilt)
            end do
            print '(a, 3es11.3, f7.3)', 'aligned cells: errors, order', e, log(e(2)/e(3))/log(2.0_dp)
            call require(log(e(2)/e(3))/log(2.0_dp) > 1.8_dp .and. e(3) < 2e-3_dp, &
                'second order on aligned cells')
        end do
    end subroutine aligned

    real(dp) function on_surfaces(layers, around, ratio, twist, tilt) result(e)
        integer, intent(in) :: layers, around
        real(dp), intent(in) :: ratio, twist, tilt
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        type(circular_field_t) :: field
        real(dp) :: s, fp(3), fm(3), g(3), h, t(2)
        integer :: i, j, st, c
        call circle_cells(m, field, [0.3_dp, 0.8_dp], layers, around, twist)
        call linear_model(model, m, ratio, 1.0_dp)
        model%tau0 = 0
        do i = 1, m%n
            s = 0
            do c = 1, 3, 2
                do j = 1, 2
                    h = 1e-3_dp*j
                    g = m%x(:, i); g(c) = g(c) + h
                    fp = heat_flux(field, g, ratio, tilt)
                    g(c) = m%x(c, i) - h
                    fm = heat_flux(field, g, ratio, tilt)
                    s = s - merge(4.0_dp/3, -1.0_dp/3, j == 1)*(fp(c) - fm(c))/(2*h*m%x(1, i))
                end do
            end do
            t = [1.0_dp, 0.5_dp]
            model%heat(:, i) = -s*m%vol(i)*qe*t
            model%value(:, i) = log(exact(m%x(:, i), tilt)*t)
            model%fixed(i) = i <= around .or. i > (layers - 1)*around
        end do
        state%y = model%value
        call heat_solve(m, model, state, st)
        call require(st == HEAT_OK, 'solution on aligned cells')
        e = maxval(abs(exp(state%y - model%value) - 1))
    end function on_surfaces

    real(dp) function manufactured(cells, planes, ratio, o) result(e)
        integer, intent(in) :: cells, planes, o
        real(dp), intent(in) :: ratio
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        type(circular_field_t) :: field
        real(dp) :: x(3), s, fp(3), fm(3), g(3), h
        integer :: i, st, c
        field%eps = 1e-3_dp
        call circular_mesh(m, field, 1.0_dp, cells, planes, o)
        call linear_model(model, m, ratio, 1.0_dp)
        model%tau0 = 0
        do i = 1, m%n
            x = m%x(:, i)
            s = 0
            do c = 1, 3
                do st = 1, 2
                    h = 1e-3_dp*st
                    g = x; g(c) = x(c) + h
                    fp = heat_flux(field, g, ratio)
                    g(c) = x(c) - h
                    fm = heat_flux(field, g, ratio)
                    s = s - merge(4.0_dp/3, -1.0_dp/3, st == 1)*(fp(c) - fm(c))/(2*h*x(1))
                end do
            end do
            model%heat(:, i) = -s*m%vol(i)*qe*[1.0_dp, 0.5_dp]
            model%value(:, i) = log(exact(x)*[1.0_dp, 0.5_dp])
            model%fixed(i) = hypot(x(1) - field%r0, x(3)) > 0.85_dp
        end do
        state%y = model%value
        call heat_solve(m, model, state, st)
        call require(st == HEAT_OK, 'manufactured solution')
        e = maxval(abs(exp(state%y(1, :) - model%value(1, :)) - 1))
        print '(a, 2i5, 2es11.3)', 'cells, planes, error', cells, planes, e, &
            maxval(abs(exp(state%y(2, :) - model%value(2, :)) - 1))
    end function manufactured

    ! Cells between circles of the minor radii span, whose other sides turn by twist per minor radius.
    ! With stretch their length changes around the circle.
    subroutine circle_cells(m, field, span, layers, around, twist, stretch)
        type(fa_mesh_t), intent(out) :: m
        type(circular_field_t), intent(in) :: field
        real(dp), intent(in) :: span(2), twist
        real(dp), intent(in), optional :: stretch
        integer, intent(in) :: layers, around
        type(aligned_cells_t) :: cells
        real(dp) :: rho, theta
        integer :: i, j, c, st
        allocate (cells%corner(2, (layers + 1)*around), cells%cell(4, layers*around))
        do i = 0, layers
            rho = span(1) + (span(2) - span(1))*i/layers
            do j = 1, around
                theta = 2*pi*j/around + twist*(rho - span(1))
                if (present(stretch)) theta = theta + stretch*sin(2*pi*j/around)
                cells%corner(:, i*around + j) = [field%r0 + rho*cos(theta), rho*sin(theta)]
                if (i == layers) cycle
                c = modulo(j, around) + 1
                cells%cell(:, i*around + j) = [i*around + c, i*around + j, (i + 1)*around + j, &
                    (i + 1)*around + c]
            end do
        end do
        call aligned_build(m, field, cells, st)
        call require(st == FA_OK, 'aligned mesh')
    end subroutine circle_cells

    ! The drifts against their exact divergences on cells along the surfaces, straight and twisted,
    ! and the power that they exchange.
    subroutine aligned_drift()
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        real(dp), allocatable :: y(:, :), r1(:, :), r0(:, :)
        real(dp) :: error(3, 2), top(3), exact(3), balance, unit(3), rho, limit
        integer :: c, i, k
        logical :: ok
        field%r0 = 1.65_dp; field%f = -4; field%q2 = 0
        do k = 0, 2
            ! In the last case B_p reaches 0.3 B_phi, and its change over the cells drives a quarter
            ! of the magnetic drifts.
            field%q0 = merge(1.0_dp, 6.0_dp, k == 2)
            do c = 1, 2
                call circle_cells(m, field, [0.1_dp, 0.4_dp], 12*c, 48*c, merge(2.0_dp, 0.0_dp, k == 1))
                call uniform_model(m, model)
                allocate (y(5, m%n), r1(5, m%n), r0(5, m%n))
                do i = 1, m%n
                    y(:, i) = moving(m%x(1, i), m%x(3, i))
                end do
                call flow_residual(m, model, y, r0, ok)
                model%drift = 1
                call flow_residual(m, model, y, r1, ok)
                call require(ok, 'plasma with drifts on aligned cells')
                r1 = r1 - r0
                balance = (sum(r1(1:2, :)) + sum(y(5, :)*r1(5, :)) + sum(y(4, :)*r1(4, :)) - &
                    model%mass(2)*speed**2/(200*qe)*sum(y(4, :)**2*r1(3, :)))/ &
                    sum(abs(y(5, :)*r1(5, :)))
                error(:, c) = 0; top = 0; unit = [100*qe, model%mass(2)*speed**2, qe]
                do i = 1, m%n
                    rho = hypot(m%x(1, i) - 1.65_dp, m%x(3, i))
                    if (rho < 0.16_dp .or. rho > 0.34_dp) cycle
                    exact = divergences(m%x(1, i), m%x(3, i), model%mass(2)*speed**2/(2*qe), &
                        field, 1.0_dp)/field%f
                    error(:, c) = max(error(:, c), abs(r1([3, 4, 2], i)/unit/m%vol(i) - exact))
                    top = max(top, abs(exact))
                end do
                error(:, c) = error(:, c)/top
                print '(a, 2i5, 4es11.2)', 'aligned cells, error of particles, momentum, heat, balance', &
                    k, 12*c, error(:, c), balance
                ! Rounding of the flows along the field, which the difference takes out.
                limit = 1e-13_dp*sum(abs(y(5, :)*r0(5, :)))/sum(abs(y(5, :)*r1(5, :)))
                call require(abs(balance) < max(limit, 1e-12_dp), 'power of the drifts on aligned cells')
                deallocate (y, r1, r0)
            end do
            call require(all(error(:, 2) < 0.03_dp .and. error(:, 1)/error(:, 2) > 3), &
                'drifts on aligned cells')
        end do
        ! A potential that is constant on every surface moves no plasma across them, also where cells
        ! of different length are 30 times longer than thick and a surface bends by more than one of
        ! them over a cell, as at the top of a tokamak.
        call circle_cells(m, field, [0.24_dp, 0.26_dp], 12, 24, 0.0_dp, 0.5_dp)
        top = 0
        do i = 1, size(m%face, 2)
            rho = dot_product(m%turn(:, i), real((m%face(:, i) - 1)/24, dp)**2)
            k = merge(1, 2, (m%face(1, i) - 1)/24 == (m%face(2, i) - 1)/24)
            top(k) = max(top(k), abs(rho))
        end do
        print '(a, 2es11.2)', 'E x B along and across the surfaces of the potential', top(:2)
        call require(top(1) > 0 .and. top(2) < 1e-12_dp*top(1), 'no flow across the surfaces')
    end subroutine aligned_drift

    ! A ring of cells from a file: every point in one cell, the volumes those of polygons turned
    ! around the axis, 2 pi R0 N/2 sin(2 pi/N) (b^2 - a^2), random points uniform in the volume,
    ! and a flow along B that leaves against the density, whatever the sign of B_phi.
    subroutine cells_of_file()
        use fortnum_rng, only: rng_t, rng_uniform
        integer, parameter :: layers = 4, around = 24, many = 40000
        real(dp), parameter :: r0 = 1.65_dp, a = 0.2_dp, b = 0.5_dp, turn = 0.3_dp, h = 1e-4_dp
        type(edge_cells_t) :: c
        type(edge_bg3d_t) :: bg
        type(circular_field_t) :: field
        type(fa_mesh_t) :: m
        type(flow_model_t) :: model
        type(rng_t) :: g
        real(dp), allocatable :: corner(:, :), state(:, :), y(:, :), r(:, :, :)
        integer, allocatable :: quad(:, :), edge(:, :)
        real(dp) :: x(3), u(2), f(BG_NF), rest(BG_NF, 2), mean(3), rho, off, exact, b3(3), up
        integer :: i, j, k, n, unit, place, sign1
        logical :: ok
        open (newunit=unit, file='cells_ring.txt', status='replace', action='write')
        write (unit, '(a/a)') '# ring', '# of cells'
        write (unit, *) (layers + 1)*around, layers*around
        do i = 0, layers
            do j = 0, around - 1
                write (unit, *) r0 + (a + (b - a)*i/layers)*cos(2*pi*j/around + turn), &
                    (a + (b - a)*i/layers)*sin(2*pi*j/around + turn)
            end do
        end do
        do i = 0, layers - 1
            do j = 0, around - 1
                k = modulo(j + 1, around) - j
                n = i*around + j + 1
                write (unit, *) n + k, n, n + around, n + around + k
            end do
        end do
        close (unit)
        call cells_read('cells_ring.txt', corner, quad, ok)
        call require(ok, 'file of cells')
        open (newunit=unit, file='cells_ring.txt', status='old')
        close (unit, status='delete')
        edge = reshape([(j, modulo(j, around) + 1, j=1, around)], [2, around])
        call cells_quads(c, corner, quad, edge)
        off = sum([(cell_volume(c, n), n=1, c%n)])/(pi*r0*around*sin(2*pi/around)*(b**2 - a**2)) - 1
        call require(abs(off) < 1e-13_dp, 'volume of the ring')

        ! The layer and the sector of a point between rings of straight sides.
        do i = 1, many
            call rng_uniform(g, u(1)); call rng_uniform(g, u(2))
            u = 1.2_dp*b*(2*u - 1)
            rho = modulo(atan2(u(2), u(1)) - turn, 2*pi)*around/(2*pi)
            j = int(rho)
            ! Distance from the centre across the side, as the minor radius of its corners.
            rho = hypot(u(1), u(2))*cos((rho - j - 0.5_dp)*2*pi/around)/cos(pi/around)
            k = floor((rho - a)/(b - a)*layers)
            place = merge(k*around + j + 1, 0, k >= 0 .and. k < layers)
            call rng_uniform(g, up)
            x = [(r0 + u(1))*cos(6*up), (r0 + u(1))*sin(6*up), u(2)]
            call require(cell_of(c, x) == place, 'cell of a point')
            call require(cell_in_hole(c, x) .eqv. rho < a, 'hole')
            call require(cell_empty(c, x) .eqv. rho > b, 'outside')
        end do
        ! Points on the sides belong to one of both cells.
        do n = 1, c%n
            do j = 1, 4
                u = (corner(:, quad(j, n)) + corner(:, quad(modulo(j, 4) + 1, n)))/2
                if (norm2(u - [r0, 0.0_dp]) > 0.98_dp*b .or. norm2(u - [r0, 0.0_dp]) < 1.02_dp*a) cycle
                call require(cell_of(c, [u(1), 0.0_dp, u(2)]) > 0, 'point on a side')
            end do
        end do
        ! Mean place of random points, known to the width over the root of their number.
        do n = 1, c%n, 7
            mean = 0
            do i = 1, many
                call cells_draw(c, n, g, x)
                if (i < 200) call require(cell_of(c, x) == n, 'random point in its cell')
                mean = mean + [hypot(x(1), x(2)), 0.0_dp, x(3)]/many
            end do
            call require(norm2(mean - cell_centre(c, n)) < 5*0.05_dp/sqrt(real(many, dp)), &
                'random points in a cell')
        end do

        ! The particles see the state of their cell, without a transition.
        state = spread([(real(i, dp), i=1, BG_NF)], 2, c%n)*spread([(real(n, dp), n=1, c%n)], 1, BG_NF)
        rest = reshape([(-1.0_dp, i=1, BG_NF), (-2.0_dp, i=1, BG_NF)], [BG_NF, 2])
        call bg3d_cells(bg, c, state, rest, i)
        call require(i == 0, 'background of cells')
        do j = 0, 2*layers + 1
            ! Next to both sides of every surface.
            rho = (a + (b - a)*(j/2)/layers)*cos(pi/around) + merge(-1e-9_dp, 1e-9_dp, modulo(j, 2) == 0)
            x = [r0 + rho*cos(turn + pi/around), 0.0_dp, rho*sin(turn + pi/around)]
            call bg3d_eval(bg, x, f)
            k = (j + 1)/2
            if (k == 0) call require(all(abs(f - rest(:, 1)) <= 0), 'state in the hole')
            if (k > layers) call require(all(abs(f - rest(:, 2)) <= 0), 'state outside')
            if (k > 0 .and. k <= layers) &
                call require(all(abs(f - state(:, (k - 1)*around + 1)) <= 0), 'state of a cell')
        end do

        ! div(n u b) = n u (b . grad ln n - b . grad |B|/|B|) for a constant u along B.
        do sign1 = -1, 1, 2
            field%r0 = r0; field%f = 4*sign1; field%q0 = 3; field%q2 = 0
            call circle_cells(m, field, [0.1_dp, 0.4_dp], 12, 96, 0.0_dp)
            call uniform_model(m, model)
            allocate (y(5, m%n), r(5, m%n, 2))
            do k = 1, 2
                do i = 1, m%n
                    y(:, i) = [log(50.0_dp), log(50.0_dp), log(1e19_dp) + 2*m%x(3, i), 0.1_dp*(3 - 2*k), &
                        0.0_dp]
                end do
                call flow_residual(m, model, y, r(:, :, k), ok)
                call require(ok, 'flow on a ring')
            end do
            off = 0; rho = 0
            do i = 2*96 + 1, m%n - 2*96
                b3 = m%b(:, i)/norm2(m%b(:, i))
                x = [m%x(1, i), 0.0_dp, m%x(3, i)]
                call field%eval(x + h*[b3(1), 0.0_dp, b3(3)], mean, j)
                up = norm2(mean)
                call field%eval(x - h*[b3(1), 0.0_dp, b3(3)], mean, j)
                exact = 0.1_dp*speed*exp(y(3, i))*(2*b3(3) - log(up/norm2(mean))/(2*h))
                off = max(off, abs((r(3, i, 1) - r(3, i, 2))/(2*100*qe*m%vol(i)) - exact))
                rho = max(rho, abs(exact))
            end do
            print '(a, i3, es11.2)', 'flow along B out of the cells, sign of B_phi, error', sign1, off/rho
            call require(off < 0.02_dp*rho, 'flow along B')
            deallocate (y, r)
        end do
    end subroutine cells_of_file

    ! Cells around a single null. Which end at a plate, which lie at the inner, the outer and the
    ! private surface, how far these are, where the legs meet the wall and what it receives.
    subroutine cells_of_single_null()
        integer, parameter :: layers(3) = [8, 6, 4]
        real(dp), parameter :: eps = 0.32_dp, kappa = 1.7_dp, delta = 0.33_dp, floor_z = -1.1_dp, &
            slope(2) = [0.7_dp, -0.4_dp]
        type(edge_solovev_t) :: sv
        type(aligned_cells_t) :: cells
        type(edge_cells_t) :: tiles
        type(fa_mesh_t) :: m, m2
        type(edge_mesh_t) :: wall, far
        integer, allocatable :: kind(:), layer(:), surface(:), edge(:, :), beside(:, :)
        logical, allocatable :: core(:)
        real(dp), allocatable :: area(:), normal(:, :), depth(:), share(:, :), load(:, :), power(:, :), &
            flux(:)
        real(dp) :: xl(2), off, line(1), place(2), into(3)
        integer :: st, a, l, t, i
        xl = [1 - 1.1_dp*delta*eps, -1.1_dp*kappa*eps]
        sv%r0 = 1.65_dp; sv%b0 = -2.5_dp; sv%psi0 = 5
        call solovev_fit(sv, SOLOVEV_SN, eps, kappa, delta, xl, [xl(1), -xl(2)], 0.0_dp, st)
        call require(st == SOLOVEV_OK, 'equilibrium')
        call single_null_cells(sv, floor_z, 48, 6, layers, [0.15_dp, 0.04_dp, 0.01_dp], cells, &
            kind, layer)
        call aligned_build(m, sv, cells, st)
        call require(st == FA_OK, 'mesh around a single null')
        call require(all(aligned_open(m) .eqv. kind /= CLOSED_CELL), 'cells of open tubes')
        call aligned_rims(m, cells, surface, core, edge, area, normal, depth, beside, share)
        call require(all(core .eqv. (kind == CLOSED_CELL .and. layer == layers(1))), 'inner cells')
        call require(size(edge, 2) == count(core), 'sides of the hole')
        call require(all((area > 0) .eqv. (kind == OUTER_CELL .and. layer == layers(2))), 'outer cells')
        do l = 1, size(surface)
            a = m%rim(1, l)
            t = 0
            if (kind(a) == OUTER_CELL .and. layer(a) == layers(2)) t = 1
            if (kind(a) == PRIVATE_CELL .and. layer(a) == layers(3)) t = 2
            call require(surface(l) == t .or. (surface(l) == 0 .and. m%near(a)), 'surface of a side')
        end do
        call require(count(surface == 1) == count(area > 0) .and. count(surface == 2) == &
            count(kind == PRIVATE_CELL .and. layer == layers(3)), 'sides at the surfaces')

        ! The flux at a side from that in the cells, both as means of their corners. Below the X-point
        ! the distance from it is the root of the flux, and the four layers have the widths 0.5, 0.207,
        ! 0.159 and 0.134. The two behind the last one give 2*0.134/(0.207 + 0.159) of its gradient.
        allocate (flux(m%n))
        do a = 1, m%n
            flux(a) = sum([(solovev_psin(sv, cells%corner(:, cells%cell(i, a))), i=1, 4)])/4
        end do
        off = 0
        do l = 1, size(surface)
            a = m%rim(1, l)
            if (surface(l) == 0) cycle
            call require(depth(a) > 0, 'distance of the surface')
            line(1) = 1 + merge(0.04_dp, -0.01_dp, surface(l) == 1)
            off = max(off, abs(dot_product(share(:, l), flux(beside(:, l))) - line(1))/ &
                abs(flux(a) - line(1)))
        end do
        print '(a, es11.2)', 'error of the flux at the surfaces over its change from the cell', off
        call require(off < 1 - 2*0.134_dp/(0.207_dp + 0.159_dp) + 0.03_dp, 'flux at the surfaces')

        ! The floor of triangles 5 mm wide takes what the legs carry, where their tubes end.
        call mesh_add_revolution(wall, 1, reshape([1.0_dp, floor_z, (1.3_dp + 0.005_dp*i, floor_z, &
            i=0, 60), 2.35_dp, floor_z, 2.35_dp, 1.1_dp, 1.0_dp, 1.1_dp, 1.0_dp, floor_z], [2, 66]), &
            0.0_dp, 2*pi, 360)
        call mesh_finalize(wall, 64)
        call aligned_onto(m, sv, wall, st)
        call require(st == FA_OK, 'plates on the wall')
        ! A particle that starts within a few percent of the cell beyond its plate is in it.
        call cells_quads(tiles, aligned_corners(cells), cells%cell, edge)
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            xl = m%xend([1, 3], l) + 0.05_dp*2*(m%xend([1, 3], l) - m%x([1, 3], m%from(l)))
            call require(cell_of(tiles, [xl(1), 0.0_dp, xl(2)]) == m%from(l), 'cell beyond a plate')
        end do
        ! Cells may reach through the wall, here by a fifth of their length, but not end that far from
        ! it or have their centres behind it.
        do i = 1, 3
            line(1) = floor_z + 1e-3_dp*merge(4, merge(-4, 12, i == 2), i == 1)
            far = edge_mesh_t()
            call mesh_add_revolution(far, 1, reshape([1.0_dp, line(1), 2.35_dp, line(1), &
                2.35_dp, 1.1_dp, 1.0_dp, 1.1_dp, 1.0_dp, line(1)], [2, 5]), 0.0_dp, 2*pi, 360)
            call mesh_finalize(far, 64)
            m2 = m
            call aligned_onto(m2, sv, far, st)
            call require((st == FA_OK) .eqv. i == 1, 'plates at a moved wall')
        end do
        m%grid%planes = 16; m%grid%substeps = 4
        allocate (power(1, m%nlegs), load(1, wall%ntri))
        power(1, :) = merge(real([(l, l=1, m%nlegs)], dp), 0.0_dp, m%tri > 0)
        call wall_load(m, power, sv, wall, 5, load)
        call require(abs(sum(load)/sum(power) - 1) < 1e-12_dp, 'load of the legs')
        do l = 1, m%nlegs
            if (m%tri(l) == 0) cycle
            call require(abs(sum(wall%v(3, :, m%tri(l)))/3 - floor_z) < 1e-9_dp, 'leg on the floor')
        end do
        ! Ions that follow the field to the floor move down, for both signs of the field.
        m2 = m
        do i = 1, 2
            do l = 1, m%nlegs
                if (m%tri(l) == 0) cycle
                into = fa_toward(m2, l)
                call require(into(3) < 0 .and. abs(norm2(into) - 1) < 1e-12_dp, &
                    'direction of the ions into the floor')
            end do
            m2%b = -m2%b
        end do
        ! The mean place, known to half of a triangle.
        place = [sum(load(1, :)*hypot(sum(wall%v(1, :, :), 1), sum(wall%v(2, :, :), 1))/3), &
            sum(power(1, :)*sum(m%plate(1, :, :), 1)/2)]/sum(power)
        print '(a, 2f8.4)', 'mean place of the loads and the plates', place
        call require(abs(place(1) - place(2)) < 2.5e-3_dp, 'place of the load')
        do t = 1, wall%ntri
            if (.not. load(1, t) > 0) cycle
            place(1) = hypot(sum(wall%v(1, :, t)), sum(wall%v(2, :, t)))/3
            call require(any(m%tri > 0 .and. abs(place(1) - sum(m%plate(1, :, :), 1)/2) < 5e-3_dp + &
                abs(m%plate(1, 2, :) - m%plate(1, 1, :))/2), 'load between the plates')
        end do
    end subroutine cells_of_single_null

    ! With tilt the solution does not depend on phi.
    pure real(dp) function exact(x, tilt) result(t)
        real(dp), intent(in) :: x(3)
        real(dp), intent(in), optional :: tilt
        if (present(tilt)) then
            t = 2 + (1 - (x(1) - 3)**2 - x(3)**2)*(1 + tilt*x(3))
            return
        end if
        t = 2 + (1 - (x(1) - 3)**2 - x(3)**2)*(1 + 0.3_dp*x(3)*sin(x(2)) &
            + 0.2_dp*(x(1) - 3)*cos(x(2)))
    end function exact

    ! (R q_R, R q_phi/R, R q_Z) of the solved operator: conduction along b and
    ! the tensor I + b_p b_p/b_phi^2 in the plane.
    function heat_flux(field, x, ratio, tilt) result(f)
        type(circular_field_t), intent(in) :: field
        real(dp), intent(in) :: x(3), ratio
        real(dp), intent(in), optional :: tilt
        real(dp) :: f(3), gt(3), b(3), h(3), par, beta, d, u, v
        integer :: st
        d = x(1) - 3
        u = 1 - d**2 - x(3)**2
        v = 1 + 0.3_dp*x(3)*sin(x(2)) + 0.2_dp*d*cos(x(2))
        gt = [-2*d*v + u*0.2_dp*cos(x(2)), u*(0.3_dp*x(3)*cos(x(2)) - 0.2_dp*d*sin(x(2)))/x(1), &
            -2*x(3)*v + u*0.3_dp*sin(x(2))]
        if (present(tilt)) gt = [-2*d*(1 + tilt*x(3)), 0.0_dp, -2*x(3)*(1 + tilt*x(3)) + u*tilt]
        call field%eval([x(1)*cos(x(2)), x(1)*sin(x(2)), x(3)], b, st)
        h = [b(1)*cos(x(2)) + b(2)*sin(x(2)), -b(1)*sin(x(2)) + b(2)*cos(x(2)), b(3)]/norm2(b)
        par = dot_product(h, gt)
        beta = (h(1)*gt(1) + h(3)*gt(3))/h(2)**2
        f = -x(1)*ratio*par*h
        f(1) = f(1) - x(1)*(gt(1) + h(1)*beta)
        f(3) = f(3) - x(1)*(gt(3) + h(3)*beta)
        f(2) = f(2)/x(1)
    end function heat_flux

    ! T(r) on circular surfaces: any conduction along the field that reaches it
    ! is an error of the mesh.
    subroutine pollution()
        real(dp), parameter :: ratio(3) = [1e6_dp, 1e8_dp, 1e10_dp]
        real(dp) :: e(3)
        integer :: k, j
        do k = 1, 3
            do j = 1, 3
                e(j) = surface_error(24*k, 8, 4, ratio(j))
            end do
            print '(a, i4, 3es10.2)', 'cells, error at 1e6, 1e8, 1e10', 24*k, e
        end do
        call require(e(2) < 2e-3_dp, 'conduction across the surfaces')
    end subroutine pollution

    real(dp) function surface_error(cells, planes, o, ratio) result(e)
        integer, intent(in) :: cells, planes, o
        real(dp), intent(in) :: ratio
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        type(circular_field_t) :: field
        real(dp) :: d, r2
        integer :: i, st
        field%periods = 0
        call circular_mesh(m, field, 1.0_dp, cells, planes, o)
        call linear_model(model, m, ratio, 1.0_dp)
        do i = 1, m%n
            d = m%x(1, i) - field%r0; r2 = d**2 + m%x(3, i)**2
            ! T = 1.1 - r^2 and -div(grad T) = 4 + 2 (R - R0)/R
            model%value(:, i) = log(1.1_dp - r2)
            model%heat(:, i) = qe*m%vol(i)*(4 + 2*d/m%x(1, i))
            model%fixed(i) = r2 > 0.85_dp**2
        end do
        state%y = model%value
        call heat_solve(m, model, state, st)
        call require(st == HEAT_OK, 'surface solution')
        e = maxval(abs(exp(state%y(1, :)) - exp(model%value(1, :))))
    end function surface_error

    ! Island 2/1 of benchmarks/island-heat-jorek: T = 0 at r = 1, source
    ! exp(-(r/0.3)^2). Prints T/T(axis) at phi = 0 through the O point and through
    ! the X point for the arguments ratio, cells, planes, order.
    ! Particles that diffuse along and across the field with an island, from birth to a wall
    ! that takes them all, against the mesh: number in cells of 0.19 m and 45 degrees. The
    ! island changes it by I = N - N(no island), and the particles by a = (n - N(no island)).I/I.I.
    subroutine walk()
        use milca_edge_cells, only: edge_cells_t, cells_build
        use milca_edge_orbit, only: orbit_space_t
        use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_result_t, &
            mc_point_source_t, mc_run, MC_OK, CELL_NUMBER
        integer, parameter :: cells = 48, n = 12, planes = 8, batches = 10
        real(dp), parameter :: ratio = 1e5_dp, half = 1 + 6.0_dp/cells
        type(circular_field_t), target :: field
        type(edge_mesh_t), target :: wall
        type(edge_cells_t) :: box
        type(orbit_space_t) :: space
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_point_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp), dimension(0:n*n*planes - 1) :: number, none, counts
        real(dp) :: step, life(batches), island(batches), deviation(4)
        character(32) :: arg
        integer :: i, k, c
        step = 2; control%markers = 120
        if (command_argument_count() > 1) then
            call get_command_argument(2, arg); read (arg, *) control%markers
            call get_command_argument(3, arg); read (arg, *) step
        end if
        call cells_build(box, field%r0 + half*[-1, 1], half*[-1, 1], n, n, 2*planes)
        call mesh_numbers(field, ratio, half, cells, planes, box, none, source%x, source%cdf)
        field%eps = 6e-3_dp
        call mesh_numbers(field, ratio, half, cells, planes, box, number, source%x, source%cdf)
        do i = 2, size(source%cdf)
            source%cdf(i) = source%cdf(i) + source%cdf(i - 1)
        end do
        source%rate = source%cdf(size(source%cdf)); source%cdf = source%cdf/source%rate
        ! The wall of the particles is the circle where the mesh has the density zero.
        call mesh_add_revolution(wall, 1, reshape([(field%r0 + cos(2*pi*i/128), &
            sin(2*pi*i/128), i=0, 128)], [2, 129]), 0.0_dp, 2*pi, 180)
        call mesh_finalize(wall, 64)
        space%field => field; space%mesh => wall
        source%energy = 1e-6_dp*qe; source%charge = 1
        particle%mass = 3.3435837768e-27_dp
        particle%d_perp = 1; particle%d_parallel = ratio
        control%dt_factor = 1; control%step_length = step; control%t_max = 10
        do k = 1, batches
            control%seed = k
            call mc_run(space, plasma, particle, source, control, res, box)
            call require(res%status == MC_OK, 'particles')
            counts = 0
            do i = 1, box%n
                c = plane_cell(i, n, planes)
                counts(c) = counts(c) + res%cell(CELL_NUMBER, i)
            end do
            life(k) = sum(counts)/sum(number)
            island(k) = sum((counts - none)*(number - none))/sum((number - none)**2)
        end do
        deviation = [sum(life)/batches, 0.0_dp, sum(island)/batches, 0.0_dp]
        deviation(2) = sqrt(sum((life - deviation(1))**2)/(batches*(batches - 1)))
        deviation(4) = sqrt(sum((island - deviation(3))**2)/(batches*(batches - 1)))
        print '(a, f8.4, a, f7.4)', 'number of the island over that without', &
            sum(number)/sum(none), ', largest change', maxval(abs(number - none))/maxval(none)
        print '(2(a, f8.4, a, f7.4))', 'particles over mesh, whole number', deviation(1), ' +-', &
            deviation(2), ', change by the island', deviation(3), ' +-', deviation(4)
        call require(abs(deviation(1) - 1) < 3*deviation(2), 'number of particles')
        call require(abs(deviation(3) - 1) < 3*deviation(4), 'change by the island')
        call require(deviation(3) > 5*deviation(4), 'island seen')
    end subroutine walk

    ! Particles per cell of the box from the mesh for births S = exp(-d^2/0.09 m^2) and unit
    ! diffusivity across the field, and the births as points.
    subroutine mesh_numbers(field, ratio, half, cells, planes, box, number, x, birth)
        use milca_edge_cells, only: edge_cells_t, cell_of
        type(circular_field_t), intent(in) :: field
        real(dp), intent(in) :: ratio, half
        integer, intent(in) :: cells, planes
        type(edge_cells_t), intent(in) :: box
        real(dp), intent(out) :: number(0:)
        real(dp), allocatable, intent(out) :: x(:, :), birth(:)
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        real(dp) :: d, angle
        integer :: i, c, st
        call circular_mesh(m, field, half, cells, planes, 4)
        call linear_model(model, m, ratio, 1.0_dp)
        allocate (x(3, m%n), birth(m%n))
        do i = 1, m%n
            d = hypot(m%x(1, i) - field%r0, m%x(3, i))
            birth(i) = merge(m%vol(i)*exp(-(d/0.3_dp)**2), 0.0_dp, d < 0.99_dp)
            model%heat(:, i) = qe*birth(i)
            model%fixed(i) = d >= 1
            model%value(:, i) = log(1 - 0.045_dp*(d - 1))
            x(:, i) = [m%x(1, i)*cos(m%x(2, i)), m%x(1, i)*sin(m%x(2, i)), m%x(3, i)]
        end do
        allocate (state%y(2, m%n), source=0.0_dp)
        call heat_solve(m, model, state, st)
        call require(st == HEAT_OK, 'solution')
        number = 0
        do i = 1, m%n
            if (model%fixed(i)) cycle
            ! into the half cell behind the plane
            angle = m%x(2, i) + 0.1_dp
            c = plane_cell(cell_of(box, [m%x(1, i)*[cos(angle), sin(angle)], m%x(3, i)]), &
                box%nr, planes)
            number(c) = number(c) + m%vol(i)*(exp(state%y(1, i)) - 1)
        end do
    end subroutine mesh_numbers

    ! Cell of the mesh with planes at the angles 2 pi k/planes, from a cell of half the angle.
    pure integer function plane_cell(cell, n, planes) result(c)
        integer, intent(in) :: cell, n, planes
        c = mod(cell - 1, n) + n*((cell - 1)/(2*n*planes) + &
            n*mod((mod((cell - 1)/n, 2*planes) + 1)/2, planes))
    end function plane_cell

    subroutine island()
        character(32) :: arg
        real(dp) :: ratio, axis
        integer :: cells, planes, o, i
        real(dp), allocatable :: cut(:, :), r(:)
        real(dp), parameter :: reference(2, 6) = reshape([0.728795_dp, 0.735669_dp, &
            0.450001_dp, 0.463647_dp, &
            0.314598_dp, 0.320923_dp, &
            0.230478_dp, 0.225868_dp, &
            0.153741_dp, 0.144126_dp, &
            0.073386_dp, 0.067018_dp], [2, 6])
        if (command_argument_count() < 5) then
            ! island_heat 1e5 32 3 8 32, cubic finite elements on a polar mesh.
            r = [0.30_dp, 0.50_dp, 0.62_dp, 0.71_dp, 0.80_dp, 0.90_dp]
            call island_cut(1e5_dp, 48, 8, 4, r, cut, axis)
            print '(a, es10.2)', 'difference to finite elements', maxval(abs(cut - reference))
            call require(maxval(abs(cut - reference)) < 1.5e-3_dp, 'island profile')
            return
        end if
        call get_command_argument(2, arg); read (arg, *) ratio
        call get_command_argument(3, arg); read (arg, *) cells
        call get_command_argument(4, arg); read (arg, *) planes
        call get_command_argument(5, arg); read (arg, *) o
        r = [(i/100.0_dp, i=0, 99)]
        call island_cut(ratio, cells, planes, o, r, cut, axis)
        do i = 1, size(r)
            print '(f6.3, 2f12.8)', r(i), cut(:, i)
        end do
    end subroutine island

    subroutine island_cut(ratio, cells, planes, o, r, cut, axis)
        use milca_field_aligned_mesh, only: fa_foot
        real(dp), intent(in) :: ratio, r(:)
        integer, intent(in) :: cells, planes, o
        real(dp), allocatable, intent(out) :: cut(:, :)
        real(dp), intent(out) :: axis
        type(fa_mesh_t) :: m
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        type(circular_field_t) :: field
        real(dp) :: d, w(o*o)
        integer :: i, j, st, node(o*o), c
        field%eps = 1e-3_dp
        call circular_mesh(m, field, 1.0_dp + 6.0_dp/cells, cells, planes, o)
        call linear_model(model, m, ratio, 1.0_dp)
        do i = 1, m%n
            d = hypot(m%x(1, i) - field%r0, m%x(3, i))
            model%heat(:, i) = qe*m%vol(i)*exp(-(d/0.3_dp)**2)
            ! The slope at r = 1 is the power over the surface.
            model%fixed(i) = d >= 1
            model%value(:, i) = log(1 - 0.045_dp*(d - 1))
        end do
        allocate (state%y(2, m%n), source=0.0_dp)
        call heat_solve(m, model, state, st)
        print '(a, i7, 3i5, 2es10.2)', 'island', m%n, state%iterations, state%krylov, &
            state%factors, state%seconds, state%change
        call require(st == HEAT_OK, 'island solution')
        allocate (cut(2, size(r)))
        call fa_foot(m, 1, [field%r0, 0.0_dp], node, w, c)
        axis = sum(w(:c)*(exp(state%y(1, node(:c))) - 1))
        do i = 1, size(r)
            do j = 1, 2
                call fa_foot(m, 1, [field%r0, 0.0_dp] + r(i)*merge([1, 0], [0, 1], j == 1), &
                    node, w, c)
                cut(j, i) = sum(w(:c)*(exp(state%y(1, node(:c))) - 1))
            end do
        end do
        cut = cut/axis
    end subroutine island_cut
end program test_heat_3d
