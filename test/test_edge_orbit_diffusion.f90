module two_wire_field
    ! Toroidal field and the poloidal field of two smoothed currents above each other, with
    ! an X point between them.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, FIELD_OK
    implicit none
    type, extends(edge_field_t) :: two_wire_t
        real(dp) :: r0 = 3, f = 3e4_dp, a = 1.4e3_dp, share = 0.8_dp, below = 1.4_dp, &
            core(2) = [0.3_dp, 0.2_dp]
    contains
        procedure :: eval => two_wire_eval
    end type
contains
    subroutine two_wire_eval(self, x, b, status, jac)
        class(two_wire_t), intent(in) :: self
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: jac(3, 3)
        real(dp), parameter :: h = 1e-4_dp
        real(dp) :: r, d, s(2), up(3), down(3), y(3)
        integer :: i
        r = hypot(x(1), x(2)); d = r - self%r0
        s = self%a*[1.0_dp, self%share]/[d**2 + x(3)**2 + self%core(1)**2, &
            d**2 + (x(3) + self%below)**2 + self%core(2)**2]
        ! B = (-d_Z psi, F, d_R psi)/R
        b(1) = -(s(1)*x(3) + s(2)*(x(3) + self%below))/r
        b = [b(1)*x(1) - self%f/r*x(2), b(1)*x(2) + self%f/r*x(1), sum(s)*d]/r
        status = FIELD_OK
        if (.not. present(jac)) return
        do i = 1, 3
            y = x; y(i) = x(i) + h
            call self%eval(y, up, status)
            y(i) = x(i) - h
            call self%eval(y, down, status)
            jac(:, i) = (up - down)/(2*h)
        end do
    end subroutine two_wire_eval
end module two_wire_field

!> Particles against the mesh of docs/transport-3d.md around an X point: number of particles
!> that diffuse along and across the field between a ring of births and the wall.
program test_edge_orbit_diffusion
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use two_wire_field, only: two_wire_t
    use milca_field_aligned_mesh, only: fa_mesh_t, fa_grid_t, fa_build, FA_OK
    use milca_heat_3d, only: heat_model_t, heat_state_t, heat_solve, HEAT_OK
    use milca_edge_targets, only: edge_mesh_t, mesh_add_revolution, mesh_finalize
    use milca_edge_cells, only: edge_cells_t, cells_build, cell_of
    use milca_edge_orbit, only: orbit_space_t
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_given, BG_NF, BG_N, BG_T
    use milca_edge_wall_slab, only: wall_slab_t, wall_slab_solve
    use milca_dk_collop, only: collop_species_t, collop_nuhat, collop_vth
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t, mc_control_t, mc_result_t, &
        mc_point_source_t, mc_run, MC_OK, CELL_NUMBER
    use milca_species, only: qe => elementary_charge_si
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), deuteron = 3.3435837768e-27_dp, &
        temperature = 100*qe, across = 1, &
        box(2, 2) = reshape([2.0_dp, -1.0_dp, 4.0_dp, 1.1_dp], [2, 2])
    real(dp), parameter :: xpoint = -0.7598_dp
    integer, parameter :: batches = 8
    !> Error of the fluid at a mean free path of 0.5 m, found with 20000 particles.
    real(dp), parameter :: tolerance(5) = [0.02_dp, 0.02_dp, 0.02_dp, 0.07_dp, 0.07_dp]
    character(13), parameter :: names(5) = ['all          ', 'inside       ', 'outside      ', &
        'left of X    ', 'right of X   ']
    type(two_wire_t), target :: field
    type(edge_mesh_t), target :: wall
    character(32) :: check
    call get_command_argument(1, check)
    field%periods = 0
    call rectangle(wall, 0.0_dp)
    select case (check)
    case ('fluid'); call compare(1.0_dp, .true., 60, 0.1_dp)
    case ('orbits'); call compare(0.5_dp, .false., 30, 0.1_dp)
    case default; error stop 'unknown check'
    end select
contains
    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (ok) return
        print '(a)', 'FAILED: '//what
        error stop 1
    end subroutine require

    subroutine rectangle(mesh, margin)
        type(edge_mesh_t), intent(out) :: mesh
        real(dp), intent(in) :: margin
        associate (a => box(:, 1) - margin, b => box(:, 2) + margin)
            call mesh_add_revolution(mesh, 1, reshape([a(1), a(2), b(1), a(2), b(1), b(2), &
                a(1), b(2), a(1), a(2)], [2, 5]), 0.0_dp, 2*pi, 360)
        end associate
        call mesh_finalize(mesh, 64)
    end subroutine rectangle

    !> Mean free path [m], fluid particles or orbits with collisions, markers per batch, step.
    !> The arguments MARKERS DT PATH of the program replace them. In front of a wall that
    !> absorbs, the density of orbits falls to zero at the distance jump behind it.
    subroutine compare(path0, fluid, markers, dt)
        real(dp), intent(in) :: path0, dt
        real(dp) :: path, jump
        logical, intent(in) :: fluid
        integer, intent(in) :: markers
        type(collop_species_t) :: d
        type(wall_slab_t) :: slab
        type(edge_cells_t) :: cells
        type(orbit_space_t) :: space
        type(edge_bg3d_t), target :: bg
        type(mc_plasma_t) :: plasma
        type(mc_particle_t) :: particle
        type(mc_point_source_t) :: source
        type(mc_control_t) :: control
        type(mc_result_t) :: res
        real(dp), allocatable :: number(:), counts(:, :)
        real(dp) :: density, part(5, 0:batches), values(BG_NF, 8, 4, 8), mean, error
        integer :: k, st
        character(32) :: arg
        path = path0; control%markers = markers; control%dt_factor = dt
        if (command_argument_count() > 1) then
            call get_command_argument(2, arg); read (arg, *) control%markers
            call get_command_argument(3, arg); read (arg, *) control%dt_factor
            call get_command_argument(4, arg); read (arg, *) path
        end if
        d = collop_species_t(deuteron, 1.0_dp, 1e19_dp, temperature)
        density = 1e19_dp*collop_vth(d)/collop_nuhat(d, d, 15.0_dp)/path
        d%n = density
        call wall_slab_solve(d, 15.0_dp, 20*path, [0.0_dp, 0.8_dp, 1.8_dp, 3.2_dp, 5.0_dp], 6, &
            12, slab, st)
        call require(st == 0, 'diffusion along the field')
        ! mean time to the wall (l^2/3 + l jump)/D
        jump = 0
        if (.not. fluid) jump = slab%tau*slab%d_eff/(20*path) - 20*path/3
        print '(a, 3es11.3)', 'density, diffusion along B, jump', density, slab%d_eff, jump
        call cells_build(cells, box(1, :), box(2, :), 40, 42, 1)
        call mesh_number(slab%d_eff, jump, cells, number, source)
        space%field => field; space%mesh => wall
        source%energy = 0; source%charge = 1
        values = 0; values(BG_N, :, :, :) = density; values(BG_T, :, :, :) = temperature
        call bg3d_given(bg, 2*pi, box(1, 1) + (box(1, 2) - box(1, 1))*[(k/7.0_dp, k=0, 7)], &
            box(2, 1) + (box(2, 2) - box(2, 1))*[(k/7.0_dp, k=0, 7)], values, st)
        call require(st == 0, 'plasma')
        particle%mass = deuteron; particle%d_perp = across
        control%t_max = 10
        if (fluid) then
            source%energy = 1e-6_dp*qe
            particle%d_parallel = slab%d_eff
            control%step_length = 2
        else
            plasma%bg => bg; space%bg => bg
            plasma%mass = [deuteron]; plasma%charge = [1.0_dp]; plasma%share = [1.0_dp]
        end if
        part(:, 0) = parts(cells, number)
        print '(a, es12.4)', 'mean life on the mesh', part(1, 0)/source%rate
        allocate (counts(cells%n, batches))
        do k = 1, batches
            control%seed = k
            call mc_run(space, plasma, particle, source, control, res, cells)
            call require(res%status == MC_OK, 'particles')
            counts(:, k) = res%cell(CELL_NUMBER, :)
            part(:, k) = parts(cells, counts(:, k))
        end do
        do k = 1, 5
            mean = sum(part(k, 1:))/batches/part(k, 0)
            error = sqrt(sum((part(k, 1:)/part(k, 0) - mean)**2)/(batches*(batches - 1)))
            print '(a, f8.4, a, f8.4, a, f7.4)', names(k)//', share', part(k, 0)/part(1, 0), &
                ', particles over mesh', mean, ' +-', error
            call require(abs(mean - 1) < 3*error + merge(0.0_dp, tolerance(k), fluid), names(k))
        end do
    end subroutine compare

    pure real(dp) function flux(d, z)
        real(dp), intent(in) :: d, z
        flux = log(d**2 + z**2 + field%core(1)**2) + field%share* &
            log(d**2 + (z + field%below)**2 + field%core(2)**2)
    end function flux

    !> All, inside the separatrix, outside above the X point, below it left and right.
    function parts(cells, number) result(p)
        type(edge_cells_t), intent(in) :: cells
        real(dp), intent(in) :: number(:)
        real(dp) :: p(5), r, z
        integer :: n, i, j, k
        logical :: inside
        p = 0
        do n = 1, cells%n
            i = mod(n - 1, cells%nr) + 1; j = (n - 1)/cells%nr + 1
            r = (cells%r(i) + cells%r(i + 1))/2; z = (cells%z(j) + cells%z(j + 1))/2
            p(1) = p(1) + number(n)
            inside = flux(r - field%r0, z) < flux(0.0_dp, xpoint)
            if (z > xpoint) k = merge(2, 3, inside)
            if (z < xpoint) k = merge(4, 5, r < field%r0)
            p(k) = p(k) + number(n)
        end do
    end function parts

    !> Particles per cell on the mesh for births S = exp(-d^2/0.1 m^2) around the outer
    !> midplane, and the births as points.
    subroutine mesh_number(along, jump, cells, number, source)
        real(dp), intent(in) :: along, jump
        type(edge_cells_t), intent(in) :: cells
        real(dp), allocatable, intent(out) :: number(:)
        type(mc_point_source_t), intent(out) :: source
        type(fa_mesh_t) :: m
        type(fa_grid_t) :: grid
        type(edge_mesh_t) :: outer
        type(heat_model_t) :: model
        type(heat_state_t) :: state
        real(dp) :: h, s(3), behind(2)
        logical :: inside
        integer :: i, k, c, st, n, more
        n = 4; grid%planes = 128
        more = 2 + ceiling(0.25_dp*jump/0.05_dp*n)
        ! the wall lies on nodes
        h = 0.05_dp/n
        grid%r = reshape([(box(1, 1) + h*i, i=-more, 40*n + more)], [40*n + 2*more + 1, 1])
        grid%z = reshape([(box(2, 1) + h*i, i=-more, 42*n + more)], [42*n + 2*more + 1, 1])
        grid%order = 4
        call rectangle(outer, (more + 0.5_dp)*h)
        call fa_build(m, field, outer, grid, st)
        call require(st == FA_OK, 'mesh')
        model%kap0 = along*qe; model%power = 0; model%limit = 1e60_dp; model%length = 1e60_dp
        allocate (model%ln_n(m%n), source=0.0_dp)
        allocate (model%chi(2, m%n), source=across)
        allocate (model%heat(2, m%n), model%value(2, m%n), state%y(2, m%n), source=0.0_dp)
        allocate (model%fixed(m%n), source=.false.)
        allocate (source%x(3, m%n), source%cdf(m%n), source=0.0_dp)
        do i = 1, m%n
            associate (x => m%x(:, i), b => m%b(:, i))
                behind = max(box(:, 1) - x([1, 3]), x([1, 3]) - box(:, 2))
                inside = all(behind < -h/4)
                model%fixed(i) = any(behind > jump*abs(b([1, 3]))/norm2(b) - h/4)
                if (inside) source%cdf(i) = m%vol(i)* &
                    exp(-((x(1) - field%r0 - 0.32_dp)**2 + x(3)**2)/0.1_dp**2)
                model%heat(:, i) = qe*source%cdf(i)
                source%x(:, i) = [x(1)*cos(x(2)), x(1)*sin(x(2)), x(3)]
            end associate
        end do
        call heat_solve(m, model, state, st)
        call require(st == HEAT_OK, 'solution')
        do i = 2, m%n
            source%cdf(i) = source%cdf(i) + source%cdf(i - 1)
        end do
        source%rate = source%cdf(m%n); source%cdf = source%cdf/source%rate
        allocate (number(cells%n), source=0.0_dp)
        do i = 1, m%n
            if (model%fixed(i)) cycle
            ! a quarter of the node to each side
            do k = 0, 3
                s = [m%x(1, i) + h/4*(2*mod(k, 2) - 1), 0.0_dp, m%x(3, i) + h/4*(2*(k/2) - 1)]
                c = cell_of(cells, s)
                if (c > 0) number(c) = number(c) + m%vol(i)*(exp(state%y(1, i)) - 1)/4
            end do
        end do
    end subroutine mesh_number
end program test_edge_orbit_diffusion
