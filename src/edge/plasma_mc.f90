!> Monte Carlo of test particles in the whole device, from the axis to the
!> wall (docs/wall-loads.md): fast ions, impurity atoms and ions in all
!> charge states and neutrals on a given plasma.
!>
!> One history repeats: motion over a step (milca_edge_orbit), collisions
!> with electrons and every ion species (Landau operator on Maxwellians,
!> with the thermal force of Homma and Hatayama 2012 for impurities), a
!> random step across the field, change of the charge state, charge exchange
!> of hydrogen atoms with the ions, and the response of the wall. Sputtered and reflected atoms are followed in turn.
!>
!> Weights are particles per second. The ledger launched + sputtered +
!> roulette = ends closes to rounding.
module milca_plasma_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_uniform, rng_normal
    use milca_species, only: qe => elementary_charge_si
    use milca_edge_atomic_data, only: ATOMIC_OK, atomic_data_t, atomic_eval
    use milca_edge_background_3d, only: edge_bg3d_t, bg3d_eval, BG_N, BG_T, BG_U, BG_RHO, BG_NF
    use milca_edge_cells, only: edge_cells_t, cell_of, cell_volume, cells_draw
    use milca_edge_divertor_leaves, only: field_tensor_divergence
    use milca_edge_field, only: FIELD_OK
    use milca_edge_impurity_background, only: imp_state_t, amu_si, epsilon0_si
    use milca_edge_impurity_leaves, only: impurity_kinetic_force, impurity_kinetic_force_series, &
        impurity_kinetic_force_vector, impurity_landau_rate, exponential_depth, &
        impurity_force_coefficients, polar_direction
    use milca_edge_impurity_mc, only: imp_rates_t, imp_rate_eval, marker_rng, RATES_FROZEN
    use milca_edge_impurity_surface, only: imp_wall_t, wall_response, sample_thompson, &
        sample_cosine, emission_energy_max
    use milca_edge_orbit, only: orbit_t, orbit_space_t, orbit_move, orbit_centre, &
        orbit_velocity, orbit_frame, orbit_sheath, MOVE_FREE, MOVE_CENTRE, MOVE_FULL
    use milca_edge_test_collisions, only: landau_rates, landau_kick, coulomb_encounter
    use milca_edge_targets, only: mesh_segment_hit, mesh_inside, edge_mesh_t
    implicit none
    private
    public :: mc_plasma_t, mc_particle_t, mc_control_t, mc_source_t, mc_volume_source_t, &
        mc_point_source_t, mc_wall_source_t, mc_recycling_source_t, mc_result_t, mc_run, &
        mc_collide, mc_volume_source, mc_wall_source, mc_recycling_source

    integer, parameter, public :: MC_OK = 0, MC_BAD_INPUT = 1
    !> Ends of a history besides a deposition on the wall.
    integer, parameter, public :: MC_CORE = 1, MC_THERMAL = 2, MC_TIME = 3, MC_LOST = 4, &
        MC_IONISED = 5, MC_ENDS = 5
    !> Per triangle: impacts, their energy [W], sum of the cosine to the
    !> normal with the sign of the side, sputtered atoms, power of the
    !> electrons that neutralise the ions, 2 T each, deposited particles,
    !> squares of impacts and energy per marker.
    integer, parameter, public :: TRI_COUNT = 1, TRI_ENERGY = 2, TRI_COS = 3, TRI_YIELD = 4, &
        TRI_ELECTRON = 5, TRI_DEPOSIT = 6, TRI_COUNT2 = 7, TRI_ENERGY2 = 8, TRI_N = 8
    !> Per cell: number of particles, atoms ionised per second, momentum
    !> along b [N] and energy [W] given to the plasma by collisions, charge
    !> exchange and, with until_ionised, by the new ions.
    integer, parameter, public :: CELL_NUMBER = 1, CELL_IONISED = 2, CELL_MOMENTUM = 3, &
        CELL_POWER = 4, CELL_N = 4
    real(dp), parameter :: pi = acos(-1.0_dp), electron_mass = 9.1093837015e-31_dp

    !> Ions of the plasma: mass [kg], charge number, share of the electron
    !> density. Without them there are no collisions. The Coulomb logarithm
    !> of each pair follows from the density, the temperature and the speed,
    !> unless a positive one is prescribed. The temperature of electrons, if
    !> given, is that of the rates of ionisation and recombination.
    type :: mc_plasma_t
        type(edge_bg3d_t), pointer :: bg => null(), electrons => null()
        real(dp), allocatable :: mass(:), charge(:), share(:)
        real(dp) :: coulomb_log = 0
        !> Hydrogen atoms [m^-3] in the cells of the run, of which ions of
        !> the traced element take electrons.
        real(dp), allocatable :: atoms(:)
    end type

    !> The traced element: mass [kg], nuclear charge, effective rates, wall
    !> response per tag of the mesh (none: every impact is a deposition),
    !> random walk across the field [m^2/s], sheath drop e dphi/T_e that an
    !> ion gains on impact if the orbit does not resolve the sheath.
    type :: mc_particle_t
        real(dp) :: mass = 0
        integer :: nuclear = 1
        type(imp_rates_t) :: rates
        type(imp_wall_t), allocatable :: wall(:)
        logical :: thermal_force = .false.
        !> Charge exchange of hydrogen atoms: rate coefficient [m^3/s], from
        !> the data (ADF11 ccd) if they are given.
        real(dp) :: exchange = 0
        type(atomic_data_t), allocatable :: exchange_data
        !> The same for an ion of the charge number z on hydrogen atoms, z to
        !> z - 1, z = 1 .. nuclear.
        real(dp), allocatable :: capture(:)
        type(atomic_data_t), allocatable :: capture_data(:)
        !> Share of the hydrogen that comes back from the wall as an atom of
        !> the energy release_energy [eV] if it is not reflected.
        real(dp) :: recycling = 0, release_energy = 3
        real(dp) :: d_perp = 0, sheath_drop = 0
        !> Fluid particle, if positive: ions diffuse with d_parallel [m^2/s]
        !> along the field and move with the flow of the plasma, without
        !> gyration, drifts and collisions.
        real(dp) :: d_parallel = 0
    end type

    !> Steps are dt_factor times the shorter of the time over step_length [m]
    !> and the collision time, and dt_factor step_length along the field for a
    !> fluid particle. Histories end at the label -core_depth [m], at
    !> t_max [s] and below thermal_factor times the temperature.
    type :: mc_control_t
        integer :: markers = 1000
        integer(int64) :: seed = 1
        real(dp) :: dt_factor = 0.05_dp, step_length = 1, t_max = 1, core_depth = huge(1.0_dp), &
            thermal_factor = 0, weight_floor = 1e-3_dp
        integer :: max_generation = 100
        !> Atoms end when they are ionised.
        logical :: until_ionised = .false.
        !> Tally the number per charge state.
        logical :: charge_states = .false.
        !> Return the places of birth and end of every launched marker.
        logical :: places = .false.
    end type

    !> Particles per second and the launch of one of them. weight (mean one)
    !> corrects for biased sampling.
    type, abstract :: mc_source_t
        real(dp) :: rate = 0
    contains
        procedure(launch), deferred :: launch
    end type

    abstract interface
        subroutine launch(self, g, space, o, weight)
            import :: mc_source_t, rng_t, orbit_space_t, orbit_t, dp
            class(mc_source_t), intent(in) :: self
            type(rng_t), intent(inout) :: g
            type(orbit_space_t), intent(in) :: space
            type(orbit_t), intent(inout) :: o
            real(dp), intent(out) :: weight
        end subroutine launch
    end interface

    !> Isotropic births of one energy [J] and charge number with cumulative
    !> shares cdf of the cells, or of the Maxwellian of the plasma for the
    !> energy 0. Photons and neutrons are atoms that nothing ionises.
    type, extends(mc_source_t) :: mc_volume_source_t
        type(edge_cells_t) :: cells
        real(dp), allocatable :: cdf(:)
        real(dp) :: energy = 0, charge = 0
    contains
        procedure :: launch => volume_launch
    end type

    !> The same at the points x(:, k) with cumulative shares cdf, for ions the
    !> places of the guiding centres.
    type, extends(mc_source_t) :: mc_point_source_t
        real(dp), allocatable :: x(:, :), cdf(:)
        real(dp) :: energy = 0, charge = 0
    contains
        procedure :: launch => point_launch
    end type

    !> Atoms sputtered from the wall with cumulative shares cdf of the
    !> triangles, once or several times one after the other, on the side of
    !> the plasma (sign of the normal): Thompson energies up to emax [eV] per
    !> entry, cosine directions.
    type, extends(mc_source_t) :: mc_wall_source_t
        real(dp), allocatable :: cdf(:), side(:), emax(:)
        real(dp) :: e_bind = 8.68_dp
    contains
        procedure :: launch => wall_launch
    end type

    !> Atoms of hydrogen from the ions that reach the wall: a share fast of
    !> them reflected with the energy e_fast [eV], the others released with
    !> the energy e_slow.
    type, extends(mc_source_t) :: mc_recycling_source_t
        real(dp), allocatable :: cdf(:), side(:), fast(:), e_fast(:)
        real(dp) :: e_slow = 3
    contains
        procedure :: launch => recycling_launch
    end type

    type :: mc_result_t
        integer :: status = MC_BAD_INPUT
        real(dp) :: launched = 0, sputtered = 0, roulette = 0, reflected = 0, prompt = 0
        !> Weight and energy [W] per end, and the squares per marker of both.
        real(dp) :: ends(4, MC_ENDS) = 0
        !> Weight that crossed the label 0 inwards as ions at least once per
        !> launched or sputtered atom.
        real(dp) :: penetrated = 0
        !> Number of particles in a plasma outside of the tables of the rates,
        !> which count as zero there.
        real(dp) :: outside = 0
        real(dp), allocatable :: tri(:, :), cell(:, :)
        !> Number of particles of the charge number 0 .. nuclear per cell
        !> (control%charge_states).
        real(dp), allocatable :: state(:, :)
        !> x at birth and at the end [m] per launched marker (control%places),
        !> 0 at the end for one that did not live until t_max.
        real(dp), allocatable :: place(:, :, :)
    end type

    type :: marker_t
        type(orbit_t) :: o
        real(dp) :: w = 0, t = 0, depth = 0
        integer :: generation = 0
        logical :: crossed = .false., first_orbit = .false.
    end type
contains

    subroutine mc_run(space, plasma, particle, source, control, res, cells)
        type(orbit_space_t), intent(in) :: space
        type(mc_plasma_t), intent(in) :: plasma
        type(mc_particle_t), intent(in) :: particle
        class(mc_source_t), intent(in) :: source
        type(mc_control_t), intent(in) :: control
        type(mc_result_t), intent(out) :: res
        type(edge_cells_t), intent(in), optional :: cells
        type(mc_result_t) :: part
        type(rng_t) :: g
        real(dp) :: place(3, 2)
        integer :: m
        if (.not. (associated(space%field) .and. associated(space%mesh))) return
        if (.not. (particle%mass > 0 .and. source%rate >= 0 .and. control%markers > 1 .and. &
            control%dt_factor > 0 .and. control%step_length > 0 .and. control%t_max > 0)) return
        if (allocated(plasma%atoms)) then
            if (.not. present(cells)) return
            if (size(plasma%atoms) /= cells%n) return
        end if
        if (allocated(particle%wall)) then
            if (size(particle%wall) < space%mesh%ntag) return
        end if
        call empty(res)
        allocate (res%place(3, 2, merge(control%markers, 0, control%places)), source=0.0_dp)
        !$omp parallel private(part, g, place)
        part = mc_result_t()
        call empty(part)
        !$omp do schedule(dynamic, 4)
        do m = 1, control%markers
            call marker_rng(control%seed, m, g)
            call history(space, plasma, particle, source, control, g, part, place, cells)
            if (control%places) res%place(:, :, m) = place
        end do
        !$omp end do
        !$omp critical
        res%launched = res%launched + part%launched
        res%sputtered = res%sputtered + part%sputtered
        res%roulette = res%roulette + part%roulette
        res%reflected = res%reflected + part%reflected
        res%prompt = res%prompt + part%prompt
        res%penetrated = res%penetrated + part%penetrated
        res%outside = res%outside + part%outside
        res%ends = res%ends + part%ends
        res%tri = res%tri + part%tri
        res%cell = res%cell + part%cell
        res%state = res%state + part%state
        !$omp end critical
        !$omp end parallel
        res%status = MC_OK
    contains
        subroutine empty(r)
            type(mc_result_t), intent(inout) :: r
            integer :: n
            n = 0
            if (present(cells)) n = cells%n
            allocate (r%tri(TRI_N, space%mesh%ntri), r%cell(CELL_N, n), source=0.0_dp)
            allocate (r%state(0:particle%nuclear, merge(n, 0, control%charge_states)), &
                source=0.0_dp)
        end subroutine empty
    end subroutine mc_run

    subroutine history(space, plasma, particle, source, control, g, res, place, cells)
        type(orbit_space_t), intent(in) :: space
        type(mc_plasma_t), intent(in) :: plasma
        type(mc_particle_t), intent(in) :: particle
        class(mc_source_t), intent(in) :: source
        type(mc_control_t), intent(in) :: control
        type(rng_t), intent(inout) :: g
        type(mc_result_t), intent(inout) :: res
        real(dp), intent(out) :: place(3, 2)
        type(edge_cells_t), intent(in), optional :: cells
        type(marker_t), allocatable :: stack(:)
        type(marker_t) :: p
        real(dp) :: weight
        p%o%mass = particle%mass
        call source%launch(g, space, p%o, weight)
        p%w = weight*source%rate/control%markers
        call new_depth(g, p)
        res%launched = res%launched + p%w
        place(:, 1) = p%o%x
        place(:, 2) = 0
        allocate (stack(0))
        do
            call follow(space, plasma, particle, control, source%rate/control%markers, g, p, &
                stack, res, cells)
            if (p%generation == 0 .and. p%t >= control%t_max) place(:, 2) = p%o%x
            if (size(stack) == 0) exit
            p = stack(size(stack))
            stack = stack(:size(stack) - 1)
        end do
    end subroutine history

    subroutine follow(space, plasma, particle, control, unit, g, p, stack, res, cells)
        type(orbit_space_t), intent(in) :: space
        type(mc_plasma_t), intent(in) :: plasma
        type(mc_particle_t), intent(in) :: particle
        type(mc_control_t), intent(in) :: control
        real(dp), intent(in) :: unit
        type(rng_t), intent(inout) :: g
        type(marker_t), intent(inout) :: p
        type(marker_t), allocatable, intent(inout) :: stack(:)
        type(mc_result_t), intent(inout) :: res
        type(edge_cells_t), intent(in), optional :: cells
        real(dp) :: f(BG_NF), hot(BG_NF), df(3, BG_NF), v(3), b(3), dt, used, nu, ionise, recombine, u, &
            speed, before(3), phi, e(3), step, exchange, slope(2), total
        integer :: tri, status, rate_status(2), cell
        logical :: ended, ions, fluid
        type(imp_state_t) :: st
        ions = allocated(plasma%mass)
        f = 0; df = 0; step = huge(1.0_dp)
        do
            if (associated(plasma%bg)) then
                call bg3d_eval(plasma%bg, p%o%x, f, df)
                f(BG_N) = max(f(BG_N), 0.0_dp)
                f(BG_T) = max(f(BG_T), 1e-3_dp*qe)
                if (f(BG_RHO) < 0 .and. p%o%charge > 0 .and. .not. p%crossed) then
                    p%crossed = .true.
                    res%penetrated = res%penetrated + p%w
                end if
                ! electrons and ions follow the potential of the sheath
                if (p%o%motion /= MOVE_CENTRE) then
                    call orbit_sheath(space, p%o%x, phi, e, step)
                    f(BG_N) = f(BG_N)*exp(phi)
                end if
            end if
            call rng_uniform(g, u)
            call orbit_velocity(space, p%o, u, v, b, status)
            if (status /= FIELD_OK) then
                call finish(MC_LOST)
                return
            end if
            speed = norm2(v)
            if (associated(plasma%bg)) then
                if (f(BG_RHO) < -control%core_depth) then
                    call finish(MC_CORE)
                    return
                end if
                if (particle%mass*speed**2/2 < control%thermal_factor*f(BG_T)) then
                    call finish(MC_THERMAL)
                    return
                end if
            end if
            if (p%t >= control%t_max) then
                call finish(MC_TIME)
                return
            end if
            ! length of the step
            ionise = 0; recombine = 0; exchange = 0; rate_status = 0
            if (particle%rates%kind /= RATES_FROZEN) then
                st%n = f(BG_N); st%te = f(BG_T)/qe; st%ti = st%te
                if (associated(plasma%electrons)) then
                    call bg3d_eval(plasma%electrons, p%o%x, hot)
                    st%te = max(hot(BG_T)/qe, 1e-3_dp)
                end if
                call imp_rate_eval(particle%rates, nint(p%o%charge), particle%nuclear, st, &
                    ionise, recombine, rate_status)
            end if
            if (allocated(plasma%atoms) .and. present(cells) .and. p%o%charge > 0) &
                recombine = recombine + captured(nint(p%o%charge), cell_of(cells, p%o%x))
            if (p%o%motion == MOVE_FREE .and. ions) then
                exchange = particle%exchange
                if (allocated(particle%exchange_data)) then
                    call atomic_eval(particle%exchange_data, f(BG_T)/qe, f(BG_N), exchange, &
                        slope(1), slope(2), status)
                    if (status /= ATOMIC_OK) then
                        exchange = 0
                        rate_status(1) = status
                    end if
                end if
                exchange = exchange*f(BG_N)
            end if
            total = ionise + recombine + exchange
            dt = control%step_length/max(speed, tiny(1.0_dp))
            nu = 0
            if (ions .and. p%o%charge > 0) then
                call mc_collide(plasma, particle, p%o%charge, f, df, b, 0.0_dp, g, v, nu)
                if (nu > 0) dt = min(dt, 1/nu)
            end if
            dt = min(control%dt_factor*dt, control%t_max - p%t)
            fluid = particle%d_parallel > 0 .and. p%o%charge > 0
            if (fluid) dt = min(dt, &
                (control%dt_factor*control%step_length)**2/(2*particle%d_parallel))
            if (p%o%motion == MOVE_FREE) dt = min(dt, step/max(speed, tiny(1.0_dp)))
            if (total > 0) dt = min(dt, p%depth/total)
            before = p%o%x
            call rng_uniform(g, u)
            if (fluid) then
                call fluid_step(space, particle%d_parallel*dt, f(BG_U)*dt, g, p%o, tri, status)
                used = dt
            else
                call orbit_move(space, p%o, dt, u, used, tri, status)
            end if
            if (status /= FIELD_OK) then
                call finish(MC_LOST)
                return
            end if
            p%t = p%t + used
            p%depth = p%depth - total*used
            if (any(rate_status /= ATOMIC_OK)) res%outside = res%outside + p%w*used
            ! the time belongs to the middle of the step, an event to its end. The
            ! middle of a long fluid step along a curved line lies off the line.
            cell = 0
            if (present(cells)) then
                if (.not. fluid) before = (before + p%o%x)/2
                cell = cell_of(cells, before)
                if (cell > 0) then
                    res%cell(CELL_NUMBER, cell) = res%cell(CELL_NUMBER, cell) + p%w*used
                    if (control%charge_states) res%state(nint(p%o%charge), cell) = &
                        res%state(nint(p%o%charge), cell) + p%w*used
                end if
                cell = cell_of(cells, p%o%x)
            end if
            if (tri == 0 .and. p%o%charge > 0 .and. used > 0) then
                if (ions .and. .not. particle%d_parallel > 0) then
                    call rng_uniform(g, u)
                    call orbit_velocity(space, p%o, u, v, b, status)
                    before = v
                    if (status == FIELD_OK) call mc_collide(plasma, particle, p%o%charge, f, df, &
                        b, used, g, v, nu)
                    ! a collision turns the velocity, not the particle: the centre
                    ! X = x + m v x B/(Z e B^2) moves, which is classical diffusion
                    if (p%o%motion == MOVE_CENTRE) p%o%x = p%o%x + particle%mass/ &
                        (p%o%charge*qe*dot_product(b, b))*cross(v - before, b)
                    call set_velocity(p%o, v, b)
                    call give(before, v)
                end if
                if (particle%d_perp > 0) &
                    call random_walk(space, particle%d_perp*used, g, p%o, tri)
            end if
            if (tri > 0) then
                call impact(space, particle, control, unit, g, p, tri, f(BG_T)/qe, stack, res, &
                    ended)
                if (ended) return
                cycle
            end if
            if (p%o%motion == MOVE_CENTRE) p%first_orbit = .false.
            if (total > 0 .and. p%depth <= 1e-12_dp) then
                call rng_uniform(g, u)
                call new_depth(g, p)
                u = u*total
                if (p%o%motion == MOVE_FREE .and. u >= ionise) then
                    before = p%o%v
                    call thermal_velocity(g, f, b, particle%mass, p%o%v)
                    call give(before, p%o%v)
                    cycle
                end if
                if (p%o%motion == MOVE_FREE) then
                    if (cell > 0) res%cell(CELL_IONISED, cell) = res%cell(CELL_IONISED, cell) + p%w
                    if (control%until_ionised) then
                        call give(p%o%v, [0.0_dp, 0.0_dp, 0.0_dp])
                        call finish(MC_IONISED)
                        return
                    end if
                end if
                call change_charge(space, g, p, merge(1, -1, u < ionise), status)
                if (status /= FIELD_OK) then
                    call finish(MC_LOST)
                    return
                end if
            end if
        end do
    contains
        ! Momentum along b and energy that the plasma receives when the
        ! velocity changes from v0 to v1.
        subroutine give(v0, v1)
            real(dp), intent(in) :: v0(3), v1(3)
            if (cell == 0) return
            res%cell(CELL_MOMENTUM:CELL_POWER, cell) = res%cell(CELL_MOMENTUM:CELL_POWER, cell) + &
                p%w*particle%mass*[dot_product(v0 - v1, b)/norm2(b), &
                (dot_product(v0, v0) - dot_product(v1, v1))/2]
        end subroutine give

        ! Rate [1/s] at which an ion takes the electron of a hydrogen atom.
        real(dp) function captured(z, k)
            integer, intent(in) :: z, k
            real(dp) :: rate, d(2)
            integer :: outside
            captured = 0
            if (k == 0) return
            rate = 0
            if (allocated(particle%capture)) rate = particle%capture(z)
            if (allocated(particle%capture_data)) then
                call atomic_eval(particle%capture_data(z), f(BG_T)/qe, f(BG_N), rate, d(1), &
                    d(2), outside)
                if (outside /= ATOMIC_OK) then
                    rate = 0
                    rate_status(2) = outside
                end if
            end if
            captured = rate*plasma%atoms(k)
        end function captured

        subroutine finish(kind)
            integer, intent(in) :: kind
            real(dp) :: e
            e = particle%mass*dot_product(p%o%v, p%o%v)/2
            if (p%o%motion == MOVE_CENTRE) e = particle%mass*dot_product(v, v)/2
            res%ends(:, kind) = res%ends(:, kind) + [p%w, p%w*e, p%w**2, (p%w*e)**2]
        end subroutine finish
    end subroutine follow

    !> Velocity change of an ion of the given charge over h in the plasma at
    !> f, df (bg3d_eval) with the field b, and its rate nu [1/s]: friction and
    !> diffusion on electrons and ions of the density n, the temperature T and
    !> the flow along b. h = 0 returns the rate alone.
    subroutine mc_collide(plasma, particle, charge, f, df, b, h, g, v, nu)
        type(mc_plasma_t), intent(in) :: plasma
        type(mc_particle_t), intent(in) :: particle
        real(dp), intent(in) :: charge, f(BG_NF), df(3, BG_NF), b(3), h
        type(rng_t), intent(inout) :: g
        real(dp), intent(inout) :: v(3)
        real(dp), intent(out) :: nu
        real(dp) :: u(3), speed, uh(3), dir(3), grad(3), force(3), push(3), mb, qb, nb, vtb, x, &
            d_drag, d_par, d_perp, gam, spread_par, spread_perp, f0c, ftc, mu, alpha, beta, drag, &
            debye, logarithm, slope
        integer :: k
        nu = 0
        dir = b/norm2(b)
        u = v - f(BG_U)*dir
        speed = max(norm2(u), 1e-3_dp)
        uh = merge(u/speed, dir, norm2(u) >= 1e-3_dp)
        grad = dot_product(df(:, BG_T), dir)*dir
        push = 0; drag = 0; spread_par = 0; spread_perp = 0
        if (.not. f(BG_N) > 0) return
        debye = sqrt(qe**2*f(BG_N)*(1 + sum(plasma%share*plasma%charge**2))/(epsilon0_si*f(BG_T)))
        logarithm = plasma%coulomb_log; slope = 0
        do k = 0, size(plasma%mass)
            if (k == 0) then
                mb = electron_mass; qb = qe; nb = f(BG_N)
            else
                mb = plasma%mass(k); qb = plasma%charge(k)*qe; nb = plasma%share(k)*f(BG_N)
            end if
            vtb = sqrt(2*f(BG_T)/mb)
            x = max(speed/vtb, 1e-8_dp)
            if (.not. plasma%coulomb_log > 0) call coulomb_encounter(charge*qe, qb, particle%mass, &
                mb, speed, vtb, debye, logarithm, slope)
            call impurity_landau_rate(charge*qe, qb, logarithm, nb, epsilon0_si, &
                particle%mass, gam)
            call landau_rates(speed, vtb, particle%mass/mb, gam, d_drag, d_par, d_perp, &
                slope/logarithm)
            drag = drag + d_drag
            spread_par = spread_par + d_par
            spread_perp = spread_perp + d_perp
            if (.not. particle%thermal_force) cycle
            if (k == 0) then
                call impurity_force_coefficients(charge, 1.0_dp, 1.0_dp, mu, alpha, beta)
                push = push + alpha*grad/particle%mass
            else
                ! the friction is the drag above, only the thermal part is taken
                if (x < 0.5_dp) then
                    call impurity_kinetic_force_series(x, nb, f(BG_T), mb, particle%mass, &
                        charge*qe, qb, logarithm, epsilon0_si, f0c, ftc)
                else
                    call impurity_kinetic_force(x, nb, f(BG_T), mb, particle%mass, &
                        charge*qe, qb, logarithm, epsilon0_si, f0c, ftc)
                end if
                call impurity_kinetic_force_vector(u(1)/vtb, u(2)/vtb, u(3)/vtb, grad(1), grad(2), &
                    grad(3), 0.0_dp, ftc, force(1), force(2), force(3))
                push = push + force/particle%mass
            end if
        end do
        ! a particle colder than the plasma is heated over the thermal speed
        nu = norm2(push + drag*uh)/max(speed, sqrt(f(BG_T)/particle%mass)) + &
            (spread_par + 2*spread_perp)/max(speed**2, 3*f(BG_T)/particle%mass)
        if (.not. h > 0) return
        v = v - u
        call landau_kick(push, drag, spread_par, spread_perp, h, g, u)
        v = v + u
    end subroutine mc_collide

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross

    ! Velocity v at the field b, for a guiding centre as u and mu.
    pure subroutine set_velocity(o, v, b)
        type(orbit_t), intent(inout) :: o
        real(dp), intent(in) :: v(3), b(3)
        real(dp) :: bmod
        o%v = v
        if (o%motion /= MOVE_CENTRE) return
        bmod = norm2(b)
        o%u = dot_product(v, b)/bmod
        o%w = o%mass*max(dot_product(v, v) - o%u**2, 0.0_dp)/(2*bmod*o%charge*qe)
    end subroutine set_velocity

    ! Step along the field line of variance 2 D h about the mean way, by RK4
    ! on b/|b|, so that a long step stays on its line. The drift D div b along
    ! b makes it diffusion down the gradient of the density,
    ! div(D b b.grad n), where the field changes its strength.
    subroutine fluid_step(space, dh, way, g, o, tri, status)
        type(orbit_space_t), intent(in) :: space
        real(dp), intent(in) :: dh, way
        type(rng_t), intent(inout) :: g
        type(orbit_t), intent(inout) :: o
        integer, intent(out) :: tri, status
        real(dp), parameter :: bend = 0.1_dp ! largest turn of a piece [rad]
        real(dp) :: k(3, 4), x(3), s, n, fr, a(3)
        integer :: i, pieces
        call rng_normal(g, n)
        tri = 0
        call tensor_divergence(space, o%x, k(:, 1), a, status)
        if (status /= FIELD_OK) return
        s = way + dh*dot_product(a, k(:, 1)) + sqrt(2*dh)*n
        ! a is the curvature of the line. The chord of a long piece would cut
        ! through a wall that the line does not touch.
        pieces = ceiling(max(abs(s)*norm2(a)/bend, 1.0_dp))
        s = s/pieces
        do i = 1, pieces
            if (i > 1) call along(o%x, k(:, 1))
            call along(o%x + s/2*k(:, 1), k(:, 2))
            call along(o%x + s/2*k(:, 2), k(:, 3))
            call along(o%x + s*k(:, 3), k(:, 4))
            x = o%x + s/6*(k(:, 1) + 2*k(:, 2) + 2*k(:, 3) + k(:, 4))
            call mesh_segment_hit(space%mesh, o%x, x, fr, tri)
            if (tri > 0) x = o%x + fr*(x - o%x)
            o%x = x
            if (tri > 0) return
        end do
    contains
        ! beyond the wall the field may end
        subroutine along(y, d)
            real(dp), intent(in) :: y(3)
            real(dp), intent(out) :: d(3)
            integer :: outside
            call space%field%eval(y, d, outside)
            if (outside /= FIELD_OK) d = k(:, 1)
            d = d/norm2(d)
        end subroutine along
    end subroutine fluid_step

    ! Unit vector b along the field and a = div(b b).
    subroutine tensor_divergence(space, x, b, a, status)
        type(orbit_space_t), intent(in) :: space
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), a(3)
        integer, intent(out) :: status
        real(dp) :: j(3, 3)
        a = 0
        call space%field%eval(x, b, status, j)
        if (status /= FIELD_OK) return
        call field_tensor_divergence(b(1), b(2), b(3), j(1, 1), j(1, 2), j(1, 3), j(2, 1), &
            j(2, 2), j(2, 3), j(3, 1), j(3, 2), j(3, 3), a(1), a(2), a(3))
        b = b/norm2(b)
    end subroutine tensor_divergence

    ! Random step of variance 2 D h in each direction across the field, with
    ! the drift -D div(b b) that makes it div(D (1 - b b).grad n).
    subroutine random_walk(space, dh, g, o, tri)
        type(orbit_space_t), intent(in) :: space
        real(dp), intent(in) :: dh
        type(rng_t), intent(inout) :: g
        type(orbit_t), intent(inout) :: o
        integer, intent(out) :: tri
        real(dp) :: b(3), e1(3), e2(3), n(2), x(3), fr, a(3)
        integer :: status
        tri = 0
        call tensor_divergence(space, o%x, b, a, status)
        if (status /= FIELD_OK) return
        call orbit_frame(b, e1, e2)
        call rng_normal(g, n(1))
        call rng_normal(g, n(2))
        x = o%x + sqrt(2*dh)*(n(1)*e1 + n(2)*e2) - dh*a
        call mesh_segment_hit(space%mesh, o%x, x, fr, tri)
        if (tri > 0) x = o%x + fr*(x - o%x)
        o%x = x
    end subroutine random_walk

    ! The velocity stays, and an atom becomes a guiding centre or, near a
    ! wall, a particle on its first gyration.
    subroutine change_charge(space, g, p, change, status)
        type(orbit_space_t), intent(in) :: space
        type(rng_t), intent(inout) :: g
        type(marker_t), intent(inout) :: p
        integer, intent(in) :: change
        integer, intent(out) :: status
        real(dp) :: v(3), b(3), u
        call rng_uniform(g, u)
        call orbit_velocity(space, p%o, u, v, b, status)
        if (status /= FIELD_OK) return
        if (p%o%motion == MOVE_FREE) then
            p%o%charge = 1
            p%o%turn = 0
            p%first_orbit = .true.
            if (space%gyro) then
                p%o%motion = MOVE_FULL
            else
                call orbit_centre(space, p%o, status)
            end if
            return
        end if
        p%o%charge = p%o%charge + change
        if (p%o%charge > 0) then
            call set_velocity(p%o, v, b)
        else
            p%o%v = v
            p%o%motion = MOVE_FREE
        end if
    end subroutine change_charge

    subroutine impact(space, particle, control, unit, g, p, tri, te, stack, res, ended)
        type(orbit_space_t), intent(in) :: space
        type(mc_particle_t), intent(in) :: particle
        type(mc_control_t), intent(in) :: control
        real(dp), intent(in) :: unit, te
        type(rng_t), intent(inout) :: g
        type(marker_t), intent(inout) :: p
        integer, intent(in) :: tri
        type(marker_t), allocatable, intent(inout) :: stack(:)
        type(mc_result_t), intent(inout) :: res
        logical, intent(out) :: ended
        type(marker_t) :: child
        real(dp) :: v(3), b(3), u, e, cosine, side, r_n, r_e, y, wc, emax, ec
        integer :: status, tag
        ended = .true.
        call rng_uniform(g, u)
        call orbit_velocity(space, p%o, u, v, b, status)
        associate (normal => space%mesh%normal(:, tri))
            cosine = dot_product(v, normal)/max(norm2(v), tiny(1.0_dp))
        end associate
        ! the plasma is on the side the particle came from
        side = -sign(1.0_dp, cosine)
        e = particle%mass*dot_product(v, v)/(2*qe)
        if (.not. space%sheath_drop > 0) e = e + p%o%charge*particle%sheath_drop*te
        r_n = 0; r_e = 0; y = 0
        tag = space%mesh%tag(tri)
        if (allocated(particle%wall)) call wall_response(particle%wall(tag), e, &
            r_n, r_e, y, status, acos(min(abs(cosine), 1.0_dp))*180/pi)
        res%tri(:TRI_ELECTRON, tri) = res%tri(:TRI_ELECTRON, tri) + &
            p%w*[1.0_dp, e*qe, side*abs(cosine), y, 2*te*qe*p%o%charge]
        res%tri(TRI_COUNT2:, tri) = res%tri(TRI_COUNT2:, tri) + [p%w, p%w*e*qe]**2
        if (p%first_orbit) res%prompt = res%prompt + p%w
        if (y > 0) then
            if (particle%wall(tag)%self) call sputter()
        end if
        call rng_uniform(g, u)
        if (u < r_n) then
            res%reflected = res%reflected + p%w
            call leave(p, e*r_e/r_n)
            ended = .false.
            return
        end if
        if (particle%recycling > 0) then
            call rng_uniform(g, u)
            ended = u >= particle%recycling
        end if
        if (.not. ended) then
            call leave(p, particle%release_energy)
        else
            res%tri(TRI_DEPOSIT, tri) = res%tri(TRI_DEPOSIT, tri) + p%w
        end if
    contains
        ! Atoms of the wall, light ones by Russian roulette.
        subroutine sputter()
            wc = p%w*y
            res%sputtered = res%sputtered + wc
            if (p%generation >= control%max_generation) then
                res%roulette = res%roulette - wc
                return
            end if
            if (wc < control%weight_floor*unit) then
                call rng_uniform(g, u)
                if (u*control%weight_floor*unit > wc) then
                    res%roulette = res%roulette - wc
                    return
                end if
                res%roulette = res%roulette + control%weight_floor*unit - wc
                wc = control%weight_floor*unit
            end if
            associate (wall => particle%wall(tag))
                emax = emission_energy_max(particle%mass/amu_si, wall%m_wall, wall%e_bind, e, &
                    .true.)
                call sample_thompson(g, emax, wall%e_bind, ec)
            end associate
            child = p
            child%w = wc
            child%generation = p%generation + 1
            child%crossed = .false.
            call leave(child, ec)
            stack = [stack, child]
        end subroutine sputter

        subroutine leave(q, energy)
            type(marker_t), intent(inout) :: q
            real(dp), intent(in) :: energy
            call leave_wall(g, space%mesh%normal(:, tri)*side, energy, q%o)
            q%first_orbit = .false.
            call new_depth(g, q)
        end subroutine leave
    end subroutine impact

    ! Atom of the energy [eV] leaving the wall at o%x with a cosine
    ! distribution about the normal into the plasma.
    subroutine leave_wall(g, normal, energy, o)
        type(rng_t), intent(inout) :: g
        real(dp), intent(in) :: normal(3), energy
        type(orbit_t), intent(inout) :: o
        real(dp) :: d(3), e1(3), e2(3)
        call sample_cosine(g, d)
        call orbit_frame(normal, e1, e2)
        o%v = sqrt(2*energy*qe/o%mass)*(d(1)*e1 + d(2)*e2 + d(3)*normal)
        ! off the triangle, so that the next step does not hit it again
        o%x = o%x + 1e-7_dp*normal
        o%charge = 0
        o%motion = MOVE_FREE
    end subroutine leave_wall

    subroutine new_depth(g, p)
        type(rng_t), intent(inout) :: g
        type(marker_t), intent(inout) :: p
        real(dp) :: u
        call rng_uniform(g, u)
        call exponential_depth(u, p%depth)
    end subroutine new_depth

    subroutine volume_launch(self, g, space, o, weight)
        class(mc_volume_source_t), intent(in) :: self
        type(rng_t), intent(inout) :: g
        type(orbit_space_t), intent(in) :: space
        type(orbit_t), intent(inout) :: o
        real(dp), intent(out) :: weight
        real(dp) :: u
        integer :: status, k
        weight = 1
        call rng_uniform(g, u)
        ! a cell may be cut by the wall
        do k = 1, 1000
            call cells_draw(self%cells, pick(self%cdf, u), g, o%x)
            if (mesh_inside(space%mesh, o%x)) exit
        end do
        call birth(space, g, self%energy, self%charge, o)
        if (o%motion == MOVE_CENTRE) call orbit_centre(space, o, status)
    end subroutine volume_launch

    subroutine point_launch(self, g, space, o, weight)
        class(mc_point_source_t), intent(in) :: self
        type(rng_t), intent(inout) :: g
        type(orbit_space_t), intent(in) :: space
        type(orbit_t), intent(inout) :: o
        real(dp), intent(out) :: weight
        real(dp) :: u, b(3)
        integer :: status
        weight = 1
        call rng_uniform(g, u)
        o%x = self%x(:, pick(self%cdf, u))
        call birth(space, g, self%energy, self%charge, o)
        if (o%motion /= MOVE_CENTRE) return
        call space%field%eval(o%x, b, status)
        if (status == FIELD_OK) call set_velocity(o, o%v, b)
    end subroutine point_launch

    ! Isotropic velocity of a particle at o%x for the energy, 0: Maxwellian.
    subroutine birth(space, g, energy, charge, o)
        type(orbit_space_t), intent(in) :: space
        type(rng_t), intent(inout) :: g
        real(dp), intent(in) :: energy, charge
        type(orbit_t), intent(inout) :: o
        real(dp) :: u, u2, d(3)
        call rng_uniform(g, u)
        call rng_uniform(g, u2)
        call polar_direction(2*u - 1, u2, d(1), d(2), d(3))
        o%v = sqrt(2*energy/o%mass)*d
        o%charge = charge
        if (.not. energy > 0 .and. associated(space%bg)) call maxwellian(space, g, o)
        o%motion = merge(MOVE_CENTRE, MOVE_FREE, o%charge > 0)
    end subroutine birth

    subroutine maxwellian(space, g, o)
        type(orbit_space_t), intent(in) :: space
        type(rng_t), intent(inout) :: g
        type(orbit_t), intent(inout) :: o
        real(dp) :: f(BG_NF), b(3)
        integer :: status
        call bg3d_eval(space%bg, o%x, f)
        call space%field%eval(o%x, b, status)
        if (status == FIELD_OK) call thermal_velocity(g, f, b, o%mass, o%v)
    end subroutine maxwellian

    ! Velocity of an ion of the plasma.
    subroutine thermal_velocity(g, f, b, mass, v)
        type(rng_t), intent(inout) :: g
        real(dp), intent(in) :: f(BG_NF), b(3), mass
        real(dp), intent(out) :: v(3)
        integer :: k
        do k = 1, 3
            call rng_normal(g, v(k))
        end do
        v = sqrt(max(f(BG_T), 0.0_dp)/mass)*v + f(BG_U)*b/norm2(b)
    end subroutine thermal_velocity

    !> Source of the births per volume and time emission(:) [m^-3 s^-1] in
    !> the cells.
    subroutine mc_volume_source(source, cells, emission, energy, charge)
        type(mc_volume_source_t), intent(out) :: source
        type(edge_cells_t), intent(in) :: cells
        real(dp), intent(in) :: emission(:), energy, charge
        real(dp) :: total
        integer :: k
        source%cells = cells
        source%energy = energy
        source%charge = charge
        allocate (source%cdf(cells%n))
        total = 0
        do k = 1, cells%n
            total = total + emission(k)*cell_volume(cells, k)
            source%cdf(k) = total
        end do
        source%rate = total
        if (total > 0) source%cdf = source%cdf/total
    end subroutine mc_volume_source

    !> Source of the wall atoms that the particles of the runs res sputtered,
    !> for the masses m1 [amu] of the particles of each run and m2 of the
    !> wall. The largest energy of an atom follows from the mean energy of
    !> the impacts.
    subroutine mc_wall_source(source, res, m1, m2, e_bind)
        type(mc_wall_source_t), intent(out) :: source
        type(mc_result_t), intent(in) :: res(:)
        real(dp), intent(in) :: m1(:), m2, e_bind
        real(dp) :: total
        integer :: t, k, n, c
        n = size(res(1)%tri, 2)
        allocate (source%cdf(n*size(res)), source%side(n*size(res)), source%emax(n*size(res)))
        source%e_bind = e_bind
        total = 0
        do c = 1, size(res)
            associate (tri => res(c)%tri)
                do t = 1, n
                    k = t + n*(c - 1)
                    total = total + tri(TRI_YIELD, t)
                    source%cdf(k) = total
                    source%side(k) = sign(1.0_dp, tri(TRI_COS, t))
                    source%emax(k) = max(emission_energy_max(m1(c), m2, e_bind, &
                        tri(TRI_ENERGY, t)/max(qe*tri(TRI_COUNT, t), tiny(1.0_dp)), .false.), &
                        0.0_dp)
                end do
            end associate
        end do
        source%rate = total
        if (total > 0) source%cdf = source%cdf/total
    end subroutine mc_wall_source

    subroutine wall_launch(self, g, space, o, weight)
        class(mc_wall_source_t), intent(in) :: self
        type(rng_t), intent(inout) :: g
        type(orbit_space_t), intent(in) :: space
        type(orbit_t), intent(inout) :: o
        real(dp), intent(out) :: weight
        real(dp) :: e
        integer :: k
        weight = 1
        call wall_point(self%cdf, space%mesh, g, k, o%x)
        call sample_thompson(g, self%emax(k), self%e_bind, e)
        call leave_wall(g, space%mesh%normal(:, mod(k - 1, space%mesh%ntri) + 1)*self%side(k), &
            e, o)
    end subroutine wall_launch

    ! Entry k of the shares cdf and a point x on its triangle.
    subroutine wall_point(cdf, mesh, g, k, x)
        real(dp), intent(in) :: cdf(:)
        type(edge_mesh_t), intent(in) :: mesh
        type(rng_t), intent(inout) :: g
        integer, intent(out) :: k
        real(dp), intent(out) :: x(3)
        real(dp) :: u, a
        call rng_uniform(g, u)
        k = pick(cdf, u)
        call rng_uniform(g, u)
        call rng_uniform(g, a)
        ! uniform over the triangle
        if (u + a > 1) then
            u = 1 - u; a = 1 - a
        end if
        associate (v => mesh%v(:, :, mod(k - 1, mesh%ntri) + 1))
            x = v(:, 1) + u*(v(:, 2) - v(:, 1)) + a*(v(:, 3) - v(:, 1))
        end associate
    end subroutine wall_point

    !> Source of hydrogen atoms from the ions of the run res on the walls
    !> wall(tag), of which the share recycling comes back.
    subroutine mc_recycling_source(source, mesh, res, wall, recycling, e_slow)
        type(mc_recycling_source_t), intent(out) :: source
        type(edge_mesh_t), intent(in) :: mesh
        type(mc_result_t), intent(in) :: res
        type(imp_wall_t), intent(in) :: wall(:)
        real(dp), intent(in) :: recycling, e_slow
        real(dp) :: e, r_n, r_e, y
        integer :: t, status
        allocate (source%cdf(mesh%ntri), source%side(mesh%ntri), source%fast(mesh%ntri), &
            source%e_fast(mesh%ntri), source=0.0_dp)
        source%e_slow = e_slow
        do t = 1, mesh%ntri
            source%rate = source%rate + res%tri(TRI_COUNT, t)
            source%cdf(t) = source%rate
            source%side(t) = sign(1.0_dp, res%tri(TRI_COS, t))
            if (.not. res%tri(TRI_COUNT, t) > 0) cycle
            e = res%tri(TRI_ENERGY, t)/(res%tri(TRI_COUNT, t)*qe)
            call wall_response(wall(mesh%tag(t)), e, r_n, r_e, y, status)
            source%fast(t) = min(r_n/recycling, 1.0_dp)
            if (r_n > 0) source%e_fast(t) = e*r_e/r_n
        end do
        if (source%rate > 0) source%cdf = source%cdf/source%rate
        source%rate = source%rate*recycling
    end subroutine mc_recycling_source

    subroutine recycling_launch(self, g, space, o, weight)
        class(mc_recycling_source_t), intent(in) :: self
        type(rng_t), intent(inout) :: g
        type(orbit_space_t), intent(in) :: space
        type(orbit_t), intent(inout) :: o
        real(dp), intent(out) :: weight
        real(dp) :: u
        integer :: t
        weight = 1
        call wall_point(self%cdf, space%mesh, g, t, o%x)
        call rng_uniform(g, u)
        call leave_wall(g, space%mesh%normal(:, t)*self%side(t), &
            merge(self%e_fast(t), self%e_slow, u < self%fast(t)), o)
    end subroutine recycling_launch

    ! First entry of the cumulative distribution that is not below u.
    pure integer function pick(cdf, u) result(hi)
        real(dp), intent(in) :: cdf(:), u
        integer :: lo, mid
        lo = 0; hi = size(cdf)
        do while (hi - lo > 1)
            mid = (lo + hi)/2
            if (cdf(mid) > u) then
                hi = mid
            else
                lo = mid
            end if
        end do
    end function pick
end module milca_plasma_mc
