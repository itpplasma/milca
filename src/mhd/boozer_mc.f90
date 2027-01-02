!> Fast ions in the confined plasma, followed in Boozer angles
!> (docs/wall-loads.md, "Confined region").
!>
!> The guiding centre needs |B|, the radial covariant component B_r and the
!> profiles iota, G and I only (boozer_rates), r = sqrt(s). |B| and B_r/r are one
!> tensor B-spline over (r, theta, zeta). Rows beyond the axis, the values at
!> (r, theta + pi), keep them smooth there, and the orbit is stepped in
!> r cos(theta), r sin(theta) with Dormand and Prince's 5(4) pair at a given
!> error per step. Each thread evaluates the field for a set of markers
!> together. A marker that crosses s = 1 is lost. All output times follow from
!> one run, which keeps the time and the energy at the end of each marker.
!>
!> A tally (boozer_mc_tally_t) sums what the markers do in shells of r and bins of
!> their age (docs/fast-ions.md): time, pressure, current and reactions of every step,
!> energy given to electrons and ions in every collision, and the ends. Energy and
!> number of the births are found again in it to rounding.
module milca_boozer_mc
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use fortnum_ode_rk54_device, only: rk54_state4_t, rk54_controls4_t, rk54_initialize4, &
        rk54_request4, rk54_supply4, RK54_DORMAND_PRINCE_TUNED, RK54_ACCEPTED, RK54_REJECTED
    use fortnum_rng, only: rng_t, rng_uniform, rng_normal
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval, tensor_bspline_eval_grad
    use milca_boozer_orbit_leaves, only: boozer_rates
    use milca_boozer_mc_collide, only: collide_rates, collide_step
    use milca_edge_impurity_mc, only: marker_rng
    use milca_fast_ions, only: REACTION_CHANNELS
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field
    use milca_neutral_beam_leaves, only: beam_exchange
    use milca_plasma_mc, only: mc_plasma_t, mc_particle_t
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: boozer_mc_field_t, boozer_mc_field, boozer_mc_profiles, boozer_mc_control_t, &
        boozer_mc_end_t, boozer_mc_run, boozer_mc_loss, boozer_mc_drift, boozer_mc_tally_t, &
        boozer_mc_exchange_t, boozer_mc_outside_t, boozer_mc_scatter_t, boozer_mc_births, boozer_mc_tally_start, &
        boozer_mc_state_t, boozer_mc_finish, &
        boozer_mc_tally_end, boozer_mc_tally_away, boozer_mc_swap, boozer_mc_away
    integer, parameter, public :: BOOZER_MC_OK = 0, BOOZER_MC_BAD_INPUT = 1, BOOZER_MC_CHART = 2, &
        BOOZER_MC_STEP = 3
    integer, parameter, public :: END_TIME = 1, END_THERMAL = 2, END_LOST = 3, &
        END_EXCHANGE = 4
    !> Tally per shell: number of ions, m v_par^2, m v_perp^2/2 [J], Z e v_par B [A m T], power to
    !> electrons and ions, energy and number of the ions that join the plasma, and after
    !> TALLY_REACTION the reactions per channel
    integer, parameter, public :: TALLY_NUMBER = 1, TALLY_PARALLEL = 2, TALLY_PERPENDICULAR = 3, &
        TALLY_CURRENT = 4, TALLY_ELECTRONS = 5, TALLY_IONS = 6, TALLY_THERMAL = 7, &
        TALLY_JOINED = 8, TALLY_REACTION = 8, TALLY_N = TALLY_REACTION + REACTION_CHANNELS
    !> Losses in the tally: on the first orbit, later, as atoms
    integer, parameter, public :: TALLY_PROMPT = 1, TALLY_ORBIT = 2, TALLY_EXCHANGE = 3
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> The field closer to the axis than r = axis is that at r = axis, so that
    !> the interpolation error is never divided by a smaller radius.
    !> markers advanced together, degree of the spline, rows beyond the axis
    integer, parameter :: lanes = 32, degree = 5, beyond = 6
    real(dp), parameter, public :: boozer_mc_axis = 1e-3_dp
    real(dp), parameter :: axis = boozer_mc_axis, core = 0.05_dp
    !> longest step over the length in which |B| changes by its variation
    real(dp), parameter, public :: boozer_mc_longest = 1
    real(dp), parameter :: longest = boozer_mc_longest
    !> lowest temperature of the plasma [J]
    real(dp), parameter, public :: COLDEST = 1e-3_dp*qe
    !> energy [keV] of an ion per mass number over the square of its speed
    real(dp), parameter, public :: boozer_mc_kev_per_u = 1.66053906892e-27_dp/(2.0e3_dp*qe)

    type :: boozer_mc_field_t
        integer :: nfp = 1
        !> d psi/ds [Wb/rad], rate of change of |B| along the field [1/m]
        real(dp) :: psi_s = 0, variation = 0
        !> largest deviation of the covariant components from G and I, over G
        real(dp) :: deviation = 0
        real(dp), allocatable :: r(:)
        type(tensor_bspline_t) :: b
        !> iota and G [T m], and I over s
        type(cubic_spline_t) :: flux, current
        !> both in cell c of the radius, (c - 3/2) h <= r <= (c - 1/2) h: iota, G and I as powers of
        !> (s - low)/width, which the orbits take without a search. Quantity, power, cell
        real(dp), allocatable :: surfaces(:, :, :), low(:), width(:)
        !> smallest |B| and dV/ds up to a factor at r
        real(dp), allocatable :: weakest(:), density(:)
        !> electron density [m^-3], temperatures of electrons and ions [J] and births over r
        logical :: plasma = .false.
        real(dp), allocatable :: profile(:, :)
        real(dp), allocatable :: births(:)
    end type

    type :: boozer_mc_control_t
        integer :: markers = 1000
        integer(int64) :: seed = 1
        !> error per step in r and the angles, end of the run [s], energy of a
        !> thermal particle over T
        real(dp) :: tolerance = 1e-6_dp, t_max = 1, thermal_factor = 1.5_dp
        logical :: collisions = .true.
        !> s at which a marker is lost
        real(dp) :: edge = 1
        !> mean steps of the orbit between collisions, at most, and longest share of the collision time
        integer :: collision_steps = 32
        real(dp) :: collision_share = 2e-3_dp
        !> 'adaptive' or 'midpoint' (milca_boozer_mc_midpoint, without collisions), length of a
        !> step of the midpoint rule along the field [m], and the relative error of the energy, rms
        !> over the ions, from which it is chosen if it is 0
        character(16) :: integrator = 'adaptive'
        real(dp) :: step_length = 0, energy_error = 1e-3_dp
    end type

    type :: boozer_mc_end_t
        integer :: kind = 0
        !> time [s], energy at the end and at birth [J], s, pitch and |B| at birth
        real(dp) :: t = 0, energy = 0, born = 0, s = 0, pitch = 0, b = 0
        !> s and Boozer angles at the end
        real(dp) :: s_end = 0, theta = 0, zeta = 0
        !> ions per second, and lost before the first orbit was complete: once around the axis
        !> or two turning points
        real(dp) :: weight = 1
        logical :: prompt = .false.
    end type

    !> Sums over the markers, weights in ions per second. The ends of a run with other numbers of
    !> shells, ages and batches need a new one (boozer_mc_run allocates the sums).
    type :: boozer_mc_tally_t
        !> shells of equal width in r, and groups of markers for the statistical error
        integer :: shells = 20, batches = 16
        !> edges [s] of the bins of the age from 0 to the end of the run
        real(dp), allocatable :: age(:)
        !> n_t <sigma v> [1/s] per channel and shell at the energies exp(lowest + spacing (i - 1))
        !> [J], not computed if not allocated
        real(dp), allocatable :: rate(:, :, :)
        real(dp) :: lowest = 0, spacing = 1
        !> charge number of the ions, set by boozer_mc_run
        real(dp) :: charge = 1
        !> (TALLY_N, shell, age, batch); number [1/s] and energy [W] of the losses
        !> (2, TALLY_PROMPT .. TALLY_EXCHANGE, age, batch), and of the ions alive at the edges
        !> of the ages (2, edge, batch)
        real(dp), allocatable :: shell(:, :, :, :), lost(:, :, :, :), alive(:, :, :)
    end type

    !> Ion number marker on its way, between two steps: y and w = mu/(Z e), speed, time, next step h and
    !> error of the last one, angle around the axis and turning points, optical depth up to the next
    !> charge exchange, its group of collisions (due, left, allowed and pause of follow), random
    !> numbers, steps so far, and whether the last one was rejected.
    type :: boozer_mc_state_t
        integer :: marker = 0, turns = 0, steps = 0
        real(dp) :: y(4), w, speed, t, h, error, swept, depth, due, left, allowed, pause
        logical :: rejected = .false.
        type(rng_t) :: random
    end type

    !> Atoms of hydrogen at rest, of which an ion of hydrogen takes the electron, with the density
    !> atoms [m^-3] at equal distances of r from 0 to 1, exponential between them.
    type, abstract :: boozer_mc_exchange_t
        real(dp), allocatable :: atoms(:)
    contains
        procedure :: rate => exchange_rate
        procedure(exchange_flight), deferred :: flight
    end type

    !> Classical diffusion: a collision leaves the ion at its place, so its centre moves. The steps are
    !> summed up until they are worth an evaluation of the chart.
    type, abstract :: boozer_mc_scatter_t
        !> rms length of a step in each of the two directions across the field [m]
        real(dp) :: reach = 0
    contains
        procedure(scatter_move), deferred :: move
    end type

    !> Space around the plasma, for ions that cross the edge or whose ring of gyration touches the wall
    !> from inside of the plasma
    type, abstract :: boozer_mc_outside_t
        !> Least radius r from which a ring reaches the wall, 1 if none does. gap: distance [m] of the wall
        !> at equal steps of r from reach to 1, of theta and of zeta around the torus, with its error.
        real(dp) :: reach = 1, error = 0
        real(dp), allocatable :: gap(:, :, :)
    contains
        procedure :: touches => outside_touches
        procedure(outside_flight), deferred :: flight
    end type

    abstract interface
        !> place = (r cos(theta), r sin(theta), zeta) after the step [m] in two directions across the
        !> field, or on the edge if it leads out of the plasma.
        subroutine scatter_move(self, place, step, out)
            import :: boozer_mc_scatter_t, dp
            class(boozer_mc_scatter_t), intent(in) :: self
            real(dp), intent(inout) :: place(3)
            real(dp), intent(in) :: step(2)
            logical, intent(out) :: out
        end subroutine scatter_move

        !> From place = (r cos(theta), r sin(theta), zeta) at the edge with the parallel velocity along
        !> [m/s] and w = mu/(Z e) at the time t to where the ion enters the plasma again, or lost.
        subroutine outside_flight(self, marker, place, along, w, speed, t, g, lost)
            import :: boozer_mc_outside_t, rng_t, dp
            class(boozer_mc_outside_t), intent(in) :: self
            integer, intent(in) :: marker
            real(dp), intent(inout) :: place(3), along, t
            real(dp), intent(in) :: w, speed
            type(rng_t), intent(inout) :: g
            logical, intent(out) :: lost
        end subroutine outside_flight

        !> Way of the atom from the ion of the marker with the guiding centre place = (r cos(theta),
        !> r sin(theta), zeta) and the pitch v_par/v to where it is an ion again, or lost.
        subroutine exchange_flight(self, marker, place, speed, pitch, g, lost)
            import :: boozer_mc_exchange_t, rng_t, dp
            class(boozer_mc_exchange_t), intent(in) :: self
            integer, intent(in) :: marker
            real(dp), intent(inout) :: place(3), pitch
            real(dp), intent(in) :: speed
            type(rng_t), intent(inout) :: g
            logical, intent(out) :: lost
        end subroutine exchange_flight
    end interface
contains

    !> Rate [1/s] at r for an ion of the given speed
    real(dp) function exchange_rate(self, r, speed)
        class(boozer_mc_exchange_t), intent(in) :: self
        real(dp), intent(in) :: r, speed
        real(dp) :: x, sigma
        integer :: k
        x = min(max(r, 0.0_dp), 1.0_dp)*(size(self%atoms) - 1)
        k = min(int(x) + 1, size(self%atoms) - 1)
        x = x - k + 1
        call beam_exchange(boozer_mc_kev_per_u*speed**2, sigma)
        exchange_rate = self%atoms(k)**(1 - x)*self%atoms(k + 1)**x*sigma*1.0e-20_dp*speed
    end function exchange_rate

    !> Table of a chart in Boozer angles, the field in units of unit [T], on
    !> n(1) radii, n(2) and n(3) angles in one field period. Without radial the
    !> component B_r is left out, as in codes with B = I grad theta + G grad zeta.
    !> strength, |B| [T] at the same places, replaces that of the chart. A field whose
    !> deviation is above limit has no Boozer angles and is refused.
    subroutine boozer_mc_field(f, chart, nfp, unit, n, status, radial, strength, &
            limit)
        type(boozer_mc_field_t), intent(out) :: f
        class(flux_equilibrium_t), intent(in) :: chart
        integer, intent(in) :: nfp, n(3)
        real(dp), intent(in) :: unit
        integer, intent(out) :: status
        logical, intent(in), optional :: radial
        real(dp), intent(in), optional :: strength(:, :, :), limit
        real(dp), allocatable :: b(:, :, :, :), y(:, :, :, :), g(:, :), i(:, :), profile(:, :), &
            r(:), psi(:), theta(:), zeta(:), df(:, :, :), value(:, :), x(:, :)
        real(dp) :: field(3), change, deviation, most
        type(flux_point_t) :: e
        type(fortnum_status_t) :: fs
        integer :: j, k, l, m
        status = BOOZER_MC_BAD_INPUT
        if (nfp < 1 .or. minval(n) <= 2*beyond .or. mod(n(2), 2) /= 0) return
        f%nfp = nfp
        f%r = [((2*j - 1.0_dp)/(2*n(1) - 1), j=1, n(1))]
        theta = [(2*pi*(j - 1)/n(2), j=1, n(2))]
        zeta = [(2*pi*(j - 1)/(n(3)*nfp), j=1, n(3))]
        allocate (b(2, n(1), n(2), n(3)), g(n(2), n(3)), i(n(2), n(3)), profile(n(1), 3), &
            psi(n(1)), f%weakest(n(1)), f%density(n(1)))
        deviation = 0
        !$omp parallel do schedule(dynamic) private(k, l, e, field, g, i) &
        !$omp& reduction(max: deviation)
        do j = 1, n(1)
            do l = 1, n(3)
                do k = 1, n(2)
                    call chart%evaluate(f%r(j), theta(k), zeta(l), e)
                    field = flux_field(e)*unit
                    b(:, j, k, l) = [norm2(field), dot_product(field, e%xu(:, 1))/f%r(j)]
                    i(k, l) = dot_product(field, e%xu(:, 2))
                    g(k, l) = dot_product(field, e%xu(:, 3))
                end do
            end do
            profile(j, :) = [e%iota, sum(g)/size(g), sum(i)/size(i)]
            deviation = max(deviation, maxval(abs(g - profile(j, 2)))/abs(profile(j, 2)), &
                maxval(abs(i - profile(j, 3)))/abs(profile(j, 2)))
            psi(j) = e%psi1*unit/(2*f%r(j))
            f%weakest(j) = minval(b(1, j, :, :))
            f%density(j) = abs(profile(j, 2) + profile(j, 1)*profile(j, 3))* &
                sum(1/b(1, j, :, :)**2)/(n(2)*n(3))
        end do
        !$omp end parallel do
        f%deviation = deviation
        if (present(radial)) then
            if (.not. radial) b(2, :, :, :) = 0
        end if
        if (present(strength)) then
            if (any(shape(strength) /= n)) return
            b(1, :, :, :) = strength
        end if
        most = 0.02_dp
        if (present(limit)) most = limit
        status = BOOZER_MC_CHART
        if (.not. all(b(1, :, :, :) > 0) .or. f%deviation > most) return
        f%psi_s = psi(n(1))
        ! r^2 is the toroidal flux up to the error of the chart, 4e-5 from a G-EQDSK file
        if (maxval(abs(psi - f%psi_s)) > 2.0e-4_dp*abs(f%psi_s)) return
        call regular_core(f%r, b(1, :, :, :))
        call regular_core(f%r, b(2, :, :, :))
        allocate (y(2, 1 - beyond:n(1), n(2), n(3)))
        y(:, 1:, :, :) = b
        do j = 1, beyond
            y(:, 1 - j, :, :) = cshift(b(:, j, :, :), n(2)/2, dim=2)
        end do
        r = [((2*j - 1.0_dp)/(2*n(1) - 1), j=1 - beyond, n(1))]
        call tensor_bspline_init(f%b, r, theta, zeta, y, degree, [.false., .true., .true.], &
            [0.0_dp, 2*pi, 2*pi/nfp], fs)
        if (fs%code /= FORTNUM_OK) return
        ! no current within the axis: I(0) = 0, which I/r in the drift needs
        call cubic_spline_init([0.0_dp, f%r**2], reshape([0.0_dp, profile(:, 3)], [n(1) + 1, 1]), &
            f%current, m)
        if (m /= 0) return
        call cubic_spline_init(f%r**2, profile(:, :2), f%flux, m)
        if (m /= 0) return
        call surface_cells(f)
        ! root mean square of the change along the field over that of |B|
        allocate (x(3, n(2)*n(3)), value(2, n(2)*n(3)), df(3, 2, n(2)*n(3)))
        do j = n(1)/4, n(1), max(n(1)/8, 1)
            do l = 1, n(3)
                do k = 1, n(2)
                    x(:, k + n(2)*(l - 1)) = [f%r(j), theta(k), zeta(l)]
                end do
            end do
            call tensor_bspline_eval_grad(f%b, x, value, df, fs)
            change = norm2(value(1, :)*(profile(j, 1)*df(2, 1, :) + df(3, 1, :)))/ &
                abs(profile(j, 2) + profile(j, 1)*profile(j, 3))
            f%variation = max(f%variation, &
                change/norm2(value(1, :) - sum(value(1, :))/size(value, 2)))
        end do
        status = BOOZER_MC_OK
    end subroutine boozer_mc_field

    !> flux and current of f as powers of s in each cell of the radius.
    subroutine surface_cells(f)
        type(boozer_mc_field_t), intent(inout) :: f
        real(dp) :: ends(3, 2), slopes(3, 2)
        integer :: c, k
        f%low = [0.0_dp, f%r(:size(f%r) - 1)**2]
        f%width = f%r**2 - f%low
        allocate (f%surfaces(3, 0:3, size(f%r)))
        do c = 1, size(f%r)
            do k = 1, 2
                associate (s => f%low(c) + (k - 1)*f%width(c))
                    call cubic_spline_eval(f%flux, s, ends(:2, k), slopes(:2, k))
                    call cubic_spline_eval(f%current, s, ends(3:, k), slopes(3:, k))
                end associate
            end do
            slopes = slopes*f%width(c)
            f%surfaces(:, 0, c) = ends(:, 1)
            f%surfaces(:, 1, c) = slopes(:, 1)
            f%surfaces(:, 2, c) = 3*(ends(:, 2) - ends(:, 1)) - 2*slopes(:, 1) - slopes(:, 2)
            f%surfaces(:, 3, c) = 2*(ends(:, 1) - ends(:, 2)) + slopes(:, 1) + slopes(:, 2)
        end do
    end subroutine surface_cells

    !> Below s = core the harmonics m of q = |B| or B_r/r in theta are r^m times a
    !> cubic in s fitted to the radii outside, as libneo does for the harmonics of an
    !> equilibrium file (s_to_rho_polyfit). |B| and B_r dr are regular at the axis
    !> only in this form, and the innermost surfaces of a file are noisy.
    subroutine regular_core(r, q)
        real(dp), intent(in) :: r(:)
        real(dp), intent(inout) :: q(:, :, :)
        integer, parameter :: degree = 3, window = 2*(degree + 1) + 2
        real(dp) :: v(window, 0:degree), tri(0:degree, 0:degree), x(size(r)), h(size(q, 2)), &
            c(0:degree)
        real(dp), allocatable :: inner(:, :, :)
        integer :: first, nt, m, part, j, k, l
        first = findloc(r**2 >= core, .true., 1)
        if (first == 1 .or. first + window - 1 > size(r)) return
        nt = size(q, 2)
        x = r**2/r(first)**2 - 1
        ! orthonormal columns of the powers of x on the window
        do j = 0, degree
            v(:, j) = x(first:first + window - 1)**j
            do k = 0, j - 1
                tri(k, j) = dot_product(v(:, k), v(:, j))
                v(:, j) = v(:, j) - tri(k, j)*v(:, k)
            end do
            tri(j, j) = norm2(v(:, j))
            v(:, j) = v(:, j)/tri(j, j)
        end do
        allocate (inner(first - 1, nt, size(q, 3)), source=0.0_dp)
        !$omp parallel do private(m, part, h, c, j, k)
        do l = 1, size(q, 3)
            do m = 0, nt/2 - 1
                do part = 0, merge(0, 1, m == 0)
                    h = [(cos(m*2*pi*(j - 1)/nt - part*pi/2), j=1, nt)]
                    c = merge(1, 2, m == 0)/real(nt, dp)*matmul(matmul(q(first:first + window - 1, &
                        :, l), h)*(r(first)/r(first:first + window - 1))**m, v)
                    do j = degree, 0, -1
                        c(j) = (c(j) - dot_product(tri(j, j + 1:), c(j + 1:)))/tri(j, j)
                    end do
                    do k = 1, first - 1
                        inner(k, :, l) = inner(k, :, l) + (r(k)/r(first))**m* &
                            (c(0) + x(k)*(c(1) + x(k)*(c(2) + x(k)*c(3))))*h
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        q(:first - 1, :, :) = inner
    end subroutine regular_core

    !> Electron density [m^-3], temperature [eV] and births, up to a factor, at equal distances of
    !> r = sqrt(s) from 0 to 1, with straight lines between them as in milca_neutral_beam. The ions
    !> have the temperature of the electrons unless theirs is given.
    subroutine boozer_mc_profiles(f, density, temperature, births, status, ion_temperature)
        type(boozer_mc_field_t), intent(inout) :: f
        real(dp), intent(in) :: density(:), temperature(:), births(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: ion_temperature(:)
        real(dp) :: ions(size(temperature))
        status = BOOZER_MC_BAD_INPUT
        if (size(density) < 2 .or. size(temperature) /= size(density) .or. &
            size(births) /= size(density)) return
        if (minval(density) < 0 .or. minval(temperature) <= 0 .or. minval(births) < 0 .or. &
            .not. maxval(births) > 0) return
        ions = temperature
        if (present(ion_temperature)) then
            if (size(ion_temperature) /= size(density)) return
            if (minval(ion_temperature) <= 0) return
            ions = ion_temperature
        end if
        f%profile = reshape([density, temperature*qe, ions*qe], [size(density), 3])
        f%births = births
        f%plasma = .true.
        status = BOOZER_MC_OK
    end subroutine boozer_mc_profiles

    !> Follow the markers until they are lost, slowed down or t_max is over.
    !> The plasma holds the ions, the density and the temperature belong to f.
    !> given holds s, theta, zeta and v_par/v of each birth, instead of births from
    !> the rate of f, with the energies [J] and weights [1/s] if present. Without collisions it
    !> needs no plasma. With a tally births outside of the edge are losses at once.
    subroutine boozer_mc_run(f, ions, particle, charge, energy, control, ends, status, given, &
            energies, weights, tally, exchange, outside, scatter)
        type(boozer_mc_field_t), intent(in) :: f
        type(mc_plasma_t), intent(in) :: ions
        type(mc_particle_t), intent(in) :: particle
        real(dp), intent(in) :: charge, energy !! charge number, energy at birth [J]
        type(boozer_mc_control_t), intent(in) :: control
        type(boozer_mc_end_t), allocatable, intent(out) :: ends(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: given(:, :), energies(:), weights(:)
        type(boozer_mc_tally_t), intent(inout), optional :: tally
        class(boozer_mc_exchange_t), intent(in), optional :: exchange
        class(boozer_mc_outside_t), intent(in), optional :: outside
        class(boozer_mc_scatter_t), intent(in), optional :: scatter
        integer :: next, m
        status = BOOZER_MC_BAD_INPUT
        if (control%collisions .or. .not. present(given)) then
            if (.not. f%plasma .or. .not. allocated(ions%mass)) return
        end if
        if (.not. (particle%mass > 0 .and. charge > 0 .and. energy > 0 .and. control%markers > 0 &
            .and. control%tolerance > 0 .and. control%t_max > 0 .and. control%edge > 0 &
            .and. control%edge <= 1 .and. control%collision_steps > 0 &
            .and. control%integrator == 'adaptive')) return
        if (present(given)) then
            if (size(given, 1) /= 4 .or. size(given, 2) < 1) return
            if (.not. (all(given(1, :) >= 0) .and. all(abs(given(4, :)) <= 1))) return
            allocate (ends(size(given, 2)))
        else
            allocate (ends(control%markers))
        end if
        ends%born = energy
        if (present(energies)) then
            if (size(energies) /= size(ends)) return
            ends%born = energies
        end if
        if (present(weights)) then
            if (size(weights) /= size(ends)) return
            ends%weight = weights
        end if
        if (.not. all(ends%born > 0 .and. ends%weight >= 0)) return
        if (present(given)) then
            ! outside of the plasma at birth
            do m = 1, size(ends)
                if (given(1, m) < control%edge) cycle
                associate (e => ends(m))
                    e%kind = END_LOST; e%energy = e%born; e%prompt = .true.
                    e%s = given(1, m); e%pitch = given(4, m)
                    e%s_end = given(1, m); e%theta = given(2, m); e%zeta = given(3, m)
                end associate
            end do
        end if
        if (present(tally)) then
            call boozer_mc_tally_start(tally, ends, charge, control, status)
            if (status /= BOOZER_MC_OK) return
        end if
        next = 0
        !$omp parallel
        call follow(f, ions, particle, charge, control, next, ends, given, tally, exchange, &
            outside, scatter=scatter)
        !$omp end parallel
        status = BOOZER_MC_OK
    end subroutine boozer_mc_run

    !> The ions in states to their end, as boozer_mc_run would do with them. ends and tally are those of
    !> all ions, states returns the number of steps.
    subroutine boozer_mc_finish(f, ions, particle, charge, control, states, ends, tally, exchange, &
            outside)
        type(boozer_mc_field_t), intent(in) :: f
        type(mc_plasma_t), intent(in) :: ions
        type(mc_particle_t), intent(in) :: particle
        real(dp), intent(in) :: charge
        type(boozer_mc_control_t), intent(in) :: control
        type(boozer_mc_state_t), intent(inout) :: states(:)
        type(boozer_mc_end_t), intent(inout) :: ends(:)
        type(boozer_mc_tally_t), intent(inout), optional :: tally
        class(boozer_mc_exchange_t), intent(in), optional :: exchange
        class(boozer_mc_outside_t), intent(in), optional :: outside
        integer :: next
        next = 0
        !$omp parallel
        call follow(f, ions, particle, charge, control, next, ends, tally=tally, exchange=exchange, &
            outside=outside, states=states)
        !$omp end parallel
    end subroutine boozer_mc_finish

    !> Empty sums for the births in ends, with those outside of the edge lost at once.
    subroutine boozer_mc_tally_start(tally, ends, charge, control, status)
        type(boozer_mc_tally_t), intent(inout) :: tally
        type(boozer_mc_end_t), intent(in) :: ends(:)
        real(dp), intent(in) :: charge
        type(boozer_mc_control_t), intent(in) :: control
        integer, intent(out) :: status
        integer :: m, bins
        status = BOOZER_MC_BAD_INPUT
        tally%charge = charge
        if (.not. allocated(tally%age)) tally%age = [0.0_dp, control%t_max]
        bins = size(tally%age) - 1
        if (bins < 1 .or. tally%shells < 1 .or. tally%batches < 2) return
        if (abs(tally%age(1)) > 0 .or. tally%age(bins + 1) < control%t_max .or. &
            any(tally%age(2:) <= tally%age(:bins))) return
        if (allocated(tally%rate)) then
            if (size(tally%rate, 1) < 2 .or. size(tally%rate, 2) /= REACTION_CHANNELS .or. &
                size(tally%rate, 3) /= tally%shells) return
        end if
        if (allocated(tally%shell)) deallocate (tally%shell, tally%lost, tally%alive)
        allocate (tally%shell(TALLY_N, tally%shells, bins, tally%batches), &
            tally%lost(2, 3, bins, tally%batches), tally%alive(2, bins + 1, tally%batches), &
            source=0.0_dp)
        do m = 1, size(ends)
            associate (e => ends(m), batch => 1 + mod(m - 1, tally%batches))
                tally%alive(:, 1, batch) = tally%alive(:, 1, batch) + e%weight*[1.0_dp, e%born]
                if (e%kind == END_LOST) tally%lost(:, TALLY_PROMPT, 1, batch) = &
                    tally%lost(:, TALLY_PROMPT, 1, batch) + e%weight*[1.0_dp, e%born]
            end associate
        end do
        status = BOOZER_MC_OK
    end subroutine boozer_mc_tally_start

    !> The markers of one thread. next is the last marker, or state, taken by any thread.
    subroutine follow(f, ions, particle, charge, control, next, ends, given, tally, &
            exchange, outside, states, scatter)
        type(boozer_mc_field_t), intent(in) :: f
        type(mc_plasma_t), intent(in) :: ions
        type(mc_particle_t), intent(in) :: particle
        real(dp), intent(in) :: charge
        type(boozer_mc_control_t), intent(in) :: control
        integer, intent(inout) :: next
        type(boozer_mc_end_t), intent(inout) :: ends(:)
        real(dp), intent(in), optional :: given(:, :)
        type(boozer_mc_tally_t), intent(inout), optional :: tally
        class(boozer_mc_exchange_t), intent(in), optional :: exchange
        class(boozer_mc_outside_t), intent(in), optional :: outside
        type(boozer_mc_state_t), intent(inout), optional :: states(:)
        class(boozer_mc_scatter_t), intent(in), optional :: scatter
        type(boozer_mc_tally_t) :: mine
        type(rk54_state4_t) :: s(lanes)
        type(rk54_controls4_t) :: step(lanes)
        type(rng_t) :: g(lanes)
        ! speed at the last collision; mu/(Z e); longest time of a collision
        real(dp), dimension(lanes) :: last, w, pause, before
        ! variance [m^2] of the centre in each direction across the field since it was moved
        real(dp), dimension(lanes) :: strayed
        ! in a group of steps with one collision: chance summed up to it, 0 after it, and up to the end
        ! of the group, longest time of a collision
        real(dp), dimension(lanes) :: due, left, allowed
        ! time and place at the start of the step
        real(dp) :: from(4, lanes)
        real(dp) :: y(4, lanes), d(4, lanes), b(lanes), km, along, speed, p(3), t, &
            rate(2)
        ! optical depth up to the next charge exchange, angle swept about the axis, turning points
        real(dp), dimension(lanes) :: depth, swept
        integer, dimension(lanes) :: turns
        ! number of the marker, and of its state
        integer, dimension(lanes) :: marker, from_state, wait
        integer :: active, k, request
        real(dp) :: edge
        logical :: fresh
        edge = sqrt(control%edge)
        km = particle%mass/(charge*qe)
        active = 0
        if (present(tally)) then
            mine = tally
            mine%shell = 0; mine%lost = 0; mine%alive = 0
        end if
        do k = 1, lanes
            call fill(k, fresh)
        end do
        do while (active > 0)
            call boozer_mc_drift(f, km, w(:active), y(:, :active), d(:, :active), b(:active))
            k = 1
            do while (k <= active)
                call rk54_supply4(s(k), step(k), d(:, k), t, y(:, k), request)
                if (request == RK54_REJECTED) call rk54_request4(s(k), step(k), t, y(:, k), request)
                if (request == RK54_ACCEPTED) then
                    call accepted()
                else
                    k = k + 1
                end if
            end do
        end do
        if (present(tally)) then
            !$omp critical
            tally%shell = tally%shell + mine%shell
            tally%lost = tally%lost + mine%lost
            tally%alive = tally%alive + mine%alive
            !$omp end critical
        end if
    contains
        ! End, collision or next step of lane k after a step.
        subroutine accepted()
            logical :: out, caught, rings
            real(dp) :: share, before_step, span, radius(2), u
            integer :: i
            out = hypot(y(1, k), y(2, k)) >= edge
            rings = .false.
            if (present(outside)) then
                if (allocated(outside%gap)) rings = &
                    max(hypot(from(1, k), from(2, k)), hypot(y(1, k), y(2, k))) > outside%reach
            end if
            if (out .or. rings) call cross_edge(rings, out)
            caught = .false.
            if (present(exchange)) then
                before_step = depth(k)
                depth(k) = depth(k) - (t - before(k))* &
                    exchange%rate(hypot(y(1, k), y(2, k)), last(k))
                caught = depth(k) <= 0
                if (caught) then
                    ! the step ends where the depth is used up
                    out = .false.
                    share = before_step/(before_step - depth(k))
                    t = before(k) + share*(t - before(k))
                    y(:, k) = (1 - share)*from(:, k) + share*y(:, k)
                    s(k)%t = t; s(k)%y = y(:, k); s(k)%stage = 1
                end if
            end if
            swept(k) = swept(k) + atan2(from(1, k)*y(2, k) - from(2, k)*y(1, k), &
                from(1, k)*y(1, k) + from(2, k)*y(2, k))
            if (from(4, k)*y(4, k) < 0) turns(k) = turns(k) + 1
            if (present(tally)) call tally_step()
            span = t - before(k)
            radius = [hypot(from(1, k), from(2, k)), hypot(y(1, k), y(2, k))]
            if (out) call leave(out)
            if (out) then
                ! collisionless since the last collision, so at its speed
                call finish(END_LOST)
                return
            end if
            wait(k) = wait(k) - 1
            if (control%collisions) call draw(span)
            if (merge(span > 0, wait(k) <= 0 .or. t >= control%t_max, control%collisions) &
                .or. caught) then
                b(k) = strength(f, hypot(y(1, k), y(2, k)), atan2(y(2, k), y(1, k)), y(3, k))
                along = y(4, k)*b(k)/km
                speed = sqrt(along**2 + 2*w(k)*b(k)/km)
                if (control%collisions .and. span > 0) then
                    ! the motion keeps the speed, the scheme up to its error
                    along = along*last(k)/speed
                    ! in the plasma of any place of the step: that of its end alone would be one too
                    ! far out for an ion on its way out
                    call rng_uniform(g(k), u)
                    radius(1) = min((1 - u)*radius(1) + u*radius(2), 1.0_dp)
                    u = radius(1)*(size(f%profile, 1) - 1)
                    i = min(int(u), size(f%profile, 1) - 2)
                    p = f%profile(i + 1, :) + (u - i)*(f%profile(i + 2, :) - f%profile(i + 1, :))
                    p(2:) = max(p(2:), COLDEST)
                    call collide(1, TALLY_ELECTRONS, span, radius(1))
                    call collide(2, TALLY_IONS, span, radius(1))
                    s(k)%y(4) = km*along/b(k)
                    s(k)%stage = 1 ! the derivative has changed
                    w(k) = km*max(last(k)**2 - along**2, 0.0_dp)/(2*b(k))
                    pause(k) = control%collision_share/max(sum(rate), tiny(1.0_dp))
                    call scales(k)
                    if (particle%mass*last(k)**2/2 < control%thermal_factor*p(3)) then
                        call finish(END_THERMAL)
                        return
                    end if
                    if (present(scatter)) then
                        if (strayed(k) > scatter%reach**2) call move_centre(out)
                        if (out) then
                            call finish(END_LOST)
                            return
                        end if
                    end if
                else if (.not. control%collisions) then
                    last(k) = speed
                end if
                wait(k) = control%collision_steps
            end if
            if (t >= control%t_max) then
                call finish(END_TIME)
                return
            end if
            if (caught) then
                call boozer_mc_swap(f, exchange, marker(k), km, edge, last(k), g(k), s(k)%y, w(k), &
                    depth(k), caught)
                if (caught) then
                    y(:3, k) = s(k)%y(:3)
                    call finish(END_EXCHANGE)
                    return
                end if
                s(k)%stage = 1
            end if
            before(k) = t
            from(:, k) = s(k)%y
            call rk54_request4(s(k), step(k), t, y(:, k), request)
            k = k + 1
        end subroutine accepted

        ! Way around the plasma of an ion on its edge. lost: it does not come back.
        subroutine leave(lost)
            logical, intent(out) :: lost
            real(dp) :: start
            lost = .true.
            if (.not. present(outside)) return
            start = t
            call boozer_mc_away(f, outside, marker(k), km, last(k), g(k), y(:, k), w(k), t, &
                swept(k), turns(k), lost)
            if (present(tally)) call boozer_mc_tally_away(mine, marker(k), start, t, &
                ends(marker(k))%weight*[1.0_dp, particle%mass*last(k)**2/2])
            if (.not. lost) then
                s(k)%y = y(:, k); s(k)%t = t; s(k)%stage = 1
            end if
        end subroutine leave

        ! Step of the centre across the field after a collision, with the speed and pitch of the ion.
        subroutine move_centre(lost)
            logical, intent(out) :: lost
            real(dp) :: place(3), xi(2), pitch
            call rng_normal(g(k), xi(1)); call rng_normal(g(k), xi(2))
            pitch = min(max(along/last(k), -1.0_dp), 1.0_dp)
            place = y(:3, k)
            call scatter%move(place, sqrt(strayed(k))*xi, lost)
            strayed(k) = 0
            if (.not. lost) lost = hypot(place(1), place(2)) >= edge
            b(k) = strength(f, hypot(place(1), place(2)), atan2(place(2), place(1)), place(3))
            y(:, k) = [place, km*last(k)*pitch/b(k)]
            s(k)%y = y(:, k); s(k)%stage = 1
            w(k) = km*last(k)**2*(1 - pitch**2)/(2*b(k))
            if (lost) call leave(lost)
        end subroutine move_centre

        ! Time [s] of the collisions of a step that took the time span, 0 for none. They happen with the
        ! chance p and then for the time span/p, which has the mean span at every place. A fixed number
        ! of steps in between would prefer the places where the steps are short. One collision in each
        ! group of steps, whose chances add up to 1, keeps the scatter small. Where a group ends must
        ! not depend on the collision in it, so that what this changes counts from the next group on.
        subroutine draw(span)
            real(dp), intent(inout) :: span
            real(dp) :: p, rest, part, u
            integer :: n
            p = 1
            if (allowed(k) > 0) p = min(max(1.0_dp/control%collision_steps, span/allowed(k)), 1.0_dp)
            ! a step as long as allowed ends a group whatever its rounding, or the random numbers shift
            if (p > 1 - 1e-9_dp) p = 1
            rest = p; n = 0
            do while (rest > 0)
                part = min(rest, left(k))
                if (due(k) > 0) then
                    due(k) = max(due(k) - part, 0.0_dp)
                    if (due(k) <= 0) n = n + 1
                end if
                rest = rest - part; left(k) = left(k) - part
                if (left(k) > 0) exit
                call rng_uniform(g(k), u)
                left(k) = 1; due(k) = 1 - u; allowed(k) = pause(k)
            end do
            span = n*span/p
        end subroutine draw

        ! Collisions of the time span on electrons (1) or ions (2)
        subroutine collide(part, quantity, span, radius)
            integer, intent(in) :: part, quantity
            real(dp), intent(in) :: span, radius
            real(dp) :: drag, par, perp, n(3)
            integer :: shell, age, group, i
            rate(part) = 0
            if (.not. p(1) > 0) return
            call collide_rates(ions, part, particle%mass, charge, p(1), p(part + 1), last(k), drag, &
                par, perp, rate(part))
            do i = 1, 3
                call rng_normal(g(k), n(i))
            end do
            speed = last(k)
            ! variances of m v x B/(Z e B^2), half of it in each direction across the field
            if (present(scatter)) strayed(k) = strayed(k) + (km/b(k))**2*span/2* &
                (par*(1 - (along/speed)**2) + perp*(1 + (along/speed)**2))
            call collide_step(drag, par, perp, span, n, speed, along)
            if (present(tally)) then
                shell = shell_of(radius); age = bin(); group = batch()
                mine%shell(quantity, shell, age, group) = mine%shell(quantity, shell, age, group) &
                    + ends(marker(k))%weight*particle%mass*(last(k)**2 - speed**2)/2
            end if
            last(k) = speed
        end subroutine collide

        ! Time in the shells, pressures, current and reactions of a step, by the trapezoidal rule.
        ! The field at both ends follows from u, w and the speed.
        subroutine tally_step()
            real(dp) :: q(TALLY_N, 2), field, along, x, part
            integer :: i, j, shell(2), e, first, group
            associate (weight => ends(marker(k))%weight, a => mine%age)
                q = 0
                do i = 1, 2
                    x = merge(from(4, k), y(4, k), i == 1)
                    shell(i) = shell_of(merge(hypot(from(1, k), from(2, k)), &
                        hypot(y(1, k), y(2, k)), i == 1))
                    field = km*last(k)**2/(w(k) + sqrt(w(k)**2 + (x*last(k))**2))
                    along = x*field/km
                    q(:TALLY_CURRENT, i) = [1.0_dp, particle%mass*along**2, &
                        particle%mass*(last(k)**2 - along**2)/2, charge*qe*along*field]
                    if (allocated(mine%rate)) then
                        x = (log(particle%mass*last(k)**2/2) - mine%lowest)/mine%spacing
                        e = min(max(int(x) + 1, 1), size(mine%rate, 1) - 1)
                        x = x - e + 1
                        if (x >= 0) q(TALLY_REACTION + 1:, i) = (1 - x)*mine%rate(e, :, shell(i)) &
                            + x*mine%rate(e + 1, :, shell(i))
                    end if
                end do
                group = batch()
                first = 1
                if (size(a) > 2) first = max(count(a(:size(a) - 1) <= before(k)), 1)
                do j = first, size(a) - 1
                    part = min(t, a(j + 1)) - max(before(k), a(j))
                    if (part > 0) then
                        do i = 1, 2
                            mine%shell(:, shell(i), j, group) = &
                                mine%shell(:, shell(i), j, group) + weight*part/2*q(:, i)
                        end do
                    end if
                    ! tally_end counts the ions at the last edge, which the last step may pass
                    if (a(j + 1) >= t .or. j + 1 == size(a)) exit
                    mine%alive(:, j + 1, group) = mine%alive(:, j + 1, group) &
                        + weight*[1.0_dp, particle%mass*last(k)**2/2]
                end do
            end associate
        end subroutine tally_step

        pure integer function shell_of(r)
            real(dp), intent(in) :: r
            shell_of = min(int(r*mine%shells) + 1, mine%shells)
        end function shell_of

        ! bin of the age t, which owns its upper edge
        pure integer function bin()
            bin = min(max(count(mine%age < t), 1), size(mine%age) - 1)
        end function bin

        pure integer function batch()
            batch = 1 + mod(marker(k) - 1, mine%batches)
        end function batch

        ! Time and place where the step crosses the edge, or with rings where the ring of gyration touches
        ! the wall before, on the cubic through both ends with their rates. out: one of both happens.
        subroutine cross_edge(rings, out)
            logical, intent(in) :: rings
            logical, intent(inout) :: out
            real(dp) :: ends_y(4, 2), rates(4, 2), field(2), h, share, lower, upper, ring
            integer :: i, n
            ends_y(:, 1) = from(:, k); ends_y(:, 2) = y(:, k)
            call boozer_mc_drift(f, km, [w(k), w(k)], ends_y, rates, field)
            h = t - before(k)
            lower = 0; upper = 1; ring = 0
            if (rings) then
                ring = sqrt(2*w(k)*km/minval(field))
                ! no longer than the cells of the table
                n = 1 + int(max(norm2(y(:2, k) - from(:2, k))*size(outside%gap, 2), &
                    abs(y(3, k) - from(3, k))*size(outside%gap, 3))/(2*pi))
                do i = 0, n
                    upper = real(i, dp)/n
                    if (is_out(cubic(ends_y, h*rates, upper), ring)) exit
                    lower = upper
                end do
                out = i <= n
                if (.not. out) return
            end if
            do i = 1, 50
                share = (lower + upper)/2
                if (is_out(cubic(ends_y, h*rates, share), ring)) then
                    upper = share
                else
                    lower = share
                end if
            end do
            t = before(k) + share*h
            y(:, k) = cubic(ends_y, h*rates, share)
        end subroutine cross_edge

        ! Outside of the edge, or the ring of this radius [m] on the wall, 0 for none
        logical function is_out(place, ring)
            real(dp), intent(in) :: place(4), ring
            is_out = hypot(place(1), place(2)) >= edge
            if (ring > 0 .and. .not. is_out) is_out = outside%touches(place(:3), ring)
        end function is_out

        ! Error and longest step of a lane at its speed.
        subroutine scales(lane)
            integer, intent(in) :: lane
            step(lane)%method = RK54_DORMAND_PRINCE_TUNED
            step(lane)%rtol = 0
            step(lane)%atol = control%tolerance*[1.0_dp, 1.0_dp, 1.0_dp, km*last(lane)/f%weakest(1)]
            step(lane)%hmin = 0
            step(lane)%hmax = longest/(f%variation*last(lane))
            ! slow ions collide more than once in such a step
            if (pause(lane) > 0) step(lane)%hmax = min(step(lane)%hmax, pause(lane))
        end subroutine scales

        subroutine finish(kind)
            integer, intent(in) :: kind
            associate (e => ends(marker(k)))
                e%kind = kind; e%t = t; e%energy = particle%mass*last(k)**2/2
                e%s_end = y(1, k)**2 + y(2, k)**2
                e%theta = atan2(y(2, k), y(1, k)); e%zeta = y(3, k)
                e%prompt = kind == END_LOST .and. abs(swept(k)) < 2*pi .and. turns(k) < 2
                if (present(tally)) call boozer_mc_tally_end(mine, marker(k), kind, &
                    hypot(y(1, k), y(2, k)), t, e%weight*[1.0_dp, e%energy], e%prompt)
            end associate
            if (present(states)) states(from_state(k))%steps = states(from_state(k))%steps &
                + s(k)%naccepted + s(k)%nrejected
            call fill(k, fresh)
            if (fresh) k = k + 1
        end subroutine finish

        ! Next marker in a lane, which has not moved yet, or the last lane if
        ! there is none.
        subroutine fill(lane, fresh)
            integer, intent(in) :: lane
            logical, intent(out) :: fresh
            integer :: m
            real(dp) :: pitch, start(4)
            do
                !$omp atomic capture
                next = next + 1
                m = next
                !$omp end atomic
                fresh = m <= size(ends)
                if (present(states)) fresh = m <= size(states)
                if (.not. fresh .or. present(states)) exit
                if (ends(m)%kind == 0) exit ! else lost at birth
            end do
            if (.not. fresh) then
                if (lane > active) return
                s(lane) = s(active); step(lane) = step(active); g(lane) = g(active)
                y(:, lane) = y(:, active); d(:, lane) = d(:, active); w(lane) = w(active)
                marker(lane) = marker(active); due(lane) = due(active); left(lane) = left(active)
                allowed(lane) = allowed(active); strayed(lane) = strayed(active)
                last(lane) = last(active); pause(lane) = pause(active); wait(lane) = wait(active)
                before(lane) = before(active); from(:, lane) = from(:, active)
                depth(lane) = depth(active); swept(lane) = swept(active)
                turns(lane) = turns(active); from_state(lane) = from_state(active)
                active = active - 1
                return
            end if
            active = max(active, lane)
            if (present(states)) then
                call resume(lane, states(m))
                from_state(lane) = m
                return
            end if
            marker(lane) = m; strayed(lane) = 0
            call marker_rng(control%seed, m, g(lane))
            if (present(given)) then
                start(:3) = [sqrt(given(1, m))*cos(given(2, m)), sqrt(given(1, m))*sin(given(2, m)), &
                    given(3, m)]
                b(lane) = strength(f, sqrt(given(1, m)), given(2, m), given(3, m))
                pitch = given(4, m)
            else
                call birth(f, g(lane), start(1), start(2), start(3), b(lane))
                call rng_uniform(g(lane), pitch)
                pitch = 2*pitch - 1
            end if
            last(lane) = sqrt(2*ends(m)%born/particle%mass)
            start(4) = km*last(lane)*pitch/b(lane)
            w(lane) = km*last(lane)**2*(1 - pitch**2)/(2*b(lane))
            pause(lane) = 0
            call scales(lane)
            call rk54_initialize4(s(lane), 0.0_dp, start, step(lane)%hmax/4)
            y(:, lane) = start; before(lane) = 0; from(:, lane) = start
            wait(lane) = 1
            if (control%collisions) then
                call rng_uniform(g(lane), due(lane))
                due(lane) = 1 - due(lane); left(lane) = 1; allowed(lane) = 0
            end if
            swept(lane) = 0; turns(lane) = 0
            if (present(exchange)) then
                call rng_uniform(g(lane), start(4))
                depth(lane) = -log(1 - start(4))
            end if
            ends(m)%s = start(1)**2 + start(2)**2; ends(m)%pitch = pitch; ends(m)%b = b(lane)
        end subroutine fill

        subroutine resume(lane, o)
            integer, intent(in) :: lane
            type(boozer_mc_state_t), intent(in) :: o
            marker(lane) = o%marker; g(lane) = o%random
            last(lane) = o%speed; w(lane) = o%w; pause(lane) = o%pause
            call scales(lane)
            call rk54_initialize4(s(lane), o%t, o%y, o%h)
            s(lane)%first_step = o%steps == 0
            s(lane)%after_reject = o%rejected
            s(lane)%previous_error = o%error
            y(:, lane) = o%y; before(lane) = o%t; from(:, lane) = o%y
            wait(lane) = control%collision_steps
            due(lane) = o%due; left(lane) = o%left; allowed(lane) = o%allowed
            swept(lane) = o%swept; turns(lane) = o%turns; depth(lane) = o%depth
        end subroutine resume
    end subroutine follow

    !> Charge exchange of an ion at y with w = mu/(Z e): flight of the atom to where it is an ion again,
    !> with a new optical depth, or lost. y and w are those of this ion.
    subroutine boozer_mc_swap(f, exchange, marker, km, edge, speed, g, y, w, depth, lost)
        type(boozer_mc_field_t), intent(in) :: f
        class(boozer_mc_exchange_t), intent(in) :: exchange
        integer, intent(in) :: marker
        real(dp), intent(in) :: km, edge, speed
        type(rng_t), intent(inout) :: g
        real(dp), intent(inout) :: y(4), w, depth
        logical, intent(out) :: lost
        real(dp) :: pitch, field, u
        field = strength(f, hypot(y(1), y(2)), atan2(y(2), y(1)), y(3))
        pitch = min(max(y(4)*field/(km*speed), -1.0_dp), 1.0_dp)
        call exchange%flight(marker, y(:3), speed, pitch, g, lost)
        if (.not. lost) lost = hypot(y(1), y(2)) >= edge
        if (lost) return
        field = strength(f, hypot(y(1), y(2)), atan2(y(2), y(1)), y(3))
        y(4) = km*speed*pitch/field
        w = km*speed**2*(1 - pitch**2)/(2*field)
        call rng_uniform(g, u)
        depth = -log(1 - u)
    end subroutine boozer_mc_swap

    !> Place at the share of a step on the cubic through its ends with the changes at their rates.
    pure function cubic(ends, change, share) result(place)
        real(dp), intent(in) :: ends(4, 2), change(4, 2), share
        real(dp) :: place(4)
        place = (1 - share)*ends(:, 1) + share*ends(:, 2) + share*(1 - share)*( &
            (1 - share)*(change(:, 1) - ends(:, 2) + ends(:, 1)) - &
            share*(change(:, 2) - ends(:, 2) + ends(:, 1)))
    end function cubic

    !> Whether a ring of gyration with the radius ring [m] about place = (r cos(theta), r sin(theta), zeta)
    !> touches the wall, up to the error of the table.
    pure logical function outside_touches(self, place, ring) result(touches)
        class(boozer_mc_outside_t), intent(in) :: self
        real(dp), intent(in) :: place(3), ring
        real(dp) :: r, x(3), gap
        integer :: i(3), j, k, n(3)
        touches = .false.
        r = hypot(place(1), place(2))
        if (r <= self%reach .or. .not. allocated(self%gap)) return
        n = shape(self%gap)
        x = [(min(r, 1.0_dp) - self%reach)/(1 - self%reach)*(n(1) - 1), &
            modulo(atan2(place(2), place(1))/(2*pi), 1.0_dp)*n(2), modulo(place(3)/(2*pi), 1.0_dp)*n(3)]
        i = min(int(x), [n(1) - 2, n(2) - 1, n(3) - 1]); x = x - i
        gap = 0
        do k = 0, 1
            do j = 0, 1
                gap = gap + merge(x(2), 1 - x(2), j == 1)*merge(x(3), 1 - x(3), k == 1)* &
                    dot_product([1 - x(1), x(1)], self%gap(i(1) + 1:i(1) + 2, 1 + mod(i(2) + j, n(2)), 1 + mod(i(3) + k, n(3))))
            end do
        end do
        touches = gap < ring + self%error
    end function outside_touches

    !> Way of an ion at the edge y and the time t through the space around the plasma to where it
    !> enters again, or lost. The way around the axis and the turning points there count.
    subroutine boozer_mc_away(f, outside, marker, km, speed, g, y, w, t, swept, turns, lost)
        type(boozer_mc_field_t), intent(in) :: f
        class(boozer_mc_outside_t), intent(in) :: outside
        integer, intent(in) :: marker
        real(dp), intent(in) :: km, speed, w
        type(rng_t), intent(inout) :: g
        real(dp), intent(inout) :: y(4), t, swept
        integer, intent(inout) :: turns
        logical, intent(out) :: lost
        real(dp) :: place(3), along, field
        place = y(:3)
        field = strength(f, hypot(place(1), place(2)), atan2(place(2), place(1)), place(3))
        along = y(4)*field/km
        call outside%flight(marker, place, along, w, speed, t, g, lost)
        if (lost) return
        swept = swept + atan2(y(1)*place(2) - y(2)*place(1), y(1)*place(1) + y(2)*place(2))
        if (along*y(4) < 0) turns = turns + 1
        field = strength(f, hypot(place(1), place(2)), atan2(place(2), place(1)), place(3))
        ! magnetic moment and speed are kept, the field differs by the errors of both
        y = [place, sign(km/field*sqrt(max(speed**2 - 2*w*field/km, 0.0_dp)), along)]
    end subroutine boozer_mc_away

    !> Ions x (number [1/s], energy [W]) outside of the plasma from one time to another are alive at
    !> the edges of the ages between.
    subroutine boozer_mc_tally_away(sums, marker, from, to, x)
        type(boozer_mc_tally_t), intent(inout) :: sums
        integer, intent(in) :: marker
        real(dp), intent(in) :: from, to, x(2)
        integer :: j, group
        group = 1 + mod(marker - 1, sums%batches)
        do j = 2, size(sums%age) - 1
            if (sums%age(j) >= from .and. sums%age(j) < to) &
                sums%alive(:, j, group) = sums%alive(:, j, group) + x
        end do
    end subroutine boozer_mc_tally_away

    !> End of a marker at r and t with x, number [1/s] and energy [W].
    subroutine boozer_mc_tally_end(sums, marker, kind, r, t, x, prompt)
        type(boozer_mc_tally_t), intent(inout) :: sums
        integer, intent(in) :: marker, kind
        real(dp), intent(in) :: r, t, x(2)
        logical, intent(in) :: prompt
        integer :: i, j, group
        ! the bin of the age owns its upper edge
        j = min(max(count(sums%age < t), 1), size(sums%age) - 1)
        group = 1 + mod(marker - 1, sums%batches)
        select case (kind)
        case (END_THERMAL)
            i = min(int(r*sums%shells) + 1, sums%shells)
            sums%shell(TALLY_THERMAL, i, j, group) = sums%shell(TALLY_THERMAL, i, j, group) + x(2)
            sums%shell(TALLY_JOINED, i, j, group) = sums%shell(TALLY_JOINED, i, j, group) + x(1)
        case (END_TIME)
            i = size(sums%age)
            sums%alive(:, i, group) = sums%alive(:, i, group) + x
        case default
            i = merge(TALLY_EXCHANGE, TALLY_ORBIT, kind == END_EXCHANGE)
            if (prompt) i = TALLY_PROMPT
            sums%lost(:, i, j, group) = sums%lost(:, i, j, group) + x
        end select
    end subroutine boozer_mc_tally_end

    !> Rates d of y = (r cos(theta), r sin(theta), zeta, u = m v_par/(Z e B)) of
    !> guiding centres with w = mu/(Z e), and |B| there; km = m/(Z e).
    subroutine boozer_mc_drift(f, km, w, y, d, b)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: km, w(:), y(:, :)
        real(dp), intent(out) :: d(:, :), b(:)
        real(dp) :: p(3, size(w)), value(2, size(w)), slope(3, 2, size(w)), flux(3, size(w)), &
            flux_s(3, size(w)), z
        real(dp), dimension(size(w)) :: r, cosine, sine
        type(fortnum_status_t) :: fs
        integer :: k, c
        r = sqrt(y(1, :)**2 + y(2, :)**2)
        cosine = merge(y(1, :), 1.0_dp, r > 0)/merge(r, 1.0_dp, r > 0)
        sine = y(2, :)/merge(r, 1.0_dp, r > 0)
        r = max(r, axis)
        p(1, :) = r
        p(2, :) = atan2(y(2, :), y(1, :))
        p(3, :) = y(3, :)
        call tensor_bspline_eval_grad(f%b, p, value, slope, fs)
        do k = 1, size(w)
            c = min(int(r(k)*(size(f%r) - 0.5_dp) + 0.5_dp) + 1, size(f%r))
            z = (r(k)**2 - f%low(c))/f%width(c)
            flux(:, k) = f%surfaces(:, 0, c) + z*(f%surfaces(:, 1, c) + z*(f%surfaces(:, 2, c) &
                + z*f%surfaces(:, 3, c)))
            flux_s(:, k) = (f%surfaces(:, 1, c) + z*(2*f%surfaces(:, 2, c) &
                + 3*z*f%surfaces(:, 3, c)))/f%width(c)
        end do
        call boozer_rates(cosine, sine, r, y(4, :), w, km, value(1, :), slope(1, 1, :), &
            slope(2, 1, :), slope(3, 1, :), value(2, :), slope(2, 2, :), slope(3, 2, :), &
            flux(1, :), flux(2, :), flux(3, :), flux_s(2, :), flux_s(3, :), f%psi_s, &
            d(1, :), d(2, :), d(3, :), d(4, :))
        b = value(1, :)
    end subroutine boozer_mc_drift

    !> |B| at a place.
    real(dp) function strength(f, r, theta, zeta) result(b)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: r, theta, zeta
        real(dp) :: x(3, 1), value(2, 1)
        type(fortnum_status_t) :: fs
        x(:, 1) = [r, theta, zeta]
        call tensor_bspline_eval(f%b, x, value, fs)
        b = value(1, 1)
    end function strength

    !> s, theta, zeta and v_par/v of the births that boozer_mc_run draws for the seed, and the
    !> number of random words that each took.
    subroutine boozer_mc_births(f, seed, given, words)
        type(boozer_mc_field_t), intent(in) :: f
        integer(int64), intent(in) :: seed
        real(dp), intent(out) :: given(:, :)
        integer, intent(out), optional :: words(:)
        type(rng_t) :: g
        real(dp) :: x, y, zeta, b, pitch
        integer :: m
        !$omp parallel do private(g, x, y, zeta, b, pitch)
        do m = 1, size(given, 2)
            call marker_rng(seed, m, g)
            call birth(f, g, x, y, zeta, b)
            call rng_uniform(g, pitch)
            given(:, m) = [x**2 + y**2, atan2(y, x), zeta, 2*pitch - 1]
            if (present(words)) words(m) = 2*int(g%counter(1)) - merge(1, 0, g%have_buffer)
        end do
        !$omp end parallel do
    end subroutine boozer_mc_births

    !> Place of birth: s from births dV/ds, the angles from the volume 1/B^2.
    subroutine birth(f, g, x, y, zeta, b)
        type(boozer_mc_field_t), intent(in) :: f
        type(rng_t), intent(inout) :: g
        real(dp), intent(out) :: x, y, zeta, b
        real(dp) :: u(3), r, theta, largest
        largest = maxval(f%density)*maxval(f%births)
        do
            call rng_uniform(g, u(1)); call rng_uniform(g, u(2))
            r = sqrt(u(1))
            if (r > 0 .and. u(2)*largest <= at(f%r, f%density, r)*rate(f, r)) exit
        end do
        do
            call rng_uniform(g, u(1)); call rng_uniform(g, u(2)); call rng_uniform(g, u(3))
            theta = 2*pi*u(1)
            zeta = 2*pi*u(2)
            b = strength(f, r, theta, zeta)
            if (u(3)*b**2 <= (0.98_dp*at(f%r, f%weakest, r))**2) exit
        end do
        x = r*cos(theta); y = r*sin(theta)
    end subroutine birth

    pure real(dp) function rate(f, r)
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: r
        real(dp) :: x
        integer :: k
        x = r*(size(f%births) - 1)
        k = min(int(x) + 1, size(f%births) - 1)
        rate = f%births(k) + (x - k + 1)*(f%births(k + 1) - f%births(k))
    end function rate

    ! linear between the radii of the table, which are equally spaced
    pure real(dp) function at(r, y, x)
        real(dp), intent(in) :: r(:), y(:), x
        real(dp) :: u
        integer :: k
        u = (x - r(1))/(r(2) - r(1))
        k = min(max(int(u) + 1, 1), size(r) - 1)
        u = max(u - k + 1, 0.0_dp)
        at = y(k) + u*(y(k + 1) - y(k))
    end function at

    !> Share of the markers and of their energy lost until t, with the standard
    !> errors: number, error, energy, error.
    pure function boozer_mc_loss(ends, t) result(loss)
        type(boozer_mc_end_t), intent(in) :: ends(:)
        real(dp), intent(in) :: t
        real(dp) :: loss(4), x(size(ends))
        integer :: n
        n = size(ends)
        x = merge(ends%weight, 0.0_dp, ends%kind >= END_LOST .and. ends%t <= t)*n/sum(ends%weight)
        loss(1) = sum(x)/n
        loss(2) = sqrt(sum((x - loss(1))**2)/max(n - 1, 1)/n)
        x = x*ends%energy*sum(ends%weight)/sum(ends%weight*ends%born)
        loss(3) = sum(x)/n
        loss(4) = sqrt(sum((x - loss(3))**2)/max(n - 1, 1)/n)
    end function boozer_mc_loss
end module milca_boozer_mc
