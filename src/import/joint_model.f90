module milca_joint_model
    !! Joint model of stored energies and temperatures of tokamaks and stellarators (docs/joint-posterior.md).
    !! All plasmas obey the same balances and share the unknown parts of the transport. Devices, their
    !! classes and single plasmas deviate from it inside the equations. What enters nearly linearly is
    !! integrated out exactly, the rest is left to a sampler in the unit cube.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, FORTNUM_DOMAIN_ERROR
    use fortinfer_grouped, only: grouped_density
    use fortinfer_surface, only: response_basis_t
    use fortinfer_tails, only: normal_quantile
    use milca_plasma_response
    implicit none
    private
    public :: joint_model_t, joint_plasma_t, joint_prior_t, joint_likelihood, joint_posterior_density, &
        joint_unknowns, normal_share

    integer, parameter, public :: CONVENTIONAL = 1, SPHERICAL = 2, STELLARATOR = 3, classes = 3
    !> Unknowns. The transfer is the spread between the classes, the next three are the deviations of the classes in
    !! its units. The spreads are those between devices and between plasmas of a device
    integer, parameter, public :: LEVEL = 1, ELECTRONS = 2, RESIDUAL = 3, LIMIT_I = 4, LIMIT_E = 5, LOSSES = 6, &
        EXPONENT_Q = 7, BARRIER = 8, BARRIER_SPHERICAL = 9, BARRIER_Q = 10, BARRIER_DENSITY = 11, BARRIER_BETA = 12, &
        BORDER = 13, EXPONENT_SIZE = 14, CRITICAL = 15, EXPONENT_BETA = 16, EXPONENT_COLLISIONS = 17, TRANSFER = 18, &
        CLASS_1 = 19, SPREAD_FLUX = 22, SPREAD_BARRIER = 23, ROW_FLUX = 24, ROW_BARRIER = 25, ERROR_SCALE = 26, &
        unknowns = 26
    character(24), parameter, public :: unknown_name(unknowns) = [character(24) :: 'turbulence', 'electrons_over_ions', &
        'residual_over_ions', 'threshold_ions', 'threshold_electrons', 'collisions', 'q_exponent', 'barrier', &
        'barrier_spherical', 'barrier_q', 'barrier_density', 'barrier_beta', 'border_stellarator', 'size_exponent', 'critical_size', 'beta_exponent', &
        'collision_exponent', 'transfer', 'class_conventional', 'class_spherical', 'class_stellarator', 'device_flux', &
        'device_barrier', 'plasma_flux', 'plasma_barrier', 'temperature_errors']
    !> Measured quantities that count
    integer, parameter, public :: measured = LOCAL_I

    !> Centres and widths of the normal priors. The spreads and the transfer are positive halves of them
    type :: joint_prior_t
        real(dp) :: centre(unknowns) = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.8_dp, &
            0.0_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp]
        real(dp) :: width(unknowns) = [1.0_dp, 0.92_dp, 0.69_dp, 0.3_dp, 0.25_dp, 0.2_dp, 0.3_dp, 0.18_dp, 1.0_dp, 0.6_dp, &
            0.3_dp, 0.3_dp, 0.69_dp, 0.15_dp, 0.41_dp, 0.3_dp, 0.3_dp, 0.5_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.3_dp, 0.3_dp, 0.3_dp, 0.3_dp, 0.5_dp]
    end type joint_prior_t

    !> One measured plasma. y: logarithms, error: their standard deviations, 0 without a measurement
    type :: joint_plasma_t
        character(32) :: name = '', device = ''
        integer :: class = CONVENTIONAL, group = 0
        type(plasma_t) :: plasma
        real(dp) :: y(measured) = 0, error(measured) = 0
        logical :: border_known = .false. !! measured temperature at the outer boundary of the calculation
        logical :: counts = .true. !! in the likelihood
    end type joint_plasma_t

    !> Kinds of plasmas: classes, and stellarators with a measured temperature at the boundary
    integer, parameter :: kinds = classes + 1
    !> Inputs of the surfaces: the first nine changes of milca_plasma_response
    integer, parameter :: inputs = EDGE, degree = 3, kept = COLLISIONALITY
    !> Deviations of every plasma that are integrated out: share of the electrons, impurity, width of the heating, peaking
    !! of the density, then heating power and density as measured, and an error common to energy and temperatures
    !! from the same profiles. The first four also as a deviation of the whole device, with errors of the calibration of
    !! energy, T_e and T_i
    integer, parameter :: quiet = 6, per_row = 2 + quiet + 1, per_device = 2 + 4 + 3
    real(dp), parameter :: step(quiet) = [0.1_dp, 0.2_dp, 0.2_dp, 0.05_dp, 0.05_dp, 0.05_dp]
    real(dp), parameter :: quiet_row(quiet + 1) = [0.1_dp, 0.2_dp, 0.2_dp, 0.05_dp, 0.1_dp, 0.05_dp, 0.05_dp], &
        quiet_device(7) = [0.15_dp, 0.3_dp, 0.2_dp, 0.07_dp, 0.05_dp, 0.07_dp, 0.1_dp]
    !> Relative error of a temperature at the boundary that was measured
    real(dp), parameter :: known_border = 0.15_dp, ripple_width = 0.5_dp

    type :: joint_model_t
        logical :: uses(measured) = .true. !! quantities in the likelihood
        type(joint_plasma_t), allocatable :: row(:)
        character(32), allocatable :: device(:)
        type(joint_prior_t) :: prior
        type(response_basis_t) :: basis
        !> Responses of each plasma: (term, response, row), their errors (response, row) and their slopes in the quiet
        !! deviations (response, deviation, row)
        real(dp), allocatable :: surface(:, :, :), rms(:, :), slope(:, :, :)
        real(dp) :: reference(3) = 0 !! of size_law_t, fixed by the first surfaces
        logical :: has_reference = .false.
        real(dp) :: base(inputs, kinds) = 0 !! changes of each kind of plasma from which the surfaces count
        !> ln S of each plasma at the centre, from which its surfaces count the turbulence. They then hold in the
        !! middle of the range that the plasma takes. height: the same for the factor on its barrier
        real(dp), allocatable :: offset(:), height(:)
        logical, allocatable :: fine(:)
        real(dp) :: root(inputs, inputs) = 0 !! lower Cholesky factor of the mean square of the points
    contains
        procedure :: groups => joint_groups
        procedure :: learn => joint_learn
        procedure :: law => joint_law
        procedure :: barrier_law => joint_barrier
        procedure :: shift => joint_shift
        procedure, private :: points => joint_points
        procedure :: rows => joint_rows
        procedure :: density => joint_density
        procedure :: window => joint_window
        procedure :: solve => joint_solve
        procedure :: simulate => joint_simulate
    end type joint_model_t

contains

    subroutine joint_groups(self)
        !! Numbers the devices
        class(joint_model_t), intent(inout) :: self
        integer :: k, j
        if (allocated(self%device)) deallocate (self%device)
        allocate (self%device(0))
        do k = 1, size(self%row)
            j = findloc(self%device, self%row(k)%device, 1)
            if (j == 0) then
                self%device = [self%device, self%row(k)%device]; j = size(self%device)
            end if
            self%row(k)%group = j
        end do
    end subroutine joint_groups

    pure function joint_unknowns(prior, u) result(x)
        !! Point of the unit cube to the unknowns
        type(joint_prior_t), intent(in) :: prior
        real(dp), intent(in) :: u(unknowns)
        real(dp) :: x(unknowns), v
        integer :: k
        do k = 1, unknowns
            v = min(max(u(k), 1e-300_dp), 1 - epsilon(1.0_dp))
            select case (k)
            case (TRANSFER, SPREAD_FLUX, SPREAD_BARRIER, ROW_FLUX, ROW_BARRIER)
                x(k) = prior%centre(k) + prior%width(k)*normal_quantile(min(0.5_dp + v/2, 1 - epsilon(1.0_dp)/2))
            case default
                x(k) = prior%centre(k) + prior%width(k)*normal_quantile(v)
            end select
        end do
    end function joint_unknowns

    subroutine joint_learn(self, x0, width, points, seed, status, draws)
        !! Surfaces through the exact responses at normal points with `width` around the changes at the unknowns x0, or at points
        !! that cover draws(unknowns, draw) of a posterior. The reference of the
        !! size law is the mean of the local numbers of all plasmas at the first x0 without reduction in small devices
        class(joint_model_t), intent(inout) :: self
        real(dp), intent(in) :: x0(unknowns), width(inputs)
        integer, intent(in) :: points
        integer(int64), intent(in) :: seed
        type(fortnum_status_t), intent(out) :: status
        real(dp), intent(in), optional :: draws(:, :)
        type(rng_t) :: generator
        type(size_law_t), parameter :: plain = size_law_t()
        real(dp) :: scale(inputs), centre(inputs), x(inputs, points), change(changes), value(responses), other(responses)
        real(dp), allocatable :: y(:, :), local(:, :)
        type(size_law_t) :: law
        type(barrier_law_t) :: top
        integer :: n, k, i
        logical :: good
        n = size(self%row)
        call rng_seed(generator, seed, status)
        do k = 1, points
            do i = 1, inputs
                call rng_normal(generator, x(i, k))
            end do
            x(:, k) = width*x(:, k)
        end do
        scale = width
        if (present(draws)) then
            call self%points(x0, draws, x, generator)
            scale = sqrt(sum(x**2, 2)/points)
        end if
        self%root = matmul(x, transpose(x))/points
        do k = 1, inputs
            self%root(k, k) = sqrt(self%root(k, k) - sum(self%root(k, :k - 1)**2))
            do i = k + 1, inputs
                self%root(i, k) = (self%root(i, k) - dot_product(self%root(i, :k - 1), self%root(k, :k - 1)))/self%root(k, k)
            end do
        end do
        call self%basis%setup([(0.0_dp, i=1, inputs)], scale, degree, x, status)
        if (status%code /= FORTNUM_OK) return
        if (allocated(self%surface)) deallocate (self%surface, self%rms, self%slope, self%fine, self%offset, self%height)
        allocate (self%surface(self%basis%terms, kept, n), self%rms(kept, n), self%slope(kept, quiet, n), self%fine(n), &
            self%offset(n), self%height(n))
        allocate (y(points, kept), local(3, n)); self%fine = .true.; self%slope = 0
        do i = 1, kinds
            change = self%shift(x0, min(i, classes), i > classes); self%base(:, i) = change(:inputs)
        end do
        top = self%barrier_law(x0)
        !$omp parallel do schedule(dynamic) private(change, value, good)
        do k = 1, n
            change = 0; change(:inputs) = self%base(:, kind_of(self%row(k)))
            call plasma_response(self%row(k)%plasma, change, plain, value, good, top=top)
            self%fine(k) = good; local(:, k) = value(GYRORADIUS:COLLISIONALITY)
        end do
        if (.not. all(self%fine)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, 'no steady state at the centre')
            return
        end if
        if (.not. self%has_reference) self%reference = sum(local, 2)/n
        self%has_reference = .true.; law = self%law(x0)
        !$omp parallel do schedule(dynamic) private(i, change, value, other, good, centre) firstprivate(y)
        do k = 1, n
            centre = self%base(:, kind_of(self%row(k)))
            change = 0; change(:inputs) = centre
            call plasma_response(self%row(k)%plasma, change, law, value, good, self%offset(k), top=top, height=self%height(k))
            self%fine(k) = good
            do i = 1, points
                change = 0; change(:inputs) = moved(centre + x(:, i), self%offset(k), self%height(k))
                call plasma_response(self%row(k)%plasma, change, plain, value, good)
                self%fine(k) = self%fine(k) .and. good
                y(i, :) = value(:kept)
            end do
            call self%basis%coefficients(y, self%surface(:, :, k), self%rms(:, k))
            do i = 1, quiet
                change = 0; change(:inputs) = moved(centre, self%offset(k), self%height(k))
                change(EDGE + i) = step(i); call plasma_response(self%row(k)%plasma, change, plain, value, good)
                self%fine(k) = self%fine(k) .and. good
                change(EDGE + i) = -step(i); call plasma_response(self%row(k)%plasma, change, plain, other, good)
                self%fine(k) = self%fine(k) .and. good
                self%slope(:, i, k) = (value(:kept) - other(:kept))/(2*step(i))
            end do
        end do
        if (.not. all(self%fine)) call status_set(status, FORTNUM_DOMAIN_ERROR, 'no steady state at some points')
    end subroutine joint_learn

    pure function joint_law(self, x) result(law)
        class(joint_model_t), intent(in) :: self
        real(dp), intent(in) :: x(unknowns)
        type(size_law_t) :: law
        law = size_law_t(size=x(EXPONENT_SIZE), beta=x(EXPONENT_BETA), collisions=x(EXPONENT_COLLISIONS), &
            critical=exp(x(CRITICAL))/120, reference=self%reference)
    end function joint_law

    pure function joint_barrier(self, x) result(top)
        class(joint_model_t), intent(in) :: self
        real(dp), intent(in) :: x(unknowns)
        type(barrier_law_t) :: top
        associate (unused => self%reference)
        end associate
        top = barrier_law_t(safety=x(BARRIER_Q), density=x(BARRIER_DENSITY), beta=x(BARRIER_BETA))
    end function joint_barrier

    pure function joint_shift(self, x, class, border_known) result(change)
        !! Changes of the transport of a class of devices, without the deviation of one device
        class(joint_model_t), intent(in) :: self
        real(dp), intent(in) :: x(unknowns)
        integer, intent(in) :: class
        logical, intent(in) :: border_known
        real(dp) :: change(changes), here
        associate (unused => self%reference)
        end associate
        here = x(LEVEL) + x(TRANSFER)*x(CLASS_1 + class - 1)
        change = 0
        change(STRENGTH_I) = here; change(STRENGTH_E) = here + x(ELECTRONS); change(STRENGTH_RESIDUAL) = here + x(RESIDUAL)
        change(THRESHOLD_I) = x(LIMIT_I); change(THRESHOLD_E) = x(LIMIT_E); change(COLLISIONS) = x(LOSSES)
        change(SAFETY) = x(EXPONENT_Q)
        select case (class)
        case (CONVENTIONAL)
            change(EDGE) = x(BARRIER)
        case (SPHERICAL)
            change(EDGE) = x(BARRIER) + x(BARRIER_SPHERICAL)
        case default
            if (.not. border_known) change(EDGE) = x(BORDER)
        end select
    end function joint_shift

    subroutine joint_points(self, x0, x, points, generator)
        !! Changes around those at x0 that cover the draws x(unknowns, draw) with their correlations
        class(joint_model_t), intent(in) :: self
        real(dp), intent(in) :: x0(unknowns), x(:, :)
        real(dp), intent(out) :: points(:, :)
        type(rng_t), intent(inout) :: generator
        !> The points reach further than the draws. The factors on turbulence and barrier, which follow from each plasma, and
        !! the deviations of single plasmas add to the first three inputs together and to the edge
        real(dp), parameter :: wider = 1.5_dp, feedback = 0.5_dp, least = 0.03_dp
        real(dp) :: centre(changes), change(changes), e(inputs + 1)
        integer :: k, i, j, class
        class = 0
        do k = 1, size(points, 2)
            j = 1 + mod((k - 1)*(size(x, 2)/2 + 1), size(x, 2))
            do i = 1, classes
                class = 1 + mod(class, classes)
                if (any(self%row%class == class)) exit
            end do
            centre = self%shift(x0, class, .false.); change = self%shift(x(:, j), class, .false.)
            do i = 1, size(e)
                call rng_normal(generator, e(i))
            end do
            points(:, k) = wider*(change(:inputs) - centre(:inputs)) + least*e(:inputs)
            points([STRENGTH_I, STRENGTH_E, STRENGTH_RESIDUAL], k) = points([STRENGTH_I, STRENGTH_E, STRENGTH_RESIDUAL], k) &
                + feedback*e(inputs + 1)
            points(EDGE, k) = points(EDGE, k) + feedback*e(EDGE)
            points(RIPPLE, k) = points(RIPPLE, k) + wider*ripple_width*e(RIPPLE)
        end do
    end subroutine joint_points

    subroutine joint_rows(self, x, mean, row, row_variance, group, group_variance, variance, good, full, factors, found)
        !! Expected logarithms (measured, row) and the loadings (measured, deviation, row) of everything that is
        !! integrated out, for the quantities with a measurement or for all with `full`
        class(joint_model_t), intent(in) :: self
        real(dp), intent(in) :: x(unknowns)
        real(dp), intent(out) :: mean(:, :), row(:, :, :), row_variance(:, :), group(:, :, :), group_variance(:), variance(:, :)
        logical, intent(out) :: good
        logical, intent(in), optional :: full
        real(dp), intent(out), optional :: factors(:, :) !! ln of the factors on turbulence and barrier (2, row)
        real(dp), intent(in), optional :: found(:, :) !! exact responses (response, row) at these factors, which then replace the surfaces
        integer, parameter :: nodes = (degree + 1)*(degree + 2)/2
        !> Nodes (i, j) with i + j <= 3 at first + space*(i, j), along the factors on the turbulence and on the pressure of the
        !! barrier. They fix a surface of degree 3 in both
        real(dp), parameter :: corner(2) = [-3.0_dp, -1.5_dp], space(2) = [2.0_dp, 1.0_dp]
        real(dp) :: change(changes), term(nodes, self%basis%terms, kinds), slope(self%basis%terms, inputs), &
            ripples(self%basis%terms, nodes, kinds), here(self%basis%terms)
        real(dp) :: line(nodes, kept), rip(nodes, kept), weight(nodes, 0:2)
        real(dp) :: f(2), jacobian(2, 2), determinant, ds(3), local(3), along(kept), edged(kept), z(2), move(2)
        type(size_law_t) :: law
        type(barrier_law_t) :: top
        integer :: k, i, j, m, kind
        logical :: used(kinds), all_
        all_ = .false.; if (present(full)) all_ = full
        law = self%law(x); top = self%barrier_law(x)
        good = .true.; mean = 0; row = 0; group = 0; variance = 1; row_variance = 0
        used = .false.
        do k = 1, size(self%row)
            used(kind_of(self%row(k))) = .true.
        end do
        do kind = 1, kinds
            if (.not. used(kind)) cycle
            change = self%shift(x, min(kind, classes), kind > classes)
            change(:inputs) = change(:inputs) - self%base(:, kind)
            m = 0
            do j = 0, degree
                do i = 0, degree - j
                    m = m + 1
                    associate (there => moved(change(:inputs), corner(1) + i*space(1), corner(2) + j*space(2)))
                        if (kind < STELLARATOR) then
                            call self%basis%evaluate(there, here)
                        else
                            call self%basis%evaluate(there, here, slope); ripples(:, m, kind) = slope(:, RIPPLE)
                        end if
                    end associate
                    term(m, :, kind) = here
                end do
            end do
        end do
        group_variance = [x(SPREAD_FLUX)**2, x(SPREAD_BARRIER)**2, quiet_device**2]
        do k = 1, size(self%row)
            kind = kind_of(self%row(k))
            line = 0
            do i = 1, kept
                if (i <= measured .and. i /= ENERGY .and. .not. all_) then
                    if (.not. self%row(k)%error(i) > 0) cycle
                end if
                ! Most of the time of a sample: short columns in the inner loop
                do j = 1, self%basis%terms
                    line(:, i) = line(:, i) + term(:, j, kind)*self%surface(j, i, k)
                end do
            end do
            ! Newton's method for z = (ln S - offset, ln of the factor on the barrier - height), which follow from the local
            ! numbers and the energy, cubics in z
            z = 0
            do i = 1, 40
                call cubics(z, weight)
                local = matmul(weight(:, 0), line(:, GYRORADIUS:COLLISIONALITY))
                f = [size_factor(law, local) - self%offset(k), 0.0_dp] - z
                ds = [law%size - 3/(1 + (exp(local(1))/law%critical)**(-3)), law%beta, law%collisions]
                jacobian(1, :) = matmul(matmul(ds, transpose(line(:, GYRORADIUS:COLLISIONALITY))), weight(:, 1:))
                jacobian(2, :) = 0
                if (self%row(k)%class /= STELLARATOR) then
                    f(2) = barrier_factor(top, self%row(k)%plasma, dot_product(weight(:, 0), line(:, ENERGY)), 0.0_dp) &
                        - self%height(k) - z(2)
                    jacobian(2, :) = top%beta*matmul(line(:, ENERGY), weight(:, 1:))
                end if
                jacobian(1, 1) = jacobian(1, 1) - 1; jacobian(2, 2) = jacobian(2, 2) - 1
                determinant = jacobian(1, 1)*jacobian(2, 2) - jacobian(1, 2)*jacobian(2, 1)
                if (maxval(abs(f)) < 1e-9_dp) exit
                move = f
                if (stable()) move = -against(f)
                ! Within the range of the surfaces
                z = max([-5.0_dp, -2.5_dp], min([5.0_dp, 2.5_dp], z + max(-1.0_dp, min(1.0_dp, move))))
            end do
            if (.not. maxval(abs(f)) < 1e-6_dp .or. .not. stable()) then
                good = .false.
                return
            end if
            mean(:, k) = matmul(weight(:, 0), line(:, :measured))
            along = matmul(weight(:, 1), line); edged = matmul(weight(:, 2), line)
            if (present(factors)) factors(:, k) = z + [self%offset(k), self%height(k)]
            if (present(found)) mean(:, k) = mean(:, k) + total(found(:, k) - matmul(weight(:, 0), line), 0.0_dp)
            ! A push changes the plasma, and the plasma the factors on turbulence and barrier
            row(:, 1, k) = total(along, 0.0_dp); group(:, 1, k) = row(:, 1, k)
            row(:, 2, k) = total(edged, 0.0_dp); group(:, 2, k) = row(:, 2, k)
            row_variance(:, k) = [x(ROW_FLUX)**2, x(ROW_BARRIER)**2, quiet_row**2]
            do i = 1, quiet
                row(:, 2 + i, k) = total(self%slope(:, i, k), merge(top%density, 0.0_dp, EDGE + i == DENSITY))
                if (i <= 4) group(:, 2 + i, k) = row(:, 2 + i, k)
            end do
            row(:, per_row, k) = 1
            group(ENERGY, 7, k) = 1; group([MEAN_E, CENTRE_E, LOCAL_E], 8, k) = 1; group([MEAN_I, CENTRE_I, LOCAL_I], 9, k) = 1
            if (self%row(k)%class == STELLARATOR) then
                ! Widths of the unknown border are in x, a measured one has its own error. Loss by ripple
                group(:, 2, k) = 0
                row_variance(2, k) = merge(known_border**2, x(ROW_BARRIER)**2, self%row(k)%border_known)
                rip = matmul(transpose(ripples(:, :, kind)), self%surface(:, :, k))
                group(:, 6, k) = 0; row(:, 6, k) = total(matmul(weight(:, 0), rip), 0.0_dp); row_variance(6, k) = ripple_width**2
                group(:, 3, k) = 0; row(:, 3, k) = 0; group(:, 5, k) = 0; row(:, 5, k) = 0
            end if
            variance(:, k) = self%row(k)%error**2
            variance(2:, k) = variance(2:, k)*exp(2*x(ERROR_SCALE))
            ! Error of the surface
            variance(:, k) = variance(:, k) + self%rms(:measured, k)**2
        end do
    contains
        pure logical function stable()
            !! The feedbacks do not run away
            stable = jacobian(1, 1) < -0.05_dp .and. jacobian(2, 2) < -0.05_dp .and. determinant > 0.05_dp
        end function stable

        pure function against(b) result(y)
            !! Solution of jacobian y = b
            real(dp), intent(in) :: b(2)
            real(dp) :: y(2)
            y = [jacobian(2, 2)*b(1) - jacobian(1, 2)*b(2), jacobian(1, 1)*b(2) - jacobian(2, 1)*b(1)]/determinant
        end function against

        pure function total(push, barrier) result(y)
            !! barrier: direct effect of the push on the factor on the barrier
            real(dp), intent(in) :: push(:), barrier
            real(dp) :: y(measured), b(2)
            b = [dot_product(ds, push(GYRORADIUS:COLLISIONALITY)), 0.0_dp]
            if (self%row(k)%class /= STELLARATOR) b(2) = top%beta*push(ENERGY) + barrier
            b = -against(b)
            y = push(:measured) + along(:measured)*b(1) + edged(:measured)*b(2)
        end function total

        pure subroutine cubics(z, weight)
            !! Lagrange polynomials of degree 3 on the triangle of nodes and their derivatives to z(1) and z(2)
            real(dp), intent(in) :: z(2)
            real(dp), intent(out) :: weight(nodes, 0:2)
            real(dp) :: p(0:degree, 3), d(0:degree, 3), t(3)
            integer :: i, j, m
            t(:2) = (z - corner)/space; t(3) = degree - t(1) - t(2)
            p(0, :) = 1; d(0, :) = 0
            do i = 1, degree
                p(i, :) = p(i - 1, :)*(t - i + 1)/i; d(i, :) = (d(i - 1, :)*(t - i + 1) + p(i - 1, :))/i
            end do
            m = 0
            do j = 0, degree
                do i = 0, degree - j
                    m = m + 1
                    associate (k => degree - i - j)
                        weight(m, 0) = p(i, 1)*p(j, 2)*p(k, 3)
                        weight(m, 1) = (d(i, 1)*p(k, 3) - p(i, 1)*d(k, 3))*p(j, 2)/space(1)
                        weight(m, 2) = (d(j, 2)*p(k, 3) - p(j, 2)*d(k, 3))*p(i, 1)/space(2)
                    end associate
                end do
            end do
        end subroutine cubics
    end subroutine joint_rows

    pure integer function kind_of(p)
        type(joint_plasma_t), intent(in) :: p
        kind_of = merge(kinds, p%class, p%class == STELLARATOR .and. p%border_known)
    end function kind_of

    pure function moved(change, z, e) result(there)
        !! exp(z) times the turbulence and exp(e) times the pressure at the edge
        real(dp), intent(in) :: change(inputs), z, e
        real(dp) :: there(inputs)
        there = change
        there([STRENGTH_I, STRENGTH_E, STRENGTH_RESIDUAL]) = change([STRENGTH_I, STRENGTH_E, STRENGTH_RESIDUAL]) + z
        there(EDGE) = change(EDGE) + e
    end function moved

    subroutine joint_solve(self, x, y, good)
        !! ln of the numbers of each plasma without deviations from the exact equations, solved once at the factors on
        !! turbulence and barrier that the surfaces give. Their Newton step removes the rest of the feedback to second order
        class(joint_model_t), intent(in) :: self
        real(dp), intent(in) :: x(unknowns)
        real(dp), intent(out) :: y(:, :)
        logical, intent(out) :: good
        real(dp), allocatable :: row(:, :, :), row_variance(:, :), group(:, :, :), variance(:, :), factors(:, :), found(:, :)
        real(dp) :: group_variance(per_device), value(responses), change(changes)
        integer :: k, n
        logical :: fine, failed
        n = size(self%row)
        allocate (row(measured, per_row, n), row_variance(per_row, n), group(measured, per_device, n), variance(measured, n), &
            factors(2, n), found(kept, n))
        call self%rows(x, y, row, row_variance, group, group_variance, variance, good, full=.true., factors=factors)
        if (.not. good) return
        failed = .false.
        !$omp parallel do schedule(dynamic) private(value, change, fine) shared(failed)
        do k = 1, n
            if (failed) cycle
            change = self%shift(x, self%row(k)%class, self%row(k)%border_known)
            change(:inputs) = moved(change(:inputs), factors(1, k), factors(2, k))
            call plasma_response(self%row(k)%plasma, change, size_law_t(), value, fine)
            found(:, k) = value(:kept)
            if (.not. fine) failed = .true.
        end do
        good = .not. failed; if (failed) return
        call self%rows(x, y, row, row_variance, group, group_variance, variance, good, full=.true., found=found)
    end subroutine joint_solve

    subroutine joint_posterior_density(n, u, f, context, status)
        !! For importance_sample: ln of the density of the measurements times the prior, in the normal coordinates u of the
        !! unknowns. The plasmas solve the exact equations, and the surfaces only give the effect of the deviations
        integer, intent(in) :: n
        real(dp), intent(in) :: u(n)
        real(dp), intent(out) :: f
        class(*), intent(inout) :: context
        type(fortnum_status_t), intent(out) :: status
        logical :: good
        f = -huge(1.0_dp); good = .false.
        select type (context)
        type is (joint_model_t)
            block
                real(dp) :: by_device(size(context%device)), exact(measured, size(context%row)), x(unknowns)
                x = joint_unknowns(context%prior, normal_share(u))
                call context%solve(x, exact, good)
                if (good) call context%density(x, by_device, good, exact=exact)
                f = sum(by_device) - 0.5_dp*sum(u**2) - 0.5_dp*n*log(2*acos(-1.0_dp))
            end block
        end select
        call status_set(status, merge(FORTNUM_OK, FORTNUM_DOMAIN_ERROR, good), '')
    end subroutine joint_posterior_density

    elemental real(dp) function normal_share(z)
        !! Probability of a normal variable below z
        real(dp), intent(in) :: z
        normal_share = 0.5_dp*erfc(-z/sqrt(2.0_dp))
    end function normal_share

    subroutine joint_density(self, x, by_device, good, deviation, covariance, expected, exact)
        !! ln of the density of the measurements of each device. deviation, covariance: of the deviations of each device after
        !! its measurements. expected: mean of every logarithm without deviations. exact: the same by joint_solve, used in place of
        !! the surfaces and their error
        class(joint_model_t), intent(in) :: self
        real(dp), intent(in) :: x(unknowns)
        real(dp), intent(out) :: by_device(:)
        logical, intent(out) :: good
        real(dp), intent(out), optional :: deviation(:, :), covariance(:, :, :), expected(:, :)
        real(dp), intent(in), optional :: exact(:, :)
        real(dp), allocatable :: mean(:, :), row(:, :, :), row_variance(:, :), group(:, :, :), variance(:, :)
        real(dp), allocatable :: r(:), v(:), a(:, :), b(:, :)
        real(dp) :: group_variance(per_device), value, m(per_device), c(per_device, per_device), root(per_row)
        integer, allocatable :: first(:)
        integer :: n, k, i, g, count_
        n = size(self%row)
        allocate (mean(measured, n), row(measured, per_row, n), row_variance(per_row, n), group(measured, per_device, n), &
            variance(measured, n), r(measured*n), v(measured*n), a(measured*n, per_row), b(measured*n, per_device))
        call self%rows(x, mean, row, row_variance, group, group_variance, variance, good, full=present(expected))
        by_device = -huge(1.0_dp)
        if (present(expected)) expected = mean
        if (.not. good) return
        if (present(exact)) then
            mean = exact; variance = variance - self%rms(:measured, :)**2
        end if
        do g = 1, size(self%device)
            first = [1]; count_ = 0
            do k = 1, n
                if (self%row(k)%group /= g .or. .not. self%row(k)%counts) cycle
                root = sqrt(row_variance(:, k))
                do i = 1, measured
                    if (.not. (self%row(k)%error(i) > 0 .and. self%uses(i))) cycle
                    count_ = count_ + 1
                    r(count_) = self%row(k)%y(i) - mean(i, k); v(count_) = variance(i, k)
                    a(count_, :) = row(i, :, k)*root; b(count_, :) = group(i, :, k)
                end do
                first = [first, count_ + 1]
            end do
            call grouped_density(first, r(:count_), v(:count_), a(:count_, :), [(1.0_dp, i=1, per_row)], &
                b(:count_, :), group_variance, value, m, c, good)
            if (.not. good) return
            by_device(g) = value
            if (present(deviation)) deviation(:, g) = m
            if (present(covariance)) covariance(:, :, g) = c
        end do
    end subroutine joint_density

    pure real(dp) function joint_window(self, x) result(w)
        !! ln of a factor that keeps samples where the surfaces have points: one up to 1.2 times their mean distance. Polynomials
        !! fail outside. Division by it, with the exact equations, gives the density without this limit
        class(joint_model_t), intent(in) :: self
        real(dp), intent(in) :: x(unknowns)
        real(dp), parameter :: reach = 1.2_dp, steep = 100.0_dp
        real(dp) :: change(changes), d(inputs)
        integer :: kind, i
        w = 0
        do kind = 1, classes
            if (.not. any(self%row%class == kind)) cycle
            change = self%shift(x, kind, .false.); d = change(:inputs) - self%base(:, kind)
            do i = 1, inputs
                d(i) = (d(i) - dot_product(self%root(i, :i - 1), d(:i - 1)))/self%root(i, i)
            end do
            w = w - steep*max(0.0_dp, norm2(d)/sqrt(real(inputs, dp)) - reach)**2
        end do
    end function joint_window

    subroutine joint_likelihood(n, u, f, context, status)
        !! For nested_sample, with the window of the surfaces
        integer, intent(in) :: n
        real(dp), intent(in) :: u(n)
        real(dp), intent(out) :: f
        class(*), intent(inout) :: context
        type(fortnum_status_t), intent(out) :: status
        logical :: good
        f = -huge(1.0_dp); good = .false.
        select type (context)
        type is (joint_model_t)
            block
                real(dp) :: by_device(size(context%device))
                call context%density(joint_unknowns(context%prior, u), by_device, good)
                f = sum(by_device) + context%window(joint_unknowns(context%prior, u))
            end block
        end select
        call status_set(status, merge(FORTNUM_OK, FORTNUM_DOMAIN_ERROR, good), '')
    end subroutine joint_likelihood

    subroutine joint_simulate(self, x, generator, good)
        !! Replaces the measurements by draws of the model at x
        class(joint_model_t), intent(inout) :: self
        real(dp), intent(in) :: x(unknowns)
        type(rng_t), intent(inout) :: generator
        logical, intent(out) :: good
        real(dp) :: mean(measured, size(self%row)), row(measured, per_row, size(self%row)), row_variance(per_row, size(self%row)), &
            group(measured, per_device, size(self%row)), group_variance(per_device), variance(measured, size(self%row)), &
            shared(per_device, size(self%device)), own(per_row), e
        integer :: k, i
        call self%rows(x, mean, row, row_variance, group, group_variance, variance, good)
        if (.not. good) return
        do k = 1, size(self%device)
            do i = 1, per_device
                call rng_normal(generator, e); shared(i, k) = e*sqrt(group_variance(i))
            end do
        end do
        do k = 1, size(self%row)
            do i = 1, per_row
                call rng_normal(generator, e); own(i) = e*sqrt(row_variance(i, k))
            end do
            do i = 1, measured
                if (.not. self%row(k)%error(i) > 0) cycle
                call rng_normal(generator, e)
                self%row(k)%y(i) = mean(i, k) + dot_product(group(i, :, k), shared(:, self%row(k)%group)) &
                    + dot_product(row(i, :, k), own) + e*sqrt(variance(i, k))
            end do
        end do
    end subroutine joint_simulate
end module milca_joint_model
