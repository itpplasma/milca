module milca_vrmhd_fourier_evolve
    !! Time evolution of the harmonics about an invariant state in the Weyl gauge as a FortNum BDF
    !! problem (docs/vrmhd-section.md#time-evolution). The Newton steps are solved by FGMRES with
    !! the exact linearisation, preconditioned by the harmonics without the coupling by their
    !! amplitude. Once they are too large for that, the coupled linearisation is factored. Harmonics
    !! coupled by the shape of the torus are always factored together: without their coupling, a flow
    !! that is nearly incompressible on the torus is not so for the preconditioner.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use milca_vrmhd_parameters, only: vrmhd_parameters_t
    use milca_vrmhd_fourier, only: vrmhd_fourier_t, vrmhd_fourier_jacobian, vrmhd_fourier_data, &
        vrmhd_fourier_wavenumber, vrmhd_fourier_resolved
    use milca_vrmhd_fourier_nonlinear, only: vrmhd_fourier_nonlinear_residual, vrmhd_fourier_points, &
        vrmhd_fourier_points_apply, vrmhd_fourier_points_assemble
    use milca_vrmhd_map, only: vrmhd_frame_fields
    use fortnum_krylov, only: real_linear_operator_t, real_fgmres, KRYLOV_OK
    use fortnum_eigen, only: krylov_schur, eigen_options_t, eigen_stats_t, eigen_real_operator_dp_t, &
        EIGEN_LARGEST_MAGNITUDE
    use fortnum_ode_bdf, only: bdf_problem_t
    use fortsparse, only: csc_t, csc_from_triplet, sparse_solver_t, sparse_factor, sparse_refactor, &
        sparse_solve, fortsparse_status_t, status_ok, FORTSPARSE_LU_SUPERNODAL
    implicit none
    private
    public :: vrmhd_fourier_evolve_t, vrmhd_fourier_evolve_build, vrmhd_fourier_evolve_expand
    public :: vrmhd_fourier_evolve_amplitudes
    public :: vrmhd_fourier_evolve_spectrum, vrmhd_fourier_energies, vrmhd_fourier_mapped_energies

    !> The unknowns y are the coefficients u of the harmonics that are not fixed.
    type, extends(bdf_problem_t) :: vrmhd_fourier_evolve_t
        type(vrmhd_fourier_t), pointer :: op => null()
        type(vrmhd_parameters_t) :: p
        !> source at each angle, load of the loop voltage, values of the fixed coefficients
        real(dp), allocatable :: source(:, :, :, :), load(:), lift(:)
        logical, allocatable :: free(:)
        !> A factor serves until the BDF shift moves by shift_tolerance, relative, or a solve needs
        !> more than krylov_refactor products.
        real(dp) :: shift_tolerance = 0.5_dp
        integer :: krylov_refactor = 12
        integer :: products = 0, factorizations = 0
        !> Whether the factor contains the coupling of the harmonics
        logical :: coupled = .false.
        !> Whether the products so far are those of one solve with a factor made for it
        logical :: fresh = .false.
        real(dp), allocatable :: u(:), ud(:)
        !> Linearisation at u and ud at every point, kept for the products
        real(dp), allocatable :: points(:, :, :, :, :)
        real(dp) :: alpha = 0, factored_alpha = 0
        type(sparse_solver_t) :: solver
    contains
        procedure :: evaluate => fourier_evaluate
        procedure :: linearize => fourier_linearize
        procedure :: apply => fourier_apply
        procedure :: precondition => fourier_precondition
    end type

    type, extends(real_linear_operator_t) :: preconditioner_t
        type(vrmhd_fourier_evolve_t), pointer :: problem => null()
    contains
        procedure :: apply => preconditioner_apply
    end type

    type, extends(eigen_real_operator_dp_t) :: inverse_t
        type(vrmhd_fourier_evolve_t), pointer :: problem => null()
    contains
        procedure :: apply => inverse_apply
    end type
contains
    subroutine vrmhd_fourier_evolve_build(problem, op, p, source, load, lift, angles, status)
        !! source: of the invariant section. load: of the invariant section or of all harmonics. lift:
        !! coefficients whose fixed ones are kept.
        !! angles: points on the orbit, see vrmhd_fourier_resolved.
        type(vrmhd_fourier_evolve_t), intent(out) :: problem
        type(vrmhd_fourier_t), intent(in), target :: op
        type(vrmhd_parameters_t), intent(in) :: p
        real(dp), intent(in) :: source(:, :, :), load(:), lift(:)
        integer, intent(in) :: angles
        integer, intent(out) :: status
        integer :: b
        status = 1
        if (.not. vrmhd_fourier_resolved(op, angles) .or. size(lift) /= op%ndof) return
        if (all(size(load) /= [op%section%ndof, op%ndof])) return
        problem%op => op; problem%p = p
        problem%source = spread(source, 2, angles)
        allocate (problem%load(op%ndof), source=0.0_dp)
        if (size(load) == op%ndof) then
            problem%load = load
        else
            b = findloc(op%harmonic, 0, 1)
            problem%load(op%offset(b) + 1:op%offset(b) + op%section%ndof) = load
        end if
        problem%free = [(.not. op%section%fixed, b=1, sum(op%copies))]
        problem%lift = merge(0.0_dp, lift, problem%free)
        problem%solver%options%lu_method = FORTSPARSE_LU_SUPERNODAL
        ! The factor only preconditions, see vrmhd_evolve_build.
        problem%solver%options%verify_factor = .false.
        problem%solver%options%verify_perturbed = .false.
        problem%solver%options%pivot_growth_limit = huge(1.0_dp)
        status = 0
    end subroutine

    pure subroutine vrmhd_fourier_evolve_expand(problem, y, u)
        type(vrmhd_fourier_evolve_t), intent(in) :: problem
        real(dp), intent(in) :: y(:)
        real(dp), intent(out) :: u(:)
        u = unpack(y, problem%free, problem%lift)
    end subroutine

    pure function vrmhd_fourier_evolve_amplitudes(problem, change) result(amplitude)
        !! For every unknown the largest coefficient of change in the same field over all harmonics, as the
        !! scale of its errors. The fields have different units. The smallest scale serves a field without
        !! a change.
        type(vrmhd_fourier_evolve_t), intent(in) :: problem
        real(dp), intent(in) :: change(:)
        real(dp), allocatable :: amplitude(:), section(:, :)
        integer :: k
        ! One column for each harmonic
        section = reshape(abs(change), [problem%op%section%ndof, size(change)/problem%op%section%ndof])
        associate (o => problem%op%section%offset)
            do k = 1, size(o) - 1
                section(o(k) + 1:o(k + 1), :) = maxval(section(o(k) + 1:o(k + 1), :))
            end do
        end associate
        amplitude = pack(max(section, minval(section, section > 0)), reshape(problem%free, shape(section)))
    end function

    subroutine fourier_evaluate(self, t, y, ydot, residual, status)
        class(vrmhd_fourier_evolve_t), intent(inout) :: self
        real(dp), intent(in) :: t, y(:), ydot(:)
        real(dp), intent(out) :: residual(:)
        integer, intent(out) :: status
        real(dp), allocatable :: u(:), ud(:), zero(:), r(:), jv(:)
        residual = 0*t
        allocate (u(self%op%ndof), zero(self%op%ndof), r(self%op%ndof), jv(self%op%ndof))
        call vrmhd_fourier_evolve_expand(self, y, u)
        zero = 0
        ud = unpack(ydot, self%free, zero)
        call vrmhd_fourier_nonlinear_residual(self%op, self%p, u, ud, zero, zero, self%source, &
            r, jv, status)
        if (status == 0) residual = pack(r - self%load, self%free)
    end subroutine

    subroutine fourier_linearize(self, t, y, ydot, alpha, status)
        class(vrmhd_fourier_evolve_t), intent(inout) :: self
        real(dp), intent(in) :: t, y(:), ydot(:), alpha
        integer, intent(out) :: status
        type(csc_t) :: jacobian
        type(fortsparse_status_t) :: st
        integer :: b, first, last
        logical :: same_pattern
        real(dp) :: unused
        unused = t
        self%u = self%lift
        call vrmhd_fourier_evolve_expand(self, y, self%u)
        self%ud = unpack(ydot, self%free, 0*self%u)
        self%alpha = alpha
        call vrmhd_fourier_points(self%op, self%p, self%u, self%ud, self%source, alpha, self%points, status)
        if (status /= 0) return
        if (self%factorizations > 0 .and. self%products <= self%krylov_refactor .and. &
            abs(alpha - self%factored_alpha) <= self%shift_tolerance*abs(self%factored_alpha)) then
            self%products = 0; self%fresh = .false.
            return
        end if
        same_pattern = self%factorizations > 0
        ! A factor of an earlier state or time step is renewed before the coupling is added.
        if (self%products > self%krylov_refactor .and. self%fresh .and. .not. self%coupled) then
            self%coupled = .true.; same_pattern = .false.
        end if
        self%products = 0; self%fresh = .true.
        if (self%coupled .or. allocated(self%op%frame)) then
            call vrmhd_fourier_points_assemble(self%op, self%points, self%coupled, jacobian, status)
        else
            b = findloc(self%op%harmonic, 0, 1)
            first = self%op%offset(b) + 1; last = self%op%offset(b) + self%op%section%ndof
            call vrmhd_fourier_jacobian(self%op, self%p, self%u(first:last), self%ud(first:last), &
                self%source(:, 1, :, :), alpha, jacobian, status)
        end if
        if (status /= 0) return
        call restrict(self%free, jacobian, status)
        if (status /= 0) return
        ! Ordering and matching are analysed once per pattern.
        if (same_pattern) then
            call sparse_refactor(self%solver, jacobian, st)
        else
            call sparse_factor(self%solver, jacobian, st)
        end if
        status = merge(0, 1, status_ok(st))
        self%factored_alpha = alpha
        self%factorizations = self%factorizations + 1
    end subroutine

    subroutine restrict(free, matrix, status)
        ! Rows and columns of the free coefficients
        logical, intent(in) :: free(:)
        type(csc_t), intent(inout) :: matrix
        integer, intent(out) :: status
        integer, allocatable :: index(:), rows(:), cols(:)
        real(dp), allocatable :: values(:)
        type(fortsparse_status_t) :: st
        integer :: j, k, pos
        allocate (index(size(free)), source=0)
        pos = 0
        do j = 1, size(free)
            if (.not. free(j)) cycle
            pos = pos + 1; index(j) = pos
        end do
        allocate (rows(size(matrix%val)), cols(size(matrix%val)), values(size(matrix%val)))
        pos = 0
        do j = 1, size(free)
            if (.not. free(j)) cycle
            do k = matrix%col_ptr(j), matrix%col_ptr(j + 1) - 1
                if (.not. free(matrix%row_idx(k))) cycle
                pos = pos + 1
                rows(pos) = index(matrix%row_idx(k)); cols(pos) = index(j); values(pos) = matrix%val(k)
            end do
        end do
        call csc_from_triplet(count(free), count(free), rows(:pos), cols(:pos), values(:pos), matrix, st)
        status = merge(0, 1, status_ok(st))
    end subroutine

    subroutine fourier_apply(self, input, output)
        class(vrmhd_fourier_evolve_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        real(dp), allocatable :: jv(:)
        integer :: status
        self%products = self%products + 1
        allocate (jv(self%op%ndof))
        call vrmhd_fourier_points_apply(self%op, self%points, unpack(input, self%free, 0*self%u), jv, status)
        if (status == 0) then
            output = pack(jv, self%free)
        else
            output = ieee_value(1.0_dp, ieee_quiet_nan)
        end if
    end subroutine

    subroutine fourier_precondition(self, r, z, status)
        class(vrmhd_fourier_evolve_t), intent(inout) :: self
        real(dp), intent(in) :: r(:)
        real(dp), intent(out) :: z(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b(:)
        type(fortsparse_status_t) :: st
        b = r
        call sparse_solve(self%solver, b, z, st)
        status = merge(0, 1, status_ok(st))
    end subroutine

    subroutine vrmhd_fourier_evolve_spectrum(problem, y, sigma, values, vectors, residuals, info)
        !! Growth rates about the stationary unknowns y nearest the rate sigma > 0. A
        !! positive sigma keeps the gradients in A, which have the rate 0, away.
        type(vrmhd_fourier_evolve_t), intent(inout), target :: problem
        real(dp), intent(in) :: y(:), sigma
        complex(dp), intent(out) :: values(:), vectors(:, :)
        real(dp), intent(out) :: residuals(:)
        integer, intent(out) :: info
        type(inverse_t) :: inverse
        type(eigen_options_t) :: options
        type(eigen_stats_t) :: stats
        complex(dp) :: theta(size(values))
        real(dp) :: start(size(y)), image(size(y))
        integer :: i
        call problem%linearize(0.0_dp, y, 0*y, sigma, info)
        if (info /= 0) return
        inverse%problem => problem
        do i = 1, size(y)
            start(i) = sin(1.7_dp*i) + 0.3_dp*cos(0.37_dp*i*i)
        end do
        ! Into the range of the inverse, where the algebraic rows hold
        call inverse%apply(start, image)
        options%max_basis = max(24, 4*size(values))
        options%retain = max(2*size(values), 12)
        options%max_restarts = 20
        options%which = EIGEN_LARGEST_MAGNITUDE
        call krylov_schur(inverse, image, theta, vectors, residuals, 1.0e-6_dp, options, info, stats)
        values = sigma - 1/theta
        residuals = residuals/abs(theta)
        ! The products of many solves say nothing about the next one.
        problem%products = 0; problem%fresh = .false.
    end subroutine

    subroutine inverse_apply(self, x, y)
        ! (J + sigma M)^-1 M x
        class(inverse_t), intent(inout) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y(:)
        type(preconditioner_t) :: preconditioner
        real(dp), allocatable :: zero(:), r(:), jv(:), mx(:)
        real(dp) :: residual, size_of
        integer :: status, info, iterations
        y = 0
        associate (problem => self%problem)
            allocate (zero(problem%op%ndof), source=0.0_dp)
            allocate (r(problem%op%ndof), jv(problem%op%ndof))
            call vrmhd_fourier_nonlinear_residual(problem%op, problem%p, problem%u, problem%ud, zero, &
                unpack(x, problem%free, zero), problem%source, r, jv, status)
            mx = pack(jv, problem%free)
            size_of = norm2(mx)
            ! The search passes real and imaginary parts, of which one can vanish.
            if (status == 0 .and. .not. size_of > 0) return
            mx = mx/size_of
            preconditioner%problem => problem
            call real_fgmres(problem, preconditioner, mx, y, 1.0e-8_dp, 400, 80, info, iterations, residual)
            y = y*size_of
            ! A failed solve must not pass as the image of a mode.
            if (status /= 0 .or. info /= KRYLOV_OK) y = ieee_value(1.0_dp, ieee_quiet_nan)
        end associate
    end subroutine

    subroutine preconditioner_apply(self, input, output)
        class(preconditioner_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        integer :: status
        call self%problem%precondition(input, output, status)
        if (status /= 0) output = ieee_value(1.0_dp, ieee_quiet_nan)
    end subroutine

    subroutine vrmhd_fourier_energies(op, mu0, u, magnetic, kinetic, status)
        !! Energies int B^2/(2 mu0) and int rho v^2/2 of each harmonic around the torus, rho of n = 0
        type(vrmhd_fourier_t), intent(in) :: op
        real(dp), intent(in) :: mu0, u(:)
        real(dp), intent(out) :: magnetic(:), kinetic(:)
        integer, intent(out) :: status
        real(dp) :: basis(36, op%section%nlocal), orbit(36, op%section%nlocal), x(2), weight, kappa, &
            density, part(36), other(36), fields(36)
        integer :: t, q, b, c, ns, mean
        ns = op%section%ndof; mean = findloc(op%harmonic, 0, 1)
        magnetic = 0; kinetic = 0; status = 0
        do t = 1, op%section%fs%mm%topology%n_triangles
            associate (map => op%section%map(:, t))
                do q = 1, op%section%fs%nq
                    call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, status)
                    if (status /= 0) return
                    weight = weight*2*acos(-1.0_dp)*op%orbit_scale
                    density = dot_product(basis(1, :), u(op%offset(mean) + map))
                    do b = 1, size(op%harmonic)
                        kappa = vrmhd_fourier_wavenumber(op, b)
                        do c = 1, op%copies(b)
                            part = matmul(basis, u(op%offset(b) + (c - 1)*ns + map))
                            other = 0
                            if (op%copies(b) == 2) other = (3 - 2*c)*kappa*matmul(orbit, u(op%offset(b) + (2 - c)*ns + map))
                            fields = part + other
                            magnetic(b) = magnetic(b) + weight*sum(fields(25:27)**2)/(2*mu0*op%copies(b))
                            kinetic(b) = kinetic(b) + weight*density*sum(part(2:4)**2)/(2*op%copies(b))
                        end do
                    end do
                end do
            end associate
        end do
    end subroutine

    subroutine vrmhd_fourier_mapped_energies(op, mu0, u, magnetic, kinetic, status)
        !! int B^2/(2 mu0) on a mapped torus of the harmonics that its shape couples to n = 0 and of all
        !! others, whose product averages to zero, and int rho v^2/2 of each harmonic of v alone
        type(vrmhd_fourier_t), intent(in) :: op
        real(dp), intent(in) :: mu0, u(:)
        real(dp), intent(out) :: magnetic(2), kinetic(:)
        integer, intent(out) :: status
        real(dp) :: basis(36, op%section%nlocal), orbit(36, op%section%nlocal), x(2), weight, angle, wave(2)
        real(dp) :: part(36, sum(op%copies)), turn(36, sum(op%copies)), fields(36, 2), v(3)
        integer :: t, q, a, b, c, k, angles, family(size(op%harmonic))
        magnetic = 0; kinetic = 0; status = 0
        angles = size(op%frame, 1)
        family = merge(1, 2, op%harmonic == 0)
        if (op%periods > 0) family = merge(1, 2, mod(op%harmonic, max(op%periods, 1)) == 0)
        do t = 1, op%section%fs%mm%topology%n_triangles
            do q = 1, op%section%fs%nq
                call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, status)
                if (status /= 0) return
                weight = weight*2*acos(-1.0_dp)*op%orbit_scale/angles
                k = 0
                do b = 1, size(op%harmonic)
                    do c = 1, op%copies(b)
                        k = k + 1
                        associate (local => u(op%offset(b) + (c - 1)*op%section%ndof + op%section%map(:, t)))
                            part(:, k) = matmul(basis, local); turn(:, k) = matmul(orbit, local)
                        end associate
                    end do
                end do
                do a = 1, angles
                    fields = 0; k = 0
                    do b = 1, size(op%harmonic)
                        angle = op%harmonic(b)*2*acos(-1.0_dp)*(a - 1)/angles
                        v = 0
                        do c = 1, op%copies(b)
                            k = k + 1
                            wave = [cos(angle), -sin(angle)]
                            if (c == 2) wave = [sin(angle), cos(angle)]
                            fields(:, family(b)) = fields(:, family(b)) + wave(1)*part(:, k) &
                                + wave(2)*vrmhd_fourier_wavenumber(op, b)*turn(:, k)
                            v = v + wave(1)*part(2:4, k)
                        end do
                        kinetic(b) = kinetic(b) + weight*op%frame(a, q, t)%det*part(1, 1)*sum(v**2)/2
                    end do
                    call vrmhd_frame_fields(op%frame(a, q, t), fields)
                    magnetic = magnetic + weight*op%frame(a, q, t)%det*sum(fields(25:27, :)**2, 1)/(2*mu0)
                end do
            end do
        end do
    end subroutine
end module milca_vrmhd_fourier_evolve
