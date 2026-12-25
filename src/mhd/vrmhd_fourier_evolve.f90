module milca_vrmhd_fourier_evolve
    !! Time evolution of the harmonics about an invariant state in the Weyl gauge as a FortNum BDF
    !! problem (docs/vrmhd-section.md#time-evolution). The Newton steps are solved by FGMRES with
    !! the exact linearisation, preconditioned by the harmonics without their coupling. Once the
    !! harmonics are too large for that, the coupled linearisation is factored.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use milca_vrmhd_parameters, only: vrmhd_parameters_t
    use milca_vrmhd_fourier, only: vrmhd_fourier_t, vrmhd_fourier_jacobian, vrmhd_fourier_data, &
        vrmhd_fourier_wavenumber
    use milca_vrmhd_fourier_nonlinear, only: vrmhd_fourier_nonlinear_residual, &
        vrmhd_fourier_nonlinear_jacobian
    use fortnum_ode_bdf, only: bdf_problem_t
    use fortsparse, only: csc_t, csc_from_triplet, sparse_solver_t, sparse_factor, sparse_refactor, &
        sparse_solve, fortsparse_status_t, status_ok, FORTSPARSE_LU_SUPERNODAL
    implicit none
    private
    public :: vrmhd_fourier_evolve_t, vrmhd_fourier_evolve_build, vrmhd_fourier_evolve_expand
    public :: vrmhd_fourier_energies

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
        real(dp), allocatable :: u(:), ud(:)
        real(dp) :: alpha = 0, factored_alpha = 0
        type(sparse_solver_t) :: solver
    contains
        procedure :: evaluate => fourier_evaluate
        procedure :: linearize => fourier_linearize
        procedure :: apply => fourier_apply
        procedure :: precondition => fourier_precondition
    end type
contains
    subroutine vrmhd_fourier_evolve_build(problem, op, p, source, load, lift, angles, status)
        !! source, load: of the invariant section. lift: coefficients whose fixed ones are kept.
        !! angles: points on the orbit, at least 4 times the highest harmonic plus 1.
        type(vrmhd_fourier_evolve_t), intent(out) :: problem
        type(vrmhd_fourier_t), intent(in), target :: op
        type(vrmhd_parameters_t), intent(in) :: p
        real(dp), intent(in) :: source(:, :, :), load(:), lift(:)
        integer, intent(in) :: angles
        integer, intent(out) :: status
        integer :: b
        status = 1
        if (angles < 4*maxval(op%harmonic) + 1 .or. size(lift) /= op%ndof) return
        problem%op => op; problem%p = p
        problem%source = spread(source, 2, angles)
        allocate (problem%load(op%ndof), source=0.0_dp)
        do b = 1, size(op%harmonic)
            if (op%harmonic(b) == 0) problem%load(op%offset(b) + 1:op%offset(b) + op%section%ndof) = load
        end do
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
        status = 0
        if (self%factorizations > 0 .and. self%products <= self%krylov_refactor .and. &
            abs(alpha - self%factored_alpha) <= self%shift_tolerance*abs(self%factored_alpha)) then
            self%products = 0
            return
        end if
        same_pattern = self%factorizations > 0
        if (self%products > self%krylov_refactor .and. .not. self%coupled) then
            self%coupled = .true.; same_pattern = .false.
        end if
        self%products = 0
        if (self%coupled) then
            call vrmhd_fourier_nonlinear_jacobian(self%op, self%p, self%u, self%ud, self%source, &
                alpha, jacobian, status)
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
        real(dp), allocatable :: du(:), r(:), jv(:)
        integer :: status
        self%products = self%products + 1
        allocate (r(self%op%ndof), jv(self%op%ndof))
        du = unpack(input, self%free, 0*self%u)
        call vrmhd_fourier_nonlinear_residual(self%op, self%p, self%u, self%ud, du, self%alpha*du, &
            self%source, r, jv, status)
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
end module milca_vrmhd_fourier_evolve
