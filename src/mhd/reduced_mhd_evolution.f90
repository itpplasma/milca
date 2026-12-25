module milca_reduced_mhd_evolution
    ! Time evolution of reduced MHD in an external field on the NN2 mesh
    ! (docs/reduced-mhd-nn2.md, "Evolution"). With the steady rows R, the motion of the
    ! pressure V and the constant matrix M of the time derivatives
    !     M dx/dt + R(x) + V(x) = load.
    ! u, the drift and p carry time derivatives. Ampere's law and the
    ! definition of W have none, so M is singular.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_equilibrium_nonnested, only: free_b_field_t
    use milca_nonnested_coupled, only: nc_problem_t, nc_report_t, newton_system_t, &
        newton_factor_t, nc_newton
    use milca_reduced_mhd, only: rm_layout_t, rm_layout, rm_fixed, rm_motion_t, rm_residual, &
        rm_jacobian
    use fortsparse, only: csc_t, csc_matvec, sparse_destroy
    implicit none
    private
    public :: rm_evolution_t, rm_evolution_init, rm_step, rm_evolve

    !> One stage: R(x) + V(x) + shift M (x - base) = load, shift = motion%shift.
    type, extends(newton_system_t) :: rm_evolution_t
        type(free_b_field_t), pointer :: field => null()
        type(nc_problem_t), pointer :: problem => null()
        type(rm_motion_t) :: motion
        type(csc_t) :: mass
        real(dp), allocatable :: weak(:), base(:)
        !> Rates of the wall data, constant in time. Without them the wall data stay.
        real(dp), allocatable :: wall_rate(:)
        !> Smallest norm of u that the error of a step is relative to, for a field that starts at 0
        real(dp) :: least = tiny(1.0_dp)
    contains
        procedure :: residual => stage_residual
        procedure :: jacobian => stage_jacobian
        final :: evolution_free
    end type rm_evolution_t
contains
    impure elemental subroutine evolution_free(self)
        type(rm_evolution_t), intent(inout) :: self
        if (.not. associated(self%kept)) return
        if (self%kept%factored) call sparse_destroy(self%kept%solver)
        deallocate (self%kept)
    end subroutine evolution_free

    subroutine rm_evolution_init(self, field, problem, motion, status, load)
        ! field and problem have to outlive self, which must not be copied, because it owns
        ! its factor. load: weak load of rm_residual.
        type(rm_evolution_t), intent(out) :: self
        type(free_b_field_t), intent(in), target :: field
        type(nc_problem_t), intent(in), target :: problem
        type(rm_motion_t), intent(in) :: motion
        integer, intent(out) :: status
        real(dp), intent(in), optional :: load(:)
        type(rm_layout_t) :: lay
        type(rm_motion_t) :: only
        real(dp), allocatable :: zero(:)
        integer :: i
        lay = rm_layout(field, motion)
        self%field => field; self%problem => problem; self%motion = motion
        allocate (self%kept)
        only = motion
        only%shift = 1; only%mass_only = .true.
        allocate (zero(lay%n), source=0.0_dp)
        call rm_jacobian(field, problem, zero, self%mass, status, only)
        if (status /= 0) return
        self%weak = zero
        if (present(load)) then
            status = 1
            if (size(load) /= lay%n) return
            self%weak = load
            status = 0
        end if
        self%mask = rm_fixed(field, motion)
        self%load = merge(0.0_dp, abs(self%weak), self%mask)
        self%rep = [(i, i=1, lay%n)]
        self%before = [(i*lay%nv, i=0, lay%fields - 1)]
        self%last = [(i*lay%nv, i=1, lay%fields)]
    end subroutine rm_evolution_init

    subroutine rm_step(self, x, dt, error, report, status, tol)
        ! One step of the stiffly accurate, L-stable method of order 2 with two implicit
        ! stages and g = 1 - 1/sqrt(2):
        !     M (x1 - x)/(g dt) + N(x1) = 0,   k = (x1 - x)/(g dt),
        !     M (x2 - x - (1 - g) dt k)/(g dt) + N(x2) = 0,
        ! N the other rows. x2 meets the rows without a time derivative at the new time. The
        ! wall data are those of x and move with wall_rate. error is the difference to the solution x + dt k of
        ! order 1 in u, for the axisymmetric and the helical part each relative to that part.
        ! x is unchanged if status is not 0.
        type(rm_evolution_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:)
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: error
        type(nc_report_t), intent(out) :: report
        integer, intent(out) :: status
        real(dp), intent(in), optional :: tol
        real(dp), parameter :: g = 1 - sqrt(0.5_dp)
        integer, parameter :: steps = 12
        type(rm_layout_t) :: lay
        real(dp), allocatable :: rate(:), y(:)
        real(dp) :: target
        character(160) :: why
        status = 1; error = huge(1.0_dp)
        if (size(x) /= size(self%mask) .or. .not. dt > 0) return
        target = 1.0e-11_dp
        if (present(tol)) target = tol
        self%motion%shift = 1/(g*dt)
        y = x
        call stage(x, g*dt)
        if (status /= 0) return
        rate = (y - x)/(g*dt)
        call stage(x + (1 - g)*dt*rate, dt)
        if (status /= 0) return
        lay = rm_layout(self%field, self%motion)
        error = max(relative(lay%iu + 1, lay%iu + lay%n0), &
            relative(lay%iu + lay%n0 + 1, lay%iu + lay%nv))
        x = y
    contains
        subroutine stage(base, time)
            real(dp), intent(in) :: base(:), time
            self%base = base
            if (allocated(self%wall_rate)) where (self%mask) y = x + time*self%wall_rate
            call nc_newton(self, y, report, status, target, steps, why)
            if (status /= 0) report%message = why
        end subroutine stage

        real(dp) function relative(first, last)
            integer, intent(in) :: first, last
            relative = norm2(y(first:last) - x(first:last) - dt*rate(first:last)) &
                /max(norm2(y(first:last)), self%least)
        end function relative
    end subroutine rm_step

    subroutine rm_evolve(self, x, duration, dt, tol, report, steps, status)
        ! Steps over duration with an error of at most tol each. dt: first step on entry,
        ! the step the error allows next on return. On failure x is the last state reached.
        type(rm_evolution_t), intent(inout) :: self
        real(dp), intent(inout) :: x(:), dt
        real(dp), intent(in) :: duration, tol
        type(nc_report_t), intent(out) :: report
        integer, intent(out) :: steps, status
        real(dp), allocatable :: y(:)
        real(dp) :: t, h, error
        t = 0; steps = 0; status = 1
        if (.not. (duration > 0 .and. dt > 0 .and. tol > 0)) return
        do while (t < duration)
            h = min(dt, duration - t)
            if (h < 1.0e-10_dp*duration) exit
            y = x
            call rm_step(self, y, h, error, report, status)
            if (status /= 0) then
                ! Newton's method started too far from the end of the step.
                if (h < 1.0e-6_dp*duration) return
                dt = h/4
                cycle
            end if
            ! The error grows with the square of the step.
            dt = h*min(3.0_dp, max(0.2_dp, 0.9_dp*sqrt(tol/max(error, tiny(1.0_dp)))))
            if (error > tol) cycle
            x = y; t = t + h; steps = steps + 1
        end do
        status = 0
    end subroutine rm_evolve

    subroutine stage_residual(self, x, r, status)
        class(rm_evolution_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: r(:)
        integer, intent(out) :: status
        call rm_residual(self%field, self%problem, x, r, status, self%weak, self%motion)
        if (status /= 0) return
        r = r + self%motion%shift*csc_matvec(self%mass, x - self%base)
        where (self%mask) r = 0
    end subroutine stage_residual

    subroutine stage_jacobian(self, x, jac, status)
        class(rm_evolution_t), intent(in) :: self
        real(dp), intent(in) :: x(:)
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        call rm_jacobian(self%field, self%problem, x, jac, status, self%motion)
    end subroutine stage_jacobian
end module milca_reduced_mhd_evolution
