!> The linear system of surface_transport on one GPU (dk_surface_gpu.cu, docs/drift-kinetics.md,
!> "A surface on the GPU"): the same discrete equations and the same preconditioner as on the CPU,
!> for several right-hand sides at once.
module milca_dk_surface_gpu
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_int, c_double, c_loc, c_associated
    use milca_dk_mono, only: mono_factor_t, mono_degrees
    implicit none
    private
    public :: surface_device_t, surface_gpu_t, surface_gpu_init, surface_gpu_factor, surface_gpu_solve, surface_gpu_free
    !> Status: GPU_ABSENT without MILCA_ENABLE_CUDA or a card, GPU_STALLED without convergence,
    !> GPU_SINGULAR from the elimination, otherwise codes of the card
    integer, parameter, public :: GPU_OK = 0, GPU_SINGULAR = 1, GPU_ABSENT = -1, GPU_STALLED = -2

    !> Part of the largest streaming factor added to the collision rates of degrees l > 0 in the
    !> preconditioner. Without collisions the Schur complements span a range of (streaming/rate)^2,
    !> which single precision does not hold: 3e-3 lets the elimination run in single precision, 1e-3
    !> the product with rounded inverses. The equation that is solved does not change, and up to
    !> 3e-3 the iterations grow by less than half (docs/drift-kinetics.md).
    real(dp), parameter :: floor_single = 3.0e-3_dp, floor_double = 1.0e-3_dp

    !> Where surface_transport solves
    type :: surface_device_t
        !> Bits of the matrices of the preconditioner on a GPU, 32 or 64. 0: on the CPU
        integer :: bits = 0
        !> Memory of the card for them [GB], 0: what is free. The rest stays in the memory of the
        !> host and passes through the card in every iteration.
        real(dp) :: memory = 0
    end type surface_device_t

    type :: surface_gpu_t
        private
        type(c_ptr) :: handle = c_null_ptr
        integer :: n = 0, lmax = 0, nm = 0
        real(dp) :: floor = 0
    contains
        final :: surface_gpu_free
    end type surface_gpu_t

    interface
        integer(c_int) function dk_gpu_create(sizes, arrays, bits, elimination, reserve, most, &
                handle) bind(c)
            import :: c_int, c_double, c_ptr
            integer(c_int), intent(in) :: sizes(*)
            type(c_ptr), intent(in) :: arrays(*)
            integer(c_int), value :: bits, elimination
            real(c_double), value :: reserve, most
            type(c_ptr), intent(out) :: handle
        end function dk_gpu_create
        integer(c_int) function dk_gpu_factor(handle, basis, v, inverse, rate, omega) bind(c)
            import :: c_int, c_double, c_ptr
            type(c_ptr), value :: handle
            integer(c_int), value :: basis
            real(c_double), intent(in) :: v(*), inverse(*), rate(*), omega(*)
        end function dk_gpu_factor
        integer(c_int) function dk_gpu_solve(handle, transposed, columns, rhs, x, tolerance, most, &
                iterations, residual, state) bind(c)
            import :: c_int, c_double, c_ptr
            type(c_ptr), value :: handle
            integer(c_int), value :: transposed, columns, most
            real(c_double), intent(in) :: rhs(*)
            real(c_double), intent(out) :: x(*), residual(*)
            real(c_double), value :: tolerance
            integer(c_int), intent(out) :: iterations(*), state(*)
        end function dk_gpu_solve
        subroutine dk_gpu_destroy(handle) bind(c)
            import :: c_ptr
            type(c_ptr), value :: handle
        end subroutine dk_gpu_destroy
    end interface
contains

    !> geo: surface of mono_surface_point, coll(nm, nm, 0:lmax), ratio(nm) and electric(nm) the
    !> collision rows, streaming factors and electric rates of the speed nodes. accurate: elimination
    !> in double precision. columns: right-hand sides at once, for the memory of their vectors.
    subroutine surface_gpu_init(s, geo, coll, ratio, electric, bases, device, accurate, columns, &
            status)
        type(surface_gpu_t), intent(inout) :: s
        type(mono_factor_t), intent(in) :: geo
        real(dp), intent(in), target :: coll(:, :, 0:), ratio(:), electric(:)
        integer, intent(in) :: bases, columns
        type(surface_device_t), intent(in) :: device
        logical, intent(in) :: accurate
        integer, intent(out) :: status
        real(dp), allocatable, target :: dtheta(:, :), dzeta(:, :), stream(:), mirror(:), weight(:), &
            advection(:), degree(:, :), drift_zeta(:)
        integer :: l, sizes(6)
        real(dp) :: reserve
        call surface_gpu_free(s)
        s%n = geo%n; s%lmax = geo%lmax; s%nm = size(ratio)
        stream = geo%p%stream; mirror = geo%p%mirror; weight = geo%p%weight
        drift_zeta = [geo%drift_zeta]
        allocate (advection(s%n), source=0.0_dp)
        if (allocated(geo%advection)) advection = geo%advection
        if (allocated(geo%dtheta)) then
            dtheta = geo%dtheta; dzeta = geo%dzeta
        else
            dtheta = geo%d
            allocate (dzeta(1, 1), source=0.0_dp)
        end if
        allocate (degree(0:s%lmax, 4))
        call mono_degrees([(l, l=0, s%lmax)], degree(:, 1), degree(:, 2), degree(:, 3), degree(:, 4))
        sizes = [size(dtheta, 1), size(dzeta, 1), s%lmax + 1, s%nm, bases, &
            merge(1, 0, allocated(geo%exb))]
        ! Work space of the elimination or of two matrices in transit, and 100 Krylov vectors
        reserve = 1.0e-9_dp*(3*8*real(s%n, dp)**2*s%nm &
            + (100*12 + 80)*real(s%n, dp)*(s%lmax + 1)*s%nm*columns) + 1
        status = dk_gpu_create(sizes, [c_loc(dtheta), c_loc(dzeta), c_loc(stream), c_loc(mirror), &
            c_loc(weight), c_loc(advection), c_loc(degree(0, 1)), c_loc(degree(0, 2)), &
            c_loc(degree(0, 3)), c_loc(degree(0, 4)), c_loc(coll), c_loc(ratio), c_loc(electric), &
            c_loc(drift_zeta)], device%bits, merge(64, device%bits, accurate), &
            reserve, device%memory, s%handle)
        s%floor = 0
        if (device%bits == 32) s%floor = merge(floor_double, floor_single, accurate) &
            *maxval(abs(stream))
    end subroutine surface_gpu_init

    !> Inverses of basis: coordinates V^-1 h, rate(0:lmax, nm) and electric rates omega(nm)
    subroutine surface_gpu_factor(s, basis, v, inverse, rate, omega, status)
        type(surface_gpu_t), intent(in) :: s
        integer, intent(in) :: basis
        real(dp), intent(in) :: v(:, :), inverse(:, :), rate(0:, :), omega(:)
        integer, intent(out) :: status
        real(dp) :: raised(0:ubound(rate, 1), size(rate, 2))
        raised = rate
        raised(1:, :) = raised(1:, :) + s%floor
        status = dk_gpu_factor(s%handle, basis - 1, v, inverse, transpose(raised), omega)
    end subroutine surface_gpu_factor

    !> x of every right-hand side and its last unknowns mean(nm, :), with the relative residual
    !> computed in double precision from x
    subroutine surface_gpu_solve(s, transposed, rhs, x, mean, tolerance, most, iterations, &
            residual, status)
        type(surface_gpu_t), intent(in) :: s
        logical, intent(in) :: transposed
        real(dp), intent(in) :: rhs(:, 0:, :, :), tolerance
        real(dp), intent(out) :: x(:, 0:, :, :), mean(:, :), residual(:)
        integer, intent(in) :: most
        integer, intent(out) :: iterations(:), status
        real(dp), allocatable :: b(:, :), u(:, :)
        integer :: c, body, state(size(rhs, 4))
        body = s%n*(s%lmax + 1)*s%nm
        allocate (b(body + s%nm, size(rhs, 4)), u(body + s%nm, size(rhs, 4)))
        do c = 1, size(rhs, 4)
            b(:body, c) = reshape(rhs(:, :, :, c), [body])
            b(body + 1:, c) = 0
        end do
        state = 0; iterations = 0
        status = dk_gpu_solve(s%handle, merge(1, 0, transposed), size(rhs, 4), b, u, tolerance, most, &
            iterations, residual, state)
        if (status /= GPU_OK) return
        do c = 1, size(rhs, 4)
            x(:, :, :, c) = reshape(u(:body, c), shape(x(:, :, :, c)))
            mean(:, c) = u(body + 1:, c)
        end do
        if (any(state /= 0)) status = GPU_STALLED
    end subroutine surface_gpu_solve

    subroutine surface_gpu_free(s)
        type(surface_gpu_t), intent(inout) :: s
        if (c_associated(s%handle)) call dk_gpu_destroy(s%handle)
        s%handle = c_null_ptr
    end subroutine surface_gpu_free
end module milca_dk_surface_gpu
