!> GK0 particle representation on an Apple GPU: the markers and the late-window
!! fit of milca_gk_slab_pic, with the RK4 steps in float32 on Metal (Apple GPUs
!! have no float64). One RK4 stage is three launches: tree partial sums of
!! J0_p y_p per threadgroup of 256, their sum phi, and the marker update
!!   k_p = -i (k_par v_p y_p + (k_par v_p - omega_T,p) J0_p phi),
!! which also accumulates k1 + 2 k2 + 2 k3 + k4 and forms the next stage
!! input. The host waits only where the fit reads phi, every 100 steps.
module milca_gk_slab_pic_metal
    use, intrinsic :: iso_c_binding, only: c_float, c_float_complex, c_int32_t, &
        c_f_pointer, c_sizeof
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use fortnum_metal, only: metal_buffer_t, metal_context_t, metal_kernel_t, &
        metal_buffer_contents, metal_buffer_create, metal_buffer_free, &
        metal_kernel_compile, metal_kernel_free, metal_launch_1d, metal_synchronize
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_gk_slab, only: gk_slab_t
    use milca_gk_slab_pic, only: gk_slab_pic_fit, gk_slab_pic_markers, gk_slab_pic_run_t
    implicit none
    private
    public :: gk_slab_pic_metal_frequency

    integer, parameter :: group = 256
    character(*), parameter :: nl = new_line('a')
    character(*), parameter :: msl = &
        '#include <metal_stdlib>' // nl // &
        'using namespace metal;' // nl // &
        'struct params { uint n; uint n_partial; float k; float inv_nden; float dt; };' // nl // &
        'constant uint G = 256;' // nl // &
        'kernel void partial_sums(device const float2 *y [[buffer(0)]],' // nl // &
        '    device const float *j0 [[buffer(1)]], device const params &p [[buffer(2)]],' // nl // &
        '    device float2 *partial [[buffer(3)]], uint gid [[thread_position_in_grid]],' // nl // &
        '    uint lid [[thread_position_in_threadgroup]],' // nl // &
        '    uint tg [[threadgroup_position_in_grid]]) {' // nl // &
        '    threadgroup float2 s[G];' // nl // &
        '    s[lid] = gid < p.n ? j0[gid] * y[gid] : float2(0.0f);' // nl // &
        '    for (uint h = G / 2; h > 0; h /= 2) {' // nl // &
        '        threadgroup_barrier(mem_flags::mem_threadgroup);' // nl // &
        '        if (lid < h) s[lid] += s[lid + h];' // nl // &
        '    }' // nl // &
        '    if (lid == 0) partial[tg] = s[0];' // nl // &
        '}' // nl // &
        'kernel void field(device const float2 *partial [[buffer(0)]],' // nl // &
        '    device const params &p [[buffer(1)]], device float2 *f [[buffer(2)]],' // nl // &
        '    uint lid [[thread_position_in_threadgroup]]) {' // nl // &
        '    threadgroup float2 s[G];' // nl // &
        '    float2 acc = float2(0.0f);' // nl // &
        '    for (uint i = lid; i < p.n_partial; i += G) acc += partial[i];' // nl // &
        '    s[lid] = acc;' // nl // &
        '    for (uint h = G / 2; h > 0; h /= 2) {' // nl // &
        '        threadgroup_barrier(mem_flags::mem_threadgroup);' // nl // &
        '        if (lid < h) s[lid] += s[lid + h];' // nl // &
        '    }' // nl // &
        '    if (lid == 0) f[0] = s[0] * p.inv_nden;' // nl // &
        '}' // nl // &
        'kernel void stage(device float2 *a [[buffer(0)]], device float2 *y [[buffer(1)]],' // nl // &
        '    device float2 *acc [[buffer(2)]], device const float *v [[buffer(3)]],' // nl // &
        '    device const float *j0 [[buffer(4)]], device const float *om [[buffer(5)]],' // nl // &
        '    device const params &p [[buffer(6)]], device const float2 *f [[buffer(7)]],' // nl // &
        '    device const uint &s [[buffer(8)]], uint gid [[thread_position_in_grid]]) {' // nl // &
        '    if (gid >= p.n) return;' // nl // &
        '    float kv = p.k * v[gid];' // nl // &
        '    float c = (kv - om[gid]) * j0[gid];' // nl // &
        '    float2 z = kv * y[gid] + c * f[0];' // nl // &
        '    float2 k = float2(z.y, -z.x);' // nl // &
        '    if (s == 0) { acc[gid] = k; y[gid] = a[gid] + p.dt / 2 * k; }' // nl // &
        '    else if (s == 1) { acc[gid] += 2 * k; y[gid] = a[gid] + p.dt / 2 * k; }' // nl // &
        '    else if (s == 2) { acc[gid] += 2 * k; y[gid] = a[gid] + p.dt * k; }' // nl // &
        '    else { float2 an = a[gid] + p.dt / 6 * (acc[gid] + k); a[gid] = an; y[gid] = an; }' // nl // &
        '}' // nl // &
        'kernel void rescale(device float2 *a [[buffer(0)]], device float2 *y [[buffer(1)]],' // nl // &
        '    device const params &p [[buffer(2)]], device const float &d [[buffer(3)]],' // nl // &
        '    uint gid [[thread_position_in_grid]]) {' // nl // &
        '    if (gid >= p.n) return;' // nl // &
        '    float2 an = a[gid] / d;' // nl // &
        '    a[gid] = an; y[gid] = an;' // nl // &
        '}' // nl

    type, bind(c) :: params_t
        integer(c_int32_t) :: n, n_partial
        real(c_float) :: k, inv_nden, dt
    end type params_t

    !> Kernels, buffers and the first error of one run.
    type, extends(gk_slab_pic_run_t) :: metal_run_t
        type(metal_context_t) :: ctx
        integer :: n
        type(metal_kernel_t) :: k_partial, k_field, k_stage, k_rescale
        type(metal_buffer_t) :: a, y, acc, bv, bj0, bom, partial, bf, bpar, bd, bs(4)
        real(c_float), pointer :: d => null()
        complex(c_float_complex), pointer :: f => null()
        type(fortnum_status_t) :: status
    contains
        procedure :: step
        procedure :: field
        procedure :: rescale
    end type metal_run_t

contains

    !> As gk_slab_pic_frequency, with the RK4 steps on the Metal device of ctx.
    subroutine gk_slab_pic_metal_frequency(ctx, p, n, seed, dt, t_end, omega, status)
        type(metal_context_t), intent(in) :: ctx
        type(gk_slab_t), intent(in) :: p
        integer, intent(in) :: n
        integer(int64), intent(in) :: seed
        real(dp), intent(in) :: dt, t_end
        complex(dp), intent(out) :: omega
        type(fortnum_status_t), intent(out) :: status
        real(dp), allocatable :: v(:), j0(:), om(:)
        real(c_float), pointer :: buf_r(:)
        complex(c_float_complex), pointer :: buf_c(:)
        integer(c_int32_t), pointer :: stage_index
        type(params_t), pointer :: par
        type(metal_run_t) :: run
        type(params_t) :: probe
        integer(int64) :: n_partial, rbytes, cbytes
        real(dp) :: den
        integer :: s

        omega = 0
        call gk_slab_pic_markers(p, n, seed, v, j0, om, den)
        n_partial = (n + group - 1)/group
        rbytes = n*c_sizeof(0.0_c_float)
        cbytes = 2*rbytes
        call metal_kernel_compile(ctx, msl, 'partial_sums', run%k_partial, status)
        if (status%code == FORTNUM_OK) &
            call metal_kernel_compile(ctx, msl, 'field', run%k_field, status)
        if (status%code == FORTNUM_OK) &
            call metal_kernel_compile(ctx, msl, 'stage', run%k_stage, status)
        if (status%code == FORTNUM_OK) &
            call metal_kernel_compile(ctx, msl, 'rescale', run%k_rescale, status)
        if (status%code == FORTNUM_OK) call create(run%a, cbytes)
        if (status%code == FORTNUM_OK) call create(run%y, cbytes)
        if (status%code == FORTNUM_OK) call create(run%acc, cbytes)
        if (status%code == FORTNUM_OK) call create(run%bv, rbytes)
        if (status%code == FORTNUM_OK) call create(run%bj0, rbytes)
        if (status%code == FORTNUM_OK) call create(run%bom, rbytes)
        if (status%code == FORTNUM_OK) call create(run%partial, 2*n_partial*c_sizeof(0.0_c_float))
        if (status%code == FORTNUM_OK) call create(run%bf, 2*c_sizeof(0.0_c_float))
        if (status%code == FORTNUM_OK) call create(run%bpar, c_sizeof(probe))
        if (status%code == FORTNUM_OK) call create(run%bd, c_sizeof(0.0_c_float))
        do s = 1, 4
            if (status%code == FORTNUM_OK) call create(run%bs(s), c_sizeof(0_c_int32_t))
        end do
        if (status%code == FORTNUM_OK) then
            call c_f_pointer(metal_buffer_contents(run%bv), buf_r, [n])
            buf_r = real(v, c_float)
            call c_f_pointer(metal_buffer_contents(run%bj0), buf_r, [n])
            buf_r = real(j0, c_float)
            call c_f_pointer(metal_buffer_contents(run%bom), buf_r, [n])
            buf_r = real(om, c_float)
            call c_f_pointer(metal_buffer_contents(run%a), buf_c, [n])
            buf_c = cmplx(j0, kind=c_float_complex)
            call c_f_pointer(metal_buffer_contents(run%y), buf_c, [n])
            buf_c = cmplx(j0, kind=c_float_complex)
            call c_f_pointer(metal_buffer_contents(run%bpar), par)
            par = params_t(n, int(n_partial, c_int32_t), real(p%k_par, c_float), &
                real(1/(n*den), c_float), real(dt, c_float))
            do s = 1, 4
                call c_f_pointer(metal_buffer_contents(run%bs(s)), stage_index)
                stage_index = s - 1
            end do
            call c_f_pointer(metal_buffer_contents(run%bd), run%d)
            call c_f_pointer(metal_buffer_contents(run%bf), run%f)
            run%ctx = ctx
            run%n = n
            run%status = status
            call gk_slab_pic_fit(run, nint(t_end/dt), dt, omega)
            status = run%status
        end if

        call metal_kernel_free(run%k_partial)
        call metal_kernel_free(run%k_field)
        call metal_kernel_free(run%k_stage)
        call metal_kernel_free(run%k_rescale)
        call metal_buffer_free(run%a)
        call metal_buffer_free(run%y)
        call metal_buffer_free(run%acc)
        call metal_buffer_free(run%bv)
        call metal_buffer_free(run%bj0)
        call metal_buffer_free(run%bom)
        call metal_buffer_free(run%partial)
        call metal_buffer_free(run%bf)
        call metal_buffer_free(run%bpar)
        call metal_buffer_free(run%bd)
        do s = 1, 4
            call metal_buffer_free(run%bs(s))
        end do
    contains
        subroutine create(buffer, nbytes)
            type(metal_buffer_t), intent(out) :: buffer
            integer(int64), intent(in) :: nbytes
            call metal_buffer_create(ctx, nbytes, buffer, status)
        end subroutine create
    end subroutine gk_slab_pic_metal_frequency

    ! Records phi of y into bf.
    subroutine reduce(self)
        type(metal_run_t), intent(inout) :: self
        if (self%status%code == FORTNUM_OK) call metal_launch_1d(self%ctx, self%k_partial, &
            int(self%n, int64), group, [self%y, self%bj0, self%bpar, self%partial], self%status)
        if (self%status%code == FORTNUM_OK) call metal_launch_1d(self%ctx, self%k_field, &
            int(group, int64), group, [self%partial, self%bpar, self%bf], self%status)
    end subroutine reduce

    ! One RK4 step, recorded without a wait.
    subroutine step(self)
        class(metal_run_t), intent(inout) :: self
        integer :: i
        do i = 1, 4
            call reduce(self)
            if (self%status%code == FORTNUM_OK) call metal_launch_1d(self%ctx, self%k_stage, &
                int(self%n, int64), group, [self%a, self%y, self%acc, self%bv, self%bj0, &
                self%bom, self%bpar, self%bf, self%bs(i)], self%status)
        end do
    end subroutine step

    ! y equals a after a step and after a rescale.
    subroutine field(self, phi)
        class(metal_run_t), intent(inout) :: self
        complex(dp), intent(out) :: phi
        phi = 1
        call reduce(self)
        if (self%status%code == FORTNUM_OK) call metal_synchronize(self%ctx, self%status)
        if (self%status%code == FORTNUM_OK) phi = cmplx(self%f, kind=dp)
    end subroutine field

    ! Follows a field() wait, so no recorded launch still reads d.
    subroutine rescale(self, divisor)
        class(metal_run_t), intent(inout) :: self
        real(dp), intent(in) :: divisor
        if (self%status%code /= FORTNUM_OK) return
        self%d = real(divisor, c_float)
        call metal_launch_1d(self%ctx, self%k_rescale, int(self%n, int64), group, &
            [self%a, self%y, self%bpar, self%bd], self%status)
    end subroutine rescale

end module milca_gk_slab_pic_metal
