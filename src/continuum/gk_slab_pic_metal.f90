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
    use milca_gk_slab_pic, only: gk_slab_pic_fit, gk_slab_pic_markers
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
        real(c_float), pointer :: buf_r(:), d
        complex(c_float_complex), pointer :: buf_c(:), f
        integer(c_int32_t), pointer :: stage_index
        type(params_t), pointer :: par
        type(metal_kernel_t) :: k_partial, k_field, k_stage, k_rescale
        type(metal_buffer_t) :: a, y, acc, bv, bj0, bom, partial, bf, bpar, bd, bs(4)
        type(params_t) :: probe
        integer(int64) :: n_partial, rbytes, cbytes
        real(dp) :: den
        integer :: s

        omega = 0
        call gk_slab_pic_markers(p, n, seed, v, j0, om, den)
        n_partial = (n + group - 1)/group
        rbytes = n*c_sizeof(0.0_c_float)
        cbytes = 2*rbytes
        call metal_kernel_compile(ctx, msl, 'partial_sums', k_partial, status)
        if (status%code == FORTNUM_OK) call metal_kernel_compile(ctx, msl, 'field', k_field, status)
        if (status%code == FORTNUM_OK) call metal_kernel_compile(ctx, msl, 'stage', k_stage, status)
        if (status%code == FORTNUM_OK) &
            call metal_kernel_compile(ctx, msl, 'rescale', k_rescale, status)
        if (status%code == FORTNUM_OK) call create(a, cbytes)
        if (status%code == FORTNUM_OK) call create(y, cbytes)
        if (status%code == FORTNUM_OK) call create(acc, cbytes)
        if (status%code == FORTNUM_OK) call create(bv, rbytes)
        if (status%code == FORTNUM_OK) call create(bj0, rbytes)
        if (status%code == FORTNUM_OK) call create(bom, rbytes)
        if (status%code == FORTNUM_OK) call create(partial, 2*n_partial*c_sizeof(0.0_c_float))
        if (status%code == FORTNUM_OK) call create(bf, 2*c_sizeof(0.0_c_float))
        if (status%code == FORTNUM_OK) call create(bpar, c_sizeof(probe))
        if (status%code == FORTNUM_OK) call create(bd, c_sizeof(0.0_c_float))
        do s = 1, 4
            if (status%code == FORTNUM_OK) call create(bs(s), c_sizeof(0_c_int32_t))
        end do
        if (status%code == FORTNUM_OK) then
            call c_f_pointer(metal_buffer_contents(bv), buf_r, [n])
            buf_r = real(v, c_float)
            call c_f_pointer(metal_buffer_contents(bj0), buf_r, [n])
            buf_r = real(j0, c_float)
            call c_f_pointer(metal_buffer_contents(bom), buf_r, [n])
            buf_r = real(om, c_float)
            call c_f_pointer(metal_buffer_contents(a), buf_c, [n])
            buf_c = cmplx(j0, kind=c_float_complex)
            call c_f_pointer(metal_buffer_contents(y), buf_c, [n])
            buf_c = cmplx(j0, kind=c_float_complex)
            call c_f_pointer(metal_buffer_contents(bpar), par)
            par = params_t(n, int(n_partial, c_int32_t), real(p%k_par, c_float), &
                real(1/(n*den), c_float), real(dt, c_float))
            do s = 1, 4
                call c_f_pointer(metal_buffer_contents(bs(s)), stage_index)
                stage_index = s - 1
            end do
            call c_f_pointer(metal_buffer_contents(bd), d)
            call c_f_pointer(metal_buffer_contents(bf), f)
            call gk_slab_pic_fit(nint(t_end/dt), dt, step, field, rescale, omega)
        end if

        call metal_kernel_free(k_partial)
        call metal_kernel_free(k_field)
        call metal_kernel_free(k_stage)
        call metal_kernel_free(k_rescale)
        call metal_buffer_free(a)
        call metal_buffer_free(y)
        call metal_buffer_free(acc)
        call metal_buffer_free(bv)
        call metal_buffer_free(bj0)
        call metal_buffer_free(bom)
        call metal_buffer_free(partial)
        call metal_buffer_free(bf)
        call metal_buffer_free(bpar)
        call metal_buffer_free(bd)
        do s = 1, 4
            call metal_buffer_free(bs(s))
        end do
    contains
        subroutine create(buffer, nbytes)
            type(metal_buffer_t), intent(out) :: buffer
            integer(int64), intent(in) :: nbytes
            call metal_buffer_create(ctx, nbytes, buffer, status)
        end subroutine create

        ! Records phi of y into bf.
        subroutine reduce()
            if (status%code == FORTNUM_OK) call metal_launch_1d(ctx, k_partial, &
                int(n, int64), group, [y, bj0, bpar, partial], status)
            if (status%code == FORTNUM_OK) call metal_launch_1d(ctx, k_field, &
                int(group, int64), group, [partial, bpar, bf], status)
        end subroutine reduce

        ! One RK4 step, recorded without a wait.
        subroutine step()
            integer :: i
            do i = 1, 4
                call reduce()
                if (status%code == FORTNUM_OK) call metal_launch_1d(ctx, k_stage, &
                    int(n, int64), group, [a, y, acc, bv, bj0, bom, bpar, bf, bs(i)], &
                    status)
            end do
        end subroutine step

        ! y equals a after a step and after a rescale.
        complex(dp) function field() result(phi)
            phi = 1
            call reduce()
            if (status%code == FORTNUM_OK) call metal_synchronize(ctx, status)
            if (status%code == FORTNUM_OK) phi = cmplx(f, kind=dp)
        end function field

        ! Follows a field() wait, so no recorded launch still reads d.
        subroutine rescale(divisor)
            real(dp), intent(in) :: divisor
            if (status%code /= FORTNUM_OK) return
            d = real(divisor, c_float)
            call metal_launch_1d(ctx, k_rescale, int(n, int64), group, &
                [a, y, bpar, bd], status)
        end subroutine rescale
    end subroutine gk_slab_pic_metal_frequency

end module milca_gk_slab_pic_metal
