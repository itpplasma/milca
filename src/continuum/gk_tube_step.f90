!> Right-hand side and RK4 step of the nonlinear flux tube of milca_gk_tube_nonlinear, which describes the model and sets
!! up the state s. cmake/milca_gk_single.cmake writes a second module milca_gk_tube_step_single with real32 from this file.
module milca_gk_tube_step
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_fourier_batch, only: fourier_batch_t, fourier_batch
    use fortnum_ode_rkc, only: rkc_scheme_t
    use milca_gk_tube_leaves, only: gk_tube_potential, gk_tube_advect
    use gk_tube_total_batch_mod, only: gk_tube_total_batch
    use gk_tube_density_batch_mod, only: gk_tube_density_batch
    use gk_tube_current_batch_mod, only: gk_tube_current_batch
    use gk_tube_stream_batch_mod, only: gk_tube_stream_batch
    use gk_tube_rate_batch_mod, only: gk_tube_rate_batch
    use gk_tube_frame_batch_mod, only: gk_tube_frame_batch
    use gk_tube_bracket_batch_mod, only: gk_tube_bracket_batch
    use milca_gk_dougherty, only: dougherty_split, add_left_product, add_right_product
    use omp_lib, only: omp_get_max_threads, omp_get_thread_num
    implicit none
    private
    public :: gk_nl_t, gk_nl_fields, gk_nl_rhs, gk_nl_rk4, gk_nl_dt, gk_nl_chain_apply, gk_nl_moments, gk_nl_add_bracket, &
        gk_nl_add_pair_bracket, gk_nl_combine, gk_nl_collide, gk_nl_v2_rest, ALL_TERMS, COLLISIONLESS, COLLISIONS
    !> Velocities and points in x transformed together, so that the work arrays stay in the cache of a core
    integer, parameter :: BATCH = 16, BLOCK = 16
    !> Chain of n links: plan on its n nz points, and k of exp(i k z) in the order of the transform.
    type :: chain_op_t
        type(fourier_batch_t) :: plan
        real(dp), allocatable :: k(:)
    end type

    !> Arrays of one thread, shaped where they are used: lines of a chain, and rows and grids of the bracket.
    type :: work_t
        real(dp), allocatable, dimension(:) :: h, u, tmp, rows_a, rows_b, rows_d, grid_a, grid_b, grid_d, potential
    end type

    type :: gk_nl_t
        integer :: nx = 0, ny = 0, nv = 0, nmu = 0, nz = 0, nkx = 0, nky = 0, jtwist = 0
        real(dp) :: y0 = 10, x0 = 0, fprim = 0, tprim = 0, tau_ie = 1
        logical :: linear = .true., nonlinear = .true.
        !> Species, over the reference values. Its v and mu are in its own thermal units
        real(dp) :: charge = 1, density = 1, temperature = 1, mass = 1, vt = 1, zt = 1
        !> phi and apar, the fluctuating vector potential, belong to several species and are set by milca_gk_tube_species
        logical :: coupled = .false.
        real(dp) :: d_perp = 0, nu_v = 0, nu_mu = 0, nu = 0
        integer :: p_perp = 2, p_v = 4, p_mu = 6
        real(dp) :: cfl = 0.9_dp, dt_max = 0.05_dp
        logical :: par_fourier = .false., nu_v_kpar = .false.
        !> v^2 of the curvature drift as its matrix among the nv Hermite functions, as in GX, and not as the square at the
        !> nodes. The matrices differ by v2_rest = nv psi psi^T, psi the last function: <v^2> = 2 nv - 1 there, at the nodes nv - 1
        logical :: v2_hermite = .false.
        !> Every mode periodic on the segment, k_x = i/x0 with the given x0
        logical :: periodic = .false.
        real(dp) :: damp_ends = 0, dt_step = 1
        !> The damping at the ends has the rate damp_ends/ends_step, or that over the largest stable step for 0, as in GX
        real(dp) :: ends_step = 0
        !> Strang splitting with s-stage RKC collisions for rkc_stages >= 2
        integer :: rkc_stages = 0
        real(dp) :: rkc_damping = 2.0_dp/13, rate_coll = 0
        type(rkc_scheme_t) :: rkc
        complex(dp), allocatable :: rkc_work(:, :)
        !> Chains of linked modes: k_y index, number of links and the k_x
        !> indices from the left end; per number of links n the transform
        !> on the n nz points of the periodic chain.
        integer :: nchain = 0
        integer, allocatable :: ch_j(:), ch_n(:), ch_i(:, :)
        type(chain_op_t), allocatable :: ops(:)
        real(dp), allocatable :: endw(:, :, :), hvk(:, :)
        !> State G exp(-v^2/4 - mu B/2) on (v, mu, z, k_x, k_y), and time.
        complex(dp), allocatable :: q(:, :, :, :, :)
        real(dp) :: t = 0
        complex(dp), allocatable :: phi(:, :, :), apar(:, :, :)
        real(dp), allocatable :: kx(:), ky(:), v(:), mu(:), bmag(:), dbdz(:)
        real(dp), allocatable :: dv(:, :), hv(:, :), hmu(:, :), v2_rest(:, :)
        real(dp), allocatable :: w(:, :, :), sf(:, :, :), en(:, :, :)
        real(dp), allocatable :: j0(:, :, :, :), den(:, :, :), cvd(:, :, :), gbd(:, :, :), hyp(:, :)
        real(dp), allocatable :: wz(:), fluxfac(:), avgden(:)
        !> Collisions: derivatives in v and, at every point of the line, in mu
        real(dp), allocatable :: lv(:, :), y_matrix(:, :, :), j1(:, :, :, :), kperp2(:, :, :)
        integer, allocatable :: ikx(:), left(:, :), right(:, :), conj_kx(:)
        real(dp) :: dz = 0, gradpar = 1, kxfac = 1, rate_lin = 0
        complex(dp), allocatable :: rate(:, :, :, :, :), stage(:, :, :, :, :), total(:, :, :, :, :)
        type(fourier_batch_t) :: planx, plany
        !> Places of k_x and -k_x among the nx points of the transform
        integer, allocatable :: place(:), mirror(:)
        type(work_t), allocatable :: work(:)
    end type
    !> Parts of the right-hand side.
    integer, parameter :: ALL_TERMS = 0, COLLISIONLESS = 1, COLLISIONS = 2
contains
    !> Work arrays for every thread that a parallel region may have.
    subroutine prepare(s)
        type(gk_nl_t), intent(inout) :: s
        integer :: n, chain, rows, grid
        if (allocated(s%work)) then
            if (size(s%work) >= omp_get_max_threads() .and. (allocated(s%work(0)%rows_a) .or. .not. s%nonlinear)) return
            deallocate (s%work)
        end if
        allocate (s%work(0:omp_get_max_threads() - 1))
        chain = 2*s%nv*s%nmu*s%nz*maxval(s%ch_n(:s%nchain))
        rows = 2*BATCH*s%nx*(2*s%nky - 1); grid = 2*BATCH*BLOCK*s%ny
        !$omp parallel do schedule(static)
        do n = 0, ubound(s%work, 1)
            associate (w => s%work(n))
                allocate (w%h(chain), w%u(chain), w%tmp(max(chain, 2*BATCH*s%nx, grid, 4*s%nx*s%ny)), source=0.0_dp)
                if (s%nonlinear) allocate (w%rows_a(rows), w%rows_b(rows), w%rows_d(rows), w%grid_a(grid), w%grid_b(grid), &
                    w%grid_d(grid), w%potential(4*s%nx*s%ny), source=0.0_dp)
            end associate
        end do
        !$omp end parallel do
    end subroutine prepare

    !> y = op x on every periodically extended chain: op = d/dz (kind 1), |d/dz| (kind 2), or the
    !> streaming -v gradpar d/dz with the filter of nu_v_kpar (kind 3), each part switched by the options,
    !> or the adjoint of it (kind 4). On the real lines k_y = 0 the Nyquist mode takes i k for k_x > 0 and -i k for
    !> k_x < 0, which keeps f(-k_x) = conj f(k_x). Without a derivative electrons could not stream along a potential that
    !> alternates from point to point, and it would grow without a limit.
    subroutine gk_nl_chain_apply(s, kind, x, y)
        type(gk_nl_t), intent(inout) :: s
        integer, intent(in) :: kind
        complex(dp), intent(in), contiguous :: x(:, :, :, :, :)
        complex(dp), intent(out), contiguous :: y(:, :, :, :, :)
        integer :: c
        call prepare(s)
        y(:, :, :, 1, 1) = 0
        !$omp parallel do schedule(dynamic)
        do c = 1, s%nchain
            associate (w => s%work(omp_get_thread_num()))
                call lines(c, s%nv*s%nmu, s%nz*s%ch_n(c), w%u, w%tmp)
            end associate
        end do
        !$omp end parallel do
    contains
        subroutine lines(c, nvel, l, u, tmp)
            integer, intent(in) :: c, nvel, l
            real(dp), intent(inout) :: u(nvel, 2, l), tmp(nvel, 2, l)
            integer :: p, k, i, b
            do p = 1, l
                k = 1 + mod(p - 1, s%nz); i = s%ch_i(1 + (p - 1)/s%nz, c)
                do b = 1, s%nmu
                    u((b - 1)*s%nv + 1:b*s%nv, 1, p) = x(:, b, k, i, s%ch_j(c))%re
                    u((b - 1)*s%nv + 1:b*s%nv, 2, p) = x(:, b, k, i, s%ch_j(c))%im
                end do
            end do
            call chain_derivative(s, kind, c, l, u, tmp)
            do p = 1, l
                k = 1 + mod(p - 1, s%nz); i = s%ch_i(1 + (p - 1)/s%nz, c)
                do b = 1, s%nmu
                    y(:, b, k, i, s%ch_j(c)) = cmplx(u((b - 1)*s%nv + 1:b*s%nv, 1, p), u((b - 1)*s%nv + 1:b*s%nv, 2, p), dp)
                end do
            end do
        end subroutine lines
    end subroutine gk_nl_chain_apply

    !> The operator of gk_nl_chain_apply on the l points of chain c, all velocities u(v, mu; re:im; point) at once.
    subroutine chain_derivative(s, kind, c, l, u, tmp)
        type(gk_nl_t), intent(in) :: s
        integer, intent(in) :: kind, c, l
        real(dp), intent(inout) :: u(s%nv, s%nmu, 2, l), tmp(s%nv, s%nmu, 2, l)
        real(dp) :: x(s%nv, s%nmu, 2), v(s%nv), kd
        integer :: p, b
        v = merge(-1, 1, kind == 4)*s%v
        associate (op => s%ops(s%ch_n(c)))
            call fourier_batch(op%plan, s%nv*s%nmu, -1, u, tmp)
            do p = 1, l
                kd = op%k(p)
                if (s%ch_j(c) == 1 .and. 2*(p - 1) == l .and. s%ikx(s%ch_i(1, c)) < 0) kd = -kd
                x = u(:, :, :, p)/l
                select case (kind)
                case (1)
                    u(:, :, 1, p) = -kd*x(:, :, 2); u(:, :, 2, p) = kd*x(:, :, 1)
                case (2)
                    u(:, :, :, p) = abs(op%k(p))*x
                case default
                    if (s%par_fourier) then
                        do b = 1, s%nmu
                            call gk_tube_stream_batch(s%nv, x(1, b, 1), x(1, b, 2), v, u(1, b, 1, p), u(1, b, 2, p), kd, s%gradpar)
                        end do
                    else
                        u(:, :, :, p) = 0
                    end if
                    if (s%nu_v_kpar .and. s%nu_v > 0) call add_left_product(s%nv, 2*s%nmu, abs(op%k(p)), s%hvk, x, u(1, 1, 1, p))
                end select
            end do
            call fourier_batch(op%plan, s%nv*s%nmu, 1, u, tmp)
        end associate
    end subroutine chain_derivative

    !> int J0 G F_M of the state q, and with current int v_par J0 G F_M, v_par over the reference speed.
    subroutine gk_nl_moments(s, q, density, current)
        type(gk_nl_t), intent(in) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        complex(dp), intent(out) :: density(:, :, :)
        complex(dp), intent(out), optional :: current(:, :, :)
        real(dp) :: x(s%nv, 2), part(s%nv, 2), n(2), c(2)
        integer :: i, j, k, b
        !$omp parallel do collapse(2) schedule(static) private(k, b, x, part, n, c)
        do j = 1, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    n = 0; c = 0
                    do b = 1, s%nmu
                        x(:, 1) = q(:, b, k, i, j)%re; x(:, 2) = q(:, b, k, i, j)%im
                        call gk_tube_density_batch(s%nv, x, x(1, 2), s%w(1, b, k), part, part(1, 2), s%j0(b, k, i, j))
                        n = n + sum(part, 1)
                        if (.not. present(current)) cycle
                        call gk_tube_current_batch(s%nv, x, x(1, 2), s%v, s%w(1, b, k), part, part(1, 2), s%vt, s%j0(b, k, i, j))
                        c = c + sum(part, 1)
                    end do
                    density(k, i, j) = cmplx(n(1), n(2), dp)
                    if (present(current)) current(k, i, j) = cmplx(c(1), c(2), dp)
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine gk_nl_moments

    !> s%phi of the state q by quasineutrality (2). Nothing for a species whose fields others share.
    subroutine gk_nl_fields(s, q)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        complex(dp) :: avg, n_z(s%nz), density(s%nz, s%nkx, s%nky)
        integer :: i, j
        if (s%coupled) return
        call gk_nl_moments(s, q, density)
        do j = 1, s%nky
            do i = 1, s%nkx
                call gk_tube_potential(density(:, i, j)%re, density(:, i, j)%im, 0.0_dp, 0.0_dp, s%tau_ie, s%den(:, i, j), &
                    s%phi(:, i, j)%re, s%phi(:, i, j)%im)
            end do
        end do
        s%phi(:, 1, 1) = 0
        do i = 2, s%nkx
            avg = sum(s%wz*s%phi(:, i, 1))/s%avgden(i)
            n_z = s%phi(:, i, 1)*s%den(:, i, 1)
            call gk_tube_potential(n_z%re, n_z%im, avg%re, avg%im, s%tau_ie, s%den(:, i, 1), s%phi(:, i, 1)%re, &
                s%phi(:, i, 1)%im)
        end do
    end subroutine gk_nl_fields

    !> dq/dt of (1) at the state q; phi is the field of q on return. part:
    !> all terms (default), all but the collisions, or the collisions alone.
    subroutine gk_nl_rhs(s, q, dq, part)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        complex(dp), intent(out), contiguous :: dq(:, :, :, :, :)
        integer, intent(in), optional :: part
        integer :: c, pt
        pt = ALL_TERMS
        if (present(part)) pt = part
        call prepare(s)
        call gk_nl_fields(s, q)
        dq(:, :, :, 1, 1) = 0
        if (s%linear) then
            !$omp parallel do schedule(dynamic)
            do c = 1, s%nchain
                associate (w => s%work(omp_get_thread_num()))
                    call linear_chain(s, q, c, s%nz*s%ch_n(c), pt, w%h, w%u, w%tmp, dq)
                end associate
            end do
            !$omp end parallel do
        else
            !$omp parallel do schedule(static)
            do c = 1, s%nky
                dq(:, :, :, :, c) = 0
            end do
            !$omp end parallel do
        end if
        if (s%nonlinear .and. pt /= COLLISIONS) call gk_nl_add_bracket(s, 1.0_dp, q, s%phi, s%apar, dq)
    end subroutine gk_nl_rhs

    !> Linear right-hand side of GK1 on the l points of chain c, plus dissipation. h: the total of (1) on the chain,
    !> st: streaming with the filter along the line.
    subroutine linear_chain(s, q, c, l, part, h, st, tmp, dq)
        type(gk_nl_t), intent(in) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        integer, intent(in) :: c, l, part
        real(dp), intent(inout), dimension(s%nv, s%nmu, 2, l) :: h, st, tmp
        complex(dp), intent(inout), contiguous :: dq(:, :, :, :, :)
        real(dp), dimension(s%nv, s%nmu, 2) :: x, m, d
        integer :: p, k, i, j, b
        j = s%ch_j(c)
        do p = 1, l
            k = 1 + mod(p - 1, s%nz); i = s%ch_i(1 + (p - 1)/s%nz, c)
            do b = 1, s%nmu
                x(:, b, 1) = q(:, b, k, i, j)%re; x(:, b, 2) = q(:, b, k, i, j)%im
                call gk_tube_total_batch(s%nv, x(1, b, 1), x(1, b, 2), s%v, s%sf(1, b, k), h(1, b, 1, p), h(1, b, 2, p), &
                    s%phi(k, i, j)%re, s%phi(k, i, j)%im, s%apar(k, i, j)%re, s%apar(k, i, j)%im, s%vt, s%zt, s%j0(b, k, i, j))
            end do
        end do
        if (part /= COLLISIONS) then
            ! The filter acts on h as on q: they differ by the Hermite function m = 0, which it keeps.
            if (s%par_fourier .or. s%nu_v_kpar) then
                st = h
                call chain_derivative(s, 3, c, l, st, tmp)
            else
                st = 0
            end if
            if (.not. s%par_fourier) call upwind(s, l, j == 1 .or. s%periodic, h, st)
        end if
        do p = 1, l
            k = 1 + mod(p - 1, s%nz); i = s%ch_i(1 + (p - 1)/s%nz, c)
            d = 0
            if (part /= COLLISIONS) then
                x(:, :, 1) = q(:, :, k, i, j)%re; x(:, :, 2) = q(:, :, k, i, j)%im
                m = 0
                call add_left_product(s%nv, 2*s%nmu, 1.0_dp, s%dv, h(1, 1, 1, p), m)
                if (s%v2_hermite) call gk_nl_v2_rest(s, s%cvd(k, i, j), h(1, 1, 1, p), st(1, 1, 1, p))
                do b = 1, s%nmu
                    call gk_tube_rate_batch(s%nv, x(1, b, 1), x(1, b, 2), h(1, b, 1, p), h(1, b, 2, p), m(1, b, 1), m(1, b, 2), &
                        st(1, b, 1, p), st(1, b, 2, p), s%v, s%sf(1, b, k), d(1, b, 1), d(1, b, 2), s%phi(k, i, j)%re, &
                        s%phi(k, i, j)%im, s%apar(k, i, j)%re, s%apar(k, i, j)%im, s%vt, s%mu(b), s%bmag(k), s%dbdz(k), &
                        s%gradpar, s%cvd(k, i, j), s%gbd(k, i, j), s%ky(j), s%fprim, s%tprim, s%j0(b, k, i, j), s%hyp(i, j), &
                        s%damp_ends/s%dt_step*s%endw(k, i, j))
                end do
                if (s%nu_v > 0 .and. .not. s%nu_v_kpar) call add_left_product(s%nv, 2*s%nmu, 1.0_dp, s%hv, x, d)
                if (s%nu_mu > 0) then
                    call add_right_product(s%nv, s%nmu, s%hmu, x(1, 1, 1), d(1, 1, 1))
                    call add_right_product(s%nv, s%nmu, s%hmu, x(1, 1, 2), d(1, 1, 2))
                end if
            end if
            if (s%nu > 0 .and. part /= COLLISIONLESS) call gk_nl_collide(s, k, i, j, h(1, 1, 1, p), d)
            ! The linear part of dG/dt is zero at the inflow point of a chain end
            ! (GK1's boundary); the E x B term acts there and keeps its invariants.
            if (.not. (s%par_fourier .or. j == 1 .or. s%periodic)) then
                if (p == 1) where (spread(spread(s%v, 2, s%nmu), 3, 2) > 0) d = 0
                if (p == l) where (spread(spread(s%v, 2, s%nmu), 3, 2) < 0) d = 0
            end if
            do b = 1, s%nmu
                dq(:, b, k, i, j) = cmplx(d(:, b, 1), d(:, b, 2), dp)
            end do
        end do
    end subroutine linear_chain

    !> d = d - i drift (v2_rest h).
    subroutine gk_nl_v2_rest(s, drift, h, d)
        type(gk_nl_t), intent(in) :: s
        real(dp), intent(in) :: drift, h(s%nv, s%nmu, 2)
        real(dp), intent(inout) :: d(s%nv, s%nmu, 2)
        real(dp) :: r(s%nv, s%nmu, 2)
        r = 0
        call add_left_product(s%nv, 2*s%nmu, drift, s%v2_rest, h, r)
        d(:, :, 1) = d(:, :, 1) + r(:, :, 2); d(:, :, 2) = d(:, :, 2) - r(:, :, 1)
    end subroutine gk_nl_v2_rest

    !> d = d + C(h) at point k of mode (i, j).
    subroutine gk_nl_collide(s, k, i, j, h, d)
        type(gk_nl_t), intent(in) :: s
        integer, intent(in) :: k, i, j
        real(dp), intent(in) :: h(s%nv, s%nmu, 2)
        real(dp), intent(inout) :: d(s%nv, s%nmu, 2)
        call dougherty_split(s%nv, s%nmu, s%nu, s%v, s%mu, s%bmag(k), s%kperp2(k, i, j), s%j0(1, k, i, j), s%j1(1, k, i, j), &
            s%w(1, 1, k), s%sf(1, 1, k), s%lv, s%y_matrix(1, 1, k), h, d)
    end subroutine gk_nl_collide

    !> st = st - v gradpar dh/dz by upwind differences, with h = 0 beyond the ends unless the chain is periodic.
    subroutine upwind(s, l, periodic, h, st)
        type(gk_nl_t), intent(in) :: s
        integer, intent(in) :: l
        logical, intent(in) :: periodic
        real(dp), intent(in) :: h(s%nv, s%nmu, 2, l)
        real(dp), intent(inout) :: st(s%nv, s%nmu, 2, l)
        real(dp) :: f(s%nv, s%nmu, 2, -2:2), dhz(s%nv, 2), m(s%nv, 2)
        integer :: p, o, at, b
        do p = 1, l
            do o = -2, 2
                at = p + o
                if (periodic) at = 1 + modulo(at - 1, l)
                f(:, :, :, o) = 0
                if (at >= 1 .and. at <= l) f(:, :, :, o) = h(:, :, :, at)
            end do
            do b = 1, s%nmu
                dhz = merge(f(:, b, :, -2) - 6*f(:, b, :, -1) + 3*f(:, b, :, 0) + 2*f(:, b, :, 1), &
                    -2*f(:, b, :, -1) - 3*f(:, b, :, 0) + 6*f(:, b, :, 1) - f(:, b, :, 2), spread(s%v, 2, 2) > 0)/(6*s%dz)
                call gk_tube_advect(dhz(:, 1), dhz(:, 2), s%v, s%gradpar, m(:, 1), m(:, 2))
                st(:, b, :, p) = st(:, b, :, p) + m
            end do
        end do
    end subroutine upwind

    !> d = d + sign_b kxfac {a, J0 (phi - v_par apar)}.
    subroutine gk_nl_add_bracket(s, sign_b, a, phi, apar, d)
        type(gk_nl_t), intent(inout) :: s
        real(dp), intent(in) :: sign_b
        complex(dp), intent(in), contiguous :: a(:, :, :, :, :)
        complex(dp), intent(in) :: phi(:, :, :), apar(:, :, :)
        complex(dp), intent(inout), contiguous :: d(:, :, :, :, :)
        integer :: t, b, k, first
        call prepare(s)
        !$omp parallel do schedule(static) private(b, k, first)
        do t = 1, s%nmu*s%nz
            b = 1 + mod(t - 1, s%nmu); k = 1 + (t - 1)/s%nmu
            associate (w => s%work(omp_get_thread_num()))
                call potential_gradients(s, w, phi, apar, k, b)
                do first = 1, s%nv, BATCH
                    call slab(s, w, min(BATCH, s%nv - first + 1), first, b, k, sign_b*s%kxfac, a, d)
                end do
            end associate
        end do
        !$omp end parallel do
    end subroutine gk_nl_add_bracket

    !> d = d + kxfac {a, q}/(zt sf), velocity by velocity.
    subroutine gk_nl_add_pair_bracket(s, a, q, d)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in), contiguous :: a(:, :, :, :, :), q(:, :, :, :, :)
        complex(dp), intent(inout), contiguous :: d(:, :, :, :, :)
        integer :: t, b, k, first
        call prepare(s)
        !$omp parallel do schedule(static) private(b, k, first)
        do t = 1, s%nmu*s%nz
            b = 1 + mod(t - 1, s%nmu); k = 1 + (t - 1)/s%nmu
            do first = 1, s%nv, BATCH
                call slab(s, s%work(omp_get_thread_num()), min(BATCH, s%nv - first + 1), first, b, k, s%kxfac, a, d, q)
            end do
        end do
        !$omp end parallel do
    end subroutine gk_nl_add_pair_bracket

    !> d = d + scale {a, chi} at (mu_b, z_k) for the n velocities from first on. chi is the potential in w, or q/(zt sf).
    !> The transforms in y and the product run over blocks of points in x, so that no grid of all velocities is stored.
    !> Two velocities share one transform back, as its real and its imaginary part.
    subroutine slab(s, w, n, first, b, k, scale, a, d, q)
        type(gk_nl_t), intent(in) :: s
        type(work_t), intent(inout) :: w
        integer, intent(in) :: n, first, b, k
        real(dp), intent(in) :: scale
        complex(dp), intent(in), contiguous :: a(:, :, :, :, :)
        complex(dp), intent(inout), contiguous :: d(:, :, :, :, :)
        complex(dp), intent(in), contiguous, optional :: q(:, :, :, :, :)
        real(dp) :: weight(n)
        integer :: x, m, pairs
        pairs = (n + 1)/2; weight = 1
        call rows(s, n, a(first:first + n - 1, b, k, :, :), w%rows_a, w%tmp)
        if (present(q)) then
            call rows(s, n, q(first:first + n - 1, b, k, :, :), w%rows_b, w%tmp)
            weight = 1/(s%zt*s%sf(first:first + n - 1, b, k))
        end if
        do x = 0, s%nx - 1, BLOCK
            m = min(BLOCK, s%nx - x)
            call to_grid(s, n, x, m, w%rows_a, w%grid_a, w%tmp)
            if (present(q)) call to_grid(s, n, x, m, w%rows_b, w%grid_b, w%tmp)
            call multiply(w%grid_a, w%grid_b, w%grid_d, w%potential)
            call fourier_batch(s%plany, m*pairs, -1, w%grid_d, w%tmp)
            call from_grid(w%grid_d, w%rows_d)
        end do
        call add_rows(w%rows_d, w%tmp)
    contains
        subroutine multiply(f, g, r, potential)
            real(dp), intent(in) :: f(m, n, 2, s%ny), g(m, n, 2, s%ny)
            real(dp), intent(in) :: potential(s%nx, merge(2, 1, s%coupled), 2, s%ny)
            real(dp), intent(out) :: r(m, pairs, 2, s%ny)
            real(dp) :: u(m, 2)
            integer :: y, i, half
            if (mod(n, 2) == 1) r(:, pairs, 2, :) = 0
            do y = 1, s%ny
                do i = 1, n
                    half = merge(1, 2, i <= pairs)
                    if (present(q)) then
                        call gk_tube_bracket_batch(m, f(1, i, 1, y), f(1, i, 2, y), g(1, i, 1, y), g(1, i, 2, y), &
                            r(1, i - (half - 1)*pairs, half, y), scale)
                    else if (s%coupled) then
                        call gk_tube_frame_batch(m, potential(x + 1, 1, 1, y), potential(x + 1, 1, 2, y), potential(x + 1, 2, 1, y), &
                            potential(x + 1, 2, 2, y), u, u(1, 2), s%v(first + i - 1), s%vt)
                        call gk_tube_bracket_batch(m, f(1, i, 1, y), f(1, i, 2, y), u, u(1, 2), r(1, i - (half - 1)*pairs, half, y), scale)
                    else
                        call gk_tube_bracket_batch(m, f(1, i, 1, y), f(1, i, 2, y), potential(x + 1, 1, 1, y), &
                            potential(x + 1, 1, 2, y), r(1, i - (half - 1)*pairs, half, y), scale)
                    end if
                end do
            end do
        end subroutine multiply

        subroutine from_grid(r, t)
            real(dp), intent(in) :: r(m, pairs, 2, s%ny)
            real(dp), intent(inout) :: t(pairs, 2, s%nx, 2*s%nky - 1)
            integer :: c, y, i
            do c = 1, 2*s%nky - 1
                y = merge(c, s%ny - (c - s%nky) + 1, c <= s%nky)
                do i = 1, m
                    t(:, :, x + i, c) = r(i, :, :, y)
                end do
            end do
        end subroutine from_grid

        !> The transform in x, and the two velocities of a pair from f(k) and conj(f(-k))
        subroutine add_rows(t, tmp)
            real(dp), intent(inout) :: t(pairs, 2, s%nx, 2*s%nky - 1), tmp(*)
            real(dp) :: norm
            integer :: c, i, j, l, o
            norm = 0.5_dp/(s%nx*s%ny)
            do c = 1, 2*s%nky - 1
                call fourier_batch(s%planx, pairs, -1, t(1, 1, 1, c), tmp)
            end do
            do j = 1, s%nky
                o = merge(1, s%nky + j - 1, j == 1)
                do i = 1, s%nkx
                    if (i == 1 .and. j == 1) cycle
                    associate (f => t(:, :, s%place(i), j), g => t(:, :, s%mirror(i), o))
                        do l = 1, n
                            if (l <= pairs) then
                                d(first + l - 1, b, k, i, j) = d(first + l - 1, b, k, i, j) &
                                    + norm*weight(l)*cmplx(f(l, 1) + g(l, 1), f(l, 2) - g(l, 2), dp)
                            else
                                d(first + l - 1, b, k, i, j) = d(first + l - 1, b, k, i, j) &
                                    + norm*weight(l)*cmplx(f(l - pairs, 2) + g(l - pairs, 2), g(l - pairs, 1) - f(l - pairs, 1), dp)
                            end if
                        end do
                    end associate
                end do
            end do
        end subroutine add_rows
    end subroutine slab

    !> Gradients of phi and, for several species, of apar on the grid at point k, as w%potential(x, field, d/dx:d/dy, y),
    !> with J0 at mu_b, or without it for b = 0.
    subroutine potential_gradients(s, w, phi, apar, k, b)
        type(gk_nl_t), intent(in) :: s
        type(work_t), intent(inout) :: w
        complex(dp), intent(in) :: phi(:, :, :), apar(:, :, :)
        integer, intent(in) :: k, b
        complex(dp) :: u(merge(2, 1, s%coupled), s%nkx, s%nky)
        integer :: f
        u(1, :, :) = phi(k, :, :)
        if (s%coupled) u(2, :, :) = apar(k, :, :)
        if (b > 0) then
            do f = 1, size(u, 1)
                u(f, :, :) = s%j0(b, k, :, :)*u(f, :, :)
            end do
        end if
        call rows(s, size(u, 1), u, w%rows_a, w%tmp)
        call to_grid(s, size(u, 1), 0, s%nx, w%rows_a, w%potential, w%tmp)
    end subroutine potential_gradients

    !> g = d/dx u + i d/dy u for n fields u of the dealiased half spectrum (k_y >= 0; k_y = 0 taken from k_x >= 0 and
    !> its conjugate), on the grid in x, for k_y in the order 0 .. nky - 1, -1 .. -(nky - 1).
    subroutine rows(s, n, u, g, tmp)
        type(gk_nl_t), intent(in) :: s
        integer, intent(in) :: n
        complex(dp), intent(in) :: u(n, s%nkx, s%nky)
        real(dp), intent(out) :: g(n, 2, s%nx, 2*s%nky - 1)
        real(dp), intent(inout) :: tmp(*)
        integer :: i, j, a
        g = 0
        do j = 1, s%nky
            do i = 1, s%nkx
                if (j == 1 .and. s%ikx(i) < 0) cycle
                associate (x => s%place(i), kx => s%kx(i), ky => s%ky(j))
                    do a = 1, n
                        g(a, 1, x, j) = -kx*u(a, i, j)%im - ky*u(a, i, j)%re
                        g(a, 2, x, j) = kx*u(a, i, j)%re - ky*u(a, i, j)%im
                    end do
                end associate
                if (i == 1 .and. j == 1) cycle
                associate (x => s%mirror(i), kx => s%kx(i), ky => s%ky(j), c => merge(1, s%nky + j - 1, j == 1))
                    do a = 1, n
                        g(a, 1, x, c) = -kx*u(a, i, j)%im + ky*u(a, i, j)%re
                        g(a, 2, x, c) = -kx*u(a, i, j)%re - ky*u(a, i, j)%im
                    end do
                end associate
            end do
        end do
        do j = 1, 2*s%nky - 1
            call fourier_batch(s%planx, n, 1, g(1, 1, 1, j), tmp)
        end do
    end subroutine rows

    !> The rows g on the grid in y, for the m points of x behind x0.
    subroutine to_grid(s, n, x0, m, g, f, tmp)
        type(gk_nl_t), intent(in) :: s
        integer, intent(in) :: n, x0, m
        real(dp), intent(in) :: g(n, 2, s%nx, 2*s%nky - 1)
        real(dp), intent(out) :: f(m, n, 2, s%ny)
        real(dp), intent(inout) :: tmp(*)
        integer :: c, y, i
        f(:, :, :, s%nky + 1:s%ny - s%nky + 1) = 0
        do c = 1, 2*s%nky - 1
            y = merge(c, s%ny - (c - s%nky) + 1, c <= s%nky)
            do i = 1, m
                f(i, :, :, y) = g(:, :, x0 + i, c)
            end do
        end do
        call fourier_batch(s%plany, m*n, 1, f, tmp)
    end subroutine to_grid

    !> Adaptive step: cfl times the RK4 bound of the linear rate plus the
    !> E x B rate kxfac (k_x,max max|d phi/dy| + k_y,max max|d phi/dx|).
    real(dp) function gk_nl_dt(s) result(dt)
        type(gk_nl_t), intent(inout) :: s
        real(dp) :: top(4), flutter, potential_top(4)
        integer :: k
        ! Largest d phi/dx, d phi/dy, d apar/dx, d apar/dy
        top = 0; flutter = s%vt*maxval(s%v)
        if (s%nonlinear) then
            call prepare(s)
            call gk_nl_fields(s, s%q)
            !$omp parallel do schedule(static) reduction(max:top) private(potential_top)
            do k = 1, s%nz
                associate (w => s%work(omp_get_thread_num()))
                    call potential_gradients(s, w, s%phi, s%apar, k, 0)
                    potential_top = largest(merge(2, 1, s%coupled), w%potential)
                    top = max(top, potential_top)
                end associate
            end do
            !$omp end parallel do
        end if
        dt = min(s%dt_max, s%cfl*2.5_dp/(merge(s%rate_lin, 0.0_dp, s%linear) &
            + abs(s%kxfac)*(maxval(s%kx)*(top(2) + flutter*top(4)) + maxval(s%ky)*(top(1) + flutter*top(3)))))
        ! The collision rates on the RKC interval [-beta, 0] over dt/2.
        if (s%rkc%stages >= 2 .and. s%linear) dt = min(dt, s%cfl*2*s%rkc%beta/s%rate_coll)
    contains
        function largest(fields, g) result(v)
            integer, intent(in) :: fields
            real(dp), intent(in) :: g(s%nx, fields, 2, s%ny)
            real(dp) :: v(4)
            integer :: f
            v = 0
            do f = 1, fields
                v(2*f - 1) = maxval(abs(g(:, f, 1, :))); v(2*f) = maxval(abs(g(:, f, 2, :)))
            end do
        end function largest
    end function gk_nl_dt

    !> y = x + a z, or y + a z without x, threads over the modes as in the right-hand side.
    subroutine gk_nl_combine(y, a, z, x)
        complex(dp), intent(inout), contiguous :: y(:, :, :, :, :)
        real(dp), intent(in) :: a
        complex(dp), intent(in), contiguous :: z(:, :, :, :, :)
        complex(dp), intent(in), contiguous, optional :: x(:, :, :, :, :)
        integer :: i, j
        !$omp parallel do collapse(2) schedule(static)
        do j = 1, size(y, 5)
            do i = 1, size(y, 4)
                if (present(x)) then
                    y(:, :, :, i, j) = x(:, :, :, i, j) + a*z(:, :, :, i, j)
                else
                    y(:, :, :, i, j) = y(:, :, :, i, j) + a*z(:, :, :, i, j)
                end if
            end do
        end do
        !$omp end parallel do
    end subroutine gk_nl_combine

    !> One RK4 step of length dt with all terms or those of part. The zonal modes keep their reality condition.
    subroutine gk_nl_rk4(s, dt, full, part)
        type(gk_nl_t), intent(inout) :: s
        real(dp), intent(in) :: dt
        !> Step of the end damping, for a dt cut short to reach an output time. Else its rate would jump there
        real(dp), intent(in), optional :: full
        integer, intent(in), optional :: part
        integer :: i
        s%dt_step = dt
        if (present(full)) s%dt_step = full
        if (s%ends_step > 0) s%dt_step = s%ends_step
        call gk_nl_rhs(s, s%q, s%rate, part)
        call gk_nl_combine(s%total, dt/6, s%rate, s%q)
        call gk_nl_combine(s%stage, dt/2, s%rate, s%q)
        call gk_nl_rhs(s, s%stage, s%rate, part)
        call gk_nl_combine(s%total, dt/3, s%rate)
        call gk_nl_combine(s%stage, dt/2, s%rate, s%q)
        call gk_nl_rhs(s, s%stage, s%rate, part)
        call gk_nl_combine(s%total, dt/3, s%rate)
        call gk_nl_combine(s%stage, dt, s%rate, s%q)
        call gk_nl_rhs(s, s%stage, s%rate, part)
        call gk_nl_combine(s%q, dt/6, s%rate, s%total)
        do i = 1, s%nkx
            if (s%ikx(i) < 0) s%q(:, :, :, i, 1) = conjg(s%q(:, :, :, s%conj_kx(i), 1))
        end do
        s%t = s%t + dt
    end subroutine gk_nl_rk4
end module milca_gk_tube_step
