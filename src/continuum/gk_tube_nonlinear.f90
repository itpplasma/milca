!> Nonlinear electrostatic gyrokinetics of one flux tube with kinetic ions and
!! Boltzmann electrons, the GK2 rung of docs/gyrokinetics.md: the GK1 model
!! of milca_gk_flux_tube, equations (1)-(2) there, on perpendicular Fourier
!! modes with the E x B nonlinearity,
!!   dG/dt = [GK1 right-hand side at (k_x, k_y)] + kxfac {G, J0 phi},
!!   {a, b} = da/dx db/dy - da/dy db/dx,                                 (1)
!! k_y = j/y0 (j = 0 .. nky - 1), k_x = i/x0 (|i| <= (nkx - 1)/2), with
!! nky = 1 + (ny - 1)/3 and nkx = 1 + 2 ((nx - 1)/3) the modes that survive
!! the 2/3 rule on an nx x ny grid. Twist and shift (GX's "linked" boundary)
!! fixes x0 = y0 jtwist/(2 shat gds21(-pi)/gds22(-pi)) and continues the mode
!! i at z = pi into the mode i - j jtwist at z = -pi; with periodic every mode
!! continues in itself, for a given x0. A chain end has h = 0
!! outside and no linear change of G at its inflow point, as in GK1. With n = int J0 G F_M
!! and D = 1 + tau - int J0^2 F_M, quasineutrality with Boltzmann electrons
!! that respond to phi - <phi> (GX iphi00 = 2) reads
!!   D phi = n + tau <phi> (k_y = 0),   D phi = n (k_y > 0),
!!   <phi> = <n/D>/<(D - tau)/D>,   <f> = sum_z f/B / sum_z 1/B.           (2)
!! The geometry enters as in GX: omega_d = cvd v^2 + gbd mu B with
!! cvd = k_y cvdrift/2 + k_x cvdrift0/(2 shat) and k_perp^2 = (k_y^2 gds2
!! + 2 k_x k_y gds21/shat + k_x^2 gds22/shat^2)/B^2. Dissipation, each off at
!! zero coefficient: -d_perp (k^2/k_max^2)^p_perp G (GX hyper), and
!! -nu_v (m/M)^p_v on Hermite-function modes m > 2 of G and -nu_mu (l/L)^p_mu
!! on Laguerre-function modes l > 1 in mu B_min. Collisions: GK1's Dougherty
!! operator (milca_gk_dougherty) with frequency nu, GX's vnewk; with
!! rkc_stages >= 2 every step is Strang-split as in GK1: collisions over dt/2
!! by an RKC step (fortnum_ode_rkc), the rest over dt by RK4, collisions over
!! dt/2, and the collisions bound dt only through the RKC interval.
!! Options for GX's parallel numerics, all off by default: par_fourier takes
!! d/dz by the discrete Fourier transform of the chain extended periodically
!! (GX's GradParallelLinked) instead of upwind differences with h = 0 beyond
!! the chain ends; damp_ends adds GX's end damping -(damp_ends/dt) w(z) h, dt the step that the limits allow, on
!! k_y > 0, w = 1 - 2 x^2/(1 + x^4) with x the distance from the nearer chain
!! end in units of 1/8 of its length; nu_v_kpar replaces the Hermite filter
!! rate by GX's hypercollisions nu_v 2.3 (p + 1/2) m^p/M^(p + 1/2) |gradpar d/dz|
!! with |d/dz| on the periodically extended chain.
module milca_gk_tube_nonlinear
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite, gauss_gen_laguerre
    use milca_fourier_batch, only: fourier_batch_t, fourier_batch_init, fourier_batch
    use milca_gk_flux_tube, only: hermite_functions, hermite_function_derivative
    use milca_gk_eik, only: gk_eik_t
    use fortnum_ode_rkc, only: rkc_scheme_t, rkc_scheme, rkc_complex_rhs_t, rkc_step
    use milca_gk_tube_leaves, only: gk_tube_mode, gk_tube_velocity, gk_tube_potential, gk_tube_advect, gk_tube_flux, gk_tube_energy
    use gk_tube_total_batch_mod, only: gk_tube_total_batch
    use gk_tube_density_batch_mod, only: gk_tube_density_batch
    use gk_tube_current_batch_mod, only: gk_tube_current_batch
    use gk_tube_stream_batch_mod, only: gk_tube_stream_batch
    use gk_tube_rate_batch_mod, only: gk_tube_rate_batch
    use gk_tube_frame_batch_mod, only: gk_tube_frame_batch
    use gk_tube_bracket_batch_mod, only: gk_tube_bracket_batch
    use milca_gk_dougherty, only: dougherty_v_matrix, dougherty_y_derivative, dougherty_y_matrix, dougherty_split, &
        add_left_product, add_right_product
    use omp_lib, only: omp_get_max_threads, omp_get_thread_num
    implicit none
    private
    public :: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_fields, gk_nl_rhs, gk_nl_step, gk_nl_dt, gk_nl_measure_rate, &
        gk_nl_noise, GK_POWERS, &
        gk_nl_heat_flux, gk_nl_energy, gk_nl_spectra, gk_nl_random_state, gk_nl_segment, gk_nl_line, gk_nl_chain_apply, &
        gk_nl_moments, gk_nl_add_bracket, gk_nl_add_pair_bracket, gk_nl_combine, gk_nl_collide
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    !> Velocities and points in x transformed together, so that the work arrays stay in the cache of a core
    integer, parameter :: BATCH = 16, BLOCK = 16
    !> Applications of the linear terms in a power iteration for their spectral radius
    integer, parameter :: GK_POWERS = 30

    !> Chain of n links: plan on its n nz points, and k of exp(i k z) in the order of the transform.
    type :: chain_op_t
        type(fourier_batch_t) :: plan
        real(dp), allocatable :: k(:)
    end type

    !> Arrays of one thread, shaped where they are used: lines of a chain, and rows and grids of the bracket.
    type :: work_t
        real(dp), allocatable, dimension(:) :: h, u, tmp, rows_a, rows_b, rows_d, grid_a, grid_b, grid_d, potential
    end type

    !> One 2 pi segment on the uniform points z(1) = -pi .. z(nz) = pi - dz,
    !> drifts as in the eik file.
    type :: gk_nl_geometry_t
        real(dp), allocatable :: z(:), bmag(:), dbdz(:), grho(:), gds2(:), gds21(:), gds22(:), &
            cvdrift(:), gbdrift(:), cvdrift0(:), gbdrift0(:)
        real(dp) :: gradpar = 1, shat = 0.8_dp, kxfac = 1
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
        real(dp), allocatable :: dv(:, :), hv(:, :), hmu(:, :)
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
    !> The collision part of the right-hand side for the RKC step.
    type, extends(rkc_complex_rhs_t) :: nl_collisions_t
        type(gk_nl_t), pointer :: s => null()
    contains
        procedure :: eval => nl_collisions
    end type

    !> Parts of the right-hand side.
    integer, parameter :: ALL_TERMS = 0, COLLISIONLESS = 1, COLLISIONS = 2
contains
    !> The 2 pi segment of the eik geometry e on its points k1 .. k1 + nz - 1
    !> (theta = -pi .. pi - dz), with dB/dz from periodic fourth-order
    !> central differences.
    subroutine gk_nl_segment(e, k1, nz, g)
        type(gk_eik_t), intent(in) :: e
        integer, intent(in) :: k1, nz
        type(gk_nl_geometry_t), intent(out) :: g
        integer :: k, r(nz)
        r = [(k1 + k - 1, k=1, nz)]
        g%z = e%theta(r); g%bmag = e%bmag(r); g%grho = e%grho(r)
        g%gds2 = e%gds2(r); g%gds21 = e%gds21(r); g%gds22 = e%gds22(r)
        g%cvdrift = e%cvdrift(r); g%gbdrift = e%gbdrift(r)
        g%cvdrift0 = e%cvdrift0(r); g%gbdrift0 = e%gbdrift0(r)
        g%gradpar = e%gradpar(k1); g%shat = e%shat; g%kxfac = e%kxfac
        g%dbdz = slope(g%bmag, g%z(2) - g%z(1))
    end subroutine gk_nl_segment

    !> A periodic tube from the fields line(:, k) of field_line (milca_itg_lines) or gk_miller_line at equal steps dl
    !> of the arc length: B, |grad x|^2, |grad y|^2, grad x.grad y, and curvature and grad-B drift for y and for x.
    pure subroutine gk_nl_line(line, dl, g)
        real(dp), intent(in) :: line(:, :), dl
        type(gk_nl_geometry_t), intent(out) :: g
        integer :: k, nz
        nz = size(line, 2)
        g%shat = 1; g%gradpar = 2*pi/(nz*dl)
        g%z = [(2*pi*(k - 1)/nz - pi, k=1, nz)]
        g%bmag = line(1, :); g%grho = sqrt(line(2, :))
        g%gds22 = line(2, :); g%gds2 = line(3, :); g%gds21 = line(4, :)
        g%cvdrift = 2*line(5, :); g%gbdrift = 2*line(6, :); g%cvdrift0 = 2*line(7, :); g%gbdrift0 = 2*line(8, :)
        g%dbdz = slope(g%bmag, 2*pi/nz)
    end subroutine gk_nl_line

    !> Periodic fourth-order differences.
    pure function slope(f, dz) result(d)
        real(dp), intent(in) :: f(:), dz
        real(dp) :: d(size(f))
        d = (cshift(f, -2) - 8*cshift(f, -1) + 8*cshift(f, 1) - cshift(f, 2))/(12*dz)
    end function slope

    !> Set up s for the geometry g; s carries nx, ny, nv, nmu, y0, gradients
    !> and switches. status 1 for an invalid grid.
    subroutine gk_nl_init(s, g, status)
        type(gk_nl_t), intent(inout) :: s
        type(gk_nl_geometry_t), intent(in) :: g
        integer, intent(out) :: status
        real(dp), allocatable :: x(:), wx(:), y(:), wy(:), ph(:, :), lam(:), damp(:), dy(:, :)
        real(dp) :: bmin, geofac, kmax2
        integer :: i, j, k, a, b, m
        status = 1
        s%nz = size(g%z)
        if (s%nz < 8 .or. s%nv < 2 .or. s%nmu < 1 .or. s%nx < 4 .or. s%ny < 4) return
        if (s%rkc_stages == 1 .or. s%rkc_stages < 0) return
        s%nky = 1 + (s%ny - 1)/3
        s%nkx = 1 + 2*((s%nx - 1)/3)
        s%dz = g%z(2) - g%z(1)
        s%vt = sqrt(s%temperature/s%mass); s%zt = s%charge/s%temperature
        s%gradpar = s%vt*g%gradpar; s%kxfac = g%kxfac
        s%bmag = g%bmag; s%dbdz = g%dbdz
        if (s%periodic) then
            if (.not. s%x0 > 0) return
        else
            geofac = 2*g%shat*g%gds21(1)/g%gds22(1)
            if (s%jtwist == 0) s%jtwist = max(1, nint(abs(geofac)))
            s%x0 = s%y0*s%jtwist/abs(geofac)
        end if
        allocate (s%ikx(s%nkx), s%kx(s%nkx), s%ky(s%nky), s%conj_kx(s%nkx))
        do i = 1, s%nkx
            s%ikx(i) = merge(i - 1, i - 1 - s%nkx, i <= (s%nkx + 1)/2)
            s%kx(i) = s%ikx(i)/s%x0
        end do
        do i = 1, s%nkx
            s%conj_kx(i) = kx_index(s, -s%ikx(i))
        end do
        s%ky = [(j/s%y0, j=0, s%nky - 1)]
        ! Linked neighbours: the mode continues at z = pi in i - j jtwist.
        allocate (s%left(s%nkx, s%nky), s%right(s%nkx, s%nky))
        do j = 1, s%nky
            do i = 1, s%nkx
                s%right(i, j) = kx_index(s, s%ikx(i) - (j - 1)*s%jtwist)
                s%left(i, j) = kx_index(s, s%ikx(i) + (j - 1)*s%jtwist)
                if (s%periodic) s%right(i, j) = i
                if (s%periodic) s%left(i, j) = i
            end do
        end do
        allocate (x(s%nv), wx(s%nv), y(s%nmu), wy(s%nmu))
        call gauss_hermite(s%nv, x, wx)
        s%v = sqrt(2.0_dp)*x
        wx = wx/sqrt(pi)
        call gauss_gen_laguerre(s%nmu, 0.0_dp, y, wy)
        bmin = minval(g%bmag)
        s%mu = y/bmin
        s%lv = dougherty_v_matrix(x, wx*sqrt(pi), hermite_functions(x))
        dy = dougherty_y_derivative(y, wy)
        allocate (s%y_matrix(s%nmu, s%nmu, s%nz))
        do k = 1, s%nz
            s%y_matrix(:, :, k) = dougherty_y_matrix(y, g%bmag(k)/bmin, dy)
        end do
        s%dv = hermite_function_derivative(x)/sqrt(2.0_dp)
        allocate (s%w(s%nv, s%nmu, s%nz), s%sf(s%nv, s%nmu, s%nz), s%en(s%nv, s%nmu, s%nz))
        do k = 1, s%nz
            do b = 1, s%nmu
                call gk_tube_velocity(s%v, s%mu(b), g%bmag(k), s%en(:, b, k), s%sf(:, b, k))
                s%w(:, b, k) = wx*wy(b)*(g%bmag(k)/bmin)*exp(y(b)*(1 - g%bmag(k)/bmin))/s%sf(:, b, k)
            end do
        end do
        ! Hermite- and Laguerre-function filters, symmetric in the quadrature norm.
        ph = hermite_functions(x)
        lam = wx*sqrt(pi)*exp(x**2)
        allocate (damp(s%nv))
        damp = [(merge(s%nu_v*(real(m, dp)/(s%nv - 1))**s%p_v, 0.0_dp, m > 2), m=0, s%nv - 1)]
        s%hv = filter_matrix(ph, damp, lam)
        damp = [(merge(s%nu_v*2.3_dp*(s%p_v + 0.5_dp)*real(m, dp)**s%p_v/real(s%nv - 1, dp)**(s%p_v + 0.5_dp) &
            *abs(s%gradpar), 0.0_dp, m > 2), m=0, s%nv - 1)]
        s%hvk = filter_matrix(ph, damp, lam)
        ph = laguerre_functions(y)
        lam = wy*exp(y)
        damp = [(merge(s%nu_mu*(real(m, dp)/max(1, s%nmu - 1))**s%p_mu, 0.0_dp, m > 1), m=0, s%nmu - 1)]
        s%hmu = filter_matrix(ph, damp, lam)
        allocate (s%j0(s%nmu, s%nz, s%nkx, s%nky), s%den(s%nz, s%nkx, s%nky), s%cvd(s%nz, s%nkx, s%nky), &
            s%gbd(s%nz, s%nkx, s%nky), s%hyp(s%nkx, s%nky), s%j1(s%nmu, s%nz, s%nkx, s%nky), &
            s%kperp2(s%nz, s%nkx, s%nky))
        kmax2 = maxval(s%kx)**2 + maxval(s%ky)**2
        do j = 1, s%nky
            do i = 1, s%nkx
                s%hyp(i, j) = s%d_perp*((s%kx(i)**2 + s%ky(j)**2)/kmax2)**s%p_perp
                do k = 1, s%nz
                    call gk_tube_mode(s%kx(i), s%ky(j), g%bmag(k), g%gds2(k), g%gds21(k), g%gds22(k), g%shat, &
                        g%cvdrift(k), g%cvdrift0(k), g%gbdrift(k), g%gbdrift0(k), &
                        s%kperp2(k, i, j), s%cvd(k, i, j), s%gbd(k, i, j))
                    s%kperp2(k, i, j) = s%kperp2(k, i, j)*s%mass*s%temperature/s%charge**2
                    s%cvd(k, i, j) = s%cvd(k, i, j)/s%zt; s%gbd(k, i, j) = s%gbd(k, i, j)/s%zt
                    do b = 1, s%nmu
                        s%j0(b, k, i, j) = bessel_j0(sqrt(2*s%mu(b)*g%bmag(k)*s%kperp2(k, i, j)))
                        s%j1(b, k, i, j) = bessel_j1(sqrt(2*s%mu(b)*g%bmag(k)*s%kperp2(k, i, j)))
                    end do
                    s%den(k, i, j) = 1 + s%tau_ie - sum(s%w(:, :, k)*s%sf(:, :, k) &
                        *spread(s%j0(:, k, i, j), 1, s%nv)**2)
                end do
            end do
        end do
        ! GX's jacobian 1/(drhodpsi gradpar B) without its constant factors.
        s%wz = (1/g%bmag)/sum(1/g%bmag)
        s%fluxfac = s%density*s%temperature*(1/g%bmag)/sum(g%grho/g%bmag)
        allocate (s%avgden(s%nkx))
        do i = 1, s%nkx
            s%avgden(i) = sum(s%wz*(s%den(:, i, 1) - s%tau_ie)/s%den(:, i, 1))
        end do
        ! RK4 is stable on the imaginary axis up to |lambda dt| = 2.8; GK1's
        ! bound of streaming, mirror force and drift plus the dissipation rates.
        s%rate_lin = maxval(abs(s%v))*abs(s%gradpar)*2/s%dz &
            + maxval(s%mu)*abs(s%gradpar)*maxval(abs(s%dbdz))*norm2(s%dv) &
            + maxval(abs(s%cvd))*maxval(s%v**2) + maxval(abs(s%gbd))*maxval(s%mu)*maxval(g%bmag) &
            + maxval(s%hyp) + merge(s%nu_v*2.3_dp*(s%p_v + 0.5_dp)/sqrt(s%nv - 1.0_dp)*abs(s%gradpar)*s%nz/2, &
            s%nu_v, s%nu_v_kpar) + s%nu_mu + s%damp_ends
        s%rate_coll = s%nu*(s%nv + 4*s%nmu*maxval(g%bmag)/bmin + maxval(s%kperp2))
        if (s%rkc_stages >= 2 .and. s%nu > 0) then
            call rkc_scheme(s%rkc_stages, s%rkc_damping, s%rkc, i)
            if (i /= 0) return
        else
            s%rate_lin = s%rate_lin + s%rate_coll
        end if
        allocate (s%q(s%nv, s%nmu, s%nz, s%nkx, s%nky), s%phi(s%nz, s%nkx, s%nky), s%apar(s%nz, s%nkx, s%nky))
        s%q = 0; s%phi = 0; s%apar = 0
        allocate (s%rate, s%stage, s%total, mold=s%q)
        if (s%rkc%stages >= 2) allocate (s%rkc_work(size(s%q), 4))
        call init_chains(s)
        call fourier_batch_init(s%planx, s%nx)
        call fourier_batch_init(s%plany, s%ny)
        s%place = modulo(s%ikx, s%nx) + 1
        s%mirror = modulo(-s%ikx, s%nx) + 1
        call prepare(s)
        status = 0
    end subroutine gk_nl_init

    !> Work arrays for every thread that a parallel region may have.
    subroutine prepare(s)
        type(gk_nl_t), intent(inout) :: s
        integer :: n, chain, rows, grid
        if (allocated(s%work)) then
            if (size(s%work) >= omp_get_max_threads()) return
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

    !> Array index of the signed k_x index m, 0 outside the dealiased set.
    pure integer function kx_index(s, m) result(i)
        type(gk_nl_t), intent(in) :: s
        integer, intent(in) :: m
        i = 0
        if (abs(m) > (s%nkx - 1)/2) return
        i = merge(m + 1, m + s%nkx + 1, m >= 0)
    end function kx_index

    !> Chains of linked modes from their left ends (k_y = 0: each k_x
    !> periodic on its own segment), the transform per number of links, and the end-damping weight w.
    subroutine init_chains(s)
        type(gk_nl_t), intent(inout) :: s
        integer :: i, j, n, c, p, q, l, nmax
        real(dp) :: x
        integer :: width
        nmax = 1
        allocate (s%ch_j(s%nkx*s%nky), s%ch_n(s%nkx*s%nky), s%ch_i(s%nkx, s%nkx*s%nky))
        s%ch_i = 0; s%nchain = 0
        do j = 1, s%nky
            do i = 1, s%nkx
                if (i == 1 .and. j == 1) cycle
                if (linked(j) .and. s%left(i, j) /= 0) cycle
                s%nchain = s%nchain + 1; c = s%nchain
                s%ch_j(c) = j; n = 1; s%ch_i(1, c) = i
                if (linked(j)) then
                    do while (s%right(s%ch_i(n, c), j) /= 0)
                        n = n + 1; s%ch_i(n, c) = s%right(s%ch_i(n - 1, c), j)
                    end do
                end if
                s%ch_n(c) = n; nmax = max(nmax, n)
            end do
        end do
        allocate (s%ops(nmax), s%endw(s%nz, s%nkx, s%nky))
        do c = 1, s%nchain
            n = s%ch_n(c); l = n*s%nz
            if (allocated(s%ops(n)%k)) cycle
            call fourier_batch_init(s%ops(n)%plan, l)
            ! GX's wavenumbers on the extended chain, with the Nyquist mode at +l/2.
            s%ops(n)%k = [(merge(q, q - l, q < l/2 + 1)/real(n, dp), q=0, l - 1)]
        end do
        s%endw = 0
        do c = 1, s%nchain
            if (.not. linked(s%ch_j(c))) cycle
            l = s%ch_n(c)*s%nz
            width = int(l/8.0_dp)
            do p = 0, l - 1
                x = -1
                if (p <= width) then
                    x = real(p, dp)/width
                else if (p >= l - width) then
                    x = real(l - p, dp)/width
                end if
                if (x >= 0) s%endw(mod(p, s%nz) + 1, s%ch_i(p/s%nz + 1, c), s%ch_j(c)) = 1 - 2*x**2/(1 + x**4)
            end do
        end do
    contains
        pure logical function linked(j)
            integer, intent(in) :: j
            linked = j > 1 .and. .not. s%periodic
        end function linked
    end subroutine init_chains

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

    !> -Phi diag(damp) Phi^T Lambda for basis functions Phi at the nodes.
    pure function filter_matrix(ph, damp, lam) result(f)
        real(dp), intent(in) :: ph(:, :), damp(:), lam(:)
        real(dp) :: f(size(lam), size(lam))
        integer :: k
        f = -matmul(ph*spread(damp, 1, size(lam)), transpose(ph))
        do k = 1, size(lam)
            f(:, k) = f(:, k)*lam(k)
        end do
    end function filter_matrix

    !> Laguerre functions L_l(y) exp(-y/2), l = 0 .. n - 1, at the nodes y.
    pure function laguerre_functions(y) result(ph)
        real(dp), intent(in) :: y(:)
        real(dp) :: ph(size(y), size(y))
        integer :: l, n
        n = size(y)
        ph(:, 1) = 1
        if (n > 1) ph(:, 2) = 1 - y
        do l = 1, n - 2
            ph(:, l + 2) = ((2*l + 1 - y)*ph(:, l + 1) - l*ph(:, l))/(l + 1)
        end do
        ph = ph*spread(exp(-y/2), 2, n)
    end function laguerre_functions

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

    !> One RK4 step of length dt, Strang-split with RKC collisions for
    !> rkc_stages >= 2; the zonal modes keep their reality condition.
    subroutine gk_nl_step(s, dt, full)
        type(gk_nl_t), intent(inout), target :: s
        real(dp), intent(in) :: dt
        !> Step of the end damping, for a dt cut short to reach an output time. Else its rate would jump there
        real(dp), intent(in), optional :: full
        type(nl_collisions_t) :: coll
        complex(dp), pointer, contiguous :: qf(:)
        integer :: i, part
        s%dt_step = dt
        if (present(full)) s%dt_step = full
        if (s%ends_step > 0) s%dt_step = s%ends_step
        part = ALL_TERMS
        if (s%rkc%stages >= 2 .and. s%linear) then
            part = COLLISIONLESS
            coll%s => s
            qf(1:size(s%q)) => s%q
            call rkc_step(coll, s%rkc, s%t, dt/2, qf, s%rkc_work)
        end if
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
        if (part == COLLISIONLESS) call rkc_step(coll, s%rkc, s%t + dt/2, dt/2, qf, s%rkc_work)
        do i = 1, s%nkx
            if (s%ikx(i) < 0) s%q(:, :, :, i, 1) = conjg(s%q(:, :, :, s%conj_kx(i), 1))
        end do
        s%t = s%t + dt
    end subroutine gk_nl_step

    !> Replaces s%rate_lin, the sum of the largest values of all terms wherever they lie, by 1.05 times the spectral radius
    !> of the linear terms from a power iteration. RK4 is stable in the half disc of radius 2.6 left of the imaginary axis,
    !> so that the bound 2.5 cfl of gk_nl_dt holds for eigenvalues of any angle. Status 1: the damping at the ends would
    !> depend on the result and needs ends_step > 0.
    subroutine gk_nl_measure_rate(s, status)
        type(gk_nl_t), intent(inout) :: s
        integer, intent(out) :: status
        complex(dp), allocatable :: x(:, :, :, :, :), y(:, :, :, :, :)
        real(dp) :: length, size_y
        logical :: nonlinear
        integer :: n
        status = merge(1, 0, s%damp_ends > 0 .and. .not. s%ends_step > 0)
        if (status /= 0) return
        nonlinear = s%nonlinear; s%nonlinear = .false.
        if (s%ends_step > 0) s%dt_step = s%ends_step
        call gk_nl_noise(s, x); allocate (y, mold=x)
        length = 1
        do n = 1, GK_POWERS
            call gk_nl_rhs(s, x, y)
            size_y = norm2([norm2(y%re), norm2(y%im)])
            if (n > GK_POWERS/2) length = length*size_y
            x = y/size_y
        end do
        s%rate_lin = 1.05_dp*length**(2.0_dp/GK_POWERS)
        s%nonlinear = nonlinear
    end subroutine gk_nl_measure_rate

    !> A state with a share of every mode and velocity, the start of a power iteration.
    subroutine gk_nl_noise(s, x)
        type(gk_nl_t), intent(in) :: s
        complex(dp), allocatable, intent(out) :: x(:, :, :, :, :)
        integer :: a, b, k, i, j
        real(dp) :: phase
        allocate (x(s%nv, s%nmu, s%nz, s%nkx, s%nky))
        do j = 1, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    do b = 1, s%nmu
                        do a = 1, s%nv
                            phase = (a + s%nv*(b + s%nmu*(k + s%nz*(i + s%nkx*real(j, dp)))))**2
                            x(a, b, k, i, j) = cmplx(cos(phase), sin(phase), dp)
                        end do
                    end do
                end do
            end do
        end do
        x(:, :, :, 1, 1) = 0
    end subroutine gk_nl_noise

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

    subroutine nl_collisions(self, t, y, f)
        class(nl_collisions_t), intent(inout) :: self
        real(dp), intent(in) :: t
        complex(dp), intent(in) :: y(:)
        complex(dp), intent(out) :: f(:)
        ! The collisions do not depend on t.
        associate (unused => t)
        end associate
        call shaped(self%s, self%s%nv, self%s%nmu, self%s%nz, self%s%nkx, self%s%nky, y, f)
    contains
        subroutine shaped(s, nv, nmu, nz, nkx, nky, q, dq)
            type(gk_nl_t), intent(inout) :: s
            integer, intent(in) :: nv, nmu, nz, nkx, nky
            complex(dp), intent(in) :: q(nv, nmu, nz, nkx, nky)
            complex(dp), intent(out) :: dq(nv, nmu, nz, nkx, nky)
            call gk_nl_rhs(s, q, dq, COLLISIONS)
        end subroutine shaped
    end subroutine nl_collisions

    !> Ion heat flux in gyro-Bohm units, GX's definition:
    !> sum_z fluxfac sum_(k_y > 0) 2 Re[conj(i k_y phi) int J0 (v^2/2 + mu B) G F_M].
    !> gamma: the particle flux, over n_ref c_s (rho/a)^2.
    real(dp) function gk_nl_heat_flux(s, gamma) result(qi)
        type(gk_nl_t), intent(inout) :: s
        real(dp), intent(out), optional :: gamma
        real(dp) :: part(s%nv), particles(s%nv), total
        integer :: i, j, k, b
        call gk_nl_fields(s, s%q)
        qi = 0; total = 0
        do j = 2, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    do b = 1, s%nmu
                        call gk_tube_flux(s%q(:, b, k, i, j)%re, s%q(:, b, k, i, j)%im, s%phi(k, i, j)%re, s%phi(k, i, j)%im, &
                            s%apar(k, i, j)%re, s%apar(k, i, j)%im, s%v, s%vt, s%mu(b), s%bmag(k), s%ky(j), s%j0(b, k, i, j), &
                            s%w(:, b, k), s%fluxfac(k), part, particles)
                        qi = qi + sum(part); total = total + sum(particles)
                    end do
                end do
            end do
        end do
        if (present(gamma)) gamma = total/s%temperature
    end function gk_nl_heat_flux

    !> Quadratic invariants of the E x B term, with the Hermitian weight 2 of k_y > 0
    !> and <.> over z: wg = <sum |G|^2 F_M>/2 and wphi = <Re(conj(phi) D phi)>/2.
    subroutine gk_nl_energy(s, q, wg, wphi)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        real(dp), intent(out) :: wg, wphi
        complex(dp) :: n
        real(dp) :: c, part(s%nv, s%nmu)
        integer :: i, j, k, b
        call gk_nl_fields(s, q)
        wg = 0; wphi = 0
        do j = 1, s%nky
            c = merge(1, 2, j == 1)
            do i = 1, s%nkx
                do k = 1, s%nz
                    call gk_tube_energy(q(:, :, k, i, j)%re, q(:, :, k, i, j)%im, s%w(:, :, k), s%sf(:, :, k), part)
                    wg = wg + c*s%wz(k)*sum(part)
                    n = 0
                    do b = 1, s%nmu
                        n = n + s%j0(b, k, i, j)*sum(s%w(:, b, k)*q(:, b, k, i, j))
                    end do
                    wphi = wphi + c*s%wz(k)*real(conjg(s%phi(k, i, j))*n, dp)/2
                end do
            end do
        end do
    end subroutine gk_nl_energy

    !> <|phi|^2> summed over k_x (per k_y) and over k_y (per k_x).
    subroutine gk_nl_spectra(s, phi2_ky, phi2_kx)
        type(gk_nl_t), intent(inout) :: s
        real(dp), intent(out) :: phi2_ky(:), phi2_kx(:)
        real(dp) :: c, p
        integer :: i, j
        call gk_nl_fields(s, s%q)
        phi2_ky = 0; phi2_kx = 0
        do j = 1, s%nky
            c = merge(1, 2, j == 1)
            do i = 1, s%nkx
                p = c*sum(s%wz*abs(s%phi(:, i, j))**2)
                phi2_ky(j) = phi2_ky(j) + p
                phi2_kx(i) = phi2_kx(i) + p
            end do
        end do
    end subroutine gk_nl_spectra

    !> Density perturbation of amplitude amp with uniform random phases in
    !> every mode, constant along z (GX's ikpar_init = 0), from the seed.
    subroutine gk_nl_random_state(s, amp, seed)
        type(gk_nl_t), intent(inout) :: s
        real(dp), intent(in) :: amp
        integer, intent(in) :: seed
        integer(8) :: r
        real(dp) :: ph
        integer :: i, j, k
        r = 88172645463325252_8 + seed
        s%q = 0
        do j = 1, s%nky
            do i = 1, s%nkx
                if (i == 1 .and. j == 1) cycle
                if (j == 1 .and. s%ikx(i) < 0) cycle
                ! Marsaglia's xorshift64 generator.
                r = ieor(r, ishft(r, 13)); r = ieor(r, ishft(r, -7)); r = ieor(r, ishft(r, 17))
                ph = 2*pi*(real(ishft(r, -11), dp)/2.0_dp**53)
                do k = 1, s%nz
                    s%q(:, :, k, i, j) = amp*exp(cmplx(0, ph, dp))*s%sf(:, :, k)
                end do
            end do
        end do
        do i = 1, s%nkx
            if (s%ikx(i) < 0) s%q(:, :, :, i, 1) = conjg(s%q(:, :, :, s%conj_kx(i), 1))
        end do
        s%t = 0
    end subroutine gk_nl_random_state
end module milca_gk_tube_nonlinear
