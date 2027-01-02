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
    use fortnum_fft, only: fortnum_fft_plan_t, fortnum_fft_workspace_t, fft_c2c_plan_init, &
        fft_workspace_init, fft_c2c
    use milca_gk_flux_tube, only: hermite_functions, hermite_function_derivative
    use milca_gk_eik, only: gk_eik_t
    use fortnum_ode_rkc, only: rkc_scheme_t, rkc_scheme, rkc_complex_rhs_t, rkc_step
    use milca_gk_tube_leaves, only: gk_tube_mode, gk_tube_velocity, gk_tube_total, gk_tube_density, gk_tube_current, gk_tube_potential, &
        gk_tube_advect, gk_tube_stream, gk_tube_rate, gk_tube_bracket, gk_tube_frame, gk_tube_flux, gk_tube_energy
    use milca_gk_dougherty, only: dougherty_v_matrix, dougherty_y_derivative, dougherty_apply
    implicit none
    private
    public :: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_fields, gk_nl_rhs, gk_nl_step, gk_nl_dt, &
        gk_nl_heat_flux, gk_nl_energy, gk_nl_spectra, gk_nl_random_state, gk_nl_segment, gk_nl_line, gk_nl_chain_apply, &
        gk_nl_to_grid, gk_nl_from_grid, gk_nl_moments, gk_nl_potential_to_grid, gk_nl_bracket_at
    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> Chain of n links: plan on its n nz points, and k of exp(i k z) in the order of the transform.
    type :: chain_op_t
        type(fortnum_fft_plan_t) :: plan
        real(dp), allocatable :: k(:)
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
        complex(dp), allocatable :: str(:, :, :, :, :)
        !> State G exp(-v^2/4 - mu B/2) on (v, mu, z, k_x, k_y), and time.
        complex(dp), allocatable :: q(:, :, :, :, :)
        real(dp) :: t = 0
        complex(dp), allocatable :: phi(:, :, :), apar(:, :, :)
        real(dp), allocatable :: kx(:), ky(:), v(:), mu(:), bmag(:), dbdz(:)
        real(dp), allocatable :: dv(:, :), hv(:, :), hmu(:, :)
        real(dp), allocatable :: w(:, :, :), sf(:, :, :), en(:, :, :)
        real(dp), allocatable :: j0(:, :, :, :), den(:, :, :), cvd(:, :, :), gbd(:, :, :), hyp(:, :)
        real(dp), allocatable :: wz(:), fluxfac(:), avgden(:)
        real(dp), allocatable :: yref(:), lv(:, :), dy(:, :), j1(:, :, :, :), kperp2(:, :, :)
        real(dp) :: bmin = 1
        integer, allocatable :: ikx(:), left(:, :), right(:, :), conj_kx(:)
        real(dp) :: dz = 0, gradpar = 1, kxfac = 1, rate_lin = 0
        complex(dp), allocatable :: h(:, :, :, :, :), k1(:, :, :, :, :), k2(:, :, :, :, :), &
            k3(:, :, :, :, :), k4(:, :, :, :, :), tmp(:, :, :, :, :)
        type(fortnum_fft_plan_t) :: planx, plany
        type(fortnum_fft_workspace_t), allocatable :: wsx(:), wsy(:)
        complex(dp), allocatable :: fa(:, :, :), fb(:, :, :), ybuf(:, :)
        real(dp), allocatable :: cx(:, :, :), cy(:, :, :), ax(:, :, :), ay(:, :, :)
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
        real(dp), allocatable :: x(:), wx(:), y(:), wy(:), ph(:, :), lam(:), damp(:)
        real(dp) :: bmin, geofac, kmax2
        integer :: i, j, k, a, b, m, nt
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
        s%bmin = bmin; s%yref = y
        s%lv = dougherty_v_matrix(x, wx*sqrt(pi), hermite_functions(x))
        s%dy = dougherty_y_derivative(y, wy)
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
        allocate (s%h, s%k1, s%k2, s%k3, s%k4, s%tmp, mold=s%q)
        if (s%rkc%stages >= 2) allocate (s%rkc_work(size(s%q), 4))
        call init_chains(s)
        if (s%par_fourier .or. s%nu_v_kpar) allocate (s%str, mold=s%q)
        call fft_c2c_plan_init(s%planx, s%nx)
        call fft_c2c_plan_init(s%plany, s%ny)
        nt = s%nmu*s%nz
        allocate (s%wsx(nt), s%wsy(nt))
        do i = 1, nt
            call fft_workspace_init(s%wsx(i), s%planx)
            call fft_workspace_init(s%wsy(i), s%plany)
        end do
        allocate (s%fa(s%nx, s%ny, nt), s%fb(s%nx, s%ny, nt), s%ybuf(s%ny, nt), &
            s%cx(s%nx, s%ny, nt), s%cy(s%nx, s%ny, nt))
        if (s%coupled) allocate (s%ax, s%ay, mold=s%cx)
        status = 0
    end subroutine gk_nl_init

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
            call fft_c2c_plan_init(s%ops(n)%plan, l)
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
        type(gk_nl_t), intent(in) :: s
        integer, intent(in) :: kind
        complex(dp), intent(in) :: x(:, :, :, :, :)
        complex(dp), intent(out) :: y(:, :, :, :, :)
        complex(dp), allocatable :: u(:, :), f(:, :)
        type(fortnum_fft_workspace_t) :: ws
        integer :: c, b, a, j, n, l, p
        real(dp) :: kd, sg
        logical :: stream, filter
        stream = s%par_fourier
        filter = s%nu_v_kpar .and. s%nu_v > 0
        sg = merge(-1, 1, kind == 4)
        y(:, :, :, 1, 1) = 0
        !$omp parallel do schedule(dynamic) private(j, n, l, p, a, b, u, f, ws, kd)
        do c = 1, s%nchain
            j = s%ch_j(c); n = s%ch_n(c); l = n*s%nz
            allocate (u(l, s%nv), f(s%nv, l))
            call fft_workspace_init(ws, s%ops(n)%plan)
            associate (k => s%ops(n)%k)
            do b = 1, s%nmu
                do p = 1, n
                    u((p - 1)*s%nz + 1:p*s%nz, :) = transpose(x(:, b, :, s%ch_i(p, c), j))
                end do
                do a = 1, s%nv
                    call fft_c2c(u(:, a), -1, s%ops(n)%plan, ws)
                end do
                do p = 1, l
                    kd = k(p)
                    if (j == 1 .and. 2*(p - 1) == l .and. s%ikx(s%ch_i(1, c)) < 0) kd = -kd
                    select case (kind)
                    case (1)
                        f(:, p) = (0, 1)*kd*u(p, :)
                    case (2)
                        f(:, p) = abs(k(p))*u(p, :)
                    case default
                        f(:, p) = 0
                        if (stream) call gk_tube_stream(u(p, :)%re, u(p, :)%im, kd, sg*s%v, s%gradpar, f(:, p)%re, f(:, p)%im)
                        if (filter) f(:, p) = f(:, p) + abs(k(p))*matmul(s%hvk, u(p, :))
                    end select
                end do
                u = transpose(f)/l
                do a = 1, s%nv
                    call fft_c2c(u(:, a), 1, s%ops(n)%plan, ws)
                end do
                do p = 1, n
                    y(:, b, :, s%ch_i(p, c), j) = transpose(u((p - 1)*s%nz + 1:p*s%nz, :))
                end do
            end do
            end associate
            deallocate (u, f)
        end do
        !$omp end parallel do
    end subroutine gk_nl_chain_apply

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
        complex(dp), intent(in) :: q(:, :, :, :, :)
        complex(dp), intent(out) :: density(:, :, :)
        complex(dp), intent(out), optional :: current(:, :, :)
        complex(dp) :: n(s%nv)
        integer :: i, j, k, b
        density = 0
        if (present(current)) current = 0
        !$omp parallel do collapse(2) schedule(static) private(k, b, n)
        do j = 1, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    do b = 1, s%nmu
                        call gk_tube_density(q(:, b, k, i, j)%re, q(:, b, k, i, j)%im, s%j0(b, k, i, j), s%w(:, b, k), &
                            n%re, n%im)
                        density(k, i, j) = density(k, i, j) + sum(n)
                        if (.not. present(current)) cycle
                        call gk_tube_current(q(:, b, k, i, j)%re, q(:, b, k, i, j)%im, s%v, s%vt, s%j0(b, k, i, j), &
                            s%w(:, b, k), n%re, n%im)
                        current(k, i, j) = current(k, i, j) + sum(n)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine gk_nl_moments

    !> s%phi of the state q by quasineutrality (2). Nothing for a species whose fields others share.
    subroutine gk_nl_fields(s, q)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :)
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
        complex(dp), intent(in) :: q(:, :, :, :, :)
        complex(dp), intent(out) :: dq(:, :, :, :, :)
        integer, intent(in), optional :: part
        integer :: i, j, k, a, b, t, pt
        pt = ALL_TERMS
        if (present(part)) pt = part
        call gk_nl_fields(s, q)
        !$omp parallel do collapse(2) schedule(static) private(k, b)
        do j = 1, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    do b = 1, s%nmu
                        call gk_tube_total(q(:, b, k, i, j)%re, q(:, b, k, i, j)%im, s%phi(k, i, j)%re, s%phi(k, i, j)%im, &
                            s%apar(k, i, j)%re, s%apar(k, i, j)%im, s%v, s%vt, s%zt, s%j0(b, k, i, j), s%sf(:, b, k), s%h(:, b, k, i, j)%re, s%h(:, b, k, i, j)%im)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        ! The filter acts on h as on q: they differ by the Hermite function m = 0, which it keeps.
        if (s%linear .and. allocated(s%str) .and. pt /= COLLISIONS) call gk_nl_chain_apply(s, 3, s%h, s%str)
        dq = 0
        if (s%linear) then
            !$omp parallel do collapse(2) schedule(dynamic) private(k)
            do j = 1, s%nky
                do i = 1, s%nkx
                    if (i == 1 .and. j == 1) cycle
                    do k = 1, s%nz
                        call linear_point(s, q, i, j, k, pt, dq(:, :, k, i, j))
                    end do
                end do
            end do
            !$omp end parallel do
        end if
        dq(:, :, :, 1, 1) = 0
        ! The linear part of dG/dt is zero at the inflow point of a chain end
        ! (GK1's boundary); the E x B term acts there and keeps its invariants.
        if (.not. s%par_fourier) then
        do j = 2, s%nky
            do i = 1, s%nkx
                do a = 1, s%nv
                    if (s%v(a) > 0 .and. s%left(i, j) == 0) dq(a, :, 1, i, j) = 0
                    if (s%v(a) < 0 .and. s%right(i, j) == 0) dq(a, :, s%nz, i, j) = 0
                end do
            end do
        end do
        end if
        if (s%nonlinear .and. pt /= COLLISIONS) then
            !$omp parallel do schedule(dynamic) private(b, k)
            do t = 1, s%nmu*s%nz
                b = 1 + mod(t - 1, s%nmu); k = 1 + (t - 1)/s%nmu
                call nonlinear_slab(s, q, b, k, t, dq(:, b, k, :, :))
            end do
            !$omp end parallel do
        end if
    end subroutine gk_nl_rhs

    !> Linear right-hand side of GK1 at mode (i, j) and point k, plus dissipation.
    subroutine linear_point(s, q, i, j, k, part, d)
        type(gk_nl_t), intent(in) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :)
        integer, intent(in) :: i, j, k, part
        complex(dp), intent(out) :: d(:, :)
        complex(dp) :: f(-2:2), dhz(s%nv), m(s%nv), st(s%nv), c(s%nv, s%nmu)
        integer :: a, b, o
        d = 0
        if (part /= COLLISIONS) then
        do b = 1, s%nmu
            st = 0
            if (allocated(s%str)) st = s%str(:, b, k, i, j)
            if (.not. s%par_fourier) then
                do a = 1, s%nv
                    do o = -2, 2
                        f(o) = linked_h(s, a, b, k + o, i, j)
                    end do
                    if (s%v(a) > 0) then
                        dhz(a) = (f(-2) - 6*f(-1) + 3*f(0) + 2*f(1))/(6*s%dz)
                    else
                        dhz(a) = (-2*f(-1) - 3*f(0) + 6*f(1) - f(2))/(6*s%dz)
                    end if
                end do
                call gk_tube_advect(dhz%re, dhz%im, s%v, s%gradpar, m%re, m%im)
                st = st + m
            end if
            associate (h => s%h(:, b, k, i, j))
                m = matmul(s%dv, h)
                call gk_tube_rate(q(:, b, k, i, j)%re, q(:, b, k, i, j)%im, h%re, h%im, s%phi(k, i, j)%re, &
                    s%phi(k, i, j)%im, s%apar(k, i, j)%re, s%apar(k, i, j)%im, m%re, m%im, st%re, st%im, s%v, s%vt, s%mu(b), s%bmag(k), s%dbdz(k), s%gradpar, &
                    s%cvd(k, i, j), s%gbd(k, i, j), s%ky(j), s%fprim, s%tprim, s%j0(b, k, i, j), s%sf(:, b, k), &
                    s%hyp(i, j), s%damp_ends/s%dt_step*s%endw(k, i, j), d(:, b)%re, d(:, b)%im)
            end associate
        end do
        if (s%nu_v > 0 .and. .not. s%nu_v_kpar) d = d + matmul(s%hv, q(:, :, k, i, j))
        if (s%nu_mu > 0) d = d + matmul(q(:, :, k, i, j), transpose(s%hmu))
        end if
        if (s%nu > 0 .and. part /= COLLISIONLESS) then
            call dougherty_apply(s%nu, s%v, s%yref, s%bmag(k)/s%bmin, s%kperp2(k, i, j), &
                spread(s%j0(:, k, i, j), 1, s%nv), spread(s%j1(:, k, i, j), 1, s%nv), &
                s%w(:, :, k), s%sf(:, :, k), s%lv, s%dy, s%h(:, :, k, i, j), c)
            d = d + c
        end if
    end subroutine linear_point

    !> h at point k of mode (i, j), continued through the linked modes.
    complex(dp) function linked_h(s, a, b, k, i, j) result(hv)
        type(gk_nl_t), intent(in) :: s
        integer, intent(in) :: a, b, k, i, j
        integer :: n
        hv = 0
        if (k >= 1 .and. k <= s%nz) then
            hv = s%h(a, b, k, i, j)
        else if (k > s%nz) then
            n = s%right(i, j)
            if (n > 0) hv = s%h(a, b, k - s%nz, n, j)
        else
            n = s%left(i, j)
            if (n > 0) hv = s%h(a, b, k + s%nz, n, j)
        end if
    end function linked_h

    !> kxfac {G, J0 phi} at (mu_b, z_k) for all v, added to d(v, k_x, k_y).
    subroutine nonlinear_slab(s, q, b, k, t, d)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :)
        integer, intent(in) :: b, k, t
        complex(dp), intent(inout) :: d(:, :, :)
        complex(dp) :: r1(s%nkx, s%nky), r2(s%nkx, s%nky)
        integer :: a, a2
        call gk_nl_potential_to_grid(s, s%phi, s%apar, b, k, t)
        do a = 1, s%nv, 2
            a2 = min(a + 1, s%nv)
            call gk_nl_to_grid(s, q(a, b, k, :, :), t)
            s%fb(:, :, t)%im = 0
            call gk_nl_bracket_at(s, a, t, s%kxfac, .false.)
            if (a2 > a) then
                call gk_nl_to_grid(s, q(a2, b, k, :, :), t)
                call gk_nl_bracket_at(s, a2, t, s%kxfac, .true.)
            end if
            call gk_nl_from_grid(s, t, r1, r2)
            d(a, :, :) = d(a, :, :) + r1
            if (a2 > a) d(a2, :, :) = d(a2, :, :) + r2
        end do
    end subroutine nonlinear_slab

    !> Gradients of J0 phi and, for several species, of J0 apar at (mu_b, z_k) on the grid, in place t.
    subroutine gk_nl_potential_to_grid(s, phi, apar, b, k, t)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: phi(:, :, :), apar(:, :, :)
        integer, intent(in) :: b, k, t
        if (s%coupled) then
            call gk_nl_to_grid(s, s%j0(b, k, :, :)*apar(k, :, :), t)
            s%ax(:, :, t) = s%fa(:, :, t)%re; s%ay(:, :, t) = s%fa(:, :, t)%im
        end if
        call gk_nl_to_grid(s, s%j0(b, k, :, :)*phi(k, :, :), t)
        s%cx(:, :, t) = s%fa(:, :, t)%re; s%cy(:, :, t) = s%fa(:, :, t)%im
    end subroutine gk_nl_potential_to_grid

    !> scale {f, J0 (phi - vt v_a apar)} on the grid, grad f in s%fa(:, :, t), into the real or the imaginary part of
    !> s%fb(:, :, t). gfortran 12 does not pass such a part to an argument of assumed shape.
    subroutine gk_nl_bracket_at(s, a, t, scale, imaginary)
        type(gk_nl_t), intent(inout) :: s
        integer, intent(in) :: a, t
        real(dp), intent(in) :: scale
        logical, intent(in) :: imaginary
        real(dp) :: u(s%nx, s%ny), w(s%nx, s%ny)
        if (s%coupled) then
            call gk_tube_frame(s%cx(:, :, t), s%cy(:, :, t), s%ax(:, :, t), s%ay(:, :, t), s%v(a), s%vt, u, w)
        else
            u = s%cx(:, :, t); w = s%cy(:, :, t)
        end if
        if (imaginary) then
            call gk_tube_bracket(s%fa(:, :, t)%re, s%fa(:, :, t)%im, u, w, scale, s%fb(:, :, t)%im)
        else
            call gk_tube_bracket(s%fa(:, :, t)%re, s%fa(:, :, t)%im, u, w, scale, s%fb(:, :, t)%re)
        end if
    end subroutine gk_nl_bracket_at

    !> s%fa(:, :, t) = d/dx u + i d/dy u on the nx x ny grid for the dealiased half
    !> spectrum u (k_y >= 0; k_y = 0 taken from k_x >= 0 and its conjugate).
    subroutine gk_nl_to_grid(s, u, t)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: u(:, :)
        integer, intent(in) :: t
        complex(dp) :: ax, ay
        integer :: i, j, ix, ixm
        associate (f => s%fa(:, :, t))
            f = 0
            do j = 1, s%nky
                do i = 1, s%nkx
                    if (j == 1 .and. s%ikx(i) < 0) cycle
                    ax = (0, 1)*s%kx(i)*u(i, j); ay = (0, 1)*s%ky(j)*u(i, j)
                    ix = modulo(s%ikx(i), s%nx) + 1
                    ixm = modulo(-s%ikx(i), s%nx) + 1
                    f(ix, j) = ax + (0, 1)*ay
                    if (j > 1) then
                        f(ixm, s%ny - j + 2) = conjg(ax) + (0, 1)*conjg(ay)
                    else if (s%ikx(i) > 0) then
                        f(ixm, 1) = conjg(ax) + (0, 1)*conjg(ay)
                    end if
                end do
            end do
            do j = 1, s%nky
                call fft_c2c(f(:, j), 1, s%planx, s%wsx(t))
                if (j > 1) call fft_c2c(f(:, s%ny - j + 2), 1, s%planx, s%wsx(t))
            end do
            do ix = 1, s%nx
                s%ybuf(:, t) = f(ix, :)
                call fft_c2c(s%ybuf(:, t), 1, s%plany, s%wsy(t))
                f(ix, :) = s%ybuf(:, t)
            end do
        end associate
    end subroutine gk_nl_to_grid

    !> Dealiased half spectra r1, r2 of the real and imaginary parts of
    !> s%fb(:, :, t) (overwritten), normalised so that gk_nl_to_grid inverts the transform.
    subroutine gk_nl_from_grid(s, t, r1, r2)
        type(gk_nl_t), intent(inout) :: s
        integer, intent(in) :: t
        complex(dp), intent(out) :: r1(:, :), r2(:, :)
        complex(dp) :: zp, zm
        integer :: i, j, ix
        associate (f => s%fb(:, :, t))
            do ix = 1, s%nx
                s%ybuf(:, t) = f(ix, :)
                call fft_c2c(s%ybuf(:, t), -1, s%plany, s%wsy(t))
                f(ix, :) = s%ybuf(:, t)
            end do
            do j = 1, s%nky
                call fft_c2c(f(:, j), -1, s%planx, s%wsx(t))
                if (j > 1) call fft_c2c(f(:, s%ny - j + 2), -1, s%planx, s%wsx(t))
            end do
            do j = 1, s%nky
                do i = 1, s%nkx
                    zp = f(modulo(s%ikx(i), s%nx) + 1, j)
                    zm = conjg(f(modulo(-s%ikx(i), s%nx) + 1, modulo(s%ny - j + 1, s%ny) + 1))
                    r1(i, j) = (zp + zm)/(2*s%nx*s%ny)
                    r2(i, j) = (0, -1)*(zp - zm)/(2*s%nx*s%ny)
                end do
            end do
            r1(1, 1) = 0; r2(1, 1) = 0
        end associate
    end subroutine gk_nl_from_grid

    !> Adaptive step: cfl times the RK4 bound of the linear rate plus the
    !> E x B rate kxfac (k_x,max max|d phi/dy| + k_y,max max|d phi/dx|).
    real(dp) function gk_nl_dt(s) result(dt)
        type(gk_nl_t), intent(inout) :: s
        real(dp) :: vx, vy, ax, ay, flutter
        integer :: k
        vx = 0; vy = 0; ax = 0; ay = 0; flutter = s%vt*maxval(s%v)
        if (s%nonlinear) then
            call gk_nl_fields(s, s%q)
            do k = 1, s%nz
                call gk_nl_to_grid(s, s%phi(k, :, :), 1)
                vx = max(vx, maxval(abs(aimag(s%fa(:, :, 1)))))
                vy = max(vy, maxval(abs(real(s%fa(:, :, 1), dp))))
                if (.not. s%coupled) cycle
                call gk_nl_to_grid(s, s%apar(k, :, :), 1)
                ax = max(ax, maxval(abs(aimag(s%fa(:, :, 1)))))
                ay = max(ay, maxval(abs(real(s%fa(:, :, 1), dp))))
            end do
            vx = vx + flutter*ax; vy = vy + flutter*ay
        end if
        dt = min(s%dt_max, s%cfl*2.5_dp/(merge(s%rate_lin, 0.0_dp, s%linear) &
            + abs(s%kxfac)*(maxval(s%kx)*vx + maxval(s%ky)*vy)))
        ! The collision rates on the RKC interval [-beta, 0] over dt/2.
        if (s%rkc%stages >= 2 .and. s%linear) dt = min(dt, s%cfl*2*s%rkc%beta/s%rate_coll)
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
        part = ALL_TERMS
        if (s%rkc%stages >= 2 .and. s%linear) then
            part = COLLISIONLESS
            coll%s => s
            qf(1:size(s%q)) => s%q
            call rkc_step(coll, s%rkc, s%t, dt/2, qf, s%rkc_work)
        end if
        call gk_nl_rhs(s, s%q, s%k1, part)
        s%tmp = s%q + dt/2*s%k1
        call gk_nl_rhs(s, s%tmp, s%k2, part)
        s%tmp = s%q + dt/2*s%k2
        call gk_nl_rhs(s, s%tmp, s%k3, part)
        s%tmp = s%q + dt*s%k3
        call gk_nl_rhs(s, s%tmp, s%k4, part)
        s%q = s%q + dt/6*(s%k1 + 2*s%k2 + 2*s%k3 + s%k4)
        if (part == COLLISIONLESS) call rkc_step(coll, s%rkc, s%t + dt/2, dt/2, qf, s%rkc_work)
        do i = 1, s%nkx
            if (s%ikx(i) < 0) s%q(:, :, :, i, 1) = conjg(s%q(:, :, :, s%conj_kx(i), 1))
        end do
        s%t = s%t + dt
    end subroutine gk_nl_step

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
        complex(dp), intent(in) :: q(:, :, :, :, :)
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
