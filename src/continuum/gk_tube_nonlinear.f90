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
!! with |d/dz| on the periodically extended chain; v2_hermite takes the v^2 of the curvature drift as GX does.
module milca_gk_tube_nonlinear
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite, gauss_gen_laguerre
    use milca_fourier_batch, only: fourier_batch_init
    use milca_gk_flux_tube, only: hermite_functions, hermite_function_derivative
    use milca_gk_eik, only: gk_eik_t
    use fortnum_ode_rkc, only: rkc_scheme, rkc_complex_rhs_t, rkc_step
    use milca_gk_tube_leaves, only: gk_tube_mode, gk_tube_velocity, gk_tube_flux, gk_tube_energy
    use milca_gk_dougherty, only: dougherty_v_matrix, dougherty_y_derivative, dougherty_y_matrix
    use milca_gk_tube_step
    implicit none
    private
    public :: gk_nl_geometry_t, gk_nl_t, gk_nl_init, gk_nl_fields, gk_nl_rhs, gk_nl_step, gk_nl_dt, gk_nl_measure_rate, &
        gk_nl_noise, GK_POWERS, &
        gk_nl_heat_flux, gk_nl_energy, gk_nl_spectra, gk_nl_random_state, gk_nl_segment, gk_nl_line, gk_nl_chain_apply, &
        gk_nl_moments, gk_nl_add_bracket, gk_nl_add_pair_bracket, gk_nl_combine, gk_nl_collide, gk_nl_v2_rest
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    !> Applications of the linear terms in a power iteration for their spectral radius
    integer, parameter :: GK_POWERS = 30

    !> One 2 pi segment on the uniform points z(1) = -pi .. z(nz) = pi - dz,
    !> drifts as in the eik file.
    type :: gk_nl_geometry_t
        real(dp), allocatable :: z(:), bmag(:), dbdz(:), grho(:), gds2(:), gds21(:), gds22(:), &
            cvdrift(:), gbdrift(:), cvdrift0(:), gbdrift0(:)
        real(dp) :: gradpar = 1, shat = 0.8_dp, kxfac = 1
    end type

    !> The collision part of the right-hand side for the RKC step.
    type, extends(rkc_complex_rhs_t) :: nl_collisions_t
        type(gk_nl_t), pointer :: s => null()
    contains
        procedure :: eval => nl_collisions
    end type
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
        damp = [(merge(-s%nv, 0, m == s%nv - 1), m=0, s%nv - 1)]
        s%v2_rest = filter_matrix(ph, damp, lam)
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
            + maxval(abs(s%cvd))*(maxval(s%v**2) + merge(s%nv, 0, s%v2_hermite)) + maxval(abs(s%gbd))*maxval(s%mu)*maxval(g%bmag) &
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

    !> One RK4 step of length dt, Strang-split with RKC collisions for
    !> rkc_stages >= 2; the zonal modes keep their reality condition.
    subroutine gk_nl_step(s, dt, full)
        type(gk_nl_t), intent(inout), target :: s
        real(dp), intent(in) :: dt
        !> Step of the end damping, for a dt cut short to reach an output time. Else its rate would jump there
        real(dp), intent(in), optional :: full
        type(nl_collisions_t) :: coll
        complex(dp), pointer, contiguous :: qf(:)
        real(dp) :: t
        if (s%rkc%stages < 2 .or. .not. s%linear) then
            call gk_nl_rk4(s, dt, full)
            return
        end if
        coll%s => s; t = s%t
        qf(1:size(s%q)) => s%q
        call rkc_step(coll, s%rkc, t, dt/2, qf, s%rkc_work)
        call gk_nl_rk4(s, dt, full, COLLISIONLESS)
        call rkc_step(coll, s%rkc, t + dt/2, dt/2, qf, s%rkc_work)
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
        ! Sums per k_y, added in their order, so that the result does not depend on the threads
        real(dp) :: part(s%nv), particles(s%nv), heat(s%nky), total(s%nky)
        integer :: i, j, k, b
        call gk_nl_fields(s, s%q)
        heat = 0; total = 0
        !$omp parallel do schedule(dynamic) private(i, k, b, part, particles)
        do j = 2, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    do b = 1, s%nmu
                        call gk_tube_flux(s%q(:, b, k, i, j)%re, s%q(:, b, k, i, j)%im, s%phi(k, i, j)%re, s%phi(k, i, j)%im, &
                            s%apar(k, i, j)%re, s%apar(k, i, j)%im, s%v, s%vt, s%mu(b), s%bmag(k), s%ky(j), s%j0(b, k, i, j), &
                            s%w(:, b, k), s%fluxfac(k), part, particles)
                        heat(j) = heat(j) + sum(part); total(j) = total(j) + sum(particles)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        qi = sum(heat)
        if (present(gamma)) gamma = sum(total)/s%temperature
    end function gk_nl_heat_flux

    !> Quadratic invariants of the E x B term, with the Hermitian weight 2 of k_y > 0
    !> and <.> over z: wg = <sum |G|^2 F_M>/2 and wphi = <Re(conj(phi) D phi)>/2.
    subroutine gk_nl_energy(s, q, wg, wphi)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in), contiguous :: q(:, :, :, :, :)
        real(dp), intent(out) :: wg, wphi
        complex(dp) :: n
        real(dp) :: part(s%nv, s%nmu), g(s%nky), f(s%nky)
        integer :: i, j, k, b
        call gk_nl_fields(s, q)
        g = 0; f = 0
        !$omp parallel do schedule(dynamic) private(i, k, b, n, part)
        do j = 1, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    call gk_tube_energy(q(:, :, k, i, j)%re, q(:, :, k, i, j)%im, s%w(:, :, k), s%sf(:, :, k), part)
                    g(j) = g(j) + s%wz(k)*sum(part)
                    n = 0
                    do b = 1, s%nmu
                        n = n + s%j0(b, k, i, j)*sum(s%w(:, b, k)*q(:, b, k, i, j))
                    end do
                    f(j) = f(j) + s%wz(k)*real(conjg(s%phi(k, i, j))*n, dp)/2
                end do
            end do
        end do
        !$omp end parallel do
        wg = g(1) + 2*sum(g(2:)); wphi = f(1) + 2*sum(f(2:))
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
