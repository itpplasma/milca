!> Linear electrostatic gyrokinetics of one flux tube with kinetic ions and
!! Boltzmann or kinetic electrons, the GK1 rung of docs/gyrokinetics.md, as an initial
!! value problem along the field-line coordinate z. Units v_ti = rho_i = 1.
!! With F_M = exp(-v^2/2 - mu B)/(2 pi)^(3/2), h = F_M H and g = F_M G the
!! gyrokinetic equation divided by F_M reads
!!   dG/dt = -v gradpar dH/dz + mu gradpar (dB/dz) dH/dv - i omega_d H
!!           - i omega_T J0 phi,       H = G + J0 phi,                     (1)
!!   omega_d = cv v^2 + gb mu B,   omega_T = omega_n + omega_t (v^2/2 + mu B - 3/2),
!!   (1 + tau_ie - int J0^2 F_M) phi = int J0 G F_M d^3v,                  (2)
!! where the terms v mu dB/dz H of the parallel streaming and of the mirror
!! force cancel. The unknown is Q = G exp(-v^2/4 - mu B/2) (h over sqrt(F_M)),
!! for which (1) keeps its form, on Gauss-Hermite nodes in v, Gauss-Laguerre
!! nodes in mu B_min and a uniform z grid. dQ/dv is the derivative in the span
!! of the Hermite functions, skew in the quadrature norm, so the mirror force
!! cannot grow energy; dQ/dz is a third-order upwind difference with h = 0
!! at the inflow ends, or periodic (the slab limit of GK0).
!! With finite_volume the unknown is h itself, (1) again keeping its form, on
!! the centres of uniform cells in v_par and sqrt(mu), with the central
!! difference for d/dv and the conservative Dougherty operator
!! dougherty_fv_apply; every velocity integral is the midpoint sum. The complex
!! frequency is i d log(phi(z0))/dt over the last fifth of an RK4 run, with
!! the phase unwrapped every 50 steps.
!! gk_tube_eigen finds the eigenvalues lambda = -i omega of the same right-hand
!! side A nearest a shift sigma by Krylov-Schur on (A - sigma)^(-1). With
!! phi = P g (2) and h = g + S phi, S = J0 sqrt(F_M), (1) reads
!!   A g = L h + D phi = L g + U P g,   U phi = L S phi + D phi,           (3)
!! where L (streaming, mirror force, drift) couples neither mu nodes nor,
!! beyond the stencil, z points: L - sigma is banded in (v, z) for each mu.
!! The field term has rank nz, so (A - sigma)^(-1) follows from the band LU
!! of L - sigma and the nz x nz capacitance matrix C = 1 + P (L - sigma)^(-1) U
!! (Woodbury). The band entries are probed from L itself.
!! With trapped > 0 gk_tube_eigen and gk_tube_root add the response H_e of the
!! electrons (milca_gk_electrons), G_e = H_e + tau_ie phi,
!!   dG_e/dt = -v_par gradpar dH_e/dz - i omega_de H_e - i omega_Te phi + C H_e, (4)
!! along closed orbits in the wells and open ones of the passing electrons.
!! (2) gains -int H_e F_M on the right, so that (3) keeps its form with a
!! small band matrix per orbit and energy.
module milca_gk_flux_tube
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite, gauss_gen_laguerre
    use fortnum_lapack_lu, only: fortnum_zgbtrf, fortnum_zgbtrs, fortnum_zgetrf, fortnum_zgetrs
    use fortnum_eigen, only: krylov_schur, eigen_options_t, eigen_stats_t, EIGEN_OK, EIGEN_NEAREST, &
        eigen_complex_operator_dp_t, eigen_complex_solve_dp_t
    use fortnum_ode_rkc, only: rkc_scheme_t, rkc_scheme, rkc_complex_rhs_t, rkc_step
    use milca_gk_electrons, only: gk_electrons_t, upwind_weights
    use milca_gk_dougherty, only: dougherty_v_matrix, dougherty_y_derivative, dougherty_apply, &
        dougherty_fv_apply
    implicit none
    private
    public :: gk_tube_t, gk_tube_frequency, gk_tube_eigen, gk_tube_root, hermite_functions, &
        hermite_function_derivative
    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> Coefficients on the uniform z grid z(1:nz) (periodic: z(nz) + dz is z(1)).
    type :: gk_tube_t
        real(dp), allocatable :: z(:), bmag(:), dbdz(:), kperp2(:), cv(:), gb(:)
        real(dp) :: gradpar = 1, omega_n = 0, omega_t = 0, tau_ie = 1
        !> Dougherty collision frequency (milca_gk_dougherty), GX's vnewk
        real(dp) :: nu = 0
        logical :: periodic = .false.
        !> h on the cell centres of uniform grids in v_par, |v_par| < v_max, and
        !> sqrt(mu), v_perp < v_max at B_min, with dougherty_fv_apply, in place
        !> of the Gauss-Hermite and Gauss-Laguerre nodes
        logical :: finite_volume = .false.
        real(dp) :: v_max = 6
        !> s >= 2: Strang splitting of each step dt into collisions over dt/2
        !> by an s-stage RKC step of damping rkc_damping (fortnum_ode_rkc), the
        !> rest over dt by RK4, collisions over dt/2; 0: RK4 of everything
        integer :: rkc_stages = 0
        real(dp) :: rkc_damping = 2.0_dp/13
        !> Trapped and passing pitch cells and energies of the electrons, 0: Boltzmann electrons.
        !> Counts in gk_tube_eigen and gk_tube_root. mass: m_i/m_e, omega_te like omega_t, nu_e the collision frequency at v = v_te
        integer :: trapped = 0, passing = 0, energies = 8
        real(dp) :: mass = 3672, omega_te = 0, nu_e = 0, zeff = 1
    end type

    !> Velocity nodes and the coefficients of (1)-(2) at every node and z.
    type :: tube_op_t
        integer :: nv = 0, nmu = 0, nz = 0
        !> dvc, ds: cell widths in v_par and sqrt(mu) (finite volumes); crate:
        !> a bound of the collision rates over nu; dnorm: a bound of the norm of dv
        real(dp) :: dz = 0, bmin = 0, dvc = 0, ds = 0, crate = 0, dnorm = 0
        !> dlo(a):dhi(a), the nonzero columns of row a of dv
        integer, allocatable :: dlo(:), dhi(:)
        real(dp), allocatable :: v(:), y(:), mu(:), dv(:, :), lv(:, :), dy(:, :)
        real(dp), allocatable :: j0(:, :, :), j1(:, :, :), w(:, :, :), sf(:, :, :), od(:, :, :), &
            ot(:, :, :), den(:)
    end type

    !> Factors of A - sigma: band LU of L - sigma per mu node, LU of C.
    type :: tube_shift_t
        type(gk_tube_t) :: p
        type(tube_op_t) :: o
        complex(dp) :: sigma = 0
        integer :: bw = 0
        complex(dp), allocatable :: ab(:, :, :), cap(:, :)
        integer, allocatable :: ipiv(:, :), cpiv(:)
        type(gk_electrons_t) :: t
        integer :: ions = 0, size = 0 !! of the state of the ions and of the whole one
    end type

    type, extends(eigen_complex_operator_dp_t) :: tube_apply_t
        type(tube_shift_t), pointer :: s => null()
    contains
        procedure :: apply => tube_apply
    end type

    type, extends(eigen_complex_solve_dp_t) :: tube_solve_t
        type(tube_shift_t), pointer :: s => null()
    contains
        procedure :: solve => tube_shift_solve
    end type

    !> The collision part of (1) as the right-hand side of an RKC step.
    type, extends(rkc_complex_rhs_t) :: tube_collisions_t
        type(gk_tube_t), pointer :: p => null()
        type(tube_op_t), pointer :: o => null()
    contains
        procedure :: eval => tube_collisions
    end type

    !> Parts of the right-hand side.
    integer, parameter :: ALL_TERMS = 0, COLLISIONLESS = 1, COLLISIONS = 2
contains
    !> omega from nv Hermite and nmu mu nodes, steps dt up to t_end (RK4, or
    !> Strang-split with RKC collisions); status 2 if dt exceeds the stability
    !> bound of RK4 on its part of the operator or of the RKC step on the
    !> collisions.
    subroutine gk_tube_frequency(p, nv, nmu, dt, t_end, omega, status, phi_out)
        type(gk_tube_t), intent(in), target :: p
        integer, intent(in) :: nv, nmu
        real(dp), intent(in) :: dt, t_end
        complex(dp), intent(out) :: omega
        integer, intent(out) :: status
        complex(dp), intent(out), optional :: phi_out(:)
        type(tube_op_t), target :: o
        type(tube_collisions_t) :: coll
        type(rkc_scheme_t) :: scheme
        complex(dp), allocatable :: g(:), k1(:), k2(:), k3(:), k4(:), work(:, :)
        complex(dp), allocatable :: zphase(:)
        complex(dp) :: pa, pb, acc
        real(dp) :: ta, crate
        integer :: nz, k, s, nstep, sa, i0, part, info
        logical :: split
        status = 1
        nz = size(p%z)
        if (nz < 8 .or. nv < 2 .or. nmu < 1 .or. p%rkc_stages == 1 .or. p%rkc_stages < 0) return
        split = p%rkc_stages >= 2 .and. p%nu > 0
        call tube_setup(p, nv, nmu, o)
        part = merge(COLLISIONLESS, ALL_TERMS, split)
        crate = merge(0.0_dp, p%nu*o%crate, split)
        if (split) then
            call rkc_scheme(p%rkc_stages, p%rkc_damping, scheme, info)
            if (info /= 0) return
            ! The collision rates lie on the negative real axis, the RKC
            ! interval [-beta, 0].
            if (dt/2*p%nu*o%crate > scheme%beta) then
                status = 2
                return
            end if
            coll%p => p
            coll%o => o
            allocate (work(nv*nmu*nz, 4))
        end if
        ! RK4 is stable on the imaginary axis up to |lambda dt| = 2.8: bound the
        ! largest rate of streaming (upwind stencil, |eig| <= 2/dz), mirror
        ! force (norm of dv) and drift, and refuse a step beyond it.
        if (dt*(maxval(abs(o%v))*abs(p%gradpar)*2/o%dz &
            + maxval(o%mu)*abs(p%gradpar)*maxval(abs(p%dbdz))*o%dnorm &
            + maxval(abs(o%od)) + crate) > 2.5_dp) then
            status = 2
            return
        end if
        allocate (g(nv*nmu*nz))
        allocate (k1, k2, k3, k4, mold=g)
        ! Initial value: a smooth density pulse (periodic: the first harmonic).
        allocate (zphase(nz))
        if (p%periodic) then
            zphase = exp(cmplx(0, 2*pi*(p%z - p%z(1))/(nz*o%dz), dp))
        else
            zphase = exp(-(p%z/(0.2_dp*(p%z(nz) - p%z(1))))**2)
        end if
        do k = 1, nz
            g(1 + nv*nmu*(k - 1):nv*nmu*k) = zphase(k)*reshape(o%sf(:, :, k), [nv*nmu])
        end do
        i0 = minloc(abs(p%z - (p%z(1) + p%z(nz))/2), 1)
        nstep = nint(t_end/dt); sa = nstep - nstep/5
        ! The log of phi is accumulated every 50 steps, so its phase unwraps.
        pa = 0; ta = 0; acc = 0
        do s = 1, nstep
            if (split) call rkc_step(coll, scheme, 0.0_dp, dt/2, g, work)
            call tube_rhs(p, o, g, k1, part)
            call tube_rhs(p, o, g + dt/2*k1, k2, part)
            call tube_rhs(p, o, g + dt/2*k2, k3, part)
            call tube_rhs(p, o, g + dt*k3, k4, part)
            g = g + dt/6*(k1 + 2*k2 + 2*k3 + k4)
            if (split) call rkc_step(coll, scheme, 0.0_dp, dt/2, g, work)
            if (mod(s, 50) == 0 .or. s == sa .or. s == nstep) then
                pb = tube_field(o, g, i0)
                if (pb == 0) return
                if (s > sa) acc = acc + log(pb/pa)
                if (s == sa) ta = s*dt
                g = g/abs(pb)
                pa = pb/abs(pb)
            end if
        end do
        omega = (0, 1)*acc/(nstep*dt - ta)
        if (present(phi_out)) then
            do k = 1, min(nz, size(phi_out))
                phi_out(k) = tube_field(o, g, k)
            end do
        end if
        status = 0
    end subroutine gk_tube_frequency

    !> The size(omega) eigenvalues omega = i lambda of (1)-(2) (phi ~ exp(-i
    !> omega t)) nearest omega_s, with phi(:, k) of each, normalised to 1 at its
    !> largest |phi|, and the residual |A x - lambda x| of the unit eigenvector.
    !> Status 1: invalid input or nu > 0 (the Dougherty operator couples the mu
    !> nodes, so L is not banded per mu); 3: the band LU fails its check;
    !> 4: Krylov-Schur did not converge.
    subroutine gk_tube_eigen(p, nv, nmu, omega_s, omega, phi, status, residual, flux)
        type(gk_tube_t), intent(in) :: p
        integer, intent(in) :: nv, nmu
        complex(dp), intent(in) :: omega_s
        complex(dp), intent(out) :: omega(:), phi(:, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: residual(:)
        !> Particle flux of ions and electrons, heat flux of ions and electrons in n T_i, along
        !> grad x per k_y and per surface average of |phi|^2
        real(dp), intent(out), optional :: flux(:, :)
        type(tube_shift_t), target :: s
        type(tube_apply_t) :: ap
        type(tube_solve_t) :: sv
        type(eigen_options_t) :: options
        type(eigen_stats_t) :: stats
        complex(dp), allocatable :: start(:, :, :), first(:), vec(:, :), lam(:)
        real(dp), allocatable :: res(:)
        integer :: nz, nev, a, c, k, info, im, ng
        status = 1
        omega = 0; phi = 0
        nz = size(p%z); nev = size(omega)
        if (nz < 8 .or. nv < 2 .or. nmu < 1 .or. nev < 1 .or. p%nu > 0) return
        if (size(phi, 1) /= nz .or. size(phi, 2) /= nev) return
        s%p = p
        call tube_setup(p, nv, nmu, s%o)
        s%sigma = -(0, 1)*omega_s
        call shift_factor(s, status)
        if (status /= 0) return
        ! A deterministic start with every z parity and velocity structure,
        ! zero at the inflow ends, where A has zero rows.
        allocate (start(nv, nmu, nz))
        do c = 1, nz
            do k = 1, nmu
                do a = 1, nv
                    im = a + nv*(k - 1 + nmu*(c - 1))
                    start(a, k, c) = s%o%sf(a, k, c)*cmplx(sin(1.7_dp*im) + 0.3_dp*cos(0.37_dp*im), &
                        cos(0.91_dp*im), dp)
                end do
            end do
        end do
        if (.not. p%periodic) then
            do a = 1, nv
                start(a, :, merge(1, nz, s%o%v(a) > 0)) = 0
            end do
        end if
        ap%s => s; sv%s => s
        ng = nv*nmu*nz
        allocate (first(s%size), source=(0.5_dp, 0.2_dp))
        first(:ng) = reshape(start, [ng])
        options%which = EIGEN_NEAREST
        options%max_basis = max(24, 3*nev)
        options%max_restarts = 200
        allocate (vec(size(first), nev), lam(nev), res(nev))
        call krylov_schur(ap, first, lam, vec, res, 1.0e-10_dp, options, &
            info, stats, solve_shift=sv, sigma=s%sigma)
        if (present(residual)) residual = res(:min(nev, size(residual)))
        if (info /= EIGEN_OK) then
            status = 4
            return
        end if
        omega = (0, 1)*lam
        do k = 1, nev
            call shift_field(s, vec(:, k), phi(:, k))
            if (present(flux)) call shift_flux(s, vec(:, k), phi(:, k), flux(:, k))
            phi(:, k) = phi(:, k)/phi(maxloc(abs(phi(:, k)), 1), k)
        end do
        status = 0
    end subroutine gk_tube_eigen

    !> One eigenvalue from the start omega by Newton's method on C(sigma) phi = 0, sigma = -i omega,
    !> the nz x nz matrix of (3): with C' = P (L - sigma)^(-2) U
    !>   psi = C^(-1) C' phi,  sigma <- sigma - (phi^* phi)/(phi^* psi),  phi <- psi.           (5)
    !> phi on input is the start, 0 for a pulse. steps: iterations. Status 1: invalid input;
    !> 3: factorisation; 4: no convergence to |d omega| < tolerance |omega|. flux as in gk_tube_eigen.
    subroutine gk_tube_root(p, nv, nmu, tolerance, omega, phi, status, flux, steps)
        type(gk_tube_t), intent(in) :: p
        integer, intent(in) :: nv, nmu
        real(dp), intent(in) :: tolerance
        complex(dp), intent(inout) :: omega, phi(:)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: flux(4)
        integer, intent(out), optional :: steps
        integer, parameter :: most = 25
        type(tube_shift_t) :: s
        complex(dp), allocatable :: g(:), psi(:)
        complex(dp) :: change
        integer :: nz, it, info
        status = 1
        nz = size(p%z)
        if (nz < 8 .or. nv < 2 .or. nmu < 1 .or. p%nu > 0 .or. size(phi) /= nz) return
        if (all(phi == 0)) phi = exp(-(p%z/(0.1_dp*(p%z(nz) - p%z(1))))**2)
        s%p = p
        call tube_setup(p, nv, nmu, s%o)
        do it = 1, most
            if (present(steps)) steps = it
            s%sigma = -(0, 1)*omega
            call shift_factor(s, status)
            if (status /= 0) return
            if (.not. allocated(g)) allocate (g(s%size), psi(nz))
            phi = phi/sqrt(sum(abs(phi)**2))
            call field_image(s, phi, g)
            call band_solve(s, g)
            call band_solve(s, g)
            call shift_field(s, g, psi)
            call fortnum_zgetrs('N', nz, 1, s%cap, nz, s%cpiv, psi, nz, info)
            change = -1/dot_product(phi, psi)
            phi = psi
            omega = omega + (0, 1)*change
            if (abs(change) < tolerance*abs(omega)) exit
        end do
        status = merge(0, 4, it <= most)
        if (status == 0 .and. present(flux)) then
            ! g = -(L - sigma)^(-1) U phi of the eigenvector
            call field_image(s, phi, g)
            call band_solve(s, g)
            g = -g
            call shift_flux(s, g, phi, flux)
        end if
        phi = phi/phi(maxloc(abs(phi), 1))
    end subroutine gk_tube_root

    !> Velocity nodes and coefficients of p on nv Hermite and nmu mu nodes, or
    !> on nv x nmu finite volumes.
    subroutine tube_setup(p, nv, nmu, o)
        type(gk_tube_t), intent(in) :: p
        integer, intent(in) :: nv, nmu
        type(tube_op_t), intent(out) :: o
        real(dp) :: x(nv), wx(nv), wy(nmu)
        integer :: nz, i, j, k
        nz = size(p%z)
        o%nv = nv; o%nmu = nmu; o%nz = nz
        o%dz = p%z(2) - p%z(1)
        o%bmin = minval(p%bmag)
        allocate (o%j0(nv, nmu, nz), o%w(nv, nmu, nz), o%od(nv, nmu, nz), o%ot(nv, nmu, nz), o%den(nz), &
            o%sf(nv, nmu, nz), o%j1(nv, nmu, nz))
        if (p%finite_volume) then
            ! sf = F_M, w = F_M d^3v with d^3v = 4 pi B s ds dv, mu = s^2
            o%dvc = 2*p%v_max/nv
            o%ds = p%v_max/sqrt(2*o%bmin)/nmu
            o%v = [(-p%v_max + (i - 0.5_dp)*o%dvc, i=1, nv)]
            o%mu = [((j - 0.5_dp)*o%ds, j=1, nmu)]**2
            o%y = o%mu*o%bmin
            allocate (o%dv(nv, nv))
            o%dv = 0
            do i = 1, nv - 1
                o%dv(i, i + 1) = 1/(2*o%dvc)
                o%dv(i + 1, i) = -1/(2*o%dvc)
            end do
            o%dnorm = 1/o%dvc
            o%crate = 4/o%dvc**2 + 2*p%v_max/o%dvc + 4/(2*o%bmin*o%ds**2) + 2*p%v_max/(sqrt(2*o%bmin)*o%ds) &
                + maxval(p%kperp2)
            do k = 1, nz
                do j = 1, nmu
                    o%sf(:, j, k) = exp(-o%v**2/2 - o%mu(j)*p%bmag(k))/(2*pi)**1.5_dp
                    o%w(:, j, k) = o%sf(:, j, k)*4*pi*p%bmag(k)*sqrt(o%mu(j))*o%ds*o%dvc
                end do
            end do
        else
            call gauss_hermite(nv, x, wx)
            o%v = sqrt(2.0_dp)*x
            wx = wx/sqrt(pi)
            allocate (o%y(nmu))
            call gauss_gen_laguerre(nmu, 0.0_dp, o%y, wy)
            o%mu = o%y/o%bmin
            o%dv = hermite_function_derivative(x)/sqrt(2.0_dp)
            o%lv = dougherty_v_matrix(x, wx*sqrt(pi), hermite_functions(x))
            o%dy = dougherty_y_derivative(o%y, wy)
            o%dnorm = norm2(o%dv)
            o%crate = nv + 4*nmu*maxval(p%bmag)/o%bmin + maxval(p%kperp2)
            do k = 1, nz
                do j = 1, nmu
                    o%sf(:, j, k) = exp(-o%v**2/4 - o%mu(j)*p%bmag(k)/2)
                    o%w(:, j, k) = wx*wy(j)*(p%bmag(k)/o%bmin)*exp(o%y(j)*(1 - p%bmag(k)/o%bmin))
                end do
            end do
        end if
        allocate (o%dlo(nv), o%dhi(nv))
        do i = 1, nv
            o%dlo(i) = findloc(abs(o%dv(i, :)) > 0, .true., 1)
            o%dhi(i) = findloc(abs(o%dv(i, :)) > 0, .true., 1, back=.true.)
            if (o%dlo(i) == 0) o%dhi(i) = -1
        end do
        do k = 1, nz
            do j = 1, nmu
                do i = 1, nv
                    o%j0(i, j, k) = bessel_j0(sqrt(2*o%mu(j)*p%bmag(k)*p%kperp2(k)))
                    o%j1(i, j, k) = bessel_j1(sqrt(2*o%mu(j)*p%bmag(k)*p%kperp2(k)))
                    o%od(i, j, k) = p%cv(k)*o%v(i)**2 + p%gb(k)*o%mu(j)*p%bmag(k)
                    o%ot(i, j, k) = p%omega_n + p%omega_t*(o%v(i)**2/2 + o%mu(j)*p%bmag(k) - 1.5_dp)
                end do
            end do
            o%den(k) = 1 + p%tau_ie - sum(o%w(:, :, k)*o%j0(:, :, k)**2)
            o%w(:, :, k) = o%w(:, :, k)/o%sf(:, :, k)
        end do
    end subroutine tube_setup

    !> phi at z point kk from quasineutrality (2).
    complex(dp) function tube_field(o, gg, kk) result(f)
        type(tube_op_t), intent(in) :: o
        complex(dp), intent(in) :: gg(o%nv, o%nmu, o%nz)
        integer, intent(in) :: kk
        f = sum(o%w(:, :, kk)*o%j0(:, :, kk)*gg(:, :, kk))/o%den(kk)
    end function tube_field

    !> dg = A g, the right-hand side of (1).
    subroutine tube_rhs(p, o, gg, dg, part)
        type(gk_tube_t), intent(in) :: p
        type(tube_op_t), intent(in) :: o
        complex(dp), intent(in) :: gg(o%nv, o%nmu, o%nz)
        complex(dp), intent(out) :: dg(o%nv, o%nmu, o%nz)
        integer, intent(in) :: part
        complex(dp), allocatable :: h(:, :, :)
        complex(dp) :: phi(o%nz)
        integer :: c
        allocate (h(o%nv, o%nmu, o%nz))
        !$omp parallel do schedule(static)
        do c = 1, o%nz
            phi(c) = tube_field(o, gg, c)
            h(:, :, c) = gg(:, :, c) + o%j0(:, :, c)*o%sf(:, :, c)*phi(c)
        end do
        !$omp end parallel do
        call tube_stream(p, o, h, phi, dg, part)
    end subroutine tube_rhs

    !> dg = L h + D phi of (3), for h and phi given independently; part
    !> selects all terms, all but the collisions, or the collisions alone.
    subroutine tube_stream(p, o, h, phi, dg, part)
        type(gk_tube_t), intent(in) :: p
        type(tube_op_t), intent(in) :: o
        complex(dp), intent(in) :: h(o%nv, o%nmu, o%nz), phi(o%nz)
        complex(dp), intent(out) :: dg(o%nv, o%nmu, o%nz)
        integer, intent(in) :: part
        complex(dp) :: dhz, cq(o%nv, o%nmu)
        integer :: a, b, c
        !$omp parallel do schedule(static) private(a, b, dhz, cq)
        do c = 1, o%nz
            dg(:, :, c) = 0
            if (part /= COLLISIONS) then
            do b = 1, o%nmu
                do a = 1, o%nv
                    dhz = upwind_dz(h(a, b, :), c, o%v(a), o%dz, p%periodic)
                    dg(a, b, c) = -o%v(a)*p%gradpar*dhz &
                        + o%mu(b)*p%gradpar*p%dbdz(c)*dot_product(o%dv(a, o%dlo(a):o%dhi(a)), &
                        h(o%dlo(a):o%dhi(a), b, c)) &
                        - (0, 1)*o%od(a, b, c)*h(a, b, c) &
                        - (0, 1)*o%ot(a, b, c)*o%j0(a, b, c)*o%sf(a, b, c)*phi(c)
                end do
            end do
            end if
            if (part == COLLISIONLESS) then
                continue
            else if (p%nu > 0 .and. p%finite_volume) then
                call dougherty_fv_apply(p%nu, p%kperp2(c), o%v, sqrt(2*o%mu*p%bmag(c)), o%dvc, &
                    sqrt(2*p%bmag(c))*o%ds, o%sf(:, :, c), o%w(:, :, c), o%j0(:, :, c), &
                    o%j1(:, :, c), h(:, :, c), cq)
                dg(:, :, c) = dg(:, :, c) + cq
            else if (p%nu > 0) then
                call dougherty_apply(p%nu, o%v, o%y, p%bmag(c)/o%bmin, p%kperp2(c), o%j0(:, :, c), &
                    o%j1(:, :, c), o%w(:, :, c), o%sf(:, :, c), o%lv, o%dy, h(:, :, c), cq)
                dg(:, :, c) = dg(:, :, c) + cq
            end if
        end do
        !$omp end parallel do
        if (.not. p%periodic) then
            ! h = 0 enters at the inflow ends: G = -J0 phi there.
            do a = 1, o%nv
                c = merge(1, o%nz, o%v(a) > 0)
                dg(a, :, c) = 0
            end do
        end if
    end subroutine tube_stream

    !> dH/dz at c along the line hz of spacing dz for speed sv, with h = 0
    !> beyond the ends unless periodic.
    pure complex(dp) function upwind_dz(hz, c, sv, dz, periodic) result(d)
        complex(dp), intent(in) :: hz(:)
        integer, intent(in) :: c
        real(dp), intent(in) :: sv, dz
        logical, intent(in) :: periodic
        real(dp) :: w(-2:2)
        integer :: k, nz
        nz = size(hz)
        w = upwind_weights(sv)
        d = 0
        do k = -2, 2
            if (periodic) then
                d = d + w(k)*hz(modulo(c + k - 1, nz) + 1)
            else if (c + k >= 1 .and. c + k <= nz) then
                d = d + w(k)*hz(c + k)
            end if
        end do
        d = d/dz
    end function upwind_dz

    !> Band LU of L - sigma for every mu node (index a + nv (c - 1), half
    !> bandwidth 2 nv from the upwind stencil, all of it when periodic) and LU of
    !> the capacitance matrix C of (3); status 3 if a factor fails or the band
    !> misses an entry of L.
    subroutine shift_factor(s, status)
        type(tube_shift_t), intent(inout) :: s
        integer, intent(out) :: status
        complex(dp), allocatable :: x(:, :, :), y(:, :, :), u(:, :, :), column(:)
        complex(dp) :: e(s%o%nz)
        real(dp) :: scale
        integer :: nv, nmu, nz, nb, bw, ncol, k, a, c, i, j, b, info, fails
        status = 3
        nv = s%o%nv; nmu = s%o%nmu; nz = s%o%nz; nb = nv*nz
        bw = merge(nb - 1, min(2*nv, nb - 1), s%p%periodic)
        s%bw = bw
        if (.not. allocated(s%ab)) &
            allocate (s%ab(3*bw + 1, nb, nmu), s%ipiv(nb, nmu), s%cap(nz, nz), s%cpiv(nz))
        allocate (x(nv, nmu, nz), y(nv, nmu, nz))
        ! Columns more than 2 bw apart share one probe of L.
        ncol = min(2*bw + 1, nb)
        s%ab = 0
        e = 0
        do k = 0, ncol - 1
            x = 0
            do i = k + 1, nb, ncol
                x(mod(i - 1, nv) + 1, :, (i - 1)/nv + 1) = 1
            end do
            call tube_stream(s%p, s%o, x, e, y, ALL_TERMS)
            do j = k + 1, nb, ncol
                do i = max(1, j - bw), min(nb, j + bw)
                    s%ab(2*bw + 1 + i - j, j, :) = y(mod(i - 1, nv) + 1, :, (i - 1)/nv + 1)
                end do
            end do
        end do
        s%ab(2*bw + 1, :, :) = s%ab(2*bw + 1, :, :) - s%sigma
        fails = 0
        !$omp parallel do schedule(dynamic) private(info) reduction(+:fails)
        do b = 1, nmu
            call fortnum_zgbtrf(nb, nb, bw, bw, s%ab(:, :, b), 3*bw + 1, s%ipiv(:, b), info)
            if (info /= 0) fails = fails + 1
        end do
        !$omp end parallel do
        if (fails > 0) return
        call factor_electrons(s, info)
        if (info /= 0) return
        ! The probe assumes the band: check (L - sigma) M^(-1) x = x.
        do c = 1, nz
            do b = 1, nmu
                do a = 1, nv
                    i = a + nv*(b - 1 + nmu*(c - 1))
                    x(a, b, c) = cmplx(sin(2.3_dp*i), cos(0.71_dp*i), dp)
                end do
            end do
        end do
        y = x
        call ion_solve(s, y)
        allocate (u(nv, nmu, nz))
        call tube_stream(s%p, s%o, y, e, u, ALL_TERMS)
        scale = sqrt(sum(abs(u)**2)) + abs(s%sigma)*sqrt(sum(abs(y)**2))
        u = u - s%sigma*y - x
        if (.not. sqrt(sum(abs(u)**2)) <= 1.0e-10_dp*scale) return
        ! C = 1 + P M^(-1) U, one column per z point.
        fails = 0
        !$omp parallel do schedule(dynamic) private(e, column) reduction(+:fails)
        do k = 1, nz
            allocate (column(s%size))
            e = 0
            e(k) = 1
            call field_image(s, e, column)
            call band_solve(s, column)
            call shift_field(s, column, s%cap(:, k))
            s%cap(k, k) = s%cap(k, k) + 1
            deallocate (column)
        end do
        !$omp end parallel do
        call fortnum_zgetrf(nz, nz, s%cap, nz, s%cpiv, info)
        if (info /= 0) return
        status = 0
    end subroutine shift_factor

    !> Electrons of L - sigma, whose part of tau_ie phi enters den of (2).
    subroutine factor_electrons(s, info)
        type(tube_shift_t), intent(inout) :: s
        integer, intent(out) :: info
        info = 0
        s%ions = s%o%nv*s%o%nmu*s%o%nz
        s%size = s%ions
        if (s%p%trapped < 1) return
        associate (p => s%p, t => s%t)
            if (t%states == 0) then
                call t%setup(p%bmag, p%cv, p%gb, p%tau_ie, sqrt(p%mass/p%tau_ie)*p%gradpar/s%o%dz, &
                    p%nu_e, p%zeff, p%trapped, p%passing, p%energies)
                s%o%den = s%o%den - p%tau_ie*sum(t%share(:, :t%cells), 2)
            end if
            s%size = s%ions + t%states*t%ne
            call t%factor(s%sigma, info)
        end associate
    end subroutine factor_electrons

    !> phi = P g from quasineutrality (2).
    subroutine shift_field(s, g, phi)
        type(tube_shift_t), intent(in) :: s
        complex(dp), intent(in) :: g(:)
        complex(dp), intent(out) :: phi(s%o%nz)
        complex(dp) :: electrons(s%o%nz)
        integer :: c
        do c = 1, s%o%nz
            phi(c) = tube_field(s%o, g, c)
        end do
        if (s%p%trapped < 1) return
        call s%t%moment(g(s%ions + 1:), 0*s%t%energy + 1, electrons)
        phi = phi - electrons/s%o%den
    end subroutine shift_field

    !> d = L h + D phi of (3), ions and electrons, for h and phi given independently.
    subroutine shift_stream(s, h, phi, d)
        type(tube_shift_t), intent(in) :: s
        complex(dp), intent(in) :: h(:), phi(s%o%nz)
        complex(dp), intent(out) :: d(:)
        call tube_stream(s%p, s%o, h, phi, d, ALL_TERMS)
        if (s%p%trapped > 0) call s%t%stream(h(s%ions + 1:), phi, s%p%omega_n, s%p%omega_te, &
            d(s%ions + 1:))
    end subroutine shift_stream

    !> h = g + S phi, h = H sqrt(F_M) of the ions and H_e of the electrons.
    subroutine shift_response(s, g, phi, h)
        type(tube_shift_t), intent(in) :: s
        complex(dp), intent(in) :: g(:), phi(s%o%nz)
        complex(dp), intent(out) :: h(:)
        integer :: c, n, e, k, z, at
        n = s%o%nv*s%o%nmu
        do c = 1, s%o%nz
            h(n*(c - 1) + 1:n*c) = g(n*(c - 1) + 1:n*c) &
                + reshape(s%o%j0(:, :, c)*s%o%sf(:, :, c), [n])*phi(c)
        end do
        if (s%p%trapped < 1) return
        at = s%ions
        do e = 1, s%t%ne
            do k = 1, s%t%cells
                do z = s%t%first(k), s%t%last(k)
                    h(at + 1:at + 2) = g(at + 1:at + 2) - s%p%tau_ie*phi(z)
                    at = at + 2
                end do
            end do
        end do
    end subroutine shift_response

    !> u = U phi = L S phi + D phi of (3).
    subroutine field_image(s, phi, u)
        type(tube_shift_t), intent(in) :: s
        complex(dp), intent(in) :: phi(s%o%nz)
        complex(dp), intent(out) :: u(:)
        complex(dp), allocatable :: h(:), zero(:)
        allocate (zero(size(u)), source=(0.0_dp, 0.0_dp))
        allocate (h, mold=zero)
        call shift_response(s, zero, phi, h)
        call shift_stream(s, h, phi, u)
    end subroutine field_image

    !> x = (L - sigma)^(-1) x of the ions from the band factors, mu node by mu node.
    subroutine ion_solve(s, x)
        type(tube_shift_t), intent(in) :: s
        complex(dp), intent(inout) :: x(s%o%nv, s%o%nmu, s%o%nz)
        complex(dp) :: r(s%o%nv, s%o%nz)
        integer :: b, info
        !$omp parallel do schedule(dynamic) private(r, info)
        do b = 1, s%o%nmu
            r = x(:, b, :)
            call fortnum_zgbtrs('N', s%o%nv*s%o%nz, s%bw, s%bw, 1, s%ab(:, :, b), 3*s%bw + 1, &
                s%ipiv(:, b), r, s%o%nv*s%o%nz, info)
            x(:, b, :) = r
        end do
        !$omp end parallel do
    end subroutine ion_solve

    !> x = (L - sigma)^(-1) x, ions and electrons.
    subroutine band_solve(s, x)
        type(tube_shift_t), intent(in) :: s
        complex(dp), intent(inout) :: x(:)
        call ion_solve(s, x)
        if (s%p%trapped > 0) call s%t%solve(x(s%ions + 1:))
    end subroutine band_solve

    !> Fluxes k_y Im(phi^* moment of H) over k_y <|phi|^2>, moments with J_0 of the ions.
    subroutine shift_flux(s, g, phi, flux)
        type(tube_shift_t), intent(in) :: s
        complex(dp), intent(in) :: g(:), phi(s%o%nz)
        real(dp), intent(out) :: flux(4)
        complex(dp) :: h(size(g)), moment(s%o%nz, 4), x(s%o%nv, s%o%nmu)
        real(dp) :: energy(s%o%nv, s%o%nmu)
        integer :: c, b, n
        call shift_response(s, g, phi, h)
        moment = 0
        n = s%o%nv*s%o%nmu
        do c = 1, s%o%nz
            x = s%o%w(:, :, c)*s%o%j0(:, :, c)*reshape(h(n*(c - 1) + 1:n*c), [s%o%nv, s%o%nmu])
            do b = 1, s%o%nmu
                energy(:, b) = s%o%v**2/2 + s%o%mu(b)*s%p%bmag(c)
            end do
            moment(c, 1) = sum(x)
            moment(c, 3) = sum(energy*x)
        end do
        if (s%p%trapped > 0) then
            call s%t%moment(h(s%ions + 1:), 0*s%t%energy + 1, moment(:, 2))
            call s%t%moment(h(s%ions + 1:), s%t%energy/s%p%tau_ie, moment(:, 4))
        end if
        do c = 1, 4
            flux(c) = sum(aimag(conjg(phi)*moment(:, c))/s%p%bmag)/sum(abs(phi)**2/s%p%bmag)
        end do
    end subroutine shift_flux

    subroutine tube_apply(self, x, y)
        class(tube_apply_t), intent(inout) :: self
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: y(:)
        complex(dp) :: phi(self%s%o%nz)
        complex(dp), allocatable :: h(:)
        allocate (h, mold=x)
        call shift_field(self%s, x, phi)
        call shift_response(self%s, x, phi, h)
        call shift_stream(self%s, h, phi, y)
    end subroutine tube_apply

    !> y = (A - sigma)^(-1) x by Woodbury: y = z - M^(-1) U C^(-1) P z,
    !> z = M^(-1) x, M = L - sigma.
    subroutine tube_shift_solve(self, x, y, info)
        class(tube_solve_t), intent(inout) :: self
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: y(:)
        integer, intent(out) :: info
        complex(dp), allocatable :: u(:)
        complex(dp) :: phi(self%s%o%nz)
        y = x
        call band_solve(self%s, y)
        call shift_field(self%s, y, phi)
        call fortnum_zgetrs('N', self%s%o%nz, 1, self%s%cap, self%s%o%nz, self%s%cpiv, phi, &
            self%s%o%nz, info)
        if (info /= 0) return
        allocate (u(size(x)))
        call field_image(self%s, phi, u)
        call band_solve(self%s, u)
        y = y - u
    end subroutine tube_shift_solve

    subroutine tube_collisions(self, t, y, f)
        class(tube_collisions_t), intent(inout) :: self
        real(dp), intent(in) :: t
        complex(dp), intent(in) :: y(:)
        complex(dp), intent(out) :: f(:)
        ! The collisions do not depend on t.
        associate (unused => t)
        end associate
        call tube_rhs(self%p, self%o, y, f, COLLISIONS)
    end subroutine tube_collisions

    !> Orthonormal Hermite functions psi_0 .. psi_(n-1) at the nodes x.
    function hermite_functions(x) result(phi)
        real(dp), intent(in) :: x(:)
        real(dp) :: phi(size(x), size(x))
        integer :: k, n
        n = size(x)
        phi(:, 1) = pi**(-0.25_dp)*exp(-x**2/2)
        if (n > 1) phi(:, 2) = sqrt(2.0_dp)*x*phi(:, 1)
        do k = 2, n - 1
            phi(:, k + 1) = sqrt(2.0_dp/k)*x*phi(:, k) - sqrt((k - 1.0_dp)/k)*phi(:, k - 1)
        end do
    end function hermite_functions

    !> d/dx at the Gauss-Hermite nodes x of the span of the Hermite functions
    !> psi_0 .. psi_(n-1): Phi S Phi^T Lambda, skew in the Lambda-weighted norm
    !> (Lambda = w exp(x^2), Phi^T Lambda Phi = 1 by Gauss quadrature).
    function hermite_function_derivative(x) result(d)
        real(dp), intent(in) :: x(:)
        real(dp) :: d(size(x), size(x)), phi(size(x), size(x)), sk(size(x), size(x))
        real(dp) :: lam(size(x)), wx(size(x)), xx(size(x))
        integer :: k, n
        n = size(x)
        call gauss_hermite(n, xx, wx)
        lam = wx*exp(x**2)
        phi = hermite_functions(x)
        sk = 0
        do k = 1, n - 1
            ! psi_k' = sqrt(k/2) psi_(k-1) - sqrt((k+1)/2) psi_(k+1), 0-based k
            sk(k, k + 1) = sqrt(k/2.0_dp)
            sk(k + 1, k) = -sqrt(k/2.0_dp)
        end do
        d = matmul(phi, matmul(sk, transpose(phi)))
        do k = 1, n
            d(:, k) = d(:, k)*lam(k)
        end do
    end function hermite_function_derivative
end module milca_gk_flux_tube
