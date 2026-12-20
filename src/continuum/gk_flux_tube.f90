!> Linear electrostatic gyrokinetics of one flux tube with kinetic ions and
!! Boltzmann electrons, the GK1 rung of docs/gyrokinetics.md, as an initial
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
!! at the inflow ends, or periodic (the slab limit of GK0). The complex
!! frequency is i d log(phi(z0))/dt over the last fifth of an RK4 run, with
!! the phase unwrapped every 50 steps.
module milca_gk_flux_tube
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite, gauss_gen_laguerre
    use milca_gk_dougherty, only: dougherty_v_matrix, dougherty_y_derivative, dougherty_apply
    implicit none
    private
    public :: gk_tube_t, gk_tube_frequency, hermite_functions, hermite_function_derivative
    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> Coefficients on the uniform z grid z(1:nz) (periodic: z(nz) + dz is z(1)).
    type :: gk_tube_t
        real(dp), allocatable :: z(:), bmag(:), dbdz(:), kperp2(:), cv(:), gb(:)
        real(dp) :: gradpar = 1, omega_n = 0, omega_t = 0, tau_ie = 1
        !> Dougherty collision frequency (milca_gk_dougherty), GX's vnewk
        real(dp) :: nu = 0
        logical :: periodic = .false.
    end type
contains
    !> omega from nv Hermite and nmu mu nodes, RK4 steps dt up to t_end;
    !> status 2 if dt exceeds the RK4 stability bound of the operator.
    subroutine gk_tube_frequency(p, nv, nmu, dt, t_end, omega, status, phi_out)
        type(gk_tube_t), intent(in) :: p
        integer, intent(in) :: nv, nmu
        real(dp), intent(in) :: dt, t_end
        complex(dp), intent(out) :: omega
        integer, intent(out) :: status
        complex(dp), intent(out), optional :: phi_out(:)
        real(dp) :: x(nv), wx(nv), y(nmu), wy(nmu), v(nv), dv(nv, nv), bmin, lv(nv, nv), dy(nmu, nmu)
        real(dp), allocatable :: j1(:, :, :)
        real(dp), allocatable :: mu(:), j0(:, :, :), w(:, :, :), sf(:, :, :), od(:, :, :), ot(:, :, :), den(:)
        complex(dp), allocatable :: g(:, :, :), k1(:, :, :), k2(:, :, :), k3(:, :, :), k4(:, :, :)
        complex(dp), allocatable :: zphase(:)
        complex(dp) :: pa, pb, acc
        real(dp) :: dz, ta
        integer :: nz, i, j, k, s, nstep, sa, i0
        status = 1
        nz = size(p%z)
        if (nz < 8 .or. nv < 2 .or. nmu < 1) return
        dz = p%z(2) - p%z(1)
        call gauss_hermite(nv, x, wx)
        v = sqrt(2.0_dp)*x
        wx = wx/sqrt(pi)
        call gauss_gen_laguerre(nmu, 0.0_dp, y, wy)
        bmin = minval(p%bmag)
        mu = y/bmin
        dv = hermite_function_derivative(x)/sqrt(2.0_dp)
        lv = dougherty_v_matrix(x, wx*sqrt(pi), hermite_functions(x))
        dy = dougherty_y_derivative(y, wy)
        allocate (j0(nv, nmu, nz), w(nv, nmu, nz), od(nv, nmu, nz), ot(nv, nmu, nz), den(nz), &
            sf(nv, nmu, nz), j1(nv, nmu, nz))
        do k = 1, nz
            do j = 1, nmu
                do i = 1, nv
                    j0(i, j, k) = bessel_j0(sqrt(2*mu(j)*p%bmag(k)*p%kperp2(k)))
                    j1(i, j, k) = bessel_j1(sqrt(2*mu(j)*p%bmag(k)*p%kperp2(k)))
                    w(i, j, k) = wx(i)*wy(j)*(p%bmag(k)/bmin)*exp(y(j)*(1 - p%bmag(k)/bmin))
                    sf(i, j, k) = exp(-v(i)**2/4 - mu(j)*p%bmag(k)/2)
                    od(i, j, k) = p%cv(k)*v(i)**2 + p%gb(k)*mu(j)*p%bmag(k)
                    ot(i, j, k) = p%omega_n + p%omega_t*(v(i)**2/2 + mu(j)*p%bmag(k) - 1.5_dp)
                end do
            end do
            den(k) = 1 + p%tau_ie - sum(w(:, :, k)*j0(:, :, k)**2)
            w(:, :, k) = w(:, :, k)/sf(:, :, k)
        end do
        ! RK4 is stable on the imaginary axis up to |lambda dt| = 2.8: bound the
        ! largest rate of streaming (upwind stencil, |eig| <= 2/dz), mirror
        ! force (norm of dv) and drift, and refuse a step beyond it.
        if (dt*(maxval(abs(v))*abs(p%gradpar)*2/dz &
            + maxval(mu)*abs(p%gradpar)*maxval(abs(p%dbdz))*norm2(dv) &
            + maxval(abs(od)) &
            + p%nu*(nv + 4*nmu*maxval(p%bmag)/bmin + maxval(p%kperp2))) > 2.5_dp) then
            status = 2
            return
        end if
        allocate (g(nv, nmu, nz))
        allocate (k1, k2, k3, k4, mold=g)
        ! Initial value: a smooth density pulse (periodic: the first harmonic).
        allocate (zphase(nz))
        if (p%periodic) then
            zphase = exp(cmplx(0, 2*pi*(p%z - p%z(1))/(nz*dz), dp))
        else
            zphase = exp(-(p%z/(0.2_dp*(p%z(nz) - p%z(1))))**2)
        end if
        do k = 1, nz
            g(:, :, k) = zphase(k)*sf(:, :, k)
        end do
        i0 = minloc(abs(p%z - (p%z(1) + p%z(nz))/2), 1)
        nstep = nint(t_end/dt); sa = nstep - nstep/5
        ! The log of phi is accumulated every 50 steps, so its phase unwraps.
        pa = 0; ta = 0; acc = 0
        do s = 1, nstep
            call rhs(g, k1)
            call rhs(g + dt/2*k1, k2)
            call rhs(g + dt/2*k2, k3)
            call rhs(g + dt*k3, k4)
            g = g + dt/6*(k1 + 2*k2 + 2*k3 + k4)
            if (mod(s, 50) == 0 .or. s == sa .or. s == nstep) then
                pb = field_at(g, i0)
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
                phi_out(k) = field_at(g, k)
            end do
        end if
        status = 0
    contains
        complex(dp) function field_at(gg, kk) result(f)
            complex(dp), intent(in) :: gg(:, :, :)
            integer, intent(in) :: kk
            f = sum(w(:, :, kk)*j0(:, :, kk)*gg(:, :, kk))/den(kk)
        end function field_at

        subroutine rhs(gg, dg)
            complex(dp), intent(in) :: gg(:, :, :)
            complex(dp), intent(out) :: dg(:, :, :)
            complex(dp), allocatable :: h(:, :, :)
            complex(dp) :: phi(nz), dhz, cq(nv, nmu)
            integer :: a, b, c
            allocate (h(nv, nmu, nz))
            !$omp parallel do schedule(static)
            do c = 1, nz
                phi(c) = field_at(gg, c)
                h(:, :, c) = gg(:, :, c) + j0(:, :, c)*sf(:, :, c)*phi(c)
            end do
            !$omp end parallel do
            !$omp parallel do schedule(static) private(a, b, dhz, cq)
            do c = 1, nz
                do b = 1, nmu
                    do a = 1, nv
                        dhz = dzh(h(a, b, :), c, v(a))
                        dg(a, b, c) = -v(a)*p%gradpar*dhz &
                            + mu(b)*p%gradpar*p%dbdz(c)*dot_product(dv(a, :), h(:, b, c)) &
                            - (0, 1)*od(a, b, c)*h(a, b, c) - (0, 1)*ot(a, b, c)*j0(a, b, c)*sf(a, b, c)*phi(c)
                    end do
                end do
                if (p%nu > 0) then
                    call dougherty_apply(p%nu, v, y, p%bmag(c)/bmin, p%kperp2(c), j0(:, :, c), &
                        j1(:, :, c), w(:, :, c), sf(:, :, c), lv, dy, h(:, :, c), cq)
                    dg(:, :, c) = dg(:, :, c) + cq
                end if
            end do
            !$omp end parallel do
            if (.not. p%periodic) then
                ! h = 0 enters at the inflow ends: G = -J0 phi there.
                do a = 1, nv
                    c = merge(1, nz, v(a) > 0)
                    dg(a, :, c) = 0
                end do
            end if
        end subroutine rhs

        !> dH/dz at c along the line hz, third-order upwind for speed sv.
        complex(dp) function dzh(hz, c, sv) result(d)
            complex(dp), intent(in) :: hz(:)
            integer, intent(in) :: c
            real(dp), intent(in) :: sv
            complex(dp) :: f(-2:2)
            integer :: o
            do o = -2, 2
                if (p%periodic) then
                    f(o) = hz(modulo(c + o - 1, nz) + 1)
                else if (c + o < 1 .or. c + o > nz) then
                    f(o) = 0
                else
                    f(o) = hz(c + o)
                end if
            end do
            if (sv > 0) then
                d = (f(-2) - 6*f(-1) + 3*f(0) + 2*f(1))/(6*dz)
            else
                d = (-2*f(-1) - 3*f(0) + 6*f(1) - f(2))/(6*dz)
            end if
        end function dzh
    end subroutine gk_tube_frequency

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
