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
!! force cancel. G lives on Gauss-Hermite nodes in v, fixed nodes in mu and a
!! uniform z grid; dH/dv is the collocation derivative of the polynomial
!! through the v nodes, dH/dz a third-order upwind difference with h = 0 at
!! the inflow end, or a spectral derivative when the tube is periodic (the
!! slab limit of GK0). The complex frequency is i d log(phi(z0))/dt over the
!! last fifth of an RK4 run.
module milca_gk_flux_tube
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_hermite, gauss_gen_laguerre
    implicit none
    private
    public :: gk_tube_t, gk_tube_frequency
    real(dp), parameter :: pi = 4*atan(1.0_dp)

    !> Coefficients on the uniform z grid z(1:nz) (periodic: z(nz) + dz is z(1)).
    type :: gk_tube_t
        real(dp), allocatable :: z(:), bmag(:), dbdz(:), kperp2(:), cv(:), gb(:)
        real(dp) :: gradpar = 1, omega_n = 0, omega_t = 0, tau_ie = 1
        logical :: periodic = .false.
    end type
contains
    !> omega from nv Hermite and nmu mu nodes, RK4 steps dt up to t_end.
    subroutine gk_tube_frequency(p, nv, nmu, dt, t_end, omega, status, phi_out)
        type(gk_tube_t), intent(in) :: p
        integer, intent(in) :: nv, nmu
        real(dp), intent(in) :: dt, t_end
        complex(dp), intent(out) :: omega
        integer, intent(out) :: status
        complex(dp), intent(out), optional :: phi_out(:)
        real(dp) :: x(nv), wx(nv), y(nmu), wy(nmu), v(nv), dv(nv, nv), bmin
        real(dp), allocatable :: mu(:), j0(:, :, :), w(:, :, :), od(:, :, :), ot(:, :, :), den(:)
        complex(dp), allocatable :: g(:, :, :), k1(:, :, :), k2(:, :, :), k3(:, :, :), k4(:, :, :)
        complex(dp), allocatable :: zphase(:)
        complex(dp) :: pa, pb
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
        dv = lagrange_derivative(v)
        allocate (j0(nv, nmu, nz), w(nv, nmu, nz), od(nv, nmu, nz), ot(nv, nmu, nz), den(nz))
        do k = 1, nz
            do j = 1, nmu
                do i = 1, nv
                    j0(i, j, k) = bessel_j0(sqrt(2*mu(j)*p%bmag(k)*p%kperp2(k)))
                    w(i, j, k) = wx(i)*wy(j)*(p%bmag(k)/bmin)*exp(y(j)*(1 - p%bmag(k)/bmin))
                    od(i, j, k) = p%cv(k)*v(i)**2 + p%gb(k)*mu(j)*p%bmag(k)
                    ot(i, j, k) = p%omega_n + p%omega_t*(v(i)**2/2 + mu(j)*p%bmag(k) - 1.5_dp)
                end do
            end do
            den(k) = 1 + p%tau_ie - sum(w(:, :, k)*j0(:, :, k)**2)
        end do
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
            g(:, :, k) = zphase(k)
        end do
        i0 = minloc(abs(p%z - (p%z(1) + p%z(nz))/2), 1)
        nstep = nint(t_end/dt); sa = nstep - nstep/5
        pa = 0; ta = 0
        do s = 1, nstep
            call rhs(g, k1)
            call rhs(g + dt/2*k1, k2)
            call rhs(g + dt/2*k2, k3)
            call rhs(g + dt*k3, k4)
            g = g + dt/6*(k1 + 2*k2 + 2*k3 + k4)
            if (mod(s, 50) == 0) then
                pb = field_at(g, i0)
                if (pb == 0) return
                g = g/abs(pb)
                if (s > sa .and. pa /= 0) pa = pa/abs(pb)
            end if
            if (s == sa) then
                pa = field_at(g, i0); ta = s*dt
            end if
        end do
        pb = field_at(g, i0)
        omega = (0, 1)*log(pb/pa)/(nstep*dt - ta)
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
            complex(dp) :: h(nv, nmu, nz), phi(nz), dhz
            integer :: a, b, c
            do c = 1, nz
                phi(c) = field_at(gg, c)
                h(:, :, c) = gg(:, :, c) + j0(:, :, c)*phi(c)
            end do
            do c = 1, nz
                do b = 1, nmu
                    do a = 1, nv
                        dhz = dzh(h(a, b, :), c, v(a))
                        dg(a, b, c) = -v(a)*p%gradpar*dhz &
                            + mu(b)*p%gradpar*p%dbdz(c)*dot_product(dv(a, :), h(:, b, c)) &
                            - (0, 1)*od(a, b, c)*h(a, b, c) - (0, 1)*ot(a, b, c)*j0(a, b, c)*phi(c)
                    end do
                end do
            end do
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

    !> Derivative matrix of the interpolating polynomial through the nodes x.
    function lagrange_derivative(x) result(d)
        real(dp), intent(in) :: x(:)
        real(dp) :: d(size(x), size(x)), c(size(x))
        integer :: i, j, n
        n = size(x)
        do i = 1, n
            c(i) = product(x(i) - x, mask=[(j /= i, j=1, n)])
        end do
        do i = 1, n
            do j = 1, n
                if (i /= j) d(i, j) = c(i)/(c(j)*(x(i) - x(j)))
            end do
            d(i, i) = 0
            d(i, i) = -sum(d(i, :))
        end do
    end function lagrange_derivative
end module milca_gk_flux_tube
