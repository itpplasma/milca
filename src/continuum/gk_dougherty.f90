!> Dougherty collision operator of GX (Mandell et al., eq. 2.5) on the
!! velocity nodes of milca_gk_flux_tube, at one point of the field line:
!!   C(h) = nu [ d_v(d_v h + v h) + 2 d_mu((mu/B) d_mu h + mu h) - b h
!!          + (T ((v^2 - 1) + 2 (mu B - 1)) J0 + u_par v J0 + u_perp v_perp J1) F_M ],
!!   u_par = int J0 v h,  u_perp = int J1 v_perp h,
!!   T = (1/3) int ((v^2 - 1) + 2 (mu B - 1)) J0 h,  v_perp = sqrt(2 mu B).
!! It acts on Q = h exp(v^2/4 + mu B/2). With y = mu B the differential part
!! becomes d_v^2 - v^2/4 + 1/2 in v (eigenvalue -m on the Hermite function
!! psi_m, applied modally) and
!!   2 (y Q'' + Q' + Q/2 - y Q/4)
!! in y (eigenvalue -2 l on the Laguerre function L_l(y) exp(-y/2)), with the
!! y derivatives taken in the span of the Laguerre functions of the fixed
!! nodes y_ref = mu B_min, d/dy = (B_min/B) d/dy_ref.
!! dougherty_moment_apply is the same operator on Q = sum_l q_l L_l(y) exp(-y/2)
!! in the local y = mu B, where the y part is diag(-2 l) and FLR enters through
!! the Laguerre coefficients of J0 and v_perp J1 (milca_gk_tube_moments).
module milca_gk_dougherty
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dougherty_v_matrix, dougherty_y_derivative, dougherty_apply, &
        dougherty_moment_apply
contains
    !> Nodal form of diag(-m) on the Hermite functions at the Gauss-Hermite
    !> nodes x (v = sqrt(2) x): Phi diag(-m) Phi^T Lambda, Lambda = w exp(x^2).
    function dougherty_v_matrix(x, wx, phi) result(l)
        real(dp), intent(in) :: x(:), wx(:), phi(:, :)
        real(dp) :: l(size(x), size(x))
        integer :: m, k
        l = 0
        do m = 1, size(x)
            do k = 1, size(x)
                l(:, k) = l(:, k) - (m - 1)*phi(:, m)*phi(k, m)*wx(k)*exp(x(k)**2)
            end do
        end do
    end function dougherty_v_matrix

    !> d/dy at the Gauss-Laguerre nodes y (weights wy) in the span of the
    !> orthonormal Laguerre functions L_k(y) exp(-y/2):
    !> (L_k exp(-y/2))' = -(sum_(i<k) L_i + L_k/2) exp(-y/2).
    function dougherty_y_derivative(y, wy) result(d)
        real(dp), intent(in) :: y(:), wy(:)
        real(dp) :: d(size(y), size(y)), phi(size(y), size(y)), dm(size(y), size(y))
        integer :: n, k, i
        n = size(y)
        phi(:, 1) = exp(-y/2)
        if (n > 1) phi(:, 2) = (1 - y)*exp(-y/2)
        do k = 2, n - 1
            ! (k + 1) L_(k+1) = (2 k + 1 - y) L_k - k L_(k-1), 0-based k
            phi(:, k + 1) = ((2*k - 1 - y)*phi(:, k) - (k - 1)*phi(:, k - 1))/k
        end do
        dm = 0
        do k = 1, n
            do i = 1, k - 1
                dm(i, k) = -1
            end do
            dm(k, k) = -0.5_dp
        end do
        d = matmul(phi, matmul(dm, transpose(phi)))
        do k = 1, n
            d(:, k) = d(:, k)*wy(k)*exp(y(k))
        end do
    end function dougherty_y_derivative

    !> c = C(h) in the Q form at one point: hq(nv, nmu) = Q, w(nv, nmu) such
    !> that int X h d^3v = sum w X hq, sf = exp(-v^2/4 - mu B/2), j0, j1 at
    !> the nodes, b = k_perp^2 rho^2, r = B/B_min, yref = mu B_min.
    subroutine dougherty_apply(nu, v, yref, r, b, j0, j1, w, sf, lv, dy, hq, c)
        real(dp), intent(in) :: nu, v(:), yref(:), r, b
        real(dp), intent(in) :: j0(:, :), j1(:, :), w(:, :), sf(:, :), lv(:, :), dy(:, :)
        complex(dp), intent(in) :: hq(:, :)
        complex(dp), intent(out) :: c(:, :)
        complex(dp) :: d1(size(yref)), d2(size(yref)), upar, uperp, tbar
        real(dp) :: e(size(v), size(yref)), vperp(size(v), size(yref))
        integer :: a, k
        do k = 1, size(yref)
            e(:, k) = (v**2 - 1) + 2*(yref(k)*r - 1)
            vperp(:, k) = sqrt(2*yref(k)*r)
        end do
        upar = sum(w*j0*spread(v, 2, size(yref))*hq)
        uperp = sum(w*j1*vperp*hq)
        tbar = sum(w*e*j0*hq)/3
        do k = 1, size(yref)
            c(:, k) = matmul(lv, hq(:, k))
        end do
        do a = 1, size(v)
            d1 = matmul(dy, hq(a, :))
            d2 = matmul(dy, d1)
            c(a, :) = c(a, :) + 2*(yref/r*d2 + d1/r + hq(a, :)/2 - r*yref*hq(a, :)/4)
        end do
        c = nu*(c - b*hq + (tbar*e*j0 + upar*spread(v, 2, size(yref))*j0 + uperp*vperp*j1)*sf)
    end subroutine dougherty_apply

    !> c = C(h) on Laguerre moments at one point: hq(a, l) the coefficient of
    !> L_l(y) exp(-y/2), y = mu B, at the Gauss-Hermite node v(a), wq(a) with
    !> int X(v) h d^3v = sum_a wq(a) X(v(a)) hq(a, 0), ef = exp(-v^2/4), jl(0:nl)
    !> and kl(0:nl-1) the coefficients of J0 and of v_perp J1, b = k_perp^2 rho^2.
    !> The energy weight (v^2 - 1) + 2 (y - 1) has the y coefficients
    !> (y - 1) J0 -> -l J_(l-1) + 2 l J_l - (l + 1) J_(l+1).
    pure subroutine dougherty_moment_apply(nu, b, v, wq, ef, lv, jl, kl, hq, c)
        real(dp), intent(in) :: nu, b, v(:), wq(:), ef(:), lv(:, :), jl(0:), kl(0:)
        complex(dp), intent(in) :: hq(:, 0:)
        complex(dp), intent(out) :: c(:, 0:)
        real(dp) :: ey(0:size(hq, 2) - 1)
        complex(dp) :: upar, uperp, tbar
        integer :: l, nl
        nl = size(hq, 2)
        ey(0) = -2*jl(1)
        do l = 1, nl - 1
            ey(l) = 2*(2*l*jl(l) - (l + 1)*jl(l + 1) - l*jl(l - 1))
        end do
        upar = 0; uperp = 0; tbar = 0
        do l = 0, nl - 1
            upar = upar + jl(l)*sum(wq*v*hq(:, l))
            uperp = uperp + kl(l)*sum(wq*hq(:, l))
            tbar = tbar + sum(wq*((v**2 - 1)*jl(l) + ey(l))*hq(:, l))
        end do
        tbar = tbar/3
        do l = 0, nl - 1
            c(:, l) = matmul(lv, hq(:, l)) - (2*l + b)*hq(:, l) &
                + ef*(tbar*((v**2 - 1)*jl(l) + ey(l)) + upar*v*jl(l) + uperp*kl(l))
        end do
        c = nu*c
    end subroutine dougherty_moment_apply
end module milca_gk_dougherty
