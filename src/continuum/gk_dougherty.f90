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
!! dougherty_fv_apply is the same operator on h at the cell centres of a
!! uniform v_par grid and a uniform v_perp grid, in the conservative finite
!! volumes of GENE-X's Lenard-Bernstein/Dougherty operator (GENE-X 7e00e13,
!! MPL-2.0, src/operators/collisions/op_coll_lbd_cpu_s.f90):
!!   C(h) = nu [D h - b h + J0 (u A_u + T A_T) + u_perp v_perp J1 F_M],
!!   D h = (P_(i+1/2) - P_(i-1/2))/dv + (R_(j+1/2) - R_(j-1/2))/(v_perp,j dw),
!!   P = v_par (h_i + h_(i+1))/2 + (h_(i+1) - h_i)/dv,
!!   R = v_perp (v_perp (h_j + h_(j+1))/2 + (h_(j+1) - h_j)/dw),
!! with zero flux through the outer faces. A_u and A_T are the divergences of
!! the u and T derivatives of the flux at F_M, -F_M and dF_M/dv, so that the
!! discrete operator conserves density, and the coefficients
!!   u = -<v D(J0 h)>/<v A_u>,  T = -<e D(J0 h)>/<e A_T>,  e = v^2 + v_perp^2,
!! (<.> the midpoint sums over cells) are the moments u_par and T above to
!! second order and conserve momentum and energy to rounding without FLR,
!! as GENE-X's corrected moments do.
module milca_gk_dougherty
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_tube_leaves, only: gk_tube_speed
    use gk_tube_moment_batch_mod, only: gk_tube_moment_batch
    use gk_tube_collide_batch_mod, only: gk_tube_collide_batch
    implicit none
    private
    public :: dougherty_v_matrix, dougherty_y_derivative, dougherty_y_matrix, dougherty_apply, &
        dougherty_moment_apply, dougherty_fv_apply, dougherty_split, add_left_product, add_right_product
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

    !> Nodal form of 2 (y Q'' + Q' + Q/2 - y Q/4) at the nodes y = r y_ref, dy = d/dy_ref.
    pure function dougherty_y_matrix(yref, r, dy) result(c)
        real(dp), intent(in) :: yref(:), r, dy(:, :)
        real(dp) :: c(size(yref), size(yref))
        integer :: k
        c = matmul(dy, dy)
        do k = 1, size(yref)
            c(k, :) = 2*(yref(k)*c(k, :) + dy(k, :))/r
        end do
        do k = 1, size(yref)
            c(k, k) = c(k, k) + 1 - r*yref(k)/2
        end do
    end function dougherty_y_matrix

    !> c = C(h) in the Q form at one point: hq(nv, nmu) = Q, w(nv, nmu) such
    !> that int X h d^3v = sum w X hq, sf = exp(-v^2/4 - mu B/2), j0, j1 at
    !> the nodes, b = k_perp^2 rho^2, r = B/B_min, yref = mu B_min.
    subroutine dougherty_apply(nu, v, yref, r, b, j0, j1, w, sf, lv, dy, hq, c)
        real(dp), intent(in) :: nu, v(:), yref(:), r, b
        real(dp), intent(in) :: j0(:, :), j1(:, :), w(:, :), sf(:, :), lv(:, :), dy(:, :)
        complex(dp), intent(in) :: hq(:, :)
        complex(dp), intent(out) :: c(:, :)
        real(dp) :: h(size(v), size(yref), 2), d(size(v), size(yref), 2)
        h(:, :, 1) = hq%re; h(:, :, 2) = hq%im
        d = 0
        call dougherty_split(size(v), size(yref), nu, v, yref*r, 1.0_dp, b, j0(1, :), j1(1, :), w, sf, lv, &
            dougherty_y_matrix(yref, r, dy), h, d)
        c = cmplx(d(:, :, 1), d(:, :, 2), dp)
    end subroutine dougherty_apply

    !> d = d + C(h) for h(v, mu, re:im), y_matrix that of dougherty_y_matrix, J0 and J1 at the nodes mu of B = bm.
    subroutine dougherty_split(nv, nmu, nu, v, mu, bm, b, j0, j1, w, sf, lv, y_matrix, h, d)
        integer, intent(in) :: nv, nmu
        real(dp), intent(in) :: nu, v(nv), mu(nmu), bm, b, j0(nmu), j1(nmu), w(nv, nmu), sf(nv, nmu), lv(nv, nv), y_matrix(nmu, nmu)
        real(dp), intent(in) :: h(nv, nmu, 2)
        real(dp), intent(inout) :: d(nv, nmu, 2)
        real(dp) :: dh(nv, nmu, 2), dm(nv, nmu, 2), part(nv, 6), c(nv, 2), u(6), vperp(nmu)
        integer :: k
        dh = 0; dm = 0; u = 0
        call add_left_product(nv, 2*nmu, 1.0_dp, lv, h, dh)
        call add_right_product(nv, nmu, y_matrix, h(1, 1, 1), dm(1, 1, 1))
        call add_right_product(nv, nmu, y_matrix, h(1, 1, 2), dm(1, 1, 2))
        do k = 1, nmu
            call gk_tube_speed(mu(k), bm, vperp(k))
            call gk_tube_moment_batch(nv, h(1, k, 1), h(1, k, 2), v, w(1, k), part(1, 1), part(1, 2), part(1, 3), part(1, 4), &
                part(1, 5), part(1, 6), mu(k), bm, vperp(k), j0(k), j1(k))
            u = u + sum(part, 1)
        end do
        do k = 1, nmu
            call gk_tube_collide_batch(nv, h(1, k, 1), h(1, k, 2), dh(1, k, 1), dh(1, k, 2), dm(1, k, 1), dm(1, k, 2), v, sf(1, k), &
                c, c(1, 2), u(1), u(2), u(3), u(4), u(5), u(6), mu(k), bm, vperp(k), j0(k), j1(k), b, nu)
            d(:, k, :) = d(:, k, :) + c
        end do
    end subroutine dougherty_split

    !> y = y + c a x for x(n, m), four columns of a at a time: the library call costs more than these small products.
    pure subroutine add_left_product(n, m, c, a, x, y)
        integer, intent(in) :: n, m
        real(dp), intent(in) :: c, a(n, n), x(n, m)
        real(dp), intent(inout) :: y(n, m)
        integer :: i, j, l
        do j = 1, m
            do l = 1, n - 3, 4
                do i = 1, n
                    y(i, j) = y(i, j) + c*(a(i, l)*x(l, j) + a(i, l + 1)*x(l + 1, j) + a(i, l + 2)*x(l + 2, j) &
                        + a(i, l + 3)*x(l + 3, j))
                end do
            end do
            do l = n - mod(n, 4) + 1, n
                do i = 1, n
                    y(i, j) = y(i, j) + c*a(i, l)*x(l, j)
                end do
            end do
        end do
    end subroutine add_left_product

    !> y = y + x a^T for x(n, m).
    pure subroutine add_right_product(n, m, a, x, y)
        integer, intent(in) :: n, m
        real(dp), intent(in) :: a(m, m), x(n, m)
        real(dp), intent(inout) :: y(n, m)
        integer :: i, j, l
        do j = 1, m
            do l = 1, m
                do i = 1, n
                    y(i, j) = y(i, j) + a(j, l)*x(i, l)
                end do
            end do
        end do
    end subroutine add_right_product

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

    !> c = C(h) on the cells (v(i), vp(j)) of widths dv and dw at one point:
    !> fm = F_M, w the cell volumes (int X h d^3v = sum w X h), j0 and j1 at the
    !> centres, b = k_perp^2 rho^2.
    pure subroutine dougherty_fv_apply(nu, b, v, vp, dv, dw, fm, w, j0, j1, h, c)
        real(dp), intent(in) :: nu, b, v(:), vp(:), dv, dw, fm(:, :), w(:, :), j0(:, :), j1(:, :)
        complex(dp), intent(in) :: h(:, :)
        complex(dp), intent(out) :: c(:, :)
        complex(dp) :: dh(size(v), size(vp)), u, t, uperp
        real(dp) :: au(size(v), size(vp)), at(size(v), size(vp)), e(size(v), size(vp))
        integer :: j
        do j = 1, size(vp)
            e(:, j) = v**2 + vp(j)**2
        end do
        call drag_diffusion(cmplx(j0, 0, dp)*h, dh)
        u = -sum(w*spread(v, 2, size(vp))*dh)
        t = -sum(w*e*dh)
        call derivatives(au, at)
        u = u/sum(w*spread(v, 2, size(vp))*au)
        t = t/sum(w*e*at)
        uperp = sum(w*j1*spread(vp, 1, size(v))*h)
        call drag_diffusion(h, dh)
        c = nu*(dh - b*h + j0*(u*au + t*at) + uperp*spread(vp, 1, size(v))*j1*fm)
    contains
        !> d = D g with zero flux through the outer faces.
        pure subroutine drag_diffusion(g, d)
            complex(dp), intent(in) :: g(:, :)
            complex(dp), intent(out) :: d(:, :)
            complex(dp) :: f(size(v) + 1), r(size(vp) + 1)
            real(dp) :: vf, wf
            integer :: i, k, nv, nw
            nv = size(v); nw = size(vp)
            f(1) = 0; f(nv + 1) = 0
            do k = 1, nw
                do i = 1, nv - 1
                    vf = (v(i) + v(i + 1))/2
                    f(i + 1) = vf*(g(i, k) + g(i + 1, k))/2 + (g(i + 1, k) - g(i, k))/dv
                end do
                d(:, k) = (f(2:) - f(:nv))/dv
            end do
            r(1) = 0; r(nw + 1) = 0
            do i = 1, nv
                do k = 1, nw - 1
                    wf = (vp(k) + vp(k + 1))/2
                    r(k + 1) = wf*(wf*(g(i, k) + g(i, k + 1))/2 + (g(i, k + 1) - g(i, k))/dw)
                end do
                d(i, :) = d(i, :) + (r(2:) - r(:nw))/(vp*dw)
            end do
        end subroutine drag_diffusion

        !> au and at: the divergences of -F_M on the v_par faces and of
        !> dF_M/dv on all faces, zero through the outer ones.
        pure subroutine derivatives(du, dt)
            real(dp), intent(out) :: du(:, :), dt(:, :)
            real(dp) :: f(size(v) + 1), r(size(vp) + 1), wf
            integer :: i, k, nv, nw
            nv = size(v); nw = size(vp)
            f(1) = 0; f(nv + 1) = 0
            do k = 1, nw
                f(2:nv) = -(fm(:nv - 1, k) + fm(2:, k))/2
                du(:, k) = (f(2:) - f(:nv))/dv
                f(2:nv) = (fm(2:, k) - fm(:nv - 1, k))/dv
                dt(:, k) = (f(2:) - f(:nv))/dv
            end do
            r(1) = 0; r(nw + 1) = 0
            do i = 1, nv
                do k = 1, nw - 1
                    wf = (vp(k) + vp(k + 1))/2
                    r(k + 1) = wf*(fm(i, k + 1) - fm(i, k))/dw
                end do
                dt(i, :) = dt(i, :) + (r(2:) - r(:nw))/(vp*dw)
            end do
        end subroutine derivatives
    end subroutine dougherty_fv_apply
end module milca_gk_dougherty
