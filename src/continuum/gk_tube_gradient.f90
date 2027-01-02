!> Derivatives of the nonlinear flux tube of milca_gk_tube_nonlinear: products with the
!! Jacobian (JVP) and with its adjoint (VJP) of the right-hand side and of the RK4 step.
!! The adjoint is that of the free-energy product
!!   (a, b) = sum_(k, z, v) c_k wz (w/sf) Re(conj(a) b),   c_k = 1 for k_y = 0, else 2.        (1)
!! With h = H q and quasineutrality phi = F n(q), the free energy is (q, H q)/2, and H and F are
!! symmetric in (1). Streaming on the periodic chain, mirror force and drift are skew, filters and
!! collisions symmetric. For dq/dt = A h - E q - i wt S phi + {q, J0 phi}, S = J0 sf, and a state l
!!   adj l = y - E l - {l, J0 phi} + S F n(y + i wt l + {l, q}/sf),   y = A^T l.                 (2)
!! For several species phi stands for phi - v_par apar, and the two terms behind y carry T/Z.
!! Upwind streaming is not skew and the collision splitting has no adjoint here: both are refused.
module milca_gk_tube_gradient
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_tube_nonlinear, only: gk_nl_t, gk_nl_rhs, gk_nl_fields, gk_nl_chain_apply, gk_nl_to_grid, gk_nl_from_grid, &
        gk_nl_potential_to_grid, gk_nl_bracket_at
    use milca_gk_tube_leaves, only: gk_tube_total, gk_tube_adjoint, gk_tube_drive, gk_tube_bracket, gk_tube_product
    use milca_gk_dougherty, only: dougherty_apply
    implicit none
    private
    public :: gk_nl_product, gk_nl_rhs_jvp, gk_nl_rhs_vjp, gk_nl_step_jvp, gk_nl_step_vjp, gk_nl_differentiable
    !> The parts of both products for several species that share their fields (milca_gk_tube_species)
    public :: gk_nl_add_bracket, gk_nl_parameter_terms, gk_nl_adjoint_terms, gk_nl_adjoint_total, gk_nl_real_lines
    public :: GK_FPRIM, GK_TPRIM, GK_D_PERP, GK_NU_V, GK_PARAMETERS
    !> Order of the parameters p of the derivatives.
    integer, parameter :: GK_FPRIM = 1, GK_TPRIM = 2, GK_D_PERP = 3, GK_NU_V = 4, GK_PARAMETERS = 4
contains
    pure logical function gk_nl_differentiable(s) result(yes)
        type(gk_nl_t), intent(in) :: s
        yes = s%par_fourier .and. s%rkc%stages < 2
    end function gk_nl_differentiable

    !> Product (1).
    real(dp) function gk_nl_product(s, a, b) result(p)
        type(gk_nl_t), intent(in) :: s
        complex(dp), intent(in) :: a(:, :, :, :, :), b(:, :, :, :, :)
        real(dp) :: part(s%nv, s%nmu)
        integer :: i, j, k
        p = 0
        !$omp parallel do collapse(2) schedule(static) private(k, part) reduction(+:p)
        do j = 1, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    call gk_tube_product(a(:, :, k, i, j)%re, a(:, :, k, i, j)%im, b(:, :, k, i, j)%re, b(:, :, k, i, j)%im, &
                        s%w(:, :, k), s%sf(:, :, k), part)
                    p = p + merge(1, 2, j == 1)*s%wz(k)*sum(part)
                end do
            end do
        end do
        !$omp end parallel do
    end function gk_nl_product

    !> dr = (d rhs/dq) dq + (d rhs/dp) dpar at the state q.
    subroutine gk_nl_rhs_jvp(s, q, dq, dpar, dr)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :), dq(:, :, :, :, :)
        real(dp), intent(in) :: dpar(GK_PARAMETERS)
        complex(dp), intent(out) :: dr(:, :, :, :, :)
        complex(dp), allocatable :: phi(:, :, :), dphi(:, :, :), dp1(:, :, :, :, :)
        logical :: nonlinear
        if (.not. gk_nl_differentiable(s)) error stop 'gk_nl_rhs_jvp: needs par_fourier and no rkc_stages'
        nonlinear = s%nonlinear
        s%nonlinear = .false.
        call gk_nl_rhs(s, dq, dr)
        s%nonlinear = nonlinear
        if (nonlinear) then
            dphi = s%phi
            call gk_nl_fields(s, q)
            phi = s%phi
            call gk_nl_add_bracket(s, 1.0_dp, dq, phi, s%apar, dr)
            call gk_nl_add_bracket(s, 1.0_dp, q, dphi, s%apar, dr)
        end if
        if (any(dpar /= 0) .and. s%linear) then
            allocate (dp1, mold=q)
            call gk_nl_parameter_terms(s, q, dpar, dp1)
            dr = dr + dp1
        end if
    end subroutine gk_nl_rhs_jvp

    !> al = (d rhs/dq)^T l in the product (1), and the derivative apar of (l, rhs) in the parameters.
    subroutine gk_nl_rhs_vjp(s, q, l, al, apar)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :), l(:, :, :, :, :)
        complex(dp), intent(out) :: al(:, :, :, :, :)
        real(dp), intent(out) :: apar(GK_PARAMETERS)
        complex(dp), allocatable :: c(:, :, :, :, :)
        if (.not. gk_nl_differentiable(s)) error stop 'gk_nl_rhs_vjp: needs par_fourier and no rkc_stages'
        allocate (c, mold=q)
        call gk_nl_fields(s, q)
        call gk_nl_adjoint_terms(s, q, l, al, c, apar)
        call gk_nl_fields(s, c)
        call gk_nl_adjoint_total(s, al)
    end subroutine gk_nl_rhs_vjp

    !> y - E l - {l, J0 phi} of (2) in al and the argument of F n in c, with s%phi that of q.
    subroutine gk_nl_adjoint_terms(s, q, l, al, c, apar)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :), l(:, :, :, :, :)
        complex(dp), intent(out) :: al(:, :, :, :, :), c(:, :, :, :, :)
        real(dp), intent(out) :: apar(GK_PARAMETERS)
        complex(dp), allocatable :: st(:, :, :, :, :)
        complex(dp) :: m(s%nv), col(s%nv, s%nmu)
        real(dp) :: unit_p(GK_PARAMETERS)
        integer :: i, j, k, b, n
        allocate (st, mold=q)
        al = 0; c = 0; apar = 0
        if (s%linear) then
            do n = 1, GK_PARAMETERS
                unit_p = 0; unit_p(n) = 1
                call gk_nl_parameter_terms(s, q, unit_p, st)
                apar(n) = gk_nl_product(s, l, st)
            end do
            call gk_nl_chain_apply(s, 4, l, st)
            !$omp parallel do collapse(2) schedule(dynamic) private(k, b, m, col)
            do j = 1, s%nky
                do i = 1, s%nkx
                    if (i == 1 .and. j == 1) cycle
                    do k = 1, s%nz
                        do b = 1, s%nmu
                            m = matmul(s%dv, l(:, b, k, i, j))
                            call gk_tube_adjoint(l(:, b, k, i, j)%re, l(:, b, k, i, j)%im, m%re, m%im, st(:, b, k, i, j)%re, &
                                st(:, b, k, i, j)%im, s%v, s%zt, s%mu(b), s%bmag(k), s%dbdz(k), s%gradpar, s%cvd(k, i, j), &
                                s%gbd(k, i, j), s%ky(j), s%fprim, s%tprim, s%hyp(i, j), s%damp_ends/s%dt_step*s%endw(k, i, j), &
                                al(:, b, k, i, j)%re, al(:, b, k, i, j)%im, c(:, b, k, i, j)%re, c(:, b, k, i, j)%im)
                        end do
                        if (s%nu_v > 0 .and. .not. s%nu_v_kpar) &
                            al(:, :, k, i, j) = al(:, :, k, i, j) + matmul(s%hv, l(:, :, k, i, j))
                        if (s%nu_mu > 0) al(:, :, k, i, j) = al(:, :, k, i, j) &
                            + matmul(l(:, :, k, i, j), transpose(s%hmu))
                        if (s%nu > 0) then
                            call dougherty_apply(s%nu, s%v, s%yref, s%bmag(k)/s%bmin, s%kperp2(k, i, j), &
                                spread(s%j0(:, k, i, j), 1, s%nv), spread(s%j1(:, k, i, j), 1, s%nv), &
                                s%w(:, :, k), s%sf(:, :, k), s%lv, s%dy, l(:, :, k, i, j), col)
                            al(:, :, k, i, j) = al(:, :, k, i, j) + col
                            c(:, :, k, i, j) = c(:, :, k, i, j) + col
                        end if
                    end do
                end do
            end do
            !$omp end parallel do
        end if
        if (s%nonlinear) then
            call gk_nl_add_bracket(s, -1.0_dp, l, s%phi, s%apar, al)
            call add_pair_bracket(s, l, q, c)
        end if
    end subroutine gk_nl_adjoint_terms

    !> al = al + S F n(c) of (2), with s%phi = F n(c).
    subroutine gk_nl_adjoint_total(s, al)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(inout) :: al(:, :, :, :, :)
        complex(dp) :: a(s%nv)
        integer :: i, j, k, b
        !$omp parallel do collapse(2) schedule(static) private(k, b, a)
        do j = 1, s%nky
            do i = 1, s%nkx
                do k = 1, s%nz
                    do b = 1, s%nmu
                        a = al(:, b, k, i, j)
                        call gk_tube_total(a%re, a%im, s%phi(k, i, j)%re, s%phi(k, i, j)%im, s%apar(k, i, j)%re, &
                            s%apar(k, i, j)%im, s%v, s%vt, s%zt, s%j0(b, k, i, j), s%sf(:, b, k), al(:, b, k, i, j)%re, &
                            al(:, b, k, i, j)%im)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        al(:, :, :, 1, 1) = 0
    end subroutine gk_nl_adjoint_total

    !> (d rhs/dp) dpar at the state q.
    subroutine gk_nl_parameter_terms(s, q, dpar, d)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :)
        real(dp), intent(in) :: dpar(GK_PARAMETERS)
        complex(dp), intent(out) :: d(:, :, :, :, :)
        integer :: i, j, k, b
        logical :: par_fourier
        d = 0
        if (dpar(GK_FPRIM) /= 0 .or. dpar(GK_TPRIM) /= 0) then
            call gk_nl_fields(s, q)
            !$omp parallel do collapse(2) schedule(static) private(k, b)
            do j = 1, s%nky
                do i = 1, s%nkx
                    do k = 1, s%nz
                        do b = 1, s%nmu
                            call gk_tube_drive(s%phi(k, i, j)%re, s%phi(k, i, j)%im, s%apar(k, i, j)%re, s%apar(k, i, j)%im, &
                                s%v, s%vt, s%mu(b), s%bmag(k), s%ky(j), &
                                dpar(GK_FPRIM), dpar(GK_TPRIM), s%j0(b, k, i, j), s%sf(:, b, k), d(:, b, k, i, j)%re, &
                                d(:, b, k, i, j)%im)
                        end do
                    end do
                end do
            end do
            !$omp end parallel do
        end if
        if (dpar(GK_NU_V) /= 0 .and. s%nu_v > 0) then
            if (s%nu_v_kpar) then
                par_fourier = s%par_fourier; s%par_fourier = .false.
                call gk_nl_chain_apply(s, 3, q, s%str)
                s%par_fourier = par_fourier
                d = d + dpar(GK_NU_V)/s%nu_v*s%str
            else
                do j = 1, s%nky
                    do i = 1, s%nkx
                        do k = 1, s%nz
                            d(:, :, k, i, j) = d(:, :, k, i, j) + dpar(GK_NU_V)/s%nu_v*matmul(s%hv, q(:, :, k, i, j))
                        end do
                    end do
                end do
            end if
        end if
        if (dpar(GK_D_PERP) /= 0 .and. s%d_perp > 0) then
            do j = 1, s%nky
                do i = 1, s%nkx
                    d(:, :, :, i, j) = d(:, :, :, i, j) - dpar(GK_D_PERP)*s%hyp(i, j)/s%d_perp*q(:, :, :, i, j)
                end do
            end do
        end if
        d(:, :, :, 1, 1) = 0
    end subroutine gk_nl_parameter_terms

    !> d = d + sign kxfac {a, J0 (phi - v_par apar)}.
    subroutine gk_nl_add_bracket(s, sign_b, a, phi, apar, d)
        type(gk_nl_t), intent(inout) :: s
        real(dp), intent(in) :: sign_b
        complex(dp), intent(in) :: a(:, :, :, :, :), phi(:, :, :), apar(:, :, :)
        complex(dp), intent(inout) :: d(:, :, :, :, :)
        complex(dp) :: r1(s%nkx, s%nky), r2(s%nkx, s%nky)
        integer :: t, b, k, i
        !$omp parallel do schedule(dynamic) private(b, k, i, r1, r2)
        do t = 1, s%nmu*s%nz
            b = 1 + mod(t - 1, s%nmu); k = 1 + (t - 1)/s%nmu
            call gk_nl_potential_to_grid(s, phi, apar, b, k, t)
            do i = 1, s%nv
                call gk_nl_to_grid(s, a(i, b, k, :, :), t)
                s%fb(:, :, t)%im = 0
                call gk_nl_bracket_at(s, i, t, sign_b*s%kxfac, .false.)
                call gk_nl_from_grid(s, t, r1, r2)
                d(i, b, k, :, :) = d(i, b, k, :, :) + r1
            end do
        end do
        !$omp end parallel do
    end subroutine gk_nl_add_bracket

    !> d = d + kxfac {a, q}/(zt sf), velocity by velocity.
    subroutine add_pair_bracket(s, a, q, d)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: a(:, :, :, :, :), q(:, :, :, :, :)
        complex(dp), intent(inout) :: d(:, :, :, :, :)
        complex(dp) :: r1(s%nkx, s%nky), r2(s%nkx, s%nky)
        integer :: t, b, k, i
        !$omp parallel do schedule(dynamic) private(b, k, i, r1, r2)
        do t = 1, s%nmu*s%nz
            b = 1 + mod(t - 1, s%nmu); k = 1 + (t - 1)/s%nmu
            do i = 1, s%nv
                call gk_nl_to_grid(s, q(i, b, k, :, :), t)
                s%cx(:, :, t) = s%fa(:, :, t)%re; s%cy(:, :, t) = s%fa(:, :, t)%im
                call gk_nl_to_grid(s, a(i, b, k, :, :), t)
                s%fb(:, :, t)%im = 0
                call gk_tube_bracket(s%fa(:, :, t)%re, s%fa(:, :, t)%im, s%cx(:, :, t), s%cy(:, :, t), s%kxfac, &
                    s%fb(:, :, t)%re)
                call gk_nl_from_grid(s, t, r1, r2)
                d(i, b, k, :, :) = d(i, b, k, :, :) + r1/(s%zt*s%sf(i, b, k))
            end do
        end do
        !$omp end parallel do
    end subroutine add_pair_bracket

    !> Tangent dq of one RK4 step of fixed length dt from the state q, with parameter directions dpar.
    !> The dependence of an adaptive dt on the state is not differentiated.
    subroutine gk_nl_step_jvp(s, q, dt, dq, dpar)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :)
        real(dp), intent(in) :: dt, dpar(GK_PARAMETERS)
        complex(dp), intent(inout) :: dq(:, :, :, :, :)
        complex(dp), allocatable :: u(:, :, :, :, :), du(:, :, :, :, :), k(:, :, :, :, :), dk(:, :, :, :, :), sum_k(:, :, :, :, :)
        real(dp), parameter :: a(4) = [0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp], b(4) = [1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp]/6
        integer :: n
        s%dt_step = dt
        allocate (k, dk, sum_k, mold=q)
        sum_k = 0
        do n = 1, 4
            if (n == 1) then
                u = q; du = dq
            else
                u = q + a(n)*dt*k; du = dq + a(n)*dt*dk
            end if
            call gk_nl_rhs(s, u, k)
            call gk_nl_rhs_jvp(s, u, du, dpar, dk)
            sum_k = sum_k + b(n)*dk
        end do
        dq = dq + dt*sum_k
        call gk_nl_real_lines(s, dq)
    end subroutine gk_nl_step_jvp

    !> Cotangent l of the state after one RK4 step of fixed length dt from q, pulled back to q.
    !> The derivative in the parameters is added to apar.
    subroutine gk_nl_step_vjp(s, q, dt, l, apar)
        type(gk_nl_t), intent(inout) :: s
        complex(dp), intent(in) :: q(:, :, :, :, :)
        real(dp), intent(in) :: dt
        complex(dp), intent(inout) :: l(:, :, :, :, :)
        real(dp), intent(inout) :: apar(GK_PARAMETERS)
        complex(dp), allocatable :: u2(:, :, :, :, :), u3(:, :, :, :, :), u4(:, :, :, :, :), k(:, :, :, :, :), &
            back(:, :, :, :, :), total(:, :, :, :, :)
        real(dp) :: ap(GK_PARAMETERS)
        s%dt_step = dt
        allocate (k, back, mold=q)
        call gk_nl_rhs(s, q, k); u2 = q + dt/2*k
        call gk_nl_rhs(s, u2, k); u3 = q + dt/2*k
        call gk_nl_rhs(s, u3, k); u4 = q + dt*k
        call gk_nl_real_lines(s, l)
        total = l
        call gk_nl_rhs_vjp(s, u4, dt/6*l, back, ap)
        total = total + back; apar = apar + ap
        call gk_nl_rhs_vjp(s, u3, dt/3*l + dt*back, k, ap)
        total = total + k; apar = apar + ap
        call gk_nl_rhs_vjp(s, u2, dt/3*l + dt/2*k, back, ap)
        total = total + back; apar = apar + ap
        call gk_nl_rhs_vjp(s, q, dt/6*l + dt/2*back, k, ap)
        l = total + k; apar = apar + ap
    end subroutine gk_nl_step_vjp

    !> Part of a with a(-k_x) = conj a(k_x) on k_y = 0.
    subroutine gk_nl_real_lines(s, a)
        type(gk_nl_t), intent(in) :: s
        complex(dp), intent(inout) :: a(:, :, :, :, :)
        integer :: i, ic
        do i = 1, s%nkx
            ic = s%conj_kx(i)
            if (s%ikx(i) < 0) cycle
            a(:, :, :, i, 1) = (a(:, :, :, i, 1) + conjg(a(:, :, :, ic, 1)))/2
            a(:, :, :, ic, 1) = conjg(a(:, :, :, i, 1))
        end do
    end subroutine gk_nl_real_lines
end module milca_gk_tube_gradient
