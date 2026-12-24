!> Linear gyrofluid layer with transport terms, and its matching to an outer
!> solution (stage LG2 of docs/layer-gyrofluid.md). SI.
!>
!> Transport terms: the classical perpendicular diffusion D_e of the
!> non-adiabatic electron moments and a diffusion D_perp of the perturbation
!> on a declared subset of the seven moments. They add the rate
!> delta_f = D k_perp^2 to -i wt in the equation of moment f, which makes
!> the electron moments non-local in x. In the Fourier basis exp(i k_l x)
!> of the window of LG1 the rates are diagonal and
!>     i k_par f -> (kappa/2) (f_{l-1} - f_{l+1}),  kappa = k_par' L/pi,
!> with l +- 1 modulo n. Theta_e and the ion moments are eliminated mode by
!> mode, quasi-neutrality gives Phi_l = chi_l N_e,l, and one linear system
!> remains for (N_e, u, T, q)_l with 4 x 4 blocks coupling l to l +- 1.
!> It is assembled in the units n0, v_Te, T_e, n0 T_e v_Te and solved
!> densely.
module milca_layer_gyrofluid_shielding
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_layer_gyrofluid_linear, only: lg_surface_t, LG_OK, LG_BAD_INPUT, LG_SINGULAR, &
        lg_epsilon0, lg_electron_c
    use milca_layer_gyrofluid_closure, only: lg_ion_operators, lg_closure_c
    use milca_layer_gyrofluid_leaves, only: gyrofluid_electron_operators, &
        gyrofluid_electron_moments, gyrofluid_ion_response, gyrofluid_matching
    implicit none
    private
    public :: lg_transport_t, lg_classical_diffusivity, lg_transport_response, lg_shielding

    real(dp), parameter :: pi = 4*atan(1.0_dp), mu0 = 4e-7_dp*pi
    complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)

    !> d_classical [m^2/s] acts on u, T, q and on the non-adiabatic parts of
    !> N_e and Theta_e; d_perp [m^2/s] on the moments marked in perp_moments,
    !> ordered N_e, u, T, q, Theta_e, N, Theta.
    type :: lg_transport_t
        real(dp) :: d_classical = 0, d_perp = 0
        logical :: perp_moments(7) = .true.
    end type

    interface
        subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
    end interface
contains
    !> D_e = rho_e^2 nu with rho_e^2 = T_e m_e/(e B0)^2.
    pure real(dp) function lg_classical_diffusivity(s) result(d)
        type(lg_surface_t), intent(in) :: s
        d = s%te*s%me*s%nu/(qe*s%b0)**2
    end function

    !> As lg_linear_response with the transport terms tr. moments(:, 1:4):
    !> N_e, u, T, q on the grid, per unit B_r.
    subroutine lg_transport_response(s, wt, half, n, tr, x, phi, jpar, status, moments)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt, half
        integer, intent(in) :: n
        type(lg_transport_t), intent(in) :: tr
        real(dp), intent(out) :: x(n)
        complex(dp), intent(out) :: phi(n), jpar(n)
        integer, intent(out) :: status
        complex(dp), intent(out), optional :: moments(n, 4)
        real(dp) :: m11i, m12i, m21i, m22r, m22i, m23i, m32i, m33i, m34i, m43i, m44r, m44i
        real(dp) :: sb2, sb4, sf2i, sc1i, sc3i, so1i
        real(dp) :: k2, b, be, g(3), pp, fn, ft, g0e, g1e, g2e, d(7), vt, col(4), row(4), sgn
        complex(dp), allocatable :: a(:, :), rhs(:, :), phase(:)
        complex(dp) :: chi(0:n - 1), force(0:n - 1), blk(4, 4), vr, theta, ion_n, ion_t, md
        complex(dp) :: f(n, 4), ph
        integer, allocatable :: ipiv(:)
        integer :: m, mo, j, r, c, side, info, row0, col0

        x = 0; phi = 0; jpar = 0
        if (present(moments)) moments = 0
        status = LG_BAD_INPUT
        if (.not. (s%n0 > 0 .and. s%te > 0 .and. s%ti > 0 .and. s%b0 > 0 .and. s%nu >= 0 &
                   .and. s%me > 0 .and. s%mi > 0 .and. abs(s%ks) > 0 .and. abs(wt) > 0)) return
        if (half <= 0 .or. n < 4 .or. mod(n, 2) /= 0) return
        if (tr%d_classical < 0 .or. tr%d_perp < 0) return
        call gyrofluid_electron_moments(s%dkpar*half/pi/2, wt, s%nu, s%n0, s%te, s%dn, s%dte, &
            s%b0, s%ks, s%me, qe, m11i, m12i, m21i, m22r, m22i, m23i, m32i, m33i, m34i, m43i, &
            m44r, m44i, sb2, sb4, sf2i, sc1i, sc3i, so1i)
        vt = sqrt(s%te/s%me)
        col = [s%n0, vt, s%te, s%n0*s%te*vt]
        row = [1/s%n0, 1/(s%me*s%n0*vt), 1/(s%n0*s%te), 1/(s%n0*s%te*vt)]
        vr = -iu*s%ks/s%b0
        allocate (a(4*n, 4*n), rhs(4*n, 1), ipiv(4*n))
        a = 0; rhs = 0
        do m = 0, n - 1
            k2 = (pi*(m - n/2)/half)**2 + s%ks**2
            b = k2*s%ti*s%mi/(qe*s%b0)**2
            be = k2*s%te*s%me/(qe*s%b0)**2
            call lg_ion_operators(b, g)
            call gyrofluid_ion_response(g(1), g(2), g(3), lg_closure_c, pp, fn, ft)
            call gyrofluid_electron_operators(be, g0e, g1e, g2e)
            d = merge(tr%d_perp*k2, 0.0_dp, tr%perp_moments)
            d(1:5) = d(1:5) + tr%d_classical*k2
            theta = (-vr*(s%dte*g1e + (s%te*s%dn/s%n0 + lg_electron_c*s%dte)*g2e) &
                     + tr%d_classical*k2*qe*g2e)/(-iu*wt + d(5))
            ion_n = -vr*(s%dn*g(2) + (s%n0/s%ti)*s%dti*g(3))/(-iu*wt + d(6))
            ion_t = -vr*(s%dti*g(2) + (s%ti*s%dn/s%n0 + lg_closure_c*s%dti)*g(3))/(-iu*wt + d(7))
            md = (qe*s%n0/s%te)*(1 - g0e) + (s%n0/s%te)*g2e*theta + (qe*s%n0/s%ti)*pp &
                 - g(2)*ion_n - (s%n0/s%ti)*g(3)*ion_t + lg_epsilon0*k2/qe
            chi(m) = -g1e/md
            force(m) = sf2i*g1e*chi(m)
            blk = 0
            blk(1, 1) = iu*m11i + d(1) - (iu*(sc1i*g1e + so1i*g2e) &
                                          + tr%d_classical*k2*(qe*s%n0/s%te)*g1e)*chi(m)
            blk(2, 2) = cmplx(m22r, m22i, dp) + s%me*s%n0*d(2)
            blk(3, 3) = iu*m33i + s%n0*d(3)
            blk(3, 1) = -iu*sc3i*g1e*chi(m)
            blk(4, 4) = cmplx(m44r, m44i, dp) + d(4)
            do c = 1, 4
                do r = 1, 4
                    a(4*m + r, 4*m + c) = row(r)*blk(r, c)*col(c)
                end do
            end do
        end do
        ! i k_par f -> (kappa/2) (f_{l-1} - f_{l+1}); the leaf was called with
        ! k = kappa/2.
        do m = 0, n - 1
            do side = -1, 1, 2
                mo = modulo(m + side, n)
                sgn = -side
                blk = 0
                blk(1, 2) = m12i
                blk(2, 1) = m21i - force(mo)
                blk(2, 3) = m23i
                blk(3, 2) = m32i
                blk(3, 4) = m34i
                blk(4, 3) = m43i
                row0 = 4*m; col0 = 4*mo
                do c = 1, 4
                    do r = 1, 4
                        a(row0 + r, col0 + c) = a(row0 + r, col0 + c) + sgn*row(r)*blk(r, c)*col(c)
                    end do
                end do
            end do
        end do
        ! Constant B_r: mode l = 0, per unit B_r (beta_r = 1/B0).
        rhs(4*(n/2) + 2, 1) = row(2)*sb2/s%b0
        rhs(4*(n/2) + 4, 1) = row(4)*sb4/s%b0
        call zgesv(4*n, 1, a, 4*n, ipiv, rhs, 4*n, info)
        status = LG_SINGULAR
        if (info /= 0) return
        allocate (phase(0:n - 1))
        phase = [(exp(2*pi*iu*real(j, dp)/n), j=0, n - 1)]
        f = 0
        do j = 1, n
            x(j) = (j - 1 - n/2)*(2*half/n)
            do m = 0, n - 1
                ph = phase(modulo((m - n/2)*(j - 1 - n/2), n))
                do c = 1, 4
                    f(j, c) = f(j, c) + col(c)*rhs(4*m + c, 1)*ph
                end do
                phi(j) = phi(j) + chi(m)*col(1)*rhs(4*m + 1, 1)*ph
            end do
        end do
        jpar = -qe*s%n0*f(:, 2)
        if (present(moments)) moments = f
        status = LG_OK
    end subroutine

    !> Shielding factor shield = B_s/B_full for an outer solution with
    !> delta0 = Delta'_0 [1/m], the layer's delta_layer [1/m] and the current
    !> i_central = int_{|x| <= half/2} J_par dx per unit B_r [A T^-1 m^-1].
    !> n is a multiple of 4.
    subroutine lg_shielding(s, wt, half, n, tr, delta0, shield, delta_layer, i_central, status)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: wt, half, delta0
        integer, intent(in) :: n
        type(lg_transport_t), intent(in) :: tr
        complex(dp), intent(out) :: shield, delta_layer, i_central
        integer, intent(out) :: status
        real(dp), allocatable :: x(:)
        complex(dp), allocatable :: phi(:), jpar(:)
        real(dp) :: dlr, dli, sr, si
        integer :: j, centre

        shield = 0; delta_layer = 0; i_central = 0
        status = LG_BAD_INPUT
        if (n < 4 .or. mod(n, 4) /= 0 .or. .not. abs(delta0) > 0) return
        allocate (x(n), phi(n), jpar(n))
        call lg_transport_response(s, wt, half, n, tr, x, phi, jpar, status)
        if (status /= LG_OK) return
        centre = n/2 + 1
        do j = centre - n/4, centre + n/4 - 1
            i_central = i_central + (jpar(j) + jpar(j + 1))*(half/n)
        end do
        call gyrofluid_matching(delta0, s%ks, real(i_central, dp), aimag(i_central), mu0, &
                                dlr, dli, sr, si)
        delta_layer = cmplx(dlr, dli, dp)
        shield = cmplx(sr, si, dp)
    end subroutine
end module milca_layer_gyrofluid_shielding
