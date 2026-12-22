module milca_ideal_families
    ! Mode families of the fixed-boundary ideal spectrum of a 3D equilibrium
    ! with nfp field periods (docs/stability.md, mode families). In the
    ! complex phase exp(i(m theta + n zeta)), n counted over the full torus,
    ! the equilibrium couples n only to n + k nfp, so the spectrum splits into
    ! the families n = n0 mod nfp. Family -n0 is the complex conjugate of
    ! family n0, so n0 = 0, ..., nfp/2 cover the spectrum: 1 + nfp/2 families
    ! (integer division).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK, csc_matvec
    use fortnum_eigen, only: eigen_options_t, EIGEN_OK, EIGEN_NEAREST
    use fortfem_bspline_feec, only: evaluate_bspline_basis
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_assemble, &
        flux_equilibrium_t, flux_point_t
    use milca_s0_spectrum, only: s0_pencil_t, s0_report_t, s0_prepare, s0_solve
    implicit none
    private
    public :: family_count, family_harmonics, family_mode_t, family_lowest, &
        family_identify

    !> Lowest eigenvalue of one family and its mode.
    type :: family_mode_t
        integer :: n0 = 0
        !> Eigenvalues below -delta (Sylvester inertia of A + delta M).
        integer :: below = -1
        real(dp) :: lambda = huge(1.0_dp)
        complex(dp), allocatable :: x(:)
        !> Dominant harmonic, its share of the normal displacement and the
        !> radius where m iota + n = 0 (-1 without a resonant surface).
        integer :: m_dom = 0, n_dom = 0
        real(dp) :: share = 0, rho_res = -1
        !> 0: eigenpair, 2: eigenvalue by inertia bisection only, 1: failed.
        integer :: status = 1
    end type family_mode_t
contains
    pure integer function family_count(nfp)
        integer, intent(in) :: nfp
        family_count = 1 + nfp/2
    end function family_count

    subroutine family_harmonics(nfp, n0, ksides, iota_lo, iota_hi, mpad, mabs, m, &
            n, status, mstep)
        ! Harmonics of family n0: n = n0 + k nfp, |k| <= ksides, and for each
        ! n every m resonant somewhere in [iota_lo, iota_hi] (m iota + n = 0)
        ! widened by mpad on both sides, |m| <= mabs. A window wide on both
        ! sides of the resonance avoids the one-sided-window trap of
        ! docs/lessons/ideal-mhd-stability.md. For n = 0 the window is
        ! |m| <= mpad. With mstep, sideband k takes the window of n0 shifted
        ! by k mstep instead: the harmonics that the equilibrium's helical
        ! modulation of poloidal number -mstep per field period couples to
        ! the main ones (m +- 2k for l = 2 torsatrons, Fu et al. 1992,
        ! p. 1405).
        integer, intent(in) :: nfp, n0, ksides, mpad, mabs
        integer, intent(in), optional :: mstep
        real(dp), intent(in) :: iota_lo, iota_hi
        integer, allocatable, intent(out) :: m(:), n(:)
        integer, intent(out) :: status
        integer :: k, nn, lo, hi, j, total, at
        real(dp) :: ma, mb
        status = 1
        allocate(m(0), n(0))
        if (nfp < 1 .or. ksides < 0 .or. mpad < 0 .or. mabs < 1) return
        if (iota_lo*iota_hi <= 0 .or. iota_hi < iota_lo) return
        total = 0
        do k = -ksides, ksides
            call window(k, lo, hi)
            total = total + max(0, hi - lo + 1)
        end do
        if (total == 0) return
        deallocate(m, n)
        allocate(m(total), n(total))
        at = 0
        do k = -ksides, ksides
            nn = n0 + k*nfp
            call window(k, lo, hi)
            do j = lo, hi
                at = at + 1; m(at) = j; n(at) = nn
            end do
        end do
        status = 0
    contains
        subroutine window(k, lo, hi)
            integer, intent(in) :: k
            integer, intent(out) :: lo, hi
            integer :: nw
            nw = n0 + k*nfp
            if (present(mstep)) nw = n0
            if (nw == 0) then
                lo = -mpad; hi = mpad
            else
                ma = -nw/iota_lo; mb = -nw/iota_hi
                lo = floor(min(ma, mb)) - mpad; hi = ceiling(max(ma, mb)) + mpad
            end if
            if (present(mstep)) then
                lo = lo + k*mstep; hi = hi + k*mstep
            end if
            lo = max(lo, -mabs); hi = min(hi, mabs)
        end subroutine window
    end subroutine family_harmonics

    subroutine family_lowest(space, equilibrium, gam, mu, delta, mode, target)
        ! Inertia of A + delta M, then the lowest eigenvalue: the shift is
        ! lowered until the LDL^H inertia counts no eigenvalue below it and
        ! shift-invert Lanczos takes the eigenvalue nearest to it. The
        ! eigenvector is normalised to x^H M x = 1. With target the eigenvalue
        ! nearest to it replaces the lowest one, for a mode that is not the
        ! most unstable of its family.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, delta
        type(family_mode_t), intent(out) :: mode
        real(dp), intent(in), optional :: target
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        type(s0_pencil_t) :: pencil
        type(s0_report_t) :: report
        type(eigen_options_t) :: options
        complex(dp), allocatable :: start(:), vectors(:, :), omega2(:), mx(:)
        real(dp), allocatable :: residuals(:)
        real(dp) :: shift
        integer :: j
        mode%n0 = modulo(space%n(1), space%nfp)
        call flux_assemble(space, equilibrium, gam, mu, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) return
        call s0_prepare(pencil, stiffness, mass, cmplx(-delta, 0, dp), report)
        if (report%below < 0) return
        mode%below = int(report%below)
        if (present(target)) then
            call s0_prepare(pencil, stiffness, mass, cmplx(target, 0, dp), report)
            if (report%below < 0) return
        else
            shift = -max(delta, 1e-3_dp)
            do j = 1, 60
                call s0_prepare(pencil, stiffness, mass, cmplx(shift, 0, dp), report)
                if (report%below == 0) exit
                shift = 2*shift
            end do
            if (report%below /= 0) return
        end if
        allocate(start(space%ndof), vectors(space%ndof, 1), omega2(1), residuals(1))
        do j = 1, space%ndof
            start(j) = cmplx(sin(1.3_dp*j), cos(0.7_dp*j), dp)
        end do
        options%max_basis = 24; options%max_restarts = 60
        options%which = EIGEN_NEAREST
        call s0_solve(pencil, start, 1e-10_dp, options, omega2, vectors, residuals, &
            report)
        if (report%status /= EIGEN_OK) then
            if (present(target)) return
            call bisect()
            return
        end if
        if (abs(aimag(omega2(1))) > 1e-8_dp*abs(omega2(1))) return
        mode%lambda = real(omega2(1))
        mx = csc_matvec(mass, vectors(:, 1))
        mode%x = vectors(:, 1)/sqrt(real(dot_product(vectors(:, 1), mx)))
        if (.not. ieee_is_finite(mode%lambda)) return
        mode%status = 0
    contains
        subroutine bisect()
            ! Lanczos stalls on clusters near zero. With eigenvalues below
            ! -delta the lowest lies in (shift, -delta]: Sylvester bisection
            ! to 1e-3 relative, without eigenvector (status 2).
            real(dp) :: lo, hi, mid
            if (mode%below < 1) return
            lo = shift; hi = -delta
            do while (hi - lo > 1e-3_dp*abs(hi))
                mid = (lo + hi)/2
                call s0_prepare(pencil, stiffness, mass, cmplx(mid, 0, dp), report)
                if (report%below < 0) return
                if (report%below == 0) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            mode%lambda = (lo + hi)/2
            mode%status = 2
        end subroutine bisect
    end subroutine family_lowest

    subroutine family_identify(space, equilibrium, mode, share)
        ! Share of each harmonic in the normal density D^rho: the L2 norm in
        ! rho of its B-spline expansion, normalised to sum one. The dominant
        ! harmonic and the radius of its resonance m iota(rho) + n = 0,
        ! iota sampled on theta = zeta = 0, are stored in mode.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        type(family_mode_t), intent(inout) :: mode
        real(dp), intent(out) :: share(:)
        integer, parameter :: nsample = 400
        type(flux_point_t) :: point
        real(dp), allocatable :: sv(:), sd(:)
        real(dp) :: rho, f, fold, rold
        complex(dp) :: v
        integer :: h, k, q, ok, best, dof
        share = 0
        if (.not. allocated(mode%x) .or. size(share) /= space%nh) return
        do q = 1, nsample
            rho = space%edges(0) + (1 - space%edges(0))*(q - 0.5_dp)/nsample
            call evaluate_bspline_basis(space%knots, space%degree, rho, sv, sd, ok)
            if (ok /= 0) return
            do h = 1, space%nh
                v = 0
                do k = 1, space%nr
                    dof = space%radial_dof(k, h)
                    if (dof /= 0) v = v + mode%x(dof)*sv(k)
                end do
                share(h) = share(h) + abs(v)**2
            end do
        end do
        if (sum(share) <= 0) return
        share = share/sum(share)
        best = maxloc(share, 1)
        mode%m_dom = space%m(best); mode%n_dom = space%n(best)
        mode%share = share(best)
        mode%rho_res = -1
        fold = 0; rold = 0
        do q = 0, nsample
            rho = max(q, 1)*1.0_dp/nsample
            call equilibrium%evaluate(rho, 0.0_dp, 0.0_dp, point)
            f = mode%m_dom*point%iota + mode%n_dom
            if (q > 0 .and. fold*f <= 0 .and. abs(fold - f) > 0) then
                mode%rho_res = rold + (rho - rold)*fold/(fold - f)
                exit
            end if
            fold = f; rold = rho
        end do
    end subroutine family_identify
end module milca_ideal_families
