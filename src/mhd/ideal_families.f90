module milca_ideal_families
    ! Mode families of the fixed-boundary ideal spectrum of a 3D equilibrium
    ! with nfp field periods (docs/stability-flux-coordinates.md, mode families). In the
    ! complex phase exp(i(m theta + n zeta)), n counted over the full torus,
    ! the equilibrium couples n only to n + k nfp, so the spectrum splits into
    ! the families n = n0 mod nfp. Family -n0 is the complex conjugate of
    ! family n0, so n0 = 0, ..., nfp/2 cover the spectrum: 1 + nfp/2 families
    ! (integer division).
    use, intrinsic :: iso_fortran_env, only: dp => real64, i8 => int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortsparse, only: csc_z_t, fortsparse_status_t, FORTSPARSE_OK, csc_matvec, &
        sparse_solver_t, sparse_factor, sparse_solve_block, sparse_destroy, sparse_inertia, &
        FORTSPARSE_INERTIA_RELIABLE, &
        FORTSPARSE_BACKEND_NATIVE, FORTSPARSE_SYM_HERMITIAN, FORTSPARSE_SYM_GENERAL
    use fortnum_eigen, only: eigen_options_t, EIGEN_OK, EIGEN_NEAREST, &
        EIGEN_INVALID
    use fortfem_bspline_feec, only: evaluate_bspline_basis
    use milca_ideal_flux, only: flux_space_t, flux_space_init, flux_assemble, &
        flux_equilibrium_t, flux_point_t
    use milca_s0_spectrum, only: s0_pencil_t, s0_report_t, s0_prepare, s0_shift, s0_solve, &
        s0_polish
    implicit none
    private
    public :: family_count, family_harmonics, family_table, family_mode_t, family_lowest, &
        family_near, family_identify, family_response, edge_response

    !> Lowest eigenvalue of one family and its mode.
    type :: family_mode_t
        integer :: n0 = 0
        !> Eigenvalues below -delta (Sylvester inertia of A + delta M).
        integer :: below = -1
        real(dp) :: lambda = huge(1.0_dp)
        !> An eigenvalue of the discrete problem lies within error of lambda.
        real(dp) :: error = huge(1.0_dp)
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

    subroutine family_table(nfp, n0, ksides, iota_lo, iota_hi, mpad, mabs, mstep, m, n, status)
        ! Harmonics for a search over a whole family: every m resonant with its n, since
        ! the fastest mode may belong to a sideband, and the shifted windows of mstep,
        ! which a mode of the lowest n couples to without resonance.
        integer, intent(in) :: nfp, n0, ksides, mpad, mabs, mstep
        real(dp), intent(in) :: iota_lo, iota_hi
        integer, allocatable, intent(out) :: m(:), n(:)
        integer, intent(out) :: status
        integer, allocatable :: ms(:), ns(:)
        integer :: j
        call family_harmonics(nfp, n0, ksides, iota_lo, iota_hi, mpad, mabs, m, n, status)
        if (status /= 0) return
        call family_harmonics(nfp, n0, ksides, iota_lo, iota_hi, mpad, mabs, ms, ns, status, mstep)
        if (status /= 0) return
        do j = 1, size(ms)
            if (any(m == ms(j) .and. n == ns(j))) cycle
            m = [m, ms(j)]; n = [n, ns(j)]
        end do
    end subroutine family_table

    subroutine family_lowest(space, equilibrium, gam, mu, delta, mode, count_stable)
        ! Inertia of A + delta M, then the lowest eigenvalue: the shift is
        ! lowered until the LDL^H inertia counts no eigenvalue below it and
        ! shift-invert Lanczos takes the eigenvalue nearest to it. The
        ! eigenvector is normalised to x^H M x = 1. The continua of a stable
        ! family accumulate at zero, where Lanczos can stall: count_stable
        ! leaves out its eigenvalue.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, delta
        type(family_mode_t), intent(out) :: mode
        logical, intent(in), optional :: count_stable
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        type(s0_pencil_t) :: pencil
        type(s0_report_t) :: report
        type(family_mode_t) :: found(1)
        real(dp) :: shift
        integer :: j
        mode%n0 = modulo(space%n(1), space%nfp)
        call flux_assemble(space, equilibrium, gam, mu, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) return
        call s0_prepare(pencil, stiffness, mass, cmplx(-delta, 0, dp), report)
        if (report%below < 0) return
        mode%below = int(report%below)
        if (mode%below == 0 .and. present(count_stable)) then
            if (count_stable) return
        end if
        ! A shift within a factor 4 of an unstable eigenvalue keeps it apart
        ! from the cluster at zero.
        shift = merge(-4*delta, -max(delta, 1e-3_dp), mode%below > 0)
        do j = 1, 60
            call s0_shift(pencil, cmplx(shift, 0, dp), report)
            if (report%below == 0) exit
            shift = 4*shift
        end do
        if (report%below /= 0) return
        call nearest_modes(pencil, mass, found, report)
        if (report%status == EIGEN_OK .and. mode%below > 0) then
            ! An error above that of the bisection: the pair has not converged.
            if (found(1)%error > 1e-3_dp*abs(found(1)%lambda)) report%status = EIGEN_INVALID
        end if
        if (report%status /= EIGEN_OK) then
            call bisect()
            return
        end if
        mode%lambda = found(1)%lambda; mode%error = found(1)%error
        mode%status = found(1)%status
        call move_alloc(found(1)%x, mode%x)
    contains
        subroutine bisect()
            ! Lanczos stalls on clusters near zero, and rounding of a slow mode can
            ! make its projected matrix unsymmetric. With eigenvalues below -delta the
            ! lowest lies in (shift, -delta]: Sylvester bisection to 1e-3 relative.
            ! Inverse iteration just below it gives the mode if it is single there,
            ! otherwise the status is 2.
            real(dp) :: lo, hi, mid, lambda, error
            complex(dp) :: x(mass%nrow)
            if (mode%below < 1) return
            lo = shift; hi = -delta
            do while (hi - lo > 1e-3_dp*abs(hi))
                mid = (lo + hi)/2
                call s0_shift(pencil, cmplx(mid, 0, dp), report)
                if (report%below < 0) return
                if (report%below == 0) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            mode%lambda = (lo + hi)/2; mode%error = (hi - lo)/2
            mode%status = 2
            call s0_shift(pencil, cmplx(lo, 0, dp), report)
            if (report%below /= 0) return
            x = start_vector(size(x)); lambda = mode%lambda
            call s0_polish(pencil, lambda, x, error)
            ! No eigenvalue lies below lo, so a Rayleigh quotient in the bracket leaves room for
            ! little else than the mode. The residual does not tell: rounding of the stiffest
            ! waves leaves slow modes one above 1e-2 of their eigenvalue.
            if (error < 0 .or. abs(lambda - mode%lambda) > 2e-3_dp*abs(mode%lambda)) return
            mode%lambda = lambda; mode%error = min(error, hi - lo); mode%x = x; mode%status = 0
        end subroutine bisect
    end subroutine family_lowest

    subroutine family_near(space, equilibrium, gam, mu, target, modes)
        ! The size(modes) eigenvalues nearest to target, for modes that are not
        ! the most unstable of their family; below counts those under target.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, target
        type(family_mode_t), intent(out) :: modes(:)
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: status
        type(s0_pencil_t) :: pencil
        type(s0_report_t) :: report
        modes%n0 = modulo(space%n(1), space%nfp)
        call flux_assemble(space, equilibrium, gam, mu, stiffness, mass, status)
        if (status%code /= FORTSPARSE_OK) return
        call s0_prepare(pencil, stiffness, mass, cmplx(target, 0, dp), report)
        if (report%below < 0) return
        modes%below = int(report%below)
        call nearest_modes(pencil, mass, modes, report)
    end subroutine family_near

    subroutine family_response(space, equilibrium, gam, mu, delta, drive, x, status, below)
        ! Static displacements x(:, k) of a stable plasma under forces drive(:, k) on the edge
        ! values of the radial unknown (vacuum_matrix), K x = -drive. Displacements along B cost no
        ! energy at gam = 0: K + delta M replaces K, which changes x by the order of
        ! delta over the lowest eigenvalue that the force excites. below: number of directions in
        ! which K + delta M is negative, zero for a stable plasma. For a space with resonances the
        ! columns for unit forces on the reconnected fluxes follow in x, without forces on the edge.
        ! A space with a wall on the edge takes a drive without columns.
        type(flux_space_t), intent(in) :: space
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: gam, mu, delta
        complex(dp), intent(in) :: drive(:, :)
        complex(dp), allocatable, intent(out) :: x(:, :)
        integer, intent(out) :: status
        integer, intent(out), optional :: below
        type(csc_z_t) :: stiffness, mass
        type(fortsparse_status_t) :: info
        complex(dp), allocatable :: force(:, :)
        integer :: k, fluxes
        status = 1
        if (allocated(space%wall_decay)) return
        if (.not. allocated(space%vacuum) .and. size(drive, 2) > 0) return
        if (allocated(space%potential_dof) .or. size(drive, 1) /= space%nh) return
        call flux_assemble(space, equilibrium, gam, mu, stiffness, mass, info)
        if (info%code /= FORTSPARSE_OK) return
        fluxes = 0
        if (allocated(space%flux_dof)) fluxes = size(space%flux_dof)
        allocate (force(space%ndof, size(drive, 2) + fluxes), source=(0.0_dp, 0.0_dp))
        if (size(drive, 2) > 0) force(space%radial_dof(space%nr, :), :size(drive, 2)) = -drive
        do k = 1, fluxes
            force(space%flux_dof(k), size(drive, 2) + k) = 1
        end do
        call static_response(space, stiffness, mass, cmplx(delta, 0, dp), force, x, info, below)
        if (info%code == FORTSPARSE_OK) status = 0
    end subroutine family_response

    subroutine edge_response(space, stiffness, mass, square, force, response, status)
        ! (K + square M)^(-1) for the columns force(space%nh, :) on the edge values of the
        ! radial unknown, the only ones on which currents outside the plasma act
        type(flux_space_t), intent(in) :: space
        type(csc_z_t), intent(in) :: stiffness, mass
        complex(dp), intent(in) :: square, force(:, :)
        complex(dp), allocatable, intent(out) :: response(:, :)
        type(fortsparse_status_t), intent(out) :: status
        complex(dp), allocatable :: right(:, :)
        allocate (right(space%ndof, size(force, 2)), source=(0.0_dp, 0.0_dp))
        right(space%radial_dof(space%nr, :), :) = force
        call static_response(space, stiffness, mass, square, right, response, status)
    end subroutine edge_response

    subroutine static_response(space, stiffness, mass, square, force, response, status, below)
        ! (K + square M)^(-1) force. below: number of negative eigenvalues of the matrix for a
        ! real square, -1 if it is not known
        type(flux_space_t), intent(in) :: space
        type(csc_z_t), intent(in) :: stiffness, mass
        complex(dp), intent(in) :: square, force(:, :)
        complex(dp), allocatable, intent(out) :: response(:, :)
        type(fortsparse_status_t), intent(out) :: status
        integer, intent(out), optional :: below
        type(csc_z_t) :: shifted
        type(sparse_solver_t) :: factor
        integer(i8) :: negative, zero, positive
        integer :: reliable
        if (present(below)) below = -1
        allocate (response(space%ndof, size(force, 2)))
        shifted = stiffness
        shifted%val = stiffness%val + square*mass%val
        factor%backend_id = FORTSPARSE_BACKEND_NATIVE
        factor%options%symmetry = merge(FORTSPARSE_SYM_GENERAL, FORTSPARSE_SYM_HERMITIAN, &
            abs(aimag(square)) > 0)
        factor%refine = .true.
        call sparse_factor(factor, shifted, status)
        if (status%code /= FORTSPARSE_OK) return
        if (present(below)) then
            call sparse_inertia(factor, negative, zero, positive, reliable, status)
            if (status%code /= FORTSPARSE_OK) return
            if (reliable == FORTSPARSE_INERTIA_RELIABLE) below = int(negative)
        end if
        call sparse_solve_block(factor, force, response, status)
        call sparse_destroy(factor)
    end subroutine static_response

    subroutine nearest_modes(pencil, mass, modes, report)
        ! Shift-invert Lanczos at the shift of the pencil.
        type(s0_pencil_t), intent(inout) :: pencil
        type(csc_z_t), intent(in) :: mass
        type(family_mode_t), intent(inout) :: modes(:)
        type(s0_report_t), intent(out) :: report
        type(eigen_options_t) :: options
        complex(dp) :: omega2(size(modes))
        complex(dp), allocatable :: start(:), vectors(:, :)
        real(dp) :: residuals(size(modes))
        integer :: k
        start = start_vector(mass%nrow)
        allocate (vectors(mass%nrow, size(modes)))
        options%max_basis = 22 + 2*size(modes); options%max_restarts = 60
        options%which = EIGEN_NEAREST
        call s0_solve(pencil, start, 1e-10_dp, options, omega2, vectors, residuals, &
            report)
        if (report%status /= EIGEN_OK) return
        do k = 1, size(modes)
            if (abs(aimag(omega2(k))) > 1e-8_dp*abs(omega2(k))) cycle
            if (.not. ieee_is_finite(real(omega2(k)))) cycle
            modes(k)%lambda = real(omega2(k))
            modes(k)%x = vectors(:, k)
            call s0_polish(pencil, modes(k)%lambda, modes(k)%x, modes(k)%error)
            if (modes(k)%error < 0) cycle
            modes(k)%status = 0
        end do
    end subroutine nearest_modes

    pure function start_vector(n) result(x)
        integer, intent(in) :: n
        complex(dp) :: x(n)
        integer :: j
        x = [(cmplx(sin(1.3_dp*j), cos(0.7_dp*j), dp), j=1, n)]
    end function start_vector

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
