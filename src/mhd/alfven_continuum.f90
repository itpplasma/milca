!> Shear-Alfven continuum of a Boozer-coordinate equilibrium (docs/alfven.md).
!! On each surface the harmonics Phi = sum_j x_j exp(i(m_j theta - n_j phi_B))
!! solve A x = mu0 rho omega^2 M x with
!!   A_ij = k_i k_j < psi'^2 |grad s|^2/(B^2 |sqrt g|) e_ij >,
!!   M_ij = < |sqrt g| |grad s|^2/B^2 e_ij >,
!!   k_j = m_j iota - n_j,  e_ij = exp(i((m_j - m_i) theta - (n_j - n_i) phi_B)),
!! averages over the surface. The slow sound wave is decoupled (no pressure
!! coupling). n counts over the whole torus in the chart of the file; harmonics
!! whose n differ by a non-multiple of the field period N_p do not couple.
!! On a stellarator-symmetric surface, parity = +1 (cos) or -1 (sin) solves the
!! real sector Phi = sum_j x_j cos or sin(m_j theta - n_j phi_B) instead, with
!!   A_ij = k_i k_j (C_b(d) - p C_b(s))/2,  M_ij = (C_i(d) + p C_i(s))/2,
!! C(d), C(s) the averages at the difference and the sum of the two phases.
module milca_alfven_continuum
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, boozer_point_t, &
        boozer_surface, boozer_point, BOOZER_OK
    use milca_alfven_continuum_leaves, only: alfven_continuum_weights
    use fortnum_lapack_syev, only: fortnum_zhegv
    implicit none
    private
    public :: alfven_surface_matrices, alfven_continuum_surface, alfven_continuum_profile
    integer, parameter, public :: ALFVEN_OK = 0, ALFVEN_SURFACE = 1, ALFVEN_GRID = 2, &
        ALFVEN_SOLVE = 3, ALFVEN_SYMMETRY = 4
    real(dp), parameter :: twopi = 8*atan(1.0_dp)
    real(dp), parameter, public :: mu0 = 2*twopi*1e-7_dp

contains

    !> A and M on an ntheta x nphi grid of one field period; the grid must
    !> resolve the harmonic differences, and with a parity their sums
    !> (ALFVEN_GRID otherwise). parity: 0 (default) complex, +1 cos, -1 sin.
    subroutine alfven_surface_matrices(surf, m, n, ntheta, nphi, a, mass, status, parity)
        type(boozer_surface_t), intent(in) :: surf
        integer, intent(in) :: m(:), n(:), ntheta, nphi
        integer, intent(in), optional :: parity
        complex(dp), intent(out) :: a(:, :), mass(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: wb(:, :), wi(:, :)
        complex(dp), allocatable :: et(:, :), ep(:, :), cb(:, :), ci(:, :)
        type(boozer_point_t) :: p
        real(dp) :: k(size(m))
        integer :: nc(size(n)), nh, i, j, it, ip, mu, nu, mu_max, nu_max, dn, sn, par

        a = 0; mass = 0
        nh = size(m)
        ! Harmonics in the right-handed chart: phi_B -> chart phi_B flips n.
        nc = nint(surf%chart)*n
        par = 0
        if (present(parity)) par = parity
        status = ALFVEN_SYMMETRY
        if (par /= 0 .and. any([surf%rma, surf%zma, surf%vma, surf%bma] /= 0)) return
        mu_max = maxval(m) - minval(m)
        nu_max = (maxval(nc) - minval(nc))/surf%nper
        if (par /= 0) then
            mu_max = max(mu_max, 2*maxval(abs(m)))
            nu_max = max(nu_max, 2*maxval(abs(nc))/surf%nper)
        end if
        status = ALFVEN_GRID
        if (ntheta < 2*mu_max + 1 .or. nphi < 2*nu_max + 1) return
        status = ALFVEN_OK

        allocate (wb(ntheta, nphi), wi(ntheta, nphi))
        do ip = 1, nphi
            do it = 1, ntheta
                p = boozer_point(surf, twopi*(it - 1)/ntheta, twopi*(ip - 1)/(nphi*surf%nper))
                call alfven_continuum_weights(surf%psi_prime, abs(p%jacobian), p%grad_s, &
                    p%bmod, wb(it, ip), wi(it, ip))
            end do
        end do

        ! C(mu, nu) = < w exp(i(mu theta - nu N_p phi_B)) >, theta first.
        allocate (et(-mu_max:mu_max, ntheta), ep(nphi, -nu_max:nu_max))
        do it = 1, ntheta
            do mu = -mu_max, mu_max
                et(mu, it) = exp(cmplx(0, twopi*mu*(it - 1)/real(ntheta, dp), dp))
            end do
        end do
        do nu = -nu_max, nu_max
            do ip = 1, nphi
                ep(ip, nu) = exp(cmplx(0, -twopi*nu*(ip - 1)/real(nphi, dp), dp))
            end do
        end do
        allocate (cb(-mu_max:mu_max, -nu_max:nu_max), ci(-mu_max:mu_max, -nu_max:nu_max))
        cb(:, :) = matmul(matmul(et, cmplx(wb, 0, dp)), ep)/(ntheta*nphi)
        ci(:, :) = matmul(matmul(et, cmplx(wi, 0, dp)), ep)/(ntheta*nphi)

        k = m*surf%iota - nc
        do j = 1, nh
            do i = 1, nh
                dn = nc(j) - nc(i)
                if (modulo(dn, surf%nper) /= 0) cycle
                a(i, j) = k(i)*k(j)*cb(m(j) - m(i), dn/surf%nper)
                mass(i, j) = ci(m(j) - m(i), dn/surf%nper)
                if (par == 0) cycle
                ! cos(a_i) cos(a_j) = (cos(a_i - a_j) + cos(a_i + a_j))/2; the
                ! averages are real on a stellarator-symmetric surface.
                a(i, j) = real(a(i, j), dp)/2
                mass(i, j) = real(mass(i, j), dp)/2
                sn = nc(j) + nc(i)
                if (modulo(sn, surf%nper) /= 0) cycle
                a(i, j) = a(i, j) - par*k(i)*k(j)*real(cb(m(j) + m(i), sn/surf%nper), dp)/2
                mass(i, j) = mass(i, j) + par*real(ci(m(j) + m(i), sn/surf%nper), dp)/2
            end do
        end do
    end subroutine alfven_surface_matrices

    !> omega^2 [rad^2/s^2] ascending at mass density rho [kg/m^3], and per
    !> branch the harmonic with the largest share of the M-norm.
    subroutine alfven_continuum_surface(surf, m, n, rho, ntheta, nphi, omega2, dominant, status, &
        parity)
        type(boozer_surface_t), intent(in) :: surf
        integer, intent(in) :: m(:), n(:), ntheta, nphi
        integer, intent(in), optional :: parity
        real(dp), intent(in) :: rho
        real(dp), intent(out) :: omega2(:)
        integer, intent(out) :: dominant(:), status
        complex(dp), allocatable :: a(:, :), mass(:, :), work(:)
        real(dp), allocatable :: rwork(:), diag(:)
        integer :: nh, j, info

        nh = size(m)
        omega2 = 0; dominant = 0
        allocate (a(nh, nh), mass(nh, nh), work(2*nh), rwork(3*nh), diag(nh))
        call alfven_surface_matrices(surf, m, n, ntheta, nphi, a, mass, status, parity)
        if (status /= ALFVEN_OK) return
        do j = 1, nh
            diag(j) = real(mass(j, j), dp)
        end do
        call fortnum_zhegv(1, 'V', 'U', nh, a, nh, mass, nh, omega2, work, size(work), rwork, info)
        if (info /= 0) then
            status = ALFVEN_SOLVE
            return
        end if
        omega2 = omega2/(mu0*rho)
        do j = 1, nh
            dominant(j) = maxloc(abs(a(:, j))**2*diag, 1)
        end do
    end subroutine alfven_continuum_surface

    !> The continuum on the surfaces s(:) of a Boozer file, in parallel.
    !> status(k) is ALFVEN_SURFACE when s(k) lies outside the file.
    subroutine alfven_continuum_profile(bf, s, m, n, rho, ntheta, nphi, omega2, dominant, status, &
        parity)
        type(boozer_file_t), intent(in) :: bf
        real(dp), intent(in) :: s(:), rho
        integer, intent(in) :: m(:), n(:), ntheta, nphi
        integer, intent(in), optional :: parity
        real(dp), intent(out) :: omega2(:, :)
        integer, intent(out) :: dominant(:, :), status(:)
        type(boozer_surface_t) :: surf
        integer :: k, st

        !$omp parallel do schedule(dynamic) private(surf, st)
        do k = 1, size(s)
            omega2(:, k) = 0; dominant(:, k) = 0
            call boozer_surface(bf, s(k), surf, st)
            if (st /= BOOZER_OK) then
                status(k) = ALFVEN_SURFACE
                cycle
            end if
            call alfven_continuum_surface(surf, m, n, rho, ntheta, nphi, omega2(:, k), &
                dominant(:, k), status(k), parity)
        end do
        !$omp end parallel do
    end subroutine alfven_continuum_profile

end module milca_alfven_continuum
