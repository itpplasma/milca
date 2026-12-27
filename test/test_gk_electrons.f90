!> Kinetic electrons in the linear flux tube (docs/gyrokinetics.md, "Kinetic electrons").
!! (a) pitch cells: the shares add up to the trapped fraction sqrt(1 - B/B_max), density and
!!     bounce average are adjoint, the pitch operator annihilates no more than it should: it is
!!     symmetric in the orbit measure and its row sums are the loss at the trapping boundary;
!! (b) the line continued by the shift theta_0 = -2 pi m reproduces the turns of the file;
!! (c) Cyclone geometry: Newton's method against Krylov-Schur, equal particle fluxes of
!!     electrons and ions, and growth rate and frequency against GX with kinetic electrons,
!!     benchmarks/linear/ITG_cyclone/itg_miller_kinetic_electrons_correct.out.nc of
!!     https://bitbucket.org/gyrokinetics/gx (MIT licence). Its line has 3 turns, where
!!     the growth of |phi|^2 from t = 27 to 40 varies by 2 %. The line here has 11, since passing
!!     electrons extend phi: 3, 7, 11 and 19 turns give 0.258, 0.242, 0.237, 0.230 at 0.3.
!! usage: test_gk_electrons CBC32_EIK
program test_gk_electrons
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_extend, gk_eik_derivative
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_eigen, gk_tube_root
    use milca_gk_electrons, only: gk_electrons_t
    implicit none
    real(dp), parameter :: ky(2) = [0.3_dp, 0.5_dp], &
        gx(2, 2) = reshape([0.236_dp, 0.231_dp, 0.468_dp, 0.254_dp], [2, 2])
    type(gk_tube_t) :: p
    type(gk_eik_t) :: e, x
    type(gk_electrons_t) :: t
    character(512) :: path
    complex(dp) :: w, om(1)
    complex(dp), allocatable :: phi(:), psi(:, :)
    real(dp), allocatable :: mass(:), scaled(:, :)
    real(dp) :: flux(4), other(4, 1)
    integer :: k, j, st, n
    logical :: ok = .true.

    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    x = gk_eik_extend(e, 1, 1)
    call check('continued line', maxval(abs(x%gds2 - e%gds2)) + maxval(abs(x%gds21 - e%gds21)) &
        + maxval(abs(x%cvdrift - e%cvdrift)) + maxval(abs(x%theta - e%theta)), 1e-6_dp)
    e = gk_eik_extend(e, 5, 2)
    p%dbdz = gk_eik_derivative(e%theta, e%bmag)
    p%z = e%theta; p%bmag = e%bmag; p%gradpar = e%gradpar(1)
    n = size(p%z)

    ! (a) one orbit average, one energy and pitch at a time
    call t%setup(p%bmag, e%cvdrift, e%gbdrift, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 12, 8, 6)
    call check('shares', maxval(abs(sum(t%share(:, :t%cells), 2) - 1)), 1e-7_dp)
    call check('trapped fraction', maxval(abs(sum(t%share(:, :t%trapped), 2) &
        - sqrt(1 - p%bmag/maxval(p%bmag)))), 1e-7_dp)
    call check('energies: <1>, <E> = 3/2', abs(sum(t%weight) - 1) &
        + abs(sum(t%weight*t%energy) - 1.5_dp), 1e-13_dp)
    allocate (mass(t%trapped), scaled(t%trapped, t%trapped))
    do j = 1, t%trapped
        mass(j) = sum(t%share(:, j)/p%bmag)
        scaled(j, :) = mass(j)*t%pitch(j, :)
    end do
    call check('symmetric pitch operator', maxval(abs(scaled - transpose(scaled))) &
        /maxval(abs(scaled)), 1e-14_dp)
    ! Collisions conserve the trapped density except through the lowest cells
    call check('conservation', maxval(abs(sum(scaled(:, 6:), 1)))/maxval(abs(scaled)), 1e-14_dp)

    p%trapped = 12; p%passing = 8; p%energies = 6; p%mass = 1/2.7e-4_dp
    allocate (phi(n), psi(n, 1))
    phi = 0
    w = (0.2_dp, 0.2_dp)
    do k = 1, size(ky)
        p%kperp2 = ky(k)**2*e%gds2/p%bmag**2
        p%cv = ky(k)*e%cvdrift/2; p%gb = ky(k)*e%gbdrift/2
        p%omega_n = -0.8_dp*ky(k); p%omega_t = -2.49_dp*ky(k); p%omega_te = p%omega_t
        call gk_tube_root(p, 16, 6, 1e-8_dp, w, phi, st, flux)
        if (st /= 0) error stop 'root'
        print '(f5.2, a, 2f9.5, a, 2f7.3)', ky(k), '  omega, gamma', w, '  GX', gx(:, k)
        call check('growth rate against GX', abs(aimag(w)/gx(2, k) - 1), 0.04_dp)
        call check('frequency against GX', abs(real(w)/gx(1, k) - 1), 0.07_dp)
        call check('ambipolar', abs(flux(1) - flux(2))/abs(flux(1)), 1e-6_dp)
        if (flux(3) <= 0 .or. flux(4) <= 0) error stop 'heat flows outwards'
    end do
    ! Collisions release trapped electrons, checked together with Krylov-Schur
    p%nu_e = 0.1_dp
    call gk_tube_root(p, 12, 6, 1e-9_dp, w, phi, st, flux)
    if (st /= 0) error stop 'collisional root'
    call gk_tube_eigen(p, 12, 6, w + (0.01_dp, 0.01_dp), om, psi, st, flux=other)
    if (st /= 0) error stop 'collisional eigenvalue'
    call check('Newton against Krylov-Schur', abs(om(1) - w)/abs(w), 1e-8_dp)
    call check('its fluxes', maxval(abs(other(:, 1) - flux)), 1e-6_dp)
    if (.not. ok) error stop 'FAIL'
contains
    subroutine check(name, value, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, limit
        print '(a, t40, es10.2, a, es9.1)', name, value, '  limit', limit
        ok = ok .and. value <= limit
    end subroutine check
end program test_gk_electrons
