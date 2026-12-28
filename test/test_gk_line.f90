!> Integral equation of gyrokinetics on a field line (docs/gyrokinetics.md, "Integral equation on
!! the line").
!! (a) the line continued by the shift theta_0 = -2 pi m reproduces the turns of the file, and the
!!     pitch operator is symmetric and conserves particles;
!! (b) trapped particles in uniform phi without drift follow H = (omega + omega_T) phi/omega, and
!!     infinitely frequent collisions leave none of H;
!! (c) M'(omega) against differences, with collisions;
!! (d) Cyclone case with Boltzmann electrons against gk_tube_eigen, another discretisation in
!!     (v_par, mu) and z;
!! (e) kinetic electrons against GX,
!!     benchmarks/linear/ITG_cyclone/itg_miller_kinetic_electrons_correct.out.nc of
!!     https://bitbucket.org/gyrokinetics/gx (MIT licence), growth of |phi|^2 from t = 34 to 40,
!!     and equal particle fluxes of ions and electrons;
!! (f) all roots in a region: the leading one and those that further columns and nodes give.
!! usage: test_gk_line CBC32_EIK
program test_gk_line
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_extend, gk_eik_derivative
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_eigen
    use milca_gk_line
    implicit none
    real(dp), parameter :: ky(3) = [0.3_dp, 0.4_dp, 0.5_dp], gamma(3) = [0.231_dp, 0.264_dp, 0.254_dp]
    type(gk_eik_t) :: e, x
    type(gk_line_t) :: t
    type(gk_species_t) :: s(2), one(1)
    character(512) :: path
    complex(dp) :: w, om(1), few(8), many(14)
    complex(dp), allocatable :: phi(:), psi(:, :), m(:, :), plus(:, :), minus(:, :), along(:), slope(:)
    real(dp), allocatable :: scaled(:, :)
    real(dp) :: ions(2, 3), electrons(2, 3), drive(3)
    integer :: k, st, n, count, all
    logical :: ok = .true.

    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    x = gk_eik_extend(e, 1, 1)
    call check('continued line', maxval(abs(x%gds2 - e%gds2)) + maxval(abs(x%gds21 - e%gds21)) &
        + maxval(abs(x%cvdrift - e%cvdrift)) + maxval(abs(x%theta - e%theta)), 1e-6_dp)
    t%dl = (e%theta(2) - e%theta(1))/e%gradpar(1)
    t%bmag = e%bmag
    t%wave2 = 0*e%bmag; t%curvature = t%wave2; t%gradb = t%wave2

    ! (a), (b): trapped particles alone
    call gk_line_setup(t, 16, 0, 12)
    n = t%nz
    allocate (m(n, n), plus(n, n), minus(n, n), phi(n), slope(n), psi(n, 14), &
        scaled(t%trapped, t%trapped))
    scaled = spread(t%mass, 2, t%trapped)*t%pitch
    call check('symmetric pitch operator', maxval(abs(scaled - transpose(scaled)))/maxval(abs(scaled)), 1e-14_dp)
    call check('conservation', maxval(abs(sum(scaled(:, 6:), 1)))/maxval(abs(scaled)), 1e-14_dp)
    one(1) = gk_species_t(charge=2.0_dp, temperature=0.7_dp, density=0.3_dp, mass=3.0_dp, &
        fprim=0.8_dp, tprim=2.5_dp)
    w = (0.2_dp, 0.1_dp)
    call gk_line_matrix(t, one, 0.4_dp, w, m)
    ! 1 - share (1 + omega_T T/(omega Z)), <omega_T> = -k_y f
    call check('uniform phi', maxval(abs(sum(m, 2) - 0.3_dp*2*(2/0.7_dp - sum(t%share, 2) &
        *(2/0.7_dp - 0.4_dp*0.8_dp/w)))), 1e-12_dp)
    one%nu = 1e9_dp
    call gk_line_matrix(t, one, 0.4_dp, w, m)
    call check('collisions without end', maxval(abs(sum(m, 2)/(0.3_dp*4/0.7_dp) - 1)), 1e-6_dp)

    ! (c)
    t%wave2 = e%gds2/e%bmag**2; t%curvature = e%cvdrift/2; t%gradb = e%gbdrift/2
    call gk_line_setup(t, 12, 6, 6)
    one%nu = 0.05_dp
    along = [(cmplx(cos(0.3_dp*k), sin(0.7_dp*k), dp), k=1, n)]
    call gk_line_matrix(t, one, 0.4_dp, w, m, along, slope)
    call gk_line_matrix(t, one, 0.4_dp, w + 1e-4_dp, plus)
    call gk_line_matrix(t, one, 0.4_dp, w - 1e-4_dp, minus)
    call check('derivative in omega', maxval(abs(matmul(plus - minus, along)/2e-4_dp - slope)) &
        /maxval(abs(slope)), 1e-5_dp)

    ! (d)
    call gk_line_setup(t, 24, 12, 16)
    s%fprim = 0.8_dp; s%tprim = 2.49_dp
    s(2)%charge = -1; s(2)%boltzmann = .true.
    phi = 0
    w = (0.2_dp, 0.1_dp)
    call gk_line_root(t, s, 0.3_dp, 1e-8_dp, w, phi, st)
    if (st /= 0) error stop 'Boltzmann root'
    om = reference(0.3_dp)
    print '(a, 4f9.5)', 'Boltzmann electrons, line and (v_par, mu)', w, om
    call check('growth rate', abs(aimag(w - om(1)))/aimag(om(1)), 0.01_dp)
    call check('frequency', abs(real(w - om(1)))/real(om(1)), 0.005_dp)

    ! (e)
    call gk_line_setup(t, 16, 8, 12)
    s(2)%boltzmann = .false.; s(2)%mass = 2.7e-4_dp
    do k = 1, 3
        call gk_line_root(t, s, ky(k), 1e-8_dp, w, phi, st)
        if (st /= 0) error stop 'root'
        print '(f5.2, a, 2f9.5, a, f7.3)', ky(k), '  omega, gamma', w, '  gamma of GX', gamma(k)
        call check('growth rate against GX', abs(aimag(w)/gamma(k) - 1), 0.025_dp)
        call gk_line_flux(t, s(1), ky(k), w, phi, ions)
        call gk_line_flux(t, s(2), ky(k), w, phi, electrons)
        drive = [1.0_dp, 0.8_dp, 2.49_dp]
        call check('ambipolar', abs(sum((ions(1, :) - electrons(1, :))*drive)) &
            /sum(abs(ions(1, :)*drive)), 1e-7_dp)
        if (sum(ions(2, :)*drive) <= 0 .or. sum(electrons(2, :)*drive) <= 0) error stop 'heat flows inwards'
    end do

    ! (f)
    call gk_line_modes(t, s, ky(3), (0.0_dp, 0.3_dp), [0.8_dp, 0.25_dp], 24, 1e-8_dp, few, &
        psi(:, :8), count, st)
    if (st /= 0) error stop 'modes'
    call gk_line_modes(t, s, ky(3), (0.0_dp, 0.3_dp), [0.8_dp, 0.25_dp], 96, 1e-8_dp, many, &
        psi, all, st)
    print '(a, 2i3, 12f8.4)', 'modes', count, all, many(:min(all, 6))
    call check('leading root of the region', abs(few(1) - w)/abs(w), 1e-7_dp)
    call check('the same by more nodes', abs(many(1) - w)/abs(w), 1e-7_dp)
    if (count < 2) error stop 'only one root'
    if (.not. ok) error stop 'FAIL'
contains
    function reference(k) result(om)
        !! Root of the flux tube on 32 points per turn, 32 v_par and 16 mu nodes
        real(dp), intent(in) :: k
        complex(dp) :: om(1)
        type(gk_tube_t) :: p
        p%dbdz = gk_eik_derivative(e%theta, e%bmag)
        p%z = e%theta; p%bmag = e%bmag; p%gradpar = e%gradpar(1)
        p%kperp2 = k**2*t%wave2; p%cv = k*t%curvature; p%gb = k*t%gradb
        p%omega_n = -k*s(1)%fprim; p%omega_t = -k*s(1)%tprim
        call gk_tube_eigen(p, 32, 16, (0.2_dp, 0.12_dp), om, psi(:, :1), st)
        if (st /= 0) error stop 'flux tube'
    end function reference

    subroutine check(name, value, limit)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, limit
        print '(a, t40, es10.2, a, es9.1)', name, value, '  limit', limit
        ok = ok .and. value <= limit
    end subroutine check
end program test_gk_line
