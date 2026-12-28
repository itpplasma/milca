!> Local tokamak equilibrium and collisions of kinetic electrons (docs/gyrokinetics.md).
!! (a) circular Cyclone case against the geometry file of GX, whose reference field is I/R0 and
!!     whose y is therefore B_unit R0/I larger;
!!     A torus of large aspect ratio against grad x.grad y = -(s theta - alpha sin theta) with
!!     alpha = -2 mu_0 q^2 R p'/B^2, and the drifts against the pressure gradient between them;
!! (b) pitch operator between trapped and passing particles: symmetric, conserves particles;
!! (c) leading modes against CGYRO at k_y rho = 0.3846, nu = 0.1, r = 0.5, R = 3, q = 2, s = 1, D,
!!     kinetic electrons: base case, density gradient 3, shift -0.125 and elongation 1.5, cases
!!     a_D, f_D, s_D and q_D of Dudding et al., https://zenodo.org/records/14505760 (CC BY 4.0).
!! usage: test_gk_miller CBC32_EIK
program test_gk_miller
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_miller, only: gk_miller_t, gk_miller_line
    use milca_gk_line
    implicit none
    complex(dp), parameter :: cgyro(4) = [(0.37596_dp, 0.30946_dp), (-0.0043644_dp, 0.44748_dp), &
        (0.33555_dp, 0.32593_dp), (0.34682_dp, 0.28081_dp)]
    real(dp), parameter :: ky = 0.384615384615_dp
    character(4), parameter :: name(4) = ['a_D ', 'f_D ', 's_D ', 'q_D ']
    type(gk_eik_t) :: e
    type(gk_miller_t) :: m(4)
    type(gk_line_t) :: t
    type(gk_species_t) :: s(2)
    real(dp), allocatable :: line(:, :), scaled(:, :), twist(:)
    complex(dp) :: w(4), top(4)
    complex(dp), allocatable :: phi(:, :)
    character(512) :: path
    real(dp) :: dl, unit
    integer :: n, st, k, count
    logical :: ok = .true.

    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    n = size(e%theta)
    allocate (line(8, n))
    ! The file includes both ends
    call gk_miller_line(gk_miller_t(r=0.5_dp, major=2.77778_dp, q=1.4_dp, shear=0.8_dp), &
        (e%theta(n) - e%theta(1))/(2*acos(-1.0_dp))*n/(n - 1), n, dl, line, unit)
    call check('step', dl, (e%theta(2) - e%theta(1))/e%gradpar(1), 1e-4_dp)
    call compare('B', line(1, :)*unit, e%bmag)
    call compare('|grad x|^2', line(2, :), e%grho**2)
    call compare('|grad y|^2', line(3, :)*unit**2, e%gds2)
    call compare('grad x.grad y', -line(4, :)*unit**2, e%gds21/e%shat)
    call compare('curvature drift', line(5, :), e%cvdrift/2)
    call compare('radial drift', -line(7, :), e%cvdrift0/2/e%shat)
    ! Aspect ratio 1000 and pressure of alpha = 0.6
    call gk_miller_line(gk_miller_t(r=0.5_dp, major=500.0_dp, q=1.4_dp, shear=0.8_dp, &
        pressure=0.6_dp/(2*1.4_dp**2*500)), 3.0_dp, n, dl, line, unit)
    twist = [((k - (n + 1)/2.0_dp)*dl/(1.4_dp*500), k=1, n)]
    twist = 0.8_dp*twist - 0.6_dp*sin(twist)
    call check('shear and pressure', 1 + maxval(abs(abs(line(4, :)) - abs(twist)))/maxval(abs(twist)), &
        1.0_dp, 5e-3_dp)
    call check('|grad y|^2', 1 + maxval(abs(line(3, :) - 1 - twist**2))/maxval(twist**2), 1.0_dp, &
        1e-2_dp)
    call check('drifts', 1 + maxval(abs((line(5, :) - line(6, :))*line(1, :)**2 &
        /(0.6_dp/(2*1.4_dp**2*500)) - 1)), 1.0_dp, 1e-2_dp)
    deallocate (line)

    ! From 3 to 7 turns the growth rate of f_D falls by 3 %, from 7 to 9 by 0.2 %
    n = 175
    allocate (line(8, n), phi(n, 4))
    m = gk_miller_t()
    m(3)%shift = -0.125_dp
    m(4)%kappa = 1.5_dp
    do k = 1, 4
        call gk_miller_line(m(k), 7.0_dp, n, dl, line, unit)
        t%dl = dl; t%bmag = line(1, :); t%wave2 = line(3, :)/line(1, :)**2
        t%curvature = line(5, :); t%gradb = line(6, :)
        call gk_line_setup(t, 14, 12, 10, 7)
        if (k == 1) then
            scaled = spread(t%mass, 2, size(t%mass))*t%pitch
            call check('symmetric', 1 + maxval(abs(scaled - transpose(scaled)))/maxval(abs(scaled)), &
                1.0_dp, 1e-13_dp)
            call check('conservation', 1 + maxval(abs(sum(scaled, 1)))/maxval(abs(scaled)), 1.0_dp, 1e-13_dp)
        end if
        s(1) = gk_species_t(fprim=1.0_dp, tprim=3.0_dp)
        if (k == 2) s(1)%fprim = 3
        s(2) = s(1)
        s(2)%charge = -1; s(2)%mass = 0.0002724486_dp; s(2)%nu = 0.1_dp
        call gk_line_modes(t, s, ky, (0.2_dp, 0.4_dp), [0.6_dp, 0.35_dp], 24, 1e-6_dp, top, phi, count, st)
        if (st /= 0 .or. count < 1) error stop 'modes'
        w(k) = top(1)
        print '(2a, 2f9.5, a, 2f9.5)', name(k), ' omega, gamma', w(k), '  CGYRO', cgyro(k)
        call check('growth rate', aimag(w(k)), aimag(cgyro(k)), 0.05_dp)
        call check('mode', abs(w(k) - cgyro(k)) + 1, 1.0_dp, 0.05_dp)
    end do
    if (.not. ok) error stop 'FAIL'
contains
    subroutine compare(what, a, b)
        character(*), intent(in) :: what
        real(dp), intent(in) :: a(:), b(:)
        call check(what, 1 + maxval(abs(a - b))/maxval(abs(b)), 1.0_dp, 1e-3_dp)
    end subroutine compare

    subroutine check(what, value, expected, limit)
        character(*), intent(in) :: what
        real(dp), intent(in) :: value, expected, limit
        print '(a, t24, es10.2, a, es9.1)', what, abs(value/expected - 1), '  limit', limit
        ok = ok .and. abs(value/expected - 1) <= limit
    end subroutine check
end program test_gk_miller
