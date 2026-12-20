!> Strang splitting of GK1 with RKC collision substeps (rkc_stages) against
!! the unsplit RK4 run on Cyclone (cbc32, k_y rho = 0.3, n_v = 12, n_mu = 6):
!! (a) nu = 0.2: the frequency of the split run converges to the unsplit one
!!     with the second power of dt;
!! (b) nu = 25: RK4 on the whole operator needs dt < 0.002, the split run
!!     takes dt = 0.04, the collisionless step, with 8 RKC stages (4 are too
!!     few) and converges to the unsplit one again with the second power of dt.
!! usage: test_gk_tube_split CBC32_EIK
program test_gk_tube_split
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read, gk_eik_derivative
    use milca_gk_flux_tube, only: gk_tube_t, gk_tube_frequency
    implicit none
    real(dp), parameter :: ky = 0.3_dp
    type(gk_tube_t) :: p
    type(gk_eik_t) :: e
    character(512) :: path
    complex(dp) :: ref, w(3)
    real(dp) :: err(3), q(2)
    integer :: n, st, lev
    logical :: ok = .true.
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    n = 96
    p%dbdz = gk_eik_derivative(e%theta, e%bmag)
    p%dbdz = p%dbdz(1:n); p%z = e%theta(1:n); p%bmag = e%bmag(1:n)
    p%kperp2 = ky**2*e%gds2(1:n)/e%bmag(1:n)**2
    p%cv = ky*e%cvdrift(1:n)/2; p%gb = ky*e%gbdrift(1:n)/2
    p%gradpar = e%gradpar(1); p%omega_n = -ky*0.8_dp; p%omega_t = -ky*2.49_dp; p%tau_ie = 1

    ! (a)
    p%nu = 0.2_dp
    call gk_tube_frequency(p, 12, 6, 0.005_dp, 100.0_dp, ref, st)
    if (st /= 0) error stop 'unsplit'
    p%rkc_stages = 2
    do lev = 1, 3
        call gk_tube_frequency(p, 12, 6, 0.08_dp/2**lev, 100.0_dp, w(lev), st)
        if (st /= 0) error stop 'split'
        err(lev) = abs(w(lev) - ref)/abs(ref)
    end do
    q = log(err(:2)/err(2:))/log(2.0_dp)
    print '(a, 2es16.8)', 'nu = 0.2, unsplit, dt = 0.005 ', ref
    print '(a, 2es16.8)', 'nu = 0.2, split, dt = 0.01    ', w(3)
    print '(a, 3es10.2, a, 2f7.3)', 'relative difference at dt = 0.04, 0.02, 0.01', err, &
        '  orders', q
    call require(all(abs(q - 2) <= 0.1_dp), 'splitting order at nu = 0.2')

    ! (b)
    p%nu = 25
    p%rkc_stages = 0
    call gk_tube_frequency(p, 12, 6, 0.002_dp, 20.0_dp, w(1), st)
    call require(st == 2, 'unsplit RK4 refuses dt = 0.002 at nu = 25')
    call gk_tube_frequency(p, 12, 6, 0.0019_dp, 20.0_dp, ref, st)
    if (st /= 0) error stop 'unsplit, nu = 25'
    p%rkc_stages = 1
    call gk_tube_frequency(p, 12, 6, 0.04_dp, 20.0_dp, w(1), st)
    call require(st == 1, 'one RKC stage is refused')
    p%rkc_stages = 4
    call gk_tube_frequency(p, 12, 6, 0.04_dp, 20.0_dp, w(1), st)
    call require(st == 2, 'four RKC stages are refused at dt = 0.04')
    p%rkc_stages = 8
    do lev = 1, 2
        call gk_tube_frequency(p, 12, 6, 0.08_dp/2**lev, 20.0_dp, w(lev), st)
        if (st /= 0) error stop 'split, nu = 25'
        err(lev) = abs(w(lev) - ref)/abs(ref)
    end do
    q(1) = log(err(1)/err(2))/log(2.0_dp)
    print '(a, 2es16.8)', 'nu = 25, unsplit, dt = 0.0019       ', ref
    print '(a, 2es16.8)', 'nu = 25, split, dt = 0.04, 8 stages ', w(1)
    print '(a, 2es10.2, a, f7.3)', 'relative difference at dt = 0.04, 0.02', err(:2), '  order', q(1)
    call require(abs(q(1) - 2) <= 0.1_dp, 'splitting order at nu = 25')
    if (.not. ok) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
    subroutine require(cond, what)
        logical, intent(in) :: cond
        character(*), intent(in) :: what
        if (.not. cond) then
            print '(a)', 'FAIL: '//what
            ok = .false.
        end if
    end subroutine require
end program test_gk_tube_split
