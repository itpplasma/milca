!> Interfaces from the field lines of the volume (docs/equilibrium-mrxmhd.md): without
!> current and pressure they are the equilibrium. The three regions solve their fields
!> separately, so the jump of B^2/2 across the interfaces checks the surfaces and their fluxes.
program test_mrx_traced_start
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_boundary, SF_OK
    use milca_mrx_equilibrium, only: mrx_equilibrium_t, mrx_eq_init, mrx_eq_solve, &
        mrx_eq_traced_start, MRX_EQ_OK
    implicit none
    integer, parameter :: nfp = 3, mpol = 6, ntor = 4, nelem = 5, degree = 4
    real(dp), parameter :: fraction(2) = [0.25_dp, 0.6_dp], none(3) = 0
    type(sf_map_t) :: map
    type(mrx_equilibrium_t) :: eq
    real(dp) :: edge(4, -ntor:ntor, 0:mpol), raxis(0:ntor), zaxis(0:ntor), first
    real(dp), allocatable :: x(:, :, :)
    integer :: status, iterations
    ! rotating ellipse around a helical axis with a triangular part
    edge = 0
    edge(1, 0, 0) = 5; edge(1, 1, 0) = 0.25_dp; edge(4, 1, 0) = -0.25_dp
    edge(1, 0, 1) = 1; edge(4, 0, 1) = 1.2_dp
    edge(1, 1, 1) = 0.25_dp; edge(4, 1, 1) = -0.25_dp
    edge(1, 0, 2) = 0.08_dp; edge(4, 0, 2) = -0.05_dp
    call sf_map_init(map, nfp, mpol, ntor, nelem, degree, 0, 0, 0, status)
    if (status == SF_OK) call sf_map_set_boundary(map, edge, ntor, status)
    if (status /= SF_OK) error stop 'boundary'
    allocate (x(map%nmode, 2, 3))
    x(:, :, 3) = map%y(map%nbasis, :, 1:2)
    raxis = 0; raxis(0) = 5; raxis(1) = 0.25_dp; zaxis = 0; zaxis(1) = 0.25_dp
    call mrx_eq_traced_start(nfp, mpol, ntor, nelem, degree, x(:, :, 3), raxis, zaxis, fraction, &
        x(:, :, :2), status)
    if (status /= MRX_EQ_OK) error stop 'traced start'
    call mrx_eq_init(eq, nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, none, none, &
        [0.25_dp, 0.35_dp, 0.4_dp], none, status, c_out=none, c_in=none, mint=4)
    if (status /= MRX_EQ_OK) error stop 'initial state'
    ! The tolerance is that of the start: only mu and the poloidal fluxes are solved.
    call mrx_eq_solve(eq, 1e-3_dp, 5, iterations, status)
    if (status /= MRX_EQ_OK .or. iterations > 0) error stop 'the traced surfaces are not in balance'
    first = eq%force
    call mrx_eq_solve(eq, 1e-10_dp, 6, iterations, status, verbose=.true.)
    print '(a,f9.5,a,f9.5)', 'magnetic axis R ', sum(raxis), ', centre of the edge ', 5.25_dp
    print '(a,2es10.3,a,i0)', 'pointwise force at the start and after Newton ', first, eq%force, &
        ', iterations ', iterations
    ! 2.4e-4 with this resolution, 7e-4 if the planes along the line confuse harmonics
    if (first > 4e-4_dp) error stop 'pointwise force of the traced surfaces'
    if (status /= MRX_EQ_OK .or. iterations > 3) error stop 'Newton from the traced surfaces'
    print '(a)', 'PASS traced start'
end program test_mrx_traced_start
