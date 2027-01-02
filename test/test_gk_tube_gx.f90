!> Flux tube with kinetic ions and electrons, phi and A, against numbers of GX from the same initial state in a tiny box of the
!! Cyclone segment: 16 x 10 x 24 points, 16 x 8 velocities, m_e/m_i = 0.01, collisions, the same steps of RK4 in both.
!! Run 1 without the bracket to t = 4.005: response of the zonal modes and growth of the others. Run 2 with it from an amplitude
!! of 0.3 to t = 2.005: heat fluxes of ions and electrons, and the modes again. The potential is averaged over the line, where the mode that
!! alternates from point to point, whose derivative the codes define differently, drops out.
!! GX changes by less than 1e-3 from 8 to 16 perpendicular velocities. The reference has 16. Origin: benchmarks/gk4-electrons-gx/README.md.
!! usage: test_gk_tube_gx CBC24_EIK GX_TINY_BOX.csv
program test_gk_tube_gx
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_eik, only: gk_eik_t, gk_eik_read
    use milca_gk_tube_nonlinear, only: gk_nl_geometry_t, gk_nl_segment, gk_nl_random_state, gk_nl_heat_flux
    use milca_gk_tube_species, only: gk_plasma_t, gk_state_t, gk_plasma_init, gk_plasma_step, gk_plasma_energy
    implicit none
    integer, parameter :: nkx = 11, nky = 4
    real(dp), parameter :: dt = 0.005_dp
    type(gk_eik_t) :: e
    type(gk_nl_geometry_t) :: g
    character(512) :: path
    character(1) :: kind
    complex(dp) :: gx(nkx, nky, 2)
    real(dp) :: heat_gx(2, 2), t_gx(2), v(3)
    integer :: u, st, run, i, j, rows
    logical :: bad = .false.
    call get_command_argument(1, path)
    call gk_eik_read(trim(path), e, st)
    if (st /= 0) error stop 'eik'
    call gk_nl_segment(e, 1, size(e%theta) - 1, g)
    call get_command_argument(2, path)
    open (newunit=u, file=trim(path), status='old', action='read')
    rows = 0
    do
        read (u, '(a)', iostat=st) path
        if (st /= 0) exit
        if (path(1:1) == '#') cycle
        rows = rows + 1
        if (path(1:1) == 'q') then
            read (path, *) kind, run, v
            t_gx(run) = v(1); heat_gx(:, run) = v(2:3)
        else
            read (path, *) kind, run, j, i, v(1:2)
            gx(i, j, run) = cmplx(v(1), v(2), dp)
        end if
    end do
    close (u)
    if (rows /= 2*(nkx*nky + 1)) error stop 'reference'
    call compare(1, 1e-3_dp)
    call compare(2, 0.3_dp)
    if (bad) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains
    subroutine compare(run, amplitude)
        integer, intent(in) :: run
        real(dp), intent(in) :: amplitude
        type(gk_plasma_t) :: p
        type(gk_state_t) :: x(2), h(2)
        complex(dp) :: mean(nkx, nky)
        real(dp) :: energy, heat(2), particles, error(nky)
        integer :: n
        allocate (p%s(2))
        p%beta = 1e-3_dp
        p%s%charge = [1.0_dp, -1.0_dp]; p%s%mass = [1.0_dp, 0.01_dp]; p%s%density = 1; p%s%temperature = 1
        p%s%fprim = 0.8_dp; p%s%tprim = 2.49_dp; p%s%nu = [0.01_dp, 0.05_dp]
        p%s%nx = 16; p%s%ny = 10; p%s%nv = 16; p%s%nmu = 8; p%s%y0 = 10; p%s%jtwist = 5
        p%s%d_perp = 0.05_dp; p%s%nu_v = 1; p%s%p_v = 8; p%s%nu_v_kpar = .true.; p%s%par_fourier = .true.
        p%s%damp_ends = 0.01_dp; p%s%nonlinear = run == 2
        call gk_plasma_init(p, g, st)
        if (st /= 0) error stop 'gk_plasma_init'
        do n = 1, 2
            call gk_nl_random_state(p%s(n), amplitude, 1)
            x(n)%q = p%s(n)%q
        end do
        do n = 1, nint(t_gx(run)/dt)
            call gk_plasma_step(p, x, dt, dt)
        end do
        call gk_plasma_energy(p, x, h, energy, heat)
        do n = 1, 2
            heat(n) = gk_nl_heat_flux(p%s(n), particles)
        end do
        mean = sum(p%s(1)%phi, dim=1)/p%s(1)%nz
        do n = 1, nky
            error(n) = norm2(abs(mean(:, n) - gx(:, n, run)))/norm2(abs(gx(:, n, run)))
        end do
        heat = heat/heat_gx(:, run) - 1
        print '(a, i0, a, 4es9.1, a, 2es10.2)', 'run ', run, ': difference from GX, phi per k_y', error, '   heat flux of ions, electrons', heat
        if (any(.not. error < 5e-3_dp) .or. any(.not. abs(heat) < 2e-3_dp)) bad = .true.
    end subroutine compare
end program test_gk_tube_gx
