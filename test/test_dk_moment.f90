!> Transport matrix from monoenergetic responses (docs/impurity-transport.md), deuterium with a
!! trace of tungsten:
!!   friction   collisional tungsten: flux of the friction with the diamagnetic and
!!              Pfirsch-Schlueter flows of the deuterium, D and the screening -1/2 per T'/T from the
!!              thermal force on a heavy ion;
!!   symmetry   in an axisymmetric and a helical field the electric field moves no particles and
!!              the sum of the charges that cross the surface is zero;
!!   onsager    n_a d_ab = n_b d_ba^T without symmetry at one temperature;
!!   electric   without symmetry the same field moves tungsten along Z e E_r;
!!   kinetic    against surface_transport with the full linearised operator;
!!   scaled     collisions scaled from pairs of charge 1 against the assembled operator.
program test_dk_moment
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_moment, only: moment_table_t, moment_table, moment_transport, MOMENT_OK, &
        moment_collisions_t, moment_collisions, moment_transport_scaled
    use milca_dk_surface, only: surface_transport, surface_fluxes, SURFACE_OK
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_make_grid, COLLOP_FULL
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), ev = 1.602176634e-19_dp, u = 1.66053906660e-27_dp
    real(dp), parameter :: eps0 = 8.8541878128e-12_dp, major = 6, iota = 0.8123_dp
    real(dp), parameter :: q = 1/iota, kappa = iota/major, lnl(2, 2) = 16
    real(dp), parameter :: psi_r = 2.7_dp !! d psi/dr [T m]
    type(collop_grid_t) :: grid
    type(moment_table_t) :: table
    type(collop_species_t) :: sp(2)
    real(dp), allocatable :: b(:, :), none(:)
    character(16) :: which
    integer :: st
    allocate (none(0))
    ! Tungsten slows down the deuterium that is as slow as itself, a uniform grid misses these
    call collop_make_grid(5.0_dp, 5, 5, grid, st, [0.0_dp, 0.2_dp, 0.7_dp, 1.6_dp, 3.0_dp, 5.0_dp])
    call get_command_argument(1, which)
    select case (which)
    case ('friction'); call friction()
    case ('symmetry'); call symmetry()
    case ('onsager'); call onsager()
    case ('electric'); call electric()
    case ('kinetic'); call kinetic()
    case ('scaled'); call scaled()
    case default; error stop 'unknown case'
    end select
contains
    subroutine surface(helicity, ripple, nt, nz)
        ! b = 1 - 0.15 cos(theta - helicity zeta) - ripple cos(theta - zeta) over one period
        integer, intent(in) :: helicity, nt, nz
        real(dp), intent(in) :: ripple
        integer :: i, j
        if (allocated(b)) deallocate (b)
        allocate (b(nt, nz))
        do j = 1, nz
            do i = 1, nt
                associate (t => 2*pi*(i - 1)/nt, z => 2*pi*(j - 1)/nz)
                    b(i, j) = 1 - 0.15_dp*cos(t - helicity*z) - ripple*cos(t - z)
                end associate
            end do
        end do
    end subroutine surface

    subroutine tabulate(nper, n_leg, drift)
        integer, intent(in) :: nper, n_leg
        logical, intent(in) :: drift
        integer :: k
        if (drift) then
            call moment_table(b, nper, q, 0.0_dp, kappa, n_leg, [(kappa*10**(-7 + k/6.0_dp), &
                k=0, 84)], [(kappa*10**(-4 + k/8.0_dp), k=0, 48)], table, st)
        else
            call moment_table(b, nper, q, 0.0_dp, kappa, n_leg, [(kappa*10**(-7 + k/6.0_dp), &
                k=0, 84)], none, table, st)
        end if
        if (st /= MOMENT_OK) error stop 'table'
    end subroutine tabulate

    subroutine plasma(temperature, density, charge)
        real(dp), intent(in) :: temperature, density, charge
        sp = [collop_species_t(2.014_dp*u, 1.0_dp, density, temperature*ev), &
            collop_species_t(183.84_dp*u, charge, 1.0e-6_dp*density, temperature*ev)]
    end subroutine plasma

    function speed(d, dln_n, dln_t, er) result(v)
        ! <Gamma . grad r>/n [m/s] for gradients in 1/m
        real(dp), intent(in) :: d(2, 2, 3, 3), dln_n(2), dln_t, er
        real(dp) :: v(2), energy(2), flow(2)
        integer :: status
        call surface_fluxes(d, q, 0.0_dp, sp, dln_n/psi_r, [dln_t, dln_t]/psi_r, -er/psi_r, &
            0.0_dp, v, energy, flow, status)
        if (status /= SURFACE_OK) error stop 'fluxes'
        v = v/sp%n/psi_r
    end function speed

    subroutine friction()
        real(dp) :: d(2, 2, 3, 3), across, drag, diffusion, v(2), mean
        real(dp), parameter :: charge = 40, geometric = 0.7_dp
        call surface(0, 0.0_dp, 31, 1)
        call tabulate(1, 40, .false.)
        call plasma(1000.0_dp, 1e21_dp, charge)
        call moment_transport(table, sp, lnl, grid, d, st, geometric=geometric)
        if (st /= MOMENT_OK) error stop 'transport'
        ! Drag m nu on a heavy ion at rest in light ions, D = drag T/(Z e)^2 times the squared
        ! length <(G q)^2 (g^2 + geometric)>/(B0 psi')^2 of the flow along and across the field
        drag = 4*sqrt(2*pi)/3*sp(1)%n*(charge*ev**2/(4*pi*eps0))**2*lnl(1, 1)*sqrt(sp(1)%m) &
            /sp(1)%t**1.5_dp
        mean = size(b)/sum(1/b**2)
        across = sum((1/b - b/mean)**2/b**2)/sum(1/b**2) + geometric
        diffusion = drag*sp(1)%t/(charge*ev)**2*(major*q)**2*across/psi_r**2
        v = speed(d, [0.0_dp, 1.0_dp], 0.0_dp, 0.0_dp)
        print '(a, 2es12.4)', 'D [m^2/s] and its limit ', -v(2), diffusion
        ! Corrections of the order m_i/m_z = 1.1 % and of the finite mean free path
        if (abs(-v(2)/diffusion - 1) > 0.02_dp) error stop 'diffusion'
        v = speed(d, [1.0_dp, 0.0_dp], 0.0_dp, 0.0_dp)
        print '(a, f8.4)', 'inward per density gradient of the ions over Z D ', &
            v(2)/(charge*diffusion)
        if (abs(v(2)/(charge*diffusion) - 1) > 0.02_dp) error stop 'density of the ions'
        v = speed(d, [0.0_dp, 0.0_dp], 1.0_dp, 0.0_dp)
        print '(a, f8.4)', 'the same per temperature gradient ', v(2)/(charge*diffusion)
        ! Order 1/Z from the own temperature gradient
        if (abs(v(2)/(charge*diffusion) + 0.5_dp) > 0.03_dp) error stop 'screening'
    end subroutine friction

    subroutine symmetry()
        real(dp) :: d(2, 2, 3, 3), v(2), w(2), scale
        integer :: k
        do k = 0, 1
            call surface(k, 0.0_dp, merge(25, 9, k == 0), merge(1, 9, k == 0))
            call tabulate(1, 30, .false.)
            call plasma(5000.0_dp, 1e20_dp, 45.0_dp)
            sp(2)%n = 1e-4_dp*sp(1)%n
            call moment_transport(table, sp, lnl, grid, d, st)
            v = speed(d, [-1.0_dp, 0.0_dp], -2.0_dp, 0.0_dp)
            w = speed(d, [0.0_dp, 0.0_dp], 0.0_dp, 1.0e4_dp)
            scale = sum(abs(sp%n*sp%z*v))
            print '(a, i2, 3es12.4)', 'helicity, speed of tungsten by gradients and by field, '// &
                'net charge ', k, v(2), w(2), sum(sp%n*sp%z*v)/scale
            if (abs(w(2)) > 1e-2_dp*abs(v(2))) error stop 'electric field'
            if (abs(sum(sp%n*sp%z*v)) > 1e-2_dp*scale) error stop 'net charge'
        end do
    end subroutine symmetry

    subroutine onsager()
        real(dp) :: d(2, 2, 3, 3), l(4, 4)
        integer :: a, c, i
        call surface(0, 0.05_dp, 9, 9)
        call tabulate(5, 20, .true.)
        call plasma(5000.0_dp, 1e20_dp, 45.0_dp)
        sp(2)%n = 1e-3_dp*sp(1)%n
        call moment_transport(table, sp, lnl, grid, d, st, electric_rate=2.0e3_dp)
        if (st /= MOMENT_OK) error stop 'transport'
        do a = 1, 2
            do c = 1, 2
                l(2*a - 1:2*a, 2*c - 1:2*c) = sp(a)%n*d(a, c, 1:2, 1:2)
            end do
        end do
        print '(a, es10.2)', 'asymmetry ', maxval([(abs(l(:, i) - l(i, :)) &
            /sqrt([(l(a, a), a=1, 4)]*l(i, i)), i=1, 4)])
        do i = 1, 4
            if (any(abs(l(:, i) - l(i, :)) > 1e-2_dp*sqrt([(l(a, a), a=1, 4)]*l(i, i)))) &
                error stop 'Onsager'
        end do
    end subroutine onsager

    subroutine electric()
        real(dp) :: d(2, 2, 3, 3), v(2)
        real(dp), parameter :: er = -1.0e4_dp
        call surface(0, 0.05_dp, 9, 9)
        call tabulate(5, 20, .true.)
        call plasma(5000.0_dp, 1e20_dp, 45.0_dp)
        call moment_transport(table, sp, lnl, grid, d, st, electric_rate=-er/psi_r)
        if (st /= MOMENT_OK) error stop 'transport'
        v = speed(d, [0.0_dp, 0.0_dp], 0.0_dp, er)
        print '(a, 2es12.4)', 'speeds in an inward field ', v
        if (.not. all(v < 0)) error stop 'direction'
        v = speed(d, [0.0_dp, 0.0_dp], 0.0_dp, -er)
        if (.not. all(v > 0)) error stop 'direction'
    end subroutine electric

    subroutine kinetic()
        real(dp) :: d(2, 2, 3, 3), f(2, 2, 3, 3), rate, ion(2), tungsten(2)
        integer :: k, its, nper
        do k = 1, 2
            nper = merge(1, 5, k == 1); rate = merge(0.0_dp, 2.0e3_dp, k == 1)
            if (k == 1) call surface(0, 0.0_dp, 21, 1)
            if (k == 2) call surface(0, 0.04_dp, 9, 9)
            call tabulate(nper, 20, k == 2)
            call plasma(1.0e4_dp, 1e20_dp, 55.0_dp)
            call moment_transport(table, sp, lnl, grid, d, st, electric_rate=rate)
            if (st /= MOMENT_OK) error stop 'transport'
            call surface_transport(b, nper, q, 0.0_dp, kappa, sp, lnl, grid, COLLOP_FULL, 20, f, &
                its, st, electric_rate=rate, drives=[.true., .true., .false.])
            if (st /= SURFACE_OK) error stop 'drift kinetics'
            ion = d(1, 1, 1, 1:2)/f(1, 1, 1, 1:2); tungsten = d(2, 1, 1, 1:2)/f(2, 1, 1, 1:2)
            print '(a, i2, 4f8.3)', 'ion and tungsten flux over drift kinetics ', k, &
                ion, tungsten
            ! Pitch-angle scattering alone in the degrees above 1, measured in the spec
            if (any(abs(ion - 1) > 0.05_dp)) error stop 'ions'
            if (any(abs(tungsten - 1) > 0.10_dp)) error stop 'tungsten'
        end do
    end subroutine kinetic

    subroutine scaled()
        type(moment_collisions_t) :: pairs
        real(dp) :: d(2, 2, 3, 3), f(2, 2, 3, 3), logs(2, 2)
        integer(8) :: t0, t1, hz
        call surface(0, 0.0_dp, 21, 1)
        call tabulate(1, 40, .false.)
        call plasma(3000.0_dp, 7e19_dp, 40.0_dp)
        sp(2)%n = 2e-3_dp*sp(1)%n
        logs = reshape([17, 14, 14, 9], [2, 2])
        call moment_collisions(sp%m, grid, pairs, st)
        if (st /= MOMENT_OK) error stop 'pairs'
        call system_clock(t0, hz)
        call moment_transport_scaled(table, pairs, sp, logs, d, st)
        call system_clock(t1)
        if (st /= MOMENT_OK) error stop 'scaled'
        call moment_transport(table, sp, logs, grid, f, st)
        print '(a, 2es10.2)', 'deviation, time [s] ', maxval(abs(d - f)/maxval(abs(f))), &
            (t1 - t0)/real(hz, dp)
        if (any(abs(d - f) > 1e-9_dp*abs(f) + 1e-14_dp*maxval(abs(f)))) error stop 'scaling'
    end subroutine scaled
end program test_dk_moment
