program test_edge_background
    ! B1 background: floating sheath, Spitzer-Harm coefficient against the NRL
    ! numerical form, two-point balances and limits, torus field-line length
    ! over one poloidal turn in closed form, target power of the wall
    ! triangulation against the integrated upstream heat flux.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_species, only: elementary_charge_si, electron_mass_si
    use milca_edge_background
    use milca_edge_background_wall
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), ev = elementary_charge_si
    type(b1_t) :: b
    type(b1_tube_t) :: tube
    type(b1_state_t) :: st
    type(b1_wall_t) :: wall
    integer :: status
    real(dp) :: t_e, flux_e, flux_i, length, dtheta, phi_turn, kappa_nrl, x, w, p

    call b1_setup(b, status)
    call require(status == B1_OK, 'default slab accepted')

    ! Zero current: (1/4) n sqrt(8 T/(pi m_e)) exp(-phi) = n sqrt(2 T/m_i).
    t_e = 20*ev
    flux_e = sqrt(8*t_e/(pi*electron_mass_si))/4*exp(-b%phi_sheath)
    flux_i = sqrt(2*t_e/b%m_i)
    call close(flux_e, flux_i, 1e-13_dp, 'floating sheath carries no current')
    call close(b%gamma, b%gamma_i + b%gamma_e, 1e-15_dp, 'gamma = gamma_i + gamma_e')
    ! NRL: tau_e = 3.44e5 T_eV^(3/2)/(n_cm3 lnL) s and kappa = 3.2 n T tau_e/m_e
    ! give kappa0 = 3.2*3.44e11 e^2/(m_e lnL) per eV^(7/2), three digits.
    kappa_nrl = 3.2_dp*3.44e11_dp*ev**2/(electron_mass_si*b%lnlambda)
    call close(b%kappa0*ev**3.5_dp, kappa_nrl, 3e-3_dp, 'Spitzer-Harm kappa0 (NRL)')

    ! Two-point balances, then the conduction- and sheath-limited limits.
    call b1_tube(b, 0.0_dp, b%half_length, tube, status)
    call require(status == B1_OK, 'two-point root found')
    call balances(tube)
    call b1_tube(b, 0.0_dp, 1e3_dp, tube, status)
    call balances(tube)
    call close(tube%t_u, (3.5_dp*tube%q*1e3_dp/b%kappa0)**(2.0_dp/7), &
        2*(tube%t_t/tube%t_u)**3.5_dp, 'conduction limit T_t << T_u')
    b%n_sep = 1e17_dp
    call b1_tube(b, 0.0_dp, 0.1_dp, tube, status)
    call balances(tube)
    call close(tube%t_t, tube%t_u, 0.02_dp, 'sheath limit T_t -> T_u')
    b%n_sep = 1e19_dp

    ! Parallel profile ends: target state with Mach 1, upstream state at rest.
    call b1_chart_point(b, [0.0_dp, 0.0_dp, b%half_length], st, status)
    call close(st%t, st%tube%t_t, 1e-13_dp, 'target temperature')
    call close(st%n, st%tube%n_t, 1e-13_dp, 'target density')
    call close(st%u_par, sqrt(2*st%t/b%m_i), 1e-13_dp, 'Mach 1 along +b at z = +l')
    call close(st%phi*ev, b%phi_sheath*st%t, 1e-13_dp, 'sheath drop above the wall')
    call b1_chart_point(b, [0.0_dp, 0.0_dp, -b%half_length], st, status)
    call close(st%u_par, -sqrt(2*st%t/b%m_i), 1e-13_dp, 'Mach 1 along -b at z = -l')
    call b1_chart_point(b, [0.0_dp, 0.0_dp, 0.0_dp], st, status)
    call close(st%t, st%tube%t_u, 1e-13_dp, 'upstream temperature')
    call close(st%n, st%tube%n_u, 1e-13_dp, 'upstream density')
    call require(abs(st%u_par) < 1e-12_dp*sqrt(st%t/b%m_i), 'stagnation upstream')
    call require(st%phi*ev > b%phi_sheath*st%tube%t_t, 'potential rises upstream')

    ! Torus: over phi = 2 pi qs r0/sqrt(r0^2 - r^2) a field line advances
    ! theta by 2 pi and has the length 2 pi qs r0 sqrt(1 + (r/(qs r0))^2).
    b%geometry = B1_TORUS
    call b1_setup(b, status)
    call require(status == B1_OK, 'torus accepted')
    phi_turn = 2*pi*b%qs*b%r0/sqrt(b%r0**2 - 0.55_dp**2)
    call b1_line(b, 0.55_dp, 0.3_dp, phi_turn, length, dtheta)
    call close(dtheta, 2*pi, 1e-11_dp, 'one poloidal turn')
    call close(length, 2*pi*b%qs*b%r0*sqrt(1 + (0.55_dp/(b%qs*b%r0))**2), 1e-11_dp, &
        'field-line length of one poloidal turn')

    ! Target power per target against the integral of q(rho) over the target.
    b%geometry = B1_SLAB
    b%rho_lcfs = 0.01_dp
    b%r_wall = 0.06_dp
    call b1_setup(b, status)
    call b1_wall(b, 200, 4, wall, status)
    call require(status == B1_OK, 'slab wall loads')
    call check_wall(b%height*b%q_sep*(b%rho_lcfs + b%lambda_q*(1 - exp(-(b%r_wall - &
        b%rho_lcfs)/b%lambda_q))), b%height*b%r_wall, 1e-4_dp, 'slab')
    b%geometry = B1_CYLINDER
    call b1_setup(b, status)
    call b1_wall(b, 200, 256, wall, status)
    call require(status == B1_OK, 'cylinder wall loads')
    x = b%r_wall - b%rho_lcfs
    call check_wall(2*pi*b%q_sep*(b%rho_lcfs**2/2 + b%lambda_q*(b%rho_lcfs - b%r_wall* &
        exp(-x/b%lambda_q)) + b%lambda_q**2*(1 - exp(-x/b%lambda_q))), pi*b%r_wall**2, &
        3e-4_dp, 'cylinder')
    b%geometry = B1_TORUS
    b%rho_lcfs = 0.5_dp
    b%r_wall = 0.55_dp
    call b1_setup(b, status)
    call b1_wall(b, 50, 256, wall, status)
    call require(status == B1_OK, 'torus wall loads')
    p = 0
    block
        real(dp) :: xq(64), wq(64), r, n_u, q
        integer :: k
        call gauss_legendre(64, xq, wq)
        do k = 1, 64
            r = b%rho_lcfs + (b%r_wall - b%rho_lcfs)*(xq(k) + 1)/2
            call b1_upstream(b, r - b%rho_lcfs, n_u, q)
            w = wq(k)*(b%r_wall - b%rho_lcfs)/2
            p = p + w*2*pi*r*q/sqrt(1 + (r/(b%qs*b%r0))**2)
        end do
    end block
    call check_wall(p, pi*(b%r_wall**2 - b%rho_lcfs**2), 1e-3_dp, 'torus limiter')
    print '(a)', 'B1 background: sheath, two-point model, field lines and wall loads'

contains

    subroutine balances(tube)
        type(b1_tube_t), intent(in) :: tube
        ! relative to T_u^(7/2): the two terms cancel in the sheath limit
        call close(1 + (tube%t_u**3.5_dp - tube%t_t**3.5_dp - 3.5_dp*tube%q* &
            tube%half_length/b%kappa0)/tube%t_u**3.5_dp, 1.0_dp, 1e-13_dp, &
            'Spitzer-Harm conduction law')
        call close(tube%n_u*tube%t_u, 2*tube%n_t*tube%t_t, 1e-13_dp, 'pressure balance')
        call close(b%gamma*tube%n_t*tube%t_t*sqrt(2*tube%t_t/b%m_i), tube%q, 1e-13_dp, &
            'sheath heat transmission')
    end subroutine balances

    ! Midpoint rule over the cells and polygonal circles: tolerance rel.
    subroutine check_wall(power, area, rel, what)
        real(dp), intent(in) :: power, area, rel
        character(*), intent(in) :: what
        integer :: tag
        do tag = TARGET_LOW, TARGET_HIGH
            call close(sum(wall%q_total*wall%area, mask=wall%tag == tag), power, rel, &
                what//' target power')
            call close(sum(wall%area, mask=wall%tag == tag), area, rel, what//' target area')
        end do
        call close(sum(wall%q_ion + wall%q_electron), sum(wall%q_total), 1e-13_dp, &
            what//' ion and electron shares')
        call require(all(wall%q_total(pack([(tag, tag=1, size(wall%tag))], &
            wall%tag == SIDE_WALL)) == 0), what//' no load parallel to B')
    end subroutine check_wall

    subroutine close(a, c, rel, what)
        real(dp), intent(in) :: a, c, rel
        character(*), intent(in) :: what
        if (abs(a - c) > rel*abs(c)) then
            print '(a,2es24.16)', 'FAILED: '//what, a, c
            error stop 1
        end if
    end subroutine close

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require
end program test_edge_background
