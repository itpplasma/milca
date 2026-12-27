!> Prescribed edge background B1 (docs/edge-background.md).
!>
!> Every open field line runs between two targets. Its upstream density and
!> conducted parallel heat flux decay exponentially with the distance rho
!> outside the last closed or reference flux surface, and the basic two-point
!> model with a floating sheath gives the target state. Along the line the
!> temperature follows Spitzer-Harm conduction, the Mach number falls
!> linearly from 1 at the target to 0 upstream, the density keeps the total
!> pressure, and the potential follows the electron force balance with the
!> thermal force above the sheath drop. Hydrogenic ions, T_e = T_i, n_e = n_i.
!>
!> Geometries (B along +b everywhere):
!> - slab: chart (x, y, z), B = b0 e_z, targets z = -/+ l, rho = x - x_lcfs;
!> - cylinder: chart (r, theta, z), B = b0 e_z, targets z = -/+ l,
!>   rho = r - r_lcfs;
!> - torus: chart (r, theta, phi) of a circular torus with constant safety
!>   factor, a poloidal limiter plate at phi = 0 for r_lcfs <= r <= r_wall,
!>   rho = r - r_lcfs; field lines with r < r_lcfs are closed and carry the
!>   upstream state of the tube at rho = 0 with the reference half length
!>   pi r0 sqrt(1 + (r_lcfs/(qs r0))^2).
!> Inside rho < 0 of slab and cylinder the upstream values are those at rho = 0.
module milca_edge_background
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_species, only: elementary_charge_si, electron_mass_si, coulomb_si
    use milca_edge_background_leaves, only: sheath_floating, spitzer_kappa0, &
        two_point_target, two_point_residual, two_point_flow, conduction_profile, torus_field, &
        torus_line
    implicit none
    private
    public :: b1_t, b1_tube_t, b1_state_t, b1_setup, b1_tube, b1_chart_point, &
        b1_position, b1_upstream, b1_line, b1_target_tube, b1_tube_point, spitzer_conductivity

    integer, parameter, public :: B1_SLAB = 1, B1_CYLINDER = 2, B1_TORUS = 3
    integer, parameter, public :: B1_OK = 0, B1_INVALID = 1, B1_NO_ROOT = 2
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    ! Gauss points of the potential integral and RK4 steps per 2 pi in phi;
    ! both integrands are smooth, so the defaults are converged to rounding.
    integer, parameter :: nquad = 24, nstep = 720

    type :: b1_t
        integer :: geometry = B1_SLAB
        ! Field strength [T]; slab and cylinder half length l [m]; torus
        ! major radius r0 [m] and safety factor qs; wall position r_wall [m]
        ! in the first chart coordinate (slab x, cylinder and torus r); slab
        ! extent in y [m].
        real(dp) :: b0 = 1, half_length = 10, r0 = 1, qs = 3, r_wall = 0.6_dp, &
            height = 1
        ! Last closed (torus) or reference (slab x, cylinder r) surface [m].
        real(dp) :: rho_lcfs = 0.5_dp
        ! Upstream density [m^-3] and parallel heat flux [W/m^2] at rho = 0,
        ! their decay lengths [m].
        real(dp) :: n_sep = 1e19_dp, q_sep = 1e8_dp, lambda_n = 0.02_dp, &
            lambda_q = 0.01_dp
        ! Ion mass [kg] and Coulomb logarithm of the conduction coefficient.
        real(dp) :: m_i = 3.3435837768e-27_dp, lnlambda = 12
        ! Derived by b1_setup: kappa0 [W m^-1 J^-7/2], sheath drop phi =
        ! e dphi/T_e, transmission coefficients for T_i = T_e.
        real(dp) :: kappa0 = 0, phi_sheath = 0, gamma = 0, gamma_e = 0, gamma_i = 0
    end type

    !> Two-point state of one flux tube (energies in J).
    type :: b1_tube_t
        real(dp) :: rho = 0, half_length = 0, n_u = 0, q = 0
        real(dp) :: t_u = 0, t_t = 0, n_t = 0
    end type

    !> Background at one point.
    type :: b1_state_t
        real(dp) :: x(3) = 0, b(3) = 0, n = 0, t = 0, u_par = 0, phi = 0
        ! Distance to the nearest target and half connection length [m];
        ! closed = .true. on closed field lines.
        real(dp) :: s_target = 0, half_length = 0
        logical :: closed = .false.
        type(b1_tube_t) :: tube
    end type
contains

    !> Parallel electron heat conductivity over T^(5/2) [W m^-1 eV^-7/2] at effective charge 1.
    elemental function spitzer_conductivity(lnlambda) result(kappa)
        real(dp), intent(in) :: lnlambda
        real(dp) :: kappa
        call spitzer_kappa0(lnlambda, elementary_charge_si, coulomb_si, electron_mass_si, kappa)
        kappa = kappa*elementary_charge_si**3.5_dp
    end function spitzer_conductivity

    subroutine b1_setup(b, status)
        type(b1_t), intent(inout) :: b
        integer, intent(out) :: status
        status = B1_INVALID
        if (b%geometry < B1_SLAB .or. b%geometry > B1_TORUS) return
        if (.not. (b%b0 > 0 .and. b%half_length > 0 .and. b%n_sep > 0 .and. &
            b%q_sep > 0 .and. b%lambda_n > 0 .and. b%lambda_q > 0 .and. b%m_i > 0 .and. &
            b%lnlambda > 0)) return
        if (.not. (b%r_wall > b%rho_lcfs .and. b%height > 0)) return
        if (b%geometry == B1_TORUS) then
            if (.not. (b%qs > 0 .and. b%rho_lcfs > 0 .and. b%r0 > b%r_wall)) return
        end if
        call spitzer_kappa0(b%lnlambda, elementary_charge_si, coulomb_si, electron_mass_si, &
            b%kappa0)
        call sheath_floating(electron_mass_si/b%m_i, 1.0_dp, b%phi_sheath, b%gamma_e, &
            b%gamma_i, b%gamma)
        status = B1_OK
    end subroutine b1_setup

    !> Upstream density and heat flux at rho.
    pure subroutine b1_upstream(b, rho, n_u, q)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: rho
        real(dp), intent(out) :: n_u, q
        n_u = b%n_sep*exp(-max(rho, 0.0_dp)/b%lambda_n)
        q = b%q_sep*exp(-max(rho, 0.0_dp)/b%lambda_q)
    end subroutine b1_upstream

    !> Two-point solution of the tube at rho with upstream-to-target length l:
    !> safeguarded Newton on the residual, increasing in T_u, bracketed by
    !> the conduction-limited value and the sheath-limited bound.
    subroutine b1_tube(b, rho, l, tube, status)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: rho, l
        type(b1_tube_t), intent(out) :: tube
        integer, intent(out) :: status
        real(dp) :: lo, hi, tu, res, drdtu, step
        integer :: it
        status = B1_NO_ROOT
        tube%rho = rho
        tube%half_length = l
        call b1_upstream(b, rho, tube%n_u, tube%q)
        ! res(lo) <= 0 at the conduction-only temperature; res(hi) > 0 once
        ! T_u^(7/2) exceeds twice the conduction term and T_t < T_u/2^(2/7).
        lo = (3.5_dp*tube%q*l/b%kappa0)**(2.0_dp/7)
        hi = lo
        do it = 1, 200
            call two_point_residual(hi, tube%n_u, tube%q, b%gamma, b%m_i, l, b%kappa0, res, &
                drdtu)
            if (res > 0) exit
            hi = 2*hi
        end do
        if (.not. res > 0) return
        tu = hi
        do it = 1, 200
            call two_point_residual(tu, tube%n_u, tube%q, b%gamma, b%m_i, l, b%kappa0, res, &
                drdtu)
            if (abs(res) < 4*epsilon(1.0_dp)) exit
            if (res > 0) then
                hi = tu
            else
                lo = tu
            end if
            if (hi - lo < 4*epsilon(1.0_dp)*hi) exit
            step = -res/drdtu
            if (drdtu > 0 .and. tu + step > lo .and. tu + step < hi) then
                tu = tu + step
            else
                tu = (lo + hi)/2
            end if
        end do
        tube%t_u = tu
        call two_point_target(tu, tube%n_u, tube%q, b%gamma, b%m_i, tube%t_t, tube%n_t)
        status = B1_OK
    end subroutine b1_tube

    !> Cartesian position of the chart point c.
    pure function b1_position(b, c) result(x)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: c(3)
        real(dp) :: x(3), bx, by, bz
        select case (b%geometry)
        case (B1_SLAB)
            x = c
        case (B1_CYLINDER)
            x = [c(1)*cos(c(2)), c(1)*sin(c(2)), c(3)]
        case default
            call torus_field(c(1), c(2), c(3), b%r0, b%b0, b%qs, x(1), x(2), x(3), bx, by, bz)
        end select
    end function b1_position

    !> Background at the chart point c (slab x, y, z; cylinder r, theta, z;
    !> torus r, theta, phi with 0 <= phi <= 2 pi).
    subroutine b1_chart_point(b, c, st, status)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: c(3)
        type(b1_state_t), intent(out) :: st
        integer, intent(out) :: status
        real(dp) :: s_ahead, s_behind, rho, l_ref, unused
        select case (b%geometry)
        case (B1_SLAB, B1_CYLINDER)
            st%x = b1_position(b, c)
            st%b = [0.0_dp, 0.0_dp, b%b0]
            s_ahead = b%half_length - c(3)
            s_behind = b%half_length + c(3)
            rho = c(1) - b%rho_lcfs
        case default
            call torus_field(c(1), c(2), c(3), b%r0, b%b0, b%qs, st%x(1), st%x(2), st%x(3), &
                st%b(1), st%b(2), st%b(3))
            rho = c(1) - b%rho_lcfs
            if (rho < 0) then
                l_ref = pi*b%r0*sqrt(1 + (b%rho_lcfs/(b%qs*b%r0))**2)
                call b1_tube(b, 0.0_dp, l_ref, st%tube, status)
                if (status /= B1_OK) return
                st%closed = .true.
                st%half_length = l_ref
                st%s_target = l_ref
                st%n = st%tube%n_u
                st%t = st%tube%t_u
                st%phi = potential(b, st%tube, l_ref)
                return
            end if
            call b1_line(b, c(1), c(2), 2*pi - c(3), s_ahead, unused)
            call b1_line(b, c(1), c(2), -c(3), s_behind, unused)
        end select
        call b1_tube_point(b, rho, s_ahead, s_behind, st, status)
    end subroutine b1_chart_point

    !> Density, temperature, flow along b and potential on the open tube at
    !> rho whose targets lie at the distances s_ahead along +b and s_behind
    !> along -b; position and field of st are left unchanged.
    subroutine b1_tube_point(b, rho, s_ahead, s_behind, st, status)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: rho, s_ahead, s_behind
        type(b1_state_t), intent(inout) :: st
        integer, intent(out) :: status
        st%closed = .false.
        st%half_length = (s_ahead + s_behind)/2
        st%s_target = min(s_ahead, s_behind)
        call b1_tube(b, rho, st%half_length, st%tube, status)
        if (status /= B1_OK) return
        call along(b, st%tube, st%s_target, st%t, st%n, st%u_par)
        if (s_behind < s_ahead) st%u_par = -st%u_par
        st%phi = potential(b, st%tube, st%s_target)
    end subroutine b1_tube_point

    !> Tube ending on the torus limiter at (r, theta): direction +1 for lines
    !> arriving along +b (traced back over -2 pi), -1 for lines leaving it.
    subroutine b1_target_tube(b, r, theta, direction, tube, status)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: r, theta
        integer, intent(in) :: direction
        type(b1_tube_t), intent(out) :: tube
        integer, intent(out) :: status
        real(dp) :: length, unused
        call b1_line(b, r, theta, -2*pi*direction, length, unused)
        call b1_tube(b, r - b%rho_lcfs, length/2, tube, status)
    end subroutine b1_target_tube

    !> Temperature, density and flow speed towards the target at distance s.
    subroutine along(b, tube, s, t, n, u)
        type(b1_t), intent(in) :: b
        type(b1_tube_t), intent(in) :: tube
        real(dp), intent(in) :: s
        real(dp), intent(out) :: t, n, u
        real(dp) :: mach, cs, dt_ds, unused
        call conduction_profile(s, tube%t_t, tube%q, b%kappa0, 1.0_dp, t, dt_ds)
        call two_point_flow(s, t, dt_ds, tube%half_length, tube%n_u, tube%t_u, b%m_i, mach, n, &
            cs, unused)
        u = mach*cs
    end subroutine along

    !> Potential [V] at distance s from the target, wall at 0 V: sheath drop
    !> plus the integrated electron force balance.
    function potential(b, tube, s) result(phi)
        type(b1_t), intent(in) :: b
        type(b1_tube_t), intent(in) :: tube
        real(dp), intent(in) :: s
        real(dp) :: phi, xq(nquad), wq(nquad), t, mach, n, cs, g, sk, dt_ds
        integer :: k
        call gauss_legendre(nquad, xq, wq)
        phi = b%phi_sheath*tube%t_t
        do k = 1, nquad
            sk = s*(xq(k) + 1)/2
            call conduction_profile(sk, tube%t_t, tube%q, b%kappa0, 1.0_dp, t, dt_ds)
            call two_point_flow(sk, t, dt_ds, tube%half_length, tube%n_u, tube%t_u, b%m_i, &
                mach, n, cs, g)
            phi = phi + wq(k)*s/2*g
        end do
        phi = phi/elementary_charge_si
    end function potential

    !> Field-line length and poloidal advance over the toroidal angle dphi
    !> (either sign) from (r, theta): RK4 in phi.
    subroutine b1_line(b, r, theta, dphi, length, dtheta)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: r, theta, dphi
        real(dp), intent(out) :: length, dtheta
        real(dp) :: h, th, k(2, 4)
        integer :: n, i
        n = max(1, ceiling(nstep*abs(dphi)/(2*pi)))
        h = dphi/n
        th = theta
        length = 0
        do i = 1, n
            call torus_line(r, th, b%r0, b%qs, k(1, 1), k(2, 1))
            call torus_line(r, th + h*k(1, 1)/2, b%r0, b%qs, k(1, 2), k(2, 2))
            call torus_line(r, th + h*k(1, 2)/2, b%r0, b%qs, k(1, 3), k(2, 3))
            call torus_line(r, th + h*k(1, 3), b%r0, b%qs, k(1, 4), k(2, 4))
            th = th + h*(k(1, 1) + 2*k(1, 2) + 2*k(1, 3) + k(1, 4))/6
            length = length + abs(h)*(k(2, 1) + 2*k(2, 2) + 2*k(2, 3) + k(2, 4))/6
        end do
        dtheta = th - theta
    end subroutine b1_line
end module milca_edge_background
