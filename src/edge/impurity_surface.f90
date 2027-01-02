!> Wall interaction of impurities (docs/edge-impurities.md): emission
!> distributions, impact energy, reflection and sputtering response of a
!> wall, and prompt return of ions born near a wall, with or without the
!> near-wall field of the magnetic pre-sheath (Stangeby 2000, Eqs.
!> 2.106-2.111, pp. 101-102; linear potential over L_MPS).
!>
!> Physically sputtered atoms follow dY/dE ~ E/(E + E_B)^3 on [0, E_max]
!> (Stangeby 2000, Eq. 3.12, p. 125), E_max = E_0 gamma (1 - gamma) - E_B
!> (Eq. 3.13), E_max = E_0 for self-sputtering (p. 125), and leave with a
!> cosine distribution in the polar angle (p. 124). Reflected atoms leave
!> with the mean energy E R_E/R_N (Krasheninnikov et al. 2020, Eq. 3.1)
!> unless data give a distribution, in the same cosine distribution.
!>
!> Background ions reach a floating wall with the energy of a one-way
!> (flux-weighted) Maxwellian at T_i, x e^-x in x = E/T_i, plus the sheath
!> gain e|dphi|; the mean is 2 kT_i + e|dphi| (Stangeby 2000, p. 97). The
!> yield averaged over it, Y_eff = int x e^-x Y(T_i x + e|dphi|) dx, counts
!> the high-energy tail that dominates near threshold (p. 118, item (a)).
module milca_edge_impurity_surface
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t, rng_uniform
    use fortnum_quadrature, only: gauss_gen_laguerre
    use milca_edge_atomic_data, only: atomic_data_t, atomic_eval, ATOMIC_OK, &
        ATOMIC_FORM_BOHDANSKY, ATOMIC_FORM_YAMAMURA_TAWARA
    use milca_edge_impurity_leaves, only: thompson_energy, thompson_moments, sputter_kinematics, &
        impact_energy, gyro_displacement, flux_maxwell_energy, uniform_field_orbit, &
        flux_maxwell_tail_energy, cosine_direction
    implicit none
    private
    public :: imp_wall_t, wall_response, sample_thompson, sample_cosine, emission_energy_max, &
        prompt_return, prompt_orbit, yield_threshold, flux_maxwell_yield, sample_flux_maxwell_tail

    ! Gauss-Laguerre nodes per moment of the flux-weighted Maxwellian
    integer, parameter :: n_laguerre = 48

    integer, parameter, public :: WALL_DATA_NONE = 0, WALL_DATA_CONSTANT = 1, WALL_DATA_SET = 2

    !> Response of one wall material to the impurity: particle and energy
    !> reflection and the yield of sputtering by impurity impact, each none,
    !> a constant or an atomic dataset; surface binding energy E_B (eV) and
    !> masses (amu) of impurity and wall atoms.
    type :: imp_wall_t
        integer :: reflection = WALL_DATA_NONE, yield = WALL_DATA_NONE
        real(dp) :: r_n = 0, r_e = 0, y = 0
        type(atomic_data_t) :: r_n_data, r_e_data, y_data
        real(dp) :: e_bind = 0, m_impurity = 1, m_wall = 1
        ! share of the reflected particles that leave as from a mirror, the
        ! others with a cosine distribution
        real(dp) :: mirror = 0
        ! the wall material is the impurity element (E_max = E_0)
        logical :: self = .true.
    end type
contains

    !> R_N, R_E and Y at impact energy e (eV); status /= 0 when a dataset
    !> rejects the query. angle [deg] to the normal is for tables of the
    !> reflection over energy and angle, which hold their values at their
    !> ends.
    subroutine wall_response(w, e, r_n, r_e, y, status, angle)
        type(imp_wall_t), intent(in) :: w
        real(dp), intent(in) :: e
        real(dp), intent(out) :: r_n, r_e, y
        integer, intent(out) :: status
        real(dp), intent(in), optional :: angle
        real(dp) :: d1, d2
        integer :: st
        status = 0
        r_n = 0; r_e = 0; y = 0
        select case (w%reflection)
        case (WALL_DATA_CONSTANT)
            r_n = w%r_n; r_e = w%r_e
        case (WALL_DATA_SET)
            call table(w%r_n_data, r_n)
            call table(w%r_e_data, r_e)
        end select
        select case (w%yield)
        case (WALL_DATA_CONSTANT)
            y = w%y
        case (WALL_DATA_SET)
            call atomic_eval(w%y_data, e, 0.0_dp, y, d1, d2, st)
            if (st /= ATOMIC_OK) status = st
        end select
    contains
        subroutine table(data, r)
            type(atomic_data_t), intent(in) :: data
            real(dp), intent(out) :: r
            real(dp) :: x(2)
            x = [e, 0.0_dp]
            if (data%second_dependent .and. present(angle)) then
                associate (p => data%provenance)
                    x = [min(max(e, p%x_range(1)), p%x_range(2)), &
                        min(max(angle, p%second_range(1)), p%second_range(2))]
                end associate
            end if
            call atomic_eval(data, x(1), x(2), r, d1, d2, st)
            if (st /= ATOMIC_OK) status = st
        end subroutine table
    end subroutine

    !> E_max of atoms sputtered by a projectile of mass m1 (amu) and energy
    !> e0 (eV) from a target of mass m2 and binding energy e_bind; e0 for
    !> self-sputtering.
    pure real(dp) function emission_energy_max(m1, m2, e_bind, e0, self) result(emax)
        real(dp), intent(in) :: m1, m2, e_bind, e0
        logical, intent(in) :: self
        real(dp) :: gam, eth
        if (self) then
            emax = e0
        else
            call sputter_kinematics(m1, m2, e_bind, e0, gam, eth, emax)
        end if
    end function

    !> Energy of one sputtered atom, inverse of the cumulative Thompson
    !> distribution on [0, emax].
    subroutine sample_thompson(g, emax, e_bind, e)
        type(rng_t), intent(inout) :: g
        real(dp), intent(in) :: emax, e_bind
        real(dp), intent(out) :: e
        real(dp) :: u
        call rng_uniform(g, u)
        call thompson_energy(u, emax, e_bind, e)
    end subroutine

    !> Threshold energy (eV) below which the yield dataset vanishes: E_th of
    !> the threshold fits, 0 for other data.
    pure real(dp) function yield_threshold(data) result(eth)
        type(atomic_data_t), intent(in) :: data
        select case (data%form)
        case (ATOMIC_FORM_BOHDANSKY)
            eth = data%bohdansky%eth
        case (ATOMIC_FORM_YAMAMURA_TAWARA)
            eth = data%yt%eth
        case default
            eth = 0
        end select
    end function

    !> Yield averaged over the flux-weighted Maxwellian impact energy at ti
    !> (eV) shifted by shift = e|dphi| (eV); x0 = max(0, (E_th - shift)/ti)
    !> is the reduced energy from which the yield can be nonzero, tail its
    !> survival (1 + x0) e^-x0. With x = x0 + y, int_x0^inf x e^-x Y dx =
    !> e^-x0 [x0 int e^-y Y dy + int y e^-y Y dy], by Gauss-Laguerre rules
    !> of weights e^-y and y e^-y. status /= 0 when the data reject a node.
    subroutine flux_maxwell_yield(data, ti, shift, y_eff, x0, tail, status)
        type(atomic_data_t), intent(in) :: data
        real(dp), intent(in) :: ti, shift
        real(dp), intent(out) :: y_eff, x0, tail
        integer, intent(out) :: status
        real(dp) :: y0(n_laguerre), w0(n_laguerre), y1(n_laguerre), w1(n_laguerre), y, d1, d2, &
            s0, s1, unused
        integer :: k, st
        call gauss_gen_laguerre(n_laguerre, 0.0_dp, y0, w0)
        call gauss_gen_laguerre(n_laguerre, 1.0_dp, y1, w1)
        x0 = max(0.0_dp, (yield_threshold(data) - shift)/ti)
        call flux_maxwell_energy(x0, unused, tail)
        status = 0
        s0 = 0; s1 = 0
        do k = 1, n_laguerre
            call atomic_eval(data, ti*(x0 + y0(k)) + shift, 0.0_dp, y, d1, d2, st)
            if (st /= ATOMIC_OK) status = st
            s0 = s0 + w0(k)*y
            call atomic_eval(data, ti*(x0 + y1(k)) + shift, 0.0_dp, y, d1, d2, st)
            if (st /= ATOMIC_OK) status = st
            s1 = s1 + w1(k)*y
        end do
        y_eff = exp(-x0)*(x0*s0 + s1)
    end subroutine

    !> Reduced energy x of the flux-weighted Maxwellian conditioned on x > x0:
    !> x = x0 + y with y ~ Exp(1) with probability x0/(x0 + 1), else
    !> y ~ Gamma(2) (the tail mixture proved in the generator).
    subroutine sample_flux_maxwell_tail(g, x0, x)
        type(rng_t), intent(inout) :: g
        real(dp), intent(in) :: x0
        real(dp), intent(out) :: x
        real(dp) :: u, u1, u2, x_exp, x_gamma, p_exp
        call rng_uniform(g, u)
        call rng_uniform(g, u1)
        u2 = 0
        call flux_maxwell_tail_energy(x0, u1, u2, x_exp, x_gamma, p_exp)
        if (u < p_exp) then
            x = x_exp
        else
            call rng_uniform(g, u2)
            call flux_maxwell_tail_energy(x0, u1, u2, x_exp, x_gamma, p_exp)
            x = x_gamma
        end if
    end subroutine

    !> Unit direction in the frame of the wall: d(3) along the normal into the
    !> plasma, cosine distribution in the polar angle (cos theta = sqrt(1 -
    !> u), so P(theta' < theta) = sin^2 theta), uniform azimuth.
    subroutine sample_cosine(g, d)
        type(rng_t), intent(inout) :: g
        real(dp), intent(out) :: d(3)
        real(dp) :: u, u2
        call rng_uniform(g, u)
        call rng_uniform(g, u2)
        call cosine_direction(u, u2, d(1), d(2), d(3))
    end subroutine

    !> Prompt return of an ion born at height h > 0 above a wall with B
    !> parallel to the wall and no electric field (B along e_z of the frame,
    !> wall normal along e_y). The ion of velocity v (m/s) and gyrofrequency
    !> omega (signed, rad/s) returns iff its orbit reaches y = 0 within one
    !> gyration; t_return is the first such time.
    subroutine prompt_return(h, v, omega, returns, t_return)
        real(dp), intent(in) :: h, v(3), omega
        logical, intent(out) :: returns
        real(dp), intent(out) :: t_return
        real(dp), parameter :: two_pi = 8*atan(1.0_dp)
        integer, parameter :: nscan = 256
        real(dp) :: period, ta, tb, ya, yb, tm, ym, dx
        integer :: k, it
        returns = .false.
        t_return = 0
        period = two_pi/abs(omega)
        ! The orbit is a circle about y = h - v_x/omega of radius
        ! v_perp/|omega| (gyro_displacement); it reaches the wall iff its
        ! lowest point does. The scan then locates the first contact.
        if (h - v(1)/omega - sqrt(v(1)**2 + v(2)**2)/abs(omega) > 0) return
        returns = .true.
        t_return = period/2
        ta = 0; ya = h
        do k = 1, nscan
            tb = period*k/nscan
            call gyro_displacement(tb, v(1), v(2), omega, dx, yb)
            yb = h + yb
            if (yb <= 0) then
                do it = 1, 60
                    tm = (ta + tb)/2
                    call gyro_displacement(tm, v(1), v(2), omega, dx, ym)
                    ym = h + ym
                    if (ym <= 0) then
                        tb = tm
                    else
                        ta = tm
                    end if
                end do
                t_return = tb
                return
            end if
            ta = tb; ya = yb
        end do
    end subroutine

    !> Prompt return of an ion born at height h > 0 above a wall in a uniform
    !> field B along e_3 of the frame (e_1, e_2, e_3), with the wall normal
    !> n = n1 e_1 + n3 e_3 (into the plasma, n1 >= 0) and, for 0 <= y <
    !> width, a uniform acceleration a0 >= 0 towards the wall (the
    !> pre-sheath field times Z e/m_z), none beyond. The ion of velocity v
    !> (frame components, m/s) and gyrofrequency omega (signed, rad/s)
    !> returns iff its orbit reaches y = 0 within one gyration; t_return is
    !> the first such time, u the velocity and d the displacement there.
    !> The orbit is exact in each region (uniform_field_orbit); crossings of
    !> y = width and y = 0 are found by a scan of nscan steps per gyration
    !> and bisection, so excursions shorter than a step can be missed.
    subroutine prompt_orbit(h, v, n1, n3, omega, a0, width, returns, t_return, u, d)
        real(dp), intent(in) :: h, v(3), n1, n3, omega, a0, width
        logical, intent(out) :: returns
        real(dp), intent(out) :: t_return, u(3), d(3)
        real(dp), parameter :: two_pi = 8*atan(1.0_dp)
        integer, parameter :: nscan = 512, nbisect = 60
        real(dp) :: period, ta, tb, tm, t0, x0(3), v0(3), xt(3), vt(3), acc(3), yb, ym
        logical :: inside, layer
        integer :: it
        returns = .false.
        t_return = 0; u = v; d = 0
        period = two_pi/abs(omega)
        layer = a0 > 0 .and. width > 0
        ! segment state: start time t0, position x0 and velocity v0
        t0 = 0; x0 = 0; v0 = v
        inside = layer .and. h < width
        call set_acc()
        ta = 0
        do while (ta < period)
            tb = min(ta + period/nscan, period)
            yb = height(tb)
            if (layer .and. (yb < width .neqv. inside)) then
                ! the orbit enters or leaves the layer in (ta, tb]
                do it = 1, nbisect
                    tm = (ta + tb)/2
                    ym = height(tm)
                    if ((ym < width) .eqv. inside) then
                        ta = tm
                    else
                        tb = tm
                    end if
                end do
                call state(tb, xt, vt)
                x0 = xt; v0 = vt; t0 = tb
                inside = .not. inside
                call set_acc()
                ta = tb
                cycle
            end if
            if (yb <= 0) then
                do it = 1, nbisect
                    tm = (ta + tb)/2
                    if (height(tm) <= 0) then
                        tb = tm
                    else
                        ta = tm
                    end if
                end do
                returns = .true.
                t_return = tb
                call state(tb, d, u)
                return
            end if
            ta = tb
        end do
    contains
        subroutine set_acc()
            acc = 0
            if (inside) acc = -a0*[n1, 0.0_dp, n3]
        end subroutine
        subroutine state(t, x, w)
            real(dp), intent(in) :: t
            real(dp), intent(out) :: x(3), w(3)
            call uniform_field_orbit(t - t0, v0(1), v0(2), v0(3), omega, acc(1), acc(3), &
                x(1), x(2), x(3), w(1), w(2), w(3))
            x = x0 + x
        end subroutine
        real(dp) function height(t) result(y)
            real(dp), intent(in) :: t
            real(dp) :: x(3), w(3)
            call state(t, x, w)
            y = h + n1*x(1) + n3*x(3)
        end function
    end subroutine prompt_orbit
end module milca_edge_impurity_surface
