module milca_hot_pressure
    !! Pressure of a species with different temperatures along and across the field, in addition
    !! to the isotropic pressure p of a nested equilibrium (docs/spline-fourier-map.md).
    !! The energy is W = int (e - p - h(s, e)) dV with e = B^2/(2 mu0) and the parallel pressure h.
    !! Its minimum balances the stress of p, h and p_perp = h - 2 e h_e with J x B.
    !! For the point energy w0 = J e of the vacuum field, tau = 1 - h_e and p* = (p + h - e h_e)/tau
    !!   dw   = tau (dw0 - p* dJ),
    !!   d2w  = tau (d2w0 - p* d2J) - (h_ee/J) q q,   q = dw0 - e dJ,
    !! so both follow from the leaves of the isotropic energy at the pressures p* and e.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use milca_hot_pressure_leaves, only: hot_pressure_above, hot_pressure_below
    use milca_spline_fourier_leaves, only: sf_point_energy, sf_point_gradient, sf_point_hessian, &
        sf_point_chip_gradient, sf_point_chip_hessian
    implicit none
    private
    public :: hot_pressure_t, hot_point_t, hot_point, hot_gradient, hot_hessian, hot_chip_hessian

    type :: hot_pressure_t
        !! Bi-Maxwellian particles with the parallel pressure profile(s) where B = critical_field.
        !> Ascending coefficients in the normalised toroidal flux s, in the units of p.
        real(dp), allocatable :: profile(:)
        real(dp) :: anisotropy = 1 !! T_perp/T_par
        real(dp) :: critical_field = 1 !! [T]
    contains
        procedure :: at => profile_at
        procedure :: parallel => parallel_pressure
        procedure :: valid
    end type hot_pressure_t

    type :: hot_point_t
        !! Energy density per dV and its composition at one point.
        real(dp) :: w, jac, e, tau, pressure, curvature
        real(dp) :: parallel, perpendicular !! of the hot species alone
    end type hot_point_t
contains
    pure logical function valid(self)
        class(hot_pressure_t), intent(in) :: self
        valid = .false.
        if (.not. allocated(self%profile)) return
        valid = size(self%profile) > 0 .and. all(ieee_is_finite(self%profile)) &
            .and. self%anisotropy > 0 .and. self%critical_field > 0 &
            .and. ieee_is_finite(self%anisotropy) .and. ieee_is_finite(self%critical_field)
    end function valid

    pure real(dp) function profile_at(self, s) result(p)
        class(hot_pressure_t), intent(in) :: self
        real(dp), intent(in) :: s
        integer :: k
        p = 0
        do k = size(self%profile), 1, -1
            p = p*s + self%profile(k)
        end do
    end function profile_at

    pure subroutine parallel_pressure(self, amplitude, e, mu0, h, he, hee, heee)
        !! amplitude = profile(s), and h with its derivatives in e = B^2/(2 mu0). The third one is
        !! infinite like (B_c - B)^(-1/2) next to B = B_c.
        class(hot_pressure_t), intent(in) :: self
        real(dp), intent(in) :: amplitude, e, mu0
        real(dp), intent(out) :: h, he, hee
        real(dp), intent(out), optional :: heee
        real(dp) :: b, third
        b = sqrt(2*mu0*e)/self%critical_field
        if (b >= 1) then
            call hot_pressure_above(self%anisotropy, b, e, h, he, hee, third)
        else
            call hot_pressure_below(self%anisotropy, b, sqrt(self%anisotropy*(1 - b)), e, h, he, hee, third)
        end if
        h = amplitude*h; he = amplitude*he; hee = amplitude*hee
        if (present(heee)) heee = amplitude*third
    end subroutine parallel_pressure

    pure type(hot_point_t) function hot_point(hot, amplitude, v, phip, chip, p, mu0) result(at)
        type(hot_pressure_t), intent(in) :: hot
        real(dp), intent(in) :: amplitude, v(10), phip, chip, p, mu0
        real(dp) :: w0, h, he, hee
        call sf_point_energy(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, 0.0_dp, mu0, w0, at%jac)
        ! A folded map is rejected by its Jacobian. Its energy only has to be a number.
        at%e = abs(w0/at%jac)
        call hot%parallel(amplitude, at%e, mu0, h, he, hee)
        at%w = w0 - (p + h)*at%jac
        at%tau = 1 - he
        at%pressure = (p + h - at%e*he)/at%tau
        at%curvature = hee/at%jac
        at%parallel = h
        at%perpendicular = h - 2*at%e*he
    end function hot_point

    pure subroutine hot_gradient(at, v, phip, chip, mu0, g, gc)
        !! Derivatives of w in v and in chip.
        type(hot_point_t), intent(in) :: at
        real(dp), intent(in) :: v(10), phip, chip, mu0
        real(dp), intent(out) :: g(10), gc
        call gradient(v, phip, chip, at%pressure, mu0, g)
        call sf_point_chip_gradient(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, 0.0_dp, mu0, gc)
        g = at%tau*g; gc = at%tau*gc
    end subroutine hot_gradient

    pure subroutine gradient(v, phip, chip, p, mu0, g)
        real(dp), intent(in) :: v(10), phip, chip, p, mu0
        real(dp), intent(out) :: g(10)
        real(dp) :: w, jac
        call sf_point_gradient(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, p, mu0, w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), g(9), g(10))
    end subroutine gradient

    pure subroutine hot_hessian(at, v, phip, chip, mu0, h)
        !! h(i + j(j - 1)/2) = d2w/dv_i dv_j, i <= j.
        type(hot_point_t), intent(in) :: at
        real(dp), intent(in) :: v(10), phip, chip, mu0
        real(dp), intent(out) :: h(55)
        real(dp) :: g(10), q(10), w, jac
        integer :: i, j
        call sf_point_hessian(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, at%pressure, mu0, w, jac, g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), &
            g(9), g(10), h(1), h(2), h(3), h(4), h(5), h(6), h(7), h(8), h(9), h(10), h(11), &
            h(12), h(13), h(14), h(15), h(16), h(17), h(18), h(19), h(20), h(21), h(22), &
            h(23), h(24), h(25), h(26), h(27), h(28), h(29), h(30), h(31), h(32), h(33), &
            h(34), h(35), h(36), h(37), h(38), h(39), h(40), h(41), h(42), h(43), h(44), &
            h(45), h(46), h(47), h(48), h(49), h(50), h(51), h(52), h(53), h(54), h(55))
        call gradient(v, phip, chip, at%e, mu0, q)
        do j = 1, 10
            do i = 1, j
                h(i + j*(j - 1)/2) = at%tau*h(i + j*(j - 1)/2) - at%curvature*q(i)*q(j)
            end do
        end do
    end subroutine hot_hessian

    pure subroutine hot_chip_hessian(at, v, phip, chip, mu0, c, cc)
        !! c = d2w/dchip dv and cc = d2w/dchip2. The Jacobian does not depend on chip.
        type(hot_point_t), intent(in) :: at
        real(dp), intent(in) :: v(10), phip, chip, mu0
        real(dp), intent(out) :: c(10), cc
        real(dp) :: q(10), gc
        call sf_point_chip_hessian(v(1), v(2), v(3), v(4), v(5), v(6), v(7), v(8), v(9), v(10), &
            phip, chip, 0.0_dp, mu0, gc, c(1), c(2), c(3), c(4), c(5), c(6), c(7), c(8), c(9), &
            c(10), cc)
        call gradient(v, phip, chip, at%e, mu0, q)
        c = at%tau*c - at%curvature*gc*q
        cc = at%tau*cc - at%curvature*gc**2
    end subroutine hot_chip_hessian
end module milca_hot_pressure
