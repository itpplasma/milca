module milca_gen_reactions
    ! Laws of fusion reactions that several generators use.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortsym_expr, only: expr_t, rat, sqrt, exp, operator(+), operator(-), operator(*), &
        operator(/), operator(**)
    implicit none
    private
    public :: dt_reactivity_law, ddn_reactivity_law, ddp_reactivity_law, dhe3_reactivity_law
contains
    function dt_reactivity_law(t, unit) result(sigv)
        !! D + T -> 4He + n in a Maxwellian of temperature t [keV], Bosch and Hale, Nucl. Fusion
        !! 32, 611 (1992), Table VII and Eqs. (12)-(14), for 0.2 to 100 keV within 0.25 %.
        !! unit = 9 gives cm^3/s, unit = 15 gives m^3/s.
        type(expr_t), intent(in) :: t
        integer, intent(in) :: unit
        type(expr_t) :: sigv, theta, xi
        theta = t/(1 - t*(d(151361, 7) + t*(d(460643, 8) - t*d(10675, 8))) &
            /(1 + t*(d(751886, 7) + t*(d(135, 4) + t*d(1366, 8)))))
        xi = (d(343827, 4)**2/(4*theta))**rat(1_int64, 3_int64)
        sigv = d(117302, 5 + unit)*theta*sqrt(xi/(1124656*t**3))*exp(-3*xi)
    end function dt_reactivity_law

    !> The other reactions of the same table: D + D -> 3He + n within 0.3 % and D + D -> T + p
    !! within 0.35 % for 0.2 to 100 keV, D + 3He -> 4He + p within 2.5 % for 0.5 to 190 keV
    function ddn_reactivity_law(t, unit) result(sigv)
        type(expr_t), intent(in) :: t
        integer, intent(in) :: unit
        type(expr_t) :: sigv
        sigv = law(t, t/(1 - t*d(585778, 8)/(1 + t*(d(768222, 8) - t*d(2964, 9)))), &
            d(313970, 4), 937814, d(543360, 8 + unit))
    end function ddn_reactivity_law

    function ddp_reactivity_law(t, unit) result(sigv)
        type(expr_t), intent(in) :: t
        integer, intent(in) :: unit
        type(expr_t) :: sigv
        sigv = law(t, t/(1 - t*d(341267, 8)/(1 + t*(d(199167, 8) + t*d(105060, 10)))), &
            d(313970, 4), 937814, d(565718, 8 + unit))
    end function ddp_reactivity_law

    function dhe3_reactivity_law(t, unit) result(sigv)
        type(expr_t), intent(in) :: t
        integer, intent(in) :: unit
        type(expr_t) :: sigv
        sigv = law(t, t/(1 - t*(d(641918, 8) - t*d(191080, 10)) &
            /(1 - t*(d(202896, 8) - t*d(135776, 9)))), &
            d(687508, 4), 1124572, d(551036, 6 + unit))
    end function dhe3_reactivity_law

    function law(t, theta, gamow, mass, c1) result(sigv)
        !! gamow in keV^(1/2), mass: reduced mass times c^2 in keV
        type(expr_t), intent(in) :: t, theta, gamow, c1
        integer, intent(in) :: mass
        type(expr_t) :: sigv, xi
        xi = (gamow**2/(4*theta))**rat(1_int64, 3_int64)
        sigv = c1*theta*sqrt(xi/(mass*t**3))*exp(-3*xi)
    end function law

    function d(digits, places) result(v)
        integer, intent(in) :: digits, places
        type(expr_t) :: v
        if (places > 18) then
            v = rat(int(digits, int64), 10_int64**18)/rat(10_int64**(places - 18), 1_int64)
        else
            v = rat(int(digits, int64), 10_int64**places)
        end if
    end function d
end module milca_gen_reactions
