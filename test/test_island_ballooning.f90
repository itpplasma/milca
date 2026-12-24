!> Local ballooning limit along the lines of a field without global surfaces.
program test_island_ballooning
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use ideal_flux_charts, only: cylinder_t
    use milca_local_ballooning, only: ballooning_t, local_ballooning, field_line_ballooning
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), eps = 0.3_dp
    call sheared_pinch()
    call island_chain()
    print '(a)', 'PASS island ballooning'
contains
    !> Btheta = r, Bz = sqrt(1/4 + r^2), p' = -3 r against the flux-coordinate
    !> solver, which takes k from the chart instead of following it.
    subroutine sheared_pinch()
        type(cylinder_t) :: cyl
        type(ballooning_t) :: line, chart
        real(dp), parameter :: r0 = 3, turn = 4
        real(dp) :: r, bz
        integer :: i, ok
        cyl = cylinder_t(a=1.0_dp, r0=r0, profile=1)
        do i = 1, 3
            r = 0.3_dp*i; bz = sqrt(0.25_dp + r**2)
            call local_ballooning(cyl, r, 0.0_dp, 0.0_dp, turn, 400, 1.0_dp, chart, ok)
            if (ok /= 0) error stop 'chart'
            call field_line_ballooning(pinch, [r, 0.0_dp, 0.0_dp], [-3*r, 0.0_dp, 0.0_dp], &
                [0.0_dp, 1/r, -1/bz], turn*r0/bz, 400, line, ok)
            if (ok /= 0) error stop 'line'
            print '(a,f4.1,3es18.10)', 'pinch r, chart, line, balance', r, chart%gamma2, &
                line%gamma2, line%balance
            if (abs(line%gamma2 - chart%gamma2) > 1e-7_dp*abs(chart%gamma2) .or. &
                abs(line%balance - chart%gamma2) > 1e-7_dp*abs(chart%gamma2)) &
                error stop 'the line differs from the flux chart'
        end do
    end subroutine sheared_pinch

    subroutine pinch(x, b, db)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), db(3, 3)
        b = [-x(2), x(1), sqrt(0.25_dp + x(1)**2 + x(2)**2)]
        db = 0
        db(1, 2) = -1; db(2, 1) = 1
        db(3, 1:2) = x(1:2)/b(3)
    end subroutine pinch

    !> Exact equilibrium with islands, psi = log(cosh x + eps cos y) and
    !> p = (1 - eps^2)/2 exp(-2 psi), around the O-point x = 0, y = pi.
    !> The lines through x = 0 and through y = pi on one surface must give the
    !> same growth rate, and force balance ties the pressure gradient carried
    !> along the line to the curvature.
    subroutine island_chain()
        real(dp), parameter :: place(3) = [0.1_dp, 0.3_dp, 0.95_dp]
        type(ballooning_t) :: r(2)
        real(dp) :: y
        integer :: i
        do i = 1, 3
            y = pi*(1 - place(i))
            r(1) = on_line([0.0_dp, y, 0.0_dp])
            r(2) = on_line([acosh(1 + eps*(1 + cos(y))), pi, 0.0_dp])
            print '(a,f5.2,4es18.10)', 'island', place(i), r%gamma2, r%balance
            if (any(abs(r%balance - r%gamma2) > 1e-10_dp)) error stop 'island out of balance'
            if (any(r%gamma2 > 0 .neqv. place(i) < 0.5_dp)) error stop 'island: stability'
            if (i == 1 .and. abs(r(2)%gamma2 - r(1)%gamma2) > 1e-6_dp*r(1)%gamma2) &
                error stop 'the growth rate depends on the start of the line'
        end do
    end subroutine island_chain

    function on_line(x) result(r)
        real(dp), intent(in) :: x(3)
        type(ballooning_t) :: r
        real(dp) :: b(3), db(3, 3), w, g(3)
        integer :: ok
        call chain(x, b, db)
        w = cosh(x(1)) + eps*cos(x(2))
        g = [sinh(x(1)), -eps*sin(x(2)), 0.0_dp]/w
        call field_line_ballooning(chain, x, -(1 - eps**2)/w**2*g, &
            [b(2)*g(3) - b(3)*g(2), b(3)*g(1) - b(1)*g(3), b(1)*g(2) - b(2)*g(1)], &
            60.0_dp, 800, r, ok)
        if (ok /= 0) error stop 'island line'
    end function on_line

    subroutine chain(x, b, db)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: b(3), db(3, 3)
        real(dp) :: w, px, py
        w = cosh(x(1)) + eps*cos(x(2))
        px = sinh(x(1))/w; py = -eps*sin(x(2))/w
        b = [py, -px, 1.0_dp]
        db = 0
        db(1, 1) = -px*py; db(2, 2) = px*py
        db(1, 2) = -eps*cos(x(2))/w - py**2
        db(2, 1) = px**2 - cosh(x(1))/w
    end subroutine chain
end program test_island_ballooning
