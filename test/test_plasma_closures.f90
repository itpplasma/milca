!> Derivatives of the closures in milca_plasma_closures against differences, products of their
!> adjoint against those of the tangent, and the maximum of the cooling curve. The law of
!> bremsstrahlung itself is compared with quantum electrodynamics by test_model_pairs.
program test_plasma_closures
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_plasma_closures, only: bremsstrahlung, bremsstrahlung_parts, cooling_two_power
    use milca_plasma_closure_leaves, only: bremsstrahlung_rate, bremsstrahlung_rate_jvp, &
        bremsstrahlung_rate_vjp, two_power_rate, two_power_rate_jvp, two_power_rate_vjp
    implicit none
    real(dp), parameter :: temperature(3) = [20.0_dp, 3.0e3_dp, 2.0e4_dp]
    real(dp) :: l, dl, part(2), dpart(2)
    integer :: k
    do k = 1, size(temperature)
        call check([temperature(k), 1.7_dp], [0.3_dp*temperature(k), -0.4_dp])
        call check([temperature(k), 3.0e-31_dp, 60.0_dp, 3.0_dp, 1.0_dp], &
            [0.3_dp*temperature(k), 2.0e-31_dp, -11.0_dp, 0.2_dp, 0.5_dp])
        call bremsstrahlung(temperature(k), 1.7_dp, l, dl)
        call bremsstrahlung_parts(temperature(k), part, dpart)
        if (abs(1.7_dp*part(1) + part(2) - l) > 1e-14_dp*l) error stop 'parts'
        if (abs(1.7_dp*dpart(1) + dpart(2) - dl) > 1e-14_dp*abs(dl)) error stop 'slopes of the parts'
    end do
    call cooling_two_power(60.0_dp, 3.0e-31_dp, 60.0_dp, 3.0_dp, 1.0_dp, l, dl)
    if (abs(l/3.0e-31_dp - 1) > 1e-14_dp .or. abs(dl)*60 > 1e-14_dp*l) error stop 'maximum'
    print '(a)', 'PASS plasma closures'
contains
    real(dp) function rate(x) result(y)
        real(dp), intent(in) :: x(:)
        if (size(x) == 2) then
            call bremsstrahlung_rate(x(1), x(2), y)
        else
            call two_power_rate(x(1), x(2), x(3), x(4), x(5), y)
        end if
    end function rate

    subroutine check(x, v)
        !! x: 2 arguments of bremsstrahlung or 5 of the cooling curve, v: direction
        real(dp), intent(in) :: x(:), v(:)
        real(dp), parameter :: h = 1.0e-3_dp
        real(dp) :: tangent, difference, g(size(x)), y
        y = rate(x)
        if (size(x) == 2) then
            call bremsstrahlung_rate_jvp(x(1), x(2), v(1), v(2), tangent)
            call bremsstrahlung_rate_vjp(x(1), x(2), 1/y, g(1), g(2))
        else
            call two_power_rate_jvp(x(1), x(2), x(3), x(4), x(5), v(1), v(2), v(3), v(4), v(5), &
                tangent)
            call two_power_rate_vjp(x(1), x(2), x(3), x(4), x(5), 1/y, g(1), g(2), g(3), g(4), g(5))
        end if
        difference = (8*(rate(x + h*v) - rate(x - h*v)) - (rate(x + 2*h*v) - rate(x - 2*h*v)))/(12*h)
        print '(a, i2, es10.2, 2es10.1)', 'arguments, T, tangent and adjoint ', size(x), x(1), &
            tangent/difference - 1, dot_product(g, v)*y/tangent - 1
        ! Fourth order h^4 f^(5)/30 with the logarithmic slopes of order 1 to 4, and rounding
        if (.not. abs(tangent/difference - 1) < 1e-9_dp) error stop 'tangent'
        if (.not. abs(dot_product(g, v)*y/tangent - 1) < 1e-12_dp) error stop 'adjoint'
    end subroutine check
end program test_plasma_closures
