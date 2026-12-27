program test_model_budget
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_model_budget, only: model_budget_t, unknown_sigma
    implicit none
    logical :: failed = .false.

    call common_input()
    call feedback_loop()
    call reconstruction()
    call singular_loop()
    if (failed) error stop 1

contains

    subroutine check(name, value, expected, tolerance)
        character(*), intent(in) :: name
        real(dp), intent(in) :: value, expected, tolerance
        logical :: ok
        ok = abs(value - expected) <= tolerance
        print '(a, 2es22.14, l2)', name, value, expected, ok
        failed = failed .or. .not. ok
    end subroutine check

    subroutine common_input()
        ! y = x^2 z and w = y/x = x z: the error of x enters w once, not three times
        type(model_budget_t) :: b
        real(dp) :: power(4, 4)
        power = 0
        power(3, [1, 2]) = [2, 1]; power(4, [3, 1]) = [1, -1]
        call b%init(power, [0.2_dp, 0.05_dp, 0.0_dp, 0.0_dp])
        call check('product of powers', b%sigma(3), hypot(0.4_dp, 0.05_dp), 1e-15_dp)
        call check('common input', b%sigma(4), hypot(0.2_dp, 0.05_dp), 1e-15_dp)
    end subroutine common_input

    subroutine feedback_loop()
        ! Energy w = c p^0.31 with power p = 50 + 2 w^2, solved for c and c (1 + 1e-5)
        type(model_budget_t) :: b
        real(dp) :: power(3, 3), w, share, step
        step = 1e-5_dp
        w = energy(1.0_dp); share = 2*w**2/(50 + 2*w**2)
        power = 0
        power(2, [1, 3]) = [1.0_dp, 0.31_dp]; power(3, 2) = 2*share
        call b%init(power, [1.0_dp, 0.0_dp, 0.0_dp])
        call check('feedback loop', b%sigma(2), &
            log(energy(1 + step)/energy(1 - step))/log((1 + step)/(1 - step)), 1e-8_dp)
    end subroutine feedback_loop

    real(dp) function energy(c)
        real(dp), intent(in) :: c
        integer :: i
        energy = 1
        do i = 1, 400
            energy = c*(50 + 2*energy**2)**0.31_dp
        end do
    end function energy

    subroutine reconstruction()
        ! Two independent measurements of one quantity of unknown value combine to their
        ! weighted mean. A third quantity z = x y is then known from x and its own input y.
        type(model_budget_t) :: b
        real(dp) :: power(4, 4), expected
        power = 0
        power(2, 1) = 1; power(4, [1, 3]) = 1
        call b%init(power, [unknown_sigma, 0.0_dp, 0.1_dp, 0.0_dp])
        call b%measure(1, 0.3_dp)
        call b%measure(2, 0.4_dp)
        expected = 0.3_dp*0.4_dp/hypot(0.3_dp, 0.4_dp)
        call check('two measurements', b%sigma(1), expected, 1e-6_dp)
        call check('quantity from a reconstructed one', b%sigma(4), hypot(expected, 0.1_dp), 1e-6_dp)
        call b%measure(1, expected)
        call check('second measurement of the same', b%sigma(1), expected/sqrt(2.0_dp), 1e-6_dp)
        ! Measuring the product corrects both factors in proportion to their variances
        power = 0
        power(3, [1, 2]) = 1
        call b%init(power(:3, :3), [0.3_dp, 0.4_dp, 0.0_dp])
        call b%measure(3, 1e-6_dp)
        call check('factor from a measured product', b%sigma(1), expected, 1e-9_dp)
    end subroutine reconstruction

    subroutine singular_loop()
        type(model_budget_t) :: b
        call b%init(reshape([0.0_dp, 2.0_dp, 0.5_dp, 0.0_dp], [2, 2]), [0.1_dp, 0.1_dp])
        call check('loop without steady state', real(b%status, dp), 2.0_dp, 0.0_dp)
    end subroutine singular_loop
end program test_model_budget
