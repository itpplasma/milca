!> Teaching discharge model: static limits of an ITER-like operating point and
!> three ramps that must end in a disruption of the expected kind, plus one
!> ramp that stays inside the limits and must survive.
program test_tokamak_discharge
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_tokamak_discharge
    implicit none
    integer, parameter :: maxrec = 6000
    real(dp) :: par(TD_NPAR), out(TD_NOUT), prof(TD_NX, TD_NPROF), ramp(TD_NRAMP)
    real(dp), allocatable :: ser(:,:), pro(:,:,:)
    integer :: rc, nrec

    allocate(ser(TD_NSER, maxrec), pro(TD_NX, TD_NPROF, maxrec))
    par = 0
    par(1:18) = [6.2_dp, 2.0_dp, 1.75_dp, 0.33_dp, 5.3_dp, 15.0_dp, 1.0_dp, &
        1.0_dp, 0.3_dp, 20.0_dp, 1.0_dp, 1.7_dp, 0.005_dp, 1.3_dp, 0.3_dp, &
        1.0_dp, 2.5_dp, 0.1_dp]
    call td_limits(par, out, prof, rc)
    if (rc /= 0) error stop 'limits status'
    print '(a,2f8.3,a,f6.3,a,2f7.3,a,2f7.3)', 'q0 q95', out(1:2), '  li', out(3), &
        '  betat% betaN', out(4:5), '  nG fGW', out(7:8)
    print '(a,4f9.2,a,f8.4)', 'W tau98 Pheat Paux', out(9), out(10), out(11), out(13), &
        '  chi0', out(40)
    print '(a,4es11.3)', 'kink dW m=1..4', out(17:20)
    print '(a,4f10.4)', '2/1 and 3/2: x_s, r_s Delta''', out(29:32)
    print '(a,3f9.3)', 'ballooning max ratio, x, betaN limit', out(33), out(34), out(36)
    if (abs(out(2) - 3.0_dp) > 0.15_dp) error stop 'ITER q95 near 3'
    if (abs(out(7) - 1.19_dp) > 0.02_dp) error stop 'Greenwald density'

    ! I = I_p (1 - (1 - x^2)^(nu+1)) with nu + 1 = q95/q0 has j(0) = I_p (nu+1)/(pi a^2 kappa), and
    ! the first cell reads it with the relative error nu x^2/2
    if (abs(prof(1, 4)/(15*out(2)/(acos(-1.0_dp)*2.0_dp**2*1.75_dp)) - 1) > 1.5_dp*(out(2) - 1)/2/64**2) &
        error stop 'current density on the axis'

    call check_resistivity(out(39))

    ! density ramp to twice the Greenwald density
    ramp = 0
    ramp(1:6) = [4.0_dp, 2.4_dp, -1.0_dp, 15.0_dp, 8.0_dp, 1.0_dp]
    call run('density ramp', [3, 4], 'n', 0.9_dp)
    call check_rounding()
    call check_steps(0.02_dp)
    ! heating ramp: beta limit
    ramp(1:6) = [3.0_dp, 1.0_dp, 400.0_dp, 15.0_dp, 6.0_dp, 1.0_dp]
    call run('power ramp', [-1, -1], ' ', 0.0_dp)
    ! current ramp: q95 -> below 2
    ramp(1:6) = [3.0_dp, 1.0_dp, -1.0_dp, 24.0_dp, 6.0_dp, 1.0_dp]
    call run('current ramp', [1, 2], 'q', 2.4_dp)
    call check_steps(0.04_dp)
    ! small density step inside the limits
    ramp(1:6) = [2.0_dp, 1.05_dp, -1.0_dp, 15.0_dp, 4.0_dp, 0.5_dp]
    call run('safe ramp', [-1, -1], ' ', 0.0_dp)
    print '(a)', 'PASS tokamak discharge'
contains
    !> Resistive time at 20 over that at 1 keV: T^(3/2) over the ratio of the Coulomb logarithms
    !> 24 - ln(sqrt(n [cm^-3])/T [eV]) of the NRL Plasma Formulary (2018), page 34.
    subroutine check_resistivity(hot)
        real(dp), intent(in) :: hot
        real(dp) :: cold(TD_NPAR), logarithm(2)
        cold = par
        cold(10) = 1
        call td_limits(cold, out, prof, rc)
        if (rc /= 0) error stop 'limits status'
        logarithm = 24 - log(sqrt(1e14_dp*prof(1, 2))/[20e3_dp, 1e3_dp])
        print '(a,f8.3,a,f8.3)', 'resistive time at 20 over 1 keV', hot/out(39), ' formulary', &
            20**1.5_dp*logarithm(2)/logarithm(1)
        if (abs(hot/out(39)/(20**1.5_dp*logarithm(2)/logarithm(1)) - 1) > 0.02_dp) error stop 'Coulomb logarithm'
    end subroutine

    !> A change of the inputs by a few units in the last place must not change the quench,
    !> where heating and radiation balance in the cold plasma. 1e-9 is far above the growth
    !> of rounding along the run and far below a step, 1e-6 to 1e-3 of the time.
    subroutine check_rounding()
        real(dp) :: t_end
        integer :: n
        t_end = ser(1, nrec)
        n = nrec
        call td_run(par*(1 + 4*epsilon(1.0_dp)), ramp, maxrec, nrec, ser, pro, rc)
        if (rc /= 0 .or. nrec /= n) error stop 'rounding changes the number of steps'
        if (abs(ser(1, nrec) - t_end) > 1e-9_dp*t_end) error stop 'rounding changes the quench'
    end subroutine

    !> Error of the length of the current quench from the time steps, against steps 50 times
    !> smaller. Steps 200 times smaller change the reference by less than 1 %.
    subroutine check_steps(error)
        real(dp), intent(in) :: error
        real(dp), allocatable :: fine(:,:), shape(:,:,:)
        real(dp) :: length(2)
        integer :: n
        allocate (fine(TD_NSER, 50*maxrec/6), shape(TD_NX, TD_NPROF, 50*maxrec/6))
        length(1) = quench(ser(:, :nrec))
        call td_run(par, [ramp(1:6), 50.0_dp, 0.0_dp], size(fine, 2), n, fine, shape, rc)
        if (rc /= 0) error stop 'run status'
        length(2) = quench(fine(:, :n))
        print '(a,2f8.2)', '  quench [ms], steps as used and 50 times smaller', 1e3_dp*length
        if (abs(length(1)/length(2) - 1) > error) error stop 'time steps change the quench'
    end subroutine

    pure real(dp) function quench(s)
        real(dp), intent(in) :: s(:,:)
        quench = s(1, size(s, 2)) - s(1, findloc(s(21, :) >= TD_THERMAL_QUENCH, .true., 1))
    end function

    !> causes: allowed quench causes, [-1,-1] when the discharge must survive;
    !> which = 'n': n/n_G before the quench above bound, 'q': q95 below bound.
    subroutine run(name, causes, which, bound)
        character(*), intent(in) :: name, which
        integer, intent(in) :: causes(2)
        real(dp), intent(in) :: bound
        integer :: k, kq, last
        call td_run(par, ramp, maxrec, nrec, ser, pro, rc)
        if (rc /= 0) error stop 'run status'
        kq = 0
        do k = 1, nrec
            if (ser(21,k) >= 3 .and. ser(21,k) <= 5 .and. kq == 0) kq = k
        end do
        last = nrec
        if (causes(1) < 0) then
            if (kq /= 0 .or. nint(ser(21,last)) /= TD_SURVIVED) error stop 'must survive'
        else
            if (kq < 2) error stop 'must disrupt'
            if (.not. any(nint(ser(22,last)) == causes)) error stop 'unexpected cause'
            if (which == 'n' .and. ser(6,kq-1) < bound) error stop 'density limit too low'
            if (which == 'q' .and. ser(9,kq-1) > bound) error stop 'q95 limit too high'
            ! Flux conservation raises I_p as li drops; a flat profile (low li)
            ! gives a small spike.
            if (maxval(ser(2,kq:last)) < 1.005_dp*ser(2,kq-1) .or. &
                maxval(ser(2,kq:last)) > 1.2_dp*ser(2,kq-1)) error stop 'current spike'
            if (nint(ser(21,last)) /= TD_TERMINATED) error stop 'must terminate'
        end if
        print '(a,a,i6,a,f9.5,a,i2,a,i2)', name, ': records', nrec, '  t_end', &
            ser(1,last), '  phase', nint(ser(21,last)), '  cause', nint(ser(22,last))
        if (kq > 0) then
            print '(a,f9.5,a,f6.3,a,f6.3,a,f6.2,a,f6.2,a,2f7.3)', '  TQ at t=', ser(1,kq), &
                ' fGW', ser(6,kq), ' betaN', ser(7,kq), ' q95', ser(9,kq), &
                ' Ip', ser(2,kq), ' w21,w32[m]', ser(13,kq), ser(14,kq)
            print '(a,f8.3,a,f9.5,a,f7.3)', '  max Ip after TQ [MA]', maxval(ser(2,kq:last)), &
                '  CQ end t', ser(1,last), '  Z end', ser(11,last)
        end if
        do k = 1, nrec, max(1, nrec/8)
            print '(4x,a,f9.5,a,f7.3,a,f7.3,a,f6.2,a,f6.3,a,f6.3,a,f6.2,a,i2)', 't', ser(1,k), &
                ' Ip', ser(2,k), ' T0', ser(3,k), ' W', ser(4,k), ' fGW', ser(6,k), &
                ' bN', ser(7,k), ' q95', ser(9,k), ' ph', nint(ser(21,k))
        end do
    end subroutine
end program
