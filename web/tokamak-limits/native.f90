!> Native side of check.mjs: reads discharges (20 parameters, 8 ramp values) until the end
!> of the input and writes the results of the same interface that the browser calls.
program tokamak_limits_native
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_tokamak_discharge, only: td_limits, td_run, TD_NX, TD_NPAR, TD_NOUT, TD_NSER, &
        TD_NPROF, TD_NRAMP
    implicit none
    integer, parameter :: maxrec = 6000
    real(dp) :: par(TD_NPAR), ramp(TD_NRAMP), out(TD_NOUT), prof(TD_NX, TD_NPROF)
    real(dp), allocatable :: series(:, :), profiles(:, :, :)
    integer :: status(2), nrec, io

    allocate (series(TD_NSER, maxrec), profiles(TD_NX, TD_NPROF, maxrec))
    do
        read (*, *, iostat=io) par, ramp
        if (io /= 0) exit
        call td_limits(par, out, prof, status(1))
        call td_run(par, ramp, maxrec, nrec, series, profiles, status(2))
        write (*, '(3(i0,1x))') status, nrec
        write (*, '(*(es24.16e3,1x))') out, prof
        write (*, '(*(es24.16e3,1x))') series(:, :nrec)
        write (*, '(*(es24.16e3,1x))') profiles(:, :, nrec)
    end do
end program tokamak_limits_native
