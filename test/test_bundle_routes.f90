program test_bundle_routes
    !! One plasma as two bundles, run and compared with the program milca_bundle: the G-EQDSK file of
    !! the example, and the output of nested_equilibrium for its surface at 99 % of the poloidal flux.
    !! Each model then reads another file through another chart. Differences must stay within the
    !! numerical errors that the two runs state themselves.
    !!
    !! Usage: test_bundle_routes PROGRAMS EXAMPLE
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_bundle
    use milca_bundle_results, only: results_t, results_read
    implicit none
    character(1024) :: programs, example
    character(:), allocatable :: message, program_
    type(bundle_t) :: bundle
    type(results_t) :: a, b
    logical :: failed = .false.
    real(dp) :: limit
    integer :: k, j, compared
    call get_command_argument(1, programs); call get_command_argument(2, example)
    program_ = 'routes/programs/milca_bundle'
    call shell('rm -rf routes && mkdir -p routes/second routes/programs')
    call shell('ln -s "'//trim(programs)//'/"* routes/programs/')
    call coarse_drift_kinetics()
    call shell(program_//' run "'//trim(example)//'" routes/a > routes/a.log')
    call results_read('routes/a', a, message)
    call stop_on(message)
    call bundle_read(trim(example), bundle, message)
    call stop_on(message)
    deallocate (bundle%gfile)
    bundle%equilibrium = 'wout_nested.nc'; bundle%format = 'wout'; bundle%cocos = 0
    bundle%rho_boundary = a%values(place(a, 'boundary in rho of the bundle'))%value
    call shell('cp routes/a/wout_nested.nc "'//trim(example)//'/'//trim(bundle%coils)//'" routes/second')
    call bundle_write('routes/second/bundle.nml', bundle, message)
    call stop_on(message)
    call shell(program_//' run routes/second routes/b > routes/b.log')
    call shell(program_//' compare routes/a routes/b > routes/compare.md')
    call results_read('routes/b', b, message)
    call stop_on(message)
    compared = 0
    do k = 1, size(a%values)
        associate (u => a%values(k))
            ! These read the same file in both runs
            if (u%model == 'mhd_stability' .or. u%model == 'neoclassical_surfaces') cycle
            if (.not. abs(u%value) > 0 .or. u%numerical < 0) cycle
            j = place(b, trim(u%name), u%model, u%item)
            associate (v => b%values(j))
                limit = u%numerical + v%numerical
                print '(a16, a12, a24, 2es13.5, 2es10.2)', u%model, u%item, u%name, u%value, v%value, &
                    v%value/u%value - 1, limit/abs(u%value)
                failed = failed .or. .not. abs(u%value - v%value) <= limit
            end associate
            compared = compared + 1
        end associate
    end do
    print '(i0, a)', compared, ' quantities compared'
    failed = failed .or. compared < 20
    call profiles()
    if (failed) error stop 1
contains
    subroutine coarse_drift_kinetics()
        !! The drift-kinetic equation takes 10 minutes for each run at its own resolution and reads the
        !! same file in both, so that its results are not compared. A few polynomials test its input
        integer :: io
        call shell('rm routes/programs/neoclassical_surfaces')
        open (newunit=io, file='routes/programs/neoclassical_surfaces', status='new', action='write')
        write (io, '(a)') '#!/bin/sh', "sed 's/legendre = .*/legendre = 16/; s/ntheta = .*/ntheta = 9/' " &
            //'"$1" > coarse.nml', 'exec "'//trim(programs)//'/neoclassical_surfaces" coarse.nml'
        close (io)
        call shell('chmod +x routes/programs/neoclassical_surfaces')
    end subroutine coarse_drift_kinetics

    subroutine profiles()
        !! The sums of these profiles have numerical errors of 3e-3 to 4e-3, which both runs share
        !! in part, so that a third of it is the limit
        real(dp) :: change
        integer :: m
        compared = 0
        do k = 1, size(a%curves)
            associate (u => a%curves(k))
                do m = 1, size(b%curves)
                    associate (v => b%curves(m))
                        if (v%name /= u%name .or. v%model /= u%model .or. v%item /= u%item) cycle
                        change = norm2(v%y - u%y)/norm2(u%y)
                        print '(a16, a34, 2es10.2)', u%model, u%name, change, 1.0e-3_dp
                        failed = failed .or. .not. change <= 1.0e-3_dp
                        compared = compared + 1
                    end associate
                end do
            end associate
        end do
        print '(i0, a)', compared, ' profiles compared'
        failed = failed .or. compared < 12
    end subroutine profiles

    integer function place(r, name, model, item) result(at)
        type(results_t), intent(in) :: r
        character(*), intent(in) :: name
        character(*), intent(in), optional :: model, item
        do at = 1, size(r%values)
            if (r%values(at)%name /= name) cycle
            if (.not. present(model)) return
            if (r%values(at)%model == model .and. r%values(at)%item == item) return
        end do
        call stop_on('no value of '//name)
    end function place

    subroutine shell(line)
        character(*), intent(in) :: line
        integer :: status
        call execute_command_line(line, exitstat=status)
        if (status /= 0) call stop_on('failed: '//line)
    end subroutine shell

    subroutine stop_on(text)
        character(*), intent(in) :: text
        if (text == '') return
        print '(a)', text
        error stop 1
    end subroutine stop_on
end program test_bundle_routes
