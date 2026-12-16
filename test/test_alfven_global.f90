!> Global shear-Alfven modes: on a circular large-aspect-ratio file with flat
!! iota and constant B every radial mode of harmonic a has the continuum value
!! omega^2 = k_a^2 B0^2/(mu0 rho R0^2), and on the public tok02 tokamak the
!! shift-invert solve returns the eigenvalues of the dense pencil nearest its
!! target, with converged residuals.
program test_alfven_global
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, load_boozer_file, BOOZER_OK
    use milca_alfven_continuum, only: mu0, ALFVEN_OK
    use milca_alfven_global
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    real(dp), parameter :: r0 = 1e3_dp, a = 0.5_dp, b0 = 2.3_dp, rho = 3e-7_dp, iota = 0.37_dp
    integer :: failures = 0

    call flat_cylinder()
    if (command_argument_count() >= 1) call shift_invert_tokamak()
    if (failures > 0) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains

    subroutine flat_cylinder()
        type(boozer_file_t) :: bf
        type(alfven_global_t) :: sys
        real(dp), allocatable :: omega2(:)
        complex(dp), allocatable :: x(:, :)
        integer, parameter :: m(4) = [0, 1, 2, 3]
        real(dp) :: allowed(4)
        integer :: status, j

        call write_file('flat_cylinder.bc')
        call load_boozer_file('flat_cylinder.bc', bf, status)
        call check(status == BOOZER_OK, 'flat cylinder file')
        call alfven_global_assemble(bf, m, [1, 1, 1, 1], rho, 0.1_dp, 0.9_dp, 8, 2, 16, 1, &
            sys, status)
        call check(status == ALFVEN_OK, 'flat cylinder assembly')
        call alfven_global_dense(sys, omega2, x, status)
        call check(status == ALFVEN_OK, 'flat cylinder dense solve')
        allowed = (m*iota - 1)**2*b0**2/(mu0*rho*r0**2)
        do j = 1, size(omega2)
            call check(minval(abs(omega2(j) - allowed)) <= 1e-3_dp*maxval(allowed), &
                'every mode at a continuum value')
        end do
        do j = 1, size(m)
            call check(count(abs(omega2 - allowed(j)) <= 1e-3_dp*maxval(allowed)) >= 8, &
                'each harmonic carries its radial modes')
        end do
    end subroutine flat_cylinder

    subroutine shift_invert_tokamak()
        character(1024) :: path
        type(boozer_file_t) :: bf
        type(alfven_global_t) :: sys
        real(dp), allocatable :: all(:), near(:), residual(:)
        complex(dp), allocatable :: x(:, :), y(:, :)
        real(dp) :: target
        integer :: status, j, k

        call get_command_argument(1, path)
        call load_boozer_file(trim(path), bf, status)
        call check(status == BOOZER_OK, 'tok02 file')
        call alfven_global_assemble(bf, [0, 1, 2, 3, 4, 5], [1, 1, 1, 1, 1, 1], rho, 0.05_dp, &
            0.95_dp, 20, 2, 32, 1, sys, status)
        call check(status == ALFVEN_OK, 'tok02 assembly')
        call alfven_global_dense(sys, all, x, status)
        call check(status == ALFVEN_OK, 'tok02 dense solve')
        target = all(size(all)/3) + 0.37_dp*(all(size(all)/3 + 1) - all(size(all)/3))
        call alfven_global_target(sys, target, 6, 1e-9_dp, near, y, residual, status)
        call check(status == ALFVEN_OK, 'tok02 shift-invert converges')
        do j = 1, size(near)
            k = minloc(abs(all - near(j)), 1)
            call check(abs(all(k) - near(j)) <= 1e-8_dp*abs(all(k)), 'shift-invert equals dense')
        end do
        ! The six returned values are the six nearest the target.
        call check(maxval(abs(near - target)) <= minval(abs(all - target), &
            mask=[(minval(abs(near - all(j))) > 1e-8_dp*abs(all(j)), j=1, size(all))]), &
            'nearest to the target')
    end subroutine shift_invert_tokamak

    subroutine write_file(name)
        character(*), intent(in) :: name
        real(dp) :: s
        integer :: unit, k

        open (newunit=unit, file=name, status='replace', action='write')
        write (unit, '(a)') 'CC circular large-aspect-ratio test file, flat iota'
        write (unit, '(a)') ' m0b n0b nsurf nper flux/[Tm^2] a/[m] R/[m]'
        write (unit, '(a,es24.16,2es12.4)') ' 1 0 19 1 ', b0*pi*a**2, a, r0
        do k = 1, 19
            s = 0.05_dp*k
            write (unit, '(a)') ' s iota curr_pol/nper curr_tor pprime sqrt g(0,0)'
            write (unit, '(a)') ' [A] [A] dp/ds,[Pa] (dV/ds)/nper'
            write (unit, '(6es24.16)') s, iota, 2*pi*b0*r0/mu0, 0.0_dp, 0.0_dp, 0.0_dp
            write (unit, '(a)') ' m n r/[m] z/[m] (phib-phi)*nper/twopi bmn/[T]'
            write (unit, '(2i5,4es24.16)') 0, 0, r0, 0.0_dp, 0.0_dp, b0
            write (unit, '(2i5,4es24.16)') 1, 0, a*sqrt(s), a*sqrt(s), 0.0_dp, 0.0_dp
        end do
        close (unit)
    end subroutine write_file

    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            failures = failures + 1
            print '(2a)', 'FAIL: ', what
        end if
    end subroutine check
end program test_alfven_global
