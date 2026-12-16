!> Shear-Alfven continuum: the cylinder limit omega = |m iota - n| v_A/R0 on a
!! circular large-aspect-ratio file, refusal of a grid that does not resolve
!! the harmonic differences, and on a stellarator-symmetric helical file the
!! complex spectrum on S and -S equal to the union of the cos and sin spectra
!! on S.
program test_alfven_continuum
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, BOOZER_OK
    use milca_alfven_continuum
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    real(dp), parameter :: r0 = 1e3_dp, a = 0.5_dp, b0 = 2.3_dp, rho = 3e-7_dp
    integer :: failures = 0

    call cylinder_limit()
    call coarse_grid()
    call parity_union()
    if (failures > 0) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains

    !> Circular surfaces r = a sqrt(s), constant B: |grad s| = 2 sqrt(s)/a,
    !> |sqrt g| = a^2 R/2, psi' = B0 a^2/2, so each harmonic decouples up to
    !> O(r/R0) and omega^2 = k^2 B0^2/(mu0 rho R0^2), k = m iota - n.
    subroutine cylinder_limit()
        type(boozer_file_t) :: bf
        type(boozer_surface_t) :: surf
        integer, parameter :: nh = 15
        integer :: m(nh), n(nh), dominant(nh), status, j
        real(dp) :: omega2(nh), expected(nh), iota

        call write_file('cylinder.bc')
        call load_boozer_file('cylinder.bc', bf, status)
        call check(status == BOOZER_OK, 'cylinder file loads')
        call boozer_surface(bf, 0.5_dp, surf, status)
        call check(status == BOOZER_OK, 'cylinder surface')
        m = [((j - 1)/3 - 2, j=1, nh)]
        n = [(mod(j - 1, 3) - 1, j=1, nh)]
        iota = surf%iota
        call alfven_continuum_surface(surf, m, n, rho, 16, 5, omega2, dominant, status)
        call check(status == ALFVEN_OK, 'cylinder solve')
        expected = (m*iota - n)**2*b0**2/(mu0*rho*r0**2)
        call sort(expected)
        do j = 1, nh
            call check(abs(omega2(j) - expected(j)) <= 1e-3_dp*maxval(expected), &
                'cylinder branch')
        end do
        do j = 1, nh
            call check(abs(omega2(j) - (m(dominant(j))*iota - n(dominant(j)))**2*b0**2 &
                /(mu0*rho*r0**2)) <= 1e-3_dp*maxval(expected), 'dominant harmonic')
        end do
    end subroutine cylinder_limit

    subroutine coarse_grid()
        type(boozer_file_t) :: bf
        type(boozer_surface_t) :: surf
        integer :: dominant(3), status
        real(dp) :: omega2(3)

        call load_boozer_file('cylinder.bc', bf, status)
        call boozer_surface(bf, 0.5_dp, surf, status)
        call alfven_continuum_surface(surf, [0, 1, 4], [0, 0, 0], rho, 8, 1, omega2, &
            dominant, status)
        call check(status == ALFVEN_GRID, 'grid of 8 points refuses m differences of 4')
    end subroutine coarse_grid

    subroutine parity_union()
        type(boozer_file_t) :: bf
        type(boozer_surface_t) :: surf
        integer, parameter :: nh = 9
        integer :: m(nh), n(nh), dominant(2*nh), status, j
        real(dp) :: both(2*nh), union(2*nh)

        call write_file('helical.bc', 0.2_dp)
        call load_boozer_file('helical.bc', bf, status)
        call boozer_surface(bf, 0.5_dp, surf, status)
        ! m >= 0 and n = 1 +- 2 (field period 2), (0, -1) left out: -S holds (0, 1).
        m = [0, 1, 1, 2, 2, 3, 3, 4, 4]
        n = [1, 1, -1, 1, -1, 1, -1, 1, -1]
        call alfven_continuum_surface(surf, [m, -m], [n, -n], rho, 32, 16, both, dominant, &
            status)
        call check(status == ALFVEN_OK, 'complex solve on S and -S')
        call alfven_continuum_surface(surf, m, n, rho, 32, 16, union(:nh), dominant, status, 1)
        call check(status == ALFVEN_OK, 'cos solve')
        call alfven_continuum_surface(surf, m, n, rho, 32, 16, union(nh + 1:), dominant, &
            status, -1)
        call check(status == ALFVEN_OK, 'sin solve')
        call sort(union)
        do j = 1, 2*nh
            call check(abs(both(j) - union(j)) <= 1e-10_dp*maxval(both), 'parity union')
        end do
        ! The helical field must couple: the uncoupled values differ by 9e-4.
        union = [((m(j)*surf%iota - n(j))**2, j=1, nh), ((m(j)*surf%iota - n(j))**2, j=1, nh)] &
            *b0**2/(mu0*rho*r0**2)
        call sort(union)
        call check(maxval(abs(both - union)) > 1e-4_dp*maxval(both), 'helical coupling')
    end subroutine parity_union

    subroutine write_file(name, helical)
        character(*), intent(in) :: name
        real(dp), intent(in), optional :: helical
        real(dp) :: s
        integer :: unit, k

        open (newunit=unit, file=name, status='replace', action='write')
        write (unit, '(a)') 'CC circular large-aspect-ratio test file'
        write (unit, '(a)') ' m0b n0b nsurf nper flux/[Tm^2] a/[m] R/[m]'
        if (present(helical)) then
            write (unit, '(a,es24.16,2es12.4)') ' 2 1 9 2 ', b0*pi*a**2, a, r0
        else
            write (unit, '(a,es24.16,2es12.4)') ' 1 0 9 1 ', b0*pi*a**2, a, r0
        end if
        do k = 1, 9
            s = 0.1_dp*k
            write (unit, '(a)') ' s iota curr_pol/nper curr_tor pprime sqrt g(0,0)'
            write (unit, '(a)') ' [A] [A] dp/ds,[Pa] (dV/ds)/nper'
            write (unit, '(6es24.16)') s, 0.9_dp - 0.3_dp*s, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp
            write (unit, '(a)') ' m n r/[m] z/[m] (phib-phi)*nper/twopi bmn/[T]'
            write (unit, '(2i5,4es24.16)') 0, 0, r0, 0.0_dp, 0.0_dp, b0
            write (unit, '(2i5,4es24.16)') 1, 0, a*sqrt(s), a*sqrt(s), 0.0_dp, 0.0_dp
            if (present(helical)) write (unit, '(2i5,4es24.16)') 2, 1, 0.0_dp, 0.0_dp, &
                0.0_dp, helical*b0*s
        end do
        close (unit)
    end subroutine write_file

    subroutine sort(x)
        real(dp), intent(inout) :: x(:)
        integer :: i, j
        real(dp) :: t
        do i = 2, size(x)
            t = x(i)
            j = i - 1
            do while (j >= 1)
                if (x(j) <= t) exit
                x(j + 1) = x(j)
                j = j - 1
            end do
            x(j + 1) = t
        end do
    end subroutine sort

    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            failures = failures + 1
            print '(2a)', 'FAIL: ', what
        end if
    end subroutine check
end program test_alfven_continuum
