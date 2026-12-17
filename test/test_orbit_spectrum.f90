!> Orbit spectrum of thin orbits (milca_orbit_spectrum) in two exact limits:
!! with constant B a passing orbit has v tau = 2 pi (G + iota I)/(|iota| B
!! sqrt(1 - eta B)) and dB_n/B = a (1 + 2 e^{i theta}) e^{i n phi} gives
!! H_mb/(m v^2/2) = (2 - eta B) a for mb = 0, twice that for mb = 1 and zero
!! otherwise; in
!! B = B0 (1 - eps cos theta) a deeply trapped orbit oscillates at
!! omega_b = v (iota B_min/G) sqrt(eta B0 eps/2), and its mb = 0 harmonic
!! tends to 3 (2 - eta B_min) a B0/B_min, dB_n at theta = 0 over B_min.
program test_orbit_spectrum
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_boozer_file, only: boozer_file_t, load_boozer_file, boozer_adopt_chart, BOOZER_OK
    use milca_orbit_spectrum
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), mu0 = 4e-7_dp*pi
    real(dp), parameter :: r0 = 3.0_dp, a = 0.5_dp, b0 = 2.0_dp, iota0 = 0.4_dp, amp = 1e-3_dp
    integer :: failures = 0

    call passing_constant_field()
    call deeply_trapped()
    if (failures > 0) error stop 'FAIL'
    print '(a)', 'All tests passed!'
contains

    subroutine passing_constant_field()
        type(boozer_file_t), target :: bf, pert
        type(spectrum_surface_t) :: surf
        real(dp) :: tau_hat, omega_hat, drift_hat, eta, g
        complex(dp) :: h(5)
        integer :: st, c
        call write_field('flat.bc', 0.0_dp)
        call write_perturbation('flat_pert.bc')
        call load(bf, pert, 'flat.bc', 'flat_pert.bc')
        ! The file's chart is left-handed: MILCA turns phi around, n -> -n.
        call spectrum_surface(bf, pert, -1, 0.5_dp, 16, surf, st)
        call check(st == SPECTRUM_OK, 'flat surface')
        if (st /= SPECTRUM_OK) return
        g = b0*r0
        eta = 0.3_dp/b0
        do c = SPECTRUM_CO, SPECTRUM_CTR
            call spectrum_orbit(surf, eta, c, [-2, -1, 0, 1, 2], tau_hat, omega_hat, drift_hat, &
                h, st)
            call check(st == SPECTRUM_OK, 'flat passing orbit')
            call check(abs(tau_hat - 2*pi*g/(iota0*b0*sqrt(1 - eta*b0))) <= 1e-10_dp*tau_hat, &
                'flat transit time')
            call check(abs(abs(omega_hat) - 2*pi/tau_hat) <= 1e-12_dp*abs(omega_hat), &
                'flat transit frequency')
            call check(abs(h(3) - (2 - eta*b0)*amp) <= 1e-10_dp*amp, 'flat mb = 0 harmonic')
            call check(abs(h(4) - 2*(2 - eta*b0)*amp) <= 1e-10_dp*amp, 'flat mb = 1 harmonic')
            call check(maxval(abs(h([1, 2, 5]))) <= 1e-10_dp*amp, 'flat other harmonics')
        end do
    end subroutine passing_constant_field

    subroutine deeply_trapped()
        type(boozer_file_t), target :: bf, pert
        type(spectrum_surface_t) :: surf
        real(dp), parameter :: eps = 0.1_dp
        real(dp) :: tau_hat, omega_hat, drift_hat, eta, b_min, want, x, want_h
        complex(dp) :: h(1)
        integer :: st, k
        real(dp) :: err(2)
        call write_field('ripple.bc', eps)
        call write_perturbation('ripple_pert.bc')
        call load(bf, pert, 'ripple.bc', 'ripple_pert.bc')
        ! The file's chart is left-handed: MILCA turns phi around, n -> -n.
        call spectrum_surface(bf, pert, -1, 0.5_dp, 16, surf, st)
        call check(st == SPECTRUM_OK, 'ripple surface')
        if (st /= SPECTRUM_OK) return
        b_min = b0*(1 - eps)
        call check(abs(surf%b_min - b_min) <= 1e-12_dp*b0, 'ripple B_min')
        want = (iota0*b_min/(b0*r0))*sqrt(b0*eps/(2*b_min))
        ! The relative corrections are O(bounce amplitude^2) ~ 1 - eta B_min.
        do k = 1, 2
            x = 10.0_dp**(-3 - k)
            eta = (1 - x)/b_min
            call spectrum_orbit(surf, eta, SPECTRUM_TRAPPED, [0], tau_hat, omega_hat, &
                drift_hat, h, st)
            call check(st == SPECTRUM_OK, 'deeply trapped orbit')
            err(k) = abs(omega_hat/want - 1)
            call check(err(k) <= 50*x, 'deeply trapped bounce frequency')
            ! The phase n q theta over the bounce amplitude reduces it by O(x).
            want_h = 3*(2 - eta*b_min)*amp*b0/b_min
            call check(abs(abs(h(1)) - want_h) <= 100*x*want_h, &
                'deeply trapped mb = 0 harmonic')
        end do
        call check(err(2) < 0.2_dp*err(1), 'bounce frequency converges with the amplitude')
    end subroutine deeply_trapped

    subroutine load(bf, pert, field, perturbation)
        type(boozer_file_t), intent(out) :: bf, pert
        character(*), intent(in) :: field, perturbation
        integer :: st
        call load_boozer_file(field, bf, st)
        call check(st == BOOZER_OK, 'field file loads')
        call load_boozer_file(perturbation, pert, st)
        call check(st == BOOZER_OK, 'perturbation file loads')
        call boozer_adopt_chart(pert, bf, st)
        call check(st == BOOZER_OK, 'perturbation chart')
    end subroutine load

    !> Circular large-aspect surfaces r = a sqrt(s), flat iota, no toroidal
    !> current, G = mu0 J_pol/(2 pi) = B0 R0 and B = B0 (1 - eps cos theta).
    subroutine write_field(name, eps)
        character(*), intent(in) :: name
        real(dp), intent(in) :: eps
        real(dp) :: s
        integer :: unit, k
        open (newunit=unit, file=name, status='replace', action='write')
        write (unit, '(a)') 'CC circular test field'
        write (unit, '(a)') ' m0b n0b nsurf nper flux/[Tm^2] a/[m] R/[m]'
        write (unit, '(a,es24.16,2es12.4)') ' 1 0 9 1 ', b0*pi*a**2, a, r0
        do k = 1, 9
            s = 0.1_dp*k
            write (unit, '(a)') ' s iota curr_pol/nper curr_tor pprime sqrt g(0,0)'
            write (unit, '(a)') ' [A] [A] dp/ds,[Pa] (dV/ds)/nper'
            write (unit, '(6es24.16)') s, iota0, 2*pi*b0*r0/mu0, 0.0_dp, 0.0_dp, 0.0_dp
            write (unit, '(a)') ' m n r/[m] z/[m] (phib-phi)*nper/twopi bmn/[T]'
            write (unit, '(2i5,4es24.16)') 0, 0, r0, 0.0_dp, 0.0_dp, b0
            write (unit, '(2i5,4es24.16)') 1, 0, a*sqrt(s), a*sqrt(s), 0.0_dp, -eps*b0
        end do
        close (unit)
    end subroutine write_field

    !> dB = amp B0 (cos(phi) + 2 cos(theta + phi)): the harmonics (m, n) = (0, 1)
    !> and (1, 1) of the NEO-2 convention Re (bmnc - i bmns) e^{i(m theta + n phi)}.
    subroutine write_perturbation(name)
        character(*), intent(in) :: name
        integer :: unit, k
        open (newunit=unit, file=name, status='replace', action='write')
        write (unit, '(a)') 'CC test perturbation'
        write (unit, '(a)') ' m0b n0b nsurf nper flux/[Tm^2] a/[m] R/[m]'
        write (unit, '(a,es24.16,2es12.4)') ' 1 1 9 1 ', 0.0_dp, 0.0_dp, 0.0_dp
        do k = 1, 9
            write (unit, '(a)') ' s iota curr_pol/nper curr_tor pprime sqrt g(0,0)'
            write (unit, '(a)') ' [A] [A] dp/ds,[Pa] (dV/ds)/nper'
            write (unit, '(6es24.16)') 0.1_dp*k, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp
            write (unit, '(a)') ' m n r/[m] z/[m] (phib-phi)*nper/twopi bmn/[T]'
            write (unit, '(2i5,4es24.16)') 0, 1, 0.0_dp, 0.0_dp, 0.0_dp, amp*b0
            write (unit, '(2i5,4es24.16)') 1, 1, 0.0_dp, 0.0_dp, 0.0_dp, 2*amp*b0
        end do
        close (unit)
    end subroutine write_perturbation

    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            failures = failures + 1
            print '(2a)', 'FAIL: ', what
        end if
    end subroutine check
end program test_orbit_spectrum
