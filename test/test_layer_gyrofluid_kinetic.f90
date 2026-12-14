!> Gate LG-G6 of docs/layer-gyrofluid.md: the linear gyrofluid layer current
!> against the kinetic layer (milca_kinetic_layer_cylinder) on the same
!> periodised window of the reference surface. Without arguments: the gate.
!> With arguments n mmax nu_i lambda...: a table for those rotations.
program test_layer_gyrofluid_kinetic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_species, only: qe => elementary_charge_si
    use milca_layer_gyrofluid_linear
    use milca_kinetic_layer_cylinder
    use milca_ou_susceptibility, only: OU_ENERGY
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp)
    real(dp), parameter :: half = 0.02_dp, width = 5e-3_dp
    !> statA cm^-1 G^-1 in A m^-1 T^-1.
    real(dp), parameter :: current_si = 1e4_dp/(kl_light*1e-1_dp*1e-2_dp)
    integer :: failures, i, n, mmax
    real(dp) :: lam, nu_i
    complex(dp) :: fluid, kinetic
    character(32) :: arg

    failures = 0
    n = 512; mmax = 128; nu_i = 3e3_dp
    if (command_argument_count() == 0) then
        ! Ion side: the two models agree in amplitude and phase.
        call gate(0.5_dp, 0.012_dp)
        call gate(0.95_dp, 0.012_dp)
        call gate(1.5_dp, 0.012_dp)
        ! Electron side: known limit of the model (specification).
        call gate(-2.4_dp, 0.2_dp)
    else
        ! Scan: n mmax nu_i lambda...
        call get_command_argument(1, arg); read (arg, *) n
        call get_command_argument(2, arg); read (arg, *) mmax
        call get_command_argument(3, arg); read (arg, *) nu_i
        do i = 4, command_argument_count()
            call get_command_argument(i, arg); read (arg, *) lam
            fluid = fluid_current(lam, 2*n)
            kinetic = kinetic_current(lam, n, mmax, nu_i)
            write (*, '(a,f6.2,a,2es13.5,a,2es13.5,a,f8.4,a,f8.2)') 'lambda', lam, ' fluid', &
                fluid, ' kinetic', kinetic, ' ratio', abs(fluid)/abs(kinetic), ' phase', &
                atan2(aimag(fluid/kinetic), real(fluid/kinetic))*180/pi
        end do
    end if
    if (failures > 0) error stop 'test_layer_gyrofluid_kinetic failed'
    if (command_argument_count() == 0) write (*, '(a)') 'test_layer_gyrofluid_kinetic passed'
contains
    subroutine gate(lam, bound)
        real(dp), intent(in) :: lam, bound
        complex(dp) :: fluid, kinetic
        fluid = fluid_current(lam, 2*n)
        kinetic = kinetic_current(lam, n, mmax, nu_i)
        if (abs(fluid/kinetic - 1) <= bound) return
        failures = failures + 1
        write (*, '(a,f6.2,2es12.4)') 'FAIL lambda', lam, abs(fluid/kinetic - 1), bound
    end subroutine

    function surface() result(s)
        type(lg_surface_t) :: s
        s%n0 = 2.5e19_dp; s%te = 750*qe; s%ti = 750*qe
        s%b0 = 1.8_dp; s%nu = 2.5e5_dp; s%ks = -12; s%dkpar = -5
        s%dn = -s%n0/0.15_dp; s%dte = -s%te/0.08_dp; s%dti = -s%ti/0.30_dp
    end function

    real(dp) function frequency(s, lam)
        type(lg_surface_t), intent(in) :: s
        real(dp), intent(in) :: lam
        frequency = lam*s%ks*s%ti*s%dn/(qe*s%n0*s%b0)
    end function

    complex(dp) function fluid_current(lam, n)
        real(dp), intent(in) :: lam
        integer, intent(in) :: n
        type(lg_surface_t) :: s
        real(dp) :: x(n)
        complex(dp) :: phi(n), jpar(n)
        integer :: status

        s = surface()
        call lg_linear_response(s, frequency(s, lam), half, n, x, phi, jpar, status)
        if (status /= LG_OK) failures = failures + 1
        fluid_current = lg_layer_current(x, jpar, width)
    end function

    !> The same window in Gaussian units. The frequency in the frame of the
    !> E x B flow is -omega_E, omega_E = -k_s c E_r/B0.
    complex(dp) function kinetic_current(lam, n, mmax, nu_i)
        real(dp), intent(in) :: lam, nu_i
        integer, intent(in) :: n, mmax
        type(lg_surface_t) :: s
        type(kl_background_t) :: bg
        complex(dp), allocatable :: kphi(:, :), kb(:, :), kjphi(:, :), kjb(:, :), phi(:)
        complex(dp) :: jc(2*mmax + 1), jx(n)
        real(dp) :: omega_e
        integer :: j, status

        s = surface()
        omega_e = -frequency(s, lam)
        bg%period = 2*half*100
        allocate (bg%r(n), bg%kpar(n), bg%ks(n), bg%omega_e(n), bg%b0(n), bg%er(n))
        bg%r = [((j - 1 - n/2)*bg%period/n, j=1, n)]
        bg%kpar = s%dkpar*half/pi*sin(pi*bg%r/(half*100))/100
        bg%ks = s%ks/100
        bg%b0 = s%b0*1e4_dp
        bg%omega_e = omega_e
        bg%er = -omega_e*bg%b0/(bg%ks*kl_light)
        allocate (bg%species(2))
        call species(bg%species(1), s, n, -1.0_dp, s%me, s%te, s%dte, s%nu)
        call species(bg%species(2), s, n, 1.0_dp, s%mi, s%ti, s%dti, nu_i)
        call kl_kernels(bg, mmax, OU_ENERGY, kphi, kb, kjphi, kjb, status)
        if (status /= KL_OK) failures = failures + 1
        call kl_solve(kphi, kb, bg%period, mmax, (1.0_dp, 0.0_dp), phi, status)
        if (status /= KL_OK) failures = failures + 1
        jc = kl_current(kjphi, kjb, phi, (1.0_dp, 0.0_dp), mmax)
        jx = kl_series(jc, bg%period, mmax, bg%r)
        kinetic_current = 0
        do j = 1, n - 1
            if (abs(bg%r(j)) <= width*100 .and. abs(bg%r(j + 1)) <= width*100) &
                kinetic_current = kinetic_current + (jx(j) + jx(j + 1))*(bg%r(j + 1) - bg%r(j))/2
        end do
        kinetic_current = kinetic_current*current_si
    end function

    subroutine species(sp, s, n, z, mass, t, dt, nu)
        type(kl_species_t), intent(out) :: sp
        type(lg_surface_t), intent(in) :: s
        integer, intent(in) :: n
        real(dp), intent(in) :: z, mass, t, dt, nu
        integer :: k
        sp%z = z; sp%mass = mass*1e3_dp
        sp%n = [(s%n0*1e-6_dp, k=1, n)]
        sp%dn = [(s%dn*1e-8_dp, k=1, n)]
        sp%t = [(t*1e7_dp, k=1, n)]
        sp%dt = [(dt*1e5_dp, k=1, n)]
        sp%nu = [(nu, k=1, n)]
    end subroutine
end program test_layer_gyrofluid_kinetic
