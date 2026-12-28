program barrier_current
    ! barrier_current WOUT PROFILE ZEFF: s, iota, d psi/ds, <B^2>, <j.B> of the bootstrap current.
    ! PROFILE holds the number of surfaces, then s, n [1/m^3], T [eV], dn/ds, dT/ds. Hydrogen with
    ! n_i = n_e and T_i = T_e, the charge ZEFF enters the formula.
    ! barrier_current WOUT: s, pressure gradient and average radial force error for s > 0.5, both in
    ! the units of the flux chart.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_ideal_flux_leaves, only: flux_jets_array
    use milca_flux_chart, only: flux_point_t
    use milca_bootstrap_current, only: bootstrap_surface_t, bootstrap_chart_surfaces, &
        bootstrap_collisionality, bootstrap_coefficients
    use milca_coulomb_logarithm, only: coulomb_ion
    implicit none
    real(dp), parameter :: charge = 1.602176634e-19_dp
    type(vmec_flux_t) :: eq
    character(512) :: text
    integer :: status

    call get_command_argument(1, text)
    call vmec_flux_read(trim(text), 1.0_dp, eq, status, text)
    if (status /= 0) error stop 'cannot read the wout file'
    if (command_argument_count() == 1) then
        call force_errors
    else
        call bootstrap
    end if

contains

    subroutine bootstrap
        type(bootstrap_surface_t), allocatable :: surfaces(:)
        real(dp), allocatable :: v(:, :)
        real(dp) :: zeff, nue, nui, qr, lni, l31, l32, alpha, pressure
        integer :: i, n, unit
        call get_command_argument(3, text)
        read (text, *) zeff
        call get_command_argument(2, text)
        open (newunit=unit, file=trim(text), status='old', action='read')
        read (unit, *) n
        allocate (v(5, n))
        read (unit, *) v
        close (unit)
        call bootstrap_chart_surfaces(eq, 1, eq%b0, sqrt(v(1, :)), 256, 1, surfaces, status)
        if (status /= 0) error stop 'averages of the surfaces'
        do i = 1, n
            associate (f => surfaces(i), density => v(2, i), t => v(3, i), dn => v(4, i), &
                    dt => v(5, i))
                call bootstrap_collisionality(f, 0.0_dp, density, t, zeff, nue, qr)
                call coulomb_ion(density, t, 1.0_dp, lni)
                nui = 4.90e-18_dp*qr*density*lni/t**2
                call bootstrap_coefficients(f%trapped, nue, nui, zeff, l31, l32, alpha)
                pressure = l31*2*(t*dn + density*dt) + density*dt*(l32 + l31*alpha)
                print '(5es20.11)', v(1, i), f%iota, f%psi_s, f%b2, &
                    -charge*f%g/(f%iota*f%psi_s)*pressure
            end associate
        end do
    end subroutine bootstrap

    subroutine force_errors
        type(flux_point_t) :: e
        real(dp) :: b(3), g(3, 3), q(3), t(12, 12), jac, c(3), s, mean
        integer :: i, j
        integer, parameter :: angles = 512
        do i = 0, 39
            s = 0.5_dp + 0.497_dp*(1 - (1 - i/39.0_dp)**2)
            mean = 0
            do j = 0, angles - 1
                call eq%evaluate(sqrt(s), 2*acos(-1.0_dp)*j/angles, 0.0_dp, e)
                call flux_jets_array(e%xu, e%xuu, e%psi1, e%psi2, e%iota, e%iota1, e%pp, e%lam, &
                    jac, b, g, q, t)
                c = [g(3, 2) - g(2, 3), g(1, 3) - g(3, 1), g(2, 1) - g(1, 2)]
                mean = mean + abs(c(2)*(b(3)*e%xu(1, 1) - b(1)*e%xu(3, 1)) + c(3)*(b(1)*e%xu(2, 1) &
                    - b(2)*e%xu(1, 1)) + c(1)*(b(2)*e%xu(3, 1) - b(3)*e%xu(2, 1)) - e%pp)/angles
            end do
            print '(3es20.11)', s, e%pp, mean
        end do
    end subroutine force_errors

end program barrier_current
