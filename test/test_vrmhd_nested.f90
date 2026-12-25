program test_vrmhd_nested
    ! Field, current and forces of the full-MHD state on a mapped torus against those of the equilibrium on
    ! nested surfaces. Usage: test_vrmhd_nested WOUT.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_point_t
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_nested_disc, only: nested_disc_rings, nested_disc_evaluate, nested_disc_field, nested_disc_current
    use milca_vrmhd_fourier, only: vrmhd_fourier_t, vrmhd_fourier_data, vrmhd_fourier_wavenumber
    use milca_vrmhd_map, only: vrmhd_frame_fields
    use milca_vrmhd_nested, only: vrmhd_nested_state
    implicit none
    type(vmec_flux_t), target :: eq
    type(vrmhd_fourier_t) :: op
    character(1024) :: name, reason
    real(dp), allocatable :: u(:)
    real(dp) :: errors(2, 2)
    integer :: st, k, modes = 8
    call get_command_argument(1, name)
    call vmec_flux_read(trim(name), 1.0_dp, eq, st, reason)
    if (st /= 0) error stop 'equilibrium'
    call straight_angle()
    eq%straight = .true.
    do k = 1, 2
        call vrmhd_nested_state(eq, eq%b0, nested_disc_rings(3*k, 0.7_dp), 32, 2, modes, 2, 0.0_dp, op, u, st, reason)
        if (st /= 0) error stop 'state'
        errors(:, k) = deviation()
        print '(i4, a, 2es11.3)', 3*k, ' rings, relative error of B and J ', errors(:, k)
    end do
    ! 5e-4 and 1.1e-3 were measured, set by the 6 radial elements of the equilibrium.
    if (any(errors(1, :) > 1.0e-3_dp)) error stop 'field'
    if (errors(2, 1) > 2.0e-3_dp .or. errors(2, 2) > 0.75_dp*errors(2, 1)) error stop 'current'
contains
    subroutine straight_angle()
        ! The point at theta + lambda of straight field lines is that at theta.
        type(vmec_flux_t) :: straight
        type(flux_point_t) :: a, b
        integer :: i
        straight = eq; straight%straight = .true.
        do i = 1, 12
            call eq%evaluate(i/12.0_dp, 0.5_dp*i, 0.3_dp*i, a)
            call straight%evaluate(i/12.0_dp, 0.5_dp*i + a%lam0(1), 0.3_dp*i, b)
            if (norm2(a%x - b%x) > 1.0e-10_dp) error stop 'position in the straight angle'
        end do
    end subroutine

    function deviation() result(d)
        real(dp) :: d(2), basis(36, op%section%nlocal), orbit(36, op%section%nlocal), x(2), weight, phi, wave(2), &
            v(36, 1), exact(3, 2), rho, sums(2, 2)
        type(flux_point_t) :: p
        integer :: t, q, a, b, c
        sums = 0
        do t = 1, op%section%fs%mm%topology%n_triangles
            do q = 1, op%section%fs%nq
                call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, st)
                if (st /= 0) error stop 'basis'
                do a = 1, size(op%frame, 1)
                    phi = 2*acos(-1.0_dp)*(a - 1)/size(op%frame, 1)
                    v = 0
                    do b = 1, size(op%harmonic)
                        do c = 1, op%copies(b)
                            wave = [cos(op%harmonic(b)*phi), -sin(op%harmonic(b)*phi)]
                            if (c == 2) wave = [sin(op%harmonic(b)*phi), cos(op%harmonic(b)*phi)]
                            v(:, 1) = v(:, 1) + matmul(wave(1)*basis + wave(2)*vrmhd_fourier_wavenumber(op, b)*orbit, &
                                u(op%offset(b) + (c - 1)*op%section%ndof + op%section%map(:, t)))
                        end do
                    end do
                    call vrmhd_frame_fields(op%frame(a, q, t), v)
                    call nested_disc_evaluate(x, phi, p, rho)
                    exact(:, 1) = nested_disc_field(p, phi); exact(:, 2) = nested_disc_current(x, phi)
                    sums(:, 1) = sums(:, 1) + weight*[sum((v(25:27, 1) - exact(:, 1))**2), sum((v(8:10, 1) - exact(:, 2))**2)]
                    sums(:, 2) = sums(:, 2) + weight*[sum(exact(:, 1)**2), sum(exact(:, 2)**2)]
                end do
            end do
        end do
        d = sqrt(sums(:, 1)/sums(:, 2))
    end function
end program test_vrmhd_nested
