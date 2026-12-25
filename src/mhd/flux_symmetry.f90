module milca_flux_symmetry
    ! Deviation of a field from quasi-symmetry and its derivatives in the equilibrium data
    ! (docs/stability-flux-coordinates.md, "Deviation from quasi-symmetry").
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_ideal_flux_gradient, only: flux_gradient_t
    use milca_ideal_flux_leaves, only: flux_symmetry_array, flux_symmetry_gradient_array
    implicit none
    private
    public :: flux_symmetry_error
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
contains
    subroutine flux_symmetry_error(equilibrium, rho, helicity, nfp, grid, error, gradient)
        ! error: root mean square over the surfaces rho of f, zero if |B| depends on
        ! theta_B - helicity nfp zeta_B only. grid: points in theta and in zeta per period.
        class(flux_equilibrium_t), intent(in) :: equilibrium
        real(dp), intent(in) :: rho(:)
        integer, intent(in) :: helicity, nfp, grid(2)
        real(dp), intent(out) :: error
        type(flux_gradient_t), intent(out), optional :: gradient
        type(flux_point_t), allocatable :: e(:)
        real(dp), allocatable :: v(:, :), w(:, :), f(:), at(:, :)
        real(dp) :: volume, mean, square(size(rho)), i, g, n, iota, slope
        integer :: j, k, r, npt
        npt = product(grid); n = helicity*nfp
        allocate (e(npt), v(5, npt), w(5, npt), f(npt), at(3, npt))
        if (present(gradient)) allocate (gradient%at(3, npt*size(rho)), gradient%point(npt*size(rho)))
        do r = 1, size(rho)
            !$omp parallel do default(shared) private(j)
            do k = 1, npt
                j = (k - 1)/grid(1)
                at(:, k) = [rho(r), twopi*(k - 1 - j*grid(1))/grid(1), twopi*j/(grid(2)*nfp)]
                call equilibrium%evaluate(at(1, k), at(2, k), at(3, k), e(k))
                call flux_symmetry_array(e(k)%xu, e(k)%xuu, scalars(e(k)), e(k)%lam, v(:, k))
            end do
            !$omp end parallel do
            iota = e(1)%iota
            i = sum(v(2, :))/npt; g = sum(v(3, :))/npt
            f = (iota - n)*v(4, :) + (g + n*i)*v(5, :)
            volume = sum(v(1, :)); mean = sum(v(1, :)*f**2)/volume
            square(r) = mean
            if (.not. present(gradient)) cycle
            w(1, :) = (f**2 - mean)/volume
            f = 2*v(1, :)*f/volume
            w(2, :) = n*sum(f*v(5, :))/npt; w(3, :) = sum(f*v(5, :))/npt
            w(4, :) = (iota - n)*f; w(5, :) = (g + n*i)*f
            slope = sum(f*v(4, :))/npt
            !$omp parallel do default(shared)
            do k = 1, npt
                associate (p => gradient%point((r - 1)*npt + k))
                    call symmetry_slope(e(k), w(:, k), p)
                    p%iota = p%iota + slope
                end associate
            end do
            !$omp end parallel do
            gradient%at(:, (r - 1)*npt + 1:r*npt) = at
        end do
        error = sqrt(sum(square)/size(rho))
        if (.not. present(gradient)) return
        ! At its minimum, zero, the root has no derivative.
        slope = 0
        if (error > 0) slope = 1/(2*error*size(rho))
        do k = 1, size(gradient%point)
            associate (p => gradient%point(k))
                p%xu = slope*p%xu; p%xuu = slope*p%xuu; p%lam = slope*p%lam
                p%psi1 = slope*p%psi1; p%psi2 = slope*p%psi2
                p%iota = slope*p%iota; p%iota1 = slope*p%iota1; p%pp = slope*p%pp
            end associate
        end do
    end subroutine flux_symmetry_error

    pure function scalars(e) result(s)
        type(flux_point_t), intent(in) :: e
        real(dp) :: s(5)
        s = [e%psi1, e%psi2, e%iota, e%iota1, e%pp]
    end function scalars

    pure subroutine symmetry_slope(e, w, p)
        type(flux_point_t), intent(in) :: e
        real(dp), intent(in) :: w(5)
        type(flux_point_t), intent(out) :: p
        real(dp) :: s(5)
        call flux_symmetry_gradient_array(e%xu, e%xuu, scalars(e), e%lam, w, p%xu, p%xuu, s, p%lam)
        p%psi1 = s(1); p%psi2 = s(2); p%iota = s(3); p%iota1 = s(4); p%pp = s(5)
    end subroutine symmetry_slope
end module milca_flux_symmetry
