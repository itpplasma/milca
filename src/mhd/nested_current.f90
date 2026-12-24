module milca_nested_current
    !! Prescribed enclosed toroidal current on the spline-Fourier map by iterations on iota,
    !! for the solves that cannot eliminate iota (docs/spline-fourier-map.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_polynomial, only: lagrange_weights, lagrange_deriv_weights
    use milca_spline_fourier_map, only: sf_map_t, sf_map_report_t, sf_map_set_profiles, &
        sf_map_enclosed_current, SF_OK, SF_FOLDED
    use milca_spline_fourier_free_boundary, only: sf_external_field_t, sf_vacuum_t
    use milca_nested_solver, only: nested_options_t, nested_fixed_boundary, nested_free_boundary
    use milca_toroidal_profile, only: toroidal_profile_t
    implicit none
    private
    public :: nested_match_current, nested_iota_surfaces

    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: store_knots = 129

    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine
    end interface
contains

    subroutine nested_match_current(map, target, options, tolerance, max_iterations, report, &
            status, message, iterations, error, coils, vac)
        !! iota is the polynomial through its values c_j at s_j = nested_iota_surfaces(n), and
        !! F_j(c) = I(s_j) - target_j = 0 (A) is solved by Broyden's method on the map in
        !! equilibrium, from the exact fixed-map Jacobian diag(dI_j/diota_j), until the step
        !! error of iota is within tolerance. Every step solves the map again, in the field of
        !! coils if they are given.
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: target(:)
        type(nested_options_t), intent(in) :: options
        real(dp), intent(in) :: tolerance
        integer, intent(in) :: max_iterations
        type(sf_map_report_t), intent(inout) :: report
        !> That of the solve that gave map, kept if no further one is needed.
        integer, intent(inout) :: status
        integer, intent(out) :: iterations
        character(*), intent(out) :: message
        real(dp), intent(out) :: error
        class(sf_external_field_t), intent(in), optional :: coils
        type(sf_vacuum_t), intent(out), optional :: vac
        real(dp), dimension(size(target)) :: s, c, measured, slope, g, g_old, dc
        real(dp) :: jac(size(target), size(target)), a(size(target), size(target))
        real(dp) :: unused1, unused2, scale, step
        type(nested_options_t) :: inner
        integer :: n, j, k, info, pivot(size(target))
        message = ''; error = huge(1.0_dp); step = error; dc = 0; g_old = 0
        n = size(target)
        ! warm from the last free boundary: no coarse start again
        inner = options; inner%mpol_start = 0
        ! the gradient scale of the cold solve: a warm one starts near
        ! equilibrium, and relative to its own small gradient the free
        ! boundary that follows chased the roundoff floor (CTH-like deck)
        scale = report%initial_gradient
        s = nested_iota_surfaces(n)
        do j = 1, n
            call map%profile%evaluate(s(j), c(j), unused1, unused2)
        end do
        call set_iota(map, c)
        do k = 0, max_iterations
            if (k > 0 .and. present(coils)) then
                ! The solve is only as tight as the last iota step asks (1e-2 of it, at most
                ! 1e-4), and a full one, once the step is within the tolerance, ends the loop
                ! (else it ran on to steps of 1e-8). The current misfit is no measure:
                ! against a zero target 0.4 A gave 1e-4, and the loop circled at 0.4 A.
                inner%tolerance = max(options%tolerance, min(1e-4_dp, 1e-2_dp*step))
                if (step <= tolerance) inner%tolerance = options%tolerance
                call nested_free_boundary(map, coils, inner, report, status, message, vac)
                if (len_trim(message) > 0) return
            else if (k > 0) then
                call nested_fixed_boundary(map, options, report, status, scale)
                if (status == SF_FOLDED) then
                    message = 'spline_fourier: the map folds with the iota of the prescribed current'
                    return
                end if
            end if
            do j = 1, n
                call sf_map_enclosed_current(map, sqrt(s(j)), measured(j), slope(j), info)
                if (info /= SF_OK) message = 'spline_fourier: enclosed current'
                if (info /= SF_OK) return
            end do
            g = measured - target
            if (k == 0) then
                jac = 0
                do j = 1, n
                    jac(j, j) = slope(j)
                end do
            else
                jac = jac + matmul(reshape(g - g_old - matmul(jac, dc), [n, 1]), &
                    reshape(dc, [1, n]))/dot_product(dc, dc)
            end if
            iterations = k
            error = step
            if (step <= tolerance .and. .not. inner%tolerance > options%tolerance) return
            a = jac; dc = -g
            call dgesv(n, 1, a, n, pivot, dc, n, info)
            if (info /= 0) message = 'spline_fourier: the current Jacobian is singular'
            if (info /= 0) return
            step = maxval(abs(dc))
            if (options%progress) print '(a,i3,a,es10.3,a,es10.3)', &
                'spline_fourier current iteration ', k, ': largest current misfit (A) ', &
                maxval(abs(g)), ', iota increment ', step
            g_old = g
            c = c + dc
            call set_iota(map, c)
        end do
        if (step > tolerance .and. options%progress) print '(a)', 'spline_fourier: the' &
            //' prescribed current is not matched within the iterations'
    end subroutine

    subroutine set_iota(map, c)
        !! The polynomial through the values c, stored by its values and slopes on uniform
        !! knots.
        type(sf_map_t), intent(inout) :: map
        real(dp), intent(in) :: c(:)
        type(toroidal_profile_t) :: profile
        real(dp), dimension(store_knots) :: t, value, slope
        real(dp) :: w(size(c)), dw(size(c))
        integer :: k
        do k = 1, store_knots
            t(k) = real(k - 1, dp)/(store_knots - 1)
            call lagrange_weights(size(c), t(k), nested_iota_surfaces(size(c)), w)
            call lagrange_deriv_weights(size(c), t(k), nested_iota_surfaces(size(c)), dw)
            value(k) = dot_product(w, c); slope(k) = dot_product(dw, c)
        end do
        profile = map%profile
        call profile%set_hermite_iota(t, value, slope)
        call sf_map_set_profiles(map, profile, (map%phiedge))
    end subroutine

    pure function nested_iota_surfaces(n) result(s)
        !! Chebyshev-Gauss points of the toroidal flux, which exclude the axis.
        integer, intent(in) :: n
        real(dp) :: s(n)
        integer :: k
        s = [((1 - cos((2*k - 1)*pi/(2*n)))/2, k=1, n)]
    end function
end module milca_nested_current
