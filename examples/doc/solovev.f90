program solovev
    ! Fixed-boundary Grad-Shafranov equilibrium against the exact Solov'ev
    ! solution psi = (R^2 - 1)^2/4 + R^2 Z^2/kappa^2 - a^2 inside its level
    ! set psi = 0. Writes solovev_flux.svg and solovev_convergence.svg.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_grad_shafranov, only: gs_state_t, initialize_gs, solve_gs, sample_gs
    use fortplot, only: figure, plot, contour, xlabel, ylabel, title, &
        legend, savefig
    implicit none
    real(dp), parameter :: a = 0.3_dp, kappa = 1.7_dp, mu0 = 1
    real(dp), parameter :: pi = acos(-1.0_dp)
    ! Delta* psi = -mu0 R^2 p' - F F'; the exact psi has Delta* psi = (2 + 2/kappa^2) R^2.
    real(dp), parameter :: pprime = -(2 + 2/kappa**2)/mu0
    real(dp), parameter :: areas(4) = [4e-3_dp, 1e-3_dp, 2.5e-4_dp, 6.25e-5_dp]
    integer, parameter :: nodes(4) = [32, 64, 128, 256]
    type(gs_state_t) :: state
    real(dp) :: error(4, 3), h(4)
    real(dp), allocatable :: contour_points(:, :), r(:), z(:), psi(:, :)
    real(dp) :: br, bz, bt
    integer :: order, level, i, j, status
    character(len=2) :: name

    print '(a)', 'order  max_area    nodes  max|psi_h - psi|/a^2'
    do order = 1, 3
        do level = 1, 4
            call boundary(nodes(level), contour_points)
            call initialize_gs(state, contour_points, areas(level), status, &
                element_order=order, curved=order > 1)
            if (status /= 0) error stop 'meshing failed'
            call solve_gs(state, mu0, pprime, 0.0_dp, status)
            if (status /= 0) error stop 'solve failed'
            error(level, order) = 0
            do i = 1, size(state%psi)
                error(level, order) = max(error(level, order), &
                    abs(state%psi(i) - exact(state%points(1, i), state%points(2, i))))
            end do
            error(level, order) = error(level, order)/a**2
            h(level) = sqrt(areas(level))
            print '(i5,es10.2,i9,es22.3)', order, areas(level), size(state%psi), &
                error(level, order)
        end do
    end do

    ! Flux surfaces of the finest P2 solution on a grid.
    call boundary(nodes(3), contour_points)
    call initialize_gs(state, contour_points, areas(3), status, element_order=2, curved=.true.)
    call solve_gs(state, mu0, pprime, 0.0_dp, status)
    associate (lo => minval(contour_points, 2), hi => maxval(contour_points, 2))
        r = [(lo(1) + (hi(1) - lo(1))*i/120, i = 0, 120)]
        z = [(lo(2) + (hi(2) - lo(2))*j/200, j = 0, 200)]
    end associate
    allocate (psi(size(z), size(r)))
    do i = 1, size(r)
        do j = 1, size(z)
            call sample_gs(state, r(i), z(j), 1.0_dp, psi(j, i), br, bz, bt, status)
            ! Outside the plasma: a value above every level.
            if (status /= 0) psi(j, i) = a**2
        end do
    end do
    call figure(figsize=[4.5_dp, 5.5_dp])
    call contour(r, z, psi/a**2, levels=[(-0.1_dp*j, j = 9, 1, -1)])
    call plot([contour_points(1, :), contour_points(1, 1)], &
        [contour_points(2, :), contour_points(2, 1)], label='boundary')
    call xlabel('R'); call ylabel('Z'); call title('psi/a^2, P2 elements')
    call savefig('solovev_flux.svg')

    call figure(figsize=[5.5_dp, 4.0_dp])
    do order = 1, 3
        write (name, '(a,i1)') 'P', order
        call plot(log10(h), log10(error(:, order)), label=name, marker='o')
    end do
    call xlabel('log10 sqrt(max_area)'); call ylabel('log10 max nodal error / a^2')
    call legend()
    call savefig('solovev_convergence.svg')

contains

    pure real(dp) function exact(r, z)
        real(dp), intent(in) :: r, z
        exact = (r**2 - 1)**2/4 + r**2*z**2/kappa**2 - a**2
    end function exact

    subroutine boundary(n, points)
        ! n points of the level set exact = 0 on rays from the axis (1, 0),
        ! counter-clockwise, found by bisection.
        integer, intent(in) :: n
        real(dp), allocatable, intent(out) :: points(:, :)
        real(dp) :: theta, lo, hi, t
        integer :: k, it
        allocate (points(2, n))
        do k = 1, n
            theta = 2*pi*(k - 1)/n
            lo = 0; hi = 2*kappa*a
            do it = 1, 80
                t = (lo + hi)/2
                if (exact(1 + t*cos(theta), t*sin(theta)) < 0) then
                    lo = t
                else
                    hi = t
                end if
            end do
            points(:, k) = [1 + t*cos(theta), t*sin(theta)]
        end do
    end subroutine boundary

end program solovev
