module milca_nested_islands
    !! Islands of the width that their currents saturate at, in an equilibrium with nested surfaces
    !! elsewhere (docs/current-sheet-equilibrium.md, relaxed region): each one in a relaxed region
    !! whose width follows from that of the island.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_set_profiles, &
        sf_map_report_t, sf_map_radial_basis, SF_OK, SF_BAD_INPUT, SF_NOT_CONVERGED, SF_R, SF_Z
    use milca_spline_fourier_start, only: sf_map_prolong
    use milca_spline_fourier_trust, only: sf_trust_problem_t, sf_trust_init
    use milca_mrx_beltrami, only: mrx_flux_density
    use milca_nested_solver, only: nested_options_t, nested_fixed_boundary
    use milca_spline_fourier_flux, only: sf_flux
    use milca_ideal_flux_vmec, only: vmec_flux_t
    use milca_flux_chart, only: flux_point_t
    use milca_island_width, only: saturated_island_t
    implicit none
    private
    public :: nested_islands, nested_island_width
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> Region over island, both in rho: a first guess
    real(dp), parameter :: region_share = 0.8_dp
contains
    subroutine nested_islands(ideal, islands, options, map, width, report, status, accuracy)
        !! map: the state of ideal, solved without interfaces, with the islands of
        !! saturated_islands (n over the full torus) that have a width. width: those reached.
        !! accuracy: of the widths, relative.
        type(sf_map_t), intent(in) :: ideal
        type(saturated_island_t), intent(in) :: islands(:)
        type(nested_options_t), intent(in) :: options
        type(sf_map_t), intent(out) :: map
        real(dp), allocatable, intent(out) :: width(:)
        type(sf_map_report_t), intent(out) :: report
        integer, intent(out) :: status
        real(dp), intent(in), optional :: accuracy
        integer, parameter :: solves = 8
        type(vmec_flux_t) :: chart
        type(saturated_island_t), allocatable :: open(:)
        real(dp), allocatable :: region(:), last(:), before(:), slope(:)
        real(dp) :: allowed
        integer :: k, i
        status = SF_BAD_INPUT
        allowed = 1e-2_dp
        if (present(accuracy)) allowed = accuracy
        open = pack(islands, islands%width > 0)
        allocate (width(size(open)), source=0.0_dp)
        if (size(ideal%interfaces) > 0 .or. size(open) == 0) return
        if (any(open%overlapping)) return
        call sf_flux(ideal, 201, 1.0_dp, chart)
        region = region_share*open%width
        slope = 0*region + 1.4_dp
        do k = 1, solves
            call regions(ideal, open, region, map, status)
            if (status /= SF_OK) return
            call nested_fixed_boundary(map, options, report, status)
            if (status /= SF_OK) return
            before = width
            do i = 1, size(open)
                call nested_island_width(map, chart, open(i), i, width(i), status)
                if (status /= SF_OK) return
            end do
            if (options%progress) print '(a,*(f9.5))', &
                'islands: regions, widths, asked for ', region, width, open%width
            if (all(abs(width/open%width - 1) <= allowed)) return
            ! The width of an island is close to a power 1.2 to 1.9 of that of its region
            if (k > 1) slope = min(max(log(width/before)/log(region/last), 1.0_dp), 2.0_dp)
            last = region
            region = region*(open%width/width)**(1/slope)
        end do
        status = SF_NOT_CONVERGED
    end subroutine nested_islands

    subroutine regions(ideal, open, region, map, status)
        !! ideal with relaxed regions, their interfaces displaced towards the islands, since the
        !! state without islands is a saddle point of the energy
        type(sf_map_t), intent(in) :: ideal
        type(saturated_island_t), intent(in) :: open(:)
        real(dp), intent(in) :: region(:)
        type(sf_map_t), intent(out) :: map
        integer, intent(out) :: status
        ! Displacement over the distance of the splines at an interface, a larger one folds the
        ! surfaces
        real(dp), parameter :: start = 0.2_dp
        real(dp) :: sides(2, size(open)), next
        real(dp), allocatable :: gap(:)
        integer :: i, k
        sides = reshape([(open(i)%rho - region(i)/2, open(i)%rho + region(i)/2, i=1, size(open))], &
            shape(sides))
        call sf_map_init(map, ideal%nfp, ideal%mpol, ideal%ntor, &
            max(ideal%elements, 4*size(open) + 4), ideal%degree, 0, 0, 0, status, harmonic=.true., interfaces=pack(sides, .true.), &
            halvings=2, relaxed=[.false., (.true., .false., i=1, size(open))], &
            packing=ideal%packing)
        if (status /= SF_OK) return
        call sf_map_set_profiles(map, ideal%profile, ideal%phiedge)
        map%y(map%nbasis, :, :) = ideal%y(ideal%nbasis, :, :)
        call sf_map_prolong(ideal, map, status)
        if (status /= SF_OK) return
        do i = 1, size(open)
            do k = 1, 2
                gap = abs(map%breaks - sides(k, i))
                next = minval(gap, mask=gap > epsilon(gap))
                call displace(sides(k, i), open(i), (2*k - 3)*start*next/map%degree)
                if (status /= SF_OK) return
            end do
        end do
    contains
        subroutine displace(rho, island, step)
            ! x + step x_rho cos(m theta + n zeta) on the interface rho
            real(dp), intent(in) :: rho, step
            type(saturated_island_t), intent(in) :: island
            real(dp) :: across(size(ideal%m), SF_R:SF_Z), psi(0:ideal%degree, 0:1, 0:ideal%mpol)
            integer :: j, side, m, n, at, flip, slot, e
            slot = count(map%breaks < rho) + map%degree
            call sf_map_radial_basis(ideal, rho, e, psi, status)
            if (status /= SF_OK) return
            do j = 1, map%nmode
                across(j, :) = matmul(psi(:, 1, map%m(j)), &
                    ideal%y(e:e + ideal%degree, j, SF_R:SF_Z))
            end do
            do j = 1, map%nmode
                do side = -1, 1, 2
                    m = map%m(j) + side*island%m; n = map%n(j) - side*island%n/map%nfp
                    flip = 1
                    if (m < 0 .or. (m == 0 .and. n < 0)) flip = -1
                    at = findloc(map%m == flip*m .and. map%n == flip*n, .true., 1)
                    if (at == 0) cycle
                    map%y(slot, at, SF_R) = map%y(slot, at, SF_R) + step/2*across(j, SF_R)
                    map%y(slot, at, SF_Z) = map%y(slot, at, SF_Z) + flip*step/2*across(j, SF_Z)
                end do
            end do
        end subroutine displace
    end subroutine regions

    subroutine nested_island_width(map, chart, island, number, width, status)
        !! Full width in rho of the island in the relaxed region `number` of map. With the straight
        !! angle t of the nested state, the flux densities b = J B, x across the region, h the
        !! harmonic m t + n zeta of b^rho in its middle and a = b^zeta per t, whose integral is the
        !! flux Phi/(2 pi):
        !!     shear = <d(b^theta + n/m b^zeta)/dx>/<a^2>
        !!     width = 4 (2 h/(m shear))^(1/2)/|Phi'/(2 pi)|
        !! The shear is that of the region: an island lowers it, since the helicity is conserved.
        type(sf_map_t), intent(in) :: map
        type(vmec_flux_t), intent(in) :: chart
        type(saturated_island_t), intent(in) :: island
        integer, intent(in) :: number
        real(dp), intent(out) :: width
        integer, intent(out) :: status
        type(sf_trust_problem_t) :: problem
        type(flux_point_t) :: e
        real(dp), allocatable :: x(:), b(:, :, :, :)
        real(dp) :: energy, angle, zeta, shear, square, stretch
        complex(dp) :: harmonic
        integer :: i, j, r, below, above
        width = 0
        call sf_trust_init(problem, map, x=x, status=status)
        if (status /= SF_OK) return
        call problem%evaluate(x, energy, status)
        if (status /= SF_OK) return
        associate (shell => problem%relaxed(number)%shell)
            allocate (b(shell%ntheta, shell%nphi, 3, shell%nrad))
            call mrx_flux_density(problem%relaxed(number)%field, shell, b)
            below = maxloc(shell%rho, 1, mask=shell%rho < 0.5_dp)
            above = minloc(shell%rho, 1, mask=shell%rho > 0.5_dp)
            harmonic = 0; shear = 0; square = 0
            do j = 1, shell%nphi
                do i = 1, shell%ntheta
                    zeta = shell%phi(j)
                    call chart%evaluate(island%rho, shell%theta(i), zeta, e)
                    angle = island%m*(shell%theta(i) + e%lam0(1)) + island%n*zeta
                    stretch = 1 + e%lam(1)
                    do r = below, above, above - below
                        harmonic = harmonic + b(i, j, 1, r)/2*exp(cmplx(0, -angle, dp))
                        square = square + b(i, j, 3, r)**2/(2*stretch)
                    end do
                    shear = shear + sum([-1, 1]*(b(i, j, 2, [below, above]) &
                        + real(island%n, dp)/island%m*b(i, j, 3, [below, above])))
                end do
            end do
            harmonic = harmonic/(shell%ntheta*shell%nphi)
            shear = shear/(shell%rho(above) - shell%rho(below))/square
        end associate
        width = 4*sqrt(2*abs(harmonic)/abs(island%m*shear))/abs(e%psi1)
    end subroutine nested_island_width
end module milca_nested_islands
