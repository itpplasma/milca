module milca_ec_deposition
    ! Beam of electron cyclotron waves in a nested equilibrium and its power deposition over the
    ! flux label (docs/electron-cyclotron-waves.md). The rays run in y = (rho cos theta, rho sin
    ! theta, zeta) of the flux chart, which is regular on the axis and needs no search for the flux
    ! label.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use fortnum_quadrature, only: gauss_legendre
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t
    use milca_profile_geometry, only: volumes
    use milca_ec_wave_leaves, only: ec_chart_field
    use milca_ec_waves, only: ec_medium_t, ec_point_t, ec_ray_t, ec_wave_t, ec_trace, &
        ec_trace_tangent, ec_refract, ec_solve, EC_OK, EC_MISSED, EC_STATE, EC_SCALES
    implicit none
    private
    public :: ec_flux_medium_t, ec_flux_medium, ec_enter, ec_beam_t, ec_result_t, ec_heat
    public :: ec_shell_volumes, ec_deposit, ec_axis_field

    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
    !> Parameters of the derivatives: translation of the launcher [m], rotation of the beam about
    !> the launcher [rad], both Cartesian, then the scales of milca_ec_waves
    integer, parameter, public :: EC_PARAMETERS = 6 + EC_SCALES
    !> Outputs with derivatives: absorbed fraction, its mean of rho and of rho^2 (over the launched
    !> power, not normalised), optical depth of the central ray
    integer, parameter, public :: EC_OUTPUTS = 4

    type, extends(ec_medium_t) :: ec_flux_medium_t
        class(flux_equilibrium_t), pointer :: chart => null()
        real(dp) :: field = 1 !! Tesla per unit of the chart
        integer :: nfp = 1
        type(cubic_spline_t) :: profiles !! n_e [m^-3] and T_e [eV] in s = rho^2
        real(dp), allocatable :: edge(:, :, :) !! Points of the edge for the search of the entry
    contains
        procedure :: evaluate => flux_evaluate
    end type ec_flux_medium_t

    !> Gaussian beam of the 1/e^2 radius of the power `radius` at the launcher. Its rays meet at the
    !> distance `focus` along the axis, behind the launcher if negative, and are parallel for 0.
    type :: ec_beam_t
        type(ec_wave_t) :: wave
        real(dp) :: position(3) = 0, direction(3) = [1.0_dp, 0.0_dp, 0.0_dp]
        real(dp) :: radius = 0, focus = 0
        integer :: rings = 1, spokes = 1
    end type ec_beam_t

    type :: ec_result_t
        integer :: status = EC_OK !! of the first ray that failed
        real(dp) :: lost = 0 !! Launched fraction in rays that miss the plasma or are reflected
        real(dp), allocatable :: power(:) !! Fraction of the launched power in every shell
        real(dp) :: absorbed = 0, mean = 0, width = 0, depth = 0, hamiltonian = 0
        real(dp) :: derivative(EC_OUTPUTS, EC_PARAMETERS) = 0
        type(ec_ray_t) :: axis !! Central ray, also that of `depth`
    end type ec_result_t
contains
    subroutine ec_flux_medium(chart, field, nfp, s, density, temperature, medium, status)
        !! density [m^-3] and temperature [eV] at the nodes s from 0 to 1.
        class(flux_equilibrium_t), intent(in), target :: chart
        real(dp), intent(in) :: field, s(:), density(:), temperature(:)
        integer, intent(in) :: nfp
        type(ec_flux_medium_t), intent(out) :: medium
        integer, intent(out) :: status
        integer, parameter :: nt = 64, nz = 48
        type(flux_point_t) :: p
        integer :: i, j
        call cubic_spline_init(s, reshape([density, temperature], [size(s), 2]), medium%profiles, &
            status)
        if (status /= 0) return
        if (any(density < 0) .or. any(temperature <= 0)) then
            status = 4; return
        end if
        medium%chart => chart; medium%field = field; medium%nfp = nfp
        medium%hottest = maxval(temperature)
        allocate (medium%edge(3, 0:nt, 0:nz*nfp))
        !$omp parallel do default(none) shared(medium, chart, nfp) private(i, j, p)
        do j = 0, nz*nfp
            do i = 0, nt
                call chart%evaluate(1.0_dp, twopi*i/nt, twopi*j/(nz*nfp), p)
                medium%edge(:, i, j) = p%x
            end do
        end do
        !$omp end parallel do
        medium%length = sum(norm2(medium%edge(1:2, :, 0), dim=1))/(nt + 1)
    end subroutine ec_flux_medium

    real(dp) function ec_axis_field(medium)
        !! |B| [T] on the axis at zeta = 0: poloidal means on s = 0.04, 0.08 and 0.12 continued to
        !! s = 0. VMEC files have an error of the order of 1 percent in the field on the axis
        !! itself.
        type(ec_flux_medium_t), intent(in) :: medium
        integer, parameter :: nt = 64
        real(dp), parameter :: weight(3) = [3.0_dp, -3.0_dp, 1.0_dp]
        type(ec_point_t) :: point
        real(dp) :: rho
        integer :: i, j
        ec_axis_field = 0
        do i = 1, 3
            rho = sqrt(0.04_dp*i)
            do j = 1, nt
                call medium%evaluate([rho*cos(twopi*j/nt), rho*sin(twopi*j/nt), 0.0_dp], point)
                ec_axis_field = ec_axis_field + weight(i)*norm2(point%b)/nt
            end do
        end do
    end function ec_axis_field

    subroutine flux_evaluate(self, y, point)
        class(ec_flux_medium_t), intent(in) :: self
        real(dp), intent(in) :: y(3)
        type(ec_point_t), intent(out) :: point
        type(flux_point_t) :: p
        real(dp) :: rho, c, s, b(3), bu(3, 3), values(2), slopes(2)
        rho = norm2(y(:2))
        c = 1; s = 0
        if (rho > 0) then
            c = y(1)/rho; s = y(2)/rho
        end if
        point%inside = rho <= 1 + 1.0e-9_dp
        rho = max(rho, 1.0e-6_dp)
        call self%chart%evaluate(min(rho, 1.0_dp), atan2(s, c), y(3), p)
        call field_jet(p, b, bu)
        point%rho = rho; point%x = p%x
        point%xy = regular(p%xu, c, s, min(rho, 1.0_dp))
        point%b = self%field*b
        ! Outside, a vacuum with straight rays that no longer count
        if (.not. point%inside) return
        point%by = self%field*regular(bu, c, s, min(rho, 1.0_dp))
        call cubic_spline_eval(self%profiles, min(rho, 1.0_dp)**2, values, slopes)
        point%density = max(values(1), 0.0_dp); point%temperature = max(values(2), 1.0_dp)
        point%ny = [2*y(1), 2*y(2), 0.0_dp]*slopes(1)
    end subroutine flux_evaluate

    pure function regular(d, c, s, rho) result(r)
        !! Derivatives in (rho cos theta, rho sin theta, zeta) from those in (rho, theta, zeta)
        real(dp), intent(in) :: d(3, 3), c, s, rho
        real(dp) :: r(3, 3)
        r(:, 1) = c*d(:, 1) - s*d(:, 2)/rho
        r(:, 2) = s*d(:, 1) + c*d(:, 2)/rho
        r(:, 3) = d(:, 3)
    end function regular

    pure subroutine field_jet(p, b, bu)
        type(flux_point_t), intent(in) :: p
        real(dp), intent(out) :: b(3), bu(3, 3)
        associate (x => p%xu, y => p%xuu, l => p%lam)
            call ec_chart_field(x(1, 1), x(2, 1), x(3, 1), x(1, 2), x(2, 2), x(3, 2), x(1, 3), &
                x(2, 3), x(3, 3), y(1, 1, 1), y(2, 1, 1), y(3, 1, 1), y(1, 1, 2), y(2, 1, 2), &
                y(3, 1, 2), y(1, 2, 2), y(2, 2, 2), y(3, 2, 2), y(1, 1, 3), y(2, 1, 3), &
                y(3, 1, 3), y(1, 2, 3), y(2, 2, 3), y(3, 2, 3), y(1, 3, 3), y(2, 3, 3), &
                y(3, 3, 3), p%psi1, p%psi2, p%iota, p%iota1, l(1), l(2), l(3), l(4), l(5), l(6), &
                l(7), b(1), b(2), b(3), bu(1, 1), bu(2, 1), bu(3, 1), bu(1, 2), bu(2, 2), &
                bu(3, 2), bu(1, 3), bu(2, 3), bu(3, 3))
        end associate
    end subroutine field_jet

    subroutine ec_enter(medium, wave, x0, d0, z0, status, dx0, dd0, dscale, dz0)
        !! State of the ray at the first point where the line x0 + l d0, l > 0, enters the plasma,
        !! with Snell's law, and its tangents dz0 for the directions of x0, of the unit vector d0
        !! and of the scales.
        type(ec_flux_medium_t), intent(in) :: medium
        type(ec_wave_t), intent(in) :: wave
        real(dp), intent(in) :: x0(3), d0(3)
        real(dp), intent(out) :: z0(EC_STATE)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: dx0(:, :), dd0(:, :), dscale(:, :)
        real(dp), intent(out), optional :: dz0(:, :)
        type(flux_point_t) :: p
        type(ec_point_t) :: point
        real(dp) :: u(2), l, best, near, step(3), n(3), size_n, dn(3), du(3)
        real(dp), allocatable :: dfield(:, :), dnormal(:, :)
        integer :: i, j, k, nt, nz, it
        nt = ubound(medium%edge, 2); nz = ubound(medium%edge, 3)
        z0 = 0
        best = huge(1.0_dp)
        do j = 1, nz
            do i = 1, nt
                associate (a => medium%edge(:, i - 1, j - 1), b => medium%edge(:, i, j - 1), &
                    c => medium%edge(:, i, j), d => medium%edge(:, i - 1, j))
                    near = min(crossing(a, b, c), crossing(a, c, d))
                    if (near < best) then
                        best = near; u = twopi*[(i - 0.5_dp)/nt, (j - 0.5_dp)/nz]
                    end if
                end associate
            end do
        end do
        status = EC_MISSED
        if (best >= huge(1.0_dp)) return
        l = best
        do it = 1, 30
            call medium%chart%evaluate(1.0_dp, u(1), u(2), p)
            step = ec_solve(reshape([p%xu(:, 2), p%xu(:, 3), -d0], [3, 3]), x0 + l*d0 - p%x)
            u = u + step(1:2); l = l + step(3)
            if (norm2(step) < 1.0e-13_dp*(1 + abs(l))) exit
        end do
        if (norm2(step) > 1.0e-9_dp .or. l <= 0) return
        z0(1:3) = [cos(u(1)), sin(u(1)), u(2)]
        call medium%evaluate(z0(1:3), point)
        call medium%chart%evaluate(1.0_dp, u(1), u(2), p)
        n = cross(p%xu(:, 2), p%xu(:, 3))
        size_n = sign(norm2(n), dot_product(n, d0)) ! the normal points into the plasma, like d0
        n = n/size_n
        if (.not. present(dz0)) then
            call ec_refract(wave, point, n, d0, z0(4:6), status)
            return
        end if
        allocate (dfield(4, size(dz0, 2)), dnormal(3, size(dz0, 2)))
        dz0 = 0
        do k = 1, size(dz0, 2)
            du = ec_solve(reshape([p%xu(:, 2), p%xu(:, 3), -d0], [3, 3]), dx0(:, k) + l*dd0(:, k))
            dz0(1:3, k) = [-sin(u(1))*du(1), cos(u(1))*du(1), du(2)]
            dn = cross(p%xuu(:, 2, 2)*du(1) + p%xuu(:, 2, 3)*du(2), p%xu(:, 3)) &
                + cross(p%xu(:, 2), p%xuu(:, 2, 3)*du(1) + p%xuu(:, 3, 3)*du(2))
            dn = dn/size_n
            dnormal(:, k) = dn - n*dot_product(n, dn)
            dfield(1:3, k) = matmul(point%by, dz0(1:3, k)); dfield(4, k) = 0
        end do
        call ec_refract(wave, point, n, d0, z0(4:6), status, dfield, dscale, dnormal, dd0, &
            dz0(4:6, :))
    contains
        real(dp) function crossing(a, b, c)
            ! Distance along the line to the triangle, huge without a crossing
            real(dp), intent(in) :: a(3), b(3), c(3)
            real(dp) :: q(3), e1(3), e2(3), pv(3), det, s, t
            crossing = huge(1.0_dp)
            e1 = b - a; e2 = c - a
            pv = cross(d0, e2); det = dot_product(e1, pv)
            if (abs(det) < tiny(1.0_dp)) return
            q = x0 - a
            s = dot_product(q, pv)/det
            q = cross(q, e1)
            t = dot_product(d0, q)/det
            if (s < 0 .or. t < 0 .or. s + t > 1) return
            s = dot_product(e2, q)/det
            if (s > 0) crossing = s
        end function crossing
    end subroutine ec_enter

    subroutine ec_heat(medium, beam, edges, result, gradient)
        !! Fractions of the launched power absorbed between the labels edges(k) and edges(k+1).
        type(ec_flux_medium_t), intent(in) :: medium
        type(ec_beam_t), intent(in) :: beam
        real(dp), intent(in) :: edges(:)
        type(ec_result_t), intent(out) :: result
        logical, intent(in), optional :: gradient
        type(ec_ray_t), allocatable :: rays(:)
        real(dp), allocatable :: weight(:), x0(:, :), d0(:, :), share(:, :), sums(:, :), dsums(:, &
            :, :)
        integer, allocatable :: status(:)
        logical :: wanted
        integer :: k, n
        wanted = .false.
        if (present(gradient)) wanted = gradient
        call beam_rays(beam, weight, x0, d0)
        n = size(weight)
        allocate (rays(n), share(size(edges) - 1, n), sums(EC_OUTPUTS, n), status(n))
        allocate (dsums(EC_OUTPUTS, EC_PARAMETERS, n))
        !$omp parallel do default(none) schedule(dynamic) private(k) &
        !$omp shared(n, medium, beam, edges, x0, d0, rays, share, sums, dsums, status, wanted)
        do k = 1, n
            call one_ray(medium, beam, x0(:, k), d0(:, k), edges, wanted, rays(k), share(:, k), &
                sums(:, k), dsums(:, :, k), status(k))
        end do
        !$omp end parallel do
        result%power = matmul(share, weight)
        do k = 1, n
            if (status(k) /= EC_OK .and. result%status == EC_OK) result%status = status(k)
            if (status(k) /= EC_OK .and. sums(1, k) <= 0) result%lost = result%lost + weight(k)
            result%hamiltonian = max(result%hamiltonian, rays(k)%hamiltonian)
            result%derivative(:3, :) = result%derivative(:3, :) + weight(k)*dsums(:3, :, k)
        end do
        result%absorbed = dot_product(weight, sums(1, :))
        if (result%absorbed > 0) then
            result%mean = dot_product(weight, sums(2, :))/result%absorbed
            result%width = sqrt(max(dot_product(weight, sums(3, :))/result%absorbed &
                - result%mean**2, 0.0_dp))
        end if
        k = n
        result%depth = sums(4, k); result%derivative(4, :) = dsums(4, :, k)
        result%axis = rays(k)
    end subroutine ec_heat

    subroutine one_ray(medium, beam, x0, d0, edges, gradient, ray, share, sums, dsums, status)
        type(ec_flux_medium_t), intent(in) :: medium
        type(ec_beam_t), intent(in) :: beam
        real(dp), intent(in) :: x0(3), d0(3), edges(:)
        logical, intent(in) :: gradient
        type(ec_ray_t), intent(out) :: ray
        real(dp), intent(out) :: share(:), sums(EC_OUTPUTS), dsums(EC_OUTPUTS, EC_PARAMETERS)
        integer, intent(out) :: status
        real(dp) :: z0(EC_STATE), dx0(3, EC_PARAMETERS), dd0(3, EC_PARAMETERS), unit(3)
        real(dp) :: dscale(EC_SCALES, EC_PARAMETERS), dz0(EC_STATE, EC_PARAMETERS)
        real(dp), allocatable :: dz(:, :)
        integer :: k, last
        share = 0; sums = 0; dsums = 0
        dx0 = 0; dd0 = 0; dscale = 0
        do k = 1, 3
            unit = 0; unit(k) = 1
            dx0(:, k) = unit
            dx0(:, 3 + k) = cross(unit, x0 - beam%position)
            dd0(:, 3 + k) = cross(unit, d0)
        end do
        do k = 1, EC_SCALES
            dscale(k, 6 + k) = 1
        end do
        call ec_enter(medium, beam%wave, x0, d0, z0, status, dx0, dd0, dscale, dz0)
        if (status /= EC_OK) return
        call ec_trace(medium, beam%wave, z0(1:3), z0(4:6), ray)
        status = ray%status
        call ec_deposit(ray, edges, share)
        last = size(ray%t)
        sums = [1 - exp(-ray%z(7, last)), ray%z(8, last), ray%z(9, last), ray%z(7, last)]
        if (.not. gradient) return
        call ec_trace_tangent(medium, beam%wave, ray, dz0, dscale, dz)
        dsums(1, :) = exp(-ray%z(7, last))*dz(7, :)
        dsums(2, :) = dz(8, :); dsums(3, :) = dz(9, :); dsums(4, :) = dz(7, :)
    end subroutine one_ray

    subroutine ec_deposit(ray, edges, share)
        !! The decrease of the power along the ray, sorted into the shells. The sum over the shells
        !! that cover the path is 1 - exp(-tau) to rounding. Between two steps the path is a chord
        !! and the optical depth linear.
        type(ec_ray_t), intent(in) :: ray
        real(dp), intent(in) :: edges(:)
        real(dp), intent(out) :: share(:)
        integer, parameter :: parts = 16
        real(dp) :: rho(0:parts), power(0:parts), s, low, high, below, above
        integer :: i, j, k
        share = 0
        do i = 1, size(ray%t) - 1
            if (ray%z(7, i + 1) <= ray%z(7, i)) cycle
            do j = 0, parts
                s = j/real(parts, dp)
                rho(j) = min(norm2((1 - s)*ray%z(1:2, i) + s*ray%z(1:2, i + 1)), edges(size(edges)))
                power(j) = exp(-(1 - s)*ray%z(7, i) - s*ray%z(7, i + 1))
            end do
            do j = 1, parts
                low = min(rho(j - 1), rho(j)); high = max(rho(j - 1), rho(j))
                do k = 1, size(share)
                    below = max(low, edges(k)); above = min(high, edges(k + 1))
                    if (high - low > 1.0e-12_dp) then
                        if (above > below) share(k) = share(k) &
                            + (power(j - 1) - power(j))*(above - below)/(high - low)
                    else if (low >= edges(k) .and. (low < edges(k + 1) .or. k == size(share))) then
                        share(k) = share(k) + power(j - 1) - power(j)
                        exit
                    end if
                end do
            end do
        end do
    end subroutine ec_deposit

    subroutine beam_rays(beam, weight, x0, d0)
        ! Gauss-Legendre rings in the enclosed power P = 1 - exp(-2 r^2/w^2) and, with weight 0, the
        ! central ray as the last one
        type(ec_beam_t), intent(in) :: beam
        real(dp), allocatable, intent(out) :: weight(:), x0(:, :), d0(:, :)
        real(dp) :: axis(3), e1(3), e2(3), offset(3), x(beam%rings), w(beam%rings), r, angle
        integer :: i, j, k, n
        axis = beam%direction/norm2(beam%direction)
        e1 = 0; e1(minloc(abs(axis), 1)) = 1
        e1 = e1 - axis*dot_product(axis, e1); e1 = e1/norm2(e1)
        e2 = cross(axis, e1)
        n = 1
        if (beam%radius > 0) n = beam%rings*beam%spokes + 1
        allocate (weight(n), x0(3, n), d0(3, n))
        weight(n) = 1; x0(:, n) = beam%position; d0(:, n) = axis
        if (n == 1) return
        weight(n) = 0
        call gauss_legendre(beam%rings, x, w)
        k = 0
        do i = 1, beam%rings
            r = beam%radius*sqrt(-log((1 - x(i))/2)/2)
            do j = 1, beam%spokes
                k = k + 1
                angle = twopi*(j + 0.5_dp*mod(i, 2))/beam%spokes
                offset = r*(cos(angle)*e1 + sin(angle)*e2)
                weight(k) = w(i)/2/beam%spokes
                x0(:, k) = beam%position + offset
                d0(:, k) = axis
                if (abs(beam%focus) > 0) then
                    d0(:, k) = sign(1.0_dp, beam%focus)*(beam%focus*axis - offset)
                    d0(:, k) = d0(:, k)/norm2(d0(:, k))
                end if
            end do
        end do
    end subroutine beam_rays

    function ec_shell_volumes(medium, edges) result(volume)
        !! Volumes [m^3] between the labels edges
        type(ec_flux_medium_t), intent(in) :: medium
        real(dp), intent(in) :: edges(:)
        real(dp) :: volume(size(edges) - 1)
        integer, parameter :: order = 4
        real(dp) :: x(order), w(order), rho(order, size(volume))
        real(dp), allocatable :: slope(:), unused(:)
        integer :: k
        call gauss_legendre(order, x, w)
        do k = 1, size(volume)
            rho(:, k) = (edges(k) + edges(k + 1) + x*(edges(k + 1) - edges(k)))/2
        end do
        call volumes(medium%chart, medium%nfp, reshape(rho, [size(rho)]), slope, unused)
        volume = matmul(w, reshape(slope, shape(rho)))*(edges(2:) - edges(:size(volume)))/2
    end function ec_shell_volumes

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_ec_deposition
