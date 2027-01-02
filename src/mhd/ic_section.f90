module milca_ic_section
    ! Plasma of a plane through a torus for the wave equation of ion cyclotron waves: field and flux
    ! label, profiles, wall and antenna (docs/ion-cyclotron-waves.md).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field
    use milca_flux_label, only: flux_label_build
    use milca_flux_line, only: flux_space_t
    use milca_ic_dielectric, only: ic_species_t, ic_state
    use milca_ic_full_wave, only: ic_plane_t, IC_VACUUM, IC_PLASMA, IC_WALL
    implicit none
    private
    public :: ic_geometry_t, ic_solovev_t, ic_chart_t, ic_chart, ic_contour_t
    public :: ic_profiles_t, ic_antenna_t, ic_fill, ic_shares

    real(dp), parameter :: pi = acos(-1.0_dp)

    !> Closed surface in the plane: points (R, Z) [m], field [T] along R, phi, Z, slope of |B| along
    !> the field [T/m] and volume per step of the angle and per d rho [m^3]
    type :: ic_contour_t
        real(dp), allocatable :: at(:, :), b(:, :), slope(:), weight(:)
    end type ic_contour_t

    !> Label rho, 0 at the axis, 1 at the edge, larger outside, in the plane at one toroidal angle
    type, abstract :: ic_geometry_t
    contains
        procedure(geometry_place), deferred :: place
        procedure(geometry_contour), deferred :: contour
    end type ic_geometry_t

    abstract interface
        subroutine geometry_place(self, at, rho, b)
            import :: ic_geometry_t, dp
            class(ic_geometry_t), intent(in) :: self
            real(dp), intent(in) :: at(2)
            real(dp), intent(out) :: rho, b(3)
        end subroutine geometry_place
        subroutine geometry_contour(self, rho, n, c)
            import :: ic_geometry_t, ic_contour_t, dp
            class(ic_geometry_t), intent(in) :: self
            real(dp), intent(in) :: rho
            integer, intent(in) :: n
            type(ic_contour_t), intent(out) :: c
        end subroutine geometry_contour
    end interface

    !> Flux of Solov'ev, psi = (R Z/(R0 k))^2 + (R^2 - R0^2)^2/(4 R0^2), rho = sqrt(psi/psi_edge).
    !> The edge meets the midplane at R0 + minor
    type, extends(ic_geometry_t) :: ic_solovev_t
        real(dp) :: major = 1, minor = 0.3_dp, elongation = 1, field = 1, safety = 1
    contains
        procedure :: place => solovev_place
        procedure :: contour => solovev_contour
    end type ic_solovev_t

    !> Nested equilibrium, rho is the root of the normalised toroidal flux. Outside, the distance to
    !> the edge over the minor radius is added to 1 and the field is that of the edge
    type, extends(ic_geometry_t) :: ic_chart_t
        type(flux_space_t) :: space
        real(dp) :: unit = 1, angle = 0, minor = 1
    contains
        procedure :: place => chart_place
        procedure :: contour => chart_contour
    end type ic_chart_t

    !> Densities [m^-3] and temperatures [eV] of the species at equidistant rho from 0 to 1, linear
    !> between them. Outside, densities fall by e over `decay` of rho and temperatures stay
    type :: ic_profiles_t
        real(dp), allocatable :: density(:, :), parallel(:, :), perpendicular(:, :)
        real(dp) :: decay = 0.02_dp, lowest = 0 !! density of the electrons where vacuum begins
        real(dp) :: wall = 1.1_dp !! rho
    contains
        procedure :: at => profiles_at
    end type ic_profiles_t

    !> Layer of current along the surfaces at the label rho, on the side of large R, Gaussian in
    !> rho^2 with the half width `width` in rho, and along Z with the height. rho = 0: along Z at the
    !> radius major
    type :: ic_antenna_t
        real(dp) :: rho = 0, major = 0, centre = 0, width = 0.02_dp, height = 1
    end type ic_antenna_t
contains
    subroutine solovev_place(self, at, rho, b)
        class(ic_solovev_t), intent(in) :: self
        real(dp), intent(in) :: at(2)
        real(dp), intent(out) :: rho, b(3)
        real(dp) :: edge
        associate (r => at(1), z => at(2), r0 => self%major, k => self%elongation)
            edge = ((r0 + self%minor)**2 - r0**2)**2/(4*r0**2)
            rho = sqrt(((r*z/(r0*k))**2 + (r**2 - r0**2)**2/(4*r0**2))/edge)
            b = self%field*[-r*z/(r0**2*k)/self%safety, r0/r, &
                k*(2*(z/(r0*k))**2 + (r/r0)**2 - 1)/(2*self%safety)]
        end associate
    end subroutine solovev_place

    subroutine solovev_contour(self, rho, n, c)
        class(ic_solovev_t), intent(in) :: self
        real(dp), intent(in) :: rho
        integer, intent(in) :: n
        type(ic_contour_t), intent(out) :: c
        real(dp) :: t, s, r, label, gradient(2), h, step(3), plus, minus, b(3)
        integer :: i
        allocate (c%at(2, n), c%b(3, n), c%slope(n), c%weight(n))
        associate (r0 => self%major, k => self%elongation)
            s = rho*((r0 + self%minor)**2 - r0**2)
            do i = 1, n
                t = 2*pi*(i - 0.5_dp)/n
                ! R^2 - R0^2 = s cos t, 2 R Z/k = s sin t
                r = sqrt(r0**2 + s*cos(t))
                c%at(:, i) = [r, k*s*sin(t)/(2*r)]
                call self%place(c%at(:, i), label, c%b(:, i))
                ! d(R, Z)/d(rho, t): R dR dZ = s k/(4 R) ds dt
                c%weight(i) = 2*pi*(2*pi/n)*s*k/(4*r)*(s/max(rho, 1.0e-12_dp))
                h = 1.0e-5_dp*self%minor
                gradient = 0
                step = [h, 0.0_dp, 0.0_dp]
                call self%place(c%at(:, i) + step(:2), label, b); plus = norm2(b)
                call self%place(c%at(:, i) - step(:2), label, b); minus = norm2(b)
                gradient(1) = (plus - minus)/(2*h)
                call self%place(c%at(:, i) + step([2, 1]), label, b); plus = norm2(b)
                call self%place(c%at(:, i) - step([2, 1]), label, b); minus = norm2(b)
                gradient(2) = (plus - minus)/(2*h)
                c%slope(i) = (c%b(1, i)*gradient(1) + c%b(3, i)*gradient(2))/norm2(c%b(:, i))
            end do
        end associate
    end subroutine solovev_contour

    subroutine ic_chart(eq, nfp, unit, angle, axisymmetric, geometry)
        !! unit: field [T] of the chart, angle: of the plane. eq has to outlive geometry
        class(flux_equilibrium_t), intent(in), target :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: unit, angle
        logical, intent(in) :: axisymmetric
        type(ic_chart_t), intent(out) :: geometry
        type(ic_contour_t) :: edge
        geometry%space%axisymmetric = axisymmetric
        call flux_label_build(eq, nfp, geometry%space%label, axisymmetric)
        geometry%unit = unit; geometry%angle = angle
        call geometry%contour(1.0_dp, 64, edge)
        geometry%minor = (maxval(edge%at(1, :)) - minval(edge%at(1, :)))/2
    end subroutine ic_chart

    subroutine chart_place(self, at, rho, b)
        class(ic_chart_t), intent(in) :: self
        real(dp), intent(in) :: at(2)
        real(dp), intent(out) :: rho, b(3)
        type(flux_point_t) :: p
        real(dp) :: u(3), miss
        call self%space%find([at(1)*cos(self%angle), at(1)*sin(self%angle), at(2)], u, p, miss)
        rho = u(1) + miss/self%minor
        b = self%unit*cylindrical(flux_field(p), atan2(p%x(2), p%x(1)))
    end subroutine chart_place

    pure function cylindrical(v, phi) result(c)
        real(dp), intent(in) :: v(3), phi
        real(dp) :: c(3)
        c = [v(1)*cos(phi) + v(2)*sin(phi), v(2)*cos(phi) - v(1)*sin(phi), v(3)]
    end function cylindrical

    subroutine chart_contour(self, rho, n, c)
        class(ic_chart_t), intent(in) :: self
        real(dp), intent(in) :: rho
        integer, intent(in) :: n
        type(ic_contour_t), intent(out) :: c
        type(flux_point_t) :: p, q(2)
        real(dp) :: t, b(3), jacobian, h, across(3)
        integer :: i
        allocate (c%at(2, n), c%b(3, n), c%slope(n), c%weight(n))
        h = 1.0e-4_dp
        do i = 1, n
            t = 2*pi*(i - 0.5_dp)/n
            call self%space%label%eq%evaluate(rho, t, self%angle, p)
            b = self%unit*flux_field(p)
            c%at(:, i) = [norm2(p%x(:2)), p%x(3)]
            c%b(:, i) = cylindrical(b, atan2(p%x(2), p%x(1)))
            across = [p%xu(2, 2)*p%xu(3, 3) - p%xu(3, 2)*p%xu(2, 3), &
                p%xu(3, 2)*p%xu(1, 3) - p%xu(1, 2)*p%xu(3, 3), &
                p%xu(1, 2)*p%xu(2, 3) - p%xu(2, 2)*p%xu(1, 3)]
            jacobian = dot_product(p%xu(:, 1), across)
            c%weight(i) = abs(jacobian)*2*pi*2*pi/n
            ! Along the field the angles change by B . grad u = B . (x_rho x ...)/J
            call self%space%label%eq%evaluate(rho, t + h*angle_rate(p, b, 2), self%angle &
                + h*angle_rate(p, b, 3), q(1))
            call self%space%label%eq%evaluate(rho, t - h*angle_rate(p, b, 2), self%angle &
                - h*angle_rate(p, b, 3), q(2))
            c%slope(i) = self%unit*(norm2(flux_field(q(1))) - norm2(flux_field(q(2))))/(2*h)
        end do
    contains
        pure real(dp) function angle_rate(p, b, k)
            ! b . grad u^k of the unit vector of the field
            type(flux_point_t), intent(in) :: p
            real(dp), intent(in) :: b(3)
            integer, intent(in) :: k
            integer :: i, j
            i = mod(k, 3) + 1; j = mod(k + 1, 3) + 1
            angle_rate = dot_product(b, [p%xu(2, i)*p%xu(3, j) - p%xu(3, i)*p%xu(2, j), &
                p%xu(3, i)*p%xu(1, j) - p%xu(1, i)*p%xu(3, j), &
                p%xu(1, i)*p%xu(2, j) - p%xu(2, i)*p%xu(1, j)])/(jacobian*norm2(b))
        end function angle_rate
    end subroutine chart_contour

    pure subroutine profiles_at(self, rho, density, parallel, perpendicular)
        class(ic_profiles_t), intent(in) :: self
        real(dp), intent(in) :: rho
        real(dp), intent(out) :: density(:), parallel(:), perpendicular(:)
        real(dp) :: y
        integer :: i, n
        n = size(self%density, 1)
        y = min(rho, 1.0_dp)*(n - 1)
        i = min(int(y), n - 2); y = y - i
        density = (1 - y)*self%density(i + 1, :) + y*self%density(i + 2, :)
        parallel = (1 - y)*self%parallel(i + 1, :) + y*self%parallel(i + 2, :)
        perpendicular = (1 - y)*self%perpendicular(i + 1, :) + y*self%perpendicular(i + 2, :)
        if (rho > 1) density = density*exp(-(rho - 1)/self%decay)
    end subroutine profiles_at

    subroutine ic_fill(geometry, profiles, antenna, p, rho)
        !! Region, field, species and antenna at the points of the plane, and their labels
        class(ic_geometry_t), intent(in) :: geometry
        type(ic_profiles_t), intent(in) :: profiles
        type(ic_antenna_t), intent(in) :: antenna
        type(ic_plane_t), intent(inout) :: p
        real(dp), allocatable, intent(out) :: rho(:, :)
        real(dp), dimension(size(p%species)) :: n, t, s
        real(dp) :: at(2), near(4), b(3), cell(2), gradient(2), shape
        integer :: i, j, k, electrons, m(2)
        m = ubound(p%region)
        electrons = minloc(p%species%charge, 1)
        cell = p%size/m
        allocate (rho(m(1), m(2)))
        !$omp parallel do collapse(2) schedule(dynamic) default(none) &
        !$omp shared(geometry, profiles, antenna, p, rho, m, electrons, cell) &
        !$omp private(n, t, s, at, near, b, gradient, shape, i, j, k)
        do j = 1, m(2)
            do i = 1, m(1)
                at = p%corner + cell*([i, j] - 0.5_dp)
                call geometry%place(at, rho(i, j), b)
                p%b(:, i, j) = b
                p%region(i, j) = IC_WALL
                p%current(:, i, j) = 0
                if (rho(i, j) > profiles%wall) cycle
                call profiles%at(rho(i, j), n, t, s)
                p%region(i, j) = merge(IC_PLASMA, IC_VACUUM, n(electrons) > profiles%lowest)
                p%state(:, i, j) = ic_state(p%species, p%omega, norm2(b), n, t, s)
                shape = exp(-((at(2) - antenna%centre)/(antenna%height/2))**2)
                if (antenna%rho > 0) then
                    do k = 1, 4
                        call geometry%place(at + 1.0e-3_dp*cell*[merge(3 - 2*k, 0, k < 3), &
                            merge(7 - 2*k, 0, k > 2)], near(k), b)
                    end do
                    gradient = [near(1) - near(2), near(3) - near(4)]/cell
                    shape = merge(shape, 0.0_dp, gradient(1) > 0)
                    gradient = gradient/max(norm2(gradient), tiny(1.0_dp))
                    shape = shape*exp(-((rho(i, j)**2 - antenna%rho**2) &
                        /(2*antenna%rho*antenna%width))**2)
                else
                    gradient = [1, 0]
                    shape = shape*exp(-((at(1) - antenna%major)/antenna%width)**2)
                end if
                p%current(1, i, j) = -gradient(2)*shape; p%current(3, i, j) = gradient(1)*shape
            end do
        end do
        !$omp end parallel do
    end subroutine ic_fill

    subroutine ic_shares(geometry, p, edges, power, volume, deposit)
        !! Volumes [m^3] of the shells between the labels `edges` in an axisymmetric plane, and the
        !! parts of power(species, i, j) [per m^3] in them. Cells on an edge are divided into 8 x 8
        class(ic_geometry_t), intent(in) :: geometry
        type(ic_plane_t), intent(in) :: p
        real(dp), intent(in) :: edges(0:), power(:, :, :)
        real(dp), intent(out) :: volume(:), deposit(:, :)
        integer, parameter :: parts = 8
        real(dp) :: cell(2), at(2), rho, b(3), dv
        integer :: i, j, k, l, s, m(2)
        m = ubound(p%region); cell = p%size/m
        volume = 0; deposit = 0
        !$omp parallel do collapse(2) default(none) schedule(dynamic) reduction(+:volume, deposit) &
        !$omp shared(geometry, p, edges, power, cell, m) private(at, rho, b, dv, i, j, k, l, s)
        do j = 1, m(2)
            do i = 1, m(1)
                do l = 1, parts
                    do k = 1, parts
                        at = p%corner + cell*([i, j] - 1 + ([k, l] - 0.5_dp)/parts)
                        call geometry%place(at, rho, b)
                        s = count(edges(0:) <= rho)
                        if (s < 1 .or. s > ubound(edges, 1)) cycle
                        dv = 2*pi*at(1)*product(cell)/parts**2
                        volume(s) = volume(s) + dv
                        deposit(:, s) = deposit(:, s) + dv*power(:, i, j)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine ic_shares
end module milca_ic_section
