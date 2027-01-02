module milca_profile_geometry
    !! Surface averages that the profile transport needs (docs/profile-transport.md), on the
    !! nodes rho = edge k/n, k = 0, ..., n, and on the faces halfway between them.
    !! rho = sqrt(s), s the normalised toroidal flux.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_quadrature, only: gauss_legendre
    use milca_flux_chart, only: flux_equilibrium_t
    use milca_bootstrap_current, only: bootstrap_surface_t, bootstrap_chart_surfaces
    use milca_bootstrap_leaves, only: bootstrap_circular_trapped
    implicit none
    private
    public :: profile_geometry_t, geometry_ellipse, geometry_chart, geometry_table, interpolate
    public :: volumes, shell_volumes

    real(dp), parameter :: pi = acos(-1.0_dp), mu0 = 4.0e-7_dp*pi

    type :: profile_geometry_t
        integer :: n = 0
        real(dp) :: edge = 1 !! rho of the outermost node
        real(dp) :: major = 0, field = 0 !! R [m], B [T] of the transport laws
        real(dp), allocatable :: rho(:), volume(:) !! nodes 0:n, volumes of their cells [m^3]
        !> Faces 1:n: V' <|grad rho|^2> [m], r = local minor radius [m], r', q, magnetic shear
        real(dp), allocatable :: area(:), radius(:), slope(:), q(:), shear(:)
        !> Nodes 0:n: parallel current density [A/m^2], trapped fraction
        real(dp), allocatable :: current(:), trapped(:)
        !> Faces 1:n if the turbulence follows from field lines (milca_itg_lines): threshold in
        !! R/L_Ti without density gradient at T_i = T_e and chi_i/(sqrt(m/e) T_i^1.5) per unit of
        !! R/L_Ti above it [T^-2 m^-1]
        real(dp), allocatable :: line_limit(:), line_strength(:)
        !> Likewise chi_e/(sqrt(m_e/e) T_e^1.5) [T^-2 m^-1] and the exponents of the gradient, of
        !! eta_e - 1 and of Z_eff T_e/T_i
        real(dp), allocatable :: line_electron(:, :)
    end type profile_geometry_t
contains
    pure subroutine prepare(n, edge, major, field, self, x, h)
        integer, intent(in) :: n
        real(dp), intent(in) :: edge, major, field
        type(profile_geometry_t), intent(out) :: self
        real(dp), allocatable, intent(out) :: x(:)
        real(dp), intent(out) :: h
        integer :: k
        self%n = n; self%edge = edge; self%major = major; self%field = field
        h = edge/n
        allocate (self%rho(0:n), self%volume(0:n), self%current(0:n), self%trapped(0:n), &
            source=0.0_dp)
        self%rho = [(k*h, k=0, n)]
        x = [((k - 0.5_dp)*h, k=1, n)]
    end subroutine prepare

    pure subroutine geometry_ellipse(major, minor, elongation, field, iota, n, edge, self)
        !! Similar concentric ellipses with the half axes minor rho and elongation minor rho.
        !! iota: ascending coefficients in s.
        real(dp), intent(in) :: major, minor, elongation, field, iota(:), edge
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: self
        real(dp), allocatable :: x(:)
        real(dp) :: h, slope, eps
        integer :: k
        call prepare(n, edge, major, field, self, x, h)
        slope = 4*pi**2*major*minor**2*elongation
        associate (r => self%rho)
            self%volume = slope*r*h
            self%volume(0) = slope*h**2/8
            self%volume(n) = slope*(edge - h/4)*h/2
        end associate
        self%area = slope*x*(1 + 1/elongation**2)/(2*minor**2)
        self%radius = minor*x
        self%slope = spread(minor, 1, n)
        allocate (self%q(n), self%shear(n))
        do k = 1, n
            self%q(k) = 1/abs(series(x(k)**2, 0))
            self%shear(k) = -2*x(k)**2*series(x(k)**2, 1)/series(x(k)**2, 0)
        end do
        do k = 0, n
            ! Enclosed current from q = pi minor^2 rho^2 B (1 + elongation^2)/(mu0 R I)
            self%current(k) = field*(1 + elongation**2)/(mu0*major*elongation) &
                *(series(self%rho(k)**2, 0) + self%rho(k)**2*series(self%rho(k)**2, 1))
            eps = minor*self%rho(k)/major
            self%trapped(k) = circular_trapped(eps)
        end do
    contains
        pure real(dp) function series(s, order) result(value)
            real(dp), intent(in) :: s
            integer, intent(in) :: order
            integer :: i
            value = 0
            do i = size(iota) - 1, order, -1
                value = value*s + merge(i, 1, order == 1)*iota(i + 1)
            end do
        end function series
    end subroutine geometry_ellipse

    subroutine geometry_chart(eq, nfp, unit, major, n, edge, self, status)
        !! Any nested equilibrium, magnetic field in units of unit [T]. The local minor radius is
        !! that of the circular torus of major radius major [m] and equal volume.
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp, n
        real(dp), intent(in) :: unit, major, edge
        type(profile_geometry_t), intent(out) :: self
        integer, intent(out) :: status
        integer, parameter :: angles = 48
        type(bootstrap_surface_t), allocatable :: node(:), face(:)
        real(dp), allocatable :: x(:), slope(:), grad(:), enclosed(:), side(:), unused(:), volume(:)
        real(dp) :: h, d(2)
        integer :: k
        call prepare(n, edge, major, 0.0_dp, self, x, h)
        status = 1
        if (n < 4) return
        call bootstrap_chart_surfaces(eq, nfp, unit, self%rho(1:), angles, angles, node, status)
        if (status == 0) &
            call bootstrap_chart_surfaces(eq, nfp, unit, x, angles, angles, face, status)
        if (status /= 0) return
        call volumes(eq, nfp, self%rho(1:), slope, unused)
        call volumes(eq, nfp, x, side, grad)
        self%area = side*grad
        self%volume(1:) = slope*h
        ! V' is odd in rho: the cells at the ends take it at their centres
        self%volume(0) = side(1)*h/4
        self%volume(n) = (slope(n) + (side(n) - slope(n))/2)*h/2
        ! Volume inside the faces, r from V = 2 pi^2 R r^2
        allocate (volume(n))
        volume(1) = self%volume(0)
        do k = 2, n
            volume(k) = volume(k - 1) + self%volume(k - 1)
        end do
        self%radius = sqrt(volume/(2*pi**2*major))
        self%slope = side/(4*pi**2*major*self%radius)
        self%q = 1/abs(face%iota)
        allocate (self%shear(n))
        do k = 1, n
            d(1) = merge(node(max(k - 1, 1))%iota, face(1)%iota, k > 1)
            self%shear(k) = -(node(k)%iota - d(1))/merge(h, h/2, k > 1)*x(k)/face(k)%iota
        end do
        self%field = sqrt(node(n)%b2)
        self%trapped(1:) = node%trapped
        ! mu0 <J.B> = <B^2>/(G + iota I) (G I' - I G') with ' = d/dpsi
        allocate (enclosed(n))
        do k = 1, n
            associate (o => node(k), a => face(k))
                if (k < n) then
                    d = [face(k + 1)%i - a%i, face(k + 1)%g - a%g]/h
                else
                    d = [o%i - a%i, o%g - a%g]/(h/2)
                end if
                self%current(k) = sqrt(o%b2)/(o%g + o%iota*o%i)*(o%g*d(1) - o%i*d(2)) &
                    /(mu0*2*o%psi_s*self%rho(k))
            end associate
        end do
        self%current(0) = self%current(1)
        if (.not. all(ieee_is_finite(self%area))) status = 1
    end subroutine geometry_chart

    subroutine volumes(eq, nfp, rho, slope, grad)
        !! V' [m^3] and <|grad rho|^2> [m^-2]
        use milca_flux_chart, only: flux_point_t
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
        real(dp), intent(in) :: rho(:)
        real(dp), allocatable, intent(out) :: slope(:), grad(:)
        integer, parameter :: angles = 48
        type(flux_point_t) :: p
        real(dp) :: normal(3), jacobian
        integer :: k, i, j
        allocate (slope(size(rho)), grad(size(rho)), source=0.0_dp)
        !$omp parallel do default(none) shared(eq, nfp, rho, slope, grad) &
        !$omp private(p, normal, jacobian, i, j)
        do k = 1, size(rho)
            do j = 1, angles
                do i = 1, angles
                    call eq%evaluate(rho(k), 2*pi*i/angles, 2*pi*j/(angles*nfp), p)
                    associate (a => p%xu(:, 2), b => p%xu(:, 3))
                        normal = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), &
                            a(1)*b(2) - a(2)*b(1)]
                    end associate
                    jacobian = abs(dot_product(p%xu(:, 1), normal))
                    slope(k) = slope(k) + jacobian
                    grad(k) = grad(k) + dot_product(normal, normal)/jacobian
                end do
            end do
            grad(k) = grad(k)/slope(k)
            slope(k) = slope(k)*(2*pi)**2/angles**2
        end do
        !$omp end parallel do
    end subroutine volumes

    function shell_volumes(eq, nfp, edges) result(volume)
        !! Volumes [m^3] between the labels edges
        class(flux_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: nfp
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
        call volumes(eq, nfp, reshape(rho, [size(rho)]), slope, unused)
        volume = matmul(w, reshape(slope, shape(rho)))*(edges(2:) - edges(:size(volume)))/2
    end function shell_volumes

    pure subroutine geometry_table(major, field, knots, volume_slope, grad2, radius, safety, &
            n, edge, self)
        !! Averages given at the knots rho > 0, linear between them after division by the leading
        !! power of rho: V' [m^3], <|grad rho|^2> [m^-2], local minor radius [m], q
        real(dp), intent(in) :: major, field, knots(:), volume_slope(:), grad2(:), radius(:), &
            safety(:), edge
        integer, intent(in) :: n
        type(profile_geometry_t), intent(out) :: self
        real(dp), allocatable :: x(:)
        real(dp) :: h, eps, up, down
        integer :: k
        call prepare(n, edge, major, field, self, x, h)
        allocate (self%area(n), self%radius(n), self%slope(n), self%q(n), self%shear(n))
        do k = 1, n
            self%area(k) = x(k)*interpolate(knots, volume_slope/knots, x(k)) &
                *interpolate(knots, grad2, x(k))
            self%radius(k) = x(k)*interpolate(knots, radius/knots, x(k))
            up = x(k) + h/2; down = x(k) - h/2
            self%slope(k) = (up*interpolate(knots, radius/knots, up) &
                - down*interpolate(knots, radius/knots, down))/h
            self%q(k) = interpolate(knots, safety, x(k))
            self%shear(k) = x(k)/self%q(k) &
                *(interpolate(knots, safety, up) - interpolate(knots, safety, down))/h
        end do
        do k = 0, n
            self%volume(k) = self%rho(k)*interpolate(knots, volume_slope/knots, self%rho(k))*h
            eps = self%rho(k)*interpolate(knots, radius/knots, self%rho(k))/major
            self%trapped(k) = circular_trapped(eps)
        end do
        self%volume(0) = interpolate(knots, volume_slope/knots, h/4)*h**2/8
        self%volume(n) = (edge - h/4)*interpolate(knots, volume_slope/knots, edge - h/4)*h/2
    end subroutine geometry_table

    elemental real(dp) function circular_trapped(eps) result(value)
        !! Trapped fraction of a circular surface with the inverse aspect ratio eps
        real(dp), intent(in) :: eps
        call bootstrap_circular_trapped(eps, value)
        value = min(1.0_dp, value)
    end function circular_trapped

    pure real(dp) function interpolate(x, y, at) result(value)
        real(dp), intent(in) :: x(:), y(:), at
        integer :: k
        k = 1
        do while (k < size(x) - 1 .and. x(min(k + 1, size(x))) < at)
            k = k + 1
        end do
        ! Constant outside of the knots, and with one of them
        value = y(k)
        if (size(x) > 1) value = value + (y(k + 1) - y(k))*min(1.0_dp, max(0.0_dp, (at - x(k))/(x(k + 1) - x(k))))
    end function interpolate
end module milca_profile_geometry
