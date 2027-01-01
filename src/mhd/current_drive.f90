module milca_current_drive
    ! Response of the electron current of a flux surface to a kick of single electrons
    ! (docs/electron-cyclotron-current.md). g(p, lambda, sigma) solves the adjoint of the
    ! relativistic collision operator with the electrons that the field traps, few collisions per
    ! bounce. p = momentum/(m c), lambda = (1 - xi^2)/b, b = B/Bmax and sigma the sign of the
    ! parallel velocity.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_bspline, only: bspline_workspace_t, bspline_init, bspline_set_knots, &
        bspline_eval_deriv
    use fortnum_cubic_spline, only: cubic_spline_t, cubic_spline_init, cubic_spline_eval
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use milca_beliaev_budker, only: juttner_frequencies, juttner_exchange
    use milca_coulomb_logarithm, only: coulomb_electron
    use milca_flux_chart, only: flux_equilibrium_t, flux_point_t, flux_field, flux_jacobian
    use milca_species, only: electron_mass_si, elementary_charge_si
    implicit none
    private
    public :: drive_response_t, drive_profile_t, drive_response, drive_profile, drive_unit

    real(dp), parameter :: pi = acos(-1.0_dp), light = 299792458.0_dp
    real(dp), parameter :: epsilon0 = 8.8541878188e-12_dp
    real(dp), parameter :: rest = electron_mass_si*light**2/elementary_charge_si ! eV
    !> Kinetic energy over the temperature where the momentum ends
    real(dp), parameter :: TAIL = 45
    integer, parameter :: order = 5, table = 48

    !> g = sigma sum_k H(lambda)^(2k-1) K_k(p) in units of 1/nu0, nu0 = n e^4 ln(Lambda)/(4 pi
    !> eps0^2 m^2 c^3), zero for trapped electrons, H = int_lambda^1 dl/(2 <sqrt(1 - l b)>).
    type :: drive_response_t
        integer :: status = 1
        real(dp) :: theta = 0, charge = 1, top = 0 !! T_e/(m c^2), Z_eff, largest momentum
        real(dp) :: b2 = 1, passing = 1 !! <b^2> and one minus the trapped fraction
        real(dp) :: conductivity = 0
            !! <j.B>/<E.B> for E along B with E/B constant, over n e^2/(m nu0)
        !> A per W of the unit kick at this surface: current through a poloidal section, positive
        !> along increasing toroidal angle
        real(dp) :: unit = 0, bmax = 0
        real(dp), allocatable :: k(:, :) !! Spline coefficients in p/top
        real(dp) :: h(0:table) = 0, slope(0:table) = 0
            !! H and dH/dx at x = sqrt(1 - lambda) = (i/table)^2
        type(bspline_workspace_t) :: basis
    contains
        procedure :: value => response_value
        procedure :: kick => response_kick
    end type drive_response_t

    !> The responses of a plasma over rho
    type :: drive_profile_t
        integer :: status = 1, modes = 0, size = 0
        type(bspline_workspace_t) :: basis
        type(cubic_spline_t) :: spline !! in sqrt(rho), which is smooth next to the axis
        real(dp) :: inner = 0
        type(drive_response_t), allocatable :: surface(:)
    contains
        procedure :: at => profile_at
    end type drive_profile_t

    interface
        subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: info
        end subroutine dposv
    end interface
contains
    subroutine drive_response(b, weight, theta, charge, elements, modes, degrees, self)
        !! b: field at points of the surface in any unit, weight: their share of the volume,
        !! theta = T_e/(m c^2), charge = Z_eff. The collisions with the perturbed electrons take the
        !! Legendre degrees 1, 3, .. in xi, `degrees` of them
        real(dp), intent(in) :: b(:), weight(:), theta, charge
        integer, intent(in) :: elements, modes, degrees
        type(drive_response_t), intent(out) :: self
        integer, parameter :: nq = 6, nx = 64
        type(fortnum_status_t) :: fs
        real(dp) :: x(nq), w(nq), norm, step, shape(modes), dshape(modes), part(4, degrees), &
            low, high
        real(dp) :: mass(modes, modes), pitch(modes, modes), first(modes), sx, lambda, s, hx, slope
        real(dp) :: xn(nx), wn(nx), f0, gamma, mb, xi, legendre(-1:2*degrees - 1), &
            couple(modes, modes, degrees)
        real(dp), allocatable :: p(:), pw(:), f(:), nus(:), nud(:), v(:, :), d(:, :), share(:)
        real(dp), allocatable :: a(:, :), rhs(:, :), field(:, :, :), y(:), dy(:), bn(:), &
            inner(:, :, :), moment(:, :, :), part_sum(:, :), two(:, :)
        integer :: i, j, k, l, m, n, e, info, side, sides, at
        self%theta = theta; self%charge = charge
        self%top = sqrt((1 + TAIL*theta)**2 - 1)
        self%bmax = maxval(b)
        bn = b/self%bmax; share = weight/sum(weight)
        self%b2 = sum(share*bn**2)
        ! Dependence on lambda
        call gauss_legendre(nq, x, w); x = (1 + x)/2; w = w/2
        call gauss_legendre(nx, xn, wn); xn = (1 + xn)/2; wn = wn/2
        self%h(0) = 0; self%slope(0) = 0
        do i = 0, table
            low = (i/real(table, dp))**2
            s = sum(share*sqrt(1 - bn + low**2*bn))
            self%slope(i) = merge(low/max(s, tiny(1.0_dp)), 1.0_dp, s > 1.0e-7_dp)
        end do
        do i = 1, table
            low = ((i - 1)/real(table, dp))**2; high = (i/real(table, dp))**2
            self%h(i) = self%h(i - 1)
            do j = 1, nq
                sx = low + (high - low)*x(j)
                self%h(i) = self%h(i) + (high - low)*w(j)*sx/sum(share*sqrt(1 - bn + sx**2*bn))
            end do
        end do
        mass = 0; pitch = 0; first = 0
        allocate (moment(size(bn), modes, degrees), source=0.0_dp)
        do i = 1, nx
            sx = xn(i)
            lambda = 1 - sx**2
            s = sum(share*sqrt(1 - bn + sx**2*bn)); mb = sum(share*bn/sqrt(1 - bn + sx**2*bn))
            call height(self, sx, hx, slope)
            slope = sx/s
            do k = 1, modes
                shape(k) = hx**(2*k - 1); dshape(k) = (2*k - 1)*hx**(2*k - 2)*slope
            end do
            ! d lambda = -2 x dx
            first = first + wn(i)*2*sx*shape
            do k = 1, modes
                mass(:, k) = mass(:, k) + wn(i)*2*sx*mb*shape*shape(k)
                pitch(:, k) = pitch(:, k) + wn(i)*lambda*s/sx*dshape*dshape(k)
            end do
            ! Legendre moments (2 l + 1) int_0^1 P_l(xi) H^(2k-1) d xi at every point
            do j = 1, size(bn)
                xi = sqrt(1 - bn(j) + sx**2*bn(j))
                legendre(-1:0) = [0, 1]
                do l = 1, 2*degrees - 1
                    legendre(l) = ((2*l - 1)*xi*legendre(l - 1) - (l - 1)*legendre(l - 2))/l
                end do
                do l = 1, degrees
                    moment(j, :, l) = moment(j, :, l) &
                        + (4*l - 1)*wn(i)*sx*bn(j)*legendre(2*l - 1)/xi*shape
                end do
            end do
        end do
        do l = 1, degrees
            do k = 1, modes
                do i = 1, modes
                    couple(i, k, l) = sum(share*moment(:, i, l)*moment(:, k, l))
                end do
            end do
        end do
        self%passing = 1.5_dp*self%b2*first(1)
        ! Momentum: the spline vanishes at p = 0
        call bspline_init(self%basis, order, elements + 1, fs)
        if (fs%code /= FORTNUM_OK) return
        call bspline_set_knots(self%basis, [(i/real(elements, dp), i=0, elements)], fs)
        if (fs%code /= FORTNUM_OK) return
        n = self%basis%ncoef - 1
        m = elements*nq
        step = self%top/elements
        allocate (p(m), pw(m), f(m), nus(m), nud(m), v(n, m), d(n, m), y(n), dy(n))
        do e = 1, elements
            p((e - 1)*nq + 1:e*nq) = (e - 1 + x)*step; pw((e - 1)*nq + 1:e*nq) = w*step
        end do
        do i = 1, m
            call functions(p(i), v(:, i), d(:, i))
        end do
        call juttner_frequencies(theta, p, nus, nud, norm)
        f = maxwell(p)/norm
        allocate (a(n*modes, n*modes), rhs(n*modes, 1), field(n, n, degrees))
        allocate (inner(n, 2, degrees), part_sum(n, n), two(n, n))
        ! What the perturbed electrons hand to the others. The kernel has a kink at p = q
        field = 0
        do i = 1, m
            inner = 0
            do e = 1, elements
                sides = merge(2, 1, e == (i - 1)/nq + 1)
                do side = 1, sides
                    low = (e - 1)*step; high = e*step
                    if (sides == 2 .and. side == 1) high = p(i)
                    if (sides == 2 .and. side == 2) low = p(i)
                    do j = 1, nq
                        s = low + (high - low)*x(j)
                        call juttner_exchange(p(i), s, part)
                        call functions(s, y, dy)
                        f0 = (high - low)*w(j)*s**2*maxwell(s)/norm
                        do l = 1, degrees
                            inner(:, 1, l) = inner(:, 1, l) + f0*(part(1, l)*dy + part(2, l)*y/s)
                            inner(:, 2, l) = inner(:, 2, l) + f0*(part(3, l)*dy + part(4, l)*y/s)
                        end do
                    end do
                end do
            end do
            do k = 1, degrees
                do l = 1, n
                    field(:, l, k) = field(:, l, k) + pw(i)*p(i)**2*f(i)*(d(:, i)*inner(l, 1, k) &
                        + v(:, i)/p(i)*inner(l, 2, k))/4
                end do
            end do
        end do
        do k = 1, degrees
            field(:, :, k) = (field(:, :, k) + transpose(field(:, :, k)))/2
        end do
        ! Diffusion in energy and in pitch
        part_sum = 0; two = 0; y = 0
        do i = 1, m
            gamma = sqrt(1 + p(i)**2)
            f0 = pw(i)*p(i)**2*f(i)/2
            do l = 1, n
                part_sum(:, l) = part_sum(:, l) + f0*nus(i)*gamma*theta*d(:, i)*d(l, i)
                two(:, l) = two(:, l) + f0*(nud(i) + charge*gamma/p(i)**3)*v(:, i)*v(l, i)
            end do
            y = y + f0*p(i)/gamma*v(:, i)
        end do
        do k = 1, modes
            do l = 1, modes
                associate (block_ => a((l - 1)*n + 1:l*n, (k - 1)*n + 1:k*n))
                    block_ = mass(l, k)*part_sum + pitch(l, k)*two
                    do i = 1, degrees
                        block_ = block_ - couple(l, k, i)*field(:, :, i)
                    end do
                end associate
            end do
            rhs((k - 1)*n + 1:k*n, 1) = y*self%b2*first(k)
        end do
        allocate (self%k(n + 1, modes), source=0.0_dp)
        ! Unit diagonal: the Maxwellian spans twenty orders of magnitude
        d = 0
        at = n*modes
        y = [(1/sqrt(a(i, i)), i=1, at)]
        do i = 1, at
            a(:, i) = a(:, i)*y*y(i)
        end do
        dy = rhs(:, 1)
        rhs(:, 1) = y*rhs(:, 1)
        call dposv('U', at, 1, a, at, rhs, at, info)
        if (info /= 0) return
        rhs(:, 1) = y*rhs(:, 1)
        self%conductivity = dot_product(dy, rhs(:, 1))/theta/self%b2
        do k = 1, modes
            self%k(2:, k) = rhs((k - 1)*n + 1:k*n, 1)
        end do
        self%status = 0
    contains
        elemental real(dp) function maxwell(q)
            real(dp), intent(in) :: q
            maxwell = exp(-q**2/((1 + sqrt(1 + q**2))*theta))
        end function maxwell

        subroutine functions(q, u, du)
            real(dp), intent(in) :: q
            real(dp), intent(out) :: u(:), du(:)
            real(dp) :: all(0:1, size(u) + 1)
            type(fortnum_status_t) :: st
            call bspline_eval_deriv(self%basis, q/self%top, 1, all, st)
            u = all(0, 2:); du = all(1, 2:)/self%top
        end subroutine functions
    end subroutine drive_response

    pure subroutine height(self, x, h, slope)
        !! H and dH/dx from the cubic through values and slopes
        class(drive_response_t), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(out) :: h, slope
        real(dp) :: low, step, t
        integer :: i
        i = min(table - 1, int(sqrt(x)*table))
        low = (i/real(table, dp))**2; step = ((i + 1)/real(table, dp))**2 - low
        t = (x - low)/step
        associate (h0 => self%h(i), h1 => self%h(i + 1), s0 => step*self%slope(i), &
            s1 => step*self%slope(i + 1))
            h = h0 + t*(s0 + t*(3*(h1 - h0) - 2*s0 - s1 + t*(s0 + s1 - 2*(h1 - h0))))
            slope = (s0 + t*(2*(3*(h1 - h0) - 2*s0 - s1) + 3*t*(s0 + s1 - 2*(h1 - h0))))/step
        end associate
    end subroutine height

    subroutine response_value(self, p, lambda, g, dp_g, dlambda_g)
        !! g for sigma = 1 and its derivatives
        class(drive_response_t), intent(in) :: self
        real(dp), intent(in) :: p, lambda
        real(dp), intent(out) :: g, dp_g, dlambda_g
        type(fortnum_status_t) :: fs
        real(dp) :: all(0:1, self%basis%ncoef), x, h, slope, k0, k1
        integer :: k
        g = 0; dp_g = 0; dlambda_g = 0
        if (lambda >= 1) return
        x = sqrt(1 - max(lambda, 0.0_dp))
        call height(self, x, h, slope)
        slope = -slope/(2*x)
        call bspline_eval_deriv(self%basis, min(p/self%top, 1.0_dp), 1, all, fs)
        do k = 1, size(self%k, 2)
            k0 = dot_product(all(0, :), self%k(:, k))
            k1 = dot_product(all(1, :), self%k(:, k))/self%top
            g = g + h**(2*k - 1)*k0
            dp_g = dp_g + h**(2*k - 1)*k1
            dlambda_g = dlambda_g + (2*k - 1)*h**(2*k - 2)*slope*k0
        end do
    end subroutine response_value

    real(dp) function response_kick(self, p, lambda, sigma, dp_gamma, dlambda_gamma) result(r)
        !! Change of g per energy m c^2 along the path dp/dgamma, dlambda/dgamma of an electron
        class(drive_response_t), intent(in) :: self
        real(dp), intent(in) :: p, lambda, sigma, dp_gamma, dlambda_gamma
        real(dp) :: g, gp, gl
        call self%value(p, lambda, g, gp, gl)
        r = sign(1.0_dp, sigma)*(gp*dp_gamma + gl*dlambda_gamma)
    end function response_kick

    elemental real(dp) function drive_unit(density, temperature) result(unit)
        !! e/(m c nu0) [A m/W]: <j b> = -unit times the kick times the absorbed power density
        real(dp), intent(in) :: density, temperature
        real(dp) :: log_e
        call coulomb_electron(density, temperature, log_e)
        unit = 4*pi*epsilon0**2*electron_mass_si*light**2/(density*elementary_charge_si**3*log_e)
    end function drive_unit

    subroutine drive_profile(chart, field, nfp, rho, density, temperature, charge, self, angles)
        !! field: Tesla per unit of the chart, rho: increasing labels above 0 up to 1
        class(flux_equilibrium_t), intent(in) :: chart
        integer, intent(in) :: nfp
        real(dp), intent(in) :: field, rho(:), density(:), temperature(:), charge(:)
        type(drive_profile_t), intent(out) :: self
        integer, intent(in), optional :: angles(2)
        integer, parameter :: elements = 24, modes = 5, degrees = 3
        real(dp), allocatable :: b(:), jac(:), all(:, :)
        type(flux_point_t) :: p
        real(dp) :: mean, turn
        integer :: grid(2), r, i, j
        grid = [96, 48]
        if (present(angles)) grid = angles
        allocate (self%surface(size(rho)), b(product(grid)), jac(product(grid)))
        !$omp parallel do default(shared) private(b, jac, p, mean, turn, i, j) schedule(dynamic)
        do r = 1, size(rho)
            do j = 1, grid(2)
                do i = 1, grid(1)
                    call chart%evaluate(rho(r), 2*pi*i/grid(1), 2*pi*j/(grid(2)*nfp), p)
                    b(i + (j - 1)*grid(1)) = abs(field)*norm2(flux_field(p))
                    jac(i + (j - 1)*grid(1)) = abs(flux_jacobian(p))
                end do
            end do
            mean = sum(jac)/size(jac)
            ! Flux through a section in the direction of increasing toroidal angle
            turn = sign(1.0_dp, flux_jacobian(p)*(p%x(1)*p%xu(2, 3) - p%x(2)*p%xu(1, 3)))
            associate (o => self%surface(r))
                call drive_response(b, jac, temperature(r)/rest, charge(r), elements, modes, &
                    degrees, o)
                ! I = int <j.B>/<B^2> dPhi with dPhi/dV = psi'/(2 pi |J|)
                o%unit = -turn*drive_unit(density(r), temperature(r))*field*p%psi1 &
                    /(2*pi*mean*o%bmax*o%b2)
            end associate
        end do
        !$omp end parallel do
        if (any(self%surface%status /= 0)) return
        associate (o => self%surface)
            self%modes = modes; self%size = size(o(1)%k); self%basis = o(1)%basis
            allocate (all(size(rho), self%size + 2*(table + 1) + 6))
            do r = 1, size(rho)
                all(r, :) = [reshape(o(r)%k, [self%size]), o(r)%h, o(r)%slope, o(r)%top, &
                    o(r)%unit, o(r)%bmax, o(r)%b2, o(r)%theta, o(r)%passing]
            end do
        end associate
        self%inner = rho(1)
        call cubic_spline_init(sqrt(rho), all, self%spline, self%status)
    end subroutine drive_profile

    subroutine profile_at(self, rho, response)
        !! Between the axis and the first surface the response of this surface
        class(drive_profile_t), intent(in) :: self
        real(dp), intent(in) :: rho
        type(drive_response_t), intent(out) :: response
        real(dp) :: v(self%size + 2*(table + 1) + 6), slopes(self%size + 2*(table + 1) + 6)
        integer :: n
        call cubic_spline_eval(self%spline, sqrt(min(max(rho, self%inner), 1.0_dp)), v, slopes)
        n = self%size
        response%basis = self%basis
        response%k = reshape(v(:n), [n/self%modes, self%modes])
        response%h = v(n + 1:n + table + 1); response%slope = v(n + table + 2:n + 2*table + 2)
        n = n + 2*table + 2
        response%top = v(n + 1); response%unit = v(n + 2); response%bmax = v(n + 3)
        response%b2 = v(n + 4); response%theta = v(n + 5); response%passing = v(n + 6)
        response%status = 0
    end subroutine profile_at
end module milca_current_drive
