!> Derivatives of neoclassical fluxes, bootstrap current and ambipolar electric field on a 3D surface
!! (docs/drift-kinetics.md, "Derivatives on a surface"), exact for the discrete equations of
!! milca_dk_moment.
!!
!! W = sum_a (particle_a <Gamma_a.grad psi> + energy_a <Q_a.grad psi> + flow_a <b u_a>) depends on the
!! surface through the tabulated responses. moment_flux_gradient runs backwards through forces,
!! flow system and interpolation and costs a few ms. moment_surface_gradient then solves the transposed
!! kinetic equation at every entry of the table that W touches.
!! At the ambipolar field J(E_r, p) = 0 both W and E_r depend on all inputs p by
!!     dW/dp = W_p - (W_E/J_E) J_p,
!! which is a combination of two cheap passes, so that the surface pass runs once.
module milca_dk_moment_gradient
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_ambipolar, only: ambipolar_surface_t, ambipolar_root_t, ambipolar_roots, &
        ambipolar_select, radial_current_t, AMBIPOLAR_OK, AMBIPOLAR_SOLVE
    use milca_dk_collop, only: collop_vth, collop_qe
    use milca_dk_moment, only: moment_table_t, interpolation_t, interpolation, interpolate, &
        moment_rows_t, full_collisions, drift_force, moment_system, fluxes, raw_responses, &
        return_flow, DRIFT, ALONG, RETURN, stencil, MOMENT_OK, MOMENT_BAD_INPUT, MOMENT_SINGULAR
    use milca_dk_mono, only: mono_factor_t, mono_surface_point, mono_factor_rates, &
        mono_solve_transpose, mono_surface_operators, MONO_OK
    use milca_dk_surface_adjoint, only: surface_target_t, surface_gradient_t, point_adjoint_t, &
        surface_target_fits, surface_forces, flux_adjoint, force_adjoint, operator_adjoint, &
        surface_adjoint, radial_current, subtract, clear, collect, ADJOINT_OK
    implicit none
    private
    public :: moment_gradient_t
    public :: moment_flux_gradient, moment_surface_gradient, moment_ambipolar_gradient, &
        moment_ambipolar
    real(dp), parameter :: pi = acos(-1.0_dp)

    !> response, b2 and g2 belong to the table and are replaced by b, q, i_over_g and kappa in
    !! moment_surface_gradient
    type, extends(surface_gradient_t) :: moment_gradient_t
        real(dp) :: b2 = 0, g2 = 0
        real(dp), allocatable :: response(:, :, :, :)
    end type moment_gradient_t

    type, extends(radial_current_t) :: moment_current_t
        type(ambipolar_surface_t), pointer :: s => null()
        type(moment_table_t), pointer :: table => null()
        type(moment_rows_t) :: rows
    contains
        procedure :: at => moment_current_at
    end type moment_current_t

    interface
        subroutine dgetrf(m, n, a, lda, ipiv, info)
            import :: dp
            integer, intent(in) :: m, n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgetrf
        subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
            real(dp), intent(in) :: a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
            integer, intent(out) :: info
        end subroutine dgetrs
    end interface
contains
    subroutine moment_flux_gradient(s, table, er, target, value, gradient, status, collisions)
        !! W and its derivatives at the electric field er [V/m], all but those of the surface pass.
        !! collisions: full_collisions of s, which otherwise take most of the time
        type(ambipolar_surface_t), intent(in) :: s
        type(moment_table_t), intent(in) :: table
        real(dp), intent(in) :: er
        type(surface_target_t), intent(in) :: target
        real(dp), intent(out) :: value
        type(moment_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        type(moment_rows_t), intent(in), optional :: collisions
        type(moment_rows_t) :: rows
        real(dp), dimension(size(s%species), size(s%species), 3, 3) :: d, w
        real(dp), dimension(3, size(s%species)) :: f, fbar
        real(dp) :: rate, rate_bar
        value = 0
        allocate (gradient%response, mold=table%response)
        gradient%response = 0
        status = MOMENT_BAD_INPUT
        if (.not. surface_target_fits(s, target)) return
        status = MOMENT_OK
        if (present(collisions)) then
            rows = collisions
        else
            call full_collisions(s%species, s%lnlambda, s%grid, rows, status)
        end if
        if (status /= MOMENT_OK) return
        call surface_forces(s, er, f, rate)
        ! The weights of d do not depend on d
        d = 0
        call flux_adjoint(s, d, f, target, w, fbar)
        call transport_adjoint(s, table, rows%momentum, rows%nu, rows%d3, rows%d4, rows%d6, &
            rate, w, d, rate_bar, gradient, status)
        if (status /= MOMENT_OK) return
        call flux_adjoint(s, d, f, target, w, fbar, value, gradient)
        call force_adjoint(s, er, fbar, rate_bar, gradient)
    end subroutine moment_flux_gradient

    subroutine transport_adjoint(s, table, momentum, nu, d3, d4, d6, rate, w, d, rate_bar, &
            gradient, status)
        !! Transport matrix d of moment_transport at the electric rate and the derivatives of sum(w d)
        type(ambipolar_surface_t), intent(in) :: s
        type(moment_table_t), intent(in) :: table
        real(dp), intent(in) :: momentum(:, :), nu(:, :), d3(:), d4(:), d6(:), rate, w(:, :, :, :)
        real(dp), intent(out) :: d(:, :, :, :), rate_bar
        type(moment_gradient_t), intent(inout) :: gradient
        integer, intent(out) :: status
        real(dp), allocatable :: force(:, :), e(:, :, :), ebar(:, :, :), system(:, :), x(:, :), &
            lambda(:, :), push(:, :), turn(:, :), rbar(:, :)
        type(interpolation_t), allocatable :: at(:)
        integer, allocatable :: pivot(:)
        real(dp) :: fb, fg, fb_bar, fg_bar, own, electric, per_rate, scale
        integer :: ns, nx, nm, a, c, k, m, col, info
        ns = size(s%species)
        d = 0; rate_bar = 0
        nx = size(d3); nm = nx*ns
        allocate (e(3, 3, nm), ebar(3, 3, nm), at(nm), pivot(2*nm), rbar(nm, 3*ns), &
            lambda(2*nm, 3*ns))
        ebar = 0
        force = drift_force(table%q, table%kappa, s%species, s%grid)
        do a = 1, ns
            do k = 1, nx
                m = (a - 1)*nx + k
                call interpolation(table, nu(k, a), abs(rate)/(collop_vth(s%species(a)) &
                    *s%grid%x(k + 1)), at(m), status)
                if (status /= MOMENT_OK) return
                e(:, :, m) = interpolate(table, nu(k, a), at(m))
            end do
        end do
        call moment_system(table, momentum, nu, force, e, system, x)
        status = MOMENT_SINGULAR
        call dgetrf(2*nm, 2*nm, system, 2*nm, pivot, info)
        if (info /= 0) return
        call dgetrs('N', 2*nm, 3*ns, system, 2*nm, pivot, x, 2*nm, info)
        if (info /= 0) return
        call fluxes(table, s%species, momentum, nu, force, e, x, d3, d4, d6, d)

        fb = 3/table%b2; fg = 0
        if (table%g2 > 0) fg = 3/table%g2
        fb_bar = 0; fg_bar = 0
        ! rbar: adjoint of the radial flux at (node, species) per drive
        do col = 1, 3*ns
            c = (col - 1)/3 + 1
            do a = 1, ns
                scale = -4*s%species(a)%t/(s%species(a)%z*collop_qe*sqrt(pi)*table%kappa*table%q)
                associate (o => w(a, c, :, col - 3*(c - 1)), at_a => (a - 1)*nx)
                    rbar(at_a + 1:at_a + nx, col) = scale*(d4*o(1) + d6*o(2))
                    lambda(at_a + 1:at_a + nx, col) = 2*collop_vth(s%species(a))/(3*sqrt(pi)) &
                        *d3*table%b2*o(3)
                    gradient%b2 = gradient%b2 + 2*collop_vth(s%species(a))/(3*sqrt(pi))*o(3) &
                        *dot_product(d3, x(at_a + 1:at_a + nx, col))
                end associate
            end do
        end do
        ! push, turn: collisional source plus nu times the flow along b and g
        push = matmul(momentum, x(:nm, :)); turn = matmul(momentum, x(nm + 1:, :))
        do m = 1, nm
            a = (m - 1)/nx + 1; k = m - (a - 1)*nx
            push(m, :) = push(m, :) + nu(k, a)*x(m, :)
            turn(m, :) = turn(m, :) + nu(k, a)*x(nm + m, :)
        end do
        lambda(:nm, :) = lambda(:nm, :) + back(spread(e(DRIFT, ALONG, :), 2, 3*ns)*rbar)
        lambda(nm + 1:, :) = back(spread(e(DRIFT, RETURN, :), 2, 3*ns)*rbar)
        call dgetrs('T', 2*nm, 3*ns, system, 2*nm, pivot, lambda, 2*nm, info)
        if (info /= 0) return
        do col = 1, 3*ns
            do m = 1, nm
                a = (m - 1)/nx + 1; k = m - (a - 1)*nx
                electric = merge(1.0_dp, 0.0_dp, col == 3*a)
                associate (r => e(:, :, m), rb => ebar(:, :, m), f => force(m, col), &
                        u => lambda(m, col), v => lambda(nm + m, col), z => rbar(m, col))
                    own = z*r(DRIFT, RETURN)*nu(k, a)
                    rb(ALONG, DRIFT) = rb(ALONG, DRIFT) + u*fb*f
                    rb(ALONG, ALONG) = rb(ALONG, ALONG) - u*(electric + push(m, col))/nu(k, a)
                    rb(ALONG, RETURN) = rb(ALONG, RETURN) + u*fb*turn(m, col)
                    rb(RETURN, DRIFT) = rb(RETURN, DRIFT) + (v - own)*fg*f
                    rb(RETURN, ALONG) = rb(RETURN, ALONG) + v*fg*(electric + push(m, col))
                    rb(RETURN, RETURN) = rb(RETURN, RETURN) + v*fg*turn(m, col)
                    rb(DRIFT, DRIFT) = rb(DRIFT, DRIFT) + z*f
                    rb(DRIFT, ALONG) = rb(DRIFT, ALONG) + z*(push(m, col) + electric)
                    rb(DRIFT, RETURN) = rb(DRIFT, RETURN) &
                        + z*(turn(m, col) - nu(k, a)*fg*r(RETURN, DRIFT)*f)
                    fb_bar = fb_bar + u*(r(ALONG, DRIFT)*f + r(ALONG, RETURN)*turn(m, col))
                    fg_bar = fg_bar + v*(r(RETURN, DRIFT)*f + r(RETURN, ALONG)*(electric &
                        + push(m, col)) + r(RETURN, RETURN)*turn(m, col)) - own*r(RETURN, DRIFT)*f
                    ! The force and the radial flux are proportional to 1/(kappa q)
                    scale = f*(u*fb*r(ALONG, DRIFT) + (v - own)*fg*r(RETURN, DRIFT) &
                        + z*r(DRIFT, DRIFT)) + z*(r(DRIFT, DRIFT)*f + r(DRIFT, ALONG) &
                        *(push(m, col) + electric) + r(DRIFT, RETURN)*(turn(m, col) &
                        - nu(k, a)*fg*r(RETURN, DRIFT)*f))
                end associate
                gradient%kappa = gradient%kappa - scale/table%kappa
                gradient%q = gradient%q - scale/table%q
            end do
        end do
        gradient%b2 = gradient%b2 - fb_bar*fb/table%b2
        if (table%g2 > 0) gradient%g2 = gradient%g2 - fg_bar*fg/table%g2
        do m = 1, nm
            a = (m - 1)/nx + 1; k = m - (a - 1)*nx
            call interpolation_adjoint(table, nu(k, a), at(m), ebar(:, :, m), gradient, per_rate)
            rate_bar = rate_bar + per_rate*sign(1.0_dp, rate) &
                /(collop_vth(s%species(a))*s%grid%x(k + 1))
        end do
        status = MOMENT_OK
    contains
        function back(y) result(z)
            !! Transpose of x -> momentum x + nu x
            real(dp), intent(in) :: y(:, :)
            real(dp), allocatable :: z(:, :)
            z = matmul(transpose(momentum), y) + spread(reshape(nu, [nm]), 2, size(y, 2))*y
        end function back
    end subroutine transport_adjoint

    subroutine interpolation_adjoint(table, nu, at, ebar, gradient, omega_bar)
        type(moment_table_t), intent(in) :: table
        real(dp), intent(in) :: nu, ebar(3, 3)
        type(interpolation_t), intent(in) :: at
        type(moment_gradient_t), intent(inout) :: gradient
        real(dp), intent(out) :: omega_bar
        real(dp) :: r(3, 3), rb(3, 3), three
        integer :: j, k
        r = 0
        do j = 0, size(table%omega)
            do k = 1, stencil
                r = r + at%weight_omega(j)*at%weight_nu(k)*table%response(:, :, at%first + k - 1, j)
            end do
        end do
        three = 3*nu/table%b2
        rb = ebar
        associate (y => r(ALONG, ALONG), p => r(DRIFT, ALONG), o => r(ALONG, DRIFT), &
                radial => ebar(DRIFT, DRIFT))
            rb(DRIFT, ALONG) = ebar(DRIFT, ALONG)*y - radial*three*y*o
            rb(ALONG, DRIFT) = ebar(ALONG, DRIFT)*y - radial*three*y*p
            rb(ALONG, ALONG) = ebar(ALONG, ALONG) + ebar(DRIFT, ALONG)*p + ebar(ALONG, DRIFT)*o &
                - radial*three*p*o
            gradient%b2 = gradient%b2 + radial*three*y*p*o/table%b2
        end associate
        omega_bar = 0
        do j = 0, size(table%omega)
            do k = 1, stencil
                associate (i => at%first + k - 1)
                    gradient%response(:, :, i, j) = gradient%response(:, :, i, j) &
                        + at%weight_omega(j)*at%weight_nu(k)*rb
                    omega_bar = omega_bar + at%derivative(j)*at%weight_nu(k) &
                        *sum(rb*table%response(:, :, i, j))
                end associate
            end do
        end do
    end subroutine interpolation_adjoint

    subroutine moment_surface_gradient(s, table, gradient, status)
        !! Completes gradient%b, q, i_over_g and kappa with the derivatives of the table, which
        !! belongs to the surface s
        type(ambipolar_surface_t), intent(in) :: s
        type(moment_table_t), intent(in) :: table
        type(moment_gradient_t), intent(inout) :: gradient
        integer, intent(out) :: status
        type(point_adjoint_t) :: sum_, one
        real(dp), allocatable :: dtheta(:, :), both(:, :), dzeta(:, :), along(:), across(:), &
            bv(:), g(:), weight(:), b2_part(:), g2_part(:)
        integer, allocatable :: node(:, :), st(:)
        real(dp) :: raw
        integer :: i, j, m, n
        status = MOMENT_BAD_INPUT
        if (.not. allocated(gradient%response)) return
        n = size(s%b); bv = reshape(s%b, [n]); raw = sum(1/bv**2); weight = 1/bv**2/raw
        call mono_surface_operators(s%b, s%nper, 0.0_dp, -1.0_dp, dtheta, along, across, status, both)
        if (status /= MONO_OK) return
        dzeta = both - dtheta
        call return_flow(s%b, s%nper, s%q, s%i_over_g, g, status)
        if (status /= MOMENT_OK) return
        node = reshape([((i, j, i=1, size(table%nu)), j=0, size(table%omega))], &
            [2, size(table%nu)*(size(table%omega) + 1)])
        allocate (st(size(node, 2)), b2_part(size(node, 2)), g2_part(size(node, 2)))
        st = MONO_OK; b2_part = 0; g2_part = 0
        call clear(sum_, n)
        !$omp parallel default(shared) private(one, m)
        call clear(one, n)
        !$omp do schedule(dynamic, 1)
        do m = 1, size(node, 2)
            associate (rb => gradient%response(:, :, node(1, m), node(2, m)))
                if (any(abs(rb) > 0)) call node_adjoint(s, table, dtheta, dzeta, g, node(1, m), &
                    node(2, m), rb, one, b2_part(m), g2_part(m), st(m))
            end associate
        end do
        !$omp end do
        !$omp critical (moment_gradient_sum)
        call collect(sum_, one)
        !$omp end critical (moment_gradient_sum)
        !$omp end parallel
        status = MOMENT_SINGULAR
        if (any(st /= MONO_OK)) return
        gradient%b2 = gradient%b2 + sum(b2_part); gradient%g2 = gradient%g2 + sum(g2_part)
        call surface_adjoint(s, dtheta, dzeta, sum_, gradient, status, g, gradient%b2, gradient%g2)
        gradient%b2 = 0; gradient%g2 = 0
    end subroutine moment_surface_gradient

    subroutine node_adjoint(s, table, dtheta, dzeta, g, i, k, rbar, a, b2, g2, status)
        !! Adds the derivatives of sum(rbar response(:, :, i, k)) in the point fields to a and
        !! returns those in <b^2> and <g^2>
        type(ambipolar_surface_t), intent(in) :: s
        type(moment_table_t), intent(in) :: table
        real(dp), intent(in) :: dtheta(:, :), dzeta(:, :), g(:), rbar(3, 3)
        integer, intent(in) :: i, k
        type(point_adjoint_t), intent(inout) :: a
        real(dp), intent(inout) :: b2, g2
        integer, intent(out) :: status
        type(mono_factor_t) :: point
        real(dp), allocatable :: h(:, :, :), rhs(:, :, :), lambda(:, :, :)
        real(dp) :: f(3, 3), fb(3, 3), zeta(3), nu, t, tb, omega
        integer :: j, l
        nu = table%nu(i); omega = 0
        if (k == 0) then
            call mono_surface_point(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%n_leg, point, status)
        else
            omega = table%omega(k)
            call mono_surface_point(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%n_leg, point, status, &
                omega)
        end if
        if (status /= MONO_OK) return
        call mono_factor_rates(point, [(nu*l*(l + 1)/2, l=0, point%lmax)], status)
        if (status /= MONO_OK) return
        call raw_responses(point, g, h, f, status)
        if (status /= MONO_OK) return
        ! Backwards through the smooth parts of the table
        t = 1 - 3*nu/table%b2*f(ALONG, ALONG)
        fb = 0
        fb(DRIFT, DRIFT) = rbar(DRIFT, DRIFT)
        fb(DRIFT, RETURN) = rbar(DRIFT, RETURN); fb(RETURN, DRIFT) = rbar(RETURN, DRIFT)
        fb(ALONG, RETURN) = rbar(ALONG, RETURN); fb(RETURN, ALONG) = rbar(RETURN, ALONG)
        fb(RETURN, RETURN) = rbar(RETURN, RETURN)
        associate (viscous => rbar(DRIFT, DRIFT)*3*nu/(table%b2*t))
            fb(DRIFT, ALONG) = rbar(DRIFT, ALONG)/t + viscous*f(ALONG, DRIFT)
            fb(ALONG, DRIFT) = rbar(ALONG, DRIFT)/t + viscous*f(DRIFT, ALONG)
            tb = rbar(ALONG, ALONG) - (rbar(DRIFT, ALONG)*f(DRIFT, ALONG) &
                + rbar(ALONG, DRIFT)*f(ALONG, DRIFT))/t**2 - viscous*f(DRIFT, ALONG)*f(ALONG, DRIFT)/t
            b2 = b2 - viscous*f(DRIFT, ALONG)*f(ALONG, DRIFT)/table%b2 &
                + tb*3*nu/table%b2**2*f(ALONG, ALONG)
        end associate
        fb(ALONG, ALONG) = -tb*3*nu/table%b2
        if (table%g2 > 0) then
            associate (surface => rbar(DRIFT, DRIFT)*3*nu/table%g2)
                fb(DRIFT, RETURN) = fb(DRIFT, RETURN) + surface*f(RETURN, DRIFT)
                fb(RETURN, DRIFT) = fb(RETURN, DRIFT) + surface*f(DRIFT, RETURN)
                g2 = g2 - surface*f(DRIFT, RETURN)*f(RETURN, DRIFT)/table%g2
            end associate
        end if
        ! Responses are weighted sums of the solutions h over the drives
        allocate (rhs(point%n, 0:point%lmax, 3), source=0.0_dp)
        associate (p => point%p, w => point%p%weight)
            do j = 1, 3
                rhs(:, 0, j) = fb(DRIFT, j)*w*p%drift0
                rhs(:, 1, j) = w*(fb(ALONG, j)*p%drive_e + fb(RETURN, j)*g)/3
                rhs(:, 2, j) = fb(DRIFT, j)*w*p%drift2/5
                a%drift0 = a%drift0 + fb(DRIFT, j)*w*h(:, 0, j)
                a%drift2 = a%drift2 + fb(DRIFT, j)*w*h(:, 2, j)/5
                a%drive_e = a%drive_e + fb(ALONG, j)*w*h(:, 1, j)/3
                a%g = a%g + fb(RETURN, j)*w*h(:, 1, j)/3
                a%weight = a%weight + fb(DRIFT, j)*(p%drift0*h(:, 0, j) + p%drift2*h(:, 2, j)/5) &
                    + (fb(ALONG, j)*p%drive_e + fb(RETURN, j)*g)*h(:, 1, j)/3
            end do
            call mono_solve_transpose(point, rhs, [0.0_dp, 0.0_dp, 0.0_dp], lambda, zeta, status)
            if (status /= MONO_OK) return
            a%drift0 = a%drift0 + lambda(:, 0, DRIFT); a%drift2 = a%drift2 + lambda(:, 2, DRIFT)
            a%drive_e = a%drive_e + lambda(:, 1, ALONG); a%g = a%g + lambda(:, 1, RETURN)
            do j = 1, 3
                a%weight = a%weight - zeta(j)*h(:, 0, j)
                call operator_adjoint(point, s%q, s%i_over_g, dtheta, dzeta, 1.0_dp, omega, &
                    lambda(:, :, j), h(:, :, j), a)
            end do
        end associate
    end subroutine node_adjoint

    subroutine moment_ambipolar(s, table, scan, tolerance, root, status)
        !! Stable root of the radial current with the smallest potential (docs/ambipolar-electric-field.md)
        !! on the increasing scan points [V/m]
        type(ambipolar_surface_t), intent(in), target :: s
        type(moment_table_t), intent(in), target :: table
        real(dp), intent(in) :: scan(:), tolerance
        type(ambipolar_root_t), intent(out) :: root
        integer, intent(out) :: status
        type(ambipolar_root_t), allocatable :: roots(:)
        real(dp), allocatable :: er(:), current(:), slope(:), potential(:)
        type(moment_current_t) :: radial
        integer :: selected
        radial%s => s; radial%table => table
        call full_collisions(s%species, s%lnlambda, s%grid, radial%rows, status)
        if (status /= MOMENT_OK) then
            status = AMBIPOLAR_SOLVE
            return
        end if
        call ambipolar_roots(radial, scan, tolerance, roots, er, current, slope, status)
        if (status /= AMBIPOLAR_OK) return
        allocate (potential(size(roots)))
        call ambipolar_select(roots, er, current, slope, selected, potential, status)
        if (status == AMBIPOLAR_OK) root = roots(selected)
    end subroutine moment_ambipolar

    subroutine moment_current_at(self, er, current, slope, status)
        class(moment_current_t), intent(inout) :: self
        real(dp), intent(in) :: er
        real(dp), intent(out) :: current, slope
        integer, intent(out) :: status
        type(moment_gradient_t) :: g
        call moment_flux_gradient(self%s, self%table, er, radial_current(self%s), current, g, &
            status, self%rows)
        slope = g%er
        status = merge(AMBIPOLAR_OK, AMBIPOLAR_SOLVE, status == MOMENT_OK)
    end subroutine moment_current_at

    subroutine moment_ambipolar_gradient(s, table, er, target, value, gradient, status)
        !! W + field E_r at the root er of the radial current and its derivatives in all inputs,
        !! which contain the change of the root
        type(ambipolar_surface_t), intent(in) :: s
        type(moment_table_t), intent(in) :: table
        real(dp), intent(in) :: er
        type(surface_target_t), intent(in) :: target
        real(dp), intent(out) :: value
        type(moment_gradient_t), intent(out) :: gradient
        integer, intent(out) :: status
        type(moment_gradient_t) :: j
        type(moment_rows_t) :: rows
        real(dp) :: current, ratio
        value = 0
        call full_collisions(s%species, s%lnlambda, s%grid, rows, status)
        if (status /= MOMENT_OK) return
        call moment_flux_gradient(s, table, er, target, value, gradient, status, rows)
        if (status /= MOMENT_OK) return
        call moment_flux_gradient(s, table, er, radial_current(s), current, j, status, rows)
        if (status /= MOMENT_OK) return
        status = MOMENT_SINGULAR
        if (.not. abs(j%er) > 0) return
        ! Newton step to the root in W, which leaves an error of second order in er
        ratio = (gradient%er + target%field)/j%er
        value = value + target%field*er - ratio*current
        ! J = particle current over psi_r
        j%psi_r = j%psi_r - current/s%psi_r
        call subtract(gradient%surface_gradient_t, ratio, j%surface_gradient_t)
        gradient%b2 = gradient%b2 - ratio*j%b2
        gradient%g2 = gradient%g2 - ratio*j%g2
        gradient%response = gradient%response - ratio*j%response
        call moment_surface_gradient(s, table, gradient, status)
    end subroutine moment_ambipolar_gradient

end module milca_dk_moment_gradient
