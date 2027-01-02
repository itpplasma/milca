!> Derivatives of neoclassical fluxes, bootstrap current and ambipolar electric field of a surface
!! without symmetry with the full linearised collision operator (docs/drift-kinetics.md,
!! "Derivatives on a surface"), exact for the discrete equations of surface_transport.
!!
!! W = sum_c f_c (m . h_c) with the forces f, the responses h_c and the weights m of the moments.
!! One solution lambda of the transposed kinetic equation for m gives
!!     dW = dm . h + lambda . (ds - dA h) - mean . (dw . h_0),   h = sum_c f_c h_c.
!! At the ambipolar field J(E_r, p) = 0
!!     dW/dp = W_p - (W_E/J_E) J_p,
!! the same combination of the two adjoint solutions.
module milca_dk_surface_gradient
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_ambipolar, only: ambipolar_surface_t
    use milca_dk_mono, only: mono_factor_t, mono_surface_point, mono_surface_operators, MONO_OK
    use milca_dk_mono_leaves, only: dk_surface_electric_scale
    use milca_dk_ntv, only: ntv_collision_rows, NTV_OK
    use milca_dk_surface, only: surface_transport, SURFACE_OK, SURFACE_BAD_INPUT, SURFACE_SINGULAR
    use milca_dk_surface_adjoint, only: surface_target_t, surface_gradient_t, point_adjoint_t, &
        surface_target_fits, surface_forces, flux_adjoint, force_adjoint, operator_adjoint, &
        surface_adjoint, radial_current, subtract, clear, collect, ADJOINT_OK
    implicit none
    private
    public :: surface_gradients
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine surface_gradients(s, er, target, ambipolar, value, gradient, iterations, status, &
            current)
        !! Every W and its derivatives at the electric field er [V/m]. ambipolar: er is a root of the
        !! radial current, W contains field E_r and the derivatives the change of the root. current:
        !! radial current [A/m^2] at er, whose first order is then taken out of W. Each W costs one
        !! solution with the matrices that the forward solutions use
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: er
        type(surface_target_t), intent(in) :: target(:)
        logical, intent(in) :: ambipolar
        real(dp), intent(out) :: value(:)
        type(surface_gradient_t), intent(out) :: gradient(:)
        integer, intent(out) :: iterations, status
        real(dp), intent(out), optional :: current
        type(surface_target_t), allocatable :: all_targets(:)
        type(surface_gradient_t), allocatable :: part(:)
        type(mono_factor_t) :: point
        type(point_adjoint_t) :: total
        real(dp), allocatable :: rows(:, :, :, :, :), ratio(:, :), d3(:), d4(:), d6(:), vt(:), &
            tz(:), h(:, :, :, :, :), mean(:, :, :), lambda(:, :, :, :), zeta(:, :), dtheta(:, :), &
            dzeta(:, :), both(:, :), along(:), across(:), electric(:), &
            weights(:, :, :), values(:)
        real(dp), dimension(size(s%species), size(s%species), 3, 3) :: d, w
        real(dp), dimension(3, size(s%species)) :: f, fbar
        real(dp) :: unit(3, size(s%species)), rate, rate_bar, scale
        integer :: ns, nx, nm, n, nt, t, a, c, m, jf, st
        value = 0; iterations = 0
        if (present(current)) current = 0
        status = SURFACE_BAD_INPUT
        ns = size(s%species)
        if (size(value) /= size(target) .or. size(gradient) /= size(target)) return
        all_targets = target
        if (ambipolar) all_targets = [target, radial_current(s)]
        nt = size(all_targets)
        do t = 1, nt
            if (.not. surface_target_fits(s, all_targets(t))) return
        end do
        allocate (part(nt), weights(3, ns, nt), values(nt))
        call mono_surface_point(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%n_leg, point, st, 1.0_dp)
        if (st /= MONO_OK) return
        call mono_surface_operators(s%b, s%nper, 0.0_dp, -1.0_dp, dtheta, along, across, st, both)
        if (st /= MONO_OK) return
        dzeta = both - dtheta
        ! Scales of the rows, the same for all numbers of Legendre polynomials
        call ntv_collision_rows(s%species, s%lnlambda, s%grid, s%model, 2, rows, ratio, d3, d4, d6, &
            vt, tz, st)
        if (st /= NTV_OK) return
        nx = size(d3); nm = nx*ns; n = point%n
        call surface_forces(s, er, f, rate)
        ! W is linear in the forces and in d: a unit force of species 1 gives the weights
        unit = 0; unit(1, 1) = 1; d = 0
        do t = 1, nt
            call flux_adjoint(s, d, unit, all_targets(t), w, fbar)
            weights(:, :, t) = transpose(w(:, 1, :, 1))
        end do
        allocate (h(n, 0:point%lmax, nm, ns, 3), lambda(n, 0:point%lmax, nm, nt), &
            zeta(nm, nt), electric(nm), mean(n, 0:point%lmax, nm))
        call surface_transport(s%b, s%nper, s%q, s%i_over_g, s%kappa, s%species, s%lnlambda, &
            s%grid, s%model, s%n_leg, d, iterations, status, electric_rate=rate, solution=h, &
            drives=[.true., .true., .false.], weights=weights, adjoint=lambda, adjoint_mean=zeta, &
            gpu=s%gpu)
        if (status /= SURFACE_OK) return
        do a = 1, ns
            call dk_surface_electric_scale(1.0_dp, vt(a), s%grid%x(2:), ratio(:, a), &
                electric((a - 1)*nx + 1:a*nx))
        end do
        mean = 0
        do jf = 1, 2
            do c = 1, ns
                mean = mean + f(jf, c)*h(:, :, :, c, jf)
            end do
        end do
        deallocate (h)
        do t = 1, nt
            call flux_adjoint(s, d, f, all_targets(t), w, fbar, values(t), part(t))
            rate_bar = 0
            !$omp parallel do reduction(+:rate_bar)
            do m = 1, nm
                rate_bar = rate_bar - electric(m)*sum(lambda(:, :, m, t)*matmul(point%exb, &
                    mean(:, :, m)))
            end do
            !$omp end parallel do
            call force_adjoint(s, er, fbar, rate_bar, part(t))
        end do
        if (ambipolar) then
            if (present(current)) current = values(nt)
            status = SURFACE_SINGULAR
            if (.not. abs(part(nt)%er) > 0) return
            part(nt)%psi_r = part(nt)%psi_r - values(nt)/s%psi_r
            do t = 1, size(target)
                scale = (part(t)%er + target(t)%field)/part(nt)%er
                ! Newton step to the root in W
                values(t) = values(t) + target(t)%field*er - scale*values(nt)
                call subtract(part(t), scale, part(nt))
                lambda(:, :, :, t) = lambda(:, :, :, t) - scale*lambda(:, :, :, nt)
                zeta(:, t) = zeta(:, t) - scale*zeta(:, nt)
                weights(:, :, t) = weights(:, :, t) - scale*weights(:, :, nt)
            end do
        end if
        value = values(:size(target))
        status = SURFACE_OK
        do t = 1, size(target)
            call clear(total, n)
            call fields(lambda(:, :, :, t), zeta(:, t), weights(:, :, t), part(t), total)
            call surface_adjoint(s, dtheta, dzeta, total, part(t), st)
            if (st /= ADJOINT_OK) status = SURFACE_SINGULAR
            gradient(t) = part(t)
        end do
    contains
        subroutine fields(y, border, weight, g, total)
            !! Derivatives in the fields at the points, and in kappa and q at fixed fields
            real(dp), intent(in) :: y(:, 0:, :), border(:), weight(:, :)
            type(surface_gradient_t), intent(inout) :: g
            type(point_adjoint_t), intent(inout) :: total
            type(point_adjoint_t) :: one
            real(dp) :: explicit, source, radial, parallel
            integer :: m, a, k
            explicit = 0
            !$omp parallel default(shared) private(one, m, a, k, source, radial, parallel)
            call clear(one, n)
            !$omp do schedule(static) reduction(+:explicit)
            do m = 1, nm
                a = (m - 1)/nx + 1; k = m - (a - 1)*nx
                associate (p => point%p)
                    ! Sources: radial drift times the forces
                    source = ratio(k, a)/(vt(a)*d3(k))*tz(a)*(-2/(s%kappa*s%q)) &
                        *(d4(k)*f(1, a) + d6(k)*f(2, a))
                    one%drift0 = one%drift0 + source*y(:, 0, m)
                    one%drift2 = one%drift2 + source*y(:, 2, m)
                    explicit = explicit + source*sum(p%drift0*y(:, 0, m) + p%drift2*y(:, 2, m))
                    ! Moments
                    radial = -4*tz(a)/(sqrt(pi)*s%kappa*s%q)*(d4(k)*weight(1, a) &
                        + d6(k)*weight(2, a))
                    parallel = 2*vt(a)/(3*sqrt(pi))*d3(k)*weight(3, a)
                    one%drift0 = one%drift0 + radial*p%weight*mean(:, 0, m)
                    one%drift2 = one%drift2 + radial*p%weight*mean(:, 2, m)/5
                    one%drive_e = one%drive_e + parallel*p%weight*mean(:, 1, m)
                    one%weight = one%weight + radial*(p%drift0*mean(:, 0, m) &
                        + p%drift2*mean(:, 2, m)/5) + parallel*p%drive_e*mean(:, 1, m) &
                        - border(m)*mean(:, 0, m)
                    explicit = explicit + radial*sum(p%weight*(p%drift0*mean(:, 0, m) &
                        + p%drift2*mean(:, 2, m)/5))
                end associate
                call operator_adjoint(point, s%q, s%i_over_g, dtheta, dzeta, ratio(k, a), &
                    rate*electric(m), y(:, :, m), mean(:, :, m), one)
            end do
            !$omp end do
            !$omp critical (surface_gradient_sum)
            call collect(total, one)
            !$omp end critical (surface_gradient_sum)
            !$omp end parallel
            ! Sources and radial moments are proportional to 1/(kappa q)
            g%kappa = g%kappa - explicit/s%kappa
            g%q = g%q - explicit/s%q
        end subroutine fields
    end subroutine surface_gradients
end module milca_dk_surface_gradient
