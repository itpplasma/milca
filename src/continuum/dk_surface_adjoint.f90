!> Parts that the derivatives of the drift-kinetic solvers of one surface share
!! (docs/drift-kinetics.md, "Derivatives on a surface"): the scalar W of fluxes and flows, its
!! derivatives in the forces, and the way back from the fields at the surface points to
!! b(theta, zeta), q, I/G and kappa.
module milca_dk_surface_adjoint
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_dk_ambipolar, only: ambipolar_surface_t
    use milca_dk_ambipolar_leaves, only: dk_ambipolar_electric, dk_ambipolar_electric_vjp
    use milca_dk_collop, only: collop_qe
    use milca_dk_mono, only: mono_factor_t
    use milca_dk_mono_leaves, only: dk_mono_point_vjp, dk_mono_exb_point, dk_mono_exb_point_vjp, &
        dk_surface_force_point, dk_surface_force_point_vjp, dk_surface_flux_point, &
        dk_surface_flux_point_vjp
    implicit none
    private
    public :: surface_target_t, surface_gradient_t, point_adjoint_t
    public :: surface_target_fits, surface_forces, flux_adjoint, force_adjoint, operator_adjoint, &
        surface_adjoint, radial_current, subtract, clear, collect
    integer, parameter, public :: ADJOINT_OK = 0, ADJOINT_SINGULAR = 1

    !> W = sum_a (particle_a <Gamma_a.grad psi> + energy_a <Q_a.grad psi> + flow_a <b u_a>), Q the flux
    !! of kinetic energy. field: weight of E_r itself at the ambipolar field
    type :: surface_target_t
        real(dp), allocatable :: particle(:), energy(:), flow(:)
        real(dp) :: field = 0
    end type surface_target_t

    !> Derivatives of W in the inputs of ambipolar_surface_t and in E_r. At the ambipolar field er is
    !! zero and the others contain the change of E_r.
    type :: surface_gradient_t
        real(dp) :: er = 0, psi_r = 0, q = 0, i_over_g = 0, kappa = 0
        real(dp), allocatable :: dln_n(:), dln_t(:), b(:, :)
    end type surface_gradient_t

    !> Adjoints of the fields at the surface points
    type :: point_adjoint_t
        real(dp), allocatable :: stream(:), mirror(:), drift0(:), drift2(:), drive_e(:), weight(:), &
            advection(:), g(:)
        real(dp) :: q = 0, i_over_g = 0
    end type point_adjoint_t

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
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
    end interface
contains
    pure logical function surface_target_fits(s, target) result(fits)
        type(ambipolar_surface_t), intent(in) :: s
        type(surface_target_t), intent(in) :: target
        fits = all([size(target%particle), size(target%energy), size(target%flow), size(s%dln_n), &
            size(s%dln_t)] == size(s%species))
    end function surface_target_fits

    subroutine surface_forces(s, er, f, rate)
        !! Forces f(drive, species) and electric rate at the field er
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: er
        real(dp), intent(out) :: f(:, :), rate
        real(dp) :: phi
        integer :: c
        call dk_ambipolar_electric(er, s%psi_r, s%q, s%i_over_g, phi, rate)
        do c = 1, size(s%species)
            call dk_surface_force_point(s%dln_n(c)/s%psi_r, s%dln_t(c)/s%psi_r, phi, 0.0_dp, &
                s%species(c)%z, collop_qe, s%species(c)%t, f(1, c), f(2, c), f(3, c))
        end do
    end subroutine surface_forces

    subroutine force_adjoint(s, er, fbar, rate_bar, gradient)
        !! Backwards through surface_forces
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: er, fbar(:, :), rate_bar
        class(surface_gradient_t), intent(inout) :: gradient
        real(dp) :: phi, rate, phi_bar, dphi, unused(4)
        integer :: c
        call dk_ambipolar_electric(er, s%psi_r, s%q, s%i_over_g, phi, rate)
        allocate (gradient%dln_n(size(s%species)), gradient%dln_t(size(s%species)))
        phi_bar = 0
        do c = 1, size(s%species)
            call dk_surface_force_point_vjp(s%dln_n(c)/s%psi_r, s%dln_t(c)/s%psi_r, phi, 0.0_dp, &
                s%species(c)%z, collop_qe, s%species(c)%t, fbar(1, c), fbar(2, c), 0.0_dp, &
                gradient%dln_n(c), gradient%dln_t(c), dphi, unused(1), unused(2), unused(3), &
                unused(4))
            phi_bar = phi_bar + dphi
        end do
        gradient%dln_n = gradient%dln_n/s%psi_r; gradient%dln_t = gradient%dln_t/s%psi_r
        call dk_ambipolar_electric_vjp(er, s%psi_r, s%q, s%i_over_g, phi_bar, rate_bar, &
            gradient%er, unused(1), unused(2), unused(3))
        gradient%psi_r = unused(1) - (sum(gradient%dln_n*s%dln_n) &
            + sum(gradient%dln_t*s%dln_t))/s%psi_r
        gradient%q = gradient%q + unused(2)
        gradient%i_over_g = gradient%i_over_g + unused(3)
    end subroutine force_adjoint

    subroutine flux_adjoint(s, d, f, target, w, fbar, total, gradient)
        !! Adjoints w of the transport matrix d and fbar of the forces f. total: W, with its explicit
        !! derivatives in q and i_over_g
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: d(:, :, :, :), f(:, :)
        type(surface_target_t), intent(in) :: target
        real(dp), intent(out) :: w(:, :, :, :), fbar(:, :)
        real(dp), intent(out), optional :: total
        class(surface_gradient_t), intent(inout), optional :: gradient
        real(dp) :: x(16), y(3)
        integer :: a, c
        fbar = 0
        if (present(total)) total = 0
        do c = 1, size(s%species)
            do a = 1, size(s%species)
                associate (o => d(a, c, :, :), n => s%species(a)%n, t => s%species(a)%t)
                    call dk_surface_flux_point_vjp(s%q, s%i_over_g, n, t, o(1, 1), o(2, 1), &
                        o(3, 1), o(1, 2), o(2, 2), o(3, 2), o(1, 3), o(2, 3), o(3, 3), f(1, c), &
                        f(2, c), f(3, c), target%particle(a), target%energy(a), target%flow(a), &
                        x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), x(11), x(12), &
                        x(13), x(14), x(15), x(16))
                    w(a, c, :, :) = reshape(x(5:13), [3, 3])
                    fbar(:, c) = fbar(:, c) + x(14:16)
                    if (.not. present(total)) cycle
                    gradient%q = gradient%q + x(1)
                    gradient%i_over_g = gradient%i_over_g + x(2)
                    call dk_surface_flux_point(s%q, s%i_over_g, n, t, o(1, 1), o(2, 1), o(3, 1), &
                        o(1, 2), o(2, 2), o(3, 2), o(1, 3), o(2, 3), o(3, 3), f(1, c), f(2, c), &
                        f(3, c), y(1), y(2), y(3))
                    total = total + target%particle(a)*y(1) + target%energy(a)*y(2) &
                        + target%flow(a)*y(3)
                end associate
            end do
        end do
    end subroutine flux_adjoint

    subroutine operator_adjoint(point, q, i_over_g, dtheta, dzeta, scale, omega, lambda, h, a)
        !! Adds the derivatives of -lambda^T (scale streaming and mirror force + omega drift) h in the
        !! point fields to a. dzeta: derivative with the number of periods, omega is fixed
        type(mono_factor_t), intent(in) :: point
        real(dp), intent(in) :: q, i_over_g, dtheta(:, :), dzeta(:, :), scale, omega, &
            lambda(:, 0:), h(:, 0:)
        type(point_adjoint_t), intent(inout) :: a
        real(dp) :: th(point%n, 0:point%lmax), zh(point%n, 0:point%lmax), advection(point%n)
        integer :: l
        call dgemm('N', 'N', point%n, point%lmax + 1, point%n, 1.0_dp, dtheta, point%n, h, &
            point%n, 0.0_dp, th, point%n)
        call dgemm('N', 'N', point%n, point%lmax + 1, point%n, 1.0_dp, dzeta, point%n, h, &
            point%n, 0.0_dp, zh, point%n)
        do l = 0, point%lmax
            if (l > 0) call couple(l, l - 1, l/real(2*l - 1, dp), (l - 1)*l/real(2*l - 1, dp))
            if (l < point%lmax) call couple(l, l + 1, (l + 1)/real(2*l + 3, dp), &
                -(l + 1)*(l + 2)/real(2*l + 3, dp))
        end do
        if (.not. abs(omega) > 0) return
        ! b^2/<b^2> as in mono_surface_point
        call dk_mono_exb_point(point%p%drive_e, point%n/point%p%weight_sum, 1.0_dp, advection)
        do l = 0, point%lmax
            a%advection = a%advection - omega*lambda(:, l)*(th(:, l) - i_over_g*zh(:, l))
            a%i_over_g = a%i_over_g + omega*sum(lambda(:, l)*advection*zh(:, l))
        end do
    contains
        subroutine couple(row, from, streaming, mirror)
            integer, intent(in) :: row, from
            real(dp), intent(in) :: streaming, mirror
            a%stream = a%stream - scale*streaming*lambda(:, row)*(th(:, from) + q*zh(:, from))
            a%q = a%q - scale*streaming*sum(lambda(:, row)*point%p%stream*zh(:, from))
            a%mirror = a%mirror - scale*mirror*lambda(:, row)*h(:, from)
        end subroutine couple
    end subroutine operator_adjoint

    subroutine surface_adjoint(s, dtheta, dzeta, a, gradient, status, g, b2, g2)
        !! Backwards from the point fields a to b, q, i_over_g and kappa. g: flow of return_flow with
        !! the adjoints b2 and g2 of <b^2> and <g^2>
        type(ambipolar_surface_t), intent(in) :: s
        real(dp), intent(in) :: dtheta(:, :), dzeta(:, :)
        type(point_adjoint_t), intent(inout) :: a
        class(surface_gradient_t), intent(inout) :: gradient
        integer, intent(out) :: status
        real(dp), intent(in), optional :: g(:), b2, g2
        real(dp), dimension(size(s%b)) :: bv, weight, along, across, bbar, along_bar, across_bar, gb, gt, gk, &
            weight_bar, zero, mean_bar, per_rate
        real(dp), allocatable :: system(:, :), x(:, :)
        real(dp) :: raw
        integer, allocatable :: pivot(:)
        integer :: n, info
        n = size(bv); zero = 0
        bv = reshape(s%b, [n]); raw = sum(1/bv**2); weight = 1/bv**2/raw
        along = matmul(dtheta, bv) + s%q*matmul(dzeta, bv)
        across = matmul(dtheta, bv) - s%i_over_g*matmul(dzeta, bv)
        bbar = 0
        if (present(g)) then
            a%g = a%g + 2*g2*weight*g
            a%weight = a%weight + g2*g**2 + b2*bv**2
            bbar = 2*b2*weight*bv
        end if
        call dk_mono_exb_point_vjp(bv, n/raw, 1.0_dp, a%advection, gb, mean_bar, per_rate)
        bbar = bbar + gb
        weight_bar = (a%weight - sum(a%weight*weight))/raw - sum(mean_bar)*n/raw**2
        call dk_mono_point_vjp(bv, along, s%kappa, a%stream, a%mirror, zero, zero, a%drive_e, &
            weight_bar, gb, along_bar, gk)
        bbar = bbar + gb; gradient%kappa = gradient%kappa + sum(gk)
        call dk_mono_point_vjp(bv, across, s%kappa, zero, zero, a%drift0, a%drift2, zero, zero, gb, &
            across_bar, gk)
        bbar = bbar + gb; gradient%kappa = gradient%kappa + sum(gk)
        gradient%q = gradient%q + a%q + dot_product(along_bar, matmul(dzeta, bv))
        status = ADJOINT_OK
        if (present(g)) then
            ! g = b y, D y + c = -2 across/b^3, sum(y) = 0
            allocate (system(n + 1, n + 1), x(n + 1, 1), pivot(n + 1))
            system = 1; system(:n, :n) = dtheta + s%q*dzeta; system(n + 1, n + 1) = 0
            x(:n, 1) = bv*a%g; x(n + 1, 1) = 0
            call dgetrf(n + 1, n + 1, system, n + 1, pivot, info)
            if (info == 0) call dgetrs('T', n + 1, 1, system, n + 1, pivot, x, n + 1, info)
            if (info /= 0) then
                status = ADJOINT_SINGULAR
                return
            end if
            gt = x(:n, 1)
            bbar = bbar + a%g*g/bv + 6*across*gt/bv**4
            across_bar = across_bar - 2*gt/bv**3
            gradient%q = gradient%q - dot_product(gt, matmul(dzeta, g/bv))
        end if
        gradient%i_over_g = gradient%i_over_g + a%i_over_g &
            - dot_product(across_bar, matmul(dzeta, bv))
        bbar = bbar + matmul(along_bar + across_bar, dtheta) &
            + matmul(s%q*along_bar - s%i_over_g*across_bar, dzeta)
        gradient%b = reshape(bbar, shape(s%b))
    end subroutine surface_adjoint

    pure function radial_current(s) result(target)
        !! J [A/m^2]
        type(ambipolar_surface_t), intent(in) :: s
        type(surface_target_t) :: target
        target%particle = s%species%z*collop_qe/s%psi_r
        allocate (target%energy(size(s%species)), target%flow(size(s%species)), source=0.0_dp)
    end function radial_current

    subroutine subtract(a, factor, b)
        !! a - factor b at the field where the derivative in E_r vanishes, all but b(theta, zeta)
        type(surface_gradient_t), intent(inout) :: a
        real(dp), intent(in) :: factor
        type(surface_gradient_t), intent(in) :: b
        a%er = 0
        a%psi_r = a%psi_r - factor*b%psi_r
        a%q = a%q - factor*b%q
        a%i_over_g = a%i_over_g - factor*b%i_over_g
        a%kappa = a%kappa - factor*b%kappa
        a%dln_n = a%dln_n - factor*b%dln_n
        a%dln_t = a%dln_t - factor*b%dln_t
    end subroutine subtract

    subroutine clear(a, n)
        type(point_adjoint_t), intent(out) :: a
        integer, intent(in) :: n
        allocate (a%stream(n), a%mirror(n), a%drift0(n), a%drift2(n), a%drive_e(n), a%weight(n), &
            a%advection(n), a%g(n), source=0.0_dp)
    end subroutine clear

    subroutine collect(a, part)
        type(point_adjoint_t), intent(inout) :: a
        type(point_adjoint_t), intent(in) :: part
        a%stream = a%stream + part%stream; a%mirror = a%mirror + part%mirror
        a%drift0 = a%drift0 + part%drift0; a%drift2 = a%drift2 + part%drift2
        a%drive_e = a%drive_e + part%drive_e; a%weight = a%weight + part%weight
        a%advection = a%advection + part%advection; a%g = a%g + part%g
        a%q = a%q + part%q; a%i_over_g = a%i_over_g + part%i_over_g
    end subroutine collect
end module milca_dk_surface_adjoint
