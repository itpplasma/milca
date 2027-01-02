!> Transport matrix of a 3D surface with the energy-coupled linearised
!! collision operator in real arithmetic (the n = 0 problem has no complex
!! part), the faster solver of the operator of ntv_surface_coefficients: same
!! drives, responses and units (see there), same collision rows
!! (ntv_collision_rows), same Legendre x Fourier surface discretisation, with
!! the density null space of each speed node bordered as in dk_mono (a
!! density source and <w h_0> = 0 per node instead of the unweighted mean).
!!
!! Unknowns h(i, l, m): surface point i, Legendre degree l, speed-species
!! index m = (a - 1) n_x + k. After the row scaling the operator is
!! S x R + E x W - I x C_l (S streaming and mirror force per unit speed, R the
!! streaming coefficient of each node, C_l the collision rows of degree l);
!! S acts on all m at once as two dense surface matrices per degree.
!! FGMRES is right-preconditioned by one dk_mono factorisation per eigenmode
!! of R^-1 C_4 (complex pairs by their real and imaginary parts), with the
!! diagonal of V^-1 R^-1 C_l V as the rate of degree l: exact for pitch-angle
!! scattering. The electric drift is diagonal in the speed nodes and not in the
!! modes. With an electric field a second factorisation per node, with the
!! diagonal of C_l, therefore solves for the residual that the first one leaves:
!!     z = P_1 r,   z <- z + P_2 (r - A z).
!! On a W7-X surface at 3 keV this takes 64 iterations, the modes alone do not
!! converge and the nodes alone take 950. Memory is that of n_x n_s monoenergetic
!! surface problems per factorisation, solved in parallel.
module milca_dk_surface
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_krylov, only: real_fgmres, real_linear_operator_t, KRYLOV_OK, &
        KRYLOV_STAGNATION
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_special_legendre, only: legendre_p, legendre_p_derivative
    use milca_dk_mono, only: mono_factor_t, mono_surface_point, mono_factor_rates, &
        mono_solve, mono_solve_transpose, mono_coupling, mono_surface_operators, MONO_OK
    use milca_dk_ntv, only: ntv_collision_rows, NTV_OK
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_moments, collop_qe, COLLOP_FULL, &
        COLLOP_MOMENTUM
    use milca_dk_surface_gpu, only: surface_device_t, surface_gpu_t, surface_gpu_init, surface_gpu_factor, &
        surface_gpu_solve, GPU_OK, GPU_SINGULAR, GPU_STALLED
    use milca_dk_mono_leaves, only: dk_surface_electric_scale, dk_surface_force_point, &
        dk_surface_flux_point, dk_surface_torque_point, dk_surface_prescribed_flux_point
    implicit none
    private
    public :: surface_transport, surface_fluxes, surface_prescribed_fluxes, surface_coefficients, surface_drive
    public :: surface_full_exb_t, surface_full_exb_setup, surface_full_exb_apply
    integer, parameter, public :: SURFACE_OK = 0, SURFACE_BAD_INPUT = 1, &
        SURFACE_SINGULAR = 2, SURFACE_NO_CONVERGENCE = 3, SURFACE_NO_GPU = 4

    real(dp), parameter :: pi = 4*atan(1.0_dp)
    ! Relative residual of the FGMRES solves.
    real(dp), parameter :: tolerance = 1e-10_dp
    ! FGMRES restart length: first and largest. On fine speed grids (8 x 6
    ! elements) the preconditioned system needs a Krylov space of a few
    ! hundred vectors; a shorter cycle ends with the true residual unchanged
    ! and FGMRES reports stagnation, so the cycle length doubles from the
    ! iterate reached (issue 599). Krylov memory is 2 x length vectors.
    integer, parameter :: restart = 100, restart_max = 800, max_iterations = 5000

    type :: surface_full_exb_t
        private
        real(dp), allocatable :: d_perp(:, :), measure(:), metric(:), &
            mass(:, :), speed_derivative(:, :), speed_pitch(:, :), pitch_derivative(:, :)
    end type

    !> Factorisations that are diagonal in the coordinates V^-1 h of the speed nodes.
    type :: transport_basis_t
        type(mono_factor_t), allocatable :: factor(:)
        real(dp), allocatable :: v(:, :), inverse(:, :)
        !> Diagonals of V^-1 R^-1 C_l V, rate(0:lmax, nm), and of the electric drift
        real(dp), allocatable :: rate(:, :), electric(:)
    end type
    !> Data of surface_transport that its bordered operator and modal
    !> preconditioner read: h(n, 0:lmax, nm) with nm = ns nx speed nodes.
    type :: transport_data_t
        integer :: n = 0, lmax = 0, nm = 0, ns = 0, nx = 0
        logical :: full = .false., transposed = .false.
        real(dp) :: rate = 0
        type(mono_factor_t), pointer :: geo => null()
        type(transport_basis_t), pointer :: bases(:) => null()
        type(surface_full_exb_t), pointer :: full_exb => null()
        real(dp), pointer :: lo(:, :, :) => null(), up(:, :, :) => null(), &
            coll(:, :, :) => null(), electric_rows(:) => null(), rinv(:) => null(), &
            ratio(:, :) => null(), &
            vt(:) => null(), d3(:) => null()
    end type
    !> y = A x with the border: h-rows plus mu at l = 0, then <w h_0> rows.
    type, extends(real_linear_operator_t) :: transport_operator_t
        type(transport_data_t) :: t
    contains
        procedure :: apply => transport_apply
    end type
    !> x = P^-1 input, one bordered dk_mono solve per mode and basis.
    type, extends(real_linear_operator_t) :: transport_preconditioner_t
        type(transport_data_t) :: t
    contains
        procedure :: apply => transport_precondition
    end type

    interface
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
        subroutine dgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, &
                lwork, info)
            import :: dp
            character, intent(in) :: jobvl, jobvr
            integer, intent(in) :: n, lda, ldvl, ldvr, lwork
            real(dp), intent(inout) :: a(lda, *)
            real(dp), intent(out) :: wr(*), wi(*), vl(ldvl, *), vr(ldvr, *), work(*)
            integer, intent(out) :: info
        end subroutine dgeev
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface

contains

    !> Coefficients of surface_transport from |B| on its grid [T], iota and the covariant
    !! Boozer components g along phi and i along theta [T m]: b becomes |B|/b0 with the mean b0,
    !! q = 1/iota, i_over_g = I/G, kappa = iota b0/(G + iota I).
    subroutine surface_coefficients(b, iota, g, i, b0, q, i_over_g, kappa, status)
        real(dp), intent(inout) :: b(:, :)
        real(dp), intent(in) :: iota, g, i
        real(dp), intent(out) :: b0, q, i_over_g, kappa
        integer, intent(out) :: status
        status = SURFACE_BAD_INPUT
        b0 = sum(b)/size(b); q = 0; i_over_g = 0; kappa = 0
        if (.not. all(b > 0) .or. iota == 0 .or. g == 0) return
        if (mod(size(b, 1), 2) == 0 .or. mod(size(b, 2), 2) == 0 .or. size(b, 1) < 3) return
        b = b/b0
        q = 1/iota
        i_over_g = i/g
        kappa = iota*b0/(g + iota*i)
        status = SURFACE_OK
    end subroutine surface_coefficients

    !> Weak full electrostatic drift on a fixed surface with f = exp(-x^2) h.
    !! The velocity coordinate x is in thermal-speed units and the pitch
    !! coordinate is v_parallel/v. Integrating the conservative phase-volume
    !! form by parts makes the density moment vanish in the discrete action.
    subroutine surface_full_exb_setup(b, nper, q, i_over_g, grid, n_leg, operator, status)
        real(dp), intent(in) :: b(:, :), q, i_over_g
        integer, intent(in) :: nper, n_leg
        type(collop_grid_t), intent(in) :: grid
        type(surface_full_exb_t), intent(out) :: operator
        integer, intent(out) :: status
        real(dp), allocatable :: parallel(:, :), b_parallel(:), b_perp(:), flat_b(:), &
            unused_mass(:, :), unused_moment(:), pitch(:), weight(:), p(:, :), dp_dxi(:, :)
        integer :: l, count

        status = SURFACE_BAD_INPUT
        if (grid%n < 3 .or. n_leg < 3) return
        if (.not. all(ieee_is_finite(b)) .or. .not. all(ieee_is_finite([q, i_over_g]))) return
        call mono_surface_operators(b, nper, q, i_over_g, parallel, b_parallel, b_perp, &
            status, operator%d_perp)
        if (status /= MONO_OK) then
            status = SURFACE_BAD_INPUT
            return
        end if
        flat_b = reshape(b, [size(b)])
        operator%measure = 1/flat_b**2
        operator%metric = operator%measure*b_perp/(2*flat_b)
        allocate (operator%mass(grid%n, grid%n), operator%speed_derivative(grid%n, grid%n), &
            unused_mass(grid%n, grid%n), unused_moment(grid%n))
        call collop_moments(grid, 2, 2, operator%mass, unused_moment)
        call collop_moments(grid, 3, 2, unused_mass, unused_moment, operator%speed_derivative)
        count = n_leg + 1
        allocate (pitch(count), weight(count), p(count, 0:n_leg-1), dp_dxi(count, 0:n_leg-1))
        call gauss_legendre(count, pitch, weight)
        do l = 0, n_leg-1
            p(:, l) = legendre_p(l, 0, pitch)
            dp_dxi(:, l) = legendre_p_derivative(l, 0, pitch)
        end do
        operator%speed_pitch = matmul(transpose(p), spread(weight*(1+pitch**2), 2, n_leg)*p)
        operator%pitch_derivative = matmul(transpose(dp_dxi), &
            spread(weight*pitch*(1-pitch**2), 2, n_leg)*p)
        status = SURFACE_OK
    end subroutine surface_full_exb_setup

    !> Full electric contribution at unit angular rate to the Galerkin
    !! residual. h(point, degree, speed) and the output include x=0. The
    !! output carries the unnormalised phase-volume weight on the test basis.
    subroutine surface_full_exb_apply(operator, h, action, status)
        type(surface_full_exb_t), intent(in) :: operator
        real(dp), intent(in) :: h(:, 0:, :)
        real(dp), intent(out) :: action(:, 0:, :)
        integer, intent(out) :: status
        integer :: lmax, n, nx

        status = SURFACE_BAD_INPUT
        if (.not. allocated(operator%mass)) return
        n = size(operator%measure)
        nx = size(operator%mass, 1)
        lmax = size(operator%speed_pitch, 1)-1
        if (any(shape(h) /= [n, lmax+1, nx]) .or. any(shape(h) /= shape(action))) return
        call full_exb_action(operator, h, action)
        status = SURFACE_OK
    end subroutine surface_full_exb_apply

    subroutine full_exb_action(operator, h, action)
        type(surface_full_exb_t), intent(in) :: operator
        real(dp), intent(in) :: h(:, 0:, :)
        real(dp), intent(out) :: action(:, 0:, :)
        real(dp), allocatable :: mass(:, :, :), derivative(:, :, :)
        integer :: l, j, lmax, n, nx
        n = size(h, 1)
        lmax = ubound(h, 2)
        nx = size(h, 3)
        allocate (mass(n, 0:lmax, nx), derivative(n, 0:lmax, nx))
        do l = 0, lmax
            mass(:, l, :) = matmul(h(:, l, :), transpose(operator%mass))
            derivative(:, l, :) = matmul(h(:, l, :), transpose(operator%speed_derivative))
        end do
        do l = 0, lmax
            action(:, l, :) = -2.0_dp/(2*l+1)*matmul(transpose(operator%d_perp), &
                spread(operator%measure, 2, nx)*mass(:, l, :))
            do j = l-2, l+2, 2
                if (j < 0 .or. j > lmax) cycle
                action(:, l, :) = action(:, l, :) - spread(operator%metric, 2, nx) &
                    *(operator%speed_pitch(l+1, j+1)*derivative(:, j, :) &
                    +operator%pitch_derivative(l+1, j+1)*mass(:, j, :))
            end do
        end do
    end subroutine full_exb_action

    !> SI moments of a surface_transport matrix. Logarithmic gradients and
    !> phi_prime are derivatives in toroidal flux psi_t (Wb/radian), and
    !> E_parallel = parallel_field*b. Outputs are <Gamma.grad psi_t>, the
    !> kinetic-energy flux, and <b*u_parallel>. The optional torque is the
    !> toroidal Lorentz torque on each species for
    !> B = grad psi_t x grad theta + iota grad zeta x grad psi_t.
    subroutine surface_fluxes(d, q, i_over_g, species, ln_n_prime, ln_t_prime, &
            phi_prime, parallel_field, particle_flux, energy_flux, parallel_flow, &
            status, torque, radial_current)
        real(dp), intent(in) :: d(:, :, :, :), q, i_over_g, ln_n_prime(:), &
            ln_t_prime(:), phi_prime, parallel_field
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(out) :: particle_flux(:), energy_flux(:), parallel_flow(:)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: torque(:), radial_current
        real(dp), parameter :: elementary = 1.602176634e-19_dp
        real(dp) :: forces(3, size(species)), contribution(3), current, moment
        integer :: ns, a, sb
        status = SURFACE_BAD_INPUT
        ns = size(species)
        particle_flux = 0
        energy_flux = 0
        parallel_flow = 0
        if (present(torque)) torque = 0
        if (present(radial_current)) radial_current = 0
        if (ns < 1 .or. any(shape(d) /= [ns, ns, 3, 3])) return
        if (size(ln_n_prime) /= ns .or. size(ln_t_prime) /= ns) return
        if (size(particle_flux) /= ns .or. size(energy_flux) /= ns .or. &
            size(parallel_flow) /= ns) return
        if (present(torque)) then
            if (size(torque) /= ns) return
        end if
        if (.not. all(ieee_is_finite([q, i_over_g, phi_prime, parallel_field]))) return
        if (q == 0 .or. q+i_over_g == 0) return
        if (.not. all(ieee_is_finite(d))) return
        if (.not. all(ieee_is_finite(ln_n_prime)) .or. &
            .not. all(ieee_is_finite(ln_t_prime))) return
        do a = 1, ns
            if (.not. all(ieee_is_finite([species(a)%n, species(a)%t, species(a)%z]))) return
            if (species(a)%n <= 0 .or. species(a)%t <= 0 .or. species(a)%z == 0) return
            call dk_surface_force_point(ln_n_prime(a), ln_t_prime(a), phi_prime, &
                parallel_field, species(a)%z, elementary, species(a)%t, &
                forces(1, a), forces(2, a), forces(3, a))
        end do
        do a = 1, ns
            do sb = 1, ns
                call dk_surface_flux_point(q, i_over_g, species(a)%n, species(a)%t, &
                    d(a, sb, 1, 1), d(a, sb, 2, 1), d(a, sb, 3, 1), &
                    d(a, sb, 1, 2), d(a, sb, 2, 2), d(a, sb, 3, 2), &
                    d(a, sb, 1, 3), d(a, sb, 2, 3), d(a, sb, 3, 3), &
                    forces(1, sb), forces(2, sb), forces(3, sb), &
                    contribution(1), contribution(2), contribution(3))
                particle_flux(a) = particle_flux(a)+contribution(1)
                energy_flux(a) = energy_flux(a)+contribution(2)
                parallel_flow(a) = parallel_flow(a)+contribution(3)
            end do
            call dk_surface_torque_point(particle_flux(a), q, species(a)%z, elementary, &
                current, moment)
            if (.not. all(ieee_is_finite([current, moment]))) return
            if (present(torque)) torque(a) = moment
            if (present(radial_current)) radial_current = radial_current+current
        end do
        if (.not. all(ieee_is_finite(particle_flux)) .or. &
            .not. all(ieee_is_finite(energy_flux)) .or. &
            .not. all(ieee_is_finite(parallel_flow))) return
        if (present(radial_current)) then
            if (.not. ieee_is_finite(radial_current)) return
        end if
        status = SURFACE_OK
    end subroutine surface_fluxes

    !> Factors (jf, sb) of the drives of surface_transport under the forces of surface_fluxes, whose
    !! sum is the response in the units of surface_prescribed_fluxes.
    subroutine surface_drive(q, i_over_g, species, ln_n_prime, ln_t_prime, phi_prime, parallel_field, &
            drive)
        real(dp), intent(in) :: q, i_over_g, ln_n_prime(:), ln_t_prime(:), phi_prime, parallel_field
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(out) :: drive(:, :)
        real(dp) :: force(3), unused(2), d(3)
        integer :: a, k
        do a = 1, size(species)
            call dk_surface_force_point(ln_n_prime(a), ln_t_prime(a), phi_prime, parallel_field, &
                species(a)%z, collop_qe, species(a)%t, force(1), force(2), force(3))
            do k = 1, 3
                ! The flow of a response 1/2 to this drive alone
                d = 0; d(k) = 0.5_dp
                call dk_surface_flux_point(q, i_over_g, species(a)%n, species(a)%t, 0.0_dp, 0.0_dp, d(1), &
                    0.0_dp, 0.0_dp, d(2), 0.0_dp, 0.0_dp, d(3), force(1), force(2), force(3), &
                    unused(1), unused(2), drive(k, a))
            end do
        end do
    end subroutine surface_drive

    !> SI fluxes of species responses in the units of their unknowns (f = F h),
    !> such as d_prescribed of surface_transport: <Gamma.grad psi_t>, the
    !> kinetic-energy flux and <b u_parallel>, as surface_fluxes.
    subroutine surface_prescribed_fluxes(m, q, i_over_g, species, particle_flux, &
            energy_flux, parallel_flow, status)
        real(dp), intent(in) :: m(:, :), q, i_over_g
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(out) :: particle_flux(:), energy_flux(:), parallel_flow(:)
        integer, intent(out) :: status
        integer :: a, ns
        status = SURFACE_BAD_INPUT
        ns = size(species)
        particle_flux = 0
        energy_flux = 0
        parallel_flow = 0
        if (any(shape(m) /= [3, ns]) .or. size(particle_flux) /= ns .or. &
            size(energy_flux) /= ns .or. size(parallel_flow) /= ns) return
        if (.not. all(ieee_is_finite([q, i_over_g])) .or. .not. all(ieee_is_finite(m))) return
        if (q == 0 .or. q + i_over_g == 0) return
        do a = 1, ns
            call dk_surface_prescribed_flux_point(q, i_over_g, species(a)%n, species(a)%t, &
                m(1, a), m(2, a), m(3, a), particle_flux(a), energy_flux(a), parallel_flow(a))
        end do
        status = SURFACE_OK
    end subroutine surface_prescribed_fluxes

    !> Arguments and d as in ntv_surface_coefficients; iterations the FGMRES
    !> iterations summed over the 3 n_s drives and requested tangents.
    !> electric_rate = Phi'_t G/(G+iota I) in 1/s selects incompressible
    !> electric drift. full_local_electric includes electric speed and pitch
    !> advection with the same per-speed distribution constraint. d_drate
    !> holds field, species and collision inputs fixed.
    !>
    !> phi1(n_theta, n_zeta) is a prescribed in-surface potential in volts on
    !> the grid of b. With F = f_M(psi, H), H = m v^2/2 + Z e Phi_1, the
    !> unknown is f - F, and the response linear in Phi_1 has three sources,
    !> eps = Z e Phi_1/T:
    !>   (a) the radial E x B drift on f_M, whose ratio to the magnetic drift is
    !>       Z e B d_perp Phi_1 / (T x^2 (1 + xi^2) d_perp B), d_perp = d_theta -
    !>       (I/G) d_zeta: the radial-drive row with (1 + xi^2) x^2 tz b_drift/b
    !>       replaced by d_perp Phi_1 (P_0 only);
    !>   (b) the magnetic drift on the Phi_1 part of d F/d psi at fixed H,
    !>       eps f_M (-f1 + (1 - x^2) f2);
    !>   (c) the parallel electric field accelerating the first-order response g,
    !>       x' = -(v_t/2) xi E, xi' = -(v_t/(2 x)) (1 - xi^2) E,
    !>       E = b.grad eps, in the conservative weak form.
    !> The inductive drive is proportional to F, so its response has (c) and
    !>   (d) the Boltzmann factor of F, -eps times the inductive source.
    !> d_phi(a, sb, i, jf) holds the moments of d for the response of species
    !> a to these sources with force jf = 1..3 of species sb (per unit force).
    !> flow_local(i, a, sb, jf) is the local parallel flow U at point i of the
    !> response to drive jf = 1..3, normalised so that <b U> = d(a, sb, 3, jf)
    !> with <.> of weight 1/b^2; flow_local_phi(i, a, sb, jf) the same for the
    !> phi1 drive, <b U> = d_phi(a, sb, 3, jf). Point i = i_theta +
    !> n_theta (i_zeta - 1). condense_isotropic (default true) condenses the
    !> isotropic x = 0 node of the collision rows, which makes the collisions
    !> conserve density exactly; false sets h_0(0) = 0 as the NTV energy
    !> solvers do.
    !>
    !> prescribed(i, l, k, sb) is a given perturbation h of species sb (f = F
    !> (1 + sum_l h_l P_l), node k of the speed grid without x = 0; degree 0
    !> only with condense_isotropic false, since the field rows do not carry
    !> the condensed x = 0 node). It acts on every other species a through the field-particle part
    !> of the full operator, C_a[F_a, F_sb h], as a source; d_prescribed(:, a)
    !> holds the moments of the response of a in the units of h
    !> (surface_prescribed_fluxes). The species themselves couple only through
    !> model, which must not be COLLOP_FULL, so that a prescribed partner is
    !> not counted twice. solution(i, l, m, sb, jf) returns the response h to
    !> drive jf of species sb on all unknowns m (units of d).
    !>
    !> drives(jf) false skips drive jf (1 density, 2 temperature, 3 inductive)
    !> of every species and leaves its columns of d, d_drate, d_phi,
    !> flow_local, flow_local_phi and solution zero. A caller without a
    !> parallel electric field skips drive 3, whose solve for the bulk ions
    !> with a trace impurity and the full operator stalls at a relative
    !> residual near 2e-10 on fine speed grids.
    !>
    !> adjoint(i, l, m, t) and adjoint_mean(m, t) solve the transposed system for the
    !> functional sum_(j, a) weights(j, a, t) moment_j of species a, moments as in d.
    !> The mean belongs to the condition <w h_0> = 0 of node m. Not with
    !> full_local_electric.
    !>
    !> combined(jf, sb): one solution with the sum of the drives times these factors (surface_drive) in
    !! place of one for each. response(:, a) holds its moments for surface_prescribed_fluxes, d is 0.
    !!
    !> gpu: a GPU for the solver, the CPU by default. Equations, tolerance and double precision of
    !> the residual are the same. Not with full_local_electric.
    subroutine surface_transport(b, nper, q, i_over_g, kappa, species, lnlambda, grid, &
            model, n_leg, d, iterations, status, electric_rate, d_drate, full_local_electric, &
            phi1, d_phi, flow_local, flow_local_phi, condense_isotropic, prescribed, &
            d_prescribed, solution, drives, weights, adjoint, adjoint_mean, gpu, combined, response)
        real(dp), intent(in) :: b(:, :), q, i_over_g, kappa
        integer, intent(in) :: nper, n_leg
        type(collop_species_t), intent(in) :: species(:)
        real(dp), intent(in) :: lnlambda(:, :)
        type(collop_grid_t), intent(in) :: grid
        integer, intent(in) :: model
        real(dp), intent(out) :: d(:, :, :, :)
        integer, intent(out) :: iterations, status
        real(dp), intent(in), optional :: electric_rate
        real(dp), intent(out), optional :: d_drate(:, :, :, :)
        logical, intent(in), optional :: full_local_electric
        real(dp), intent(in), optional :: phi1(:, :)
        real(dp), intent(out), optional :: d_phi(:, :, :, :), flow_local(:, :, :, :), &
            flow_local_phi(:, :, :, :)
        logical, intent(in), optional :: condense_isotropic
        real(dp), intent(in), optional :: prescribed(:, 0:, :, :)
        real(dp), intent(out), optional :: d_prescribed(:, :), solution(:, 0:, :, :, :)
        logical, intent(in), optional :: drives(3)
        real(dp), intent(in), optional :: weights(:, :, :)
        real(dp), intent(out), optional :: adjoint(:, 0:, :, :), adjoint_mean(:, :)
        type(surface_device_t), intent(in), optional :: gpu
        real(dp), intent(in), optional :: combined(:, :)
        real(dp), intent(out), optional :: response(:, :)
        type(mono_factor_t), target :: geo
        type(surface_gpu_t) :: card
        type(transport_basis_t), allocatable, target :: bases(:)
        type(surface_full_exb_t), target :: full_exb
        real(dp), allocatable, target :: ratio(:, :), d3(:), vt(:), coll(:, :, :), &
            lo(:, :, :), up(:, :, :), rinv(:), electric_rows(:)
        real(dp), allocatable :: rows(:, :, :, :, :), d4(:), d6(:), &
            tz(:), rhs(:, :, :), x(:, :, :), many(:, :, :, :), &
            found(:, :, :, :), radial(:), measure(:), bv(:), &
            electric_unit(:), d_par(:, :), b_par(:), &
            b_drift(:), d_perp(:, :), dphi(:), xg(:, :, :, :, :), eps(:), epar(:), &
            pitch_a(:, :), pitch_b(:, :), d2(:, :), m1(:, :), unused(:, :), unused_v(:), &
            field_rows(:, :, :, :, :), full_rows(:, :, :, :, :), full_ratio(:, :), &
            unused_d3(:), unused_d4(:), unused_d6(:), unused_vt(:), unused_tz(:)
        real(dp) :: j0, rate
        integer :: n, lmax, ns, nx, nm, a, sb, jf, k, l, st, its, c
        logical :: accurate
        type(surface_device_t) :: device
        integer, allocatable :: drive(:, :)
        logical :: full, condense, wanted(3)

        status = SURFACE_BAD_INPUT
        condense = .true.
        if (present(condense_isotropic)) condense = condense_isotropic
        iterations = 0
        wanted = .true.
        if (present(drives)) wanted = drives
        if (present(gpu)) device = gpu
        if (all(device%bits /= [0, 32, 64])) return
        ns = size(species)
        if (any(shape(d) /= [ns, ns, 3, 3]) .or. mod(n_leg, 2) /= 0) return
        d = 0
        if (present(response)) response = 0
        if (present(combined)) then
            if (.not. present(response)) return
            if (any(shape(combined) /= [3, ns]) .or. any(shape(response) /= [3, ns])) return
            if (present(d_drate) .or. present(phi1) .or. present(flow_local) .or. present(solution)) return
        end if
        ! Their operators take the lumped nodes
        if (grid%gauss .and. (present(phi1) .or. present(prescribed) .or. present(full_local_electric))) return
        if (present(d_phi) .or. present(flow_local_phi)) then
            if (.not. present(phi1)) return
        end if
        if (present(phi1)) then
            if (any(shape(phi1) /= shape(b))) return
            if (.not. all(ieee_is_finite(phi1))) return
        end if
        if (present(d_phi)) then
            if (any(shape(d_phi) /= [ns, ns, 3, 3])) return
            d_phi = 0
        end if
        if (present(flow_local)) then
            if (any(shape(flow_local) /= [size(b), ns, ns, 3])) return
            flow_local = 0
        end if
        if (present(flow_local_phi)) then
            if (any(shape(flow_local_phi) /= [size(b), ns, ns, 3])) return
            flow_local_phi = 0
        end if
        if (present(d_prescribed)) then
            if (.not. present(prescribed)) return
            if (any(shape(d_prescribed) /= [3, ns])) return
            d_prescribed = 0
        end if
        if (present(prescribed)) then
            if (any(model == [COLLOP_FULL, COLLOP_MOMENTUM]) .or. size(prescribed, 1) /= size(b) .or. &
                size(prescribed, 3) /= grid%n - 1 .or. size(prescribed, 4) /= ns) return
            if (.not. all(ieee_is_finite(prescribed))) return
            if (condense .and. any(prescribed(:, 0, :, :) /= 0)) return
        end if
        rate = 0
        full = .false.
        if (present(full_local_electric)) full = full_local_electric
        if (present(electric_rate)) rate = electric_rate
        if (.not. ieee_is_finite(rate) .or. (full .and. device%bits /= 0)) return
        if (present(d_drate)) then
            if (any(shape(d_drate) /= shape(d))) return
            d_drate = 0
        end if
        if (present(electric_rate) .or. present(d_drate)) then
            call mono_surface_point(b, nper, q, i_over_g, kappa, n_leg, geo, st, 0.0_dp)
        else
            call mono_surface_point(b, nper, q, i_over_g, kappa, n_leg, geo, st)
        end if
        if (st /= MONO_OK) return
        if (present(prescribed)) then
            if (size(prescribed, 2) /= geo%lmax + 1) return
        end if
        if (present(solution)) then
            if (any(shape(solution) /= [geo%n, geo%lmax + 1, (grid%n - 1)*ns, ns, 3])) return
            solution = 0
        end if
        if (present(weights)) then
            if (full .or. .not. (present(adjoint) .and. present(adjoint_mean))) return
            if (size(weights, 1) /= 3 .or. size(weights, 2) /= ns) return
            if (any(shape(adjoint) /= [geo%n, geo%lmax + 1, (grid%n - 1)*ns, &
                size(weights, 3)])) return
            if (any(shape(adjoint_mean) /= [(grid%n - 1)*ns, size(weights, 3)])) return
        end if
        if (full .and. (rate /= 0 .or. present(d_drate))) then
            call surface_full_exb_setup(b, nper, q, i_over_g, grid, n_leg, full_exb, st)
            if (st /= SURFACE_OK) return
        end if
        call ntv_collision_rows(species, lnlambda, grid, model, n_leg, rows, ratio, d3, &
            d4, d6, vt, tz, st, condense_isotropic=condense)
        if (st /= NTV_OK) return
        n = geo%n
        lmax = geo%lmax
        nx = size(ratio, 1)
        nm = nx*ns
        allocate (electric_unit(nm), electric_rows(nm))
        do a = 1, ns
            call dk_surface_electric_scale(1.0_dp, vt(a), grid%x(2:), ratio(:, a), &
                                           electric_unit((a - 1)*nx + 1:a*nx))
        end do
        electric_rows = rate*electric_unit
        ! Collision rows over (node, species), node fastest.
        allocate (coll(nm, nm, 0:lmax), lo(n, n, 0:lmax), up(n, n, 0:lmax))
        do l = 0, lmax
            do sb = 1, ns
                do a = 1, ns
                    do k = 1, nx
                        coll((a - 1)*nx + k, (sb - 1)*nx + 1:sb*nx, l) = rows(k, :, a, sb, l)
                    end do
                end do
            end do
            call mono_coupling(geo, l, lo(:, :, l), up(:, :, l))
        end do
        rinv = 1/reshape(ratio, [nm])
        status = SURFACE_SINGULAR
        allocate (bases(2))
        call collision_modes(bases(1), st)
        if (st == SURFACE_OK .and. size(bases) > 1) then
            allocate (bases(2)%v(nm, nm), source=0.0_dp)
            do k = 1, nm
                bases(2)%v(k, k) = 1
            end do
            bases(2)%inverse = bases(2)%v
            call factorise(bases(2), st)
        end if
        if (st /= SURFACE_OK) return
        ! Double precision of the elimination costs a multiple, and most surfaces do not need it
        accurate = device%bits == 64
        if (device%bits /= 0) then
            call prepare_card(st)
            if (st /= GPU_OK) then
                status = card_status(st)
                return
            end if
        end if

        bv = reshape(b, [n])
        ! Radial drive (1 + xi^2) S/b, S = b_drift/q, in terms of the dk_mono
        ! drift: P_0 and P_2 components -2 drift0/(kappa q), -2 drift2/(kappa q).
        radial = -2/(kappa*q)*geo%p%drift0
        measure = 2/bv**3
        j0 = sum(1/bv**2)
        allocate (rhs(n, 0:lmax, nm))
        if (present(phi1) .and. (present(d_phi) .or. present(flow_local_phi))) &
            allocate (xg(n, 0:lmax, nm, ns, 3))
        drive = reshape([((sb, jf, jf=1, 3), sb=1, ns)], [2, 3*ns])
        drive = drive(:, pack([(c, c=1, 3*ns)], wanted(drive(2, :))))
        allocate (many(n, 0:lmax, nm, size(drive, 2)), source=0.0_dp)
        do c = 1, size(drive, 2)
            sb = drive(1, c); jf = drive(2, c)
            do k = 1, nx
                associate (m => (sb - 1)*nx + k, row => ratio(k, sb)/(vt(sb)*d3(k)))
                    if (jf < 3) then
                        many(:, 0, m, c) = row*tz(sb)*merge(d4(k), d6(k), jf == 1)*radial
                        many(:, 2, m, c) = row*tz(sb)*merge(d4(k), d6(k), jf == 1) &
                            *(-2/(kappa*q))*geo%p%drift2
                    else
                        many(:, 1, m, c) = row*vt(sb)*d3(k)*geo%p%drive_e
                    end if
                end associate
            end do
        end do
        if (present(combined)) then
            do c = 1, size(drive, 2)
                many(:, :, :, c) = combined(drive(2, c), drive(1, c))*many(:, :, :, c)
                if (c > 1) many(:, :, :, 1) = many(:, :, :, 1) + many(:, :, :, c)
            end do
            call solve_all(many(:, :, :, :1), found, st)
            if (st /= SURFACE_OK) return
            do a = 1, ns
                response(:, a) = moments(found(:, :, :, 1), a)
            end do
            drive = drive(:, :0)
        else
            call solve_all(many, found, st)
        end if
        if (st /= SURFACE_OK) return
        do c = 1, size(drive, 2)
            sb = drive(1, c); jf = drive(2, c)
            do a = 1, ns
                d(a, sb, :, jf) = moments(found(:, :, :, c), a)
                if (present(flow_local)) flow_local(:, a, sb, jf) = local_flow(found(:, :, :, c), a)
            end do
            if (present(solution)) solution(:, :, :, sb, jf) = found(:, :, :, c)
            if (allocated(xg)) xg(:, :, :, sb, jf) = found(:, :, :, c)
        end do
        if (present(d_drate)) then
            do c = 1, size(drive, 2)
                if (full) then
                    call full_electric_action(found(:, :, :, c), rhs)
                    many(:, :, :, c) = -rhs
                else
                    do k = 1, nm
                        many(:, :, k, c) = -electric_unit(k)*matmul(geo%exb, found(:, :, k, c))
                    end do
                end if
            end do
            call solve_all(many, found, st)
            if (st /= SURFACE_OK) return
            do c = 1, size(drive, 2)
                do a = 1, ns
                    d_drate(a, drive(1, c), :, drive(2, c)) = moments(found(:, :, :, c), a)
                end do
            end do
        end if
        if (present(weights)) then
            deallocate (many)
            allocate (many(n, 0:lmax, nm, size(weights, 3)))
            do jf = 1, size(weights, 3)
                call functional(weights(:, :, jf), many(:, :, :, jf))
            end do
            call solve_all(many, found, st, adjoint_mean)
            if (st /= SURFACE_OK) return
            adjoint = found
        end if
        deallocate (many)
        if (allocated(found)) deallocate (found)
        if (present(prescribed)) then
            ! Field-particle rows of the full operator, in the row scaling of
            ! coll (the test-particle rows set it for every model).
            call ntv_collision_rows(species, lnlambda, grid, COLLOP_FULL, n_leg, full_rows, &
                full_ratio, unused_d3, unused_d4, unused_d6, unused_vt, unused_tz, st, &
                field=field_rows, condense_isotropic=condense)
            if (st /= NTV_OK) then
                status = SURFACE_SINGULAR
                return
            end if
            if (maxval(abs(full_ratio - ratio)) > 1e-12_dp*maxval(abs(ratio))) then
                status = SURFACE_BAD_INPUT
                return
            end if
            rhs = 0
            do a = 1, ns
                do sb = 1, ns
                    if (sb == a) cycle
                    do l = merge(1, 0, condense), lmax
                        do k = 1, nx
                            rhs(:, l, (a - 1)*nx + k) = rhs(:, l, (a - 1)*nx + k) &
                                + ratio(k, a)*matmul(prescribed(:, l, :, sb), &
                                field_rows(k, :, a, sb, l))
                        end do
                    end do
                end do
            end do
            call solve_one(rhs, x, st)
            if (st /= SURFACE_OK) return
            if (present(d_prescribed)) then
                do a = 1, ns
                    d_prescribed(:, a) = moments(x, a)
                end do
            end if
        end if
        if (present(phi1) .and. (present(d_phi) .or. present(flow_local_phi))) then
            call mono_surface_operators(b, nper, q, i_over_g, d_par, b_par, b_drift, st, d_perp)
            if (st /= MONO_OK) then
                status = SURFACE_BAD_INPUT
                return
            end if
            dphi = matmul(d_perp, reshape(phi1, [n]))
            ! b.grad Phi_1 = kappa b (d_theta + q d_zeta) Phi_1.
            epar = kappa*bv*matmul(d_par, reshape(phi1, [n]))
            call parallel_field_operators(st)
            if (st /= SURFACE_OK) then
                status = st
                return
            end if
            do sb = 1, ns
                eps = reshape(phi1, [n])/tz(sb)
                do jf = 1, 3
                    if (.not. wanted(jf)) cycle
                    call parallel_field_action(xg(:, :, :, sb, jf), rhs)
                    rhs = -rhs
                    do k = 1, nx
                        associate (m => (sb - 1)*nx + k, row => ratio(k, sb)/(vt(sb)*d3(k)), &
                                w => merge(-d4(k), d4(k) - d6(k), jf == 1))
                            if (jf < 3) then
                                rhs(:, 0, m) = rhs(:, 0, m) + row*merge(d4(k), d6(k), jf == 1) &
                                    /grid%x(k + 1)**2*dphi/q + row*tz(sb)*w*radial*eps
                                rhs(:, 2, m) = rhs(:, 2, m) + row*tz(sb)*w &
                                    *(-2/(kappa*q))*geo%p%drift2*eps
                            else
                                rhs(:, 1, m) = rhs(:, 1, m) - row*vt(sb)*d3(k)*geo%p%drive_e*eps
                            end if
                        end associate
                    end do
                    call solve_one(rhs, x, st)
                    if (st /= SURFACE_OK) return
                    do a = 1, ns
                        if (present(d_phi)) d_phi(a, sb, :, jf) = moments(x, a)
                        if (present(flow_local_phi)) flow_local_phi(:, a, sb, jf) = &
                            local_flow(x, a)
                    end do
                end do
            end do
        end if
        status = SURFACE_OK
    contains
        !> Pitch and speed matrices of the parallel electric acceleration:
        !> pitch_a(l + 1, j + 1) = int xi P_l P_j, pitch_b(l + 1, j + 1) =
        !> int (1 - xi^2) P_l' P_j,
        !> d2(i, j) = int x^2 exp(-x^2) phi_i' phi_j, m1(i, j) = int x exp(-x^2)
        !> phi_i phi_j on the speed grid with the x = 0 node.
        subroutine parallel_field_operators(status)
            integer, intent(out) :: status
            real(dp), allocatable :: xi(:), wt(:), p(:, :), dp_dxi(:, :)
            integer :: count, l
            status = SURFACE_BAD_INPUT
            count = n_leg + 1
            allocate (xi(count), wt(count), p(count, 0:lmax), dp_dxi(count, 0:lmax), &
                d2(grid%n, grid%n), m1(grid%n, grid%n), unused(grid%n, grid%n), &
                unused_v(grid%n))
            call gauss_legendre(count, xi, wt)
            do l = 0, lmax
                p(:, l) = legendre_p(l, 0, xi)
                dp_dxi(:, l) = legendre_p_derivative(l, 0, xi)
            end do
            pitch_a = matmul(transpose(p), spread(wt*xi, 2, lmax + 1)*p)
            pitch_b = matmul(transpose(dp_dxi), spread(wt*(1 - xi**2), 2, lmax + 1)*p)
            call collop_moments(grid, 2, 2, unused, unused_v, d2)
            call collop_moments(grid, 1, 1, m1, unused_v)
            if (.not. all(ieee_is_finite(epar))) return
            status = SURFACE_OK
        end subroutine parallel_field_operators

        !> Rows of (c) on h: the weak residual (v_t/2) E [d2 x pitch_a + m1 x
        !> pitch_b] h, E = b.grad Phi_1/tz, mapped to the solver rows like the
        !> full electric action; v_t and the surface measure cancel.
        subroutine parallel_field_action(h, action)
            real(dp), intent(in) :: h(:, 0:, :)
            real(dp), intent(out) :: action(:, 0:, :)
            real(dp), allocatable :: samples(:, :, :), weak(:, :, :)
            integer :: a, k, l, j, m
            allocate (samples(n, 0:lmax, grid%n), weak(n, 0:lmax, grid%n))
            do a = 1, ns
                samples(:, :, 1) = 0
                samples(:, :, 2:) = h(:, :, (a - 1)*nx + 1:a*nx)
                weak = 0
                do l = 0, lmax
                    do j = max(0, l - 1), min(lmax, l + 1)
                        weak(:, l, :) = weak(:, l, :) &
                            + pitch_a(l + 1, j + 1)*matmul(samples(:, j, :), transpose(d2)) &
                            + pitch_b(l + 1, j + 1)*matmul(samples(:, j, :), transpose(m1))
                    end do
                end do
                ! The x = 0 test function joins node 2 for l = 0 (density).
                weak(:, 0, 2) = weak(:, 0, 2) + weak(:, 0, 1)
                do k = 1, nx
                    m = (a - 1)*nx + k
                    do l = 0, lmax
                        action(:, l, m) = epar/(2*tz(a))*weak(:, l, k + 1)*ratio(k, a) &
                            *(2*l + 1)/(2*d3(k))
                    end do
                end do
            end do
        end subroutine parallel_field_action

        !> U(i) with <b U> = moments(h, a)(3).
        function local_flow(h, species_index) result(value)
            real(dp), intent(in) :: h(:, 0:, :)
            integer, intent(in) :: species_index
            real(dp) :: value(n)
            integer :: k, m
            value = 0
            do k = 1, nx
                m = (species_index - 1)*nx + k
                value = value + d3(k)*h(:, 1, m)
            end do
            value = vt(species_index)/sqrt(pi)*2/3.0_dp*value
        end function local_flow

        function moments(h, species_index) result(value)
            real(dp), intent(in) :: h(:, 0:, :)
            integer, intent(in) :: species_index
            real(dp) :: value(3)
            integer :: k, m
            value = 0
            do k = 1, nx
                m = (species_index - 1)*nx + k
                value(1) = value(1) + d4(k)*flux(h(:, :, m))
                value(2) = value(2) + d6(k)*flux(h(:, :, m))
                value(3) = value(3) + d3(k)*sum(measure*bv**2*2/3.0_dp*h(:, 1, m))
            end do
            value(1:2) = tz(species_index)/(sqrt(pi)*2*j0)*value(1:2)
            value(3) = vt(species_index)/(sqrt(pi)*2*j0)*value(3)
        end function moments

        !> sum measure S (8/3 h_0 + 4/15 h_2), S = b_drift/q = -3 b drift0/(2 kappa q).
        real(dp) function flux(h)
            real(dp), intent(in) :: h(:, 0:)
            flux = sum(measure*(-1.5_dp*bv*geo%p%drift0/(kappa*q)) &
                *(8/3.0_dp*h(:, 0) + 4/15.0_dp*h(:, 2)))
        end function flux

        !> row . h = sum_(j, a) weight(j, a) moment_j(h, a)
        subroutine functional(weight, row)
            real(dp), intent(in) :: weight(:, :)
            real(dp), intent(out) :: row(:, 0:, :)
            integer :: a, k, m
            row = 0
            do a = 1, ns
                do k = 1, nx
                    m = (a - 1)*nx + k
                    row(:, 0, m) = tz(a)/(sqrt(pi)*2*j0)*(d4(k)*weight(1, a) + d6(k)*weight(2, a)) &
                        *measure*(-1.5_dp*bv*geo%p%drift0/(kappa*q))
                    row(:, 2, m) = 4/15.0_dp*row(:, 0, m)
                    row(:, 0, m) = 8/3.0_dp*row(:, 0, m)
                    row(:, 1, m) = vt(a)/(sqrt(pi)*2*j0)*d3(k)*weight(3, a)*measure*bv**2*2/3.0_dp
                end do
            end do
        end subroutine functional

        !> Eigenmodes of R^-1 C_4 with their factorisations.
        subroutine collision_modes(basis, status)
            type(transport_basis_t), intent(inout) :: basis
            integer, intent(out) :: status
            real(dp), allocatable :: w(:, :), wr(:), wi(:), work(:), vl(:, :)
            integer, allocatable :: piv(:)
            integer :: m, info
            status = SURFACE_SINGULAR
            allocate (w(nm, nm), wr(nm), wi(nm), work(8*nm), vl(1, 1), piv(nm), &
                basis%v(nm, nm))
            allocate (basis%inverse(nm, nm), source=0.0_dp)
            ! Eigenvectors of degree 4: fewest FGMRES iterations among degrees 1
            ! to 9 on the DIII-D helical core (2402 for degree 1, 857 for 4).
            do m = 1, nm
                w(m, :) = rinv(m)*coll(m, :, min(4, lmax))
            end do
            call dgeev('N', 'V', nm, w, nm, wr, wi, vl, 1, basis%v, nm, work, size(work), info)
            if (info /= 0) return
            ! A complex pair enters V as its real and imaginary parts, a real
            ! basis in which the mode block is 2 x 2 and its diagonal the real part.
            w = basis%v
            do m = 1, nm
                basis%inverse(m, m) = 1
            end do
            call dgesv(nm, nm, w, nm, piv, basis%inverse, nm, info)
            if (info /= 0) return
            call factorise(basis, status)
        end subroutine collision_modes

        !> One dk_mono factorisation per column of V with the diagonals of V^-1 R^-1 C_l V
        !> and of the electric drift.
        subroutine factorise(basis, status)
            type(transport_basis_t), intent(inout) :: basis
            integer, intent(out) :: status
            real(dp) :: w(nm, nm)
            integer :: m, a, k, first, last, mode_status(nm)
            allocate (basis%rate(0:lmax, nm))
            do l = 0, lmax
                do m = 1, nm
                    w(m, :) = rinv(m)*coll(m, :, l)
                end do
                w = matmul(basis%inverse, matmul(w, basis%v))
                do m = 1, nm
                    basis%rate(l, m) = -w(m, m)
                end do
            end do
            if (full .and. rate /= 0) then
                w = 0
                do a = 1, ns
                    first = (a-1)*nx+1
                    last = a*nx
                    do k = 1, nx
                        w(first+k-1, first:last) = rate*full_exb%mass(k+1, 2:)/(vt(a)*d3(k))
                    end do
                end do
                w = matmul(basis%inverse, matmul(w, basis%v))
            else
                w = matmul(basis%inverse, spread(rinv*electric_rows, 2, nm)*basis%v)
            end if
            basis%electric = [(w(m, m), m=1, nm)]
            status = SURFACE_OK
            if (device%bits /= 0) return
            allocate (basis%factor(nm))
            !$omp parallel do schedule(dynamic, 1) default(shared) private(m)
            do m = 1, nm
                basis%factor(m) = geo
                if (full .and. rate /= 0) basis%factor(m)%exb = full_exb%d_perp
                basis%factor(m)%omega_e = basis%electric(m)
                call mono_factor_rates(basis%factor(m), basis%rate(:, m), mode_status(m))
            end do
            !$omp end parallel do
            status = merge(SURFACE_OK, SURFACE_SINGULAR, all(mode_status == MONO_OK))
        end subroutine factorise

        subroutine prepare_card(stat)
            integer, intent(out) :: stat
            integer :: k, most
            most = merge(1, count(wanted)*ns, present(combined))
            if (present(weights)) most = max(most, size(weights, 3))
            do
                call surface_gpu_init(card, geo, coll, reshape(ratio, [nm]), electric_rows, size(bases), &
                    device, accurate, most, stat)
                do k = 1, size(bases)
                    if (stat == GPU_OK) call surface_gpu_factor(card, k, bases(k)%v, bases(k)%inverse, &
                        bases(k)%rate, bases(k)%electric, stat)
                end do
                if (stat /= GPU_SINGULAR .or. accurate) exit
                accurate = .true.
            end do
        end subroutine prepare_card

        integer function card_status(stat)
            integer, intent(in) :: stat
            select case (stat)
            case (GPU_OK); card_status = SURFACE_OK
            case (GPU_SINGULAR); card_status = SURFACE_SINGULAR
            case (GPU_STALLED); card_status = SURFACE_NO_CONVERGENCE
            case default; card_status = SURFACE_NO_GPU
            end select
        end function card_status

        !> Solutions of many right-hand sides, on the CPU one after the other. A failure sets
        !> the status of the surface.
        subroutine solve_all(rhs, x, stat, mean)
            real(dp), intent(in) :: rhs(:, 0:, :, :)
            real(dp), allocatable, intent(inout) :: x(:, :, :, :)
            integer, intent(out) :: stat
            real(dp), intent(out), optional :: mean(:, :)
            real(dp), allocatable :: one(:, :, :), last(:, :), residual(:)
            integer, allocatable :: count_(:)
            integer :: j
            if (allocated(x)) deallocate (x)
            allocate (x(n, 0:lmax, nm, size(rhs, 4)))
            stat = SURFACE_OK
            if (size(rhs, 4) == 0) return
            if (device%bits /= 0) then
                allocate (last(nm, size(rhs, 4)), residual(size(rhs, 4)), count_(size(rhs, 4)))
                do
                    call surface_gpu_solve(card, present(mean), rhs, x, last, tolerance, &
                        merge(max_iterations, restart_max/2, accurate), count_, residual, stat)
                    if (stat /= GPU_STALLED .or. accurate) exit
                    iterations = iterations + sum(count_)
                    accurate = .true.
                    count_ = 0
                    call prepare_card(stat)
                    if (stat /= GPU_OK) exit
                end do
                iterations = iterations + sum(count_)
                stat = card_status(stat)
                if (present(mean)) mean = last
            else
                do j = 1, size(rhs, 4)
                    if (present(mean)) then
                        call solve(rhs(:, :, :, j), one, its, stat, mean(:, j))
                    else
                        call solve(rhs(:, :, :, j), one, its, stat)
                    end if
                    iterations = iterations + its
                    if (stat /= SURFACE_OK) exit
                    x(:, :, :, j) = one
                end do
            end if
            if (stat /= SURFACE_OK) status = stat
        end subroutine solve_all

        subroutine solve_one(rhs, x, stat)
            real(dp), intent(in) :: rhs(:, 0:, :)
            real(dp), allocatable, intent(inout) :: x(:, :, :)
            integer, intent(out) :: stat
            real(dp), allocatable :: all_x(:, :, :, :)
            call solve_all(reshape(rhs, [n, lmax + 1, nm, 1]), all_x, stat)
            x = reshape(all_x, [n, lmax + 1, nm])
        end subroutine solve_one

        !> FGMRES on the bordered operator: unknowns h(n, 0:lmax, nm) and the
        !> density sources mu(nm). With mean the transposed system, whose last unknowns it returns.
        subroutine solve(rhs, x, its, status, mean)
            real(dp), intent(in) :: rhs(:, 0:, :)
            real(dp), allocatable, intent(out) :: x(:, :, :)
            integer, intent(out) :: its, status
            real(dp), intent(out), optional :: mean(:)
            real(dp), allocatable :: bvec(:), u(:)
            type(transport_operator_t) :: apply
            type(transport_preconditioner_t) :: precondition
            real(dp) :: scale, residual
            integer :: ntot, info, cycle_length, cycle_its
            ntot = n*(lmax + 1)*nm + nm
            allocate (bvec(ntot), u(ntot))
            bvec = 0
            bvec(1:ntot - nm) = reshape(rhs, [ntot - nm])
            scale = norm2(bvec)
            its = 0
            allocate (x(n, 0:lmax, nm))
            x = 0
            if (present(mean)) mean = 0
            status = SURFACE_OK
            if (scale == 0) return
            bvec = bvec/scale
            u = 0
            apply%t = transport_data(); apply%t%transposed = present(mean)
            precondition%t = apply%t
            cycle_length = restart
            do
                call real_fgmres(apply, precondition, bvec, u, tolerance, &
                    max_iterations - its, min(cycle_length, max_iterations - its), info, &
                    cycle_its, residual)
                its = its + cycle_its
                if (info /= KRYLOV_STAGNATION .or. cycle_length >= restart_max .or. &
                    its >= max_iterations) exit
                cycle_length = 2*cycle_length
            end do
            status = SURFACE_NO_CONVERGENCE
            if (info /= KRYLOV_OK) return
            x = scale*reshape(u(1:ntot - nm), [n, lmax + 1, nm])
            if (present(mean)) mean = scale*u(ntot - nm + 1:)
            status = SURFACE_OK
        end subroutine solve


        !> Map the electric weak form to the transport solver's scaled rows.
        subroutine full_electric_action(h, action)
            real(dp), intent(in) :: h(:, 0:, :)
            real(dp), intent(out) :: action(:, 0:, :)
            call transport_full_electric(transport_data(), h, action)
        end subroutine full_electric_action

        !> The host data that the transport operator reads, by pointer.
        function transport_data() result(t)
            type(transport_data_t) :: t
            t%n = n; t%lmax = lmax; t%nm = nm; t%ns = ns; t%nx = nx
            t%full = full; t%rate = rate
            t%geo => geo; t%full_exb => full_exb
            if (allocated(bases)) t%bases => bases
            if (allocated(lo)) t%lo => lo
            if (allocated(up)) t%up => up
            if (allocated(coll)) t%coll => coll
            if (allocated(electric_rows)) t%electric_rows => electric_rows
            if (allocated(rinv)) t%rinv => rinv
            if (allocated(ratio)) t%ratio => ratio
            if (allocated(vt)) t%vt => vt
            if (allocated(d3)) t%d3 => d3
        end function transport_data
    end subroutine surface_transport

    subroutine transport_apply(self, input, output)
        class(transport_operator_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        real(dp), allocatable :: h(:, :, :), y(:, :, :), full_electric_rows(:, :, :)
        integer :: l, m, nh, n, lmax, nm
        if (self%t%transposed) then
            call transport_apply_transposed(self%t, input, output)
            return
        end if
        associate (t => self%t)
            n = t%n; lmax = t%lmax; nm = t%nm
            nh = n*(lmax + 1)*nm
            h = reshape(input(1:nh), [n, lmax + 1, nm])
            allocate (y(n, 0:lmax, nm))
            !$omp parallel do schedule(static) default(shared) private(l, m)
            do l = 0, lmax
                block
                    real(dp) :: electric(n, nm)
                    y(:, l, :) = 0
                    if (l > 0) call dgemm('N', 'N', n, nm, n, 1.0_dp, t%lo(:, :, l), n, &
                        h(:, l, :), n, 1.0_dp, y(:, l, :), n)
                    if (l < lmax) call dgemm('N', 'N', n, nm, n, 1.0_dp, t%up(:, :, l), n, &
                        h(:, l + 2, :), n, 1.0_dp, y(:, l, :), n)
                    do m = 1, nm
                        y(:, l, m) = ratio_flat(t, m)*y(:, l, m)
                    end do
                    if (allocated(t%geo%exb) .and. .not. t%full) then
                        call dgemm('N', 'N', n, nm, n, 1.0_dp, t%geo%exb, n, &
                                   h(:, l + 1, :), n, 0.0_dp, electric, n)
                        do m = 1, nm
                            y(:, l, m) = y(:, l, m) + t%electric_rows(m)*electric(:, m)
                        end do
                    end if
                    call dgemm('N', 'T', n, nm, nm, -1.0_dp, h(:, l + 1, :), n, &
                        t%coll(:, :, l), nm, 1.0_dp, y(:, l, :), n)
                end block
            end do
            !$omp end parallel do
            if (t%full .and. t%rate /= 0) then
                allocate (full_electric_rows(n, 0:lmax, nm))
                call transport_full_electric(t, h, full_electric_rows)
                y = y + t%rate*full_electric_rows
            end if
            do m = 1, nm
                y(:, 0, m) = y(:, 0, m) + input(nh + m)
                output(nh + m) = sum(t%geo%p%weight*h(:, 1, m))
            end do
            output(1:nh) = reshape(y, [nh])
        end associate
    end subroutine transport_apply

    subroutine transport_apply_transposed(t, input, output)
        type(transport_data_t), intent(in) :: t
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        real(dp), allocatable :: h(:, :, :), scaled(:, :, :), y(:, :, :)
        integer :: l, m, nh, n, lmax, nm
        n = t%n; lmax = t%lmax; nm = t%nm
        nh = n*(lmax + 1)*nm
        allocate (h(n, 0:lmax, nm), scaled(n, 0:lmax, nm), y(n, 0:lmax, nm))
        h = reshape(input(1:nh), [n, lmax + 1, nm])
        do m = 1, nm
            scaled(:, :, m) = ratio_flat(t, m)*h(:, :, m)
        end do
        !$omp parallel do schedule(static) default(shared) private(l, m)
        do l = 0, lmax
            block
                real(dp) :: electric(n, nm)
                y(:, l, :) = 0
                if (l < lmax) call dgemm('T', 'N', n, nm, n, 1.0_dp, t%lo(:, :, l + 1), n, &
                    scaled(:, l + 1, :), n, 1.0_dp, y(:, l, :), n)
                if (l > 0) call dgemm('T', 'N', n, nm, n, 1.0_dp, t%up(:, :, l - 1), n, &
                    scaled(:, l - 1, :), n, 1.0_dp, y(:, l, :), n)
                if (allocated(t%geo%exb)) then
                    call dgemm('T', 'N', n, nm, n, 1.0_dp, t%geo%exb, n, h(:, l, :), n, &
                        0.0_dp, electric, n)
                    do m = 1, nm
                        y(:, l, m) = y(:, l, m) + t%electric_rows(m)*electric(:, m)
                    end do
                end if
                call dgemm('N', 'N', n, nm, nm, -1.0_dp, h(:, l, :), n, t%coll(:, :, l), nm, &
                    1.0_dp, y(:, l, :), n)
            end block
        end do
        !$omp end parallel do
        do m = 1, nm
            y(:, 0, m) = y(:, 0, m) + input(nh + m)*t%geo%p%weight
            output(nh + m) = sum(h(:, 0, m))
        end do
        output(1:nh) = reshape(y, [nh])
    end subroutine transport_apply_transposed

    pure real(dp) function ratio_flat(t, m)
        type(transport_data_t), intent(in) :: t
        integer, intent(in) :: m
        ratio_flat = 1/t%rinv(m)
    end function ratio_flat

    !> Map the electric weak form to the transport solver's scaled rows.
    !! Its basis fixes the coefficient at x=0 to zero.
    subroutine transport_full_electric(t, h, action)
        type(transport_data_t), intent(in) :: t
        real(dp), intent(in) :: h(:, 0:, :)
        real(dp), intent(out) :: action(:, 0:, :)
        real(dp), allocatable :: samples(:, :, :), weak(:, :, :)
        integer :: a, k, l, m, n, lmax, nx
        n = t%n; lmax = t%lmax; nx = t%nx
        allocate (samples(n, 0:lmax, nx+1), weak(n, 0:lmax, nx+1))
        samples(:, :, 1) = 0
        do a = 1, t%ns
            samples(:, :, 2:) = h(:, :, (a-1)*nx+1:a*nx)
            call full_exb_action(t%full_exb, samples, weak)
            ! The x = 0 test function joins node 2 for l = 0, so that the
            ! kept test functions sum to one and the density is conserved.
            weak(:, 0, 2) = weak(:, 0, 2) + weak(:, 0, 1)
            do k = 1, nx
                m = (a-1)*nx+k
                do l = 0, lmax
                    action(:, l, m) = weak(:, l, k+1)*t%ratio(k, a)*(2*l+1) &
                        /(2*t%full_exb%measure*t%vt(a)*t%d3(k))
                end do
            end do
        end do
    end subroutine transport_full_electric

    !> x = P^-1 input: every basis solves for the residual that those before it leave.
    subroutine transport_precondition(self, input, output)
        class(transport_preconditioner_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        type(transport_operator_t) :: operator
        real(dp), allocatable :: product(:), change(:)
        integer :: k, j, n
        n = size(self%t%bases)
        operator%t = self%t
        allocate (product(size(input)), change(size(input)))
        do j = 1, n
            ! The transposed sweep runs backwards
            k = merge(n + 1 - j, j, self%t%transposed)
            if (j == 1) then
                call basis_solve(self%t, self%t%bases(k), input, output)
                cycle
            end if
            call operator%apply(output, product)
            call basis_solve(self%t, self%t%bases(k), input - product, change)
            output = output + change
        end do
    end subroutine transport_precondition

    !> Modal coordinates V^-1 R^-1 for the rows and V^-1
    !> for the constraints, one bordered dk_mono solve per mode, back by V
    !> (h) and R V (mu).
    subroutine basis_solve(t, basis, input, output)
        type(transport_data_t), intent(in) :: t
        type(transport_basis_t), intent(in) :: basis
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        real(dp), allocatable :: r(:, :, :), z(:, :, :), c(:), cm(:), mu(:)
        integer :: l, m, nh, n, lmax, nm
        n = t%n; lmax = t%lmax; nm = t%nm
        nh = n*(lmax + 1)*nm
        r = reshape(input(1:nh), [n, lmax + 1, nm])
        allocate (z(n, lmax + 1, nm), mu(nm))
        c = input(nh + 1:nh + nm)
        if (t%transposed) then
            do l = 1, lmax + 1
                z(:, l, :) = matmul(r(:, l, :), basis%v)
            end do
            cm = matmul(c/t%rinv, basis%v)
        else
            do l = 1, lmax + 1
                do m = 1, nm
                    r(:, l, m) = t%rinv(m)*r(:, l, m)
                end do
                z(:, l, :) = matmul(r(:, l, :), transpose(basis%inverse))
            end do
            cm = matmul(basis%inverse, c)
        end if
        !$omp parallel do schedule(dynamic, 1) default(shared) private(m)
        do m = 1, nm
            block
                real(dp), allocatable :: xm(:, :, :)
                real(dp) :: mum(1)
                integer :: st
                if (t%transposed) then
                    call mono_solve_transpose(basis%factor(m), &
                        reshape(z(:, :, m), [n, lmax + 1, 1]), [cm(m)], xm, mum, st)
                else
                    call mono_solve(basis%factor(m), reshape(z(:, :, m), [n, lmax + 1, 1]), &
                        [cm(m)], xm, mum, st)
                end if
                z(:, :, m) = xm(:, :, 1)
                mu(m) = mum(1)
            end block
        end do
        !$omp end parallel do
        if (t%transposed) then
            do l = 1, lmax + 1
                r(:, l, :) = matmul(z(:, l, :), basis%inverse)*spread(t%rinv, 1, n)
            end do
            output(nh + 1:nh + nm) = matmul(mu, basis%inverse)
        else
            do l = 1, lmax + 1
                r(:, l, :) = matmul(z(:, l, :), transpose(basis%v))
            end do
            output(nh + 1:nh + nm) = matmul(basis%v, mu)/t%rinv
        end if
        output(1:nh) = reshape(r, [nh])
    end subroutine basis_solve
end module milca_dk_surface
