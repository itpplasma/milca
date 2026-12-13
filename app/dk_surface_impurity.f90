!> Neoclassical impurity fluxes on the surfaces of a Boozer `.bc` file, with
!! the input of dk_surface_profile (milca_dk_surface_device): species 1 is the
!! background ions, the others are impurities. Two models per surface:
!!   coupled     all species solved with the full linearised operator;
!!   prescribed  the background is the distorted Maxwellian of Homma et al.,
!!               Nucl. Fusion 56, 036009 (2016), Eqs. 16, 17 and 27: its
!!               Pfirsch-Schlueter flow and heat flux with <B u_par> =
!!               <B q_par> = 0 act on the impurities through the field-particle
!!               part of the operator, the impurities collide with the
!!               background as test particles (dk_surface_ps_point,
!!               surface_transport with prescribed).
!! Usage: dk_surface_impurity INPUT
!! Prints per surface: s, status, q, B0 [T], dpsi/ds [T m^2], <|grad s|> [1/m],
!! then per species: Z, <Gamma.grad s>/n [1/s] coupled and prescribed, and
!! <B u_par> [T m/s] coupled and prescribed; NaN where the coupled solve does
!! not converge. Two more columns split the prescribed <Gamma.grad s>/n of
!! the background into the part of its flow u_par (the shifted Maxwellian of
!! the same u_par) and the part of its heat flux q_par; they sum to the
!! prescribed value without the impurity's own gradients. The radial velocity of circular surfaces is
!! <Gamma.grad s>/(n <|grad s|>). Impurities of equal mass are charge states
!! of one element; a line 'element' with their mass [kg] follows, with
!! sum_a <Gamma_a.grad s>/sum_a n_a coupled and prescribed. Trace charge
!! states do not interact, so their fluxes add; densities n_a = f_a n from
!! a charge-state balance (milca_edge_charge_state) give the element flux.
program dk_surface_impurity
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use milca_boozer_file, only: boozer_file_t, boozer_surface_t, load_boozer_file, &
        boozer_surface, boozer_average, BOOZER_OK
    use milca_dk_surface_device, only: dk_surface_input_t, dk_surface_read_input, &
        dk_surface_geometry, DKS_OK
    use milca_dk_surface, only: surface_transport, surface_fluxes, surface_prescribed_fluxes, &
        SURFACE_OK
    use milca_dk_collop, only: collop_species_t, collop_grid_t, collop_make_grid, &
        collop_vth, collop_nuhat, COLLOP_OK, COLLOP_FULL, COLLOP_TEST_PARTICLE
    use milca_dk_mono_leaves, only: dk_surface_force_point, dk_surface_ps_point
    implicit none
    real(dp), parameter :: pi = 4*atan(1.0_dp), elementary = 1.602176634e-19_dp
    type(boozer_file_t) :: eq
    type(dk_surface_input_t) :: inp
    type(collop_grid_t) :: grid
    character(1024) :: path
    integer :: status, i

    if (command_argument_count() < 1) error stop 'usage: dk_surface_impurity INPUT'
    call get_command_argument(1, path)
    call dk_surface_read_input(trim(path), inp, status)
    if (status /= DKS_OK) error stop 'cannot read the input'
    if (size(inp%z) < 2) error stop 'needs a background species and an impurity'
    if (inp%collisions /= COLLOP_FULL) error stop 'needs collisions = 3 (full operator)'
    if (inp%n_zeta /= 1) error stop 'axisymmetric surfaces: n_zeta = 1'
    call load_boozer_file(trim(inp%eq_path), eq, status)
    if (status /= BOOZER_OK) error stop 'cannot read the Boozer file'
    call collop_make_grid(inp%x_max, inp%nelem, inp%order, grid, status)
    if (status /= COLLOP_OK) error stop 'speed grid'
    status = 0
    do i = 1, size(inp%s)
        call one_surface(i, status)
    end do
    if (status /= 0) then
        write (error_unit, '(a)') 'dk_surface_impurity: a surface failed'
        error stop 1
    end if

contains

    subroutine one_surface(i, failed)
        integer, intent(in) :: i
        integer, intent(inout) :: failed
        type(boozer_surface_t) :: surf
        type(collop_species_t), allocatable :: sp(:)
        real(dp), allocatable :: b(:, :), lnl(:, :), ln_n(:), ln_t(:), d(:, :, :, :), &
            dt(:, :, :, :), particle(:), energy(:), flow(:), particle_p(:), energy_p(:), &
            flow_p(:), particle_t(:), energy_t(:), flow_t(:), h(:, :, :, :), m(:, :), &
            particle_u(:), energy_u(:), flow_u(:)
        real(dp) :: b0, q, ig, kappa, grad_s, b2, mean_b2, g_cov, f1, f2, f3, u_par, q_par
        integer :: nsp, a, st, its, k, j, nx
        nsp = size(inp%z)
        nx = grid%n - 1
        call boozer_surface(eq, inp%s(i), surf, st)
        if (st /= BOOZER_OK) then
            print '(a,f12.8,a)', 'surface ', inp%s(i), ' outside'
            failed = 1
            return
        end if
        call dk_surface_geometry(surf, inp%n_theta, 1, b, b0, q, ig, kappa, st)
        if (st /= DKS_OK) then
            failed = 1
            return
        end if
        call boozer_average(surf, 4*inp%n_theta, 1, grad_s, b2)
        allocate (sp(nsp), lnl(nsp, nsp), ln_n(nsp), ln_t(nsp), d(nsp, nsp, 3, 3), &
            dt(nsp, nsp, 3, 3), particle(nsp), energy(nsp), flow(nsp), particle_p(nsp), &
            energy_p(nsp), flow_p(nsp), particle_t(nsp), energy_t(nsp), flow_t(nsp), &
            m(3, nsp))
        do a = 1, nsp
            sp(a) = collop_species_t(inp%mass(a), inp%z(a), inp%density(i, a), &
                inp%temperature(i, a))
        end do
        do a = 1, nsp
            lnl(a, :) = 3*sqrt(pi)/8*collop_vth(sp(a))*inp%kappa(i, a) &
                /collop_nuhat(sp(a), sp(a), 1.0_dp)
            ln_n(a) = inp%density_s(i, a)/(inp%density(i, a)*surf%psi_prime)
            ln_t(a) = inp%temperature_s(i, a)/(inp%temperature(i, a)*surf%psi_prime)
        end do
        ! coupled: every species solved, full operator
        ! no parallel electric field: the inductive drive is not needed
        call surface_transport(b, surf%nper, q, ig, kappa, sp, lnl, grid, COLLOP_FULL, &
            inp%n_leg, d, its, st, drives=[.true., .true., .false.])
        if (st == SURFACE_OK) call surface_fluxes(d, q, ig, sp, ln_n, ln_t, 0.0_dp, 0.0_dp, &
            particle, energy, flow, st)
        if (st /= SURFACE_OK) then
            particle = ieee_value(1.0_dp, ieee_quiet_nan)
            flow = particle
        end if
        ! prescribed: background h1 of Homma's distorted Maxwellian, test-particle rows
        mean_b2 = size(b)/sum(1/b**2)
        g_cov = 1/(q*kappa*(1 + ig/q))
        call dk_surface_force_point(ln_n(1), ln_t(1), 0.0_dp, 0.0_dp, sp(1)%z, elementary, &
            sp(1)%t, f1, f2, f3)
        allocate (h(size(b), 0:inp%n_leg - 1, nx, nsp), particle_u(nsp), energy_u(nsp), &
            flow_u(nsp))
        h = 0
        do k = 1, nx
            do j = 1, size(b)
                call dk_surface_ps_point(g_cov*b0, q, sp(1)%n, sp(1)%t, sp(1)%z, elementary, &
                    b0, b(j, 1), mean_b2, f1, f2, grid%x(k + 1), collop_vth(sp(1)), u_par, &
                    q_par, h(j, 1, k, 1))
            end do
        end do
        call surface_transport(b, surf%nper, q, ig, kappa, sp, lnl, grid, &
            COLLOP_TEST_PARTICLE, inp%n_leg, dt, its, st, prescribed=h, d_prescribed=m, &
            drives=[.true., .true., .false.])
        if (st == SURFACE_OK) call surface_prescribed_fluxes(m, q, ig, sp, particle_p, &
            energy_p, flow_p, st)
        ! the flow part: h of f1 + 5/2 f2 and no f2 carries u_par and no q_par
        if (st == SURFACE_OK) then
            do k = 1, nx
                do j = 1, size(b)
                    call dk_surface_ps_point(g_cov*b0, q, sp(1)%n, sp(1)%t, sp(1)%z, &
                        elementary, b0, b(j, 1), mean_b2, f1 + 2.5_dp*f2, 0.0_dp, &
                        grid%x(k + 1), collop_vth(sp(1)), u_par, q_par, h(j, 1, k, 1))
                end do
            end do
            call surface_transport(b, surf%nper, q, ig, kappa, sp, lnl, grid, &
                COLLOP_TEST_PARTICLE, inp%n_leg, dt, its, st, prescribed=h, d_prescribed=m, &
                drives=[.true., .true., .false.])
        end if
        if (st == SURFACE_OK) call surface_prescribed_fluxes(m, q, ig, sp, particle_u, &
            energy_u, flow_u, st)
        ! the impurities' own gradients with test-particle rows
        ln_n(1) = 0
        ln_t(1) = 0
        if (st == SURFACE_OK) call surface_fluxes(dt, q, ig, sp, ln_n, ln_t, 0.0_dp, 0.0_dp, &
            particle_t, energy_t, flow_t, st)
        if (st /= SURFACE_OK) then
            print '(a,f12.8,a)', 'surface ', inp%s(i), ' prescribed solve failed'
            failed = 1
            return
        end if
        particle_p = particle_p + particle_t
        flow_p = flow_p + flow_t
        print '(a,f12.8,i3,4es18.9)', 'surface ', inp%s(i), 0, q, b0, surf%psi_prime, grad_s
        do a = 1, nsp
            print '(f6.1,6es18.9)', sp(a)%z, particle(a)/(sp(a)%n*surf%psi_prime), &
                particle_p(a)/(sp(a)%n*surf%psi_prime), b0*flow(a), b0*flow_p(a), &
                particle_u(a)/(sp(a)%n*surf%psi_prime), &
                (particle_p(a) - particle_t(a) - particle_u(a))/(sp(a)%n*surf%psi_prime)
        end do
        do a = 2, nsp
            if (any(sp(2:a - 1)%m == sp(a)%m) .or. count(sp(2:)%m == sp(a)%m) < 2) cycle
            print '(a,3es18.9)', 'element', sp(a)%m, &
                sum(particle(2:), mask=sp(2:)%m == sp(a)%m) &
                /(sum(sp(2:)%n, mask=sp(2:)%m == sp(a)%m)*surf%psi_prime), &
                sum(particle_p(2:), mask=sp(2:)%m == sp(a)%m) &
                /(sum(sp(2:)%n, mask=sp(2:)%m == sp(a)%m)*surf%psi_prime)
        end do
    end subroutine one_surface
end program dk_surface_impurity
