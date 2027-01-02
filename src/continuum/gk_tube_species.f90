!> Several kinetic species in one nonlinear flux tube with fluctuations of phi and of the parallel
!! vector potential A (docs/gyrokinetics.md, "Kinetic electrons"). Every species is a gk_nl_t with its
!! own thermal units, the potential in its moving frame is phi - v_par A, and h = G + (Z/T) J0 (phi - v_par A) F_M.
!! With n, T, m, Z over the reference values, v_par over (T_ref/m_ref)^(1/2) and beta = 2 mu_0 n_ref T_ref/B_ref^2
!!   sum_s n Z^2/T (1 - int J0^2 F_M) phi = sum_s n Z int J0 G F_M,                                 (1)
!!   ((2/beta) k_perp^2 + sum_s n Z^2/T int v_par^2 J0^2 F_M) A = sum_s n Z int v_par J0 G F_M.     (2)
!! beta = 0: A = 0. The change of |B| is left out.
!! Free energy: W = sum_s n T (G, h)/2 in the product of milca_gk_tube_gradient. Its adjoint holds here as
!! well, since (1) and (2) are symmetric in sum_s n T (,). Arrays of a state: type(gk_state_t) x(species).
module milca_gk_tube_species
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gk_tube_nonlinear, only: gk_nl_t, gk_nl_geometry_t, gk_nl_init, gk_nl_rhs, gk_nl_dt, gk_nl_moments, gk_nl_heat_flux, &
        gk_nl_add_bracket, gk_nl_combine, gk_nl_noise, GK_POWERS
    use milca_gk_tube_gradient, only: gk_nl_product, gk_nl_parameter_terms, gk_nl_adjoint_terms, &
        gk_nl_adjoint_total, gk_nl_real_lines, gk_nl_differentiable, GK_PARAMETERS
    use milca_gk_tube_leaves, only: gk_tube_potential, gk_tube_induction
    implicit none
    private
    public :: gk_plasma_t, gk_state_t, gk_plasma_init, gk_plasma_fields, gk_plasma_rhs, gk_plasma_step, gk_plasma_dt, &
        gk_plasma_measure_rate, gk_plasma_product, gk_plasma_energy, gk_plasma_jvp, gk_plasma_vjp

    type :: gk_state_t
        complex(dp), allocatable :: q(:, :, :, :, :)
    end type

    type :: gk_plasma_t
        real(dp) :: beta = 0
        type(gk_nl_t), allocatable :: s(:)
        real(dp), allocatable :: den(:, :, :), skin(:, :, :)
    end type
contains
    !> p%s with grids, gradients, charges and options set for every species; the grids in x, y and z are common.
    !! Status 2: the end damping is too strong for the box. It acts on h, whose share in phi is 1 + sum Z^2 n/T int J0^2 F
    !! over the left side of (1), and the step of its own rate damp_ends/dt has to keep that within the bound 2.78 of RK4.
    subroutine gk_plasma_init(p, g, status)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_nl_geometry_t), intent(in) :: g
        integer, intent(out) :: status
        real(dp) :: share
        integer :: e, i, j, k
        status = 1
        do e = 1, size(p%s)
            p%s(e)%coupled = .true.
            call gk_nl_init(p%s(e), g, status)
            if (status /= 0) return
        end do
        status = 1
        if (any(p%s%nx /= p%s(1)%nx .or. p%s%ny /= p%s(1)%ny .or. p%s%jtwist /= p%s(1)%jtwist)) return
        allocate (p%den(p%s(1)%nz, p%s(1)%nkx, p%s(1)%nky), p%skin(p%s(1)%nz, p%s(1)%nkx, p%s(1)%nky))
        p%den = 0; p%skin = 0
        do e = 1, size(p%s)
            associate (s => p%s(e))
                share = s%density*s%charge**2/s%temperature
                do j = 1, s%nky
                    do i = 1, s%nkx
                        do k = 1, s%nz
                            p%den(k, i, j) = p%den(k, i, j) + share*(1 - sum(s%w(:, :, k)*s%sf(:, :, k) &
                                *spread(s%j0(:, k, i, j), 1, s%nv)**2))
                            p%skin(k, i, j) = p%skin(k, i, j) + share*s%vt**2*sum(s%w(:, :, k)*s%sf(:, :, k) &
                                *spread(s%j0(:, k, i, j), 1, s%nv)**2*spread(s%v, 2, s%nmu)**2)
                            ! the wave number of the species back in units of the reference
                            if (e == 1 .and. p%beta > 0) p%skin(k, i, j) = p%skin(k, i, j) &
                                + 2/p%beta*s%kperp2(k, i, j)*s%charge**2/(s%mass*s%temperature)*s%bmag(k)**2
                        end do
                    end do
                end do
            end associate
        end do
        status = 2
        share = sum(p%s%density*p%s%charge**2/p%s%temperature)
        p%den(:, 1, 1) = 1; p%skin(:, 1, 1) = 1
        if (any(p%s(1)%damp_ends*p%s(1)%endw*share > 2.5_dp*p%den)) return
        status = 0
    end subroutine gk_plasma_init

    !> phi and A of the state x by (1) and (2), into every species.
    subroutine gk_plasma_fields(p, x)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_state_t), intent(in) :: x(:)
        complex(dp), dimension(size(p%den, 1), size(p%den, 2), size(p%den, 3)) :: n, c, density, current, phi, apar
        integer :: e, i, j
        n = 0; c = 0
        do e = 1, size(p%s)
            call gk_nl_moments(p%s(e), x(e)%q, density, current)
            n = n + p%s(e)%density*p%s(e)%charge*density
            c = c + p%s(e)%density*p%s(e)%charge*current
        end do
        apar = 0
        do j = 1, size(phi, 3)
            do i = 1, size(phi, 2)
                call gk_tube_potential(n(:, i, j)%re, n(:, i, j)%im, 0.0_dp, 0.0_dp, 0.0_dp, p%den(:, i, j), &
                    phi(:, i, j)%re, phi(:, i, j)%im)
                if (p%beta > 0) call gk_tube_induction(c(:, i, j)%re, c(:, i, j)%im, p%skin(:, i, j), apar(:, i, j)%re, &
                    apar(:, i, j)%im)
            end do
        end do
        phi(:, 1, 1) = 0; apar(:, 1, 1) = 0
        do e = 1, size(p%s)
            p%s(e)%phi = phi; p%s(e)%apar = apar
        end do
    end subroutine gk_plasma_fields

    subroutine gk_plasma_rhs(p, x, dx)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_state_t), intent(in) :: x(:)
        type(gk_state_t), intent(inout) :: dx(:)
        integer :: e
        call gk_plasma_fields(p, x)
        do e = 1, size(p%s)
            if (.not. allocated(dx(e)%q)) allocate (dx(e)%q, mold=x(e)%q)
            call gk_nl_rhs(p%s(e), x(e)%q, dx(e)%q)
        end do
    end subroutine gk_plasma_rhs

    !> One RK4 step of x. full: step of the end damping (gk_nl_step).
    subroutine gk_plasma_step(p, x, dt, full)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_state_t), intent(inout) :: x(:)
        real(dp), intent(in) :: dt
        real(dp), intent(in), optional :: full
        real(dp), parameter :: a(3) = [0.5_dp, 0.5_dp, 1.0_dp], b(4) = [1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp]/6
        type(gk_state_t) :: u(size(x)), k(size(x)), total(size(x))
        integer :: n, e
        p%s%dt_step = dt
        if (present(full)) p%s%dt_step = full
        where (p%s%ends_step > 0) p%s%dt_step = p%s%ends_step
        u = x; total = x
        do n = 1, 4
            call gk_plasma_rhs(p, u, k)
            do e = 1, size(x)
                call gk_nl_combine(total(e)%q, b(n)*dt, k(e)%q)
                if (n < 4) call gk_nl_combine(u(e)%q, a(n)*dt, k(e)%q, x(e)%q)
            end do
        end do
        do e = 1, size(x)
            call gk_nl_real_lines(p%s(e), total(e)%q)
            call move_alloc(total(e)%q, x(e)%q)
        end do
        p%s%t = p%s%t + dt
    end subroutine gk_plasma_step

    !> Spectral radius of the linear terms of all species with their common fields, for every rate_lin (gk_nl_measure_rate).
    subroutine gk_plasma_measure_rate(p, status)
        type(gk_plasma_t), intent(inout) :: p
        integer, intent(out) :: status
        type(gk_state_t) :: x(size(p%s)), y(size(p%s))
        logical :: nonlinear(size(p%s))
        real(dp) :: length, size_y
        integer :: n, e
        status = merge(1, 0, any(p%s%damp_ends > 0 .and. .not. p%s%ends_step > 0))
        if (status /= 0) return
        nonlinear = p%s%nonlinear; p%s%nonlinear = .false.
        where (p%s%ends_step > 0) p%s%dt_step = p%s%ends_step
        do e = 1, size(x)
            call gk_nl_noise(p%s(e), x(e)%q)
        end do
        length = 1
        do n = 1, GK_POWERS
            call gk_plasma_rhs(p, x, y)
            size_y = norm2([(norm2([norm2(y(e)%q%re), norm2(y(e)%q%im)]), e=1, size(y))])
            if (n > GK_POWERS/2) length = length*size_y
            do e = 1, size(x)
                x(e)%q = y(e)%q/size_y
            end do
        end do
        p%s%rate_lin = 1.05_dp*length**(2.0_dp/GK_POWERS)
        p%s%nonlinear = nonlinear
    end subroutine gk_plasma_measure_rate

    !> Largest step for the state x (gk_nl_dt).
    real(dp) function gk_plasma_dt(p, x) result(dt)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_state_t), intent(in) :: x(:)
        integer :: e
        call gk_plasma_fields(p, x)
        dt = huge(dt)
        do e = 1, size(p%s)
            dt = min(dt, gk_nl_dt(p%s(e)))
        end do
    end function gk_plasma_dt

    real(dp) function gk_plasma_product(p, x, y) result(r)
        type(gk_plasma_t), intent(in) :: p
        type(gk_state_t), intent(in) :: x(:), y(:)
        integer :: e
        r = 0
        do e = 1, size(p%s)
            r = r + p%s(e)%density*p%s(e)%temperature*gk_nl_product(p%s(e), x(e)%q, y(e)%q)
        end do
    end function gk_plasma_product

    !> Free energy of x, its h, and the heat flux of every species in units of the reference.
    subroutine gk_plasma_energy(p, x, h, energy, heat)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_state_t), intent(in) :: x(:)
        type(gk_state_t), intent(out) :: h(:)
        real(dp), intent(out) :: energy, heat(:)
        integer :: e
        call gk_plasma_fields(p, x)
        do e = 1, size(p%s)
            h(e)%q = x(e)%q
            call gk_nl_adjoint_total(p%s(e), h(e)%q)
            p%s(e)%q = x(e)%q
            heat(e) = gk_nl_heat_flux(p%s(e))
        end do
        energy = gk_plasma_product(p, x, h)/2
    end subroutine gk_plasma_energy

    !> dr = (d rhs/dq) dx + (d rhs/dp) dpar(:, species).
    subroutine gk_plasma_jvp(p, x, dx, dpar, dr)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_state_t), intent(in) :: x(:), dx(:)
        real(dp), intent(in) :: dpar(:, :)
        type(gk_state_t), intent(inout) :: dr(:)
        complex(dp), allocatable :: dphi(:, :, :), da(:, :, :), part(:, :, :, :, :)
        logical :: nonlinear
        integer :: e
        if (.not. all([(gk_nl_differentiable(p%s(e)), e=1, size(p%s))])) error stop 'gk_plasma_jvp: needs par_fourier'
        nonlinear = p%s(1)%nonlinear
        p%s%nonlinear = .false.
        call gk_plasma_rhs(p, dx, dr)
        p%s%nonlinear = nonlinear
        dphi = p%s(1)%phi; da = p%s(1)%apar
        call gk_plasma_fields(p, x)
        do e = 1, size(p%s)
            associate (s => p%s(e))
                if (nonlinear) then
                    call gk_nl_add_bracket(s, 1.0_dp, dx(e)%q, s%phi, s%apar, dr(e)%q)
                    call gk_nl_add_bracket(s, 1.0_dp, x(e)%q, dphi, da, dr(e)%q)
                end if
                if (any(dpar(:, e) /= 0)) then
                    part = x(e)%q
                    call gk_nl_parameter_terms(s, x(e)%q, dpar(:, e), part)
                    dr(e)%q = dr(e)%q + part
                end if
            end associate
        end do
    end subroutine gk_plasma_jvp

    !> al = (d rhs/dq)^T l in gk_plasma_product and the derivatives dpar(:, species) of (l, rhs).
    subroutine gk_plasma_vjp(p, x, l, al, dpar)
        type(gk_plasma_t), intent(inout) :: p
        type(gk_state_t), intent(in) :: x(:), l(:)
        type(gk_state_t), intent(inout) :: al(:)
        real(dp), intent(out) :: dpar(:, :)
        type(gk_state_t) :: c(size(x))
        integer :: e
        if (.not. all([(gk_nl_differentiable(p%s(e)), e=1, size(p%s))])) error stop 'gk_plasma_vjp: needs par_fourier'
        call gk_plasma_fields(p, x)
        do e = 1, size(p%s)
            if (.not. allocated(al(e)%q)) allocate (al(e)%q, mold=x(e)%q)
            allocate (c(e)%q, mold=x(e)%q)
            call gk_nl_adjoint_terms(p%s(e), x(e)%q, l(e)%q, al(e)%q, c(e)%q, dpar(:, e))
            dpar(:, e) = p%s(e)%density*p%s(e)%temperature*dpar(:, e)
        end do
        call gk_plasma_fields(p, c)
        do e = 1, size(p%s)
            call gk_nl_adjoint_total(p%s(e), al(e)%q)
        end do
    end subroutine gk_plasma_vjp
end module milca_gk_tube_species
