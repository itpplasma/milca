!> The nonlinear flux tube of milca_gk_tube_nonlinear on one GPU (gk_tube_gpu.cu), in single or
!! double precision, with the products of its right-hand side with the Jacobian and the adjoint of
!! milca_gk_tube_gradient. All tables come from a gk_nl_t that gk_nl_init has set up, so that both
!! paths solve the same equations. The states live on the card in numbered places: 0 is the state of
!! gk_gpu_advance, 1 to 3 are its workspace, 4 to 7 are free with derivatives = .true., 8 is theirs.
!! Status: 0, -1 without MILCA_ENABLE_CUDA or a card, 1 for options that the card does not have
!! (it takes streaming by par_fourier, the filter nu_v_kpar, hyperviscosity, end damping and collisions without splitting),
!! otherwise the code of CUDA or cuFFT.
module milca_gk_tube_gpu
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_associated, c_int, c_double
    use milca_gk_tube_nonlinear, only: gk_nl_t
    use milca_gk_dougherty, only: dougherty_y_matrix
    use milca_gk_tube_leaves, only: gk_tube_speed
    use milca_gk_tube_gradient, only: GK_PARAMETERS, GK_D_PERP, GK_NU_V
    implicit none
    private
    public :: gk_gpu_t, gk_gpu_init, gk_gpu_free, gk_gpu_put, gk_gpu_get, gk_gpu_rhs, gk_gpu_jvp, gk_gpu_vjp, gk_gpu_advance, &
        gk_gpu_diagnose, gk_gpu_sums_t

    type :: gk_gpu_t
        private
        type(c_ptr) :: handle = c_null_ptr
        logical :: single = .true.
        integer :: nv, nmu, nz, nkx, nky
        real(dp) :: d_perp = 0, nu_v = 0
        real(dp), public :: bytes = 0
    end type

    !> Sums of state 0: Q as gk_nl_heat_flux and per k_y, W_g and W_phi as gk_nl_energy, and the parts of
    !> dW/dt = (h, dq/dt) = drive + filter + viscosity + ends + collisions, of which total is taken from dq/dt itself.
    type :: gk_gpu_sums_t
        real(dp) :: q = 0, w_g = 0, w_phi = 0, total = 0, drive = 0, filter = 0, viscosity = 0, ends = 0, collisions = 0
        real(dp), allocatable :: q_ky(:), phi2_ky(:), phi2_kx(:)
        complex(dp), allocatable :: phi(:, :, :)
    end type

    interface
        integer(c_int) function gk_gpu_create_f32(n, p, kx, ky, v, mu, bmag, dbdz, dv, hvk, w, sf, j0, den, cvd, gbd, hyp, endw, wz, &
            fluxfac, avgden, lv, ly, j1, k2, vp, nchain, ch_n, ch_j, ch_i, handle) bind(c)
            import :: c_ptr, c_int, c_double
            integer(c_int), intent(in) :: n(*), ch_n(*), ch_j(*), ch_i(*)
            real(c_double), intent(in) :: p(*), kx(*), ky(*), v(*), mu(*), bmag(*), dbdz(*), dv(*), hvk(*), w(*), sf(*), j0(*), &
                den(*), cvd(*), gbd(*), hyp(*), endw(*), wz(*), fluxfac(*), avgden(*), lv(*), ly(*), j1(*), k2(*), vp(*)
            integer(c_int), value :: nchain
            type(c_ptr), intent(out) :: handle
        end function
        integer(c_int) function gk_gpu_create_f64(n, p, kx, ky, v, mu, bmag, dbdz, dv, hvk, w, sf, j0, den, cvd, gbd, hyp, endw, wz, &
            fluxfac, avgden, lv, ly, j1, k2, vp, nchain, ch_n, ch_j, ch_i, handle) bind(c)
            import :: c_ptr, c_int, c_double
            integer(c_int), intent(in) :: n(*), ch_n(*), ch_j(*), ch_i(*)
            real(c_double), intent(in) :: p(*), kx(*), ky(*), v(*), mu(*), bmag(*), dbdz(*), dv(*), hvk(*), w(*), sf(*), j0(*), &
                den(*), cvd(*), gbd(*), hyp(*), endw(*), wz(*), fluxfac(*), avgden(*), lv(*), ly(*), j1(*), k2(*), vp(*)
            integer(c_int), value :: nchain
            type(c_ptr), intent(out) :: handle
        end function
        subroutine gk_gpu_destroy_f32(handle) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
        end subroutine
        subroutine gk_gpu_destroy_f64(handle) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
        end subroutine
        real(c_double) function gk_gpu_bytes_f32(handle) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
        end function
        real(c_double) function gk_gpu_bytes_f64(handle) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
        end function
        subroutine gk_gpu_set_step_f32(handle, dt) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            real(c_double), value :: dt
        end subroutine
        subroutine gk_gpu_set_step_f64(handle, dt) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            real(c_double), value :: dt
        end subroutine
        integer(c_int) function gk_gpu_put_f32(handle, place, q) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: place
            complex(c_double), intent(in) :: q(*)
        end function
        integer(c_int) function gk_gpu_put_f64(handle, place, q) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: place
            complex(c_double), intent(in) :: q(*)
        end function
        integer(c_int) function gk_gpu_get_f32(handle, place, q) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: place
            complex(c_double), intent(out) :: q(*)
        end function
        integer(c_int) function gk_gpu_get_f64(handle, place, q) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: place
            complex(c_double), intent(out) :: q(*)
        end function
        integer(c_int) function gk_gpu_rhs_f32(handle, from, to) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: from, to
        end function
        integer(c_int) function gk_gpu_rhs_f64(handle, from, to) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: from, to
        end function
        integer(c_int) function gk_gpu_jvp_f32(handle, q, dq, to, dpar) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: q, dq, to
            real(c_double), intent(in) :: dpar(*)
        end function
        integer(c_int) function gk_gpu_jvp_f64(handle, q, dq, to, dpar) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: q, dq, to
            real(c_double), intent(in) :: dpar(*)
        end function
        integer(c_int) function gk_gpu_vjp_f32(handle, q, l, to, apar) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: q, l, to
            real(c_double), intent(out) :: apar(*)
        end function
        integer(c_int) function gk_gpu_vjp_f64(handle, q, l, to, apar) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            integer(c_int), value :: q, l, to
            real(c_double), intent(out) :: apar(*)
        end function
        integer(c_int) function gk_gpu_advance_f32(handle, t, t_end, steps, dt) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            real(c_double), intent(inout) :: t
            real(c_double), value :: t_end
            integer(c_int), intent(out) :: steps
            real(c_double), intent(out) :: dt
        end function
        integer(c_int) function gk_gpu_advance_f64(handle, t, t_end, steps, dt) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            real(c_double), intent(inout) :: t
            real(c_double), value :: t_end
            integer(c_int), intent(out) :: steps
            real(c_double), intent(out) :: dt
        end function
        integer(c_int) function gk_gpu_diagnose_f32(handle, total, flux, phi) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            real(c_double), intent(out) :: total(*), flux(*)
            complex(c_double), intent(out) :: phi(*)
        end function
        integer(c_int) function gk_gpu_diagnose_f64(handle, total, flux, phi) bind(c)
            import :: c_ptr, c_int, c_double
            type(c_ptr), value :: handle
            real(c_double), intent(out) :: total(*), flux(*)
            complex(c_double), intent(out) :: phi(*)
        end function
    end interface
contains
    !> Tables of s on the card. derivatives: with memory for gk_gpu_jvp and gk_gpu_vjp.
    subroutine gk_gpu_init(g, s, single, derivatives, status)
        type(gk_gpu_t), intent(out) :: g
        type(gk_nl_t), intent(in) :: s
        logical, intent(in) :: single, derivatives
        integer, intent(out) :: status
        integer(c_int) :: n(10)
        real(dp) :: p(10), ly(s%nmu, s%nmu, s%nz), vp(s%nmu, s%nz)
        real(dp), allocatable :: j0(:, :, :, :), j1(:, :, :, :), k2(:, :, :), den(:, :, :), cvd(:, :, :), gbd(:, :, :), endw(:, :, :)
        integer :: i, j, k
        status = 1
        if (.not. s%par_fourier .or. (s%nu_v > 0 .and. .not. s%nu_v_kpar)  .or. s%nu_mu > 0 .or. s%rkc%stages >= 2 .or. .not. s%linear) return
        g%single = single; g%nv = s%nv; g%nmu = s%nmu; g%nz = s%nz; g%nkx = s%nkx; g%nky = s%nky
        g%d_perp = s%d_perp; g%nu_v = s%nu_v
        n = [s%nx, s%ny, s%nv, s%nmu, s%nz, s%nkx, s%nky, merge(1, 0, s%nonlinear), merge(1, 0, s%nu_v > 0), merge(1, 0, derivatives)]
        p = [s%gradpar, s%tau_ie, s%fprim, s%tprim, s%kxfac, s%damp_ends, s%cfl, s%dt_max, s%rate_lin, s%nu]
        do k = 1, s%nz
            ly(:, :, k) = dougherty_y_matrix(s%yref, s%bmag(k)/s%bmin, s%dy)
            call gk_tube_speed(s%mu, s%bmag(k), vp(:, k))
        end do
        allocate (j0(s%nkx, s%nky, s%nmu, s%nz), den(s%nkx, s%nky, s%nz), cvd(s%nkx, s%nky, s%nz), gbd(s%nkx, s%nky, s%nz), &
            endw(s%nkx, s%nky, s%nz), j1(s%nkx, s%nky, s%nmu, s%nz), k2(s%nkx, s%nky, s%nz))
        do j = 1, s%nky
            do i = 1, s%nkx
                j0(i, j, :, :) = s%j0(:, :, i, j); den(i, j, :) = s%den(:, i, j); cvd(i, j, :) = s%cvd(:, i, j)
                gbd(i, j, :) = s%gbd(:, i, j); endw(i, j, :) = s%endw(:, i, j)
                j1(i, j, :, :) = s%j1(:, :, i, j); k2(i, j, :) = s%kperp2(:, i, j)
            end do
        end do
        if (single) then
            status = gk_gpu_create_f32(n, p, s%kx, s%ky, s%v, s%mu, s%bmag, s%dbdz, s%dv, s%hvk, s%w, s%sf, j0, den, cvd, gbd, s%hyp, &
                endw, s%wz, s%fluxfac, s%avgden, s%lv, ly, j1, k2, vp, s%nchain, s%ch_n, s%ch_j, s%ch_i, g%handle)
            if (status == 0) g%bytes = gk_gpu_bytes_f32(g%handle)
        else
            status = gk_gpu_create_f64(n, p, s%kx, s%ky, s%v, s%mu, s%bmag, s%dbdz, s%dv, s%hvk, s%w, s%sf, j0, den, cvd, gbd, s%hyp, &
                endw, s%wz, s%fluxfac, s%avgden, s%lv, ly, j1, k2, vp, s%nchain, s%ch_n, s%ch_j, s%ch_i, g%handle)
            if (status == 0) g%bytes = gk_gpu_bytes_f64(g%handle)
        end if
    end subroutine gk_gpu_init

    subroutine gk_gpu_free(g)
        type(gk_gpu_t), intent(inout) :: g
        if (.not. c_associated(g%handle)) return
        if (g%single) then
            call gk_gpu_destroy_f32(g%handle)
        else
            call gk_gpu_destroy_f64(g%handle)
        end if
        g%handle = c_null_ptr
    end subroutine gk_gpu_free

    !> State of gk_nl_t to a place on the card.
    subroutine gk_gpu_put(g, place, q, status)
        type(gk_gpu_t), intent(in) :: g
        integer, intent(in) :: place
        complex(dp), intent(in) :: q(:, :, :, :, :)
        integer, intent(out) :: status
        complex(dp), allocatable :: u(:, :, :, :, :)
        integer :: i, j
        allocate (u(g%nkx, g%nky, g%nv, g%nmu, g%nz))
        do j = 1, g%nky
            do i = 1, g%nkx
                u(i, j, :, :, :) = q(:, :, :, i, j)
            end do
        end do
        if (g%single) then
            status = gk_gpu_put_f32(g%handle, place, u)
        else
            status = gk_gpu_put_f64(g%handle, place, u)
        end if
    end subroutine gk_gpu_put

    subroutine gk_gpu_get(g, place, q, status)
        type(gk_gpu_t), intent(in) :: g
        integer, intent(in) :: place
        complex(dp), intent(out) :: q(:, :, :, :, :)
        integer, intent(out) :: status
        complex(dp), allocatable :: u(:, :, :, :, :)
        integer :: i, j
        allocate (u(g%nkx, g%nky, g%nv, g%nmu, g%nz))
        if (g%single) then
            status = gk_gpu_get_f32(g%handle, place, u)
        else
            status = gk_gpu_get_f64(g%handle, place, u)
        end if
        do j = 1, g%nky
            do i = 1, g%nkx
                q(:, :, :, i, j) = u(i, j, :, :, :)
            end do
        end do
    end subroutine gk_gpu_get

    !> Place to = right-hand side at the place from, with the end damping of a step dt.
    subroutine gk_gpu_rhs(g, from, to, dt, status)
        type(gk_gpu_t), intent(in) :: g
        integer, intent(in) :: from, to
        real(dp), intent(in) :: dt
        integer, intent(out) :: status
        call set_step(g, dt)
        if (g%single) then
            status = gk_gpu_rhs_f32(g%handle, from, to)
        else
            status = gk_gpu_rhs_f64(g%handle, from, to)
        end if
    end subroutine gk_gpu_rhs

    !> gk_nl_rhs_jvp on places of the card.
    subroutine gk_gpu_jvp(g, q, dq, to, dt, dpar, status)
        type(gk_gpu_t), intent(in) :: g
        integer, intent(in) :: q, dq, to
        real(dp), intent(in) :: dt, dpar(GK_PARAMETERS)
        integer, intent(out) :: status
        real(dp) :: d(GK_PARAMETERS)
        d = dpar*relative(g)
        call set_step(g, dt)
        if (g%single) then
            status = gk_gpu_jvp_f32(g%handle, q, dq, to, d)
        else
            status = gk_gpu_jvp_f64(g%handle, q, dq, to, d)
        end if
    end subroutine gk_gpu_jvp

    !> gk_nl_rhs_vjp on places of the card.
    subroutine gk_gpu_vjp(g, q, l, to, dt, apar, status)
        type(gk_gpu_t), intent(in) :: g
        integer, intent(in) :: q, l, to
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: apar(GK_PARAMETERS)
        integer, intent(out) :: status
        call set_step(g, dt)
        if (g%single) then
            status = gk_gpu_vjp_f32(g%handle, q, l, to, apar)
        else
            status = gk_gpu_vjp_f64(g%handle, q, l, to, apar)
        end if
        apar = apar*relative(g)
    end subroutine gk_gpu_vjp

    !> Adaptive RK4 steps of place 0 from t to t_end. dt: bound of the last step before t_end cut it.
    subroutine gk_gpu_advance(g, t, t_end, steps, dt, status)
        type(gk_gpu_t), intent(in) :: g
        real(dp), intent(inout) :: t
        real(dp), intent(in) :: t_end
        integer, intent(out) :: steps, status
        real(dp), intent(out) :: dt
        if (g%single) then
            status = gk_gpu_advance_f32(g%handle, t, t_end, steps, dt)
        else
            status = gk_gpu_advance_f64(g%handle, t, t_end, steps, dt)
        end if
    end subroutine gk_gpu_advance

    !> Sums, spectra and potential (z, k_x, k_y) of place 0. s: the setup of gk_gpu_init.
    subroutine gk_gpu_diagnose(g, s, r, status)
        type(gk_gpu_t), intent(in) :: g
        type(gk_nl_t), intent(in) :: s
        type(gk_gpu_sums_t), intent(out) :: r
        integer, intent(out) :: status
        complex(dp) :: p(g%nkx, g%nky, g%nz), n(g%nz)
        real(dp) :: flux(g%nkx, g%nky), total(7), c, phi2
        integer :: i, j
        if (g%single) then
            status = gk_gpu_diagnose_f32(g%handle, total, flux, p)
        else
            status = gk_gpu_diagnose_f64(g%handle, total, flux, p)
        end if
        if (status /= 0) return
        r%q = total(1); r%w_g = total(2); r%total = total(3); r%filter = total(4); r%viscosity = total(5); r%ends = total(6); r%collisions = total(7)
        ! The flux is divided by <|grad x|>, the free energy is not
        r%drive = s%tprim*r%q*s%wz(1)/s%fluxfac(1)
        r%q_ky = sum(flux, 1)
        allocate (r%phi(g%nz, g%nkx, g%nky), r%phi2_ky(g%nky), r%phi2_kx(g%nkx))
        r%phi2_ky = 0; r%phi2_kx = 0
        do j = 1, g%nky
            c = merge(1, 2, j == 1)
            do i = 1, g%nkx
                r%phi(:, i, j) = p(i, j, :)
                n = s%den(:, i, j)*r%phi(:, i, j)
                if (j == 1) n = n - s%tau_ie*sum(s%wz*r%phi(:, i, j))
                r%w_phi = r%w_phi + c*sum(s%wz*real(conjg(r%phi(:, i, j))*n, dp))/2
                phi2 = c*sum(s%wz*abs(r%phi(:, i, j))**2)
                r%phi2_ky(j) = r%phi2_ky(j) + phi2; r%phi2_kx(i) = r%phi2_kx(i) + phi2
            end do
        end do
    end subroutine gk_gpu_diagnose

    subroutine set_step(g, dt)
        type(gk_gpu_t), intent(in) :: g
        real(dp), intent(in) :: dt
        if (g%single) then
            call gk_gpu_set_step_f32(g%handle, dt)
        else
            call gk_gpu_set_step_f64(g%handle, dt)
        end if
    end subroutine set_step

    !> The card takes d ln d_perp and d ln nu_v.
    pure function relative(g) result(r)
        type(gk_gpu_t), intent(in) :: g
        real(dp) :: r(GK_PARAMETERS)
        r = 1
        r(GK_D_PERP) = merge(1/max(g%d_perp, tiny(1.0_dp)), 0.0_dp, g%d_perp > 0)
        r(GK_NU_V) = merge(1/max(g%nu_v, tiny(1.0_dp)), 0.0_dp, g%nu_v > 0)
    end function relative
end module milca_gk_tube_gpu
