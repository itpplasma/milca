!> The flux tube of milca_gk_tube_nonlinear with steps in single precision on the processor, for the values of long runs.
!! The set-up, the diagnostics and the time stay in double precision, tangent and adjoint (milca_gk_tube_gradient) too.
module milca_gk_tube_single
    use milca_gk_tube_nonlinear, only: gk_nl_t
    use milca_gk_tube_step_single, only: gk_nl_single_t => gk_nl_t, gk_nl_single_rk4 => gk_nl_rk4, gk_nl_single_dt => gk_nl_dt, &
        gk_nl_single_rhs => gk_nl_rhs
    use milca_fourier_batch, only: fourier_batch_t
    use milca_fourier_batch_single, only: fourier_batch_single_t => fourier_batch_t
    implicit none
    private
    public :: gk_nl_single_t, gk_nl_single_init, gk_nl_single_rk4, gk_nl_single_dt, gk_nl_single_rhs
contains
    !> f = the state, geometry and settings of s behind gk_nl_init. Status 1: several species or split collisions, which have
    !> no steps in single precision.
    subroutine gk_nl_single_init(f, s, status)
        type(gk_nl_single_t), intent(out) :: f
        type(gk_nl_t), intent(in) :: s
        integer, intent(out) :: status
        integer :: n
        status = merge(1, 0, s%coupled .or. s%rkc%stages >= 2)
        if (status /= 0) return
        f%nx = s%nx; f%ny = s%ny; f%nv = s%nv; f%nmu = s%nmu; f%nz = s%nz; f%nkx = s%nkx; f%nky = s%nky; f%jtwist = s%jtwist
        f%y0 = real(s%y0, kind(f%y0)); f%x0 = real(s%x0, kind(f%y0)); f%fprim = real(s%fprim, kind(f%y0))
        f%tprim = real(s%tprim, kind(f%y0)); f%tau_ie = real(s%tau_ie, kind(f%y0))
        f%linear = s%linear; f%nonlinear = s%nonlinear; f%periodic = s%periodic
        f%charge = real(s%charge, kind(f%y0)); f%density = real(s%density, kind(f%y0))
        f%temperature = real(s%temperature, kind(f%y0)); f%mass = real(s%mass, kind(f%y0))
        f%vt = real(s%vt, kind(f%y0)); f%zt = real(s%zt, kind(f%y0))
        f%nu_v = real(s%nu_v, kind(f%y0)); f%nu_mu = real(s%nu_mu, kind(f%y0)); f%nu = real(s%nu, kind(f%y0))
        f%cfl = real(s%cfl, kind(f%y0)); f%dt_max = real(s%dt_max, kind(f%y0)); f%rate_lin = real(s%rate_lin, kind(f%y0))
        f%par_fourier = s%par_fourier; f%nu_v_kpar = s%nu_v_kpar; f%v2_hermite = s%v2_hermite
        f%damp_ends = real(s%damp_ends, kind(f%y0)); f%ends_step = real(s%ends_step, kind(f%y0))
        f%dz = real(s%dz, kind(f%y0)); f%gradpar = real(s%gradpar, kind(f%y0)); f%kxfac = real(s%kxfac, kind(f%y0))
        f%nchain = s%nchain; f%ch_j = s%ch_j; f%ch_n = s%ch_n; f%ch_i = s%ch_i
        f%ikx = s%ikx; f%conj_kx = s%conj_kx; f%place = s%place; f%mirror = s%mirror
        f%endw = s%endw; f%hvk = s%hvk; f%kx = s%kx; f%ky = s%ky; f%v = s%v; f%mu = s%mu; f%bmag = s%bmag; f%dbdz = s%dbdz
        f%dv = s%dv; f%hv = s%hv; f%hmu = s%hmu; f%v2_rest = s%v2_rest; f%w = s%w; f%sf = s%sf; f%j0 = s%j0; f%j1 = s%j1; f%den = s%den
        f%cvd = s%cvd; f%gbd = s%gbd; f%hyp = s%hyp; f%wz = s%wz; f%avgden = s%avgden
        f%lv = s%lv; f%y_matrix = s%y_matrix; f%kperp2 = s%kperp2
        f%q = s%q; f%phi = s%phi; f%apar = s%apar
        allocate (f%rate, f%stage, f%total, mold=f%q)
        allocate (f%ops(size(s%ops)))
        do n = 1, size(s%ops)
            if (.not. allocated(s%ops(n)%k)) cycle
            f%ops(n)%k = s%ops(n)%k
            f%ops(n)%plan = single_plan(s%ops(n)%plan)
        end do
        f%planx = single_plan(s%planx); f%plany = single_plan(s%plany)
    end subroutine gk_nl_single_init

    !> The factors of the transform rounded from double precision.
    pure function single_plan(p) result(f)
        type(fourier_batch_t), intent(in) :: p
        type(fourier_batch_single_t) :: f
        f%n = p%n; f%factor = p%factor
        allocate (f%c(0:p%n - 1), f%s(0:p%n - 1))
        f%c(:) = p%c; f%s(:) = p%s
    end function single_plan
end module milca_gk_tube_single
