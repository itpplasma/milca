!> The markers of milca_boozer_mc without collisions, and the orbits of milca_boozer_mc_path with
!> their derivatives, on one GPU (boozer_mc_gpu.cu, docs/markers.md). Equations, field and steps are
!> those of the CPU. With single the field and the rates are in single precision, place and time
!> stay in double.
!> Status: BOOZER_MC_OK, BOOZER_MC_BAD_INPUT, GPU_ABSENT without MILCA_ENABLE_CUDA or a card, and
!> above 100 the code of CUDA + 100.
module milca_boozer_mc_gpu
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_int, c_double, c_associated
    use milca_boozer_mc, only: boozer_mc_field_t, boozer_mc_control_t, boozer_mc_end_t, &
        boozer_mc_births, boozer_mc_drift, boozer_mc_axis, boozer_mc_longest, BOOZER_MC_OK, &
        BOOZER_MC_BAD_INPUT, END_LOST
    use milca_boozer_mc_path, only: boozer_mc_tables_t, boozer_mc_tables, boozer_mc_tableau
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: boozer_mc_gpu_t, boozer_mc_gpu_init, boozer_mc_gpu_free, boozer_mc_gpu_run, &
        boozer_mc_gpu_jvp, boozer_mc_gpu_vjp
    integer, parameter, public :: GPU_ABSENT = -1
    !> attempted steps between two looks of the host at the markers
    integer, parameter :: attempts = 1000

    type :: boozer_mc_gpu_t
        private
        type(c_ptr) :: handle = c_null_ptr
        !> markers followed at once
        integer, public :: lanes = 262144
    end type

    interface
        integer(c_int) function boozer_gpu_create(single, n, p, coef, radial, angular, first, &
                profile, low, width, a, e, handle) bind(c)
            import :: c_int, c_double, c_ptr
            integer(c_int), value :: single
            integer(c_int), intent(in) :: n(*), first(*)
            real(c_double), intent(in) :: p(*), coef(*), radial(*), angular(*), profile(*), low(*), &
                width(*), a(*), e(*)
            type(c_ptr), intent(out) :: handle
        end function boozer_gpu_create
        subroutine boozer_gpu_destroy(handle) bind(c)
            import :: c_ptr
            type(c_ptr), value :: handle
        end subroutine boozer_gpu_destroy
        integer(c_int) function boozer_gpu_run(handle, n, p, y, w, v, kind, t, y_end, b, steps) bind(c)
            import :: c_int, c_double, c_ptr
            type(c_ptr), value :: handle
            integer(c_int), intent(in) :: n(*)
            real(c_double), intent(in) :: p(*), y(*), w(*), v(*)
            integer(c_int), intent(out) :: kind(*), steps(*)
            real(c_double), intent(out) :: t(*), y_end(*), b(*)
        end function boozer_gpu_run
        integer(c_int) function boozer_gpu_jvp(handle, n, steps, km, w, h, y, dx, dy) bind(c)
            import :: c_int, c_double, c_ptr
            type(c_ptr), value :: handle
            integer(c_int), value :: n, steps
            real(c_double), value :: km
            real(c_double), intent(in) :: w(*), h(*), dx(*)
            real(c_double), intent(inout) :: y(*)
            real(c_double), intent(out) :: dy(*)
        end function boozer_gpu_jvp
        integer(c_int) function boozer_gpu_vjp(handle, n, steps, km, w, h, y, ly, g) bind(c)
            import :: c_int, c_double, c_ptr
            type(c_ptr), value :: handle
            integer(c_int), value :: n, steps
            real(c_double), value :: km
            real(c_double), intent(in) :: w(*), h(*), ly(*)
            real(c_double), intent(inout) :: y(*)
            real(c_double), intent(out) :: g(*)
        end function boozer_gpu_vjp
    end interface
contains

    subroutine boozer_mc_gpu_init(g, f, single, status)
        type(boozer_mc_gpu_t), intent(inout) :: g
        type(boozer_mc_field_t), intent(in) :: f
        logical, intent(in) :: single
        integer, intent(out) :: status
        type(boozer_mc_tables_t) :: t
        real(dp) :: a(7, 7), e(7)
        integer :: n(4)
        call boozer_mc_gpu_free(g)
        status = BOOZER_MC_BAD_INPUT
        if (.not. allocated(f%b%coef)) return
        if (f%b%degree /= 5) return
        call boozer_mc_tables(f, t)
        call boozer_mc_tableau(a, e)
        n = shape(f%b%coef)
        status = boozer_gpu_create(merge(1, 0, single), [t%cells, n(2:4), t%first_angle, &
            f%b%axis(2)%n, f%b%axis(3)%n], [t%per, boozer_mc_axis, f%psi_s], f%b%coef, &
            t%radial, t%angular, t%first, t%profile, t%low, t%width, a, e, g%handle)
        if (status > 0) status = status + 100
    end subroutine boozer_mc_gpu_init

    subroutine boozer_mc_gpu_free(g)
        type(boozer_mc_gpu_t), intent(inout) :: g
        if (c_associated(g%handle)) call boozer_gpu_destroy(g%handle)
        g%handle = c_null_ptr
    end subroutine boozer_mc_gpu_free

    !> boozer_mc_run without collisions: the same births, ends and errors per step, but ends%prompt is
    !> set for births outside of the edge alone. steps holds the attempted steps of each marker.
    subroutine boozer_mc_gpu_run(g, f, mass, charge, energy, control, ends, status, given, energies, &
            weights, steps)
        type(boozer_mc_gpu_t), intent(in) :: g
        type(boozer_mc_field_t), intent(in) :: f
        real(dp), intent(in) :: mass, charge, energy !! [kg], charge number, at birth [J]
        type(boozer_mc_control_t), intent(in) :: control
        type(boozer_mc_end_t), allocatable, intent(out) :: ends(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: given(:, :), energies(:), weights(:)
        integer, allocatable, intent(out), optional :: steps(:)
        real(dp), allocatable :: birth(:, :), y(:, :), last(:, :), w(:), v(:), b(:), t(:), d(:, :)
        integer, allocatable :: kind(:), count(:), inside(:)
        real(dp) :: km, along
        integer :: n, m
        status = GPU_ABSENT
        if (.not. c_associated(g%handle)) return
        status = BOOZER_MC_BAD_INPUT
        if (control%collisions .or. .not. (mass > 0 .and. charge > 0 .and. energy > 0 .and. &
            control%tolerance > 0 .and. control%t_max > 0 .and. control%edge > 0 .and. &
            control%edge <= 1 .and. g%lanes > 0)) return
        if (present(given)) then
            if (size(given, 1) /= 4) return
            birth = given
        else
            if (.not. f%plasma .or. control%markers < 1) return
            allocate (birth(4, control%markers))
            call boozer_mc_births(f, control%seed, birth)
        end if
        if (size(birth, 2) < 1) return
        if (.not. (all(birth(1, :) >= 0) .and. all(abs(birth(4, :)) <= 1))) return
        allocate (ends(size(birth, 2)))
        ends%born = energy
        if (present(energies)) then
            if (size(energies) /= size(ends)) return
            ends%born = energies
        end if
        if (present(weights)) then
            if (size(weights) /= size(ends)) return
            ends%weight = weights
        end if
        if (.not. all(ends%born > 0 .and. ends%weight >= 0)) return
        ends%kind = END_LOST; ends%energy = ends%born; ends%prompt = .true.
        ends%s = birth(1, :); ends%pitch = birth(4, :)
        ends%s_end = birth(1, :); ends%theta = birth(2, :); ends%zeta = birth(3, :)
        if (present(steps)) allocate (steps(size(ends)), source=0)
        inside = pack([(m, m=1, size(ends))], birth(1, :) < control%edge)
        birth = birth(:, inside)
        n = size(inside)
        status = BOOZER_MC_OK
        if (n == 0) return
        km = mass/(charge*qe)
        allocate (y(4, n), last(4, n), d(4, n), w(n), v(n), b(n), t(n), kind(n), count(n))
        y(1, :) = sqrt(birth(1, :))*cos(birth(2, :))
        y(2, :) = sqrt(birth(1, :))*sin(birth(2, :))
        y(3, :) = birth(3, :)
        y(4, :) = 0; w = 0
        call boozer_mc_drift(f, km, w, y, d, b)
        v = sqrt(2*ends(inside)%born/mass)
        y(4, :) = km*v*birth(4, :)/b
        w = km*v**2*(1 - birth(4, :)**2)/(2*b)
        ends(inside)%b = b
        status = boozer_gpu_run(g%handle, [n, g%lanes, attempts], [km, control%t_max, &
            control%tolerance, sqrt(control%edge), f%weakest(1), boozer_mc_longest/f%variation], &
            y, w, v, kind, t, last, b, count)
        if (status > 0) status = status + 100
        if (status /= 0) return
        do m = 1, n
            along = last(4, m)*b(m)/km
            associate (e => ends(inside(m)))
                e%kind = kind(m); e%t = t(m); e%prompt = .false.
                e%energy = mass*(along**2 + 2*w(m)*b(m)/km)/2
                e%s_end = last(1, m)**2 + last(2, m)**2
                e%theta = atan2(last(2, m), last(1, m)); e%zeta = last(3, m)
            end associate
        end do
        if (present(steps)) steps(inside) = count
    end subroutine boozer_mc_gpu_run

    !> boozer_mc_path_jvp on the card
    subroutine boozer_mc_gpu_jvp(g, km, w, h, steps, y, dx, dy, status)
        type(boozer_mc_gpu_t), intent(in) :: g
        real(dp), intent(in) :: km, w(:), h(:), dx(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: dy(:, :)
        integer, intent(out) :: status
        status = GPU_ABSENT
        if (.not. c_associated(g%handle)) return
        status = boozer_gpu_jvp(g%handle, size(w), steps, km, w, h, y, dx, dy)
        if (status > 0) status = status + 100
    end subroutine boozer_mc_gpu_jvp

    !> boozer_mc_path_vjp on the card, which keeps 32 bytes per orbit and step
    subroutine boozer_mc_gpu_vjp(g, km, w, h, steps, y, ly, x, status)
        type(boozer_mc_gpu_t), intent(in) :: g
        real(dp), intent(in) :: km, w(:), h(:), ly(:, :)
        integer, intent(in) :: steps
        real(dp), intent(inout) :: y(:, :)
        real(dp), intent(out) :: x(:, :)
        integer, intent(out) :: status
        status = GPU_ABSENT
        if (.not. c_associated(g%handle)) return
        status = boozer_gpu_vjp(g%handle, size(w), steps, km, w, h, y, ly, x)
        if (status > 0) status = status + 100
    end subroutine boozer_mc_gpu_vjp
end module milca_boozer_mc_gpu
