!> Lines of the field-aligned mesh for the drift kinetics (docs/edge-line-kinetics.md): the
!> fluid solution along an open line between its two walls, next to its own heat flux.
module milca_line_heat
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_field, only: edge_field_t, edge_field_cyl, FIELD_OK
    use milca_edge_targets, only: edge_mesh_t
    use milca_field_aligned_mesh, only: fa_mesh_t, fa_trace_t, fa_trace, fa_foot
    use milca_edge_transport_leaves, only: parallel_heat
    use milca_heat_3d, only: heat_model_t, wall_state
    use milca_edge_line_kinetic, only: line_case_t
    use milca_species, only: qe => elementary_charge_si
    implicit none
    private
    public :: mesh_line

    integer, parameter, public :: LINE_OK = 0, LINE_NO_WALL = 1, LINE_FAILED = 2
    real(dp), parameter :: pi = acos(-1.0_dp)
contains

    !> The line through the node a of the mesh, with at most reach planes to either side.
    !> Electrons of the state y = ln(T/eV) from heat_solve. q is the heat flux of
    !> docs/transport-3d.md, Eq. (5), between the nodes of the line [W/m^2], ions their flux
    !> into both walls [1/(m^2 s)].
    subroutine mesh_line(m, field, wall, model, y, a, reach, line, ions, q, status)
        type(fa_mesh_t), intent(in) :: m
        class(edge_field_t), intent(in) :: field
        type(edge_mesh_t), intent(in) :: wall
        type(heat_model_t), intent(in) :: model
        real(dp), intent(in) :: y(:, :)
        integer, intent(in) :: a, reach
        type(line_case_t), intent(out) :: line
        real(dp), intent(out) :: ions(2)
        real(dp), allocatable, intent(out) :: q(:)
        integer, intent(out) :: status
        ! s, |B|, ln n, ln Te, ln Ti by plane, middle at 0
        real(dp) :: p(5, -reach:reach), x(3), b(3), dphi, w(m%grid%order**2), z(2), f(2), &
            df(2, 3), d1, d2, d3, d4, cells
        type(fa_mesh_t) :: leg
        type(fa_trace_t) :: t
        integer :: node(size(w)), last(2), side, i, k, count, st, first
        logical :: ok
        dphi = 2*pi/m%grid%planes
        status = LINE_FAILED
        last = 0
        p(:, 0) = [0.0_dp, norm2(m%b(:, a)), model%ln_n(a), y(:, a)]
        do side = 1, 2
            x = m%x(:, a)
            do i = 1, reach
                associate (here => p(:, (2*side - 3)*(i - 1)), next => p(:, (2*side - 3)*i))
                    call fa_trace(field, wall, x, (2*side - 3)*dphi, m%grid%substeps, t)
                    if (.not. t%ok) return
                    x = t%x
                    next(1) = here(1) + (2*side - 3)*t%length
                    call edge_field_cyl(field, x(1), x(2), x(3), b, st)
                    if (st /= FIELD_OK) return
                    next(2) = norm2(b)
                    if (t%tri == 0) then
                        k = modulo(nint(x(2)/dphi), m%stored) + 1
                        call fa_foot(m, k, x([1, 3]), node, w, count)
                        next(3) = dot_product(w(:count), model%ln_n(node(:count)))
                        next(4) = dot_product(w(:count), y(1, node(:count)))
                        next(5) = dot_product(w(:count), y(2, node(:count)))
                        cycle
                    end if
                    ! In front of the wall as on a leg of the mesh, for the area 1.
                    leg%area = [1.0_dp]; leg%length = [t%length]; leg%bend = [t%bend]
                    leg%bmean = [t%bint/t%length]; leg%from = [a]
                    call wall_state(model, leg, 1, here(3), here(4:5), z, f, df, ok)
                    if (.not. ok) return
                    next(3) = here(3) + log(sum(exp(here(4:5)))/(2*sum(exp(z))))
                    next(4:5) = z
                    ions(side) = exp(next(3))*sqrt(qe*sum(exp(z))/model%mass(2))
                    last(side) = i
                    exit
                end associate
            end do
            if (last(side) == 0) then
                status = LINE_NO_WALL
                return
            end if
        end do
        first = -last(1)
        associate (r => p(:, first:last(2)))
            line%s = r(1, :) - r(1, 1); line%b = r(2, :)
            line%n = exp(r(3, :)); line%t = qe*exp(r(4, :))
            line%particles = 0*line%s
            k = size(line%s)
            allocate (q(k - 1))
            do i = 1, k - 1
                call parallel_heat(r(3, i), r(3, i + 1), r(4, i), r(4, i + 1), model%kap0(1), &
                    model%power(1), qe, model%mass(1), model%limit(1), model%over(a), &
                    r(1, i + 1) - r(1, i), 1.0_dp, merge(1.0_dp, 0.0_dp, r(4, i) > r(4, i + 1)), &
                    0.0_dp, q(i), d1, d2, d3, d4)
            end do
            ! The wall floats, and electrons enter the plasma next to it at the rate of the ions.
            do side = 1, 2
                i = merge(1, k, side == 1)
                line%phi(side) = log(sqrt(line%t(i)/(2*pi*model%mass(1)))*line%n(i)/ions(side))
                cells = abs(line%s(i) - line%s(i + 3 - 2*side))/2* &
                    2*line%b(i)/(line%b(i) + line%b(i + 3 - 2*side))
                line%particles(i) = ions(side)/cells
            end do
        end associate
        line%closure = .true.; line%losses = .true.
        status = LINE_OK
    end subroutine mesh_line
end module milca_line_heat
