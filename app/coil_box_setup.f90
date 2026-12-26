module coil_box_setup
    !! The coil box shared by the vacuum and finite-pressure applications:
    !! coils and wall from files, the reference mesh on the phi-mean wall
    !! section, the NN1 field with P field periods and the box map, the map
    !! Jacobian report and Poincare tracing against direct Biot-Savart.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use coil_box_geometry
    use milca_makegrid_circuits, only: makegrid_circuits_read
    use milca_coils_3d, only: coil_mu0
    use milca_equilibrium_state, only: equilibrium_field_t, EQ_BR, EQ_BPHI, EQ_BZ, EQ_P, &
        EQ_VALUES
    use milca_island_diagnostics, only: equilibrium_lines
    use neo_island_measure, only: trace_options_t, field_line_trace, &
        island_point_t, island_width_t, periodic_point, island_width
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build
    use milca_equilibrium_nonnested, only: free_b_field_t, nn_build
    use milca_nonnested_mapped, only: nn_map_t, nn_map_build, nn_map_point, nn_map_position
    use fortfem_meridian_feec_n, only: meridian_qgrad
    implicit none
    private
    public :: box_build, poincare, island_chains, map_jacobian_range, coil_field_t, section

    type, extends(equilibrium_field_t) :: coil_field_t
        ! Closed-form segment field of the box coils at (R, Z, phi).
    contains
        procedure :: sample => coil_sample
    end type
contains
    subroutine coil_sample(field, points, values, statuses)
        class(coil_field_t), intent(in) :: field
        real(dp), intent(in) :: points(:, :)
        real(dp), intent(out) :: values(:, :)
        integer, intent(out) :: statuses(:)
        real(dp) :: v(3)
        integer :: i
        values = 0; statuses = 1
        if (size(points, 1) /= 3) return
        do i = 1, size(points, 2)
            call box_field_cyl(points(:, i), v)
            values(EQ_BR, i) = v(1); values(EQ_BPHI, i) = v(2); values(EQ_BZ, i) = v(3)
            statuses(i) = 0
        end do
    end subroutine

    subroutine box_build(coils_file, wall_file, extcur, period, nring, ncore, &
                         nthmax, order, modes, map_modes, nphi, field, map, split, &
                         nth_wall)
        ! F = R B_phi of the coils on the mean wall at phi = 0 is the
        ! reference harmonic F/R e_phi; the coil potential carries the rest.
        ! With split the field carries no coil part (F = 0): the caller adds
        ! the exact coil field (box_field_cyl) to the plasma field.
        character(len=*), intent(in) :: coils_file, wall_file
        real(dp), intent(in) :: extcur(:)
        integer, intent(in) :: period, nring, ncore, nthmax, order, modes, map_modes, nphi
        type(free_b_field_t), intent(out) :: field
        type(nn_map_t), intent(out) :: map
        logical, intent(in), optional :: split
        ! Outer rings coarsened towards the wall to at most nth_wall edges.
        integer, intent(in), optional :: nth_wall
        type(flux_mesh_t) :: fm
        integer, allocatable :: circuit(:)
        real(dp), allocatable :: turns(:), rings(:)
        real(dp) :: fvac, b(3), p(2), scale, quality
        integer :: st, ncircuit, j, nw
        call makegrid_circuits_read(coils_file, coils, circuit, turns, ncircuit, st)
        if (st /= 0) error stop 'coils'
        allocate (weights(size(circuit)))
        weights = 0
        where (circuit >= 1) weights = turns*extcur(max(circuit, 1))
        call wall_read(wall_file, period, st)
        if (st /= 0) error stop 'wall'
        quality = star_quality(4*map_modes + 4)
        write (*, '(a,es10.3)') 'wall star quality (min sin angle)= ', quality
        if (quality <= 0) error stop 'wall not star-shaped about its centroids'
        allocate (rings(nring))
        rings = [(real(j, dp)/nring, j=1, nring)]
        nw = 0
        if (present(nth_wall)) nw = nth_wall
        if (nw > 0) then
            call flux_mesh_build(rings, ncore, nthmax, 2, ref_polar, fm, st, nw)
        else
            call flux_mesh_build(rings, ncore, nthmax, 2, ref_polar, fm, st)
        end if
        if (st /= 0) error stop 'mesh'
        fvac = 0; scale = 0
        do j = 0, 63
            call ref_polar(1.0_dp, 2*acos(-1.0_dp)*j/64, p)
            call box_field([p(1), 0.0_dp, p(2)], b)
            fvac = fvac + p(1)*b(2)/64
            scale = scale + norm2(p - ref_centre())/64
        end do
        if (present(split)) then
            if (split) fvac = 0
        end if
        call nn_build(fm, order, modes, ref_centre(), scale, fvac, coil_mu0, field, st)
        if (st /= 0) error stop 'field'
        field%period = period
        field%coordinates => box_coordinates
        call set_map_planes(2*map_modes + 2)
        call nn_map_build(field%fs, map_modes, 2*map_modes + 2, box_map, map, st, &
            period=period)
        if (st /= 0) error stop 'map'
        call map_jacobian_range(field, map, nphi)
    end subroutine

    subroutine poincare(field, base, map, period, trace_lines, trace_periods, &
                        trace_u0, trace_u1, trace_file, distance)
        ! Lines from the outboard ray theta = 0 of the reference section,
        ! traced period by period in the box field (reference coordinates,
        ! written mapped to physical by the discrete map of the field, not
        ! box_map, which it only approximates) and from the same physical
        ! start in the closed-form Biot-Savart field. Section phi = 0 mod
        ! 2 pi / P.
        class(equilibrium_field_t), intent(in) :: field
        type(free_b_field_t), intent(in) :: base
        type(nn_map_t), intent(in) :: map
        integer, intent(in) :: period, trace_lines, trace_periods
        real(dp), intent(in) :: trace_u0, trace_u1
        character(len=*), intent(in) :: trace_file
        ! Largest distance (m) between the box and Biot-Savart section points
        ! over the periods that both lines of a start reached.
        real(dp), intent(out), optional :: distance
        type(coil_field_t) :: cq
        type(trace_options_t) :: opt
        ! Section points of each line in the box (kind 1) and in the direct
        ! field (kind 2), -1 after a failed trace, and the period of failure.
        real(dp), allocatable :: path(:, :, :, :)
        integer, allocatable :: last(:, :)
        real(dp) :: x(2), y(2), u, fin(2)
        integer :: unit, i, k, st, task, kind
        allocate (path(2, 0:trace_periods, 2, trace_lines), last(2, trace_lines))
        path = -1
        last = trace_periods
        ! The box line and the direct line are separate tasks, so that twice
        ! as many threads find work as there are lines.
        !$omp parallel do default(shared) private(task, i, kind, k, u, x, y, fin, st) &
        !$omp schedule(dynamic, 1)
        do task = 1, 2*trace_lines
            i = (task + 1)/2; kind = 2 - mod(task, 2)
            u = trace_u0 + (trace_u1 - trace_u0)*(i - 1)/max(1, trace_lines - 1)
            call ref_polar(u, 0.0_dp, x)
            if (kind == 2) then
                call nn_map_position(base, map, x, 0.0_dp, y, st)
                if (st /= 0) then
                    last(kind, i) = -1
                    cycle
                end if
                x = y
            end if
            do k = 0, trace_periods
                if (kind == 1) then
                    call nn_map_position(base, map, x, 0.0_dp, y, st)
                    if (st /= 0) then
                        last(kind, i) = k - 1
                        exit
                    end if
                    path(:, k, kind, i) = y
                    call field_line_trace(equilibrium_lines(field), x, 0.0_dp, 1.0_dp/period, opt, fin, st)
                else
                    path(:, k, kind, i) = x
                    call field_line_trace(equilibrium_lines(cq), x, 0.0_dp, 1.0_dp/period, opt, fin, st)
                end if
                if (st /= 0) then
                    last(kind, i) = k
                    exit
                end if
                x = fin
            end do
        end do
        !$omp end parallel do
        if (present(distance)) then
            distance = 0
            do i = 1, trace_lines
                do k = 0, minval(last(:, i))
                    distance = max(distance, norm2(path(:, k, 1, i) - path(:, k, 2, i)))
                end do
            end do
        end if
        open (newunit=unit, file=trim(trace_file), status='replace', action='write')
        write (unit, '(a)') '# line period R_box Z_box R_biot_savart Z_biot_savart (m), phi = 0'
        do i = 1, trace_lines
            ! A period is written while either line is still alive.
            do k = 0, maxval(last(:, i))
                write (unit, '(2i7,4es20.11)') i, k, path(:, k, 1, i), path(:, k, 2, i)
            end do
        end do
        close (unit)
    end subroutine

    subroutine map_jacobian_range(field, map, nphi)
        ! Smallest and largest map Jacobian over the quadrature points of the
        ! nphi planes of one period; the data and solve need it positive.
        type(free_b_field_t), intent(in) :: field
        type(nn_map_t), intent(in) :: map
        integer, intent(in) :: nphi
        real(dp) :: x(2), w, val(field%fs%nl0), dval(2, field%fs%nl0), pos(3)
        real(dp) :: p1(3, 3), p2(3, 3), jac, jmin, jmax, xmin(3)
        integer :: t, q, j, st, bad
        jmin = huge(1.0_dp); jmax = -huge(1.0_dp); bad = 0
        do t = 1, field%fs%mm%topology%n_triangles
            do q = 1, field%fs%nq
                call meridian_qgrad(field%fs, t, q, x, w, val, dval, st)
                do j = 1, nphi
                    call nn_map_point(map, field%fs%sp(0)%dof(:, t), val, dval, x, &
                        2*acos(-1.0_dp)*(j - 1)/(nphi*field%period), pos, p1, p2, jac, st)
                    if (st /= 0) bad = bad + 1
                    if (jac < jmin) then
                        jmin = jac; xmin = [x, 2*acos(-1.0_dp)*(j - 1)/(nphi*field%period)]
                    end if
                    jmax = max(jmax, jac)
                end do
            end do
        end do
        write (*, '(a,2es11.3,a,i0,a,3f9.4)') 'map Jacobian min/max= ', jmin, jmax, &
            ' failed points= ', bad, ' min at (R,Z,phi)= ', xmin
    end subroutine
    subroutine section(field, base, map, file)
        ! Pressure and |B| of the box field on phi = 0, on a polar grid of the
        ! reference section mapped to physical (R, Z): file with columns R Z
        ! (m) p (Pa) |B| (T).
        class(equilibrium_field_t), intent(in) :: field
        type(free_b_field_t), intent(in) :: base
        type(nn_map_t), intent(in) :: map
        character(*), intent(in) :: file
        integer, parameter :: nu = 120, nt = 256
        real(dp) :: x(2), y(2), pt(3, 1), val(EQ_VALUES, 1)
        integer :: i, j, unit, st(1), local
        open (newunit=unit, file=file, status='replace')
        write (unit, '(a)') '# R Z (m) p (Pa) |B| (T), phi = 0'
        do j = 0, nt - 1
            do i = 1, nu
                call ref_polar((i - 0.5_dp)/nu, 2*acos(-1.0_dp)*j/nt, x)
                pt(:, 1) = [x, 0.0_dp]
                call field%sample(pt, val, st)
                if (st(1) /= 0) cycle
                call nn_map_position(base, map, x, 0.0_dp, y, local)
                if (local /= 0) cycle
                write (unit, '(4es16.7)') y, val(EQ_P, 1), &
                    norm2([val(EQ_BR, 1), val(EQ_BZ, 1), val(EQ_BPHI, 1)])
            end do
        end do
        close (unit)
    end subroutine

    subroutine island_chains(field, base, map, period, turns, m, n, bracket, reach, distance, found)
        ! Periodic points of the chains closing after turns(k) toroidal turns,
        ! seeded on Z = 0 of the section phi = 0 (the symmetry line of a
        ! stellarator-symmetric box) inside bracket(:, k) (physical R, m), in
        ! the box field (reference coordinates, written mapped to physical)
        ! and in the closed-form Biot-Savart field. A point with residue in
        ! (0, 1) is an O-point; with reach(k) > 0 its libration width is
        ! measured on the ray from the section centre through it, reach(k)
        ! (m) to either side.
        class(equilibrium_field_t), intent(in) :: field
        type(free_b_field_t), intent(in) :: base
        type(nn_map_t), intent(in) :: map
        integer, intent(in) :: period, turns(:), m(:), n(:)
        real(dp), intent(in) :: bracket(:, :), reach(:)
        ! Largest distance (m) between the box and Biot-Savart points found
        ! in both fields; huge when a chain is missing in either.
        real(dp), intent(out) :: distance
        !> R, Z and width (m) of every chain in the box field, huge where there is none.
        real(dp), intent(out), optional :: found(3, size(turns))
        type(coil_field_t) :: cq
        type(trace_options_t) :: opt
        real(dp) :: c(2), cp(2), pts(2, 2)
        integer :: k, st
        distance = 0
        if (present(found)) found = huge(1.0_dp)
        c = ref_centre()
        call nn_map_position(base, map, c, 0.0_dp, cp, st)
        if (st /= 0) error stop 'island_chains: section centre'
        write (*, '(a)') 'chain field kind R Z (m) residue closure width (m)'
        do k = 1, size(turns)
            if (turns(k) < 1) cycle
            call chain(field, [reference_r(bracket(1, k)), reference_r(bracket(2, k))], &
                c, .true., pts(:, 1))
            call chain(cq, bracket(:, k), cp, .false., pts(:, 2))
            if (all(abs(pts) < huge(1.0_dp))) then
                distance = max(distance, norm2(pts(:, 1) - pts(:, 2)))
            else
                distance = huge(1.0_dp)
            end if
        end do
    contains
        subroutine chain(f, b, centre, mapped, x)
            class(equilibrium_field_t), intent(in) :: f
            real(dp), intent(in) :: b(2), centre(2)
            logical, intent(in) :: mapped
            real(dp), intent(out) :: x(2)
            type(island_point_t) :: pt
            type(island_width_t) :: wd
            logical :: tried
            real(dp) :: s, dir(2), e(2, 2), y(2), w
            integer :: j, st
            character(5) :: name
            name = merge('box  ', 'coils', mapped)
            call periodic_point(equilibrium_lines(f), [sum(b)/2, 0.0_dp], 0.0_dp, turns(k), centre, &
                m(k), n(k), opt, pt, bracket=b)
            if (pt%status /= 0) then
                write (*, '(i5,1x,a,a,i0)') k, name, ' no periodic point, status ', pt%status
                x = huge(1.0_dp)
                return
            end if
            x = pt%x
            if (mapped) call nn_map_position(base, map, pt%x, 0.0_dp, x, st)
            w = -1
            tried = pt%residue > 0 .and. pt%residue < 1 .and. reach(k) > 0
            if (tried) then
                s = norm2(pt%x - centre); dir = (pt%x - centre)/s
                call island_width(equilibrium_lines(f), &
                    [s - reach(k), s + reach(k)], s, centre, dir, 0.0_dp, &
                    real(32*m(k)*turns(k), dp), real(turns(k), dp), opt, wd)
                if (wd%status == 0) then
                    do j = 1, 2
                        y = centre + wd%edge(j)*dir
                        e(:, j) = y
                        if (mapped) call nn_map_position(base, map, y, 0.0_dp, e(:, j), st)
                    end do
                    w = norm2(e(:, 2) - e(:, 1))
                end if
            end if
            if (mapped .and. present(found)) then
                found(:2, k) = x
                if (w >= 0) found(3, k) = w
            end if
            write (*, '(i5,1x,a,1x,a,2f12.6,2es11.3,f10.5)') k, name, &
                merge('O', 'X', pt%residue > 0 .and. pt%residue < 1), x, pt%residue, &
                pt%closure, w
            if (w < 0 .and. tried) write (*, '(i5,1x,a,a,i0)') k, name, &
                ' width status ', wd%status
        end subroutine
        function reference_r(r) result(u)
            ! Reference R on Z = 0 that the map takes to physical R on Z = 0,
            ! by bisection between the inboard and outboard wall points.
            real(dp), intent(in) :: r
            real(dp) :: u, a, b, y(2)
            integer :: i, st
            call ref_polar(1.0_dp, acos(-1.0_dp), y); a = y(1)
            call ref_polar(1.0_dp, 0.0_dp, y); b = y(1)
            do i = 1, 60
                u = (a + b)/2
                call nn_map_position(base, map, [u, 0.0_dp], 0.0_dp, y, st)
                if (st /= 0) error stop 'island_chains: bracket outside the box'
                if (y(1) < r) then
                    a = u
                else
                    b = u
                end if
            end do
        end function
    end subroutine

end module coil_box_setup
