module milca_gs_free_figures
    !! q95, beta_p and l_i of a converged free-boundary state and their rows:
    !! d y = a . d psi + b . d lambda + c d f_vac, with d psi the nodal flux
    !! change (psi_a and psi_b moving through g_a and g_b), lambda = (p', FF')
    !! and f_vac the vacuum R B_t.
    !!
    !!     P = int p dV,  W = int B_p^2 dV  over the plasma (s < 1),
    !!     beta_p = 2 mu0 P/W,  l_i = 2 W/(mu0^2 R_a I_p^2)  (FreeGS),
    !!     q95 = (Phi(s_hi) - Phi(s_lo))/(2 pi (psi(s_hi) - psi(s_lo))),
    !!
    !! Phi(s) = int_{s' < s} F/R dA the toroidal flux inside the level s,
    !! psi(s) = psi_a - s (psi_a - psi_b) and [s_lo, s_hi] = [0.94, 0.96]: the
    !! secant of q = (1/2 pi) d Phi/d psi over the band. A region bounded by a
    !! level c moves with the normal speed sign*(d psi - d c)/|grad psi| (Leibniz):
    !!
    !!     d int_{sign (psi - c) > 0} g dA = int d g dA
    !!         + sign oint_{psi = c} g (d psi - d c)/|grad psi| dl.
    !!
    !! p vanishes at s = 1, so P has no boundary term. For W, g/|grad psi| =
    !! 2 pi |grad psi|/R is bounded also at an X point; its contour integral in
    !! a cell is, by the divergence theorem with the cell polynomial,
    !!
    !!     oint 2 pi |grad psi| v_i/R dl = - int_{cut cell} div(2 pi v_i grad psi/R) dA
    !!         + int_{cell edges inside} 2 pi v_i grad psi.n/R dl,
    !!
    !! with no flow tracing through the saddle. For Phi at the band edges the
    !! contour integral is the interface integral of the free-boundary
    !! Jacobian with f = F(c)/R. The levels' own derivatives are the integrals
    !! of the derivatives of p, F and |grad psi|^2 at fixed region
    !! (gs_cut_moments).
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_quadrature, only: gauss_legendre_ab
    use milca_grad_shafranov, only: gs_state_t, gs_cell_data
    use milca_triangle_basis, only: triangle_basis_jet, cubic_segment_roots, &
        triangle_bernstein_controls
    use milca_gs_profile_law, only: gs_profile_law_t
    use milca_gs_nonlinear, only: gs_moment_spec_t, gs_cut_moments, gs_law_basis, &
        GS_MOMENT_PRESSURE, GS_MOMENT_PP, GS_MOMENT_PRESSURE_AXIS, &
        GS_MOMENT_PRESSURE_COEF, GS_MOMENT_B2, GS_MOMENT_B2_GRAD, GS_MOMENT_B2_DIV, &
        GS_MOMENT_FLUX, GS_MOMENT_FF, GS_MOMENT_FLUX_AXIS, GS_MOMENT_FVAC, &
        GS_MOMENT_FLUX_COEF
    use milca_gs_free_boundary, only: gs_fb_interface_mass
    use milca_gs_free_figures_leaves, only: gs_free_figures_vjp, gs_free_figures
    implicit none
    private
    public :: gs_free_figures_t, gs_free_figure_rows, gs_free_band_flux
    !> The band of q95 in normalised flux.
    real(dp), parameter, public :: gs_free_band(2) = [0.94_dp, 0.96_dp]

    !> The figures and their rows, except the I_p dependence of l_i.
    type :: gs_free_figures_t
        real(dp) :: values(3) = 0 !< q95, beta_p, l_i
        real(dp), allocatable :: a(:, :), b(:, :) !< (n, 3), (8 nl, 3)
        real(dp) :: c(3) = 0
        !> d y/d I_p: the caller adds its I_p rows.
        real(dp) :: current(3) = 0
    end type

contains

    subroutine gs_free_figure_rows(state, law, psi, plasma_cell, psi_axis, psi_bound, &
            sigma, ga, gb, f_vac, r_axis, r_row, current, tolerance, figures, status, &
            leibniz)
        type(gs_state_t), intent(in) :: state
        type(gs_profile_law_t), intent(in) :: law
        real(dp), intent(in) :: psi(:), psi_axis, psi_bound, sigma, ga(:), gb(:), f_vac
        logical, intent(in) :: plasma_cell(:)
        real(dp), intent(in) :: r_axis, r_row(:), current, tolerance
        type(gs_free_figures_t), intent(out) :: figures
        integer, intent(out) :: status
        !> .false.: without the moving-boundary terms (negative control).
        logical, intent(in), optional :: leibniz
        real(dp), allocatable :: a_p(:), a_w(:), a_lo(:), a_hi(:), b_p(:), b_lo(:), b_hi(:)
        real(dp) :: pint, bint, flux(2), c_flux(2), delta, x(10), y(3), ybar(3), g(10)
        integer :: n, nl, m
        n = size(psi)
        nl = size(law%pp, 2)
        delta = psi_axis - psi_bound
        allocate (figures%a(n, 3), figures%b(8*nl, 3))
        call plasma_rows(state, law, psi, plasma_cell, psi_axis, psi_bound, sigma, ga, &
            gb, tolerance, pint, a_p, b_p, bint, a_w, status, leibniz)
        if (status /= 0) return
        call gs_free_band_flux(state, law, psi, plasma_cell, psi_axis, psi_bound, sigma, &
            ga, gb, f_vac, gs_free_band(1), tolerance, flux(1), a_lo, b_lo, c_flux(1), &
            status, leibniz=leibniz)
        if (status /= 0) return
        call gs_free_band_flux(state, law, psi, plasma_cell, psi_axis, psi_bound, sigma, &
            ga, gb, f_vac, gs_free_band(2), tolerance, flux(2), a_hi, b_hi, c_flux(2), &
            status, leibniz=leibniz)
        if (status /= 0) return
        x = [pint, bint, flux(1), flux(2), gs_free_band(1), gs_free_band(2), delta, &
            r_axis, current, 4.0e-7_dp*acos(-1.0_dp)]
        call gs_free_figures(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), &
            y(1), y(2), y(3))
        figures%values = y
        ! Each figure's partials from the generated VJP, chained onto the rows
        ! of its arguments (the band ends and mu0 are constants).
        do m = 1, 3
            ybar = 0
            ybar(m) = 1
            call gs_free_figures_vjp(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), &
                x(9), x(10), ybar(1), ybar(2), ybar(3), g(1), g(2), g(3), g(4), g(5), &
                g(6), g(7), g(8), g(9), g(10))
            figures%a(:, m) = g(1)*a_p + g(2)*a_w + g(3)*a_lo + g(4)*a_hi &
                + g(7)*(ga - gb) + g(8)*r_row
            figures%b(:, m) = g(1)*b_p + g(3)*b_lo + g(4)*b_hi
            figures%current(m) = g(9)
            figures%c(m) = g(3)*c_flux(1) + g(4)*c_flux(2)
        end do
        status = 1
        if (all(ieee_is_finite(figures%a)) .and. all(ieee_is_finite(figures%b)) .and. &
            all(ieee_is_finite(figures%values))) status = 0
    end subroutine gs_free_figure_rows

    subroutine plasma_rows(state, law, psi, plasma_cell, psi_axis, psi_bound, sigma, &
            ga, gb, tolerance, pint, a_p, b_p, bint, a_w, status, leibniz)
        ! P, W and their rows over s < 1.
        type(gs_state_t), intent(in) :: state
        type(gs_profile_law_t), intent(in) :: law
        real(dp), intent(in) :: psi(:), psi_axis, psi_bound, sigma, ga(:), gb(:), tolerance
        logical, intent(in) :: plasma_cell(:)
        real(dp), intent(out) :: pint, bint
        real(dp), allocatable, intent(out) :: a_p(:), b_p(:), a_w(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: leibniz
        type(gs_moment_spec_t) :: spec
        real(dp), allocatable :: cell_psi(:, :), values(:, :, :), rows(:), divergence(:, :, :)
        real(dp) :: controls(10)
        logical, allocatable :: cut(:)
        real(dp) :: axis_sum, pp_sum
        integer :: ndof, ne, nl, k, e
        ndof = size(state%triangles, 1)
        ne = size(state%triangles, 2)
        nl = size(law%pp, 2)
        spec%law = law
        spec%delta = psi_axis - psi_bound
        spec%shift = 0
        spec%sigma = sigma
        spec%f_vac = 1
        allocate (spec%kinds(2, 5 + 4*nl))
        spec%kinds(:, 1:5) = reshape([GS_MOMENT_PRESSURE, 0, GS_MOMENT_PP, 0, &
            GS_MOMENT_PRESSURE_AXIS, 0, GS_MOMENT_B2, 0, GS_MOMENT_B2_GRAD, 0], [2, 5])
        do k = 1, 4*nl
            spec%kinds(:, 5 + k) = [GS_MOMENT_PRESSURE_COEF, k]
        end do
        allocate (cell_psi(ndof, ne), values(ndof, size(spec%kinds, 2), ne))
        do e = 1, ne
            cell_psi(:, e) = psi(state%triangles(:, e)) - psi_bound
        end do
        call gs_cut_moments(state, spec, plasma_cell, cell_psi, tolerance, values, status)
        if (status /= 0) return
        pint = sum(values(:, 1, :))
        bint = sum(values(:, 4, :))
        pp_sum = sum(values(:, 2, :))
        axis_sum = sum(values(:, 3, :))
        ! p depends on psi, psi_a and psi_b only through psi - psi_b and
        ! psi_a - psi_b, so the three rows sum to zero.
        a_p = gather(state, values(:, 2, :)) + axis_sum*ga - (axis_sum + pp_sum)*gb
        allocate (b_p(8*nl))
        b_p = 0
        do k = 1, 4*nl
            b_p(k) = sum(values(:, 5 + k, :))
        end do
        ! The divergence moment only in the cells the boundary cuts: over a
        ! whole cell it is the edge flux and cancels to rounding.
        allocate (cut(ne))
        do e = 1, ne
            cut(e) = plasma_cell(e)
            if (.not. cut(e)) cycle
            call triangle_bernstein_controls(cell_psi(:, e), controls(:ndof))
            cut(e) = minval(controls(:ndof)) < 0 .and. maxval(controls(:ndof)) > 0
        end do
        deallocate (spec%kinds)
        allocate (spec%kinds(2, 1))
        spec%kinds(:, 1) = [GS_MOMENT_B2_DIV, 0]
        allocate (divergence(ndof, 1, ne))
        call gs_cut_moments(state, spec, cut, cell_psi, tolerance, divergence, status)
        if (status /= 0) return
        call contour_gradient(state, psi, cut, psi_bound, sigma, divergence(:, 1, :), &
            rows, status)
        if (status /= 0) return
        if (present(leibniz)) then
            if (.not. leibniz) rows = 0
        end if
        a_w = gather(state, values(:, 5, :)) + rows - sum(rows)*gb
    end subroutine plasma_rows

    subroutine gs_free_band_flux(state, law, psi, plasma_cell, psi_axis, psi_bound, &
            sigma, ga, gb, f_vac, level, tolerance, flux, a, b, c, status, slope, leibniz)
        !! Phi(level) = int F/R dA over s < level in the plasma cells and its
        !! rows: d Phi = a . d psi + b . d lambda + c d f_vac; slope = d Phi/d c
        !! at fixed psi for the level flux c, so that q = slope/(2 pi).
        type(gs_state_t), intent(in) :: state
        type(gs_profile_law_t), intent(in) :: law
        real(dp), intent(in) :: psi(:), psi_axis, psi_bound, sigma, ga(:), gb(:), f_vac
        real(dp), intent(in) :: level, tolerance
        logical, intent(in) :: plasma_cell(:)
        real(dp), intent(out) :: flux, c
        real(dp), allocatable, intent(out) :: a(:), b(:)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: slope
        logical, intent(in), optional :: leibniz
        type(gs_moment_spec_t) :: spec
        real(dp), allocatable :: cell_psi(:, :), values(:, :, :), contour(:), basis(:)
        real(dp), allocatable :: integral(:)
        real(dp) :: level_flux, axis_sum, ff_sum, f_level, mass(10, 10), dropped, controls(10)
        integer :: ndof, ne, nl, k, e, stat
        ndof = size(state%triangles, 1)
        ne = size(state%triangles, 2)
        nl = size(law%pp, 2)
        spec%law = law
        spec%delta = psi_axis - psi_bound
        spec%shift = (1 - level)*spec%delta
        spec%sigma = sigma
        spec%f_vac = f_vac
        level_flux = psi_axis - level*spec%delta
        allocate (spec%kinds(2, 4 + 4*nl))
        spec%kinds(:, 1:4) = reshape([GS_MOMENT_FLUX, 0, GS_MOMENT_FF, 0, &
            GS_MOMENT_FLUX_AXIS, 0, GS_MOMENT_FVAC, 0], [2, 4])
        do k = 1, 4*nl
            spec%kinds(:, 4 + k) = [GS_MOMENT_FLUX_COEF, k]
        end do
        allocate (cell_psi(ndof, ne), values(ndof, size(spec%kinds, 2), ne))
        do e = 1, ne
            cell_psi(:, e) = psi(state%triangles(:, e)) - level_flux
        end do
        call gs_cut_moments(state, spec, plasma_cell, cell_psi, tolerance, values, status)
        if (status /= 0) return
        flux = sum(values(:, 1, :))
        ff_sum = sum(values(:, 2, :))
        axis_sum = sum(values(:, 3, :))
        c = sum(values(:, 4, :))
        allocate (b(8*nl))
        b = 0
        do k = 1, 4*nl
            b(4*nl + k) = sum(values(:, 4 + k, :))
        end do
        ! The level moves with d c = (1 - level) d psi_a + level d psi_b; on it
        ! F is F(level).
        allocate (basis(4*nl), integral(4*nl))
        call gs_law_basis(law%knots, level, basis, integral)
        f_level = sign(sqrt(f_vac**2 + 2*spec%delta*dot_product(reshape(law%ff, &
            [4*nl]), integral)), f_vac)
        allocate (contour(size(psi)))
        contour = 0
        status = 1
        do e = 1, ne
            if (.not. plasma_cell(e)) cycle
            call triangle_bernstein_controls(cell_psi(:, e), controls(:ndof))
            if (minval(controls(:ndof)) >= 0 .or. maxval(controls(:ndof)) <= 0) cycle
            call gs_fb_interface_mass(state%points(:, state%triangles(:, e)), &
                .not. state%curved_cell(e), cell_psi(:, e), 1.0_dp, 0.0_dp, f_level, &
                sigma, mass(:ndof, :ndof), dropped, stat)
            if (stat /= 0 .or. dropped > 0) return
            contour(state%triangles(:, e)) = contour(state%triangles(:, e)) &
                + sum(mass(:ndof, :ndof), dim=2)
        end do
        a = gather(state, values(:, 2, :)) + axis_sum*ga - (axis_sum + ff_sum)*gb &
            + contour - sum(contour)*((1 - level)*ga + level*gb)
        if (present(slope)) slope = -sum(contour)
        if (present(leibniz)) then
            if (.not. leibniz) a = a - contour + sum(contour)*((1 - level)*ga + level*gb)
        end if
        status = 0
    end subroutine gs_free_band_flux

    subroutine contour_gradient(state, psi, plasma_cell, level_flux, sigma, divergence, &
            rows, status)
        ! sign oint_{psi = c} 2 pi |grad psi| v_i/R dl per node, from the cut
        ! cells: the divergence moment plus the cell-edge flux inside.
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: psi(:), level_flux, sigma, divergence(:, :)
        logical, intent(in) :: plasma_cell(:)
        real(dp), allocatable, intent(out) :: rows(:)
        integer, intent(out) :: status
        integer, parameter :: order = 16
        real(dp), parameter :: verts(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
            0.0_dp, 1.0_dp], [2, 3])
        real(dp) :: local(10), controls(10), samples(4), roots(3), cuts(5), nodes(order)
        real(dp) :: weights(order), p(2), q(2), xi(2), x(2), det, shp(10), gr(2, 10)
        real(dp) :: hs(2, 2, 10), ref(2, 10), tangent(2), g(2), mid, edge(10), t
        integer :: ndof, e, k, j, nr, nc, a, i, stat
        ndof = size(state%triangles, 1)
        allocate (rows(size(psi)))
        rows = 0
        status = 1
        call gauss_legendre_ab(order, 0.0_dp, 1.0_dp, nodes, weights)
        do e = 1, size(state%triangles, 2)
            if (.not. plasma_cell(e)) cycle
            local(:ndof) = sigma*(psi(state%triangles(:, e)) - level_flux)
            call triangle_bernstein_controls(local(:ndof), controls(:ndof))
            if (minval(controls(:ndof)) >= 0 .or. maxval(controls(:ndof)) <= 0) cycle
            edge = 0
            do k = 1, 3
                p = verts(:, k)
                q = verts(:, mod(k, 3) + 1)
                do j = 1, 4
                    call triangle_basis_jet(p + (q - p)*real(j - 1, dp)/3, shp(:ndof), &
                        gr(:, :ndof))
                    samples(j) = dot_product(shp(:ndof), local(:ndof))
                end do
                call cubic_segment_roots(samples, 0.0_dp, roots, nr)
                cuts(1) = 0
                cuts(2:1 + nr) = roots(:nr)
                cuts(2 + nr) = 1
                nc = 2 + nr
                do j = 1, nc - 1
                    if (cuts(j + 1) <= cuts(j)) cycle
                    mid = (cuts(j) + cuts(j + 1))/2
                    call triangle_basis_jet(p + (q - p)*mid, shp(:ndof), gr(:, :ndof))
                    if (dot_product(shp(:ndof), local(:ndof)) <= 0) cycle
                    do a = 1, order
                        t = cuts(j) + (cuts(j + 1) - cuts(j))*nodes(a)
                        xi = p + (q - p)*t
                        call triangle_basis_jet(xi, shp(:ndof), ref(:, :ndof))
                        call gs_cell_data(state, e, xi, x, det, shp(:ndof), gr(:, :ndof), &
                            hs(:, :, :ndof), stat)
                        if (stat /= 0) return
                        tangent = matmul(state%points(:, state%triangles(:, e)), &
                            matmul(transpose(ref(:, :ndof)), q - p))
                        g = matmul(gr(:, :ndof), psi(state%triangles(:, e)))
                        ! Outward normal times dl of a counter-clockwise cell.
                        edge(:ndof) = edge(:ndof) + (cuts(j + 1) - cuts(j))*weights(a) &
                            *2*acos(-1.0_dp)/x(1)*dot_product(g, [tangent(2), &
                            -tangent(1)])*shp(:ndof)
                    end do
                end do
            end do
            ! oint_Gamma h grad psi.n = int div(h grad psi) - int_edges h grad psi.n,
            ! n outward of {sign(psi - c) > 0}, where grad psi.n = -sign |grad psi|.
            do i = 1, ndof
                rows(state%triangles(i, e)) = rows(state%triangles(i, e)) &
                    + divergence(i, e) + edge(i)
            end do
        end do
        status = 0
        if (.not. all(ieee_is_finite(rows))) status = 1
    end subroutine contour_gradient

    function gather(state, local) result(nodal)
        type(gs_state_t), intent(in) :: state
        real(dp), intent(in) :: local(:, :)
        real(dp) :: nodal(size(state%points, 2))
        integer :: e
        nodal = 0
        do e = 1, size(state%triangles, 2)
            nodal(state%triangles(:, e)) = nodal(state%triangles(:, e)) + local(:, e)
        end do
    end function gather
end module milca_gs_free_figures
