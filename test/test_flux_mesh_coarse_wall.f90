program test_flux_mesh_coarse_wall
    !! Outer rings coarsened to nth_wall edges: every triangle positively
    !! oriented, every edge shared by two triangles or on the outer ring,
    !! the boundary has nth_wall edges, the area matches the ellipse to the
    !! P2 boundary error, and the locator finds points spread over the disk.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_mhd_mesh, only: flux_mesh_t, flux_mesh_build, flux_mesh_geometry, &
        flux_mesh_locate
    use fortnum_quadrature, only: gauss_legendre_ab
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    type(flux_mesh_t) :: coarse, fine
    real(dp) :: rings(10), x(2), y(2), jac(2, 2), xi, eta, u, th, a_coarse, a_fine
    integer :: status, t, i, j, k, misses, wall_edges, open_edges
    integer, allocatable :: edges(:, :)
    logical :: ok
    rings = [(real(i, dp)/10, i=1, 10)]
    call flux_mesh_build(rings, 8, 128, 2, disk, fine, status)
    if (status /= 0) error stop 'fine mesh'
    call flux_mesh_build(rings, 8, 128, 2, disk, coarse, status, nth_wall=16)
    if (status /= 0) error stop 'coarse mesh'
    print '(a,10i5)', 'edges per ring ', coarse%nth
    ok = coarse%nth(10) == 16 .and. fine%nth(10) > 16
    do j = 2, 10
        ok = ok .and. (coarse%nth(j) == coarse%nth(j - 1) .or. &
            coarse%nth(j) == 2*coarse%nth(j - 1) .or. 2*coarse%nth(j) == coarse%nth(j - 1))
    end do
    ! Orientation and area.
    a_coarse = area(coarse, ok); a_fine = area(fine, ok)
    print '(a,2es20.12)', 'area coarse, fine ', a_coarse, a_fine
    ok = ok .and. abs(a_coarse - pi*0.2_dp) < 1.0e-3_dp*pi*0.2_dp
    ok = ok .and. abs(a_fine - pi*0.2_dp) < 1.0e-6_dp*pi*0.2_dp
    ! Conformity: count how often each vertex pair occurs as an edge.
    associate (tri => coarse%mm%topology%triangles)
        allocate (edges(2, 3*size(tri, 2)))
        k = 0
        do t = 1, size(tri, 2)
            do i = 1, 3
                k = k + 1
                edges(:, k) = [minval([tri(i, t), tri(mod(i, 3) + 1, t)]), &
                    maxval([tri(i, t), tri(mod(i, 3) + 1, t)])]
            end do
        end do
    end associate
    open_edges = 0; wall_edges = 0
    do k = 1, size(edges, 2)
        j = count(edges(1, :) == edges(1, k) .and. edges(2, :) == edges(2, k))
        if (j == 1) then
            open_edges = open_edges + 1
            if (all(edges(:, k) >= coarse%vfirst(10))) wall_edges = wall_edges + 1
        end if
        ok = ok .and. j <= 2
    end do
    print '(a,2i6)', 'single edges, of them on the wall ', open_edges, wall_edges
    ok = ok .and. open_edges == 16 .and. wall_edges == 16
    ! Locator on a polar grid of points.
    misses = 0
    do i = 1, 40
        do j = 0, 63
            u = (i - 0.5_dp)/40; th = 2*pi*j/64 + 0.013_dp
            call disk(u, th, x)
            call flux_mesh_locate(coarse, x, u, th, t, xi, eta, status)
            if (status /= 0) then
                misses = misses + 1
                cycle
            end if
            call flux_mesh_geometry(coarse, t, xi, eta, y, jac)
            if (norm2(y - x) > 1.0e-10_dp) misses = misses + 1
        end do
    end do
    print '(a,i0)', 'locator misses ', misses
    ok = ok .and. misses == 0
    if (.not. ok) error stop 'coarse wall mesh'
    print '(a)', 'PASS: coarse wall mesh'
contains
    subroutine disk(u, theta, x)
        real(dp), intent(in) :: u, theta
        real(dp), intent(out) :: x(2)
        x = [3.0_dp + 0.5_dp*u*cos(theta), 0.4_dp*u*sin(theta)]
    end subroutine
    function area(fm, ok) result(a)
        type(flux_mesh_t), intent(in) :: fm
        logical, intent(inout) :: ok
        real(dp) :: a, xg(6), wg(6), x(2), jac(2, 2), det
        integer :: t, p, q
        call gauss_legendre_ab(6, 0.0_dp, 1.0_dp, xg, wg)
        a = 0
        do t = 1, fm%mm%topology%n_triangles
            do p = 1, 6
                do q = 1, 6
                    ! Collapsed Gauss rule on the reference triangle.
                    call flux_mesh_geometry(fm, t, xg(p), xg(q)*(1 - xg(p)), x, jac)
                    det = jac(1, 1)*jac(2, 2) - jac(1, 2)*jac(2, 1)
                    ok = ok .and. det > 0
                    a = a + wg(p)*wg(q)*(1 - xg(p))*det
                end do
            end do
        end do
    end function
end program
