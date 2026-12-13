!> Triangulated walls of the B1 background with the sheath energy and
!> particle flux densities on each triangle (docs/edge-background.md).
!>
!> Targets receive the parallel heat flux q of their flux tube times the
!> incidence |b.n|: the ion flux n_t c_st |b.n|, ions depositing
!> (gamma_i + phi) T_t and electrons 2 T_t each, which add up to
!> gamma n_t T_t c_st = q. Walls parallel to B (slab and cylinder sides, the
!> torus wall) receive nothing in B1. Values are taken at the triangle
!> centroid in chart coordinates.
module milca_edge_background_wall
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_background, only: b1_t, b1_tube_t, b1_position, b1_tube, &
        b1_target_tube, B1_SLAB, B1_CYLINDER, B1_OK
    use milca_edge_background_leaves, only: torus_field
    implicit none
    private
    public :: b1_wall_t, b1_wall

    real(dp), parameter :: pi = 4*atan(1.0_dp)
    ! Tags: slab and cylinder targets at z = -l (low) and z = +l (high), the
    ! wall parallel to B; torus limiter faces hit along -b (low) and +b (high).
    character(len=*), parameter, public :: B1_WALL_TAGS = &
        'target_low,target_high,wall'
    integer, parameter, public :: TARGET_LOW = 1, TARGET_HIGH = 2, SIDE_WALL = 3

    type :: b1_wall_t
        real(dp), allocatable :: vertex(:, :)
        integer, allocatable :: triangle(:, :), tag(:)
        ! Area [m^2], unit normal into the plasma, |b.n|, ion flux density
        ! [m^-2 s^-1] and energy flux densities [W/m^2] per triangle.
        real(dp), allocatable :: area(:), normal(:, :), incidence(:), ion_flux(:), &
            q_total(:), q_ion(:), q_electron(:)
    end type
contains

    !> Walls with n1 cells along the radial chart coordinate and n2 along the
    !> other directions.
    subroutine b1_wall(b, n1, n2, wall, status)
        type(b1_t), intent(in) :: b
        integer, intent(in) :: n1, n2
        type(b1_wall_t), intent(out) :: wall
        integer, intent(out) :: status
        real(dp), allocatable :: chart(:, :)
        integer :: ntri, nvert, m
        status = 1
        if (n1 < 1 .or. n2 < 1) return
        ! three patches of at most (m+1)^2 vertices and 2 m^2 triangles
        m = max(n1, n2)
        allocate (chart(3, 3*(m + 1)**2), wall%triangle(3, 6*m**2), wall%tag(6*m**2), &
            wall%vertex(3, 3*(m + 1)**2))
        nvert = 0
        ntri = 0
        select case (b%geometry)
        case (B1_SLAB)
            call patch([0.0_dp, 0.0_dp, -b%half_length], [b%r_wall, 0.0_dp, 0.0_dp], &
                [0.0_dp, b%height, 0.0_dp], n1, n2, TARGET_LOW)
            call patch([0.0_dp, 0.0_dp, b%half_length], [b%r_wall, 0.0_dp, 0.0_dp], &
                [0.0_dp, b%height, 0.0_dp], n1, n2, TARGET_HIGH)
            call patch([b%r_wall, 0.0_dp, -b%half_length], [0.0_dp, b%height, 0.0_dp], &
                [0.0_dp, 0.0_dp, 2*b%half_length], n2, n1, SIDE_WALL)
        case (B1_CYLINDER)
            call patch([0.0_dp, 0.0_dp, -b%half_length], [b%r_wall, 0.0_dp, 0.0_dp], &
                [0.0_dp, 2*pi, 0.0_dp], n1, n2, TARGET_LOW)
            call patch([0.0_dp, 0.0_dp, b%half_length], [b%r_wall, 0.0_dp, 0.0_dp], &
                [0.0_dp, 2*pi, 0.0_dp], n1, n2, TARGET_HIGH)
            call patch([b%r_wall, 0.0_dp, -b%half_length], [0.0_dp, 2*pi, 0.0_dp], &
                [0.0_dp, 0.0_dp, 2*b%half_length], n2, n1, SIDE_WALL)
        case default
            call patch([b%rho_lcfs, 0.0_dp, 0.0_dp], [b%r_wall - b%rho_lcfs, 0.0_dp, 0.0_dp], &
                [0.0_dp, 2*pi, 0.0_dp], n1, n2, TARGET_LOW)
            call patch([b%rho_lcfs, 0.0_dp, 2*pi], [b%r_wall - b%rho_lcfs, 0.0_dp, 0.0_dp], &
                [0.0_dp, 2*pi, 0.0_dp], n1, n2, TARGET_HIGH)
            call patch([b%r_wall, 0.0_dp, 0.0_dp], [0.0_dp, 2*pi, 0.0_dp], &
                [0.0_dp, 0.0_dp, 2*pi], n2, n2, SIDE_WALL)
        end select
        wall%vertex = wall%vertex(:, :nvert)
        wall%triangle = wall%triangle(:, :ntri)
        wall%tag = wall%tag(:ntri)
        call loads(b, chart(:, :nvert), wall, status)

    contains

        !> Chart rectangle origin + s u + t v as n_u x n_v quads, two
        !> triangles each; degenerate triangles (cylinder axis) are dropped.
        subroutine patch(origin, u, v, nu, nv, tag)
            real(dp), intent(in) :: origin(3), u(3), v(3)
            integer, intent(in) :: nu, nv, tag
            integer :: i, j, first, c(4)
            first = nvert
            do j = 0, nv
                do i = 0, nu
                    nvert = nvert + 1
                    chart(:, nvert) = origin + u*real(i, dp)/nu + v*real(j, dp)/nv
                    wall%vertex(:, nvert) = b1_position(b, chart(:, nvert))
                end do
            end do
            do j = 0, nv - 1
                do i = 0, nu - 1
                    c = first + [j*(nu + 1) + i + 1, j*(nu + 1) + i + 2, &
                        (j + 1)*(nu + 1) + i + 2, (j + 1)*(nu + 1) + i + 1]
                    call add([c(1), c(2), c(3)], tag)
                    call add([c(1), c(3), c(4)], tag)
                end do
            end do
        end subroutine patch

        subroutine add(t, tag)
            integer, intent(in) :: t(3), tag
            real(dp) :: e(3)
            e = cross(wall%vertex(:, t(2)) - wall%vertex(:, t(1)), &
                wall%vertex(:, t(3)) - wall%vertex(:, t(1)))
            if (norm2(e) <= 1e-14_dp*maxval(abs(wall%vertex(:, t)))**2) return
            ntri = ntri + 1
            wall%triangle(:, ntri) = t
            wall%tag(ntri) = tag
        end subroutine add
    end subroutine b1_wall

    !> Areas, normals into the plasma and the sheath loads of each triangle.
    subroutine loads(b, chart, wall, status)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: chart(:, :)
        type(b1_wall_t), intent(inout) :: wall
        integer, intent(out) :: status
        real(dp) :: e(3), c(3), x(3), bhat(3), inward(3), cs
        type(b1_tube_t) :: tube
        integer :: k, nt
        nt = size(wall%tag)
        allocate (wall%area(nt), wall%normal(3, nt), wall%incidence(nt), &
            wall%ion_flux(nt), wall%q_total(nt), wall%q_ion(nt), wall%q_electron(nt))
        wall%ion_flux = 0
        wall%q_total = 0
        wall%q_ion = 0
        wall%q_electron = 0
        status = B1_OK
        do k = 1, nt
            associate (t => wall%triangle(:, k))
                e = cross(wall%vertex(:, t(2)) - wall%vertex(:, t(1)), &
                    wall%vertex(:, t(3)) - wall%vertex(:, t(1)))
                c = sum(chart(:, t), dim=2)/3
                x = sum(wall%vertex(:, t), dim=2)/3
            end associate
            wall%area(k) = norm2(e)/2
            e = e/norm2(e)
            inward = into_plasma(b, wall%tag(k), c, x)
            if (dot_product(e, inward) < 0) e = -e
            wall%normal(:, k) = e
            bhat = unit_field(b, c)
            wall%incidence(k) = abs(dot_product(bhat, e))
            if (wall%tag(k) == SIDE_WALL) cycle
            if (b%geometry == B1_SLAB .or. b%geometry == B1_CYLINDER) then
                call b1_tube(b, c(1) - b%rho_lcfs, b%half_length, tube, status)
            else
                call b1_target_tube(b, c(1), c(2), merge(1, -1, wall%tag(k) == TARGET_HIGH), &
                    tube, status)
            end if
            if (status /= B1_OK) return
            cs = sqrt(2*tube%t_t/b%m_i)
            wall%ion_flux(k) = tube%n_t*cs*wall%incidence(k)
            wall%q_ion(k) = wall%ion_flux(k)*(b%gamma_i + b%phi_sheath)*tube%t_t
            wall%q_electron(k) = wall%ion_flux(k)*2*tube%t_t
            wall%q_total(k) = tube%q*wall%incidence(k)
        end do
    end subroutine loads

    !> Direction from the wall into the plasma at chart point c, position x.
    function into_plasma(b, tag, c, x) result(d)
        type(b1_t), intent(in) :: b
        integer, intent(in) :: tag
        real(dp), intent(in) :: c(3), x(3)
        real(dp) :: d(3)
        select case (tag)
        case (TARGET_LOW)
            d = unit_field(b, c)
        case (TARGET_HIGH)
            d = -unit_field(b, c)
        case default
            if (b%geometry == B1_SLAB) then
                d = [-1.0_dp, 0.0_dp, 0.0_dp]
            else if (b%geometry == B1_CYLINDER) then
                d = -[x(1), x(2), 0.0_dp]
            else
                d = b1_position(b, [0.0_dp, c(2), c(3)]) - x
            end if
        end select
    end function into_plasma

    function unit_field(b, c) result(bhat)
        type(b1_t), intent(in) :: b
        real(dp), intent(in) :: c(3)
        real(dp) :: bhat(3), x(3)
        if (b%geometry == B1_SLAB .or. b%geometry == B1_CYLINDER) then
            bhat = [0.0_dp, 0.0_dp, 1.0_dp]
            return
        end if
        call torus_field(c(1), c(2), c(3), b%r0, b%b0, b%qs, x(1), x(2), x(3), &
            bhat(1), bhat(2), bhat(3))
        bhat = bhat/norm2(bhat)
    end function unit_field

    pure function cross(a, c) result(d)
        real(dp), intent(in) :: a(3), c(3)
        real(dp) :: d(3)
        d = [a(2)*c(3) - a(3)*c(2), a(3)*c(1) - a(1)*c(3), a(1)*c(2) - a(2)*c(1)]
    end function cross
end module milca_edge_background_wall
