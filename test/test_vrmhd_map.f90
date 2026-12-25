program test_vrmhd_map
    ! Fields given in space, pulled back to the torus that a map takes to their domain, have there the
    ! gradients and curls that vrmhd_frame_fields turns into those in space. Fluxes keep their work.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_vrmhd_map, only: vrmhd_frame_t, vrmhd_frame, vrmhd_frame_fields, vrmhd_frame_fluxes, &
        vrmhd_frame_matrix
    use milca_vrmhd_section, only: vrmhd_section_test
    implicit none
    real(dp), parameter :: at(3) = [2.3_dp, 0.7_dp, 0.4_dp], h = 1.0e-3_dp
    type(vrmhd_frame_t) :: frame
    real(dp) :: torus(36, 1), space(36, 1), test(19), test_space(19), flux(19, 6), work, kmat(19, 45, 6), &
        before(6), after(6), slope(3, 6), x(3)
    integer :: i, j, row
    frame = vrmhd_frame(jacobian())
    call require(maxval(abs(matmul(frame%f, frame%inverse) - reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3]))) &
        < 1.0e-13_dp, 'inverse')
    call require(abs(frame%det - volume()) < 1.0e-9_dp, 'volume')

    ! On the torus: derivatives along its axes of what the fields are there
    x = image(at)
    torus = 0; space = 0
    torus(1, 1) = density(x); torus(2:4, 1) = polar(velocity(x), at(2))
    torus(5:7, 1) = covariant(at)
    space(1:4, 1) = torus(1:4, 1)
    space(5:7, 1) = polar(potential(x), at(2))
    do j = 1, 3
        before = on_torus(moved(at, j, -h)); after = on_torus(moved(at, j, h))
        slope(j, :) = (8*(after - before) - (on_torus(moved(at, j, 2*h)) - on_torus(moved(at, j, -2*h))))/(12*h)
    end do
    torus(13:15, 1) = slope(:, 1)
    do i = 1, 3
        torus(16 + 3*(i - 1):18 + 3*(i - 1), 1) = polar(slope(i, 2:4), at(2))
    end do
    torus(25:27, 1) = curl_on_torus()
    call derivatives(x, space(13:15, 1), space(16:24, 1), space(25:27, 1))
    ! J and the temperatures as further copies
    torus(8:10, 1) = torus(5:7, 1); torus(34:36, 1) = torus(25:27, 1); torus([11, 12], 1) = torus(1, 1)
    space(8:10, 1) = space(5:7, 1); space(34:36, 1) = space(25:27, 1); space([11, 12], 1) = space(1, 1)
    torus(28:30, 1) = torus(13:15, 1); torus(31:33, 1) = torus(13:15, 1)
    space(28:30, 1) = space(13:15, 1); space(31:33, 1) = space(13:15, 1)
    flux = reshape([(sin(1.7_dp*i), i=1, 19*6)], [19, 6])
    kmat = reshape([(cos(0.3_dp*i*i), i=1, 19*45*6)], [19, 45, 6])

    block
        real(dp) :: fields(36, 1), mapped(19, 6), matrix(19, 45, 6)
        fields = torus
        call vrmhd_frame_fields(frame, fields)
        print '(a, es10.2)', 'largest error of the fields in space ', maxval(abs(fields - space))
        call require(maxval(abs(fields - space)) < 1.0e-9_dp, 'fields')
        mapped = flux; matrix = kmat
        call vrmhd_frame_fluxes(frame, mapped)
        call vrmhd_frame_matrix(frame, matrix)
        do row = 1, 6
            call vrmhd_section_test(row, torus(:, 1), test)
            call vrmhd_section_test(row, space(:, 1), test_space)
            work = frame%det*dot_product(test_space, flux(:, row))
            call require(abs(dot_product(test, mapped(:, row)) - work) < 1.0e-8_dp, 'work of the fluxes')
            work = frame%det*dot_product(test_space, matmul(kmat(:, :33, row), space(:33, 1)))
            call require(abs(dot_product(test, matmul(matrix(:, :33, row), torus(:33, 1))) - work) &
                < 1.0e-7_dp, 'matrix')
        end do
    end block
contains
    subroutine require(ok, message)
        logical, intent(in) :: ok
        character(*), intent(in) :: message
        if (.not. ok) error stop message
    end subroutine

    pure function image(p) result(x)
        ! Cartesian position of the image of the point p = (R, phi, Z) of the torus
        real(dp), intent(in) :: p(3)
        real(dp) :: x(3), r
        r = p(1) + 0.2_dp*p(3)*cos(p(2)) + 0.1_dp*p(1)*p(3)
        x = [r*cos(p(2)), r*sin(p(2)), 1.3_dp*p(3) - 0.3_dp*p(1)*sin(p(2)) + 0.05_dp*p(1)**2]
    end function

    pure function moved(p, j, step) result(q)
        ! p after the length step along the axis j of the torus
        real(dp), intent(in) :: p(3), step
        integer, intent(in) :: j
        real(dp) :: q(3)
        q = p; q(j) = q(j) + merge(step/p(1), step, j == 2)
    end function

    pure function polar(v, phi) result(c)
        real(dp), intent(in) :: v(3), phi
        real(dp) :: c(3)
        c = [v(1)*cos(phi) + v(2)*sin(phi), v(2)*cos(phi) - v(1)*sin(phi), v(3)]
    end function

    pure function jacobian() result(f)
        real(dp) :: f(3, 3)
        integer :: j
        do j = 1, 3
            f(:, j) = polar((8*(image(moved(at, j, h)) - image(moved(at, j, -h))) &
                - (image(moved(at, j, 2*h)) - image(moved(at, j, -2*h))))/(12*h), at(2))
        end do
    end function

    pure real(dp) function volume()
        real(dp) :: f(3, 3)
        f = jacobian()
        volume = f(1, 1)*(f(2, 2)*f(3, 3) - f(2, 3)*f(3, 2)) - f(1, 2)*(f(2, 1)*f(3, 3) - f(2, 3)*f(3, 1)) &
            + f(1, 3)*(f(2, 1)*f(3, 2) - f(2, 2)*f(3, 1))
    end function

    pure real(dp) function density(x)
        real(dp), intent(in) :: x(3)
        density = sin(x(1))*x(2) + x(3)**2
    end function

    pure function velocity(x) result(v)
        real(dp), intent(in) :: x(3)
        real(dp) :: v(3)
        v = [x(1)*x(2), cos(x(3)), x(1)**2 - x(2)*x(3)]
    end function

    pure function potential(x) result(a)
        real(dp), intent(in) :: x(3)
        real(dp) :: a(3)
        a = [x(2)**2*x(3), sin(x(1)), x(1)*x(2)]
    end function

    pure subroutine derivatives(x, slope, v, b)
        ! By hand, in the frame at the angle of the point: grad density, d_j v_i in columns j, curl potential
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: slope(3), v(9), b(3)
        real(dp) :: g(3, 3)
        integer :: i
        slope = polar([cos(x(1))*x(2), sin(x(1)), 2*x(3)], at(2))
        g = reshape([x(2), 0.0_dp, 2*x(1), x(1), 0.0_dp, -x(3), 0.0_dp, -sin(x(3)), -x(2)], [3, 3])
        do i = 1, 3
            g(:, i) = polar(g(:, i), at(2))
        end do
        do i = 1, 3
            g(i, :) = polar(g(i, :), at(2))
        end do
        v = reshape(g, [9])
        b = polar([x(1), x(2)**2 - x(2), cos(x(1)) - 2*x(2)*x(3)], at(2))
    end subroutine

    pure function covariant(p) result(a)
        ! Components on the torus of A . dx
        real(dp), intent(in) :: p(3)
        real(dp) :: a(3)
        integer :: j
        do j = 1, 3
            a(j) = dot_product(potential(image(p)), (8*(image(moved(p, j, h)) - image(moved(p, j, -h))) &
                - (image(moved(p, j, 2*h)) - image(moved(p, j, -2*h))))/(12*h))
        end do
    end function

    pure function on_torus(p) result(values)
        real(dp), intent(in) :: p(3)
        real(dp) :: values(6)
        values = 0
        values(1) = density(image(p)); values(2:4) = velocity(image(p))
    end function

    pure function curl_on_torus() result(b)
        ! ((d_phi A_Z)/R - d_Z A_phi, d_Z A_R - d_R A_Z, (d_R (R A_phi) - d_phi A_R)/R)
        real(dp) :: b(3), d(3, 3), up(3), down(3)
        integer :: j, k
        real(dp), parameter :: factor(2) = [8.0_dp, -1.0_dp]
        d = 0
        do j = 1, 3
            do k = 1, 2
                up = weighted(moved(at, j, k*h)); down = weighted(moved(at, j, -k*h))
                d(:, j) = d(:, j) + factor(k)*(up - down)/(12*h)
            end do
        end do
        b = [d(3, 2) - d(2, 3)/at(1), d(1, 3) - d(3, 1), d(2, 1)/at(1) - d(1, 2)]
    end function

    pure function weighted(p) result(a)
        real(dp), intent(in) :: p(3)
        real(dp) :: a(3)
        a = covariant(p)*[1.0_dp, p(1), 1.0_dp]
    end function
end program test_vrmhd_map
