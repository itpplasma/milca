module milca_vrmhd_fourier
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_gs_symmetry, only: gs_symmetry_t, GS_ROTATION, GS_SCREW
    use milca_vrmhd_parameters, only: vrmhd_parameters_t
    use milca_vrmhd_point, only: vrmhd_point, vrmhd_point_matrix
    use milca_vrmhd_section, only: vrmhd_section_t, vrmhd_section_build, &
        vrmhd_section_basis, vrmhd_section_residual, vrmhd_section_test, vrmhd_section_gauge_basis
    use milca_vrmhd_section_leaves, only: vrmhd_orbit_grad_rotation, &
        vrmhd_orbit_grad_screw, vrmhd_orbit_velocity_rotation, &
        vrmhd_orbit_velocity_screw, vrmhd_orbit_curl_rotation, &
        vrmhd_orbit_curl_screw
    use fortfem_meridian_curved_mesh, only: meridian_mesh_t
    use fortfem_meridian_feec_n, only: meridian_qgrad
    use milca_nonnested_mapped, only: nn_map_t, nn_map_jet
    use milca_vrmhd_map, only: vrmhd_frame_t, vrmhd_frame
    use milca_shift_invert, only: shift_invert_spectrum
    use fortsparse, only: csc_t, csc_from_triplet, fortsparse_status_t, status_ok
    implicit none
    private
    ! Harmonic block b holds the section layout once for n = 0 and twice,
    ! cos(kappa t) then sin(kappa t), otherwise; kappa = n/orbit_scale.
    type, public :: vrmhd_fourier_t
        type(vrmhd_section_t) :: section
        real(dp) :: orbit_scale = 1
        integer :: ndof = 0
        integer, allocatable :: harmonic(:), offset(:), copies(:)
        logical, allocatable :: fixed(:)
        !> Set by vrmhd_fourier_map for a domain that is the image of the torus: at each angle,
        !> quadrature point and triangle
        type(vrmhd_frame_t), allocatable :: frame(:, :, :)
        !> Equal parts of the orbit that repeat the shape, 0 for the same shape at each angle
        integer :: periods = 0
    end type
    public :: vrmhd_fourier_map, vrmhd_fourier_angles, vrmhd_fourier_resolved
    public :: vrmhd_fourier_build, vrmhd_fourier_data, vrmhd_fourier_residual
    public :: vrmhd_fourier_jacobian, vrmhd_fourier_wavenumber, vrmhd_fourier_spectrum, vrmhd_fourier_gauge
contains
    subroutine vrmhd_fourier_build(mm, symmetry, degree, harmonics, orbit_scale, &
            op, status, scalar_degree, velocity_degree, coordinate_coframe)
        type(meridian_mesh_t), intent(in) :: mm
        type(gs_symmetry_t), intent(in) :: symmetry
        integer, intent(in) :: degree, harmonics(:)
        real(dp), intent(in) :: orbit_scale
        type(vrmhd_fourier_t), intent(out) :: op
        integer, intent(out) :: status
        integer, intent(in), optional :: scalar_degree, velocity_degree
        logical, intent(in), optional :: coordinate_coframe
        logical :: closed
        integer :: b, c, ns, nh
        status = 2
        nh = size(harmonics)
        if (nh < 1 .or. any(harmonics < 0) .or. orbit_scale <= 0) return
        do b = 2, nh
            if (any(harmonics(:b - 1) == harmonics(b))) return
        end do
        ! The rotation angle is 2 pi periodic; other scales change the measure.
        if (symmetry%kind == GS_ROTATION .and. abs(orbit_scale - 1) > 0) return
        closed = .false.
        if (present(coordinate_coframe)) closed = coordinate_coframe
        ! Nonzero twist requires closed coordinate forms for Fourier gradients.
        if (symmetry%kind == GS_SCREW .and. abs(symmetry%k) > 0 &
            .and. any(harmonics /= 0) .and. .not. closed) return
        call vrmhd_section_build(mm, symmetry, degree, 1, op%section, status, &
            scalar_degree=scalar_degree, velocity_degree=velocity_degree, &
            coordinate_coframe=closed)
        if (status /= 0) return
        ns = op%section%ndof
        op%orbit_scale = orbit_scale
        allocate (op%harmonic(nh), op%offset(nh), op%copies(nh))
        op%harmonic = harmonics
        op%copies = merge(1, 2, harmonics == 0)
        op%ndof = 0
        do b = 1, nh
            op%offset(b) = op%ndof
            op%ndof = op%ndof + op%copies(b)*ns
        end do
        allocate (op%fixed(op%ndof))
        do b = 1, nh
            do c = 1, op%copies(b)
                op%fixed(op%offset(b) + (c - 1)*ns + 1: &
                    op%offset(b) + c*ns) = op%section%fixed
            end do
        end do
    end subroutine

    subroutine vrmhd_fourier_map(op, map, angles, status)
        !! Moves the domain of op, a torus, to its image under map, built on op%section%fs. angles: points
        !! on the orbit of vrmhd_fourier_nonlinear_residual.
        type(vrmhd_fourier_t), intent(inout) :: op
        type(nn_map_t), intent(in) :: map
        integer, intent(in) :: angles
        integer, intent(out) :: status
        real(dp) :: x(2), y(2), weight, f(3, 3), det, val(op%section%fs%nl0), grad(2, op%section%fs%nl0)
        integer :: t, q, a
        status = 2
        if (op%section%symmetry%kind /= GS_ROTATION) return
        associate (fs => op%section%fs)
            allocate (op%frame(angles, fs%nq, fs%mm%topology%n_triangles))
            do t = 1, size(op%frame, 3)
                do q = 1, fs%nq
                    call meridian_qgrad(fs, t, q, x, weight, val, grad, status)
                    if (status /= 0) return
                    do a = 1, angles
                        call nn_map_jet(map, fs%sp(0)%dof(:, t), val, grad, x, &
                            2*acos(-1.0_dp)*(a - 1)/angles, y, f, det)
                        status = merge(0, 3, det > 0)
                        if (status /= 0) return
                        op%frame(a, q, t) = vrmhd_frame(f)
                    end do
                end do
            end do
        end associate
        op%periods = shape_periods(op)
    end subroutine

    pure integer function shape_periods(op) result(periods)
        ! Greatest common divisor of the harmonics around the orbit in the frames, without those small
        ! against the largest one. It selects blocks of the preconditioner alone.
        type(vrmhd_fourier_t), intent(in) :: op
        complex(dp) :: amplitude(3, 3)
        real(dp) :: largest((size(op%frame, 1) - 1)/2)
        integer :: n, a, q, t, k, rest
        largest = 0
        do n = 1, size(largest)
            do t = 1, size(op%frame, 3)
                do q = 1, size(op%frame, 2)
                    amplitude = 0
                    do a = 1, size(op%frame, 1)
                        amplitude = amplitude + op%frame(a, q, t)%f*exp(cmplx(0.0_dp, &
                            2*acos(-1.0_dp)*n*(a - 1)/size(op%frame, 1), dp))
                    end do
                    largest(n) = max(largest(n), maxval(abs(amplitude))/size(op%frame, 1))
                end do
            end do
        end do
        periods = 0
        if (.not. maxval(largest) > 1.0e-10_dp) return
        do n = 1, size(largest)
            if (largest(n) <= 1.0e-3_dp*maxval(largest)) cycle
            k = n
            do while (k > 0)
                rest = mod(periods, k); periods = k; k = rest
            end do
        end do
    end function

    pure integer function vrmhd_fourier_angles(op) result(angles)
        !! Fewest equidistant points on the orbit that average a product of four harmonics exactly.
        !! They need not lie in one period of the harmonics: 9 points on the circle are 9 different
        !! phases of the harmonics 4 and 8.
        type(vrmhd_fourier_t), intent(in) :: op
        angles = 1
        do while (.not. vrmhd_fourier_resolved(op, angles))
            angles = angles + 1
        end do
    end function

    pure logical function vrmhd_fourier_resolved(op, angles) result(resolved)
        !! Whether this many points average a product of four harmonics exactly. The harmonics of the
        !! product, multiples of the common divisor, must not vanish on the points.
        type(vrmhd_fourier_t), intent(in) :: op
        integer, intent(in) :: angles
        integer :: d, k
        d = maxval(op%harmonic)
        resolved = d == 0
        if (resolved) return
        do while (any(mod(op%harmonic, d) /= 0))
            d = d - 1
        end do
        resolved = all([(mod(k, angles) /= 0, k=d, 4*maxval(op%harmonic), d)])
        ! The shape of a mapped torus has harmonics of its own.
        if (allocated(op%frame)) resolved = resolved .and. angles > 4*maxval(op%harmonic)
    end function

    pure real(dp) function vrmhd_fourier_wavenumber(op, b) result(kappa)
        type(vrmhd_fourier_t), intent(in) :: op
        integer, intent(in) :: b
        kappa = op%harmonic(b)/op%orbit_scale
    end function

    ! Section data (basis) and the orbit-derivative data per unit kappa.
    subroutine vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, status)
        type(vrmhd_fourier_t), intent(in) :: op
        integer, intent(in) :: t, q
        real(dp), intent(out) :: x(2), weight
        real(dp), intent(out) :: basis(36, op%section%nlocal)
        real(dp), intent(out) :: orbit(36, op%section%nlocal)
        integer, intent(out) :: status
        real(dp) :: k
        integer :: i
        call vrmhd_section_basis(op%section, t, q, x, weight, basis, status)
        if (status /= 0) return
        k = op%section%symmetry%k
        orbit = 0
        do i = 1, op%section%nlocal
            if (op%section%symmetry%kind == GS_ROTATION) then
                call vrmhd_orbit_grad_rotation(x(1), x(2), k, basis(1, i), &
                    orbit(13, i), orbit(14, i), orbit(15, i))
                call vrmhd_orbit_grad_rotation(x(1), x(2), k, basis(11, i), &
                    orbit(28, i), orbit(29, i), orbit(30, i))
                call vrmhd_orbit_grad_rotation(x(1), x(2), k, basis(12, i), &
                    orbit(31, i), orbit(32, i), orbit(33, i))
                call vrmhd_orbit_velocity_rotation(x(1), x(2), k, basis(2, i), &
                    basis(3, i), basis(4, i), orbit(16, i), orbit(17, i), &
                    orbit(18, i), orbit(19, i), orbit(20, i), orbit(21, i), &
                    orbit(22, i), orbit(23, i), orbit(24, i))
                call vrmhd_orbit_curl_rotation(x(1), x(2), k, basis(5, i), &
                    basis(6, i), basis(7, i), orbit(25, i), orbit(26, i), orbit(27, i))
                call vrmhd_orbit_curl_rotation(x(1), x(2), k, basis(8, i), &
                    basis(9, i), basis(10, i), orbit(34, i), orbit(35, i), &
                    orbit(36, i))
            else
                call vrmhd_orbit_grad_screw(x(1), x(2), k, basis(1, i), &
                    orbit(13, i), orbit(14, i), orbit(15, i))
                call vrmhd_orbit_grad_screw(x(1), x(2), k, basis(11, i), &
                    orbit(28, i), orbit(29, i), orbit(30, i))
                call vrmhd_orbit_grad_screw(x(1), x(2), k, basis(12, i), &
                    orbit(31, i), orbit(32, i), orbit(33, i))
                call vrmhd_orbit_velocity_screw(x(1), x(2), k, basis(2, i), &
                    basis(3, i), basis(4, i), orbit(16, i), orbit(17, i), &
                    orbit(18, i), orbit(19, i), orbit(20, i), orbit(21, i), &
                    orbit(22, i), orbit(23, i), orbit(24, i))
                call vrmhd_orbit_curl_screw(x(1), x(2), k, basis(5, i), &
                    basis(6, i), basis(7, i), orbit(25, i), orbit(26, i), orbit(27, i))
                call vrmhd_orbit_curl_screw(x(1), x(2), k, basis(8, i), &
                    basis(9, i), basis(10, i), orbit(34, i), orbit(35, i), &
                    orbit(36, i))
            end if
        end do
    end subroutine

    ! Linearised residual about the invariant state u0: block n = 0 carries
    ! the section residual R(u0) and its JVP; n > 0 blocks carry only the JVP.
    subroutine vrmhd_fourier_residual(op, p, u0, ud0, du, dud, source, r, jv, status)
        type(vrmhd_fourier_t), intent(in) :: op
        type(vrmhd_parameters_t), intent(in) :: p
        real(dp), intent(in) :: u0(op%section%ndof), ud0(op%section%ndof)
        real(dp), intent(in) :: du(op%ndof), dud(op%ndof)
        real(dp), intent(in) :: source(6, op%section%fs%nq, &
            op%section%fs%mm%topology%n_triangles)
        real(dp), intent(out) :: r(op%ndof), jv(op%ndof)
        integer, intent(out) :: status
        real(dp), allocatable :: r0(:), j0(:)
        integer :: b, ns, lo
        ns = op%section%ndof
        r = 0; jv = 0; status = 0
        allocate (r0(ns), j0(ns))
        do b = 1, size(op%harmonic)
            lo = op%offset(b)
            if (op%copies(b) == 1) then
                call vrmhd_section_residual(op%section, p, u0, ud0, &
                    du(lo + 1:lo + ns), dud(lo + 1:lo + ns), source, r0, j0, status)
                if (status /= 0) return
                r(lo + 1:lo + ns) = r0; jv(lo + 1:lo + ns) = j0
            else
                call harmonic_jvp(op, p, b, u0, ud0, du(lo + 1:lo + 2*ns), &
                    dud(lo + 1:lo + 2*ns), source, jv(lo + 1:lo + 2*ns), status)
                if (status /= 0) return
            end if
        end do
    end subroutine

    subroutine harmonic_jvp(op, p, b, u0, ud0, du, dud, source, jv, status)
        type(vrmhd_fourier_t), intent(in) :: op
        type(vrmhd_parameters_t), intent(in) :: p
        integer, intent(in) :: b
        real(dp), intent(in) :: u0(op%section%ndof), ud0(op%section%ndof)
        real(dp), intent(in) :: du(2*op%section%ndof), dud(2*op%section%ndof)
        real(dp), intent(in) :: source(6, op%section%fs%nq, &
            op%section%fs%mm%topology%n_triangles)
        real(dp), intent(out) :: jv(2*op%section%ndof)
        integer, intent(out) :: status
        real(dp) :: basis(36, op%section%nlocal), orbit(36, op%section%nlocal)
        real(dp) :: x(2), weight, v(36), vd(12), dc(36), ds(36), ddc(12), dds(12)
        real(dp) :: tp(19), tq(19), lr(2*op%section%nlocal), kappa, h1, h2, value
        real(dp) :: uc(op%section%nlocal), us(op%section%nlocal)
        integer :: t, q, i, st, fail, ns, nl, row
        ns = op%section%ndof; nl = op%section%nlocal
        kappa = vrmhd_fourier_wavenumber(op, b)
        jv = 0; fail = 0
        !$omp parallel do default(shared) schedule(static) &
        !$omp private(t,q,i,st,basis,orbit,x,weight,v,vd,dc,ds,ddc,dds,tp,tq, &
        !$omp lr,h1,h2,value,uc,us,row) reduction(max:fail)
        do t = 1, op%section%fs%mm%topology%n_triangles
            lr = 0
            do q = 1, op%section%fs%nq
                call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, st)
                if (st /= 0) then
                    fail = 1; cycle
                end if
                v = matmul(basis, u0(op%section%map(:, t)))
                vd = matmul(basis(:12, :), ud0(op%section%map(:, t)))
                uc = du(op%section%map(:, t)); us = du(ns + op%section%map(:, t))
                dc = matmul(basis, uc) + kappa*matmul(orbit, us)
                ds = matmul(basis, us) - kappa*matmul(orbit, uc)
                ddc = matmul(basis(:12, :), dud(op%section%map(:, t)))
                dds = matmul(basis(:12, :), dud(ns + op%section%map(:, t)))
                do i = 1, nl
                    row = op%section%row(i)
                    call vrmhd_section_test(row, basis(:, i), tp)
                    call vrmhd_section_test(row, orbit(:, i), tq)
                    call vrmhd_point(p, row, v(:33), dc(:33), vd, ddc, tp, &
                        source(:, q, t), value, h1)
                    call vrmhd_point(p, row, v(:33), ds(:33), vd, dds, &
                        -kappa*tq, source(:, q, t), value, h2)
                    lr(i) = lr(i) + 0.5_dp*weight*(h1 + h2)
                    call vrmhd_point(p, row, v(:33), dc(:33), vd, ddc, &
                        kappa*tq, source(:, q, t), value, h1)
                    call vrmhd_point(p, row, v(:33), ds(:33), vd, dds, tp, &
                        source(:, q, t), value, h2)
                    lr(nl + i) = lr(nl + i) + 0.5_dp*weight*(h1 + h2)
                end do
            end do
            do i = 1, nl
                !$omp atomic update
                jv(op%section%map(i, t)) = jv(op%section%map(i, t)) + lr(i)
                !$omp atomic update
                jv(ns + op%section%map(i, t)) = jv(ns + op%section%map(i, t)) &
                    + lr(nl + i)
            end do
        end do
        !$omp end parallel do
        status = fail
    end subroutine

    ! Sparse R_U + (M U_dot)_U + shift M, block diagonal in the harmonics.
    ! Orbit averages of cos/sin products give the factor 1/2 for n > 0.
    subroutine vrmhd_fourier_jacobian(op, p, u0, ud0, source, shift, jac, status)
        type(vrmhd_fourier_t), intent(in) :: op
        type(vrmhd_parameters_t), intent(in) :: p
        real(dp), intent(in) :: u0(op%section%ndof), ud0(op%section%ndof), shift
        real(dp), intent(in) :: source(6, op%section%fs%nq, &
            op%section%fs%mm%topology%n_triangles)
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        real(dp) :: basis(36, op%section%nlocal), orbit(36, op%section%nlocal)
        real(dp) :: x(2), weight, v(36), vd(12), kmat(19, 45, 6)
        real(dp) :: dp_(45, op%section%nlocal), dq(45, op%section%nlocal)
        real(dp) :: kp(19, op%section%nlocal, 6), kq(19, op%section%nlocal, 6)
        real(dp) :: tp(19), tq(19), kappa, value
        ! Quadrature sums and their rounding errors, since fine Bloch blocks cancel element
        ! contributions. They are too large for the stack of a worker thread.
        real(dp), allocatable, dimension(:, :, :) :: pp, qq, pq, qp
        integer, allocatable :: rows(:), cols(:)
        real(dp), allocatable :: vals(:)
        type(fortsparse_status_t) :: sparse_status
        integer :: t, q, i, j, b, r, st, fail, nl, ns, nt, per, pos, ci, cj
        nl = op%section%nlocal; ns = op%section%ndof
        nt = op%section%fs%mm%topology%n_triangles
        per = sum((op%copies*nl)**2)
        allocate (rows(per*nt), cols(per*nt), vals(per*nt))
        fail = 0
        !$omp parallel default(shared) &
        !$omp private(t,q,i,j,b,r,st,basis,orbit,x,weight,v,vd,kmat,dp_,dq,kp,kq, &
        !$omp tp,tq,kappa,value,pp,qq,pq,qp,pos,ci,cj) reduction(max:fail)
        allocate (pp(nl, nl, 2), qq(nl, nl, 2), pq(nl, nl, 2), qp(nl, nl, 2))
        !$omp do schedule(static)
        do t = 1, nt
            pp = 0; qq = 0; pq = 0; qp = 0
            do q = 1, op%section%fs%nq
                call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, st)
                if (st /= 0) then
                    fail = 1; cycle
                end if
                v = matmul(basis, u0(op%section%map(:, t)))
                vd = matmul(basis(:12, :), ud0(op%section%map(:, t)))
                call vrmhd_point_matrix(p, v(:33), vd, source(:, q, t), shift, kmat)
                dp_(:33, :) = basis(:33, :); dp_(34:, :) = basis(:12, :)
                dq(:33, :) = orbit(:33, :); dq(34:, :) = 0
                do r = 1, 6
                    kp(:, :, r) = matmul(kmat(:, :, r), dp_)
                    kq(:, :, r) = matmul(kmat(:, :, r), dq)
                end do
                do i = 1, nl
                    r = op%section%row(i)
                    call vrmhd_section_test(r, basis(:, i), tp)
                    call vrmhd_section_test(r, orbit(:, i), tq)
                    call add(pp, i, weight*matmul(tp, kp(:, :, r)))
                    call add(qq, i, weight*matmul(tq, kq(:, :, r)))
                    call add(pq, i, weight*matmul(tp, kq(:, :, r)))
                    call add(qp, i, weight*matmul(tq, kp(:, :, r)))
                end do
            end do
            pp(:, :, 1) = pp(:, :, 1) + pp(:, :, 2); qq(:, :, 1) = qq(:, :, 1) + qq(:, :, 2)
            pq(:, :, 1) = pq(:, :, 1) + pq(:, :, 2); qp(:, :, 1) = qp(:, :, 1) + qp(:, :, 2)
            pos = (t - 1)*per
            do b = 1, size(op%harmonic)
                kappa = vrmhd_fourier_wavenumber(op, b)
                do cj = 1, op%copies(b)
                    do j = 1, nl
                        do ci = 1, op%copies(b)
                            do i = 1, nl
                                pos = pos + 1
                                rows(pos) = op%offset(b) + (ci - 1)*ns &
                                    + op%section%map(i, t)
                                cols(pos) = op%offset(b) + (cj - 1)*ns &
                                    + op%section%map(j, t)
                                if (op%copies(b) == 1) then
                                    value = pp(i, j, 1)
                                else if (ci == cj) then
                                    value = 0.5_dp*(pp(i, j, 1) + kappa**2*qq(i, j, 1))
                                else
                                    value = 0.5_dp*kappa*(pq(i, j, 1) - qp(i, j, 1))
                                    if (ci == 2) value = -value
                                end if
                                vals(pos) = value
                            end do
                        end do
                    end do
                end do
            end do
        end do
        !$omp end do
        deallocate (pp, qq, pq, qp)
        !$omp end parallel
        status = fail
        if (status /= 0) return
        call csc_from_triplet(op%ndof, op%ndof, rows, cols, vals, jac, sparse_status)
        if (.not. status_ok(sparse_status)) status = 1
    contains
        pure subroutine add(sums, i, terms)
            ! Sum of row i and its rounding error (Knuth)
            real(dp), intent(inout) :: sums(:, :, :)
            integer, intent(in) :: i
            real(dp), intent(in) :: terms(:)
            real(dp) :: total, part
            integer :: j
            do j = 1, size(terms)
                total = sums(i, j, 1) + terms(j)
                part = total - sums(i, j, 1)
                sums(i, j, 2) = sums(i, j, 2) + ((sums(i, j, 1) - (total - part)) + (terms(j) - part))
                sums(i, j, 1) = total
            end do
        end subroutine
    end subroutine

    subroutine vrmhd_fourier_spectrum(op, p, u0, source, frozen, sigma, values, vectors, &
            residuals, info)
        !! Eigenvalues of the harmonics about the stationary invariant state u0 nearest the real
        !! shift sigma, as vrmhd_steady_spectrum. The multipliers of the gauge follow the fields
        !! in vectors, vrmhd_fourier_gauge in number.
        type(vrmhd_fourier_t), intent(in) :: op
        type(vrmhd_parameters_t), intent(in) :: p
        real(dp), intent(in) :: u0(op%section%ndof)
        real(dp), intent(in) :: source(6, op%section%fs%nq, &
            op%section%fs%mm%topology%n_triangles)
        logical, intent(in) :: frozen(op%section%ndof)
        real(dp), intent(in) :: sigma
        complex(dp), intent(out) :: values(:), vectors(:, :)
        real(dp), intent(out) :: residuals(:)
        integer, intent(out) :: info
        type(csc_t) :: shifted, mass, gauge
        real(dp), allocatable :: zero(:)
        logical, allocatable :: massless(:)
        integer :: b, status
        info = -1
        allocate (zero(op%section%ndof), source=0.0_dp)
        call vrmhd_fourier_gauge(op, gauge, status)
        if (status /= 0) return
        massless = [(op%section%fixed .or. frozen, b=1, sum(op%copies)), (.true., b=1, gauge%ncol)]
        call vrmhd_fourier_jacobian(op, p, u0, zero, source, sigma, shifted, status)
        if (status /= 0) return
        ! The Jacobian is affine in the shift.
        call vrmhd_fourier_jacobian(op, p, u0, zero, source, sigma + 1, mass, status)
        if (status /= 0) return
        mass%val = mass%val - shifted%val
        call hold(shifted, 1.0_dp)
        call hold(mass, 0.0_dp)
        call border(status)
        if (status /= 0) return
        call shift_invert_spectrum(shifted, mass, massless, sigma, values, vectors, &
            residuals, info)
    contains
        subroutine hold(matrix, diagonal)
            ! Unit rows and columns of the values that do not change
            type(csc_t), intent(inout) :: matrix
            real(dp), intent(in) :: diagonal
            integer :: j, k
            do j = 1, op%ndof
                do k = matrix%col_ptr(j), matrix%col_ptr(j + 1) - 1
                    if (.not. (massless(j) .or. massless(matrix%row_idx(k)))) cycle
                    matrix%val(k) = merge(diagonal, 0.0_dp, matrix%row_idx(k) == j)
                end do
            end do
        end subroutine

        subroutine border(status)
            ! Adds the gauge condition and its multipliers to shifted
            integer, intent(out) :: status
            integer, allocatable :: rows(:), cols(:)
            real(dp), allocatable :: values(:)
            type(fortsparse_status_t) :: st
            integer :: j, k, n, pos
            n = op%ndof; pos = size(shifted%val) + 2*size(gauge%val)
            allocate (rows(pos), cols(pos), values(pos))
            pos = 0
            do j = 1, n
                do k = shifted%col_ptr(j), shifted%col_ptr(j + 1) - 1
                    pos = pos + 1
                    rows(pos) = shifted%row_idx(k); cols(pos) = j; values(pos) = shifted%val(k)
                end do
            end do
            do j = 1, gauge%ncol
                do k = gauge%col_ptr(j), gauge%col_ptr(j + 1) - 1
                    if (massless(gauge%row_idx(k))) cycle
                    pos = pos + 2
                    rows(pos - 1:pos) = [gauge%row_idx(k), n + j]
                    cols(pos - 1:pos) = [n + j, gauge%row_idx(k)]
                    values(pos - 1:pos) = gauge%val(k)
                end do
            end do
            call csc_from_triplet(n + gauge%ncol, n + gauge%ncol, rows(:pos), cols(:pos), &
                values(:pos), shifted, st)
            status = merge(0, 1, status_ok(st))
        end subroutine
    end subroutine

    subroutine vrmhd_fourier_gauge(op, gauge, status)
        !! Orbit averages of A.grad(chi) of the harmonics, one column for every chi that vanishes
        !! on the wall. Orthogonality to them removes the gradients from A.
        type(vrmhd_fourier_t), intent(in) :: op
        type(csc_t), intent(out) :: gauge
        integer, intent(out) :: status
        real(dp) :: basis(36, op%section%nlocal), val(op%section%fs%nl0), grad(3, op%section%fs%nl0)
        real(dp) :: along(op%section%nlocal, op%section%fs%nl0), across(op%section%nlocal, op%section%fs%nl0)
        real(dp) :: x(2), weight, turn(3), value, kappa
        integer, allocatable :: index(:), rows(:), cols(:)
        real(dp), allocatable :: values(:)
        type(fortsparse_status_t) :: st
        integer :: i, j, t, q, b, ci, cj, pos, first, chi, ns, nt
        ns = op%section%ndof; nt = op%section%fs%mm%topology%n_triangles
        allocate (index(op%section%fs%n0), source=0)
        chi = 0
        do i = 1, op%section%fs%n0
            if (op%section%fs%sp(0)%bnd(i)) cycle
            chi = chi + 1; index(i) = chi
        end do
        pos = nt*op%section%nlocal*op%section%fs%nl0*sum(op%copies**2)
        allocate (rows(pos), cols(pos), values(pos))
        pos = 0
        do t = 1, nt
            along = 0; across = 0
            do q = 1, op%section%fs%nq
                call vrmhd_section_basis(op%section, t, q, x, weight, basis, status)
                if (status == 0) call vrmhd_section_gauge_basis(op%section, t, q, val, grad, status)
                if (status /= 0) return
                do j = 1, op%section%fs%nl0
                    if (op%section%symmetry%kind == GS_ROTATION) then
                        call vrmhd_orbit_grad_rotation(x(1), x(2), op%section%symmetry%k, val(j), &
                            turn(1), turn(2), turn(3))
                    else
                        call vrmhd_orbit_grad_screw(x(1), x(2), op%section%symmetry%k, val(j), &
                            turn(1), turn(2), turn(3))
                    end if
                    do i = 1, op%section%nlocal
                        if (op%section%row(i) /= 3) cycle
                        along(i, j) = along(i, j) + weight*dot_product(basis(5:7, i), grad(:, j))
                        across(i, j) = across(i, j) + weight*dot_product(basis(5:7, i), turn)
                    end do
                end do
            end do
            first = 0
            do b = 1, size(op%harmonic)
                kappa = vrmhd_fourier_wavenumber(op, b)
                do cj = 1, op%copies(b)
                    do ci = 1, op%copies(b)
                        do j = 1, op%section%fs%nl0
                            if (index(op%section%fs%sp(0)%dof(j, t)) == 0) cycle
                            do i = 1, op%section%nlocal
                                if (op%section%row(i) /= 3) cycle
                                value = along(i, j)/op%copies(b)
                                ! grad(chi cos) has -kappa sin, grad(chi sin) has kappa cos
                                if (ci /= cj) value = merge(kappa, -kappa, cj == 2)*across(i, j)/2
                                pos = pos + 1
                                rows(pos) = op%offset(b) + (ci - 1)*ns + op%section%map(i, t)
                                cols(pos) = first + (cj - 1)*chi + index(op%section%fs%sp(0)%dof(j, t))
                                values(pos) = value
                            end do
                        end do
                    end do
                end do
                first = first + op%copies(b)*chi
            end do
        end do
        call csc_from_triplet(op%ndof, first, rows(:pos), cols(:pos), values(:pos), gauge, st)
        status = merge(0, 1, status_ok(st))
    end subroutine
end module milca_vrmhd_fourier
