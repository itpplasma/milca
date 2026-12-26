module milca_vrmhd_fourier_nonlinear
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_vrmhd_parameters, only: vrmhd_parameters_t
    use milca_vrmhd_fourier, only: vrmhd_fourier_t, vrmhd_fourier_data, vrmhd_fourier_resolved
    use milca_vrmhd_section, only: vrmhd_section_test
    use milca_vrmhd_point, only: vrmhd_point_flux, vrmhd_point_matrix, ntest, test_slots
    use milca_vrmhd_map, only: vrmhd_frame_fields, vrmhd_frame_fluxes, vrmhd_frame_matrix
    use fortsparse, only: csc_t, csc_from_triplet, fortsparse_status_t, status_ok
    implicit none
    private
    public :: VRMHD_NEGATIVE
    public :: vrmhd_fourier_nonlinear_residual, vrmhd_fourier_nonlinear_jacobian
    public :: vrmhd_fourier_nonlinear_basis
    public :: vrmhd_fourier_points, vrmhd_fourier_points_apply, vrmhd_fourier_points_assemble
    integer, parameter :: slots = sum(ntest)
    !> Status of a state whose density or a temperature is negative at a quadrature point: the
    !> transport coefficients are not defined there.
    integer, parameter :: VRMHD_NEGATIVE = 3
contains
    ! theta is the dimensionless orbit angle; the physical derivative is n/r0.
    subroutine vrmhd_fourier_nonlinear_basis(op, t, q, theta, x, weight, basis, &
            map, status)
        type(vrmhd_fourier_t), intent(in) :: op
        integer, intent(in) :: t, q
        real(dp), intent(in) :: theta
        real(dp), intent(out) :: x(2), weight
        real(dp), intent(out) :: basis(36, op%section%nlocal*sum(op%copies))
        integer, intent(out) :: map(op%section%nlocal*sum(op%copies)), status
        real(dp) :: base(36, op%section%nlocal), orbit(36, op%section%nlocal)
        real(dp) :: phi, derivative, angle, kappa
        integer :: b, c, lo, nl, ns
        nl = op%section%nlocal; ns = op%section%ndof; lo = 0
        do b = 1, size(op%harmonic)
            do c = 1, op%copies(b)
                map(lo+1:lo+nl) = op%offset(b) + (c-1)*ns + op%section%map(:, t)
                lo = lo + nl
            end do
        end do
        call vrmhd_fourier_data(op, t, q, x, weight, base, orbit, status)
        if (status /= 0) return
        lo = 0
        do b = 1, size(op%harmonic)
            angle = op%harmonic(b)*theta
            kappa = op%harmonic(b)/op%orbit_scale
            do c = 1, op%copies(b)
                if (op%harmonic(b) == 0) then
                    phi = 1; derivative = 0
                else if (c == 1) then
                    phi = cos(angle); derivative = -kappa*sin(angle)
                else
                    phi = sin(angle); derivative = kappa*cos(angle)
                end if
                basis(:, lo+1:lo+nl) = phi*base + derivative*orbit
                lo = lo + nl
            end do
        end do
    end subroutine

    ! Orbit averaging uses the same angles for every test and nonlinear term.
    ! Nonpolynomial transport requires an angular-refinement check by the caller.
    subroutine vrmhd_fourier_nonlinear_residual(op, p, u, ud, du, dud, source, &
            residual, tangent, status)
        type(vrmhd_fourier_t), intent(in) :: op
        type(vrmhd_parameters_t), intent(in) :: p
        real(dp), intent(in) :: u(op%ndof), ud(op%ndof), du(op%ndof), dud(op%ndof)
        real(dp), intent(in) :: source(:, :, :, :)
        real(dp), intent(out) :: residual(op%ndof), tangent(op%ndof)
        integer, intent(out) :: status
        ! Fields v, dv and the rates of each harmonic, first as they are, then for the orbit
        ! derivative; fluxes of the residual and its tangent against both kinds of tests
        real(dp) :: basis(36, op%section%nlocal), orbit(36, op%section%nlocal)
        real(dp) :: field(36, 4, 2, sum(op%copies)), flux(19, 6, 2, 2, sum(op%copies))
        real(dp) :: local(op%section%nlocal, sum(op%copies), 2)
        real(dp) :: x(2), weight, v(36, 4), point(19, 6), tangent_point(19, 6), test(19, 2)
        real(dp) :: wave(size(source, 2), 2, sum(op%copies))
        integer :: first(sum(op%copies)), t, q, a, i, c, k, row, st, fail, na, nc
        residual = 0; tangent = 0
        status = 2
        if (.not. valid_source(op, source)) return
        na = size(source, 2); nc = size(first); fail = 0
        call orbit_waves(op, na, first, wave)
        !$omp parallel do default(shared) schedule(static) &
        !$omp private(t,q,a,i,c,k,row,st,basis,orbit,field,flux,local,x,weight,v,point, &
        !$omp tangent_point,test) reduction(max:fail)
        do t = 1, op%section%fs%mm%topology%n_triangles
            local = 0
            do q = 1, op%section%fs%nq
                call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, st)
                if (st /= 0) then
                    fail = 1; cycle
                end if
                associate (map => op%section%map(:, t))
                    do c = 1, nc
                        field(:, :, 1, c) = matmul(basis, reshape([u(first(c) + map), &
                            du(first(c) + map), ud(first(c) + map), dud(first(c) + map)], [size(map), 4]))
                        field(:, :, 2, c) = matmul(orbit, reshape([u(first(c) + map), &
                            du(first(c) + map), ud(first(c) + map), dud(first(c) + map)], [size(map), 4]))
                    end do
                end associate
                flux = 0
                do a = 1, na
                    v = 0
                    do c = 1, nc
                        v = v + wave(a, 1, c)*field(:, :, 1, c) + wave(a, 2, c)*field(:, :, 2, c)
                    end do
                    if (allocated(op%frame)) call vrmhd_frame_fields(op%frame(a, q, t), v)
                    if (minval(v([1, 11, 12], 1)) < 0) fail = VRMHD_NEGATIVE
                    call vrmhd_point_flux(p, v(:33, 1), v(:33, 2), v(:12, 3), v(:12, 4), &
                        source(:, a, q, t), point, tangent_point)
                    if (allocated(op%frame)) then
                        call vrmhd_frame_fluxes(op%frame(a, q, t), point)
                        call vrmhd_frame_fluxes(op%frame(a, q, t), tangent_point)
                    end if
                    do c = 1, nc
                        do k = 1, 2
                            flux(:, :, 1, k, c) = flux(:, :, 1, k, c) + weight/na*wave(a, k, c)*point
                            flux(:, :, 2, k, c) = flux(:, :, 2, k, c) + weight/na*wave(a, k, c)*tangent_point
                        end do
                    end do
                end do
                do i = 1, op%section%nlocal
                    row = op%section%row(i)
                    call vrmhd_section_test(row, basis(:, i), test(:, 1))
                    call vrmhd_section_test(row, orbit(:, i), test(:, 2))
                    do c = 1, nc
                        do k = 1, 2
                            local(i, c, k) = local(i, c, k) + sum(test*flux(:, row, k, :, c))
                        end do
                    end do
                end do
            end do
            do c = 1, nc
                do i = 1, op%section%nlocal
                    !$omp atomic update
                    residual(first(c) + op%section%map(i, t)) = residual(first(c) + op%section%map(i, t)) + local(i, c, 1)
                    !$omp atomic update
                    tangent(first(c) + op%section%map(i, t)) = tangent(first(c) + op%section%map(i, t)) + local(i, c, 2)
                end do
            end do
        end do
        !$omp end parallel do
        status = fail
    end subroutine

    pure subroutine orbit_waves(op, angles, first, wave)
        ! Position of each copy of the section in the unknowns, its factor cos or sin at the angles
        ! of the average and the derivative of that factor along the orbit
        type(vrmhd_fourier_t), intent(in) :: op
        integer, intent(in) :: angles
        integer, intent(out) :: first(:)
        real(dp), intent(out) :: wave(:, :, :)
        real(dp) :: angle, kappa
        integer :: a, b, c, k
        k = 0
        do b = 1, size(op%harmonic)
            kappa = op%harmonic(b)/op%orbit_scale
            do c = 1, op%copies(b)
                k = k + 1
                first(k) = op%offset(b) + (c - 1)*op%section%ndof
                do a = 1, angles
                    angle = op%harmonic(b)*2*acos(-1.0_dp)*(a - 1)/angles
                    if (c == 1) wave(a, :, k) = [cos(angle), -kappa*sin(angle)]
                    if (c == 2) wave(a, :, k) = [sin(angle), kappa*cos(angle)]
                end do
            end do
        end do
    end subroutine

    subroutine vrmhd_fourier_nonlinear_jacobian(op, p, u, ud, source, shift, jac, status)
        type(vrmhd_fourier_t), intent(in) :: op
        type(vrmhd_parameters_t), intent(in) :: p
        real(dp), intent(in) :: u(op%ndof), ud(op%ndof), shift
        real(dp), intent(in) :: source(:, :, :, :)
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        real(dp), allocatable :: points(:, :, :, :, :)
        call vrmhd_fourier_points(op, p, u, ud, source, shift, points, status)
        if (status == 0) call vrmhd_fourier_points_assemble(op, points, .true., jac, status)
    end subroutine

    subroutine vrmhd_fourier_points(op, p, u, ud, source, shift, points, status)
        !! Derivatives points(flux, field, angle, quadrature point, triangle) of the point fluxes, in the order
        !! of the rows and their test_slots, with respect to the section data 1 to 33 of the torus and
        !! shift times their rates
        type(vrmhd_fourier_t), intent(in) :: op
        type(vrmhd_parameters_t), intent(in) :: p
        real(dp), intent(in) :: u(op%ndof), ud(op%ndof), shift
        real(dp), intent(in) :: source(:, :, :, :)
        real(dp), allocatable, intent(inout) :: points(:, :, :, :, :)
        integer, intent(out) :: status
        real(dp) :: basis(36, op%section%nlocal), orbit(36, op%section%nlocal), x(2), weight, kmat(19, 45, 6)
        real(dp) :: wave(size(source, 2), 2, sum(op%copies)), field(36, 2, 2, sum(op%copies)), v(36, 2)
        integer :: first(sum(op%copies)), t, q, a, c, row, at, st, fail, na, nc
        status = 2
        if (.not. valid_source(op, source)) return
        na = size(source, 2); nc = size(first); fail = 0
        if (.not. allocated(points)) allocate (points(slots, 33, na, size(source, 3), size(source, 4)))
        call orbit_waves(op, na, first, wave)
        !$omp parallel do default(shared) schedule(static) private(t, q, a, c, row, at, st, basis, orbit, x, &
        !$omp weight, field, v, kmat) reduction(max:fail)
        do t = 1, size(points, 5)
            do q = 1, size(points, 4)
                call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, st)
                if (st /= 0) then
                    fail = 1; cycle
                end if
                associate (map => op%section%map(:, t))
                    do c = 1, nc
                        field(:, 1, 1, c) = matmul(basis, u(first(c) + map))
                        field(:, 2, 1, c) = matmul(basis, ud(first(c) + map))
                        field(:, 1, 2, c) = matmul(orbit, u(first(c) + map))
                        field(:, 2, 2, c) = matmul(orbit, ud(first(c) + map))
                    end do
                end associate
                do a = 1, na
                    v = 0
                    do c = 1, nc
                        v = v + wave(a, 1, c)*field(:, :, 1, c) + wave(a, 2, c)*field(:, :, 2, c)
                    end do
                    if (allocated(op%frame)) call vrmhd_frame_fields(op%frame(a, q, t), v)
                    call vrmhd_point_matrix(p, v(:33, 1), v(:12, 2), source(:, a, q, t), shift, kmat)
                    kmat(:, :12, :) = kmat(:, :12, :) + kmat(:, 34:, :)
                    if (allocated(op%frame)) call vrmhd_frame_matrix(op%frame(a, q, t), kmat)
                    at = 0
                    do row = 1, 6
                        points(at + 1:at + ntest(row), :, a, q, t) = kmat(test_slots(:ntest(row), row), :33, row)
                        at = at + ntest(row)
                    end do
                end do
            end do
        end do
        !$omp end parallel do
        status = fail
    end subroutine

    subroutine vrmhd_fourier_points_apply(op, points, du, jv, status)
        !! Product of the matrix of vrmhd_fourier_points_assemble with du
        type(vrmhd_fourier_t), intent(in) :: op
        real(dp), intent(in) :: points(:, :, :, :, :), du(op%ndof)
        real(dp), intent(out) :: jv(op%ndof)
        integer, intent(out) :: status
        real(dp) :: basis(36, op%section%nlocal), orbit(36, op%section%nlocal), x(2), weight
        real(dp) :: field(36, 2, sum(op%copies)), v(36), h(slots), flux(slots, 2, sum(op%copies)), test(19)
        real(dp) :: local(op%section%nlocal, sum(op%copies)), wave(size(points, 3), 2, sum(op%copies))
        integer :: first(sum(op%copies)), t, q, a, c, i, k, row, st, fail, na, nc
        na = size(points, 3); nc = size(first); fail = 0; jv = 0
        call orbit_waves(op, na, first, wave)
        !$omp parallel do default(shared) schedule(static) private(t, q, a, c, i, k, row, st, basis, orbit, x, &
        !$omp weight, field, v, h, flux, test, local) reduction(max:fail)
        do t = 1, size(points, 5)
            local = 0
            do q = 1, size(points, 4)
                call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, st)
                if (st /= 0) then
                    fail = 1; cycle
                end if
                do c = 1, nc
                    field(:, 1, c) = matmul(basis, du(first(c) + op%section%map(:, t)))
                    field(:, 2, c) = matmul(orbit, du(first(c) + op%section%map(:, t)))
                end do
                flux = 0
                do a = 1, na
                    v = 0
                    do c = 1, nc
                        v = v + wave(a, 1, c)*field(:, 1, c) + wave(a, 2, c)*field(:, 2, c)
                    end do
                    h = weight/na*matmul(points(:, :, a, q, t), v(:33))
                    do c = 1, nc
                        do k = 1, 2
                            flux(:, k, c) = flux(:, k, c) + wave(a, k, c)*h
                        end do
                    end do
                end do
                do i = 1, op%section%nlocal
                    row = op%section%row(i)
                    associate (s => test_slots(:ntest(row), row), at => sum(ntest(:row - 1)))
                        do k = 1, 2
                            if (k == 1) call vrmhd_section_test(row, basis(:, i), test)
                            if (k == 2) call vrmhd_section_test(row, orbit(:, i), test)
                            do c = 1, nc
                                local(i, c) = local(i, c) + dot_product(test(s), flux(at + 1:at + ntest(row), k, c))
                            end do
                        end do
                    end associate
                end do
            end do
            do c = 1, nc
                do i = 1, op%section%nlocal
                    !$omp atomic update
                    jv(first(c) + op%section%map(i, t)) = jv(first(c) + op%section%map(i, t)) + local(i, c)
                end do
            end do
        end do
        !$omp end parallel do
        status = fail
    end subroutine

    subroutine vrmhd_fourier_points_assemble(op, points, complete, jac, status)
        !! Sparse matrix of the linearisation. Not complete: without the blocks between harmonics that the
        !! shape of the domain does not couple
        type(vrmhd_fourier_t), intent(in) :: op
        real(dp), intent(in) :: points(:, :, :, :, :)
        logical, intent(in) :: complete
        type(csc_t), intent(out) :: jac
        integer, intent(out) :: status
        ! The average of points times the factors of two harmonics is a sum of the few Fourier components
        ! of points in the angle that waves holds. moment(:, :, j, k, m) is the element matrix of
        ! component m between the section tests and basis functions, both first as they are, then for the
        ! orbit derivative. weights are the components of the factors of the pair tests(c), trials(c).
        real(dp), allocatable :: basis(:, :), orbit(:, :), component(:, :, :), half(:, :), weighted(:, :, :)
        real(dp), allocatable :: moment(:, :, :, :, :), local(:, :, :), waves(:, :), weights(:, :, :, :)
        integer, allocatable :: tests(:), trials(:), rows(:), columns(:)
        logical, allocatable :: linked(:)
        integer :: owner(sum(op%copies)), first(sum(op%copies)), low(6), high(6)
        real(dp) :: wave(size(points, 3), 2, sum(op%copies)), x(2), weight, test(19), angle
        real(dp), allocatable :: values(:)
        type(fortsparse_status_t) :: sparse_status
        integer :: t, q, i, j, k, m, c, d, row, at, st, fail, na, nl, nc, nt, np, pos
        na = size(points, 3); nl = op%section%nlocal; nc = size(first); nt = size(points, 5)
        call orbit_waves(op, na, first, wave)
        owner = [((k, c=1, op%copies(k)), k=1, size(op%harmonic))]
        linked = [((complete .or. coupled(op, owner(c), owner(d)), c=1, nc), d=1, nc)]
        tests = pack([((c, c=1, nc), d=1, nc)], linked)
        trials = pack([((d, c=1, nc), d=1, nc)], linked)
        np = size(tests)
        allocate (waves(na, 0))
        do m = 0, 2*maxval(op%harmonic)
            associate (a => op%harmonic(owner(tests)), b => op%harmonic(owner(trials)))
                if (.not. any(abs(a - b) == m .or. a + b == m)) cycle
            end associate
            angle = 2*acos(-1.0_dp)*m/na
            waves = reshape([waves, [(cos(angle*k), k=0, na - 1)]], [na, size(waves, 2) + 1])
            if (m > 0) waves = reshape([waves, [(sin(angle*k), k=0, na - 1)]], [na, size(waves, 2) + 1])
        end do
        allocate (weights(2, 2, size(waves, 2), np))
        do c = 1, np
            do m = 1, size(waves, 2)
                do k = 1, 2
                    do j = 1, 2
                        weights(j, k, m, c) = sum(waves(:, m)*wave(:, k, tests(c))*wave(:, j, trials(c))) &
                            /(na*sum(waves(:, m)**2))
                    end do
                end do
            end do
        end do
        do row = 1, 6
            low(row) = findloc(op%section%row, row, 1); high(row) = findloc(op%section%row, row, 1, back=.true.)
        end do
        allocate (rows(nl**2*np*nt), columns(nl**2*np*nt), values(nl**2*np*nt))
        fail = 0
        !$omp parallel default(shared) &
        !$omp private(t,q,i,j,k,m,c,row,at,st,basis,orbit,component,half,weighted,moment,local,x,weight,test,pos) &
        !$omp reduction(max:fail)
        ! Too large for the stack of a worker thread
        allocate (basis(36, nl), orbit(36, nl), component(slots, 33, size(waves, 2)), half(slots, nl), &
            weighted(slots, nl, 2), moment(nl, nl, 2, 2, size(waves, 2)), local(nl, nl, np))
        !$omp do schedule(static)
        do t = 1, nt
            moment = 0
            do q = 1, op%section%fs%nq
                call vrmhd_fourier_data(op, t, q, x, weight, basis, orbit, st)
                if (st /= 0) then
                    fail = 1; cycle
                end if
                do i = 1, nl
                    row = op%section%row(i)
                    associate (s => test_slots(:ntest(row), row), at => sum(ntest(:row - 1)))
                        call vrmhd_section_test(row, basis(:, i), test)
                        weighted(at + 1:at + ntest(row), i, 1) = weight*test(s)
                        call vrmhd_section_test(row, orbit(:, i), test)
                        weighted(at + 1:at + ntest(row), i, 2) = weight*test(s)
                    end associate
                end do
                component = reshape(matmul(reshape(points(:, :, :, q, t), [slots*33, na]), waves), shape(component))
                do m = 1, size(waves, 2)
                    do j = 1, 2
                        if (j == 1) half = matmul(component(:, :, m), basis(:33, :))
                        if (j == 2) half = matmul(component(:, :, m), orbit(:33, :))
                        do k = 1, 2
                            at = 0
                            do row = 1, 6
                                associate (f => at + 1, l => at + ntest(row), a => low(row), b => high(row))
                                    moment(a:b, :, j, k, m) = moment(a:b, :, j, k, m) &
                                        + matmul(transpose(weighted(f:l, a:b, k)), half(f:l, :))
                                end associate
                                at = at + ntest(row)
                            end do
                        end do
                    end do
                end do
            end do
            local = reshape(matmul(reshape(moment, [nl**2, 4*size(waves, 2)]), &
                reshape(weights, [4*size(waves, 2), np])), shape(local))
            pos = (t - 1)*nl**2*np
            do c = 1, np
                do j = 1, nl
                    rows(pos + 1:pos + nl) = first(tests(c)) + op%section%map(:, t)
                    columns(pos + 1:pos + nl) = first(trials(c)) + op%section%map(j, t)
                    values(pos + 1:pos + nl) = local(:, j, c)
                    pos = pos + nl
                end do
            end do
        end do
        !$omp end do
        !$omp end parallel
        status = fail
        if (status /= 0) return
        call csc_from_triplet(op%ndof, op%ndof, rows, columns, values, jac, &
            sparse_status)
        if (.not. status_ok(sparse_status)) status = 1
    end subroutine

    pure logical function coupled(op, b, c)
        ! A shape that repeats itself couples the harmonics n and n' if it has n - n' or n + n'.
        type(vrmhd_fourier_t), intent(in) :: op
        integer, intent(in) :: b, c
        coupled = b == c
        if (op%periods > 0) coupled = mod(op%harmonic(b) - op%harmonic(c), op%periods) == 0 .or. &
            mod(op%harmonic(b) + op%harmonic(c), op%periods) == 0
    end function

    logical function valid_source(op, source) result(valid)
        type(vrmhd_fourier_t), intent(in) :: op
        real(dp), intent(in) :: source(:, :, :, :)
        valid = size(source, 1) == 6 .and. vrmhd_fourier_resolved(op, size(source, 2)) &
            .and. size(source, 3) == op%section%fs%nq &
            .and. size(source, 4) == op%section%fs%mm%topology%n_triangles &
            .and. any(op%harmonic == 0)
        if (allocated(op%frame)) valid = valid .and. size(op%frame, 1) == size(source, 2)
    end function
end module milca_vrmhd_fourier_nonlinear
