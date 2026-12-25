module milca_coil_circuits
    ! Shorted coils as conductors of a mode family (docs/stability-flux-coordinates.md,
    ! wall with openings). Each coil is a closed filament of round cross-section with
    ! the current spread evenly over it, and carries one unknown current.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_coils_3d, only: coil_set_t, segment_b, coil_mu0
    implicit none
    private
    public :: coil_circuits_t, feedback_loop_t, coil_family, coil_stations, coil_family_gradient

    type :: coil_circuits_t
        !> All coils of the torus
        type(coil_set_t) :: coils
        !> Radius of the conductor and resistance per length. 0: ideal conductor.
        real(dp) :: radius = 0, resistance = 0
        !> Flux loops. The loops that repeat from period to period form one sensor, as the
        !> coils form one circuit, and sensor k drives circuit k, both in the order of
        !> their first loop.
        type(coil_set_t), allocatable :: sensors
    end type coil_circuits_t

    ! Gauss-Legendre points and weights on each segment
    real(dp), parameter :: twopi = 2*acos(-1.0_dp), &
        gauss(3) = 0.5_dp + sqrt(0.15_dp)*[-1, 0, 1], weight(3) = [5, 8, 5]/18.0_dp

    !> Fluxes of the sensors and voltages of the coils in the amplitudes u of the wall
    !> currents (docs/stability-flux-coordinates.md, feedback): flux pickup u + edge x,
    !> amplitudes driven by the voltages drive V
    type :: feedback_loop_t
        complex(dp), allocatable :: pickup(:, :), edge(:, :), drive(:, :)
    end type feedback_loop_t
contains
    subroutine coil_family(circuits, nfp, n0, mu, targets, inductance, dissipation, field, &
            stations, along, coil, status, vector, part)
        ! Coils that repeat in each of nfp periods with currents in the family
        ! I(turned by 2 pi/nfp) = I exp(2 pi i n0/nfp). inductance and dissipation are per
        ! period, field(:, j, p) and vector(:, j, p) are the field and the vector potential of
        ! unit current j at targets(:, p). A coil that a turn maps to itself carries no current. The flux of another field
        ! curl A through current j is the sum of A(stations).along over coil == j.
        ! part(j): share of the coils of current j that one period holds, 1 if nfp of them.
        ! status 1: a coil has no counterpart in the next period or bad input.
        type(coil_circuits_t), intent(in) :: circuits
        integer, intent(in) :: nfp, n0
        real(dp), intent(in) :: mu, targets(:, :)
        complex(dp), allocatable, intent(out) :: inductance(:, :), dissipation(:, :), &
            field(:, :, :)
        real(dp), allocatable, intent(out) :: stations(:, :), along(:, :)
        integer, allocatable, intent(out) :: coil(:)
        integer, intent(out) :: status
        complex(dp), allocatable, intent(out), optional :: vector(:, :, :)
        real(dp), allocatable, intent(out), optional :: part(:)
        integer, allocatable :: current(:), owner(:)
        complex(dp), allocatable :: factor(:)
        real(dp), allocatable :: share(:)
        real(dp) :: length, soft
        integer :: i, j, k, q, n, unknowns
        call coil_currents(circuits, nfp, n0, current, factor, owner, share, unknowns, status)
        if (status /= 0) return
        status = 1; n = circuits%coils%ncoil
        if (present(part)) part = share(:unknowns)
        q = 0
        do j = 1, unknowns
            q = q + 3*(circuits%coils%first(owner(j) + 1) - circuits%coils%first(owner(j)))
        end do
        allocate (stations(3, q), along(3, q), coil(q))
        allocate (inductance(unknowns, unknowns), dissipation(unknowns, unknowns), &
            field(3, unknowns, size(targets, 2)), source=(0.0_dp, 0.0_dp))
        q = 0
        do j = 1, unknowns
            length = 0
            do i = circuits%coils%first(owner(j)), circuits%coils%first(owner(j) + 1) - 1
                length = length + norm2(circuits%coils%l(:, i))
                do k = 1, 3
                    q = q + 1; coil(q) = j
                    stations(:, q) = circuits%coils%a(:, i) + gauss(k)*circuits%coils%l(:, i)
                    along(:, q) = share(j)*weight(k)*circuits%coils%l(:, i)
                end do
            end do
            dissipation(j, j) = share(j)*circuits%resistance*length
        end do
        soft = softening(circuits)
        do q = 1, size(coil)
            do k = 1, n
                if (current(k) < 1) cycle
                inductance(coil(q), current(k)) = inductance(coil(q), current(k)) &
                    + mu*factor(k)*dot_product(along(:, q), filament_potential( &
                    circuits%coils, k, stations(:, q), merge(soft, 0.0_dp, k == owner(coil(q)))))
            end do
        end do
        inductance = (inductance + conjg(transpose(inductance)))/2
        if (present(vector)) allocate (vector(3, unknowns, size(targets, 2)), &
            source=(0.0_dp, 0.0_dp))
        !$omp parallel do private(k, i)
        do q = 1, size(targets, 2)
            do k = 1, n
                if (current(k) < 1) cycle
                if (present(vector)) vector(:, current(k), q) = vector(:, current(k), q) &
                    + mu*factor(k)*filament_potential(circuits%coils, k, targets(:, q), 0.0_dp)
                do i = circuits%coils%first(k), circuits%coils%first(k + 1) - 1
                    field(:, current(k), q) = field(:, current(k), q) + mu/coil_mu0*factor(k) &
                        *segment_b(circuits%coils%a(:, i), circuits%coils%l(:, i), targets(:, q))
                end do
            end do
        end do
        status = 0
    end subroutine coil_family

    subroutine coil_currents(circuits, nfp, n0, current, factor, owner, share, unknowns, status)
        ! Coil c carries factor(c) times the unknown current(c), < 1 without current. owner(j):
        ! first coil of unknown j, share(j): its part per period.
        type(coil_circuits_t), intent(in) :: circuits
        integer, intent(in) :: nfp, n0
        integer, allocatable, intent(out) :: current(:), owner(:)
        complex(dp), allocatable, intent(out) :: factor(:)
        real(dp), allocatable, intent(out) :: share(:)
        integer, intent(out) :: unknowns, status
        integer, allocatable :: next(:)
        integer :: c, k, p, q, n
        status = 1; unknowns = 0
        if (.not. circuits%radius > 0 .or. circuits%coils%ncoil < 1) return
        n = circuits%coils%ncoil
        call counterparts(circuits%coils, twopi/nfp, next)
        if (any(next == 0)) return
        allocate (current(n), owner(n), source=0)
        allocate (factor(n), source=(0.0_dp, 0.0_dp))
        allocate (share(n), source=0.0_dp)
        do c = 1, n
            if (factor(c) /= 0 .or. current(c) < 0) cycle
            ! Orbit of coil c. It closes early if a turn maps the coil to itself.
            k = c; p = 0
            do
                k = next(k); p = p + 1
                if (k == c .or. p > nfp) exit
            end do
            if (p > nfp .or. modulo(nfp, p) /= 0) return
            if (modulo(n0*p, nfp) == 0) then
                unknowns = unknowns + 1; owner(unknowns) = c
                ! Part of the coil per period, below 1 if fewer than nfp coils map to each other
                share(unknowns) = real(p, dp)/nfp
            end if
            k = c
            do q = 0, p - 1
                current(k) = -1
                if (owner(max(unknowns, 1)) == c) then
                    current(k) = unknowns
                    factor(k) = exp(cmplx(0, twopi*modulo(n0*q, nfp)/nfp, dp))
                end if
                k = next(k)
            end do
        end do
        if (unknowns > 0) status = 0
    end subroutine coil_currents

    function coil_stations(coils) result(x)
        ! Points on the segments of all coils, three on each, for coil_family_gradient
        type(coil_set_t), intent(in) :: coils
        real(dp) :: x(3, 3*size(coils%l, 2))
        integer :: i, k
        do i = 1, size(coils%l, 2)
            do k = 1, 3
                x(:, 3*(i - 1) + k) = coils%a(:, i) + gauss(k)*coils%l(:, i)
            end do
        end do
    end function coil_stations

    subroutine coil_family_gradient(circuits, nfp, n0, mu, rate, left, right, field_left, &
            field_right, gradient, status)
        ! Derivative of the energy per period, stationary in all currents and fields, in the
        ! first point of each segment, of each coil moved alone. left, right: currents y and x
        ! of coil_family. field_left, field_right: fields of all other sources with them at
        ! coil_stations. Moving a closed line by d changes its flux by int d.(dl x B), and the energy by
        !   -Re sum (conjg(y) d flux(x) + conjg(d flux(y)) x + conjg(y) x d resistance/rate).
        type(coil_circuits_t), intent(in) :: circuits
        integer, intent(in) :: nfp, n0
        real(dp), intent(in) :: mu
        complex(dp), intent(in) :: rate, left(:), right(:), field_left(:, :), field_right(:, :)
        real(dp), allocatable, intent(out) :: gradient(:, :)
        integer, intent(out) :: status
        integer, allocatable :: current(:), owner(:)
        complex(dp), allocatable :: factor(:)
        real(dp), allocatable :: share(:), force(:, :), stretch(:, :)
        complex(dp) :: by(3), bx(3), iy, ix
        real(dp) :: x(3), b(3), soft
        integer :: c, i, k, j, q, unknowns
        call coil_currents(circuits, nfp, n0, current, factor, owner, share, unknowns, status)
        if (status /= 0) return
        associate (coils => circuits%coils)
            soft = softening(circuits)
            allocate (gradient(3, size(coils%l, 2)), force(3, 3*size(coils%l, 2)), &
                stretch(3, size(coils%l, 2)), source=0.0_dp)
            !$omp parallel do schedule(dynamic) private(i, k, j, q, by, bx, iy, ix, x, b)
            do c = 1, coils%ncoil
                if (current(c) < 1) cycle
                iy = factor(c)*left(current(c)); ix = factor(c)*right(current(c))
                do i = coils%first(c), coils%first(c + 1) - 1
                    do k = 1, 3
                        q = 3*(i - 1) + k
                        x = coils%a(:, i) + gauss(k)*coils%l(:, i)
                        by = field_left(:, q); bx = field_right(:, q)
                        do j = 1, coils%ncoil
                            if (current(j) < 1) cycle
                            b = mu*filament_field(coils, j, x, merge(soft, 0.0_dp, j == c))
                            by = by + factor(j)*left(current(j))*b
                            bx = bx + factor(j)*right(current(j))*b
                        end do
                        force(:, q) = -weight(k)/nfp*cross(coils%l(:, i), &
                            real(conjg(iy)*bx + conjg(by)*ix, dp))
                    end do
                    if (circuits%resistance > 0) stretch(:, i) = -real(conjg(iy)*ix*circuits%resistance/rate, &
                        dp)/nfp*coils%l(:, i)/norm2(coils%l(:, i))
                end do
            end do
            do c = 1, coils%ncoil
                do i = coils%first(c), coils%first(c + 1) - 1
                    j = merge(coils%first(c), i + 1, i == coils%first(c + 1) - 1)
                    gradient(:, i) = gradient(:, i) - stretch(:, i)
                    gradient(:, j) = gradient(:, j) + stretch(:, i)
                    do k = 1, 3
                        q = 3*(i - 1) + k
                        gradient(:, i) = gradient(:, i) + (1 - gauss(k))*force(:, q)
                        gradient(:, j) = gradient(:, j) + gauss(k)*force(:, q)
                    end do
                end do
            end do
        end associate
    end subroutine coil_family_gradient

    pure real(dp) function softening(circuits)
        ! A thin round wire has the inductance of filaments at the distance
        ! radius exp(-1/4), its geometric mean distance.
        type(coil_circuits_t), intent(in) :: circuits
        softening = circuits%radius**2*exp(-0.5_dp)
    end function softening

    subroutine counterparts(coils, angle, next)
        ! next(c): the coil on which coil c falls after a turn round the z axis, from the
        ! centre and the vector area of the loops, 0 if there is none
        type(coil_set_t), intent(in) :: coils
        real(dp), intent(in) :: angle
        integer, allocatable, intent(out) :: next(:)
        real(dp), allocatable :: centre(:, :), area(:, :), size_of(:)
        real(dp) :: turn(3, 3), middle(3), piece
        integer :: c, i, k
        allocate (next(coils%ncoil), source=0)
        allocate (centre(3, coils%ncoil), area(3, coils%ncoil), size_of(coils%ncoil), &
            source=0.0_dp)
        do c = 1, coils%ncoil
            do i = coils%first(c), coils%first(c + 1) - 1
                piece = norm2(coils%l(:, i)); middle = coils%a(:, i) + coils%l(:, i)/2
                size_of(c) = size_of(c) + piece
                centre(:, c) = centre(:, c) + piece*middle
                area(:, c) = area(:, c) + 0.5_dp*[ &
                    middle(2)*coils%l(3, i) - middle(3)*coils%l(2, i), &
                    middle(3)*coils%l(1, i) - middle(1)*coils%l(3, i), &
                    middle(1)*coils%l(2, i) - middle(2)*coils%l(1, i)]
            end do
            centre(:, c) = centre(:, c)/size_of(c)
        end do
        turn = reshape([cos(angle), sin(angle), 0.0_dp, -sin(angle), cos(angle), 0.0_dp, &
            0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
        do c = 1, coils%ncoil
            do k = 1, coils%ncoil
                if (abs(size_of(k)/size_of(c) - 1) < 1e-3_dp .and. &
                    norm2(matmul(turn, centre(:, c)) - centre(:, k)) < 1e-3_dp*size_of(c) .and. &
                    norm2(matmul(turn, area(:, c)) - area(:, k)) < 1e-3_dp*size_of(c)**2) &
                    next(c) = k
            end do
        end do
    end subroutine counterparts

    pure function filament_potential(coils, c, x, soft) result(a)
        ! Vector potential over mu of unit current in coil c, the distance to its
        ! segments enlarged to sqrt(d^2 + soft)
        type(coil_set_t), intent(in) :: coils
        integer, intent(in) :: c
        real(dp), intent(in) :: x(3), soft
        real(dp) :: a(3), length, unit(3), start, away
        integer :: i
        a = 0
        do i = coils%first(c), coils%first(c + 1) - 1
            length = norm2(coils%l(:, i)); unit = coils%l(:, i)/length
            start = dot_product(x - coils%a(:, i), unit)
            away = sqrt(max(sum((x - coils%a(:, i))**2) - start**2, 0.0_dp) + soft)
            a = a + unit*(asinh(start/away) + asinh((length - start)/away)) &
                /(8*acos(0.0_dp))
        end do
    end function filament_potential

    pure function filament_field(coils, c, x, soft) result(b)
        ! Curl of filament_potential
        type(coil_set_t), intent(in) :: coils
        integer, intent(in) :: c
        real(dp), intent(in) :: x(3), soft
        real(dp) :: b(3), length, unit(3), start, across(3), away2
        integer :: i
        b = 0
        do i = coils%first(c), coils%first(c + 1) - 1
            length = norm2(coils%l(:, i)); unit = coils%l(:, i)/length
            start = dot_product(x - coils%a(:, i), unit)
            across = x - coils%a(:, i) - start*unit
            away2 = sum(across**2) + soft
            b = b + cross(unit, across)/away2/(2*twopi) &
                *(start/sqrt(start**2 + away2) + (length - start)/sqrt((length - start)**2 + away2))
        end do
    end function filament_field

    pure function cross(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)
        c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
    end function cross
end module milca_coil_circuits
