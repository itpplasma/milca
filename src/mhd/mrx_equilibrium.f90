module milca_mrx_equilibrium
    ! Multi-region relaxed equilibrium (docs/equilibrium-mrxmhd.md): N
    ! Beltrami regions on spline-Fourier maps, region 1 around a fixed axis
    ! curve, region i > 1 the annulus between interfaces i - 1 and i, the
    ! outermost surface fixed. Newton solves f_i = [[p + B^2/2]] = 0 on the
    ! cos modes. Each interface moves along (Z_theta, -R_theta) in every
    ! plane phi, by xi_i = sum_k xi_ik cos(m_k theta - n_k nfp phi), so the
    ! poloidal angle of the start is kept and no angle condition is needed.
    ! The Jacobian is exact: every column is the response of the regions next
    ! to the perturbation from their kept LU factors.
    ! Constraints per region: (a) mu, toroidal and poloidal flux given; (c)
    ! toroidal flux given, mu and the poloidal flux (i > 1) unknown, with the
    ! circulation C = oint B . dX/dtheta dtheta (mu0 times the enclosed
    ! toroidal current, averaged over phi) prescribed just inside every
    ! surface and just outside every interface.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_initial, sf_map_fold_check, SF_OK, &
        sf_analyse => analyse, sf_synthesize => synthesize
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_solve, mrx_set_fluxes, &
        mrx_shape_action, mrx_response, mrx_surface_field_jvp, mrx_flux_response, mrx_point_b, mrx_point_b_jacobian, &
        mrx_helicity_curvature, &
        mrx_set_normal, mrx_asym_map, MRX_OK
    use milca_spline_fourier_free_boundary, only: sf_external_field_t
    use milca_mrx_exterior, only: mrx_exterior_t, mrx_exterior_init, mrx_exterior_pressure, &
        mrx_exterior_pressure_jvp, MRX_EXT_OK
    implicit none
    private
    public :: mrx_equilibrium_t, mrx_eq_init, mrx_eq_residual, mrx_eq_jacobian, mrx_eq_solve
    public :: mrx_eq_circulations, mrx_eq_check, mrx_eq_poincare, mrx_eq_periodic_orbits
    public :: mrx_eq_traced_start
    public :: mrx_eq_fixed_points, mrx_eq_second_variation, mrx_eq_full_torus
    integer, parameter, public :: MRX_EQ_OK = 0, MRX_EQ_BAD_INPUT = 1, MRX_EQ_FAILED = 2, &
        MRX_EQ_NOT_CONVERGED = 3
    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: mrx_equilibrium_t
        integer :: nreg = 0, nmode = 0
        logical :: current = .false.
        type(sf_map_t), allocatable :: map(:)
        type(mrx_region_t), allocatable :: reg(:)
        ! per region: mu, pressure (mu0 p), toroidal and poloidal flux
        real(dp), allocatable :: mu(:), pres(:), psi_t(:), psi_p(:)
        ! constraint (c): circulation targets just inside surface i (c_out)
        ! and just outside surface i - 1 (c_in, i > 1)
        real(dp), allocatable :: c_out(:), c_in(:)
        ! fixed axis curve of region 1 (cos R, sin Z coefficients in n)
        real(dp), allocatable :: raxis(:), zaxis(:)
        ! surfaces x(mode, R cos:Z sin[:R sin:Z cos], i), i = 1..nreg; x(:, :, nreg) is fixed
        real(dp), allocatable :: x(:, :, :)
        ! pointwise max |f|/<B^2/2> after the last evaluation; <B^2/2> and the
        ! circulation unit per surface are frozen at the initial state
        real(dp) :: force = 0
        ! per interface: pointwise max |f|/<B^2/2> and its (theta, phi)
        real(dp), allocatable :: force_at(:, :)
        real(dp), allocatable :: scale(:), cscale(:)
        real(dp) :: cphiscale = 1
        ! free boundary: region nreg is the vacuum between the plasma boundary
        ! and the fixed computational boundary x(:, :, nreg), with mu = 0, the
        ! normal field bn (sin coefficients of b^rho) on that boundary and its
        ! toroidal flux unknown in place of mu. Its rows are the poloidal
        ! circulation at the computational boundary (c_out(nreg), mu0 I_tor)
        ! and, in place of c_in(nreg), the toroidal circulation
        ! oint B . dX/dphi dphi there (c_phi, mu0 I_pol of the coils).
        logical :: vacuum = .false.
        real(dp), allocatable :: bn(:), bnc(:)
        ! without stellarator symmetry: x(:, 3:4, :) = R sin, Z cos, the axis
        ! sin and cos coefficients rsaxis, zcaxis, and the sin modes of the
        ! displacement and force
        logical :: asym = .false.
        ! axis-region map with the edge-linear profile of sf_map_initial,
        ! chosen at init when the rho^m map folds
        logical :: blend = .false.
        real(dp), allocatable :: rsaxis(:), zcaxis(:)
        real(dp) :: c_phi = 0
        ! free boundary with the boundary-integral exterior (X2) instead of
        ! the vacuum region: surface nreg is the plasma boundary, an unknown
        ! interface with B^2/2 of the exterior field outside, from coils and the
        ! poloidal circulation c_ext of the exterior
        logical :: exterior = .false.
        type(mrx_exterior_t) :: ext
        ! wall seconds: region assembly, region factorisation, Jacobian columns, exterior
        real(dp) :: t_assemble = 0, t_factor = 0, t_jacobian = 0, t_exterior = 0
        ! modes of the interface displacement and of the force rows: m <= mint
        ! of mrx_eq_init, all modes by default. Below the field resolution the
        ! interfaces have no modes at the field truncation, whose stiffness
        ! the truncated field underestimates.
        integer, allocatable :: kmode(:)
        ! unknowns of an interface: false the displacement xi along (Z_theta, -R_theta),
        ! true the swept area Z_theta dR - R_theta dZ with the smoothest dR and dZ that give it
        logical :: swept = .false.
    end type
contains
    subroutine mrx_eq_init(eq, nfp, mpol, ntor, nelem, degree, x, raxis, zaxis, mu, pres, &
                           psi_t, psi_p, status, c_out, c_in, bn, c_phi, rsaxis, zcaxis, bnc, &
                           external, c_ext, x2_grid, mint, swept)
        ! With c_out and c_in constraint (c), mu and psi_p are start values.
        ! With bn and c_phi (and c_out, c_in) the last region is the vacuum.
        ! With external (the coil field) the outermost surface is a free
        ! boundary in the X2 exterior with poloidal circulation c_ext
        ! (default 0) on the Nystrom grid x2_grid (default automatic).
        ! x(:, 4, :) (R sin, Z cos in 3:4) is the case without stellarator
        ! symmetry, with the axis rsaxis, zcaxis and the cos part bnc of bn.
        ! mint: poloidal resolution of the interface displacement (default mpol).
        ! swept: displacement by the swept area (default false), with mint < mpol.
        type(mrx_equilibrium_t), intent(out) :: eq
        integer, intent(in) :: nfp, mpol, ntor, nelem, degree
        real(dp), intent(in) :: x(:, :, :), raxis(0:), zaxis(0:), mu(:), pres(:), psi_t(:), psi_p(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: c_out(:), c_in(:), bn(:), c_phi, rsaxis(0:), zcaxis(0:), bnc(:)
        integer, intent(in), optional :: mint
        logical, intent(in), optional :: swept
        class(sf_external_field_t), intent(in), optional :: external
        real(dp), intent(in), optional :: c_ext
        integer, intent(in), optional :: x2_grid(2)
        real(dp) :: cext
        integer :: i
        status = MRX_EQ_BAD_INPUT
        eq%nreg = size(x, 3)
        if (eq%nreg < 1 .or. any([size(mu), size(pres), size(psi_t), size(psi_p)] /= eq%nreg)) return
        if (present(mint)) then
            if (mint < 0 .or. mint > mpol) return
        end if
        if (present(c_out) .neqv. present(c_in)) return
        if (present(c_out)) then
            if (size(c_out) /= eq%nreg .or. size(c_in) /= eq%nreg) return
            eq%current = .true.
            eq%c_out = c_out; eq%c_in = c_in
        end if
        if (present(bn) .neqv. present(c_phi)) return
        if (present(bn)) then
            if (.not. eq%current .or. eq%nreg < 2) return
            eq%vacuum = .true.
            eq%bn = bn; eq%c_phi = c_phi
        end if
        if (present(external)) then
            if (eq%vacuum) return
            eq%exterior = .true.
        end if
        allocate (eq%map(eq%nreg), eq%reg(eq%nreg))
        do i = 1, eq%nreg
            call sf_map_init(eq%map(i), nfp, mpol, ntor, nelem, degree, 0, 0, 0, status, &
                             annulus=i > 1)
            if (status /= SF_OK) then
                status = MRX_EQ_BAD_INPUT
                return
            end if
        end do
        eq%nmode = eq%map(1)%nmode
        eq%kmode = [(i, i=1, eq%nmode)]
        if (present(mint)) eq%kmode = pack(eq%kmode, eq%map(1)%m <= mint)
        if (present(swept)) eq%swept = swept
        eq%asym = size(x, 2) == 4
        if (eq%asym) then
            eq%rsaxis = [(0.0_dp, i=0, ntor)]; eq%zcaxis = eq%rsaxis
            if (present(rsaxis)) eq%rsaxis = rsaxis
            if (present(zcaxis)) eq%zcaxis = zcaxis
            if (present(bnc)) then
                eq%bnc = bnc
            else if (present(bn)) then
                eq%bnc = 0*bn
            end if
        end if
        if (size(x, 1) /= eq%nmode .or. (size(x, 2) /= 2 .and. size(x, 2) /= 4)) then
            status = MRX_EQ_BAD_INPUT
            return
        end if
        if (eq%vacuum) then
            if (size(eq%bn) /= eq%nmode) then
                status = MRX_EQ_BAD_INPUT
                return
            end if
        end if
        eq%x = x
        eq%raxis = raxis; eq%zaxis = zaxis
        if (eq%exterior) then
            cext = 0
            if (present(c_ext)) cext = c_ext
            if (eq%asym) then
                call mrx_exterior_init(eq%ext, nfp, external, cext, raxis, zaxis, status, &
                                       eq%rsaxis, eq%zcaxis, grid=x2_grid)
            else
                call mrx_exterior_init(eq%ext, nfp, external, cext, raxis, zaxis, status, &
                                       grid=x2_grid)
            end if
            if (status /= MRX_EXT_OK) then
                status = MRX_EQ_BAD_INPUT
                return
            end if
        end if
        eq%mu = mu; eq%pres = pres; eq%psi_t = psi_t; eq%psi_p = psi_p
        call surface_map(eq, 1, eq%x(:, :, 1), eq%x(:, :, 1), eq%map(1), status)
        if (status /= MRX_EQ_OK) return
        eq%blend = folded(eq%map(1))
        call rebuild(eq, status)
        if (status /= MRX_EQ_OK) return
        call freeze_scale(eq, status)
    end subroutine

    subroutine freeze_scale(eq, status)
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(out) :: status
        real(dp), allocatable :: b(:, :, :), db(:, :, :), dy(:, :, :), rt(:, :), zt(:, :)
        integer :: j
        associate (m => eq%map(1))
            allocate (b(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3), &
                      dy(m%nbasis, m%nmode, eq%reg(1)%nc))
            allocate (rt(m%ntheta, m%nphi), zt(m%ntheta, m%nphi))
        end associate
        allocate (eq%scale(eq%nreg), eq%cscale(eq%nreg))
        dy = 0
        do j = 1, eq%nreg
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b, db, status)
            if (status /= MRX_OK) return
            eq%scale(j) = sum(b**2)/(2*size(rt))
            call tangent(eq%map(1), eq%x(:, :, j), rt, zt)
            eq%cscale(j) = 2*pi*sqrt(2*eq%scale(j))*sum(sqrt(rt**2 + zt**2))/size(rt)
        end do
        ! toroidal circulation unit: 2 pi R0 |B|
        eq%cphiscale = 2*pi*eq%x(1, 1, eq%nreg)*sqrt(2*eq%scale(eq%nreg))
        status = MRX_EQ_OK
    end subroutine

    subroutine rebuild(eq, status, same_surfaces)
        ! Maps from the surfaces, region matrices and fields. With same_surfaces
        ! only mu and the fluxes have changed, and the matrices stay.
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(out) :: status
        logical, intent(in), optional :: same_surfaces
        logical :: same
        integer :: i
        real(dp) :: t0
        real(dp), allocatable :: ga(:, :, :)
        same = .false.
        if (present(same_surfaces)) same = same_surfaces
        do i = 1, eq%nreg
            if (.not. same) then
                call surface_map(eq, i, eq%x(:, :, max(i - 1, 1)), eq%x(:, :, i), eq%map(i), status, ga=ga)
                if (status /= MRX_EQ_OK) return
                t0 = wall()
                if (eq%asym) then
                    call mrx_init(eq%reg(i), eq%map(i), status, ga=ga)
                else
                    call mrx_init(eq%reg(i), eq%map(i), status)
                end if
                eq%t_assemble = eq%t_assemble + wall() - t0
                if (status /= MRX_OK) then
                    status = MRX_EQ_BAD_INPUT
                    return
                end if
            end if
            call mrx_set_fluxes(eq%reg(i), eq%psi_t(i), eq%psi_p(i))
            if (eq%vacuum .and. i == eq%nreg) then
                if (eq%asym) then
                    call mrx_set_normal(eq%reg(i), eq%map(i), eq%bn, eq%bnc)
                else
                    call mrx_set_normal(eq%reg(i), eq%map(i), eq%bn)
                end if
            end if
            t0 = wall()
            call mrx_solve(eq%reg(i), merge(0.0_dp, eq%mu(i), eq%vacuum .and. i == eq%nreg), status)
            eq%t_factor = eq%t_factor + wall() - t0
            if (status /= MRX_OK) then
                status = MRX_EQ_FAILED
                return
            end if
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine surface_map(eq, i, inner, outer, map, status, linear, ga)
        ! Map of region i from its surfaces (and its R sin, Z cos part ga
        ! without stellarator symmetry). The map is linear in them, so linear
        ! (zero axis) gives its derivative along (inner, outer).
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: i
        real(dp), intent(in) :: inner(:, :), outer(:, :)
        type(sf_map_t), intent(inout) :: map
        integer, intent(out) :: status
        logical, intent(in), optional :: linear
        real(dp), allocatable, intent(out), optional :: ga(:, :, :)
        real(dp) :: ra(0:size(eq%raxis) - 1), za(0:size(eq%zaxis) - 1)
        real(dp), allocatable :: rsa(:), zca(:)
        logical :: lin
        lin = .false.
        if (present(linear)) lin = linear
        ra = eq%raxis; za = eq%zaxis
        if (lin) then
            ra = 0; za = 0
        end if
        map%y = 0
        map%y(map%nbasis, :, 1:2) = outer(:, 1:2)
        if (i > 1) map%y(1, :, 1:2) = inner(:, 1:2)
        call sf_map_initial(map, ra, za, status, edge_linear=i == 1 .and. eq%blend)
        status = merge(MRX_EQ_OK, MRX_EQ_BAD_INPUT, status == SF_OK)
        if (.not. eq%asym .or. .not. present(ga) .or. status /= MRX_EQ_OK) return
        allocate (ga(map%nbasis, map%nmode, 2))
        rsa = eq%rsaxis; zca = eq%zcaxis
        if (lin) then
            rsa = 0; zca = 0
        end if
        call mrx_asym_map(map, outer(:, 3:4), inner(:, 3:4), rsa, zca, ga, status)
        status = merge(MRX_EQ_OK, MRX_EQ_BAD_INPUT, status == MRX_OK)
    end subroutine

    logical function folded(map)
        ! certified sign change of the Jacobian of the stellarator-symmetric
        ! part of map: sf_map_fold_check tests J > 0, and Z -> -Z flips the
        ! sign of J for clockwise theta
        type(sf_map_t), intent(in) :: map
        type(sf_map_t) :: flip
        logical :: positive, negative
        real(dp) :: bound
        call sf_map_fold_check(map, positive, bound)
        flip = map
        flip%y(:, :, 2) = -flip%y(:, :, 2)
        call sf_map_fold_check(flip, negative, bound)
        folded = positive .and. negative
    end function

    function map_derivative(eq, map, ga) result(d)
        ! dmap(slot, mode, :) of mrx_shape_action from a linear map and its ga
        type(mrx_equilibrium_t), intent(in) :: eq
        type(sf_map_t), intent(in) :: map
        real(dp), allocatable, intent(in) :: ga(:, :, :)
        real(dp), allocatable :: d(:, :, :)
        allocate (d(map%nbasis, map%nmode, merge(4, 2, eq%asym)))
        d(:, :, 1:2) = map%y(:, :, 1:2)
        if (eq%asym) d(:, :, 3:4) = ga
    end function

    real(dp) function wall()
        integer(8) :: count, rate
        call system_clock(count, rate)
        wall = real(count, dp)/rate
    end function

    pure integer function nunk(eq)
        ! unknowns per interface: the cos (and sin, but (0, 0)) coefficients
        ! of the displacement xi
        type(mrx_equilibrium_t), intent(in) :: eq
        nunk = merge(2*size(eq%kmode) - 1, size(eq%kmode), eq%asym)
    end function

    subroutine directions(eq, j, dx, status)
        ! dx(:, :, k): the surface coefficients of interface j for all its unknowns k
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: j
        real(dp), intent(out) :: dx(:, :, :)
        integer, intent(out) :: status
        integer :: k
        status = MRX_EQ_OK
        if (eq%swept) then
            call swept_directions(eq, j, dx, status)
            return
        end if
        !$omp parallel do
        do k = 1, nunk(eq)
            call direction(eq, j, k, dx(:, :, k))
        end do
        !$omp end parallel do
    end subroutine

    subroutine swept_directions(eq, j, dx, status)
        ! The displacement of unknown k has the swept area Z_theta dR - R_theta dZ =
        ! cos(m theta - n nfp phi) (sin for k > size(kmode)), and among all dR, dZ with it
        ! the least sum of w |coefficient|^2, w = (1 + m^2 + (n nfp a/R)^2)^2. With C the
        ! map from the coefficients to those of the swept area it is
        !     W^-1 C^T (C W^-1 C^T)^-1 e_k.
        ! A displacement along the normal alone leaves the smooth poloidal angle of
        ! the surface where its curvature is high, and then needs many harmonics.
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: j
        real(dp), intent(out) :: dx(:, :, :)
        integer, intent(out) :: status
        real(dp), dimension(eq%map(1)%ntheta, eq%map(1)%nphi) :: rt, zt
        real(dp), allocatable :: c(:, :), s(:, :), weight(:)
        real(dp) :: aspect
        integer :: nu, nc, k, f, info
        interface
            subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
                import :: dp
                character, intent(in) :: uplo
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: info
            end subroutine
            subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
                import :: dp
                character, intent(in) :: transa, transb
                integer, intent(in) :: m, n, k, lda, ldb, ldc
                real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
                real(dp), intent(inout) :: c(ldc, *)
            end subroutine
        end interface
        nu = nunk(eq); nc = size(eq%x, 2)
        call tangent(eq%map(1), eq%x(:, :, j), rt, zt)
        associate (m => eq%map(1)%m, n => eq%map(1)%n*eq%map(1)%nfp)
            aspect = sqrt(sum(merge(sum(eq%x(:, :, j)**2, 2), 0.0_dp, m == 1))/2)/eq%x(1, 1, j)
            weight = 1/(1 + m**2 + (n*aspect)**2)**2
        end associate
        ! c(k, :) for the coefficients (mode, component), scaled by the root of 1/w
        allocate (c(nu, eq%nmode*nc), s(nu, nu))
        !$omp parallel do collapse(2)
        do f = 1, nc
            do k = 1, eq%nmode
                call swept_area(k, f, c(:, k + (f - 1)*eq%nmode))
                c(:, k + (f - 1)*eq%nmode) = c(:, k + (f - 1)*eq%nmode)*sqrt(weight(k))
            end do
        end do
        !$omp end parallel do
        call dgemm('N', 'T', nu, nu, size(c, 2), 1.0_dp, c, nu, c, nu, 0.0_dp, s, nu)
        call dposv('L', nu, size(c, 2), s, nu, c, nu, info)
        status = merge(MRX_EQ_OK, MRX_EQ_FAILED, info == 0)
        if (info /= 0) return
        do f = 1, nc
            do k = 1, eq%nmode
                dx(k, f, :) = c(:, k + (f - 1)*eq%nmode)*sqrt(weight(k))
            end do
        end do
    contains
        subroutine swept_area(k, f, rows)
            integer, intent(in) :: k, f
            real(dp), intent(out) :: rows(:)
            complex(dp) :: e(eq%nmode), grid(eq%map(1)%ntheta, eq%map(1)%nphi)
            e = 0
            e(k) = 1
            call sf_synthesize(eq%map(1), e, grid)
            ! components R cos, Z sin, R sin, Z cos
            select case (f)
            case (1)
                call force_rows(eq, real(grid)*zt, rows)
            case (2)
                call force_rows(eq, -aimag(grid)*rt, rows)
            case (3)
                call force_rows(eq, aimag(grid)*zt, rows)
            case default
                call force_rows(eq, -real(grid)*rt, rows)
            end select
        end subroutine
    end subroutine

    subroutine direction(eq, j, k, dx)
        ! dx(:, :): the surface coefficients of the displacement
        ! cos(m theta - n nfp phi) (Z_theta, -R_theta) of interface j for mode
        ! kmode(k), or for k > size(kmode) without stellarator symmetry sin(...)
        ! of mode kmode(k - size(kmode) + 1)
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: j, k
        real(dp), intent(out) :: dx(:, :)
        real(dp), dimension(eq%map(1)%ntheta, eq%map(1)%nphi) :: rt, zt, c
        integer :: nk
        complex(dp) :: e(eq%nmode), grid(eq%map(1)%ntheta, eq%map(1)%nphi)
        call tangent(eq%map(1), eq%x(:, :, j), rt, zt)
        e = 0
        nk = size(eq%kmode)
        if (k <= nk) then
            e(eq%kmode(k)) = 1
        else
            e(eq%kmode(k - nk + 1)) = 1
        end if
        call sf_synthesize(eq%map(1), e, grid)
        c = merge(real(grid), aimag(grid), k <= nk)
        dx = 0
        call project(eq%map(1), c*zt, .true., dx(:, 1))
        call project(eq%map(1), -c*rt, .false., dx(2:, 2))
        if (.not. eq%asym) return
        call project(eq%map(1), c*zt, .false., dx(2:, 3))
        call project(eq%map(1), -c*rt, .true., dx(:, 4))
    end subroutine

    pure integer function nif(eq)
        ! interfaces that move: all surfaces but the outermost, which moves only
        ! as plasma boundary in the X2 exterior
        type(mrx_equilibrium_t), intent(in) :: eq
        nif = eq%nreg - merge(0, 1, eq%exterior)
    end function

    pure integer function nsize(eq)
        ! interface unknowns, then mu_1..mu_N and psi_p,2..psi_p,N for (c)
        type(mrx_equilibrium_t), intent(in) :: eq
        nsize = nif(eq)*nunk(eq)
        if (eq%current) nsize = nsize + 2*eq%nreg - 1
    end function

    pure integer function crow(eq, i, inner)
        ! row of the circulation condition of region i at its outer or inner surface
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: i
        logical, intent(in) :: inner
        crow = nif(eq)*nunk(eq) + i
        if (inner) crow = nif(eq)*nunk(eq) + eq%nreg + i - 1
    end function

    subroutine mrx_eq_residual(eq, res, status, inside_only)
        ! res = f_i cos coefficients in units of <B^2/2> per interface, then
        ! for (c) the circulation misfits. inside_only leaves the force on a
        ! plasma boundary in the exterior at zero.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(out) :: res(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: inside_only
        real(dp), allocatable :: b1(:, :, :), b2(:, :, :), db(:, :, :), dy(:, :, :)
        real(dp), allocatable :: f(:, :)
        integer :: j, o
        logical :: outside
        real(dp) :: t0
        outside = eq%exterior
        if (present(inside_only)) outside = outside .and. .not. inside_only
        res = 0
        associate (m => eq%map(1))
            allocate (b1(m%ntheta, m%nphi, 3), b2(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3))
            allocate (f(m%ntheta, m%nphi), dy(m%nbasis, m%nmode, eq%reg(1)%nc))
        end associate
        dy = 0
        eq%force = 0
        if (allocated(eq%force_at)) deallocate (eq%force_at)
        allocate (eq%force_at(3, max(nif(eq), 1)))
        eq%force_at = 0
        do j = 1, eq%nreg - 1
            o = (j - 1)*nunk(eq)
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b1, db, status)
            if (status /= MRX_OK) return
            call mrx_surface_field_jvp(eq%reg(j + 1), eq%map(j + 1), 0.0_dp, dy, dy, b2, db, status)
            if (status /= MRX_OK) return
            f = (eq%pres(j + 1) + sum(b2**2, 3)/2 - eq%pres(j) - sum(b1**2, 3)/2)/eq%scale(j)
            eq%force = max(eq%force, maxval(abs(f)))
            associate (l => maxloc(abs(f)))
                eq%force_at(:, j) = [maxval(abs(f)), eq%map(1)%theta(l(1)), eq%map(1)%phi(l(2))]
            end associate
            call force_rows(eq, f, res(o + 1:o + nunk(eq)))
        end do
        if (outside) then
            j = eq%nreg
            o = (j - 1)*nunk(eq)
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b1, db, status)
            if (status /= MRX_OK) return
            t0 = wall()
            call mrx_exterior_pressure(eq%ext, eq%map(1), eq%x(:, :, j), f, status)
            eq%t_exterior = eq%t_exterior + wall() - t0
            if (status /= MRX_EXT_OK) then
                status = MRX_EQ_FAILED
                return
            end if
            f = (f - eq%pres(j) - sum(b1**2, 3)/2)/eq%scale(j)
            eq%force = max(eq%force, maxval(abs(f)))
            associate (l => maxloc(abs(f)))
                eq%force_at(:, j) = [maxval(abs(f)), eq%map(1)%theta(l(1)), eq%map(1)%phi(l(2))]
            end associate
            call force_rows(eq, f, res(o + 1:o + nunk(eq)))
        end if
        if (eq%current) then
            do j = 1, eq%nreg
                call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b1, db, status)
                res(crow(eq, j, .false.)) = (circulation(eq, j, b1) - eq%c_out(j))/eq%cscale(j)
                if (j == 1) cycle
                if (eq%vacuum .and. j == eq%nreg) then
                    res(crow(eq, j, .true.)) = (circulation_phi(eq, j, b1) - eq%c_phi)/eq%cphiscale
                    cycle
                end if
                call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 0.0_dp, dy, dy, b1, db, status)
                res(crow(eq, j, .true.)) = (circulation(eq, j - 1, b1) - eq%c_in(j))/eq%cscale(j - 1)
            end do
        end if
        status = MRX_EQ_OK
    end subroutine

    subroutine mrx_eq_jacobian(eq, jac, status, weight)
        ! jac(:, c) = d res/d unknown c, exact: interface columns from the
        ! shape response of the two neighbouring regions, mu and psi_p columns
        ! from the region's own response. weight(:, :, j) multiplies the force on
        ! interface j before its projection.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(out) :: jac(:, :)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: weight(:, :, :)
        type(sf_map_t) :: dmap
        real(dp), allocatable :: r(:), dy(:, :, :), dirs(:, :, :), zero(:, :), dga(:, :, :), dm(:, :, :)
        integer :: j, c, side, ireg, o, st, fail
        real(dp) :: t0
        t0 = wall()
        jac = 0
        fail = MRX_EQ_OK
        allocate (dirs(eq%nmode, size(eq%x, 2), nunk(eq)))
        ! The columns are independent: every thread solves with the shared
        ! read-only LU factors.
        do j = 1, nif(eq)
            o = (j - 1)*nunk(eq)
            call directions(eq, j, dirs, status)
            if (status /= MRX_EQ_OK) return
            !$omp parallel do schedule(dynamic) default(shared) &
            !$omp private(c, side, ireg, dmap, r, dy, zero, st, dga, dm) reduction(max:fail)
            do c = 1, nunk(eq)
                if (.not. allocated(zero)) allocate (zero(eq%nmode, size(eq%x, 2)), &
                    dy(eq%map(1)%nbasis, eq%nmode, eq%reg(1)%nc))
                zero = 0
                ! region j has interface j outside, region j + 1 inside
                do side = 0, 1
                    ireg = j + side
                    if (ireg > eq%nreg) exit
                    dmap = eq%map(ireg)
                    if (side == 0) then
                        call surface_map(eq, ireg, zero, dirs(:, :, c), dmap, st, linear=.true., ga=dga)
                    else
                        call surface_map(eq, ireg, dirs(:, :, c), zero, dmap, st, linear=.true., ga=dga)
                    end if
                    dm = map_derivative(eq, dmap, dga)
                    if (st /= MRX_EQ_OK) then
                        fail = max(fail, st)
                        exit
                    end if
                    allocate (r(eq%reg(ireg)%ndof))
                    call mrx_shape_action(eq%reg(ireg), eq%map(ireg), dm, r)
                    call mrx_response(eq%reg(ireg), r, dy, st)
                    deallocate (r)
                    if (st /= MRX_OK) then
                        fail = max(fail, MRX_EQ_FAILED)
                        exit
                    end if
                    call region_column(eq, ireg, dm, dy, j, dirs(:, :, c), jac(:, o + c), st, weight)
                    if (st /= MRX_EQ_OK) fail = max(fail, st)
                end do
            end do
            !$omp end parallel do
        end do
        status = fail
        eq%t_jacobian = eq%t_jacobian + wall() - t0
        t0 = wall()
        if (status == MRX_EQ_OK .and. eq%exterior) call exterior_columns(eq, jac, status)
        eq%t_exterior = eq%t_exterior + wall() - t0
        if (status /= MRX_EQ_OK) return
        if (eq%current) call constraint_columns(eq, jac, status)
    end subroutine

    subroutine mrx_eq_full_torus(eq, full, status)
        ! The same state as one period of the whole torus without stellarator symmetry, so
        ! that its displacements include all n and both parities. The field gets one more
        ! toroidal harmonic of the period than the displacements.
        type(mrx_equilibrium_t), intent(in) :: eq
        type(mrx_equilibrium_t), intent(out) :: full
        integer, intent(out) :: status
        type(sf_map_t) :: map
        real(dp), allocatable :: x(:, :, :), axis(:, :)
        integer :: k, l, ntor
        status = MRX_EQ_BAD_INPUT
        if (eq%vacuum .or. eq%exterior) return
        associate (m => eq%map(1))
            ntor = (m%ntor + 1)*m%nfp
            call sf_map_init(map, 1, m%mpol, ntor, m%nelem, m%degree, 0, 0, 0, status)
            if (status /= SF_OK) return
            allocate (x(map%nmode, 4, eq%nreg), axis(0:ntor, 4), source=0.0_dp)
            do k = 1, m%nmode
                do l = 1, map%nmode
                    if (map%m(l) == m%m(k) .and. map%n(l) == m%nfp*m%n(k)) &
                        x(l, :size(eq%x, 2), :) = eq%x(k, :, :)
                end do
            end do
            do k = 0, m%ntor
                axis(k*m%nfp, 1) = eq%raxis(k); axis(k*m%nfp, 2) = eq%zaxis(k)
                if (.not. eq%asym) cycle
                axis(k*m%nfp, 3) = eq%rsaxis(k); axis(k*m%nfp, 4) = eq%zcaxis(k)
            end do
            call mrx_eq_init(full, 1, m%mpol, ntor, m%nelem, m%degree, x, axis(:, 1), axis(:, 2), &
                eq%mu, eq%pres, eq%psi_t, eq%psi_p, status, rsaxis=axis(:, 3), zcaxis=axis(:, 4), &
                mint=maxval(m%m(eq%kmode)), swept=eq%swept)
            if (status /= MRX_EQ_OK) return
            full%kmode = pack(full%kmode, abs(full%map(1)%n(full%kmode)) <= m%ntor*m%nfp)
        end associate
    end subroutine

    subroutine mrx_eq_second_variation(eq, index, k, area, asymmetry, status)
        ! Second variation of the energy of the regions with the fluxes, the helicity and
        ! p V**index fixed in each of them (docs/equilibrium-mrxmhd.md, (8) and (9)). The
        ! unknowns are the interface displacements of directions(), k and area are per
        ! field period: 2 delta W = xi^T k xi, integral of (xi.n)^2 dS = xi^T area xi.
        ! asymmetry is that of k before it is symmetrized.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(in) :: index
        real(dp), allocatable, intent(out) :: k(:, :), area(:, :)
        real(dp), intent(out) :: asymmetry
        integer, intent(out) :: status
        real(dp), allocatable :: jac(:, :), w(:, :, :), column(:), volume(:), dv(:, :), &
            rt(:, :), zt(:, :), rp(:, :), zp(:, :), r(:, :), zero(:, :), dm(:, :, :), square(:, :)
        real(dp) :: cell, curvature, v
        integer :: nu, n, i, j, o, c
        status = MRX_EQ_BAD_INPUT
        if (eq%vacuum .or. eq%exterior .or. eq%nreg < 2) return
        nu = nunk(eq); n = (eq%nreg - 1)*nu
        associate (m => eq%map(1))
            allocate (jac(nsize(eq), nsize(eq)), w(m%ntheta, m%nphi, eq%nreg - 1), &
                rt(m%ntheta, m%nphi), zt(m%ntheta, m%nphi), column(nsize(eq)), &
                volume(eq%nreg), dv(n, eq%nreg), zero(eq%nmode, size(eq%x, 2)), &
                dm(m%nbasis, eq%nmode, merge(4, 2, eq%asym)))
            cell = 4*pi**2/m%nfp
        end associate
        allocate (k(n, n), area(n, n), source=0.0_dp)
        zero = 0; dm = 0; dv = 0; volume = 0
        ! dS.(dR, dZ) = R (Z_theta dR - R_theta dZ) dtheta dphi for a counterclockwise
        ! theta, the opposite for a clockwise one: w is its value for a unit displacement
        do i = 1, eq%nreg
            call tangent(eq%map(1), eq%x(:, :, i), rt, zt)
            call section(eq, i, r, rp, zp)
            v = cell*sum(r**2*zt)/(2*size(r))
            volume(i) = volume(i) + v
            if (i == eq%nreg) exit
            volume(i + 1) = volume(i + 1) - v
            w(:, :, i) = sign(1.0_dp, v)*r
            if (.not. eq%swept) w(:, :, i) = w(:, :, i)*(rt**2 + zt**2)
            o = (i - 1)*nu
            call force_rows(eq, w(:, :, i), dv(o + 1:o + nu, i))
            dv(o + 1:o + nu, i) = dv(o + 1:o + nu, i)*inner(eq, cell)
            dv(o + 1:o + nu, i + 1) = -dv(o + 1:o + nu, i)
            ! (xi.n)^2 dS = xi^2 w^2/|x_theta x x_phi| dtheta dphi
            square = w(:, :, i)**2/sqrt((r*zt)**2 + (r*rt)**2 + (zt*rp - rt*zp)**2)
            do c = 1, nu
                call force_rows(eq, square*pattern(eq, c), column(:nu))
                area(o + 1:o + nu, o + c) = column(:nu)*inner(eq, cell)
            end do
        end do
        volume = abs(volume)
        call mrx_eq_jacobian(eq, jac, status, w)
        if (status /= MRX_EQ_OK) return
        do i = 1, eq%nreg - 1
            o = (i - 1)*nu
            do c = 1, n
                k(o + 1:o + nu, c) = jac(o + 1:o + nu, c)*eq%scale(i)*inner(eq, cell)
            end do
        end do
        do i = 1, eq%nreg
            ! mu follows from the fixed helicity: the Schur complement in mu of
            ! W + mu (helicity term), whose mu mu entry is curvature.
            call mrx_helicity_curvature(eq%reg(i), curvature)
            curvature = curvature/eq%map(1)%nfp
            column = 0
            call region_column(eq, i, dm, eq%reg(i)%dy, 0, zero, column, status, w)
            if (status /= MRX_EQ_OK) return
            do j = 1, eq%nreg - 1
                o = (j - 1)*nu
                column(o + 1:o + nu) = column(o + 1:o + nu)*eq%scale(j)*inner(eq, cell)
            end do
            do c = 1, n
                k(:, c) = k(:, c) - column(:n)*column(c)/curvature &
                    + index*eq%pres(i)/volume(i)*dv(:, i)*dv(c, i)
            end do
        end do
        asymmetry = maxval(abs(k - transpose(k)))/maxval(abs(k))
        k = (k + transpose(k))/2
        area = (area + transpose(area))/2
    end subroutine

    pure function inner(eq, cell) result(f)
        ! factor from the coefficients of force_rows to integrals over a period
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: cell
        real(dp) :: f(nunk(eq))
        f = cell/2
        if (eq%kmode(1) == 1) f(1) = cell
    end function

    function pattern(eq, c) result(f)
        ! cos or sin of displacement c on the grid, as in direction()
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: c
        real(dp) :: f(eq%map(1)%ntheta, eq%map(1)%nphi)
        complex(dp) :: e(eq%nmode), grid(eq%map(1)%ntheta, eq%map(1)%nphi)
        integer :: nk
        nk = size(eq%kmode)
        e = 0
        if (c <= nk) then
            e(eq%kmode(c)) = 1
        else
            e(eq%kmode(c - nk + 1)) = 1
        end if
        call sf_synthesize(eq%map(1), e, grid)
        f = merge(real(grid), aimag(grid), c <= nk)
    end function

    subroutine section(eq, i, r, rp, zp)
        ! R and the derivatives of R and Z in phi on surface i
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: i
        real(dp), allocatable, intent(out) :: r(:, :), rp(:, :), zp(:, :)
        complex(dp) :: grid(eq%map(1)%ntheta, eq%map(1)%nphi), c(eq%nmode)
        real(dp) :: n(eq%nmode)
        n = eq%map(1)%n*eq%map(1)%nfp
        ! coefficients of the phase m theta - n phi, d/dphi cos = n sin
        c = eq%x(:, 1, i)
        call sf_synthesize(eq%map(1), c, grid); r = real(grid)
        c = n*eq%x(:, 1, i)
        call sf_synthesize(eq%map(1), c, grid); rp = aimag(grid)
        c = n*eq%x(:, 2, i)
        call sf_synthesize(eq%map(1), c, grid); zp = -real(grid)
        if (.not. eq%asym) return
        c = eq%x(:, 3, i)
        call sf_synthesize(eq%map(1), c, grid); r = r + aimag(grid)
        c = n*eq%x(:, 3, i)
        call sf_synthesize(eq%map(1), c, grid); rp = rp - real(grid)
        c = n*eq%x(:, 4, i)
        call sf_synthesize(eq%map(1), c, grid); zp = zp + aimag(grid)
    end subroutine

    subroutine exterior_columns(eq, jac, status)
        ! Exterior part of the plasma-boundary columns: the exact derivative of
        ! the projected B^2/2 of the X2 field along all directions at once.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(inout) :: jac(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: dx(:, :, :), e(:, :), de(:, :, :), col(:)
        integer :: c, o, nu
        o = (eq%nreg - 1)*nunk(eq); nu = nunk(eq)
        allocate (dx(eq%nmode, size(eq%x, 2), nu), col(nu))
        allocate (e(eq%map(1)%ntheta, eq%map(1)%nphi))
        allocate (de(eq%map(1)%ntheta, eq%map(1)%nphi, nu))
        call directions(eq, eq%nreg, dx, status)
        if (status /= MRX_EQ_OK) return
        call mrx_exterior_pressure_jvp(eq%ext, eq%map(1), eq%x(:, :, eq%nreg), dx, e, de, status)
        if (status /= MRX_EXT_OK) then
            status = MRX_EQ_FAILED
            return
        end if
        do c = 1, nu
            de(:, :, c) = de(:, :, c)/eq%scale(eq%nreg)
            call force_rows(eq, de(:, :, c), col)
            jac(o + 1:o + nu, o + c) = jac(o + 1:o + nu, o + c) + col
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine region_column(eq, ireg, dmap, dy, moved, dx, col, status, weight)
        ! Add to col the change of the force at the surfaces of region ireg and
        ! of its circulations when its map changes by dmap and its potential
        ! by dy; surface moved (0: none) changes by dx.
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, moved
        real(dp), intent(in) :: dmap(:, :, :), dy(:, :, :), dx(:, :)
        real(dp), intent(inout) :: col(:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: weight(:, :, :)
        real(dp), allocatable :: b(:, :, :), db(:, :, :), rt(:, :), zt(:, :), drt(:, :), dzt(:, :)
        real(dp), allocatable :: tmp(:), f(:, :)
        real(dp) :: rho, dc
        integer :: iface, o
        associate (m => eq%map(1))
            allocate (b(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3), tmp(nunk(eq)))
            allocate (rt(m%ntheta, m%nphi), zt(m%ntheta, m%nphi), drt(m%ntheta, m%nphi), &
                      dzt(m%ntheta, m%nphi))
        end associate
        ! the two surfaces of region ireg: ireg - 1 (rho = 0) and ireg (rho = 1)
        do iface = ireg - 1, ireg
            if (iface < 1) cycle
            rho = merge(1.0_dp, 0.0_dp, iface == ireg)
            call mrx_surface_field_jvp(eq%reg(ireg), eq%map(ireg), rho, dmap, dy, b, db, status)
            if (status /= MRX_OK) return
            if (iface <= nif(eq)) then
                ! B^2/2 outside the interface counts +, inside -
                o = (iface - 1)*nunk(eq)
                f = merge(-1, 1, iface == ireg)*sum(b*db, 3)/eq%scale(iface)
                if (present(weight)) f = f*weight(:, :, iface)
                call force_rows(eq, f, tmp)
                col(o + 1:o + nunk(eq)) = col(o + 1:o + nunk(eq)) + tmp
            end if
            if (eq%current .and. eq%vacuum .and. ireg == eq%nreg) then
                ! vacuum: poloidal and toroidal circulation at the fixed outer surface
                if (iface == ireg) then
                    call tangent(eq%map(1), eq%x(:, :, iface), rt, zt)
                    dc = 2*pi*sum(db(:, :, 1)*rt + db(:, :, 3)*zt)/size(rt)/eq%cscale(iface)
                    col(crow(eq, ireg, .false.)) = col(crow(eq, ireg, .false.)) + dc
                    col(crow(eq, ireg, .true.)) = col(crow(eq, ireg, .true.)) &
                        + circulation_phi(eq, iface, db)/eq%cphiscale
                end if
            else if (eq%current) then
                call tangent(eq%map(1), eq%x(:, :, iface), rt, zt)
                drt = 0; dzt = 0
                if (iface == moved) call tangent(eq%map(1), dx, drt, dzt)
                dc = 2*pi*sum(db(:, :, 1)*rt + db(:, :, 3)*zt + b(:, :, 1)*drt + b(:, :, 3)*dzt) &
                    /size(rt)/eq%cscale(iface)
                col(crow(eq, ireg, iface /= ireg)) = col(crow(eq, ireg, iface /= ireg)) + dc
            end if
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine mrx_eq_check(eq, stride, h, err, status)
        ! max over every stride-th column of |J_c - (res(+h) - res(-h))/2h| /
        ! max |J_c|: the central-difference check of the exact Jacobian.
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(in) :: stride
        real(dp), intent(in) :: h
        real(dp), intent(out) :: err
        integer, intent(out) :: status
        type(mrx_equilibrium_t) :: tmp
        real(dp), allocatable :: jac(:, :), rp(:), rm(:)
        integer :: n, c, sgn
        n = nsize(eq)
        allocate (jac(n, n), rp(n), rm(n))
        call mrx_eq_jacobian(eq, jac, status)
        if (status /= MRX_EQ_OK) return
        err = 0
        do c = 1, n, stride
            do sgn = -1, 1, 2
                tmp = eq
                call perturb(tmp, c, sgn*h, status)
                if (status == MRX_EQ_OK) call rebuild(tmp, status)
                if (status /= MRX_EQ_OK) return
                if (sgn < 0) then
                    call mrx_eq_residual(tmp, rm, status)
                else
                    call mrx_eq_residual(tmp, rp, status)
                end if
            end do
            if (maxval(abs(jac(:, c))) > 0) &
                err = max(err, maxval(abs((rp - rm)/(2*h) - jac(:, c)))/maxval(abs(jac(:, c))))
        end do
        call rebuild(eq, status)
    end subroutine

    subroutine perturb(eq, c, h, status)
        ! unknown c += h
        type(mrx_equilibrium_t), intent(inout) :: eq
        integer, intent(in) :: c
        real(dp), intent(in) :: h
        integer, intent(out) :: status
        real(dp) :: dx(eq%nmode, size(eq%x, 2), nunk(eq))
        integer :: j, o
        status = MRX_EQ_OK
        if (c <= nif(eq)*nunk(eq)) then
            j = (c - 1)/nunk(eq) + 1
            call directions(eq, j, dx, status)
            if (status /= MRX_EQ_OK) return
            eq%x(:, :, j) = eq%x(:, :, j) + h*dx(:, :, c - (j - 1)*nunk(eq))
            return
        end if
        o = c - nif(eq)*nunk(eq)
        if (eq%vacuum .and. o == eq%nreg) then
            eq%psi_t(o) = eq%psi_t(o) + h
        else if (o <= eq%nreg) then
            eq%mu(o) = eq%mu(o) + h
        else
            eq%psi_p(o - eq%nreg + 1) = eq%psi_p(o - eq%nreg + 1) + h
        end if
    end subroutine

    subroutine mrx_eq_circulations(eq, c_out, c_in, status)
        ! circulations just inside every surface and just outside every interface
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(out) :: c_out(:), c_in(:)
        integer, intent(out) :: status
        real(dp), allocatable :: b(:, :, :), db(:, :, :), dy(:, :, :)
        integer :: j
        associate (m => eq%map(1))
            allocate (b(m%ntheta, m%nphi, 3), db(m%ntheta, m%nphi, 3), &
                      dy(m%nbasis, m%nmode, eq%reg(1)%nc))
        end associate
        dy = 0
        c_in = 0
        do j = 1, eq%nreg
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 1.0_dp, dy, dy, b, db, status)
            if (status /= MRX_OK) return
            c_out(j) = circulation(eq, j, b)
            if (j == 1) cycle
            call mrx_surface_field_jvp(eq%reg(j), eq%map(j), 0.0_dp, dy, dy, b, db, status)
            if (status /= MRX_OK) return
            c_in(j) = circulation(eq, j - 1, b)
        end do
        status = MRX_EQ_OK
    end subroutine

    real(dp) function circulation_phi(eq, iface, b) result(c)
        ! oint B . dX/dphi dphi averaged over theta on surface iface,
        ! dX/dphi = R_phi e_R + R e_phi + Z_phi e_Z
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: iface
        real(dp), intent(in) :: b(:, :, :)
        real(dp) :: r(size(b, 1), size(b, 2)), rp(size(b, 1), size(b, 2)), zp(size(b, 1), size(b, 2))
        complex(dp) :: c1(eq%nmode), grid(size(b, 1), size(b, 2))
        c1 = eq%x(:, 1, iface)
        call sf_synthesize(eq%map(1), c1, grid)
        r = real(grid)
        c1 = cmplx(0, -eq%map(1)%n*eq%map(1)%nfp, dp)*eq%x(:, 1, iface)
        call sf_synthesize(eq%map(1), c1, grid)
        rp = real(grid)
        c1 = cmplx(-eq%map(1)%n*eq%map(1)%nfp, 0, dp)*eq%x(:, 2, iface)
        call sf_synthesize(eq%map(1), c1, grid)
        zp = real(grid)
        if (eq%asym) then
            ! R sin: R = Im, R_phi = -nN rs cos; Z cos: Z = Re, Z_phi = nN zc sin
            c1 = eq%x(:, 3, iface)
            call sf_synthesize(eq%map(1), c1, grid)
            r = r + aimag(grid)
            c1 = cmplx(0, -eq%map(1)%n*eq%map(1)%nfp, dp)*eq%x(:, 3, iface)
            call sf_synthesize(eq%map(1), c1, grid)
            rp = rp + aimag(grid)
            c1 = cmplx(0, -eq%map(1)%n*eq%map(1)%nfp, dp)*eq%x(:, 4, iface)
            call sf_synthesize(eq%map(1), c1, grid)
            zp = zp + real(grid)
        end if
        c = 2*pi*sum(b(:, :, 1)*rp + b(:, :, 2)*r + b(:, :, 3)*zp)/size(r)
    end function

    real(dp) function circulation(eq, iface, b) result(c)
        ! oint B . dX/dtheta dtheta averaged over phi on surface iface
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: iface
        real(dp), intent(in) :: b(:, :, :)
        real(dp) :: rt(size(b, 1), size(b, 2)), zt(size(b, 1), size(b, 2))
        call tangent(eq%map(1), eq%x(:, :, iface), rt, zt)
        c = 2*pi*sum(b(:, :, 1)*rt + b(:, :, 3)*zt)/size(rt)
    end function

    subroutine mrx_eq_solve(eq, tol, max_iter, iterations, status, verbose)
        ! Newton with backtracking on |res| until every resolved coefficient is
        ! at most tol. eq%force, the pointwise max |f|/<B^2/2>, also contains
        ! the unresolved harmonics and is the discretisation error of the
        ! balance, not a stop criterion.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(in) :: tol
        integer, intent(in) :: max_iter
        integer, intent(out) :: iterations, status
        logical, intent(in), optional :: verbose
        real(dp), allocatable :: res(:), trial(:), jac(:, :), step(:, :), x0(:, :, :)
        real(dp), allocatable :: mu0(:), pp0(:), dirs(:, :, :, :)
        integer, allocatable :: piv(:)
        real(dp) :: norm0, t, pt0, lambda
        real(dp), allocatable :: j0(:, :), a(:, :)
        logical :: accepted, lm_used
        integer :: n, it, info, j, ls, o, stall
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine
        end interface
        n = nsize(eq)
        allocate (res(n), trial(n), jac(n, n), step(n, 1), piv(n))
        iterations = 0
        lambda = 1e-6_dp
        lm_used = .false.
        stall = 0
        if (eq%current) then
            call constraint_solve(eq, tol, max_iter, status)
            if (status /= MRX_EQ_OK) return
        end if
        call mrx_eq_residual(eq, res, status)
        if (status /= MRX_EQ_OK) return
        do it = 1, max_iter
            if (present(verbose)) then
                if (verbose) print '(a,i3,a,2es10.3,a,es10.3)', 'mrx newton ', it - 1, &
                    '  max resolved force, circulation ', part_norms(eq, res), &
                    '  pointwise max|f|/<B^2/2> ', eq%force
            end if
            if (maxval(abs(res)) <= tol) then
                status = MRX_EQ_OK
                return
            end if
            call mrx_eq_jacobian(eq, jac, status)
            if (status /= MRX_EQ_OK) return
            j0 = jac
            step(:, 1) = -res
            call dgesv(n, 1, jac, n, piv, step, n, info)
            if (info /= 0) then
                status = MRX_EQ_FAILED
                return
            end if
            norm0 = norm2(res)
            x0 = eq%x; mu0 = eq%mu; pp0 = eq%psi_p; pt0 = eq%psi_t(eq%nreg)
            if (.not. allocated(dirs)) allocate (dirs(eq%nmode, size(eq%x, 2), nunk(eq), max(nif(eq), 1)))
            do j = 1, nif(eq)
                call directions(eq, j, dirs(:, :, :, j), status)
                if (status /= MRX_EQ_OK) return
            end do
            ! Newton with backtracking down to 1/128 of the step, 1/8 once
            ! Levenberg-Marquardt has been needed
            t = 1
            accepted = .false.
            do ls = 1, merge(4, 8, lm_used)
                call try_step(t*step(:, 1))
                if (accepted) exit
                t = t/2
            end do
            ! Levenberg-Marquardt where Newton fails, as near a resonant interface
            ! whose deformation barely changes the force: (J^T J + lambda diag) s
            ! = -J^T r, lambda kept between iterations and lowered after success
            if (.not. accepted) lm_used = .true.
            do ls = 1, 14
                if (accepted) exit
                a = matmul(transpose(j0), j0)
                do j = 1, n
                    a(j, j) = a(j, j)*(1 + lambda)
                end do
                step(:, 1) = -matmul(transpose(j0), res)
                call dgesv(n, 1, a, n, piv, step, n, info)
                if (info /= 0) exit
                call try_step(step(:, 1))
                if (present(verbose)) then
                    if (verbose) print '(a,es9.2,a,es10.3)', '   Levenberg-Marquardt lambda ', lambda, &
                        '  |res| ', merge(norm2(trial), -1.0_dp, status == MRX_EQ_OK)
                end if
                if (accepted) then
                    lambda = max(lambda/10, 1e-12_dp)
                else
                    lambda = lambda*10
                end if
            end do
            if (.not. accepted) then
                status = MRX_EQ_NOT_CONVERGED
                return
            end if
            ! a plateau: three steps that each remove less than 1 % of |res|
            stall = merge(stall + 1, 0, norm2(trial) > 0.99_dp*norm0)
            res = trial
            iterations = it
            if (stall >= 3) then
                if (present(verbose)) then
                    if (verbose) print '(a,es10.3)', 'mrx newton stalled at max resolved ', maxval(abs(res))
                end if
                status = MRX_EQ_NOT_CONVERGED
                return
            end if
        end do
        status = MRX_EQ_NOT_CONVERGED
    contains
        subroutine try_step(dz)
            ! state at x0 + dz; accepted when |res| decreases
            real(dp), intent(in) :: dz(:)
            integer :: jj, oo, ff
            do jj = 1, nif(eq)
                oo = (jj - 1)*nunk(eq)
                do ff = 1, size(eq%x, 2)
                    eq%x(:, ff, jj) = x0(:, ff, jj) + matmul(dirs(:, ff, :, jj), dz(oo + 1:oo + nunk(eq)))
                end do
            end do
            if (eq%current) then
                oo = nif(eq)*nunk(eq)
                eq%mu = mu0 + dz(oo + 1:oo + eq%nreg)
                eq%psi_p(2:) = pp0(2:) + dz(oo + eq%nreg + 1:n)
                if (eq%vacuum) then
                    eq%mu(eq%nreg) = 0
                    eq%psi_t(eq%nreg) = pt0 + dz(oo + eq%nreg)
                end if
            end if
            call rebuild(eq, status)
            if (status == MRX_EQ_OK) call mrx_eq_residual(eq, trial, status)
            accepted = status == MRX_EQ_OK
            if (accepted) accepted = norm2(trial) < norm0
        end subroutine
    end subroutine

    subroutine mrx_eq_poincare(eq, ireg, rho0, theta0, nperiod, nstep, pts, status, tangent)
        ! Field line of region ireg from (rho0, theta0) at phi = 0: RK4 in phi
        ! on d(rho, theta)/dphi = (b^rho, b^theta)/b^phi with nstep steps per
        ! field period. pts(:, k) = (R, Z, rho, theta) after k periods, the
        ! section phi = 0 by the field-period symmetry. Lines stay in their
        ! region (B.n = 0 on the interfaces). tangent: the exact Jacobian of
        ! the last (rho, theta) with respect to (rho0, theta0).
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, nperiod, nstep
        real(dp), intent(in) :: rho0, theta0
        real(dp), intent(out) :: pts(:, :)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: tangent(2, 2)
        real(dp) :: y(2), b(3), rz(2)
        integer :: ip
        y = [rho0, theta0]
        if (present(tangent)) tangent = reshape([1, 0, 0, 1], [2, 2])
        do ip = 1, nperiod
            call follow(eq, ireg, y, 0.0_dp, 2*pi/eq%map(ireg)%nfp, nstep, status, tangent)
            if (status /= MRX_OK) return
            call mrx_point_b(eq%reg(ireg), eq%map(ireg), min(max(y(1), 0.0_dp), 1.0_dp), y(2), &
                             0.0_dp, b, rz, status)
            if (status /= MRX_OK) return
            pts(:, ip) = [rz, y(1), modulo(y(2), 2*pi)]
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine mrx_eq_traced_start(nfp, mpol, ntor, nelem, degree, edge, raxis, zaxis, fraction, &
            x, status)
        ! Interfaces x(:, :, i) that enclose the fraction(i) of the toroidal flux: flux
        ! surfaces of the field without current in the whole volume inside edge. They are
        ! the equilibrium without pressure and current, and the start where the interfaces
        ! of an input lie too far from the surfaces for Newton. Their angle is that of the
        ! map of the volume, which ends at the points of edge. Status MRX_EQ_FAILED: the
        ! field has no such surface around the axis raxis, zaxis of the map.
        integer, intent(in) :: nfp, mpol, ntor, nelem, degree
        real(dp), intent(in) :: edge(:, :), fraction(:)
        real(dp), intent(inout) :: raxis(0:), zaxis(0:)
        real(dp), intent(out) :: x(:, :, :)
        integer, intent(out) :: status
        type(mrx_equilibrium_t) :: eq
        real(dp), allocatable :: rho(:, :), r(:, :), z(:, :), c(:)
        real(dp) :: lo, hi, mid, flux, b(3), rz(2)
        integer :: i, j, k, it, st
        ! The second pass has the axis of the map on the magnetic axis of the first.
        do it = 1, 2
            call mrx_eq_init(eq, nfp, mpol, ntor, nelem, degree, reshape(edge, [size(edge, 1), 2, 1]), &
                raxis, zaxis, [0.0_dp], [0.0_dp], [1.0_dp], [0.0_dp], status, &
                c_out=[0.0_dp], c_in=[0.0_dp])
            if (status == MRX_EQ_OK) call mrx_eq_solve(eq, 1e-10_dp, 5, i, status)
            if (status == MRX_EQ_OK .and. it == 1) call magnetic_axis(eq, raxis, zaxis, status)
            if (status /= MRX_EQ_OK) return
        end do
        status = MRX_EQ_FAILED
        associate (m => eq%map(1))
            allocate (rho(m%ntheta, m%nphi), r(m%ntheta, m%nphi), z(m%ntheta, m%nphi), c(m%nmode))
            do i = 1, size(fraction)
                lo = 0; hi = 1
                do it = 1, 20
                    mid = (lo + hi)/2
                    call surface(eq, mid, c, flux)
                    if (flux < fraction(i)) lo = mid
                    if (flux >= fraction(i)) hi = mid
                end do
                call surface(eq, hi, c, flux)
                if (abs(flux/fraction(i) - 1) > 1e-2_dp) return
                do k = 1, m%nphi
                    do j = 1, m%ntheta
                        rho(j, k) = sum(c*cos(m%m*m%theta(j) - m%n*nfp*m%phi(k)))
                        call mrx_point_b(eq%reg(1), m, rho(j, k), m%theta(j), m%phi(k), b, rz, st)
                        if (st /= MRX_OK) return
                        r(j, k) = rz(1); z(j, k) = rz(2)
                    end do
                end do
                x(:, :, i) = 0
                call project(m, r, .true., x(:, 1, i))
                call project(m, z, .false., x(2:, 2, i))
            end do
        end associate
        status = MRX_EQ_OK
    end subroutine

    subroutine magnetic_axis(eq, raxis, zaxis, status)
        ! Cos R and sin(-n nfp phi) Z coefficients of the closed line of region 1 that repeats
        ! in every period and crosses Z = 0 at phi = 0.
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(out) :: raxis(0:), zaxis(0:)
        integer, intent(out) :: status
        integer, parameter :: scan = 40, steps = 64
        real(dp) :: y(2), y0(2), b(3), here(2), there(2), best, s, t(2, 2), dphi, phi, move(2), det
        integer :: i, k, n, np
        best = huge(best)
        dphi = 2*pi/eq%map(1)%nfp
        do i = -scan, scan
            if (i == 0) cycle
            y = [0.9_dp*abs(i)/scan, merge(0.0_dp, pi, i > 0)]
            y0 = y
            call mrx_point_b(eq%reg(1), eq%map(1), y(1), y(2), 0.0_dp, b, here, status)
            call follow(eq, 1, y, 0.0_dp, dphi, steps, status)
            if (status /= MRX_OK) return
            call mrx_point_b(eq%reg(1), eq%map(1), min(y(1), 1.0_dp), y(2), 0.0_dp, b, there, status)
            s = norm2(there - here)
            if (s < best) then
                best = s; move = y0
            end if
        end do
        y0 = move
        do i = 1, 30
            y = y0; t = reshape([1, 0, 0, 1], [2, 2])
            call follow(eq, 1, y, 0.0_dp, dphi, steps, status, t)
            if (status /= MRX_OK) return
            y = y - y0; y(2) = modulo(y(2) + pi, 2*pi) - pi
            t(1, 1) = t(1, 1) - 1; t(2, 2) = t(2, 2) - 1
            det = t(1, 1)*t(2, 2) - t(1, 2)*t(2, 1)
            move = -[t(2, 2)*y(1) - t(1, 2)*y(2), -t(2, 1)*y(1) + t(1, 1)*y(2)]/det
            if (abs(move(1)) > 0.05_dp) move = move*0.05_dp/abs(move(1))
            y0 = y0 + move
            if (maxval(abs(move)) < 1e-10_dp) exit
        end do
        status = MRX_EQ_FAILED
        if (i > 30 .or. y0(1) <= 0 .or. y0(1) >= 1) return
        np = 4*ubound(raxis, 1) + 1
        raxis = 0; zaxis = 0
        do k = 0, np - 1
            phi = k*dphi/np
            call mrx_point_b(eq%reg(1), eq%map(1), y0(1), y0(2), phi, b, here, i)
            if (i /= MRX_OK) return
            do n = 0, ubound(raxis, 1)
                raxis(n) = raxis(n) + here(1)*cos(n*eq%map(1)%nfp*phi)*merge(1, 2, n == 0)/np
                zaxis(n) = zaxis(n) - here(2)*sin(n*eq%map(1)%nfp*phi)*2/np
            end do
            call follow(eq, 1, y0, phi, phi + dphi/np, steps, i)
            if (i /= MRX_OK) return
        end do
        status = MRX_EQ_OK
    end subroutine

    subroutine surface(eq, rho0, c, flux)
        ! Cosine series rho(theta, phi) of the surface of the line through (rho0, theta = 0,
        ! phi = 0) in region 1 and the toroidal flux inside it, 0 if the line does not
        ! encircle the axis of the map or its points do not lie on one surface.
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: rho0
        real(dp), intent(out) :: c(:), flux
        integer, parameter :: periods = 120, radii = 24
        real(dp), allocatable :: a(:, :), d(:, :), point(:)
        real(dp) :: y(2), dphi
        real(dp) :: g(size(c), size(c)), rhs(size(c), 1), th, b(3), rz(2), at
        integer :: i, j, k, st, piv(size(c)), info, planes, steps
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine
        end interface
        flux = 0; c = 0
        y = [rho0, 0.0_dp]
        associate (m => eq%map(1))
            ! more planes than 2 ntor, so that no two harmonics agree on all of them
            planes = 3*m%ntor + 2
            steps = max(4, 64/planes)
            allocate (a(periods*planes, size(c)), d(periods*planes, 1), point(periods*planes))
            dphi = 2*pi/(m%nfp*planes)
            do i = 1, size(d)
                a(i, :) = cos(m%m*y(2) - m%n*m%nfp*(i - 1)*dphi)
                d(i, 1) = y(1); point(i) = modulo(y(2), 2*pi)
                call follow(eq, 1, y, (i - 1)*dphi, i*dphi, steps, st)
                if (st /= MRX_OK) return
            end do
            do i = 1, 12
                if (.not. any(int(point*12/(2*pi)) == i - 1)) return
            end do
            g = matmul(transpose(a), a)
            rhs = matmul(transpose(a), d)
            do k = 1, size(c)
                g(k, k) = g(k, k) + 1e-10_dp*size(d)
            end do
            call dgesv(size(c), 1, g, size(c), piv, rhs, size(c), info)
            if (info /= 0) return
            c = rhs(:, 1)
            if (maxval(abs(matmul(a, c) - d(:, 1))) > 0.05_dp*rho0) return
            do j = 0, m%ntheta - 1
                th = 2*pi*j/m%ntheta
                at = sum(c*cos(m%m*th))
                do k = 1, radii
                    call mrx_point_b(eq%reg(1), m, at*(k - 0.5_dp)/radii, th, 0.0_dp, b, rz, st)
                    if (st /= MRX_OK) return
                    flux = flux + b(3)*at/radii*2*pi/m%ntheta
                end do
            end do
        end associate
        flux = abs(flux)
    end subroutine

    subroutine follow(eq, ireg, y, phi0, phi1, nstep, status, tangent)
        ! y = (rho, theta) from phi0 to phi1 in nstep RK4 steps. With tangent,
        ! also tangent <- D tangent for the Jacobian D of this discrete map,
        ! exact by differentiating every RK4 stage.
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, nstep
        real(dp), intent(inout) :: y(2)
        real(dp), intent(in) :: phi0, phi1
        integer, intent(out) :: status
        real(dp), intent(inout), optional :: tangent(2, 2)
        real(dp) :: k1(2), k2(2), k3(2), k4(2), h, phi, b(3), rz(2)
        real(dp) :: j1(2, 2), j2(2, 2), j3(2, 2), j4(2, 2), m(2, 2)
        real(dp) :: l1(2, 2), l2(2, 2), l3(2, 2), l4(2, 2)
        integer :: is
        h = (phi1 - phi0)/nstep
        phi = phi0
        status = MRX_OK
        if (present(tangent)) then
            m = tangent
            do is = 1, nstep
                call rhs_jacobian(phi, y, k1, j1)
                l1 = matmul(j1, m)
                call rhs_jacobian(phi + h/2, y + h/2*k1, k2, j2)
                l2 = matmul(j2, m + h/2*l1)
                call rhs_jacobian(phi + h/2, y + h/2*k2, k3, j3)
                l3 = matmul(j3, m + h/2*l2)
                call rhs_jacobian(phi + h, y + h*k3, k4, j4)
                l4 = matmul(j4, m + h*l3)
                if (status /= MRX_OK) return
                y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
                m = m + h/6*(l1 + 2*l2 + 2*l3 + l4)
                phi = phi + h
            end do
            tangent = m
            return
        end if
        do is = 1, nstep
            call rhs(phi, y, k1)
            call rhs(phi + h/2, y + h/2*k1, k2)
            call rhs(phi + h/2, y + h/2*k2, k3)
            call rhs(phi + h, y + h*k3, k4)
            if (status /= MRX_OK) return
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
            phi = phi + h
        end do
    contains
        subroutine rhs_jacobian(ph, yy, dy, jac)
            ! dy = b(1:2)/b^phi and jac = d dy / d yy; the clamp of rho to
            ! [0, 1] makes the rho column vanish outside.
            real(dp), intent(in) :: ph, yy(2)
            real(dp), intent(out) :: dy(2), jac(2, 2)
            real(dp) :: db(3, 2)
            integer :: st, j
            call mrx_point_b_jacobian(eq%reg(ireg), eq%map(ireg), min(max(yy(1), 0.0_dp), 1.0_dp), &
                                      yy(2), ph, b, db, st)
            if (st /= MRX_OK) status = st
            dy = b(1:2)/b(3)
            do j = 1, 2
                jac(:, j) = (db(1:2, j) - dy*db(3, j))/b(3)
            end do
            if (yy(1) < 0 .or. yy(1) > 1) jac(:, 1) = 0
        end subroutine
        subroutine rhs(ph, yy, dy)
            real(dp), intent(in) :: ph, yy(2)
            real(dp), intent(out) :: dy(2)
            integer :: st
            call mrx_point_b(eq%reg(ireg), eq%map(ireg), min(max(yy(1), 0.0_dp), 1.0_dp), yy(2), &
                             ph, b, rz, st)
            if (st /= MRX_OK) status = st
            dy = b(1:2)/b(3)
        end subroutine
    end subroutine

    subroutine mrx_eq_periodic_orbits(eq, ireg, theta0, nscan, nstep, orbits, norb, status)
        ! Periodic orbits of one toroidal turn through the symmetry line
        ! theta = theta0 (0 or pi) at phi = 0 of region ireg. Stellarator
        ! symmetry maps (rho, theta, phi) to (rho, -theta, -phi), so an orbit
        ! started on a symmetry line closes iff it meets one at phi = pi:
        ! the roots of sin(theta(pi) - theta0) in rho, bracketed on nscan
        ! points and refined by bisection. A sign change also occurs where
        ! theta(pi) is not continuous in rho, as for lines that pass the
        ! coordinate origin of the axis region when the magnetic axis is off
        ! it, so a root counts only if the full turn returns to it within
        ! closure_tol. orbits(:, i) = (rho, theta0, R, Z, residue), Greene's
        ! residue (2 - tr M)/4 of the full-turn tangent map M: 0 < residue < 1
        ! for an O-point, < 0 for an X-point.
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, nscan, nstep
        real(dp), intent(in) :: theta0
        real(dp), intent(out) :: orbits(:, :)
        integer, intent(out) :: norb, status
        real(dp), parameter :: closure_tol = 1e-5_dp
        real(dp) :: g(nscan), rho(nscan), a, c, ga, gc, mid, gm, mm(2, 2), y(2), b(3), rz(2)
        integer :: i, it, st
        norb = 0
        rho = [((i - 0.5_dp)/nscan, i=1, nscan)]
        do i = 1, nscan
            g(i) = half_turn(rho(i))
        end do
        do i = 1, nscan - 1
            ! not also NaN, where a line failed
            if (.not. g(i)*g(i + 1) <= 0 .or. norb == size(orbits, 2)) cycle
            ! sin changes sign also where theta(pi) - theta0 jumps by 2 pi between lines
            if (abs(g(i) - g(i + 1)) > 1) cycle
            a = rho(i); c = rho(i + 1); ga = g(i); gc = g(i + 1)
            do it = 1, 60
                mid = (a + c)/2
                gm = half_turn(mid)
                if (gm*ga <= 0) then
                    c = mid; gc = gm
                else
                    a = mid; ga = gm
                end if
            end do
            mid = (a + c)/2
            y = [mid, theta0]
            mm = reshape([1, 0, 0, 1], [2, 2])
            call follow(eq, ireg, y, 0.0_dp, 2*pi, nstep*eq%map(ireg)%nfp, st, mm)
            if (st /= MRX_OK) cycle
            if (.not. abs(y(1) - mid) + abs(sin(y(2) - theta0)) < closure_tol) cycle
            if (.not. abs(mm(1, 1) + mm(2, 2)) < huge(1.0_dp)) cycle
            call mrx_point_b(eq%reg(ireg), eq%map(ireg), mid, theta0, 0.0_dp, b, rz, st)
            if (st /= MRX_OK) cycle
            norb = norb + 1
            orbits(:, norb) = [mid, theta0, rz, (2 - mm(1, 1) - mm(2, 2))/4]
        end do
        status = MRX_EQ_OK
    contains
        real(dp) function half_turn(r0) result(gg)
            ! NaN where the line fails
            real(dp), intent(in) :: r0
            real(dp) :: yy(2)
            integer :: sh
            yy = [r0, theta0]
            call follow(eq, ireg, yy, 0.0_dp, pi, nstep*eq%map(ireg)%nfp/2, sh)
            gg = sin(yy(2) - theta0)
            if (sh /= MRX_OK) gg = ieee_value(gg, ieee_quiet_nan)
        end function
    end subroutine

    subroutine mrx_eq_fixed_points(eq, ireg, nturn, nstep, orbits, norb, status)
        ! Periodic orbits of nturn toroidal turns in region ireg without
        ! assuming stellarator symmetry: Newton on P(y) - y - (0, 2 pi q) for the
        ! nturn-turn map P in y = (rho, theta) at phi = 0, q the nearest integer
        ! of the theta advance and the exact tangent map M, from a
        ! 9 x 8 grid of seeds; duplicates within 1e-6 are dropped.
        ! orbits(:, i) = (rho, theta, R, Z, residue), Greene's residue
        ! (2 - tr M)/4: 0 < residue < 1 for an O-point, < 0 for an X-point.
        type(mrx_equilibrium_t), intent(in) :: eq
        integer, intent(in) :: ireg, nturn, nstep
        real(dp), intent(out) :: orbits(:, :)
        integer, intent(out) :: norb, status
        real(dp) :: y(2), f(2), mm(2, 2), dy(2), det, q, b(3), rz(2)
        integer :: is, it_, i, ok
        norb = 0
        status = MRX_EQ_OK
        do is = 0, 71
            y = [0.1_dp*(mod(is, 9) + 1), 2*pi*(is/9)/8.0_dp]
            ok = 0
            do it_ = 1, 30
                call turn_map(y, f, mm)
                if (status /= MRX_OK) exit
                q = 2*pi*nint((f(2) - y(2))/(2*pi))
                f = f - y - [0.0_dp, q]
                ! Newton on (M - 1) dy = -f
                mm(1, 1) = mm(1, 1) - 1; mm(2, 2) = mm(2, 2) - 1
                det = mm(1, 1)*mm(2, 2) - mm(1, 2)*mm(2, 1)
                if (abs(det) <= 0) exit
                dy = -[mm(2, 2)*f(1) - mm(1, 2)*f(2), -mm(2, 1)*f(1) + mm(1, 1)*f(2)]/det
                y = y + dy
                if (y(1) <= 0 .or. y(1) >= 1) exit
                if (norm2(dy) < 1e-11_dp) then
                    ok = 1
                    exit
                end if
            end do
            if (ok == 0) cycle
            y(2) = modulo(y(2), 2*pi)
            if (any([(abs(orbits(1, i) - y(1)) + abs(modulo(orbits(2, i) - y(2) + pi, 2*pi) - pi) &
                      < 1e-6_dp, i=1, norb)])) cycle
            if (norb == size(orbits, 2)) exit
            mm(1, 1) = mm(1, 1) + 1; mm(2, 2) = mm(2, 2) + 1
            call mrx_point_b(eq%reg(ireg), eq%map(ireg), y(1), y(2), 0.0_dp, b, rz, status)
            norb = norb + 1
            orbits(:, norb) = [y, rz, (2 - mm(1, 1) - mm(2, 2))/4]
        end do
        status = MRX_EQ_OK
    contains
        subroutine turn_map(y0, y1, m)
            real(dp), intent(in) :: y0(2)
            real(dp), intent(out) :: y1(2), m(2, 2)
            y1 = y0
            m = reshape([1, 0, 0, 1], [2, 2])
            call follow(eq, ireg, y1, 0.0_dp, 2*pi*nturn, nstep*eq%map(ireg)%nfp*nturn, status, m)
        end subroutine
    end subroutine

    function part_norms(eq, res) result(p)
        ! max |res| over the force and circulation rows
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: res(:)
        real(dp) :: p(2)
        integer :: n
        n = nif(eq)*nunk(eq)
        p = 0
        if (n > 0) p(1) = maxval(abs(res(:n)))
        if (eq%current) p(2) = maxval(abs(res(n + 1:)))
    end function

    subroutine constraint_solve(eq, tol, max_iter, status)
        ! (c) at fixed interfaces: Newton on the circulations in mu and psi_p,
        ! as SPECTRE does inside every force evaluation; it starts the full
        ! Newton from fields that carry the prescribed currents.
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(in) :: tol
        integer, intent(in) :: max_iter
        integer, intent(out) :: status
        real(dp), allocatable :: res(:), jac(:, :), a(:, :), step(:, :)
        integer, allocatable :: piv(:)
        integer :: n, nc, o, it, info
        interface
            subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
                import :: dp
                integer, intent(in) :: n, nrhs, lda, ldb
                real(dp), intent(inout) :: a(lda, *), b(ldb, *)
                integer, intent(out) :: ipiv(*), info
            end subroutine
        end interface
        n = nsize(eq)
        o = nif(eq)*nunk(eq)
        nc = n - o
        allocate (res(n), jac(n, n), a(nc, nc), step(nc, 1), piv(nc))
        do it = 1, max_iter
            call mrx_eq_residual(eq, res, status, inside_only=.true.)
            if (status /= MRX_EQ_OK) return
            if (maxval(abs(res(o + 1:))) <= tol) return
            call constraint_columns(eq, jac, status)
            if (status /= MRX_EQ_OK) return
            a = jac(o + 1:, o + 1:)
            step(:, 1) = -res(o + 1:)
            call dgesv(nc, 1, a, nc, piv, step, nc, info)
            if (info /= 0) then
                status = MRX_EQ_FAILED
                return
            end if
            eq%mu = eq%mu + step(1:eq%nreg, 1)
            eq%psi_p(2:) = eq%psi_p(2:) + step(eq%nreg + 1:, 1)
            if (eq%vacuum) then
                eq%psi_t(eq%nreg) = eq%psi_t(eq%nreg) + eq%mu(eq%nreg)
                eq%mu(eq%nreg) = 0
            end if
            call rebuild(eq, status, same_surfaces=.true.)
            if (status /= MRX_EQ_OK) return
        end do
        status = MRX_EQ_NOT_CONVERGED
    end subroutine

    subroutine constraint_columns(eq, jac, status)
        ! the mu and psi_p columns of the Jacobian
        type(mrx_equilibrium_t), intent(inout) :: eq
        real(dp), intent(inout) :: jac(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: dy(:, :, :), zero(:, :), dm(:, :, :)
        integer :: ireg, col
        allocate (dy(eq%map(1)%nbasis, eq%nmode, eq%reg(1)%nc), zero(eq%nmode, size(eq%x, 2)))
        allocate (dm(eq%map(1)%nbasis, eq%nmode, merge(4, 2, eq%asym)))
        dm = 0
        zero = 0
        jac(:, nif(eq)*nunk(eq) + 1:) = 0
        do ireg = 1, eq%nreg
            col = nif(eq)*nunk(eq) + ireg
            if (eq%vacuum .and. ireg == eq%nreg) then
                call mrx_flux_response(eq%reg(ireg), 1.0_dp, 0.0_dp, dy, status)
                if (status /= MRX_OK) then
                    status = MRX_EQ_FAILED
                    return
                end if
                call region_column(eq, ireg, dm, dy, 0, zero, jac(:, col), status)
            else
                call region_column(eq, ireg, dm, eq%reg(ireg)%dy, 0, zero, jac(:, col), status)
            end if
            if (status /= MRX_EQ_OK) return
            if (ireg == 1) cycle
            call mrx_flux_response(eq%reg(ireg), 0.0_dp, 1.0_dp, dy, status)
            if (status /= MRX_OK) then
                status = MRX_EQ_FAILED
                return
            end if
            col = nif(eq)*nunk(eq) + eq%nreg + ireg - 1
            call region_column(eq, ireg, dm, dy, 0, zero, jac(:, col), status)
            if (status /= MRX_EQ_OK) return
        end do
    end subroutine

    subroutine tangent(map, x, rt, zt)
        ! dR/dtheta, dZ/dtheta of the surface x on the grid
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: rt(:, :), zt(:, :)
        complex(dp) :: c(map%nmode), grid(map%ntheta, map%nphi)
        c = cmplx(0, map%m, dp)*x(:, 1)
        call sf_synthesize(map, c, grid)
        rt = real(grid)
        c = cmplx(map%m, 0, dp)*x(:, 2)
        call sf_synthesize(map, c, grid)
        zt = real(grid)
        if (size(x, 2) < 4) return
        ! R sin: R_theta = sum m rs cos; Z cos: Z_theta = -sum m zc sin
        c = cmplx(0, map%m, dp)*x(:, 3)
        call sf_synthesize(map, c, grid)
        rt = rt + aimag(grid)
        c = cmplx(0, map%m, dp)*x(:, 4)
        call sf_synthesize(map, c, grid)
        zt = zt + real(grid)
    end subroutine

    subroutine force_rows(eq, f, rows)
        ! rows of a force f on the grid: cos coefficients of the modes kmode,
        ! then without stellarator symmetry sin coefficients of kmode(2:)
        type(mrx_equilibrium_t), intent(in) :: eq
        real(dp), intent(in) :: f(:, :)
        real(dp), intent(out) :: rows(:)
        real(dp) :: coef(eq%nmode)
        integer :: nk
        nk = size(eq%kmode)
        call project(eq%map(1), f, .true., coef)
        rows(:nk) = coef(eq%kmode)
        if (.not. eq%asym) return
        call project(eq%map(1), f, .false., coef(2:))
        rows(nk + 1:2*nk - 1) = coef(eq%kmode(2:))
    end subroutine

    subroutine project(map, f, cosine, coef)
        ! cos coefficients of all modes or sin coefficients of modes 2.. of f.
        type(sf_map_t), intent(in) :: map
        real(dp), intent(in) :: f(:, :)
        logical, intent(in) :: cosine
        real(dp), intent(out) :: coef(:)
        complex(dp) :: spec(-map%mpol:map%mpol, -map%ntor:map%ntor)
        integer :: k
        call sf_analyse(map, f, map%mpol, map%ntor, spec)
        if (cosine) then
            do k = 1, map%nmode
                coef(k) = real(spec(map%m(k), map%n(k)))*merge(1, 2, k == 1)/(map%ntheta*map%nphi)
            end do
        else
            do k = 2, map%nmode
                coef(k - 1) = aimag(spec(map%m(k), map%n(k)))*2/(map%ntheta*map%nphi)
            end do
        end if
    end subroutine
end module milca_mrx_equilibrium
