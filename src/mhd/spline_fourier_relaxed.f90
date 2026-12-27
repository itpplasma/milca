module milca_spline_fourier_relaxed
    !! The energy of a relaxed region of the spline-Fourier map (sf_map_t%relaxed) and its
    !! derivatives in the coefficients of its two faces. Field lines reconnect freely between
    !! the faces, so that a resonance inside opens into an island. At given faces
    !!     E(X) = min_A int B^2/2 dV - p V   at the fluxes and the helicity of the region,
    !! the Taylor state curl B = mu B of milca_mrx_beltrami, here at the fluxes and helicity
    !! that the profiles give the ideal plasma, and at its mean pressure over the flux.
    !! With K the matrix of W = y^T K(X, mu) y/2 over the coefficients y of A,
    !!     dE = y^T dK y/2 - p dV,
    !!     d2E = y^T d2K y/2 - p d2V - (dK y)^T K^-1 (dK y) - (dy_mu^T dK y)^2/W_mu,mu,
    !! y_mu = dy/dmu. The first two are the energy at the given flux density curl A.
    !! docs/current-sheet-equilibrium.md#relaxed-region
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_quadrature, only: gauss_legendre
    use milca_spline_fourier_map, only: sf_map_t, sf_map_init, sf_map_initial, sf_map_energy, &
        sf_map_hessian, sf_map_dof, SF_OK, SF_BAD_INPUT, SF_NOT_CONVERGED, SF_R, SF_Z
    use milca_mrx_beltrami, only: mrx_region_t, mrx_init, mrx_set_fluxes, mrx_solve, mrx_response, &
        mrx_shape_action, mrx_integrals, mrx_helicity_curvature, mrx_flux_density, pack_dofs, MRX_OK
    implicit none
    private
    public :: sf_relaxed_t, sf_relaxed_init, sf_relaxed_solve, sf_relaxed_energy, sf_relaxed_hessian
    real(dp), parameter :: pi = acos(-1.0_dp)

    type :: sf_relaxed_t
        !! face: the slots of its two faces in the map of the plasma, share(b, i): the part of
        !! face i in coefficient b of the shell, whose R and Z are linear between them.
        integer :: face(2) = 0
        real(dp), allocatable :: share(:, :)
        type(sf_map_t) :: shell !! R and Z between the faces, rho from 0 to 1
        type(mrx_region_t) :: field
        real(dp) :: toroidal = 0, poloidal = 0 !! fluxes between the faces
        real(dp) :: helicity = 0, pressure = 0
        real(dp) :: mu = 0 !! of the last state
    end type sf_relaxed_t
contains
    subroutine sf_relaxed_init(self, map, j, status, cells)
        !! Region j of map, which needs its profiles. cells: radial elements of the field.
        type(sf_relaxed_t), intent(out) :: self
        type(sf_map_t), intent(in) :: map
        integer, intent(in) :: j
        integer, intent(out) :: status
        integer, intent(in), optional :: cells
        integer, parameter :: points = 12
        real(dp) :: x(points), w(points), s(2), at, iota, p, unused
        integer :: i, n
        status = SF_BAD_INPUT
        if (map%asymmetric .or. allocated(map%current_target) .or. allocated(map%curve) &
            .or. allocated(map%hot) .or. j < 2 .or. j > size(map%interfaces)) return
        if (.not. map%relaxed(j) .or. abs(map%mu0 - 1) > 0) return
        n = 4
        if (present(cells)) n = cells
        call sf_map_init(self%shell, map%nfp, map%mpol, map%ntor, n, 4, map%ntheta, map%nphi, &
            0, status, harmonic=.true., annulus=.true.)
        if (status /= SF_OK) return
        self%face(2) = count(map%breaks < map%interfaces(j)) + map%degree
        self%face(1) = self%face(2) - map%degree
        associate (m => self%shell)
            m%fixed(:, :, SF_R:SF_Z) = .false.
            m%y(1, 1, SF_R) = 1
            call sf_map_initial(m, [0.0_dp], [0.0_dp], status)
            self%share = reshape([m%y(:, 1, SF_R), 1 - m%y(:, 1, SF_R)], [m%nbasis, 2])
            allocate (m%given(m%ntheta, m%nphi, 3, m%nrad), source=0.0_dp)
        end associate
        s = map%interfaces(j - 1:j)**2
        call gauss_legendre(points, x, w)
        do i = 1, points
            at = (s(1) + s(2) + x(i)*(s(2) - s(1)))/2
            call map%profile%evaluate(at, iota, p, unused)
            self%poloidal = self%poloidal + w(i)/2*(s(2) - s(1))*map%phiedge*iota
            self%pressure = self%pressure + w(i)/2*p
            ! int A.B dV = -int (Phi dchi - chi dPhi) with both fluxes from the inner face:
            ! (rho, theta, phi) is left-handed
            self%helicity = self%helicity - w(i)/2*(s(2) - s(1))*map%phiedge**2*iota &
                *(2*at - s(1) - s(2))
        end do
        self%toroidal = map%phiedge*(s(2) - s(1))
        self%shell%pres = self%pressure
        status = SF_OK
    end subroutine sf_relaxed_init

    subroutine sf_relaxed_solve(self, map, energy, status)
        !! The Taylor state between the present faces of map and its energy.
        type(sf_relaxed_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(out) :: energy
        integer, intent(out) :: status
        real(dp) :: magnetic, helicity, curvature, plasma, step, error
        integer :: f, i, st
        do f = SF_R, SF_Z
            self%shell%y(:, :, f) = matmul(self%share, map%y(self%face, :, f))
        end do
        status = SF_BAD_INPUT
        call mrx_init(self%field, self%shell, st)
        if (st /= MRX_OK) return
        error = huge(1.0_dp)
        status = SF_NOT_CONVERGED
        do i = 1, 30
            ! before every solve, which adds the tied part of the outer trace to the given one
            call mrx_set_fluxes(self%field, self%toroidal, self%poloidal)
            call mrx_solve(self%field, self%mu, st)
            ! an indefinite matrix: no minimum of the energy at this helicity
            if (st /= MRX_OK .or. .not. self%field%cholesky) then
                self%mu = 0
                return
            end if
            call mrx_integrals(self%field, magnetic, helicity)
            call mrx_helicity_curvature(self%field, curvature)
            step = (helicity - self%helicity)/(2*curvature)
            ! the energy below is exact to second order in the error of mu
            if (abs(helicity - self%helicity) <= 1.0e-13_dp*self%toroidal**2) exit
            if (i > 3 .and. abs(helicity - self%helicity) >= error) exit
            error = abs(helicity - self%helicity)
            self%mu = self%mu + step
        end do
        if (i > 30) return
        call mrx_flux_density(self%field, self%shell, self%shell%given)
        call sf_map_energy(self%shell, plasma, status)
        energy = plasma - self%field%mu/2*(helicity - self%helicity)
    end subroutine sf_relaxed_solve

    subroutine sf_relaxed_energy(self, map, energy, status, gradient)
        !! The energy at the present faces, added to energy, and its derivative added to gradient,
        !! shaped as map%y.
        type(sf_relaxed_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(inout) :: energy
        integer, intent(out) :: status
        real(dp), intent(inout), optional :: gradient(:, :, :)
        real(dp), allocatable :: g(:, :, :)
        real(dp) :: e
        integer :: f
        call sf_relaxed_solve(self, map, e, status)
        if (status /= SF_OK) return
        energy = energy + e
        if (.not. present(gradient)) return
        allocate (g, mold=self%shell%y)
        call sf_map_energy(self%shell, e, status, gradient=g)
        do f = SF_R, SF_Z
            gradient(self%face, :, f) = gradient(self%face, :, f) &
                + matmul(transpose(self%share), g(:, :, f))
        end do
        where (map%fixed) gradient = 0
    end subroutine sf_relaxed_energy

    subroutine sf_relaxed_hessian(self, map, ab, status)
        !! The second derivative at the present faces, added to the band ab of sf_map_hessian,
        !! in which both faces lie.
        type(sf_relaxed_t), intent(inout) :: self
        type(sf_map_t), intent(in) :: map
        real(dp), intent(inout) :: ab(:, :)
        integer, intent(out) :: status
        real(dp), allocatable :: band(:, :), border(:, :), corner(:, :), h(:, :), &
            r(:, :), dy(:, :), q(:), move(:, :, :), answer(:, :, :)
        logical, allocatable :: free(:)
        integer, allocatable :: at(:)
        real(dp) :: energy, curvature
        integer :: nm, n, i, k, f, b, c, row, column, side, other, worst, st
        call sf_relaxed_solve(self, map, energy, status)
        if (status /= SF_OK) return
        nm = map%nmode; n = 4*nm
        i = 2*nm*self%shell%nbasis
        allocate (band((self%shell%degree + 1)*2*nm, i), border(i, nm), corner(nm, nm), h(n, n), &
            r(self%field%ndof, n), dy(self%field%ndof, n), at(n), free(n))
        call sf_map_hessian(self%shell, band, .false., border, corner)
        ! unknown i: face, field, mode
        h = 0
        do column = 1, size(band, 2)
            b = (column - 1)/(2*nm) + 1; k = mod(column - 1, 2*nm) + 1
            do row = column, min(size(band, 2), column + size(band, 1) - 1)
                c = (row - 1)/(2*nm) + 1; i = mod(row - 1, 2*nm) + 1
                do side = 0, 1
                    do other = 0, 1
                        associate (value => band(1 + row - column, column) &
                                *self%share(c, side + 1)*self%share(b, other + 1))
                            h(side*2*nm + i, other*2*nm + k) = &
                                h(side*2*nm + i, other*2*nm + k) + value
                            if (row > column) h(other*2*nm + k, side*2*nm + i) = &
                                h(other*2*nm + k, side*2*nm + i) + value
                        end associate
                    end do
                end do
            end do
        end do
        worst = MRX_OK
        !$omp parallel default(none) shared(self, map, n, nm, at, free, r, dy) &
        !$omp private(i, side, f, k, move, answer, st) reduction(max: worst)
        allocate (move(self%shell%nbasis, nm, 2), answer(self%shell%nbasis, nm, 2))
        !$omp do schedule(dynamic)
        do i = 1, n
            side = (i - 1)/(2*nm) + 1
            f = mod((i - 1)/nm, 2) + 1
            k = mod(i - 1, nm) + 1
            at(i) = sf_map_dof(map, self%face(side), k, f)
            free(i) = .not. map%fixed(self%face(side), k, f)
            move = 0
            move(:, k, f) = self%share(:, side)
            call mrx_shape_action(self%field, self%shell, move, r(:, i))
            call mrx_response(self%field, r(:, i), answer, st)
            dy(:, i) = pack_dofs(self%field, answer)
            worst = max(worst, st)
        end do
        !$omp end do
        !$omp end parallel
        status = SF_NOT_CONVERGED
        if (worst /= MRX_OK) return
        call mrx_helicity_curvature(self%field, curvature)
        q = matmul(pack_dofs(self%field, self%field%dy), r)
        h = h + matmul(transpose(r), dy)
        do i = 1, n
            h(:, i) = h(:, i) - q*q(i)/curvature
        end do
        do i = 1, n
            do k = 1, n
                if (at(k) >= at(i) .and. free(i) .and. free(k)) &
                    ab(1 + at(k) - at(i), at(i)) = ab(1 + at(k) - at(i), at(i)) &
                    + (h(k, i) + h(i, k))/2
            end do
        end do
        status = SF_OK
    end subroutine sf_relaxed_hessian
end module milca_spline_fourier_relaxed
