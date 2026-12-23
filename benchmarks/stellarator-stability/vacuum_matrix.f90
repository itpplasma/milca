program benchmark_vacuum_matrix
    ! usage: benchmark_vacuum_matrix WOUT ANGLE N0 MLO MHI NMAX NT NP WALL FILE
    ! Vacuum energy matrix per torus of the harmonics exp(i(m theta - n zeta)) of
    ! sqrt(g) B1^rho, n = N0 + k nfp with |k| <= NMAX, mu0 = 1. ANGLE: pest or vmec.
    ! WALL > 0: ideal wall at this distance along the normal of the edge. One line per
    ! row with real and imaginary parts goes to FILE, n runs slowest.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortfem_toroidal_nystrom, only: toroidal_nystrom_t, toroidal_nystrom_build, &
        toroidal_nystrom_family_neumann, TNYS_OK
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_PEST
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_vacuum_family, only: vacuum_matrix
    implicit none
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
    type(vmec_flux_t) :: eq
    type(sfl_flux_t) :: pest
    class(flux_equilibrium_t), allocatable :: chart
    type(flux_point_t) :: e
    character(512) :: wout, angle, file, reason
    complex(dp), allocatable :: matrix(:, :)
    real(dp), allocatable :: x(:, :), wall(:, :)
    real(dp) :: distance, asymmetry, normal(3)
    integer, allocatable :: m(:), n(:)
    integer :: n0, mlo, mhi, nmax, nt, np, nfp, status, i, j, k, unit
    call get_command_argument(1, wout); call get_command_argument(2, angle)
    n0 = int(number(3)); mlo = int(number(4)); mhi = int(number(5)); nmax = int(number(6))
    nt = int(number(7)); np = int(number(8)); distance = number(9)
    call get_command_argument(10, file)
    call vmec_flux_read(trim(wout), 1.0_dp, eq, status, reason)
    if (status /= 0) error stop 'cannot read the equilibrium'
    nfp = eq%state%nfp
    if (angle == 'pest') then
        call sfl_flux_init(pest, eq, SFL_PEST, nfp, 201, 16, 0, 96, 1, status)
        if (status /= 0) error stop 'PEST angle'
        allocate (chart, source=pest)
    else
        allocate (chart, source=eq)
    end if
    m = [((i, i=mlo, mhi), j=-nmax, nmax)]
    n = [((-(n0 + j*nfp), i=mlo, mhi), j=-nmax, nmax)]
    allocate (x(3, nt*np), wall(3, nt*np))
    do j = 1, np
        do i = 1, nt
            k = i + (j - 1)*nt
            call chart%evaluate(1.0_dp, twopi*(i - 1)/nt, twopi*(j - 1)/(np*nfp), e)
            x(:, k) = e%x
            associate (a => e%xu)
                normal = [a(2, 2)*a(3, 3) - a(3, 2)*a(2, 3), a(3, 2)*a(1, 3) - a(1, 2)*a(3, 3), &
                    a(1, 2)*a(2, 3) - a(2, 2)*a(1, 3)]
                normal = sign(1.0_dp, dot_product(normal, a(:, 1)))*normal/norm2(normal)
            end associate
            wall(:, k) = x(:, k) + distance*normal
        end do
    end do
    if (modulo(n0, nfp) == 0) then
        call neumann_matrix()
    else if (distance > 0) then
        call vacuum_matrix(chart, nfp, m, n, nt, np, 1.0_dp, .false., matrix, asymmetry, &
            status, flux=.true., surface=wall)
        if (status /= 0) error stop 'vacuum matrix'
        matrix = nfp*matrix(size(m) + 1:, size(m) + 1:)
    else
        call vacuum_matrix(chart, nfp, m, n, nt, np, 1.0_dp, .false., matrix, asymmetry, &
            status, flux=.true.)
        if (status /= 0) error stop 'vacuum matrix'
        matrix = nfp*matrix(size(m) + 1:, size(m) + 1:)
    end if
    open (newunit=unit, file=trim(file))
    do i = 1, size(m)
        write (unit, '(*(es24.16))') matrix(i, :)
    end do
    close (unit)
contains
    real(dp) function number(i)
        integer, intent(in) :: i
        character(64) :: text
        call get_command_argument(i, text)
        read (text, *) number
    end function number

    subroutine neumann_matrix()
        ! vacuum_matrix adds the fields that link the torus, which GPEC.jl leaves out.
        type(toroidal_nystrom_t) :: op
        complex(dp) :: g(nt*np, size(m)), phi(nt*np, size(m))
        integer :: l
        if (distance > 0) error stop 'no wall for multiples of the field periods'
        call toroidal_nystrom_build(op, x, nt, np, nfp, status, family=0)
        if (status /= TNYS_OK) error stop 'Nystrom operator'
        do l = 1, size(m)
            do j = 1, np
                do i = 1, nt
                    k = i + (j - 1)*nt
                    g(k, l) = exp(cmplx(0, twopi*(m(l)*(i - 1)/real(nt, dp) &
                        + n(l)*(j - 1)/real(nfp*np, dp)), dp))/op%jac(k)
                end do
            end do
        end do
        call toroidal_nystrom_family_neumann(op, g, phi, status)
        if (status /= TNYS_OK) error stop 'Neumann problem'
        allocate (matrix(size(m), size(m)))
        do l = 1, size(m)
            do i = 1, size(m)
                matrix(i, l) = -sum(conjg(g(:, i))*phi(:, l)*op%jac)*twopi**2/(nt*np)
            end do
        end do
    end subroutine neumann_matrix
end program benchmark_vacuum_matrix
