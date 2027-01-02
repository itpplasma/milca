program benchmark_vacuum_matrix
    ! usage: benchmark_vacuum_matrix WOUT ANGLE N0 MLO MHI NMAX NT NP WALL FILE
    ! Vacuum energy matrix per torus of the harmonics exp(i(m theta - n zeta)) of
    ! sqrt(g) B1^rho, n = N0 + k nfp with |k| <= NMAX, mu0 = 1. ANGLE: pest or vmec.
    ! WALL > 0: ideal wall at this distance along the normal of the edge, or the wall_file
    ! of mhd_stability. One line per row with real and imaginary parts goes to FILE, n runs
    ! slowest. Net currents around the torus, which n = 0 allows, take the values of least
    ! energy, zero, as in DCON and GPEC.jl.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_flux_chart, only: flux_point_t, flux_equilibrium_t
    use milca_flux_sfl, only: sfl_flux_t, sfl_flux_init, SFL_PEST
    use milca_ideal_flux_vmec, only: vmec_flux_t, vmec_flux_read
    use milca_vacuum_family, only: vacuum_matrix
    use milca_wall_surface, only: wall_surface_read
    implicit none
    real(dp), parameter :: twopi = 2*acos(-1.0_dp)
    type(vmec_flux_t) :: eq
    type(sfl_flux_t) :: pest
    class(flux_equilibrium_t), allocatable :: chart
    type(flux_point_t) :: e
    character(512) :: wout, angle, file, reason, text
    character(:), allocatable :: message
    complex(dp), allocatable :: matrix(:, :)
    real(dp), allocatable :: x(:, :), wall(:, :)
    real(dp) :: distance, asymmetry, normal(3)
    integer, allocatable :: m(:), n(:)
    integer :: n0, mlo, mhi, nmax, nt, np, nfp, status, i, j, k, unit
    logical :: from_file
    call get_command_argument(1, wout); call get_command_argument(2, angle)
    n0 = int(number(3)); mlo = int(number(4)); mhi = int(number(5)); nmax = int(number(6))
    nt = int(number(7)); np = int(number(8))
    call get_command_argument(9, text)
    inquire (file=trim(text), exist=from_file)
    distance = 0
    if (.not. from_file) read (text, *) distance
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
    if (from_file) then
        call wall_surface_read(trim(text), nfp, nt, np, wall, message)
        if (len(message) > 0) error stop 'wall file'
    end if
    if (from_file .or. distance > 0) then
        call vacuum_matrix(chart, nfp, m, n, nt, np, 1.0_dp, .false., matrix, asymmetry, &
            status, flux=.true., surface=wall)
    else
        call vacuum_matrix(chart, nfp, m, n, nt, np, 1.0_dp, .false., matrix, asymmetry, &
            status, flux=.true.)
    end if
    if (status /= 0) error stop 'vacuum matrix'
    matrix = nfp*matrix(size(m) + 1:, size(m) + 1:)
    do i = 1, size(m)
        if (m(i) == 0 .and. n(i) == 0) call free_flux(i)
    end do
    if (size(matrix, 1) > size(m)) call free_flux(size(m) + 1)
    open (newunit=unit, file=trim(file))
    do i = 1, size(m)
        write (unit, '(*(es24.16))') matrix(i, :size(m))
    end do
    close (unit)
contains
    real(dp) function number(i)
        integer, intent(in) :: i
        character(64) :: text
        call get_command_argument(i, text)
        read (text, *) number
    end function number

    subroutine free_flux(k)
        ! The net flux k, a harmonic without normal field, takes its value of least energy. Without
        ! a wall one of the two has no energy.
        integer, intent(in) :: k
        complex(dp) :: row(size(matrix, 2))
        integer :: l
        row = matrix(k, :)
        if (.not. abs(row(k)) > 1e-10_dp*maxval(abs(matrix))) return
        do l = 1, size(matrix, 2)
            if (l /= k) matrix(:, l) = matrix(:, l) - matrix(:, k)*(row(l)/row(k))
        end do
        matrix(:, k) = 0
    end subroutine free_flux
end program benchmark_vacuum_matrix
