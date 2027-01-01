program benchmark_drive_response
    ! g of milca_current_drive at given electrons of one surface (current_iter.py). Input: numbers
    ! of points along the field, of electrons and of Legendre degrees, T_e/(m c^2), Z_eff, then
    ! field, weight, momentum/(m c) and lambda
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_current_drive, only: drive_response_t, drive_response
    implicit none
    type(drive_response_t) :: response
    integer :: points, electrons, degrees, i
    real(dp) :: theta, charge, g, slope(2)
    real(dp), allocatable :: b(:), weight(:), p(:), lambda(:)
    read *, points, electrons, degrees, theta, charge
    allocate (b(points), weight(points), p(electrons), lambda(electrons))
    read *, b
    read *, weight
    read *, p
    read *, lambda
    call drive_response(b, weight, theta, charge, 24, 5, degrees, response)
    if (response%status /= 0) error stop 'no solution'
    do i = 1, electrons
        call response%value(p(i), lambda(i), g, slope(1), slope(2))
        print *, g
    end do
end program benchmark_drive_response
