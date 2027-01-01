!> Reads surface.txt of surface.py into NEO of STELLOPT, in place of its reader of NetCDF files.
subroutine read_booz_in
    use neo_input
    use neo_control, only: max_m_mode, max_n_mode
    use neo_exchange, only: iota, curr_pol, curr_tor
    implicit none
    integer :: unit, j
    open (newunit=unit, file='surface.txt', status='old')
    allocate (es(1), iota(1), curr_pol(1), curr_tor(1), pprime(1), sqrtg00(1))
    read (unit, *) mnmax, m0b, n0b, nfp, es(1), iota(1), curr_pol(1), curr_tor(1)
    ns = 1; lasym = .false.; flux = 1; pprime = 0; sqrtg00 = 1
    max_m_mode = m0b; max_n_mode = n0b*nfp
    m_max = m0b + 1; n_max = 2*n0b + 1
    allocate (ixm(mnmax), ixn(mnmax), pixm(mnmax), pixn(mnmax), i_m(m_max), i_n(n_max))
    allocate (rmnc(1, mnmax), zmns(1, mnmax), lmns(1, mnmax), bmnc(1, mnmax))
    do j = 1, mnmax
        read (unit, *) ixm(j), ixn(j), rmnc(1, j), zmns(1, j), lmns(1, j), bmnc(1, j)
    end do
end subroutine read_booz_in

!> Command line of NEO: no argument, so that it reads neo.in.
subroutine getcarg(n, argument, count)
    implicit none
    integer, intent(in) :: n
    character(*), intent(out) :: argument
    integer, intent(out) :: count
    argument = ''
    count = 0
end subroutine getcarg
