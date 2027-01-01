program test_edge_atomic_readers
    ! Reader round trips on synthetic files written here: power laws
    ! y = a x^p s^r, which the logarithmic tables reproduce exactly, in the
    ! MILCA table, CollisionDB, pwiDB and ADF11 layouts, and polynomial
    ! coefficients in the AMJUEL single and double layouts, evaluated against
    ! their defining sums. Units are converted to MILCA units, the PROVENANCE.tsv
    ! columns reach the record, and missing files, reactions and series are
    ! reported, never guessed.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_atomic_data
    use milca_edge_atomic_readers
    implicit none
    character(*), parameter :: dir = 'edge_atomic_reader_files/'

    call execute_command_line('mkdir -p '//dir)
    call milca_table()
    call collisiondb_record()
    call pwidb_export()
    call adf11_file()
    call amjuel_blocks()
    print '(a)', 'atomic-data readers reproduce their synthetic sources'

contains

    subroutine milca_table()
        type(atomic_data_t) :: data
        integer :: u, i, j, status
        real(dp) :: t, n, y, dy, ds
        real(dp), parameter :: ns(4) = [1e18_dp, 1e19_dp, 1e20_dp, 1e21_dp]
        open (newunit=u, file=dir//'table.dat', status='replace', action='write')
        write (u, '(a)') '# milca atomic table'
        write (u, '(a)') '# quantity: rate_coefficient'
        write (u, '(a)') '# process: synthetic e + X -> X+ + 2e'
        write (u, '(a)') '# x: eV'
        write (u, '(a)') '# y: cm3/s'
        write (u, '(a)') '# second: m-3'
        write (u, '(a)') '# second_values: 1e18 1e19 1e20 1e21'
        write (u, '(a)') '# uncertainty: 10 %'
        do i = 1, 6
            t = 2.0_dp**i
            write (u, '(es23.15,4es23.15)') t, (rate_cm3(t, ns(j)), j = 1, 4)
        end do
        close (u)
        open (newunit=u, file=dir//'PROVENANCE.tsv', status='replace', action='write')
        write (u, '(a)') 'table.dat'//achar(9)//'0123abcd'//achar(9)//'synthetic set'//achar(9)// &
            'v1'//achar(9)//'https://example.org/x'//achar(9)//'CC-BY-4.0'
        close (u)
        call atomic_read_milca(dir//'table.dat', data, status)
        call require(status == ATOMIC_OK, 'MILCA table read')
        t = 5.3_dp; n = 3.7e19_dp
        call atomic_eval(data, t, n, y, dy, ds, status)
        call require(status == ATOMIC_OK, 'MILCA table query')
        call require(abs(y/(1e-6_dp*rate_cm3(t, n)) - 1) < 1e-12_dp, 'MILCA table value in m^3/s')
        call require(abs(dy/(1e-6_dp*rate_cm3(t, n)*1.5_dp/t) - 1) < 1e-10_dp, 'MILCA table dK/dT')
        call require(abs(ds/(1e-6_dp*rate_cm3(t, n)*(-0.25_dp)/n) - 1) < 1e-10_dp, 'MILCA table dK/dn')
        call require(data%provenance%sha256 == '0123abcd', 'manifest hash recorded')
        call require(index(data%provenance%dataset, 'synthetic set') > 0, 'manifest dataset recorded')
        call require(data%provenance%licence == 'CC-BY-4.0', 'manifest licence recorded')
        call require(data%provenance%uncertainty == '10 %', 'uncertainty recorded')
        call atomic_eval(data, 1.0_dp, n, y, dy, ds, status)
        call require(status == ATOMIC_OUT_OF_RANGE, 'MILCA table below its range')
        call atomic_read_milca(dir//'absent.dat', data, status)
        call require(status == ATOMIC_UNREADABLE, 'missing file reported')
    end subroutine

    pure real(dp) function rate_cm3(t, n)
        real(dp), intent(in) :: t, n
        rate_cm3 = 3e-9_dp*t**1.5_dp*(n/1e19_dp)**(-0.25_dp)
    end function

    subroutine collisiondb_record()
        type(atomic_data_t) :: data
        integer :: u, i, status
        real(dp) :: e, y, dy, ds
        open (newunit=u, file=dir//'D999.txt', status='replace', action='write')
        write (u, '(a)') '{"qid": "D999", "reaction": "e- + X → X+ + 2e-", "process_types": '// &
            '{"EIN": "Ionization"}, "data_type": "cross section", "refs": {"B1": {"doi": '// &
            '"10.0000/synthetic"}}, "columns": [{"name": "E", "units": "eV"}, {"name": "sigma", '// &
            '"units": "cm2"}], "unc_perc": 15.0, "threshold": 10.0}'
        write (u, '(a)') repeat('-', 72)
        write (u, '(a)') '1.000e+01 0.0'
        do i = 1, 8
            e = 10.0_dp*1.5_dp**i
            write (u, '(es23.15,1x,es23.15)') e, 2e-16_dp*(e/10)**(-0.8_dp)
        end do
        close (u)
        call atomic_read_collisiondb(dir//'D999.txt', data, status)
        call require(status == ATOMIC_OK, 'CollisionDB record read')
        call require(data%quantity == ATOMIC_CROSS_SECTION, 'CollisionDB data type')
        call require(abs(data%provenance%x_range(1) - 15.0_dp) < 1e-12_dp, 'threshold zero dropped')
        e = 40.0_dp
        call atomic_eval(data, e, 0.0_dp, y, dy, ds, status)
        call require(abs(y/(2e-20_dp*(e/10)**(-0.8_dp)) - 1) < 1e-12_dp, 'CollisionDB sigma in m^2')
        call require(index(data%provenance%dataset, 'D999') > 0, 'CollisionDB qid recorded')
        call require(index(data%provenance%source, '10.0000/synthetic') > 0, 'CollisionDB reference')
        call require(index(data%provenance%uncertainty, '15') > 0, 'CollisionDB uncertainty')
    end subroutine

    subroutine pwidb_export()
        type(atomic_data_t) :: data
        integer :: u, i, status
        real(dp) :: e, y, dy, ds
        character(:), allocatable :: points0, points45
        character(64) :: item
        points0 = '"100.0": {"P": 0}'
        points45 = '"100.0": {"P": 0}'
        do i = 1, 6
            e = 100.0_dp*2.0_dp**i
            write (item, '(a,f0.1,a,es22.15,a)') ', "', e, '": {"P": ', 1e-3_dp*(e/100)**0.7_dp, &
                ', "unc": 1e-5}'
            points0 = points0//trim(item)
            write (item, '(a,f0.1,a,es22.15,a)') ', "', e, '": {"P": ', 5e-3_dp, '}'
            points45 = points45//trim(item)
        end do
        open (newunit=u, file=dir//'psi.json', status='replace', action='write')
        write (u, '(a)') '[{"process": "Sputtering", "surface": "Mo", "species": {"text": "D+", '// &
            '"charge": 1}, "json_data": [{"x1": {"name": "angle", "units": "deg", "value": 0}, '// &
            '"x2": {"name": "E", "units": "eV", "data": {'//points45//'}}}]}, '// &
            '{"process": "Sputtering", "surface": "W", "species": {"text": "D+", "charge": 1}, '// &
            '"comment": "synthetic", "refs": [{"authors": "A. Author", "doi": "10.0000/pwi"}], '// &
            '"json_data": [{"x1": {"name": "angle", "units": "deg", "value": 45}, "x2": '// &
            '{"name": "E", "units": "eV", "data": {'//points45//'}}}, {"x1": {"name": "angle", '// &
            '"units": "deg", "value": 0}, "x2": {"name": "E", "units": "eV", "data": {'// &
            points0//'}}}]}]'
        close (u)
        call atomic_read_pwidb(dir//'psi.json', 'Sputtering', 'W', 'D+', 0.0_dp, '', data, status)
        call require(status == ATOMIC_OK, 'pwiDB series read')
        call require(data%quantity == ATOMIC_YIELD, 'pwiDB yield')
        e = 750.0_dp
        call atomic_eval(data, e, 0.0_dp, y, dy, ds, status)
        call require(abs(y/(1e-3_dp*(e/100)**0.7_dp) - 1) < 1e-12_dp, 'pwiDB normal-incidence series')
        call require(index(data%provenance%source, '10.0000/pwi') > 0, 'pwiDB reference')
        call require(index(data%provenance%uncertainty, 'unc') > 0, 'pwiDB uncertainty')
        call atomic_read_pwidb(dir//'psi.json', 'Sputtering', 'W', 'D+', 0.0_dp, '10.9999/none', &
            data, status)
        call require(status == ATOMIC_NOT_FOUND, 'unmatched pwiDB series reported')
    end subroutine

    subroutine adf11_file()
        type(atomic_data_t) :: data
        integer :: u, i, j, z, status
        real(dp) :: lne(4), lte(5), t, n, y, dy, ds
        lne = [10.0_dp, 11.0_dp, 12.0_dp, 13.0_dp]
        lte = [0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp]
        open (newunit=u, file=dir//'scd99_x.dat', status='replace', action='write')
        write (u, '(a)') '    2    4    5    1    2     /SYNTHETIC/       /GCR PROJECT/'
        write (u, '(a)') repeat('-', 80)
        write (u, '(4f10.5)') lne
        write (u, '(5f10.5)') lte
        do z = 1, 2
            write (u, '(a,i2,a)') '------------/ IPRT= 1  / IGRD= 1  /--------/ Z1=', z, &
                '   / DATE= 01/01/26'
            do i = 1, 5
                write (u, '(4f12.6)') (log10(adf_rate(z, 10**lte(i), 10**lne(j))), j = 1, 4)
            end do
        end do
        write (u, '(a)') 'C' // repeat('-', 79)
        close (u)
        call atomic_read_adf11(dir//'scd99_x.dat', 2, data, status)
        call require(status == ATOMIC_OK, 'ADF11 block read')
        call require(data%quantity == ATOMIC_RATE, 'ADF11 scd is a rate')
        t = 7.0_dp; n = 3e17_dp
        call atomic_eval(data, t, n, y, dy, ds, status)
        call require(status == ATOMIC_OK, 'ADF11 query')
        ! six printed decimals of log10 limit the round trip to about 1e-6
        call require(abs(y/(1e-6_dp*adf_rate(2, t, n*1e-6_dp)) - 1) < 1e-5_dp, 'ADF11 K in m^3/s')
        call atomic_read_adf11(dir//'scd99_x.dat', 3, data, status)
        call require(status == ATOMIC_NOT_FOUND, 'absent ADF11 charge reported')
    end subroutine

    pure real(dp) function adf_rate(z, t, n_cm3)
        integer, intent(in) :: z
        real(dp), intent(in) :: t, n_cm3
        adf_rate = 1e-9_dp/z*t**0.8_dp*(n_cm3/1e12_dp)**0.1_dp
    end function

    subroutine amjuel_blocks()
        type(atomic_data_t) :: single, double, paid, rest
        real(dp) :: b(0:8), a(0:8, 0:8), t, n, y, dy, ds, expected, lt, ln, loss
        integer :: power, u, i, j, k, status
        do i = 0, 8
            b(i) = -30.0_dp/(i + 1)**3*(-1)**i
            do j = 0, 8
                a(i, j) = merge(-30.0_dp, 0.0_dp, i + j == 0) + 0.3_dp*(-1)**(i + j)/10.0_dp**(i + j)
            end do
        end do
        open (newunit=u, file=dir//'amjuel.tex', status='replace', action='write')
        write (u, '(a)') '\section{H.1 :  Fits for sigma}'
        write (u, '(a)') '\subsection{'
        write (u, '(a)') 'Reaction 9.9.9 $e + X$ }'
        write (u, '(a)') '   a0 -0.10000000000e+02  a1  0.0  a2  0.0'
        write (u, '(a)') '\section{H.2 : Fits for $\langle\sigma v \rangle (T)$}'
        write (u, '(a)') '\subsection{'
        write (u, '(a)') 'Reaction 9.9.9X $e + X$ }'
        write (u, '(a)') '   b0 -0.20000000000e+02  b1  0.0  b2  0.0'
        write (u, '(a)') '\subsection{'
        write (u, '(a)') 'Reaction 9.9.9 $e + X \rightarrow$ }'
        write (u, '(a)') '\begin{small}\begin{verbatim}'
        write (u, '(3(a,i0,es21.12))') ('   b', k, b(k), k = 0, 2)
        write (u, '(3(a,i0,es21.12))') ('   b', k, b(k), k = 3, 5)
        write (u, '(3(a,i0,es21.12))') ('   b', k, b(k), k = 6, 8)
        write (u, '(a)') '\end{verbatim}\end{small}'
        do power = 0, 1
        ! H.10 has exp(3) times the values of H.4.
        write (u, '(a)') merge('\section{H.10 : Fits}', '\section{H.4 :  Fits}', power == 1)
        if (power == 1) a(0, 0) = a(0, 0) + 3
        write (u, '(a)') '\subsection{'
        write (u, '(a)') 'Reaction 9.9.9 $X + e$ }'
        write (u, '(a)') '\begin{small}\begin{verbatim}'
        do k = 0, 6, 3
            write (u, '(a,3i22)') '        E-Index:', k, k + 1, k + 2
            write (u, '(a)') '  T-Index:'
            do i = 0, 8
                write (u, '(i9,3(3x,a))') i, (fortran_d(a(i, j)), j = k, k + 2)
            end do
            write (u, '(a)') ''
        end do
        write (u, '(a)') 'T1MIN =   0.50000D 00 EV'
        write (u, '(a)') 'T1MAX =   1.00000D 03 EV'
        write (u, '(a)') 'N2MIN =   1.00000D 10 1/CM3'
        write (u, '(a)') 'N2MAX =   1.00000D 15 1/CM3'
        write (u, '(a)') '  Max. rel. Error:   1.50 %'
        write (u, '(a)') '\end{verbatim}\end{small}'
        end do
        a(0, 0) = a(0, 0) - 3
        close (u)

        call atomic_read_amjuel(dir//'amjuel.tex', 'H.2', '9.9.9', single, status)
        call require(status == ATOMIC_OK, 'AMJUEL single block read')
        t = 13.0_dp
        call atomic_eval(single, t, 0.0_dp, y, dy, ds, status)
        expected = 1e-6_dp*exp(sum([(b(k)*log(t)**k, k = 0, 8)]))
        call require(abs(y/expected - 1) < 1e-11_dp, 'AMJUEL single polynomial')
        call require(abs(single%provenance%x_range(2) - 2e4_dp) < 1e-9_dp, 'AMJUEL default range')

        call atomic_read_amjuel(dir//'amjuel.tex', 'H.4', '9.9.9', double, status)
        call require(status == ATOMIC_OK, 'AMJUEL double block read')
        call require(abs(double%provenance%x_range(1) - 0.5_dp) < 1e-12_dp, 'AMJUEL T1MIN')
        call require(abs(double%provenance%second_range(2) - 1e21_dp) < 1e6_dp, 'AMJUEL N2MAX in m^-3')
        t = 13.0_dp; n = 2e19_dp
        call atomic_eval(double, t, n, y, dy, ds, status)
        call require(status == ATOMIC_OK, 'AMJUEL double query')
        lt = log(t); ln = log(n*1e-14_dp)
        expected = 0
        do i = 0, 8
            do j = 0, 8
                expected = expected + a(i, j)*lt**i*ln**j
            end do
        end do
        call require(abs(y/(1e-6_dp*exp(expected)) - 1) < 1e-11_dp, 'AMJUEL double polynomial')
        expected = 0
        do i = 0, 8
            do j = 1, 8
                expected = expected + a(i, j)*lt**i*j*ln**(j - 1)
            end do
        end do
        call require(abs(ds/(y*expected/n) - 1) < 1e-10_dp, 'AMJUEL dK/dn')
        call require(index(double%provenance%uncertainty, '1.50') > 0, 'AMJUEL fit error recorded')
        ! The same coefficients as a power, less 2 eV for each event of another rate.
        call atomic_read_amjuel(dir//'amjuel.tex', 'H.10', '9.9.9', paid, status)
        call require(status == ATOMIC_OK, 'AMJUEL power read')
        call atomic_eval(paid, t, n, loss, dy, ds, status)
        call require(abs(loss/(y*1.602176634e-19_dp*exp(3.0_dp)) - 1) < 1e-11_dp, 'AMJUEL power')
        call require(paid%provenance%y_unit == 'W m3', 'unit of the power')
        call atomic_remainder(rest, paid, double, 2*1.602176634e-19_dp, status)
        call require(status == ATOMIC_OK, 'remainder')
        call atomic_eval(rest, t, n, expected, dy, ds, status)
        ! The spline errs by less than the fourth power of its spacing, 0.095 in ln T.
        call require(abs(expected/(1.602176634e-19_dp*y*(exp(3.0_dp) - 2)) - 1) < 1e-4_dp, &
            'power without that of the events')
        call atomic_read_amjuel(dir//'amjuel.tex', 'H.4', '9.9', double, status)
        call require(status == ATOMIC_NOT_FOUND, 'absent AMJUEL reaction reported')
    end subroutine

    ! A coefficient as the data files print it, with a D exponent.
    function fortran_d(v) result(text)
        real(dp), intent(in) :: v
        character(:), allocatable :: text
        character(32) :: buf
        write (buf, '(es21.12e2)') v
        text = trim(adjustl(buf))
        text(index(text, 'E'):index(text, 'E')) = 'D'
    end function

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAILED: ', what
            error stop 1
        end if
    end subroutine
end program test_edge_atomic_readers
