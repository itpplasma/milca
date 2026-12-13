program test_edge_rate_table
    ! Tabulated rate coefficients: cubic tables are reproduced with their
    ! exact T_e and n_e derivatives off the nodes, the derivatives also match
    ! central differences, a single density column is density independent,
    ! and malformed tables and out-of-table queries are rejected.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use milca_edge_rate_table
    implicit none

    call two_dimensional_table()
    call density_independent_table()
    call rejected_tables()
    print '(a)', 'edge rate tables match their oracles'

contains

    ! k = (1 + T + T^3/50) (1 + x + x^2), x = n/1e19: cubic in T, quadratic in n
    pure subroutine exact_rate(te, ne, k, dk_dte, dk_dne)
        real(dp), intent(in) :: te, ne
        real(dp), intent(out) :: k, dk_dte, dk_dne
        real(dp) :: x
        x = ne/1e19_dp
        k = 1e-14_dp*(1 + te + te**3/50)*(1 + x + x**2)
        dk_dte = 1e-14_dp*(1 + 3*te**2/50)*(1 + x + x**2)
        dk_dne = 1e-14_dp*(1 + te + te**3/50)*(1 + 2*x)/1e19_dp
    end subroutine

    subroutine two_dimensional_table()
        type(rate_table_t) :: table
        real(dp) :: te(7), ne(5), rate(7, 5), k, dte, dne, ke, dtee, dnee, kp, km, h
        real(dp), parameter :: queries(2, 3) = reshape([1.3_dp, 0.7e19_dp, &
            4.9_dp, 2.35e19_dp, 9.6_dp, 4.1e19_dp], [2, 3])
        integer :: i, j, status
        te = [0.5_dp, 1.0_dp, 2.0_dp, 3.5_dp, 5.0_dp, 7.5_dp, 10.0_dp]
        ne = [0.5e19_dp, 1.0e19_dp, 2.0e19_dp, 3.0e19_dp, 5.0e19_dp]
        do j = 1, size(ne)
            do i = 1, size(te)
                call exact_rate(te(i), ne(j), rate(i, j), dte, dne)
            end do
        end do
        call rate_table_build(table, te, ne, rate, 'cubic test table', status)
        call require(status == RATE_OK, 'two-dimensional table built')
        do i = 1, size(queries, 2)
            call rate_table_eval(table, queries(1, i), queries(2, i), k, dte, dne, status)
            call require(status == RATE_OK, 'query inside the table')
            call exact_rate(queries(1, i), queries(2, i), ke, dtee, dnee)
            call require(abs(k/ke - 1) < 1e-12_dp, 'cubic table reproduced')
            call require(abs(dte/dtee - 1) < 1e-10_dp, 'exact T_e derivative')
            call require(abs(dne/dnee - 1) < 1e-10_dp, 'exact n_e derivative')
            h = 1e-4_dp
            call rate_table_eval(table, queries(1, i) + h, queries(2, i), kp, ke, dtee, status)
            call rate_table_eval(table, queries(1, i) - h, queries(2, i), km, ke, dtee, status)
            call require(abs((kp - km)/(2*h)/dte - 1) < 1e-6_dp, &
                'T_e derivative against central differences')
            h = 1e-4_dp*queries(2, i)
            call rate_table_eval(table, queries(1, i), queries(2, i) + h, kp, ke, dtee, status)
            call rate_table_eval(table, queries(1, i), queries(2, i) - h, km, ke, dtee, status)
            call require(abs((kp - km)/(2*h)/dne - 1) < 1e-6_dp, &
                'n_e derivative against central differences')
        end do
        call rate_table_eval(table, 11.0_dp, 1e19_dp, k, dte, dne, status)
        call require(status == RATE_OUT_OF_TABLE, 'temperature above the table rejected')
        call rate_table_eval(table, 2.0_dp, 0.1e19_dp, k, dte, dne, status)
        call require(status == RATE_OUT_OF_TABLE, 'density below the table rejected')
    end subroutine

    subroutine density_independent_table()
        type(rate_table_t) :: table
        real(dp) :: te(5), rate(5, 1), k, dte, dne, ke, dtee, dnee
        integer :: i, status
        te = [1.0_dp, 2.0_dp, 3.0_dp, 5.0_dp, 8.0_dp]
        do i = 1, size(te)
            call exact_rate(te(i), 0.0_dp, rate(i, 1), dte, dne)
        end do
        call rate_table_build(table, te, [1e19_dp], rate, 'single column', status)
        call require(status == RATE_OK, 'single-column table built')
        call rate_table_eval(table, 4.2_dp, 7e25_dp, k, dte, dne, status)
        call exact_rate(4.2_dp, 0.0_dp, ke, dtee, dnee)
        call require(status == RATE_OK, 'single column accepts any density')
        call require(abs(k/ke - 1) < 1e-12_dp .and. abs(dte/dtee - 1) < 1e-10_dp, &
            'single column reproduced with its T_e derivative')
        call require(dne == 0, 'single column density derivative is zero')
    end subroutine

    subroutine rejected_tables()
        type(rate_table_t) :: table
        real(dp) :: k, dte, dne
        integer :: status
        call rate_table_eval(table, 1.0_dp, 1.0_dp, k, dte, dne, status)
        call require(status == RATE_NOT_BUILT, 'unbuilt table rejected')
        call rate_table_build(table, [1.0_dp, 2.0_dp, 3.0_dp], [1.0_dp], &
            reshape([1.0_dp, 2.0_dp, 3.0_dp], [3, 1]), '', status)
        call require(status == RATE_INVALID_TABLE, 'fewer than four temperatures rejected')
        call rate_table_build(table, [1.0_dp, 3.0_dp, 2.0_dp, 4.0_dp], [1.0_dp], &
            reshape([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [4, 1]), '', status)
        call require(status == RATE_INVALID_TABLE, 'non-monotonic grid rejected')
        call rate_table_build(table, [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [1.0_dp], &
            reshape([1.0_dp, -2.0_dp, 3.0_dp, 4.0_dp], [4, 1]), '', status)
        call require(status == RATE_INVALID_TABLE, 'negative rate rejected')
        call rate_table_build(table, [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], [1.0_dp, 2.0_dp], &
            reshape(spread(1.0_dp, 1, 8), [4, 2]), '', status)
        call require(status == RATE_INVALID_TABLE, 'two density columns rejected')
    end subroutine

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine
end program test_edge_rate_table
