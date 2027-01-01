! Takes the place of NetCDF where it is not installed. AORSA calls it only for distributions of CQL3D.
module netcdf
    implicit none
    integer, parameter :: nf90_noerr = 0, nf90_nowrite = 0, nf90_clobber = 0, nf90_real = 5, &
        nf90_double = 6, nf90_int = 4, nf90_char = 2, nf90_unlimited = 0, nf90_global = 0, nf90_max_name = 256
contains
    integer function nf90_open(a, b, c)
        type(*), intent(in) :: a, b, c
        nf90_open = -1
    end function
    integer function nf90_create(a, b, c)
        type(*), intent(in) :: a, b, c
        nf90_create = -1
    end function
    integer function nf90_close(a)
        type(*), intent(in) :: a
        nf90_close = -1
    end function
    integer function nf90_enddef(a)
        type(*), intent(in) :: a
        nf90_enddef = -1
    end function
    integer function nf90_def_dim(a, b, c, d)
        type(*), intent(in) :: a, b, c, d
        nf90_def_dim = -1
    end function
    integer function nf90_def_var(a, b, c, d, e)
        type(*), intent(in) :: a, b, c, d(..)
        type(*), intent(in), optional :: e
        nf90_def_var = -1
    end function
    integer function nf90_put_att(a, b, c, d)
        type(*), intent(in) :: a, b, c, d
        nf90_put_att = -1
    end function
    integer function nf90_put_var(a, b, c)
        type(*), intent(in) :: a, b, c(..)
        nf90_put_var = -1
    end function
    integer function nf90_get_var(a, b, c)
        type(*), intent(in) :: a, b, c(..)
        nf90_get_var = -1
    end function
    integer function nf90_inq_dimid(a, b, c)
        type(*), intent(in) :: a, b, c
        nf90_inq_dimid = -1
    end function
    integer function nf90_inq_varid(a, b, c)
        type(*), intent(in) :: a, b, c
        nf90_inq_varid = -1
    end function
    integer function nf90_inquire_dimension(ncid, dimid, name, len)
        integer, intent(in) :: ncid, dimid
        character(*), optional :: name
        integer, optional :: len
        nf90_inquire_dimension = -1
    end function
    character(80) function nf90_strerror(a)
        integer, intent(in) :: a
        nf90_strerror = 'no NetCDF'
    end function
end module
