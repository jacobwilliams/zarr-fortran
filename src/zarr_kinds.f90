!> Kind parameters, status codes and error reporting shared by the library.
module zarr_kinds
    use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64, real32, real64
    implicit none
    private

    public :: int8, int16, int32, int64, real32, real64

    !> Host byte order: true on little-endian hosts (detected at compile time).
    logical, parameter, public :: ZARR_LITTLE_ENDIAN_HOST = &
        transfer([1_int8, 0_int8, 0_int8, 0_int8], 0_int32) == 1

    ! Status codes. Zero is success; every error is positive.
    integer, parameter, public :: ZARR_OK              = 0
    integer, parameter, public :: ZARR_ERR_IO          = 1   !! a file or store operation failed
    integer, parameter, public :: ZARR_ERR_NOT_FOUND   = 2   !! no node, key or file at that path
    integer, parameter, public :: ZARR_ERR_EXISTS      = 3   !! a node already exists at that path
    integer, parameter, public :: ZARR_ERR_METADATA    = 4   !! malformed or invalid metadata
    integer, parameter, public :: ZARR_ERR_UNSUPPORTED = 5   !! valid Zarr using a feature this library lacks
    integer, parameter, public :: ZARR_ERR_CORRUPT     = 6   !! chunk data cannot be decoded
    integer, parameter, public :: ZARR_ERR_CHECKSUM    = 7   !! data does not match its checksum
    integer, parameter, public :: ZARR_ERR_SELECTION   = 8   !! selection outside the array, or wrong rank
    integer, parameter, public :: ZARR_ERR_TYPE        = 9   !! wrong data type, or value out of range
    integer, parameter, public :: ZARR_ERR_ARGUMENT    = 10  !! invalid argument

    public :: zarr_error_message, zarr_fail, zarr_sort_strings

    !> A string of any length, for lists of names and keys.
    type, public :: zarr_string
        character(len=:), allocatable :: s
    end type zarr_string

contains

    !> Human-readable text for a status code.
    pure function zarr_error_message(stat) result(msg)
        integer, intent(in) :: stat  !! a status code
        character(len=:), allocatable :: msg
        select case (stat)
        case (ZARR_OK);              msg = 'success'
        case (ZARR_ERR_IO);          msg = 'I/O error'
        case (ZARR_ERR_NOT_FOUND);   msg = 'not found'
        case (ZARR_ERR_EXISTS);      msg = 'already exists'
        case (ZARR_ERR_METADATA);    msg = 'invalid metadata'
        case (ZARR_ERR_UNSUPPORTED); msg = 'unsupported feature'
        case (ZARR_ERR_CORRUPT);     msg = 'corrupt data'
        case (ZARR_ERR_CHECKSUM);    msg = 'checksum mismatch'
        case (ZARR_ERR_SELECTION);   msg = 'invalid selection'
        case (ZARR_ERR_TYPE);        msg = 'type mismatch or value out of range'
        case (ZARR_ERR_ARGUMENT);    msg = 'invalid argument'
        case default;                msg = 'unknown error'
        end select
    end function zarr_error_message

    !> Set `stat` to `code` and, if present, `errmsg` to `message`.
    pure subroutine zarr_fail(stat, errmsg, code, message)
        integer, intent(out) :: stat  !! set to `code`
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! set to `message`, if present
        integer, intent(in) :: code  !! the error code
        character(len=*), intent(in) :: message  !! the error message
        stat = code
        if (present(errmsg)) errmsg = message
    end subroutine zarr_fail

    !> Sort strings in place, by byte value (insertion sort: the lists are
    !> directory listings, normally short).
    pure subroutine zarr_sort_strings(list)
        type(zarr_string), intent(inout) :: list(:)  !! strings to sort
        type(zarr_string) :: t
        integer :: i, j
        do i = 2, size(list)
            call move_alloc(list(i)%s, t%s)
            j = i - 1
            do while (j >= 1)
                if (llt(list(j)%s, t%s)) exit
                call move_alloc(list(j)%s, list(j + 1)%s)
                j = j - 1
            end do
            call move_alloc(t%s, list(j + 1)%s)
        end do
    end subroutine zarr_sort_strings

end module zarr_kinds
