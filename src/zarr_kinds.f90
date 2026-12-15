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

    public :: zarr_error_message, zarr_fail, zarr_sort_strings, zarr_itoa, zarr_int_list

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

    !> Characters `zarr_itoa(v)` takes.
    pure integer function digits(v)
        integer(int64), intent(in) :: v  !! the integer
        integer(int64) :: u
        digits = merge(2, 1, v < 0)
        u = v
        do while (u <= -10 .or. u >= 10)
            u = u / 10
            digits = digits + 1
        end do
    end function digits

    !> Characters `zarr_int_list(v)` takes.
    pure integer function list_length(v)
        integer(int64), intent(in) :: v(:)  !! the values
        integer :: k
        list_length = 2 + 2 * max(size(v) - 1, 0)
        do k = 1, size(v)
            list_length = list_length + digits(v(k))
        end do
    end function list_length

    !> `v` as text, such as `-12`.
    !>
    !> The text functions that code run in parallel calls have results of a
    !> length known before the call, never `character(len=:), allocatable`:
    !> gfortran (up to 16 at least) keeps the length of such a result in a
    !> static variable of the caller, which threads would share.
    pure function zarr_itoa(v) result(s)
        integer(int64), intent(in) :: v  !! the integer
        character(len=digits(v)) :: s
        write(s, '(i0)') v
    end function zarr_itoa

    !> `[a, b, c]`: integers as a list in JSON and in messages.
    pure function zarr_int_list(v) result(s)
        integer(int64), intent(in) :: v(:)  !! the values
        character(len=list_length(v)) :: s
        integer :: k, at, n
        s(1:1) = '['
        at = 2
        do k = 1, size(v)
            if (k > 1) then
                s(at:at + 1) = ', '
                at = at + 2
            end if
            n = digits(v(k))
            s(at:at + n - 1) = zarr_itoa(v(k))
            at = at + n
        end do
        s(at:at) = ']'
    end function zarr_int_list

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
