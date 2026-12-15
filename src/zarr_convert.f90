!> Converting reads and writes: elements of an array's data type to a
!> Fortran kind of another size or category, and back.
!>
!> | Fortran type | reads from | writes to |
!> |---|---|---|
!> | `integer` (any kind) | any integer, unsigned, datetime64 or timedelta64 type | the same |
!> | `real` (any kind) | any integer, unsigned or float type (float16 included) | any float type |
!> | `complex` (any kind) | any integer, unsigned, float or complex type | any complex type |
!>
!> Values must fit: an integer out of the range of the receiving type, or a
!> finite float too large for it, is `ZARR_ERR_TYPE` (nothing is clipped or
!> wrapped). NaNs and infinities pass through, as bit patterns, so nothing
!> raises a floating-point exception. Integers may round when they become
!> floats, as in NumPy. Floats never become integers.
!>
!> (A Fortran integer and an unsigned type of the same size, or `int64` and
!> datetime64, need no conversion: their bits are copied.)
module zarr_convert
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use zarr_kinds
    use zarr_data_types
    implicit none
    private

    public :: zarr_can_convert, zarr_convert_read, zarr_convert_write

    ! Category of the values between the two steps of a conversion.
    integer, parameter :: AS_INT = 1, AS_REAL = 2, AS_COMPLEX = 3

    !> Elements between the two steps: integers (with a flag for uint64
    !> values above 2**63-1, kept as their bit pattern), reals or complexes.
    type :: values
        integer :: category = AS_INT
        integer(int64), allocatable :: i(:)
        logical, allocatable :: big(:)
        real(real64), allocatable :: r(:)
        complex(real64), allocatable :: c(:)
    end type values

contains

    !> True if values of the array's type `dt` can be read into (or, with
    !> `writing`, written from) a Fortran type of category `kind`
    !> (`ZARR_KIND_INT`, `_FLOAT` or `_COMPLEX`) by conversion.
    pure logical function zarr_can_convert(dt, kind, writing)
        type(zarr_dtype), intent(in) :: dt  !! the array's data type
        integer, intent(in) :: kind  !! category of the Fortran type
        logical, intent(in) :: writing  !! for writing (else reading)
        integer :: src
        logical :: numeric
        src = category(dt)
        numeric = any(dt%kind == [ZARR_KIND_INT, ZARR_KIND_UINT, ZARR_KIND_FLOAT])
        zarr_can_convert = .false.
        if (writing) then
            select case (src)
            case (AS_INT);     zarr_can_convert = kind == ZARR_KIND_INT
            case (AS_REAL);    zarr_can_convert = any(kind == [ZARR_KIND_INT, ZARR_KIND_FLOAT])
            case (AS_COMPLEX); zarr_can_convert = any(kind == [ZARR_KIND_INT, ZARR_KIND_FLOAT, ZARR_KIND_COMPLEX])
            end select
        else
            select case (kind)
            case (ZARR_KIND_INT);     zarr_can_convert = src == AS_INT
            case (ZARR_KIND_FLOAT);   zarr_can_convert = numeric
            case (ZARR_KIND_COMPLEX); zarr_can_convert = numeric .or. src == AS_COMPLEX
            end select
        end if
    end function zarr_can_convert

    !> Category of a data type's values; 0 if it has none here.
    pure integer function category(dt)
        type(zarr_dtype), intent(in) :: dt  !! the data type
        select case (dt%kind)
        case (ZARR_KIND_INT, ZARR_KIND_UINT, ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA)
            category = AS_INT
        case (ZARR_KIND_FLOAT)
            category = AS_REAL
        case (ZARR_KIND_COMPLEX)
            category = AS_COMPLEX
        case default
            category = 0
        end select
    end function category

    !> Elements of the array's type `dt` (native byte order) to a Fortran
    !> type of category `kind` and `size` bytes.
    subroutine zarr_convert_read(dt, input, kind, size, output, stat, errmsg)
        type(zarr_dtype), intent(in) :: dt  !! the array's data type
        integer(int8), intent(in) :: input(:)  !! its elements
        integer, intent(in) :: kind  !! category of the Fortran type
        integer, intent(in) :: size  !! bytes per Fortran element
        integer(int8), intent(out) :: output(:)  !! the Fortran elements
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(values) :: v
        type(zarr_dtype) :: target
        call unpack(input, category(dt), dt%kind == ZARR_KIND_UINT, dt%item_size, v)
        target%kind = kind
        target%item_size = size
        call pack(v, target, fortran_type(target), output, stat, errmsg)
    end subroutine zarr_convert_read

    !> Fortran elements of category `kind` and `size` bytes to elements of the
    !> array's type `dt` (native byte order).
    subroutine zarr_convert_write(kind, size, input, dt, output, stat, errmsg)
        integer, intent(in) :: kind  !! category of the Fortran type
        integer, intent(in) :: size  !! bytes per Fortran element
        integer(int8), intent(in) :: input(:)  !! the Fortran elements
        type(zarr_dtype), intent(in) :: dt  !! the array's data type
        integer(int8), intent(out) :: output(:)  !! its elements
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(values) :: v
        integer :: cat
        select case (kind)
        case (ZARR_KIND_FLOAT);   cat = AS_REAL
        case (ZARR_KIND_COMPLEX); cat = AS_COMPLEX
        case default;             cat = AS_INT
        end select
        call unpack(input, cat, .false., size, v)
        call pack(v, dt, dt%name(), output, stat, errmsg)
    end subroutine zarr_convert_write

    !> Elements of `w` bytes in category `cat` (unsigned integers if
    !> `unsigned`) to the values between the steps.
    subroutine unpack(b, cat, unsigned, w, v)
        integer(int8), intent(in) :: b(:)  !! the elements
        integer, intent(in) :: cat  !! `AS_INT`, `AS_REAL` or `AS_COMPLEX`
        logical, intent(in) :: unsigned  !! integers are unsigned
        integer, intent(in) :: w  !! bytes per element
        type(values), intent(out) :: v  !! the values
        integer(int64) :: n, k
        integer(int16), allocatable :: h(:)
        n = size(b, kind=int64) / w
        v%category = cat
        select case (cat)
        case (AS_INT)
            select case (w)
            case (1); v%i = int(b, int64)
            case (2); v%i = int(transfer(b, 0_int16, n), int64)
            case (4); v%i = int(transfer(b, 0_int32, n), int64)
            case default; v%i = transfer(b, 0_int64, n)
            end select
            allocate(v%big(n), source=.false.)
            if (unsigned) then
                if (w < 8) then
                    v%i = iand(v%i, 2_int64**(8 * w) - 1)
                else
                    v%big = v%i < 0
                end if
            end if
        case (AS_REAL)
            select case (w)
            case (2)
                h = transfer(b, 0_int16, n)
                allocate(v%r(n))
                do k = 1, n
                    v%r(k) = real(zarr_half_to_real32(h(k)), real64)
                end do
            case (4); v%r = real(transfer(b, 0.0_real32, n), real64)
            case default; v%r = transfer(b, 0.0_real64, n)
            end select
        case default
            if (w == 8) then
                v%c = cmplx(transfer(b, (0.0_real32, 0.0_real32), n), kind=real64)
            else
                v%c = transfer(b, (0.0_real64, 0.0_real64), n)
            end if
        end select
    end subroutine unpack

    !> The values between the steps as elements of `dt` (only its kind and
    !> size matter), checking that they fit.
    subroutine pack(v, dt, what, b, stat, errmsg)
        type(values), intent(in) :: v  !! the values
        type(zarr_dtype), intent(in) :: dt  !! the type to make
        character(len=*), intent(in) :: what  !! its name, for messages
        integer(int8), intent(out) :: b(:)  !! its elements
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: n, k, lo, hi
        real(real64), allocatable :: r(:)
        complex(real64), allocatable :: c(:)
        integer :: w
        integer(int16), allocatable :: h(:)
        real(real32), allocatable :: f(:)

        w = dt%item_size
        n = size(b, kind=int64) / w
        stat = ZARR_OK
        select case (category(dt))
        case (AS_INT)
            ! from integers only (zarr_can_convert)
            if (dt%kind == ZARR_KIND_UINT) then
                lo = 0
                hi = merge(huge(0_int64), 2_int64**(8 * w) - 1, w == 8)
            else
                hi = merge(huge(0_int64), 2_int64**(8 * w - 1) - 1, w == 8)
                lo = -hi - 1
            end if
            do k = 1, n
                if (v%big(k) .or. v%i(k) < lo .or. v%i(k) > hi) then
                    call out_of_range(k)
                    return
                end if
            end do
            select case (w)
            case (1); b = int(v%i, int8)
            case (2); b = transfer(int(v%i, int16), b)
            case (4); b = transfer(int(v%i, int32), b)
            case default; b = transfer(v%i, b)
            end select
        case (AS_REAL)
            call to_reals(r)
            select case (w)
            case (2)
                allocate(h(n))
                do k = 1, n
                    if (ieee_is_finite(r(k))) then  ! (no ordered comparison with NaN: it raises invalid)
                        if (abs(r(k)) >= 65520.0_real64) then
                            call out_of_range(k)
                            return
                        end if
                    end if
                    h(k) = zarr_real64_to_half(r(k))
                end do
                b = transfer(h, b)
            case (4)
                call narrow(r, f)
                if (stat /= ZARR_OK) return
                b = transfer(f, b)
            case default
                b = transfer(r, b)
            end select
        case default
            call to_complexes(c)
            if (w == 8) then
                block
                    real(real32), allocatable :: re(:), im(:)
                    call narrow(c%re, re)
                    if (stat /= ZARR_OK) return
                    call narrow(c%im, im)
                    if (stat /= ZARR_OK) return
                    b = transfer(cmplx(re, im, kind=real32), b)
                end block
            else
                b = transfer(c, b)
            end if
        end select

    contains

        !> The values as reals.
        subroutine to_reals(x)
            real(real64), allocatable, intent(out) :: x(:)  !! the values
            if (v%category == AS_REAL) then
                x = v%r
            else
                x = real(v%i, real64)
                where (v%big) x = x + 2.0_real64**64
            end if
        end subroutine to_reals

        !> The values as complexes.
        subroutine to_complexes(x)
            complex(real64), allocatable, intent(out) :: x(:)  !! the values
            real(real64), allocatable :: re(:)
            if (v%category == AS_COMPLEX) then
                x = v%c
            else
                call to_reals(re)
                x = cmplx(re, 0.0_real64, kind=real64)
            end if
        end subroutine to_complexes

        !> Doubles to floats, refusing finite values beyond float32's range
        !> (they would round to infinity).
        subroutine narrow(x, y)
            real(real64), intent(in) :: x(:)  !! doubles
            real(real32), allocatable, intent(out) :: y(:)  !! floats
            integer(int64) :: j
            allocate(y(size(x)))
            do j = 1, size(x, kind=int64)
                if (ieee_is_finite(x(j))) then
                    if (abs(x(j)) >= (2.0_real64 - 2.0_real64**(-24)) * 2.0_real64**127) then
                        call out_of_range(j)
                        return
                    end if
                    y(j) = real(x(j), real32)
                else
                    y(j) = real(x(j), real32)  ! infinities and quiet NaNs raise nothing
                end if
            end do
        end subroutine narrow

        !> Fail: element `j` does not fit.
        subroutine out_of_range(j)
            integer(int64), intent(in) :: j  !! the element (1-based)
            character(len=20) :: t
            write(t, '(i0)') j
            call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'element ' // trim(t) // ' is out of the range of ' // what)
        end subroutine out_of_range

    end subroutine pack

    !> The Fortran type of category `dt%kind` and size `dt%item_size`, for
    !> messages.
    pure function fortran_type(dt) result(s)
        type(zarr_dtype), intent(in) :: dt  !! category and size
        character(len=:), allocatable :: s  !! the Fortran type
        character(len=4) :: bits
        select case (dt%kind)
        case (ZARR_KIND_INT)
            write(bits, '(i0)') 8 * dt%item_size
            s = 'integer(int' // trim(bits) // ')'
        case (ZARR_KIND_FLOAT)
            write(bits, '(i0)') 8 * dt%item_size
            s = 'real(real' // trim(bits) // ')'
        case default
            write(bits, '(i0)') 4 * dt%item_size
            s = 'complex(real' // trim(bits) // ')'
        end select
    end function fortran_type

end module zarr_convert
