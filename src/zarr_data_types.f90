!> Zarr data types: the v3 core types and their v2 (NumPy typestr) spellings,
!> byte order, and the bit-level helpers they need (byte swapping, float16).
module zarr_data_types
    use zarr_kinds
    implicit none
    private

    ! Data type families.
    integer, parameter, public :: ZARR_KIND_BOOL    = 1
    integer, parameter, public :: ZARR_KIND_INT     = 2
    integer, parameter, public :: ZARR_KIND_UINT    = 3
    integer, parameter, public :: ZARR_KIND_FLOAT   = 4
    integer, parameter, public :: ZARR_KIND_COMPLEX = 5

    ! Byte order of stored data. v2 gives it in the typestr; in v3 it belongs
    ! to the `bytes` codec, so a v3 `zarr_dtype` has ZARR_ENDIAN_NONE.
    integer, parameter, public :: ZARR_ENDIAN_NONE   = 0
    integer, parameter, public :: ZARR_ENDIAN_LITTLE = 1
    integer, parameter, public :: ZARR_ENDIAN_BIG    = 2

    !> A data type: family, size of one element in bytes, and (v2) byte order.
    type, public :: zarr_dtype
        integer :: kind = 0                     !! one of the `ZARR_KIND_*` values; 0 if unset
        integer :: item_size = 0                !! bytes per element
        integer :: endian = ZARR_ENDIAN_NONE    !! v2 byte order (`ZARR_ENDIAN_*`)
    contains
        procedure :: name => dtype_name
        procedure :: typestr => dtype_typestr
        procedure :: component_size => dtype_component_size
    end type zarr_dtype

    public :: zarr_dtype_from_name, zarr_dtype_from_typestr
    public :: zarr_byteswap
    public :: zarr_half_to_real32, zarr_real64_to_half, zarr_real32_to_half

    type :: type_entry
        character(len=10) :: name
        character(len=3) :: code     !! typestr without the byte-order character
        integer :: kind
        integer :: item_size
    end type type_entry

    type(type_entry), parameter :: CORE_TYPES(14) = [ &
        type_entry('bool',       'b1 ', ZARR_KIND_BOOL,    1),  &
        type_entry('int8',       'i1 ', ZARR_KIND_INT,     1),  &
        type_entry('int16',      'i2 ', ZARR_KIND_INT,     2),  &
        type_entry('int32',      'i4 ', ZARR_KIND_INT,     4),  &
        type_entry('int64',      'i8 ', ZARR_KIND_INT,     8),  &
        type_entry('uint8',      'u1 ', ZARR_KIND_UINT,    1),  &
        type_entry('uint16',     'u2 ', ZARR_KIND_UINT,    2),  &
        type_entry('uint32',     'u4 ', ZARR_KIND_UINT,    4),  &
        type_entry('uint64',     'u8 ', ZARR_KIND_UINT,    8),  &
        type_entry('float16',    'f2 ', ZARR_KIND_FLOAT,   2),  &
        type_entry('float32',    'f4 ', ZARR_KIND_FLOAT,   4),  &
        type_entry('float64',    'f8 ', ZARR_KIND_FLOAT,   8),  &
        type_entry('complex64',  'c8 ', ZARR_KIND_COMPLEX, 8),  &
        type_entry('complex128', 'c16', ZARR_KIND_COMPLEX, 16) ]

contains

    !> The v3 name of a core data type (`int32`, `float64`, ...).
    pure function dtype_name(self) result(name)
        class(zarr_dtype), intent(in) :: self  !! the data type
        character(len=:), allocatable :: name
        integer :: i
        name = ''
        do i = 1, size(CORE_TYPES)
            if (CORE_TYPES(i)%kind == self%kind .and. CORE_TYPES(i)%item_size == self%item_size) then
                name = trim(CORE_TYPES(i)%name)
                return
            end if
        end do
    end function dtype_name

    !> The v2 typestr (`<i4`, `|b1`, ...). Single-byte types use `|`; others
    !> use their byte order, little-endian if none is set.
    pure function dtype_typestr(self) result(s)
        class(zarr_dtype), intent(in) :: self  !! the data type
        character(len=:), allocatable :: s
        integer :: i
        character(len=1) :: order
        s = ''
        if (self%item_size == 1) then
            order = '|'
        else if (self%endian == ZARR_ENDIAN_BIG) then
            order = '>'
        else
            order = '<'
        end if
        do i = 1, size(CORE_TYPES)
            if (CORE_TYPES(i)%kind == self%kind .and. CORE_TYPES(i)%item_size == self%item_size) then
                s = order // trim(CORE_TYPES(i)%code)
                return
            end if
        end do
    end function dtype_typestr

    !> Size in bytes of the unit that byte order applies to: the element, or
    !> each of its two parts for complex types.
    elemental function dtype_component_size(self) result(n)
        class(zarr_dtype), intent(in) :: self  !! the data type
        integer :: n
        n = self%item_size
        if (self%kind == ZARR_KIND_COMPLEX) n = self%item_size / 2
    end function dtype_component_size

    !> Data type from its v3 name. Names outside the core set are reported as
    !> `ZARR_ERR_UNSUPPORTED`.
    pure subroutine zarr_dtype_from_name(name, dt, stat, errmsg)
        character(len=*), intent(in) :: name  !! v3 data type name, such as `int32`
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: i
        stat = ZARR_OK
        do i = 1, size(CORE_TYPES)
            if (name == trim(CORE_TYPES(i)%name)) then
                dt%kind = CORE_TYPES(i)%kind
                dt%item_size = CORE_TYPES(i)%item_size
                return
            end if
        end do
        call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported data type: ' // name)
    end subroutine zarr_dtype_from_name

    !> Data type from a v2 typestr such as `<f8`. Valid NumPy types that are
    !> not core Zarr types (strings, datetimes, structured, ...) are reported
    !> as `ZARR_ERR_UNSUPPORTED`; anything else as `ZARR_ERR_METADATA`.
    pure subroutine zarr_dtype_from_typestr(s, dt, stat, errmsg)
        character(len=*), intent(in) :: s  !! v2 type string, such as `<i4`
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: i
        stat = ZARR_OK
        if (len(s) < 3) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid dtype: "' // s // '"')
            return
        end if
        if (index('<>|', s(1:1)) == 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid byte order in dtype: "' // s // '"')
            return
        end if
        do i = 1, size(CORE_TYPES)
            if (s(2:) == trim(CORE_TYPES(i)%code)) then
                dt%kind = CORE_TYPES(i)%kind
                dt%item_size = CORE_TYPES(i)%item_size
                if (dt%item_size == 1) then
                    dt%endian = ZARR_ENDIAN_NONE
                else if (s(1:1) == '<') then
                    dt%endian = ZARR_ENDIAN_LITTLE
                else if (s(1:1) == '>') then
                    dt%endian = ZARR_ENDIAN_BIG
                else
                    call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'dtype needs a byte order: "' // s // '"')
                end if
                return
            end if
        end do
        if (index('USOMmV', s(2:2)) > 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported dtype: "' // s // '"')
        else
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid dtype: "' // s // '"')
        end if
    end subroutine zarr_dtype_from_typestr

    !> Reverse the byte order of every `unit`-byte group of `b`, in place.
    pure subroutine zarr_byteswap(b, unit)
        integer(int8), intent(inout) :: b(:)  !! the bytes, swapped in place
        integer, intent(in) :: unit  !! size of each value whose bytes are reversed
        integer(int64) :: i
        if (unit <= 1) return
        do i = 1, size(b, kind=int64) - unit + 1, unit
            b(i:i+unit-1) = b(i+unit-1:i:-1)
        end do
    end subroutine zarr_byteswap

    !> Value of IEEE 754 half-precision bits (exact: every float16 is a float32).
    elemental function zarr_half_to_real32(h) result(x)
        integer(int16), intent(in) :: h  !! bits of a float16
        real(real32) :: x
        integer(int32) :: bits, sign, expo, mant, f
        bits = iand(int(h, int32), 65535_int32)
        sign = ishft(bits, -15)
        expo = iand(ishft(bits, -10), 31_int32)
        mant = iand(bits, 1023_int32)
        if (expo == 0) then
            ! zero or subnormal: mant * 2**-24
            x = real(mant, real32) * 2.0_real32**(-24)
            if (sign == 1) x = -x
            if (mant == 0) x = transfer(ishft(sign, 31), 0.0_real32)   ! keep the sign of zero
            return
        else if (expo == 31) then
            f = ior(ior(ishft(sign, 31), int(z'7F800000', int32)), ishft(mant, 13))
        else
            f = ior(ior(ishft(sign, 31), ishft(expo - 15 + 127, 23)), ishft(mant, 13))
        end if
        x = transfer(f, 0.0_real32)
    end function zarr_half_to_real32

    !> Half-precision bits of a double, rounded to nearest, ties to even (as
    !> NumPy converts float64 to float16). Overflow gives infinity; NaN stays
    !> NaN (quiet, with the top bits of its payload).
    elemental function zarr_real64_to_half(x) result(h)
        real(real64), intent(in) :: x  !! value to convert
        integer(int16) :: h
        integer(int64) :: f, sign, expo, mant, e, m, hm, rem, half, shift, r
        f = transfer(x, 0_int64)
        sign = ishft(f, -63)
        expo = iand(ishft(f, -52), 2047_int64)
        mant = iand(f, 4503599627370495_int64)          ! 2**52 - 1
        if (expo == 2047) then                           ! infinity or NaN
            r = 31744                                    ! 0x7c00
            if (mant /= 0) then
                r = ior(r, ishft(mant, -42))
                if (iand(r, 1023_int64) == 0) r = ior(r, 512_int64)
                r = ior(r, 512_int64)                    ! quiet
            end if
        else
            e = expo - 1023 + 15
            if (expo == 0 .or. e < -10) then             ! rounds to zero
                r = 0
            else if (e <= 0) then                        ! half subnormal
                m = ior(mant, 4503599627370496_int64)    ! implicit bit 2**52
                shift = 43 - e
                hm = ishft(m, -shift)
                rem = m - ishft(hm, shift)
                half = ishft(1_int64, shift - 1)
                if (rem > half .or. (rem == half .and. iand(hm, 1_int64) == 1)) hm = hm + 1
                r = hm
            else if (e >= 31) then                       ! overflow
                r = 31744
            else
                hm = ishft(mant, -42)
                rem = iand(mant, 4398046511103_int64)    ! 2**42 - 1
                half = 2199023255552_int64               ! 2**41
                if (rem > half .or. (rem == half .and. iand(hm, 1_int64) == 1)) hm = hm + 1
                r = ishft(e, 10) + hm                    ! a carry out of hm moves into the exponent
                if (r > 31744) r = 31744
            end if
        end if
        r = ior(r, ishft(sign, 15))
        if (r > 32767) r = r - 65536
        h = int(r, int16)
    end function zarr_real64_to_half

    !> Half-precision bits of a float32 (exactly as from the same double).
    elemental function zarr_real32_to_half(x) result(h)
        real(real32), intent(in) :: x  !! value to convert
        integer(int16) :: h
        h = zarr_real64_to_half(real(x, real64))
    end function zarr_real32_to_half

end module zarr_data_types
