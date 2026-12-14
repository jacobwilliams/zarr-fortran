!> Data types: v3 names, v2 typestrs, byte swapping, float16 conversion.
program test_dtype
    use zarr
    use zarr_assert
    implicit none

    call test_names()
    call test_typestrs()
    call test_byteswap()
    call test_half_known()
    call test_half_round_trip()
    call assert_summary()

contains

    !> v3 names to data types and back.
    subroutine test_names()
        character(len=10), parameter :: names(14) = [character(len=10) :: 'bool', 'int8', 'int16', &
            'int32', 'int64', 'uint8', 'uint16', 'uint32', 'uint64', 'float16', 'float32', 'float64', &
            'complex64', 'complex128']
        integer, parameter :: sizes(14) = [1, 1, 2, 4, 8, 1, 2, 4, 8, 2, 4, 8, 8, 16]
        type(zarr_dtype) :: dt
        integer :: i, stat
        character(len=:), allocatable :: msg

        do i = 1, size(names)
            call zarr_dtype_from_name(trim(names(i)), dt, stat)
            call assert_equal(stat, ZARR_OK, 'from_name ' // trim(names(i)))
            call assert_equal(dt%item_size, sizes(i), 'item size ' // trim(names(i)))
            call assert_equal(dt%name(), trim(names(i)), 'name round trip ' // trim(names(i)))
            call assert_equal(dt%endian, ZARR_ENDIAN_NONE, 'v3 types carry no byte order ' // trim(names(i)))
        end do
        call zarr_dtype_from_name('complex64', dt, stat)
        call assert_equal(dt%component_size(), 4, 'complex64 components are 4 bytes')

        call zarr_dtype_from_name('string', dt, stat, msg)
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'string is not a core type')
        call assert_equal(msg, 'unsupported data type: string', 'message names the type')
        call zarr_dtype_from_name('Int32', dt, stat)
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'names are case-sensitive')
    end subroutine test_names

    !> v2 type strings to data types and back.
    subroutine test_typestrs()
        type(zarr_dtype) :: dt
        integer :: stat

        call typestr_case('<i4', 'int32', ZARR_ENDIAN_LITTLE)
        call typestr_case('>i4', 'int32', ZARR_ENDIAN_BIG)
        call typestr_case('|b1', 'bool', ZARR_ENDIAN_NONE)
        call typestr_case('|i1', 'int8', ZARR_ENDIAN_NONE)
        call typestr_case('|u1', 'uint8', ZARR_ENDIAN_NONE)
        call typestr_case('<u8', 'uint64', ZARR_ENDIAN_LITTLE)
        call typestr_case('<f2', 'float16', ZARR_ENDIAN_LITTLE)
        call typestr_case('>f8', 'float64', ZARR_ENDIAN_BIG)
        call typestr_case('<c8', 'complex64', ZARR_ENDIAN_LITTLE)
        call typestr_case('>c16', 'complex128', ZARR_ENDIAN_BIG)

        ! A 1-byte type written with a byte order is accepted and printed with '|'.
        call zarr_dtype_from_typestr('<u1', dt, stat)
        call assert_equal(stat, ZARR_OK, '<u1 accepted')
        call assert_equal(dt%typestr(), '|u1', '<u1 written as |u1')

        call zarr_dtype_from_typestr('|i2', dt, stat)
        call assert_equal(stat, ZARR_ERR_METADATA, '|i2 lacks a byte order')
        call zarr_dtype_from_typestr('<U10', dt, stat)
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'fixed-length unicode is unsupported')
        call zarr_dtype_from_typestr('|O', dt, stat)
        call assert_equal(stat, ZARR_ERR_METADATA, '|O is too short to be a typestr')
        call zarr_dtype_from_typestr('<M8[ns]', dt, stat)
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'datetime64 is unsupported')
        call zarr_dtype_from_typestr('<i3', dt, stat)
        call assert_equal(stat, ZARR_ERR_METADATA, '<i3 is not a type')
        call zarr_dtype_from_typestr('xi4', dt, stat)
        call assert_equal(stat, ZARR_ERR_METADATA, 'invalid byte order character')
    end subroutine test_typestrs

    !> One type string and what it must give.
    subroutine typestr_case(s, name, endian)
        character(len=*), intent(in) :: s  !! v2 type string
        character(len=*), intent(in) :: name  !! v3 name it must give
        integer, intent(in) :: endian  !! byte order it must give
        type(zarr_dtype) :: dt
        integer :: stat
        call zarr_dtype_from_typestr(s, dt, stat)
        call assert_equal(stat, ZARR_OK, 'typestr ' // s)
        call assert_equal(dt%name(), name, 'typestr ' // s // ' name')
        call assert_equal(dt%endian, endian, 'typestr ' // s // ' byte order')
        call assert_equal(dt%typestr(), s, 'typestr ' // s // ' round trip')
    end subroutine typestr_case

    !> Byte swapping in units of 2, 4 and 8.
    subroutine test_byteswap()
        integer(int8) :: b(8)
        b = int([1, 2, 3, 4, 5, 6, 7, 8], int8)
        call zarr_byteswap(b, 4)
        call assert_equal(b, int([4, 3, 2, 1, 8, 7, 6, 5], int8), 'swap 4-byte units')
        call zarr_byteswap(b, 4)
        call zarr_byteswap(b, 1)
        call assert_equal(b, int([1, 2, 3, 4, 5, 6, 7, 8], int8), 'swap twice, and unit 1 is a no-op')
        call zarr_byteswap(b, 8)
        call assert_equal(b, int([8, 7, 6, 5, 4, 3, 2, 1], int8), 'swap 8-byte unit')
    end subroutine test_byteswap

    !> Expected bits from NumPy: np.float64(x).astype(np.float16).
    subroutine test_half_known()
        call half_case(0.0_real64, int(z'0000'), '0')
        call half_case(-0.0_real64, int(z'8000'), '-0')
        call half_case(1.0_real64, int(z'3C00'), '1')
        call half_case(-2.0_real64, int(z'C000'), '-2')
        call half_case(65504.0_real64, int(z'7BFF'), 'max')
        call half_case(65519.0_real64, int(z'7BFF'), 'just below the rounding point to inf')
        call half_case(65520.0_real64, int(z'7C00'), 'rounds to inf')
        call half_case(1e300_real64, int(z'7C00'), 'overflow to inf')
        call half_case(2.0_real64**(-24), int(z'0001'), 'smallest subnormal')
        call half_case(2.0_real64**(-25), int(z'0000'), 'half the smallest subnormal ties to even (0)')
        call half_case(1.5_real64 * 2.0_real64**(-25), int(z'0001'), 'above the tie rounds up')
        call half_case(2.0_real64**(-26), int(z'0000'), 'underflow to 0')
        call half_case(2.0_real64**(-14), int(z'0400'), 'smallest normal')
        call half_case(0.1_real64, int(z'2E66'), '0.1')
        call half_case(1.0_real64 / 3, int(z'3555'), '1/3')
        call half_case(1.0_real64 + 2.0_real64**(-11), int(z'3C00'), 'tie to even, down')
        call half_case(1.0_real64 + 3 * 2.0_real64**(-11), int(z'3C02'), 'tie to even, up')
        call half_case(1.5_real64, int(z'3E00'), '1.5')
        call half_case(transfer(int(z'7FF0000000000000', int64), 1.0_real64), int(z'7C00'), 'inf')
        call half_case(transfer(int(z'7FF8000000000000', int64), 1.0_real64), int(z'7E00'), 'NaN')
        call check(zarr_half_to_real32(int(z'3555', int16)) == 0.333251953125_real32, 'float16 to real32')
        call check(zarr_real32_to_half(0.5_real32) == int(z'3800', int16), 'real32 to float16')
    end subroutine test_half_known

    !> One float64 to float16 conversion.
    subroutine half_case(x, bits, name)
        real(real64), intent(in) :: x  !! value to convert
        integer, intent(in) :: bits  !! expected float16 bits
        character(len=*), intent(in) :: name  !! check name
        integer :: got
        got = iand(int(zarr_real64_to_half(x)), 65535)
        call assert_equal(got, bits, 'float16 ' // name)
    end subroutine half_case

    !> Every non-NaN float16 survives float16 -> real32 -> float16.
    subroutine test_half_round_trip()
        integer :: i, bad
        integer(int16) :: h
        bad = 0
        do i = 0, 65535
            if (iand(i, int(z'7C00')) == int(z'7C00') .and. iand(i, 1023) /= 0) cycle   ! NaN
            h = int(merge(i - 65536, i, i > 32767), int16)
            if (zarr_real32_to_half(zarr_half_to_real32(h)) /= h) bad = bad + 1
        end do
        call assert_equal(bad, 0, 'every float16 round-trips through real32')
    end subroutine test_half_round_trip

end program test_dtype
