!> Phase 5 types in arrays: converting reads and writes between numeric
!> kinds; strings and bytes of fixed and variable length; datetimes. Both
!> formats, in a memory store.
program test_types
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf, ieee_quiet_nan, ieee_is_nan
    use zarr
    use zarr_assert
    implicit none

    integer :: stat

    call test_integer_conversions()
    call test_float_conversions()
    call test_complex_conversions()
    call test_datetimes()
    call test_variable_strings()
    call test_fixed_text()
    call test_bytes()
    call test_text_errors()
    call assert_summary()

contains

    !> A new array in a fresh memory store.
    subroutine new_array(data_type, shape, chunks, a, fmt, fill)
        character(len=*), intent(in) :: data_type  !! data type name
        integer, intent(in) :: shape(:)  !! shape, Fortran order
        integer, intent(in) :: chunks(:)  !! chunk shape, Fortran order
        type(zarr_array), intent(out) :: a  !! the array
        integer, intent(in) :: fmt  !! Zarr format
        class(*), intent(in), optional :: fill  !! fill value
        type(zarr_memory_store) :: mem
        character(len=:), allocatable :: msg
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, data_type, shape, chunks, stat, msg, fill_value=fill, zarr_format=fmt)
        call assert_equal(stat, ZARR_OK, 'create ' // data_type)
        if (stat /= ZARR_OK) print '(a)', msg
    end subroutine new_array

    ! ---- numbers --------------------------------------------------------------

    !> Integers of other sizes, with range checks; unsigned values above
    !> the signed range.
    subroutine test_integer_conversions()
        type(zarr_array) :: a
        integer(int8) :: i8(4)
        integer(int16) :: i16(4)
        integer(int32) :: i32(4)
        integer(int64) :: i64(4)
        real(real64) :: r64(4)
        character(len=:), allocatable :: msg
        integer :: fmt

        do fmt = 2, 3
            ! uint16 data into wider and narrower kinds
            call new_array('uint16', [4], [3], a, fmt)
            i32 = [0, 1, 65535, 40000]
            call a%write(i32, stat)
            call assert_equal(stat, ZARR_OK, 'uint16: write from int32')
            i64 = 0
            call a%read(i64, stat)
            call check(stat == ZARR_OK .and. all(i64 == [0, 1, 65535, 40000]), 'uint16: read into int64')
            call a%read(i16, stat)
            call check(stat == ZARR_OK .and. all(i16 == [0_int16, 1_int16, -1_int16, -25536_int16]), &
                'uint16: int16 gets the bit patterns')
            call a%read(i8, stat, msg)
            call check(stat == ZARR_ERR_TYPE .and. index(msg, 'element 3') > 0 .and. index(msg, 'integer(int8)') > 0, &
                'uint16: int8 out of range')
            call a%read(r64, stat)
            call check(stat == ZARR_OK .and. all(r64 == [0d0, 1d0, 65535d0, 40000d0]), 'uint16: read into real64')
            i32 = [1, 2, -3, 4]
            call a%write(i32, stat, msg)
            call check(stat == ZARR_ERR_TYPE .and. index(msg, 'uint16') > 0, 'uint16: negative refused')
            call a%read(i64, stat)
            call check(all(i64 == [0, 1, 65535, 40000]), 'uint16: nothing written on a range error')

            ! int16 from int64, partial
            call new_array('int16', [5], [2], a, fmt, fill=-1)
            call a%write([7_int64, -32768_int64], stat, start=[2_int64])
            call assert_equal(stat, ZARR_OK, 'int16: partial write from int64')
            call a%write([32768_int64], stat, start=[4_int64])
            call assert_equal(stat, ZARR_ERR_TYPE, 'int16: 32768 out of range')
            call a%read(i32(1:4), stat, count=[4_int64])
            call check(stat == ZARR_OK .and. all(i32 == [-1, 7, -32768, -1]), 'int16: read into int32')

            ! uint64 above 2**63
            call new_array('uint64', [2], [2], a, fmt)
            call a%write([-1_int64, 5_int64], stat)
            call a%read(r64(1:2), stat)
            call check(stat == ZARR_OK .and. r64(1) == 2d0**64 .and. r64(2) == 5d0, 'uint64: big values as reals')
            call a%read(i32(1:2), stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'uint64: 2**64-1 does not fit int32')

            ! reals do not become integers
            call new_array('int32', [2], [2], a, fmt)
            call a%write([1.0_real64, 2.0_real64], stat, msg)
            call check(stat == ZARR_ERR_TYPE .and. index(msg, 'int32') > 0, 'int32: real64 write refused')
        end do
    end subroutine test_integer_conversions

    !> float16 through real32 and real64; float32 overflow; infinities and
    !> NaN pass.
    subroutine test_float_conversions()
        type(zarr_array) :: a
        real(real32) :: r32(4)
        real(real64) :: r64(4), inf, nan
        integer(int8), allocatable :: b(:)
        integer :: fmt

        inf = ieee_value(inf, ieee_positive_inf)
        nan = ieee_value(nan, ieee_quiet_nan)
        do fmt = 2, 3
            call new_array('float16', [4], [4], a, fmt)
            call a%write([1.5_real64, -2.0_real64, 65504.0_real64, 0.1_real64], stat)
            call assert_equal(stat, ZARR_OK, 'float16: write from real64')
            allocate(b(8))
            call a%read_bytes([0_int64], [4_int64], b, stat)
            call assert_equal(b, transfer([int(z'3E00', int16), int(z'C000', int16), int(z'7BFF', int16), &
                int(z'2E66', int16)], [0_int8]), 'float16: bits of 1.5, -2, 65504, 0.1')
            deallocate(b)
            call a%read(r32, stat)
            call check(stat == ZARR_OK .and. all(r32(1:3) == [1.5, -2.0, 65504.0]) .and. &
                abs(r32(4) - 0.1) < 1e-4, 'float16: read into real32')
            call a%write([65520.0_real64, 1d0, 1d0, 1d0], stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'float16: 65520 rounds to infinity: refused')
            call a%write([inf, -inf, nan, 0d0], stat)
            call assert_equal(stat, ZARR_OK, 'float16: infinities and NaN written')
            call a%read(r64, stat)
            call check(r64(1) == inf .and. r64(2) == -inf .and. ieee_is_nan(r64(3)), 'float16: infinities and NaN read')
            call a%write([1_int32, 2_int32, 3_int32, 2049_int32], stat)
            call a%read(r64, stat)
            call check(stat == ZARR_OK .and. all(r64 == [1d0, 2d0, 3d0, 2048d0]), 'float16: integers round')

            call new_array('float32', [2], [2], a, fmt)
            call a%write([1d39, 0d0], stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'float32: 1e39 refused')
            call a%write([huge(0.0_real32) * 1d0, inf], stat)
            call a%read(r64(1:2), stat)
            call check(stat == ZARR_OK .and. r64(1) == huge(0.0_real32) .and. r64(2) == inf, 'float32: largest and inf')

            call new_array('float64', [2], [2], a, fmt)
            call a%write([1.25, -3.0], stat)
            call a%read(r64(1:2), stat)
            call check(stat == ZARR_OK .and. all(r64(1:2) == [1.25d0, -3d0]), 'float64: from real32')
        end do
    end subroutine test_float_conversions

    !> Complex from reals and integers; complex refused for real arrays.
    subroutine test_complex_conversions()
        type(zarr_array) :: a
        complex(real64) :: c(2)
        complex(real32) :: c32(2)
        real(real64) :: r(2)

        call new_array('complex64', [2], [2], a, 3)
        call a%write([1.5d0, -2d0], stat)
        call a%read(c, stat)
        call check(stat == ZARR_OK .and. all(c == [(1.5d0, 0d0), (-2d0, 0d0)]), 'complex64: from real64')
        call a%write([(1d0, 2d0), (3d0, 1d40)], stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'complex64: imaginary part out of range')
        call a%read(r, stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'complex64: not into real')
        call new_array('int8', [2], [2], a, 2)
        call a%write([-3_int8, 4_int8], stat)
        call a%read(c32, stat)
        call check(stat == ZARR_OK .and. all(c32 == [(-3.0, 0.0), (4.0, 0.0)]), 'int8: into complex64')
        call a%write(c32, stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'int8: complex write refused')
    end subroutine test_complex_conversions

    !> datetime64 as int64 (NaT fill), and converting to int32.
    subroutine test_datetimes()
        type(zarr_array) :: a
        integer(int64) :: t(3)
        integer(int32) :: t32(3)
        integer :: fmt
        do fmt = 2, 3
            call new_array('datetime64[ms]', [3], [2], a, fmt)
            call check(a%data_type() == 'datetime64[ms]', 'datetime: data type name')
            call a%write([1700000000000_int64], stat, start=[2_int64])
            call a%read(t, stat)
            call check(stat == ZARR_OK .and. all(t == [-huge(0_int64) - 1, 1700000000000_int64, -huge(0_int64) - 1]), &
                'datetime: NaT fill and value')
            call a%read(t32, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'datetime: NaT does not fit int32')
            call new_array('timedelta64[10s]', [3], [3], a, fmt)
            call a%write([1_int32, -2_int32, 3_int32], stat)
            call a%read(t, stat)
            call check(stat == ZARR_OK .and. all(t == [1, -2, 3]), 'timedelta: from int32')
        end do
    end subroutine test_datetimes

    ! ---- text and bytes -------------------------------------------------------

    !> Variable-length strings: whole, partial, 2-D, empty chunks, UTF-8.
    subroutine test_variable_strings()
        type(zarr_array) :: a
        type(zarr_string), allocatable :: v(:)
        character(len=8) :: x(3, 2), y(2)
        character(len=*), parameter :: e_acute = char(195) // char(169)
        character(len=:), allocatable :: msg
        integer :: fmt, k

        do fmt = 2, 3
            call new_array('string', [3, 2], [2, 2], a, fmt)
            call check(a%data_type() == 'string', 'string: data type')
            call a%read_strings(v, stat)
            call check(stat == ZARR_OK .and. size(v) == 6, 'string: fill read')
            if (stat == ZARR_OK) call check(all([(len(v(k)%s) == 0, k = 1, 6)]), 'string: fill is empty')
            x = reshape([character(len=8) :: 'a', 'bb', 'caf' // e_acute, '', 'tail  ', 'z'], [3, 2])
            call a%write(x, stat, msg)
            call assert_equal(stat, ZARR_OK, 'string: write 2-D')
            call a%read_strings(v, stat)
            call check(stat == ZARR_OK .and. v(3)%s == 'caf' // e_acute .and. v(5)%s == 'tail' .and. &
                len(v(4)%s) == 0, 'string: values (trailing blanks trimmed)')
            call a%read(y, stat, start=[2_int64, 2_int64], count=[2_int64, 1_int64])
            call check(stat == ZARR_OK .and. y(1) == 'tail' .and. y(2) == 'z', 'string: partial typed read')
            call a%write_strings([zarr_string('  lead'), zarr_string('x y ')], stat, start=[1_int64, 1_int64], &
                count=[2_int64, 1_int64])
            call a%read_strings(v, stat)
            call check(stat == ZARR_OK .and. v(1)%s == '  lead' .and. v(2)%s == 'x y ' .and. v(6)%s == 'z', &
                'string: write_strings keeps blanks')
            call a%write_strings([zarr_string(char(255))], stat, start=[1_int64, 1_int64], count=[1_int64, 1_int64])
            call assert_equal(stat, ZARR_ERR_TYPE, 'string: invalid UTF-8 refused')
        end do
    end subroutine test_variable_strings

    !> Fixed-length text: U<n> (UTF-32) and the fill value.
    subroutine test_fixed_text()
        type(zarr_array) :: a
        type(zarr_string), allocatable :: v(:)
        character(len=6) :: x(3)
        character(len=2) :: short(3)
        integer(int8), allocatable :: b(:)
        integer :: fmt
        do fmt = 2, 3
            call new_array('U3', [3], [2], a, fmt, fill='ab')
            call a%read(x, stat)
            call check(stat == ZARR_OK .and. all(x == 'ab'), 'U3: fill')
            call a%write([character(len=6) :: 'xyz', '', 'q'], stat)
            call assert_equal(stat, ZARR_OK, 'U3: write')
            allocate(b(36))
            call a%read_bytes([0_int64], [3_int64], b, stat)
            call check(stat == ZARR_OK .and. b(1) == iachar('x') .and. b(5) == iachar('y') .and. all(b(13:24) == 0), &
                'U3: UTF-32 code points, zero padded')
            deallocate(b)
            call a%read(short, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'U3: xyz is too long for len=2')
            call a%write([character(len=6) :: 'abcd', '', ''], stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'U3: 4 characters do not fit')
            call a%read_strings(v, stat)
            call check(stat == ZARR_OK .and. v(1)%s == 'xyz' .and. len(v(2)%s) == 0 .and. v(3)%s == 'q', &
                'U3: unchanged after the error')
        end do
    end subroutine test_fixed_text

    !> Bytes: S<n> (trailing zeros dropped), V<n>, r<N> and variable length.
    subroutine test_bytes()
        type(zarr_array) :: a
        type(zarr_string), allocatable :: v(:)
        character(len=4) :: x(2)
        integer :: fmt
        do fmt = 2, 3
            call new_array('S4', [2], [2], a, fmt)
            call a%write([character(len=4) :: 'ab', 'abcd'], stat)
            call a%read_strings(v, stat)
            call check(stat == ZARR_OK .and. v(1)%s == 'ab' .and. v(2)%s == 'abcd', 'S4: values')
            call new_array('V2', [2], [2], a, fmt)
            call a%write_strings([zarr_string(char(0) // char(1)), zarr_string('xy')], stat)
            call a%read_strings(v, stat)
            call check(stat == ZARR_OK .and. v(1)%s == char(0) // char(1) .and. v(2)%s == 'xy', 'V2: raw values')
            call a%write_strings([zarr_string('x'), zarr_string('yz')], stat)
            call a%read_strings(v, stat)
            call check(stat == ZARR_OK .and. v(1)%s == 'x' // char(0), 'V2: short values padded with zeros')
            call a%write_strings([zarr_string('xyz'), zarr_string('')], stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'V2: 3 bytes do not fit')
            call new_array('variable_length_bytes', [2], [1], a, fmt)
            call a%write_strings([zarr_string(char(255) // char(0)), zarr_string('')], stat)
            call a%read_strings(v, stat)
            call check(stat == ZARR_OK .and. v(1)%s == char(255) // char(0) .and. len(v(2)%s) == 0, &
                'vlen bytes: any bytes')
        end do
        call new_array('r16', [2], [2], a, 3)
        call check(a%data_type() == 'r16', 'r16: data type')
        call a%write(['ab', 'cd'], stat)
        call a%read(x, stat)
        call check(stat == ZARR_OK .and. x(1) == 'ab' .and. x(2) == 'cd', 'r16: values')
    end subroutine test_bytes

    !> Strings refused where they do not belong, and numbers into text arrays.
    subroutine test_text_errors()
        type(zarr_array) :: a
        type(zarr_string), allocatable :: v(:)
        integer(int8), allocatable :: b(:)
        integer(int32) :: i(2)
        type(zarr_memory_store) :: mem
        call new_array('string', [2], [2], a, 3)
        call a%read(i, stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'string: no integers')
        allocate(b(2))
        call a%read_bytes([0_int64], [2_int64], b, stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'string: no bytes')
        call a%write_strings([zarr_string('a')], stat)
        call assert_equal(stat, ZARR_ERR_SELECTION, 'string: 1 value for 2 elements')
        call new_array('int32', [2], [2], a, 3)
        call a%read_strings(v, stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'int32: no strings')
        call a%write(['a', 'b'], stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'int32: no text')
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'string', [4_int64], [2_int64], stat, shards=[4_int64])
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'string: no sharding')
    end subroutine test_text_errors

end program test_types
