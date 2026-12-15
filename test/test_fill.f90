!> Fill values: every JSON form the specifications allow, range checks, and
!> writing them back.
program test_fill
    use zarr
    use zarr_json
    use zarr_assert
    implicit none

    call test_integers()
    call test_bool()
    call test_floats()
    call test_complex()
    call test_writing()
    call test_round_trips()
    call test_extension_types()
    call test_base64()
    call assert_summary()

contains

    !> Parse the JSON value `value` as the fill value of `type_name`.
    subroutine parse(value, type_name, zarr_format, fill, stat)
        character(len=*), intent(in) :: value  !! fill value as JSON text
        character(len=*), intent(in) :: type_name  !! v3 data type name
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3
        integer(int8), allocatable, intent(out) :: fill(:)  !! the fill value, native bytes
        integer, intent(out) :: stat  !! status code
        type(json_core) :: json
        type(json_value), pointer :: root, p
        type(zarr_dtype) :: dt
        call zarr_dtype_from_name(type_name, dt, stat)
        call zarr_json_init(json)
        call json%deserialize(root, '[' // value // ']')
        call json%get_child(root, 1_json_IK, p)
        call zarr_fill_from_json(json, p, dt, zarr_format, fill, stat)
        call json%destroy(root)
    end subroutine parse

    !> Parse and expect success with these native bytes (given little-endian).
    subroutine ok(value, type_name, le_bytes, name, zarr_format)
        character(len=*), intent(in) :: value  !! fill value as JSON text
        character(len=*), intent(in) :: type_name  !! v3 data type name
        integer, intent(in) :: le_bytes(:)  !! expected bytes, little-endian
        character(len=*), intent(in) :: name  !! check name
        integer, intent(in), optional :: zarr_format  !! Zarr format (default 3)
        integer(int8), allocatable :: fill(:), want(:)
        integer :: stat, fmt
        fmt = 3
        if (present(zarr_format)) fmt = zarr_format
        call parse(value, type_name, fmt, fill, stat)
        call assert_equal(stat, ZARR_OK, name // ' (stat)')
        if (stat /= ZARR_OK) return
        want = int(le_bytes, int8)
        if (.not. ZARR_LITTLE_ENDIAN_HOST) want = want(size(want):1:-1)
        call assert_equal(fill, want, name)
    end subroutine ok

    !> A fill value that must be refused with `code`.
    subroutine fails(value, type_name, code, name, zarr_format)
        character(len=*), intent(in) :: value  !! fill value as JSON text
        character(len=*), intent(in) :: type_name  !! v3 data type name
        integer, intent(in) :: code  !! expected status code
        character(len=*), intent(in) :: name  !! check name
        integer, intent(in), optional :: zarr_format  !! Zarr format (default 3)
        integer(int8), allocatable :: fill(:)
        integer :: stat, fmt
        fmt = 3
        if (present(zarr_format)) fmt = zarr_format
        call parse(value, type_name, fmt, fill, stat)
        call assert_equal(stat, code, name)
    end subroutine fails

    !> Integer fill values and their ranges.
    subroutine test_integers()
        call ok('127', 'int8', [127], 'int8 max')
        call ok('-128', 'int8', [128], 'int8 min')
        call fails('128', 'int8', ZARR_ERR_METADATA, 'int8 overflow')
        call fails('-129', 'int8', ZARR_ERR_METADATA, 'int8 underflow')
        call ok('255', 'uint8', [255], 'uint8 max')
        call fails('-1', 'uint8', ZARR_ERR_METADATA, 'uint8 negative')
        call fails('256', 'uint8', ZARR_ERR_METADATA, 'uint8 overflow')
        call ok('-32768', 'int16', [0, 128], 'int16 min')
        call ok('65535', 'uint16', [255, 255], 'uint16 max')
        call ok('4294967295', 'uint32', [255, 255, 255, 255], 'uint32 max')
        call fails('4294967296', 'uint32', ZARR_ERR_METADATA, 'uint32 overflow')
        call ok('-2147483648', 'int32', [0, 0, 0, 128], 'int32 min')
        call ok('-9223372036854775808', 'int64', [0, 0, 0, 0, 0, 0, 0, 128], 'int64 min')
        call ok('9223372036854775807', 'uint64', [255, 255, 255, 255, 255, 255, 255, 127], 'uint64 2**63-1')
        call fails('18446744073709551615', 'uint64', ZARR_ERR_UNSUPPORTED, 'uint64 2**64-1')
        call fails('9223372036854775808', 'uint64', ZARR_ERR_UNSUPPORTED, 'uint64 2**63')
        call fails('9223372036854775808', 'int64', ZARR_ERR_METADATA, 'int64 overflow')
        call fails('-1', 'uint64', ZARR_ERR_METADATA, 'uint64 negative')
        call ok('2.0', 'int32', [2, 0, 0, 0], 'integral real accepted for an integer type')
        call fails('2.5', 'int32', ZARR_ERR_METADATA, 'fractional real rejected')
        call fails('"NaN"', 'int32', ZARR_ERR_METADATA, 'string rejected for an integer type')
        call fails('true', 'int32', ZARR_ERR_METADATA, 'boolean rejected for an integer type')
    end subroutine test_integers

    !> Boolean fill values.
    subroutine test_bool()
        call ok('true', 'bool', [1], 'true')
        call ok('false', 'bool', [0], 'false')
        call fails('1', 'bool', ZARR_ERR_METADATA, 'number rejected for bool')
    end subroutine test_bool

    !> Float fill values in every JSON form.
    subroutine test_floats()
        call ok('0.1', 'float64', [154, 153, 153, 153, 153, 153, 185, 63], 'float64 0.1')
        call ok('0.1', 'float32', [205, 204, 204, 61], 'float32 0.1')
        call ok('0.1', 'float16', [102, 46], 'float16 0.1')
        call ok('3', 'float64', [0, 0, 0, 0, 0, 0, 8, 64], 'integer accepted for a float type')
        call ok('-0.0', 'float64', [0, 0, 0, 0, 0, 0, 0, 128], 'negative zero keeps its sign')
        call ok('"NaN"', 'float64', [0, 0, 0, 0, 0, 0, 248, 127], 'float64 NaN')
        call ok('"NaN"', 'float32', [0, 0, 192, 127], 'float32 NaN')
        call ok('"NaN"', 'float16', [0, 126], 'float16 NaN')
        call ok('"Infinity"', 'float32', [0, 0, 128, 127], 'float32 inf')
        call ok('"-Infinity"', 'float16', [0, 252], 'float16 -inf')
        call ok('"-Infinity"', 'float64', [0, 0, 0, 0, 0, 0, 240, 255], 'float64 -inf')
        call ok('1e300', 'float32', [0, 0, 128, 127], 'float32 overflow becomes inf')
        call ok('-1e300', 'float32', [0, 0, 128, 255], 'float32 overflow becomes -inf')
        call ok('"0x7fc00001"', 'float32', [1, 0, 192, 127], 'hex NaN payload')
        call ok('"0x3ff0000000000000"', 'float64', [0, 0, 0, 0, 0, 0, 240, 63], 'hex 1.0')
        call ok('"0x3C00"', 'float16', [0, 60], 'hex uppercase digits')
        call fails('"0x7fc00001"', 'float32', ZARR_ERR_METADATA, 'hex is v3 only', zarr_format=2)
        call fails('"0x7fc0000100"', 'float32', ZARR_ERR_METADATA, 'hex too long')
        call fails('"0xzz"', 'float32', ZARR_ERR_METADATA, 'hex with bad digits')
        call fails('"nan"', 'float32', ZARR_ERR_METADATA, 'special names are case-sensitive')
        call fails('null', 'float32', ZARR_ERR_METADATA, 'null is not a float')
        call ok('"NaN"', 'float32', [0, 0, 192, 127], 'NaN in v2', zarr_format=2)
    end subroutine test_floats

    !> Complex fill values.
    subroutine test_complex()
        call ok('[1.5, -2.0]', 'complex64', [0, 0, 192, 63, 0, 0, 0, 192], 'complex64')
        call ok('[1.5, "NaN"]', 'complex128', [0, 0, 0, 0, 0, 0, 248, 63, 0, 0, 0, 0, 0, 0, 248, 127], &
            'complex128 with a NaN part')
        call fails('[1.5]', 'complex64', ZARR_ERR_METADATA, 'complex needs two parts')
        call fails('1.5', 'complex64', ZARR_ERR_METADATA, 'complex needs an array')
        call fails('[1.5, true]', 'complex64', ZARR_ERR_METADATA, 'complex parts must be numbers')
    end subroutine test_complex

    !> Write the fill value of `type_name` given as native bytes; compare the JSON text.
    subroutine written(type_name, le_bytes, zarr_format, want, name, code)
        character(len=*), intent(in) :: type_name  !! v3 data type name
        integer, intent(in) :: le_bytes(:)  !! fill value bytes, little-endian
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3
        character(len=*), intent(in) :: want  !! JSON text expected for the fill_value member
        character(len=*), intent(in) :: name  !! check name
        integer, intent(in), optional :: code  !! expected status code (default `ZARR_OK`)
        type(json_core) :: json
        type(json_value), pointer :: root, p
        type(zarr_dtype) :: dt
        integer(int8), allocatable :: fill(:)
        character(len=:), allocatable :: s
        integer :: stat
        call zarr_dtype_from_name(type_name, dt, stat)
        fill = int(le_bytes, int8)
        if (.not. ZARR_LITTLE_ENDIAN_HOST) fill = fill(size(fill):1:-1)
        call zarr_json_init(json)
        call json%initialize(no_whitespace=.true.)
        call json%create_object(root, '')
        call zarr_fill_to_json(json, root, dt, zarr_format, fill, stat)
        if (present(code)) then
            call assert_equal(stat, code, name)
        else
            call assert_equal(stat, ZARR_OK, name // ' (stat)')
            call json%get_child(root, 1_json_IK, p)
            call json%serialize(p, s)
            call assert_equal(s, want, name)
        end if
        call json%destroy(root)
    end subroutine written

    !> Fill values written back to JSON.
    subroutine test_writing()
        call written('float64', [0, 0, 0, 0, 0, 0, 248, 127], 3, '"NaN"', 'canonical NaN')
        call written('float32', [1, 0, 192, 127], 3, '"0x7fc00001"', 'NaN payload as hex (v3)')
        call written('float32', [1, 0, 192, 127], 2, '"NaN"', 'NaN payload lost in v2')
        call written('float16', [0, 252], 3, '"-Infinity"', 'float16 -inf')
        call written('float32', [0, 0, 128, 127], 2, '"Infinity"', 'float32 inf')
        call written('int8', [128], 3, '-128', 'int8 min')
        call written('uint8', [255], 3, '255', 'uint8 max')
        call written('uint64', [255, 255, 255, 255, 255, 255, 255, 255], 3, '', 'uint64 2**64-1', &
            code=ZARR_ERR_UNSUPPORTED)
        call written('bool', [1], 3, 'true', 'bool')
        call written('complex64', [0, 0, 192, 63, 0, 0, 192, 127], 3, '[0.15E+1,"NaN"]', 'complex')
        call written('int32', [1, 2], 3, '', 'wrong number of bytes', code=ZARR_ERR_ARGUMENT)
    end subroutine test_writing

    !> Every parsed fill value is written back and parses to the same bytes.
    subroutine test_round_trips()
        call round_trip('0.1', 'float16')
        call round_trip('0.1', 'float32')
        call round_trip('0.1', 'float64')
        call round_trip('-0.0', 'float64')
        call round_trip('5e-324', 'float64')
        call round_trip('1.7976931348623157e308', 'float64')
        call round_trip('3.4028234663852886e38', 'float32')
        call round_trip('6.103515625e-05', 'float16')
        call round_trip('"0x7ff8000000000001"', 'float64')
        call round_trip('"0xfe00"', 'float16')
        call round_trip('[-1.25, "-Infinity"]', 'complex64')
        call round_trip('-9223372036854775808', 'int64')
        call round_trip('9223372036854775807', 'uint64')
        call round_trip('4294967295', 'uint32')
        call round_trip('false', 'bool')
    end subroutine test_round_trips

    !> Fill values of strings, bytes and times, in the forms zarr-python
    !> writes them.
    subroutine test_extension_types()
        ! text (zarr-python writes non-ASCII as \u escapes)
        call ok('"ab"', 'string', [97, 98], 'string')
        call ok('""', 'string', [integer ::], 'empty string')
        call ok('"\u00e9\u20ac"', 'string', [195, 169, 226, 130, 172], 'string: \u escapes become UTF-8')
        call ok('"\u00e9"', 'U2', [233, 0, 0, 0, 0, 0, 0, 0], 'U2: code points, zero-padded')
        call ok('"ab"', 'U2', [97, 0, 0, 0, 98, 0, 0, 0], 'U2: full')
        call fails('"abc"', 'U2', ZARR_ERR_METADATA, 'U2: too long')
        call fails('0', 'string', ZARR_ERR_METADATA, 'string: a number')
        ! bytes: base64; r<N>: integers
        call ok('"YWI="', 'S3', [97, 98, 0], 'S3: base64, zero-padded')
        call ok('"AQID"', 'V3', [1, 2, 3], 'V3: base64')
        call ok('"YWIA"', 'variable_length_bytes', [97, 98, 0], 'variable_length_bytes: base64')
        call fails('"AQIDBA=="', 'V3', ZARR_ERR_METADATA, 'V3: too many bytes')
        call fails('"AQI"', 'V3', ZARR_ERR_METADATA, 'V3: base64 without padding')
        call fails('"A*=="', 'S3', ZARR_ERR_METADATA, 'S3: not base64')
        call ok('[1, 255]', 'r16', [1, 255], 'r16: integers')
        call fails('[1, 256]', 'r16', ZARR_ERR_METADATA, 'r16: above 255')
        call fails('[1]', 'r16', ZARR_ERR_METADATA, 'r16: too few')
        ! times
        call ok('-9223372036854775808', 'datetime64[s]', [0, 0, 0, 0, 0, 0, 0, 128], 'datetime64: NaT')
        call ok('"NaT"', 'timedelta64[D]', [0, 0, 0, 0, 0, 0, 0, 128], 'timedelta64: "NaT"')
        call ok('5', 'datetime64[10ms]', [5, 0, 0, 0, 0, 0, 0, 0], 'datetime64: 5')
        call fails('"now"', 'datetime64[s]', ZARR_ERR_METADATA, 'datetime64: other strings')

        call written('string', [195, 169], 3, '"é"', 'string written as UTF-8')
        call written('U2', [97, 0, 0, 0, 0, 0, 0, 0], 2, '"a"', 'U2 written without its padding')
        call written('S3', [97, 98, 0], 3, '"YWI="', 'S3 written as base64, without its padding')
        call written('V3', [1, 2, 3], 2, '"AQID"', 'V3 written as base64')
        call written('r16', [1, 255], 3, '[1,255]', 'r16 written as integers')
        call written('datetime64[s]', [0, 0, 0, 0, 0, 0, 0, 128], 3, '-9223372036854775808', 'NaT written')

        call round_trip('"\u00e9 \ud83d\ude00"', 'string')
        call round_trip('"\u00e9\u20ac"', 'U3')
        call round_trip('"AAECAwQ="', 'variable_length_bytes')
        call round_trip('[0, 128, 255]', 'r24')
    end subroutine test_extension_types

    !> Base64 encoding and decoding (RFC 4648 test vectors).
    subroutine test_base64()
        character(len=6), parameter :: plain = 'foobar'
        character(len=8), parameter :: coded(0:6) = [character(len=8) :: '', 'Zg==', 'Zm8=', 'Zm9v', 'Zm9vYg==', &
                                                     'Zm9vYmE=', 'Zm9vYmFy']
        integer(int8), allocatable :: b(:)
        integer :: n, stat
        do n = 0, 6
            call assert_equal(zarr_base64_encode(transfer(plain(1:n), [0_int8], n)), trim(coded(n)), &
                              'base64 of "' // plain(1:n) // '"')
            call zarr_base64_decode(trim(coded(n)), b, stat)
            call check(stat == ZARR_OK .and. all(b == transfer(plain(1:n), [0_int8], n)) .and. size(b) == n, &
                       'base64 decoding "' // trim(coded(n)) // '"')
        end do
        call zarr_base64_decode('Zm9', b, stat)
        call assert_equal(stat, ZARR_ERR_METADATA, 'base64: length not a multiple of 4')
        call zarr_base64_decode('Zm 9', b, stat)
        call assert_equal(stat, ZARR_ERR_METADATA, 'base64: a space')
    end subroutine test_base64

    !> A fill value parsed, written and parsed again is unchanged.
    subroutine round_trip(value, type_name)
        character(len=*), intent(in) :: value  !! fill value as JSON text
        character(len=*), intent(in) :: type_name  !! v3 data type name
        type(json_core) :: json
        type(json_value), pointer :: root, p
        type(zarr_dtype) :: dt
        integer(int8), allocatable :: fill(:), again(:)
        character(len=:), allocatable :: s
        integer :: stat
        call parse(value, type_name, 3, fill, stat)
        call assert_equal(stat, ZARR_OK, 'round trip parse ' // value)
        call zarr_dtype_from_name(type_name, dt, stat)
        call zarr_json_init(json)
        call json%create_object(root, '')
        call zarr_fill_to_json(json, root, dt, 3, fill, stat)
        call json%get_child(root, 1_json_IK, p)
        call json%serialize(p, s)
        call json%destroy(root)
        call parse(s, type_name, 3, again, stat)
        call assert_equal(stat, ZARR_OK, 'round trip reparse ' // value)
        call assert_equal(again, fill, 'round trip ' // type_name // ' ' // value)
    end subroutine round_trip

end program test_fill
