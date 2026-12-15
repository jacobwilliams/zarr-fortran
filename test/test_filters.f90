!> The Phase 5 codecs on their own: the numcodecs filters and checksums
!> against bytes numcodecs 0.17.1 writes, their configurations and errors,
!> `vlen-utf8`/`vlen-bytes` framing and damage, pipelines that must be
!> refused, arrays made with the codec spec functions, and the typed
!> layer's refusals.
program test_filters
    use zarr
    use zarr_codec_base
    use zarr_codec_vlen, only: zarr_vlen_codec
    use zarr_assert
    implicit none

    call test_known_bytes()
    call test_numeric_paths()
    call test_checksums()
    call test_codec_errors()
    call test_specs()
    call test_vlen()
    call test_pipelines()
    call test_arrays()
    call test_typed_refusals()
    call assert_summary()

contains

    ! ---- helpers ------------------------------------------------------------

    !> Bytes from hexadecimal digits.
    function from_hex(s) result(b)
        character(len=*), intent(in) :: s  !! two digits per byte
        integer(int8), allocatable :: b(:)
        integer :: i, v
        allocate(b(len(s) / 2))
        do i = 1, size(b)
            read(s(2 * i - 1:2 * i), '(z2)') v
            b(i) = int(v - merge(256, 0, v > 127), int8)
        end do
    end function from_hex

    !> Chunk description: a vector of `n` elements of data type `name`.
    function repr_of(name, n) result(repr)
        character(len=*), intent(in) :: name  !! data type, v3 name or v2 typestr
        integer, intent(in) :: n  !! number of elements
        type(zarr_chunk_repr) :: repr
        integer :: stat
        if (scan(name, '<>|') == 1) then
            call zarr_dtype_from_typestr(name, repr%dtype, stat)
        else
            call zarr_dtype_from_name(name, repr%dtype, stat)
        end if
        repr%shape = [int(n, int64)]
    end function repr_of

    !> A codec from its name and configuration, for chunks of `n` elements
    !> of `dtype`.
    subroutine make(name, config, fmt, dtype, n, codec, stat)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration (empty for none)
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: dtype  !! the chunks' data type
        integer, intent(in) :: n  !! elements per chunk
        class(zarr_codec), allocatable, intent(out) :: codec  !! the codec
        integer, intent(out) :: stat  !! status
        type(zarr_codec_spec) :: spec
        type(zarr_chunk_repr) :: repr
        character(len=:), allocatable :: msg
        spec%name = name
        if (len(config) > 0) spec%configuration = config
        repr = repr_of(dtype, n)
        call zarr_make_codec(spec, fmt, repr, codec, stat, msg)
    end subroutine make

    !> Encode `input` and compare with `want` (hex); decode it and compare
    !> with `back` (default: `input`).
    subroutine known(name, config, fmt, dtype, input, want, what, back)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: dtype  !! the chunks' data type
        integer(int8), intent(in) :: input(:)  !! the chunk
        character(len=*), intent(in) :: want  !! the encoded chunk, hex
        character(len=*), intent(in) :: what  !! check name
        integer(int8), intent(in), optional :: back(:)  !! what decoding gives, if not `input`
        class(zarr_codec), allocatable :: codec
        type(zarr_dtype) :: dt
        integer(int8), allocatable :: enc(:), dec(:)
        integer :: stat, n
        if (scan(dtype, '<>|') == 1) then
            call zarr_dtype_from_typestr(dtype, dt, stat)
        else
            call zarr_dtype_from_name(dtype, dt, stat)
        end if
        n = size(input) / dt%item_size
        call make(name, config, fmt, dtype, n, codec, stat)
        call assert_equal(stat, ZARR_OK, what // ': configured')
        if (stat /= ZARR_OK) return
        call codec%encode(input, enc, stat)
        call assert_equal(stat, ZARR_OK, what // ': encodes')
        if (stat /= ZARR_OK) return
        call assert_equal(enc, from_hex(want), what // ': encoded as numcodecs')
        call codec%decode(enc, dec, stat)
        call assert_equal(stat, ZARR_OK, what // ': decodes')
        if (stat /= ZARR_OK) return
        if (present(back)) then
            call assert_equal(dec, back, what // ': decoded')
        else
            call assert_equal(dec, input, what // ': decoded')
        end if
    end subroutine known

    !> Encode (or decode) `input` and expect status `want`.
    subroutine fails(name, config, fmt, dtype, n, input, decode, want, what)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: dtype  !! the chunks' data type
        integer, intent(in) :: n  !! elements per chunk
        integer(int8), intent(in) :: input(:)  !! the data
        logical, intent(in) :: decode  !! decode (else encode)
        integer, intent(in) :: want  !! expected status
        character(len=*), intent(in) :: what  !! check name
        class(zarr_codec), allocatable :: codec
        integer(int8), allocatable :: out(:)
        character(len=:), allocatable :: msg
        integer :: stat
        call make(name, config, fmt, dtype, n, codec, stat)
        call assert_equal(stat, ZARR_OK, what // ': configured')
        if (stat /= ZARR_OK) return
        if (decode) then
            call codec%decode(input, out, stat, msg)
        else
            call codec%encode(input, out, stat, msg)
        end if
        call assert_equal(stat, want, what)
        if (stat /= ZARR_OK) then
            call check(allocated(msg), what // ': message')
            if (allocated(msg)) call check(index(msg, name) > 0, what // ': message names the codec')
        end if
    end subroutine fails

    !> Expect configuring to give `want`.
    subroutine refused(name, config, fmt, dtype, want, what)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: dtype  !! the chunks' data type
        integer, intent(in) :: want  !! expected status
        character(len=*), intent(in) :: what  !! check name
        class(zarr_codec), allocatable :: codec
        integer :: stat
        call make(name, config, fmt, dtype, 4, codec, stat)
        call assert_equal(stat, want, 'config: ' // what)
    end subroutine refused

    !> The codec's metadata entry in format `fmt`.
    subroutine spec_of(name, config, fmt, dtype, got)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: dtype  !! the chunks' data type
        type(zarr_codec_spec), intent(out) :: got  !! its entry
        class(zarr_codec), allocatable :: codec
        integer :: stat
        call make(name, config, fmt, dtype, 4, codec, stat)
        if (stat /= ZARR_OK) then
            got%name = '(not configured)'
            return
        end if
        call codec%to_spec(fmt, got, stat)
        if (stat /= ZARR_OK .or. .not. allocated(got%name)) got%name = '(no entry)'
        if (.not. allocated(got%configuration)) got%configuration = ''
    end subroutine spec_of

    ! ---- known bytes --------------------------------------------------------

    !> The survey's chunks: 8 elements of arange(12)/3 (or arange(8) as int32).
    subroutine test_known_bytes()
        real(real64) :: x(8)
        integer(int32) :: i4(8)
        integer(int8), allocatable :: ib(:), data(:)
        integer :: k
        x = [(real(k, real64) / 3, k = 0, 7)]
        i4 = [(k, k = 0, 7)]
        ib = transfer(i4, [0_int8])

        call known('delta', '{"dtype": "<i4", "astype": "<i4"}', 2, 'int32', ib, &
                   '00000000' // repeat('01000000', 7), 'delta v2')
        call known('numcodecs.delta', '{"dtype": "<i4"}', 3, 'int32', ib, &
                   '00000000' // repeat('01000000', 7), 'delta v3')
        call known('fixedscaleoffset', '{"scale": 10, "offset": 1, "dtype": "<f8", "astype": "<i2"}', 2, &
                   'float64', transfer(x, [0_int8]), 'f6fff9fffdff0000030007000a000d00', 'fixedscaleoffset v2', &
                   transfer(real([-10, -7, -3, 0, 3, 7, 10, 13], real64) / 10 + 1, [0_int8]))
        call known('numcodecs.fixedscaleoffset', '{"offset": 1, "scale": 10, "dtype": "<f8", "astype": "<i2"}', 3, &
                   'float64', transfer(x, [0_int8]), 'f6fff9fffdff0000030007000a000d00', 'fixedscaleoffset v3', &
                   transfer(real([-10, -7, -3, 0, 3, 7, 10, 13], real64) / 10 + 1, [0_int8]))
        data = from_hex('0000000000000000000000000080d53f000000000040e53f000000000000f03f' // &
                        '000000000060f53f0000000000a0fa3f00000000000000400000000000b00240')
        call known('quantize', '{"digits": 2, "dtype": "<f8", "astype": "<f8"}', 2, 'float64', &
                   transfer(x, [0_int8]), '0000000000000000000000000080d53f000000000040e53f000000000000f03f' // &
                   '000000000060f53f0000000000a0fa3f00000000000000400000000000b00240', 'quantize v2', data)
        call known('numcodecs.bitround', '{"keepbits": 5}', 3, 'float32', transfer(real(x, real32), [0_int8]), &
                   '000000000000ac3e00002c3f0000803f0000ac3f0000d43f0000004000001440', 'bitround v3', &
                   from_hex('000000000000ac3e00002c3f0000803f0000ac3f0000d43f0000004000001440'))
        call known('numcodecs.astype', '{"encode_dtype": "<f4", "decode_dtype": "<f8"}', 3, 'float64', &
                   transfer(x, [0_int8]), '00000000abaaaa3eabaa2a3f0000803fabaaaa3f5555d53f0000004055551540', &
                   'astype v3', transfer(real(real(x, real32), real64), [0_int8]))
        call known('packbits', '', 2, 'bool', [1_int8, 0_int8, 0_int8, 1_int8, 0_int8, 0_int8, 1_int8, 0_int8], &
                   '0092', 'packbits v2')
        call known('numcodecs.packbits', '{}', 3, 'bool', [1_int8, 0_int8, 0_int8, 1_int8, 0_int8, 0_int8, 1_int8, &
                   0_int8, 1_int8, 1_int8], '0692c0', 'packbits v3, padded')
        call known('shuffle', '{"elementsize": 4}', 2, 'int32', ib, '0001020304050607' // repeat('00', 24), &
                   'shuffle v2')
        call known('numcodecs.crc32', '{}', 3, 'int32', ib, 'dc230779' // hexof(ib), 'crc32 v3')
        call known('adler32', '', 2, 'int32', ib, '1d007001' // hexof(ib), 'adler32 v2')
        call known('numcodecs.fletcher32', '{}', 3, 'int32', ib, hexof(ib) // '001c00a8', 'fletcher32 v3')
    end subroutine test_known_bytes

    !> Hexadecimal digits of bytes.
    function hexof(b) result(s)
        integer(int8), intent(in) :: b(:)  !! the bytes
        character(len=:), allocatable :: s
        integer :: i
        allocate(character(len=2 * size(b)) :: s)
        do i = 1, size(b)
            write(s(2 * i - 1:2 * i), '(z2.2)') iand(int(b(i)), 255)
        end do
        s = lower(s)
    end function hexof

    !> Lower-case letters.
    pure function lower(s) result(t)
        character(len=*), intent(in) :: s  !! text
        character(len=len(s)) :: t
        integer :: i
        t = s
        do i = 1, len(s)
            if (s(i:i) >= 'A' .and. s(i:i) <= 'Z') t(i:i) = achar(iachar(s(i:i)) + 32)
        end do
    end function lower

    !> The paths of the numeric filters: integer and float32 arithmetic,
    !> digits below zero, float16 and float64 bit rounding, wrapping,
    !> truncation, big-endian types, unsigned 64-bit values, overflow.
    subroutine test_numeric_paths()
        integer(int8), allocatable :: be(:)
        real(real64) :: big(2)
        call known('fixedscaleoffset', '{"scale": 2, "offset": 1, "dtype": "<i4", "astype": "<i2"}', 2, 'int32', &
                   transfer([1_int32, 5_int32, -7_int32, 100_int32], [0_int8]), '00000800f0ffc600', &
                   'fixedscaleoffset: integers')
        call known('fixedscaleoffset', '{"scale": 3, "offset": 0.5, "dtype": "<f4", "astype": "<f4"}', 2, 'float32', &
                   transfer([0.25, 1.5, -2.75, 3.125], [0_int8]), '000080bf00004040000020c100000041', &
                   'fixedscaleoffset: float32 arithmetic', from_hex('aaaa2a3e0000c03f555535c0abaa4a40'))
        call known('quantize', '{"digits": -1, "dtype": "<f8"}', 2, 'float64', &
                   transfer([123.4_real64, -56.7_real64, 0.0_real64, 999.9_real64], [0_int8]), &
                   '0000000000005e400000000000004cc000000000000000000000000000408f40', 'quantize: digits -1', &
                   from_hex('0000000000005e400000000000004cc000000000000000000000000000408f40'))
        call known('bitround', '{"keepbits": 3}', 2, 'float16', &
                   transfer(zarr_real64_to_half([1.2345_real64, -3.75_real64, 100.5_real64, 0.0_real64]), [0_int8]), &
                   '003d80c380560000', 'bitround: float16', from_hex('003d80c380560000'))
        call known('bitround', '{"keepbits": 20}', 2, 'float64', &
                   transfer([1.2345678901234_real64, -3.75_real64, 1e300_real64, 0.0_real64], [0_int8]), &
                   '00000000cac0f33f0000000000000ec0000000003de4377e0000000000000000', 'bitround: float64', &
                   from_hex('00000000cac0f33f0000000000000ec0000000003de4377e0000000000000000'))
        call known('bitround', '{"keepbits": 23}', 2, 'float32', transfer([1.1, -2.2], [0_int8]), &
                   hexof(transfer([1.1, -2.2], [0_int8])), 'bitround: all bits kept')
        call known('astype', '{"encode_dtype": "<i2", "decode_dtype": "<i4"}', 2, 'int32', &
                   transfer([70000_int32, -1_int32, 32768_int32, 5_int32], [0_int8]), '7011ffff00800500', &
                   'astype: integers wrap', transfer([4464_int32, -1_int32, -32768_int32, 5_int32], [0_int8]))
        call known('astype', '{"encode_dtype": "<i4", "decode_dtype": "<f8"}', 2, 'float64', &
                   transfer([1.9_real64, -1.9_real64, 2.5_real64, -0.5_real64], [0_int8]), &
                   '01000000ffffffff0200000000000000', 'astype: floats truncate', &
                   transfer([1.0_real64, -1.0_real64, 2.0_real64, 0.0_real64], [0_int8]))
        be = from_hex('3ff8000000000000c002000000000000')    ! >f8: 1.5, -2.25
        call known('astype', '{"encode_dtype": ">f4", "decode_dtype": ">f8"}', 2, '>f8', be, '3fc00000c0100000', &
                   'astype: big-endian')
        big = [1e300_real64, -1e300_real64]
        call known('astype', '{"encode_dtype": "<f4", "decode_dtype": "<f8"}', 2, 'float64', transfer(big, [0_int8]), &
                   '0000807f000080ff', 'astype: float32 overflow gives infinities', &
                   from_hex('000000000000f07f000000000000f0ff'))
        call known('astype', '{"encode_dtype": "<f2", "decode_dtype": "<f8"}', 2, 'float64', &
                   transfer([1.5_real64, 1e10_real64], [0_int8]), '003e007c', 'astype: to float16', &
                   transfer([1.5_real64, transfer(int(z'7FF0000000000000', int64), 1.0_real64)], [0_int8]))
        call known('astype', '{"encode_dtype": "<f8", "decode_dtype": "<u8"}', 2, 'uint64', &
                   transfer([-huge(0_int64) - 1 + 2048, 7_int64], [0_int8]), &
                   hexof(transfer([2.0_real64**63 + 2048, 7.0_real64], [0_int8])), 'astype: uint64 above 2**63')
        call fails('astype', '{"encode_dtype": "<f8", "decode_dtype": "<u8"}', 2, 'uint64', 1, &
                   transfer([2.0_real64**64], [0_int8]), .true., ZARR_ERR_CORRUPT, 'astype: 2**64 out in uint64')
    end subroutine test_numeric_paths

    !> Checksums over 6001 bytes (several adler32 and fletcher32 blocks, an
    !> odd length), the location, and damage.
    subroutine test_checksums()
        integer(int8), allocatable :: d(:)
        integer :: i
        allocate(d(6001))
        do i = 0, 6000
            d(i + 1) = int(mod(i * 7 + 3, 256) - merge(256, 0, mod(i * 7 + 3, 256) > 127), int8)
        end do
        call known('crc32', '', 2, 'uint8', d, 'bbe61491' // hexof(d), 'crc32: long')
        call known('adler32', '', 2, 'uint8', d, '81ac29d3' // hexof(d), 'adler32: long')
        call known('fletcher32', '', 2, 'uint8', d, hexof(d) // 'c9c842ea', 'fletcher32: long, odd')
        call known('crc32', '{"location": "end"}', 2, 'uint8', d(1:4), '030a1118624ed37e', 'crc32: at the end')
        call fails('crc32', '', 2, 'uint8', 4, [1_int8, 2_int8, 3_int8], .true., ZARR_ERR_CORRUPT, 'crc32: too short')
        call fails('adler32', '', 2, 'uint8', 4, [1_int8, 0_int8, 0_int8, 0_int8, 9_int8], .true., ZARR_ERR_CORRUPT, &
                   'adler32: mismatch')
        call fails('fletcher32', '', 2, 'uint8', 4, [9_int8, 0_int8, 0_int8, 0_int8, 0_int8], .true., &
                   ZARR_ERR_CORRUPT, 'fletcher32: mismatch')
    end subroutine test_checksums

    ! ---- errors -------------------------------------------------------------

    !> Configurations refused, and data that cannot be encoded or decoded.
    subroutine test_codec_errors()
        integer(int8), parameter :: three(3) = [1_int8, 2_int8, 3_int8]
        real(real64) :: nan
        nan = transfer(int(z'7FF8000000000000', int64), nan)
        call refused('fixedscaleoffset', '{"scale": 1, "offset": 0, "dtype": "<x9"}', 2, 'float64', &
                     ZARR_ERR_METADATA, 'fixedscaleoffset: dtype not a type')
        call refused('fixedscaleoffset', '{"scale": 1, "offset": 0, "dtype": "|S2"}', 2, 'float64', &
                     ZARR_ERR_UNSUPPORTED, 'fixedscaleoffset: dtype of bytes')
        call refused('fixedscaleoffset', '{"scale": 1, "offset": 0, "dtype": "<f4"}', 2, 'float64', &
                     ZARR_ERR_METADATA, 'fixedscaleoffset: dtype not the chunks''')
        call refused('quantize', '{"digits": 301, "dtype": "<f8"}', 2, 'float64', ZARR_ERR_METADATA, &
                     'quantize: digits')
        call refused('quantize', '{"digits": 1, "dtype": "<f8", "astype": "<i4"}', 2, 'float64', ZARR_ERR_METADATA, &
                     'quantize: astype integer')
        call refused('bitround', '{"keepbits": 24}', 2, 'float32', ZARR_ERR_METADATA, 'bitround: keepbits too large')
        call refused('bitround', '{"keepbits": -1}', 2, 'float32', ZARR_ERR_METADATA, 'bitround: keepbits negative')
        call refused('bitround', '{}', 2, 'float32', ZARR_ERR_METADATA, 'bitround: no keepbits')
        call refused('astype', '{"encode_dtype": "<f4"}', 3, 'string', ZARR_ERR_UNSUPPORTED, 'astype: strings')
        call refused('numcodecs.shuffle', '{"elementsize": 2147483647}', 3, 'int32', ZARR_ERR_METADATA, &
                     'shuffle: elementsize too large')
        call refused('packbits', '', 2, 'uint8', ZARR_ERR_METADATA, 'packbits: not bool')

        call fails('fixedscaleoffset', '{"scale": 1, "offset": 0, "dtype": "<f8", "astype": "<i2"}', 2, 'float64', 1, &
                   three, .false., ZARR_ERR_CORRUPT, 'fixedscaleoffset: partial element in')
        call fails('fixedscaleoffset', '{"scale": 1, "offset": 0, "dtype": "<f8", "astype": "<i2"}', 2, 'float64', 1, &
                   three, .true., ZARR_ERR_CORRUPT, 'fixedscaleoffset: partial element out')
        call fails('fixedscaleoffset', '{"scale": 1, "offset": 0, "dtype": "<f8", "astype": "|u1"}', 2, 'float64', 1, &
                   transfer([1000.0_real64], [0_int8]), .false., ZARR_ERR_ARGUMENT, 'fixedscaleoffset: 1000 in uint8')
        call fails('fixedscaleoffset', '{"scale": 1, "offset": 0, "dtype": "<f8", "astype": "<i4"}', 2, 'float64', 1, &
                   transfer([nan], [0_int8]), .false., ZARR_ERR_ARGUMENT, 'fixedscaleoffset: NaN in int32')
        call fails('fixedscaleoffset', '{"scale": 1, "offset": 0, "dtype": "|i1", "astype": "<i2"}', 2, 'int8', 1, &
                   transfer([1000_int16], [0_int8]), .true., ZARR_ERR_CORRUPT, 'fixedscaleoffset: 1000 out in int8')
        call fails('quantize', '{"digits": 1, "dtype": "<f8"}', 2, 'float64', 1, three, .false., ZARR_ERR_CORRUPT, &
                   'quantize: partial element in')
        call fails('quantize', '{"digits": 1, "dtype": "<f8"}', 2, 'float64', 1, three, .true., ZARR_ERR_CORRUPT, &
                   'quantize: partial element out')
        call fails('bitround', '{"keepbits": 3}', 2, 'float32', 1, three, .false., ZARR_ERR_CORRUPT, &
                   'bitround: partial element')
        call fails('astype', '{"encode_dtype": "<f8", "decode_dtype": "<i2"}', 2, 'int16', 1, &
                   transfer([1e10_real64], [0_int8]), .true., ZARR_ERR_CORRUPT, 'astype: 1e10 out in int16')
        call fails('astype', '{"encode_dtype": "<i2", "decode_dtype": "<i4"}', 2, 'int32', 1, three, .true., &
                   ZARR_ERR_CORRUPT, 'astype: partial element')
        call fails('shuffle', '{"elementsize": 2}', 2, 'int16', 2, three, .false., ZARR_ERR_ARGUMENT, &
                   'shuffle: partial element in')
        call fails('shuffle', '{"elementsize": 2}', 2, 'int16', 2, three, .true., ZARR_ERR_CORRUPT, &
                   'shuffle: partial element out')
        call known('shuffle', '{"elementsize": 1}', 2, 'uint8', three, '010203', 'shuffle: elementsize 1')
        call fails('packbits', '', 2, 'bool', 8, [integer(int8) ::], .true., ZARR_ERR_CORRUPT, 'packbits: empty')
        call fails('packbits', '', 2, 'bool', 8, [8_int8, 0_int8], .true., ZARR_ERR_CORRUPT, 'packbits: padding 8')
        call fails('packbits', '', 2, 'bool', 8, [3_int8], .true., ZARR_ERR_CORRUPT, 'packbits: padding with no data')
        call fails('lz4', '', 2, 'uint8', 8, three, .true., ZARR_ERR_CORRUPT, 'lz4: too short')
    end subroutine test_codec_errors

    ! ---- metadata entries ---------------------------------------------------

    !> What each codec writes in the metadata, in both formats.
    subroutine test_specs()
        type(zarr_codec_spec) :: s
        call spec_of('fixedscaleoffset', '{"scale": 0.5, "offset": -2, "dtype": "<f8", "astype": "|u1"}', 2, &
                     'float64', s)
        call check(s%name == 'fixedscaleoffset' .and. index(s%configuration, '"scale": 0.5') > 0 .and. &
                   index(s%configuration, '"offset": -2,') > 0 .and. index(s%configuration, '"astype": "|u1"') > 0, &
                   'spec: fixedscaleoffset v2, ' // s%configuration)
        call spec_of('numcodecs.quantize', '{"digits": 2}', 3, 'float64', s)
        call check(s%name == 'numcodecs.quantize' .and. s%configuration == '{"digits": 2, "dtype": "<f8"}', &
                   'spec: quantize v3, ' // s%configuration)
        call spec_of('quantize', '{"digits": 2, "dtype": "<f8"}', 2, 'float64', s)
        call check(s%configuration == '{"digits": 2, "dtype": "<f8", "astype": "<f8"}', 'spec: quantize v2')
        call spec_of('numcodecs.bitround', '{"keepbits": 7}', 3, 'float32', s)
        call check(s%name == 'numcodecs.bitround' .and. s%configuration == '{"keepbits": 7}', 'spec: bitround v3')
        call spec_of('astype', '{"encode_dtype": "<f4", "decode_dtype": "<f8"}', 2, 'float64', s)
        call check(s%name == 'astype' .and. s%configuration == '{"encode_dtype": "<f4", "decode_dtype": "<f8"}', &
                   'spec: astype v2')
        call spec_of('numcodecs.delta', '{"dtype": "<i2"}', 3, 'int16', s)
        call check(s%name == 'numcodecs.delta' .and. s%configuration == '{"dtype": "<i2"}', 'spec: delta v3')
        call spec_of('packbits', '', 3, 'bool', s)
        call check(s%name == 'numcodecs.packbits' .and. s%configuration == '{}', 'spec: packbits v3')
        call spec_of('numcodecs.packbits', '{}', 2, 'bool', s)
        call check(s%name == 'packbits' .and. s%configuration == '', 'spec: packbits v2')
        call spec_of('shuffle', '', 3, 'int64', s)
        call check(s%name == 'numcodecs.shuffle' .and. s%configuration == '{"elementsize": 8}', &
                   'spec: shuffle v3, elementsize of the type')
        call spec_of('crc32', '{"location": "end"}', 2, 'int32', s)
        call check(s%name == 'crc32' .and. s%configuration == '{"location": "end"}', 'spec: crc32 at the end')
        call spec_of('adler32', '{"location": "start"}', 3, 'int32', s)
        call check(s%name == 'numcodecs.adler32' .and. s%configuration == '{"location": "start"}', &
                   'spec: adler32 v3 with its location')
        call spec_of('fletcher32', '', 3, 'int32', s)
        call check(s%name == 'numcodecs.fletcher32' .and. s%configuration == '{}', 'spec: fletcher32 v3')
        call spec_of('vlen-utf8', '', 2, 'string', s)
        call check(s%name == 'vlen-utf8' .and. s%configuration == '', 'spec: vlen-utf8 v2')
        call spec_of('vlen-bytes', '{}', 3, 'variable_length_bytes', s)
        call check(s%name == 'vlen-bytes' .and. s%configuration == '{}', 'spec: vlen-bytes v3')
    end subroutine test_specs

    ! ---- vlen ---------------------------------------------------------------

    !> Strings framed as numcodecs does, and damaged frames.
    subroutine test_vlen()
        character(len=*), parameter :: e_acute = char(195) // char(169)
        class(zarr_codec), allocatable :: codec
        type(zarr_string), allocatable :: items(:)
        integer(int8), allocatable :: enc(:), out(:)
        character(len=:), allocatable :: msg
        integer :: stat

        call refused('vlen-utf8', '', 3, 'int32', ZARR_ERR_METADATA, 'vlen-utf8 of integers')
        call refused('vlen-utf8', '', 3, 'variable_length_bytes', ZARR_ERR_METADATA, 'vlen-utf8 of bytes')
        call refused('vlen-bytes', '', 3, 'string', ZARR_ERR_METADATA, 'vlen-bytes of strings')

        call make('vlen-utf8', '', 3, 'string', 3, codec, stat)
        call assert_equal(stat, ZARR_OK, 'vlen-utf8: configured')
        select type (c => codec)
        type is (zarr_vlen_codec)
            call c%encode_strings([zarr_string(''), zarr_string('ab'), zarr_string(e_acute)], enc, stat)
            call assert_equal(enc, from_hex('03000000' // '00000000' // '020000006162' // '02000000c3a9'), &
                              'vlen-utf8: framing')
            call c%decode_strings(enc, items, stat)
            call check(stat == ZARR_OK .and. size(items) == 3, 'vlen-utf8: decodes')
            if (stat == ZARR_OK) call check(len(items(1)%s) == 0 .and. items(2)%s == 'ab' .and. &
                                            items(3)%s == e_acute, 'vlen-utf8: values')
            call c%encode_strings([zarr_string('a')], enc, stat, msg)
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'vlen-utf8: 1 string for 3')
            call damaged(c, from_hex('0300'), 'short header')
            call damaged(c, from_hex('02000000' // '00000000' // '00000000'), 'wrong count')
            call damaged(c, from_hex('03000000' // '00000000' // '0000'), 'truncated length')
            call damaged(c, from_hex('03000000' // '00000000' // '00000000' // '05000000' // '6162'), &
                         'item past the end')
            call damaged(c, from_hex('03000000' // '00000000' // '00000000' // '01000000' // 'ff'), 'invalid UTF-8')
            call damaged(c, from_hex('03000000' // repeat('00000000', 3) // '00'), 'trailing bytes')
            call c%encode([1_int8], out, stat, msg)
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'vlen-utf8: no byte encoding')
            call c%decode([1_int8], out, stat, msg)
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'vlen-utf8: no byte decoding')
        class default
            call check(.false., 'vlen-utf8: a vlen codec')
        end select

        call make('vlen-bytes', '', 2, 'variable_length_bytes', 1, codec, stat)
        select type (c => codec)
        type is (zarr_vlen_codec)
            call c%decode_strings(from_hex('01000000' // '01000000' // 'ff'), items, stat)
            call check(stat == ZARR_OK .and. items(1)%s == char(255), 'vlen-bytes: any bytes')
        end select
    end subroutine test_vlen

    !> Decoding `enc` fails as corrupt.
    subroutine damaged(c, enc, what)
        type(zarr_vlen_codec), intent(in) :: c  !! the codec
        integer(int8), intent(in) :: enc(:)  !! the damaged chunk
        character(len=*), intent(in) :: what  !! check name
        type(zarr_string), allocatable :: items(:)
        character(len=:), allocatable :: msg
        integer :: stat
        call c%decode_strings(enc, items, stat, msg)
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'vlen-utf8: ' // what)
    end subroutine damaged

    ! ---- pipelines ----------------------------------------------------------

    !> Metadata whose codecs cannot form a pipeline.
    subroutine test_pipelines()
        type(zarr_metadata) :: md
        type(zarr_pipeline) :: p
        type(zarr_string), allocatable :: items(:)
        integer(int8), allocatable :: enc(:)
        character(len=:), allocatable :: msg
        integer :: stat

        call zarr_parse_v2(ZARR_NODE_ARRAY, '{"zarr_format": 2, "shape": [2, 2], "chunks": [2, 2], "dtype": "|O", ' // &
            '"filters": [{"id": "vlen-utf8"}], "compressor": null, "fill_value": "", "order": "F"}', md=md, stat=stat)
        call assert_equal(stat, ZARR_OK, 'pipeline: v2 strings in order F parse')
        call zarr_pipeline_from_metadata(md, p, stat, msg)
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'pipeline: v2 strings in order F')
        call zarr_parse_v2(ZARR_NODE_ARRAY, '{"zarr_format": 2, "shape": [4], "chunks": [2], "dtype": "<i4", ' // &
            '"filters": null, "compressor": {"id": "vlen-bytes"}, "fill_value": 0, "order": "C"}', md=md, stat=stat)
        call zarr_pipeline_from_metadata(md, p, stat, msg)
        call assert_equal(stat, ZARR_ERR_METADATA, 'pipeline: v2 compressor not bytes to bytes')

        call v3('"int32"', '[{"name": "bytes"}, {"name": "numcodecs.delta", "configuration": {"dtype": "<i4"}}]', &
                ZARR_ERR_METADATA, 'array to array after bytes')
        call v3('"string"', '[{"name": "transpose", "configuration": {"order": [0]}}, {"name": "vlen-utf8"}]', &
                ZARR_ERR_UNSUPPORTED, 'array to array before strings')
        call v3('"string"', '[{"name": "bytes"}]', ZARR_ERR_METADATA, 'bytes for strings')

        ! strings through a pipeline of numbers, and the other way
        call v3_pipeline('"int32"', '[{"name": "bytes", "configuration": {"endian": "little"}}]', p)
        call p%encode_strings([zarr_string('a'), zarr_string('b')], enc, stat, msg)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'pipeline: no strings in int32 chunks')
        call p%decode_strings(from_hex('0000000000000000'), items, stat, msg)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'pipeline: no strings out of int32 chunks')
        call p%decode(from_hex('000000000000000000'), enc, stat, msg)
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'pipeline: chunk of the wrong size')

    end subroutine test_pipelines

    !> v3 metadata with this data type and codecs fails with `want`.
    subroutine v3(dtype, codecs, want, what)
        character(len=*), intent(in) :: dtype  !! data type JSON
        character(len=*), intent(in) :: codecs  !! codecs JSON
        integer, intent(in) :: want  !! expected status
        character(len=*), intent(in) :: what  !! check name
        type(zarr_pipeline) :: q
        integer :: stat
        call v3_pipeline(dtype, codecs, q, stat)
        call assert_equal(stat, want, 'pipeline: ' // what)
    end subroutine v3

    !> The pipeline of v3 metadata with this data type and codecs (shape [2]).
    subroutine v3_pipeline(dtype, codecs, p, status)
        character(len=*), intent(in) :: dtype  !! data type JSON
        character(len=*), intent(in) :: codecs  !! codecs JSON
        type(zarr_pipeline), intent(out) :: p  !! the pipeline
        integer, intent(out), optional :: status  !! status (the parse must succeed)
        type(zarr_metadata) :: md
        character(len=:), allocatable :: msg
        integer :: stat
        call zarr_parse_v3('{"zarr_format": 3, "node_type": "array", "shape": [2], "data_type": ' // dtype // &
            ', "chunk_grid": {"name": "regular", "configuration": {"chunk_shape": [2]}}, ' // &
            '"chunk_key_encoding": {"name": "default"}, "fill_value": ' // merge('"" ', '0  ', dtype == '"string"') // &
            ', "codecs": ' // codecs // '}', md, stat, msg)
        call assert_equal(stat, ZARR_OK, 'pipeline: metadata parses (' // codecs // ')')
        call zarr_pipeline_from_metadata(md, p, stat, msg)
        if (present(status)) status = stat
    end subroutine v3_pipeline

    ! ---- arrays -------------------------------------------------------------

    !> Arrays made with the codec spec functions, in both formats.
    subroutine test_arrays()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        type(zarr_metadata) :: md
        character(len=:), allocatable :: msg
        real(real64) :: x(6), y(6)
        real(real32) :: f(6)
        integer(int32) :: i(6), j(6)
        logical :: l(6), m(6)
        integer :: fmt, stat, k

        x = [1.25_real64, -3.5_real64, 0.0_real64, 2.75_real64, 10.0_real64, -0.125_real64]
        i = [1, -2, 300, 4, 5, 6]
        l = [.true., .false., .false., .true., .true., .false.]
        do fmt = 2, 3
            mem = zarr_memory_store()
            call zarr_create_array(mem, a, 'float64', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_fixedscaleoffset(10.0_real64, 0.0_real64, 'int16')])
            call assert_equal(stat, ZARR_OK, 'array: fixedscaleoffset')
            call a%write(x, stat)
            call a%read(y, stat)
            call check(stat == ZARR_OK .and. all(abs(y - x) <= 0.051_real64), 'array: fixedscaleoffset values')
            md = a%metadata()
            if (fmt == 3) call check(md%codecs(1)%name == 'numcodecs.fixedscaleoffset', 'array: v3 codec name')

            call zarr_create_array(mem, a, 'float64', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_fixedscaleoffset(0.5_real64, -0.25_real64)])
            call assert_equal(stat, ZARR_OK, 'array: fixedscaleoffset with fractions')
            md = a%metadata()
            if (fmt == 2) call check(index(md%filters(1)%configuration, '"offset": -') > 0, &
                                     'array: negative offset in the metadata')
            call a%write(x, stat)
            call a%read(y, stat)
            call check(stat == ZARR_OK .and. all(abs(y - x) <= 1.0_real64), 'array: fixedscaleoffset with fractions, values')
            call zarr_create_array(mem, a, 'float64', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_fixedscaleoffset(1e20_real64, 0.0_real64, 'float64')])
            call assert_equal(stat, ZARR_OK, 'array: fixedscaleoffset with a large scale')

            call zarr_create_array(mem, a, 'float64', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_quantize(1)])
            call a%write(x, stat)
            call a%read(y, stat)
            call check(stat == ZARR_OK .and. all(abs(y - x) <= 0.07_real64), 'array: quantize')
            call zarr_create_array(mem, a, 'float64', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_quantize(1, 'float32')])
            call assert_equal(stat, merge(ZARR_OK, ZARR_ERR_UNSUPPORTED, fmt == 2), 'array: quantize as float32')

            call zarr_create_array(mem, a, 'float32', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_bitround(8)])
            call a%write(real(x, real32), stat)
            call a%read(f, stat)
            call check(stat == ZARR_OK .and. all(abs(f - real(x, real32)) <= 0.05), 'array: bitround')

            call zarr_create_array(mem, a, 'float64', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_astype('float32')])
            call a%write(x, stat)
            call a%read(y, stat)
            call check(stat == ZARR_OK .and. all(y == x), 'array: astype (exact in float32)')
            call zarr_create_array(mem, a, 'float64', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_astype('float99')])
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'array: astype to an unknown type')

            call zarr_create_array(mem, a, 'bool', [6], [4], stat, msg, zarr_format=fmt, overwrite=.true., &
                                   filters=[zarr_packbits()])
            call a%write(l, stat)
            call a%read(m, stat)
            call check(stat == ZARR_OK .and. all(m .eqv. l), 'array: packbits')

            do k = 1, 5
                select case (k)
                case (1); call zarr_create_array(mem, a, 'int32', [6], [4], stat, msg, zarr_format=fmt, &
                                                 overwrite=.true., compressors=[zarr_byte_shuffle()])
                case (2); call zarr_create_array(mem, a, 'int32', [6], [4], stat, msg, zarr_format=fmt, &
                                                 overwrite=.true., compressors=[zarr_byte_shuffle(elementsize=2)])
                case (3); call zarr_create_array(mem, a, 'int32', [6], [4], stat, msg, zarr_format=fmt, &
                                                 overwrite=.true., compressors=[zarr_crc32()])
                case (4); call zarr_create_array(mem, a, 'int32', [6], [4], stat, msg, zarr_format=fmt, &
                                                 overwrite=.true., compressors=[zarr_adler32()])
                case default; call zarr_create_array(mem, a, 'int32', [6], [4], stat, msg, zarr_format=fmt, &
                                                     overwrite=.true., compressors=[zarr_fletcher32()])
                end select
                call assert_equal(stat, ZARR_OK, 'array: bytes codec created')
                call a%write(i, stat)
                call a%read(j, stat)
                call check(stat == ZARR_OK .and. all(j == i), 'array: bytes codec round trip')
            end do
            call mem%destroy()
        end do
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'string', [6], [4], stat, msg, filters=[zarr_delta()])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'array: no v3 filters for strings')
        call mem%destroy()
    end subroutine test_arrays

    ! ---- typed layer --------------------------------------------------------

    !> Every typed procedure refuses a strings array, and a buffer whose
    !> size does not match the array.
    subroutine test_typed_refusals()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        integer(int8) :: i8(3)
        integer(int16) :: i16(3)
        integer(int32) :: i32(3)
        integer(int64) :: i64(3)
        real(real32) :: r32(3)
        real(real64) :: r64(3)
        complex(real32) :: c64(3)
        complex(real64) :: c128(3)
        logical :: l(3)
        integer :: s(18), stat
        i8 = 0; i16 = 0; i32 = 0; i64 = 0; r32 = 0; r64 = 0; c64 = 0; c128 = 0; l = .false.
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'string', [2], [2], stat)
        call a%read(i8, s(1));    call a%write(i8, s(2))
        call a%read(i16, s(3));   call a%write(i16, s(4))
        call a%read(i32, s(5));   call a%write(i32, s(6))
        call a%read(i64, s(7));   call a%write(i64, s(8))
        call a%read(r32, s(9));   call a%write(r32, s(10))
        call a%read(r64, s(11));  call a%write(r64, s(12))
        call a%read(c64, s(13));  call a%write(c64, s(14))
        call a%read(c128, s(15)); call a%write(c128, s(16))
        call a%read(l, s(17));    call a%write(l, s(18))
        call check(all(s == ZARR_ERR_TYPE), 'typed: strings refuse every number type')
        ! a buffer of three elements for an array of two
        call zarr_create_array(mem, a, 'float64', [2], [2], stat, overwrite=.true.)
        call a%read(i8, s(1));    call a%write(i8, s(2))
        call a%read(i16, s(3));   call a%write(i16, s(4))
        call a%read(i32, s(5));   call a%write(i32, s(6))
        call a%read(i64, s(7));   call a%write(i64, s(8))
        call a%read(r32, s(9));   call a%write(r32, s(10))
        call a%read(r64, s(11));  call a%write(r64, s(12))
        call a%read(c64, s(13));  call a%write(c64, s(14))
        call a%read(c128, s(15)); call a%write(c128, s(16))
        call a%read(l, s(17));    call a%write(l, s(18))
        call check(all(s /= ZARR_OK), 'typed: every type refuses a buffer of the wrong size')
        call mem%destroy()
    end subroutine test_typed_refusals

end program test_filters
