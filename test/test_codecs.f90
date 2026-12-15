!> The codecs on their own: known values, round trips over many sizes and
!> settings, configuration errors, arrays created with every codec, and
!> fuzzing: corrupted, truncated and random input to every decoder must give
!> an error status (or, if the damage happens not to matter, data), never a
!> crash or an access out of bounds (run with -fcheck=all in `test-checked`).
program test_codecs
    use zarr
    use zarr_codec_base
    use zarr_codec_crc32c, only: zarr_crc32c_update
    use zarr_codec_gzip, only: zarr_zlib_decompress, zarr_zlib_compress
    use zarr_lz4_block, only: zarr_lz4_compress, zarr_lz4_decompress
    use zarr_blosclz, only: zarr_blosclz_compress, zarr_blosclz_decompress
    use zarr_shuffle
    use zarr_assert
    implicit none

    integer(int64) :: rng_state = 88172645463325252_int64
    integer :: n_fuzzed = 0

    call test_known_values()
    call test_shuffles()
    call test_lz_blocks()
    call test_round_trips()
    call test_config_errors()
    call test_gzip_headers()
    call test_blosc_headers()
    call test_arrays()
    call test_fuzz()
    call assert_summary()

contains

    ! ---- data ---------------------------------------------------------------

    !> Next pseudo-random 64-bit value (xorshift64).
    integer(int64) function next_random()
        rng_state = ieor(rng_state, shiftl(rng_state, 13))
        rng_state = ieor(rng_state, shiftr(rng_state, 7))
        rng_state = ieor(rng_state, shiftl(rng_state, 17))
        next_random = rng_state
    end function next_random

    !> A pseudo-random integer in 0 .. n-1.
    integer function below(n)
        integer, intent(in) :: n  !! upper bound (exclusive), positive
        below = int(modulo(shiftr(next_random(), 1), int(n, int64)))
    end function below

    !> `n` bytes of test data of kind `k`: 0 random, 1 a small alphabet with
    !> runs, 2 a slowly changing sequence (like the fixtures), 3 mixed.
    function sample(n, k) result(b)
        integer, intent(in) :: n  !! number of bytes
        integer, intent(in) :: k  !! kind of data
        integer(int8), allocatable :: b(:)
        integer :: i
        allocate(b(n))
        do i = 1, n
            select case (k)
            case (0); b(i) = int(below(256) - 128, int8)
            case (1); b(i) = int(merge(below(4), 0, below(3) == 0), int8)
            case (2); b(i) = int(mod(i / 4, 120), int8)
            case default
                if (mod(i / 64, 2) == 0) then
                    b(i) = int(below(256) - 128, int8)
                else
                    b(i) = int(mod(i, 7), int8)
                end if
            end select
        end do
    end function sample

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

    !> A codec from its name and configuration text.
    subroutine make(name, config, fmt, repr, codec, stat, msg)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration (empty for none)
        integer, intent(in) :: fmt  !! Zarr format
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk
        class(zarr_codec), allocatable, intent(out) :: codec  !! the codec
        integer, intent(out) :: stat  !! status
        character(len=:), allocatable, intent(inout) :: msg  !! error message
        type(zarr_codec_spec) :: spec
        spec%name = name
        if (len(config) > 0) spec%configuration = config
        call zarr_make_codec(spec, fmt, repr, codec, stat, msg)
    end subroutine make

    ! ---- known values -------------------------------------------------------

    !> CRC-32C, zlib and a codec spec.
    subroutine test_known_values()
        character(len=*), parameter :: digits = '123456789'
        integer(int8), allocatable :: out(:), z(:)
        integer :: stat, i
        integer(int8) :: d(9)
        do i = 1, 9
            d(i) = int(ichar(digits(i:i)), int8)
        end do
        call check(zarr_crc32c_update(0_int64, d) == int(z'E3069283', int64), 'crc32c of 123456789')
        call check(zarr_crc32c_update(zarr_crc32c_update(0_int64, d(1:4)), d(5:9)) == int(z'E3069283', int64), &
                   'crc32c continued')
        ! zlib.compress(b'hello hello hello hello', 6)
        z = from_hex('789ccb48cdc9c957c8402701680308b1')
        call zarr_zlib_decompress(z, out, stat)
        call check(stat == ZARR_OK .and. size(out) == 23, 'zlib: Python''s stream decodes')
        if (stat == ZARR_OK .and. size(out) == 23) call check(out(1) == 104 .and. out(23) == 111, 'zlib: data')
        z(size(z)) = not(z(size(z)))
        call zarr_zlib_decompress(z, out, stat)
        call assert_equal(stat, ZARR_ERR_CHECKSUM, 'zlib: Adler-32 mismatch')
        call zarr_zlib_compress(d, 6, z, stat)
        call check(stat == ZARR_OK .and. z(1) == 120_int8 .and. z(2) == -100_int8, 'zlib: header 78 9C at level 6')
        call zarr_zlib_compress(d, 1, z, stat)
        call check(z(2) == 1_int8, 'zlib: header 78 01 at level 1')
        call zarr_zlib_compress(d, 9, z, stat)
        call check(z(2) == -38_int8, 'zlib: header 78 DA at level 9')
        call zarr_zlib_compress(d, 3, z, stat)
        call check(z(2) == 94_int8, 'zlib: header 78 5E at level 3')
    end subroutine test_known_values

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

    ! ---- shuffles -----------------------------------------------------------

    !> Byte and bit shuffle: small known cases and round trips.
    subroutine test_shuffles()
        integer(int8), allocatable :: a(:), b(:), c(:)
        integer :: n, ts, k
        allocate(b(6))
        call zarr_shuffle_bytes(2, [1_int8, 2_int8, 3_int8, 4_int8, 5_int8, 6_int8], b)
        call check(all(b == [1_int8, 3_int8, 5_int8, 2_int8, 4_int8, 6_int8]), 'shuffle: 3 elements of 2 bytes')
        deallocate(b)
        allocate(b(5))
        call zarr_shuffle_bytes(2, [1_int8, 2_int8, 3_int8, 4_int8, 5_int8], b)
        call check(all(b == [1_int8, 3_int8, 2_int8, 4_int8, 5_int8]), 'shuffle: a leftover byte stays')
        deallocate(b)
        ! Bit 0 of element 0 only, then every bit of element 0.
        allocate(b(8))
        call zarr_bitshuffle(1, [1_int8, (0_int8, k = 1, 7)], b)
        call check(all(b == [1_int8, (0_int8, k = 1, 7)]), 'bitshuffle: one bit')
        call zarr_bitshuffle(1, [-1_int8, (0_int8, k = 1, 7)], b)
        call check(all(b == 1_int8), 'bitshuffle: one byte, all bits')
        call zarr_bitshuffle(1, [(0_int8, k = 1, 7), (-127_int8 - 1_int8)], b)
        call check(all(b(1:7) == 0) .and. b(8) == (-127_int8 - 1_int8), 'bitshuffle: high bit of the last element')
        call zarr_bitshuffle(1, [(int(k, int8), k = 1, 7)], b(1:7))
        call check(all(b(1:7) == [(int(k, int8), k = 1, 7)]), 'bitshuffle: fewer than 8 elements are copied')
        deallocate(b)
        do ts = 1, 17, 4
            do n = 0, 300, 37
                a = sample(n, 0)
                allocate(b(n), c(n))
                call zarr_shuffle_bytes(ts, a, b)
                call zarr_unshuffle_bytes(ts, b, c)
                call check(all(a == c), 'shuffle: round trip')
                call zarr_bitshuffle(ts, a, b)
                call zarr_bitunshuffle(ts, b, c)
                call check(all(a == c), 'bitshuffle: round trip')
                deallocate(b, c)
            end do
        end do
    end subroutine test_shuffles

    ! ---- LZ4 and BloscLZ ----------------------------------------------------

    !> LZ4 and BloscLZ blocks: round trips over sizes and kinds of data.
    subroutine test_lz_blocks()
        integer(int8), allocatable :: a(:), p(:), q(:)
        integer :: n, k, accel
        integer :: sizes(9) = [0, 1, 12, 13, 16, 17, 100, 4096, 70000]
        logical :: ok, all_ok, all_ok2
        all_ok = .true.
        all_ok2 = .true.
        do k = 0, 3
            do n = 1, size(sizes)
                a = sample(sizes(n), k)
                do accel = 1, 9, 4
                    call zarr_lz4_compress(a, p, accel)
                    call zarr_lz4_decompress(p, size(a, kind=int64), q, ok)
                    if (.not. ok) then
                        all_ok = .false.
                    else if (any(q /= a)) then
                        all_ok = .false.
                    end if
                end do
                call zarr_blosclz_compress(a, p)
                call zarr_blosclz_decompress(p, size(a, kind=int64), q, ok)
                if (size(a) > 0) then
                    if (.not. ok) then
                        all_ok2 = .false.
                    else if (any(q /= a)) then
                        all_ok2 = .false.
                    end if
                end if
            end do
        end do
        call check(all_ok, 'lz4: round trips')
        call check(all_ok2, 'blosclz: round trips')
        ! Compressible data compresses, and a long run uses long lengths.
        a = spread(7_int8, 1, 100000)
        call zarr_lz4_compress(a, p)
        call check(size(p) < 1000, 'lz4: a run compresses')
        call zarr_blosclz_compress(a, p)
        call check(size(p) < 1000, 'blosclz: a run compresses')
        call zarr_blosclz_decompress(p, 100000_int64, q, ok)
        call check(ok, 'blosclz: a run decompresses')
        ! Far matches (distance above 8191).
        a = [sample(9000, 0), sample(100, 2), sample(9000, 0)]
        a(18001:18100) = a(1:100)
        call zarr_blosclz_compress(a, p)
        call zarr_blosclz_decompress(p, size(a, kind=int64), q, ok)
        call check(ok .and. all(q == a), 'blosclz: far matches')
        ! The wrong size is an error.
        call zarr_lz4_compress(sample(500, 1), p)
        call zarr_lz4_decompress(p, 499_int64, q, ok)
        call check(.not. ok, 'lz4: too small an output')
        call zarr_lz4_decompress(p, 501_int64, q, ok)
        call check(.not. ok, 'lz4: too large an output')
    end subroutine test_lz_blocks

    ! ---- round trips --------------------------------------------------------

    !> Encode and decode `data` with codec `name`; report the size ratio.
    subroutine round_trip(name, config, fmt, dtype, nelem, kind, what)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: dtype  !! data type
        integer, intent(in) :: nelem  !! number of elements
        integer, intent(in) :: kind  !! kind of data (see `sample`)
        character(len=*), intent(in) :: what  !! check name
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        integer(int8), allocatable :: a(:), e(:), d(:)
        character(len=:), allocatable :: msg
        integer :: stat
        repr = repr_of(dtype, nelem)
        call make(name, config, fmt, repr, codec, stat, msg)
        if (stat /= ZARR_OK) then
            call check(.false., what // ': configured')
            write(*, '(4x,a)') msg
            return
        end if
        a = sample(nelem * repr%dtype%item_size, kind)
        call codec%encode(a, e, stat, msg)
        if (stat /= ZARR_OK) then
            call check(.false., what // ': encodes')
            write(*, '(4x,a)') msg
            return
        end if
        call codec%decode(e, d, stat, msg)
        if (stat /= ZARR_OK) then
            call check(.false., what // ': decodes')
            write(*, '(4x,a)') msg
            return
        end if
        call check(size(d) == size(a), what // ': same size')
        if (size(d) == size(a)) call check(all(d == a), what // ': same data')
    end subroutine round_trip

    !> Every codec and setting, over sizes and kinds of data.
    subroutine test_round_trips()
        character(len=7), parameter :: cnames(5) = ['blosclz', 'lz4    ', 'lz4hc  ', 'zlib   ', 'zstd   ']
        character(len=10), parameter :: shuffles(3) = ['noshuffle ', 'shuffle   ', 'bitshuffle']
        character(len=10), parameter :: types(4) = ['uint8     ', 'int16     ', 'float64   ', 'complex128']
        character(len=3), parameter :: typestrs(4) = ['|i1', '<i2', '>i4', '<u8']
        integer, parameter :: sizes(4) = [1, 31, 600, 5000]
        integer :: c, s, l, t, n, k, b
        character(len=:), allocatable :: cfg
        character(len=8) :: num

        do t = 1, size(types)
            do n = 1, size(sizes)
                k = mod(t + n, 4)
                call round_trip('gzip', '{"level": 6}', 3, trim(types(t)), sizes(n), k, 'gzip')
                call round_trip('gzip', '{"level": 0}', 2, trim(types(t)), sizes(n), k, 'gzip level 0')
                call round_trip('zlib', '{"level": 9}', 2, trim(types(t)), sizes(n), k, 'zlib')
                call round_trip('zstd', '{"level": 0, "checksum": true}', 3, trim(types(t)), sizes(n), k, 'zstd')
                call round_trip('zstd', '{"level": -5}', 2, trim(types(t)), sizes(n), k, 'zstd negative level')
                call round_trip('zstd', '{"level": 22}', 3, trim(types(t)), sizes(n), k, 'zstd level 22')
                call round_trip('crc32c', '', 3, trim(types(t)), sizes(n), k, 'crc32c')
                call round_trip('lz4', '{"acceleration": 3}', 2, trim(types(t)), sizes(n), k, 'lz4')
                call round_trip('numcodecs.lz4', '', 3, trim(types(t)), sizes(n), k, 'numcodecs.lz4')
                call round_trip('bytes', '{"endian": "big"}', 3, trim(types(t)), sizes(n), k, 'bytes big')
            end do
        end do
        do t = 1, size(typestrs)
            call round_trip('delta', '{"dtype": "' // typestrs(t) // '"}', 2, typestrs(t), 300, 0, &
                            'delta ' // typestrs(t))
        end do
        call float_delta()

        ! Blosc: every compressor, shuffle and level, automatic and small blocks.
        do c = 1, size(cnames)
            do s = 1, size(shuffles)
                do l = 0, 9, 3
                    do b = 0, 256, 256
                        write(num, '(i0)') b
                        cfg = '{"cname": "' // trim(cnames(c)) // '", "clevel": ' // achar(48 + l) // &
                              ', "shuffle": "' // trim(shuffles(s)) // '", "blocksize": ' // trim(num) // '}'
                        do t = 1, size(types)
                            do n = 1, size(sizes)
                                call round_trip('blosc', cfg, 3, trim(types(t)), sizes(n), mod(t + n + c, 4), &
                                                'blosc ' // cfg)
                            end do
                        end do
                    end do
                end do
            end do
        end do
        call round_trip('blosc', '{"cname": "lz4", "shuffle": -1}', 2, 'uint8', 1000, 2, 'blosc v2 autoshuffle')
        call round_trip('blosc', '{"cname": "lz4", "shuffle": 1, "typesize": 300}', 2, 'uint8', 1000, 2, &
                        'blosc typesize over 255')
        call round_trip('blosc', '{"cname": "zstd", "clevel": 5}', 2, 'float64', 40000, 2, 'blosc several blocks')
        call round_trip('blosc', '{"cname": "lz4", "clevel": 1, "shuffle": 1}', 2, 'int32', 70000, 3, &
                        'blosc large split blocks')
    end subroutine test_round_trips

    !> Delta of floats, with values whose differences and sums are exact
    !> (as for any data, numcodecs' float delta is only exact then).
    subroutine float_delta()
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        integer(int8), allocatable :: a(:), e(:), d(:)
        character(len=:), allocatable :: msg
        real(real64) :: x(300)
        real(real32) :: y(300)
        integer :: i, stat
        x = [(real(3 * i - 50, real64), i = 1, 300)]
        y = real(x, real32)
        repr = repr_of('>f8', 300)
        call make('delta', '{"dtype": ">f8"}', 2, repr, codec, stat, msg)
        a = transfer(x, a)
        if (ZARR_LITTLE_ENDIAN_HOST) call zarr_byteswap(a, 8)
        call codec%encode(a, e, stat, msg)
        call codec%decode(e, d, stat, msg)
        call check(stat == ZARR_OK .and. all(a == d), 'delta >f8')
        if (ZARR_LITTLE_ENDIAN_HOST) call zarr_byteswap(e, 8)
        call check(all(transfer(e, x) == [x(1), (3.0_real64, i = 2, 300)]), 'delta >f8: differences')
        repr = repr_of('<f4', 300)
        call make('delta', '{"dtype": "<f4"}', 2, repr, codec, stat, msg)
        a = transfer(y, a)
        call codec%encode(a, e, stat, msg)
        call codec%decode(e, d, stat, msg)
        call check(stat == ZARR_OK .and. all(a == d), 'delta <f4')
    end subroutine float_delta

    ! ---- configuration errors ----------------------------------------------

    !> Expect `make` to fail with `want`.
    subroutine bad_config(name, config, fmt, want, what)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration
        integer, intent(in) :: fmt  !! Zarr format
        integer, intent(in) :: want  !! expected status
        character(len=*), intent(in) :: what  !! check name
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        character(len=:), allocatable :: msg
        integer :: stat
        repr = repr_of('int32', 10)
        call make(name, config, fmt, repr, codec, stat, msg)
        call assert_equal(stat, want, 'config: ' // what)
    end subroutine bad_config

    !> Like `bad_config`, for chunks of float64.
    subroutine bad_config_float(name, config, fmt, want, what)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration
        integer, intent(in) :: fmt  !! Zarr format
        integer, intent(in) :: want  !! expected status
        character(len=*), intent(in) :: what  !! check name
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        character(len=:), allocatable :: msg
        integer :: stat
        repr = repr_of('float64', 10)
        call make(name, config, fmt, repr, codec, stat, msg)
        call assert_equal(stat, want, 'config: ' // what)
    end subroutine bad_config_float

    !> Invalid or unsupported configurations.
    subroutine test_config_errors()
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        integer(int8), allocatable :: e(:)
        character(len=:), allocatable :: msg
        integer :: stat
        call bad_config('bz2', '', 2, ZARR_ERR_UNSUPPORTED, 'unknown codec')
        call bad_config('sharding_indexed', '{}', 3, ZARR_ERR_METADATA, 'chunk_shape')
        call bad_config('gzip', '[1]', 3, ZARR_ERR_METADATA, 'configuration not an object')
        call bad_config('gzip', '{"level": ', 3, ZARR_ERR_METADATA, 'configuration not JSON')
        call bad_config('gzip', '{"level": 10}', 3, ZARR_ERR_METADATA, 'gzip level 10')
        call bad_config('gzip', '{"level": "high"}', 3, ZARR_ERR_METADATA, 'gzip level a string')
        call bad_config('zlib', '{"level": -1}', 2, ZARR_ERR_METADATA, 'zlib level -1')
        call bad_config('zstd', '{"checksum": 1}', 3, ZARR_ERR_METADATA, 'zstd checksum a number')
        call bad_config('zstd', '{"level": 9999999}', 3, ZARR_ERR_METADATA, 'zstd level out of range')
        call bad_config('blosc', '{"cname": "lzma"}', 3, ZARR_ERR_METADATA, 'blosc unknown cname')
        call bad_config('blosc', '{"cname": 4}', 3, ZARR_ERR_METADATA, 'blosc cname a number')
        call bad_config('blosc', '{"clevel": 10}', 3, ZARR_ERR_METADATA, 'blosc clevel 10')
        call bad_config('blosc', '{"shuffle": "byte"}', 3, ZARR_ERR_METADATA, 'blosc unknown shuffle')
        call bad_config('blosc', '{"shuffle": 3}', 2, ZARR_ERR_METADATA, 'blosc shuffle 3')
        call bad_config('blosc', '{"typesize": 0}', 3, ZARR_ERR_METADATA, 'blosc typesize 0')
        call bad_config('blosc', '{"blocksize": -1}', 3, ZARR_ERR_METADATA, 'blosc negative blocksize')
        call bad_config('crc32c', '', 2, ZARR_ERR_UNSUPPORTED, 'crc32c in v2')
        call bad_config('bytes', '{"endian": "little"}', 2, ZARR_ERR_UNSUPPORTED, 'bytes in v2')
        call bad_config('bytes', '{"endian": "middle"}', 3, ZARR_ERR_METADATA, 'bytes endian middle')
        call bad_config('bytes', '{}', 3, ZARR_ERR_METADATA, 'bytes without endian for int32')
        call bad_config('transpose', '{"order": [0]}', 2, ZARR_ERR_UNSUPPORTED, 'transpose in v2')
        call bad_config('transpose', '{"order": [1]}', 3, ZARR_ERR_METADATA, 'transpose not a permutation')
        call bad_config('transpose', '{"order": [0, 1]}', 3, ZARR_ERR_METADATA, 'transpose wrong rank')
        call bad_config('transpose', '{"order": "C"}', 3, ZARR_ERR_METADATA, 'transpose order a string')
        call bad_config('transpose', '{"order": [0.5]}', 3, ZARR_ERR_METADATA, 'transpose order of reals')
        call bad_config('transpose', '{}', 3, ZARR_ERR_METADATA, 'transpose without order')
        call bad_config('numcodecs.delta', '{"dtype": "<f4"}', 3, ZARR_ERR_METADATA, 'delta dtype not the chunks''')
        call bad_config('numcodecs.packbits', '{}', 3, ZARR_ERR_METADATA, 'packbits of integers')
        call bad_config('fixedscaleoffset', '{"scale": 2}', 2, ZARR_ERR_METADATA, 'fixedscaleoffset without offset')
        call bad_config('fixedscaleoffset', '{"scale": "2", "offset": 0}', 2, ZARR_ERR_METADATA, &
            'fixedscaleoffset scale a string')
        call bad_config('numcodecs.fixedscaleoffset', '{"scale": 0, "offset": 0}', 3, ZARR_ERR_METADATA, &
            'fixedscaleoffset scale 0')
        call bad_config('numcodecs.fixedscaleoffset', '{"scale": 1, "offset": 0, "astype": "|O"}', 3, &
            ZARR_ERR_UNSUPPORTED, 'fixedscaleoffset astype object')
        call bad_config('quantize', '{"digits": 2, "dtype": "<i4"}', 2, ZARR_ERR_METADATA, 'quantize of integers')
        call bad_config_float('numcodecs.quantize', '{"digits": 2, "astype": "<f4"}', 3, ZARR_ERR_UNSUPPORTED, &
            'quantize astype in v3')
        call bad_config('numcodecs.bitround', '{"keepbits": 3}', 3, ZARR_ERR_METADATA, 'bitround of integers')
        call bad_config('astype', '{"decode_dtype": "<i4"}', 2, ZARR_ERR_METADATA, 'astype without encode_dtype')
        call bad_config('astype', '{"encode_dtype": "<f4", "decode_dtype": "<f8"}', 2, ZARR_ERR_METADATA, &
            'astype decode_dtype not the chunks''')
        call bad_config('crc32', '{"location": "middle"}', 2, ZARR_ERR_METADATA, 'crc32 location')
        call bad_config('shuffle', '{"elementsize": -1}', 2, ZARR_ERR_METADATA, 'shuffle elementsize')
        call bad_config('delta', '{"dtype": "<i4", "astype": "<i2"}', 2, ZARR_ERR_UNSUPPORTED, 'delta astype')
        call bad_config('delta', '{"dtype": "<f2"}', 2, ZARR_ERR_UNSUPPORTED, 'delta float16')
        call bad_config('delta', '{"dtype": "|b1"}', 2, ZARR_ERR_UNSUPPORTED, 'delta bool')
        call bad_config('delta', '{"dtype": "<x4"}', 2, ZARR_ERR_METADATA, 'delta unknown dtype')

        ! Snappy is known to Blosc but not supported here.
        repr = repr_of('int32', 100)
        call make('blosc', '{"cname": "snappy"}', 3, repr, codec, stat, msg)
        call assert_equal(stat, ZARR_OK, 'blosc snappy configures')
        call codec%encode(sample(400, 1), e, stat, msg)
        call check(stat == ZARR_ERR_UNSUPPORTED .and. index(msg, 'snappy') > 0, 'blosc snappy does not encode')
        ! A chunk of the wrong size for bytes and transpose.
        call make('bytes', '{"endian": "little"}', 3, repr, codec, stat, msg)
        call codec%encode(sample(10, 1), e, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'bytes: encoding a chunk of the wrong size')
        call codec%decode(sample(10, 1), e, stat)
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'bytes: decoding a chunk of the wrong size')
        call make('transpose', '{"order": [0]}', 3, repr, codec, stat, msg)
        call codec%encode(sample(10, 1), e, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'transpose: encoding a chunk of the wrong size')
        call codec%decode(sample(10, 1), e, stat)
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'transpose: decoding a chunk of the wrong size')
        call make('delta', '{"dtype": "<i4"}', 2, repr, codec, stat, msg)
        call codec%decode(sample(10, 1), e, stat)
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'delta: not whole elements')
    end subroutine test_config_errors

    ! ---- framing --------------------------------------------------------------

    !> Decode `e` with `codec`, expecting status `want`.
    subroutine expect_decode(codec, e, want, what)
        class(zarr_codec), intent(in) :: codec  !! the codec
        integer(int8), intent(in) :: e(:)  !! encoded data
        integer, intent(in) :: want  !! expected status
        character(len=*), intent(in) :: what  !! check name
        integer(int8), allocatable :: d(:)
        character(len=:), allocatable :: msg
        integer :: stat
        call codec%decode(e, d, stat, msg)
        call assert_equal(stat, want, what)
        if (stat /= want .and. allocated(msg)) write(*, '(4x,a)') msg
    end subroutine expect_decode

    !> gzip members with the optional header fields, and damaged ones (and
    !> a zstd frame with a damaged checksum).
    subroutine test_gzip_headers()
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        integer(int8), allocatable :: e(:), x(:), d(:)
        character(len=:), allocatable :: msg
        integer :: stat, n
        integer(int8), parameter :: name(4) = [120_int8, 46_int8, 98_int8, 0_int8]   ! 'x.b', NUL
        repr = repr_of('uint8', 200)
        call make('gzip', '', 3, repr, codec, stat, msg)
        call codec%encode(sample(200, 1), e, stat, msg)
        n = size(e)
        ! FEXTRA (2-byte length, data), FNAME, FCOMMENT, FHCRC
        x = [e(1:3), int(ior(int(e(4)), 4 + 8 + 16 + 2), int8), e(5:10), 3_int8, 0_int8, 1_int8, 2_int8, 3_int8, &
             name, name, 0_int8, 0_int8, e(11:n)]
        call codec%decode(x, d, stat, msg)
        call check(stat == ZARR_OK .and. size(d) == 200, 'gzip: optional header fields')
        call expect_decode(codec, e(1:17), ZARR_ERR_CORRUPT, 'gzip: too short')
        x = e
        x(1) = 0
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'gzip: not gzip')
        x = e
        x(4) = 32_int8
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'gzip: reserved flag')
        x = [e(1:3), 8_int8, e(5:10), spread(65_int8, 1, n)]
        call expect_decode(codec, x(1:n), ZARR_ERR_CORRUPT, 'gzip: unterminated file name')
        x = e
        x(n - 5) = not(x(n - 5))
        call expect_decode(codec, x, ZARR_ERR_CHECKSUM, 'gzip: CRC-32 mismatch')
        x = e
        x(n) = 1_int8
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'gzip: size mismatch')
        ! zstd: the content checksum (the frame's last 4 bytes)
        call make('zstd', '{"level": 3, "checksum": true}', 3, repr, codec, stat, msg)
        call codec%encode(sample(200, 1), e, stat, msg)
        e(size(e)) = not(e(size(e)))
        call codec%decode(e, d, stat, msg)
        ! (zip-fortran reports it as malformed data, not as a checksum error)
        call check(any(stat == [ZARR_ERR_CHECKSUM, ZARR_ERR_CORRUPT]), 'zstd: content checksum mismatch')
        ! zlib: not zlib, a preset dictionary, too short
        call expect_zlib([120_int8, 1_int8, 0_int8], ZARR_ERR_CORRUPT, 'zlib: too short')
        call expect_zlib([121_int8, 1_int8, 0_int8, 0_int8, 0_int8, 0_int8, 0_int8], ZARR_ERR_CORRUPT, 'zlib: not zlib')
        call expect_zlib([120_int8, -69_int8, 0_int8, 0_int8, 0_int8, 0_int8, 0_int8], ZARR_ERR_UNSUPPORTED, &
                         'zlib: preset dictionary')
    end subroutine test_gzip_headers

    !> Decode a zlib stream, expecting status `want`.
    subroutine expect_zlib(z, want, what)
        integer(int8), intent(in) :: z(:)  !! the stream
        integer, intent(in) :: want  !! expected status
        character(len=*), intent(in) :: what  !! check name
        integer(int8), allocatable :: d(:)
        integer :: stat
        call zarr_zlib_decompress(z, d, stat)
        call assert_equal(stat, want, what)
    end subroutine expect_zlib

    !> Blosc frames with inconsistent or unsupported headers.
    subroutine test_blosc_headers()
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        integer(int8), allocatable :: e(:), x(:), d(:)
        character(len=:), allocatable :: msg
        integer :: stat
        repr = repr_of('int32', 300)
        call make('blosc', '{"cname": "lz4", "shuffle": "shuffle", "blocksize": 1000}', 3, repr, codec, stat, msg)
        call codec%encode(sample(1200, 1), e, stat, msg)
        call check(iand(int(e(3)), 2) == 0, 'blosc: a compressed frame')
        call expect_decode(codec, e(1:15), ZARR_ERR_CORRUPT, 'blosc: shorter than a header')
        x = e
        x(1) = 3
        call expect_decode(codec, x, ZARR_ERR_UNSUPPORTED, 'blosc: format version 3')
        x(1) = 0
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: format version 0')
        x = e
        x(3) = ior(x(3), 8_int8)
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: future flags')
        x = e
        x(13:16) = zarr_put_le(int(size(e) + 1, int64), 4)
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: frame size beyond the data')
        x = e
        x(5:8) = zarr_put_le(0_int64, 4)
        call codec%decode(x, d, stat, msg)
        call check(stat == ZARR_OK .and. size(d) == 0, 'blosc: an empty frame')
        x = e
        x(5:8) = zarr_put_le(2000_int64, 4)
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: more than a chunk')
        x = e
        x(9:12) = zarr_put_le(0_int64, 4)
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: block size 0')
        x = e
        x(4) = 0
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: element size 0')
        x = e
        x(3) = int(ior(iand(int(x(3)), 31), 64), int8)
        call expect_decode(codec, x, ZARR_ERR_UNSUPPORTED, 'blosc: snappy inside')
        x(3) = int(ior(iand(int(x(3)), 31), 160), int8)
        call expect_decode(codec, x, ZARR_ERR_UNSUPPORTED, 'blosc: unknown compressor inside')
        x = e
        x(2) = 2
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: inner format version 2')
        x = e(1:24)
        x(13:16) = zarr_put_le(24_int64, 4)
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: too short for its block offsets')
        x = e
        x(4) = 3
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: blocks that do not split evenly')
        x = e
        x(17:20) = zarr_put_le(int(size(e), int64), 4)
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: block offset outside the frame')
        x = e
        x(int(zarr_get_le(e, 17, 4)) + 1 : int(zarr_get_le(e, 17, 4)) + 4) = zarr_put_le(100000_int64, 4)
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: split size past the frame')
        ! A stored frame of the wrong size.
        call make('blosc', '{"cname": "lz4", "clevel": 0}', 3, repr, codec, stat, msg)
        call codec%encode(sample(1200, 1), e, stat, msg)
        call check(iand(int(e(3)), 2) == 2, 'blosc: a stored frame')
        x = e
        x(5:8) = zarr_put_le(1100_int64, 4)
        call expect_decode(codec, x, ZARR_ERR_CORRUPT, 'blosc: stored frame of the wrong size')
    end subroutine test_blosc_headers

    ! ---- arrays -------------------------------------------------------------

    !> Create an array with the given codecs, write, reopen, read back.
    subroutine array_with(fmt, data_type, what, filters, compressors)
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: data_type  !! data type
        character(len=*), intent(in) :: what  !! check name
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a, b
        type(zarr_metadata) :: md
        integer(int8), allocatable :: x(:), y(:)
        character(len=:), allocatable :: msg
        integer :: stat
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, data_type, [13, 11, 5], [6, 4, 3], stat, msg, zarr_format=fmt, &
                               filters=filters, compressors=compressors)
        if (stat /= ZARR_OK) then
            call check(.false., what // ': created')
            write(*, '(4x,a)') msg
            call mem%destroy()
            return
        end if
        md = a%metadata()
        x = sample(13 * 11 * 5 * md%dtype%item_size, 2)
        call a%write_bytes([0_int64, 0_int64, 0_int64], [5_int64, 11_int64, 13_int64], x, stat, msg)
        call assert_equal(stat, ZARR_OK, what // ': written')
        call zarr_open_array(mem, b, stat, msg)
        call assert_equal(stat, ZARR_OK, what // ': reopened')
        allocate(y(size(x)))
        call b%read_bytes([0_int64, 0_int64, 0_int64], [5_int64, 11_int64, 13_int64], y, stat, msg)
        call check(stat == ZARR_OK .and. all(x == y), what // ': read back')
        call mem%destroy()
    end subroutine array_with

    !> Arrays with every codec the user can choose, in both formats.
    subroutine test_arrays()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        type(zarr_metadata) :: md
        character(len=:), allocatable :: msg
        integer :: stat, fmt

        do fmt = 2, 3
            call array_with(fmt, 'float32', 'default codecs')
            call array_with(fmt, 'int16', 'uncompressed', compressors=zarr_no_codecs())
            call array_with(fmt, 'int32', 'zstd', compressors=[zarr_zstd(level=7, checksum=.true.)])
            call array_with(fmt, 'uint8', 'gzip', compressors=[zarr_gzip(level=9)])
            call array_with(fmt, 'float64', 'zlib', compressors=[zarr_zlib()])
            call array_with(fmt, 'complex64', 'lz4', compressors=[zarr_lz4()])
            call array_with(fmt, 'int64', 'blosc', compressors=[zarr_blosc()])
            call array_with(fmt, 'uint16', 'blosc lz4 bitshuffle', &
                            compressors=[zarr_blosc(cname='lz4', clevel=9, shuffle='bitshuffle', blocksize=128)])
            call array_with(fmt, 'int8', 'blosc blosclz', compressors=[zarr_blosc(cname='blosclz', typesize=1)])
        end do
        call array_with(3, 'int32', 'transpose + zstd + crc32c', filters=[zarr_transpose([2, 0, 1])], &
                        compressors=[zarr_zstd(), zarr_crc32c()])
        call array_with(2, 'int32', 'delta + blosc', filters=[zarr_delta()], compressors=[zarr_blosc(cname='zlib')])

        ! The metadata zarr-python writes.
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'uint8', [4], [4], stat)
        md = a%metadata()
        call check(size(md%codecs) == 2, 'metadata: v3 default is bytes + zstd')
        call check(.not. allocated(md%codecs(1)%configuration), 'metadata: no endian for 1-byte types')
        call assert_equal(md%codecs(2)%name, 'zstd', 'metadata: zstd')
        call assert_equal(md%codecs(2)%configuration, '{"level": 0, "checksum": false}', 'metadata: zstd settings')
        call zarr_create_array(mem, a, 'float32', [4], [4], stat, overwrite=.true., &
                               compressors=[zarr_blosc(cname='lz4')])
        md = a%metadata()
        call assert_equal(md%codecs(2)%configuration, '{"typesize": 4, "cname": "lz4", "clevel": 5, ' // &
            '"shuffle": "shuffle", "blocksize": 0}', 'metadata: blosc settings in full')
        call zarr_create_array(mem, a, 'float32', [4], [4], stat, overwrite=.true., zarr_format=2, &
                               compressors=[zarr_blosc(cname='lz4', shuffle='bitshuffle')])
        md = a%metadata()
        call assert_equal(md%compressor%configuration, '{"cname": "lz4", "clevel": 5, "shuffle": 2, "blocksize": 0}', &
                          'metadata: v2 blosc settings')
        call zarr_create_array(mem, a, 'int8', [4], [4], stat, overwrite=.true., zarr_format=2, &
                               filters=[zarr_delta()], compressors=[zarr_zlib(level=3)])
        md = a%metadata()
        call assert_equal(md%filters(1)%configuration, '{"dtype": "|i1", "astype": "|i1"}', 'metadata: v2 delta')
        call assert_equal(md%compressor%name, 'zlib', 'metadata: v2 zlib')
        call zarr_create_array(mem, a, 'int8', [4], [4], stat, overwrite=.true., compressors=[zarr_zlib(level=3)])
        md = a%metadata()
        call assert_equal(md%codecs(2)%name, 'numcodecs.zlib', 'metadata: zlib in v3')

        ! Codecs in the wrong place.
        call zarr_create_array(mem, a, 'int32', [4], [4], stat, msg, overwrite=.true., filters=[zarr_zstd()])
        call check(stat == ZARR_ERR_ARGUMENT .and. index(msg, 'filter') > 0, 'create: a compressor as a v3 filter')
        call zarr_create_array(mem, a, 'int32', [4], [4], stat, msg, overwrite=.true., &
                               compressors=[zarr_transpose([0])])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: transpose as a compressor')
        call zarr_create_array(mem, a, 'int32', [4], [4], stat, msg, overwrite=.true., zarr_format=2, &
                               compressors=[zarr_zstd(), zarr_gzip()])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: two v2 compressors')
        call zarr_create_array(mem, a, 'int32', [4], [4], stat, msg, overwrite=.true., zarr_format=2, &
                               compressors=[zarr_crc32c()])
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'create: crc32c in v2')
        call zarr_create_array(mem, a, 'int32', [4], [4], stat, msg, overwrite=.true., filters=[zarr_packbits()])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: packbits of integers')
        call zarr_create_array(mem, a, 'int32', [4], [4], stat, msg, overwrite=.true., filters=[zarr_crc32()])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: crc32 is not a v3 filter')
        call zarr_create_array(mem, a, 'int32', [4], [4], stat, msg, overwrite=.true., &
                               compressors=[zarr_gzip(level=11)])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: gzip level 11')
        call zarr_create_array(mem, a, 'int32', [4], [4], stat, msg, overwrite=.true., &
                               compressors=[zarr_codec_spec()])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: a codec without a name')
        call mem%destroy()
    end subroutine test_arrays

    ! ---- fuzzing ------------------------------------------------------------

    !> Damage `e` in one of several ways.
    function damaged(e) result(d)
        integer(int8), intent(in) :: e(:)  !! valid encoded data
        integer(int8), allocatable :: d(:)
        integer :: k, i, n, v
        d = e
        n = size(d)
        select case (below(6))
        case (0)       ! flip bits in a few bytes
            do k = 1, 1 + below(3)
                if (n > 0) then
                    i = 1 + below(n)
                    v = shiftl(1, below(8))
                    d(i) = ieor(d(i), int(v - merge(256, 0, v > 127), int8))
                end if
            end do
        case (1)       ! truncate
            d = d(1:below(n + 1))
        case (2)       ! append garbage
            d = [d, sample(1 + below(40), 0)]
        case (3)       ! a 4-byte window set to a large value (sizes in headers)
            if (n >= 4) then
                i = 1 + below(n - 3)
                d(i:i + 3) = merge([-1_int8, -1_int8, -1_int8, 127_int8], [-1_int8, -1_int8, -1_int8, -1_int8], &
                                   below(2) == 0)
            end if
        case (4)       ! random bytes in the middle
            if (n > 0) then
                i = 1 + below(n)
                d(i:min(n, i + 15)) = sample(min(n, i + 15) - i + 1, 0)
            end if
        case default   ! random data
            d = sample(below(200), 0)
        end select
    end function damaged

    !> Decode many damaged versions of `a` encoded with codec `name`.
    subroutine fuzz(name, config, fmt, dtype, nelem, kind)
        character(len=*), intent(in) :: name  !! codec name
        character(len=*), intent(in) :: config  !! configuration
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: dtype  !! data type
        integer, intent(in) :: nelem  !! number of elements
        integer, intent(in) :: kind  !! kind of data
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        integer(int8), allocatable :: a(:), e(:), d(:)
        character(len=:), allocatable :: msg
        integer :: stat, k
        logical :: good
        repr = repr_of(dtype, nelem)
        call make(name, config, fmt, repr, codec, stat, msg)
        a = sample(nelem * repr%dtype%item_size, kind)
        codec%max_decoded = size(a)
        call codec%encode(a, e, stat, msg)
        good = .true.
        do k = 1, 400
            call codec%decode(damaged(e), d, stat, msg)
            good = good .and. any(stat == [ZARR_OK, ZARR_ERR_CORRUPT, ZARR_ERR_CHECKSUM, ZARR_ERR_UNSUPPORTED])
            if (stat /= ZARR_OK) good = good .and. allocated(msg)
            n_fuzzed = n_fuzzed + 1
        end do
        call check(good, 'fuzz: ' // name // ' ' // config // ' gives errors')
    end subroutine fuzz

    !> Every decoder against damaged data.
    subroutine test_fuzz()
        integer(int8), allocatable :: p(:), q(:)
        integer :: k
        logical :: ok
        call fuzz('gzip', '{"level": 6}', 3, 'int32', 500, 1)
        call fuzz('gzip', '{"level": 0}', 3, 'int32', 500, 0)
        call fuzz('zlib', '{"level": 6}', 2, 'int32', 500, 3)
        call fuzz('zstd', '{"level": 3}', 3, 'int32', 2000, 1)
        call fuzz('zstd', '{"level": 3, "checksum": true}', 3, 'float64', 2000, 2)
        call fuzz('crc32c', '', 3, 'int16', 100, 0)
        call fuzz('lz4', '', 2, 'uint16', 3000, 1)
        call fuzz('delta', '{"dtype": "<f8"}', 2, '<f8', 100, 0)
        call fuzz('delta', '{"dtype": ">i2"}', 2, '>i2', 100, 0)
        call fuzz('blosc', '{"cname": "lz4", "shuffle": "shuffle", "blocksize": 256}', 3, 'int32', 1000, 1)
        call fuzz('blosc', '{"cname": "lz4hc", "shuffle": "bitshuffle"}', 3, 'int16', 2000, 3)
        call fuzz('blosc', '{"cname": "blosclz", "shuffle": "noshuffle", "blocksize": 512}', 3, 'uint8', 3000, 1)
        call fuzz('blosc', '{"cname": "blosclz", "shuffle": "shuffle"}', 3, 'float32', 1000, 2)
        call fuzz('blosc', '{"cname": "zlib", "shuffle": "bitshuffle"}', 3, 'float64', 500, 2)
        call fuzz('blosc', '{"cname": "zstd", "shuffle": "shuffle", "blocksize": 128}', 3, 'int64', 300, 1)
        call fuzz('blosc', '{"cname": "lz4", "clevel": 0}', 3, 'int32', 200, 1)
        ! LZ4 and BloscLZ blocks of random bytes, with sizes around the truth.
        ok = .true.
        do k = 1, 2000
            p = sample(below(64), merge(0, 1, below(2) == 0))
            call zarr_lz4_decompress(p, int(below(300), int64), q, ok)
            call zarr_blosclz_decompress(p, int(below(300), int64), q, ok)
        end do
        call check(.true., 'fuzz: random LZ4 and BloscLZ blocks')
        call check(n_fuzzed >= 6000, 'fuzz: enough cases')
    end subroutine test_fuzz

end program test_codecs
