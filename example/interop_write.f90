!> Writes Zarr stores for zarr-python to check (`pixi run -e py interop`).
!>
!> Usage: interop_write <directory>
!>
!> Writes `<directory>/v2.zarr` and `<directory>/v3.zarr`: a group with
!> attributes holding one array per core data type (float16 aside), arrays of
!> rank 0 to 3, an empty array, a partly written one, and nested groups, all
!> with the default codecs; and a group `codecs` with one array per codec and
!> setting (each names its compressor in the attribute `codec`); a group
!> `types` of text, bytes, datetime, float16 and converted arrays; and a
!> group `filters` with one array per numcodecs filter or checksum (its
!> attribute `data` names the values it holds). The v3 store also has a
!> group `sharded` of sharded arrays. Both stores get consolidated
!> metadata.
!>
!> Also writes `<directory>/v2.zip` and `<directory>/v3.zip`: ZIP stores
!> with consolidated metadata, an array `a` and an array `sub/b` (sharded in
!> v3).
!> Values follow the fixture formula of scripts/make_test_data.py: element
!> k (1-based, in Fortran order, which is Zarr's C order) is k, except bool
!> (true when k is odd) and complex (k - k i). scripts/interop.py knows
!> what to expect.
program interop_write
    use zarr
    implicit none

    character(len=:), allocatable :: dir
    integer :: n

    call get_command_argument(1, length=n)
    if (n == 0) then
        dir = 'build/interop'
    else
        allocate(character(len=n) :: dir)
        call get_command_argument(1, dir)
    end if
    call write_store(dir // '/v2.zarr', 2)
    call write_store(dir // '/v3.zarr', 3)
    call write_zip(dir // '/v2.zip', 2)
    call write_zip(dir // '/v3.zip', 3)
    write(*, '(a)') 'wrote ' // dir // '/v2.zarr, v3.zarr, v2.zip and v3.zip'

contains

    !> Stop with a message if `stat` is an error.
    subroutine ok(stat, errmsg, what)
        integer, intent(in) :: stat  !! status of the last call
        character(len=:), allocatable, intent(in) :: errmsg  !! its message
        character(len=*), intent(in) :: what  !! what was being done
        if (stat == ZARR_OK) return
        if (allocated(errmsg)) then
            write(*, '(a)') 'interop_write: ' // what // ': ' // errmsg
        else
            write(*, '(a)') 'interop_write: ' // what // ': ' // zarr_error_message(stat)
        end if
        error stop 1
    end subroutine ok

    !> Write one store in Zarr format `fmt`.
    subroutine write_store(path, fmt)
        character(len=*), intent(in) :: path  !! directory of the store
        integer, intent(in) :: fmt  !! Zarr format, 2 or 3
        type(zarr_group) :: root, sub
        type(zarr_array) :: a
        character(len=:), allocatable :: msg
        integer :: stat, i
        integer(int8) :: i8(5, 4)
        integer(int16) :: i16(5, 4)
        integer(int32) :: i32(5, 4)
        integer(int64) :: i64(5, 4)
        real(real32) :: r32(5, 4)
        real(real64) :: r64(5, 4), cube(4, 3, 2)
        complex(real32) :: c64(5, 4)
        complex(real64) :: c128(5, 4)
        logical :: l(5, 4)
        integer(int32) :: box(3, 2)
        integer(int16) :: none(0, 3)

        i32 = reshape([(i, i = 1, 20)], [5, 4])
        i8 = int(i32, int8)
        i16 = int(i32, int16)
        i64 = int(i32, int64)
        r32 = real(i32, real32)
        r64 = real(i32, real64)
        c64 = cmplx(r32, -r32, real32)
        c128 = cmplx(r64, -r64, real64)
        l = mod(i32, 2) == 1
        cube = reshape([(real(i, real64), i = 1, 24)], [4, 3, 2])

        call zarr_create_group(path, root, stat, msg, zarr_format=fmt, overwrite=.true.)
        call ok(stat, msg, 'create ' // path)
        call root%set_attribute('title', 'interop', stat, msg)
        call root%set_attribute('version', 3, stat, msg)
        call root%set_attribute('scale', 0.5_real64, stat, msg)
        call root%set_attribute('flags', [1, 2, 3], stat, msg)
        call root%set_attribute('ok', .true., stat, msg)
        call root%set_attribute_json('nested', '{"a": [1, null], "b": "x"}', stat, msg)
        call ok(stat, msg, 'attributes')

        ! one array per core type: Fortran shape (5, 4) is Zarr shape (4, 5)
        call typed(root, a, 'int8');       call a%write(i8, stat, msg);   call ok(stat, msg, 'int8')
        call typed(root, a, 'uint8');      call a%write(i8, stat, msg);   call ok(stat, msg, 'uint8')
        call typed(root, a, 'int16');      call a%write(i16, stat, msg);  call ok(stat, msg, 'int16')
        call typed(root, a, 'uint16');     call a%write(i16, stat, msg);  call ok(stat, msg, 'uint16')
        call typed(root, a, 'int32');      call a%write(i32, stat, msg);  call ok(stat, msg, 'int32')
        call typed(root, a, 'uint32');     call a%write(i32, stat, msg);  call ok(stat, msg, 'uint32')
        call typed(root, a, 'int64');      call a%write(i64, stat, msg);  call ok(stat, msg, 'int64')
        call typed(root, a, 'uint64');     call a%write(i64, stat, msg);  call ok(stat, msg, 'uint64')
        call typed(root, a, 'float32');    call a%write(r32, stat, msg);  call ok(stat, msg, 'float32')
        call typed(root, a, 'float64');    call a%write(r64, stat, msg);  call ok(stat, msg, 'float64')
        call typed(root, a, 'complex64');  call a%write(c64, stat, msg);  call ok(stat, msg, 'complex64')
        call typed(root, a, 'complex128'); call a%write(c128, stat, msg); call ok(stat, msg, 'complex128')
        call typed(root, a, 'bool');       call a%write(l, stat, msg);    call ok(stat, msg, 'bool')
        call a%set_attribute('units', 'K', stat, msg)
        call ok(stat, msg, 'array attribute')

        call root%create_array('rank3', a, 'float64', [4, 3, 2], [3, 2, 1], stat, msg, &
                               dimension_names=['x', 'y', 'z'])
        call a%write(cube, stat, msg)
        call ok(stat, msg, 'rank3')
        call root%create_array('scalar', a, 'float64', [integer ::], [integer ::], stat, msg)
        call a%write(1.0_real64, stat, msg)
        call ok(stat, msg, 'scalar')
        call root%create_array('empty', a, 'int16', [0, 3], [2, 2], stat, msg)
        call a%write(none, stat, msg)
        call ok(stat, msg, 'empty')

        ! only Fortran elements (3:5, 2:3) are written; the rest reads as 42
        call root%create_array('partial', a, 'int32', [7, 5], [3, 2], stat, msg, fill_value=42)
        box = reshape([10, 11, 12, 17, 18, 19], [3, 2])    ! the formula there: 7*(j-1) + i
        call a%write(box, stat, msg, start=[3_int64, 2_int64])
        call ok(stat, msg, 'partial')

        call root%create_group('nested/deep', sub, stat, msg)
        call ok(stat, msg, 'nested group')
        call sub%set_attribute('level', 2, stat, msg)
        call sub%create_array('array', a, 'int8', [3], [2], stat, msg, fill_value=-1)
        call a%write([1_int8, 2_int8, 3_int8], stat, msg)
        call ok(stat, msg, 'nested array')

        call write_codecs(root, fmt)
        call write_types(root)
        call write_filters(root, fmt)
        if (fmt == 3) call write_sharded(root)
        call zarr_consolidate_metadata(path, stat, msg)
        call ok(stat, msg, 'consolidate ' // path)
    end subroutine write_store

    !> Text, bytes, datetimes, float16 and converted numbers, in group
    !> `types`; scripts/interop.py knows the values.
    subroutine write_types(root)
        type(zarr_group), intent(in) :: root  !! the root group
        character(len=*), parameter :: e_acute = char(195) // char(169), u_uml = char(195) // char(188)
        character(len=*), parameter :: smile = char(240) // char(159) // char(152) // char(128)
        type(zarr_group) :: g
        type(zarr_array) :: a
        type(zarr_string) :: text(12)
        character(len=:), allocatable :: msg
        integer :: stat

        text = [zarr_string(''), zarr_string('a'), zarr_string('caf' // e_acute), zarr_string('x y'), &
                zarr_string(smile), zarr_string('tab' // char(9) // 'z'), zarr_string('end'), zarr_string(u_uml), &
                zarr_string('7'), zarr_string('q'), zarr_string('longer text here'), zarr_string('zz ')]
        call root%create_group('types', g, stat, msg)
        call ok(stat, msg, 'types group')

        ! strings of any length: Fortran shape (4, 3) is Zarr shape (3, 4)
        call g%create_array('string', a, 'string', [4, 3], [3, 2], stat, msg)
        call ok(stat, msg, 'create types/string')
        call a%write_strings(text, stat, msg)
        call ok(stat, msg, 'write types/string')
        call g%create_array('string_fill', a, 'string', [5], [2], stat, msg, fill_value='fill', &
                            compressors=zarr_no_codecs())
        call ok(stat, msg, 'create types/string_fill')
        call a%write_strings([zarr_string('x'), zarr_string('y')], stat, msg, start=[2_int64], count=[2_int64])
        call ok(stat, msg, 'write types/string_fill')
        call g%create_array('vlen_bytes', a, 'variable_length_bytes', [4], [3], stat, msg)
        call ok(stat, msg, 'create types/vlen_bytes')
        call a%write_strings([zarr_string(''), zarr_string(char(0) // char(255)), zarr_string('abc'), &
                              zarr_string(char(128))], stat, msg)
        call ok(stat, msg, 'write types/vlen_bytes')

        ! fixed-length text and bytes, from character arrays
        call g%create_array('U5', a, 'U5', [3], [2], stat, msg, fill_value='-')
        call ok(stat, msg, 'create types/U5')
        call a%write([character(len=8) :: 'a', 'caf' // e_acute, 'abcde'], stat, msg)
        call ok(stat, msg, 'write types/U5')
        call g%create_array('S4', a, 'S4', [3], [2], stat, msg)
        call ok(stat, msg, 'create types/S4')
        call a%write([character(len=4) :: 'ab', 'abcd', ''], stat, msg)
        call ok(stat, msg, 'write types/S4')
        call g%create_array('V2', a, 'V2', [2], [2], stat, msg)
        call ok(stat, msg, 'create types/V2')
        call a%write_strings([zarr_string(char(0) // char(1)), zarr_string('zz')], stat, msg)
        call ok(stat, msg, 'write types/V2')

        ! datetimes, the last one NaT
        call g%create_array('datetime', a, 'datetime64[10ms]', [4], [3], stat, msg)
        call ok(stat, msg, 'create types/datetime')
        call a%write([0_int64, 1_int64, -5_int64, -huge(0_int64) - 1], stat, msg)
        call ok(stat, msg, 'write types/datetime')
        call g%create_array('timedelta', a, 'timedelta64[D]', [3], [2], stat, msg)
        call ok(stat, msg, 'create types/timedelta')
        call a%write([1_int32, -2_int32, 400_int32], stat, msg)
        call ok(stat, msg, 'write types/timedelta')

        ! converted numbers
        call g%create_array('float16', a, 'float16', [4], [3], stat, msg)
        call ok(stat, msg, 'create types/float16')
        call a%write([1.5_real64, -2.0_real64, 65504.0_real64, 0.1_real64], stat, msg)
        call ok(stat, msg, 'write types/float16')
        call g%create_array('int16_from_int64', a, 'int16', [3], [2], stat, msg)
        call ok(stat, msg, 'create types/int16_from_int64')
        call a%write([1_int64, -32768_int64, 32767_int64], stat, msg)
        call ok(stat, msg, 'write types/int16_from_int64')
        call g%create_array('uint8_from_int32', a, 'uint8', [3], [2], stat, msg)
        call ok(stat, msg, 'create types/uint8_from_int32')
        call a%write([0_int32, 200_int32, 255_int32], stat, msg)
        call ok(stat, msg, 'write types/uint8_from_int32')
        call g%create_array('float32_from_int16', a, 'float32', [3], [2], stat, msg)
        call ok(stat, msg, 'create types/float32_from_int16')
        call a%write([1_int16, -2_int16, 3_int16], stat, msg)
        call ok(stat, msg, 'write types/float32_from_int16')
    end subroutine write_types

    !> One array per numcodecs filter or checksum, in group `filters`, Fortran
    !> shape (10, 10) and chunks (4, 4), uncompressed unless named. The
    !> attribute `data` names the values (see `filter_values`).
    subroutine write_filters(root, fmt)
        type(zarr_group), intent(in) :: root  !! the root group
        integer, intent(in) :: fmt  !! Zarr format, 2 or 3
        type(zarr_group) :: g
        character(len=:), allocatable :: msg
        integer :: stat

        call root%create_group('filters', g, stat, msg)
        call ok(stat, msg, 'filters group')
        call filtered(g, 'fixedscaleoffset', 'float64', 'abs', [zarr_fixedscaleoffset(0.5_real64, 1.0_real64, 'uint8')])
        call filtered(g, 'fixedscaleoffset_int', 'float64', 'x', &
                      [zarr_fixedscaleoffset(100.0_real64, -3.0_real64, 'int16')])
        call filtered(g, 'quantize', 'float64', 'x', [zarr_quantize(2)])
        if (fmt == 2) call filtered(g, 'quantize_float32', 'float64', 'x', [zarr_quantize(1, 'float32')])
        call filtered(g, 'bitround', 'float32', 'x32', [zarr_bitround(5)])
        call filtered(g, 'astype', 'float64', 'x', [zarr_astype('float32')])
        call filtered(g, 'fixedscaleoffset_delta', 'float64', 'x', &
                      [zarr_fixedscaleoffset(10.0_real64, 0.0_real64, 'int16'), zarr_delta()])
        call filtered(g, 'delta', 'int32', 'formula', [zarr_delta()])
        call filtered(g, 'packbits', 'bool', 'bool', [zarr_packbits()])
        call filtered(g, 'shuffle', 'int32', 'formula', compressors=[zarr_byte_shuffle()])
        call filtered(g, 'shuffle_2', 'int32', 'formula', compressors=[zarr_byte_shuffle(elementsize=2)])
        call filtered(g, 'crc32', 'int32', 'formula', compressors=[zarr_crc32()])
        call filtered(g, 'adler32', 'int32', 'formula', compressors=[zarr_adler32()])
        call filtered(g, 'fletcher32', 'int32', 'formula', compressors=[zarr_fletcher32()])
        if (fmt == 3) call filtered(g, 'shuffle_zstd', 'int32', 'formula', &
                                    compressors=[zarr_byte_shuffle(), zarr_zstd()])
    end subroutine write_filters

    !> An array of group `filters` with these filters (uncompressed) or
    !> compressors, holding the values `data`.
    subroutine filtered(g, name, data_type, data, filters, compressors)
        type(zarr_group), intent(in) :: g  !! the group
        character(len=*), intent(in) :: name  !! array name
        character(len=*), intent(in) :: data_type  !! its data type
        character(len=*), intent(in) :: data  !! which values (attribute `data`)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! the filters
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! the compressors (default none)
        type(zarr_array) :: a
        character(len=:), allocatable :: msg
        integer :: stat
        if (present(compressors)) then
            call g%create_array(name, a, data_type, [10, 10], [4, 4], stat, msg, filters=filters, &
                                compressors=compressors)
        else
            call g%create_array(name, a, data_type, [10, 10], [4, 4], stat, msg, filters=filters, &
                                compressors=zarr_no_codecs())
        end if
        call ok(stat, msg, 'create filters/' // name)
        call a%set_attribute('data', data, stat, msg)
        call ok(stat, msg, 'attribute of filters/' // name)
        call filter_values(a, data, stat, msg)
        call ok(stat, msg, 'write filters/' // name)
    end subroutine filtered

    !> Write the values named `data`: `x` is k/7 - 3 for element k (0-based),
    !> `abs` its absolute value, `x32` the same in float32, `formula` the
    !> fixture formula (int32) and `bool` its bool form.
    subroutine filter_values(a, data, stat, msg)
        type(zarr_array), intent(in) :: a  !! the array
        character(len=*), intent(in) :: data  !! which values
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout) :: msg  !! error message
        real(real64) :: x(10, 10)
        integer(int32) :: f(10, 10)
        integer :: k
        x = reshape([(real(k, real64) / 7 - 3, k = 0, 99)], [10, 10])
        f = reshape([(k, k = 1, 100)], [10, 10])
        select case (data)
        case ('x');       call a%write(x, stat, msg)
        case ('abs');     call a%write(abs(x), stat, msg)
        case ('x32');     call a%write(real(x, real32), stat, msg)
        case ('formula'); call a%write(f, stat, msg)
        case default;     call a%write(mod(f, 2) == 1, stat, msg)
        end select
    end subroutine filter_values

    !> Sharded arrays (v3), in group `sharded`: Zarr shape (5, 11, 13),
    !> inner chunks (3, 4, 6) and shards (3, 8, 12), so most shards are
    !> partial; each names its compressor in the attribute `codec`.
    subroutine write_sharded(root)
        type(zarr_group), intent(in) :: root  !! the root group (v3)
        integer, parameter :: shards(3) = [12, 8, 3]
        type(zarr_group) :: g
        type(zarr_array) :: a
        type(zarr_metadata) :: md
        character(len=:), allocatable :: msg, config
        integer(int32) :: box(4, 3, 2)
        integer :: stat, i

        call root%create_group('sharded', g, stat, msg)
        call ok(stat, msg, 'sharded group')
        call coded(g, 'plain', 'int32', 'none', compressors=zarr_no_codecs(), shards=shards)
        call coded(g, 'zstd', 'float64', 'zstd', shards=shards)
        call coded(g, 'crc32c', 'uint16', 'zstd', compressors=[zarr_zstd(), zarr_crc32c()], shards=shards)
        call coded(g, 'transpose', 'int32', 'gzip', filters=[zarr_transpose([2, 0, 1])], &
                   compressors=[zarr_gzip()], shards=shards)
        call coded(g, 'blosc', 'float32', 'blosc', compressors=[zarr_blosc(cname='lz4', shuffle='shuffle')], &
                   shards=shards)

        ! the index at the start of each shard: the same array, its metadata
        ! changed and created again in its place
        call coded(g, 'start', 'int64', 'zstd', shards=shards)
        call g%open_array('start', a, stat, msg)
        call ok(stat, msg, 'open sharded/start')
        md = a%metadata()
        config = md%codecs(1)%configuration
        i = index(config, '"end"')
        if (i == 0) error stop 'interop_write: no "end" in the sharding configuration'
        md%codecs(1)%configuration = config(:i - 1) // '"start"' // config(i + 5:)
        call g%create_array('start', a, md, stat, msg, overwrite=.true.)
        call ok(stat, msg, 'create sharded/start')
        call write_formula(a, 'int64', 'start')

        ! only Fortran elements (9:12, 3:5, 4:5) are written; the rest reads
        ! as 7. They fall in one shard, and in 2 of its 4 inner chunks: only
        ! those are stored.
        call g%create_array('sparse', a, 'int32', [13, 11, 5], [6, 4, 3], stat, msg, &
                            fill_value=7, shards=shards)
        call ok(stat, msg, 'create sharded/sparse')
        box = reshape([(i, i = 1, 24)], [4, 3, 2])
        call a%write(box, stat, msg, start=[9_int64, 3_int64, 4_int64])
        call ok(stat, msg, 'write sharded/sparse')
    end subroutine write_sharded

    !> A small hierarchy in a new ZIP archive, consolidated.
    subroutine write_zip(path, fmt)
        character(len=*), intent(in) :: path  !! file of the archive
        integer, intent(in) :: fmt  !! Zarr format, 2 or 3
        type(zarr_zip_store) :: z
        type(zarr_group) :: root
        type(zarr_array) :: a
        character(len=:), allocatable :: msg
        integer(int32) :: x(5, 7)
        real(real64) :: y(6, 4)
        integer :: stat, i

        x = reshape([(i, i = 1, 35)], [5, 7])
        y = reshape([(real(i, real64), i = 1, 24)], [6, 4])
        call z%open(path, stat, msg, mode='w')
        call ok(stat, msg, 'open ' // path)
        call zarr_create_group(z, root, stat, msg, zarr_format=fmt)
        call ok(stat, msg, 'create the group in ' // path)
        call root%set_attribute('title', 'zip', stat, msg)
        call root%create_array('a', a, 'int32', [5, 7], [2, 3], stat, msg, compressors=[zarr_zstd(level=1)])
        call a%write(x, stat, msg)
        call ok(stat, msg, path // ': a')
        if (fmt == 3) then
            call root%create_array('sub/b', a, 'float64', [6, 4], [2, 2], stat, msg, shards=[6, 2])
        else
            call root%create_array('sub/b', a, 'float64', [6, 4], [2, 2], stat, msg)
        end if
        call a%write(y, stat, msg)
        call ok(stat, msg, path // ': sub/b')
        call zarr_consolidate_metadata(z, stat, msg)
        call ok(stat, msg, 'consolidate ' // path)
        call z%close(stat, msg)
        call ok(stat, msg, 'close ' // path)
    end subroutine write_zip

    !> One array per codec and setting, in group `codecs`.
    subroutine write_codecs(root, fmt)
        type(zarr_group), intent(in) :: root  !! the root group
        integer, intent(in) :: fmt  !! Zarr format, 2 or 3
        character(len=7), parameter :: cnames(5) = ['blosclz', 'lz4    ', 'lz4hc  ', 'zlib   ', 'zstd   ']
        character(len=10), parameter :: shuffles(3) = ['noshuffle ', 'shuffle   ', 'bitshuffle']
        character(len=10), parameter :: types(6) = ['int32     ', 'float64   ', 'uint16    ', 'int8      ', &
                                                    'complex64 ', 'float32   ']
        type(zarr_group) :: g
        character(len=:), allocatable :: msg
        integer :: stat, c, s

        call root%create_group('codecs', g, stat, msg)
        call ok(stat, msg, 'codecs group')
        call coded(g, 'none', 'int16', 'none', compressors=zarr_no_codecs())
        call coded(g, 'zstd_1', 'float64', 'zstd', compressors=[zarr_zstd(level=1)])
        call coded(g, 'zstd_19_checksum', 'int64', 'zstd', compressors=[zarr_zstd(level=19, checksum=.true.)])
        call coded(g, 'zstd_negative', 'uint32', 'zstd', compressors=[zarr_zstd(level=-3)])
        call coded(g, 'gzip_0', 'int32', 'gzip', compressors=[zarr_gzip(level=0)])
        call coded(g, 'gzip_6', 'float32', 'gzip', compressors=[zarr_gzip(level=6)])
        call coded(g, 'gzip_9', 'complex128', 'gzip', compressors=[zarr_gzip(level=9)])
        call coded(g, 'zlib_1', 'uint8', 'zlib', compressors=[zarr_zlib(level=1)])
        call coded(g, 'zlib_9', 'int16', 'zlib', compressors=[zarr_zlib(level=9)])
        call coded(g, 'lz4', 'float64', 'lz4', compressors=[zarr_lz4()])
        call coded(g, 'lz4_fast', 'int32', 'lz4', compressors=[zarr_lz4(acceleration=8)])
        do c = 1, size(cnames)
            do s = 1, size(shuffles)
                call coded(g, 'blosc_' // trim(cnames(c)) // '_' // trim(shuffles(s)), &
                           trim(types(mod(c + s, size(types)) + 1)), 'blosc', &
                           compressors=[zarr_blosc(cname=trim(cnames(c)), shuffle=trim(shuffles(s)))])
            end do
        end do
        call coded(g, 'blosc_default', 'float32', 'blosc', compressors=[zarr_blosc()])
        call coded(g, 'blosc_clevel0', 'int32', 'blosc', compressors=[zarr_blosc(cname='lz4', clevel=0)])
        call coded(g, 'blosc_clevel9', 'float64', 'blosc', compressors=[zarr_blosc(cname='lz4', clevel=9)])
        call coded(g, 'blosc_blocks', 'int16', 'blosc', &
                   compressors=[zarr_blosc(cname='lz4', shuffle='bitshuffle', blocksize=256)])
        call coded(g, 'blosc_typesize', 'float64', 'blosc', &
                   compressors=[zarr_blosc(cname='blosclz', shuffle='shuffle', typesize=4)])
        if (fmt == 3) then
            call coded(g, 'crc32c_zstd', 'int32', 'zstd', compressors=[zarr_zstd(), zarr_crc32c()])
            call coded(g, 'crc32c_blosc', 'float32', 'blosc', compressors=[zarr_blosc(cname='lz4'), zarr_crc32c()])
            call coded(g, 'crc32c', 'uint16', 'crc32c', compressors=[zarr_crc32c()])
            call coded(g, 'transpose', 'int32', 'zstd', filters=[zarr_transpose([2, 0, 1])])
            call coded(g, 'transpose_f', 'float64', 'gzip', filters=[zarr_transpose([2, 1, 0])], &
                       compressors=[zarr_gzip()])
        else
            call coded(g, 'delta', 'int32', 'zlib', filters=[zarr_delta()], compressors=[zarr_zlib()])
            call coded(g, 'delta_blosc', 'uint16', 'blosc', filters=[zarr_delta()], compressors=[zarr_blosc()])
            call coded(g, 'delta_float', 'float64', 'none', filters=[zarr_delta()], compressors=zarr_no_codecs())
        end if
    end subroutine write_codecs

    !> Create array `name` in `g` with the given codecs, Fortran shape
    !> (13, 11, 5) and chunks (6, 4, 3), filled with the formula.
    subroutine coded(g, name, data_type, codec, filters, compressors, shards)
        type(zarr_group), intent(in) :: g  !! the group
        character(len=*), intent(in) :: name  !! array name
        character(len=*), intent(in) :: data_type  !! v3 data type name
        character(len=*), intent(in) :: codec  !! the compressor zarr-python should find (attribute `codec`)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors
        integer, intent(in), optional :: shards(:)  !! shard shape, if sharded
        type(zarr_array) :: a
        character(len=:), allocatable :: msg
        integer :: stat

        call g%create_array(name, a, data_type, [13, 11, 5], [6, 4, 3], stat, msg, &
                            filters=filters, compressors=compressors, shards=shards)
        call ok(stat, msg, 'create ' // name)
        call a%set_attribute('codec', codec, stat, msg)
        call write_formula(a, data_type, name)
    end subroutine coded

    !> Fill an array of Fortran shape (13, 11, 5) with the formula.
    subroutine write_formula(a, data_type, name)
        type(zarr_array), intent(in) :: a  !! the array
        character(len=*), intent(in) :: data_type  !! its v3 data type name
        character(len=*), intent(in) :: name  !! its name, for messages
        type(zarr_metadata) :: md
        integer(int8), allocatable :: buf(:)
        character(len=:), allocatable :: msg
        integer(int64) :: k
        integer :: stat, isz

        md = a%metadata()
        isz = md%dtype%item_size
        allocate(buf(13 * 11 * 5 * isz))
        do k = 1, 13 * 11 * 5
            buf((k - 1) * isz + 1 : k * isz) = element(data_type, k)
        end do
        call a%write_bytes([0_int64, 0_int64, 0_int64], [5_int64, 11_int64, 13_int64], buf, stat, msg)
        call ok(stat, msg, 'write ' // name)
    end subroutine write_formula

    !> Element `k` (1-based) of the formula, as native bytes of `data_type`.
    function element(data_type, k) result(b)
        character(len=*), intent(in) :: data_type  !! v3 data type name
        integer(int64), intent(in) :: k  !! 1-based element number
        integer(int8), allocatable :: b(:)
        select case (data_type)
        case ('int8', 'uint8');   b = [int(k, int8)]
        case ('int16', 'uint16'); b = transfer(int(k, int16), [0_int8])
        case ('int32', 'uint32'); b = transfer(int(k, int32), [0_int8])
        case ('int64', 'uint64'); b = transfer(k, [0_int8])
        case ('float32');         b = transfer(real(k, real32), [0_int8])
        case ('float64');         b = transfer(real(k, real64), [0_int8])
        case ('complex64');       b = transfer(cmplx(k, -k, real32), [0_int8])
        case ('complex128');      b = transfer(cmplx(k, -k, real64), [0_int8])
        case default;             allocate(b(0))
        end select
    end function element

    !> Create in `root` the (5, 4) array named after its data type, chunks (2, 3).
    subroutine typed(root, a, data_type)
        type(zarr_group), intent(in) :: root  !! the group
        type(zarr_array), intent(out) :: a  !! the new array
        character(len=*), intent(in) :: data_type  !! v3 data type name
        character(len=:), allocatable :: msg
        integer :: stat
        call root%create_array(data_type, a, data_type, [5, 4], [2, 3], stat, msg, &
                               dimension_names=['x', 'y'])
        call ok(stat, msg, 'create ' // data_type)
    end subroutine typed

end program interop_write
