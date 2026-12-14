!> Writes Zarr stores for zarr-python to check (`pixi run -e py interop`).
!>
!> Usage: interop_write <directory>
!>
!> Writes `<directory>/v2.zarr` and `<directory>/v3.zarr`: a group with
!> attributes holding one array per core data type (float16 aside), arrays of
!> rank 0 to 3, an empty array, a partly written one, and nested groups, all
!> with the default codecs; and a group `codecs` with one array per codec and
!> setting (each names its compressor in the attribute `codec`).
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
    write(*, '(a)') 'wrote ' // dir // '/v2.zarr and ' // dir // '/v3.zarr'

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
    end subroutine write_store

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
    subroutine coded(g, name, data_type, codec, filters, compressors)
        type(zarr_group), intent(in) :: g  !! the group
        character(len=*), intent(in) :: name  !! array name
        character(len=*), intent(in) :: data_type  !! v3 data type name
        character(len=*), intent(in) :: codec  !! the compressor zarr-python should find (attribute `codec`)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors
        type(zarr_array) :: a
        type(zarr_metadata) :: md
        integer(int8), allocatable :: buf(:)
        character(len=:), allocatable :: msg
        integer(int64) :: k
        integer :: stat, isz

        call g%create_array(name, a, data_type, [13, 11, 5], [6, 4, 3], stat, msg, &
                            filters=filters, compressors=compressors)
        call ok(stat, msg, 'create codecs/' // name)
        call a%set_attribute('codec', codec, stat, msg)
        md = a%metadata()
        isz = md%dtype%item_size
        allocate(buf(13 * 11 * 5 * isz))
        do k = 1, 13 * 11 * 5
            buf((k - 1) * isz + 1 : k * isz) = element(data_type, k)
        end do
        call a%write_bytes([0_int64, 0_int64, 0_int64], [5_int64, 11_int64, 13_int64], buf, stat, msg)
        call ok(stat, msg, 'write codecs/' // name)
    end subroutine coded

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
