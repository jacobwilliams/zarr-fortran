!> Phase 0 smoke test: the dependencies build and work on this platform, and
!> the committed fixtures arrive byte for byte (no line-ending conversion).
program test_skeleton
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64
    use zarr, only: ZARR_FORTRAN_VERSION
    use zarr_assert
    use json_module, only: json_file, json_IK
    use zip_errors, only: zip_error, ZIP_OK
    use zip_stream, only: memory_source, memory_sink
    use zip_zstd_encode, only: zstd_compress
    use zip_zstd_decode, only: zstd_decompress
    implicit none

    character(len=*), parameter :: fixture = 'test/data/v3/int32_uncompressed.zarr'

    call assert_equal(ZARR_FORTRAN_VERSION, '0.1.0', 'version')
    call assert_equal(storage_size(0_json_IK), 64, 'json-fortran built with 64-bit integers')
    call test_metadata()
    call test_chunk_bytes()
    call test_zstd_round_trip()
    call assert_summary()

contains

    !> zarr.json of the fixture, through json-fortran.
    subroutine test_metadata()
        type(json_file) :: f
        integer(json_IK), allocatable :: shape(:), chunks(:)
        integer(json_IK) :: zarr_format
        character(len=:), allocatable :: data_type, node_type
        logical :: found

        call f%load(fixture // '/zarr.json')
        call check(.not. f%failed(), 'zarr.json parses')
        call f%get('zarr_format', zarr_format, found)
        call check(found .and. zarr_format == 3, 'zarr_format')
        call f%get('node_type', node_type, found)
        call check(found, 'node_type found')
        if (found) call assert_equal(node_type, 'array', 'node_type')
        call f%get('data_type', data_type, found)
        call check(found, 'data_type found')
        if (found) call assert_equal(data_type, 'int32', 'data_type')
        call f%get('shape', shape, found)
        call check(found, 'shape found')
        if (found) call check(all(shape == [5, 7]), 'shape')
        call f%get('chunk_grid.configuration.chunk_shape', chunks, found)
        call check(found, 'chunk_shape found')
        if (found) call check(all(chunks == [2, 3]), 'chunk_shape')
        call f%destroy()
    end subroutine test_metadata

    !> Raw chunks: element i (0-based, C order) holds i + 1; the shape is 5x7 and
    !> chunks are 2x3, so the first chunk is [[1,2,3],[8,9,10]] and the corner
    !> chunk c/2/2 holds element (4,6) = 35 followed by fill-value padding.
    subroutine test_chunk_bytes()
        integer(int8), allocatable :: b(:)
        integer(int32), allocatable :: v(:)

        call read_file_bytes(fixture // '/c/0/0', b)
        call assert_equal(size(b), 24, 'c/0/0 size')
        v = little_endian_int32(b)
        call check(all(v == [1, 2, 3, 8, 9, 10]), 'c/0/0 values')

        call read_file_bytes(fixture // '/c/2/2', b)
        call assert_equal(size(b), 24, 'edge chunk stored full size')
        v = little_endian_int32(b)
        call check(all(v == [35, 0, 0, 0, 0, 0]), 'c/2/2 values and padding')
    end subroutine test_chunk_bytes

    !> Zstandard (zarr-python's default codec) through zip-fortran, in memory.
    subroutine test_zstd_round_trip()
        type(memory_source) :: src
        type(memory_sink) :: packed, unpacked
        type(zip_error) :: err
        integer(int8), allocatable :: data(:)
        integer :: i

        allocate(data(10000))
        do i = 1, size(data)
            data(i) = int(mod(i, 7), int8)
        end do

        src%data = data
        call zstd_compress(src, packed, 3, err)
        call check(err%code == ZIP_OK, 'zstd compress')
        call check(packed%n > 0 .and. packed%n < size(data), 'zstd output is smaller')

        src = memory_source()
        src%data = packed%data(1:packed%n)
        call zstd_decompress(src, unpacked, err)
        call check(err%code == ZIP_OK, 'zstd decompress')
        call assert_equal(unpacked%n, size(data, kind=int64), 'zstd size')
        if (unpacked%n == size(data)) call assert_equal(unpacked%data(1:unpacked%n), data, 'zstd round trip')
    end subroutine test_zstd_round_trip

    !> An int32 from four little-endian bytes.
    pure function little_endian_int32(b) result(v)
        integer(int8), intent(in) :: b(:)  !! four bytes, little-endian
        integer(int32), allocatable :: v(:)
        integer :: i, k
        allocate(v(size(b) / 4))
        do i = 1, size(v)
            v(i) = 0
            do k = 3, 0, -1
                v(i) = ior(ishft(v(i), 8), iand(int(b(4*(i-1) + k + 1), int32), 255_int32))
            end do
        end do
    end function little_endian_int32

end program test_skeleton
