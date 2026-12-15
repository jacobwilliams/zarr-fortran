!> The `zstd` codec (v3 and v2), with zip-fortran's Zstandard encoder and
!> decoder. Decoding takes any frames, with or without a content size or
!> checksum, one after the other.
module zarr_codec_zstd
    use zarr_kinds
    use zarr_meta, only: zarr_codec_spec
    use zarr_codec_base
    use zarr_zip_io
    use zip_errors, only: zip_error
    use zip_stream, only: memory_sink
    use zip_zstd_encode, only: zstd_compress
    use zip_zstd_decode, only: zstd_decompress
    implicit none
    private

    public :: zarr_zstd_compress, zarr_zstd_decompress, zarr_zstd_level

    !> Highest level of zip-fortran's encoder; libzstd goes to 22.
    integer, parameter :: MAX_LEVEL = 19

    !> The codec.
    type, extends(zarr_codec), public :: zarr_zstd_codec
        integer :: level = 0          !! as in the metadata: 0 is the default (3); negative is fast
        logical :: checksum = .false. !! write a content checksum
    contains
        procedure :: configure => zstd_configure
        procedure :: encode => zstd_encode
        procedure :: decode => zstd_decode
        procedure :: to_spec => zstd_to_spec
    end type zarr_zstd_codec

contains

    !> The encoder level for a level as libzstd reads it: 0 is the default
    !> (3), negative levels (libzstd's fast modes) become 1, and levels past
    !> zip-fortran's highest become its highest.
    pure integer function zarr_zstd_level(level)
        integer, intent(in) :: level  !! the level in the metadata
        if (level == 0) then
            zarr_zstd_level = 3
        else
            zarr_zstd_level = min(max(level, 1), MAX_LEVEL)
        end if
    end function zarr_zstd_level

    !> One Zstandard frame of `input`, with its content size.
    subroutine zarr_zstd_compress(input, level, checksum, output, stat, errmsg)
        integer(int8), intent(in), target :: input(:)  !! the data
        integer, intent(in) :: level  !! level as libzstd reads it (see `zarr_zstd_level`)
        logical, intent(in) :: checksum  !! add the content checksum
        integer(int8), allocatable, intent(out) :: output(:)  !! the frame
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_array_source) :: src
        type(memory_sink) :: sink
        type(zip_error) :: err
        src%data => input
        call zarr_make_room(sink, size(input, kind=int64) + size(input, kind=int64) / 128 + 64, .false.)
        call zstd_compress(src, sink, zarr_zstd_level(level), err, content_size=size(input, kind=int64), &
                           checksum=checksum)
        if (.not. err%ok()) then
            call zarr_fail(stat, errmsg, zarr_zip_status(err), err%message)
            return
        end if
        call zarr_take_output(sink, output)
        stat = ZARR_OK
    end subroutine zarr_zstd_compress

    !> Decompress Zstandard frames.
    subroutine zarr_zstd_decompress(input, output, stat, errmsg, expected)
        integer(int8), intent(in), target :: input(:)  !! the frames
        integer(int8), allocatable, intent(out) :: output(:)  !! the data
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: expected  !! size of the data, if known (ignored if negative)
        type(zarr_array_source) :: src
        type(memory_sink) :: sink
        type(zip_error) :: err
        if (size(input) == 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_CORRUPT, 'empty zstd data')
            return
        end if
        src%data => input
        if (present(expected)) then
            if (expected >= 0) call zarr_make_room(sink, expected, .true.)
        end if
        call zstd_decompress(src, sink, err)
        if (.not. err%ok()) then
            call zarr_fail(stat, errmsg, zarr_zip_status(err), err%message)
            return
        end if
        call zarr_take_output(sink, output)
        stat = ZARR_OK
    end subroutine zarr_zstd_decompress

    !> Read `level` (default 0) and `checksum` (default false).
    subroutine zstd_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_zstd_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: v
        call zarr_ignore(repr, zarr_format)
        self%kind = ZARR_CODEC_BYTES_BYTES
        call cfg%get_int('level', v, stat, errmsg, 0_int64)
        if (stat /= ZARR_OK) return
        if (abs(v) > 1000000) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'level out of range')
            return
        end if
        self%level = int(v)
        call cfg%get_logical('checksum', self%checksum, stat, errmsg, .false.)
    end subroutine zstd_configure

    !> Compress into one frame.
    subroutine zstd_encode(self, input, output, stat, errmsg)
        class(zarr_zstd_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_zstd_compress(input, self%level, self%checksum, output, stat, errmsg)
    end subroutine zstd_encode

    !> Decompress.
    subroutine zstd_decode(self, input, output, stat, errmsg)
        class(zarr_zstd_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: msg
        integer :: code
        call zarr_zstd_decompress(input, output, code, msg, self%max_decoded)
        stat = code
        if (code /= ZARR_OK) call zarr_codec_fail(self%name, stat, errmsg, code, msg)
    end subroutine zstd_decode

    !> `{"level": L, "checksum": C}`, under `name` (v3) or `id` (v2).
    subroutine zstd_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_zstd_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(zarr_format, present(errmsg))
        spec%name = 'zstd'
        spec%configuration = '{"level": ' // zarr_itoa(int(self%level, int64)) // ', "checksum": ' // &
            trim(merge('true ', 'false', self%checksum)) // '}'
        stat = ZARR_OK
    end subroutine zstd_to_spec

end module zarr_codec_zstd
