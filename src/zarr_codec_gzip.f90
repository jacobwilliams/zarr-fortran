!> DEFLATE-based codecs: `gzip` (v3 and v2) and `zlib` (v2, and v3 as
!> `numcodecs.zlib`). The DEFLATE streams themselves come from zip-fortran;
!> this module adds the gzip (RFC 1952) and zlib (RFC 1950) framing and their
!> CRC-32 and Adler-32 checks.
module zarr_codec_gzip
    use zarr_kinds
    use zarr_meta, only: zarr_codec_spec
    use zarr_codec_base
    use zip_errors, only: zip_error, ZIP_ERR_CRC, ZIP_ERR_ARGUMENT
    use zip_codecs, only: deflate_bytes, inflate_bytes
    use zip_crc32, only: crc32_update
    implicit none
    private

    public :: zarr_deflate, zarr_inflate, zarr_zlib_compress, zarr_zlib_decompress, zarr_zip_status

    !> gzip: a gzip member (header, DEFLATE stream, CRC-32 and size).
    type, extends(zarr_codec), public :: zarr_gzip_codec
        integer :: level = 5   !! 0 (stored) .. 9 (smallest)
    contains
        procedure :: configure => gzip_configure
        procedure :: encode => gzip_encode
        procedure :: decode => gzip_decode
        procedure :: to_spec => gzip_to_spec
    end type zarr_gzip_codec

    !> zlib: a zlib stream (2-byte header, DEFLATE stream, Adler-32).
    type, extends(zarr_codec), public :: zarr_zlib_codec
        integer :: level = 1   !! 0 (stored) .. 9 (smallest)
    contains
        procedure :: configure => zlib_configure
        procedure :: encode => zlib_encode
        procedure :: decode => zlib_decode
        procedure :: to_spec => zlib_to_spec
    end type zarr_zlib_codec

    integer(int64), parameter :: MASK32 = int(z'FFFFFFFF', int64)

contains

    ! -------------------------------------------------------------------------
    ! DEFLATE and zlib streams
    ! -------------------------------------------------------------------------

    !> The status for a zip-fortran error: a checksum, an argument, or corrupt data.
    integer function zarr_zip_status(err)
        type(zip_error), intent(in) :: err  !! the error
        select case (err%code)
        case (ZIP_ERR_CRC);      zarr_zip_status = ZARR_ERR_CHECKSUM
        case (ZIP_ERR_ARGUMENT); zarr_zip_status = ZARR_ERR_ARGUMENT
        case default;            zarr_zip_status = ZARR_ERR_CORRUPT
        end select
    end function zarr_zip_status

    !> A raw DEFLATE stream of `input`.
    subroutine zarr_deflate(input, level, output, stat, errmsg)
        integer(int8), intent(in), target :: input(:)  !! the data
        integer, intent(in) :: level  !! 0 (stored) .. 9 (smallest)
        integer(int8), allocatable, intent(out) :: output(:)  !! the stream
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zip_error) :: err
        call deflate_bytes(input, output, level, err)
        call zip_outcome(err, stat, errmsg)
    end subroutine zarr_deflate

    !> Decompress a raw DEFLATE stream.
    subroutine zarr_inflate(input, output, stat, errmsg, expected)
        integer(int8), intent(in), target :: input(:)  !! the stream
        integer(int8), allocatable, intent(out) :: output(:)  !! the data
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: expected  !! size of the data, if known (ignored if negative)
        type(zip_error) :: err
        logical :: known
        known = present(expected)
        if (known) known = expected >= 0
        if (known) then
            call inflate_bytes(input, output, err, expected)
        else
            call inflate_bytes(input, output, err)
        end if
        call zip_outcome(err, stat, errmsg)
    end subroutine zarr_inflate

    !> `stat` (and `errmsg`) for the outcome of a zip-fortran coder.
    subroutine zip_outcome(err, stat, errmsg)
        type(zip_error), intent(in) :: err  !! the coder's status
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (.not. err%ok()) call zarr_fail(stat, errmsg, zarr_zip_status(err), err%message)
    end subroutine zip_outcome

    !> Adler-32 of `data`.
    pure function adler32(data) result(a32)
        integer(int8), intent(in) :: data(:)  !! the data
        integer(int64) :: a32
        integer(int64) :: a, b
        integer :: i, j, n
        a = 1
        b = 0
        n = size(data)
        i = 1
        do while (i <= n)
            ! 5552 bytes keep the sums within 32 bits before the reduction.
            do j = i, min(n, i + 5551)
                a = a + iand(int(data(j), int64), 255_int64)
                b = b + a
            end do
            a = modulo(a, 65521_int64)
            b = modulo(b, 65521_int64)
            i = i + 5552
        end do
        a32 = ior(shiftl(b, 16), a)
    end function adler32

    !> A zlib stream of `input`.
    subroutine zarr_zlib_compress(input, level, output, stat, errmsg)
        integer(int8), intent(in) :: input(:)  !! the data
        integer, intent(in) :: level  !! 0 (stored) .. 9 (smallest)
        integer(int8), allocatable, intent(out) :: output(:)  !! the stream
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: body(:)
        integer(int64) :: flg
        call zarr_deflate(input, level, body, stat, errmsg)
        if (stat /= ZARR_OK) return
        ! CMF 0x78: DEFLATE with a 32 KiB window. FLEVEL (informative) then
        ! FCHECK, which makes CMF*256 + FLG a multiple of 31.
        select case (level)
        case (0:1); flg = 0
        case (2:5); flg = 1
        case (6);   flg = 2
        case default; flg = 3
        end select
        flg = shiftl(flg, 6)
        flg = flg + modulo(31 - modulo(120_int64 * 256 + flg, 31_int64), 31_int64)
        output = [120_int8, zarr_put_le(flg, 1), body, zarr_put_be(adler32(input), 4)]
    end subroutine zarr_zlib_compress

    !> Decompress a zlib stream, checking its header and Adler-32.
    subroutine zarr_zlib_decompress(input, output, stat, errmsg, expected)
        integer(int8), intent(in) :: input(:)  !! the stream
        integer(int8), allocatable, intent(out) :: output(:)  !! the data
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: expected  !! size of the data, if known (ignored if negative)
        integer :: n, cmf, flg
        n = size(input)
        if (n < 6) then
            call zarr_fail(stat, errmsg, ZARR_ERR_CORRUPT, 'zlib stream too short')
            return
        end if
        cmf = zarr_ubyte(input(1))
        flg = zarr_ubyte(input(2))
        if (iand(cmf, 15) /= 8 .or. shiftr(cmf, 4) > 7 .or. modulo(cmf * 256 + flg, 31) /= 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_CORRUPT, 'not a zlib stream')
            return
        end if
        if (btest(flg, 5)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'zlib stream with a preset dictionary')
            return
        end if
        call zarr_inflate(input(3:n - 4), output, stat, errmsg, expected)
        if (stat /= ZARR_OK) return
        if (adler32(output) /= zarr_get_be(input, n - 3, 4)) &
            call zarr_fail(stat, errmsg, ZARR_ERR_CHECKSUM, 'zlib stream: Adler-32 mismatch')
    end subroutine zarr_zlib_decompress

    !> The compression level from the configuration, checked to be 0..9.
    subroutine get_level(self, cfg, default, level, stat, errmsg)
        class(zarr_codec), intent(in) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        integer, intent(in) :: default  !! level when the configuration has none
        integer, intent(out) :: level  !! the level
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: v
        call cfg%get_int('level', v, stat, errmsg, int(default, int64))
        level = default
        if (stat /= ZARR_OK) return
        if (v < 0 .or. v > 9) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'level must be 0..9')
            return
        end if
        level = int(v)
    end subroutine get_level

    ! -------------------------------------------------------------------------
    ! gzip
    ! -------------------------------------------------------------------------

    !> Read `level` (default 5 in v3, as zarr-python; 1 in v2, as numcodecs).
    subroutine gzip_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_gzip_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(repr)
        self%kind = ZARR_CODEC_BYTES_BYTES
        call get_level(self, cfg, merge(5, 1, zarr_format == 3), self%level, stat, errmsg)
    end subroutine gzip_configure

    !> Compress into one gzip member.
    subroutine gzip_encode(self, input, output, stat, errmsg)
        class(zarr_gzip_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: body(:)
        integer(int8), parameter :: header(10) = int([31, -117, 8, 0, 0, 0, 0, 0, 0, -1], int8)  ! OS 255: unknown
        call zarr_deflate(input, self%level, body, stat, errmsg)
        if (stat /= ZARR_OK) return
        output = [header, body, zarr_put_le(crc32_update(0_int64, input), 4), &
                  zarr_put_le(iand(size(input, kind=int64), MASK32), 4)]
    end subroutine gzip_encode

    !> Decompress a gzip member, checking its CRC-32 and size.
    subroutine gzip_decode(self, input, output, stat, errmsg)
        class(zarr_gzip_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: n, p, flg
        n = size(input)
        if (n < 18) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'data too short for a gzip member')
            return
        end if
        if (zarr_ubyte(input(1)) /= 31 .or. zarr_ubyte(input(2)) /= 139 .or. zarr_ubyte(input(3)) /= 8) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'not a gzip member')
            return
        end if
        flg = zarr_ubyte(input(4))
        if (iand(flg, 224) /= 0) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'reserved gzip flags set')
            return
        end if
        p = 11
        if (btest(flg, 2)) p = p + 2 + int(zarr_get_le(input, min(p, n - 1), 2))   ! FEXTRA
        if (btest(flg, 3)) call skip_string()                                          ! FNAME
        if (btest(flg, 4)) call skip_string()                                          ! FCOMMENT
        if (btest(flg, 1)) p = p + 2                                                   ! FHCRC
        if (p > n - 8) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'gzip header runs past the data')
            return
        end if
        call zarr_inflate(input(p:n - 8), output, stat, errmsg, self%max_decoded)
        if (stat /= ZARR_OK) return
        if (crc32_update(0_int64, output) /= zarr_get_le(input, n - 7, 4)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CHECKSUM, 'CRC-32 mismatch')
        else if (iand(size(output, kind=int64), MASK32) /= zarr_get_le(input, n - 3, 4)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'size in the gzip trailer differs')
        end if

    contains

        !> Move past a zero-terminated string of the header.
        subroutine skip_string()
            do while (p <= n)
                p = p + 1
                if (input(p - 1) == 0) exit
            end do
        end subroutine skip_string

    end subroutine gzip_decode

    !> v3 `{"name": "gzip", "configuration": {"level": L}}`; v2 `{"id": "gzip", "level": L}`.
    subroutine gzip_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_gzip_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(zarr_format, present(errmsg))
        spec%name = 'gzip'
        spec%configuration = '{"level": ' // zarr_itoa(int(self%level, int64)) // '}'
        stat = ZARR_OK
    end subroutine gzip_to_spec

    ! -------------------------------------------------------------------------
    ! zlib
    ! -------------------------------------------------------------------------

    !> Read `level` (default 1, as numcodecs).
    subroutine zlib_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_zlib_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(repr, zarr_format)
        self%kind = ZARR_CODEC_BYTES_BYTES
        call get_level(self, cfg, 1, self%level, stat, errmsg)
    end subroutine zlib_configure

    !> Compress into a zlib stream.
    subroutine zlib_encode(self, input, output, stat, errmsg)
        class(zarr_zlib_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_zlib_compress(input, self%level, output, stat, errmsg)
    end subroutine zlib_encode

    !> Decompress a zlib stream.
    subroutine zlib_decode(self, input, output, stat, errmsg)
        class(zarr_zlib_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: msg
        integer :: code
        call zarr_zlib_decompress(input, output, code, msg, self%max_decoded)
        stat = code
        if (code /= ZARR_OK) call zarr_codec_fail(self%name, stat, errmsg, code, msg)
    end subroutine zlib_decode

    !> v2 `{"id": "zlib", "level": L}`; v3 `{"name": "numcodecs.zlib", ...}`.
    subroutine zlib_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_zlib_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        spec%name = merge('zlib          ', 'numcodecs.zlib', zarr_format == 2)
        spec%name = trim(spec%name)
        spec%configuration = '{"level": ' // zarr_itoa(int(self%level, int64)) // '}'
        stat = ZARR_OK
    end subroutine zlib_to_spec

end module zarr_codec_gzip
