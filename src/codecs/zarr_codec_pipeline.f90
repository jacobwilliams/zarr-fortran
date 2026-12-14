!> Codec pipelines: the codecs of an array, built from its metadata, that
!> encode and decode its chunks; the registry of codecs by name; and the
!> functions users call to choose codecs for new arrays.
!>
!> Zarr v2 metadata is mapped onto the same pipeline as v3: a `transpose`
!> for `"order": "F"`, a `bytes` codec with the data type's byte order, the
!> `filters`, then the `compressor`.
module zarr_codec_pipeline
    use zarr_kinds
    use zarr_meta, only: zarr_metadata, zarr_codec_spec
    use zarr_codec_base
    use zarr_codec_bytes
    use zarr_codec_gzip, only: zarr_gzip_codec, zarr_zlib_codec
    use zarr_codec_zstd, only: zarr_zstd_codec
    use zarr_codec_crc32c, only: zarr_crc32c_codec
    use zarr_codec_blosc, only: zarr_blosc_codec
    use zarr_codec_numcodecs, only: zarr_delta_codec, zarr_lz4_codec
    implicit none
    private

    public :: zarr_pipeline_from_metadata, zarr_set_array_codecs, zarr_make_codec
    public :: zarr_zstd, zarr_gzip, zarr_zlib, zarr_blosc, zarr_crc32c, zarr_transpose, zarr_delta, zarr_lz4, &
        zarr_no_codecs

    !> One codec of a pipeline.
    type :: codec_box
        class(zarr_codec), allocatable :: c
    end type codec_box

    !> The codecs of an array, in encoding order.
    type, public :: zarr_pipeline
        private
        type(codec_box), allocatable :: codecs(:)
        integer(int64) :: chunk_bytes = 0   !! size of a decoded chunk
    contains
        !> Encode a chunk (native byte order, C order over the chunk shape).
        procedure :: encode => pipeline_encode
        !> Decode a chunk, checking that it has the chunk's size.
        procedure :: decode => pipeline_decode
    end type zarr_pipeline

contains

    ! -------------------------------------------------------------------------
    ! codecs for users
    ! -------------------------------------------------------------------------

    !> Zstandard (`zstd`), as zarr-python uses by default. `level` 0 (the
    !> default) means libzstd's default level, 3; negative levels count as 1
    !> and levels above 19 as 19 when this library compresses.
    pure function zarr_zstd(level, checksum) result(spec)
        integer, intent(in), optional :: level  !! compression level (default 0)
        logical, intent(in), optional :: checksum  !! add a content checksum to every frame (default false)
        type(zarr_codec_spec) :: spec
        integer :: l
        logical :: c
        l = 0
        if (present(level)) l = level
        c = .false.
        if (present(checksum)) c = checksum
        spec%name = 'zstd'
        spec%configuration = '{"level": ' // zarr_itoa(int(l, int64)) // ', "checksum": ' // &
            trim(merge('true ', 'false', c)) // '}'
    end function zarr_zstd

    !> gzip, level 0 (stored) to 9 (smallest; default 5).
    pure function zarr_gzip(level) result(spec)
        integer, intent(in), optional :: level  !! compression level (default 5)
        type(zarr_codec_spec) :: spec
        integer :: l
        l = 5
        if (present(level)) l = level
        spec%name = 'gzip'
        spec%configuration = '{"level": ' // zarr_itoa(int(l, int64)) // '}'
    end function zarr_gzip

    !> zlib, level 0 to 9 (default 1). A v2 compressor; in v3 it is written
    !> as `numcodecs.zlib`.
    pure function zarr_zlib(level) result(spec)
        integer, intent(in), optional :: level  !! compression level (default 1)
        type(zarr_codec_spec) :: spec
        integer :: l
        l = 1
        if (present(level)) l = level
        spec%name = 'zlib'
        spec%configuration = '{"level": ' // zarr_itoa(int(l, int64)) // '}'
    end function zarr_zlib

    !> Blosc. `cname` is `blosclz`, `lz4`, `lz4hc`, `zlib` or `zstd` (the
    !> default); `clevel` 0 to 9 (default 5); `shuffle` is `noshuffle`,
    !> `shuffle` or `bitshuffle` (default: bit shuffle for 1-byte elements,
    !> byte shuffle otherwise); `typesize` defaults to the element size and
    !> `blocksize` to 0 (automatic).
    pure function zarr_blosc(cname, clevel, shuffle, typesize, blocksize) result(spec)
        character(len=*), intent(in), optional :: cname  !! inner compressor (default `zstd`)
        integer, intent(in), optional :: clevel  !! compression level (default 5)
        character(len=*), intent(in), optional :: shuffle  !! `noshuffle`, `shuffle` or `bitshuffle`
        integer, intent(in), optional :: typesize  !! element size for shuffling (default: the data type's)
        integer, intent(in), optional :: blocksize  !! block size in bytes (default 0: automatic)
        type(zarr_codec_spec) :: spec
        character(len=:), allocatable :: c
        c = '{"cname": "'
        if (present(cname)) then
            c = c // cname // '"'
        else
            c = c // 'zstd"'
        end if
        if (present(clevel)) then
            c = c // ', "clevel": ' // zarr_itoa(int(clevel, int64))
        else
            c = c // ', "clevel": 5'
        end if
        if (present(shuffle)) c = c // ', "shuffle": "' // shuffle // '"'
        if (present(typesize)) c = c // ', "typesize": ' // zarr_itoa(int(typesize, int64))
        if (present(blocksize)) then
            c = c // ', "blocksize": ' // zarr_itoa(int(blocksize, int64))
        else
            c = c // ', "blocksize": 0'
        end if
        spec%name = 'blosc'
        spec%configuration = c // '}'
    end function zarr_blosc

    !> CRC-32C checksum of every chunk (v3 only; put it after a compressor).
    pure function zarr_crc32c() result(spec)
        type(zarr_codec_spec) :: spec
        spec%name = 'crc32c'
    end function zarr_crc32c

    !> Transpose (v3 filter). `order` is a permutation of the dimensions in
    !> Zarr's order (the reverse of Fortran's), 0-based, as written in the
    !> metadata: dimension `k` of the stored chunk is dimension `order(k)` of
    !> the array. `[r-1, ..., 1, 0]` stores chunks in Fortran order.
    pure function zarr_transpose(order) result(spec)
        integer, intent(in) :: order(:)  !! the permutation, Zarr order, 0-based
        type(zarr_codec_spec) :: spec
        integer :: k
        spec%name = 'transpose'
        spec%configuration = '{"order": ['
        do k = 1, size(order)
            if (k > 1) spec%configuration = spec%configuration // ', '
            spec%configuration = spec%configuration // zarr_itoa(int(order(k), int64))
        end do
        spec%configuration = spec%configuration // ']}'
    end function zarr_transpose

    !> Delta (v2 filter) over the array's data type.
    pure function zarr_delta() result(spec)
        type(zarr_codec_spec) :: spec
        spec%name = 'delta'
    end function zarr_delta

    !> numcodecs' LZ4 (a v2 compressor; `numcodecs.lz4` in v3).
    pure function zarr_lz4(acceleration) result(spec)
        integer, intent(in), optional :: acceleration  !! 1 (default) for the best compression; higher is faster
        type(zarr_codec_spec) :: spec
        integer :: a
        a = 1
        if (present(acceleration)) a = acceleration
        spec%name = 'lz4'
        spec%configuration = '{"acceleration": ' // zarr_itoa(int(a, int64)) // '}'
    end function zarr_lz4

    !> No codecs: pass as `compressors` for uncompressed chunks.
    pure function zarr_no_codecs() result(specs)
        type(zarr_codec_spec), allocatable :: specs(:)
        allocate(specs(0))
    end function zarr_no_codecs

    ! -------------------------------------------------------------------------
    ! the registry
    ! -------------------------------------------------------------------------

    !> The codec named in `spec`, configured for chunks `repr` (changed by
    !> array→array codecs to what they produce). This is the registry: every
    !> codec the library knows, by its v3 name or v2 `id`.
    subroutine zarr_make_codec(spec, zarr_format, repr, codec, stat, errmsg)
        type(zarr_codec_spec), intent(in) :: spec  !! name and configuration
        integer, intent(in) :: zarr_format  !! format of the metadata (2 or 3)
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        class(zarr_codec), allocatable, intent(out) :: codec  !! the codec
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_codec_config) :: cfg

        select case (spec%name)
        case ('bytes');                   allocate(zarr_bytes_codec :: codec)
        case ('transpose');               allocate(zarr_transpose_codec :: codec)
        case ('gzip');                    allocate(zarr_gzip_codec :: codec)
        case ('zlib', 'numcodecs.zlib');  allocate(zarr_zlib_codec :: codec)
        case ('zstd');                    allocate(zarr_zstd_codec :: codec)
        case ('blosc');                   allocate(zarr_blosc_codec :: codec)
        case ('crc32c');                  allocate(zarr_crc32c_codec :: codec)
        case ('delta');                   allocate(zarr_delta_codec :: codec)
        case ('lz4', 'numcodecs.lz4');    allocate(zarr_lz4_codec :: codec)
        case ('sharding_indexed')
            call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'codec "sharding_indexed" is not supported yet')
            return
        case default
            call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'codec "' // spec%name // '" is not supported')
            return
        end select
        codec%name = spec%name
        if (allocated(spec%configuration)) then
            call cfg%init(spec%name, stat, errmsg, spec%configuration)
        else
            call cfg%init(spec%name, stat, errmsg)
        end if
        if (stat == ZARR_OK) call codec%configure(cfg, repr, zarr_format, stat, errmsg)
        call cfg%destroy()
    end subroutine zarr_make_codec

    !> Add `codec` to the end of `list`.
    subroutine append(list, codec)
        type(codec_box), allocatable, intent(inout) :: list(:)  !! the codecs
        class(zarr_codec), intent(in) :: codec  !! the codec to add
        type(codec_box), allocatable :: tmp(:)
        integer :: n, k
        n = 0
        if (allocated(list)) n = size(list)
        allocate(tmp(n + 1))
        do k = 1, n
            call move_alloc(list(k)%c, tmp(k)%c)
        end do
        allocate(tmp(n + 1)%c, source=codec)
        call move_alloc(tmp, list)
    end subroutine append

    ! -------------------------------------------------------------------------
    ! pipelines
    ! -------------------------------------------------------------------------

    !> The pipeline of an array from its metadata.
    subroutine zarr_pipeline_from_metadata(md, pipeline, stat, errmsg)
        type(zarr_metadata), intent(in) :: md  !! the array's metadata
        type(zarr_pipeline), intent(out) :: pipeline  !! its pipeline
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        type(zarr_bytes_codec) :: bytes
        type(zarr_transpose_codec) :: transpose
        integer :: k, r
        logical :: seen_bytes, first

        repr%shape = md%chunks
        repr%dtype = md%dtype
        pipeline%chunk_bytes = product(md%chunks) * md%dtype%item_size
        allocate(pipeline%codecs(0))
        stat = ZARR_OK

        if (md%zarr_format == 3) then
            ! Array→array codecs, one array→bytes codec, then bytes→bytes codecs.
            seen_bytes = .false.
            first = .true.
            do k = 1, size(md%codecs)
                call zarr_make_codec(md%codecs(k), 3, repr, codec, stat, errmsg)
                if (stat /= ZARR_OK) return
                select case (codec%kind)
                case (ZARR_CODEC_ARRAY_ARRAY)
                    if (seen_bytes) then
                        call out_of_place('array→array', 'after the array→bytes codec')
                        return
                    end if
                case (ZARR_CODEC_ARRAY_BYTES)
                    if (seen_bytes) then
                        call out_of_place('array→bytes', 'after another one')
                        return
                    end if
                    seen_bytes = .true.
                case default
                    if (.not. seen_bytes) then
                        call out_of_place('bytes→bytes', 'before the array→bytes codec')
                        return
                    end if
                    if (first) codec%max_decoded = pipeline%chunk_bytes
                    first = .false.
                end select
                call append(pipeline%codecs, codec)
            end do
            if (.not. seen_bytes) &
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'codecs: no array→bytes codec (such as "bytes")')
        else
            r = size(md%shape)
            if (md%order == 'F' .and. r > 1) then
                call zarr_transpose_codec_init(transpose, repr, [(k, k = r - 1, 0, -1)])
                call append(pipeline%codecs, transpose)
            end if
            call zarr_bytes_codec_init(bytes, repr, md%dtype%endian)
            call append(pipeline%codecs, bytes)
            first = .true.
            if (allocated(md%filters)) then
                do k = 1, size(md%filters)
                    call add_v2(md%filters(k))
                    if (stat /= ZARR_OK) return
                end do
            end if
            if (allocated(md%compressor)) call add_v2(md%compressor)
        end if

    contains

        !> Fail: a codec of kind `what` is out of place.
        subroutine out_of_place(what, where)
            character(len=*), intent(in) :: what  !! the kind of codec
            character(len=*), intent(in) :: where  !! where it is
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'codecs: ' // what // ' codec "' // codec%name // &
                '" ' // where)
        end subroutine out_of_place

        !> Add a v2 filter or compressor.
        subroutine add_v2(spec)
            type(zarr_codec_spec), intent(in) :: spec  !! the codec
            call zarr_make_codec(spec, 2, repr, codec, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (codec%kind /= ZARR_CODEC_BYTES_BYTES) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, '"' // codec%name // '" cannot be a v2 filter or compressor')
                return
            end if
            if (first) codec%max_decoded = pipeline%chunk_bytes
            first = .false.
            call append(pipeline%codecs, codec)
        end subroutine add_v2

    end subroutine zarr_pipeline_from_metadata

    !> Encode a chunk.
    subroutine pipeline_encode(self, chunk, encoded, stat, errmsg)
        class(zarr_pipeline), intent(in) :: self  !! the pipeline
        integer(int8), intent(in) :: chunk(:)  !! the chunk: native byte order, C order
        integer(int8), allocatable, intent(out) :: encoded(:)  !! what is stored
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: next(:)
        integer :: k
        encoded = chunk
        stat = ZARR_OK
        do k = 1, size(self%codecs)
            call self%codecs(k)%c%encode(encoded, next, stat, errmsg)
            if (stat /= ZARR_OK) return
            call move_alloc(next, encoded)
        end do
    end subroutine pipeline_encode

    !> Decode a chunk.
    subroutine pipeline_decode(self, encoded, chunk, stat, errmsg)
        class(zarr_pipeline), intent(in) :: self  !! the pipeline
        integer(int8), intent(in) :: encoded(:)  !! what is stored
        integer(int8), allocatable, intent(out) :: chunk(:)  !! the chunk: native byte order, C order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: next(:)
        integer :: k
        chunk = encoded
        stat = ZARR_OK
        do k = size(self%codecs), 1, -1
            call self%codecs(k)%c%decode(chunk, next, stat, errmsg)
            if (stat /= ZARR_OK) return
            call move_alloc(next, chunk)
        end do
        if (size(chunk, kind=int64) /= self%chunk_bytes) &
            call zarr_fail(stat, errmsg, ZARR_ERR_CORRUPT, 'decoded chunk has ' // &
                zarr_itoa(size(chunk, kind=int64)) // ' bytes instead of ' // zarr_itoa(self%chunk_bytes))
    end subroutine pipeline_decode

    ! -------------------------------------------------------------------------
    ! new arrays
    ! -------------------------------------------------------------------------

    !> Set the codecs of new array metadata `md` (shape, chunks and data
    !> type already set): v3 `codecs` = `filters`, `bytes` (little-endian),
    !> `compressors`; v2 `filters` and `compressor` (at most one). Without
    !> `compressors`, chunks are compressed with `zstd` at its default level,
    !> as zarr-python does. Each codec is written as it is in the metadata
    !> zarr-python writes, with every setting.
    subroutine zarr_set_array_codecs(md, stat, errmsg, filters, compressors)
        type(zarr_metadata), intent(inout) :: md  !! the metadata
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! v3: array→array codecs; v2: numcodecs filters
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! bytes→bytes codecs (v2: at most one)
        type(zarr_codec_spec), allocatable :: comp(:), filt(:), out(:)
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        type(zarr_codec_spec) :: bytes
        integer :: fmt, k, n

        fmt = md%zarr_format
        if (present(compressors)) then
            comp = compressors
        else
            comp = [zarr_zstd()]
        end if
        if (present(filters)) then
            filt = filters
        else
            allocate(filt(0))
        end if
        if (fmt == 2 .and. size(comp) > 1) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'a v2 array has at most one compressor')
            return
        end if
        repr%shape = md%chunks
        repr%dtype = md%dtype

        allocate(out(size(filt) + size(comp) + 1))
        n = 0
        do k = 1, size(filt)
            call add(filt(k), merge(ZARR_CODEC_ARRAY_ARRAY, ZARR_CODEC_BYTES_BYTES, fmt == 3), 'filter')
            if (stat /= ZARR_OK) return
        end do
        if (fmt == 3) then
            bytes%name = 'bytes'
            bytes%configuration = '{"endian": "little"}'
            call add(bytes, ZARR_CODEC_ARRAY_BYTES, 'serializer')
            if (stat /= ZARR_OK) return
            ! zarr-python leaves out the byte order of 1-byte types.
            if (md%dtype%component_size() == 1 .and. allocated(out(n)%configuration)) &
                deallocate(out(n)%configuration)
        end if
        do k = 1, size(comp)
            call add(comp(k), ZARR_CODEC_BYTES_BYTES, 'compressor')
            if (stat /= ZARR_OK) return
        end do

        if (fmt == 3) then
            md%codecs = out(1:n)
        else
            if (allocated(md%filters)) deallocate(md%filters)
            if (allocated(md%compressor)) deallocate(md%compressor)
            if (size(filt) > 0) md%filters = out(1:size(filt))
            if (size(comp) > 0) then
                allocate(md%compressor)
                md%compressor = out(n)
            end if
        end if
        stat = ZARR_OK

    contains

        !> Check a codec and add its full metadata entry to `out`.
        subroutine add(spec, kind, role)
            type(zarr_codec_spec), intent(in) :: spec  !! the codec as the user gave it
            integer, intent(in) :: kind  !! the kind of codec this place needs
            character(len=*), intent(in) :: role  !! what it is, for messages
            if (.not. allocated(spec%name)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, role // ' without a name')
                return
            end if
            call zarr_make_codec(spec, fmt, repr, codec, stat, errmsg)
            if (stat /= ZARR_OK) then
                if (stat == ZARR_ERR_METADATA) stat = ZARR_ERR_ARGUMENT
                return
            end if
            if (codec%kind /= kind) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, '"' // spec%name // '" cannot be a ' // role)
                return
            end if
            n = n + 1
            call codec%to_spec(fmt, out(n), stat, errmsg)
        end subroutine add

    end subroutine zarr_set_array_codecs

end module zarr_codec_pipeline
