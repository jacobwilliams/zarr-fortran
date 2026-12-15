!> Codec pipelines: the codecs of an array, built from its metadata, that
!> encode and decode its chunks; the registry of codecs by name; and the
!> functions users call to choose codecs for new arrays.
!>
!> Zarr v2 metadata is mapped onto the same pipeline as v3: a `transpose`
!> for `"order": "F"`, a `bytes` codec with the data type's byte order, the
!> `filters`, then the `compressor`. For a v2 `|O` array, its object codec
!> (the first filter, `vlen-utf8` or `vlen-bytes`) takes the place of
!> `bytes`.
!>
!> Strings and bytes of any length (`string`, `variable_length_bytes`) are
!> not byte buffers when decoded: their pipelines encode and decode arrays
!> of `zarr_string` (`encode_strings`, `decode_strings`), and can have no
!> array→array codecs.
!>
!> The `sharding_indexed` codec is declared here, because it holds pipelines
!> of its own (and the registry makes it); its procedures are in the
!> submodule `zarr_codec_sharding`.
module zarr_codec_pipeline
    use zarr_kinds
    use zarr_data_types, only: ZARR_KIND_STRING, zarr_dtype, zarr_dtype_from_name
    use zarr_meta, only: zarr_metadata, zarr_codec_spec, zarr_codec_list_text
    use zarr_codec_base
    use zarr_codec_bytes
    use zarr_codec_gzip, only: zarr_gzip_codec, zarr_zlib_codec
    use zarr_codec_zstd, only: zarr_zstd_codec
    use zarr_codec_crc32c, only: zarr_crc32c_codec
    use zarr_codec_blosc, only: zarr_blosc_codec
    use zarr_codec_numcodecs, only: zarr_delta_codec, zarr_lz4_codec, zarr_byte_shuffle_codec, zarr_packbits_codec, &
        zarr_checksum32_codec
    use zarr_codec_scale, only: zarr_fixedscaleoffset_codec, zarr_quantize_codec, zarr_bitround_codec, zarr_astype_codec
    use zarr_codec_vlen, only: zarr_vlen_codec
    implicit none
    private

    public :: zarr_pipeline_from_metadata, zarr_set_array_codecs, zarr_make_codec, zarr_morton_order
    public :: zarr_zstd, zarr_gzip, zarr_zlib, zarr_blosc, zarr_crc32c, zarr_transpose, zarr_delta, zarr_lz4, &
        zarr_no_codecs
    public :: zarr_fixedscaleoffset, zarr_quantize, zarr_bitround, zarr_astype, zarr_packbits, zarr_byte_shuffle, &
        zarr_crc32, zarr_adler32, zarr_fletcher32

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
        !> The sharding codec, if it is the pipeline's only codec (so shards
        !> can be read and written an inner chunk at a time).
        procedure :: get_sharding => pipeline_get_sharding
        !> Encode a chunk of strings or bytes of any length (C order).
        procedure :: encode_strings => pipeline_encode_strings
        !> Decode a chunk of strings or bytes of any length (C order).
        procedure :: decode_strings => pipeline_decode_strings
    end type zarr_pipeline

    !> `sharding_indexed` (v3): a chunk of the array (a shard) is split into
    !> inner chunks, each encoded with the codecs `codecs`, stored one after
    !> the other with an index of their offsets and sizes at the start or
    !> the end. The index is an array of shape `per_shard` + [2] of `uint64`
    !> encoded with `index_codecs`; an inner chunk that is not stored has
    !> both entries 2⁶⁴−1 and reads as the fill value.
    !>
    !> Inner chunks equal to the fill value are left out, and the stored ones
    !> are laid out in Morton order, as zarr-python does.
    type, extends(zarr_codec), public :: zarr_sharding_codec
        integer(int64), allocatable :: shard_shape(:)   !! shape of a shard (Zarr order)
        integer(int64), allocatable :: inner_chunks(:)  !! shape of an inner chunk (Zarr order)
        integer(int64), allocatable :: per_shard(:)     !! inner chunks per shard in each dimension
        integer(int64) :: n_inner = 0                   !! inner chunks per shard
        integer :: item_size = 0                        !! bytes per element
        integer(int8), allocatable :: fill(:)           !! one element of fill value, native byte order
        integer(int8), allocatable :: inner_fill(:)     !! a whole inner chunk of fill values
        type(zarr_pipeline) :: inner                    !! codecs of the inner chunks
        type(zarr_pipeline) :: index                    !! codecs of the index
        integer(int64) :: index_size = 0                !! bytes of the encoded index
        logical :: index_at_start = .false.             !! the index is at the start (else at the end)
        integer(int64), allocatable :: order(:)         !! inner chunks (0-based, C order) in Morton order
    contains
        procedure :: configure => sharding_configure
        procedure :: encode => sharding_encode
        procedure :: decode => sharding_decode
        procedure :: to_spec => sharding_to_spec
        !> Offsets and sizes from an encoded index (-1 for inner chunks not stored).
        procedure :: decode_index => sharding_decode_index
        !> The encoded inner chunks of a whole shard.
        procedure :: split => sharding_split
        !> A shard from encoded inner chunks.
        procedure :: assemble => sharding_assemble
        !> Position (1-based, C order) of the inner chunk at `coords` in the shard.
        procedure :: inner_position => sharding_inner_position
    end type zarr_sharding_codec

    interface
        !> Read the configuration: `chunk_shape`, `codecs`, `index_codecs`
        !> (default `bytes` + `crc32c`) and `index_location` (default `end`).
        recursive module subroutine sharding_configure(self, cfg, repr, zarr_format, stat, errmsg)
            class(zarr_sharding_codec), intent(inout) :: self  !! the codec
            type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
            type(zarr_chunk_repr), intent(inout) :: repr  !! the shard going in
            integer, intent(in) :: zarr_format  !! format of the metadata (must be 3)
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine sharding_configure

        !> Encode a whole shard (C order over the shard shape).
        recursive module subroutine sharding_encode(self, input, output, stat, errmsg)
            class(zarr_sharding_codec), intent(in) :: self  !! the codec
            integer(int8), intent(in) :: input(:)  !! the shard's elements
            integer(int8), allocatable, intent(out) :: output(:)  !! the encoded shard
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine sharding_encode

        !> Decode a whole shard.
        recursive module subroutine sharding_decode(self, input, output, stat, errmsg)
            class(zarr_sharding_codec), intent(in) :: self  !! the codec
            integer(int8), intent(in) :: input(:)  !! the encoded shard
            integer(int8), allocatable, intent(out) :: output(:)  !! the shard's elements
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine sharding_decode

        !> The codec's metadata entry (v3 only).
        recursive module subroutine sharding_to_spec(self, zarr_format, spec, stat, errmsg)
            class(zarr_sharding_codec), intent(in) :: self  !! the codec
            integer, intent(in) :: zarr_format  !! must be 3
            type(zarr_codec_spec), intent(out) :: spec  !! the entry
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine sharding_to_spec

        !> Offsets and sizes of the inner chunks from the encoded index. Both
        !> are -1 for an inner chunk that is not stored.
        module subroutine sharding_decode_index(self, encoded, offsets, lengths, stat, errmsg)
            class(zarr_sharding_codec), intent(in) :: self  !! the codec
            integer(int8), intent(in) :: encoded(:)  !! the index as stored (`index_size` bytes)
            integer(int64), allocatable, intent(out) :: offsets(:)  !! where each inner chunk starts in the shard, 0-based
            integer(int64), allocatable, intent(out) :: lengths(:)  !! its size in bytes
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine sharding_decode_index

        !> The encoded inner chunks of a whole stored shard, in C order;
        !> unallocated for those not stored.
        module subroutine sharding_split(self, shard, parts, stat, errmsg)
            class(zarr_sharding_codec), intent(in) :: self  !! the codec
            integer(int8), intent(in) :: shard(:)  !! the stored shard
            type(zarr_bytes), allocatable, intent(out) :: parts(:)  !! its encoded inner chunks
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine sharding_split

        !> The stored form of a shard whose encoded inner chunks are `parts`
        !> (C order; unallocated for those left out). `empty` is true if none
        !> is stored, and the shard should then be deleted rather than stored.
        module subroutine sharding_assemble(self, parts, shard, empty, stat, errmsg)
            class(zarr_sharding_codec), intent(in) :: self  !! the codec
            type(zarr_bytes), intent(in) :: parts(:)  !! the encoded inner chunks
            integer(int8), allocatable, intent(out) :: shard(:)  !! the shard to store
            logical, intent(out) :: empty  !! no inner chunk is stored
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine sharding_assemble

        !> Position (1-based, C order) of the inner chunk at `coords`.
        pure module function sharding_inner_position(self, coords) result(k)
            class(zarr_sharding_codec), intent(in) :: self  !! the codec
            integer(int64), intent(in) :: coords(:)  !! inner chunk position in the shard (Zarr order)
            integer(int64) :: k
        end function sharding_inner_position

        !> The positions (0-based, C order) of a grid of this shape in Morton
        !> (Z) order, as zarr-python lays out inner chunks: the bits of the
        !> coordinates interleaved, first dimension first, each dimension with
        !> as many bits as its largest coordinate needs.
        module function zarr_morton_order(shape) result(order)
            integer(int64), intent(in) :: shape(:)  !! grid shape (Zarr order)
            integer(int64), allocatable :: order(:)
        end function zarr_morton_order
    end interface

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

    !> Delta over the array's data type (a v2 filter; `numcodecs.delta` in v3).
    pure function zarr_delta() result(spec)
        type(zarr_codec_spec) :: spec
        spec%name = 'delta'
    end function zarr_delta

    !> numcodecs' fixed scale and offset (a filter): values are stored as
    !> `round((x - offset) * scale)` in the integer or float type `astype`
    !> (by name, such as `int16`; default the array's type).
    function zarr_fixedscaleoffset(scale, offset, astype) result(spec)
        real(real64), intent(in) :: scale  !! the scale
        real(real64), intent(in) :: offset  !! the offset
        character(len=*), intent(in), optional :: astype  !! the stored type
        type(zarr_codec_spec) :: spec
        spec%name = 'fixedscaleoffset'
        spec%configuration = '{"scale": ' // number_json(scale) // ', "offset": ' // number_json(offset)
        if (present(astype)) spec%configuration = spec%configuration // ', "astype": "' // numpy_type(astype) // '"'
        spec%configuration = spec%configuration // '}'
    end function zarr_fixedscaleoffset

    !> numcodecs' quantize (a filter for floats): keep about `digits`
    !> decimal digits after the point; stored as `astype` (a float type by
    !> name; default the array's type).
    function zarr_quantize(digits, astype) result(spec)
        integer, intent(in) :: digits  !! decimal digits to keep
        character(len=*), intent(in), optional :: astype  !! the stored type
        type(zarr_codec_spec) :: spec
        spec%name = 'quantize'
        spec%configuration = '{"digits": ' // zarr_itoa(int(digits, int64))
        if (present(astype)) spec%configuration = spec%configuration // ', "astype": "' // numpy_type(astype) // '"'
        spec%configuration = spec%configuration // '}'
    end function zarr_quantize

    !> numcodecs' bit rounding (a filter for floats): keep `keepbits` bits
    !> of the mantissa.
    pure function zarr_bitround(keepbits) result(spec)
        integer, intent(in) :: keepbits  !! mantissa bits kept
        type(zarr_codec_spec) :: spec
        spec%name = 'bitround'
        spec%configuration = '{"keepbits": ' // zarr_itoa(int(keepbits, int64)) // '}'
    end function zarr_bitround

    !> numcodecs' astype (a filter): store elements as `encode_type` (an
    !> integer or float type by name, such as `float32`).
    function zarr_astype(encode_type) result(spec)
        character(len=*), intent(in) :: encode_type  !! the stored type
        type(zarr_codec_spec) :: spec
        spec%name = 'astype'
        spec%configuration = '{"encode_dtype": "' // numpy_type(encode_type) // '"}'
    end function zarr_astype

    !> numcodecs' packbits (a filter for `bool` arrays): 8 elements to a byte.
    pure function zarr_packbits() result(spec)
        type(zarr_codec_spec) :: spec
        spec%name = 'packbits'
    end function zarr_packbits

    !> numcodecs' byte shuffle (a v2 filter or compressor; in v3 a
    !> compressor, `numcodecs.shuffle`). `elementsize` defaults to the
    !> array's element size.
    pure function zarr_byte_shuffle(elementsize) result(spec)
        integer, intent(in), optional :: elementsize  !! bytes per element
        type(zarr_codec_spec) :: spec
        spec%name = 'shuffle'
        if (present(elementsize)) spec%configuration = '{"elementsize": ' // zarr_itoa(int(elementsize, int64)) // '}'
    end function zarr_byte_shuffle

    !> numcodecs' CRC-32 checksum of every chunk, before the data (a v2
    !> filter or compressor; in v3 a compressor, `numcodecs.crc32`).
    pure function zarr_crc32() result(spec)
        type(zarr_codec_spec) :: spec
        spec%name = 'crc32'
    end function zarr_crc32

    !> numcodecs' Adler-32 checksum of every chunk, before the data.
    pure function zarr_adler32() result(spec)
        type(zarr_codec_spec) :: spec
        spec%name = 'adler32'
    end function zarr_adler32

    !> numcodecs' Fletcher-32 checksum of every chunk (HDF5's), after the data.
    pure function zarr_fletcher32() result(spec)
        type(zarr_codec_spec) :: spec
        spec%name = 'fletcher32'
    end function zarr_fletcher32

    !> A data type name as numcodecs writes it (`int16` gives `<i2`); a name
    !> that is not known is kept, for the codec to report.
    function numpy_type(name) result(s)
        character(len=*), intent(in) :: name  !! the data type, by name
        character(len=:), allocatable :: s
        type(zarr_dtype) :: dt
        integer :: stat
        call zarr_dtype_from_name(name, dt, stat)
        if (stat == ZARR_OK) then
            s = zarr_numpy_str(dt)
        else
            s = name
        end if
    end function numpy_type

    !> A number as JSON: an integer when it is one.
    function number_json(x) result(s)
        real(real64), intent(in) :: x  !! the value
        character(len=:), allocatable :: s
        character(len=40) :: buf
        if (abs(x) < 2.0_real64**53) then
            if (x == aint(x)) then
                s = zarr_itoa(int(x, int64))
                return
            end if
        end if
        write(buf, '(es25.16e3)') x
        s = trim(adjustl(buf))
    end function number_json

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
    recursive subroutine zarr_make_codec(spec, zarr_format, repr, codec, stat, errmsg)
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
        case ('delta', 'numcodecs.delta'); allocate(zarr_delta_codec :: codec)
        case ('fixedscaleoffset', 'numcodecs.fixedscaleoffset'); allocate(zarr_fixedscaleoffset_codec :: codec)
        case ('quantize', 'numcodecs.quantize'); allocate(zarr_quantize_codec :: codec)
        case ('bitround', 'numcodecs.bitround'); allocate(zarr_bitround_codec :: codec)
        case ('astype', 'numcodecs.astype'); allocate(zarr_astype_codec :: codec)
        case ('packbits', 'numcodecs.packbits'); allocate(zarr_packbits_codec :: codec)
        case ('shuffle', 'numcodecs.shuffle'); allocate(zarr_byte_shuffle_codec :: codec)
        case ('crc32', 'numcodecs.crc32', 'adler32', 'numcodecs.adler32', 'fletcher32', 'numcodecs.fletcher32')
            allocate(zarr_checksum32_codec :: codec)
        case ('lz4', 'numcodecs.lz4');    allocate(zarr_lz4_codec :: codec)
        case ('sharding_indexed');        allocate(zarr_sharding_codec :: codec)
        case ('vlen-utf8', 'vlen-bytes'); allocate(zarr_vlen_codec :: codec)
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
        logical :: first

        repr%shape = md%chunks
        repr%dtype = md%dtype
        if (allocated(md%fill_value)) repr%fill = md%fill_value
        stat = ZARR_OK

        if (md%zarr_format == 3) then
            call zarr_pipeline_build(md%codecs, repr, pipeline, stat, errmsg)
        else
            pipeline%chunk_bytes = product(md%chunks) * md%dtype%item_size
            allocate(pipeline%codecs(0))
            r = size(md%shape)
            if (md%order == 'F' .and. r > 1) then
                if (md%dtype%variable()) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, &
                        'order "F" with strings or bytes of any length')
                    return
                end if
                call zarr_transpose_codec_init(transpose, repr, [(k, k = r - 1, 0, -1)])
                call append(pipeline%codecs, transpose)
            end if
            first = .true.
            if (md%dtype%variable()) then
                ! the object codec, which object_type (zarr_meta) has checked
                call zarr_make_codec(md%filters(1), 2, repr, codec, stat, errmsg)
                if (stat /= ZARR_OK) return
                call append(pipeline%codecs, codec)
                first = .false.
            else
                call zarr_bytes_codec_init(bytes, repr, md%dtype%endian)
                call append(pipeline%codecs, bytes)
            end if
            if (allocated(md%filters)) then
                do k = merge(2, 1, md%dtype%variable()), size(md%filters)
                    call add_v2(md%filters(k))
                    if (stat /= ZARR_OK) return
                end do
            end if
            if (allocated(md%compressor)) call add_v2(md%compressor)
        end if

    contains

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

    !> A v3 pipeline from its list of codecs, for chunks `repr`: array→array
    !> codecs, one array→bytes codec, then bytes→bytes codecs.
    recursive subroutine zarr_pipeline_build(specs, repr, pipeline, stat, errmsg)
        type(zarr_codec_spec), intent(in) :: specs(:)  !! the codecs, in encoding order
        type(zarr_chunk_repr), intent(in) :: repr  !! the chunks going in
        type(zarr_pipeline), intent(out) :: pipeline  !! the pipeline
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_chunk_repr) :: r
        class(zarr_codec), allocatable :: codec
        integer :: k
        logical :: seen_bytes, first

        r = repr
        pipeline%chunk_bytes = product(repr%shape) * repr%dtype%item_size
        allocate(pipeline%codecs(0))
        stat = ZARR_OK
        seen_bytes = .false.
        first = .true.
        do k = 1, size(specs)
            call zarr_make_codec(specs(k), 3, r, codec, stat, errmsg)
            if (stat /= ZARR_OK) return
            select case (codec%kind)
            case (ZARR_CODEC_ARRAY_ARRAY)
                if (seen_bytes) then
                    call out_of_place('array→array', 'after the array→bytes codec')
                    return
                end if
                if (r%dtype%variable()) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'codecs: array→array codec "' // codec%name // &
                        '" with strings or bytes of any length')
                    return
                end if
            case (ZARR_CODEC_ARRAY_BYTES)
                if (seen_bytes) then
                    call out_of_place('array→bytes', 'after another one')
                    return
                end if
                seen_bytes = .true.
                ! A shard's encoded size, or that of strings, has no bound
                ! that is known in advance.
                select type (codec)
                type is (zarr_sharding_codec)
                    first = .false.
                type is (zarr_vlen_codec)
                    first = .false.
                class default
                    if (r%dtype%variable()) then
                        call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'codecs: "' // codec%name // &
                            '" cannot encode ' // r%dtype%name() // ' (vlen-utf8 or vlen-bytes can)')
                        return
                    end if
                end select
            case default
                if (.not. seen_bytes) then
                    call out_of_place('bytes→bytes', 'before the array→bytes codec')
                    return
                end if
                ! after array→array codecs, which can change the size
                if (first) codec%max_decoded = product(r%shape) * r%dtype%item_size
                first = .false.
            end select
            call append(pipeline%codecs, codec)
        end do
        if (.not. seen_bytes) &
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'codecs: no array→bytes codec (such as "bytes")')

    contains

        !> Fail: a codec of kind `what` is out of place.
        subroutine out_of_place(what, where)
            character(len=*), intent(in) :: what  !! the kind of codec
            character(len=*), intent(in) :: where  !! where it is
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'codecs: ' // what // ' codec "' // codec%name // &
                '" ' // where)
        end subroutine out_of_place

    end subroutine zarr_pipeline_build

    !> The sharding codec, allocated only if it is the only codec.
    subroutine pipeline_get_sharding(self, sharding)
        class(zarr_pipeline), intent(in) :: self  !! the pipeline
        type(zarr_sharding_codec), allocatable, intent(out) :: sharding  !! the codec, if there is one
        if (.not. allocated(self%codecs)) return
        if (size(self%codecs) /= 1) return
        select type (c => self%codecs(1)%c)
        type is (zarr_sharding_codec)
            allocate(sharding, source=c)
        end select
    end subroutine pipeline_get_sharding

    !> Encode a chunk.
    recursive subroutine pipeline_encode(self, chunk, encoded, stat, errmsg)
        class(zarr_pipeline), intent(in) :: self  !! the pipeline
        integer(int8), intent(in) :: chunk(:)  !! the chunk: native byte order, C order
        integer(int8), allocatable, intent(out) :: encoded(:)  !! what is stored
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: next(:)
        integer :: k
        stat = ZARR_OK
        do k = 1, size(self%codecs)
            if (self%codecs(k)%c%passthrough()) cycle
            ! the first codec that changes the data reads `chunk` itself: no copy
            if (allocated(encoded)) then
                call self%codecs(k)%c%encode(encoded, next, stat, errmsg)
            else
                call self%codecs(k)%c%encode(chunk, next, stat, errmsg)
            end if
            if (stat /= ZARR_OK) return
            call move_alloc(next, encoded)
        end do
        if (.not. allocated(encoded)) encoded = chunk
    end subroutine pipeline_encode

    !> Decode a chunk.
    recursive subroutine pipeline_decode(self, encoded, chunk, stat, errmsg)
        class(zarr_pipeline), intent(in) :: self  !! the pipeline
        integer(int8), intent(in) :: encoded(:)  !! what is stored
        integer(int8), allocatable, intent(out) :: chunk(:)  !! the chunk: native byte order, C order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: next(:)
        integer :: k
        stat = ZARR_OK
        do k = size(self%codecs), 1, -1
            if (self%codecs(k)%c%passthrough()) cycle
            ! the first codec that changes the data reads `encoded` itself: no copy
            if (allocated(chunk)) then
                call self%codecs(k)%c%decode(chunk, next, stat, errmsg)
            else
                call self%codecs(k)%c%decode(encoded, next, stat, errmsg)
            end if
            if (stat /= ZARR_OK) return
            call move_alloc(next, chunk)
        end do
        if (.not. allocated(chunk)) chunk = encoded
        if (size(chunk, kind=int64) /= self%chunk_bytes) &
            call zarr_fail(stat, errmsg, ZARR_ERR_CORRUPT, 'decoded chunk has ' // &
                zarr_itoa(size(chunk, kind=int64)) // ' bytes instead of ' // zarr_itoa(self%chunk_bytes))
    end subroutine pipeline_decode

    !> Encode a chunk of strings: the array→bytes codec (`vlen-utf8` or
    !> `vlen-bytes`, the first), then the bytes→bytes codecs.
    subroutine pipeline_encode_strings(self, items, encoded, stat, errmsg)
        class(zarr_pipeline), intent(in) :: self  !! the pipeline
        type(zarr_string), intent(in) :: items(:)  !! the chunk's elements, C order
        integer(int8), allocatable, intent(out) :: encoded(:)  !! what is stored
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: next(:)
        integer :: k
        select type (c => self%codecs(1)%c)
        type is (zarr_vlen_codec)
            call c%encode_strings(items, encoded, stat, errmsg)
        class default
            allocate(encoded(0))
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'the chunks do not hold strings')
        end select
        if (stat /= ZARR_OK) return
        do k = 2, size(self%codecs)
            call self%codecs(k)%c%encode(encoded, next, stat, errmsg)
            if (stat /= ZARR_OK) return
            call move_alloc(next, encoded)
        end do
    end subroutine pipeline_encode_strings

    !> Decode a chunk of strings.
    subroutine pipeline_decode_strings(self, encoded, items, stat, errmsg)
        class(zarr_pipeline), intent(in) :: self  !! the pipeline
        integer(int8), intent(in) :: encoded(:)  !! what is stored
        type(zarr_string), allocatable, intent(out) :: items(:)  !! the chunk's elements, C order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: bytes(:), next(:)
        integer :: k
        bytes = encoded
        stat = ZARR_OK
        do k = size(self%codecs), 2, -1
            call self%codecs(k)%c%decode(bytes, next, stat, errmsg)
            if (stat /= ZARR_OK) return
            call move_alloc(next, bytes)
        end do
        select type (c => self%codecs(1)%c)
        type is (zarr_vlen_codec)
            call c%decode_strings(bytes, items, stat, errmsg)
        class default
            allocate(items(0))
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'the chunks do not hold strings')
        end select
    end subroutine pipeline_decode_strings

    ! -------------------------------------------------------------------------
    ! new arrays
    ! -------------------------------------------------------------------------

    !> Set the codecs of new array metadata `md` (shape, chunks and data
    !> type already set): v3 `codecs` = `filters`, `bytes` (little-endian),
    !> `compressors`; v2 `filters` and `compressor` (at most one). Without
    !> `compressors`, chunks are compressed with `zstd` at its default level,
    !> as zarr-python does. Each codec is written as it is in the metadata
    !> zarr-python writes, with every setting.
    !>
    !> With `shards` (v3 only), the chunk grid becomes the shards and those
    !> codecs apply to the inner chunks (`md%chunks` on entry), inside a
    !> `sharding_indexed` codec with the index at the end, encoded with
    !> `bytes` and `crc32c`, as zarr-python does.
    subroutine zarr_set_array_codecs(md, stat, errmsg, filters, compressors, shards)
        type(zarr_metadata), intent(inout) :: md  !! the metadata
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! v3: array→array codecs; v2: numcodecs filters
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! bytes→bytes codecs (v2: at most one)
        integer(int64), intent(in), optional :: shards(:)  !! shard shape (Zarr order), a multiple of the chunk shape
        type(zarr_codec_spec), allocatable :: comp(:), filt(:), out(:)
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        type(zarr_codec_spec) :: bytes, sharding
        character(len=:), allocatable :: list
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
        if (md%dtype%variable() .and. fmt == 3 .and. size(filt) > 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'strings and bytes of any length take no v3 filters')
            return
        end if
        if (present(shards)) then
            if (fmt == 2) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'v2 arrays cannot be sharded')
                return
            end if
            if (md%dtype%variable()) then
                call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, &
                    'sharding strings or bytes of any length is not supported')
                return
            end if
            if (size(shards) /= size(md%chunks)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'shards and chunks have different sizes')
                return
            end if
            if (any(shards < 1)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'shards must be at least 1')
                return
            end if
            if (any(mod(shards, md%chunks) /= 0)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'shards must be multiples of chunks')
                return
            end if
        end if
        repr%shape = md%chunks
        repr%dtype = md%dtype
        if (allocated(md%fill_value)) repr%fill = md%fill_value

        allocate(out(size(filt) + size(comp) + 1))
        n = 0
        if (md%dtype%variable()) then
            ! v3: in place of `bytes`; v2: the object codec, the first filter
            bytes%name = trim(merge('vlen-utf8 ', 'vlen-bytes', md%dtype%kind == ZARR_KIND_STRING))
            call add(bytes, ZARR_CODEC_ARRAY_BYTES, 'serializer')
            if (stat /= ZARR_OK) return
        end if
        do k = 1, size(filt)
            call add(filt(k), merge(ZARR_CODEC_ARRAY_ARRAY, ZARR_CODEC_BYTES_BYTES, fmt == 3), 'filter')
            if (stat /= ZARR_OK) return
        end do
        if (fmt == 3 .and. .not. md%dtype%variable()) then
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

        if (fmt == 3 .and. present(shards)) then
            ! The codecs above become those of the inner chunks.
            call zarr_codec_list_text(out(1:n), list, stat, errmsg)
            if (stat /= ZARR_OK) return
            sharding%name = 'sharding_indexed'
            sharding%configuration = '{"chunk_shape": ' // zarr_int_list(md%chunks) // ', "codecs": ' // list // &
                ', "index_codecs": [{"name": "bytes", "configuration": {"endian": "little"}}, ' // &
                '{"name": "crc32c"}], "index_location": "end"}'
            ! It takes the array's own chunks: not what the filters made of them.
            repr%shape = shards
            repr%dtype = md%dtype
            if (allocated(repr%fill)) deallocate(repr%fill)
            if (allocated(md%fill_value)) repr%fill = md%fill_value
            call zarr_make_codec(sharding, 3, repr, codec, stat, errmsg)
            if (stat /= ZARR_OK) then
                if (stat == ZARR_ERR_METADATA) stat = ZARR_ERR_ARGUMENT
                return
            end if
            ! its full entry, as zarr-python writes it
            call codec%to_spec(3, sharding, stat, errmsg)
            if (stat /= ZARR_OK) return
            md%chunks = shards
            md%codecs = [sharding]
        else if (fmt == 3) then
            md%codecs = out(1:n)
        else
            if (allocated(md%filters)) deallocate(md%filters)
            if (allocated(md%compressor)) deallocate(md%compressor)
            if (md%dtype%variable()) then
                md%filters = out(1:size(filt) + 1)
            else if (size(filt) > 0) then
                md%filters = out(1:size(filt))
            end if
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
