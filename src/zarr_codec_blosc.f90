!> The `blosc` codec (v3 and v2): c-blosc 1.x frames.
!>
!> A frame is a 16-byte header (format version 2, inner format version,
!> flags, element size, then little-endian 32-bit sizes: data, block,
!> frame), the start offset of every block, and the blocks. The data is cut
!> into blocks; each block is byte- or bit-shuffled, then compressed whole
!> or, when the flags allow, in `typesize` separate parts ("splits"), each
!> preceded by its compressed size (equal to its size if stored as is). A
!> frame may instead hold the data as it is after the header ("memcpyed").
!>
!> Inner compressors: BloscLZ, LZ4 (also what `lz4hc` writes), zlib and
!> Zstandard. Snappy is not supported.
module zarr_codec_blosc
    use zarr_kinds
    use zarr_meta, only: zarr_codec_spec
    use zarr_codec_base
    use zarr_shuffle
    use zarr_lz4_block, only: zarr_lz4_compress, zarr_lz4_decompress
    use zarr_blosclz, only: zarr_blosclz_compress, zarr_blosclz_decompress
    use zarr_codec_gzip, only: zarr_zlib_compress, zarr_zlib_decompress
    use zarr_codec_zstd, only: zarr_zstd_compress, zarr_zstd_decompress
    implicit none
    private

    ! Compressor codes (c-blosc's BLOSC_*), and their formats in the flags.
    integer, parameter :: BLOSCLZ = 0, LZ4 = 1, LZ4HC = 2, SNAPPY = 3, ZLIB = 4, ZSTD = 5
    integer, parameter :: FORMAT_OF(0:5) = [0, 1, 1, 2, 3, 4]
    character(len=7), parameter :: CNAMES(0:5) = ['blosclz', 'lz4    ', 'lz4hc  ', 'snappy ', 'zlib   ', 'zstd   ']
    character(len=7), parameter :: FORMAT_NAMES(0:4) = ['BloscLZ', 'LZ4    ', 'Snappy ', 'zlib   ', 'zstd   ']

    ! Shuffle settings, as numcodecs numbers them.
    integer, parameter :: NOSHUFFLE = 0, BYTESHUFFLE = 1, BITSHUFFLE = 2
    character(len=10), parameter :: SHUFFLE_NAMES(0:2) = ['noshuffle ', 'shuffle   ', 'bitshuffle']

    ! Header flags.
    integer, parameter :: DOSHUFFLE = 1, MEMCPYED = 2, DOBITSHUFFLE = 4, FUTURE = 8, NOSPLIT = 16

    integer, parameter :: OVERHEAD = 16          !! header size
    integer, parameter :: MIN_BUFFERSIZE = 128   !! smaller data is stored as it is
    integer, parameter :: MAX_SPLITS = 16
    integer, parameter :: L1 = 32 * 1024
    integer(int64), parameter :: MAX_SIZE = 2147483647_int64 - OVERHEAD

    !> The codec.
    type, extends(zarr_codec), public :: zarr_blosc_codec
        integer :: cname = LZ4            !! compressor code
        integer :: clevel = 5             !! 0 (no compression) .. 9
        integer :: shuffle = BYTESHUFFLE  !! `NOSHUFFLE`, `BYTESHUFFLE` or `BITSHUFFLE`
        integer :: typesize = 1           !! element size for shuffling
        integer :: blocksize = 0          !! forced block size; 0 for automatic
    contains
        procedure :: configure => blosc_configure
        procedure :: encode => blosc_encode
        procedure :: decode => blosc_decode
        procedure :: to_spec => blosc_to_spec
    end type zarr_blosc_codec

contains

    !> Read `cname`, `clevel`, `shuffle` (a name, or numcodecs' number with
    !> -1 for automatic), `typesize` (default: the element size) and `blocksize`.
    subroutine blosc_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_blosc_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: s
        integer(int64) :: v
        integer :: k

        call zarr_ignore(zarr_format)
        self%kind = ZARR_CODEC_BYTES_BYTES
        call cfg%get_string('cname', s, stat, errmsg, 'lz4')
        if (stat /= ZARR_OK) return
        self%cname = -1
        do k = 0, 5
            if (s == trim(CNAMES(k))) self%cname = k
        end do
        if (self%cname < 0) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'unknown cname "' // s // '"')
            return
        end if
        call cfg%get_int('clevel', v, stat, errmsg, 5_int64)
        if (stat /= ZARR_OK) return
        if (v < 0 .or. v > 9) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'clevel must be 0..9')
            return
        end if
        self%clevel = int(v)

        call cfg%get_int('typesize', v, stat, errmsg, int(repr%dtype%item_size, int64))
        if (stat /= ZARR_OK) return
        if (v < 1) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'typesize must be positive')
            return
        end if
        self%typesize = int(min(v, 1000000_int64))

        if (cfg%is_string('shuffle')) then
            call cfg%get_string('shuffle', s, stat, errmsg)
            if (stat /= ZARR_OK) return
            self%shuffle = -2
            do k = 0, 2
                if (s == trim(SHUFFLE_NAMES(k))) self%shuffle = k
            end do
            if (self%shuffle < 0) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'unknown shuffle "' // s // '"')
                return
            end if
        else
            call cfg%get_int('shuffle', v, stat, errmsg, -1_int64)
            if (stat /= ZARR_OK) return
            if (v < -1 .or. v > 2) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'shuffle must be -1..2')
                return
            end if
            self%shuffle = int(v)
            ! numcodecs' AUTOSHUFFLE: bit shuffle for 1-byte elements, else byte shuffle.
            if (self%shuffle == -1) self%shuffle = merge(BITSHUFFLE, BYTESHUFFLE, repr%dtype%item_size == 1)
        end if

        call cfg%get_int('blocksize', v, stat, errmsg, 0_int64)
        if (stat /= ZARR_OK) return
        if (v < 0 .or. v > MAX_SIZE) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'invalid blocksize')
            return
        end if
        self%blocksize = int(v)
    end subroutine blosc_configure

    !> v3 `{"typesize", "cname", "clevel", "shuffle" (a name), "blocksize"}`;
    !> v2 the same without `typesize`, with `shuffle` a number.
    subroutine blosc_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_blosc_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        spec%name = 'blosc'
        if (zarr_format == 3) then
            spec%configuration = '{"typesize": ' // zarr_itoa(int(self%typesize, int64)) // &
                ', "cname": "' // trim(CNAMES(self%cname)) // '", "clevel": ' // zarr_itoa(int(self%clevel, int64)) // &
                ', "shuffle": "' // trim(SHUFFLE_NAMES(self%shuffle)) // '", "blocksize": ' // &
                zarr_itoa(int(self%blocksize, int64)) // '}'
        else
            spec%configuration = '{"cname": "' // trim(CNAMES(self%cname)) // '", "clevel": ' // &
                zarr_itoa(int(self%clevel, int64)) // ', "shuffle": ' // zarr_itoa(int(self%shuffle, int64)) // &
                ', "blocksize": ' // zarr_itoa(int(self%blocksize, int64)) // '}'
        end if
        stat = ZARR_OK
    end subroutine blosc_to_spec

    ! -------------------------------------------------------------------------
    ! encoding
    ! -------------------------------------------------------------------------

    !> Whether c-blosc splits blocks of this compressor and element size
    !> (its default, "forward compatible" split mode).
    pure logical function split_block(cname, typesize, blocksize)
        integer, intent(in) :: cname  !! compressor code
        integer, intent(in) :: typesize  !! element size
        integer, intent(in) :: blocksize  !! block size
        split_block = cname /= ZSTD .and. typesize <= MAX_SPLITS .and. blocksize / typesize >= MIN_BUFFERSIZE
    end function split_block

    !> c-blosc's choice of block size.
    pure integer function block_size(cname, clevel, typesize, nbytes, forced) result(bs)
        integer, intent(in) :: cname  !! compressor code
        integer, intent(in) :: clevel  !! compression level
        integer, intent(in) :: typesize  !! element size
        integer, intent(in) :: nbytes  !! data size
        integer, intent(in) :: forced  !! block size asked for, or 0
        logical :: hcr
        if (nbytes < typesize) then
            bs = 1
            return
        end if
        hcr = cname == LZ4HC .or. cname == ZLIB .or. cname == ZSTD
        bs = nbytes
        if (forced > 0) then
            bs = max(forced, MIN_BUFFERSIZE)
        else if (nbytes >= L1) then
            bs = L1
            if (hcr) bs = bs * 2
            select case (clevel)
            case (0); bs = bs / 4
            case (1); bs = bs / 2
            case (3); bs = bs * 2
            case (4:5); bs = bs * 4
            case (6:8); bs = bs * 8
            case (9)
                bs = bs * 8
                if (hcr) bs = bs * 2
            end select
        end if
        if (clevel > 0 .and. split_block(cname, typesize, bs)) then
            bs = min(bs, 2**18) * typesize
            bs = min(max(bs, 2**16), 2**20)
        end if
        bs = min(bs, nbytes)
        if (bs > typesize) bs = bs / typesize * typesize
    end function block_size

    !> Compress into one frame.
    subroutine blosc_encode(self, input, output, stat, errmsg)
        class(zarr_blosc_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: out(:), shuffled(:), packed(:)
        integer :: nbytes, typesize, bs, nblocks, leftover, flags, j, bsize, first, op
        logical :: dont_split, leftover_block, fits

        stat = ZARR_OK
        if (self%cname == SNAPPY) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'cname "snappy" is not supported')
            return
        end if
        if (size(input, kind=int64) > MAX_SIZE) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'chunks are limited to 2 GiB')
            return
        end if
        nbytes = size(input)
        typesize = self%typesize
        if (typesize > 255) typesize = 1
        bs = block_size(self%cname, self%clevel, typesize, nbytes, self%blocksize)
        nblocks = nbytes / bs
        leftover = nbytes - nblocks * bs
        if (leftover > 0) nblocks = nblocks + 1

        flags = shiftl(FORMAT_OF(self%cname), 5)
        if (self%shuffle == BYTESHUFFLE) flags = flags + DOSHUFFLE
        if (self%shuffle == BITSHUFFLE) flags = flags + DOBITSHUFFLE
        dont_split = .not. split_block(self%cname, typesize, bs)
        if (dont_split) flags = flags + NOSPLIT

        if (self%clevel > 0 .and. nbytes >= MIN_BUFFERSIZE) then
            allocate(out(OVERHEAD + 4 * nblocks + nbytes + 4 * nblocks * typesize))
            op = OVERHEAD + 4 * nblocks
            allocate(shuffled(bs))
            do j = 0, nblocks - 1
                out(OVERHEAD + 4 * j + 1 : OVERHEAD + 4 * j + 4) = zarr_put_le(int(op, int64), 4)
                leftover_block = j == nblocks - 1 .and. leftover > 0
                bsize = merge(leftover, bs, leftover_block)
                first = j * bs + 1
                ! each block shuffled (or copied) into `shuffled`, then compressed from there
                if (self%shuffle == BYTESHUFFLE .and. typesize > 1) then
                    call zarr_shuffle_bytes(typesize, input(first : first + bsize - 1), shuffled(1:bsize))
                    call add_block(shuffled(1:bsize), fits)
                else if (self%shuffle == BITSHUFFLE .and. bsize >= typesize) then
                    call zarr_bitshuffle(typesize, input(first : first + bsize - 1), shuffled(1:bsize))
                    call add_block(shuffled(1:bsize), fits)
                else
                    ! copied: `input` is not declared contiguous, so gfortran would copy it anyway
                    shuffled(1:bsize) = input(first : first + bsize - 1)
                    call add_block(shuffled(1:bsize), fits)
                end if
                if (stat /= ZARR_OK) return
                if (.not. fits) exit   ! would not fit: store the data as it is
            end do
            if (j == nblocks) then
                output = out(1:op)
                call put_header(flags, op)
                return
            end if
        end if
        ! Stored as it is.
        allocate(output(OVERHEAD + nbytes))
        output(OVERHEAD + 1 :) = input
        call put_header(flags + MEMCPYED, OVERHEAD + nbytes)

    contains

        !> Write the header into `output`.
        subroutine put_header(flg, cbytes)
            integer, intent(in) :: flg  !! the flags
            integer, intent(in) :: cbytes  !! frame size
            output(1) = 2_int8
            output(2) = 1_int8
            output(3:3) = zarr_put_le(int(flg, int64), 1)
            output(4:4) = zarr_put_le(int(typesize, int64), 1)
            output(5:8) = zarr_put_le(int(nbytes, int64), 4)
            output(9:12) = zarr_put_le(int(bs, int64), 4)
            output(13:16) = zarr_put_le(int(cbytes, int64), 4)
        end subroutine put_header

        !> Append the splits of one block to `out`, each compressed or, if that
        !> does not make it smaller, as it is. `fits` is false if they would
        !> not fit in the size of the data (which is then stored as it is).
        subroutine add_block(block, fits)
            ! contiguous: else gfortran copies each split into a new temporary
            integer(int8), intent(in), contiguous :: block(:)  !! the block, shuffled if it is to be
            logical, intent(out) :: fits  !! the splits fit
            integer :: s, at, nsplits, neblock, np
            fits = .false.
            nsplits = merge(1, typesize, dont_split .or. leftover_block)
            neblock = size(block) / nsplits
            do s = 0, nsplits - 1
                at = s * neblock + 1
                call compress(block(at : at + neblock - 1), np)
                if (stat /= ZARR_OK) return
                if (op + 4 + min(np, neblock) > nbytes + OVERHEAD) return
                if (np == 0 .or. np >= neblock) then
                    out(op + 1 : op + 4) = zarr_put_le(int(neblock, int64), 4)
                    out(op + 5 : op + 4 + neblock) = block(at : at + neblock - 1)
                    op = op + 4 + neblock
                else
                    out(op + 1 : op + 4) = zarr_put_le(int(np, int64), 4)
                    out(op + 5 : op + 4 + np) = packed(1:np)
                    op = op + 4 + np
                end if
            end do
            fits = .true.
        end subroutine add_block

        !> Compress one split with the inner compressor, into `packed(1:np)`.
        subroutine compress(data, np)
            integer(int8), intent(in), contiguous :: data(:)  !! the split
            integer, intent(out) :: np  !! its compressed size
            np = 0
            select case (self%cname)
            case (BLOSCLZ)
                call zarr_blosclz_compress(data, packed, np)
            case (LZ4)
                call zarr_lz4_compress(data, packed, 10 - self%clevel, np)
            case (LZ4HC)
                call zarr_lz4_compress(data, packed, 1, np)
            case (ZLIB)
                call zarr_zlib_compress(data, self%clevel, packed, stat, errmsg)
                if (stat == ZARR_OK) np = size(packed)
            case (ZSTD)
                ! c-blosc's mapping of clevel to Zstandard levels.
                call zarr_zstd_compress(data, merge(2 * self%clevel - 1, 22, self%clevel < 9), .false., &
                                        packed, stat, errmsg)
                if (stat == ZARR_OK) np = size(packed)
            end select
        end subroutine compress

    end subroutine blosc_encode

    ! -------------------------------------------------------------------------
    ! decoding
    ! -------------------------------------------------------------------------

    !> Decompress a frame.
    subroutine blosc_decode(self, input, output, stat, errmsg)
        class(zarr_blosc_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: tmp(:), part(:)
        integer(int64) :: nbytes64, bs64, cbytes64, off, cb
        integer :: version, flags, typesize, nbytes, bs, cbytes, nblocks, leftover, j, s, bsize, nsplits
        integer :: neblock, fmt, ios
        logical :: leftover_block, ok

        stat = ZARR_OK
        if (size(input) < OVERHEAD) then
            call bad('frame shorter than its header')
            return
        end if
        version = zarr_ubyte(input(1))
        flags = zarr_ubyte(input(3))
        typesize = zarr_ubyte(input(4))
        nbytes64 = zarr_get_le(input, 5, 4)
        bs64 = zarr_get_le(input, 9, 4)
        cbytes64 = zarr_get_le(input, 13, 4)
        if (version < 1 .or. version > 2) then
            call zarr_codec_fail(self%name, stat, errmsg, merge(ZARR_ERR_UNSUPPORTED, ZARR_ERR_CORRUPT, version > 2), &
                'blosc format version ' // zarr_itoa(int(version, int64)) // ' (c-blosc 1.x writes 2)')
            return
        end if
        if (iand(flags, FUTURE) /= 0) then
            call bad('unknown flags')
            return
        end if
        if (cbytes64 > size(input, kind=int64) .or. cbytes64 < OVERHEAD .or. nbytes64 > MAX_SIZE) then
            call bad('inconsistent sizes in the header')
            return
        end if
        if (self%max_decoded >= 0 .and. nbytes64 > self%max_decoded) then
            call bad('frame holds more than a chunk')
            return
        end if
        nbytes = int(nbytes64)
        cbytes = int(cbytes64)
        if (nbytes == 0) then
            allocate(output(0))
            return
        end if
        if (bs64 <= 0 .or. bs64 > nbytes64 .or. typesize == 0) then
            call bad('invalid block size or element size')
            return
        end if
        bs = int(bs64)

        if (iand(flags, MEMCPYED) /= 0) then
            if (cbytes /= nbytes + OVERHEAD) then
                call bad('inconsistent sizes in the header')
                return
            end if
            output = input(OVERHEAD + 1 : OVERHEAD + nbytes)
            return
        end if

        fmt = shiftr(flags, 5)
        if (fmt == 2 .or. fmt > 4) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, &
                'inner compressor ' // trim(merge('snappy ', 'unknown', fmt == 2)) // ' is not supported')
            return
        end if
        if (zarr_ubyte(input(2)) /= 1) then
            call bad('unknown inner format version')
            return
        end if
        nblocks = nbytes / bs
        leftover = nbytes - nblocks * bs
        if (leftover > 0) nblocks = nblocks + 1
        if (nblocks > (cbytes - OVERHEAD) / 4) then
            call bad('frame too short for its block offsets')
            return
        end if

        allocate(output(nbytes), tmp(bs), stat=ios)
        if (ios /= 0) then
            call bad('out of memory')
            return
        end if
        do j = 0, nblocks - 1
            leftover_block = j == nblocks - 1 .and. leftover > 0
            bsize = merge(leftover, bs, leftover_block)
            if (iand(flags, NOSPLIT) == 0 .and. typesize <= MAX_SPLITS .and. bsize / typesize >= MIN_BUFFERSIZE &
                .and. .not. leftover_block) then
                nsplits = typesize
            else
                nsplits = 1
            end if
            neblock = bsize / nsplits
            if (neblock * nsplits /= bsize) then
                call bad('block does not divide into its splits')
                return
            end if
            off = zarr_get_le(input, OVERHEAD + 4 * j + 1, 4)
            do s = 0, nsplits - 1
                if (off < 0 .or. off > cbytes - 4) then
                    call bad('block offset outside the frame')
                    return
                end if
                cb = zarr_get_le(input, int(off) + 1, 4)
                off = off + 4
                if (cb > cbytes - off) then
                    call bad('compressed size runs past the frame')
                    return
                end if
                if (cb == neblock) then
                    tmp(s * neblock + 1 : (s + 1) * neblock) = input(off + 1 : off + cb)
                else
                    call decompress(input(off + 1 : off + cb), int(neblock, int64), part, ok)
                    if (stat /= ZARR_OK) return
                    if (.not. ok) then
                        call bad('invalid ' // trim(FORMAT_NAMES(fmt)) // ' data')
                        return
                    end if
                    tmp(s * neblock + 1 : (s + 1) * neblock) = part
                end if
                off = off + cb
            end do
            associate (dst => output(j * bs + 1 : j * bs + bsize))
                if (iand(flags, DOSHUFFLE) /= 0 .and. typesize > 1) then
                    call zarr_unshuffle_bytes(typesize, tmp(1:bsize), dst)
                else if (iand(flags, DOBITSHUFFLE) /= 0 .and. bsize >= typesize) then
                    call zarr_bitunshuffle(typesize, tmp(1:bsize), dst)
                else
                    dst = tmp(1:bsize)
                end if
            end associate
        end do

    contains

        !> Fail with "corrupt data".
        subroutine bad(message)
            character(len=*), intent(in) :: message  !! what is wrong
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, message)
        end subroutine bad

        !> Decompress one split that must give `n` bytes.
        subroutine decompress(data, n, unpacked, good)
            integer(int8), intent(in) :: data(:)  !! the compressed split
            integer(int64), intent(in) :: n  !! its size decompressed
            integer(int8), allocatable, intent(out) :: unpacked(:)  !! the split
            logical, intent(out) :: good  !! true on success
            integer :: st
            select case (fmt)
            case (0)
                call zarr_blosclz_decompress(data, n, unpacked, good)
            case (1)
                call zarr_lz4_decompress(data, n, unpacked, good)
            case (3)
                call zarr_zlib_decompress(data, unpacked, st, expected=n)
                good = st == ZARR_OK
            case (4)
                call zarr_zstd_decompress(data, unpacked, st, expected=n)
                good = st == ZARR_OK
            end select
            if (good) good = size(unpacked, kind=int64) == n
        end subroutine decompress

    end subroutine blosc_decode

end module zarr_codec_blosc
