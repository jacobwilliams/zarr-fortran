!> Codecs that come from numcodecs and are mostly met in Zarr v2 data: the
!> `delta` and `packbits` filters, the `lz4` compressor, numcodecs' own byte
!> `shuffle` and the `crc32`, `adler32` and `fletcher32` checksums. In v3
!> they are named `numcodecs.<id>`; `delta` and `packbits` are then
!> array→array codecs, which see elements in native byte order.
!> (`fixedscaleoffset`, `quantize`, `bitround` and `astype` are in
!> `zarr_codec_scale`.)
module zarr_codec_numcodecs
    use, intrinsic :: ieee_exceptions, only: ieee_get_halting_mode, ieee_set_halting_mode, ieee_usual, &
        ieee_support_halting, ieee_overflow, ieee_invalid, ieee_divide_by_zero
    use zarr_kinds
    use zarr_data_types
    use zarr_meta, only: zarr_codec_spec
    use zarr_codec_base
    use zarr_lz4_block, only: zarr_lz4_compress, zarr_lz4_decompress, zarr_lz4_bound
    use zarr_shuffle, only: zarr_shuffle_bytes, zarr_unshuffle_bytes
    use zip_crc32, only: crc32_update
    implicit none
    private

    !> `delta`: the first element, then the difference of each element from
    !> the one before, in the same integer or float type.
    type, extends(zarr_codec), public :: zarr_delta_codec
        type(zarr_dtype) :: dtype   !! the elements' type and byte order
    contains
        procedure :: configure => delta_configure
        procedure :: encode => delta_encode
        procedure :: decode => delta_decode
        procedure :: to_spec => delta_to_spec
    end type zarr_delta_codec

    !> `lz4` (numcodecs): the size of the data (4 bytes, little-endian), then
    !> one LZ4 block.
    type, extends(zarr_codec), public :: zarr_lz4_codec
        integer :: acceleration = 1   !! 1 for the best compression; higher is faster
    contains
        procedure :: configure => lz4_configure
        procedure :: encode => lz4_encode
        procedure :: decode => lz4_decode
        procedure :: to_spec => lz4_to_spec
    end type zarr_lz4_codec

    !> `shuffle` (numcodecs): byte `k` of every element, for each `k` in turn.
    type, extends(zarr_codec), public :: zarr_byte_shuffle_codec
        integer :: elementsize = 4  !! bytes per element
    contains
        procedure :: configure => shuffle_configure
        procedure :: encode => shuffle_encode
        procedure :: decode => shuffle_decode
        procedure :: to_spec => shuffle_to_spec
    end type zarr_byte_shuffle_codec

    !> `packbits`: booleans as bits, 8 to a byte, first element in the
    !> highest bit, after a byte giving the number of padding bits at the end.
    type, extends(zarr_codec), public :: zarr_packbits_codec
    contains
        procedure :: configure => packbits_configure
        procedure :: encode => packbits_encode
        procedure :: decode => packbits_decode
        procedure :: to_spec => packbits_to_spec
    end type zarr_packbits_codec

    ! The 32-bit checksums.
    integer, parameter :: CRC32 = 1, ADLER32 = 2, FLETCHER32 = 3

    !> `crc32` and `adler32` (zlib's, little-endian, at the `location`:
    !> `start` by default, or `end`) and `fletcher32` (HDF5's, at the end).
    type, extends(zarr_codec), public :: zarr_checksum32_codec
        integer :: algorithm = CRC32  !! which checksum
        logical :: at_end = .false.   !! the checksum follows the data
        logical :: explicit = .false. !! `location` was given (so it is written)
    contains
        procedure :: configure => checksum32_configure
        procedure :: encode => checksum32_encode
        procedure :: decode => checksum32_decode
        procedure :: to_spec => checksum32_to_spec
    end type zarr_checksum32_codec

contains

    ! -------------------------------------------------------------------------
    ! delta
    ! -------------------------------------------------------------------------

    !> Read `dtype` (a NumPy typestr; default the array's) and `astype`
    !> (which must be the same type). In v3 the elements are in native
    !> byte order, whatever `dtype` says.
    subroutine delta_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_delta_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: s, astype
        type(zarr_dtype) :: dt
        self%kind = merge(ZARR_CODEC_BYTES_BYTES, ZARR_CODEC_ARRAY_ARRAY, zarr_format == 2)
        dt = repr%dtype
        if (dt%item_size > 1 .and. dt%endian == ZARR_ENDIAN_NONE) dt%endian = ZARR_ENDIAN_LITTLE
        call cfg%get_string('dtype', s, stat, errmsg, dt%typestr())
        if (stat /= ZARR_OK) return
        call cfg%get_string('astype', astype, stat, errmsg, s)
        if (stat /= ZARR_OK) return
        call zarr_dtype_from_typestr(s, self%dtype, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (astype /= s) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'astype other than dtype')
            return
        end if
        select case (self%dtype%kind)
        case (ZARR_KIND_INT, ZARR_KIND_UINT)
        case (ZARR_KIND_FLOAT)
            if (self%dtype%item_size == 2) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'float16 is not supported')
                return
            end if
        case default
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'dtype ' // s)
            return
        end select
        if (.not. same_numbers(self%dtype, repr%dtype)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'dtype ' // s // &
                ' does not match the chunks (' // repr%dtype%name() // ')')
            return
        end if
        if (zarr_format == 3) self%dtype%endian = ZARR_ENDIAN_NONE
    end subroutine delta_configure

    !> True if `a` and `b` have the same size and are both floats or both
    !> integers (signed or not, which delta treats alike).
    pure logical function same_numbers(a, b)
        type(zarr_dtype), intent(in) :: a  !! a type
        type(zarr_dtype), intent(in) :: b  !! another type
        logical :: ia, ib
        ia = any(a%kind == [ZARR_KIND_INT, ZARR_KIND_UINT])
        ib = any(b%kind == [ZARR_KIND_INT, ZARR_KIND_UINT])
        same_numbers = a%item_size == b%item_size .and. (a%kind == b%kind .or. (ia .and. ib))
    end function same_numbers

    !> Differences.
    subroutine delta_encode(self, input, output, stat, errmsg)
        class(zarr_delta_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call delta_run(self, input, .true., output, stat, errmsg)
    end subroutine delta_encode

    !> Running sums.
    subroutine delta_decode(self, input, output, stat, errmsg)
        class(zarr_delta_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call delta_run(self, input, .false., output, stat, errmsg)
    end subroutine delta_decode

    !> Differences (`encode`) or running sums of the elements of `input`.
    !> Integers wrap around, as in NumPy; float overflow gives infinities
    !> rather than stopping the program.
    subroutine delta_run(self, input, encode, output, stat, errmsg)
        class(zarr_delta_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the elements
        logical, intent(in) :: encode  !! differences rather than sums
        integer(int8), allocatable, intent(out) :: output(:)  !! the result
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: x(:)
        real(real32), allocatable :: f(:)
        real(real64), allocatable :: d(:)
        logical :: swap, halting(size(ieee_usual)), can_halt
        integer :: w, n, i

        w = self%dtype%item_size
        if (mod(size(input), w) /= 0) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'data is not a whole number of elements')
            return
        end if
        n = size(input) / w
        stat = ZARR_OK
        x = input
        if (self%dtype%kind == ZARR_KIND_FLOAT) then
            ! Native order for the arithmetic.
            swap = zarr_swapped(self%dtype)
            if (swap) call zarr_byteswap(x, w)
            can_halt = ieee_support_halting(ieee_overflow) .and. ieee_support_halting(ieee_invalid) .and. &
                ieee_support_halting(ieee_divide_by_zero)
            if (can_halt) then
                call ieee_get_halting_mode(ieee_usual, halting)
                call ieee_set_halting_mode(ieee_usual, .false.)
            end if
            if (w == 4) then
                f = transfer(x, f)
                if (encode) then
                    if (n > 1) f(2:n) = f(2:n) - f(1:n - 1)
                else
                    do i = 2, n
                        f(i) = f(i - 1) + f(i)
                    end do
                end if
                x = transfer(f, x)
            else
                d = transfer(x, d)
                if (encode) then
                    if (n > 1) d(2:n) = d(2:n) - d(1:n - 1)
                else
                    do i = 2, n
                        d(i) = d(i - 1) + d(i)
                    end do
                end if
                x = transfer(d, x)
            end if
            if (can_halt) call ieee_set_halting_mode(ieee_usual, halting)
            if (swap) call zarr_byteswap(x, w)
        else
            ! Little-endian order for the byte-wise arithmetic.
            swap = self%dtype%endian == ZARR_ENDIAN_BIG .or. &
                (self%dtype%endian == ZARR_ENDIAN_NONE .and. .not. ZARR_LITTLE_ENDIAN_HOST)
            if (swap) call zarr_byteswap(x, w)
            if (encode) then
                do i = n, 2, -1
                    call add(x((i - 1) * w + 1 : i * w), x((i - 2) * w + 1 : (i - 1) * w), -1)
                end do
            else
                do i = 2, n
                    call add(x((i - 1) * w + 1 : i * w), x((i - 2) * w + 1 : (i - 1) * w), 1)
                end do
            end if
            if (swap) call zarr_byteswap(x, w)
        end if
        call move_alloc(x, output)

    contains

        !> a = a + sign * b, modulo 2**(8*size(a)), little-endian bytes.
        pure subroutine add(a, b, sign)
            integer(int8), intent(inout) :: a(:)  !! the element changed
            integer(int8), intent(in) :: b(:)  !! the element added or subtracted
            integer, intent(in) :: sign  !! 1 to add, -1 to subtract
            integer :: k, s, carry
            carry = 0
            do k = 1, size(a)
                s = iand(int(a(k)), 255) + sign * iand(int(b(k)), 255) + carry
                if (s < 0) then
                    s = s + 256
                    carry = -1
                else if (s > 255) then
                    s = s - 256
                    carry = 1
                else
                    carry = 0
                end if
                a(k) = int(s - shiftl(shiftr(s, 7), 8), int8)
            end do
        end subroutine add

    end subroutine delta_run

    !> v2 `{"id": "delta", "dtype": ..., "astype": ...}`; v3
    !> `numcodecs.delta` with `dtype`.
    subroutine delta_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_delta_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        if (zarr_format == 2) then
            spec%name = 'delta'
            spec%configuration = '{"dtype": "' // zarr_numpy_str(self%dtype) // '", "astype": "' // &
                zarr_numpy_str(self%dtype) // '"}'
        else
            spec%name = 'numcodecs.delta'
            spec%configuration = '{"dtype": "' // zarr_numpy_str(self%dtype) // '"}'
        end if
        stat = ZARR_OK
    end subroutine delta_to_spec

    ! -------------------------------------------------------------------------
    ! lz4
    ! -------------------------------------------------------------------------

    !> Read `acceleration` (default 1).
    subroutine lz4_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_lz4_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: v
        call zarr_ignore(repr, zarr_format)
        self%kind = ZARR_CODEC_BYTES_BYTES
        call cfg%get_int('acceleration', v, stat, errmsg, 1_int64)
        if (stat /= ZARR_OK) return
        self%acceleration = int(min(max(v, 1_int64), 65537_int64))
    end subroutine lz4_configure

    !> Size, then one LZ4 block.
    subroutine lz4_encode(self, input, output, stat, errmsg)
        class(zarr_lz4_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: block(:), data(:)
        if (size(input, kind=int64) > 2147483647_int64 - 4) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'chunks are limited to 2 GiB')
            return
        end if
        data = input   ! contiguous, as the compressor wants: gfortran would copy it anyway
        call zarr_lz4_compress(data, block, self%acceleration)
        output = [zarr_put_le(size(input, kind=int64), 4), block]
        stat = ZARR_OK
    end subroutine lz4_encode

    !> Decompress.
    subroutine lz4_decode(self, input, output, stat, errmsg)
        class(zarr_lz4_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: n
        logical :: ok
        if (size(input) < 4) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'data too short')
            return
        end if
        n = zarr_get_le(input, 1, 4)
        ! LZ4 cannot expand data by more than 255 to 1.
        if (n > 255 * zarr_lz4_bound(size(input, kind=int64)) .or. n > 2147483647_int64 .or. &
            (self%max_decoded >= 0 .and. n > self%max_decoded)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'invalid size')
            return
        end if
        call zarr_lz4_decompress(input(5:), n, output, ok)
        if (.not. ok) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'invalid LZ4 data')
            return
        end if
        stat = ZARR_OK
    end subroutine lz4_decode

    !> v2 `{"id": "lz4", "acceleration": A}`; v3 `numcodecs.lz4`.
    subroutine lz4_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_lz4_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        if (zarr_format == 2) then
            spec%name = 'lz4'
        else
            spec%name = 'numcodecs.lz4'
        end if
        spec%configuration = '{"acceleration": ' // zarr_itoa(int(self%acceleration, int64)) // '}'
        stat = ZARR_OK
    end subroutine lz4_to_spec

    ! -------------------------------------------------------------------------
    ! shuffle
    ! -------------------------------------------------------------------------

    !> Read `elementsize` (default: the chunks' element size).
    subroutine shuffle_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_byte_shuffle_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: v
        call zarr_ignore(zarr_format)
        self%kind = ZARR_CODEC_BYTES_BYTES
        call cfg%get_int('elementsize', v, stat, errmsg, int(max(repr%dtype%item_size, 1), int64))
        if (stat /= ZARR_OK) return
        if (v < 0 .or. v > 2_int64**30) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'invalid elementsize')
            return
        end if
        self%elementsize = int(v)
    end subroutine shuffle_configure

    !> Shuffle.
    subroutine shuffle_encode(self, input, output, stat, errmsg)
        class(zarr_byte_shuffle_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call shuffle_run(self, input, .true., output, ZARR_ERR_ARGUMENT, stat, errmsg)
    end subroutine shuffle_encode

    !> Unshuffle.
    subroutine shuffle_decode(self, input, output, stat, errmsg)
        class(zarr_byte_shuffle_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call shuffle_run(self, input, .false., output, ZARR_ERR_CORRUPT, stat, errmsg)
    end subroutine shuffle_decode

    !> Shuffle or unshuffle; the data must be whole elements.
    subroutine shuffle_run(self, input, forward, output, code, stat, errmsg)
        class(zarr_byte_shuffle_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        logical, intent(in) :: forward  !! shuffle (else unshuffle)
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(in) :: code  !! error code for a partial element
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (self%elementsize <= 1) then
            output = input
            return
        end if
        if (mod(size(input), self%elementsize) /= 0) then
            call zarr_codec_fail(self%name, stat, errmsg, code, 'data is not a whole number of elements')
            return
        end if
        allocate(output(size(input)))
        if (forward) then
            call zarr_shuffle_bytes(self%elementsize, input, output)
        else
            call zarr_unshuffle_bytes(self%elementsize, input, output)
        end if
    end subroutine shuffle_run

    !> `{"elementsize": N}` (v2 `shuffle`, v3 `numcodecs.shuffle`).
    subroutine shuffle_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_byte_shuffle_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        spec%name = trim(merge('shuffle          ', 'numcodecs.shuffle', zarr_format == 2))
        spec%configuration = '{"elementsize": ' // zarr_itoa(int(self%elementsize, int64)) // '}'
        stat = ZARR_OK
    end subroutine shuffle_to_spec

    ! -------------------------------------------------------------------------
    ! packbits
    ! -------------------------------------------------------------------------

    !> No configuration; the chunks must hold booleans. In v3 the result is
    !> a 1-D array of `uint8`.
    subroutine packbits_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_packbits_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_dtype) :: u8
        call zarr_ignore(cfg)
        self%kind = merge(ZARR_CODEC_BYTES_BYTES, ZARR_CODEC_ARRAY_ARRAY, zarr_format == 2)
        stat = ZARR_OK
        if (repr%dtype%kind /= ZARR_KIND_BOOL) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'needs booleans, not ' // repr%dtype%name())
            return
        end if
        if (zarr_format == 3) then
            call zarr_dtype_from_name('uint8', u8, stat, errmsg)
            repr%shape = [1 + (product(repr%shape) + 7) / 8]
            repr%dtype = u8
            if (allocated(repr%fill)) repr%fill = [0_int8]
        end if
    end subroutine packbits_configure

    !> Pack.
    subroutine packbits_encode(self, input, output, stat, errmsg)
        class(zarr_packbits_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: n, k, byte
        call zarr_ignore(self, present(errmsg))
        n = size(input)
        allocate(output(1 + (n + 7) / 8), source=0_int8)
        output(1) = int(mod(8 - mod(n, 8), 8), int8)
        do k = 0, n - 1
            if (input(k + 1) /= 0) then
                byte = 2 + k / 8
                output(byte) = ior(output(byte), int(shiftl(1, 7 - mod(k, 8)), int8))
            end if
        end do
        stat = ZARR_OK
    end subroutine packbits_encode

    !> Unpack: bytes 0 and 1.
    subroutine packbits_decode(self, input, output, stat, errmsg)
        class(zarr_packbits_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: n, k, pad
        stat = ZARR_OK
        if (size(input) < 1) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'data too short')
            return
        end if
        pad = zarr_ubyte(input(1))
        n = 8 * (size(input) - 1) - pad
        if (pad > 7 .or. n < 0) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'invalid padding')
            return
        end if
        allocate(output(n))
        do k = 0, n - 1
            output(k + 1) = int(ibits(zarr_ubyte(input(2 + k / 8)), 7 - mod(k, 8), 1), int8)
        end do
    end subroutine packbits_decode

    !> v2 `{"id": "packbits"}`; v3 `numcodecs.packbits` with `{}`.
    subroutine packbits_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_packbits_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(self, present(errmsg))
        if (zarr_format == 2) then
            spec%name = 'packbits'
        else
            spec%name = 'numcodecs.packbits'
            spec%configuration = '{}'
        end if
        stat = ZARR_OK
    end subroutine packbits_to_spec

    ! -------------------------------------------------------------------------
    ! crc32, adler32, fletcher32
    ! -------------------------------------------------------------------------

    !> Which checksum, from the name; read `location` (not for fletcher32).
    subroutine checksum32_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_checksum32_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: location
        call zarr_ignore(repr, zarr_format)
        self%kind = ZARR_CODEC_BYTES_BYTES
        stat = ZARR_OK
        select case (self%name)
        case ('crc32', 'numcodecs.crc32');           self%algorithm = CRC32
        case ('adler32', 'numcodecs.adler32');       self%algorithm = ADLER32
        case default
            self%algorithm = FLETCHER32
            self%at_end = .true.
            return
        end select
        self%explicit = cfg%has('location')
        call cfg%get_string('location', location, stat, errmsg, 'start')
        if (stat /= ZARR_OK) return
        select case (location)
        case ('start'); self%at_end = .false.
        case ('end');   self%at_end = .true.
        case default
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'location must be "start" or "end"')
        end select
    end subroutine checksum32_configure

    !> The checksum of `data`.
    pure integer(int64) function checksum32(algorithm, data) result(c)
        integer, intent(in) :: algorithm  !! which checksum
        integer(int8), intent(in) :: data(:)  !! the data
        integer(int64) :: a, b, s1, s2
        integer :: i, n, block
        select case (algorithm)
        case (CRC32)
            c = crc32_update(0_int64, data)
        case (ADLER32)
            a = 1
            b = 0
            i = 0
            n = size(data)
            do while (i < n)
                block = min(n - i, 5552)   ! sums stay below 2**32
                do while (block > 0)
                    i = i + 1
                    a = a + zarr_ubyte(data(i))
                    b = b + a
                    block = block - 1
                end do
                a = mod(a, 65521_int64)
                b = mod(b, 65521_int64)
            end do
            c = ior(shiftl(b, 16), a)
        case default
            ! HDF5's H5_checksum_fletcher32: big-endian 16-bit words
            s1 = 0
            s2 = 0
            n = size(data) / 2
            i = 0
            do while (n > 0)
                block = min(n, 360)
                n = n - block
                do while (block > 0)
                    s1 = s1 + ior(shiftl(int(zarr_ubyte(data(i + 1)), int64), 8), int(zarr_ubyte(data(i + 2)), int64))
                    s2 = s2 + s1
                    i = i + 2
                    block = block - 1
                end do
                s1 = iand(s1, 65535_int64) + shiftr(s1, 16)
                s2 = iand(s2, 65535_int64) + shiftr(s2, 16)
            end do
            if (mod(size(data), 2) == 1) then
                s1 = s1 + shiftl(int(zarr_ubyte(data(size(data))), int64), 8)
                s2 = s2 + s1
                s1 = iand(s1, 65535_int64) + shiftr(s1, 16)
                s2 = iand(s2, 65535_int64) + shiftr(s2, 16)
            end if
            s1 = iand(s1, 65535_int64) + shiftr(s1, 16)
            s2 = iand(s2, 65535_int64) + shiftr(s2, 16)
            c = ior(shiftl(iand(s2, 65535_int64), 16), iand(s1, 65535_int64))
        end select
    end function checksum32

    !> Add the checksum.
    subroutine checksum32_encode(self, input, output, stat, errmsg)
        class(zarr_checksum32_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        if (self%at_end) then
            output = [input, zarr_put_le(checksum32(self%algorithm, input), 4)]
        else
            output = [zarr_put_le(checksum32(self%algorithm, input), 4), input]
        end if
        stat = ZARR_OK
    end subroutine checksum32_encode

    !> Check and remove the checksum.
    subroutine checksum32_decode(self, input, output, stat, errmsg)
        class(zarr_checksum32_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: stored
        integer :: n
        n = size(input)
        if (n < 4) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'data too short')
            return
        end if
        if (self%at_end) then
            output = input(1:n - 4)
            stored = zarr_get_le(input, n - 3, 4)
        else
            output = input(5:n)
            stored = zarr_get_le(input, 1, 4)
        end if
        if (stored /= checksum32(self%algorithm, output)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'checksum mismatch')
            return
        end if
        stat = ZARR_OK
    end subroutine checksum32_decode

    !> v2 `{"id": "crc32"}` and so on; v3 `numcodecs.crc32` with `{}`
    !> (`location` only if it was given).
    subroutine checksum32_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_checksum32_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: id
        call zarr_ignore(present(errmsg))
        select case (self%algorithm)
        case (CRC32);   id = 'crc32'
        case (ADLER32); id = 'adler32'
        case default;   id = 'fletcher32'
        end select
        if (zarr_format == 2) then
            spec%name = id
        else
            spec%name = 'numcodecs.' // id
            spec%configuration = '{}'
        end if
        if (self%explicit) spec%configuration = '{"location": "' // trim(merge('end  ', 'start', self%at_end)) // '"}'
        stat = ZARR_OK
    end subroutine checksum32_to_spec

end module zarr_codec_numcodecs
