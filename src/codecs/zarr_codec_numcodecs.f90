!> Codecs that come from numcodecs and are mostly met in Zarr v2 data: the
!> `delta` filter and the `lz4` compressor (in v3, `numcodecs.lz4`).
module zarr_codec_numcodecs
    use, intrinsic :: ieee_exceptions, only: ieee_get_halting_mode, ieee_set_halting_mode, ieee_usual, &
        ieee_support_halting, ieee_overflow, ieee_invalid, ieee_divide_by_zero
    use zarr_kinds
    use zarr_data_types
    use zarr_meta, only: zarr_codec_spec
    use zarr_codec_base
    use zarr_lz4, only: zarr_lz4_compress, zarr_lz4_decompress, zarr_lz4_bound
    implicit none
    private

    !> `delta` (v2 filter): the first element, then the difference of each
    !> element from the one before, in the same integer or float type.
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

contains

    ! -------------------------------------------------------------------------
    ! delta
    ! -------------------------------------------------------------------------

    !> Read `dtype` (a NumPy typestr; default the array's) and `astype`
    !> (which must be the same type).
    subroutine delta_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_delta_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: s, astype
        type(zarr_dtype) :: dt
        self%kind = ZARR_CODEC_BYTES_BYTES
        if (zarr_format /= 2) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only supported in Zarr v2')
            return
        end if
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
    end subroutine delta_configure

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
            swap = (self%dtype%endian == ZARR_ENDIAN_BIG) .eqv. ZARR_LITTLE_ENDIAN_HOST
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
            if (self%dtype%endian == ZARR_ENDIAN_BIG) call zarr_byteswap(x, w)
            if (encode) then
                do i = n, 2, -1
                    call add(x((i - 1) * w + 1 : i * w), x((i - 2) * w + 1 : (i - 1) * w), -1)
                end do
            else
                do i = 2, n
                    call add(x((i - 1) * w + 1 : i * w), x((i - 2) * w + 1 : (i - 1) * w), 1)
                end do
            end if
            if (self%dtype%endian == ZARR_ENDIAN_BIG) call zarr_byteswap(x, w)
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

    !> `{"id": "delta", "dtype": ..., "astype": ...}` (v2 only).
    subroutine delta_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_delta_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        if (zarr_format /= 2) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only supported in Zarr v2')
            return
        end if
        spec%name = 'delta'
        spec%configuration = '{"dtype": "' // self%dtype%typestr() // '", "astype": "' // self%dtype%typestr() // '"}'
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
        integer(int8), allocatable :: block(:)
        if (size(input, kind=int64) > 2147483647_int64 - 4) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'chunks are limited to 2 GiB')
            return
        end if
        call zarr_lz4_compress(input, block, self%acceleration)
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

end module zarr_codec_numcodecs
