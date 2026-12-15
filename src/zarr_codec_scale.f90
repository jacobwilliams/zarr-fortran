!> The numcodecs filters that change numbers: `fixedscaleoffset`,
!> `quantize`, `bitround` and `astype`.
!>
!> In Zarr v2 they are filters (bytes→bytes here: they read the elements in
!> the byte order of their `dtype`); in v3 they are the array→array codecs
!> `numcodecs.fixedscaleoffset` and so on, which see elements in native byte
!> order. Each computes as numcodecs does: NumPy's rounding (half to even),
!> float32 arithmetic for float32 data, truncation toward zero when floats
!> become integers, and wrapping when integers become narrower integers. A
!> value that cannot become an integer of the target type (out of range, or
!> not finite) is an error, where NumPy's result is undefined.
module zarr_codec_scale
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_rint, ieee_value, ieee_positive_inf, &
        ieee_negative_inf
    use, intrinsic :: ieee_exceptions, only: ieee_get_halting_mode, ieee_set_halting_mode, ieee_usual, &
        ieee_support_halting, ieee_overflow, ieee_invalid, ieee_divide_by_zero
    use zarr_kinds
    use zarr_data_types
    use zarr_meta, only: zarr_codec_spec
    use zarr_codec_base
    implicit none
    private

    !> `fixedscaleoffset`: `round((x - offset) * scale)` as `astype`;
    !> decoded as `y / scale + offset` in `dtype`.
    type, extends(zarr_codec), public :: zarr_fixedscaleoffset_codec
        real(real64) :: scale = 1      !! the scale
        real(real64) :: offset = 0     !! the offset
        logical :: scale_int = .true.  !! `scale` was written as an integer
        logical :: offset_int = .true. !! `offset` was written as an integer
        type(zarr_dtype) :: dtype      !! the elements' type
        type(zarr_dtype) :: astype     !! the encoded elements' type
    contains
        procedure :: configure => fso_configure
        procedure :: encode => fso_encode
        procedure :: decode => fso_decode
        procedure :: to_spec => fso_to_spec
    end type zarr_fixedscaleoffset_codec

    !> `quantize`: floats rounded to a multiple of a power of two near
    !> 10**-digits, as `astype`. Decoding only converts back.
    type, extends(zarr_codec), public :: zarr_quantize_codec
        integer :: digits = 0       !! decimal digits to keep
        type(zarr_dtype) :: dtype   !! the elements' type (a float type)
        type(zarr_dtype) :: astype  !! the encoded elements' type (a float type)
    contains
        procedure :: configure => quantize_configure
        procedure :: encode => quantize_encode
        procedure :: decode => quantize_decode
        procedure :: to_spec => quantize_to_spec
    end type zarr_quantize_codec

    !> `bitround`: floats keep `keepbits` bits of their mantissa, rounded
    !> half to even. Decoding does nothing.
    type, extends(zarr_codec), public :: zarr_bitround_codec
        integer :: keepbits = 0     !! mantissa bits kept
        type(zarr_dtype) :: dtype   !! the elements' type (a float type)
    contains
        procedure :: configure => bitround_configure
        procedure :: encode => bitround_encode
        procedure :: decode => bitround_decode
        procedure :: to_spec => bitround_to_spec
    end type zarr_bitround_codec

    !> `astype`: elements of `decode_dtype` stored as `encode_dtype`.
    type, extends(zarr_codec), public :: zarr_astype_codec
        type(zarr_dtype) :: encode_dtype  !! the stored elements' type
        type(zarr_dtype) :: decode_dtype  !! the elements' type
    contains
        procedure :: configure => astype_configure
        procedure :: encode => astype_encode
        procedure :: decode => astype_decode
        procedure :: to_spec => astype_to_spec
    end type zarr_astype_codec

    ! Largest float32 and float16 magnitudes that do not round to infinity.
    real(real64), parameter :: F32_LIMIT = (2.0_real64 - 2.0_real64**(-24)) * 2.0_real64**127
    real(real64), parameter :: F16_LIMIT = 65520.0_real64

contains

    ! -------------------------------------------------------------------------
    ! shared
    ! -------------------------------------------------------------------------

    !> Read a type member (a NumPy typestr; `default` if absent): an integer
    !> or float type, native byte order in v3.
    subroutine get_type(cfg, name, default, zarr_format, dt, stat, errmsg)
        type(zarr_codec_config), intent(inout) :: cfg  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        type(zarr_dtype), intent(in) :: default  !! type when absent (kind 0: required)
        integer, intent(in) :: zarr_format  !! 2 or 3
        type(zarr_dtype), intent(out) :: dt  !! the type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: s
        if (default%kind == 0) then
            call cfg%get_string(name, s, stat, errmsg)
        else
            call cfg%get_string(name, s, stat, errmsg, zarr_numpy_str(default))
        end if
        if (stat /= ZARR_OK) return
        call zarr_dtype_from_typestr(s, dt, stat, errmsg)
        if (stat /= ZARR_OK) then
            call zarr_codec_fail(cfg%codec, stat, errmsg, ZARR_ERR_METADATA, '"' // name // '": invalid type "' // s // '"')
            return
        end if
        if (.not. any(dt%kind == [ZARR_KIND_INT, ZARR_KIND_UINT, ZARR_KIND_FLOAT])) then
            call zarr_codec_fail(cfg%codec, stat, errmsg, ZARR_ERR_UNSUPPORTED, '"' // name // '": type ' // s)
            return
        end if
        if (zarr_format == 3) dt%endian = ZARR_ENDIAN_NONE
    end subroutine get_type

    !> Check that a codec's input type is that of the chunks.
    subroutine check_input(name, dt, repr, stat, errmsg)
        character(len=*), intent(in) :: name  !! the codec
        type(zarr_dtype), intent(in) :: dt  !! the codec's input type
        type(zarr_chunk_repr), intent(in) :: repr  !! the chunks
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (dt%kind /= repr%dtype%kind .or. dt%item_size /= repr%dtype%item_size) &
            call zarr_codec_fail(name, stat, errmsg, ZARR_ERR_METADATA, 'type ' // dt%name() // &
                ' does not match the chunks (' // repr%dtype%name() // ')')
    end subroutine check_input

    !> The codec's kind for a format: bytes→bytes filter in v2, array→array in v3.
    pure integer function filter_kind(zarr_format)
        integer, intent(in) :: zarr_format  !! 2 or 3
        filter_kind = merge(ZARR_CODEC_BYTES_BYTES, ZARR_CODEC_ARRAY_ARRAY, zarr_format == 2)
    end function filter_kind

    !> A configuration number: an integer if it was one, else a real.
    function number_text(x, integral) result(s)
        real(real64), intent(in) :: x  !! the value
        logical, intent(in) :: integral  !! write it as an integer
        character(len=:), allocatable :: s  !! JSON text
        character(len=40) :: buf
        if (integral) then
            s = zarr_itoa(int(x, int64))
        else
            write(buf, '(g0)') x
            s = trim(adjustl(buf))
            if (s(1:1) == '.') s = '0' // s
            if (s(1:min(2, len(s))) == '-.') s = '-0' // s(2:)
        end if
    end function number_text

    !> Stop floating-point exceptions from halting (overflow gives infinities
    !> as in NumPy); `saved` restores them.
    subroutine quiet_start(saved, can)
        logical, intent(out) :: saved(size(ieee_usual))  !! the halting modes before
        logical, intent(out) :: can  !! halting can be controlled
        can = ieee_support_halting(ieee_overflow) .and. ieee_support_halting(ieee_invalid) .and. &
            ieee_support_halting(ieee_divide_by_zero)
        saved = .false.
        if (can) then
            call ieee_get_halting_mode(ieee_usual, saved)
            call ieee_set_halting_mode(ieee_usual, .false.)
        end if
    end subroutine quiet_start

    !> Restore the halting modes `quiet_start` saved.
    subroutine quiet_end(saved, can)
        logical, intent(in) :: saved(size(ieee_usual))  !! the halting modes before
        logical, intent(in) :: can  !! halting can be controlled
        if (can) call ieee_set_halting_mode(ieee_usual, saved)
    end subroutine quiet_end

    !> Integer elements of `dt` as int64 (uint64 as its bit pattern).
    subroutine to_int(dt, b, v)
        type(zarr_dtype), intent(in) :: dt  !! an integer type
        integer(int8), intent(in) :: b(:)  !! its elements
        integer(int64), allocatable, intent(out) :: v(:)  !! the values
        integer(int8), allocatable :: c(:)
        integer(int64) :: n
        integer :: w
        w = dt%item_size
        c = b
        if (zarr_swapped(dt)) call zarr_byteswap(c, w)
        n = size(c, kind=int64) / w
        select case (w)
        case (1); v = int(c, int64)
        case (2); v = int(transfer(c, 0_int16, n), int64)
        case (4); v = int(transfer(c, 0_int32, n), int64)
        case default; v = transfer(c, 0_int64, n)
        end select
        if (dt%kind == ZARR_KIND_UINT .and. w < 8) v = iand(v, 2_int64**(8 * w) - 1)
    end subroutine to_int

    !> Elements of `dt` as reals.
    subroutine to_real(dt, b, x)
        type(zarr_dtype), intent(in) :: dt  !! an integer or float type
        integer(int8), intent(in) :: b(:)  !! its elements
        real(real64), allocatable, intent(out) :: x(:)  !! the values
        integer(int8), allocatable :: c(:)
        integer(int64), allocatable :: v(:)
        integer(int64) :: n
        integer :: w
        w = dt%item_size
        if (dt%kind /= ZARR_KIND_FLOAT) then
            call to_int(dt, b, v)
            x = real(v, real64)
            if (dt%kind == ZARR_KIND_UINT .and. w == 8) where (v < 0) x = x + 2.0_real64**64
            return
        end if
        c = b
        if (zarr_swapped(dt)) call zarr_byteswap(c, w)
        n = size(c, kind=int64) / w
        select case (w)
        case (2); x = real(zarr_half_to_real32(transfer(c, 0_int16, n)), real64)
        case (4); x = real(transfer(c, 0.0_real32, n), real64)
        case default; x = transfer(c, 0.0_real64, n)
        end select
    end subroutine to_real

    !> Values as integer elements of `dt`, wrapping modulo 2**(8*size) as
    !> NumPy's `astype` does.
    subroutine from_int(v, dt, b)
        integer(int64), intent(in) :: v(:)  !! the values
        type(zarr_dtype), intent(in) :: dt  !! an integer type
        integer(int8), allocatable, intent(out) :: b(:)  !! its elements
        integer(int64), allocatable :: u(:)
        integer :: w
        w = dt%item_size
        u = v
        if (w < 8) then
            u = iand(u, 2_int64**(8 * w) - 1)
            where (u >= 2_int64**(8 * w - 1)) u = u - 2_int64**(8 * w)
        end if
        allocate(b(size(v) * w))
        select case (w)
        case (1); b = int(u, int8)
        case (2); b = transfer(int(u, int16), b)
        case (4); b = transfer(int(u, int32), b)
        case default; b = transfer(u, b)
        end select
        if (zarr_swapped(dt)) call zarr_byteswap(b, w)
    end subroutine from_int

    !> Values as elements of `dt`: floats rounded to nearest (beyond the
    !> range: infinities), integers truncated toward zero. `bad` is the first
    !> value that is not finite or does not fit an integer type, 0 if none.
    subroutine from_real(x, dt, b, bad)
        real(real64), intent(in) :: x(:)  !! the values
        type(zarr_dtype), intent(in) :: dt  !! an integer or float type
        integer(int8), allocatable, intent(out) :: b(:)  !! its elements
        integer(int64), intent(out) :: bad  !! first value that does not fit (1-based), or 0
        integer(int64), allocatable :: v(:)
        real(real32), allocatable :: f(:)
        real(real64) :: t, lo, hi
        integer(int64) :: k
        integer :: w
        w = dt%item_size
        bad = 0
        if (dt%kind == ZARR_KIND_FLOAT) then
            select case (w)
            case (2)
                b = transfer(zarr_real64_to_half(x), [0_int8])
            case (4)
                allocate(f(size(x)))
                do k = 1, size(x, kind=int64)
                    if (.not. ieee_is_finite(x(k))) then
                        f(k) = real(x(k), real32)
                    else if (x(k) >= F32_LIMIT) then
                        f(k) = ieee_value(f(k), ieee_positive_inf)
                    else if (x(k) <= -F32_LIMIT) then
                        f(k) = ieee_value(f(k), ieee_negative_inf)
                    else
                        f(k) = real(x(k), real32)
                    end if
                end do
                b = transfer(f, [0_int8])
            case default
                b = transfer(x, [0_int8])
            end select
            if (zarr_swapped(dt)) call zarr_byteswap(b, w)
            return
        end if
        if (dt%kind == ZARR_KIND_UINT) then
            lo = -1
            hi = 2.0_real64**(8 * w)
        else
            lo = -2.0_real64**(8 * w - 1) - 1
            hi = 2.0_real64**(8 * w - 1)
        end if
        allocate(v(size(x)))
        do k = 1, size(x, kind=int64)
            if (.not. ieee_is_finite(x(k))) then
                bad = k
                exit
            end if
            t = aint(x(k))
            if (t <= lo .or. t >= hi) then
                bad = k
                exit
            end if
            if (t >= 2.0_real64**63) then
                v(k) = int(t - 2.0_real64**64, int64)
            else
                v(k) = int(t, int64)
            end if
        end do
        if (bad /= 0) then
            allocate(b(0))
            return
        end if
        call from_int(v, dt, b)
    end subroutine from_real

    !> `x` in float type `dt`, with values beyond its range as infinities
    !> (what arithmetic in that type gives).
    elemental function overflowed(x, dt) result(y)
        real(real64), intent(in) :: x  !! the value
        type(zarr_dtype), intent(in) :: dt  !! a float type
        real(real64) :: y  !! `x`, or an infinity
        real(real64) :: limit
        y = x
        if (.not. ieee_is_finite(x) .or. dt%item_size == 8) return
        limit = merge(F32_LIMIT, F16_LIMIT, dt%item_size == 4)
        if (x >= limit) y = ieee_value(y, ieee_positive_inf)
        if (x <= -limit) y = ieee_value(y, ieee_negative_inf)
    end function overflowed

    !> Fail: element `k` does not fit `dt`.
    subroutine not_fit(name, k, dt, code, stat, errmsg)
        character(len=*), intent(in) :: name  !! the codec
        integer(int64), intent(in) :: k  !! the element, 1-based
        type(zarr_dtype), intent(in) :: dt  !! the type
        integer, intent(in) :: code  !! the error code
        integer, intent(out) :: stat  !! set to `code`
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message
        ! One thread at a time: chunks are encoded in parallel, and `name` has a
        ! `character(len=:), allocatable` result (see `zarr_itoa`).
        !$omp critical (zarr_text)
        call zarr_codec_fail(name, stat, errmsg, code, 'element ' // zarr_itoa(k) // ' is not finite or out of the range of ' &
            // dt%name())
        !$omp end critical (zarr_text)
    end subroutine not_fit

    !> Check that the data is a whole number of elements of `dt`.
    subroutine check_whole(name, dt, input, stat, errmsg)
        character(len=*), intent(in) :: name  !! the codec
        type(zarr_dtype), intent(in) :: dt  !! the element type
        integer(int8), intent(in) :: input(:)  !! the data
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (mod(size(input, kind=int64), int(dt%item_size, int64)) /= 0) &
            call zarr_codec_fail(name, stat, errmsg, ZARR_ERR_CORRUPT, 'data is not a whole number of elements')
    end subroutine check_whole

    !> `name` for a format: the v2 `id`, or `numcodecs.<id>` in v3.
    pure function codec_name(id, zarr_format) result(s)
        character(len=*), intent(in) :: id  !! the numcodecs id
        integer, intent(in) :: zarr_format  !! 2 or 3
        character(len=:), allocatable :: s  !! the name
        if (zarr_format == 2) then
            s = id
        else
            s = 'numcodecs.' // id
        end if
    end function codec_name

    ! -------------------------------------------------------------------------
    ! fixedscaleoffset
    ! -------------------------------------------------------------------------

    !> Read `scale`, `offset`, `dtype` (default: the chunks' type) and
    !> `astype` (default `dtype`).
    subroutine fso_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_fixedscaleoffset_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        self%kind = filter_kind(zarr_format)
        call cfg%get_number('scale', self%scale, self%scale_int, stat, errmsg)
        if (stat /= ZARR_OK) return
        call cfg%get_number('offset', self%offset, self%offset_int, stat, errmsg)
        if (stat /= ZARR_OK) return
        call get_type(cfg, 'dtype', repr%dtype, zarr_format, self%dtype, stat, errmsg)
        if (stat /= ZARR_OK) return
        call get_type(cfg, 'astype', self%dtype, zarr_format, self%astype, stat, errmsg)
        if (stat /= ZARR_OK) return
        call check_input(self%name, self%dtype, repr, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (self%scale == 0 .or. .not. ieee_is_finite(self%scale) .or. .not. ieee_is_finite(self%offset)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'scale and offset must be finite, scale not 0')
            return
        end if
        repr%dtype = self%astype
    end subroutine fso_configure

    !> Scale, offset and round.
    subroutine fso_encode(self, input, output, stat, errmsg)
        class(zarr_fixedscaleoffset_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        real(real64), allocatable :: x(:)
        integer(int64), allocatable :: v(:)
        integer(int64) :: bad
        logical :: saved(size(ieee_usual)), can
        call check_whole(self%name, self%dtype, input, stat, errmsg)
        if (stat /= ZARR_OK) return
        call quiet_start(saved, can)
        if (self%dtype%kind /= ZARR_KIND_FLOAT .and. self%scale_int .and. self%offset_int) then
            ! NumPy keeps integers: exact
            call to_int(self%dtype, input, v)
            x = real((v - int(self%offset, int64)) * int(self%scale, int64), real64)
        else if (self%dtype%kind == ZARR_KIND_FLOAT .and. self%dtype%item_size == 4) then
            ! float32 data: float32 arithmetic
            call to_real(self%dtype, input, x)
            x = real(ieee_rint((real(x, real32) - real(self%offset, real32)) * real(self%scale, real32)), real64)
        else
            call to_real(self%dtype, input, x)
            x = ieee_rint((x - self%offset) * self%scale)
        end if
        call quiet_end(saved, can)
        call from_real(x, self%astype, output, bad)
        if (bad /= 0) call not_fit(self%name, bad, self%astype, ZARR_ERR_ARGUMENT, stat, errmsg)
    end subroutine fso_encode

    !> Unscale.
    subroutine fso_decode(self, input, output, stat, errmsg)
        class(zarr_fixedscaleoffset_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        real(real64), allocatable :: x(:)
        integer(int64) :: bad
        logical :: saved(size(ieee_usual)), can
        call check_whole(self%name, self%astype, input, stat, errmsg)
        if (stat /= ZARR_OK) return
        call to_real(self%astype, input, x)
        call quiet_start(saved, can)
        if (self%astype%kind == ZARR_KIND_FLOAT .and. self%astype%item_size == 4) then
            x = real(real(x, real32) / real(self%scale, real32) + real(self%offset, real32), real64)
        else
            x = x / self%scale + self%offset
        end if
        call quiet_end(saved, can)
        call from_real(x, self%dtype, output, bad)
        if (bad /= 0) call not_fit(self%name, bad, self%dtype, ZARR_ERR_CORRUPT, stat, errmsg)
    end subroutine fso_decode

    !> v2 `{"id": "fixedscaleoffset", "scale", "offset", "dtype", "astype"}`;
    !> v3 `numcodecs.fixedscaleoffset`.
    subroutine fso_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_fixedscaleoffset_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        spec%name = codec_name('fixedscaleoffset', zarr_format)
        spec%configuration = '{"scale": ' // number_text(self%scale, self%scale_int) // ', "offset": ' // &
            number_text(self%offset, self%offset_int) // ', "dtype": "' // zarr_numpy_str(self%dtype) // &
            '", "astype": "' // zarr_numpy_str(self%astype) // '"}'
        stat = ZARR_OK
    end subroutine fso_to_spec

    ! -------------------------------------------------------------------------
    ! quantize
    ! -------------------------------------------------------------------------

    !> Read `digits`, `dtype` (default: the chunks' type) and `astype`
    !> (default `dtype`); both float types, and the same in v3.
    subroutine quantize_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_quantize_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: d
        self%kind = filter_kind(zarr_format)
        call cfg%get_int('digits', d, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (abs(d) > 300) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'digits out of range')
            return
        end if
        self%digits = int(d)
        call get_type(cfg, 'dtype', repr%dtype, zarr_format, self%dtype, stat, errmsg)
        if (stat /= ZARR_OK) return
        call get_type(cfg, 'astype', self%dtype, zarr_format, self%astype, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (self%dtype%kind /= ZARR_KIND_FLOAT .or. self%astype%kind /= ZARR_KIND_FLOAT) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'only float types can be quantized')
            return
        end if
        call check_input(self%name, self%dtype, repr, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (zarr_format == 3 .and. self%astype%item_size /= self%dtype%item_size) then
            ! zarr-python's numcodecs.quantize keeps the chunk's type, so it
            ! cannot read what such a codec writes
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'astype other than dtype in v3')
            return
        end if
        repr%dtype = self%astype
    end subroutine quantize_configure

    !> Round to a multiple of 2**-bits, the power of two just finer than
    !> 10**-digits.
    subroutine quantize_encode(self, input, output, stat, errmsg)
        class(zarr_quantize_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        real(real64), allocatable :: x(:)
        real(real64) :: e, scale
        integer(int64) :: bad
        logical :: saved(size(ieee_usual)), can
        call check_whole(self%name, self%dtype, input, stat, errmsg)
        if (stat /= ZARR_OK) return
        ! as numcodecs computes it
        e = log10(10.0_real64**real(-self%digits, real64))
        if (e < 0) then
            e = floor(e)
        else
            e = ceiling(e)
        end if
        scale = 2.0_real64**ceiling(log(10.0_real64**(-e)) / log(2.0_real64))
        call to_real(self%dtype, input, x)
        call quiet_start(saved, can)
        ! scaling by a power of two is exact, but overflows in the data's type
        x = ieee_rint(overflowed(scale * x, self%dtype)) / scale
        call quiet_end(saved, can)
        call from_real(x, self%astype, output, bad)
    end subroutine quantize_encode

    !> Convert back to `dtype`.
    subroutine quantize_decode(self, input, output, stat, errmsg)
        class(zarr_quantize_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        real(real64), allocatable :: x(:)
        integer(int64) :: bad
        call check_whole(self%name, self%astype, input, stat, errmsg)
        if (stat /= ZARR_OK) return
        call to_real(self%astype, input, x)
        call from_real(x, self%dtype, output, bad)
    end subroutine quantize_decode

    !> v2 `{"id": "quantize", "digits", "dtype", "astype"}`; v3
    !> `numcodecs.quantize` (`astype` only if it differs).
    subroutine quantize_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_quantize_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        spec%name = codec_name('quantize', zarr_format)
        spec%configuration = '{"digits": ' // zarr_itoa(int(self%digits, int64)) // ', "dtype": "' // &
            zarr_numpy_str(self%dtype) // '"'
        if (zarr_format == 2 .or. self%astype%item_size /= self%dtype%item_size) &
            spec%configuration = spec%configuration // ', "astype": "' // zarr_numpy_str(self%astype) // '"'
        spec%configuration = spec%configuration // '}'
        stat = ZARR_OK
    end subroutine quantize_to_spec

    ! -------------------------------------------------------------------------
    ! bitround
    ! -------------------------------------------------------------------------

    !> Read `keepbits`; the chunks must hold floats.
    subroutine bitround_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_bitround_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: k
        self%kind = filter_kind(zarr_format)
        call cfg%get_int('keepbits', k, stat, errmsg)
        if (stat /= ZARR_OK) return
        self%dtype = repr%dtype
        if (zarr_format == 3) self%dtype%endian = ZARR_ENDIAN_NONE
        if (self%dtype%kind /= ZARR_KIND_FLOAT) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'only floats can be bit-rounded, not ' // &
                self%dtype%name())
            return
        end if
        if (k < 0 .or. k > mantissa_bits(self%dtype)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'keepbits must be 0 to ' // &
                zarr_itoa(int(mantissa_bits(self%dtype), int64)) // ' for ' // self%dtype%name())
            return
        end if
        self%keepbits = int(k)
    end subroutine bitround_configure

    !> Bits of the mantissa of a float type.
    pure integer function mantissa_bits(dt)
        type(zarr_dtype), intent(in) :: dt  !! a float type
        select case (dt%item_size)
        case (2); mantissa_bits = 10
        case (4); mantissa_bits = 23
        case default; mantissa_bits = 52
        end select
    end function mantissa_bits

    !> Round the mantissas, as numcodecs does on the integers with the same bits.
    subroutine bitround_encode(self, input, output, stat, errmsg)
        class(zarr_bitround_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_dtype) :: it
        integer(int64), allocatable :: v(:)
        integer(int64) :: add, mask
        integer :: maskbits, k
        call check_whole(self%name, self%dtype, input, stat, errmsg)
        if (stat /= ZARR_OK) return
        maskbits = mantissa_bits(self%dtype) - self%keepbits
        if (maskbits == 0) then
            output = input
            return
        end if
        it = self%dtype
        it%kind = ZARR_KIND_INT
        call to_int(it, input, v)
        mask = shiftl(-1_int64, maskbits)
        do k = 1, size(v)
            add = iand(shifta(v(k), maskbits), 1_int64) + shiftl(1_int64, maskbits - 1) - 1
            if (v(k) > huge(v(k)) - add) then
                v(k) = (v(k) - huge(v(k)) - 1) + add + (-huge(v(k)) - 1)  ! wraps, as NumPy
            else
                v(k) = v(k) + add
            end if
            v(k) = iand(v(k), mask)
        end do
        call from_int(v, it, output)
    end subroutine bitround_encode

    !> Nothing to undo.
    subroutine bitround_decode(self, input, output, stat, errmsg)
        class(zarr_bitround_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(self, present(errmsg))
        output = input
        stat = ZARR_OK
    end subroutine bitround_decode

    !> `{"keepbits": K}` (v2 `bitround`, v3 `numcodecs.bitround`).
    subroutine bitround_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_bitround_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        spec%name = codec_name('bitround', zarr_format)
        spec%configuration = '{"keepbits": ' // zarr_itoa(int(self%keepbits, int64)) // '}'
        stat = ZARR_OK
    end subroutine bitround_to_spec

    ! -------------------------------------------------------------------------
    ! astype
    ! -------------------------------------------------------------------------

    !> Read `encode_dtype` and `decode_dtype` (default: the chunks' type).
    subroutine astype_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_astype_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_dtype) :: required
        self%kind = filter_kind(zarr_format)
        call get_type(cfg, 'encode_dtype', required, zarr_format, self%encode_dtype, stat, errmsg)
        if (stat /= ZARR_OK) return
        call get_type(cfg, 'decode_dtype', repr%dtype, zarr_format, self%decode_dtype, stat, errmsg)
        if (stat /= ZARR_OK) return
        call check_input(self%name, self%decode_dtype, repr, stat, errmsg)
        if (stat /= ZARR_OK) return
        repr%dtype = self%encode_dtype
    end subroutine astype_configure

    !> Elements of `from` as elements of `to`, as NumPy's `astype`.
    subroutine cast(name, from, to, input, output, code, stat, errmsg)
        character(len=*), intent(in) :: name  !! the codec
        type(zarr_dtype), intent(in) :: from  !! the elements' type
        type(zarr_dtype), intent(in) :: to  !! the type to make
        integer(int8), intent(in) :: input(:)  !! the elements
        integer(int8), allocatable, intent(out) :: output(:)  !! as `to`
        integer, intent(in) :: code  !! error code for values that do not fit
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        real(real64), allocatable :: x(:)
        integer(int64), allocatable :: v(:)
        integer(int64) :: bad
        call check_whole(name, from, input, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (from%kind /= ZARR_KIND_FLOAT .and. to%kind /= ZARR_KIND_FLOAT) then
            call to_int(from, input, v)
            call from_int(v, to, output)
        else
            call to_real(from, input, x)
            call from_real(x, to, output, bad)
            if (bad /= 0) call not_fit(name, bad, to, code, stat, errmsg)
        end if
    end subroutine cast

    !> To `encode_dtype`.
    subroutine astype_encode(self, input, output, stat, errmsg)
        class(zarr_astype_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call cast(self%name, self%decode_dtype, self%encode_dtype, input, output, ZARR_ERR_ARGUMENT, stat, errmsg)
    end subroutine astype_encode

    !> Back to `decode_dtype`.
    subroutine astype_decode(self, input, output, stat, errmsg)
        class(zarr_astype_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call cast(self%name, self%encode_dtype, self%decode_dtype, input, output, ZARR_ERR_CORRUPT, stat, errmsg)
    end subroutine astype_decode

    !> `{"encode_dtype", "decode_dtype"}` (v2 `astype`, v3 `numcodecs.astype`).
    subroutine astype_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_astype_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        spec%name = codec_name('astype', zarr_format)
        spec%configuration = '{"encode_dtype": "' // zarr_numpy_str(self%encode_dtype) // '", "decode_dtype": "' // &
            zarr_numpy_str(self%decode_dtype) // '"}'
        stat = ZARR_OK
    end subroutine astype_to_spec

end module zarr_codec_scale
