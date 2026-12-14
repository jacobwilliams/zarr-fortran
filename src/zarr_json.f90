!> JSON helpers over json-fortran: shared parser settings, error translation,
!> and fill values in every form the Zarr specifications allow.
!>
!> Fill values are kept as the bytes of one element in native byte order, so
!> filling a missing chunk is a plain copy. Floating-point specials (NaN,
!> infinities) are handled as bit patterns, never through arithmetic, so NaN
!> payloads survive and nothing raises a floating-point exception.
module zarr_json
    use zarr_kinds
    use zarr_data_types
    use json_module, only: json_core, json_value, json_IK, json_RK, json_LK, json_CK, &
        json_null, json_object, json_array, json_logical, json_integer, json_real, json_string
    implicit none
    private

    ! json-fortran must be built with 64-bit integers (its `int64` fpm feature,
    ! or -DINT64). If this line fails to compile ("Kind -1 not supported"),
    ! json-fortran was built with smaller integers: a project that lists
    ! json-fortran itself must ask for `features = ["int64"]` too.
    integer(kind=merge(int64, -1, storage_size(0_json_IK) == 64)), parameter :: &
        json_fortran_needs_int64 = 0

    public :: json_core, json_value, json_IK, json_RK, json_LK, json_CK
    public :: json_null, json_object, json_array, json_logical, json_integer, json_real, json_string

    public :: zarr_json_init, zarr_json_check, zarr_json_type, zarr_json_compact
    public :: zarr_fill_from_json, zarr_fill_to_json
    public :: zarr_int_to_bytes, zarr_bytes_to_int

contains

    !> Settings every parser and writer in the library uses. Integers that do
    !> not fit in 64 bits are read as reals (rather than failing the whole
    !> document), so callers can report them precisely.
    subroutine zarr_json_init(json, compact)
        type(json_core), intent(inout) :: json  !! parser to set up
        logical, intent(in), optional :: compact  !! write without spaces or newlines (default: indented)
        logical :: no_space
        no_space = .false.
        if (present(compact)) no_space = compact
        if (no_space) then
            call json%initialize(strict_integer_type_checking=.false., no_whitespace=.true.)
        else
            call json%initialize(strict_integer_type_checking=.false., spaces_per_tab=2_json_IK)
        end if
    end subroutine zarr_json_init

    !> JSON text written again without spaces or newlines (unchanged if it
    !> does not parse).
    function zarr_json_compact(text) result(compact)
        character(len=*), intent(in) :: text  !! JSON text
        character(len=:), allocatable :: compact
        type(json_core) :: json
        type(json_value), pointer :: p
        character(kind=json_CK, len=:), allocatable :: out
        call zarr_json_init(json, compact=.true.)
        call json%deserialize(p, text)
        if (json%failed()) then
            call json%clear_exceptions()
            compact = text
        else
            call json%serialize(p, out)
            compact = out
        end if
        call json%destroy(p)
    end function zarr_json_compact

    !> If json-fortran reported an error, clear it and return it as
    !> `ZARR_ERR_METADATA` with `context` in front of the message.
    subroutine zarr_json_check(json, context, stat, errmsg)
        type(json_core), intent(inout) :: json  !! parser to check, whose exception is then cleared
        character(len=*), intent(in) :: context  !! what was being parsed or written, for the message
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        logical(json_LK) :: ok
        character(kind=json_CK, len=:), allocatable :: msg
        stat = ZARR_OK
        if (.not. json%failed()) return
        call json%check_for_errors(ok, msg)
        call json%clear_exceptions()
        call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, context // ': ' // first_line(msg))
    end subroutine zarr_json_check

    !> JSON type of a value (`json_null`, `json_object`, ...).
    function zarr_json_type(json, p) result(t)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(in) :: p  !! a JSON value
        integer :: t
        integer(json_IK) :: var_type
        call json%info(p, var_type=var_type)
        t = int(var_type)
    end function zarr_json_type

    !> The first line of a message (json-fortran's can be long).
    pure function first_line(s) result(r)
        character(len=*), intent(in) :: s  !! text
        character(len=:), allocatable :: r
        integer :: i
        i = index(s, new_line('a'))
        if (i > 0) then
            r = s(1:i-1)
        else
            r = s
        end if
    end function first_line

    ! ---- fill values: JSON -> bytes -----------------------------------------

    !> Fill value of data type `dt` from JSON value `p`, as the native bytes of
    !> one element. `zarr_format` selects which forms are allowed (v3 adds hex
    !> bit patterns for floats). `null` must be handled by the caller (v2 only).
    subroutine zarr_fill_from_json(json, p, dt, zarr_format, fill, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(in) :: p  !! the JSON fill value
        type(zarr_dtype), intent(in) :: dt  !! the data type
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3 (hex forms are v3 only)
        integer(int8), allocatable, intent(out) :: fill(:)  !! the fill value: one element in native byte order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(json_value), pointer :: part
        integer(int8), allocatable :: re(:), im(:)
        integer(json_IK) :: n
        logical(json_LK) :: lval

        stat = ZARR_OK
        select case (dt%kind)
        case (ZARR_KIND_BOOL)
            if (zarr_json_type(json, p) /= json_logical) then
                call bad('a boolean')
                return
            end if
            call json%get(p, lval)
            fill = [merge(1_int8, 0_int8, logical(lval))]
        case (ZARR_KIND_INT, ZARR_KIND_UINT)
            call integer_fill(json, p, dt, fill, stat, errmsg)
        case (ZARR_KIND_FLOAT)
            call float_fill(json, p, dt%item_size, zarr_format, fill, stat, errmsg)
        case (ZARR_KIND_COMPLEX)
            call json%info(p, n_children=n)
            if (zarr_json_type(json, p) /= json_array .or. n /= 2) then
                call bad('an array [real, imaginary]')
                return
            end if
            call json%get_child(p, 1_json_IK, part)
            call float_fill(json, part, dt%item_size / 2, zarr_format, re, stat, errmsg)
            if (stat /= ZARR_OK) return
            call json%get_child(p, 2_json_IK, part)
            call float_fill(json, part, dt%item_size / 2, zarr_format, im, stat, errmsg)
            if (stat /= ZARR_OK) return
            fill = [re, im]
        case default
            call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'fill value for this data type')
        end select

    contains

        !> Report a fill value of the wrong form.
        subroutine bad(what)
            character(len=*), intent(in) :: what  !! what the fill value must be
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, &
                'fill_value for ' // dt%name() // ' must be ' // what)
        end subroutine bad

    end subroutine zarr_fill_from_json

    !> Fill value of an integer data type, checked against its range.
    subroutine integer_fill(json, p, dt, fill, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(in) :: p  !! the JSON fill value
        type(zarr_dtype), intent(in) :: dt  !! an integer data type
        integer(int8), allocatable, intent(out) :: fill(:)  !! the fill value: one element in native byte order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        integer(json_IK) :: ival
        real(json_RK) :: rval
        integer(int64) :: v, lo, hi
        logical :: in_range

        stat = ZARR_OK
        select case (zarr_json_type(json, p))
        case (json_integer)
            call json%get(p, ival)
            v = int(ival, int64)
        case (json_real)
            ! An integer too large for 64 bits arrives as a real (see zarr_json_init).
            call json%get(p, rval)
            if (dt%kind == ZARR_KIND_UINT .and. dt%item_size == 8 .and. rval >= 2.0_json_RK**63 &
                .and. rval <= 2.0_json_RK**64 .and. rval == aint(rval)) then
                ! (2**64-1 itself arrives as exactly 2**64)
                call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, &
                    'uint64 fill values above 2**63-1 are not supported')
                return
            end if
            if (rval /= aint(rval) .or. abs(rval) >= 2.0_json_RK**63) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, &
                    'fill_value for ' // dt%name() // ' must be an integer')
                return
            end if
            v = int(rval, int64)
        case default
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, &
                'fill_value for ' // dt%name() // ' must be an integer')
            return
        end select

        if (dt%item_size == 8) then
            in_range = dt%kind == ZARR_KIND_INT .or. v >= 0
        else
            if (dt%kind == ZARR_KIND_INT) then
                hi = 2_int64**(8*dt%item_size - 1) - 1
                lo = -hi - 1
            else
                hi = 2_int64**(8*dt%item_size) - 1
                lo = 0
            end if
            in_range = v >= lo .and. v <= hi
        end if
        if (.not. in_range) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'fill_value out of range for ' // dt%name())
            return
        end if
        fill = zarr_int_to_bytes(v, dt%item_size)
    end subroutine integer_fill

    !> One IEEE float of `size` bytes (2, 4 or 8) from a number, "NaN",
    !> "Infinity", "-Infinity", or (v3) a hex bit pattern "0x...".
    subroutine float_fill(json, p, size, zarr_format, fill, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(in) :: p  !! the JSON fill value
        integer, intent(in) :: size  !! size of the float: 2, 4 or 8 bytes
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3 (hex forms are v3 only)
        integer(int8), allocatable, intent(out) :: fill(:)  !! the float in native byte order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        integer(json_IK) :: ival
        real(json_RK) :: x
        character(kind=json_CK, len=:), allocatable :: s
        integer(int64) :: bits

        stat = ZARR_OK
        select case (zarr_json_type(json, p))
        case (json_integer)
            call json%get(p, ival)
            x = real(ival, json_RK)
            fill = finite_bytes(x, size)
        case (json_real)
            call json%get(p, x)
            fill = finite_bytes(x, size)
        case (json_string)
            call json%get(p, s)
            select case (s)
            case ('NaN')
                fill = zarr_int_to_bytes(nan_bits(size), size)
            case ('Infinity')
                fill = zarr_int_to_bytes(inf_bits(size, .false.), size)
            case ('-Infinity')
                fill = zarr_int_to_bytes(inf_bits(size, .true.), size)
            case default
                if (zarr_format >= 3 .and. len(s) > 2 .and. len(s) <= 2 + 2*size) then
                    if (s(1:2) == '0x') then
                        call parse_hex(s(3:), bits, stat)
                        if (stat == ZARR_OK) then
                            fill = zarr_int_to_bytes(bits, size)
                            return
                        end if
                    end if
                end if
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid floating-point fill_value: "' // s // '"')
            end select
        case default
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'floating-point fill_value must be a number or a string')
        end select
    end subroutine float_fill

    !> Bytes of a finite double converted to a float of `size` bytes.
    function finite_bytes(x, size) result(b)
        real(real64), intent(in) :: x  !! a finite value
        integer, intent(in) :: size  !! size of the float: 2, 4 or 8 bytes
        integer(int8), allocatable :: b(:)
        select case (size)
        case (2)
            b = transfer(zarr_real64_to_half(x), [0_int8])
        case (4)
            ! Doubles that round beyond float32's range become infinity, as in
            ! NumPy (converting them directly would raise an overflow).
            if (abs(x) >= (2.0_real64 - 2.0_real64**(-24)) * 2.0_real64**127) then
                b = zarr_int_to_bytes(inf_bits(4, x < 0), 4)
            else
                b = transfer(real(x, real32), [0_int8])
            end if
        case default
            b = transfer(x, [0_int8])
        end select
    end function finite_bytes

    !> Value of up to 16 hexadecimal digits; `stat` is nonzero if invalid.
    pure subroutine parse_hex(s, bits, stat)
        character(len=*), intent(in) :: s  !! hexadecimal digits, without `0x`
        integer(int64), intent(out) :: bits  !! their value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        integer :: i, d
        bits = 0
        stat = ZARR_ERR_METADATA
        do i = 1, len(s)
            d = index('0123456789abcdef', s(i:i)) - 1
            if (d < 0) d = index('0123456789ABCDEF', s(i:i)) - 1
            if (d < 0) return
            bits = ior(ishft(bits, 4), int(d, int64))
        end do
        stat = ZARR_OK
    end subroutine parse_hex

    !> Canonical quiet NaN (as NumPy's `nan`) for a float of `size` bytes.
    pure function nan_bits(size) result(bits)
        integer, intent(in) :: size  !! size of the float: 2, 4 or 8 bytes
        integer(int64) :: bits
        select case (size)
        case (2);     bits = int(z'7E00', int64)
        case (4);     bits = int(z'7FC00000', int64)
        case default; bits = int(z'7FF8000000000000', int64)
        end select
    end function nan_bits

    !> Bits of an infinity of `size` bytes.
    pure function inf_bits(size, negative) result(bits)
        integer, intent(in) :: size  !! size of the float: 2, 4 or 8 bytes
        logical, intent(in) :: negative  !! minus infinity rather than plus
        integer(int64) :: bits
        select case (size)
        case (2);     bits = int(z'7C00', int64)
        case (4);     bits = int(z'7F800000', int64)
        case default; bits = int(z'7FF0000000000000', int64)
        end select
        if (negative) bits = ior(bits, ishft(1_int64, 8*size - 1))
    end function inf_bits

    ! ---- fill values: bytes -> JSON -----------------------------------------

    !> Add member `fill_value` to object `parent`: `fill` holds the native bytes
    !> of one element, or is unallocated for v2's `null`.
    subroutine zarr_fill_to_json(json, parent, dt, zarr_format, fill, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(in) :: parent  !! JSON object to add the `fill_value` member to
        type(zarr_dtype), intent(in) :: dt  !! the data type
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3 (hex forms are v3 only)
        integer(int8), allocatable, intent(in) :: fill(:)  !! the fill value in native byte order; unallocated for null
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(json_value), pointer :: arr
        integer :: half
        integer(int64) :: v

        stat = ZARR_OK
        if (.not. allocated(fill)) then
            call json%add(parent, 'fill_value')
            return
        end if
        if (size(fill) /= dt%item_size) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'fill value has the wrong size for ' // dt%name())
            return
        end if
        select case (dt%kind)
        case (ZARR_KIND_BOOL)
            call json%add(parent, 'fill_value', logical(fill(1) /= 0, json_LK))
        case (ZARR_KIND_INT, ZARR_KIND_UINT)
            v = zarr_bytes_to_int(fill, dt%kind == ZARR_KIND_INT)
            if (dt%kind == ZARR_KIND_UINT .and. v < 0) then
                call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, &
                    'uint64 fill values above 2**63-1 are not supported')
                return
            end if
            call json%add(parent, 'fill_value', int(v, json_IK))
        case (ZARR_KIND_FLOAT)
            call add_float(parent, 'fill_value', fill)
        case (ZARR_KIND_COMPLEX)
            half = dt%item_size / 2
            call json%create_array(arr, 'fill_value')
            call add_float(arr, '', fill(1:half))
            call add_float(arr, '', fill(half+1:))
            call json%add(parent, arr)
        end select

    contains

        !> Add a float fill value as a JSON number or string.
        subroutine add_float(p, name, b)
            type(json_value), pointer, intent(in) :: p  !! JSON object or array to add to
            character(len=*), intent(in) :: name  !! member name (empty in an array)
            integer(int8), intent(in) :: b(:)  !! the float in native byte order
            integer(int64) :: bits, expo_mask, mant_mask, sign_bit
            integer :: nb
            nb = size(b)
            bits = zarr_bytes_to_int(b, .false.)
            select case (nb)
            case (2)
                expo_mask = int(z'7C00', int64); mant_mask = int(z'03FF', int64)
            case (4)
                expo_mask = int(z'7F800000', int64); mant_mask = int(z'007FFFFF', int64)
            case default
                expo_mask = int(z'7FF0000000000000', int64); mant_mask = int(z'000FFFFFFFFFFFFF', int64)
            end select
            sign_bit = ishft(1_int64, 8*nb - 1)
            if (iand(bits, expo_mask) == expo_mask) then
                if (iand(bits, mant_mask) == 0) then
                    if (iand(bits, sign_bit) /= 0) then
                        call json%add(p, name, '-Infinity')
                    else
                        call json%add(p, name, 'Infinity')
                    end if
                else if (bits == nan_bits(nb) .or. zarr_format < 3) then
                    call json%add(p, name, 'NaN')      ! v2 has no way to keep a payload
                else
                    call json%add(p, name, '0x' // hex_digits(bits, 2*nb))
                end if
                return
            end if
            select case (nb)
            case (2)
                call json%add(p, name, real(zarr_half_to_real32(transfer(b, 0_int16)), json_RK))
            case (4)
                call json%add(p, name, real(transfer(b, 0.0_real32), json_RK))
            case default
                call json%add(p, name, real(transfer(b, 0.0_real64), json_RK))
            end select
        end subroutine add_float

    end subroutine zarr_fill_to_json

    !> The low `n` hexadecimal digits of `bits`, lower case.
    pure function hex_digits(bits, n) result(s)
        integer(int64), intent(in) :: bits  !! the value
        integer, intent(in) :: n  !! number of digits
        character(len=n) :: s
        character(len=*), parameter :: digits = '0123456789abcdef'
        integer :: i, d
        do i = 1, n
            d = int(iand(ishft(bits, -4*(n - i)), 15_int64))
            s(i:i) = digits(d+1:d+1)
        end do
    end function hex_digits

    ! ---- integers <-> native bytes ------------------------------------------

    !> The low `n` bytes of `v`, in native byte order.
    pure function zarr_int_to_bytes(v, n) result(b)
        integer(int64), intent(in) :: v  !! the integer
        integer, intent(in) :: n  !! number of bytes: 1, 2, 4 or 8
        integer(int8) :: b(n)
        integer(int8) :: all(8)
        all = transfer(v, all)
        if (ZARR_LITTLE_ENDIAN_HOST) then
            b = all(1:n)
        else
            b = all(9-n:8)
        end if
    end function zarr_int_to_bytes

    !> Integer from 1 to 8 native-order bytes, sign- or zero-extended.
    pure function zarr_bytes_to_int(b, signed) result(v)
        integer(int8), intent(in) :: b(:)  !! 1, 2, 4 or 8 bytes in native byte order
        logical, intent(in) :: signed  !! sign-extend (otherwise zero-extend)
        integer(int64) :: v
        integer(int8) :: all(8)
        integer :: n
        n = size(b)
        all = 0_int8
        if (ZARR_LITTLE_ENDIAN_HOST) then
            all(1:n) = b
            if (signed .and. b(n) < 0) all(n+1:8) = -1_int8
        else
            all(9-n:8) = b
            if (signed .and. b(1) < 0) all(1:8-n) = -1_int8
        end if
        v = transfer(all, v)
    end function zarr_bytes_to_int

end module zarr_json
