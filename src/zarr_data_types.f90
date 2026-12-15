!> Zarr data types: the v3 core types and the extension types zarr-python
!> writes, their v2 (NumPy typestr) spellings, byte order, and the bit-level
!> helpers they need (byte swapping, float16, UTF-8 and UTF-32).
!>
!> Each type has a name, used to create arrays and in messages: the v3 name
!> of a core type (`int32`), `string` and `variable_length_bytes`, the raw
!> bits `r<N>` of the v3 spec, and NumPy's spelling of the types with a
!> size or a unit: `U5` (5 characters, UTF-32), `S4` (4 bytes, padded with
!> zero bytes), `V3` (3 raw bytes), `datetime64[s]`, `datetime64[10ms]`,
!> `timedelta64[D]`.
module zarr_data_types
    use zarr_kinds
    implicit none
    private

    ! Data type families.
    integer, parameter, public :: ZARR_KIND_BOOL    = 1
    integer, parameter, public :: ZARR_KIND_INT     = 2
    integer, parameter, public :: ZARR_KIND_UINT    = 3
    integer, parameter, public :: ZARR_KIND_FLOAT   = 4
    integer, parameter, public :: ZARR_KIND_COMPLEX = 5
    integer, parameter, public :: ZARR_KIND_RAW     = 6   !! raw bytes: v3 `r<N>` or `raw_bytes`, v2 `|V<n>`
    integer, parameter, public :: ZARR_KIND_BYTES   = 7   !! v3 `null_terminated_bytes`, v2 `|S<n>`
    integer, parameter, public :: ZARR_KIND_UTF32   = 8   !! v3 `fixed_length_utf32`, v2 `<U<n>`
    integer, parameter, public :: ZARR_KIND_STRING  = 9   !! v3 `string` (`vlen-utf8`), v2 `|O` + `vlen-utf8`
    integer, parameter, public :: ZARR_KIND_VLEN_BYTES = 10  !! v3 `variable_length_bytes`, v2 `|O` + `vlen-bytes`
    integer, parameter, public :: ZARR_KIND_DATETIME = 11 !! `numpy.datetime64`, v2 `<M8[unit]`: int64
    integer, parameter, public :: ZARR_KIND_TIMEDELTA = 12 !! `numpy.timedelta64`, v2 `<m8[unit]`: int64
    !> v2 `|O` before its object codec (the first filter) is known.
    integer, parameter, public :: ZARR_KIND_OBJECT  = 13

    ! Byte order of stored data. v2 gives it in the typestr; in v3 it belongs
    ! to the `bytes` codec, so a v3 `zarr_dtype` has ZARR_ENDIAN_NONE.
    integer, parameter, public :: ZARR_ENDIAN_NONE   = 0
    integer, parameter, public :: ZARR_ENDIAN_LITTLE = 1
    integer, parameter, public :: ZARR_ENDIAN_BIG    = 2

    !> Units of `numpy.datetime64` and `numpy.timedelta64`.
    character(len=7), parameter :: TIME_UNITS(14) = [character(len=7) :: 'Y', 'M', 'W', 'D', 'h', 'm', 's', &
        'ms', 'us', 'ns', 'ps', 'fs', 'as', 'generic']

    !> A data type: family, size of one element in bytes, and (v2) byte order.
    type, public :: zarr_dtype
        integer :: kind = 0                     !! one of the `ZARR_KIND_*` values; 0 if unset
        integer :: item_size = 0                !! bytes per element (0 for variable-length types)
        integer :: endian = ZARR_ENDIAN_NONE    !! v2 byte order (`ZARR_ENDIAN_*`)
        character(len=7) :: unit = ''           !! unit of datetime64 and timedelta64 (`s`, `ms`, `D`, ...)
        integer(int64) :: scale_factor = 1      !! multiple of the unit (as in `datetime64[10ms]`)
        logical :: bits_name = .false.          !! raw bytes named `r<N>` in v3 (else `raw_bytes`)
    contains
        !> The type's name (see the module).
        procedure :: name => dtype_name
        !> The v2 typestr (`<i4`, `<U5`, `|O`, ...).
        procedure :: typestr => dtype_typestr
        !> Size of the unit that byte order applies to.
        procedure :: component_size => dtype_component_size
        !> The v3 `data_type` name; the types with a size or a unit also
        !> need `v3_configuration`.
        procedure :: v3_name => dtype_v3_name
        !> True for strings and bytes of any length (no fixed item size).
        procedure :: variable => dtype_variable
        !> True for the types read and written as text (`character`).
        procedure :: textual => dtype_textual
    end type zarr_dtype

    public :: zarr_dtype_from_name, zarr_dtype_from_typestr, zarr_dtype_from_v3, zarr_dtype_sized, zarr_dtype_time
    public :: zarr_byteswap
    public :: zarr_half_to_real32, zarr_real64_to_half, zarr_real32_to_half
    public :: zarr_utf8_to_utf32, zarr_utf32_to_utf8, zarr_text_of, zarr_text_to

    type :: type_entry
        character(len=10) :: name
        character(len=3) :: code     !! typestr without the byte-order character
        integer :: kind
        integer :: item_size
    end type type_entry

    type(type_entry), parameter :: CORE_TYPES(14) = [ &
        type_entry('bool',       'b1 ', ZARR_KIND_BOOL,    1),  &
        type_entry('int8',       'i1 ', ZARR_KIND_INT,     1),  &
        type_entry('int16',      'i2 ', ZARR_KIND_INT,     2),  &
        type_entry('int32',      'i4 ', ZARR_KIND_INT,     4),  &
        type_entry('int64',      'i8 ', ZARR_KIND_INT,     8),  &
        type_entry('uint8',      'u1 ', ZARR_KIND_UINT,    1),  &
        type_entry('uint16',     'u2 ', ZARR_KIND_UINT,    2),  &
        type_entry('uint32',     'u4 ', ZARR_KIND_UINT,    4),  &
        type_entry('uint64',     'u8 ', ZARR_KIND_UINT,    8),  &
        type_entry('float16',    'f2 ', ZARR_KIND_FLOAT,   2),  &
        type_entry('float32',    'f4 ', ZARR_KIND_FLOAT,   4),  &
        type_entry('float64',    'f8 ', ZARR_KIND_FLOAT,   8),  &
        type_entry('complex64',  'c8 ', ZARR_KIND_COMPLEX, 8),  &
        type_entry('complex128', 'c16', ZARR_KIND_COMPLEX, 16) ]

contains

    !> The type's name: the v3 name of a core type (`int32`), `string`,
    !> `variable_length_bytes`, `r<N>`, or NumPy's spelling (`U5`, `S4`,
    !> `V3`, `datetime64[10ms]`).
    pure function dtype_name(self) result(name)
        class(zarr_dtype), intent(in) :: self  !! the data type
        character(len=:), allocatable :: name
        integer :: i
        name = ''
        select case (self%kind)
        case (ZARR_KIND_RAW)
            if (self%bits_name) then
                name = 'r' // itoa(8_int64 * self%item_size)
            else
                name = 'V' // itoa(int(self%item_size, int64))
            end if
            return
        case (ZARR_KIND_BYTES)
            name = 'S' // itoa(int(self%item_size, int64))
            return
        case (ZARR_KIND_UTF32)
            name = 'U' // itoa(int(self%item_size / 4, int64))
            return
        case (ZARR_KIND_STRING)
            name = 'string'
            return
        case (ZARR_KIND_VLEN_BYTES)
            name = 'variable_length_bytes'
            return
        case (ZARR_KIND_OBJECT)
            name = 'object'
            return
        case (ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA)
            name = merge('datetime64 ', 'timedelta64', self%kind == ZARR_KIND_DATETIME)
            name = trim(name) // time_suffix(self)
            return
        end select
        do i = 1, size(CORE_TYPES)
            if (CORE_TYPES(i)%kind == self%kind .and. CORE_TYPES(i)%item_size == self%item_size) then
                name = trim(CORE_TYPES(i)%name)
                return
            end if
        end do
    end function dtype_name

    !> The v2 typestr (`<i4`, `|b1`, `<U5`, `|S4`, `<M8[s]`, `|O`, ...).
    !> Types whose byte order does not matter use `|`; others use their byte
    !> order, little-endian if none is set.
    pure function dtype_typestr(self) result(s)
        class(zarr_dtype), intent(in) :: self  !! the data type
        character(len=:), allocatable :: s
        integer :: i
        character(len=1) :: order
        s = ''
        if (self%endian == ZARR_ENDIAN_BIG) then
            order = '>'
        else
            order = '<'
        end if
        select case (self%kind)
        case (ZARR_KIND_RAW)
            s = '|V' // itoa(int(self%item_size, int64))
            return
        case (ZARR_KIND_BYTES)
            s = '|S' // itoa(int(self%item_size, int64))
            return
        case (ZARR_KIND_UTF32)
            s = order // 'U' // itoa(int(self%item_size / 4, int64))
            return
        case (ZARR_KIND_STRING, ZARR_KIND_VLEN_BYTES, ZARR_KIND_OBJECT)
            s = '|O'
            return
        case (ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA)
            s = order // merge('M8', 'm8', self%kind == ZARR_KIND_DATETIME) // time_suffix(self)
            return
        end select
        if (self%item_size == 1) then
            order = '|'
        else if (self%endian == ZARR_ENDIAN_BIG) then
            order = '>'
        else
            order = '<'
        end if
        do i = 1, size(CORE_TYPES)
            if (CORE_TYPES(i)%kind == self%kind .and. CORE_TYPES(i)%item_size == self%item_size) then
                s = order // trim(CORE_TYPES(i)%code)
                return
            end if
        end do
    end function dtype_typestr

    !> Size in bytes of the unit that byte order applies to: the element, each
    !> of its two parts for complex types, each character of UTF-32 text, and
    !> single bytes for raw bytes, byte strings and variable-length types.
    elemental function dtype_component_size(self) result(n)
        class(zarr_dtype), intent(in) :: self  !! the data type
        integer :: n
        select case (self%kind)
        case (ZARR_KIND_COMPLEX)
            n = self%item_size / 2
        case (ZARR_KIND_UTF32)
            n = 4
        case (ZARR_KIND_RAW, ZARR_KIND_BYTES, ZARR_KIND_STRING, ZARR_KIND_VLEN_BYTES, ZARR_KIND_OBJECT)
            n = 1
        case default
            n = self%item_size
        end select
    end function dtype_component_size

    !> The v3 `data_type` name: the name of a core type, `string`,
    !> `variable_length_bytes`, `r<N>`, or (with a configuration)
    !> `fixed_length_utf32`, `null_terminated_bytes`, `raw_bytes`,
    !> `numpy.datetime64`, `numpy.timedelta64`.
    pure function dtype_v3_name(self) result(name)
        class(zarr_dtype), intent(in) :: self  !! the data type
        character(len=:), allocatable :: name
        select case (self%kind)
        case (ZARR_KIND_RAW)
            if (self%bits_name) then
                name = self%name()
            else
                name = 'raw_bytes'
            end if
        case (ZARR_KIND_BYTES);     name = 'null_terminated_bytes'
        case (ZARR_KIND_UTF32);     name = 'fixed_length_utf32'
        case (ZARR_KIND_DATETIME);  name = 'numpy.datetime64'
        case (ZARR_KIND_TIMEDELTA); name = 'numpy.timedelta64'
        case default;               name = self%name()
        end select
    end function dtype_v3_name

    !> True for strings and bytes of any length.
    elemental logical function dtype_variable(self)
        class(zarr_dtype), intent(in) :: self  !! the data type
        dtype_variable = self%kind == ZARR_KIND_STRING .or. self%kind == ZARR_KIND_VLEN_BYTES
    end function dtype_variable

    !> True for the types read and written as text: strings, byte strings and
    !> raw bytes, of fixed or variable length.
    elemental logical function dtype_textual(self)
        class(zarr_dtype), intent(in) :: self  !! the data type
        select case (self%kind)
        case (ZARR_KIND_RAW, ZARR_KIND_BYTES, ZARR_KIND_UTF32, ZARR_KIND_STRING, ZARR_KIND_VLEN_BYTES)
            dtype_textual = .true.
        case default
            dtype_textual = .false.
        end select
    end function dtype_textual

    !> `[unit]` or `[Nunit]` of a datetime64 or timedelta64 (nothing for
    !> the generic unit).
    pure function time_suffix(dt) result(s)
        type(zarr_dtype), intent(in) :: dt  !! a datetime64 or timedelta64 type
        character(len=:), allocatable :: s
        if (trim(dt%unit) == 'generic' .or. len_trim(dt%unit) == 0) then
            s = ''
        else if (dt%scale_factor == 1) then
            s = '[' // trim(dt%unit) // ']'
        else
            s = '[' // itoa(dt%scale_factor) // trim(dt%unit) // ']'
        end if
    end function time_suffix

    !> A type with a size: `ZARR_KIND_RAW`, `_BYTES` or `_UTF32`, of
    !> `length_bytes` bytes (for UTF-32 a multiple of 4).
    pure subroutine zarr_dtype_sized(kind, length_bytes, dt, stat, errmsg)
        integer, intent(in) :: kind  !! `ZARR_KIND_RAW`, `ZARR_KIND_BYTES` or `ZARR_KIND_UTF32`
        integer(int64), intent(in) :: length_bytes  !! bytes per element
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (length_bytes < 1 .or. length_bytes > 2_int64**30 .or. &
            (kind == ZARR_KIND_UTF32 .and. mod(length_bytes, 4_int64) /= 0)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid length_bytes: ' // itoa(length_bytes))
            return
        end if
        dt%kind = kind
        dt%item_size = int(length_bytes)
    end subroutine zarr_dtype_sized

    !> A datetime64 or timedelta64 type with its unit and scale factor.
    pure subroutine zarr_dtype_time(kind, unit, scale_factor, dt, stat, errmsg)
        integer, intent(in) :: kind  !! `ZARR_KIND_DATETIME` or `ZARR_KIND_TIMEDELTA`
        character(len=*), intent(in) :: unit  !! `Y`, `M`, `W`, `D`, `h`, `m`, `s`, `ms`, `us`, `ns`, `ps`, `fs`, `as` or `generic`
        integer(int64), intent(in) :: scale_factor  !! multiple of the unit, at least 1
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (.not. any(TIME_UNITS == unit) .or. len(unit) == 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid time unit: "' // unit // '"')
            return
        end if
        if (scale_factor < 1 .or. scale_factor > 2_int64**31 - 1) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid scale_factor: ' // itoa(scale_factor))
            return
        end if
        dt%kind = kind
        dt%item_size = 8
        dt%unit = unit
        dt%scale_factor = scale_factor
    end subroutine zarr_dtype_time

    !> Data type from a v3 `data_type` given as a string: a core type,
    !> `string`, `variable_length_bytes` or `r<N>`. (The types with a size or
    !> a unit are JSON objects: see `zarr_dtype_sized`, `zarr_dtype_time`.)
    pure subroutine zarr_dtype_from_v3(name, dt, stat, errmsg)
        character(len=*), intent(in) :: name  !! the `data_type` string
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        select case (name)
        case ('string', 'variable_length_bytes')
            call zarr_dtype_from_name(name, dt, stat, errmsg)
        case default
            if (len(name) > 1) then
                if (name(1:1) == 'r') then
                    call zarr_dtype_from_name(name, dt, stat, errmsg)
                    return
                end if
            end if
            call core_type(name, dt, stat, errmsg)
        end select
    end subroutine zarr_dtype_from_v3

    !> Data type from its name (see the module): `int32`, `string`, `U5`,
    !> `r16`, `datetime64[10ms]`, ... Unknown names are reported as
    !> `ZARR_ERR_UNSUPPORTED`.
    pure subroutine zarr_dtype_from_name(name, dt, stat, errmsg)
        character(len=*), intent(in) :: name  !! data type name, such as `int32` or `U5`
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: n
        integer :: k
        stat = ZARR_OK
        select case (name)
        case ('string')
            dt%kind = ZARR_KIND_STRING
            return
        case ('variable_length_bytes')
            dt%kind = ZARR_KIND_VLEN_BYTES
            return
        end select
        if (len(name) >= 10) then
            if (name(1:10) == 'datetime64' .or. (len(name) >= 11 .and. name(1:min(11, len(name))) == 'timedelta64')) then
                k = merge(ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA, name(1:1) == 'd')
                call time_type(name(merge(11, 12, k == ZARR_KIND_DATETIME):), k, dt, stat)
                if (stat /= ZARR_OK) call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported data type: ' // name)
                return
            end if
        end if
        if (len(name) >= 2) then
            if (index('rUSV', name(1:1)) > 0 .and. verify(name(2:), '0123456789') == 0 .and. len(name) <= 12) then
                read(name(2:), *) n
                select case (name(1:1))
                case ('r')
                    if (n > 0 .and. mod(n, 8_int64) == 0) then
                        call zarr_dtype_sized(ZARR_KIND_RAW, n / 8, dt, stat, errmsg)
                        dt%bits_name = .true.
                        return
                    end if
                case ('U')
                    if (n > 0) then
                        call zarr_dtype_sized(ZARR_KIND_UTF32, 4 * n, dt, stat, errmsg)
                        return
                    end if
                case ('S')
                    if (n > 0) then
                        call zarr_dtype_sized(ZARR_KIND_BYTES, n, dt, stat, errmsg)
                        return
                    end if
                case ('V')
                    if (n > 0) then
                        call zarr_dtype_sized(ZARR_KIND_RAW, n, dt, stat, errmsg)
                        return
                    end if
                end select
            end if
        end if
        call core_type(name, dt, stat, errmsg)
    end subroutine zarr_dtype_from_name

    !> A core type by its v3 name.
    pure subroutine core_type(name, dt, stat, errmsg)
        character(len=*), intent(in) :: name  !! v3 name of a core type
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: i
        stat = ZARR_OK
        do i = 1, size(CORE_TYPES)
            if (name == trim(CORE_TYPES(i)%name)) then
                dt%kind = CORE_TYPES(i)%kind
                dt%item_size = CORE_TYPES(i)%item_size
                return
            end if
        end do
        call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported data type: ' // name)
    end subroutine core_type

    !> The unit part of a datetime64 or timedelta64 name or typestr: empty
    !> (generic), `[unit]` or `[Nunit]`.
    pure subroutine time_type(suffix, kind, dt, stat)
        character(len=*), intent(in) :: suffix  !! what follows `datetime64`, `M8`, ...
        integer, intent(in) :: kind  !! `ZARR_KIND_DATETIME` or `ZARR_KIND_TIMEDELTA`
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or an error code
        integer(int64) :: scale
        integer :: i, ios
        if (len(suffix) == 0) then
            call zarr_dtype_time(kind, 'generic', 1_int64, dt, stat)
            return
        end if
        stat = ZARR_ERR_METADATA
        if (len(suffix) < 3) return
        if (suffix(1:1) /= '[' .or. suffix(len(suffix):) /= ']') return
        i = verify(suffix(2:len(suffix) - 1), '0123456789')
        if (i == 0) return
        scale = 1
        if (i > 1) then
            if (i > 11) return
            read(suffix(2:i), *, iostat=ios) scale
            if (ios /= 0) return
        end if
        call zarr_dtype_time(kind, suffix(i + 1:len(suffix) - 1), scale, dt, stat)
    end subroutine time_type

    !> Data type from a v2 typestr such as `<f8`. Valid NumPy types that are
    !> not core Zarr types (strings, datetimes, structured, ...) are reported
    !> as `ZARR_ERR_UNSUPPORTED`; anything else as `ZARR_ERR_METADATA`.
    pure subroutine zarr_dtype_from_typestr(s, dt, stat, errmsg)
        character(len=*), intent(in) :: s  !! v2 type string, such as `<i4`
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: i
        stat = ZARR_OK
        if (s == '|O') then
            dt%kind = ZARR_KIND_OBJECT
            return
        end if
        if (len(s) < 3) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid dtype: "' // s // '"')
            return
        end if
        if (index('<>|', s(1:1)) == 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid byte order in dtype: "' // s // '"')
            return
        end if
        do i = 1, size(CORE_TYPES)
            if (s(2:) == trim(CORE_TYPES(i)%code)) then
                dt%kind = CORE_TYPES(i)%kind
                dt%item_size = CORE_TYPES(i)%item_size
                if (dt%item_size == 1) then
                    dt%endian = ZARR_ENDIAN_NONE
                else if (s(1:1) == '<') then
                    dt%endian = ZARR_ENDIAN_LITTLE
                else if (s(1:1) == '>') then
                    dt%endian = ZARR_ENDIAN_BIG
                else
                    call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'dtype needs a byte order: "' // s // '"')
                end if
                return
            end if
        end do
        call sized_typestr(s, dt, stat, errmsg)
        if (stat /= ZARR_ERR_ARGUMENT) return
        if (index('USOMmV', s(2:2)) > 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported dtype: "' // s // '"')
        else
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'invalid dtype: "' // s // '"')
        end if

    end subroutine zarr_dtype_from_typestr

    !> The typestrs with a size or a unit: `<U5`, `|S4`, `|V3`,
    !> `<M8[s]`, `<m8[10ms]`. `ZARR_ERR_ARGUMENT` if `s` is none
    !> of them.
    pure subroutine sized_typestr(s, dt, st, errmsg)
        character(len=*), intent(in) :: s  !! v2 type string, at least 3 characters
        type(zarr_dtype), intent(inout) :: dt  !! the data type, set if `s` is one of these
        integer, intent(out) :: st  !! `ZARR_OK`, `ZARR_ERR_ARGUMENT` (not such a typestr), or an error
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: n
        integer :: ios
        st = ZARR_ERR_ARGUMENT
        select case (s(2:2))
        case ('U', 'S', 'V')
            if (verify(s(3:), '0123456789') /= 0 .or. len(s) > 13) return
            read(s(3:), *, iostat=ios) n
            if (ios /= 0) return
            if (s(2:2) == 'U') then
                call zarr_dtype_sized(ZARR_KIND_UTF32, 4 * n, dt, st, errmsg)
                if (st == ZARR_OK .and. s(1:1) /= '|') &
                    dt%endian = merge(ZARR_ENDIAN_BIG, ZARR_ENDIAN_LITTLE, s(1:1) == '>')
                if (st == ZARR_OK .and. s(1:1) == '|') &
                    call zarr_fail(st, errmsg, ZARR_ERR_METADATA, 'dtype needs a byte order: "' // s // '"')
            else
                call zarr_dtype_sized(merge(ZARR_KIND_BYTES, ZARR_KIND_RAW, s(2:2) == 'S'), n, dt, st, errmsg)
            end if
        case ('M', 'm')
            if (s(3:3) /= '8') return
            call time_type(s(4:), merge(ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA, s(2:2) == 'M'), dt, st)
            if (st /= ZARR_OK) then
                call zarr_fail(st, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported dtype: "' // s // '"')
            else if (s(1:1) == '|') then
                call zarr_fail(st, errmsg, ZARR_ERR_METADATA, 'dtype needs a byte order: "' // s // '"')
            else
                dt%endian = merge(ZARR_ENDIAN_BIG, ZARR_ENDIAN_LITTLE, s(1:1) == '>')
            end if
        end select
    end subroutine sized_typestr

    !> Reverse the byte order of every `unit`-byte group of `b`, in place.
    pure subroutine zarr_byteswap(b, unit)
        integer(int8), intent(inout) :: b(:)  !! the bytes, swapped in place
        integer, intent(in) :: unit  !! size of each value whose bytes are reversed
        integer(int64) :: i
        if (unit <= 1) return
        do i = 1, size(b, kind=int64) - unit + 1, unit
            b(i:i+unit-1) = b(i+unit-1:i:-1)
        end do
    end subroutine zarr_byteswap

    !> Value of IEEE 754 half-precision bits (exact: every float16 is a float32).
    elemental function zarr_half_to_real32(h) result(x)
        integer(int16), intent(in) :: h  !! bits of a float16
        real(real32) :: x
        integer(int32) :: bits, sign, expo, mant, f
        bits = iand(int(h, int32), 65535_int32)
        sign = ishft(bits, -15)
        expo = iand(ishft(bits, -10), 31_int32)
        mant = iand(bits, 1023_int32)
        if (expo == 0) then
            ! zero or subnormal: mant * 2**-24
            x = real(mant, real32) * 2.0_real32**(-24)
            if (sign == 1) x = -x
            if (mant == 0) x = transfer(ishft(sign, 31), 0.0_real32)   ! keep the sign of zero
            return
        else if (expo == 31) then
            f = ior(ior(ishft(sign, 31), int(z'7F800000', int32)), ishft(mant, 13))
        else
            f = ior(ior(ishft(sign, 31), ishft(expo - 15 + 127, 23)), ishft(mant, 13))
        end if
        x = transfer(f, 0.0_real32)
    end function zarr_half_to_real32

    !> Half-precision bits of a double, rounded to nearest, ties to even (as
    !> NumPy converts float64 to float16). Overflow gives infinity; NaN stays
    !> NaN (quiet, with the top bits of its payload).
    elemental function zarr_real64_to_half(x) result(h)
        real(real64), intent(in) :: x  !! value to convert
        integer(int16) :: h
        integer(int64) :: f, sign, expo, mant, e, m, hm, rem, half, shift, r
        f = transfer(x, 0_int64)
        sign = ishft(f, -63)
        expo = iand(ishft(f, -52), 2047_int64)
        mant = iand(f, 4503599627370495_int64)          ! 2**52 - 1
        if (expo == 2047) then                           ! infinity or NaN
            r = 31744                                    ! 0x7c00
            if (mant /= 0) then
                r = ior(r, ishft(mant, -42))
                if (iand(r, 1023_int64) == 0) r = ior(r, 512_int64)
                r = ior(r, 512_int64)                    ! quiet
            end if
        else
            e = expo - 1023 + 15
            if (expo == 0 .or. e < -10) then             ! rounds to zero
                r = 0
            else if (e <= 0) then                        ! half subnormal
                m = ior(mant, 4503599627370496_int64)    ! implicit bit 2**52
                shift = 43 - e
                hm = ishft(m, -shift)
                rem = m - ishft(hm, shift)
                half = ishft(1_int64, shift - 1)
                if (rem > half .or. (rem == half .and. iand(hm, 1_int64) == 1)) hm = hm + 1
                r = hm
            else if (e >= 31) then                       ! overflow
                r = 31744
            else
                hm = ishft(mant, -42)
                rem = iand(mant, 4398046511103_int64)    ! 2**42 - 1
                half = 2199023255552_int64               ! 2**41
                if (rem > half .or. (rem == half .and. iand(hm, 1_int64) == 1)) hm = hm + 1
                r = ishft(e, 10) + hm                    ! a carry out of hm moves into the exponent
                if (r > 31744) r = 31744
            end if
        end if
        r = ior(r, ishft(sign, 15))
        if (r > 32767) r = r - 65536
        h = int(r, int16)
    end function zarr_real64_to_half

    !> Half-precision bits of a float32 (exactly as from the same double).
    elemental function zarr_real32_to_half(x) result(h)
        real(real32), intent(in) :: x  !! value to convert
        integer(int16) :: h
        h = zarr_real64_to_half(real(x, real64))
    end function zarr_real32_to_half

    !> Code points of UTF-8 text. Invalid UTF-8 (bad sequences, overlong
    !> forms, surrogates, values above U+10FFFF) gives `ZARR_ERR_TYPE`.
    pure subroutine zarr_utf8_to_utf32(s, cp, stat)
        character(len=*), intent(in) :: s  !! UTF-8 text
        integer(int32), allocatable, intent(out) :: cp(:)  !! its code points
        integer, intent(out) :: stat  !! `ZARR_OK`, or `ZARR_ERR_TYPE`
        integer :: i, n, k, b, need
        integer(int32) :: c, lo
        allocate(cp(len(s)))
        stat = ZARR_ERR_TYPE
        n = 0
        i = 1
        do while (i <= len(s))
            b = iachar(s(i:i))
            if (b < 128) then
                c = b
                need = 0
                lo = 0
            else if (b >= 194 .and. b < 224) then
                c = iand(b, 31)
                need = 1
                lo = 128
            else if (b >= 224 .and. b < 240) then
                c = iand(b, 15)
                need = 2
                lo = 2048
            else if (b >= 240 .and. b < 245) then
                c = iand(b, 7)
                need = 3
                lo = 65536
            else
                return
            end if
            if (i + need > len(s)) return
            do k = 1, need
                b = iachar(s(i + k:i + k))
                if (b < 128 .or. b >= 192) return
                c = ior(ishft(c, 6), int(iand(b, 63), int32))
            end do
            if (c < lo .or. c > 1114111 .or. (c >= 55296 .and. c <= 57343)) return
            n = n + 1
            cp(n) = c
            i = i + need + 1
        end do
        cp = cp(1:n)
        stat = ZARR_OK
    end subroutine zarr_utf8_to_utf32

    !> UTF-8 text of code points. Values that are not Unicode scalar values
    !> give `ZARR_ERR_TYPE`.
    pure subroutine zarr_utf32_to_utf8(cp, s, stat)
        integer(int32), intent(in) :: cp(:)  !! code points
        character(len=:), allocatable, intent(out) :: s  !! the UTF-8 text
        integer, intent(out) :: stat  !! `ZARR_OK`, or `ZARR_ERR_TYPE`
        character(len=4 * size(cp)) :: buf
        integer :: i, n
        integer(int32) :: c
        n = 0
        stat = ZARR_ERR_TYPE
        do i = 1, size(cp)
            c = cp(i)
            if (c < 0 .or. c > 1114111 .or. (c >= 55296 .and. c <= 57343)) return
            if (c < 128) then
                buf(n + 1:n + 1) = achar(c)
                n = n + 1
            else if (c < 2048) then
                buf(n + 1:n + 2) = achar(ior(192, ishft(c, -6))) // achar(ior(128, iand(c, 63)))
                n = n + 2
            else if (c < 65536) then
                buf(n + 1:n + 3) = achar(ior(224, ishft(c, -12))) // achar(ior(128, iand(ishft(c, -6), 63))) // &
                    achar(ior(128, iand(c, 63)))
                n = n + 3
            else
                buf(n + 1:n + 4) = achar(ior(240, ishft(c, -18))) // achar(ior(128, iand(ishft(c, -12), 63))) // &
                    achar(ior(128, iand(ishft(c, -6), 63))) // achar(ior(128, iand(c, 63)))
                n = n + 4
            end if
        end do
        s = buf(1:n)
        stat = ZARR_OK
    end subroutine zarr_utf32_to_utf8

    !> The text of one element of a fixed-size text or bytes type (native
    !> byte order): `S` without the zero bytes at its end, `U` as UTF-8
    !> without its zero padding, raw bytes whole. `stat` is `ZARR_ERR_TYPE`
    !> for UTF-32 that is not Unicode.
    pure subroutine zarr_text_of(dt, b, s, stat)
        type(zarr_dtype), intent(in) :: dt  !! a type of kind `ZARR_KIND_BYTES`, `_UTF32` or `_RAW`
        integer(int8), intent(in) :: b(:)  !! the element's bytes
        character(len=:), allocatable, intent(out) :: s  !! its text
        integer, intent(out) :: stat  !! `ZARR_OK`, or `ZARR_ERR_TYPE`
        integer(int32), allocatable :: cp(:)
        integer :: n
        stat = ZARR_OK
        select case (dt%kind)
        case (ZARR_KIND_UTF32)
            cp = transfer(b, [0_int32])
            n = size(cp)
            do while (n > 0)
                if (cp(n) /= 0) exit
                n = n - 1
            end do
            call zarr_utf32_to_utf8(cp(1:n), s, stat)
        case (ZARR_KIND_BYTES)
            n = size(b)
            do while (n > 0)
                if (b(n) /= 0) exit
                n = n - 1
            end do
            s = transfer(b(1:n), repeat(' ', n))
        case default
            s = transfer(b, repeat(' ', size(b)))
        end select
    end subroutine zarr_text_of

    !> One element of a fixed-size text or bytes type from its text, padded
    !> with zero bytes. `stat` is `ZARR_ERR_TYPE` if it does not fit (or, for
    !> `U`, is not UTF-8).
    pure subroutine zarr_text_to(dt, s, b, stat)
        type(zarr_dtype), intent(in) :: dt  !! a type of kind `ZARR_KIND_BYTES`, `_UTF32` or `_RAW`
        character(len=*), intent(in) :: s  !! the text
        integer(int8), intent(out) :: b(:)  !! the element's bytes (`dt%item_size` of them)
        integer, intent(out) :: stat  !! `ZARR_OK`, or `ZARR_ERR_TYPE`
        integer(int32), allocatable :: cp(:)
        b = 0
        stat = ZARR_ERR_TYPE
        if (dt%kind == ZARR_KIND_UTF32) then
            call zarr_utf8_to_utf32(s, cp, stat)
            if (stat /= ZARR_OK) return
            stat = ZARR_ERR_TYPE
            if (4 * size(cp) > size(b)) return
            if (size(cp) > 0) b(1:4 * size(cp)) = transfer(cp, [0_int8])
        else
            if (len(s) > size(b)) return
            if (len(s) > 0) b(1:len(s)) = transfer(s, [0_int8], len(s))
        end if
        stat = ZARR_OK
    end subroutine zarr_text_to

    !> Decimal text of an integer.
    pure function itoa(i) result(s)
        integer(int64), intent(in) :: i  !! the integer
        character(len=:), allocatable :: s
        character(len=20) :: buf
        write(buf, '(i0)') i
        s = trim(buf)
    end function itoa

end module zarr_data_types
