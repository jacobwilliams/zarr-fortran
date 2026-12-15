!> The codec framework: what every codec provides, how a chunk is described
!> as it passes through the codecs, and reading a codec's configuration.
!>
!> A chunk is encoded by a pipeline of codecs, in the order of the metadata:
!> zero or more array→array codecs (`transpose`), exactly one array→bytes
!> codec (`bytes`), then zero or more bytes→bytes codecs (compressors and
!> checksums). Decoding runs the same codecs backwards.
!>
!> Between codecs the data is always a byte array. For an array→array codec
!> it holds the elements in C order over the chunk shape the codec was
!> configured with, in native byte order. A codec is configured once, when
!> the array is opened, and is then only read (`intent(in)`): codecs keep no
!> other state, so chunks can be encoded and decoded independently.
module zarr_codec_base
    use zarr_kinds
    use zarr_data_types, only: zarr_dtype, ZARR_ENDIAN_NONE, ZARR_ENDIAN_LITTLE, ZARR_ENDIAN_BIG
    use zarr_json, only: json_core, json_value, json_IK, json_LK, json_CK, json_RK, json_object, json_array, &
        json_integer, json_real, json_string, json_logical, json_null, zarr_json_init, zarr_json_check, zarr_json_type
    use zarr_meta, only: zarr_codec_spec
    implicit none
    private

    ! The three kinds of codec.
    integer, parameter, public :: ZARR_CODEC_ARRAY_ARRAY = 1  !! array→array, such as `transpose`
    integer, parameter, public :: ZARR_CODEC_ARRAY_BYTES = 2  !! array→bytes: `bytes`
    integer, parameter, public :: ZARR_CODEC_BYTES_BYTES = 3  !! bytes→bytes: compressors and checksums

    !> A chunk as a codec sees it on the encoding side: its shape (Zarr order)
    !> and data type. Array→array codecs change it for the codecs after them.
    type, public :: zarr_chunk_repr
        integer(int64), allocatable :: shape(:)  !! chunk shape, Zarr order
        type(zarr_dtype) :: dtype                !! element type
        integer(int8), allocatable :: fill(:)    !! the fill value, one element in native byte order (zeros if unallocated)
    end type zarr_chunk_repr

    !> A byte string, for lists of them (such as the inner chunks of a shard).
    type, public :: zarr_bytes
        integer(int8), allocatable :: b(:)  !! the bytes; unallocated for none
    end type zarr_bytes

    !> A codec's configuration: a JSON object (v3 `configuration`, or a v2
    !> numcodecs object without its `id`), with typed accessors whose errors
    !> name the codec.
    type, public :: zarr_codec_config
        type(json_core) :: json
        type(json_value), pointer :: root => null()
        character(len=:), allocatable :: codec   !! codec name, for messages
    contains
        !> Parse the configuration text (none: an empty object).
        procedure :: init => config_init
        !> Free the parsed JSON.
        procedure :: destroy => config_destroy
        !> True if the member is present (and not null).
        procedure :: has => config_has
        !> True if the member is a string.
        procedure :: is_string => config_is_string
        !> An integer member, or `default` if it is absent.
        procedure :: get_int => config_get_int
        !> A number member (integer or not), or `default` if it is absent.
        procedure :: get_number => config_get_number
        !> A string member, or `default` if it is absent.
        procedure :: get_string => config_get_string
        !> A logical member, or `default` if it is absent.
        procedure :: get_logical => config_get_logical
        !> An array of integers.
        procedure :: get_int_list => config_get_int_list
    end type zarr_codec_config

    !> What every codec provides.
    type, abstract, public :: zarr_codec
        character(len=:), allocatable :: name    !! name in the metadata (v2: the `id`)
        integer :: kind = ZARR_CODEC_BYTES_BYTES !! `ZARR_CODEC_ARRAY_ARRAY`, `_ARRAY_BYTES` or `_BYTES_BYTES`
        !> Largest decoded size a bytes→bytes codec accepts, -1 if not known.
        !> The pipeline sets it to the chunk's size for the codec next to
        !> `bytes`, so that corrupt sizes in a header are caught before
        !> memory is allocated for them.
        integer(int64) :: max_decoded = -1
    contains
        !> Read the configuration, for a chunk described by `repr` (which an
        !> array→array codec changes to what it produces).
        procedure(configure_i), deferred :: configure
        !> Encode one chunk.
        procedure(code_i), deferred :: encode
        !> Decode one chunk.
        procedure(code_i), deferred :: decode
        !> The codec as it is written in the metadata of `zarr_format`.
        procedure(to_spec_i), deferred :: to_spec
        !> True if encoding and decoding return the data unchanged (as `bytes`
        !> does in the host's byte order), so that the pipeline can skip the
        !> codec and its copy.
        procedure :: passthrough => codec_passthrough
    end type zarr_codec

    abstract interface
        !> Set the codec up from its configuration.
        subroutine configure_i(self, cfg, repr, zarr_format, stat, errmsg)
            import :: zarr_codec, zarr_codec_config, zarr_chunk_repr
            class(zarr_codec), intent(inout) :: self  !! the codec
            type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
            type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
            integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine configure_i

        !> Encode or decode one chunk.
        subroutine code_i(self, input, output, stat, errmsg)
            import :: zarr_codec, int8
            class(zarr_codec), intent(in) :: self  !! the codec
            integer(int8), intent(in) :: input(:)  !! the data going in
            integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine code_i

        !> The codec's metadata entry.
        subroutine to_spec_i(self, zarr_format, spec, stat, errmsg)
            import :: zarr_codec, zarr_codec_spec
            class(zarr_codec), intent(in) :: self  !! the codec
            integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
            type(zarr_codec_spec), intent(out) :: spec  !! the entry
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine to_spec_i
    end interface

    public :: zarr_swapped, zarr_numpy_str
    public :: zarr_itoa, zarr_codec_fail, zarr_ignore, zarr_put_le, zarr_get_le, zarr_get_be, zarr_put_be, zarr_ubyte

contains

    !> A codec changes the data, unless it says otherwise.
    pure logical function codec_passthrough(self)
        class(zarr_codec), intent(in) :: self  !! the codec
        codec_passthrough = .false.
        if (same_type_as(self, self)) continue
    end function codec_passthrough

    !> Does nothing; marks arguments a codec does not need (the deferred
    !> interfaces give every codec the same ones).
    pure subroutine zarr_ignore(a, b, c)
        class(*), intent(in), optional :: a  !! an argument not needed
        class(*), intent(in), optional :: b  !! an argument not needed
        class(*), intent(in), optional :: c  !! an argument not needed
        if (present(a) .or. present(b) .or. present(c)) continue
    end subroutine zarr_ignore

    !> Fail with a message that names the codec.
    pure subroutine zarr_codec_fail(name, stat, errmsg, code, message)
        character(len=*), intent(in) :: name  !! the codec
        integer, intent(out) :: stat  !! set to `code`
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! set to the message, if present
        integer, intent(in) :: code  !! the error code
        character(len=*), intent(in) :: message  !! what went wrong
        call zarr_fail(stat, errmsg, code, name // ' codec: ' // message)
    end subroutine zarr_codec_fail

    !> True if elements of `dt` are stored in the other byte order than this
    !> machine's (`ZARR_ENDIAN_NONE` means native).
    pure logical function zarr_swapped(dt)
        type(zarr_dtype), intent(in) :: dt  !! the data type
        zarr_swapped = (dt%endian == ZARR_ENDIAN_BIG .and. ZARR_LITTLE_ENDIAN_HOST) .or. &
                       (dt%endian == ZARR_ENDIAN_LITTLE .and. .not. ZARR_LITTLE_ENDIAN_HOST)
    end function zarr_swapped

    !> The NumPy typestr of `dt` as numcodecs writes it in a configuration
    !> (`<f8`, `|u1`): little-endian unless `dt` is big-endian.
    pure function zarr_numpy_str(dt) result(s)
        type(zarr_dtype), intent(in) :: dt  !! the data type
        character(len=:), allocatable :: s  !! its typestr
        type(zarr_dtype) :: t
        t = dt
        if (t%endian == ZARR_ENDIAN_NONE) t%endian = ZARR_ENDIAN_LITTLE
        s = t%typestr()
    end function zarr_numpy_str

    !> A byte as an unsigned value, 0..255.
    elemental integer function zarr_ubyte(b)
        integer(int8), intent(in) :: b  !! the byte
        zarr_ubyte = iand(int(b), 255)
    end function zarr_ubyte

    !> `n` bytes little-endian from `b(i)`, as an unsigned value (n <= 7) or
    !> a 64-bit pattern (n = 8).
    pure function zarr_get_le(b, i, n) result(v)
        integer(int8), intent(in) :: b(:)  !! the bytes
        integer, intent(in) :: i  !! first byte
        integer, intent(in) :: n  !! number of bytes
        integer(int64) :: v
        integer :: k
        v = 0
        do k = n - 1, 0, -1
            v = ior(shiftl(v, 8), int(iand(int(b(i + k)), 255), int64))
        end do
    end function zarr_get_le

    !> `n` bytes big-endian from `b(i)`, as an unsigned value (n <= 7).
    pure function zarr_get_be(b, i, n) result(v)
        integer(int8), intent(in) :: b(:)  !! the bytes
        integer, intent(in) :: i  !! first byte
        integer, intent(in) :: n  !! number of bytes
        integer(int64) :: v
        integer :: k
        v = 0
        do k = 0, n - 1
            v = ior(shiftl(v, 8), int(iand(int(b(i + k)), 255), int64))
        end do
    end function zarr_get_be

    !> The low `n` bytes of `v`, little-endian.
    pure function zarr_put_le(v, n) result(b)
        integer(int64), intent(in) :: v  !! the value
        integer, intent(in) :: n  !! number of bytes
        integer(int8) :: b(n)
        integer(int64) :: u
        integer :: k
        do k = 1, n
            u = iand(shiftr(v, 8 * (k - 1)), 255_int64)
            b(k) = int(merge(u - 256, u, u > 127), int8)
        end do
    end function zarr_put_le

    !> The low `n` bytes of `v`, big-endian.
    pure function zarr_put_be(v, n) result(b)
        integer(int64), intent(in) :: v  !! the value
        integer, intent(in) :: n  !! number of bytes
        integer(int8) :: b(n)
        b = zarr_put_le(v, n)
        b = b(n:1:-1)
    end function zarr_put_be

    ! -------------------------------------------------------------------------
    ! configuration
    ! -------------------------------------------------------------------------

    !> Parse `text` (absent: an empty object) as the configuration of `codec`.
    subroutine config_init(self, codec, stat, errmsg, text)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: codec  !! codec name, for messages
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=*), intent(in), optional :: text  !! the configuration as JSON text
        call self%destroy()
        self%codec = codec
        call zarr_json_init(self%json)
        if (present(text)) then
            call self%json%deserialize(self%root, text)
        else
            call self%json%deserialize(self%root, '{}')
        end if
        call zarr_json_check(self%json, codec // ' codec configuration', stat, errmsg)
        if (stat /= ZARR_OK) return
        if (zarr_json_type(self%json, self%root) /= json_object) &
            call zarr_codec_fail(codec, stat, errmsg, ZARR_ERR_METADATA, 'the configuration must be an object')
    end subroutine config_init

    !> Free the parsed configuration.
    subroutine config_destroy(self)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        if (associated(self%root)) call self%json%destroy(self%root)
        nullify(self%root)
    end subroutine config_destroy

    !> Member `name`, or null() if absent or JSON null.
    function member(self, name) result(p)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        type(json_value), pointer :: p
        logical(json_LK) :: found
        nullify(p)
        if (.not. associated(self%root)) return
        call self%json%get_child(self%root, name, p, found)
        if (.not. found) then
            nullify(p)
        else if (zarr_json_type(self%json, p) == json_null) then
            nullify(p)
        end if
    end function member

    !> True if member `name` is present and not null.
    logical function config_has(self, name)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        config_has = associated(member(self, name))
    end function config_has

    !> True if member `name` is a string.
    logical function config_is_string(self, name)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        type(json_value), pointer :: p
        p => member(self, name)
        config_is_string = .false.
        if (associated(p)) config_is_string = zarr_json_type(self%json, p) == json_string
    end function config_is_string

    !> Integer member `name`; `default` if absent (an error if there is no default).
    subroutine config_get_int(self, name, value, stat, errmsg, default)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        integer(int64), intent(out) :: value  !! the value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: default  !! value when the member is absent
        type(json_value), pointer :: p
        integer(json_IK) :: v
        stat = ZARR_OK
        value = 0
        p => member(self, name)
        if (.not. associated(p)) then
            if (present(default)) then
                value = default
            else
                call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, 'needs "' // name // '"')
            end if
            return
        end if
        if (zarr_json_type(self%json, p) /= json_integer) then
            call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, '"' // name // '" must be an integer')
            return
        end if
        call self%json%get(p, v)
        value = v
    end subroutine config_get_int

    !> Number member `name`, integer or not; `default` if absent (an error if
    !> there is no default).
    subroutine config_get_number(self, name, value, integral, stat, errmsg, default)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        real(real64), intent(out) :: value  !! the value
        logical, intent(out) :: integral  !! it is a JSON integer (or the default is used)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        real(real64), intent(in), optional :: default  !! value when the member is absent
        type(json_value), pointer :: p
        integer(json_IK) :: i
        real(json_RK) :: r
        stat = ZARR_OK
        value = 0
        integral = .true.
        p => member(self, name)
        if (.not. associated(p)) then
            if (present(default)) then
                value = default
            else
                call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, 'needs "' // name // '"')
            end if
            return
        end if
        select case (zarr_json_type(self%json, p))
        case (json_integer)
            call self%json%get(p, i)
            value = real(i, real64)
        case (json_real)
            call self%json%get(p, r)
            value = real(r, real64)
            integral = .false.
        case default
            call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, '"' // name // '" must be a number')
        end select
    end subroutine config_get_number

    !> String member `name`; `default` if absent (an error if there is no default).
    subroutine config_get_string(self, name, value, stat, errmsg, default)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        character(len=:), allocatable, intent(out) :: value  !! the value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=*), intent(in), optional :: default  !! value when the member is absent
        type(json_value), pointer :: p
        character(kind=json_CK, len=:), allocatable :: v
        stat = ZARR_OK
        p => member(self, name)
        if (.not. associated(p)) then
            if (present(default)) then
                value = default
            else
                value = ''
                call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, 'needs "' // name // '"')
            end if
            return
        end if
        if (zarr_json_type(self%json, p) /= json_string) then
            value = ''
            call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, '"' // name // '" must be a string')
            return
        end if
        call self%json%get(p, v)
        value = v
    end subroutine config_get_string

    !> Logical member `name`; `default` if absent (an error if there is no default).
    subroutine config_get_logical(self, name, value, stat, errmsg, default)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        logical, intent(out) :: value  !! the value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        logical, intent(in), optional :: default  !! value when the member is absent
        type(json_value), pointer :: p
        logical(json_LK) :: v
        stat = ZARR_OK
        value = .false.
        p => member(self, name)
        if (.not. associated(p)) then
            if (present(default)) then
                value = default
            else
                call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, 'needs "' // name // '"')
            end if
            return
        end if
        if (zarr_json_type(self%json, p) /= json_logical) then
            call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, '"' // name // '" must be true or false')
            return
        end if
        call self%json%get(p, v)
        value = v
    end subroutine config_get_logical

    !> Member `name` as an array of integers (required).
    subroutine config_get_int_list(self, name, values, stat, errmsg)
        class(zarr_codec_config), intent(inout) :: self  !! the configuration
        character(len=*), intent(in) :: name  !! member name
        integer(int64), allocatable, intent(out) :: values(:)  !! the values
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: p, c
        integer(json_IK) :: v, i, n
        stat = ZARR_OK
        p => member(self, name)
        if (.not. associated(p)) then
            allocate(values(0))
            call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, 'needs "' // name // '"')
            return
        end if
        n = 0
        if (zarr_json_type(self%json, p) == json_array) call self%json%info(p, n_children=n)
        allocate(values(n))
        if (zarr_json_type(self%json, p) /= json_array) then
            call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, '"' // name // '" must be an array')
            return
        end if
        do i = 1, n
            call self%json%get_child(p, i, c)
            if (zarr_json_type(self%json, c) /= json_integer) then
                call zarr_codec_fail(self%codec, stat, errmsg, ZARR_ERR_METADATA, &
                    '"' // name // '" must hold integers')
                return
            end if
            call self%json%get(c, v)
            values(i) = v
        end do
    end subroutine config_get_int_list

end module zarr_codec_base
