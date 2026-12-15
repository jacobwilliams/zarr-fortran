!> The array→bytes codec `bytes` and the array→array codec `transpose`
!> (v3). Zarr v2 has neither in its metadata, but its arrays get both: a
!> `bytes` codec with the byte order of the data type, and a `transpose` for
!> `"order": "F"`.
module zarr_codec_bytes
    use zarr_kinds
    use zarr_data_types, only: zarr_byteswap, ZARR_ENDIAN_NONE, ZARR_ENDIAN_LITTLE, ZARR_ENDIAN_BIG
    use zarr_meta, only: zarr_codec_spec
    use zarr_layout, only: zarr_permute
    use zarr_codec_base
    implicit none
    private

    public :: zarr_bytes_codec_init, zarr_transpose_codec_init

    !> `bytes`: the elements in C order, in a given byte order.
    type, extends(zarr_codec), public :: zarr_bytes_codec
        integer :: endian = ZARR_ENDIAN_NONE  !! byte order of the encoded elements
        integer :: item_size = 1              !! bytes per element
        integer :: component_size = 1         !! bytes per swapped unit (half an element for complex)
        integer(int64) :: nbytes = 0          !! bytes of a whole chunk
    contains
        procedure :: configure => bytes_configure
        procedure :: encode => bytes_encode
        procedure :: decode => bytes_decode
        procedure :: to_spec => bytes_to_spec
        procedure :: passthrough => bytes_passthrough
    end type zarr_bytes_codec

    !> `transpose`: axis `k` of the encoded chunk is axis `order(k)` of the
    !> decoded one.
    type, extends(zarr_codec), public :: zarr_transpose_codec
        integer, allocatable :: order(:)         !! the permutation, 0-based
        integer(int64), allocatable :: shape(:)  !! decoded chunk shape
        integer :: item_size = 1                 !! bytes per element
    contains
        procedure :: configure => transpose_configure
        procedure :: encode => transpose_encode
        procedure :: decode => transpose_decode
        procedure :: to_spec => transpose_to_spec
    end type zarr_transpose_codec

contains

    ! -------------------------------------------------------------------------
    ! bytes
    ! -------------------------------------------------------------------------

    !> Set up a `bytes` codec for chunks `repr` stored with byte order `endian`.
    subroutine zarr_bytes_codec_init(self, repr, endian)
        type(zarr_bytes_codec), intent(inout) :: self  !! the codec
        type(zarr_chunk_repr), intent(in) :: repr  !! the chunk
        integer, intent(in) :: endian  !! `ZARR_ENDIAN_*`
        self%name = 'bytes'
        self%kind = ZARR_CODEC_ARRAY_BYTES
        self%endian = endian
        self%item_size = repr%dtype%item_size
        self%component_size = repr%dtype%component_size()
        self%nbytes = product(repr%shape) * repr%dtype%item_size
    end subroutine zarr_bytes_codec_init

    !> Read `endian` (`little` or `big`; only optional for 1-byte types).
    subroutine bytes_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_bytes_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: endian
        integer :: e
        if (zarr_format /= 3) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only exists in Zarr v3')
            return
        end if
        call cfg%get_string('endian', endian, stat, errmsg, '')
        if (stat /= ZARR_OK) return
        select case (endian)
        case ('little'); e = ZARR_ENDIAN_LITTLE
        case ('big');    e = ZARR_ENDIAN_BIG
        case ('')
            e = ZARR_ENDIAN_NONE
            if (repr%dtype%component_size() > 1) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, &
                    'needs "endian" for a multi-byte data type')
                return
            end if
        case default
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'endian "' // endian // '"')
            return
        end select
        call zarr_bytes_codec_init(self, repr, e)
    end subroutine bytes_configure

    !> True if the encoded byte order is not the host's.
    pure logical function needs_swap(self)
        class(zarr_bytes_codec), intent(in) :: self  !! the codec
        needs_swap = self%component_size > 1 .and. &
            ((self%endian == ZARR_ENDIAN_BIG .and. ZARR_LITTLE_ENDIAN_HOST) .or. &
             (self%endian == ZARR_ENDIAN_LITTLE .and. .not. ZARR_LITTLE_ENDIAN_HOST))
    end function needs_swap

    !> In the host's byte order (or of one-byte elements), the bytes are the
    !> elements as they are.
    pure logical function bytes_passthrough(self)
        class(zarr_bytes_codec), intent(in) :: self  !! the codec
        bytes_passthrough = .not. needs_swap(self)
    end function bytes_passthrough

    !> Native elements to the encoded byte order.
    subroutine bytes_encode(self, input, output, stat, errmsg)
        class(zarr_bytes_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        if (size(input, kind=int64) /= self%nbytes) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'chunk of the wrong size')
            return
        end if
        output = input
        if (needs_swap(self)) call zarr_byteswap(output, self%component_size)
        stat = ZARR_OK
    end subroutine bytes_encode

    !> Encoded elements to native ones, checking that the chunk is whole.
    subroutine bytes_decode(self, input, output, stat, errmsg)
        class(zarr_bytes_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        if (size(input, kind=int64) /= self%nbytes) then
            call zarr_fail(stat, errmsg, ZARR_ERR_CORRUPT, 'decoded chunk has ' // &
                zarr_itoa(size(input, kind=int64)) // ' bytes instead of ' // zarr_itoa(self%nbytes))
            return
        end if
        output = input
        if (needs_swap(self)) call zarr_byteswap(output, self%component_size)
        stat = ZARR_OK
    end subroutine bytes_decode

    !> `{"name": "bytes", "configuration": {"endian": ...}}` (no configuration
    !> for 1-byte types, as zarr-python writes it).
    subroutine bytes_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_bytes_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        if (zarr_format /= 3) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only exists in Zarr v3')
            return
        end if
        spec%name = 'bytes'
        select case (self%endian)
        case (ZARR_ENDIAN_LITTLE); spec%configuration = '{"endian": "little"}'
        case (ZARR_ENDIAN_BIG);    spec%configuration = '{"endian": "big"}'
        end select
        stat = ZARR_OK
    end subroutine bytes_to_spec

    ! -------------------------------------------------------------------------
    ! transpose
    ! -------------------------------------------------------------------------

    !> Set up a `transpose` codec with permutation `order` (0-based) for
    !> chunks `repr`, which it changes to the transposed shape.
    subroutine zarr_transpose_codec_init(self, repr, order)
        type(zarr_transpose_codec), intent(inout) :: self  !! the codec
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: order(:)  !! the permutation
        self%name = 'transpose'
        self%kind = ZARR_CODEC_ARRAY_ARRAY
        self%order = order
        self%shape = repr%shape
        self%item_size = repr%dtype%item_size
        repr%shape = repr%shape(order + 1)
    end subroutine zarr_transpose_codec_init

    !> Read `order`, a permutation of the dimensions.
    subroutine transpose_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_transpose_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), allocatable :: order(:)
        integer :: r, k
        if (zarr_format /= 3) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only exists in Zarr v3')
            return
        end if
        call cfg%get_int_list('order', order, stat, errmsg)
        if (stat /= ZARR_OK) return
        r = size(repr%shape)
        if (size(order) /= r) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'order must have one entry per dimension')
            return
        end if
        do k = 0, r - 1
            if (count(order == k) /= 1) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, &
                    'order must be a permutation of 0..' // zarr_itoa(int(r - 1, int64)))
                return
            end if
        end do
        call zarr_transpose_codec_init(self, repr, int(order))
    end subroutine transpose_configure

    !> Transpose a decoded chunk.
    subroutine transpose_encode(self, input, output, stat, errmsg)
        class(zarr_transpose_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        if (size(input, kind=int64) /= product(self%shape) * self%item_size) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'chunk of the wrong size')
            return
        end if
        allocate(output(size(input)))
        call zarr_permute(input, self%shape, self%order + 1, self%item_size, output)
        stat = ZARR_OK
    end subroutine transpose_encode

    !> Transpose back.
    subroutine transpose_decode(self, input, output, stat, errmsg)
        class(zarr_transpose_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: inverse(size(self%order)), k
        if (size(input, kind=int64) /= product(self%shape) * self%item_size) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'chunk of the wrong size')
            return
        end if
        do k = 1, size(self%order)
            inverse(self%order(k) + 1) = k
        end do
        allocate(output(size(input)))
        call zarr_permute(input, self%shape(self%order + 1), inverse, self%item_size, output)
        stat = ZARR_OK
    end subroutine transpose_decode

    !> `{"name": "transpose", "configuration": {"order": [...]}}`.
    subroutine transpose_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_transpose_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: k
        if (zarr_format /= 3) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, &
                'only exists in Zarr v3 (v2 has "order": "F")')
            return
        end if
        spec%name = 'transpose'
        spec%configuration = '{"order": ['
        do k = 1, size(self%order)
            if (k > 1) spec%configuration = spec%configuration // ', '
            spec%configuration = spec%configuration // zarr_itoa(int(self%order(k), int64))
        end do
        spec%configuration = spec%configuration // ']}'
        stat = ZARR_OK
    end subroutine transpose_to_spec

end module zarr_codec_bytes
