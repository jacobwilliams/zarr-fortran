!> Array and group metadata: one model for Zarr v2 and v3, parsed from and
!> written to `zarr.json` (v3) and `.zarray`/`.zgroup`/`.zattrs` (v2).
!>
!> Shapes and chunk shapes are kept in Zarr's order (slowest-varying dimension
!> first), exactly as the metadata gives them. Attributes, codec configurations
!> and kept extension members are stored as JSON text, so a `zarr_metadata`
!> is an ordinary value: copying it is plain assignment.
module zarr_meta
    use zarr_kinds
    use zarr_data_types
    use zarr_json
    implicit none
    private

    integer, parameter, public :: ZARR_NODE_ARRAY = 1
    integer, parameter, public :: ZARR_NODE_GROUP = 2

    ! Chunk key encodings.
    integer, parameter, public :: ZARR_KEY_DEFAULT = 1   !! v3 `default`: c/0/1
    integer, parameter, public :: ZARR_KEY_V2      = 2   !! v2, and v3 `v2`: 0.1

    !> A codec (v3) or a v2 compressor/filter: its name (v2: its `id`) and its
    !> configuration as a JSON object, unallocated if it has none.
    type, public :: zarr_codec_spec
        character(len=:), allocatable :: name
        character(len=:), allocatable :: configuration
    end type zarr_codec_spec

    !> One dimension name; unallocated for JSON `null`.
    type, public :: zarr_dimension_name
        character(len=:), allocatable :: name
    end type zarr_dimension_name

    !> Metadata of an array or a group.
    type, public :: zarr_metadata
        integer :: zarr_format = 3
        integer :: node_type = ZARR_NODE_ARRAY
        ! ---- arrays only
        integer(int64), allocatable :: shape(:)        !! Zarr order
        integer(int64), allocatable :: chunks(:)       !! chunk (v3: chunk grid) shape, Zarr order
        type(zarr_dtype) :: dtype
        integer(int8), allocatable :: fill_value(:)    !! one element, native byte order; unallocated is v2's null
        integer :: key_encoding = ZARR_KEY_DEFAULT
        character(len=1) :: separator = '/'
        type(zarr_codec_spec), allocatable :: codecs(:)        !! v3
        character(len=1) :: order = 'C'                        !! v2: 'C' or 'F'
        type(zarr_codec_spec), allocatable :: filters(:)       !! v2; unallocated is null
        type(zarr_codec_spec), allocatable :: compressor       !! v2; unallocated is null
        type(zarr_dimension_name), allocatable :: dimension_names(:)  !! none given if unallocated
        ! ---- arrays and groups
        character(len=:), allocatable :: attributes    !! JSON object
        character(len=:), allocatable :: extensions    !! JSON object of extra members kept as they were
    end type zarr_metadata

    public :: zarr_parse_v3, zarr_parse_v2, zarr_write_v3, zarr_write_v2
    public :: zarr_codec_list, zarr_codec_list_text

    character(len=*), parameter :: V3_ARRAY_KEYS(11) = [character(len=20) :: &
        'zarr_format', 'node_type', 'shape', 'data_type', 'chunk_grid', 'chunk_key_encoding', &
        'fill_value', 'codecs', 'attributes', 'storage_transformers', 'dimension_names']
    character(len=*), parameter :: V3_GROUP_KEYS(3) = [character(len=20) :: &
        'zarr_format', 'node_type', 'attributes']
    character(len=*), parameter :: V2_ARRAY_KEYS(9) = [character(len=20) :: &
        'zarr_format', 'shape', 'chunks', 'dtype', 'compressor', 'fill_value', 'order', &
        'filters', 'dimension_separator']
    character(len=*), parameter :: V2_GROUP_KEYS(1) = [character(len=20) :: 'zarr_format']

contains

    ! =========================================================================
    ! v3
    ! =========================================================================

    !> Parse a v3 `zarr.json` (array or group).
    subroutine zarr_parse_v3(text, md, stat, errmsg)
        character(len=*), intent(in) :: text  !! text of `zarr.json`
        type(zarr_metadata), intent(out) :: md  !! the metadata
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(json_core) :: json
        type(json_value), pointer :: root

        call zarr_json_init(json)
        call json%deserialize(root, text)
        call zarr_json_check(json, 'zarr.json', stat, errmsg)
        if (stat == ZARR_OK) call body()
        call json%destroy(root)

    contains

        !> The work, in a contained procedure so that the JSON is always destroyed.
        subroutine body()
            type(json_value), pointer :: p, q, sep
            character(len=:), allocatable :: s
            integer(int64) :: v
            integer(json_IK) :: n_transformers

            md%zarr_format = 3
            if (zarr_json_type(json, root) /= json_object) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'zarr.json must be a JSON object')
                return
            end if
            call member_int(json, root, 'zarr_format', v, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (v /= 3) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'zarr.json: zarr_format must be 3')
                return
            end if
            call member_string(json, root, 'node_type', s, stat, errmsg)
            if (stat /= ZARR_OK) return
            select case (s)
            case ('array')
                md%node_type = ZARR_NODE_ARRAY
                call extra_members(json, root, V3_ARRAY_KEYS, .true., md%extensions, stat, errmsg)
            case ('group')
                md%node_type = ZARR_NODE_GROUP
                call extra_members(json, root, V3_GROUP_KEYS, .true., md%extensions, stat, errmsg)
            case default
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'zarr.json: invalid node_type "' // s // '"')
            end select
            if (stat /= ZARR_OK) return

            call optional_object(json, root, 'attributes', md%attributes, stat, errmsg)
            if (stat /= ZARR_OK .or. md%node_type == ZARR_NODE_GROUP) return

            ! ---- shape and data type
            call member_int_vector(json, root, 'shape', 0_int64, md%shape, stat, errmsg)
            if (stat /= ZARR_OK) return
            call get_member(json, root, 'data_type', p, stat, errmsg)
            if (stat /= ZARR_OK) return
            call v3_data_type(json, p, md%dtype, stat, errmsg)
            if (stat /= ZARR_OK) return

            ! ---- chunk grid
            call get_member(json, root, 'chunk_grid', p, stat, errmsg)
            if (stat /= ZARR_OK) return
            call member_string(json, p, 'name', s, stat, errmsg, 'chunk_grid')
            if (stat /= ZARR_OK) return
            if (s /= 'regular') then
                call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported chunk grid "' // s // '"')
                return
            end if
            call get_member(json, p, 'configuration', q, stat, errmsg, 'chunk_grid')
            if (stat /= ZARR_OK) return
            call member_int_vector(json, q, 'chunk_shape', 1_int64, md%chunks, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (size(md%chunks) /= size(md%shape)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'chunk_shape and shape have different ranks')
                return
            end if

            ! ---- chunk key encoding
            call get_member(json, root, 'chunk_key_encoding', p, stat, errmsg)
            if (stat /= ZARR_OK) return
            call member_string(json, p, 'name', s, stat, errmsg, 'chunk_key_encoding')
            if (stat /= ZARR_OK) return
            select case (s)
            case ('default')
                md%key_encoding = ZARR_KEY_DEFAULT
                md%separator = '/'
            case ('v2')
                md%key_encoding = ZARR_KEY_V2
                md%separator = '.'
            case default
                call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported chunk key encoding "' // s // '"')
                return
            end select
            call child(json, p, 'configuration', q)
            if (associated(q)) then
                call child(json, q, 'separator', sep)
                if (associated(sep)) then
                    call string_value(json, sep, 'chunk_key_encoding separator', s, stat, errmsg)
                    if (stat /= ZARR_OK) return
                    call set_separator(s, md%separator, stat, errmsg)
                    if (stat /= ZARR_OK) return
                end if
            end if

            ! ---- fill value
            call get_member(json, root, 'fill_value', p, stat, errmsg)
            if (stat /= ZARR_OK) return
            call zarr_fill_from_json(json, p, md%dtype, 3, md%fill_value, stat, errmsg)
            if (stat /= ZARR_OK) return

            ! ---- codecs
            call get_member(json, root, 'codecs', p, stat, errmsg)
            if (stat /= ZARR_OK) return
            call zarr_codec_list(json, p, .false., md%codecs, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (size(md%codecs) == 0) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'codecs must not be empty')
                return
            end if

            ! ---- optional members
            call child(json, root, 'storage_transformers', p)
            if (associated(p)) then
                call json%info(p, n_children=n_transformers)
                if (zarr_json_type(json, p) /= json_array) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'storage_transformers must be an array')
                    return
                end if
                if (n_transformers > 0) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'storage transformers are not supported')
                    return
                end if
            end if

            call child(json, root, 'dimension_names', p)
            if (associated(p)) then
                if (zarr_json_type(json, p) /= json_null) then
                    call dimension_names(json, p, size(md%shape), md%dimension_names, stat, errmsg)
                    if (stat /= ZARR_OK) return
                end if
            end if
        end subroutine body

    end subroutine zarr_parse_v3

    !> Write `md` as the text of a v3 `zarr.json`.
    subroutine zarr_write_v3(md, text, stat, errmsg)
        type(zarr_metadata), intent(in) :: md  !! the metadata
        character(len=:), allocatable, intent(out) :: text  !! text of `zarr.json`
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(json_core) :: json
        type(json_value), pointer :: root

        call zarr_json_init(json)
        call json%create_object(root, '')
        call body()
        if (stat == ZARR_OK) then
            call json%serialize(root, text)
            call zarr_json_check(json, 'writing zarr.json', stat, errmsg)
        end if
        call json%destroy(root)

    contains

        !> The work, in a contained procedure so that the JSON is always destroyed.
        subroutine body()
            type(json_value), pointer :: p, q, r
            integer :: i

            stat = ZARR_OK
            if (md%node_type == ZARR_NODE_GROUP) then
                call add_object_text(json, root, 'attributes', md%attributes, stat, errmsg)
                if (stat /= ZARR_OK) return
                call json%add(root, 'zarr_format', 3_json_IK)
                call json%add(root, 'node_type', 'group')
                call add_members_text(json, root, md%extensions, stat, errmsg)
                return
            end if

            call check_array(md, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (.not. allocated(md%fill_value)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'a v3 array needs a fill value')
                return
            end if

            call json%add(root, 'shape', int(md%shape, json_IK))
            call add_v3_data_type(json, root, md%dtype)

            call json%create_object(p, 'chunk_grid')
            call json%add(p, 'name', 'regular')
            call json%create_object(q, 'configuration')
            call json%add(q, 'chunk_shape', int(md%chunks, json_IK))
            call json%add(p, q)
            call json%add(root, p)

            call json%create_object(p, 'chunk_key_encoding')
            if (md%key_encoding == ZARR_KEY_V2) then
                call json%add(p, 'name', 'v2')
            else
                call json%add(p, 'name', 'default')
            end if
            call json%create_object(q, 'configuration')
            call json%add(q, 'separator', md%separator)
            call json%add(p, q)
            call json%add(root, p)

            call zarr_fill_to_json(json, root, md%dtype, 3, md%fill_value, stat, errmsg)
            if (stat /= ZARR_OK) return

            call json%create_array(p, 'codecs')
            call json%add(root, p)
            if (allocated(md%codecs)) then
                do i = 1, size(md%codecs)
                    call json%create_object(q, '')
                    call json%add(q, 'name', md%codecs(i)%name)
                    if (allocated(md%codecs(i)%configuration)) then
                        call add_object_text(json, q, 'configuration', md%codecs(i)%configuration, stat, errmsg)
                        if (stat /= ZARR_OK) return
                    end if
                    call json%add(p, q)
                end do
            end if

            call add_object_text(json, root, 'attributes', md%attributes, stat, errmsg)
            if (stat /= ZARR_OK) return

            if (allocated(md%dimension_names)) then
                call json%create_array(r, 'dimension_names')
                do i = 1, size(md%dimension_names)
                    if (allocated(md%dimension_names(i)%name)) then
                        call json%add(r, '', md%dimension_names(i)%name)
                    else
                        call json%add(r, '')
                    end if
                end do
                call json%add(root, r)
            end if

            call json%add(root, 'zarr_format', 3_json_IK)
            call json%add(root, 'node_type', 'array')
            call json%create_array(p, 'storage_transformers')
            call json%add(root, p)
            call add_members_text(json, root, md%extensions, stat, errmsg)
        end subroutine body

    end subroutine zarr_write_v3

    ! =========================================================================
    ! v2
    ! =========================================================================

    !> Parse v2 metadata: `text` is the `.zarray` or `.zgroup` document (as
    !> `node_type` says), `attrs` the `.zattrs` document if there is one. For
    !> arrays, an `_ARRAY_DIMENSIONS` attribute (xarray's convention) becomes
    !> the dimension names.
    subroutine zarr_parse_v2(node_type, text, attrs, md, stat, errmsg)
        integer, intent(in) :: node_type  !! `ZARR_NODE_ARRAY` (`text` is `.zarray`) or `ZARR_NODE_GROUP` (`.zgroup`)
        character(len=*), intent(in) :: text  !! text of `.zarray` or `.zgroup`
        character(len=*), intent(in), optional :: attrs  !! text of `.zattrs`, if there is one
        type(zarr_metadata), intent(out) :: md  !! the metadata
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(json_core) :: json
        type(json_value), pointer :: root, aroot
        character(len=:), allocatable :: what

        what = merge('.zarray', '.zgroup', node_type == ZARR_NODE_ARRAY)
        nullify(aroot)
        call zarr_json_init(json)
        call json%deserialize(root, text)
        call zarr_json_check(json, what, stat, errmsg)
        if (stat == ZARR_OK) call body()
        if (stat == ZARR_OK .and. present(attrs)) call attributes()
        call json%destroy(root)
        if (associated(aroot)) call json%destroy(aroot)

    contains

        !> The work, in a contained procedure so that the JSON is always destroyed.
        subroutine body()
            type(json_value), pointer :: p, fill
            character(len=:), allocatable :: s
            integer(int64) :: v

            md%zarr_format = 2
            md%node_type = node_type
            md%key_encoding = ZARR_KEY_V2
            md%separator = '.'
            if (zarr_json_type(json, root) /= json_object) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, what // ' must be a JSON object')
                return
            end if
            call member_int(json, root, 'zarr_format', v, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (v /= 2) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, what // ': zarr_format must be 2')
                return
            end if
            if (node_type == ZARR_NODE_GROUP) then
                call extra_members(json, root, V2_GROUP_KEYS, .false., md%extensions, stat, errmsg)
                return
            end if
            call extra_members(json, root, V2_ARRAY_KEYS, .false., md%extensions, stat, errmsg)
            if (stat /= ZARR_OK) return

            call member_int_vector(json, root, 'shape', 0_int64, md%shape, stat, errmsg)
            if (stat /= ZARR_OK) return
            call member_int_vector(json, root, 'chunks', 1_int64, md%chunks, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (size(md%chunks) /= size(md%shape)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'chunks and shape have different ranks')
                return
            end if

            call get_member(json, root, 'dtype', p, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (zarr_json_type(json, p) /= json_string) then
                call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'structured dtypes are not supported')
                return
            end if
            call json%get(p, s)
            call zarr_dtype_from_typestr(s, md%dtype, stat, errmsg)
            if (stat /= ZARR_OK) return

            ! (read after the filters: the first one says what `|O` holds)
            call get_member(json, root, 'fill_value', fill, stat, errmsg)
            if (stat /= ZARR_OK) return

            call member_string(json, root, 'order', s, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (s /= 'C' .and. s /= 'F') then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'order must be "C" or "F"')
                return
            end if
            md%order = s

            call get_member(json, root, 'compressor', p, stat, errmsg)
            if (stat /= ZARR_OK) return
            if (zarr_json_type(json, p) /= json_null) then
                allocate(md%compressor)
                call v2_codec(json, p, md%compressor, stat, errmsg)
                if (stat /= ZARR_OK) return
            end if

            call child(json, root, 'filters', p)
            if (associated(p)) then
                if (zarr_json_type(json, p) /= json_null) then
                    call zarr_codec_list(json, p, .true., md%filters, stat, errmsg)
                    if (stat /= ZARR_OK) return
                end if
            end if
            if (md%dtype%kind == ZARR_KIND_OBJECT) then
                call object_type(md, stat, errmsg)
                if (stat /= ZARR_OK) return
            end if

            if (zarr_json_type(json, fill) /= json_null) then
                call zarr_fill_from_json(json, fill, md%dtype, 2, md%fill_value, stat, errmsg)
                if (stat /= ZARR_OK) return
            end if

            call child(json, root, 'dimension_separator', p)
            if (associated(p)) then
                call string_value(json, p, 'dimension_separator', s, stat, errmsg)
                if (stat /= ZARR_OK) return
                call set_separator(s, md%separator, stat, errmsg)
            end if
        end subroutine body

        !> Parse `.zattrs`, taking `_ARRAY_DIMENSIONS` out as dimension names.
        subroutine attributes()
            type(json_value), pointer :: p
            integer :: ndim
            call json%deserialize(aroot, attrs)
            call zarr_json_check(json, '.zattrs', stat, errmsg)
            if (stat /= ZARR_OK) return
            if (zarr_json_type(json, aroot) /= json_object) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, '.zattrs must be a JSON object')
                return
            end if
            if (node_type == ZARR_NODE_ARRAY) then
                call child(json, aroot, '_ARRAY_DIMENSIONS', p)
                if (associated(p)) then
                    ndim = size(md%shape)
                    if (all_strings(json, p, ndim)) then
                        call dimension_names(json, p, ndim, md%dimension_names, stat, errmsg)
                        if (stat /= ZARR_OK) return
                        call json%remove(p)
                    end if
                end if
            end if
            call json%serialize(aroot, md%attributes)
        end subroutine attributes

    end subroutine zarr_parse_v2

    !> Write `md` as v2 metadata: `text` is the `.zarray` or `.zgroup`
    !> document, `attrs` the `.zattrs` document (dimension names go into its
    !> `_ARRAY_DIMENSIONS` when every dimension has one).
    subroutine zarr_write_v2(md, text, attrs, stat, errmsg)
        type(zarr_metadata), intent(in) :: md  !! the metadata
        character(len=:), allocatable, intent(out) :: text  !! text of `.zarray` or `.zgroup`
        character(len=:), allocatable, intent(out) :: attrs  !! text of `.zattrs`
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(json_core) :: json
        type(json_value), pointer :: root, aroot

        call zarr_json_init(json)
        call json%create_object(root, '')
        call json%create_object(aroot, '')
        call body()
        if (stat == ZARR_OK) then
            call json%serialize(root, text)
            call json%serialize(aroot, attrs)
            call zarr_json_check(json, 'writing v2 metadata', stat, errmsg)
        end if
        call json%destroy(root)
        call json%destroy(aroot)

    contains

        !> The work, in a contained procedure so that the JSON is always destroyed.
        subroutine body()
            type(json_value), pointer :: p, q
            integer :: i

            stat = ZARR_OK
            if (md%node_type == ZARR_NODE_ARRAY) then
                call check_array(md, stat, errmsg)
                if (stat /= ZARR_OK) return
                call json%add(root, 'shape', int(md%shape, json_IK))
                call json%add(root, 'chunks', int(md%chunks, json_IK))
                call json%add(root, 'dtype', md%dtype%typestr())
                call zarr_fill_to_json(json, root, md%dtype, 2, md%fill_value, stat, errmsg)
                if (stat /= ZARR_OK) return
                call json%add(root, 'order', md%order)
                if (allocated(md%filters)) then
                    call json%create_array(p, 'filters')
                    call json%add(root, p)
                    do i = 1, size(md%filters)
                        call v2_codec_object(json, p, '', md%filters(i), stat, errmsg)
                        if (stat /= ZARR_OK) return
                    end do
                else
                    call json%add(root, 'filters')
                end if
                call json%add(root, 'dimension_separator', md%separator)
                if (allocated(md%compressor)) then
                    call v2_codec_object(json, root, 'compressor', md%compressor, stat, errmsg)
                    if (stat /= ZARR_OK) return
                else
                    call json%add(root, 'compressor')
                end if

                if (allocated(md%dimension_names)) then
                    if (all([(allocated(md%dimension_names(i)%name), i = 1, size(md%dimension_names))])) then
                        call json%create_array(q, '_ARRAY_DIMENSIONS')
                        do i = 1, size(md%dimension_names)
                            call json%add(q, '', md%dimension_names(i)%name)
                        end do
                        call json%add(aroot, q)
                    end if
                end if
            end if
            call json%add(root, 'zarr_format', 2_json_IK)
            call add_members_text(json, root, md%extensions, stat, errmsg)
            if (stat /= ZARR_OK) return
            call add_members_text(json, aroot, md%attributes, stat, errmsg)
        end subroutine body

    end subroutine zarr_write_v2

    ! =========================================================================
    ! shared helpers
    ! =========================================================================

    !> A v3 `data_type`: a string (a core type, `string`,
    !> `variable_length_bytes`, `r<N>`) or an object with a name and a
    !> configuration (`fixed_length_utf32`, `null_terminated_bytes` and
    !> `raw_bytes` with `length_bytes`; `numpy.datetime64` and
    !> `numpy.timedelta64` with `unit` and `scale_factor`).
    subroutine v3_data_type(json, p, dt, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: p  !! the `data_type` member
        type(zarr_dtype), intent(out) :: dt  !! the data type
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: c
        character(len=:), allocatable :: name, unit
        integer(int64) :: n, scale

        select case (zarr_json_type(json, p))
        case (json_string)
            call json%get(p, name)
            call zarr_dtype_from_v3(name, dt, stat, errmsg)
            return
        case (json_object)
        case default
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'data_type must be a string or an object')
            return
        end select
        call member_string(json, p, 'name', name, stat, errmsg, 'data_type')
        if (stat /= ZARR_OK) return
        call child(json, p, 'configuration', c)
        select case (name)
        case ('fixed_length_utf32', 'null_terminated_bytes', 'raw_bytes')
            if (.not. associated(c)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'data_type ' // name // ' needs a configuration')
                return
            end if
            call member_int(json, c, 'length_bytes', n, stat, errmsg)
            if (stat /= ZARR_OK) return
            select case (name)
            case ('fixed_length_utf32')
                call zarr_dtype_sized(ZARR_KIND_UTF32, n, dt, stat, errmsg)
            case ('null_terminated_bytes')
                call zarr_dtype_sized(ZARR_KIND_BYTES, n, dt, stat, errmsg)
            case default
                call zarr_dtype_sized(ZARR_KIND_RAW, n, dt, stat, errmsg)
            end select
        case ('numpy.datetime64', 'numpy.timedelta64')
            if (.not. associated(c)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'data_type ' // name // ' needs a configuration')
                return
            end if
            call member_string(json, c, 'unit', unit, stat, errmsg, 'data_type')
            if (stat /= ZARR_OK) return
            call member_int(json, c, 'scale_factor', scale, stat, errmsg)
            if (stat /= ZARR_OK) return
            call zarr_dtype_time(merge(ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA, name == 'numpy.datetime64'), &
                                 unit, scale, dt, stat, errmsg)
        case default
            if (associated(c)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported data type: ' // name)
            else
                call zarr_dtype_from_v3(name, dt, stat, errmsg)
            end if
        end select
    end subroutine v3_data_type

    !> Add member `data_type` of a v3 array.
    subroutine add_v3_data_type(json, root, dt)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: root  !! the `zarr.json` object
        type(zarr_dtype), intent(in) :: dt  !! the data type
        type(json_value), pointer :: p, c
        select case (dt%kind)
        case (ZARR_KIND_UTF32, ZARR_KIND_BYTES, ZARR_KIND_RAW, ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA)
            if (dt%kind == ZARR_KIND_RAW .and. dt%bits_name) then
                call json%add(root, 'data_type', dt%v3_name())
                return
            end if
            call json%create_object(p, 'data_type')
            call json%add(p, 'name', dt%v3_name())
            call json%create_object(c, 'configuration')
            if (dt%kind == ZARR_KIND_DATETIME .or. dt%kind == ZARR_KIND_TIMEDELTA) then
                call json%add(c, 'unit', trim(dt%unit))
                call json%add(c, 'scale_factor', int(dt%scale_factor, json_IK))
            else
                call json%add(c, 'length_bytes', int(dt%item_size, json_IK))
            end if
            call json%add(p, c)
            call json%add(root, p)
        case default
            call json%add(root, 'data_type', dt%v3_name())
        end select
    end subroutine add_v3_data_type

    !> What a v2 `|O` array holds, from its object codec (the first filter):
    !> `vlen-utf8` strings or `vlen-bytes` bytes.
    subroutine object_type(md, stat, errmsg)
        type(zarr_metadata), intent(inout) :: md  !! v2 array metadata with dtype `|O`
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: id
        stat = ZARR_OK
        id = ''
        if (allocated(md%filters)) then
            if (size(md%filters) > 0) id = md%filters(1)%name
        end if
        select case (id)
        case ('vlen-utf8')
            md%dtype%kind = ZARR_KIND_STRING
        case ('vlen-bytes')
            md%dtype%kind = ZARR_KIND_VLEN_BYTES
        case ('')
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'an object (|O) array needs an object codec as its first filter')
        case default
            call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'object arrays with the object codec "' // id // &
                '" (only vlen-utf8 and vlen-bytes are supported)')
        end select
    end subroutine object_type

    !> Shape and chunk shape are consistent and the data type is set.
    subroutine check_array(md, stat, errmsg)
        type(zarr_metadata), intent(in) :: md  !! array metadata
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (.not. allocated(md%shape) .or. .not. allocated(md%chunks)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'array metadata needs a shape and a chunk shape')
        else if (size(md%shape) /= size(md%chunks)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'shape and chunk shape have different ranks')
        else if (any(md%shape < 0) .or. any(md%chunks < 1)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'invalid shape or chunk shape')
        else if (md%dtype%kind == 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'array metadata needs a data type')
        end if
    end subroutine check_array

    !> Check a key separator (`/` or `.`) and set it.
    subroutine set_separator(s, separator, stat, errmsg)
        character(len=*), intent(in) :: s  !! the separator as given
        character(len=1), intent(inout) :: separator  !! the separator, set if `s` is valid
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (s == '/' .or. s == '.') then
            separator = s
        else
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'separator must be "/" or "."')
        end if
    end subroutine set_separator

    !> Member `name` of `c`'s parent object `obj`, or a null pointer if `obj` is
    !> not an object or has no such member. (json-fortran's `get_child` by name
    !> raises an exception for a missing member unless `found` is passed.)
    subroutine child(json, obj, name, c)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: obj  !! JSON object
        character(len=*), intent(in) :: name  !! member name
        type(json_value), pointer :: c  !! the member; null if there is none
        logical(json_LK) :: found
        nullify(c)
        if (.not. associated(obj)) return
        if (zarr_json_type(json, obj) /= json_object) return
        call json%get_child(obj, name, c, found)
        if (.not. found) nullify(c)
    end subroutine child

    !> Pointer to member `name` of object `obj`; an error if it is missing.
    subroutine get_member(json, obj, name, p, stat, errmsg, context)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: obj  !! JSON object
        character(len=*), intent(in) :: name  !! member name
        type(json_value), pointer :: p  !! the member
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=*), intent(in), optional :: context  !! what is being read, for error messages
        stat = ZARR_OK
        nullify(p)
        call child(json, obj, name, p)
        if (.not. associated(p)) then
            if (present(context)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'missing ' // context // '.' // name)
            else
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'missing ' // name)
            end if
        end if
    end subroutine get_member

    !> An integer member of an object.
    subroutine member_int(json, obj, name, v, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: obj  !! JSON object
        character(len=*), intent(in) :: name  !! member name
        integer(int64), intent(out) :: v  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: p
        integer(json_IK) :: ival
        v = 0
        call get_member(json, obj, name, p, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (zarr_json_type(json, p) /= json_integer) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, name // ' must be an integer')
            return
        end if
        call json%get(p, ival)
        v = int(ival, int64)
    end subroutine member_int

    !> A string member of an object.
    subroutine member_string(json, obj, name, s, stat, errmsg, context)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: obj  !! JSON object
        character(len=*), intent(in) :: name  !! member name
        character(len=:), allocatable, intent(out) :: s  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=*), intent(in), optional :: context  !! what is being read, for error messages
        type(json_value), pointer :: p
        s = ''
        call get_member(json, obj, name, p, stat, errmsg, context)
        if (stat /= ZARR_OK) return
        call string_value(json, p, name, s, stat, errmsg)
    end subroutine member_string

    !> The string a JSON value holds; an error if it is not a string.
    subroutine string_value(json, p, what, s, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: p  !! a JSON value
        character(len=*), intent(in) :: what  !! what the value is, for error messages
        character(len=:), allocatable, intent(out) :: s  !! the string
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (zarr_json_type(json, p) /= json_string) then
            s = ''
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, what // ' must be a string')
            return
        end if
        call json%get(p, s)
    end subroutine string_value

    !> Member `name`: an array of integers, each at least `min_value`.
    subroutine member_int_vector(json, obj, name, min_value, v, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: obj  !! JSON object
        character(len=*), intent(in) :: name  !! member name
        integer(int64), intent(in) :: min_value  !! smallest value allowed
        integer(int64), allocatable, intent(out) :: v(:)  !! the integers
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: p, c
        integer(json_IK) :: n, i, ival
        call get_member(json, obj, name, p, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (zarr_json_type(json, p) /= json_array) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, name // ' must be an array of integers')
            return
        end if
        call json%info(p, n_children=n)
        allocate(v(n))
        do i = 1, n
            call json%get_child(p, i, c)
            if (zarr_json_type(json, c) /= json_integer) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, name // ' must be an array of integers')
                return
            end if
            call json%get(c, ival)
            v(i) = int(ival, int64)
            if (v(i) < min_value) then
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, name // ' has an invalid value')
                return
            end if
        end do
    end subroutine member_int_vector

    !> Member `name`, if present, as JSON object text.
    subroutine optional_object(json, obj, name, text, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: obj  !! JSON object
        character(len=*), intent(in) :: name  !! member name
        character(len=:), allocatable, intent(out) :: text  !! the object as JSON text; unallocated if there is no member
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: p
        stat = ZARR_OK
        call child(json, obj, name, p)
        if (.not. associated(p)) return
        if (zarr_json_type(json, p) /= json_object) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, name // ' must be a JSON object')
            return
        end if
        call json%serialize(p, text)
    end subroutine optional_object

    !> Members of `obj` not in `known`, collected as JSON object text. With
    !> `must_understand` (v3), each must be an object with
    !> `"must_understand": false`; anything else is an unsupported extension.
    subroutine extra_members(json, obj, known, must_understand, text, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: obj  !! JSON object
        character(len=*), intent(in) :: known(:)  !! names of the members the format defines
        logical, intent(in) :: must_understand  !! apply v3's rule: other members need `must_understand: false`
        character(len=:), allocatable, intent(out) :: text  !! the other members as a JSON object; unallocated if there are none
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: c, flag, extra, copy
        integer(json_IK) :: i, n
        character(kind=json_CK, len=:), allocatable :: name
        logical(json_LK) :: lval
        logical :: ignorable

        stat = ZARR_OK
        nullify(extra)
        call json%info(obj, n_children=n)
        do i = 1, n
            call json%get_child(obj, i, c)
            call json%info(c, name=name)
            if (any(known == name)) cycle
            if (must_understand) then
                ignorable = .false.
                if (zarr_json_type(json, c) == json_object) then
                    call child(json, c, 'must_understand', flag)
                    if (associated(flag)) then
                        if (zarr_json_type(json, flag) == json_logical) then
                            call json%get(flag, lval)
                            ignorable = .not. lval
                        end if
                    end if
                end if
                if (.not. ignorable) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, 'unsupported extension "' // name // '"')
                    exit
                end if
            end if
            if (.not. associated(extra)) call json%create_object(extra, '')
            call json%clone(c, copy)
            call json%add(extra, copy)
        end do
        if (associated(extra)) then
            if (stat == ZARR_OK) call json%serialize(extra, text)
            call json%destroy(extra)
        end if
    end subroutine extra_members

    !> A list of codecs: v3 objects `{name, configuration}` (or bare names), or
    !> with `v2` numcodecs objects `{id, ...}`.
    subroutine zarr_codec_list(json, p, v2, codecs, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: p  !! JSON array of codecs
        logical, intent(in) :: v2  !! v2 codecs (named by `id`) rather than v3 (`name`, `configuration`)
        type(zarr_codec_spec), allocatable, intent(out) :: codecs(:)  !! the codecs
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: c, q
        integer(json_IK) :: i, n
        character(len=:), allocatable :: s

        stat = ZARR_OK
        if (zarr_json_type(json, p) /= json_array) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, trim(merge('filters', 'codecs ', v2)) // ' must be an array')
            return
        end if
        call json%info(p, n_children=n)
        allocate(codecs(n))
        do i = 1, n
            call json%get_child(p, i, c)
            if (v2) then
                call v2_codec(json, c, codecs(i), stat, errmsg)
            else if (zarr_json_type(json, c) == json_string) then
                call json%get(c, s)
                codecs(i)%name = s
            else
                call member_string(json, c, 'name', s, stat, errmsg, 'codec')
                if (stat /= ZARR_OK) return
                codecs(i)%name = s
                call child(json, c, 'configuration', q)
                if (associated(q)) then
                    if (zarr_json_type(json, q) /= json_object) then
                        call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'codec configuration must be an object')
                        return
                    end if
                    call json%serialize(q, codecs(i)%configuration)
                end if
            end if
            if (stat /= ZARR_OK) return
        end do
    end subroutine zarr_codec_list

    !> A list of v3 codecs as the text of a JSON array of `{name, configuration}`.
    subroutine zarr_codec_list_text(codecs, text, stat, errmsg)
        type(zarr_codec_spec), intent(in) :: codecs(:)  !! the codecs
        character(len=:), allocatable, intent(out) :: text  !! the JSON array
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, q
        integer :: i

        call zarr_json_init(json)
        call json%create_array(root, '')
        stat = ZARR_OK
        do i = 1, size(codecs)
            call json%create_object(q, '')
            call json%add(q, 'name', codecs(i)%name)
            if (allocated(codecs(i)%configuration)) then
                call add_object_text(json, q, 'configuration', codecs(i)%configuration, stat, errmsg)
            end if
            call json%add(root, q)
            if (stat /= ZARR_OK) exit
        end do
        if (stat == ZARR_OK) call json%serialize(root, text)
        call json%destroy(root)
    end subroutine zarr_codec_list_text

    !> A numcodecs object `{"id": ..., ...}`: the id, and the other members as
    !> the configuration.
    subroutine v2_codec(json, p, codec, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: p  !! JSON object of a v2 codec
        type(zarr_codec_spec), intent(out) :: codec  !! the codec
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: copy, id
        character(len=:), allocatable :: s
        if (zarr_json_type(json, p) /= json_object) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'compressors and filters must be objects')
            return
        end if
        call member_string(json, p, 'id', s, stat, errmsg, 'codec')
        if (stat /= ZARR_OK) return
        codec%name = s
        call json%clone(p, copy)
        call child(json, copy, 'id', id)
        call json%remove(id)
        call json%serialize(copy, codec%configuration)
        call json%destroy(copy)
    end subroutine v2_codec

    !> Add a numcodecs object `{"id": ..., ...}` named `name` to `parent`.
    subroutine v2_codec_object(json, parent, name, codec, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: parent  !! JSON object or array to add to
        character(len=*), intent(in) :: name  !! member name (empty in an array)
        type(zarr_codec_spec), intent(in) :: codec  !! the codec
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: p
        call json%create_object(p, name)
        call json%add(p, 'id', codec%name)
        call add_members_text(json, p, codec%configuration, stat, errmsg)
        call json%add(parent, p)
    end subroutine v2_codec_object

    !> The dimension names, from an array of strings or nulls with one entry per dimension.
    subroutine dimension_names(json, p, ndim, names, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: p  !! JSON array of names and nulls
        integer, intent(in) :: ndim  !! number of dimensions of the array
        type(zarr_dimension_name), allocatable, intent(out) :: names(:)  !! the names
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: c
        integer(json_IK) :: i, n

        stat = ZARR_OK
        n = 0
        if (zarr_json_type(json, p) == json_array) call json%info(p, n_children=n)
        if (zarr_json_type(json, p) /= json_array .or. n /= ndim) then
            call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'dimension_names must have one entry per dimension')
            return
        end if
        allocate(names(n))
        do i = 1, n
            call json%get_child(p, i, c)
            select case (zarr_json_type(json, c))
            case (json_null)
            case (json_string)
                call zarr_json_get_text(json, c, names(i)%name)
            case default
                call zarr_fail(stat, errmsg, ZARR_ERR_METADATA, 'dimension names must be strings or null')
                return
            end select
        end do
    end subroutine dimension_names

    !> `p` is an array of exactly `n` strings.
    function all_strings(json, p, n) result(ok)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: p  !! a JSON value
        integer, intent(in) :: n  !! number of strings wanted
        logical :: ok
        type(json_value), pointer :: c
        integer(json_IK) :: i, m
        ok = .false.
        if (zarr_json_type(json, p) /= json_array) return
        call json%info(p, n_children=m)
        if (m /= n) return
        do i = 1, m
            call json%get_child(p, i, c)
            if (zarr_json_type(json, c) /= json_string) return
        end do
        ok = .true.
    end function all_strings

    !> Add member `name` holding the JSON object in `text` (`{}` if unallocated).
    subroutine add_object_text(json, parent, name, text, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: parent  !! JSON object to add to
        character(len=*), intent(in) :: name  !! member name
        character(len=:), allocatable, intent(in) :: text  !! JSON object as text; unallocated for `{}`
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: p
        stat = ZARR_OK
        if (.not. allocated(text)) then
            call json%create_object(p, name)
        else
            call json%deserialize(p, text)
            call zarr_json_check(json, name, stat, errmsg)
            if (stat /= ZARR_OK) then
                call json%destroy(p)
                return
            end if
            call json%rename(p, name)
        end if
        call json%add(parent, p)
    end subroutine add_object_text

    !> Add every member of the JSON object in `text` (if allocated) to `parent`.
    subroutine add_members_text(json, parent, text, stat, errmsg)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: parent  !! JSON object to add to
        character(len=:), allocatable, intent(in) :: text  !! JSON object as text whose members are added; may be unallocated
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: tmp, c, copy
        integer(json_IK) :: i, n
        stat = ZARR_OK
        if (.not. allocated(text)) return
        call json%deserialize(tmp, text)
        call zarr_json_check(json, 'metadata members', stat, errmsg)
        if (stat == ZARR_OK) then
            call json%info(tmp, n_children=n)
            do i = 1, n
                call json%get_child(tmp, i, c)
                call json%clone(c, copy)
                call json%add(parent, copy)
            end do
        end if
        call json%destroy(tmp)
    end subroutine add_members_text

end module zarr_meta
