!> Groups and arrays: opening and creating them, their attributes, and the
!> byte-level engine that reads and writes array data chunk by chunk.
!>
!> Inside this module everything is in Zarr's order (slowest-varying
!> dimension first) with 0-based indices. What users see (`shape`, `chunks`,
!> `dimension_names`, and `start`/`count` in the typed layer) is in Fortran
!> order, reversed, with 1-based indices.
module zarr_nodes
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use zarr_kinds
    use zarr_data_types
    use zarr_convert, only: zarr_can_convert, zarr_convert_read, zarr_convert_write
    use zarr_json
    use zarr_meta
    use zarr_chunk_grid
    use zarr_layout
    use zarr_store_base
    use zarr_store_directory
    use zarr_codec_base, only: zarr_bytes
    use zarr_codec_pipeline, only: zarr_pipeline, zarr_pipeline_from_metadata, zarr_set_array_codecs, &
        zarr_sharding_codec
    implicit none
    private

    public :: zarr_open_group, zarr_create_group, zarr_open_array, zarr_create_array, zarr_consolidate_metadata

    !> Metadata of one node below a group, from the group's consolidated
    !> metadata.
    type :: consolidated_entry
        character(len=:), allocatable :: path   !! path relative to the group
        type(zarr_metadata) :: md               !! the node's metadata
        integer :: stat = ZARR_OK               !! `ZARR_OK`, or why `md` could not be read
        character(len=:), allocatable :: msg    !! the error message, if any
    end type consolidated_entry

    !> How a loop over chunks went, when its chunks may be done in parallel:
    !> each chunk's status and message, and the first chunk in loop order
    !> that failed. The chunks after that one are not started (in parallel,
    !> some may be done already), so the error reported is the one a loop
    !> without threads would stop at.
    type :: chunk_outcomes
        integer, allocatable :: stats(:)            !! status of each chunk
        type(zarr_string), allocatable :: msgs(:)   !! message of each chunk that failed
        integer(int64) :: first_bad = 1             !! first chunk that failed; past the last if none
    contains
        procedure :: init => outcomes_init
        procedure :: skip => outcomes_skip
        procedure :: record => outcomes_record
        procedure :: report => outcomes_report
    end type chunk_outcomes

    !> A shard opened for reading or writing: its inner chunks (if it was read
    !> whole, or is being written) or where they are (from its index), and
    !> those the selection touches.
    type :: shard_view
        logical :: whole = .false.     !! read whole: the inner chunks are in `parts`
        logical :: missing = .false.   !! there is no shard: every inner chunk is fill
        type(zarr_bytes), allocatable :: parts(:)               !! the inner chunks, if whole or written
        integer(int64), allocatable :: offsets(:), lengths(:)   !! where they are, if not
        type(zarr_chunk_overlap), allocatable :: inners(:)      !! the inner chunks the selection touches
    end type shard_view

    !> What groups and arrays have in common: where they are, their metadata
    !> and their attributes.
    type, public :: zarr_node
        private
        class(zarr_store), allocatable :: store
        character(len=:), allocatable :: node_path   !! '' for the root of the store
        type(zarr_metadata) :: md
        logical :: implicit = .false.                !! a v2 group without `.zgroup`
    contains
        !> Path of the node in its store, `a/b` (empty for the root).
        procedure :: path => node_get_path
        !> Last component of the path (empty for the root).
        procedure :: name => node_name
        !> 2 or 3.
        procedure :: zarr_format => node_zarr_format
        !> A copy of the node's metadata (Zarr order).
        procedure :: metadata => node_metadata
        !> All attributes, as the text of a JSON object.
        procedure :: attributes => node_attributes
        !> Replace all attributes by a JSON object given as text.
        procedure :: set_attributes => node_set_attributes
        procedure :: has_attribute => node_has_attribute
        procedure :: delete_attribute => node_delete_attribute
        !> One attribute as JSON text, for values of any form.
        procedure :: get_attribute_json => node_get_attribute_json
        !> Set one attribute from JSON text.
        procedure :: set_attribute_json => node_set_attribute_json
        procedure, private :: get_attr_string, get_attr_int32, get_attr_int64, get_attr_real32, &
            get_attr_real64, get_attr_logical, get_attr_int32_1, get_attr_int64_1, get_attr_real32_1, &
            get_attr_real64_1
        procedure, private :: set_attr_string, set_attr_int32, set_attr_int64, set_attr_real32, &
            set_attr_real64, set_attr_logical, set_attr_int32_1, set_attr_int64_1, set_attr_real32_1, &
            set_attr_real64_1
        !> `get_attribute(name, value, stat, errmsg)`: a string, an integer
        !> (`int32`, `int64`), a real (`real32`, `real64`), a logical, or a
        !> 1-D array of integers or reals (allocatable).
        generic :: get_attribute => get_attr_string, get_attr_int32, get_attr_int64, get_attr_real32, &
            get_attr_real64, get_attr_logical, get_attr_int32_1, get_attr_int64_1, get_attr_real32_1, &
            get_attr_real64_1
        !> `set_attribute(name, value, stat, errmsg)`: the same types as
        !> `get_attribute`. The metadata is written at once.
        generic :: set_attribute => set_attr_string, set_attr_int32, set_attr_int64, set_attr_real32, &
            set_attr_real64, set_attr_logical, set_attr_int32_1, set_attr_int64_1, set_attr_real32_1, &
            set_attr_real64_1
    end type zarr_node

    !> An array, at the level of bytes. The typed `read` and `write` are in
    !> `zarr_array`, which extends this type.
    type, extends(zarr_node), public :: zarr_array_core
        private
        logical :: write_empty = .false.
        type(zarr_pipeline) :: pipeline              !! the codecs of the chunks
        !> The sharding codec, when it is the only codec: shards are then
        !> read and written an inner chunk at a time.
        type(zarr_sharding_codec), allocatable :: shard
        character(len=:), allocatable :: unsupported !! why the chunks cannot be read, if they cannot
    contains
        !> Shape, in Fortran order.
        procedure :: shape => array_shape
        !> Chunk shape, in Fortran order: of the inner chunks if the array is
        !> sharded.
        procedure :: chunks => array_chunks
        !> Shard shape, in Fortran order; empty if the array is not sharded.
        procedure :: shards => array_shards
        !> Number of dimensions.
        procedure :: rank => array_rank
        !> Number of elements.
        procedure :: size => array_size
        !> Data type, by its v3 name (`int32`, `float64`, ...).
        procedure :: data_type => array_data_type
        !> Dimension names in Fortran order, blank where a dimension has none.
        procedure :: dimension_names => array_dimension_names
        !> Write chunks even when every element equals the fill value. By
        !> default such chunks are not stored (and deleted if they were), as
        !> zarr-python does.
        procedure :: set_write_empty_chunks => array_set_write_empty_chunks
        !> Read a selection as bytes (Zarr order, 0-based; see below).
        procedure :: read_bytes => array_read_bytes
        !> Write a selection from bytes (Zarr order, 0-based; see below).
        procedure :: write_bytes => array_write_bytes
        !> Check a typed request and turn its selection into Zarr order.
        procedure :: typed_selection => array_typed_selection
        !> Read a selection of a text or bytes array as strings (Zarr order,
        !> 0-based, like `read_bytes`).
        procedure :: read_items => array_read_items
        !> Write a selection of a text or bytes array from strings (Zarr
        !> order, 0-based, like `write_bytes`).
        procedure :: write_items => array_write_items
        !> Read the whole array, or the box (`start`, `count`), of a text or
        !> bytes array into strings of any length (Fortran order, 1-based).
        procedure :: read_strings => array_read_strings
        !> Write strings to the whole array, or to the box (`start`,
        !> `count`), of a text or bytes array (Fortran order, 1-based).
        procedure :: write_strings => array_write_strings
        !> For the typed layer: read into `character` values.
        procedure :: read_text => array_read_text
        !> For the typed layer: write from `character` values.
        procedure :: write_text => array_write_text
        !> For the typed layer: read numbers of a Fortran type, converting
        !> them if the array's type differs.
        procedure :: read_values => array_read_values
        !> For the typed layer: write numbers of a Fortran type, converting
        !> them if the array's type differs.
        procedure :: write_values => array_write_values
    end type zarr_array_core

    !> A group.
    !>
    !> A group with consolidated metadata (v2 `.zmetadata`, or v3
    !> `consolidated_metadata` in `zarr.json`, as zarr-python writes them)
    !> opens the nodes below it and lists its members from that metadata,
    !> without reading the store; a node it does not list is looked for in
    !> the store. Consolidated metadata is a snapshot, as in zarr-python:
    !> after nodes are created or deleted, call `consolidate_metadata` again
    !> (`members` lists the snapshot until then; `delete` stops the group
    !> using it).
    type, extends(zarr_node), public :: zarr_group
        private
        !> Metadata of the nodes below, from consolidated metadata
        !> (unallocated if there is none).
        type(consolidated_entry), allocatable :: consolidated(:)
    contains
        !> Open the group at a path below this one (`a` or `a/b`).
        procedure :: open_group => group_open_group
        !> Create a group below this one, and any missing groups on the way.
        procedure :: create_group => group_create_group
        !> Open the array at a path below this group.
        procedure :: open_array => group_open_array
        procedure, private :: group_create_array_i32, group_create_array_i64, group_create_array_md
        !> Create an array below this group (with the group's Zarr format),
        !> and any missing groups on the way. See `zarr_create_array`.
        generic :: create_array => group_create_array_i32, group_create_array_i64, group_create_array_md
        !> Names of the arrays and groups directly in this group, sorted.
        procedure :: members => group_members
        !> Delete the array or group at a path below this group, and
        !> everything below it.
        procedure :: delete => group_delete
        !> Write the metadata of every node below this group into its
        !> consolidated metadata.
        procedure :: consolidate_metadata => group_consolidate_metadata
        !> True if the group opens and lists the nodes below it from
        !> consolidated metadata.
        procedure :: is_consolidated => group_is_consolidated
    end type zarr_group

    !> Consolidate the metadata of a whole store (its top group), at a path
    !> or in a store.
    interface zarr_consolidate_metadata
        module procedure consolidate_path, consolidate_store
    end interface zarr_consolidate_metadata

    !> Open the group at a path or at the top of a store.
    interface zarr_open_group
        module procedure open_group_path, open_group_store
    end interface zarr_open_group

    !> Create a group at a path or at the top of a store.
    interface zarr_create_group
        module procedure create_group_path, create_group_store
    end interface zarr_create_group

    !> Open the array at a path or at the top of a store.
    interface zarr_open_array
        module procedure open_array_path, open_array_store
    end interface zarr_open_array

    !> Create an array at a path or at the top of a store, from a data type,
    !> shape and chunk shape, or from complete metadata.
    interface zarr_create_array
        module procedure create_array_path_i32, create_array_path_i64, create_array_path_md, &
            create_array_store_i32, create_array_store_i64, create_array_store_md
    end interface zarr_create_array

contains

    ! =========================================================================
    ! nodes
    ! =========================================================================

    !> Path of the node in its store (`''` for the top).
    function node_get_path(self) result(path)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=:), allocatable :: path
        path = ''
        if (allocated(self%node_path)) path = self%node_path
    end function node_get_path

    !> Last component of the path.
    function node_name(self) result(name)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=:), allocatable :: name
        name = self%path()
        name = name(index(name, '/', back=.true.) + 1:)
    end function node_name

    !> Zarr format: 2 or 3.
    integer function node_zarr_format(self) result(f)
        class(zarr_node), intent(in) :: self  !! the group or array
        f = self%md%zarr_format
    end function node_zarr_format

    !> A copy of the metadata (Zarr order).
    function node_metadata(self) result(md)
        class(zarr_node), intent(in) :: self  !! the group or array
        type(zarr_metadata) :: md
        md = self%md
    end function node_metadata

    !> Read the metadata of the node at `path`: `zarr.json` first, then v2's
    !> `.zarray` or `.zgroup` (with `.zattrs`).
    subroutine load_node(store, path, md, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: path  !! path of the node in the store (`''` for the top)
        type(zarr_metadata), intent(out) :: md  !! its metadata
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        integer(int8), allocatable :: bytes(:), attr_bytes(:)
        character(len=:), allocatable :: key, msg
        integer :: kind, astat

        key = zarr_key_join(path, 'zarr.json')
        call store%get(key, bytes, stat, msg)
        if (stat == ZARR_OK) then
            call zarr_parse_v3(zarr_bytes_to_text(bytes), md, stat, msg)
        else if (stat == ZARR_ERR_NOT_FOUND) then
            kind = ZARR_NODE_ARRAY
            key = zarr_key_join(path, '.zarray')
            call store%get(key, bytes, stat, msg)
            if (stat == ZARR_ERR_NOT_FOUND) then
                kind = ZARR_NODE_GROUP
                key = zarr_key_join(path, '.zgroup')
                call store%get(key, bytes, stat, msg)
            end if
            if (stat == ZARR_ERR_NOT_FOUND) then
                call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, &
                    'no Zarr array or group at ' // store%describe(path))
                return
            end if
            if (stat == ZARR_OK) then
                call store%get(zarr_key_join(path, '.zattrs'), attr_bytes, astat)
                if (astat == ZARR_OK) then
                    call zarr_parse_v2(kind, zarr_bytes_to_text(bytes), zarr_bytes_to_text(attr_bytes), &
                                       md, stat, msg)
                else
                    call zarr_parse_v2(kind, zarr_bytes_to_text(bytes), md=md, stat=stat, errmsg=msg)
                end if
            end if
        end if
        if (stat /= ZARR_OK) then
            if (present(errmsg)) errmsg = store%describe(key) // ': ' // msg
        end if
    end subroutine load_node

    !> True if a node's metadata is at `path`.
    logical function node_exists(store, path)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: path  !! path of the node in the store
        node_exists = store%exists(zarr_key_join(path, 'zarr.json')) .or. &
                      store%exists(zarr_key_join(path, '.zarray')) .or. &
                      store%exists(zarr_key_join(path, '.zgroup'))
    end function node_exists

    !> Open the node at `path`, which must be of type `want`. A path with no
    !> metadata but with something below it opens as an (implicit) v2 group.
    subroutine open_node(store, path, want, node, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: path  !! path of the node in the store
        integer, intent(in) :: want  !! `ZARR_NODE_ARRAY` or `ZARR_NODE_GROUP`
        class(zarr_node), intent(out) :: node  !! the node opened
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(zarr_metadata) :: md
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        character(len=:), allocatable :: msg
        integer :: lstat

        call load_node(store, path, md, stat, msg)
        if (stat == ZARR_ERR_NOT_FOUND .and. want == ZARR_NODE_GROUP) then
            call store%list_dir(path, keys, prefixes, lstat)
            if (lstat == ZARR_OK .and. size(prefixes) > 0) then
                md%zarr_format = 2
                md%node_type = ZARR_NODE_GROUP
                node%implicit = .true.
                stat = ZARR_OK
            end if
        end if
        if (stat /= ZARR_OK) then
            if (present(errmsg)) errmsg = msg
            return
        end if
        if (md%node_type /= want) then
            call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, store%describe(path) // ' is ' // &
                merge('a group, not an array', 'an array, not a group', want == ZARR_NODE_ARRAY))
            return
        end if
        allocate(node%store, source=store)
        node%node_path = path
        node%md = md
        select type (node)
        class is (zarr_array_core)
            call configure(node)
        class is (zarr_group)
            if (.not. node%implicit) call load_consolidated(node, stat, errmsg)
        end select
    end subroutine open_node

    !> Read the group's consolidated metadata, if it has any: the
    !> `consolidated_metadata` member of a v3 `zarr.json`, or v2's
    !> `.zmetadata`.
    subroutine load_consolidated(g, stat, errmsg)
        class(zarr_group), intent(inout) :: g  !! the group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p, meta
        integer(int8), allocatable :: bytes(:)
        character(len=:), allocatable :: text, msg, where
        logical :: found

        stat = ZARR_OK
        if (g%md%zarr_format == 3) then
            if (.not. allocated(g%md%extensions)) return
            text = g%md%extensions
            where = g%store%describe(zarr_key_join(g%path(), 'zarr.json'))
        else
            where = g%store%describe(zarr_key_join(g%path(), '.zmetadata'))
            call g%store%get(zarr_key_join(g%path(), '.zmetadata'), bytes, stat, msg)
            if (stat == ZARR_ERR_NOT_FOUND) then
                stat = ZARR_OK
                return
            else if (stat /= ZARR_OK) then
                if (present(errmsg)) errmsg = msg
                return
            end if
            text = zarr_bytes_to_text(bytes)
        end if

        call zarr_json_init(json)
        call json%deserialize(root, text)
        call zarr_json_check(json, 'consolidated metadata', stat, msg)
        if (stat == ZARR_OK) call body()
        call json%destroy(root)
        if (stat /= ZARR_OK .and. present(errmsg)) errmsg = where // ': consolidated metadata: ' // msg

    contains

        !> The work, in a contained procedure so that the JSON is always destroyed.
        subroutine body()
            if (zarr_json_type(json, root) /= json_object) then
                stat = ZARR_ERR_METADATA
                msg = 'not a JSON object'
                return
            end if
            if (g%md%zarr_format == 3) then
                call json%get(root, 'consolidated_metadata', p, found)
                if (.not. found) return
                if (zarr_json_type(json, p) == json_null) return
                if (zarr_json_type(json, p) /= json_object) then
                    stat = ZARR_ERR_METADATA
                    msg = 'must be an object'
                    return
                end if
            else
                p => root
            end if
            call json%get(p, 'metadata', meta, found)
            if (.not. found) then
                stat = ZARR_ERR_METADATA
                msg = 'no "metadata" member'
                return
            end if
            if (zarr_json_type(json, meta) /= json_object) then
                stat = ZARR_ERR_METADATA
                msg = '"metadata" must be an object'
                return
            end if
            if (g%md%zarr_format == 3) then
                call entries_v3()
            else
                call entries_v2()
            end if
        end subroutine body

        !> In v3, one member per node: its path and its `zarr.json`.
        subroutine entries_v3()
            type(json_value), pointer :: c
            character(kind=json_CK, len=:), allocatable :: name, node_text
            integer(json_IK) :: i, n
            call json%info(meta, n_children=n)
            allocate(g%consolidated(n))
            do i = 1, n
                call json%get_child(meta, i, c)
                call json%info(c, name=name)
                call json%serialize(c, node_text)
                associate (e => g%consolidated(i))
                    e%path = zarr_json_decode_text(name)
                    call zarr_parse_v3(node_text, e%md, e%stat, e%msg)
                end associate
            end do
        end subroutine entries_v3

        !> In v2, members named `path/.zarray` or `path/.zgroup`, with
        !> `path/.zattrs`, holding the contents of those files.
        subroutine entries_v2()
            type(json_value), pointer :: c, a
            character(kind=json_CK, len=:), allocatable :: name, node_text, attr_text
            type(zarr_string), allocatable :: names(:)
            integer(json_IK) :: i, n
            integer :: k, m, kind, j
            call json%info(meta, n_children=n)
            allocate(names(n))
            do i = 1, n
                call json%get_child(meta, i, c)
                call json%info(c, name=name)
                names(i)%s = zarr_json_decode_text(name)
            end do
            allocate(g%consolidated(count([(is_node_key(names(k)%s), k = 1, size(names))])))
            m = 0
            do k = 1, size(names)
                if (.not. is_node_key(names(k)%s)) cycle
                m = m + 1
                kind = merge(ZARR_NODE_ARRAY, ZARR_NODE_GROUP, index(names(k)%s, '.zarray') > 0)
                call json%get_child(meta, int(k, json_IK), c)
                call json%serialize(c, node_text)
                associate (e => g%consolidated(m), path => names(k)%s(1:len(names(k)%s) - 8))
                    e%path = path
                    nullify(a)
                    do j = 1, size(names)
                        if (names(j)%s == path // '/.zattrs') call json%get_child(meta, int(j, json_IK), a)
                    end do
                    if (associated(a)) then
                        call json%serialize(a, attr_text)
                        call zarr_parse_v2(kind, node_text, attr_text, e%md, e%stat, e%msg)
                    else
                        call zarr_parse_v2(kind, node_text, md=e%md, stat=e%stat, errmsg=e%msg)
                    end if
                end associate
            end do
        end subroutine entries_v2

        !> `path/.zarray` or `path/.zgroup` (not the group's own files).
        logical function is_node_key(key)
            character(len=*), intent(in) :: key  !! a member name
            integer :: l
            l = len(key)
            is_node_key = .false.
            if (l <= 8) return
            is_node_key = key(l - 7:) == '/.zarray' .or. key(l - 7:) == '/.zgroup'
        end function is_node_key

    end subroutine load_consolidated

    !> Position of `path` in the group's consolidated metadata, 0 if absent.
    integer function consolidated_find(g, path) result(i)
        class(zarr_group), intent(in) :: g  !! the group
        character(len=*), intent(in) :: path  !! path relative to the group
        do i = 1, size(g%consolidated)
            if (g%consolidated(i)%path == path) return
        end do
        i = 0
    end function consolidated_find

    !> Open the node at entry `i` of the group's consolidated metadata.
    subroutine open_consolidated(g, i, want, node, stat, errmsg)
        class(zarr_group), intent(in) :: g  !! the group
        integer, intent(in) :: i  !! the entry
        integer, intent(in) :: want  !! `ZARR_NODE_ARRAY` or `ZARR_NODE_GROUP`
        class(zarr_node), intent(out) :: node  !! the node opened
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: path, prefix
        integer :: k, n

        associate (e => g%consolidated(i))
            path = zarr_key_join(g%path(), e%path)
            if (e%stat /= ZARR_OK) then
                call zarr_fail(stat, errmsg, e%stat, g%store%describe(path) // ' (consolidated metadata): ' // e%msg)
                return
            end if
            if (e%md%node_type /= want) then
                call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, g%store%describe(path) // ' is ' // &
                    merge('a group, not an array', 'an array, not a group', want == ZARR_NODE_ARRAY))
                return
            end if
            allocate(node%store, source=g%store)
            node%node_path = path
            node%md = e%md
            stat = ZARR_OK
            select type (node)
            class is (zarr_array_core)
                call configure(node)
            class is (zarr_group)
                ! the entries below it
                prefix = e%path // '/'
                n = 0
                do k = 1, size(g%consolidated)
                    if (starts_with(g%consolidated(k)%path, prefix)) n = n + 1
                end do
                allocate(node%consolidated(n))
                n = 0
                do k = 1, size(g%consolidated)
                    if (.not. starts_with(g%consolidated(k)%path, prefix)) cycle
                    n = n + 1
                    node%consolidated(n) = g%consolidated(k)
                    node%consolidated(n)%path = g%consolidated(k)%path(len(prefix) + 1:)
                end do
            end select
        end associate
    end subroutine open_consolidated

    !> True if `s` starts with `prefix`.
    pure logical function starts_with(s, prefix)
        character(len=*), intent(in) :: s  !! the string
        character(len=*), intent(in) :: prefix  !! what it may start with
        starts_with = .false.
        if (len(s) >= len(prefix)) starts_with = s(1:len(prefix)) == prefix
    end function starts_with

    !> Make way for a new node at `path`: an error if one exists, unless
    !> `overwrite` (then everything at and below `path` is deleted).
    subroutine clear_path(store, path, overwrite, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: path  !! path of the new node
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        logical :: replace
        stat = ZARR_OK
        replace = .false.
        if (present(overwrite)) replace = overwrite
        if (replace) then
            call store%delete_prefix(path, stat, errmsg)
        else if (node_exists(store, path)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_EXISTS, 'a node already exists at ' // store%describe(path))
        end if
    end subroutine clear_path

    !> Create the groups on the way from `base` to `base/rel`, those that are
    !> missing, with metadata in Zarr format `zarr_format`.
    subroutine make_parents(store, base, rel, zarr_format, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: base  !! path of an existing group
        character(len=*), intent(in) :: rel  !! path of the new node relative to `base`
        integer, intent(in) :: zarr_format  !! Zarr format of the groups created
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_group) :: g
        type(zarr_metadata) :: md
        character(len=:), allocatable :: path
        integer :: i

        stat = ZARR_OK
        do i = 1, len(rel)
            if (rel(i:i) /= '/') cycle
            path = zarr_key_join(base, rel(1:i - 1))
            call load_node(store, path, md, stat)
            if (stat == ZARR_OK) then
                if (md%node_type == ZARR_NODE_ARRAY) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_EXISTS, &
                        'cannot create a node below the array at ' // store%describe(path))
                    return
                end if
            else
                call init_group(store, path, zarr_format, g, stat, errmsg)
                if (stat /= ZARR_OK) return
            end if
        end do
    end subroutine make_parents

    !> Make `g` a new group at `path` and write its metadata.
    subroutine init_group(store, path, zarr_format, g, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: path  !! path of the group in the store
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3
        type(zarr_group), intent(out) :: g  !! the new group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        allocate(g%store, source=store)
        g%node_path = path
        g%md%zarr_format = zarr_format
        g%md%node_type = ZARR_NODE_GROUP
        call write_metadata(g, stat, errmsg)
    end subroutine init_group

    !> Write the node's metadata: `zarr.json` (v3) or `.zarray`/`.zgroup` and
    !> `.zattrs` (v2).
    subroutine write_metadata(node, stat, errmsg)
        class(zarr_node), intent(inout) :: node  !! the group or array
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: text, attrs, name

        if (node%md%zarr_format == 3) then
            call zarr_write_v3(node%md, text, stat, errmsg)
            if (stat /= ZARR_OK) return
            call node%store%set(zarr_key_join(node%path(), 'zarr.json'), zarr_text_to_bytes(text), stat, errmsg)
        else
            call zarr_write_v2(node%md, text, attrs, stat, errmsg)
            if (stat /= ZARR_OK) return
            name = merge('.zarray', '.zgroup', node%md%node_type == ZARR_NODE_ARRAY)
            call node%store%set(zarr_key_join(node%path(), name), zarr_text_to_bytes(text), stat, errmsg)
            if (stat /= ZARR_OK) return
            call node%store%set(zarr_key_join(node%path(), '.zattrs'), zarr_text_to_bytes(attrs), stat, errmsg)
        end if
        if (stat == ZARR_OK) node%implicit = .false.
    end subroutine write_metadata

    !> Check and tidy a node name given by the user: `/`-separated components,
    !> none empty, `.` or `..`, or starting with `__` (reserved by Zarr).
    !> Leading and trailing `/` are dropped.
    subroutine check_name(name, clean, stat, errmsg)
        character(len=*), intent(in) :: name  !! the name as given
        character(len=:), allocatable, intent(out) :: clean  !! the name without leading and trailing `/`
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: first, last, i, j
        first = verify(name, '/')
        last = verify(name, '/', back=.true.)
        if (first == 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'empty node name "' // name // '"')
            return
        end if
        clean = name(first:last)
        stat = ZARR_OK
        i = 1
        do while (i <= len(clean) + 1)
            j = index(clean(i:), '/')
            if (j == 0) j = len(clean) - i + 2
            associate (part => clean(i:i + j - 2))
                if (len(part) == 0 .or. part == '.' .or. part == '..') then
                    call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'invalid node name "' // name // '"')
                    return
                end if
                if (len(part) >= 2) then
                    if (part(1:2) == '__') then
                        call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, &
                            'node names starting with "__" are reserved: "' // name // '"')
                        return
                    end if
                end if
            end associate
            i = i + j
        end do
    end subroutine check_name

    ! -------------------------------------------------------------------------
    ! attributes
    ! -------------------------------------------------------------------------

    !> All attributes as the text of a JSON object, without whitespace.
    function node_attributes(self) result(text)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=:), allocatable :: text
        if (allocated(self%md%attributes)) then
            text = zarr_json_compact(self%md%attributes)
        else
            text = '{}'
        end if
    end function node_attributes

    !> Parse the attributes into `root` (to be destroyed by the caller).
    subroutine attrs_parse(self, json, root, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(out) :: root  !! the attributes, to be destroyed by the caller
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_json_init(json)
        call json%deserialize(root, self%attributes())
        call zarr_json_check(json, 'attributes', stat, errmsg)
    end subroutine attrs_parse

    !> Parse the attributes and find attribute `name` in them.
    subroutine attr_find(self, name, json, root, p, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(out) :: root  !! all attributes, to be destroyed by the caller
        type(json_value), pointer, intent(out) :: p  !! the attribute; null if there is none
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        nullify(p)
        call attrs_parse(self, json, root, stat, errmsg)
        if (stat /= ZARR_OK) return
        call zarr_json_member(json, root, name, p)
        if (.not. associated(p)) call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no attribute "' // name // '"')
    end subroutine attr_find

    !> Put `p` (named) into the parsed attributes `root`, in place of the
    !> attribute of that name if there is one; store and write them.
    subroutine attr_put(self, json, root, p, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: root  !! all attributes
        type(json_value), pointer :: p  !! the new attribute, named; `root` takes it over
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_value), pointer :: old
        character(kind=json_CK, len=:), allocatable :: name, text
        call json%info(p, name=name)
        call zarr_json_member(json, root, name, old)
        if (associated(old)) then
            call json%replace(old, p, destroy=.true.)
        else
            call json%add(root, p)
        end if
        call json%serialize(root, text)
        call zarr_json_check(json, 'attributes', stat, errmsg)
        if (stat /= ZARR_OK) return
        self%md%attributes = text
        call write_metadata(self, stat, errmsg)
    end subroutine attr_put

    !> Report an attribute of the wrong type.
    subroutine wrong_type(name, what, stat, errmsg)
        character(len=*), intent(in) :: name  !! attribute name
        character(len=*), intent(in) :: what  !! what the attribute should have been
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'attribute "' // name // '" is not ' // what)
    end subroutine wrong_type

    !> True if attribute `name` exists.
    logical function node_has_attribute(self, name) result(has)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        type(json_core) :: json
        type(json_value), pointer :: root, p
        integer :: stat
        call attr_find(self, name, json, root, p, stat)
        has = stat == ZARR_OK
        call json%destroy(root)
    end function node_has_attribute

    !> Delete attribute `name` and write the metadata.
    subroutine node_delete_attribute(self, name, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p
        character(kind=json_CK, len=:), allocatable :: text
        call attr_find(self, name, json, root, p, stat, errmsg)
        if (stat == ZARR_OK) then
            call json%remove(p, destroy=.true.)
            call json%serialize(root, text)
            self%md%attributes = text
            call write_metadata(self, stat, errmsg)
        end if
        call json%destroy(root)
    end subroutine node_delete_attribute

    !> Replace all attributes and write the metadata.
    subroutine node_set_attributes(self, text, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: text  !! all attributes, as a JSON object
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root
        character(kind=json_CK, len=:), allocatable :: clean
        call zarr_json_init(json)
        call json%deserialize(root, text)
        call zarr_json_check(json, 'attributes', stat, errmsg)
        if (stat == ZARR_OK) then
            if (zarr_json_type(json, root) /= json_object) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'attributes must be a JSON object')
            else
                call json%serialize(root, clean)
                self%md%attributes = clean
                call write_metadata(self, stat, errmsg)
            end if
        end if
        call json%destroy(root)
    end subroutine node_set_attributes

    !> Attribute `name` as JSON text.
    subroutine node_get_attribute_json(self, name, text, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        character(len=:), allocatable, intent(out) :: text  !! its value as JSON text
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p
        character(kind=json_CK, len=:), allocatable :: t
        call attr_find(self, name, json, root, p, stat, errmsg)
        if (stat == ZARR_OK) then
            call json%serialize(p, t)
            text = zarr_json_compact(t)
        end if
        call json%destroy(root)
    end subroutine node_get_attribute_json

    !> Set attribute `name` from JSON text and write the metadata.
    subroutine node_set_attribute_json(self, name, text, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        character(len=*), intent(in) :: text  !! its value as JSON text
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p
        call attrs_parse(self, json, root, stat, errmsg)
        if (stat == ZARR_OK) then
            call json%deserialize(p, text)
            call zarr_json_check(json, 'attribute "' // name // '"', stat, errmsg)
            if (stat == ZARR_OK) then
                call json%rename(p, name)
                call attr_put(self, json, root, p, stat, errmsg)
            else
                call json%destroy(p)
            end if
        end if
        call json%destroy(root)
    end subroutine node_set_attribute_json

    !> A string attribute.
    subroutine get_attr_string(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        character(len=:), allocatable, intent(out) :: value  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p
        call attr_find(self, name, json, root, p, stat, errmsg)
        if (stat == ZARR_OK) then
            if (zarr_json_type(json, p) == json_string) then
                call zarr_json_get_text(json, p, value)
            else
                call wrong_type(name, 'a string', stat, errmsg)
            end if
        end if
        call json%destroy(root)
    end subroutine get_attr_string

    !> An integer attribute, or any number for `want_real`.
    subroutine get_attr_number(self, name, want_real, ival, rval, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        logical, intent(in) :: want_real  !! accept any number, not only integers
        integer(int64), intent(out) :: ival  !! the value, if an integer
        real(real64), intent(out) :: rval  !! the value as a real
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p
        integer(json_IK) :: i
        real(json_RK) :: r
        ival = 0
        rval = 0
        call attr_find(self, name, json, root, p, stat, errmsg)
        if (stat == ZARR_OK) then
            select case (zarr_json_type(json, p))
            case (json_integer)
                call json%get(p, i)
                ival = i
                rval = real(i, real64)
            case (json_real)
                if (want_real) then
                    call json%get(p, r)
                    rval = r
                else
                    call wrong_type(name, 'an integer', stat, errmsg)
                end if
            case default
                call wrong_type(name, merge('a number   ', 'an integer ', want_real), stat, errmsg)
            end select
        end if
        call json%destroy(root)
    end subroutine get_attr_number

    !> A 1-D array attribute of integers, or of any numbers for `want_real`.
    subroutine get_attr_numbers(self, name, want_real, ival, rval, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        logical, intent(in) :: want_real  !! accept any numbers, not only integers
        integer(int64), allocatable, intent(out) :: ival(:)  !! the values, where integers
        real(real64), allocatable, intent(out) :: rval(:)  !! the values as reals
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p, e
        integer(json_IK) :: n, k, i
        real(json_RK) :: r
        call attr_find(self, name, json, root, p, stat, errmsg)
        if (stat == ZARR_OK) then
            if (zarr_json_type(json, p) /= json_array) then
                call wrong_type(name, 'an array', stat, errmsg)
            else
                call json%info(p, n_children=n)
                allocate(ival(n), rval(n))
                do k = 1, n
                    call json%get_child(p, k, e)
                    select case (zarr_json_type(json, e))
                    case (json_integer)
                        call json%get(e, i)
                        ival(k) = i
                        rval(k) = real(i, real64)
                    case (json_real)
                        if (.not. want_real) then
                            call wrong_type(name, 'an array of integers', stat, errmsg)
                            exit
                        end if
                        call json%get(e, r)
                        ival(k) = 0
                        rval(k) = r
                    case default
                        call wrong_type(name, merge('an array of numbers ', 'an array of integers', want_real), &
                                        stat, errmsg)
                        exit
                    end select
                end do
            end if
        end if
        call json%destroy(root)
    end subroutine get_attr_numbers

    !> An integer attribute.
    subroutine get_attr_int64(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer(int64), intent(out) :: value  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        real(real64) :: r
        call get_attr_number(self, name, .false., value, r, stat, errmsg)
    end subroutine get_attr_int64

    !> An integer attribute that fits in `int32`.
    subroutine get_attr_int32(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer(int32), intent(out) :: value  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: v
        real(real64) :: r
        value = 0
        call get_attr_number(self, name, .false., v, r, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (v < -huge(value) - 1_int64 .or. v > huge(value)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'attribute "' // name // '" is out of range for int32')
            return
        end if
        value = int(v, int32)
    end subroutine get_attr_int32

    !> A number attribute.
    subroutine get_attr_real64(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        real(real64), intent(out) :: value  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: v
        call get_attr_number(self, name, .true., v, value, stat, errmsg)
    end subroutine get_attr_real64

    !> A number attribute, rounded to `real32`.
    subroutine get_attr_real32(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        real(real32), intent(out) :: value  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: v
        real(real64) :: r
        call get_attr_number(self, name, .true., v, r, stat, errmsg)
        value = real(r, real32)
    end subroutine get_attr_real32

    !> A logical attribute.
    subroutine get_attr_logical(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        logical, intent(out) :: value  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p
        logical(json_LK) :: v
        value = .false.
        call attr_find(self, name, json, root, p, stat, errmsg)
        if (stat == ZARR_OK) then
            if (zarr_json_type(json, p) == json_logical) then
                call json%get(p, v)
                value = v
            else
                call wrong_type(name, 'a logical', stat, errmsg)
            end if
        end if
        call json%destroy(root)
    end subroutine get_attr_logical

    !> An array of integers.
    subroutine get_attr_int64_1(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer(int64), allocatable, intent(out) :: value(:)  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        real(real64), allocatable :: r(:)
        call get_attr_numbers(self, name, .false., value, r, stat, errmsg)
        if (stat /= ZARR_OK .and. allocated(value)) deallocate(value)
    end subroutine get_attr_int64_1

    !> An array of integers that fit in `int32`.
    subroutine get_attr_int32_1(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer(int32), allocatable, intent(out) :: value(:)  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), allocatable :: v(:)
        real(real64), allocatable :: r(:)
        call get_attr_numbers(self, name, .false., v, r, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (any(v < -huge(1_int32) - 1_int64 .or. v > huge(1_int32))) then
            call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'attribute "' // name // '" is out of range for int32')
            return
        end if
        value = int(v, int32)
    end subroutine get_attr_int32_1

    !> An array of numbers.
    subroutine get_attr_real64_1(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        real(real64), allocatable, intent(out) :: value(:)  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), allocatable :: v(:)
        call get_attr_numbers(self, name, .true., v, value, stat, errmsg)
        if (stat /= ZARR_OK .and. allocated(value)) deallocate(value)
    end subroutine get_attr_real64_1

    !> An array of numbers, rounded to `real32`.
    subroutine get_attr_real32_1(self, name, value, stat, errmsg)
        class(zarr_node), intent(in) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        real(real32), allocatable, intent(out) :: value(:)  !! its value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), allocatable :: v(:)
        real(real64), allocatable :: r(:)
        call get_attr_numbers(self, name, .true., v, r, stat, errmsg)
        if (stat == ZARR_OK) value = real(r, real32)
    end subroutine get_attr_real32_1

    !> A real as JSON: a number, or "NaN", "Infinity", "-Infinity" as
    !> zarr-python writes them.
    subroutine create_json_real(json, p, x, name)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: p  !! the new JSON value
        real(real64), intent(in) :: x  !! the value
        character(len=*), intent(in) :: name  !! its name (empty in an array)
        if (ieee_is_nan(x)) then
            call json%create_string(p, 'NaN', name)
        else if (.not. ieee_is_finite(x)) then
            call json%create_string(p, merge('Infinity ', '-Infinity', x > 0), name, trim_str=.true.)
        else
            call json%create_real(p, x, name)
        end if
    end subroutine create_json_real

    !> Set attribute `name` to a value that `make` creates, then write.
    subroutine set_attr_with(self, name, stat, errmsg, s, i, r, l, iv, rv)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=*), intent(in), optional :: s  !! a string value
        integer(int64), intent(in), optional :: i  !! an integer value
        real(real64), intent(in), optional :: r  !! a real value
        logical, intent(in), optional :: l  !! a logical value
        integer(int64), intent(in), optional :: iv(:)  !! an array of integers
        real(real64), intent(in), optional :: rv(:)  !! an array of reals
        type(json_core) :: json
        type(json_value), pointer :: root, p, e
        integer :: k
        call attrs_parse(self, json, root, stat, errmsg)
        if (stat == ZARR_OK) then
            if (present(s)) then
                call json%create_string(p, s, name)
            else if (present(i)) then
                call json%create_integer(p, int(i, json_IK), name)
            else if (present(r)) then
                call create_json_real(json, p, r, name)
            else if (present(l)) then
                call json%create_logical(p, logical(l, json_LK), name)
            else
                call json%create_array(p, name)
                if (present(iv)) then
                    do k = 1, size(iv)
                        call json%add(p, '', int(iv(k), json_IK))
                    end do
                else if (present(rv)) then
                    do k = 1, size(rv)
                        call create_json_real(json, e, rv(k), '')
                        call json%add(p, e)
                    end do
                end if
            end if
            call attr_put(self, json, root, p, stat, errmsg)
        end if
        call json%destroy(root)
    end subroutine set_attr_with

    !> Set a string attribute.
    subroutine set_attr_string(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        character(len=*), intent(in) :: value  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, s=value)
    end subroutine set_attr_string

    !> Set an integer attribute.
    subroutine set_attr_int32(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer(int32), intent(in) :: value  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, i=int(value, int64))
    end subroutine set_attr_int32

    !> Set an integer attribute.
    subroutine set_attr_int64(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer(int64), intent(in) :: value  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, i=value)
    end subroutine set_attr_int64

    !> Set a number attribute.
    subroutine set_attr_real32(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        real(real32), intent(in) :: value  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, r=real(value, real64))
    end subroutine set_attr_real32

    !> Set a number attribute (NaN and infinities as zarr-python writes them).
    subroutine set_attr_real64(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        real(real64), intent(in) :: value  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, r=value)
    end subroutine set_attr_real64

    !> Set a logical attribute.
    subroutine set_attr_logical(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        logical, intent(in) :: value  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, l=value)
    end subroutine set_attr_logical

    !> Set an array-of-integers attribute.
    subroutine set_attr_int32_1(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer(int32), intent(in) :: value(:)  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, iv=int(value, int64))
    end subroutine set_attr_int32_1

    !> Set an array-of-integers attribute.
    subroutine set_attr_int64_1(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        integer(int64), intent(in) :: value(:)  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, iv=value)
    end subroutine set_attr_int64_1

    !> Set an array-of-numbers attribute.
    subroutine set_attr_real32_1(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        real(real32), intent(in) :: value(:)  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, rv=real(value, real64))
    end subroutine set_attr_real32_1

    !> Set an array-of-numbers attribute.
    subroutine set_attr_real64_1(self, name, value, stat, errmsg)
        class(zarr_node), intent(inout) :: self  !! the group or array
        character(len=*), intent(in) :: name  !! attribute name
        real(real64), intent(in) :: value(:)  !! value to set
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call set_attr_with(self, name, stat, errmsg, rv=value)
    end subroutine set_attr_real64_1

    ! =========================================================================
    ! arrays
    ! =========================================================================

    !> Shape, in Fortran order.
    function array_shape(self) result(s)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), allocatable :: s(:)
        s = reversed(self%md%shape)
    end function array_shape

    !> Chunk shape, in Fortran order (of the inner chunks if sharded).
    function array_chunks(self) result(s)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), allocatable :: s(:)
        if (allocated(self%shard)) then
            s = reversed(self%shard%inner_chunks)
        else
            s = reversed(self%md%chunks)
        end if
    end function array_chunks

    !> Shard shape, in Fortran order; empty if the array is not sharded.
    function array_shards(self) result(s)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), allocatable :: s(:)
        if (allocated(self%shard)) then
            s = reversed(self%md%chunks)
        else
            allocate(s(0))
        end if
    end function array_shards

    !> Number of dimensions.
    integer function array_rank(self) result(r)
        class(zarr_array_core), intent(in) :: self  !! the array
        r = size(self%md%shape)
    end function array_rank

    !> Number of elements.
    integer(int64) function array_size(self) result(n)
        class(zarr_array_core), intent(in) :: self  !! the array
        n = product(self%md%shape)
    end function array_size

    !> Data type, by its v3 name.
    function array_data_type(self) result(name)
        class(zarr_array_core), intent(in) :: self  !! the array
        character(len=:), allocatable :: name
        name = self%md%dtype%name()
    end function array_data_type

    !> Dimension names in Fortran order, blank where there is none.
    function array_dimension_names(self) result(names)
        class(zarr_array_core), intent(in) :: self  !! the array
        character(len=:), allocatable :: names(:)
        integer :: i, r, n
        r = size(self%md%shape)
        n = 0
        if (allocated(self%md%dimension_names)) then
            do i = 1, r
                if (allocated(self%md%dimension_names(i)%name)) n = max(n, len(self%md%dimension_names(i)%name))
            end do
        end if
        allocate(character(len=n) :: names(r))
        ! a section, so that the names keep length n (assigning '' to the
        ! whole array may reallocate it with length 0, as ifx does)
        names(:) = ''
        if (.not. allocated(self%md%dimension_names)) return
        do i = 1, r
            if (allocated(self%md%dimension_names(i)%name)) names(r + 1 - i) = self%md%dimension_names(i)%name
        end do
    end function array_dimension_names

    !> Choose whether chunks of only fill values are written.
    subroutine array_set_write_empty_chunks(self, flag)
        class(zarr_array_core), intent(inout) :: self  !! the array
        logical, intent(in) :: flag  !! write chunks that are all fill values
        self%write_empty = flag
    end subroutine array_set_write_empty_chunks

    !> The elements of `v` in reverse order.
    pure function reversed(v) result(r)
        integer(int64), intent(in) :: v(:)  !! a vector
        integer(int64) :: r(size(v))
        r = v(size(v):1:-1)
    end function reversed

    !> Build the codec pipeline from the metadata. Arrays whose codecs are
    !> not supported still open, but reading and writing their chunks is
    !> refused (with the reason).
    subroutine configure(a)
        class(zarr_array_core), intent(inout) :: a  !! the array
        character(len=:), allocatable :: msg
        integer :: stat
        if (allocated(a%unsupported)) deallocate(a%unsupported)
        call zarr_pipeline_from_metadata(a%md, a%pipeline, stat, msg)
        if (stat /= ZARR_OK) a%unsupported = msg
        call a%pipeline%get_sharding(a%shard)
    end subroutine configure

    !> Store key of the chunk at grid position `coords`.
    function chunk_key(a, coords) result(key)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: coords(:)  !! chunk position in the grid (Zarr order)
        character(len=:), allocatable :: key
        key = zarr_key_join(a%path(), zarr_chunk_key(coords, a%md%key_encoding, a%md%separator))
    end function chunk_key

    !> `errmsg` = 'chunk <the key, as the store describes it>[, inner chunk
    !> [i, j]]: <msg>'. One thread at a time: this runs in parallel, and
    !> gfortran keeps the length of a `character(len=:), allocatable` function
    !> result (here `describe`, which any store may implement) in a static
    !> variable of the caller (see `zarr_itoa`).
    subroutine chunk_error(a, key, msg, errmsg, inner)
        class(zarr_array_core), intent(in) :: a  !! the array
        character(len=*), intent(in) :: key  !! the chunk's key
        character(len=*), intent(in) :: msg  !! what went wrong
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! set to the message, if present
        integer(int64), intent(in), optional :: inner(:)  !! position of the inner chunk in the shard
        if (.not. present(errmsg)) return
        !$omp critical (zarr_text)
        if (present(inner)) then
            errmsg = 'chunk ' // a%store%describe(key) // ', inner chunk ' // zarr_int_list(inner) // ': ' // msg
        else
            errmsg = 'chunk ' // a%store%describe(key) // ': ' // msg
        end if
        !$omp end critical (zarr_text)
    end subroutine chunk_error

    !> A whole chunk of fill values (for v2's null: zeros, or NaT for datetimes).
    function fill_chunk(a) result(chunk)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int8), allocatable :: chunk(:)
        if (allocated(a%md%fill_value)) then
            chunk = zarr_repeat(a%md%fill_value, product(a%md%chunks))
        else if (any(a%md%dtype%kind == [ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA])) then
            ! v2 without a fill value: NaT, as zarr-python reads it
            chunk = zarr_repeat(transfer(-huge(0_int64) - 1, [0_int8]), product(a%md%chunks))
        else
            chunk = zarr_repeat(spread(0_int8, 1, a%md%dtype%item_size), product(a%md%chunks))
        end if
    end function fill_chunk

    !> The decoded chunk at `key`: native byte order, C order over the chunk
    !> shape. A missing chunk is all fill values.
    subroutine load_chunk(a, key, chunk, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        character(len=*), intent(in) :: key  !! the chunk's key (`chunk_key`)
        integer(int8), allocatable, intent(out) :: chunk(:)  !! the decoded chunk
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: raw(:)
        character(len=:), allocatable :: msg

        call a%store%get(key, raw, stat, msg)
        if (stat == ZARR_ERR_NOT_FOUND) then
            chunk = fill_chunk(a)
            stat = ZARR_OK
            return
        else if (stat /= ZARR_OK) then
            if (present(errmsg)) errmsg = msg
            return
        end if
        call a%pipeline%decode(raw, chunk, stat, msg)
        if (stat /= ZARR_OK) call chunk_error(a, key, msg, errmsg)
    end subroutine load_chunk

    !> Encode and store a chunk (native byte order, C order), or delete it if
    !> it is all fill values and empty chunks are not written.
    subroutine store_chunk(a, key, chunk, fill, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        character(len=*), intent(in) :: key  !! the chunk's key (`chunk_key`)
        integer(int8), intent(in) :: chunk(:)  !! the chunk, decoded
        integer(int8), intent(in) :: fill(:)  !! a whole chunk of fill values
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: encoded(:)
        character(len=:), allocatable :: msg

        if (.not. a%write_empty) then
            if (all(chunk == fill)) then
                call a%store%delete(key, stat, errmsg)
                return
            end if
        end if
        call a%pipeline%encode(chunk, encoded, stat, msg)
        if (stat /= ZARR_OK) then
            call chunk_error(a, key, msg, errmsg)
            return
        end if
        call a%store%set(key, encoded, stat, errmsg)
    end subroutine store_chunk

    !> Elements of the shard at `coords` that are inside the array.
    function shard_extent(a, coords) result(extent)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: coords(:)  !! shard position in the grid (Zarr order)
        integer(int64), allocatable :: extent(:)
        extent = min(a%md%chunks, a%md%shape - coords * a%md%chunks)
    end function shard_extent

    !> Read the parts `ovs` of the selection, each in one shard, whose keys
    !> are `keys`. First each shard is opened: read whole if the selection
    !> covers it, else its index only. Then the inner chunks the selection
    !> needs, of all the shards, are read and decoded: those of a shard
    !> read whole from memory, the others each with a ranged read. Both
    !> steps run in parallel (OpenMP) as far as the store allows, and the
    !> error reported is the one reading the shards in turn would stop at.
    subroutine read_shards(a, keys, ovs, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array (sharded)
        type(zarr_string), intent(in) :: keys(:)  !! the shards' keys (`chunk_key`)
        type(zarr_chunk_overlap), intent(in) :: ovs(:)  !! the shards and the part of the selection in each
        integer(int64), intent(in) :: count(:)  !! extent of the whole selection (Zarr order)
        integer(int8), intent(inout) :: buffer(:)  !! the whole selection
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(shard_view), allocatable :: views(:)
        type(chunk_outcomes) :: opened, done
        integer(int64), allocatable :: owner(:), which(:)
        integer(int64) :: k, j, m, n
        logical :: concurrent

        n = size(ovs, kind=int64)
        concurrent = a%store%concurrent(.false.)
        allocate(views(n))
        call opened%init(n)
        !$omp parallel do if (n > 1 .and. concurrent) schedule(dynamic) default(shared) private(k)
        do k = 1, n
            if (opened%skip(k)) cycle
            call open_shard(a, keys(k)%s, ovs(k), views(k), opened%stats(k), opened%msgs(k)%s)
            call opened%record(k)
        end do
        !$omp end parallel do

        ! The inner chunks to read: those of the shards before the first that failed.
        n = opened%first_bad - 1
        m = 0
        do k = 1, n
            m = m + size(views(k)%inners, kind=int64)
        end do
        allocate(owner(m), which(m))
        m = 0
        do k = 1, n
            do j = 1, size(views(k)%inners, kind=int64)
                m = m + 1
                owner(m) = k
                which(m) = j
            end do
        end do
        call done%init(m)
        ! Ranged reads need a store that can be read in parallel; shards read whole do not.
        !$omp parallel do if (m > 1 .and. (concurrent .or. all(views(1:n)%whole .or. views(1:n)%missing))) &
        !$omp schedule(dynamic) default(shared) private(j)
        do j = 1, m
            if (done%skip(j)) cycle
            associate (k => owner(j))
                call read_inner(a, keys(k)%s, ovs(k), views(k), views(k)%inners(which(j)), count, buffer, &
                                done%stats(j), done%msgs(j)%s)
            end associate
            call done%record(j)
        end do
        !$omp end parallel do
        call done%report(stat, errmsg)
        if (stat == ZARR_OK) call opened%report(stat, errmsg)
    end subroutine read_shards

    !> Open shard `key` for reading the part `ov` of the selection: read it
    !> whole if the selection covers it, else only its index.
    subroutine open_shard(a, key, ov, view, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array (sharded)
        character(len=*), intent(in) :: key  !! the shard's key (`chunk_key`)
        type(zarr_chunk_overlap), intent(in) :: ov  !! the shard and the part of the selection in it
        type(shard_view), intent(inout) :: view  !! the shard, opened
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_chunk_iterator) :: it
        integer(int8), allocatable :: raw(:)
        character(len=:), allocatable :: msg

        associate (sh => a%shard)
            view%whole = ov%covers_chunk
            if (view%whole) then
                call a%store%get(key, raw, stat, msg)
            else
                call a%store%get_range(key, merge(0_int64, -sh%index_size, sh%index_at_start), sh%index_size, &
                                       raw, stat, msg)
            end if
            view%missing = stat == ZARR_ERR_NOT_FOUND
            if (view%missing) then
                stat = ZARR_OK
            else if (stat /= ZARR_OK) then
                if (present(errmsg)) errmsg = msg
                return
            else if (view%whole) then
                call sh%split(raw, view%parts, stat, msg)
            else
                call sh%decode_index(raw, view%offsets, view%lengths, stat, msg)
            end if
            if (stat /= ZARR_OK) then
                call chunk_error(a, key, msg, errmsg)
                return
            end if
            call it%init(shard_extent(a, ov%coords), sh%inner_chunks, ov%chunk_start, ov%count)
            call it%all(view%inners)
        end associate
    end subroutine open_shard

    !> Read the part `inner` of the selection, which lies in one inner chunk
    !> of the shard `view`.
    subroutine read_inner(a, key, ov, view, inner, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array (sharded)
        character(len=*), intent(in) :: key  !! the shard's key (`chunk_key`)
        type(zarr_chunk_overlap), intent(in) :: ov  !! the shard and the part of the selection in it
        type(shard_view), intent(in) :: view  !! the shard, opened
        type(zarr_chunk_overlap), intent(in) :: inner  !! the inner chunk and the part of `ov` in it
        integer(int64), intent(in) :: count(:)  !! extent of the whole selection (Zarr order)
        integer(int8), intent(inout) :: buffer(:)  !! the whole selection
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout) :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: raw(:), chunk(:)
        character(len=:), allocatable :: msg
        integer(int64) :: k

        associate (sh => a%shard)
            stat = ZARR_OK
            k = sh%inner_position(inner%coords)
            if (view%missing) then
                chunk = sh%inner_fill
            else if (view%whole) then
                if (allocated(view%parts(k)%b)) then
                    call sh%inner%decode(view%parts(k)%b, chunk, stat, msg)
                else
                    chunk = sh%inner_fill
                end if
            else if (view%offsets(k) < 0) then
                chunk = sh%inner_fill
            else
                call a%store%get_range(key, view%offsets(k), view%lengths(k), raw, stat, msg)
                if (stat == ZARR_OK .and. size(raw, kind=int64) /= view%lengths(k)) then
                    stat = ZARR_ERR_CORRUPT
                    msg = 'extends past the end of the shard'
                end if
                if (stat == ZARR_OK) call sh%inner%decode(raw, chunk, stat, msg)
            end if
            if (stat /= ZARR_OK) then
                call chunk_error(a, key, msg, errmsg, inner%coords)
                return
            end if
            call zarr_copy_box(chunk, sh%inner_chunks, inner%chunk_start, buffer, count, &
                               ov%sel_start + inner%sel_start, inner%count, a%md%dtype%item_size)
        end associate
    end subroutine read_inner

    !> Write the parts `ovs` of `buffer` (the whole selection), each in one
    !> shard, whose keys are `keys`. Each shard the selection covers only in
    !> part is read first. Then the inner chunks the selection touches, of
    !> all the shards, are encoded (decoded first if only partly covered);
    !> the others are kept as they are stored. Last, each shard is assembled
    !> and stored, or deleted if no inner chunk is left. Each step runs in
    !> parallel (OpenMP) as far as the store allows. The shards before the
    !> first that fails are written and the others not, and its error is
    !> reported: as when writing the shards in turn.
    subroutine write_shards(a, keys, ovs, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array (sharded)
        type(zarr_string), intent(in) :: keys(:)  !! the shards' keys (`chunk_key`)
        type(zarr_chunk_overlap), intent(in) :: ovs(:)  !! the shards and the part of the selection in each
        integer(int64), intent(in) :: count(:)  !! extent of the whole selection (Zarr order)
        integer(int8), intent(in) :: buffer(:)  !! the whole selection
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(shard_view), allocatable :: views(:)
        type(chunk_outcomes) :: opened, done, stored
        integer(int64), allocatable :: owner(:), which(:)
        integer(int64) :: k, j, m, n, good

        n = size(ovs, kind=int64)
        allocate(views(n))
        call opened%init(n)
        !$omp parallel do if (n > 1 .and. a%store%concurrent(.false.)) schedule(dynamic) default(shared) private(k)
        do k = 1, n
            if (opened%skip(k)) cycle
            call open_for_write(a, keys(k)%s, ovs(k), views(k), opened%stats(k), opened%msgs(k)%s)
            call opened%record(k)
        end do
        !$omp end parallel do

        ! The inner chunks of the shards before the first that failed.
        good = opened%first_bad - 1
        m = 0
        do k = 1, good
            m = m + size(views(k)%inners, kind=int64)
        end do
        allocate(owner(m), which(m))
        m = 0
        do k = 1, good
            do j = 1, size(views(k)%inners, kind=int64)
                m = m + 1
                owner(m) = k
                which(m) = j
            end do
        end do
        call done%init(m)
        ! Each inner chunk has its own part of its shard: no store access here.
        !$omp parallel do if (m > 1) schedule(dynamic) default(shared) private(j)
        do j = 1, m
            if (done%skip(j)) cycle
            associate (k => owner(j))
                call write_inner(a, keys(k)%s, ovs(k), views(k), views(k)%inners(which(j)), count, buffer, &
                                 done%stats(j), done%msgs(j)%s)
            end associate
            call done%record(j)
        end do
        !$omp end parallel do

        ! The shards before the first whose inner chunks failed.
        if (done%first_bad <= m) good = owner(done%first_bad) - 1
        call stored%init(good)
        !$omp parallel do if (good > 1 .and. a%store%concurrent(.true.)) schedule(dynamic) default(shared) private(k)
        do k = 1, good
            if (stored%skip(k)) cycle
            call store_shard(a, keys(k)%s, views(k), stored%stats(k), stored%msgs(k)%s)
            call stored%record(k)
        end do
        !$omp end parallel do

        ! The error of the first shard that failed, at whichever step.
        call stored%report(stat, errmsg)
        if (stat == ZARR_OK) call done%report(stat, errmsg)
        if (stat == ZARR_OK) call opened%report(stat, errmsg)
    end subroutine write_shards

    !> Open shard `key` for writing the part `ov` of the selection: read it,
    !> unless the selection covers it or it does not exist.
    subroutine open_for_write(a, key, ov, view, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array (sharded)
        character(len=*), intent(in) :: key  !! the shard's key (`chunk_key`)
        type(zarr_chunk_overlap), intent(in) :: ov  !! the shard and the part of the selection in it
        type(shard_view), intent(inout) :: view  !! the shard, opened
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_chunk_iterator) :: it
        integer(int8), allocatable :: raw(:)
        character(len=:), allocatable :: msg

        stat = ZARR_OK
        if (ov%covers_chunk) then
            allocate(view%parts(a%shard%n_inner))
        else
            call a%store%get(key, raw, stat, msg)
            if (stat == ZARR_ERR_NOT_FOUND) then
                allocate(view%parts(a%shard%n_inner))
                stat = ZARR_OK
            else if (stat /= ZARR_OK) then
                if (present(errmsg)) errmsg = msg
                return
            else
                call a%shard%split(raw, view%parts, stat, msg)
                if (stat /= ZARR_OK) then
                    call chunk_error(a, key, msg, errmsg)
                    return
                end if
            end if
        end if
        call it%init(shard_extent(a, ov%coords), a%shard%inner_chunks, ov%chunk_start, ov%count)
        call it%all(view%inners)
    end subroutine open_for_write

    !> Write the part `inner` of the selection, which lies in one inner chunk
    !> of the shard `view`, into its part of the shard.
    subroutine write_inner(a, key, ov, view, inner, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array (sharded)
        character(len=*), intent(in) :: key  !! the shard's key (`chunk_key`)
        type(zarr_chunk_overlap), intent(in) :: ov  !! the shard and the part of the selection in it
        type(shard_view), intent(inout) :: view  !! the shard, opened (only this inner chunk's part changes)
        type(zarr_chunk_overlap), intent(in) :: inner  !! the inner chunk and the part of `ov` in it
        integer(int64), intent(in) :: count(:)  !! extent of the whole selection (Zarr order)
        integer(int8), intent(in) :: buffer(:)  !! the whole selection
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout) :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: chunk(:)
        character(len=:), allocatable :: msg
        integer(int64) :: k

        associate (sh => a%shard)
            stat = ZARR_OK
            k = sh%inner_position(inner%coords)
            if (all(inner%count == sh%inner_chunks)) then
                allocate(chunk(size(sh%inner_fill)))   ! every element comes from `buffer`
            else if (inner%covers_chunk .or. .not. allocated(view%parts(k)%b)) then
                chunk = sh%inner_fill
            else
                call sh%inner%decode(view%parts(k)%b, chunk, stat, msg)
                if (stat /= ZARR_OK) then
                    call chunk_error(a, key, msg, errmsg, inner%coords)
                    return
                end if
            end if
            call zarr_copy_box(buffer, count, ov%sel_start + inner%sel_start, chunk, sh%inner_chunks, &
                               inner%chunk_start, inner%count, a%md%dtype%item_size)
            if (.not. a%write_empty .and. all(chunk == sh%inner_fill)) then
                if (allocated(view%parts(k)%b)) deallocate(view%parts(k)%b)
            else
                call sh%inner%encode(chunk, view%parts(k)%b, stat, msg)
                if (stat /= ZARR_OK) call chunk_error(a, key, msg, errmsg)
            end if
        end associate
    end subroutine write_inner

    !> Assemble shard `key` from its inner chunks and store it, or delete it
    !> if it has none.
    subroutine store_shard(a, key, view, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array (sharded)
        character(len=*), intent(in) :: key  !! the shard's key (`chunk_key`)
        type(shard_view), intent(in) :: view  !! the shard, its inner chunks written
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: raw(:)
        logical :: empty

        call a%shard%assemble(view%parts, raw, empty, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (empty) then
            call a%store%delete(key, stat, errmsg)
        else
            call a%store%set(key, raw, stat, errmsg)
        end if
    end subroutine store_shard

    !> Common checks of `read_bytes` and `write_bytes`.
    subroutine check_request(a, start, count, nbytes, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        integer(int64), intent(in) :: nbytes  !! size of the caller's buffer
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        if (allocated(a%unsupported)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_UNSUPPORTED, &
                'cannot read or write the chunks of ' // a%store%describe(a%path()) // ': ' // a%unsupported)
            return
        end if
        call zarr_check_selection(a%md%shape, start, count, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (nbytes /= product(count) * a%md%dtype%item_size) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'buffer has ' // zarr_itoa(nbytes) // &
                ' bytes, the selection ' // zarr_itoa(product(count) * a%md%dtype%item_size))
        end if
    end subroutine check_request

    !> Read the box (`start`, `count`) of the array, in Zarr order with 0-based
    !> `start`, into `buffer`: its elements in C order, in native byte order.
    !> Booleans are bytes 0 and 1.
    subroutine array_read_bytes(self, start, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        integer(int8), intent(inout) :: buffer(:)  !! the elements read
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        if (self%md%dtype%variable()) then
            call not_bytes(self, stat, errmsg)
            return
        end if
        call check_request(self, start, count, size(buffer, kind=int64), stat, errmsg)
        if (stat /= ZARR_OK) return
        call each_chunk(self, start, count, stat, errmsg, out=buffer)
    end subroutine array_read_bytes

    !> Write `buffer` (laid out as for `read_bytes`) to the box (`start`,
    !> `count`). Chunks only partly covered are read, changed and written back.
    subroutine array_write_bytes(self, start, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        integer(int8), intent(in) :: buffer(:)  !! the elements to write
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        if (self%md%dtype%variable()) then
            call not_bytes(self, stat, errmsg)
            return
        end if
        call check_request(self, start, count, size(buffer, kind=int64), stat, errmsg)
        if (stat /= ZARR_OK) return
        call each_chunk(self, start, count, stat, errmsg, in=buffer)
    end subroutine array_write_bytes

    !> Ready for a loop over `n` chunks.
    subroutine outcomes_init(self, n)
        class(chunk_outcomes), intent(out) :: self  !! the outcomes
        integer(int64), intent(in) :: n  !! number of chunks
        allocate(self%stats(n), source=ZARR_OK)
        allocate(self%msgs(n))
        self%first_bad = n + 1
    end subroutine outcomes_init

    !> True if chunk `k` is not to be started: one before it failed.
    logical function outcomes_skip(self, k)
        class(chunk_outcomes), intent(in) :: self  !! the outcomes
        integer(int64), intent(in) :: k  !! the chunk
        ! A critical section, not `atomic`: ifx makes atomics on a component
        ! into calls to libatomic, which programs would then have to link.
        !$omp critical (zarr_outcomes)
        outcomes_skip = k > self%first_bad
        !$omp end critical (zarr_outcomes)
    end function outcomes_skip

    !> Note the outcome of chunk `k` (in `stats(k)` and `msgs(k)`).
    subroutine outcomes_record(self, k)
        class(chunk_outcomes), intent(inout) :: self  !! the outcomes
        integer(int64), intent(in) :: k  !! the chunk
        if (self%stats(k) == ZARR_OK) return
        !$omp critical (zarr_outcomes)
        self%first_bad = min(self%first_bad, k)
        !$omp end critical (zarr_outcomes)
    end subroutine outcomes_record

    !> The outcome of the loop: that of the first chunk that failed, if any.
    subroutine outcomes_report(self, stat, errmsg)
        class(chunk_outcomes), intent(in) :: self  !! the outcomes
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (self%first_bad > size(self%stats, kind=int64)) return
        stat = self%stats(self%first_bad)
        if (present(errmsg) .and. allocated(self%msgs(self%first_bad)%s)) errmsg = self%msgs(self%first_bad)%s
    end subroutine outcomes_report

    !> Read the box (`start`, `count`) into `out`, or write `in` to it, one
    !> chunk (or shard) at a time. The chunks are done in parallel (OpenMP)
    !> when the store allows it (see `zarr_store%concurrent`). After an error,
    !> the chunks after the failed one in grid order are not started (some
    !> may already be done in parallel), and the error of the first chunk to
    !> fail in grid order is the one reported: the same as without threads.
    subroutine each_chunk(a, start, count, stat, errmsg, out, in)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), intent(inout), optional :: out(:)  !! read the selection into this
        integer(int8), intent(in), optional :: in(:)  !! or write this to it
        type(zarr_chunk_iterator) :: it
        type(zarr_chunk_overlap), allocatable :: ovs(:)
        type(zarr_string), allocatable :: keys(:)
        type(chunk_outcomes) :: res
        integer(int8), allocatable :: fill(:)
        integer(int64) :: k, n
        logical :: writing

        writing = present(in)
        call it%init(a%md%shape, a%md%chunks, start, count)
        call it%all(ovs)
        n = size(ovs, kind=int64)
        if (writing .and. .not. allocated(a%shard)) fill = fill_chunk(a)
        allocate(keys(n))
        do k = 1, n
            keys(k)%s = chunk_key(a, ovs(k)%coords)  ! not in parallel: see `chunk_error`
        end do
        if (allocated(a%shard)) then
            if (writing) then
                call write_shards(a, keys, ovs, count, in, stat, errmsg)
            else
                call read_shards(a, keys, ovs, count, out, stat, errmsg)
            end if
            return
        end if
        call res%init(n)

        !$omp parallel do if (n > 1 .and. a%store%concurrent(writing)) schedule(dynamic) default(shared) private(k)
        do k = 1, n
            if (res%skip(k)) cycle
            if (writing) then
                call write_chunk(a, keys(k)%s, ovs(k), count, in, fill, res%stats(k), res%msgs(k)%s)
            else
                call read_chunk(a, keys(k)%s, ovs(k), count, out, res%stats(k), res%msgs(k)%s)
            end if
            call res%record(k)
        end do
        !$omp end parallel do
        call res%report(stat, errmsg)
    end subroutine each_chunk

    !> Read the part `ov` of the selection, which lies in one chunk (not sharded).
    subroutine read_chunk(a, key, ov, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        character(len=*), intent(in) :: key  !! the chunk's key (`chunk_key`)
        type(zarr_chunk_overlap), intent(in) :: ov  !! the chunk and the part of the selection in it
        integer(int64), intent(in) :: count(:)  !! extent of the whole selection (Zarr order)
        integer(int8), intent(inout) :: buffer(:)  !! the whole selection
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: chunk(:)

        call load_chunk(a, key, chunk, stat, errmsg)
        if (stat /= ZARR_OK) return
        call zarr_copy_box(chunk, a%md%chunks, ov%chunk_start, buffer, count, ov%sel_start, &
                           ov%count, a%md%dtype%item_size)
    end subroutine read_chunk

    !> Write the part `ov` of `buffer` (the whole selection), which lies in
    !> one chunk (not sharded). A chunk only partly covered is read first.
    subroutine write_chunk(a, key, ov, count, buffer, fill, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        character(len=*), intent(in) :: key  !! the chunk's key (`chunk_key`)
        type(zarr_chunk_overlap), intent(in) :: ov  !! the chunk and the part of the selection in it
        integer(int64), intent(in) :: count(:)  !! extent of the whole selection (Zarr order)
        integer(int8), intent(in) :: buffer(:)  !! the whole selection
        integer(int8), allocatable, intent(in) :: fill(:)  !! a whole chunk of fill values
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: chunk(:)

        if (all(ov%count == a%md%chunks)) then
            allocate(chunk(size(fill)))   ! every element comes from `buffer`
        else if (ov%covers_chunk) then
            chunk = fill                  ! at the array's edge: the padding is fill
        else
            call load_chunk(a, key, chunk, stat, errmsg)
            if (stat /= ZARR_OK) return
        end if
        call zarr_copy_box(buffer, count, ov%sel_start, chunk, a%md%chunks, ov%chunk_start, &
                           ov%count, a%md%dtype%item_size)
        call store_chunk(a, key, chunk, fill, stat, errmsg)
    end subroutine write_chunk

    !> Report that an array of strings or bytes of any length has no fixed
    !> element size, so it cannot be read or written as bytes.
    subroutine not_bytes(a, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer, intent(out) :: stat  !! set to `ZARR_ERR_TYPE`
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message
        call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'the array holds ' // a%md%dtype%name() // &
            ' of any length: read and write it as strings')
    end subroutine not_bytes

    !> Read the box (`start`, `count`; Zarr order, 0-based) of an array of
    !> text or bytes into `items`, in C order. Fixed-length text loses the
    !> zero bytes that pad it (`S`, `U`); raw bytes are kept whole.
    subroutine array_read_items(self, start, count, items, stat, errmsg)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        type(zarr_string), allocatable, intent(out) :: items(:)  !! the elements, C order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_chunk_iterator) :: it
        type(zarr_chunk_overlap) :: ov
        type(zarr_string), allocatable :: chunk(:)
        integer(int8), allocatable :: buf(:)
        integer(int64), allocatable :: in_chunk(:), in_sel(:)
        integer(int64) :: k, w

        allocate(items(0))
        if (.not. text_array(self, stat, errmsg)) return
        call check_request(self, start, count, product(count) * self%md%dtype%item_size, stat, errmsg)
        if (stat /= ZARR_OK) return
        deallocate(items)
        allocate(items(product(count)))
        w = self%md%dtype%item_size
        if (.not. self%md%dtype%variable()) then
            allocate(buf(product(count) * w))
            call self%read_bytes(start, count, buf, stat, errmsg)
            if (stat /= ZARR_OK) return
            do k = 1, size(items, kind=int64)
                call zarr_text_of(self%md%dtype, buf((k - 1) * w + 1:k * w), items(k)%s, stat)
                if (stat /= ZARR_OK) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_CORRUPT, 'element ' // zarr_itoa(k) // ' of the selection is ' // &
                        'not valid UTF-32')
                    return
                end if
            end do
            return
        end if
        call it%init(self%md%shape, self%md%chunks, start, count)
        do while (it%next(ov))
            call load_items(self, ov%coords, chunk, stat, errmsg)
            if (stat /= ZARR_OK) return
            call overlap_positions(self, count, ov, in_chunk, in_sel)
            do k = 1, size(in_chunk, kind=int64)
                items(in_sel(k)) = chunk(in_chunk(k))
            end do
        end do
    end subroutine array_read_items

    !> Write `items` (C order) to the box (`start`, `count`; Zarr order,
    !> 0-based) of an array of text or bytes. Fixed-length text and bytes
    !> are padded with zero bytes; longer ones are refused (`ZARR_ERR_TYPE`).
    subroutine array_write_items(self, start, count, items, stat, errmsg)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        type(zarr_string), intent(in) :: items(:)  !! the elements, C order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_chunk_iterator) :: it
        type(zarr_chunk_overlap) :: ov
        type(zarr_string), allocatable :: chunk(:)
        integer(int8), allocatable :: buf(:)
        integer(int64), allocatable :: in_chunk(:), in_sel(:)
        integer(int64) :: k, w
        character(len=:), allocatable :: fill

        if (.not. text_array(self, stat, errmsg)) return
        call check_request(self, start, count, product(count) * self%md%dtype%item_size, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (size(items, kind=int64) /= product(count)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, zarr_itoa(size(items, kind=int64)) // ' strings for ' // &
                'a selection of ' // zarr_itoa(product(count)))
            return
        end if
        w = self%md%dtype%item_size
        if (.not. self%md%dtype%variable()) then
            allocate(buf(product(count) * w))
            do k = 1, size(items, kind=int64)
                call zarr_text_to(self%md%dtype, items(k)%s, buf((k - 1) * w + 1:k * w), stat)
                if (stat /= ZARR_OK) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'string ' // zarr_itoa(k) // ' does not fit ' // &
                        self%md%dtype%name() // trim(merge(' (or is not UTF-8)', '                  ', &
                        self%md%dtype%kind == ZARR_KIND_UTF32)))
                    return
                end if
            end do
            call self%write_bytes(start, count, buf, stat, errmsg)
            return
        end if
        if (self%md%dtype%kind == ZARR_KIND_STRING) then
            do k = 1, size(items, kind=int64)
                if (.not. utf8_ok(items(k)%s)) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'string ' // zarr_itoa(k) // ' is not UTF-8')
                    return
                end if
            end do
        end if
        fill = fill_text(self)
        call it%init(self%md%shape, self%md%chunks, start, count)
        do while (it%next(ov))
            if (ov%covers_chunk) then
                allocate(chunk(product(self%md%chunks)))
                do k = 1, size(chunk, kind=int64)
                    chunk(k)%s = fill
                end do
            else
                call load_items(self, ov%coords, chunk, stat, errmsg)
                if (stat /= ZARR_OK) return
            end if
            call overlap_positions(self, count, ov, in_chunk, in_sel)
            do k = 1, size(in_chunk, kind=int64)
                chunk(in_chunk(k)) = items(in_sel(k))
            end do
            call store_items(self, ov%coords, chunk, fill, stat, errmsg)
            if (stat /= ZARR_OK) return
            deallocate(chunk)
        end do

    contains

        !> True if `t` is UTF-8.
        logical function utf8_ok(t)
            character(len=*), intent(in) :: t  !! the text
            integer(int32), allocatable :: cp(:)
            integer :: st
            call zarr_utf8_to_utf32(t, cp, st)
            utf8_ok = st == ZARR_OK
        end function utf8_ok

    end subroutine array_write_items

    !> True if the array holds text or bytes; otherwise an error.
    logical function text_array(a, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        text_array = a%md%dtype%textual()
        if (text_array) then
            stat = ZARR_OK
        else
            call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'the array holds ' // a%md%dtype%name() // &
                ', not text or bytes')
        end if
    end function text_array

    !> The fill value of an array of strings or bytes of any length.
    function fill_text(a) result(t)
        class(zarr_array_core), intent(in) :: a  !! the array
        character(len=:), allocatable :: t
        t = ''
        if (allocated(a%md%fill_value)) then
            if (size(a%md%fill_value) > 0) t = transfer(a%md%fill_value, repeat(' ', size(a%md%fill_value)))
        end if
    end function fill_text

    !> Where the elements of overlap `ov` are: their positions (1-based, C
    !> order) in the chunk and in the selection of extent `count`.
    subroutine overlap_positions(a, count, ov, in_chunk, in_sel)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        type(zarr_chunk_overlap), intent(in) :: ov  !! the overlap of one chunk and the selection
        integer(int64), allocatable, intent(out) :: in_chunk(:)  !! positions in the chunk
        integer(int64), allocatable, intent(out) :: in_sel(:)  !! positions in the selection
        integer(int64) :: n, k
        integer(int64), allocatable :: zero(:)
        n = product(ov%count)
        allocate(in_chunk(n), in_sel(n))
        allocate(zero(size(count)), source=0_int64)
        ! the positions are copied like elements of 8 bytes
        call position_box(product(a%md%chunks), a%md%chunks, ov%chunk_start, in_chunk)
        call position_box(product(count), count, ov%sel_start, in_sel)

    contains

        !> Positions of the box (`first`, `ov%count`) of an array of `shape`.
        subroutine position_box(total, shape, first, out)
            integer(int64), intent(in) :: total  !! elements of the array
            integer(int64), intent(in) :: shape(:)  !! its shape
            integer(int64), intent(in) :: first(:)  !! first element of the box, 0-based
            integer(int64), intent(out) :: out(:)  !! the positions, C order over the box
            integer(int8), allocatable :: all(:), box(:)
            all = transfer([(k, k = 1, total)], [0_int8])
            allocate(box(8 * n))
            call zarr_copy_box(all, shape, first, box, ov%count, zero, ov%count, 8)
            out = transfer(box, [0_int64])
        end subroutine position_box

    end subroutine overlap_positions

    !> The strings of the chunk at `coords`; a missing chunk is all fill.
    subroutine load_items(a, coords, chunk, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: coords(:)  !! chunk position in the grid (Zarr order)
        type(zarr_string), allocatable, intent(out) :: chunk(:)  !! its elements, C order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: raw(:)
        character(len=:), allocatable :: key, msg, fill
        integer(int64) :: k
        key = chunk_key(a, coords)
        call a%store%get(key, raw, stat, msg)
        if (stat == ZARR_ERR_NOT_FOUND) then
            fill = fill_text(a)
            allocate(chunk(product(a%md%chunks)))
            do k = 1, size(chunk, kind=int64)
                chunk(k)%s = fill
            end do
            stat = ZARR_OK
            return
        else if (stat /= ZARR_OK) then
            if (present(errmsg)) errmsg = msg
            return
        end if
        call a%pipeline%decode_strings(raw, chunk, stat, msg)
        if (stat /= ZARR_OK) call chunk_error(a, key, msg, errmsg)
    end subroutine load_items

    !> Encode and store a chunk of strings, or delete it if every element
    !> is the fill value and empty chunks are not written.
    subroutine store_items(a, coords, chunk, fill, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: coords(:)  !! chunk position in the grid (Zarr order)
        type(zarr_string), intent(in) :: chunk(:)  !! its elements, C order
        character(len=*), intent(in) :: fill  !! the fill value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: encoded(:)
        character(len=:), allocatable :: key, msg
        integer(int64) :: k
        logical :: empty
        key = chunk_key(a, coords)
        if (.not. a%write_empty) then
            empty = .true.
            do k = 1, size(chunk, kind=int64)
                if (len(chunk(k)%s) /= len(fill)) then
                    empty = .false.
                else if (chunk(k)%s /= fill) then
                    empty = .false.
                end if
                if (.not. empty) exit
            end do
            if (empty) then
                call a%store%delete(key, stat, errmsg)
                return
            end if
        end if
        call a%pipeline%encode_strings(chunk, encoded, stat, msg)
        if (stat /= ZARR_OK) then
            call chunk_error(a, key, msg, errmsg)
            return
        end if
        call a%store%set(key, encoded, stat, errmsg)
    end subroutine store_items

    !> Read strings: the whole array, or the box (`start`, `count`; Fortran
    !> order, 1-based; `count` defaults to the rest of the array from
    !> `start`), in Fortran order (which is Zarr's C order reversed).
    subroutine array_read_strings(self, values, stat, errmsg, start, count)
        class(zarr_array_core), intent(in) :: self  !! the array
        type(zarr_string), allocatable, intent(out) :: values(:)  !! the strings, Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: start(:)  !! first element, 1-based (Fortran order)
        integer(int64), intent(in), optional :: count(:)  !! extent (Fortran order)
        integer(int64), allocatable :: s0(:), c0(:)
        allocate(values(0))
        call string_selection(self, -1_int64, s0, c0, stat, errmsg, start, count)
        if (stat /= ZARR_OK) return
        call self%read_items(s0, c0, values, stat, errmsg)
    end subroutine array_read_strings

    !> Write strings to the whole array, or to the box (`start`, `count`;
    !> Fortran order, 1-based; `count` defaults to the rest of the array
    !> from `start`), from `values` in Fortran order.
    subroutine array_write_strings(self, values, stat, errmsg, start, count)
        class(zarr_array_core), intent(in) :: self  !! the array
        type(zarr_string), intent(in) :: values(:)  !! the strings, Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: start(:)  !! first element, 1-based (Fortran order)
        integer(int64), intent(in), optional :: count(:)  !! extent (Fortran order)
        integer(int64), allocatable :: s0(:), c0(:)
        call string_selection(self, size(values, kind=int64), s0, c0, stat, errmsg, start, count)
        if (stat /= ZARR_OK) return
        call self%write_items(s0, c0, values, stat, errmsg)
    end subroutine array_write_strings

    !> Read a text or bytes array into `character` values (all of
    !> length `len(xv)`, blank-padded); a longer element is an error
    !> (`ZARR_ERR_TYPE`). Selection as for the typed `read`.
    subroutine array_read_text(self, xshape, xv, stat, errmsg, start, count)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), intent(in) :: xshape(:)  !! shape of the Fortran array
        character(len=*), intent(inout) :: xv(:)  !! its elements, in array element order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: start(:)  !! first element, 1-based (Fortran order)
        integer(int64), intent(in), optional :: count(:)  !! extent (Fortran order)
        integer(int64), allocatable :: s0(:), c0(:)
        type(zarr_string), allocatable :: items(:)
        integer(int64) :: k
        if (.not. text_array(self, stat, errmsg)) return
        call self%typed_selection(self%md%dtype%kind, self%md%dtype%item_size, 'character', xshape, s0, c0, &
                                  stat, errmsg, start, count)
        if (stat /= ZARR_OK) return
        call self%read_items(s0, c0, items, stat, errmsg)
        if (stat /= ZARR_OK) return
        do k = 1, size(items, kind=int64)
            if (len(items(k)%s) > len(xv)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'element ' // zarr_itoa(k) // ' of the selection has ' // &
                    zarr_itoa(len(items(k)%s, kind=int64)) // ' bytes, more than character(len=' // &
                    zarr_itoa(len(xv, kind=int64)) // ') holds')
                return
            end if
            xv(k) = items(k)%s
        end do
    end subroutine array_read_text

    !> Write a text or bytes array from `character` values. Trailing blanks
    !> are dropped for text (`string`, `U`, `S`), not for bytes (`V`,
    !> `r<N>`, `variable_length_bytes`). Selection as for the typed `write`.
    subroutine array_write_text(self, xshape, xv, stat, errmsg, start, count)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), intent(in) :: xshape(:)  !! shape of the Fortran array
        character(len=*), intent(in) :: xv(:)  !! its elements, in array element order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: start(:)  !! first element, 1-based (Fortran order)
        integer(int64), intent(in), optional :: count(:)  !! extent (Fortran order)
        integer(int64), allocatable :: s0(:), c0(:)
        type(zarr_string), allocatable :: items(:)
        integer(int64) :: k
        logical :: text
        if (.not. text_array(self, stat, errmsg)) return
        call self%typed_selection(self%md%dtype%kind, self%md%dtype%item_size, 'character', xshape, s0, c0, &
                                  stat, errmsg, start, count)
        if (stat /= ZARR_OK) return
        text = any(self%md%dtype%kind == [ZARR_KIND_STRING, ZARR_KIND_UTF32, ZARR_KIND_BYTES])
        allocate(items(size(xv)))
        do k = 1, size(xv, kind=int64)
            if (text) then
                items(k)%s = trim(xv(k))
            else
                items(k)%s = xv(k)
            end if
        end do
        call self%write_items(s0, c0, items, stat, errmsg)
    end subroutine array_write_text

    !> The Zarr-order selection of `read_strings` and `write_strings`;
    !> `n` (unless negative) must be its number of elements.
    subroutine string_selection(a, n, start0, count0, stat, errmsg, start, count)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: n  !! number of values given, or -1
        integer(int64), allocatable, intent(out) :: start0(:)  !! first element, 0-based (Zarr order)
        integer(int64), allocatable, intent(out) :: count0(:)  !! extent (Zarr order)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: start(:)  !! first element, 1-based (Fortran order)
        integer(int64), intent(in), optional :: count(:)  !! extent (Fortran order)
        integer(int64) :: no_shape(0)
        call a%typed_selection(a%md%dtype%kind, a%md%dtype%item_size, 'strings', no_shape, start0, count0, &
                               stat, errmsg, start, count, any_size=.true.)
        if (stat /= ZARR_OK) return
        if (n >= 0 .and. n /= product(count0)) &
            call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, zarr_itoa(n) // ' strings for a selection of ' // &
                zarr_itoa(product(count0)))
    end subroutine string_selection

    !> For the typed layer: check that a Fortran array of category `kind`
    !> (`ZARR_KIND_INT` also matches unsigned types), element size
    !> `item_size` and shape `xshape` can be read or written, and turn the
    !> optional 1-based Fortran-order `start` and `count` into the 0-based
    !> Zarr-order selection.
    !>
    !> `start` defaults to the first element. `count` defaults to the shape
    !> of the Fortran array if it has the array's rank, and otherwise to the
    !> rest of the array from `start`. The selection must have as many
    !> elements as the Fortran array.
    !>
    !> With `writing`, a Fortran type that `zarr_convert` can convert to or
    !> from the array's type is accepted too (for `read_values` and
    !> `write_values`).
    subroutine array_typed_selection(self, kind, item_size, fortran_type, xshape, start0, count0, &
                                     stat, errmsg, start, count, any_size, writing)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer, intent(in) :: kind  !! category of the Fortran type (`ZARR_KIND_*`)
        integer, intent(in) :: item_size  !! bytes per element in the store for that type
        character(len=*), intent(in) :: fortran_type  !! the Fortran type, for error messages
        integer(int64), intent(in) :: xshape(:)  !! shape of the Fortran array
        integer(int64), allocatable, intent(out) :: start0(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), allocatable, intent(out) :: count0(:)  !! extent of the selection (Zarr order)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64), intent(in), optional :: start(:)  !! first element, 1-based (Fortran order)
        integer(int64), intent(in), optional :: count(:)  !! extent (Fortran order)
        logical, intent(in), optional :: any_size  !! the number of elements is not checked (strings)
        logical, intent(in), optional :: writing  !! accept converting reads (`.false.`) or writes (`.true.`)
        integer :: r
        logical :: ok

        associate (dt => self%md%dtype)
            ok = same_type(dt, kind, item_size)
            if (.not. ok .and. present(writing)) ok = zarr_can_convert(dt, kind, writing)
            if (.not. ok) then
                call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'the array holds ' // dt%name() // &
                    ', which does not match ' // fortran_type)
                return
            end if
        end associate
        r = size(self%md%shape)
        if (present(start)) then
            if (size(start) /= r) then
                call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'start has ' // zarr_itoa(size(start, kind=int64)) // &
                    ' values for an array of rank ' // zarr_itoa(int(r, int64)))
                return
            end if
            start0 = reversed(start) - 1
        else
            allocate(start0(r), source=0_int64)
        end if
        if (present(count)) then
            if (size(count) /= r) then
                call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'count has ' // zarr_itoa(size(count, kind=int64)) // &
                    ' values for an array of rank ' // zarr_itoa(int(r, int64)))
                return
            end if
            count0 = reversed(count)
        else if (size(xshape) == r) then
            count0 = reversed(xshape)
        else
            count0 = max(self%md%shape - start0, 0_int64)
        end if
        call zarr_check_selection(self%md%shape, start0, count0, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (present(any_size)) then
            if (any_size) return
        end if
        if (product(count0) /= product(xshape)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'the Fortran array has ' // zarr_itoa(product(xshape)) // &
                ' elements, the selection ' // zarr_itoa(product(count0)))
        end if
    end subroutine array_typed_selection

    !> True if a Fortran type of category `kind` and `item_size` bytes holds
    !> the elements of `dt` as they are (integers match unsigned and time
    !> types of their size).
    pure logical function same_type(dt, kind, item_size)
        type(zarr_dtype), intent(in) :: dt  !! the array's data type
        integer, intent(in) :: kind  !! category of the Fortran type
        integer, intent(in) :: item_size  !! bytes per Fortran element
        same_type = dt%item_size == item_size .and. &
            (dt%kind == kind .or. (kind == ZARR_KIND_INT .and. any(dt%kind == &
             [ZARR_KIND_UINT, ZARR_KIND_DATETIME, ZARR_KIND_TIMEDELTA])))
    end function same_type

    !> Read the box (`start`, `count`; Zarr order, 0-based) into `buffer`, as
    !> elements of the Fortran type of category `kind` and `item_size` bytes
    !> (C order), converting them if the array's type differs
    !> (see `zarr_convert`).
    subroutine array_read_values(self, kind, item_size, start, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer, intent(in) :: kind  !! category of the Fortran type
        integer, intent(in) :: item_size  !! bytes per Fortran element
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        integer(int8), intent(inout) :: buffer(:)  !! the elements read
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: raw(:)
        if (same_type(self%md%dtype, kind, item_size)) then
            call self%read_bytes(start, count, buffer, stat, errmsg)
            return
        end if
        allocate(raw(product(count) * self%md%dtype%item_size))
        call self%read_bytes(start, count, raw, stat, errmsg)
        if (stat /= ZARR_OK) return
        call zarr_convert_read(self%md%dtype, raw, kind, item_size, buffer, stat, errmsg)
    end subroutine array_read_values

    !> Write `buffer`, elements of the Fortran type of category `kind` and
    !> `item_size` bytes (C order), to the box (`start`, `count`; Zarr order,
    !> 0-based), converting them if the array's type differs. Nothing is
    !> written if a value does not fit.
    subroutine array_write_values(self, kind, item_size, start, count, buffer, stat, errmsg)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer, intent(in) :: kind  !! category of the Fortran type
        integer, intent(in) :: item_size  !! bytes per Fortran element
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        integer(int8), intent(in) :: buffer(:)  !! the elements to write
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: raw(:)
        if (same_type(self%md%dtype, kind, item_size)) then
            call self%write_bytes(start, count, buffer, stat, errmsg)
            return
        end if
        allocate(raw(product(count) * self%md%dtype%item_size))
        call zarr_convert_write(kind, item_size, buffer, self%md%dtype, raw, stat, errmsg)
        if (stat /= ZARR_OK) return
        call self%write_bytes(start, count, raw, stat, errmsg)
    end subroutine array_write_values

    !> Metadata for a new array, from the arguments of `create_array` (shape,
    !> chunks and dimension names in Fortran order).
    subroutine new_array_metadata(zarr_format, data_type, shape, chunks, md, stat, errmsg, &
                                  fill_value, dimension_names, filters, compressors, shards)
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int64), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int64), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        type(zarr_metadata), intent(out) :: md  !! the new metadata
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex, logical or character scalar (default zero, or empty)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters (see `zarr_create_array`)
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors (see `zarr_create_array`)
        integer(int64), intent(in), optional :: shards(:)  !! shard shape in Fortran order (see `zarr_create_array`)
        integer :: i, r

        if (zarr_format /= 2 .and. zarr_format /= 3) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'zarr_format must be 2 or 3')
            return
        end if
        md%zarr_format = zarr_format
        md%node_type = ZARR_NODE_ARRAY
        call zarr_dtype_from_name(data_type, md%dtype, stat, errmsg)
        if (stat /= ZARR_OK) then
            stat = ZARR_ERR_ARGUMENT
            return
        end if
        if (md%dtype%component_size() > 1) md%dtype%endian = ZARR_ENDIAN_LITTLE
        r = size(shape)
        if (size(chunks) /= r) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'shape and chunks have different sizes')
            return
        end if
        if (any(shape < 0) .or. any(chunks < 1)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, &
                'shape must not be negative, and chunks must be at least 1')
            return
        end if
        md%shape = reversed(shape)
        md%chunks = reversed(chunks)

        if (present(fill_value)) then
            call fill_from_value(fill_value, md%dtype, zarr_format, md%fill_value, stat, errmsg)
            if (stat /= ZARR_OK) return
        else if (md%dtype%kind == ZARR_KIND_DATETIME .or. md%dtype%kind == ZARR_KIND_TIMEDELTA) then
            md%fill_value = transfer(-huge(0_int64) - 1, [0_int8])    ! NaT, as zarr-python
        else
            allocate(md%fill_value(md%dtype%item_size), source=0_int8)
        end if

        if (zarr_format == 3) then
            md%key_encoding = ZARR_KEY_DEFAULT
            md%separator = '/'
        else
            md%key_encoding = ZARR_KEY_V2
            md%separator = '.'
            md%order = 'C'
        end if
        if (present(shards)) then
            call zarr_set_array_codecs(md, stat, errmsg, filters, compressors, reversed(shards))
        else
            call zarr_set_array_codecs(md, stat, errmsg, filters, compressors)
        end if
        if (stat /= ZARR_OK) return

        if (present(dimension_names)) then
            if (size(dimension_names) /= r) then
                call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'dimension_names must have one name per dimension')
                return
            end if
            allocate(md%dimension_names(r))
            do i = 1, r
                if (len_trim(dimension_names(i)) > 0) md%dimension_names(r + 1 - i)%name = trim(dimension_names(i))
            end do
        end if
        stat = ZARR_OK
    end subroutine new_array_metadata

    !> A fill value given as a Fortran value, as native bytes of data type
    !> `dt` (going through the JSON forms, so the rules are the metadata's).
    subroutine fill_from_value(value, dt, zarr_format, fill, stat, errmsg)
        class(*), intent(in) :: value  !! the fill value
        type(zarr_dtype), intent(in) :: dt  !! the data type
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3
        integer(int8), allocatable, intent(out) :: fill(:)  !! one element in native byte order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: p, part
        character(len=:), allocatable :: msg
        integer(int32), allocatable :: cp(:)

        select type (value)
        type is (character(len=*))
            ! text and bytes: set directly (in JSON, bytes are base64)
            stat = ZARR_OK
            select case (dt%kind)
            case (ZARR_KIND_STRING, ZARR_KIND_UTF32)
                call zarr_utf8_to_utf32(value, cp, stat)
                if (stat /= ZARR_OK) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'fill_value is not valid UTF-8')
                else if (dt%kind == ZARR_KIND_STRING) then
                    fill = transfer(value, [0_int8], len(value))
                else if (4 * size(cp) > dt%item_size) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'fill_value is longer than ' // dt%name())
                else
                    allocate(fill(dt%item_size), source=0_int8)
                    if (size(cp) > 0) fill(1:4 * size(cp)) = transfer(cp, [0_int8])
                end if
            case (ZARR_KIND_VLEN_BYTES)
                fill = transfer(value, [0_int8], len(value))
            case (ZARR_KIND_BYTES, ZARR_KIND_RAW)
                if (len(value) > dt%item_size) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'fill_value is longer than ' // dt%name())
                else
                    allocate(fill(dt%item_size), source=0_int8)
                    if (len(value) > 0) fill(1:len(value)) = transfer(value, [0_int8], len(value))
                end if
            case default
                call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'a character fill_value for ' // dt%name())
            end select
            return
        end select

        call zarr_json_init(json)
        nullify(p)
        select type (value)
        type is (integer(int8));  call json%create_integer(p, int(value, json_IK), '')
        type is (integer(int16)); call json%create_integer(p, int(value, json_IK), '')
        type is (integer(int32)); call json%create_integer(p, int(value, json_IK), '')
        type is (integer(int64)); call json%create_integer(p, int(value, json_IK), '')
        type is (real(real32));   call create_json_real(json, p, real(value, real64), '')
        type is (real(real64));   call create_json_real(json, p, value, '')
        type is (logical);        call json%create_logical(p, logical(value, json_LK), '')
        type is (complex(real32))
            call json%create_array(p, '')
            call create_json_real(json, part, real(value%re, real64), '')
            call json%add(p, part)
            call create_json_real(json, part, real(value%im, real64), '')
            call json%add(p, part)
        type is (complex(real64))
            call json%create_array(p, '')
            call create_json_real(json, part, value%re, '')
            call json%add(p, part)
            call create_json_real(json, part, value%im, '')
            call json%add(p, part)
        class default
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, &
                'fill_value must be an integer, real, complex, logical or character scalar')
            return
        end select
        call zarr_fill_from_json(json, p, dt, zarr_format, fill, stat, msg)
        call json%destroy(p)
        if (stat /= ZARR_OK) then
            if (stat == ZARR_ERR_METADATA) stat = ZARR_ERR_TYPE
            if (present(errmsg)) errmsg = msg
        end if
    end subroutine fill_from_value

    !> Create an array node at `path` of `store` with metadata `md`.
    subroutine init_array(store, path, md, a, stat, errmsg, overwrite)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: path  !! path of the array in the store
        type(zarr_metadata), intent(in) :: md  !! its metadata
        class(zarr_array_core), intent(out) :: a  !! the new array
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        if (md%node_type /= ZARR_NODE_ARRAY) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'the metadata is not an array''s')
            return
        end if
        ! Arrays whose chunks could not be written are not created.
        call zarr_pipeline_from_metadata(md, a%pipeline, stat, errmsg)
        if (stat /= ZARR_OK) return
        call a%pipeline%get_sharding(a%shard)
        call clear_path(store, path, overwrite, stat, errmsg)
        if (stat /= ZARR_OK) return
        allocate(a%store, source=store)
        a%node_path = path
        a%md = md
        call write_metadata(a, stat, errmsg)
    end subroutine init_array

    ! =========================================================================
    ! groups
    ! =========================================================================

    !> Open the group at `name` below this group.
    subroutine group_open_group(self, name, group, stat, errmsg)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        type(zarr_group), intent(out) :: group  !! the group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: clean
        integer :: i
        call check_name(name, clean, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (allocated(self%consolidated)) then
            i = consolidated_find(self, clean)
            if (i > 0) then
                call open_consolidated(self, i, ZARR_NODE_GROUP, group, stat, errmsg)
                return
            end if
        end if
        call open_node(self%store, zarr_key_join(self%path(), clean), ZARR_NODE_GROUP, group, stat, errmsg)
    end subroutine group_open_group

    !> Open the array at `name` below this group.
    subroutine group_open_array(self, name, array, stat, errmsg)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        class(zarr_array_core), intent(out) :: array  !! the array
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: clean
        integer :: i
        call check_name(name, clean, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (allocated(self%consolidated)) then
            i = consolidated_find(self, clean)
            if (i > 0) then
                call open_consolidated(self, i, ZARR_NODE_ARRAY, array, stat, errmsg)
                return
            end if
        end if
        call open_node(self%store, zarr_key_join(self%path(), clean), ZARR_NODE_ARRAY, array, stat, errmsg)
    end subroutine group_open_array

    !> `overwrite` replaces whatever is at that path (default: an error if
    !> there is a node).
    subroutine group_create_group(self, name, group, stat, errmsg, overwrite)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        type(zarr_group), intent(out) :: group  !! the group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        character(len=:), allocatable :: clean, path
        call check_name(name, clean, stat, errmsg)
        if (stat /= ZARR_OK) return
        path = zarr_key_join(self%path(), clean)
        call make_parents(self%store, self%path(), clean, self%md%zarr_format, stat, errmsg)
        if (stat /= ZARR_OK) return
        call clear_path(self%store, path, overwrite, stat, errmsg)
        if (stat /= ZARR_OK) return
        call init_group(self%store, path, self%md%zarr_format, group, stat, errmsg)
    end subroutine group_create_group

    !> Create an array from complete metadata.
    subroutine group_create_array_md(self, name, array, metadata, stat, errmsg, overwrite)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        class(zarr_array_core), intent(out) :: array  !! the array
        type(zarr_metadata), intent(in) :: metadata  !! complete metadata of the new array (Zarr order)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        character(len=:), allocatable :: clean
        call check_name(name, clean, stat, errmsg)
        if (stat /= ZARR_OK) return
        call make_parents(self%store, self%path(), clean, metadata%zarr_format, stat, errmsg)
        if (stat /= ZARR_OK) return
        call init_array(self%store, zarr_key_join(self%path(), clean), metadata, array, stat, errmsg, overwrite)
    end subroutine group_create_array_md

    !> Create an array from a data type, shape and chunk shape.
    subroutine group_create_array_i64(self, name, array, data_type, shape, chunks, stat, errmsg, &
                                      fill_value, dimension_names, overwrite, filters, compressors, shards)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        class(zarr_array_core), intent(out) :: array  !! the array
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int64), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int64), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex, logical or character scalar (default zero, or empty)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters, such as `[zarr_transpose(...)]` (default: none)
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors (default: `[zarr_zstd()]`)
        integer(int64), intent(in), optional :: shards(:)  !! shard shape in Fortran order, a multiple of `chunks` (default: not sharded)
        type(zarr_metadata) :: md
        call new_array_metadata(self%md%zarr_format, data_type, shape, chunks, md, stat, errmsg, &
                                fill_value, dimension_names, &
                                filters=filters, compressors=compressors, shards=shards)
        if (stat /= ZARR_OK) return
        call group_create_array_md(self, name, array, md, stat, errmsg, overwrite)
    end subroutine group_create_array_i64

    !> Create an array from a data type, shape and chunk shape.
    subroutine group_create_array_i32(self, name, array, data_type, shape, chunks, stat, errmsg, &
                                      fill_value, dimension_names, overwrite, filters, compressors, shards)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        class(zarr_array_core), intent(out) :: array  !! the array
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int32), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int32), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex, logical or character scalar (default zero, or empty)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters, such as `[zarr_transpose(...)]` (default: none)
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors (default: `[zarr_zstd()]`)
        integer(int32), intent(in), optional :: shards(:)  !! shard shape in Fortran order, a multiple of `chunks` (default: not sharded)
        if (present(shards)) then
            call group_create_array_i64(self, name, array, data_type, int(shape, int64), int(chunks, int64), &
                                        stat, errmsg, fill_value, dimension_names, overwrite, filters, compressors, &
                                        int(shards, int64))
        else
            call group_create_array_i64(self, name, array, data_type, int(shape, int64), int(chunks, int64), &
                                        stat, errmsg, fill_value, dimension_names, overwrite, filters, compressors)
        end if
    end subroutine group_create_array_i32

    !> Names of the arrays and groups in this group, sorted; with
    !> `node_types`, whether each is `ZARR_NODE_ARRAY` or `ZARR_NODE_GROUP`.
    !> Directories without Zarr metadata are left out.
    subroutine group_members(self, names, stat, errmsg, node_types)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=:), allocatable, intent(out) :: names(:)  !! names, padded with blanks to the longest
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer, allocatable, intent(out), optional :: node_types(:)  !! `ZARR_NODE_ARRAY` or `ZARR_NODE_GROUP` for each name
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        type(zarr_metadata) :: md
        integer, allocatable :: types(:)
        integer :: i, n, lstat, width

        if (allocated(self%consolidated)) then
            ! direct children in the consolidated metadata, sorted
            allocate(prefixes(0))
            do i = 1, size(self%consolidated)
                if (index(self%consolidated(i)%path, '/') == 0 .and. self%consolidated(i)%stat == ZARR_OK) &
                    prefixes = [prefixes, zarr_string(self%consolidated(i)%path)]
            end do
            call zarr_sort_strings(prefixes)
            allocate(types(size(prefixes)))
            width = 0
            do i = 1, size(prefixes)
                types(i) = self%consolidated(consolidated_find(self, prefixes(i)%s))%md%node_type
                width = max(width, len(prefixes(i)%s))
            end do
            stat = ZARR_OK
        else
            call self%store%list_dir(self%path(), keys, prefixes, stat, errmsg)
            if (stat /= ZARR_OK) return
            allocate(types(size(prefixes)), source=0)
            width = 0
            do i = 1, size(prefixes)
                call load_node(self%store, zarr_key_join(self%path(), prefixes(i)%s), md, lstat)
                if (lstat /= ZARR_OK) cycle
                types(i) = md%node_type
                width = max(width, len(prefixes(i)%s))
            end do
        end if
        allocate(character(len=width) :: names(count(types /= 0)))  !! names, padded with blanks to the longest
        n = 0
        do i = 1, size(prefixes)
            if (types(i) == 0) cycle
            n = n + 1
            names(n) = prefixes(i)%s
        end do
        if (present(node_types)) node_types = pack(types, types /= 0)
    end subroutine group_members

    !> True if the group uses consolidated metadata.
    logical function group_is_consolidated(self)
        class(zarr_group), intent(in) :: self  !! the group
        group_is_consolidated = allocated(self%consolidated)
    end function group_is_consolidated

    !> Delete the node at `name` below this group, with everything below
    !> it. The consolidated metadata in the store is not changed (call
    !> `consolidate_metadata` again).
    subroutine group_delete(self, name, stat, errmsg)
        class(zarr_group), intent(inout) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        character(len=:), allocatable :: clean, path
        integer :: lstat

        call check_name(name, clean, stat, errmsg)
        if (stat /= ZARR_OK) return
        path = zarr_key_join(self%path(), clean)
        if (.not. node_exists(self%store, path)) then
            ! a v2 implicit group is a directory with nodes below it
            call self%store%list_dir(path, keys, prefixes, lstat)
            if (lstat /= ZARR_OK .or. size(prefixes) == 0) then
                call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no Zarr array or group at ' // &
                    self%store%describe(path))
                return
            end if
        end if
        if (allocated(self%consolidated)) deallocate(self%consolidated)
        call self%store%delete_prefix(path, stat, errmsg)
    end subroutine group_delete

    !> Gather the metadata of every node below `rel` (relative to `base`)
    !> in Zarr format `zarr_format`, from the store.
    recursive subroutine collect_nodes(store, base, rel, zarr_format, list, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: base  !! path of the group being consolidated
        character(len=*), intent(in) :: rel  !! path below it to look under (`''` for the group itself)
        integer, intent(in) :: zarr_format  !! format of the nodes to keep
        type(consolidated_entry), allocatable, intent(inout) :: list(:)  !! the nodes found so far
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        type(consolidated_entry) :: e
        integer :: i, lstat

        call store%list_dir(zarr_key_join(base, rel), keys, prefixes, stat, errmsg)
        if (stat /= ZARR_OK) return
        do i = 1, size(prefixes)
            e%path = zarr_key_join(rel, prefixes(i)%s)
            call load_node(store, zarr_key_join(base, e%path), e%md, lstat)
            if (lstat /= ZARR_OK) cycle
            if (e%md%zarr_format /= zarr_format) cycle
            list = [list, e]
            if (e%md%node_type == ZARR_NODE_GROUP) then
                call collect_nodes(store, base, e%path, zarr_format, list, stat, errmsg)
                if (stat /= ZARR_OK) return
            end if
        end do
    end subroutine collect_nodes

    !> Write consolidated metadata for this group, as zarr-python does: in
    !> v3, a `consolidated_metadata` member of its `zarr.json` holding the
    !> `zarr.json` of every node below it by path (groups among them with
    !> empty consolidated metadata of their own); in v2, `.zmetadata` with
    !> the `.zgroup`/`.zarray` and `.zattrs` of the group and every node
    !> below it. The group then uses it.
    subroutine group_consolidate_metadata(self, stat, errmsg)
        class(zarr_group), intent(inout) :: self  !! the group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=*), parameter :: EMPTY = '{"kind": "inline", "must_understand": false, "metadata": {}}'
        type(consolidated_entry), allocatable :: list(:)
        type(json_core) :: json
        type(json_value), pointer :: root, meta, p
        character(len=:), allocatable :: text, attrs
        integer :: i

        allocate(list(0))
        call collect_nodes(self%store, self%path(), '', self%md%zarr_format, list, stat, errmsg)
        if (stat /= ZARR_OK) return
        call zarr_json_init(json)
        call json%create_object(root, '')
        call json%create_object(meta, 'metadata')
        if (self%md%zarr_format == 3) then
            call json%add(root, 'kind', 'inline')
            call json%add(root, 'must_understand', .false.)
            call json%add(root, meta)
            do i = 1, size(list)
                if (list(i)%md%node_type == ZARR_NODE_GROUP) then
                    call set_extension(list(i)%md, 'consolidated_metadata', EMPTY, stat, errmsg)
                    if (stat /= ZARR_OK) exit
                end if
                call zarr_write_v3(list(i)%md, text, stat, errmsg)
                if (stat /= ZARR_OK) exit
                call add_text(list(i)%path, text)
            end do
        else
            call json%add(root, meta)
            call json%add(root, 'zarr_consolidated_format', 1_json_IK)
            call zarr_write_v2(self%md, text, attrs, stat, errmsg)
            if (stat == ZARR_OK) then
                call add_text('.zgroup', text)
                call add_text('.zattrs', attrs)
            end if
            do i = 1, size(list)
                if (stat /= ZARR_OK) exit
                call zarr_write_v2(list(i)%md, text, attrs, stat, errmsg)
                if (stat /= ZARR_OK) exit
                call add_text(list(i)%path // trim(merge('/.zarray', '/.zgroup', &
                              list(i)%md%node_type == ZARR_NODE_ARRAY)), text)
                call add_text(list(i)%path // '/.zattrs', attrs)
            end do
        end if
        if (stat == ZARR_OK) then
            call json%serialize(root, text)
            call zarr_json_check(json, 'consolidated metadata', stat, errmsg)
        end if
        call json%destroy(root)
        if (stat /= ZARR_OK) return

        if (self%md%zarr_format == 3) then
            call set_extension(self%md, 'consolidated_metadata', text, stat, errmsg)
            if (stat /= ZARR_OK) return
            call write_metadata(self, stat, errmsg)
        else
            call self%store%set(zarr_key_join(self%path(), '.zmetadata'), zarr_text_to_bytes(text), stat, errmsg)
        end if
        if (stat /= ZARR_OK) return
        call move_alloc(list, self%consolidated)

    contains

        !> Add the JSON in `text` to the metadata as member `name`.
        subroutine add_text(name, text)
            character(len=*), intent(in) :: name  !! member name
            character(len=*), intent(in) :: text  !! a JSON value
            call json%deserialize(p, text)
            call json%rename(p, name)
            call json%add(meta, p)
        end subroutine add_text

    end subroutine group_consolidate_metadata

    !> Set member `name` of the metadata's kept extension members to the
    !> JSON value `text`, replacing it if present.
    subroutine set_extension(md, name, text, stat, errmsg)
        type(zarr_metadata), intent(inout) :: md  !! the metadata
        character(len=*), intent(in) :: name  !! member name
        character(len=*), intent(in) :: text  !! its JSON value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(json_core) :: json
        type(json_value), pointer :: root, p
        logical :: found
        call zarr_json_init(json)
        if (allocated(md%extensions)) then
            call json%deserialize(root, md%extensions)
        else
            call json%create_object(root, '')
        end if
        call json%get(root, name, p, found)
        if (found) call json%remove(p)
        call json%deserialize(p, text)
        call json%rename(p, name)
        call json%add(root, p)
        call json%serialize(root, md%extensions)
        call zarr_json_check(json, 'metadata extensions', stat, errmsg)
        call json%destroy(root)
    end subroutine set_extension

    !> Consolidate the metadata of the store at the top of `store`.
    subroutine consolidate_store(store, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_group) :: g
        call open_node(store, '', ZARR_NODE_GROUP, g, stat, errmsg)
        if (stat /= ZARR_OK) return
        call g%consolidate_metadata(stat, errmsg)
    end subroutine consolidate_store

    !> Consolidate the metadata of the store in directory `path`.
    subroutine consolidate_path(path, stat, errmsg)
        character(len=*), intent(in) :: path  !! directory of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call consolidate_store(zarr_directory_store(path), stat, errmsg)
    end subroutine consolidate_path

    ! =========================================================================
    ! opening and creating at a path or in a store
    ! =========================================================================

    !> Open the group at the top of a store.
    subroutine open_group_store(store, group, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        type(zarr_group), intent(out) :: group  !! the group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call open_node(store, '', ZARR_NODE_GROUP, group, stat, errmsg)
    end subroutine open_group_store

    !> Open the group in directory `path`.
    subroutine open_group_path(path, group, stat, errmsg)
        character(len=*), intent(in) :: path  !! directory of the store
        type(zarr_group), intent(out) :: group  !! the group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call open_group_store(zarr_directory_store(path), group, stat, errmsg)
    end subroutine open_group_path

    !> Open the array at the top of a store.
    subroutine open_array_store(store, array, stat, errmsg)
        class(zarr_store), intent(in) :: store  !! the store
        class(zarr_array_core), intent(out) :: array  !! the array
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call open_node(store, '', ZARR_NODE_ARRAY, array, stat, errmsg)
    end subroutine open_array_store

    !> Open the array in directory `path`.
    subroutine open_array_path(path, array, stat, errmsg)
        character(len=*), intent(in) :: path  !! directory of the store
        class(zarr_array_core), intent(out) :: array  !! the array
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call open_array_store(zarr_directory_store(path), array, stat, errmsg)
    end subroutine open_array_path

    !> `zarr_format` is 3 (the default) or 2. `overwrite` deletes whatever
    !> the store holds first (default: an error if there is a node).
    subroutine create_group_store(store, group, stat, errmsg, zarr_format, overwrite)
        class(zarr_store), intent(in) :: store  !! the store
        type(zarr_group), intent(out) :: group  !! the new group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        integer :: fmt
        fmt = 3
        if (present(zarr_format)) fmt = zarr_format
        if (fmt /= 2 .and. fmt /= 3) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'zarr_format must be 2 or 3')
            return
        end if
        call clear_path(store, '', overwrite, stat, errmsg)
        if (stat /= ZARR_OK) return
        call init_group(store, '', fmt, group, stat, errmsg)
    end subroutine create_group_store

    !> Create a group in directory `path`.
    subroutine create_group_path(path, group, stat, errmsg, zarr_format, overwrite)
        character(len=*), intent(in) :: path  !! directory of the store
        type(zarr_group), intent(out) :: group  !! the new group
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        call create_group_store(zarr_directory_store(path), group, stat, errmsg, zarr_format, overwrite)
    end subroutine create_group_path

    !> Create an array at the top of a store from complete metadata.
    subroutine create_array_store_md(store, array, metadata, stat, errmsg, overwrite)
        class(zarr_store), intent(in) :: store  !! the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        type(zarr_metadata), intent(in) :: metadata  !! complete metadata of the new array (Zarr order)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        call init_array(store, '', metadata, array, stat, errmsg, overwrite)
    end subroutine create_array_store_md

    !> Create an array in directory `path` from complete metadata.
    subroutine create_array_path_md(path, array, metadata, stat, errmsg, overwrite)
        character(len=*), intent(in) :: path  !! directory of the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        type(zarr_metadata), intent(in) :: metadata  !! complete metadata of the new array (Zarr order)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        call init_array(zarr_directory_store(path), '', metadata, array, stat, errmsg, overwrite)
    end subroutine create_array_path_md

    !> Create an array of data type `data_type` (a v3 name such as `float64`;
    !> it is also used for v2), with `shape` and `chunks` in Fortran order.
    !> The fill value defaults to zero (false for `bool`); dimension names
    !> are in Fortran order, blank for none.
    !>
    !> Codecs: `filters` are v3 array→array codecs (`zarr_transpose`) or v2
    !> numcodecs filters (`zarr_delta`); `compressors` are bytes→bytes codecs
    !> (`zarr_zstd`, `zarr_gzip`, `zarr_blosc`, `zarr_crc32c`, and for v2
    !> `zarr_zlib` and `zarr_lz4`; at most one in v2). Without `compressors`,
    !> chunks are compressed with `zstd` at its default level, as zarr-python
    !> does; `compressors=zarr_no_codecs()` stores them uncompressed. v3
    !> arrays store elements little-endian (the `bytes` codec).
    subroutine create_array_store_i64(store, array, data_type, shape, chunks, stat, errmsg, &
                                      fill_value, dimension_names, zarr_format, overwrite, filters, compressors, shards)
        class(zarr_store), intent(in) :: store  !! the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int64), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int64), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex, logical or character scalar (default zero, or empty)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters, such as `[zarr_transpose(...)]` (default: none)
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors (default: `[zarr_zstd()]`)
        integer(int64), intent(in), optional :: shards(:)  !! shard shape in Fortran order, a multiple of `chunks` (default: not sharded)
        type(zarr_metadata) :: md
        integer :: fmt
        fmt = 3
        if (present(zarr_format)) fmt = zarr_format
        call new_array_metadata(fmt, data_type, shape, chunks, md, stat, errmsg, fill_value, dimension_names, &
                                filters=filters, compressors=compressors, shards=shards)
        if (stat /= ZARR_OK) return
        call init_array(store, '', md, array, stat, errmsg, overwrite)
    end subroutine create_array_store_i64

    !> As `create_array_store_i64`, with default-integer shapes.
    subroutine create_array_store_i32(store, array, data_type, shape, chunks, stat, errmsg, &
                                      fill_value, dimension_names, zarr_format, overwrite, filters, compressors, shards)
        class(zarr_store), intent(in) :: store  !! the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int32), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int32), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex, logical or character scalar (default zero, or empty)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters, such as `[zarr_transpose(...)]` (default: none)
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors (default: `[zarr_zstd()]`)
        integer(int32), intent(in), optional :: shards(:)  !! shard shape in Fortran order, a multiple of `chunks` (default: not sharded)
        if (present(shards)) then
            call create_array_store_i64(store, array, data_type, int(shape, int64), int(chunks, int64), stat, &
                                        errmsg, fill_value, dimension_names, zarr_format, overwrite, filters, &
                                        compressors, int(shards, int64))
        else
            call create_array_store_i64(store, array, data_type, int(shape, int64), int(chunks, int64), stat, &
                                        errmsg, fill_value, dimension_names, zarr_format, overwrite, filters, &
                                        compressors)
        end if
    end subroutine create_array_store_i32

    !> Create an array in directory `path` (see `create_array_store_i64`).
    subroutine create_array_path_i64(path, array, data_type, shape, chunks, stat, errmsg, &
                                     fill_value, dimension_names, zarr_format, overwrite, filters, compressors, shards)
        character(len=*), intent(in) :: path  !! directory of the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int64), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int64), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex, logical or character scalar (default zero, or empty)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters, such as `[zarr_transpose(...)]` (default: none)
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors (default: `[zarr_zstd()]`)
        integer(int64), intent(in), optional :: shards(:)  !! shard shape in Fortran order, a multiple of `chunks` (default: not sharded)
        call create_array_store_i64(zarr_directory_store(path), array, data_type, shape, chunks, stat, &
                                    errmsg, fill_value, dimension_names, zarr_format, overwrite, filters, compressors, shards)
    end subroutine create_array_path_i64

    !> Create an array in directory `path` (see `create_array_store_i64`).
    subroutine create_array_path_i32(path, array, data_type, shape, chunks, stat, errmsg, &
                                     fill_value, dimension_names, zarr_format, overwrite, filters, compressors, shards)
        character(len=*), intent(in) :: path  !! directory of the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int32), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int32), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex, logical or character scalar (default zero, or empty)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        type(zarr_codec_spec), intent(in), optional :: filters(:)  !! filters, such as `[zarr_transpose(...)]` (default: none)
        type(zarr_codec_spec), intent(in), optional :: compressors(:)  !! compressors (default: `[zarr_zstd()]`)
        integer(int32), intent(in), optional :: shards(:)  !! shard shape in Fortran order, a multiple of `chunks` (default: not sharded)
        call create_array_store_i32(zarr_directory_store(path), array, data_type, shape, chunks, stat, &
                                    errmsg, fill_value, dimension_names, zarr_format, overwrite, filters, &
                                    compressors, shards)
    end subroutine create_array_path_i32

    ! =========================================================================

end module zarr_nodes
