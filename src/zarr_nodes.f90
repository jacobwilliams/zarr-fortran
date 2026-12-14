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
    use zarr_json
    use zarr_meta
    use zarr_chunk_grid
    use zarr_layout
    use zarr_store_base
    use zarr_store_directory
    implicit none
    private

    public :: zarr_open_group, zarr_create_group, zarr_open_array, zarr_create_array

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
        integer :: chunk_endian = ZARR_ENDIAN_NONE   !! byte order of the stored elements
        logical :: order_f = .false.                 !! v2 chunks stored in Fortran order
        character(len=:), allocatable :: unsupported !! why the chunks cannot be read, if they cannot
    contains
        !> Shape, in Fortran order.
        procedure :: shape => array_shape
        !> Chunk shape, in Fortran order.
        procedure :: chunks => array_chunks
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
    end type zarr_array_core

    !> A group.
    type, extends(zarr_node), public :: zarr_group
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
    end type zarr_group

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
        end select
    end subroutine open_node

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
        logical(json_LK) :: found
        nullify(p)
        call attrs_parse(self, json, root, stat, errmsg)
        if (stat /= ZARR_OK) return
        call json%get_child(root, name, p, found)
        if (.not. found) then
            nullify(p)
            call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no attribute "' // name // '"')
        end if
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
        logical(json_LK) :: found
        call json%info(p, name=name)
        call json%get_child(root, name, old, found)
        if (found) then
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
        character(kind=json_CK, len=:), allocatable :: s
        call attr_find(self, name, json, root, p, stat, errmsg)
        if (stat == ZARR_OK) then
            if (zarr_json_type(json, p) == json_string) then
                call json%get(p, s)
                value = s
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

    !> Chunk shape, in Fortran order.
    function array_chunks(self) result(s)
        class(zarr_array_core), intent(in) :: self  !! the array
        integer(int64), allocatable :: s(:)
        s = reversed(self%md%chunks)
    end function array_chunks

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
        names = ''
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

    !> Work out how chunks are stored from the metadata. Arrays whose chunks
    !> need codecs other than `bytes` (v3) or a compressor or filters (v2)
    !> still open, but reading and writing them is refused.
    subroutine configure(a)
        class(zarr_array_core), intent(inout) :: a  !! the array
        character(len=:), allocatable :: endian
        integer :: i

        if (allocated(a%unsupported)) deallocate(a%unsupported)
        a%order_f = .false.
        a%chunk_endian = ZARR_ENDIAN_NONE
        if (a%md%zarr_format == 3) then
            do i = 1, size(a%md%codecs)
                if (a%md%codecs(i)%name /= 'bytes') then
                    a%unsupported = 'codec "' // a%md%codecs(i)%name // '" is not supported yet'
                    return
                end if
            end do
            if (size(a%md%codecs) /= 1) then
                a%unsupported = 'more than one bytes codec'
                return
            end if
            if (allocated(a%md%codecs(1)%configuration)) &
                endian = json_member_string(a%md%codecs(1)%configuration, 'endian')
            if (allocated(endian)) then
                select case (endian)
                case ('little'); a%chunk_endian = ZARR_ENDIAN_LITTLE
                case ('big');    a%chunk_endian = ZARR_ENDIAN_BIG
                case default
                    a%unsupported = 'bytes codec with endian "' // endian // '"'
                end select
            else if (a%md%dtype%component_size() > 1) then
                a%unsupported = 'bytes codec without "endian" for a multi-byte data type'
            end if
        else
            if (allocated(a%md%compressor)) then
                a%unsupported = 'compressor "' // a%md%compressor%name // '" is not supported yet'
            else if (allocated(a%md%filters)) then
                if (size(a%md%filters) > 0) &
                    a%unsupported = 'filter "' // a%md%filters(1)%name // '" is not supported yet'
            end if
            a%chunk_endian = a%md%dtype%endian
            a%order_f = a%md%order == 'F' .and. size(a%md%shape) > 1
        end if
    end subroutine configure

    !> String member `name` of the JSON object in `text`; unallocated if
    !> there is none.
    function json_member_string(text, name) result(s)
        character(len=*), intent(in) :: text  !! a JSON object as text
        character(len=*), intent(in) :: name  !! member name
        character(len=:), allocatable :: s
        type(json_core) :: json
        type(json_value), pointer :: root, p
        character(kind=json_CK, len=:), allocatable :: v
        logical(json_LK) :: found
        integer :: stat
        call zarr_json_init(json)
        call json%deserialize(root, text)
        call zarr_json_check(json, 'codec configuration', stat)
        if (stat == ZARR_OK) then
            call json%get_child(root, name, p, found)
            if (found) then
                if (zarr_json_type(json, p) == json_string) then
                    call json%get(p, v)
                    s = v
                end if
            end if
        end if
        call json%destroy(root)
    end function json_member_string

    !> Store key of the chunk at grid position `coords`.
    function chunk_key(a, coords) result(key)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: coords(:)  !! chunk position in the grid (Zarr order)
        character(len=:), allocatable :: key
        key = zarr_key_join(a%path(), zarr_chunk_key(coords, a%md%key_encoding, a%md%separator))
    end function chunk_key

    !> A whole chunk of fill values (zeros for v2's null).
    function fill_chunk(a) result(chunk)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int8), allocatable :: chunk(:)
        if (allocated(a%md%fill_value)) then
            chunk = zarr_repeat(a%md%fill_value, product(a%md%chunks))
        else
            chunk = zarr_repeat(spread(0_int8, 1, a%md%dtype%item_size), product(a%md%chunks))
        end if
    end function fill_chunk

    !> True if stored elements are in the other byte order than the host's.
    logical function needs_swap(a)
        class(zarr_array_core), intent(in) :: a  !! the array
        needs_swap = a%md%dtype%component_size() > 1 .and. &
            ((a%chunk_endian == ZARR_ENDIAN_BIG .and. ZARR_LITTLE_ENDIAN_HOST) .or. &
             (a%chunk_endian == ZARR_ENDIAN_LITTLE .and. .not. ZARR_LITTLE_ENDIAN_HOST))
    end function needs_swap

    !> The decoded chunk at `coords`: native byte order, C order over the
    !> chunk shape. A missing chunk is all fill values.
    subroutine load_chunk(a, coords, chunk, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: coords(:)  !! chunk position in the grid (Zarr order)
        integer(int8), allocatable, intent(out) :: chunk(:)  !! the decoded chunk
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: raw(:)
        character(len=:), allocatable :: key, msg
        integer(int64) :: n
        integer :: r, i

        key = chunk_key(a, coords)
        call a%store%get(key, raw, stat, msg)
        if (stat == ZARR_ERR_NOT_FOUND) then
            chunk = fill_chunk(a)
            stat = ZARR_OK
            return
        else if (stat /= ZARR_OK) then
            if (present(errmsg)) errmsg = msg
            return
        end if
        n = product(a%md%chunks) * a%md%dtype%item_size
        if (size(raw, kind=int64) /= n) then
            call zarr_fail(stat, errmsg, ZARR_ERR_CORRUPT, 'chunk ' // a%store%describe(key) // ' has ' // &
                itoa(size(raw, kind=int64)) // ' bytes instead of ' // itoa(n))
            return
        end if
        if (needs_swap(a)) call zarr_byteswap(raw, a%md%dtype%component_size())
        if (a%order_f) then
            r = size(a%md%chunks)
            allocate(chunk(n))
            call zarr_permute(raw, reversed(a%md%chunks), [(i, i = r, 1, -1)], a%md%dtype%item_size, chunk)
        else
            call move_alloc(raw, chunk)
        end if
    end subroutine load_chunk

    !> Encode and store a chunk (native byte order, C order), or delete it if
    !> it is all fill values and empty chunks are not written.
    subroutine store_chunk(a, coords, chunk, fill, stat, errmsg)
        class(zarr_array_core), intent(in) :: a  !! the array
        integer(int64), intent(in) :: coords(:)  !! chunk position in the grid (Zarr order)
        integer(int8), intent(inout) :: chunk(:)  !! the chunk, decoded (its bytes may be reordered)
        integer(int8), intent(in) :: fill(:)  !! a whole chunk of fill values
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: encoded(:)
        character(len=:), allocatable :: key
        integer :: r, i

        key = chunk_key(a, coords)
        if (.not. a%write_empty .and. allocated(a%md%fill_value)) then
            if (all(chunk == fill)) then
                call a%store%delete(key, stat, errmsg)
                return
            end if
        end if
        if (a%order_f) then
            r = size(a%md%chunks)
            allocate(encoded(size(chunk)))
            call zarr_permute(chunk, a%md%chunks, [(i, i = r, 1, -1)], a%md%dtype%item_size, encoded)
        else
            encoded = chunk
        end if
        if (needs_swap(a)) call zarr_byteswap(encoded, a%md%dtype%component_size())
        call a%store%set(key, encoded, stat, errmsg)
    end subroutine store_chunk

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
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'buffer has ' // itoa(nbytes) // &
                ' bytes, the selection ' // itoa(product(count) * a%md%dtype%item_size))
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
        type(zarr_chunk_iterator) :: it
        type(zarr_chunk_overlap) :: ov
        integer(int8), allocatable :: chunk(:)

        call check_request(self, start, count, size(buffer, kind=int64), stat, errmsg)
        if (stat /= ZARR_OK) return
        call it%init(self%md%shape, self%md%chunks, start, count)
        do while (it%next(ov))
            call load_chunk(self, ov%coords, chunk, stat, errmsg)
            if (stat /= ZARR_OK) return
            call zarr_copy_box(chunk, self%md%chunks, ov%chunk_start, buffer, count, ov%sel_start, &
                               ov%count, self%md%dtype%item_size)
        end do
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
        type(zarr_chunk_iterator) :: it
        type(zarr_chunk_overlap) :: ov
        integer(int8), allocatable :: chunk(:), fill(:)

        call check_request(self, start, count, size(buffer, kind=int64), stat, errmsg)
        if (stat /= ZARR_OK) return
        fill = fill_chunk(self)
        call it%init(self%md%shape, self%md%chunks, start, count)
        do while (it%next(ov))
            if (ov%covers_chunk) then
                chunk = fill
            else
                call load_chunk(self, ov%coords, chunk, stat, errmsg)
                if (stat /= ZARR_OK) return
            end if
            call zarr_copy_box(buffer, count, ov%sel_start, chunk, self%md%chunks, ov%chunk_start, &
                               ov%count, self%md%dtype%item_size)
            call store_chunk(self, ov%coords, chunk, fill, stat, errmsg)
            if (stat /= ZARR_OK) return
        end do
    end subroutine array_write_bytes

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
    subroutine array_typed_selection(self, kind, item_size, fortran_type, xshape, start0, count0, &
                                     stat, errmsg, start, count)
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
        integer :: r
        logical :: ok

        associate (dt => self%md%dtype)
            ok = dt%item_size == item_size .and. &
                 (dt%kind == kind .or. (kind == ZARR_KIND_INT .and. dt%kind == ZARR_KIND_UINT))
            if (.not. ok) then
                call zarr_fail(stat, errmsg, ZARR_ERR_TYPE, 'the array holds ' // dt%name() // &
                    ', which does not match ' // fortran_type)
                return
            end if
        end associate
        r = size(self%md%shape)
        if (present(start)) then
            if (size(start) /= r) then
                call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'start has ' // itoa(size(start, kind=int64)) // &
                    ' values for an array of rank ' // itoa(int(r, int64)))
                return
            end if
            start0 = reversed(start) - 1
        else
            allocate(start0(r), source=0_int64)
        end if
        if (present(count)) then
            if (size(count) /= r) then
                call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'count has ' // itoa(size(count, kind=int64)) // &
                    ' values for an array of rank ' // itoa(int(r, int64)))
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
        if (product(count0) /= product(xshape)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'the Fortran array has ' // itoa(product(xshape)) // &
                ' elements, the selection ' // itoa(product(count0)))
        end if
    end subroutine array_typed_selection

    !> Metadata for a new array, from the arguments of `create_array` (shape,
    !> chunks and dimension names in Fortran order).
    subroutine new_array_metadata(zarr_format, data_type, shape, chunks, md, stat, errmsg, &
                                  fill_value, dimension_names)
        integer, intent(in) :: zarr_format  !! Zarr format: 2 or 3
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int64), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int64), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        type(zarr_metadata), intent(out) :: md  !! the new metadata
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex or logical scalar (default zero)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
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
        if (md%dtype%item_size > 1) md%dtype%endian = ZARR_ENDIAN_LITTLE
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
        else
            allocate(md%fill_value(md%dtype%item_size), source=0_int8)
        end if

        if (zarr_format == 3) then
            md%key_encoding = ZARR_KEY_DEFAULT
            md%separator = '/'
            allocate(md%codecs(1))
            md%codecs(1)%name = 'bytes'
            if (md%dtype%component_size() > 1) md%codecs(1)%configuration = '{"endian": "little"}'
        else
            md%key_encoding = ZARR_KEY_V2
            md%separator = '.'
            md%order = 'C'
        end if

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
                'fill_value must be an integer, real, complex or logical scalar')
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
        call clear_path(store, path, overwrite, stat, errmsg)
        if (stat /= ZARR_OK) return
        allocate(a%store, source=store)
        a%node_path = path
        a%md = md
        call write_metadata(a, stat, errmsg)
        if (stat /= ZARR_OK) return
        call configure(a)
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
        call check_name(name, clean, stat, errmsg)
        if (stat /= ZARR_OK) return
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
        call check_name(name, clean, stat, errmsg)
        if (stat /= ZARR_OK) return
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
                                      fill_value, dimension_names, overwrite)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        class(zarr_array_core), intent(out) :: array  !! the array
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int64), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int64), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex or logical scalar (default zero)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        type(zarr_metadata) :: md
        call new_array_metadata(self%md%zarr_format, data_type, shape, chunks, md, stat, errmsg, &
                                fill_value, dimension_names)
        if (stat /= ZARR_OK) return
        call group_create_array_md(self, name, array, md, stat, errmsg, overwrite)
    end subroutine group_create_array_i64

    !> Create an array from a data type, shape and chunk shape.
    subroutine group_create_array_i32(self, name, array, data_type, shape, chunks, stat, errmsg, &
                                      fill_value, dimension_names, overwrite)
        class(zarr_group), intent(in) :: self  !! the group
        character(len=*), intent(in) :: name  !! path below this group, such as `a` or `a/b`
        class(zarr_array_core), intent(out) :: array  !! the array
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int32), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int32), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex or logical scalar (default zero)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        call group_create_array_i64(self, name, array, data_type, int(shape, int64), int(chunks, int64), &
                                    stat, errmsg, fill_value, dimension_names, overwrite)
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
        allocate(character(len=width) :: names(count(types /= 0)))  !! names, padded with blanks to the longest
        n = 0
        do i = 1, size(prefixes)
            if (types(i) == 0) cycle
            n = n + 1
            names(n) = prefixes(i)%s
        end do
        if (present(node_types)) node_types = pack(types, types /= 0)
    end subroutine group_members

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
    !> are in Fortran order, blank for none. New arrays are uncompressed for
    !> now: v3 with the `bytes` codec, v2 without compressor.
    subroutine create_array_store_i64(store, array, data_type, shape, chunks, stat, errmsg, &
                                      fill_value, dimension_names, zarr_format, overwrite)
        class(zarr_store), intent(in) :: store  !! the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int64), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int64), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex or logical scalar (default zero)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        type(zarr_metadata) :: md
        integer :: fmt
        fmt = 3
        if (present(zarr_format)) fmt = zarr_format
        call new_array_metadata(fmt, data_type, shape, chunks, md, stat, errmsg, fill_value, dimension_names)
        if (stat /= ZARR_OK) return
        call init_array(store, '', md, array, stat, errmsg, overwrite)
    end subroutine create_array_store_i64

    !> As `create_array_store_i64`, with default-integer shapes.
    subroutine create_array_store_i32(store, array, data_type, shape, chunks, stat, errmsg, &
                                      fill_value, dimension_names, zarr_format, overwrite)
        class(zarr_store), intent(in) :: store  !! the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int32), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int32), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex or logical scalar (default zero)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        call create_array_store_i64(store, array, data_type, int(shape, int64), int(chunks, int64), stat, &
                                    errmsg, fill_value, dimension_names, zarr_format, overwrite)
    end subroutine create_array_store_i32

    !> Create an array in directory `path` (see `create_array_store_i64`).
    subroutine create_array_path_i64(path, array, data_type, shape, chunks, stat, errmsg, &
                                     fill_value, dimension_names, zarr_format, overwrite)
        character(len=*), intent(in) :: path  !! directory of the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int64), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int64), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex or logical scalar (default zero)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        call create_array_store_i64(zarr_directory_store(path), array, data_type, shape, chunks, stat, &
                                    errmsg, fill_value, dimension_names, zarr_format, overwrite)
    end subroutine create_array_path_i64

    !> Create an array in directory `path` (see `create_array_store_i64`).
    subroutine create_array_path_i32(path, array, data_type, shape, chunks, stat, errmsg, &
                                     fill_value, dimension_names, zarr_format, overwrite)
        character(len=*), intent(in) :: path  !! directory of the store
        class(zarr_array_core), intent(out) :: array  !! the new array (pass a `zarr_array` to get typed read and write)
        character(len=*), intent(in) :: data_type  !! data type by its v3 name, such as `int32` or `float64`
        integer(int32), intent(in) :: shape(:)  !! shape in Fortran order
        integer(int32), intent(in) :: chunks(:)  !! chunk shape in Fortran order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        class(*), intent(in), optional :: fill_value  !! fill value: an integer, real, complex or logical scalar (default zero)
        character(len=*), intent(in), optional :: dimension_names(:)  !! dimension names in Fortran order, blank for none
        integer, intent(in), optional :: zarr_format  !! Zarr format: 3 (default) or 2
        logical, intent(in), optional :: overwrite  !! replace what is there (default: an error if a node exists)
        call create_array_store_i64(zarr_directory_store(path), array, data_type, int(shape, int64), &
                                    int(chunks, int64), stat, errmsg, fill_value, dimension_names, &
                                    zarr_format, overwrite)
    end subroutine create_array_path_i32

    ! =========================================================================

    !> Decimal digits of an integer.
    pure function itoa(v) result(s)
        integer(int64), intent(in) :: v  !! the integer
        character(len=:), allocatable :: s
        character(len=20) :: buf
        write(buf, '(i0)') v
        s = trim(buf)
    end function itoa

end module zarr_nodes
