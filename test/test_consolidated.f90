!> Consolidated metadata (read from zarr-python's fixtures, written and
!> compared with them, used instead of the store, and its errors), and
!> deleting nodes.
program test_consolidated
    use zarr
    use zarr_assert
    use json_compare, only: json_text_equal
    use json_module, only: json_core, json_value, json_IK
    implicit none

    character(len=*), parameter :: data_dir = 'test/data/'
    integer :: stat
    character(len=:), allocatable :: msg

    call fixtures(2)
    call fixtures(3)
    call written_as_zarr_python(3)
    call written_as_zarr_python(2)
    call used_instead_of_the_store(3)
    call used_instead_of_the_store(2)
    call snapshots()
    call errors()
    call deleting()
    call assert_summary()

contains

    !> Copy every key under `prefix` of `src` into `dst`.
    recursive subroutine copy_store(src, dst, prefix)
        class(zarr_store), intent(in) :: src  !! the store to copy
        class(zarr_store), intent(in) :: dst  !! where to copy it
        character(len=*), intent(in) :: prefix  !! key prefix (`''` for all)
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        integer(int8), allocatable :: v(:)
        integer :: i
        call src%list_dir(prefix, keys, prefixes, stat)
        do i = 1, size(keys)
            call src%get(zarr_key_join(prefix, keys(i)%s), v, stat)
            call dst%set(zarr_key_join(prefix, keys(i)%s), v, stat)
        end do
        do i = 1, size(prefixes)
            call copy_store(src, dst, zarr_key_join(prefix, prefixes(i)%s))
        end do
    end subroutine copy_store

    !> Text of a key.
    function text_of(store, key) result(text)
        class(zarr_store), intent(in) :: store  !! the store
        character(len=*), intent(in) :: key  !! the key
        character(len=:), allocatable :: text
        integer(int8), allocatable :: v(:)
        call store%get(key, v, stat)
        text = ''
        if (stat == ZARR_OK) text = zarr_bytes_to_text(v)
    end function text_of

    !> zarr-python's consolidated fixtures: members and nodes come from the
    !> consolidated metadata.
    subroutine fixtures(fmt)
        integer, intent(in) :: fmt  !! Zarr format
        type(zarr_group) :: g, sub
        type(zarr_array) :: a
        character(len=:), allocatable :: names(:), tag
        integer, allocatable :: types(:)
        integer(int32) :: x(5)
        real(real32) :: y(2, 3)

        tag = 'v' // achar(48 + fmt) // ' fixture: '
        call zarr_open_group(data_dir // 'v' // achar(48 + fmt) // '/consolidated.zarr', g, stat, msg)
        call assert_equal(stat, ZARR_OK, tag // 'opens')
        call check(g%is_consolidated(), tag // 'uses its consolidated metadata')
        call g%members(names, stat, msg, types)
        call check(size(names) == 2, tag // 'two members')
        if (size(names) == 2) then
            call check(names(1) == 'a' .and. names(2) == 'sub', tag // 'members a and sub')
            call check(types(1) == ZARR_NODE_ARRAY .and. types(2) == ZARR_NODE_GROUP, tag // 'member types')
        end if
        call g%open_array('a', a, stat, msg)
        call assert_equal(stat, ZARR_OK, tag // 'a opens')
        call a%read(x, stat, msg)
        call check(stat == ZARR_OK .and. all(x == [1, 2, 3, 4, 5]), tag // 'a reads')
        call g%open_array('sub/b', a, stat, msg)
        call a%read(y, stat, msg)
        call check(stat == ZARR_OK .and. all(y == reshape([1., 2., 3., 4., 5., 6.], [2, 3])), tag // 'sub/b reads')
        call g%open_group('sub', sub, stat, msg)
        call check(sub%is_consolidated(), tag // 'sub uses the consolidated metadata too')
        call sub%members(names, stat, msg)
        call check(size(names) == 2, tag // 'sub has two members')
        if (size(names) == 2) call check(names(1) == 'b' .and. names(2) == 'empty', tag // 'sub members b, empty')
        call sub%get_attribute('level', x(1), stat)
        call check(stat == ZARR_OK .and. x(1) == 2, tag // 'sub attributes')
        call g%open_array('sub', a, stat, msg)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, tag // 'sub is not an array')
        call g%open_group('missing', sub, stat, msg)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, tag // 'missing node')
    end subroutine fixtures

    !> Consolidating a copy of a fixture writes what zarr-python wrote
    !> (compared as JSON).
    subroutine written_as_zarr_python(fmt)
        integer, intent(in) :: fmt  !! Zarr format
        type(zarr_memory_store) :: mem
        character(len=:), allocatable :: tag, why, fixture
        type(json_core) :: json
        type(json_value), pointer :: ours, theirs, a, b, ma, mb
        integer :: i
        logical :: found, same
        character(len=*), parameter :: keys(*) = [character(len=20) :: '.zgroup', '.zattrs', 'a/.zarray', &
            'a/.zattrs', 'sub/.zattrs', 'sub/b/.zarray', 'sub/b/.zattrs', 'sub/empty/.zattrs']

        tag = 'v' // achar(48 + fmt) // ' written: '
        fixture = data_dir // 'v' // achar(48 + fmt) // '/consolidated.zarr'
        mem = zarr_memory_store()
        call copy_store(zarr_directory_store(fixture), mem, '')
        if (fmt == 3) then
            ! drop it first, so that it is really written again
            call mem%set('zarr.json', zarr_text_to_bytes('{"zarr_format": 3, "node_type": "group", ' // &
                '"attributes": {"title": "consolidated"}}'), stat)
        else
            call mem%delete('.zmetadata', stat)
        end if
        call zarr_consolidate_metadata(mem, stat, msg)
        call assert_equal(stat, ZARR_OK, tag // 'consolidated')
        if (fmt == 3) then
            call check(json_text_equal(text_of(mem, 'zarr.json'), &
                text_of(zarr_directory_store(fixture), 'zarr.json'), why), tag // 'zarr.json as zarr-python wrote it')
            if (allocated(why)) write(*, '(4x,a)') why
        else
            ! zarr-python also puts v3's consolidated_metadata member into the
            ! .zgroup of subgroups; the rest must be the same
            call json%initialize()
            call json%deserialize(ours, text_of(mem, '.zmetadata'))
            call json%deserialize(theirs, text_of(zarr_directory_store(fixture), '.zmetadata'))
            same = .true.
            do i = 1, size(keys)
                call json%get(ours, 'metadata', ma)
                call find(json, ma, trim(keys(i)), a)
                call json%get(theirs, 'metadata', mb)
                call find(json, mb, trim(keys(i)), b)
                found = associated(a) .and. associated(b)
                if (found) found = json_text_equal(serialized(json, a), serialized(json, b), why)
                if (.not. found) write(*, '(4x,a)') trim(keys(i))
                same = same .and. found
            end do
            call check(same, tag // '.zmetadata as zarr-python wrote it')
            call json%get(ours, 'zarr_consolidated_format', a, found)
            call check(found, tag // 'zarr_consolidated_format')
            call json%destroy(ours)
            call json%destroy(theirs)
        end if
        call mem%destroy()

    end subroutine written_as_zarr_python

    !> The member of `obj` named `name` (names here contain dots and
    !> slashes, so they cannot be used as json-fortran paths).
    subroutine find(json, obj, name, p)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(in) :: obj  !! JSON object
        character(len=*), intent(in) :: name  !! member name
        type(json_value), pointer, intent(out) :: p  !! the member, or null
        type(json_value), pointer :: c
        character(len=:), allocatable :: cname
        integer(json_IK) :: k, n
        nullify(p)
        call json%info(obj, n_children=n)
        do k = 1, n
            call json%get_child(obj, k, c)
            call json%info(c, name=cname)
            if (cname == name) p => c
        end do
    end subroutine find

    !> A JSON value as text.
    function serialized(json, p) result(t)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer, intent(in) :: p  !! the value
        character(len=:), allocatable :: t
        call json%serialize(p, t)
    end function serialized

    !> With consolidated metadata, the nodes' own metadata is not read.
    subroutine used_instead_of_the_store(fmt)
        integer, intent(in) :: fmt  !! Zarr format
        type(zarr_memory_store) :: mem
        type(zarr_group) :: g
        type(zarr_array) :: a
        character(len=:), allocatable :: tag, names(:)
        integer(int32) :: x(5)

        tag = 'v' // achar(48 + fmt) // ' used: '
        mem = zarr_memory_store()
        call copy_store(zarr_directory_store(data_dir // 'v' // achar(48 + fmt) // '/consolidated.zarr'), mem, '')
        if (fmt == 3) then
            call mem%delete('a/zarr.json', stat)
            call mem%delete('sub/zarr.json', stat)
        else
            call mem%delete('a/.zarray', stat)
            call mem%delete('sub/.zgroup', stat)
        end if
        call zarr_open_group(mem, g, stat, msg)
        call g%members(names, stat)
        call check(size(names) == 2, tag // 'members without their metadata files')
        call g%open_array('a', a, stat, msg)
        call assert_equal(stat, ZARR_OK, tag // 'array without its metadata file opens')
        call a%read(x, stat)
        call check(stat == ZARR_OK .and. all(x == [1, 2, 3, 4, 5]), tag // 'and reads')
        call g%open_array('sub/b', a, stat, msg)
        call assert_equal(stat, ZARR_OK, tag // 'below a group without its metadata file')
        call mem%destroy()
    end subroutine used_instead_of_the_store

    !> Consolidated metadata is a snapshot; consolidating again updates it.
    subroutine snapshots()
        type(zarr_memory_store) :: mem
        type(zarr_group) :: g, h
        type(zarr_array) :: a
        character(len=:), allocatable :: names(:)
        integer :: fmt

        do fmt = 2, 3
            mem = zarr_memory_store()
            call zarr_create_group(mem, g, stat, zarr_format=fmt)
            call g%create_array('x', a, 'int16', [3], [2], stat)
            call g%create_array('deep/y', a, 'int16', [3], [2], stat)
            call check(.not. g%is_consolidated(), 'snapshot: not consolidated at first')
            call g%consolidate_metadata(stat, msg)
            call assert_equal(stat, ZARR_OK, 'snapshot: consolidated')
            call check(g%is_consolidated(), 'snapshot: the group uses it at once')
            call g%create_array('z', a, 'int16', [3], [2], stat)
            call zarr_open_group(mem, h, stat)
            call h%members(names, stat)
            call assert_equal(size(names), 2, 'snapshot: a new node is not listed')
            call h%open_array('z', a, stat, msg)
            call assert_equal(stat, ZARR_OK, 'snapshot: but it opens from the store')
            call zarr_consolidate_metadata(mem, stat, msg)
            call zarr_open_group(mem, h, stat)
            call h%members(names, stat)
            call assert_equal(size(names), 3, 'snapshot: listed once consolidated again')
            call h%open_array('deep/y', a, stat, msg)
            call assert_equal(stat, ZARR_OK, 'snapshot: nested node')
            call h%set_attribute('title', 'kept', stat)
            call zarr_open_group(mem, h, stat)
            call check(h%is_consolidated(), 'snapshot: kept when attributes change')
            call mem%destroy()
        end do
    end subroutine snapshots

    !> Broken consolidated metadata.
    subroutine errors()
        type(zarr_memory_store) :: mem
        type(zarr_group) :: g
        type(zarr_array) :: a
        character(len=*), parameter :: head = '{"zarr_format": 3, "node_type": "group", "consolidated_metadata": '

        mem = zarr_memory_store()
        ! (an extension member, so it needs "must_understand": false, as
        ! zarr-python writes it)
        call mem%set('zarr.json', zarr_text_to_bytes(head // '5}'), stat)
        call zarr_open_group(mem, g, stat, msg)
        call check(stat == ZARR_ERR_UNSUPPORTED .and. index(msg, 'consolidated_metadata') > 0, &
                   'errors: not an extension object')
        call mem%set('zarr.json', zarr_text_to_bytes(head // '{"kind": "inline", "must_understand": false}}'), stat)
        call zarr_open_group(mem, g, stat, msg)
        call check(stat == ZARR_ERR_METADATA .and. index(msg, '"metadata"') > 0, 'errors: no metadata')
        call mem%set('zarr.json', zarr_text_to_bytes(head // '{"must_understand": false, "metadata": 1}}'), stat)
        call zarr_open_group(mem, g, stat, msg)
        call check(stat == ZARR_ERR_METADATA .and. index(msg, 'object') > 0, 'errors: metadata not an object')
        ! one bad node: the others still open
        call mem%set('zarr.json', zarr_text_to_bytes(head // '{"must_understand": false, "metadata": ' // &
            '{"bad": {"zarr_format": 3, "node_type": "array"}, "g": {"zarr_format": 3, "node_type": "group"}}}}'), &
            stat)
        call zarr_open_group(mem, g, stat, msg)
        call assert_equal(stat, ZARR_OK, 'errors: a bad node does not stop the group')
        call g%open_array('bad', a, stat, msg)
        call check(stat == ZARR_ERR_METADATA .and. index(msg, 'consolidated') > 0, 'errors: the bad node')
        call mem%destroy()

        mem = zarr_memory_store()
        call mem%set('.zgroup', zarr_text_to_bytes('{"zarr_format": 2}'), stat)
        call mem%set('.zmetadata', zarr_text_to_bytes('{"metadata": [}'), stat)
        call zarr_open_group(mem, g, stat, msg)
        call check(stat == ZARR_ERR_METADATA .and. index(msg, '.zmetadata') > 0, 'errors: v2 invalid JSON')
        call mem%set('.zmetadata', zarr_text_to_bytes('{"metadata": [1]}'), stat)
        call zarr_open_group(mem, g, stat, msg)
        call assert_equal(stat, ZARR_ERR_METADATA, 'errors: v2 metadata not an object')
        call mem%destroy()
    end subroutine errors

    !> Deleting arrays and groups.
    subroutine deleting()
        type(zarr_memory_store) :: mem
        type(zarr_group) :: g, h
        type(zarr_array) :: a
        character(len=:), allocatable :: names(:)
        integer :: fmt, n

        do fmt = 2, 3
            mem = zarr_memory_store()
            call zarr_create_group(mem, g, stat, zarr_format=fmt)
            call g%create_array('x', a, 'int16', [4], [2], stat)
            call a%write([1_int16, 2_int16, 3_int16, 4_int16], stat)
            call g%create_array('xy', a, 'int16', [4], [2], stat)
            call a%write([1_int16, 2_int16, 3_int16, 4_int16], stat)
            call g%create_array('sub/deep/y', a, 'int16', [4], [2], stat)
            call a%write([1_int16, 2_int16, 3_int16, 4_int16], stat)
            call g%consolidate_metadata(stat)
            n = mem%size()

            call g%delete('x', stat, msg)
            call assert_equal(stat, ZARR_OK, 'delete: array')
            call check(.not. g%is_consolidated(), 'delete: the group stops using its snapshot')
            call g%members(names, stat)
            call check(size(names) == 2, 'delete: gone from the members')
            call g%open_array('xy', a, stat)
            call assert_equal(stat, ZARR_OK, 'delete: a name that starts the same is kept')
            call assert_equal(mem%size(), n - merge(4, 3, fmt == 2), 'delete: metadata and chunks deleted')
            call g%delete('sub', stat, msg)
            call assert_equal(stat, ZARR_OK, 'delete: group and what is below it')
            call g%open_group('sub', h, stat)
            call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'delete: group gone')
            call g%delete('sub', stat, msg)
            call check(stat == ZARR_ERR_NOT_FOUND .and. index(msg, 'sub') > 0, 'delete: missing node')
            call g%delete('', stat, msg)
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'delete: empty name')
            call g%delete('../x', stat, msg)
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'delete: invalid name')
            call mem%destroy()
        end do

        ! a v2 implicit group (a directory without .zgroup)
        mem = zarr_memory_store()
        call zarr_create_group(mem, g, stat, zarr_format=2)
        call g%create_array('i/x', a, 'int16', [4], [2], stat)
        call mem%delete('i/.zgroup', stat)
        call mem%delete('i/.zattrs', stat)
        call g%delete('i', stat, msg)
        call assert_equal(stat, ZARR_OK, 'delete: implicit group')
        call check(.not. mem%exists('i/x/.zarray'), 'delete: below the implicit group')
        call mem%destroy()
    end subroutine deleting

end program test_consolidated
