!> Writing arrays, groups and attributes.
!>
!> Every uncompressed fixture is copied, with its metadata, into a memory
!> store, and the chunks written must equal zarr-python's byte for byte (so
!> big-endian, Fortran-order, edge and fill-value chunks are written as
!> zarr-python writes them). Then typed round trips in both stores and both
!> formats, partial writes, empty chunks, groups, attributes and errors.
program test_nodes
    use zarr
    use zarr_os, only: zarr_remove_tree
    use zarr_assert
    use json_module, only: json_file, json_core, json_value, json_IK, json_LK
    implicit none

    character(len=*), parameter :: data_dir = 'test/data/'
    character(len=*), parameter :: scratch = 'build/test-zarr-fortran/test_nodes'
    integer :: stat, n_copied = 0

    call zarr_remove_tree(scratch, stat)
    call test_copies()
    call test_round_trips()
    call test_partial_writes()
    call test_empty_chunks()
    call test_groups()
    call test_attributes()
    call test_errors()
    call zarr_remove_tree(scratch, stat)
    call assert_summary()

contains

    ! ---- copies of the fixtures ---------------------------------------------

    !> Copy every array fixture and compare the chunks: byte for byte when
    !> uncompressed, by their decoded contents otherwise (zip-fortran's
    !> compressors do not write the same bytes as zlib, libzstd or LZ4).
    subroutine test_copies()
        type(json_file) :: listing
        type(json_core) :: json
        type(json_value), pointer :: nodes, node
        integer(json_IK) :: i, n
        logical(json_LK) :: found
        character(len=:), allocatable :: node_type, rel

        call listing%load(data_dir // 'index.json')
        call listing%get('nodes', nodes, found)
        if (.not. found) return
        call listing%get_core(json)
        call json%info(nodes, n_children=n)
        do i = 1, n
            call json%get_child(nodes, i, node)
            call json%get(node, 'node_type', node_type)
            call json%get(node, 'path', rel)
            call json%get(node, 'expect_error', node_type, found)
            if (found) cycle
            call json%get(node, 'node_type', node_type)
            if (node_type /= 'array') cycle
            ! (its fill value was edited after zarr-python padded the edge chunks with 0)
            if (rel == 'v3/fill_hex_nan.zarr') cycle
            call copy_fixture(json, node, rel, index_of_any(rel, [character(len=8) :: 'codec_', 'zstd', &
                              'gzip', 'blosc', 'sharding']))
        end do
        call check(n_copied >= 70, 'copies: every fixture')
        call listing%destroy()
    end subroutine test_copies

    !> True if `s` contains any of `parts` (trailing blanks ignored).
    logical function index_of_any(s, parts)
        character(len=*), intent(in) :: s  !! string to search
        character(len=*), intent(in) :: parts(:)  !! what to look for
        integer :: k
        index_of_any = .false.
        do k = 1, size(parts)
            index_of_any = index_of_any .or. index(s, trim(parts(k))) > 0
        end do
    end function index_of_any

    !> Read a fixture, write it into a memory store with the same metadata,
    !> and compare every stored chunk with the fixture's file.
    subroutine copy_fixture(json, node, rel, compressed)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: node  !! index entry
        character(len=*), intent(in) :: rel  !! fixture path
        logical, intent(in) :: compressed  !! compare decoded chunks rather than bytes
        type(zarr_array_core) :: src, dst, back
        type(zarr_memory_store) :: mem
        type(zarr_metadata) :: md
        type(json_value), pointer :: keys, k
        integer(int8), allocatable :: buf(:), stored(:), file(:), again(:)
        character(len=:), allocatable :: key, msg
        integer(json_IK) :: i, nk
        integer :: n_meta
        logical :: same

        call zarr_open_array(data_dir // rel, src, stat, msg)
        if (stat /= ZARR_OK) then
            call assert_equal(stat, ZARR_OK, rel // ': opens')
            return
        end if
        md = src%metadata()
        mem = zarr_memory_store()
        call zarr_create_array(mem, dst, md, stat, msg)
        call assert_equal(stat, ZARR_OK, rel // ': copy created')
        if (md%dtype%variable()) then
            block
                type(zarr_string), allocatable :: items(:)
                call src%read_items(spread(0_int64, 1, src%rank()), md%shape, items, stat)
                call dst%write_items(spread(0_int64, 1, src%rank()), md%shape, items, stat, msg)
            end block
        else
            allocate(buf(src%size() * md%dtype%item_size))
            call src%read_bytes(spread(0_int64, 1, src%rank()), md%shape, buf, stat)
            call dst%write_bytes(spread(0_int64, 1, src%rank()), md%shape, buf, stat, msg)
        end if
        call assert_equal(stat, ZARR_OK, rel // ': copy written')
        if (stat /= ZARR_OK) then
            write(*, '(4x,a)') msg
            return
        end if
        n_copied = n_copied + 1

        call json%get(node, 'chunk_keys', keys)
        call json%info(keys, n_children=nk)
        same = .true.
        do i = 1, nk
            call json%get_child(keys, i, k)
            call json%get(k, key)
            call mem%get(key, stored, stat)
            call read_file_bytes(data_dir // rel // '/' // key, file)
            if (stat /= ZARR_OK) then
                same = .false.
            else if (compressed) then
                continue
            else if (size(stored) /= size(file)) then
                same = .false.
            else if (any(stored /= file)) then
                same = .false.
            end if
        end do
        call check(same, rel // ': chunks equal zarr-python''s')
        if (compressed .and. allocated(buf)) then
            ! The copy's chunks decode to the same data.
            call zarr_open_array(mem, back, stat)
            allocate(again(size(buf)))
            call back%read_bytes(spread(0_int64, 1, src%rank()), md%shape, again, stat)
            call check(stat == ZARR_OK .and. all(again == buf), rel // ': compressed copy reads back')
        end if
        n_meta = merge(1, 2, md%zarr_format == 3)        ! zarr.json, or .zarray and .zattrs
        call assert_equal(mem%size(), int(nk) + n_meta, rel // ': no other chunks written')
        call mem%destroy()
    end subroutine copy_fixture

    ! ---- typed round trips --------------------------------------------------

    !> Every type, both formats, both stores: write, reopen, read.
    subroutine test_round_trips()
        type(zarr_memory_store) :: mem
        integer :: fmt
        do fmt = 2, 3
            mem = zarr_memory_store()
            call round_trip(mem, fmt, 'memory')
            call mem%destroy()
            call round_trip(zarr_directory_store(scratch // '/round' // achar(48 + fmt)), fmt, 'directory')
        end do
    end subroutine test_round_trips

    !> Write a 7x5 array of each type in a group and read it back, reopened.
    subroutine round_trip(store, fmt, label)
        class(zarr_store), intent(in) :: store  !! an empty store
        integer, intent(in) :: fmt  !! Zarr format
        character(len=*), intent(in) :: label  !! for messages
        type(zarr_group) :: g, g2
        type(zarr_array) :: a
        character(len=:), allocatable :: msg, what
        integer(int8) :: i8(7, 5), i8b(7, 5)
        integer(int16) :: i16(7, 5), i16b(7, 5)
        integer(int32) :: i32(7, 5), i32b(7, 5)
        integer(int64) :: i64(7, 5), i64b(7, 5)
        real(real32) :: r32(7, 5), r32b(7, 5)
        real(real64) :: r64(7, 5), r64b(7, 5)
        complex(real32) :: c64(7, 5), c64b(7, 5)
        complex(real64) :: c128(7, 5), c128b(7, 5)
        logical :: l(7, 5), lb(7, 5)
        integer :: i, j

        what = label // ' v' // achar(48 + fmt) // ': '
        do i = 1, 7
            do j = 1, 5
                i8(i, j) = int(i + 10 * j - 30, int8)
                l(i, j) = mod(i + j, 3) == 0
            end do
        end do
        i16 = int(i8, int16) * 300_int16
        i32 = int(i16, int32) * 70000
        i64 = int(i32, int64) * 5000000000_int64
        r32 = real(i8, real32) / 3
        r64 = real(i8, real64) / 7
        c64 = cmplx(r32, -2 * r32, real32)
        c128 = cmplx(r64, r64 / 5, real64)

        call zarr_create_group(store, g, stat, msg, zarr_format=fmt)
        call assert_equal(stat, ZARR_OK, what // 'group created')
        call g%create_array('int8', a, 'int8', [7, 5], [3, 2], stat)
        call a%write(i8, stat)
        call g%create_array('uint8', a, 'uint8', [7, 5], [3, 2], stat)
        call a%write(i8, stat)
        call g%create_array('int16', a, 'int16', [7, 5], [3, 2], stat)
        call a%write(i16, stat)
        call g%create_array('int32', a, 'int32', [7, 5], [3, 2], stat)
        call a%write(i32, stat)
        call g%create_array('uint32', a, 'uint32', [7, 5], [3, 2], stat)
        call a%write(i32, stat)
        call g%create_array('int64', a, 'int64', [7_int64, 5_int64], [3_int64, 2_int64], stat)
        call a%write(i64, stat)
        call g%create_array('float32', a, 'float32', [7, 5], [3, 2], stat)
        call a%write(r32, stat)
        call g%create_array('float64', a, 'float64', [7, 5], [3, 2], stat, fill_value=-1.5_real64)
        call a%write(r64, stat)
        call g%create_array('complex64', a, 'complex64', [7, 5], [3, 2], stat)
        call a%write(c64, stat)
        call g%create_array('complex128', a, 'complex128', [7, 5], [3, 2], stat)
        call a%write(c128, stat)
        call g%create_array('sub/bool', a, 'bool', [7, 5], [3, 2], stat, msg)
        call assert_equal(stat, ZARR_OK, what // 'array in a new subgroup')
        call a%write(l, stat, msg)
        call assert_equal(stat, ZARR_OK, what // 'last write')

        call zarr_open_group(store, g2, stat)
        call assert_equal(g2%zarr_format(), fmt, what // 'reopened group has the format')
        call g2%open_array('int8', a, stat)
        call a%read(i8b, stat)
        call check(stat == ZARR_OK .and. all(i8b == i8), what // 'int8')
        call g2%open_array('uint8', a, stat)
        call a%read(i8b, stat)
        call check(stat == ZARR_OK .and. all(i8b == i8), what // 'uint8 (bit patterns)')
        call g2%open_array('int16', a, stat)
        call a%read(i16b, stat)
        call check(stat == ZARR_OK .and. all(i16b == i16), what // 'int16')
        call g2%open_array('int32', a, stat)
        call a%read(i32b, stat)
        call check(stat == ZARR_OK .and. all(i32b == i32), what // 'int32')
        call g2%open_array('uint32', a, stat)
        call a%read(i32b, stat)
        call check(stat == ZARR_OK .and. all(i32b == i32), what // 'uint32')
        call g2%open_array('int64', a, stat)
        call a%read(i64b, stat)
        call check(stat == ZARR_OK .and. all(i64b == i64), what // 'int64')
        call g2%open_array('float32', a, stat)
        call a%read(r32b, stat)
        call check(stat == ZARR_OK .and. all(r32b == r32), what // 'float32')
        call g2%open_array('float64', a, stat)
        call a%read(r64b, stat)
        call check(stat == ZARR_OK .and. all(r64b == r64), what // 'float64')
        call g2%open_array('complex64', a, stat)
        call a%read(c64b, stat)
        call check(stat == ZARR_OK .and. all(c64b == c64), what // 'complex64')
        call g2%open_array('complex128', a, stat)
        call a%read(c128b, stat)
        call check(stat == ZARR_OK .and. all(c128b == c128), what // 'complex128')
        call g2%open_array('sub/bool', a, stat)
        call a%read(lb, stat)
        call check(stat == ZARR_OK .and. all(lb .eqv. l), what // 'bool')
        call assert_equal(a%path(), 'sub/bool', what // 'path')
        call assert_equal(a%name(), 'bool', what // 'name')
        call check(all(a%shape() == [7_int64, 5_int64]) .and. all(a%chunks() == [3_int64, 2_int64]), &
                   what // 'shape and chunks')
    end subroutine round_trip

    ! ---- partial writes -----------------------------------------------------

    !> Boxes written one after another, against a Fortran model of the array.
    subroutine test_partial_writes()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        integer(int32) :: model(10, 9), got(10, 9)
        integer(int32), allocatable :: box(:, :)
        integer :: trial, i0, j0, ni, nj, k, i
        real :: u(4)
        logical :: ok

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [10, 9], [4, 3], stat, fill_value=-7)
        model = -7
        ok = .true.
        k = 0
        do trial = 1, 60
            call random_number(u)
            i0 = 1 + int(u(1) * 10)
            j0 = 1 + int(u(2) * 9)
            ni = 1 + int(u(3) * (11 - i0 - 1))
            nj = 1 + int(u(4) * (10 - j0 - 1))
            allocate(box(ni, nj))
            box = reshape([(k + i, i = 1, ni * nj)], [ni, nj])
            k = k + ni * nj
            call a%write(box, stat, start=[int(i0, int64), int(j0, int64)])
            ok = ok .and. stat == ZARR_OK
            model(i0:i0 + ni - 1, j0:j0 + nj - 1) = box
            deallocate(box)
            call a%read(got, stat)
            ok = ok .and. stat == ZARR_OK .and. all(got == model)
        end do
        call check(ok, 'partial: 60 random boxes, read-modify-write')
        call mem%destroy()
    end subroutine test_partial_writes

    ! ---- empty chunks -------------------------------------------------------

    !> Chunks equal to the fill value are not stored unless asked.
    subroutine test_empty_chunks()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        real(real64) :: x(4, 4)

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'float64', [4, 4], [2, 2], stat)
        x = 0
        x(1, 1) = 5
        call a%write(x, stat)
        call check(mem%exists('c/0/0'), 'empty: chunk with a value is stored')
        call check(.not. mem%exists('c/1/1'), 'empty: chunk of fill values is not')
        x(1, 1) = 0
        call a%write(x, stat)
        call check(.not. mem%exists('c/0/0'), 'empty: a chunk that becomes empty is deleted')
        call a%set_write_empty_chunks(.true.)
        call a%write(x, stat)
        call check(mem%exists('c/1/1'), 'empty: written when asked')
        call a%read(x, stat)
        call check(all(x == 0), 'empty: reads as zeros')
        call mem%destroy()

        ! v2 with a null fill value: chunks of zeros are not written, as zarr-python does
        mem = zarr_memory_store()
        block
            type(zarr_metadata) :: md
            call zarr_create_array(mem, a, 'int16', [4], [2], stat, zarr_format=2)
            md = a%metadata()
            deallocate(md%fill_value)
            call zarr_create_array(mem, a, md, stat, overwrite=.true.)
            call assert_equal(stat, ZARR_OK, 'empty: v2 null fill created')
            call a%write([0_int16, 0_int16, 1_int16, 0_int16], stat)
            call check(.not. mem%exists('0') .and. mem%exists('1'), 'empty: null fill leaves out chunks of zeros')
        end block
        call mem%destroy()
    end subroutine test_empty_chunks

    ! ---- groups -------------------------------------------------------------

    !> Hierarchies: nesting, members, implicit groups, overwriting, names.
    subroutine test_groups()
        type(zarr_memory_store) :: mem
        type(zarr_group) :: root, g, h
        type(zarr_array) :: a
        character(len=:), allocatable :: names(:), msg
        integer, allocatable :: types(:)
        integer(int8), allocatable :: v(:)

        mem = zarr_memory_store()
        call zarr_create_group(mem, root, stat)
        call root%create_array('x/y/z', a, 'int8', [2], [2], stat)
        call assert_equal(stat, ZARR_OK, 'groups: nested array')
        call check(mem%exists('x/zarr.json') .and. mem%exists('x/y/zarr.json'), 'groups: parents created')
        call root%create_group('w', g, stat)
        call root%create_array('b', a, 'int8', [2], [2], stat)
        call root%members(names, stat, node_types=types)
        call check(stat == ZARR_OK .and. size(names) == 3, 'groups: three members')
        call check(all(names == ['b', 'w', 'x']), 'groups: sorted names')
        call check(all(types == [ZARR_NODE_ARRAY, ZARR_NODE_GROUP, ZARR_NODE_GROUP]), 'groups: their types')
        call root%open_group('x', g, stat)
        call g%open_group('y', h, stat)
        call assert_equal(h%path(), 'x/y', 'groups: nested open')
        call h%open_array('/z/', a, stat)
        call assert_equal(stat, ZARR_OK, 'groups: slashes around a name are dropped')
        call root%open_group('x/y', h, stat)
        call h%members(names, stat)
        call check(size(names) == 1, 'groups: one member below x/y')

        call root%create_array('b', a, 'int8', [2], [2], stat, msg)
        call assert_equal(stat, ZARR_ERR_EXISTS, 'groups: no overwriting by default')
        call root%create_array('b', a, 'int16', [3], [3], stat, overwrite=.true.)
        call check(stat == ZARR_OK .and. a%data_type() == 'int16', 'groups: overwrite')
        call root%create_group('x', g, stat, overwrite=.true.)
        call check(.not. mem%exists('x/y/zarr.json'), 'groups: overwriting deletes what was below')
        call root%create_array('b/c', a, 'int8', [2], [2], stat, msg)
        call assert_equal(stat, ZARR_ERR_EXISTS, 'groups: nothing below an array')
        call root%open_array('w', a, stat, msg)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'groups: a group is not an array')
        call root%open_group('b', g, stat, msg)
        call check(stat == ZARR_ERR_NOT_FOUND .and. index(msg, 'an array, not a group') > 0, &
                   'groups: an array is not a group')
        call root%open_group('nothing', g, stat)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'groups: missing group')
        call zarr_create_group(mem, g, stat)
        call assert_equal(stat, ZARR_ERR_EXISTS, 'groups: top group exists')

        call root%create_group('', g, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'names: empty')
        call root%create_group('a//b', g, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'names: empty component')
        call root%create_group('a/../b', g, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'names: ..')
        call root%create_group('.', g, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'names: .')
        call root%create_group('__x', g, stat, msg)
        call check(stat == ZARR_ERR_ARGUMENT .and. index(msg, 'reserved') > 0, 'names: __ is reserved')
        call root%open_array('//', a, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'names: only slashes')
        call mem%destroy()

        ! v2: .zgroup and .zattrs; a group without .zgroup is implicit
        mem = zarr_memory_store()
        call zarr_create_group(mem, root, stat, zarr_format=2)
        call check(mem%exists('.zgroup') .and. mem%exists('.zattrs'), 'v2 groups: .zgroup and .zattrs')
        call root%create_array('p/q', a, 'int8', [2], [2], stat)
        call check(mem%exists('p/.zgroup') .and. mem%exists('p/q/.zarray'), 'v2 groups: nested')
        call mem%delete('p/.zgroup', stat)
        call mem%delete('p/.zattrs', stat)
        call root%open_group('p', g, stat)
        call check(stat == ZARR_OK .and. g%zarr_format() == 2, 'v2 groups: implicit group opens')
        call g%members(names, stat)
        call check(size(names) == 1, 'v2 groups: and lists its members')
        call g%set_attribute('made', .true., stat)
        call check(mem%exists('p/.zgroup'), 'v2 groups: setting an attribute writes .zgroup')
        call root%members(names, stat)
        call check(size(names) == 1, 'v2 groups: the group is now a member')
        call mem%get('p/.zattrs', v, stat)
        call check(index(zarr_bytes_to_text(v), '"made": true') > 0, 'v2 groups: its attributes')
        call mem%destroy()

        ! a path, created as a directory
        call zarr_create_group(scratch // '/tree.zarr', root, stat)
        call root%create_group('a', g, stat)
        call zarr_open_group(scratch // '/tree.zarr', root, stat)
        call root%members(names, stat)
        call check(stat == ZARR_OK .and. size(names) == 1, 'directory: group reopened from its path')
        call zarr_create_array(scratch // '/tree.zarr', a, 'int8', [1], [1], stat)
        call assert_equal(stat, ZARR_ERR_EXISTS, 'directory: a group is in the way')
        call zarr_create_array(scratch // '/tree.zarr', a, 'int8', [1], [1], stat, overwrite=.true.)
        call assert_equal(stat, ZARR_OK, 'directory: overwritten by an array')
        call check(.not. file_exists(scratch // '/tree.zarr/a/zarr.json'), 'directory: the old group is gone')
        call zarr_open_array(scratch // '/tree.zarr', a, stat)
        call assert_equal(stat, ZARR_OK, 'directory: array reopened from its path')
        call zarr_open_group(scratch // '/missing.zarr', root, stat)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'directory: missing group')

        ! the fixtures' hierarchies
        call zarr_open_group(data_dir // 'v3/group.zarr', root, stat)
        call root%members(names, stat)
        call check(all(names == ['a  ', 'sub']), 'fixture v3: members')
        call zarr_open_group(data_dir // 'v2/group.zarr', root, stat)
        call root%open_array('sub/b', a, stat)
        call check(stat == ZARR_OK .and. all(a%dimension_names() == ['x', 'y']), 'fixture v2: nested array')
    end subroutine test_groups

    ! ---- attributes ---------------------------------------------------------

    !> Typed attributes, JSON attributes, persistence.
    subroutine test_attributes()
        type(zarr_memory_store) :: mem
        type(zarr_group) :: g, g2
        type(zarr_array) :: a
        character(len=:), allocatable :: s, msg, text
        integer(int32) :: i32
        integer(int64) :: i64
        real(real32) :: r32
        real(real64) :: r64
        logical :: l
        integer(int32), allocatable :: v32(:)
        integer(int64), allocatable :: v64(:)
        real(real32), allocatable :: w32(:)
        real(real64), allocatable :: w64(:)
        integer :: fmt

        do fmt = 2, 3
            mem = zarr_memory_store()
            call zarr_create_group(mem, g, stat, zarr_format=fmt)
            call g%set_attribute('title', 'Test data', stat)
            call g%set_attribute('count', 3, stat)
            call g%set_attribute('big', 2_int64**60, stat)
            call g%set_attribute('ratio', 0.25_real32, stat)
            call g%set_attribute('pi', 3.141592653589793_real64, stat)
            call g%set_attribute('flag', .true., stat)
            call g%set_attribute('ints', [1, 2, 3], stat)
            call g%set_attribute('longs', [2_int64**40, -1_int64], stat)
            call g%set_attribute('reals', [0.5_real32, 1.5_real32], stat)
            call g%set_attribute('doubles', [0.1_real64, huge(1.0_real64)], stat)
            call g%set_attribute_json('nested', '{"a": [1, null], "b": "x"}', stat)
            call assert_equal(stat, ZARR_OK, 'attributes: set')
            call g%set_attribute('count', 4, stat)      ! replace, in place

            call zarr_open_group(mem, g2, stat)       ! everything was written
            call g2%get_attribute('title', s, stat)
            call assert_equal(s, 'Test data', 'attributes: string')
            call g2%get_attribute('count', i32, stat)
            call assert_equal(i32, 4_int32, 'attributes: int32, replaced')
            call g2%get_attribute('big', i64, stat)
            call assert_equal(i64, 2_int64**60, 'attributes: int64')
            call g2%get_attribute('ratio', r32, stat)
            call check(r32 == 0.25_real32, 'attributes: real32')
            call g2%get_attribute('pi', r64, stat)
            call check(r64 == 3.141592653589793_real64, 'attributes: real64, exactly')
            call g2%get_attribute('count', r64, stat)
            call check(stat == ZARR_OK .and. r64 == 4, 'attributes: an integer read as a real')
            call g2%get_attribute('flag', l, stat)
            call check(l, 'attributes: logical')
            call g2%get_attribute('ints', v32, stat)
            call check(all(v32 == [1, 2, 3]), 'attributes: int32 array')
            call g2%get_attribute('longs', v64, stat)
            call check(all(v64 == [2_int64**40, -1_int64]), 'attributes: int64 array')
            call g2%get_attribute('reals', w32, stat)
            call check(all(w32 == [0.5_real32, 1.5_real32]), 'attributes: real32 array')
            call g2%get_attribute('doubles', w64, stat)
            call check(all(w64 == [0.1_real64, huge(1.0_real64)]), 'attributes: real64 array')
            call g2%get_attribute('ints', w64, stat)
            call check(stat == ZARR_OK .and. all(w64 == [1, 2, 3]), 'attributes: integers read as reals')
            call g2%get_attribute_json('nested', text, stat)
            call assert_equal(text, '{"a":[1,null],"b":"x"}', 'attributes: JSON')
            call check(g2%has_attribute('flag') .and. .not. g2%has_attribute('nope'), 'attributes: has')
            call check(index(g2%attributes(), '"title":"Test data"') > 0, 'attributes: all as JSON')

            call g2%get_attribute('title', i32, stat, msg)
            call check(stat == ZARR_ERR_TYPE .and. index(msg, 'title') > 0, 'attributes: wrong type')
            call g2%get_attribute('ratio', i64, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'attributes: a real is not an integer')
            call g2%get_attribute('big', i32, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'attributes: out of int32 range')
            call g2%get_attribute('longs', v32, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'attributes: array out of int32 range')
            call g2%get_attribute('reals', v64, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'attributes: reals are not integers')
            call g2%get_attribute('title', v64, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'attributes: a string is not an array')
            call g2%get_attribute('nested', w64, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'attributes: an object is not an array')
            call g2%get_attribute('flag', s, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'attributes: a logical is not a string')
            call g2%get_attribute('title', l, stat)
            call assert_equal(stat, ZARR_ERR_TYPE, 'attributes: a string is not a logical')
            call g2%get_attribute('nope', s, stat, msg)
            call check(stat == ZARR_ERR_NOT_FOUND .and. index(msg, 'nope') > 0, 'attributes: missing')

            call g2%delete_attribute('flag', stat)
            call zarr_open_group(mem, g, stat)
            call check(.not. g%has_attribute('flag'), 'attributes: deleted')
            call g%delete_attribute('flag', stat)
            call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'attributes: deleting a missing one')
            call g%set_attributes('{"only": 1}', stat)
            call zarr_open_group(mem, g2, stat)
            call assert_equal(g2%attributes(), '{"only":1}', 'attributes: replaced all')
            call g%set_attributes('[1]', stat)
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'attributes: must be an object')
            call g%set_attributes('{', stat)
            call assert_equal(stat, ZARR_ERR_METADATA, 'attributes: must be JSON')
            call g%set_attribute_json('bad', '[1,', stat)
            call assert_equal(stat, ZARR_ERR_METADATA, 'attributes: JSON value must parse')
            call g%set_attribute('inf', transfer(int(z'FFF0000000000000', int64), 1.0_real64), stat)
            call g%get_attribute_json('inf', text, stat)
            call assert_equal(text, '"-Infinity"', 'attributes: -inf as zarr-python writes it')
            call g%set_attribute('nan', ieee_nan(), stat)
            call g%get_attribute_json('nan', text, stat)
            call assert_equal(text, '"NaN"', 'attributes: NaN as zarr-python writes it')

            ! arrays have attributes too, next to dimension names
            call g%create_array('a', a, 'int8', [2, 3], [2, 3], stat, dimension_names=['x', 'y'])
            call a%set_attribute('units', 'm', stat)
            call g%open_array('a', a, stat)
            call a%get_attribute('units', s, stat)
            call assert_equal(s, 'm', 'attributes: on an array')
            call check(all(a%dimension_names() == ['x', 'y']), 'attributes: names kept')
            call mem%destroy()
        end do
    end subroutine test_attributes

    !> Typed reads and writes of a float16 array: they convert from integers
    !> and reals, and to reals and complexes; the rest is refused.
    subroutine typed_refusals(a)
        type(zarr_array), intent(in) :: a  !! a 1-element float16 array
        integer(int8) :: i8(1)
        integer(int16) :: i16(1)
        integer(int32) :: i32(1)
        integer(int64) :: i64(1)
        real(real32) :: r32(1)
        real(real64) :: r64(1)
        complex(real32) :: c64(1)
        complex(real64) :: c128(1)
        logical :: l(1)
        integer :: s(18)
        logical, parameter :: ok(18) = [.false., .true., .false., .true., .false., .true., .false., .true., &
            .true., .true., .true., .true., .true., .false., .true., .false., .false., .false.]
        i8 = 0; i16 = 0; i32 = 0; i64 = 0; r32 = 0; r64 = 0; c64 = 0; c128 = 0; l = .false.
        call a%read(i8, s(1));    call a%write(i8, s(2))
        call a%read(i16, s(3));   call a%write(i16, s(4))
        call a%read(i32, s(5));   call a%write(i32, s(6))
        call a%read(i64, s(7));   call a%write(i64, s(8))
        call a%read(r32, s(9));   call a%write(r32, s(10))
        call a%read(r64, s(11));  call a%write(r64, s(12))
        call a%read(c64, s(13));  call a%write(c64, s(14))
        call a%read(c128, s(15)); call a%write(c128, s(16))
        call a%read(l, s(17));    call a%write(l, s(18))
        call check(all((s == ZARR_OK) .eqv. ok), 'typed: float16 converts from integers and reals only')
        call check(all(s == ZARR_OK .or. s == ZARR_ERR_TYPE), 'typed: float16 refusals are type errors')
    end subroutine typed_refusals

    !> A quiet NaN.
    function ieee_nan() result(x)
        real(real64) :: x
        x = transfer(int(z'7FF8000000000000', int64), x)
    end function ieee_nan

    ! ---- errors -------------------------------------------------------------

    !> Invalid arguments, corrupt chunks, unsupported codecs.
    subroutine test_errors()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a, b
        type(zarr_metadata) :: md
        character(len=:), allocatable :: msg
        integer(int32) :: x(4)

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int33', [4], [2], stat, msg)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: unknown data type')
        call zarr_create_array(mem, a, 'int32', [4, 1], [2], stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: shape and chunks differ in rank')
        call zarr_create_array(mem, a, 'int32', [4], [0], stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: chunk of 0')
        call zarr_create_array(mem, a, 'int32', [-1], [1], stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: negative shape')
        call zarr_create_array(mem, a, 'int32', [4], [2], stat, zarr_format=4)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: format 4')
        call zarr_create_array(mem, a, 'int8', [4], [2], stat, msg, fill_value=300)
        call check(stat == ZARR_ERR_TYPE .and. index(msg, 'range') > 0, 'create: fill value out of range')
        call zarr_create_array(mem, a, 'int8', [4], [2], stat, fill_value=0.5)
        call assert_equal(stat, ZARR_ERR_TYPE, 'create: fractional fill for an integer type')
        call zarr_create_array(mem, a, 'int8', [4], [2], stat, fill_value='x')
        call assert_equal(stat, ZARR_ERR_TYPE, 'create: character fill value for a number')
        call zarr_create_array(mem, a, 'int8', [4], [2], stat, dimension_names=['x', 'y'])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: too many dimension names')
        block
            type(zarr_group) :: g
            call zarr_create_group(mem, g, stat, zarr_format=1)
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: group format 1')
        end block

        ! fill values of every kind
        call zarr_create_array(mem, a, 'complex128', [1], [1], stat, fill_value=(1.5_real64, -2.0_real64))
        md = a%metadata()
        call check(all(md%fill_value == transfer((1.5_real64, -2.0_real64), [0_int8])), 'fill: complex128')
        call zarr_create_array(mem, a, 'complex64', [1], [1], stat, overwrite=.true., &
                               fill_value=(0.5_real32, 1.0_real32))
        md = a%metadata()
        call check(all(md%fill_value == transfer((0.5_real32, 1.0_real32), [0_int8])), 'fill: complex64')
        call zarr_create_array(mem, a, 'float16', [1], [1], stat, overwrite=.true., fill_value=1.0_real32)
        md = a%metadata()
        call check(all(md%fill_value == [0_int8, 60_int8]), 'fill: float16 from a real')
        call zarr_create_array(mem, a, 'bool', [1], [1], stat, overwrite=.true., fill_value=.true.)
        md = a%metadata()
        call check(all(md%fill_value == [1_int8]), 'fill: bool')
        call zarr_create_array(mem, a, 'uint16', [1], [1], stat, overwrite=.true., fill_value=65535_int32)
        md = a%metadata()
        call check(all(md%fill_value == [-1_int8, -1_int8]), 'fill: uint16 maximum')
        call zarr_create_array(mem, a, 'int64', [1], [1], stat, overwrite=.true., fill_value=-5_int16)
        md = a%metadata()
        call check(all(md%fill_value == transfer(-5_int64, [0_int8])), 'fill: int64 from int16')
        call zarr_create_array(mem, a, 'float32', [1], [1], stat, overwrite=.true., fill_value=-huge(1.0_real64))
        md = a%metadata()
        call check(all(md%fill_value == transfer(int(z'FF800000', int32), [0_int8])), 'fill: overflow to -inf')
        call zarr_create_array(mem, a, 'float32', [1], [1], stat, overwrite=.true., fill_value=1_int8)
        md = a%metadata()
        call check(all(md%fill_value == transfer(1.0_real32, [0_int8])), 'fill: float from an integer')
        call mem%destroy()

        ! a corrupt chunk: uncompressed, then compressed
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [4], [2], stat, compressors=zarr_no_codecs())
        call mem%set('c/1', [1_int8, 2_int8, 3_int8], stat)
        call a%read(x, stat, msg)
        call check(stat == ZARR_ERR_CORRUPT .and. index(msg, '3 bytes instead of 8') > 0, 'read: corrupt chunk')
        call a%write(x(1:1), stat, start=[4_int64])
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'write: corrupt chunk under a partial write')
        call zarr_create_array(mem, a, 'int32', [4], [2], stat, overwrite=.true.)
        call mem%set('c/1', [1_int8, 2_int8, 3_int8], stat)
        call a%read(x, stat, msg)
        call check(stat == ZARR_ERR_CORRUPT .and. index(msg, 'c/1') > 0 .and. index(msg, 'zstd') > 0, &
                   'read: corrupt compressed chunk')
        call mem%destroy()

        ! codecs that are not supported: opening works, data does not, and
        ! arrays with them are not created
        call zarr_open_array(data_dir // 'v3/sharding.zarr', a, stat)
        md = a%metadata()
        md%codecs(1)%name = 'zarr_fortran_unknown'
        mem = zarr_memory_store()
        call mem%set('zarr.json', zarr_text_to_bytes('{"zarr_format": 3, "node_type": "array", ' // &
            '"shape": [4], "data_type": "int32", "chunk_grid": {"name": "regular", "configuration": ' // &
            '{"chunk_shape": [2]}}, "chunk_key_encoding": {"name": "default"}, "fill_value": 0, ' // &
            '"codecs": [{"name": "zarr_fortran_unknown"}]}'), stat)
        call zarr_open_array(mem, a, stat)
        call assert_equal(stat, ZARR_OK, 'codecs: array with an unknown codec opens')
        call a%read(x, stat, msg)
        call check(stat == ZARR_ERR_UNSUPPORTED .and. index(msg, 'zarr_fortran_unknown') > 0, &
                   'codecs: reading is refused')
        call mem%destroy()
        mem = zarr_memory_store()
        call zarr_create_array(mem, b, md, stat, msg)
        call check(stat == ZARR_ERR_UNSUPPORTED .and. index(msg, 'zarr_fortran_unknown') > 0, &
                   'codecs: creating is refused')
        call check(mem%size() == 0, 'codecs: and nothing was written')
        call mem%destroy()

        ! v3 with a bytes codec missing its endianness, or two of them
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int16', [2], [2], stat)
        md = a%metadata()
        deallocate(md%codecs(1)%configuration)
        call zarr_create_array(mem, a, md, stat, msg, overwrite=.true.)
        call check(stat == ZARR_ERR_METADATA .and. index(msg, 'endian') > 0, 'codecs: bytes without endian')
        md%codecs = [md%codecs(1), md%codecs(1)]
        md%codecs(1)%configuration = '{"endian": "little"}'
        md%codecs(2)%configuration = '{"endian": "little"}'
        call zarr_create_array(mem, a, md, stat, msg, overwrite=.true.)
        call check(stat == ZARR_ERR_METADATA .and. index(msg, 'another') > 0, 'codecs: two bytes codecs')
        md%node_type = ZARR_NODE_GROUP
        call zarr_create_array(mem, a, md, stat, overwrite=.true.)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'create: group metadata for an array')
        call mem%destroy()

        ! v2: a filter; no .zattrs
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int16', [2], [2], stat, zarr_format=2, filters=[zarr_delta()])
        call assert_equal(stat, ZARR_OK, 'v2: an array with a delta filter')
        call a%write_bytes([0_int64], [2_int64], [5_int8, 0_int8, -7_int8, -1_int8], stat, msg)
        call assert_equal(stat, ZARR_OK, 'v2: delta filter writes')
        call mem%delete('.zattrs', stat)
        call zarr_open_array(mem, a, stat)
        call assert_equal(stat, ZARR_OK, 'v2: an array without .zattrs opens')
        call mem%destroy()

        ! every typed read and write checks the type
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'float16', [1], [1], stat, fill_value=-5_int64)
        call typed_refusals(a)
        call mem%destroy()

        ! path variants
        call zarr_create_array(scratch // '/p64.zarr', a, 'int8', [2_int64], [2_int64], stat)
        call assert_equal(stat, ZARR_OK, 'create: at a path, int64 shapes')
        md = a%metadata()
        call zarr_create_array(scratch // '/pmd.zarr', b, md, stat)
        call assert_equal(stat, ZARR_OK, 'create: at a path, from metadata')
        block
            type(zarr_group) :: g
            call zarr_create_group(scratch // '/g64.zarr', g, stat)
            call g%create_array('x', a, 'int8', [2_int64], [1_int64], stat)
            call check(stat == ZARR_OK .and. all(a%chunks() == [1_int64]), 'create: in a group, int64 shapes')
        end block
    end subroutine test_errors

end program test_nodes
