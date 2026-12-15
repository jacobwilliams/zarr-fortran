!> Stores (memory, directory and ZIP) through the common interface, the ZIP
!> store's own behaviour and zarr-python's ZIP archives, and the
!> operating-system layer (listing and deleting directories).
program test_store
    use zarr
    use zarr_os
    use zarr_assert
    use zip_fortran, only: zip_archive, zip_entry, zip_method_stored
    use zip_os, only: zip_make_dirs
    implicit none

    character(len=*), parameter :: scratch = 'build/test-zarr-fortran/test_store'
    type(zarr_memory_store) :: mem
    type(zarr_zip_store) :: zip
    integer :: stat

    call zarr_remove_tree(scratch, stat)
    call assert_equal(stat, ZARR_OK, 'scratch directory cleared')

    mem = zarr_memory_store()
    call common_behaviour(mem, 'memory')
    call memory_only()
    call common_behaviour(zarr_directory_store(scratch // '/dir'), 'directory')
    call directory_only()
    call zip_make_dirs(scratch, stat)
    call zip%open(scratch // '/common.zip', stat, mode='w')
    call assert_equal(stat, ZARR_OK, 'zip: open a new archive')
    call common_behaviour(zip, 'zip')
    call zip%close(stat)
    call assert_equal(stat, ZARR_OK, 'zip: close')
    call zip_only()
    call zip_fixtures()
    call os_layer()
    call key_helpers()
    call mem%destroy()
    call zarr_remove_tree(scratch, stat)
    call assert_summary()

contains

    !> Bytes 1, 2, ..., n.
    function bytes(n) result(b)
        integer, intent(in) :: n  !! how many
        integer(int8), allocatable :: b(:)
        integer :: i
        b = [(int(i, int8), i = 1, n)]
    end function bytes

    !> Names of a list of strings joined with commas.
    function joined(list) result(s)
        type(zarr_string), intent(in) :: list(:)  !! the strings
        character(len=:), allocatable :: s
        integer :: i
        s = ''
        do i = 1, size(list)
            if (i > 1) s = s // ','
            s = s // list(i)%s
        end do
    end function joined

    !> What every store must do.
    subroutine common_behaviour(store, label)
        class(zarr_store), intent(in) :: store  !! an empty store
        character(len=*), intent(in) :: label  !! store name for messages
        integer(int8), allocatable :: v(:)
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        character(len=:), allocatable :: msg
        integer :: stat

        call store%get('missing', v, stat, msg)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, label // ': missing key')
        call check(index(msg, 'missing') > 0, label // ': message names the key')
        call check(.not. store%exists('missing'), label // ': missing key does not exist')

        call store%set('a/b/c', bytes(10), stat)
        call assert_equal(stat, ZARR_OK, label // ': set a nested key')
        call check(store%exists('a/b/c'), label // ': it exists')
        call check(.not. store%exists('a/b'), label // ': its prefix is not a key')
        call store%get('a/b/c', v, stat)
        call assert_equal(v, bytes(10), label // ': get returns the value')

        call store%set('a/b/c', bytes(3), stat)
        call store%get('a/b/c', v, stat)
        call assert_equal(v, bytes(3), label // ': set replaces the value')

        call store%set('a/b/c', bytes(10), stat)
        call store%get_range('a/b/c', 2_int64, 3_int64, v, stat)
        call assert_equal(v, [3_int8, 4_int8, 5_int8], label // ': range in the middle')
        call store%get_range('a/b/c', 8_int64, 5_int64, v, stat)
        call assert_equal(v, [9_int8, 10_int8], label // ': range cut at the end')
        call store%get_range('a/b/c', 4_int64, -1_int64, v, stat)
        call assert_equal(v, [5_int8, 6_int8, 7_int8, 8_int8, 9_int8, 10_int8], label // ': range to the end')
        call store%get_range('a/b/c', -3_int64, 99_int64, v, stat)
        call assert_equal(v, [8_int8, 9_int8, 10_int8], label // ': suffix')
        call store%get_range('a/b/c', -30_int64, 0_int64, v, stat)
        call assert_equal(v, bytes(10), label // ': suffix longer than the value')
        call store%get_range('a/b/c', 20_int64, 2_int64, v, stat)
        call assert_equal(size(v), 0, label // ': range past the end is empty')
        call store%get_range('nothing', 0_int64, 2_int64, v, stat)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, label // ': range of a missing key')

        call store%set('empty', [integer(int8) ::], stat)
        call store%get('empty', v, stat)
        call check(stat == ZARR_OK .and. size(v) == 0, label // ': empty value')

        call store%set('a/x', bytes(1), stat)
        call store%set('a/y/z', bytes(1), stat)
        call store%set('a/b/d', bytes(1), stat)
        call store%list_dir('a', keys, prefixes, stat)
        call assert_equal(stat, ZARR_OK, label // ': list a')
        call assert_equal(joined(keys), 'x', label // ': keys of a')
        call assert_equal(joined(prefixes), 'b,y', label // ': prefixes of a')
        call store%list_dir('', keys, prefixes, stat)
        call assert_equal(joined(keys), 'empty', label // ': keys at the top')
        call assert_equal(joined(prefixes), 'a', label // ': prefixes at the top')
        call store%list_dir('a/b', keys, prefixes, stat)
        call assert_equal(joined(keys), 'c,d', label // ': keys of a/b')
        call store%list_dir('nowhere', keys, prefixes, stat)
        call check(stat == ZARR_OK .and. size(keys) + size(prefixes) == 0, label // ': listing nowhere is empty')

        call store%delete('a/x', stat)
        call assert_equal(stat, ZARR_OK, label // ': delete')
        call check(.not. store%exists('a/x'), label // ': deleted key is gone')
        call store%delete('a/x', stat)
        call assert_equal(stat, ZARR_OK, label // ': deleting again is fine')

        call store%delete_prefix('a/b', stat)
        call assert_equal(stat, ZARR_OK, label // ': delete a prefix')
        call check(.not. store%exists('a/b/c') .and. .not. store%exists('a/b/d'), label // ': keys below are gone')
        call check(store%exists('a/y/z'), label // ': other keys stay')
        call store%delete_prefix('', stat)
        call store%list_dir('', keys, prefixes, stat)
        call check(size(keys) + size(prefixes) == 0, label // ': delete everything')
        call check(len(store%describe('k')) > 0, label // ': describe')
    end subroutine common_behaviour

    !> ZIP store: modes, closing and reopening, what is written, errors.
    subroutine zip_only()
        type(zarr_zip_store) :: z, copy
        type(zip_archive) :: archive
        type(zip_entry) :: e
        integer(int8), allocatable :: v(:)
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        character(len=:), allocatable :: msg, path
        integer :: i

        path = scratch // '/only.zip'
        call z%open(path, stat, msg, mode='w')
        copy = z
        call copy%set('zarr.json', bytes(5), stat)
        call z%set('a/c/0', bytes(7), stat)
        call z%set('a/c/0', bytes(3), stat)
        call z%set('a/c/1', bytes(2), stat)
        call z%get('zarr.json', v, stat)
        call assert_equal(v, bytes(5), 'zip: copies share the archive')
        call z%get('a/c/0', v, stat)
        call assert_equal(v, bytes(3), 'zip: read back before closing')
        call z%close(stat)
        call check(.not. z%is_open(), 'zip: is_open after close')

        ! what zarr-python's ZipStore writes: stored entries, one per key
        call archive%open(path)
        call assert_equal(archive%count(), 3, 'zip: one entry per key, replaced values included once')
        do i = 1, archive%count()
            call archive%get_entry(i, e)
            call check(e%method == zip_method_stored, 'zip: entry ' // e%name // ' stored')
        end do
        call archive%close()

        call z%open(path, stat, msg)
        call assert_equal(stat, ZARR_OK, 'zip: reopen for reading')
        call z%get('a/c/0', v, stat)
        call assert_equal(v, bytes(3), 'zip: value after reopening')
        call z%list_dir('a/c', keys, prefixes, stat)
        call assert_equal(joined(keys), '0,1', 'zip: list')
        call z%set('x', bytes(1), stat, msg)
        call check(stat == ZARR_ERR_ARGUMENT .and. index(msg, 'reading only') > 0, 'zip: read-only refuses set')
        call z%delete('a/c/0', stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'zip: read-only refuses delete')
        call z%open(path, stat, msg)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'zip: open twice')
        call z%close(stat)

        call z%open(path, stat, msg, mode='a')
        call assert_equal(stat, ZARR_OK, 'zip: open to change')
        call z%set('a/c/1', bytes(9), stat)
        call z%delete('zarr.json', stat)
        call z%delete_prefix('nothing', stat)
        call z%close(stat)
        call z%open(path, stat, msg)
        call z%get('a/c/1', v, stat)
        call assert_equal(v, bytes(9), 'zip: changed value kept')
        call check(.not. z%exists('zarr.json'), 'zip: deleted key gone')
        call check(z%exists('a/c/0'), 'zip: other keys kept')
        call z%close(stat)

        ! mode 'w' replaces the archive; mode 'a' starts one if there is none
        call z%open(path, stat, msg, mode='w')
        call z%close(stat)
        call z%open(path, stat, msg)
        call z%list_dir('', keys, prefixes, stat)
        call check(size(keys) + size(prefixes) == 0, 'zip: mode w starts empty')
        call z%close(stat)
        call archive%open(path)
        call assert_equal(archive%count(), 0, 'zip: an empty store leaves an empty archive')
        call archive%close()
        call z%open(path, stat, msg, mode='a')
        call assert_equal(stat, ZARR_OK, 'zip: mode a on an empty archive')
        call z%set('k', bytes(6), stat)
        call assert_equal(stat, ZARR_OK, 'zip: add to an empty archive')
        call z%close(stat)
        call z%open(path, stat, msg)
        call z%list_dir('', keys, prefixes, stat)
        call assert_equal(joined(keys), 'k', 'zip: only the key added to an empty archive')
        call z%close(stat)
        call z%open(scratch // '/new.zip', stat, msg, mode='a')
        call z%set('k', bytes(4), stat)
        call z%close(stat)
        call z%open(scratch // '/new.zip', stat, msg)
        call z%get('k', v, stat)
        call assert_equal(v, bytes(4), 'zip: mode a on a new file')
        call z%close(stat)

        ! errors
        call z%open(scratch // '/missing.zip', stat, msg)
        call check(stat == ZARR_ERR_NOT_FOUND .and. index(msg, 'missing.zip') > 0, 'zip: missing archive')
        call z%open(scratch // '/dir', stat, msg, mode='x')
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'zip: unknown mode')
        open(newunit=i, file=scratch // '/not.zip', status='replace', access='stream')
        write(i) 'not a zip archive'
        close(i)
        call z%open(scratch // '/not.zip', stat, msg)
        call assert_equal(stat, ZARR_ERR_IO, 'zip: not an archive')
        call z%get('k', v, stat, msg)
        call check(stat == ZARR_ERR_ARGUMENT .and. index(msg, 'not open') > 0, 'zip: use when not open')
        call check(.not. z%exists('k'), 'zip: nothing exists when not open')
        call check(index(z%describe('k'), 'not open') > 0, 'zip: describe when not open')
    end subroutine zip_only

    !> zarr-python's ZIP archives read, and hierarchies written into new
    !> ones read back.
    subroutine zip_fixtures()
        type(zarr_zip_store) :: z
        type(zarr_group) :: g
        type(zarr_array) :: a, b
        character(len=:), allocatable :: msg, title, names(:)
        integer(int32) :: x(5, 7)
        real(real64) :: y(6, 4), y2(6, 4)
        integer :: fmt, i
        character(len=1) :: f

        do fmt = 2, 3
            f = achar(48 + fmt)
            call z%open('test/data/zip/v' // f // '.zip', stat, msg)
            call assert_equal(stat, ZARR_OK, 'zip v' // f // ': fixture opens')
            call zarr_open_group(z, g, stat, msg)
            call assert_equal(stat, ZARR_OK, 'zip v' // f // ': group')
            call g%get_attribute('title', title, stat)
            call assert_equal(title, 'zip', 'zip v' // f // ': attributes')
            call g%members(names, stat)
            call check(size(names) == 2, 'zip v' // f // ': members')
            call g%open_array('a', a, stat, msg)
            call a%read(x, stat, msg)
            call check(stat == ZARR_OK .and. all(x == reshape([(i, i = 1, 35)], [5, 7])), 'zip v' // f // ': a')
            call g%open_array('sub/b', b, stat, msg)
            call b%read(y, stat, msg)
            call check(stat == ZARR_OK .and. all(y == reshape([(real(i, real64), i = 1, 24)], [6, 4])), &
                       'zip v' // f // ': sub/b')
            call z%close(stat)

            ! the same hierarchy written by the library, then read back
            call z%open(scratch // '/written' // f // '.zip', stat, msg, mode='w')
            call zarr_create_group(z, g, stat, msg, zarr_format=fmt)
            call g%set_attribute('title', 'zip', stat)
            call g%create_array('a', a, 'int32', [5, 7], [2, 3], stat, msg)
            call a%write(x, stat, msg)
            if (fmt == 3) then
                call g%create_array('sub/b', b, 'float64', [6, 4], [2, 2], stat, msg, shards=[6, 2], &
                                    compressors=zarr_no_codecs())
            else
                call g%create_array('sub/b', b, 'float64', [6, 4], [2, 2], stat, msg, compressors=zarr_no_codecs())
            end if
            call b%write(y, stat, msg)
            ! partial writes rewrite entries
            call b%write([-1.0_real64], stat, msg, start=[2_int64, 2_int64], count=[1_int64, 1_int64])
            call z%close(stat, msg)
            call assert_equal(stat, ZARR_OK, 'zip v' // f // ': written')
            call z%open(scratch // '/written' // f // '.zip', stat, msg)
            call zarr_open_group(z, g, stat, msg)
            call g%open_array('sub/b', b, stat, msg)
            y2 = 0
            call b%read(y2, stat, msg)
            y(2, 2) = -1
            call check(stat == ZARR_OK .and. all(y2 == y), 'zip v' // f // ': read back')
            call z%close(stat)
        end do
    end subroutine zip_fixtures

    !> Memory store: sharing between copies, size, growth, destroy.
    subroutine memory_only()
        type(zarr_memory_store) :: a, b, never
        integer(int8), allocatable :: v(:)
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        character(len=:), allocatable :: msg
        character(len=12) :: key
        integer :: i, stat
        logical :: ok

        a = zarr_memory_store()
        b = a
        call b%set('k', bytes(2), stat)
        call a%get('k', v, stat)
        call assert_equal(v, bytes(2), 'memory: copies share their data')
        call assert_equal(a%size(), 1, 'memory: size')

        do i = 1, 2000                       ! enough to grow the table several times
            write(key, '(a,i0)') 'many/', i
            call a%set(trim(key), [int(mod(i, 100), int8)], stat)
        end do
        call assert_equal(a%size(), 2001, 'memory: 2001 keys')
        ok = .true.
        do i = 1, 2000
            write(key, '(a,i0)') 'many/', i
            call a%get(trim(key), v, stat)
            ok = ok .and. stat == ZARR_OK .and. v(1) == int(mod(i, 100), int8)
        end do
        call check(ok, 'memory: every key found after growing')
        call a%list_dir('many', keys, prefixes, stat)
        call assert_equal(size(keys), 2000, 'memory: list 2000 keys')
        call a%delete_prefix('many', stat)
        call assert_equal(a%size(), 1, 'memory: delete_prefix removes them')
        call a%destroy()
        call assert_equal(a%size(), 0, 'memory: destroyed')

        call never%set('k', bytes(1), stat, msg)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'memory: a store never created refuses set')
        call check(index(msg, 'zarr_memory_store()') > 0, 'memory: message says how to create one')
        call never%get('k', v, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'memory: ... and get')
        call never%delete('k', stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'memory: ... and delete')
        call never%list_dir('', keys, prefixes, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'memory: ... and list_dir')
        call never%delete_prefix('', stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'memory: ... and delete_prefix')
        call check(.not. never%exists('k'), 'memory: ... and has no keys')
        call check(index(never%describe('k'), 'never created') > 0, 'memory: describe says so')
    end subroutine memory_only

    !> Directory store: files on disk, trailing separators, partial files.
    subroutine directory_only()
        type(zarr_directory_store) :: s
        integer(int8), allocatable :: v(:)
        type(zarr_string), allocatable :: keys(:), prefixes(:)
        character(len=4096) :: cwd
        integer :: stat, unit

        s = zarr_directory_store(scratch // '/files///')
        call s%set('x/y', bytes(4), stat)
        call check(file_exists(scratch // '/files/x/y'), 'directory: the key is a file')
        call read_file_bytes(scratch // '/files/x/y', v)
        call assert_equal(v, bytes(4), 'directory: with the value')
        call check(.not. file_exists(scratch // '/files/x/y.partial'), 'directory: no partial file left')
        call assert_equal(s%describe('x/y'), '"' // scratch // '/files/x/y"', 'directory: describe')

        ! A leftover partial file is not a key.
        open(newunit=unit, file=scratch // '/files/x/z.partial', status='replace')
        close(unit)
        call s%list_dir('x', keys, prefixes, stat)
        call assert_equal(joined(keys), 'y', 'directory: partial files are not listed')

        call s%get('x', v, stat)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'directory: a directory is not a key')
        call s%delete('x', stat)
        call assert_equal(stat, ZARR_OK, 'directory: deleting a directory key does nothing')
        call check(zarr_is_directory(scratch // '/files/x'), 'directory: ... and leaves it')
        call s%set('x', bytes(2), stat)
        call assert_equal(stat, ZARR_ERR_IO, 'directory: a key cannot replace a directory')
        call check(.not. file_exists(scratch // '/files/x.partial'), 'directory: ... and leaves no partial file')
        call check(file_exists(scratch // '/files/x/y'), 'directory: ... or harm what it holds')

        ! A store whose directory cannot be created: its root is a file.
        s = zarr_directory_store('fpm.toml')
        call s%set('k', bytes(1), stat)
        call assert_equal(stat, ZARR_ERR_IO, 'directory: writing where no directory can be made')

        ! An absolute path: the directories above the store (such as /home or
        ! /Users) need not be writable.
        call get_environment_variable('PWD', cwd, status=stat)
        if (stat == 0) then
            s = zarr_directory_store(trim(cwd) // '/' // scratch // '/absolute')
            call s%set('c/0/0', bytes(3), stat)
            call assert_equal(stat, ZARR_OK, 'directory: an absolute path below read-only directories')
            call check(file_exists(scratch // '/absolute/c/0/0'), 'directory: ... makes the missing ones')
        end if

        s = zarr_directory_store('')
        call assert_equal(s%describe('k'), '"k"', 'directory: empty root is the current directory')
        s = zarr_directory_store('/')
        call assert_equal(s%describe('k'), '"/k"', 'directory: root /')
    end subroutine directory_only

    !> Listing and deleting directories.
    subroutine os_layer()
        type(zarr_string), allocatable :: names(:)
        character(len=:), allocatable :: msg
        integer :: stat, unit

        call check(zarr_is_directory('.'), 'os: . is a directory')
        call check(.not. zarr_is_directory('fpm.toml'), 'os: a file is not a directory')
        call check(.not. zarr_is_directory(scratch // '/none'), 'os: a missing path is not a directory')

        call zarr_list_directory('test/data/v3/int32_uncompressed.zarr', names, stat)
        call assert_equal(stat, ZARR_OK, 'os: list a fixture')
        call zarr_sort_strings(names)
        call assert_equal(joined(names), 'c,zarr.json', 'os: its entries, without . and ..')

        call zarr_list_directory('test/data/v3', names, stat)
        call check(stat == ZARR_OK .and. size(names) > 40, 'os: a long listing')
        call check(any([(names(unit)%s == 'rank3.zarr', unit = 1, size(names))]), 'os: ... with every entry')

        call zarr_list_directory(scratch // '/none', names, stat, msg)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'os: listing a missing directory')
        call check(index(msg, 'none') > 0, 'os: message names it')

        call zarr_remove_tree(scratch // '/none', stat)
        call assert_equal(stat, ZARR_OK, 'os: removing a missing path is fine')
        open(newunit=unit, file=scratch // '/lone', status='replace')
        close(unit)
        call zarr_remove_tree(scratch // '/lone', stat)
        call check(stat == ZARR_OK .and. .not. file_exists(scratch // '/lone'), 'os: remove a single file')
    end subroutine os_layer

    !> Key helpers of zarr_store_base.
    subroutine key_helpers()
        integer(int64) :: first, last
        call assert_equal(zarr_key_join('', 'b'), 'b', 'join: empty first')
        call assert_equal(zarr_key_join('a', ''), 'a', 'join: empty second')
        call assert_equal(zarr_key_join('a', 'b/c'), 'a/b/c', 'join')
        call assert_equal(zarr_key_parent('a/b/c'), 'a/b', 'parent')
        call assert_equal(zarr_key_parent('a'), '', 'parent of a top-level key')
        call zarr_byte_range(10_int64, 3_int64, 4_int64, first, last)
        call check(first == 3 .and. last == 7, 'byte range')
        call assert_equal(zarr_bytes_to_text(zarr_text_to_bytes('héllo')), 'héllo', 'text and bytes round trip')
        call assert_equal(zarr_text_to_bytes('A~'), [65_int8, 126_int8], 'text to bytes')
    end subroutine key_helpers

end program test_store
