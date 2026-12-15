!> Error paths and API variants the other suites leave out: a store that
!> fails on purpose under reads and writes (plain, sharded, strings,
!> consolidated metadata), codecs that fail inside a write, damaged inner
!> chunks under a partial write, typed selections and text requests that
!> must be refused, character fill values, the `int32` and path forms of
!> the creation procedures, and errors in chunks read and written in parallel.
program test_errors
    use zarr
    use zarr_os, only: zarr_remove_tree
    use counting_store
    use zarr_assert
    implicit none

    character(len=*), parameter :: scratch = 'build/test-zarr-fortran/test_errors'
    integer :: stat

    call zarr_remove_tree(scratch, stat)
    call store_failures()
    call codec_failures()
    call selections()
    call text_requests()
    call fill_values()
    call creation_forms()
    call parallel_failures()
    call zarr_remove_tree(scratch, stat)
    call assert_summary()

contains

    !> True if `msg` is allocated and contains `part`.
    logical function says(msg, part)
        character(len=:), allocatable, intent(in) :: msg  !! the error message
        character(len=*), intent(in) :: part  !! text it should contain
        says = .false.
        if (allocated(msg)) says = index(msg, part) > 0
    end function says

    !> Reads and writes whose store fails: the error and its message come
    !> back, for plain, sharded and string arrays and consolidated metadata.
    subroutine store_failures()
        type(zarr_counting_store) :: cs
        type(zarr_array) :: a
        type(zarr_group) :: g
        real(real64) :: x(6)
        integer(int32) :: i(8)
        character(len=3) :: t(4)
        character(len=:), allocatable :: msg
        integer :: fmt

        do fmt = 2, 3
            allocate(cs%inner, source=zarr_memory_store())
            if (allocated(fail_on)) deallocate(fail_on)
            call zarr_create_array(cs, a, 'float64', [6], [4], stat, zarr_format=fmt)
            x = [1, 2, 3, 4, 5, 6]
            call a%write(x, stat)
            call assert_equal(stat, ZARR_OK, 'store: write')
            fail_on = merge('c/0', '0  ', fmt == 3)
            fail_on = trim(fail_on)
            call a%read(x, stat, msg)
            call assert_equal(stat, ZARR_ERR_IO, 'store: read fails with the store')
            call check(says(msg, 'failure on purpose'), 'store: ... with its message')
            call a%write(x(1:2), stat, msg, start=[2_int64], count=[2_int64])
            call assert_equal(stat, ZARR_ERR_IO, 'store: partial write fails reading the chunk')
            call a%write(x, stat, msg)
            call assert_equal(stat, ZARR_ERR_IO, 'store: whole write fails writing the chunk')
            deallocate(fail_on)

            call zarr_create_array(cs, a, 'string', [4], [2], stat, zarr_format=fmt, overwrite=.true.)
            t = ['abc', 'de ', 'f  ', '   ']
            call a%write(t, stat)
            call assert_equal(stat, ZARR_OK, 'store: write strings')
            fail_on = trim(merge('c/0', '0  ', fmt == 3))
            call a%read(t, stat, msg)
            call assert_equal(stat, ZARR_ERR_IO, 'store: string read fails with the store')
            call a%write(t(1:1), stat, msg, start=[2_int64], count=[1_int64])
            call assert_equal(stat, ZARR_ERR_IO, 'store: partial string write fails with the store')
            deallocate(fail_on)

            call zarr_create_group(cs, g, stat, zarr_format=fmt, overwrite=.true.)
            call g%create_array('child', a, 'int32', [2], [2], stat)
            call zarr_consolidate_metadata(cs, stat)
            call assert_equal(stat, ZARR_OK, 'store: consolidate')
            fail_on = trim(merge('zarr.json ', '.zmetadata', fmt == 3))
            call zarr_open_group(cs, g, stat, msg)
            call assert_equal(stat, ZARR_ERR_IO, 'store: consolidated metadata that cannot be read')
            deallocate(fail_on)
            call zarr_open_group(cs, g, stat)
            call assert_equal(stat, ZARR_OK, 'store: ... and can again')
            call g%open_array('child', a, stat)
            call assert_equal(stat, ZARR_OK, 'store: a member without attributes from consolidated metadata')

            deallocate(cs%inner)
        end do

        ! sharded: the shard cannot be read, for a read or a partial write
        allocate(cs%inner, source=zarr_memory_store())
        call zarr_create_array(cs, a, 'int32', [8], [2], stat, shards=[4])
        i = [1, 2, 3, 4, 5, 6, 7, 8]
        call a%write(i, stat)
        call assert_equal(stat, ZARR_OK, 'store: write shards')
        fail_on = 'c/'
        call a%read(i, stat, msg)
        call assert_equal(stat, ZARR_ERR_IO, 'store: sharded read fails with the store')
        call a%write(i(1:1), stat, msg, start=[2_int64], count=[1_int64])
        call assert_equal(stat, ZARR_ERR_IO, 'store: partial shard write fails with the store')
        deallocate(fail_on)
        deallocate(cs%inner)
    end subroutine store_failures

    !> A codec that cannot encode the values fails the write and names the
    !> chunk; a damaged inner chunk fails a partial write into its shard.
    subroutine codec_failures()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        real(real64) :: x(4)
        integer(int32) :: i(8)
        integer(int8), allocatable :: shard(:)
        character(len=:), allocatable :: msg
        integer :: fmt

        do fmt = 2, 3
            mem = zarr_memory_store()
            call zarr_create_array(mem, a, 'float64', [4], [4], stat, zarr_format=fmt, &
                                   filters=[zarr_fixedscaleoffset(1.0_real64, 0.0_real64, 'uint8')])
            call assert_equal(stat, ZARR_OK, 'codec: create')
            x = [1, 2, 3, 1000]
            call a%write(x, stat, msg)
            call check(stat /= ZARR_OK, 'codec: 1000 does not fit uint8')
            call check(says(msg, 'chunk'), 'codec: ... and the message names the chunk')
            call mem%destroy()
        end do

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [8], [2], stat, shards=[8], compressors=[zarr_gzip()])
        i = [1, 2, 3, 4, 5, 6, 7, 8]
        call a%write(i, stat)
        call mem%get('c/0', shard, stat)
        call assert_equal(stat, ZARR_OK, 'codec: the shard')
        shard(1:4) = 0
        call mem%set('c/0', shard, stat)
        call a%write(i(1:1), stat, msg, start=[2_int64], count=[1_int64])
        call check(stat /= ZARR_OK, 'codec: a damaged inner chunk fails a partial write')
        call check(says(msg, 'inner chunk'), 'codec: ... naming the inner chunk')
        call mem%destroy()
    end subroutine codec_failures

    !> `start` and `count` of the wrong rank; a buffer of another rank
    !> whose size does not match.
    subroutine selections()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        real(real64) :: x(6), y(2, 2)
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'float64', [6], [3], stat)
        x = 1
        call a%write(x, stat, start=[1_int64, 1_int64])
        call assert_equal(stat, ZARR_ERR_SELECTION, 'selection: start of rank 2')
        call a%read(x, stat, count=[6_int64, 1_int64])
        call assert_equal(stat, ZARR_ERR_SELECTION, 'selection: count of rank 2')
        call a%read(y, stat)
        call assert_equal(stat, ZARR_ERR_SELECTION, 'selection: 4 elements of rank 2 for 6')
        call a%write(x, stat)
        call a%read(y, stat, start=[3_int64])
        call assert_equal(stat, ZARR_OK, 'selection: 4 elements of rank 2 from the third on')
        call check(all(y == 1), 'selection: ... read')
        call mem%destroy()
    end subroutine selections

    !> Text requests that must be refused, and fixed-size UTF-32 bytes that
    !> are not text.
    subroutine text_requests()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        character(len=2) :: short(2)
        character(len=5) :: t(2)
        type(zarr_string), allocatable :: items(:)
        integer(int8) :: b(8)
        character(len=:), allocatable :: msg

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'string', [2], [2], stat)
        t = ['hello', 'abc  ']
        call a%write(t, stat)
        call a%read(short, stat, msg)
        call assert_equal(stat, ZARR_ERR_TYPE, 'text: an element longer than the character length')
        call a%read(t(1:1), stat, start=[3_int64])
        call assert_equal(stat, ZARR_ERR_SELECTION, 'text: read outside the array')
        call a%write_bytes([0_int64], [1_int64], [0_int8], stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'text: no bytes for strings of any length')
        allocate(items(3))
        items(1)%s = 'a'; items(2)%s = 'b'; items(3)%s = 'c'
        call a%write_items([0_int64], [2_int64], items, stat, msg)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'text: three strings for two elements')

        call zarr_create_array(mem, a, 'float64', [2], [2], stat, overwrite=.true.)
        call a%write(t, stat)
        call assert_equal(stat, ZARR_ERR_TYPE, 'text: no characters into numbers')

        call zarr_create_array(mem, a, 'U2', [1], [1], stat, overwrite=.true.)
        b = 0
        b(1:4) = transfer(int(z'110000', int32), [0_int8])
        call a%write_bytes([0_int64], [1_int64], b, stat)
        call assert_equal(stat, ZARR_OK, 'text: UTF-32 bytes written')
        call a%read_items([0_int64], [1_int64], items, stat, msg)
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'text: a code point above U+10FFFF')
        call mem%destroy()
    end subroutine text_requests

    !> Character fill values for each text and bytes type, and fill values
    !> of no supported type.
    subroutine fill_values()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        type(zarr_string) :: odd
        character(len=2) :: t(2)
        type(zarr_string), allocatable :: items(:)
        integer :: fmt

        do fmt = 2, 3
            mem = zarr_memory_store()
            call zarr_create_array(mem, a, 'string', [2], [1], stat, fill_value='ab', zarr_format=fmt)
            call assert_equal(stat, ZARR_OK, 'fill: a string')
            t = ['cd', 'ab']
            call a%write(t, stat)
            call check(mem%exists(trim(merge('c/0', '0  ', fmt == 3))), 'fill: a chunk unlike the fill is kept')
            call check(.not. mem%exists(trim(merge('c/1', '1  ', fmt == 3))), 'fill: one equal to it is not')
            call a%read_items([0_int64], [2_int64], items, stat)
            call check(stat == ZARR_OK .and. items(1)%s == 'cd' .and. items(2)%s == 'ab', 'fill: read back')

            call zarr_create_array(mem, a, 'string', [2], [1], stat, fill_value=char(255), zarr_format=fmt, &
                                   overwrite=.true.)
            call assert_equal(stat, ZARR_ERR_TYPE, 'fill: not UTF-8')
            call zarr_create_array(mem, a, 'U2', [2], [1], stat, fill_value='abc', zarr_format=fmt, overwrite=.true.)
            call assert_equal(stat, ZARR_ERR_TYPE, 'fill: longer than U2')
            call zarr_create_array(mem, a, 'S2', [2], [1], stat, fill_value='abc', zarr_format=fmt, overwrite=.true.)
            call assert_equal(stat, ZARR_ERR_TYPE, 'fill: longer than S2')
            call zarr_create_array(mem, a, 'S4', [2], [1], stat, fill_value='ab', zarr_format=fmt, overwrite=.true.)
            call assert_equal(stat, ZARR_OK, 'fill: shorter than S4')
            call zarr_create_array(mem, a, 'variable_length_bytes', [2], [1], stat, fill_value='xy', &
                                   zarr_format=fmt, overwrite=.true.)
            call assert_equal(stat, ZARR_OK, 'fill: bytes of any length')
            odd%s = 'x'
            call zarr_create_array(mem, a, 'int32', [2], [1], stat, fill_value=odd, zarr_format=fmt, overwrite=.true.)
            call assert_equal(stat, ZARR_ERR_ARGUMENT, 'fill: a derived type')
            call mem%destroy()
        end do
    end subroutine fill_values

    !> The `int32` and `int64` forms, with shards, in a store, a group and a
    !> directory; consolidating a directory by its path.
    subroutine creation_forms()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        type(zarr_group) :: g
        integer(int32) :: i(4)

        i = [1, 2, 3, 4]
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [4], [2], stat, shards=[4])
        call assert_equal(stat, ZARR_OK, 'forms: store, int32, shards')
        call zarr_create_array(mem, a, 'int32', [4_int64], [2_int64], stat, overwrite=.true.)
        call assert_equal(stat, ZARR_OK, 'forms: store, int64')
        call zarr_create_group(mem, g, stat, overwrite=.true.)
        call g%create_array('s', a, 'int32', [4], [2], stat, shards=[4])
        call assert_equal(stat, ZARR_OK, 'forms: group, int32, shards')
        call g%create_array('t', a, 'int32', [4_int64], [2_int64], stat)
        call assert_equal(stat, ZARR_OK, 'forms: group, int64')
        call mem%destroy()

        call zarr_create_array(scratch // '/a32', a, 'int32', [4], [2], stat, shards=[4])
        call assert_equal(stat, ZARR_OK, 'forms: path, int32, shards')
        call a%write(i, stat)
        call zarr_create_array(scratch // '/a64', a, 'int32', [4_int64], [2_int64], stat)
        call assert_equal(stat, ZARR_OK, 'forms: path, int64')
        call zarr_create_group(scratch // '/g', g, stat)
        call g%create_array('x', a, 'int32', [4], [2], stat)
        call zarr_consolidate_metadata(scratch // '/g', stat)
        call assert_equal(stat, ZARR_OK, 'forms: consolidate a directory')
        call zarr_open_group(scratch // '/g', g, stat)
        call check(stat == ZARR_OK .and. g%is_consolidated(), 'forms: ... and it is')
    end subroutine creation_forms

    !> A directory store's chunks, and the inner chunks of a shard, are read
    !> and written in parallel. When several fail, the error reported is the
    !> first in grid order, every time.
    subroutine parallel_failures()
        type(zarr_directory_store) :: dir
        type(zarr_array) :: a
        integer(int8), allocatable :: shard(:)
        integer(int32) :: i(64)
        real(real64) :: x(64)
        character(len=:), allocatable :: msg
        integer :: k, rep, worst

        dir = zarr_directory_store(scratch // '/parallel')
        call zarr_create_array(dir, a, 'int32', [64], [2], stat, compressors=[zarr_gzip()])
        i = [(k, k = 1, 64)]
        call a%write(i, stat)
        call assert_equal(stat, ZARR_OK, 'parallel: write 32 chunks')
        do k = 1, 3
            call dir%set('c/' // zarr_itoa(int(10 * k - 5, int64)), [(1_int8, rep = 1, 9)], stat)
        end do
        worst = 0
        do rep = 1, 20
            call a%read(i, stat, msg)
            if (stat /= ZARR_ERR_CORRUPT .or. .not. says(msg, '/c/5"')) worst = rep
        end do
        call assert_equal(worst, 0, 'parallel: chunks 5, 15 and 25 are corrupt; chunk 5 is reported')

        call zarr_create_array(dir, a, 'float64', [64], [2], stat, &
                               filters=[zarr_fixedscaleoffset(1.0_real64, 0.0_real64, 'uint8')], overwrite=.true.)
        call assert_equal(stat, ZARR_OK, 'parallel: create')
        x = [(10 * k, k = 1, 64)]
        worst = 0
        do rep = 1, 20
            call a%write(x, stat, msg)
            if (stat /= ZARR_ERR_ARGUMENT .or. .not. says(msg, '/c/12"')) worst = rep
        end do
        call assert_equal(worst, 0, 'parallel: values over 255 from chunk 12 on; chunk 12 is reported')

        ! One shard: its inner chunks are read in parallel.
        call zarr_create_array(dir, a, 'int32', [64], [2], stat, shards=[64], compressors=[zarr_gzip()], &
                               overwrite=.true.)
        i = [(k, k = 1, 64)]
        call a%write(i, stat)
        call assert_equal(stat, ZARR_OK, 'parallel: write a shard of 32 inner chunks')
        call dir%get('c/0', shard, stat)
        shard(1:size(shard) - 32 * 16 - 4) = 0   ! every inner chunk, not the index
        call dir%set('c/0', shard, stat)
        worst = 0
        do rep = 1, 20
            call a%read(i, stat, msg)
            if (stat == ZARR_OK .or. .not. says(msg, 'inner chunk [0]:')) worst = rep
        end do
        call assert_equal(worst, 0, 'parallel: every inner chunk is corrupt; the first is reported')

        ! Eight shards, written in steps: as when written in turn, the shards
        ! before the first that fails are written, and the rest are not.
        worst = 0
        do rep = 1, 20
            call zarr_create_array(dir, a, 'float64', [64], [2], stat, shards=[8], overwrite=.true., &
                                   filters=[zarr_fixedscaleoffset(1.0_real64, 0.0_real64, 'uint8')])
            call a%write(x, stat, msg)
            if (stat /= ZARR_ERR_ARGUMENT .or. .not. says(msg, '/c/3"')) worst = rep
            if (.not. (dir%exists('c/2') .and. .not. dir%exists('c/3') .and. .not. dir%exists('c/7'))) worst = rep
        end do
        call assert_equal(worst, 0, 'parallel: values over 255 from shard 3 on; shards 0 to 2 are written')
    end subroutine parallel_failures

end program test_errors
