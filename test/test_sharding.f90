!> Sharding (`sharding_indexed`): creating sharded arrays, reading only the
!> bytes a selection needs, partial writes, inner chunks and shards that are
!> left out, codecs around and inside the sharding codec (filters that
!> change the type included), the Morton layout,
!> configuration errors, and damaged shards. (The fixtures written by
!> zarr-python are read in `test_array` and copied in `test_nodes`.)
program test_sharding
    use zarr
    use zarr_codec_base, only: zarr_codec, zarr_chunk_repr
    use counting_store
    use zarr_assert
    implicit none

    integer :: stat
    character(len=:), allocatable :: msg

    call morton()
    call create_and_read()
    call partial_writes()
    call index_at_start()
    call around_and_inside()
    call filters_inside()
    call creation_errors()
    call config_errors()
    call damaged()
    call damaged_whole_shard()
    call assert_summary()

contains

    !> The values 1, 2, ... in an array of this Fortran shape.
    function ramp(n1, n2) result(x)
        integer, intent(in) :: n1  !! first extent
        integer, intent(in) :: n2  !! second extent
        integer(int32) :: x(n1, n2)
        integer :: i
        x = reshape([(int(i, int32), i = 1, n1 * n2)], [n1, n2])
    end function ramp

    !> Morton order matches zarr-python's (`morton_order_coords`).
    subroutine morton()
        call assert_equal(zarr_morton_order([4_int64, 4_int64]), &
            [0_int64, 4_int64, 1_int64, 5_int64, 8_int64, 12_int64, 9_int64, 13_int64, 2_int64, 6_int64, &
             3_int64, 7_int64, 10_int64, 14_int64, 11_int64, 15_int64], 'morton: 4 x 4')
        call assert_equal(zarr_morton_order([3_int64, 5_int64]), &
            [0_int64, 5_int64, 1_int64, 6_int64, 10_int64, 11_int64, 2_int64, 7_int64, 3_int64, 8_int64, &
             12_int64, 13_int64, 4_int64, 9_int64, 14_int64], 'morton: 3 x 5')
        call assert_equal(zarr_morton_order([2_int64, 3_int64, 2_int64]), &
            [0_int64, 6_int64, 2_int64, 8_int64, 1_int64, 7_int64, 3_int64, 9_int64, 4_int64, 10_int64, &
             5_int64, 11_int64], 'morton: 2 x 3 x 2')
        call assert_equal(zarr_morton_order([1_int64, 6_int64]), [0_int64, 1_int64, 2_int64, 3_int64, &
            4_int64, 5_int64], 'morton: a single row')
        call assert_equal(size(zarr_morton_order([integer(int64) ::])), 1, 'morton: 0-d')
    end subroutine morton

    !> A sharded array through `shards=`, and what reads cost.
    subroutine create_and_read()
        type(zarr_counting_store) :: cs
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a, b
        type(zarr_metadata) :: md
        integer(int32) :: x(12, 8), y(12, 8), one(1), box(6, 4), cross(4, 3)

        mem = zarr_memory_store()
        allocate(cs%inner, source=mem)
        ! Fortran shape (12, 8), inner chunks (3, 2), shards (6, 4): 2 x 2
        ! shards of 2 x 2 inner chunks of 6 int32 (24 bytes); the index is
        ! 4 x 16 bytes and a CRC-32C.
        call zarr_create_array(cs, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6, 4], &
                               compressors=zarr_no_codecs())
        call assert_equal(stat, ZARR_OK, 'create: sharded array')
        call assert_equal(a%chunks(), [3_int64, 2_int64], 'create: chunks() are the inner chunks')
        call assert_equal(a%shards(), [6_int64, 4_int64], 'create: shards()')
        md = a%metadata()
        call assert_equal(md%chunks, [4_int64, 6_int64], 'create: the chunk grid is the shards (Zarr order)')
        call assert_equal(size(md%codecs), 1, 'create: one codec')
        call assert_equal(md%codecs(1)%name, 'sharding_indexed', 'create: sharding_indexed')
        call check(index(md%codecs(1)%configuration, '"chunk_shape": [2, 3]') > 0 .and. &
                   index(md%codecs(1)%configuration, '"index_location": "end"') > 0 .and. &
                   index(md%codecs(1)%configuration, 'crc32c') > 0, 'create: configuration as zarr-python writes it')

        x = ramp(12, 8)
        call a%write(x, stat, msg)
        call assert_equal(stat, ZARR_OK, 'write: whole array')
        call assert_equal(mem%size(), 5, 'write: metadata and 4 shards')
        call mem%get('c/0/0', md%fill_value, stat)
        call assert_equal(size(md%fill_value), 4 * 24 + 68, 'write: a shard is its inner chunks and the index')

        ! reopened: the same
        call zarr_open_array(cs, b, stat)
        call assert_equal(b%shards(), [6_int64, 4_int64], 'open: shards()')
        y = 0
        call b%read(y, stat, msg)
        call assert_equal(stat, ZARR_OK, 'read: whole array')
        call check(all(y == x), 'read: every element')

        ! one element: the index and one inner chunk, both ranged
        call reset_counts()
        call b%read(one, stat, msg, start=[5_int64, 3_int64], count=[1_int64, 1_int64])
        call assert_equal(one(1), x(5, 3), 'read: one element')
        call assert_equal(n_gets, 0, 'read one: no whole reads')
        call assert_equal(n_ranges, 2, 'read one: two ranged reads')
        call assert_equal(bytes_read, 68_int64 + 24_int64, 'read one: the index and one inner chunk')

        ! a whole shard: one read
        call reset_counts()
        call b%read(box, stat, msg, start=[7_int64, 5_int64])
        call check(all(box == x(7:12, 5:8)), 'read: a whole shard')
        call assert_equal(n_gets, 1, 'read shard: one whole read')
        call assert_equal(n_ranges, 0, 'read shard: no ranged reads')

        ! across 4 shards, one inner chunk in each: 4 indexes and 4 inner chunks
        call reset_counts()
        call b%read(cross, stat, msg, start=[5_int64, 3_int64])
        call check(all(cross == x(5:8, 3:5)), 'read: across shards')
        call assert_equal(n_ranges, 4 + 4, 'read across: one range per index and inner chunk')
        call mem%destroy()
    end subroutine create_and_read

    !> Partial writes change only what they touch; inner chunks and shards
    !> that hold only the fill value are not stored.
    subroutine partial_writes()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        integer(int32) :: x(12, 8), y(12, 8), z(3, 2)
        integer(int8), allocatable :: before(:), after(:)
        integer :: i, n_diff

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6, 4], &
                               compressors=zarr_no_codecs())
        x = ramp(12, 8)
        call a%write(x, stat, msg)
        call mem%get('c/0/0', before, stat)

        ! one element: same size, 4 bytes change
        call a%write([-1_int32], stat, msg, start=[2_int64, 2_int64], count=[1_int64, 1_int64])
        call assert_equal(stat, ZARR_OK, 'partial: one element')
        call mem%get('c/0/0', after, stat)
        call assert_equal(size(after), size(before), 'partial: shard size unchanged')
        n_diff = 0
        do i = 1, min(size(before), size(after))
            if (before(i) /= after(i)) n_diff = n_diff + 1
        end do
        ! the element (one byte of -1 vs the old value differs at least) and the CRC
        call check(n_diff >= 1 .and. n_diff <= 8, 'partial: only the element and the checksum change')
        x(2, 2) = -1
        call a%read(y, stat)
        call check(all(y == x), 'partial: read back')

        ! an inner chunk of fill values is left out of the shard
        z = 0
        call a%write(z, stat, msg, start=[4_int64, 3_int64])
        call mem%get('c/0/0', after, stat)
        call assert_equal(size(after), size(before) - 24, 'empty inner chunk: left out')
        x(4:6, 3:4) = 0
        call a%read(y, stat)
        call check(all(y == x), 'empty inner chunk: reads as the fill value')

        ! a shard of fill values is deleted
        call a%write(spread(0_int32, 1, 24), stat, msg, start=[7_int64, 5_int64], count=[6_int64, 4_int64])
        call check(.not. mem%exists('c/1/1'), 'empty shard: deleted')
        x(7:12, 5:8) = 0
        call a%read(y, stat)
        call check(all(y == x), 'empty shard: reads as the fill value')

        ! ... unless empty chunks are written
        call a%write(z, stat, msg, start=[1_int64, 5_int64])
        call mem%get('c/1/0', after, stat)
        call assert_equal(size(after), 3 * 24 + 68, 'write_empty_chunks: off, the inner chunk is left out')
        call a%set_write_empty_chunks(.true.)
        call a%write(z, stat, msg, start=[1_int64, 5_int64])
        call mem%get('c/1/0', after, stat)
        call assert_equal(size(after), 4 * 24 + 68, 'write_empty_chunks: on, it is stored')
        call a%set_write_empty_chunks(.false.)

        ! a partial write into a missing shard stores only what it touches
        call a%write([5_int32], stat, msg, start=[12_int64, 8_int64], count=[1_int64, 1_int64])
        call mem%get('c/1/1', after, stat)
        call assert_equal(size(after), 24 + 68, 'new shard: one inner chunk')
        x(12, 8) = 5
        x(1:3, 5:6) = 0
        call a%read(y, stat)
        call check(all(y == x), 'new shard: read back')

        ! compressed inner chunks, partial writes over several shards
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6, 4], overwrite=.true.)
        x = ramp(12, 8)
        call a%write(x, stat)
        call a%write(spread(-7_int32, 1, 20), stat, msg, start=[4_int64, 2_int64], count=[5_int64, 4_int64])
        call assert_equal(stat, ZARR_OK, 'zstd: partial write across shards')
        x(4:8, 2:5) = -7
        call a%read(y, stat)
        call check(all(y == x), 'zstd: read back')
        call mem%destroy()
    end subroutine partial_writes

    !> The index at the start of the shard.
    subroutine index_at_start()
        type(zarr_counting_store) :: cs
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        type(zarr_metadata) :: md
        integer(int32) :: x(12, 8), y(12, 8), one(1)
        integer :: k

        mem = zarr_memory_store()
        allocate(cs%inner, source=mem)
        call zarr_create_array(cs, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6, 4])
        md = a%metadata()
        k = index(md%codecs(1)%configuration, '"end"')
        md%codecs(1)%configuration = md%codecs(1)%configuration(:k - 1) // '"start"' // &
            md%codecs(1)%configuration(k + 5:)
        call zarr_create_array(cs, a, md, stat, msg, overwrite=.true.)
        call assert_equal(stat, ZARR_OK, 'start: created')
        x = ramp(12, 8)
        call a%write(x, stat)
        call a%read(y, stat)
        call check(all(y == x), 'start: read back')
        call reset_counts()
        call a%read(one, stat, msg, start=[10_int64, 7_int64], count=[1_int64, 1_int64])
        call assert_equal(one(1), x(10, 7), 'start: one element')
        call assert_equal(n_ranges, 2, 'start: two ranged reads')
        call a%write([1_int32, 2_int32], stat, msg, start=[3_int64, 4_int64], count=[2_int64, 1_int64])
        x(3:4, 4) = [1, 2]
        call a%read(y, stat)
        call check(all(y == x), 'start: partial write')
        call mem%destroy()
    end subroutine index_at_start

    !> Codecs around the sharding codec, and sharding inside sharding: the
    !> codec then works on whole shards.
    subroutine around_and_inside()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        type(zarr_metadata) :: md

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6, 4], &
                               compressors=zarr_no_codecs())
        md = a%metadata()

        ! a checksum around the shards
        md%codecs = [md%codecs(1), zarr_crc32c()]
        call round_trip(mem, md, 'crc32c around', .false.)
        ! a transpose before the sharding codec (on the transposed shard)
        md%codecs = [zarr_transpose([1, 0]), md%codecs(1)]
        md%codecs(2)%configuration = '{"chunk_shape": [3, 2], "codecs": [{"name": "bytes", ' // &
            '"configuration": {"endian": "little"}}]}'
        call round_trip(mem, md, 'transpose before', .false.)
        ! shards of shards, with zstd inside
        md%codecs = md%codecs(2:2)
        md%codecs(1)%configuration = '{"chunk_shape": [2, 6], "codecs": [{"name": "sharding_indexed", ' // &
            '"configuration": {"chunk_shape": [1, 3], "codecs": [{"name": "bytes", "configuration": ' // &
            '{"endian": "little"}}, {"name": "zstd"}]}}]}'
        call round_trip(mem, md, 'nested', .true.)
        call mem%destroy()

    end subroutine around_and_inside

    !> Create, write, partly overwrite and read an array with metadata `md`.
    subroutine round_trip(mem, md, what, by_inner_chunk)
        type(zarr_memory_store), intent(in) :: mem  !! the store
        type(zarr_metadata), intent(in) :: md  !! the metadata
        character(len=*), intent(in) :: what  !! what is tested, for messages
        logical, intent(in) :: by_inner_chunk  !! the sharding codec is the only codec
        type(zarr_array) :: a
        integer(int32) :: x(12, 8), y(12, 8)
        call zarr_create_array(mem, a, md, stat, msg, overwrite=.true.)
        call assert_equal(stat, ZARR_OK, what // ': created')
        if (stat /= ZARR_OK) then
            write(*, '(4x,a)') msg
            return
        end if
        call assert_equal(size(a%shards()) > 0, by_inner_chunk, what // ': read an inner chunk at a time or not')
        x = ramp(12, 8)
        call a%write(x, stat, msg)
        call assert_equal(stat, ZARR_OK, what // ': written')
        call a%write(spread(0_int32, 1, 6), stat, msg, start=[2_int64, 2_int64], count=[3_int64, 2_int64])
        x(2:4, 2:3) = 0
        y = -1
        call a%read(y, stat, msg)
        call assert_equal(stat, ZARR_OK, what // ': read')
        call check(all(y == x), what // ': every element')
    end subroutine round_trip

    !> A filter that changes the type, inside the shards: the sharding codec
    !> takes the array's own chunks, not what the filter makes of them.
    subroutine filters_inside()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        real(real64) :: x(16), y(16)
        integer :: k
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'float64', [16], [2], stat, msg, shards=[8], &
                               filters=[zarr_fixedscaleoffset(10.0_real64, 0.0_real64, 'uint8')])
        call assert_equal(stat, ZARR_OK, 'filters inside: create, float64 stored as uint8')
        x = [(0.5_real64 * k, k = 1, 16)]
        call a%write(x, stat, msg)
        call assert_equal(stat, ZARR_OK, 'filters inside: write')
        call a%read(y, stat, msg)
        call assert_equal(stat, ZARR_OK, 'filters inside: read')
        call check(all(y == x), 'filters inside: the values come back')
        call mem%destroy()
    end subroutine filters_inside

    !> Wrong `shards` arguments.
    subroutine creation_errors()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[5, 4])
        call check(stat == ZARR_ERR_ARGUMENT .and. index(msg, 'multiples') > 0, 'shards: not a multiple')
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'shards: wrong rank')
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[0, 4])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'shards: zero')
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6, 4], zarr_format=2)
        call check(stat == ZARR_ERR_ARGUMENT .and. index(msg, 'v2') > 0, 'shards: not in v2')
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6, 4], &
                               filters=[zarr_packbits()])
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'shards: a filter that does not fit the data inside')
        call check(mem%size() == 0, 'shards: nothing written')
        call mem%destroy()
    end subroutine creation_errors

    !> Configurations the codec refuses.
    subroutine config_errors()
        character(len=*), parameter :: bytes = '[{"name": "bytes", "configuration": {"endian": "little"}}]'
        call bad('{"chunk_shape": [3, 2], "codecs": ' // bytes // '}', 3, ZARR_ERR_METADATA, 'does not divide')
        call bad('{"chunk_shape": [2], "codecs": ' // bytes // '}', 3, ZARR_ERR_METADATA, 'dimensions')
        call bad('{"chunk_shape": [0, 2], "codecs": ' // bytes // '}', 3, ZARR_ERR_METADATA, 'at least 1')
        call bad('{"chunk_shape": [2, 2]}', 3, ZARR_ERR_METADATA, '"codecs"')
        call bad('{"chunk_shape": [2, 2], "codecs": [{"name": "zstd"}]}', 3, ZARR_ERR_METADATA, 'array→bytes')
        call bad('{"chunk_shape": [2, 2], "codecs": ' // bytes // ', "index_location": "middle"}', 3, &
                 ZARR_ERR_METADATA, 'index_location')
        call bad('{"chunk_shape": [2, 2], "codecs": ' // bytes // ', "index_codecs": [{"name": "bytes"}, ' // &
                 '{"name": "zstd"}]}', 3, ZARR_ERR_UNSUPPORTED, 'fixed size')
        call bad('{"chunk_shape": [2, 2], "codecs": ' // bytes // ', "index_codecs": [{"name": "crc32c"}]}', 3, &
                 ZARR_ERR_METADATA, 'array→bytes')
        call bad('{"chunk_shape": [2, 2], "codecs": ' // bytes // '}', 2, ZARR_ERR_UNSUPPORTED, 'v3')

    end subroutine config_errors

    !> The sharding configuration `text` is refused with `code` and a
    !> message containing `part`.
    subroutine bad(text, zarr_format, code, part)
        character(len=*), intent(in) :: text  !! the configuration
        integer, intent(in) :: zarr_format  !! format to configure for
        integer, intent(in) :: code  !! the error expected
        character(len=*), intent(in) :: part  !! text the message must contain
        type(zarr_codec_spec) :: spec
        type(zarr_chunk_repr) :: repr
        class(zarr_codec), allocatable :: codec
        call zarr_dtype_from_name('int32', repr%dtype, stat)
        spec%name = 'sharding_indexed'
        spec%configuration = text
        repr%shape = [4_int64, 6_int64]
        call zarr_make_codec(spec, zarr_format, repr, codec, stat, msg)
        call assert_equal(stat, code, 'config: ' // text)
        if (stat /= ZARR_OK) call check(index(msg, part) > 0, 'config: message says "' // part // '"')
    end subroutine bad

    !> Damaged shards give errors, never crashes.
    subroutine damaged()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        type(zarr_metadata) :: md
        integer(int32) :: x(12, 8), y(12, 8), one(1)
        integer(int8), allocatable :: good(:), bad(:)
        integer(int64) :: state
        integer :: trial, n_errors, n, k

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [12, 8], [3, 2], stat, msg, shards=[6, 4])
        x = ramp(12, 8)
        call a%write(x, stat)
        call mem%get('c/0/0', good, stat)

        ! the index checksum
        bad = good
        bad(size(bad) - 10) = not(bad(size(bad) - 10))
        call mem%set('c/0/0', bad, stat)
        call a%read(one, stat, msg, start=[1_int64, 1_int64], count=[1_int64, 1_int64])
        call check(stat == ZARR_ERR_CHECKSUM .and. index(msg, 'c/0/0') > 0 .and. index(msg, 'index') > 0, &
                   'damaged: index checksum, ranged read')
        call a%read(y, stat, msg)
        call assert_equal(stat, ZARR_ERR_CHECKSUM, 'damaged: index checksum, whole read')
        call a%write([1_int32], stat, msg, start=[1_int64, 1_int64], count=[1_int64, 1_int64])
        call assert_equal(stat, ZARR_ERR_CHECKSUM, 'damaged: index checksum, partial write')

        ! too short for its index
        call mem%set('c/0/0', good(1:10), stat)
        call a%read(one, stat, msg, start=[1_int64, 1_int64], count=[1_int64, 1_int64])
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'damaged: shorter than the index, ranged read')
        call a%read(y, stat, msg)
        call assert_equal(stat, ZARR_ERR_CORRUPT, 'damaged: shorter than the index, whole read')

        ! an index without checksum, pointing past the end
        md = a%metadata()
        k = index(md%codecs(1)%configuration, '"index_codecs"')
        n = index(md%codecs(1)%configuration, '"index_location"')
        call check(k > 0 .and. n > k, 'damaged: index codecs, then index location')
        md%codecs(1)%configuration = md%codecs(1)%configuration(:k - 1) // &
            '"index_codecs": [{"name": "bytes", "configuration": {"endian": "little"}}], ' // &
            md%codecs(1)%configuration(n:)
        call zarr_create_array(mem, a, md, stat, msg, overwrite=.true.)
        call a%write(x, stat)
        call mem%get('c/0/0', good, stat)
        n = size(good)
        bad = good
        bad(n - 64 + 1:n - 64 + 8) = transfer(int(n, int64), [0_int8])    ! first entry's offset: the end
        call mem%set('c/0/0', bad, stat)
        call a%read(one, stat, msg, start=[1_int64, 1_int64], count=[1_int64, 1_int64])
        call check(stat == ZARR_ERR_CORRUPT .and. index(msg, 'inner chunk [0, 0]') > 0, &
                   'damaged: inner chunk past the end, ranged read')
        call a%read(y, stat, msg)
        call check(stat == ZARR_ERR_CORRUPT .and. index(msg, 'past the end') > 0, &
                   'damaged: inner chunk past the end, whole read')
        bad(n - 64 + 1:n - 64 + 8) = transfer(-5_int64, [0_int8])
        call mem%set('c/0/0', bad, stat)
        call a%read(y, stat, msg)
        call check(stat == ZARR_ERR_CORRUPT .and. index(msg, 'out of range') > 0, 'damaged: negative offset')

        ! random damage: any outcome but a crash
        state = 88172645463325252_int64
        n_errors = 0
        do trial = 1, 600
            bad = good
            select case (mod(trial, 3))
            case (0)
                bad = bad(1:1 + int(modulo(next(state), int(size(good), int64))))
            case default
                do k = 1, 1 + mod(trial, 4)
                    n = 1 + int(modulo(next(state), int(size(bad), int64)))
                    bad(n) = int(modulo(next(state), 256_int64) - 128, int8)
                end do
            end select
            call mem%set('c/0/0', bad, stat)
            if (mod(trial, 2) == 0) then
                call a%read(y, stat, msg)
            else
                call a%read(one, stat, msg, start=[1_int64 + mod(trial, 6), 1_int64 + mod(trial, 4)], &
                            count=[1_int64, 1_int64])
            end if
            if (stat /= ZARR_OK) n_errors = n_errors + 1
        end do
        call check(n_errors > 300, 'damaged: random damage is mostly detected')
        call mem%destroy()
    end subroutine damaged

    !> A damaged inner chunk of an array whose shards are decoded whole (a
    !> transpose comes before the sharding codec) names the inner chunk.
    subroutine damaged_whole_shard()
        type(zarr_memory_store) :: mem
        type(zarr_array) :: a
        type(zarr_metadata) :: md
        integer(int32) :: x(12, 8), y(12, 8)
        integer(int8), allocatable :: shard(:)

        mem = zarr_memory_store()
        call zarr_create_array(mem, a, 'int32', [12, 8], [2, 2], stat, msg, shards=[4, 4], &
                               compressors=[zarr_crc32c()])
        md = a%metadata()
        md%codecs = [zarr_codec_spec('transpose', '{"order": [1, 0]}'), md%codecs(1)]
        call zarr_create_array(mem, a, md, stat, msg, overwrite=.true.)
        call assert_equal(stat, ZARR_OK, 'whole shard: transpose, then sharding')
        x = ramp(12, 8)
        call a%write(x, stat, msg)
        call a%read(y, stat, msg)
        call check(stat == ZARR_OK .and. all(y == x), 'whole shard: values')
        call mem%get('c/0/0', shard, stat)
        shard(1) = not(shard(1))
        call mem%set('c/0/0', shard, stat)
        call a%read(y, stat, msg)
        call check(stat == ZARR_ERR_CHECKSUM .and. index(msg, 'inner chunk [') > 0, &
                   'whole shard: a damaged inner chunk is named')
    end subroutine damaged_whole_shard

    !> xorshift64.
    function next(state) result(v)
        integer(int64), intent(inout) :: state  !! generator state
        integer(int64) :: v
        state = ieor(state, shiftl(state, 13))
        state = ieor(state, shiftr(state, 7))
        state = ieor(state, shiftl(state, 17))
        v = shiftr(state, 1)
    end function next

end program test_sharding
