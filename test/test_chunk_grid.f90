!> Chunk grid geometry: chunk keys, selection checks, and the chunk iterator
!> checked element by element against a brute-force mapping.
program test_chunk_grid
    use zarr
    use zarr_assert
    implicit none

    call test_keys()
    call test_grid_shape()
    call test_selection_checks()
    call test_iterator_examples()
    call test_iterator_brute_force()
    call assert_summary()

contains

    !> Chunk keys in every encoding.
    subroutine test_keys()
        integer(int64), allocatable :: none(:)
        allocate(none(0))
        call assert_equal(zarr_chunk_key([1_int64, 23_int64], ZARR_KEY_DEFAULT, '/'), 'c/1/23', 'default /')
        call assert_equal(zarr_chunk_key([1_int64, 23_int64], ZARR_KEY_DEFAULT, '.'), 'c.1.23', 'default .')
        call assert_equal(zarr_chunk_key([1_int64, 23_int64], ZARR_KEY_V2, '.'), '1.23', 'v2 .')
        call assert_equal(zarr_chunk_key([1_int64, 23_int64], ZARR_KEY_V2, '/'), '1/23', 'v2 /')
        call assert_equal(zarr_chunk_key([0_int64], ZARR_KEY_V2, '.'), '0', 'v2 1-d')
        call assert_equal(zarr_chunk_key(none, ZARR_KEY_DEFAULT, '/'), 'c', 'default 0-d')
        call assert_equal(zarr_chunk_key(none, ZARR_KEY_V2, '.'), '0', 'v2 0-d')
        call assert_equal(zarr_chunk_key([9223372036854775807_int64], ZARR_KEY_DEFAULT, '/'), &
            'c/9223372036854775807', 'largest index')
    end subroutine test_keys

    !> Number of chunks along each dimension.
    subroutine test_grid_shape()
        call check(all(zarr_grid_shape([5_int64, 7_int64, 0_int64], [2_int64, 7_int64, 3_int64]) == &
            [3_int64, 1_int64, 0_int64]), 'chunks per dimension, with an edge chunk and an empty dimension')
        call check(all(zarr_grid_shape([2_int64**40], [3_int64]) == [(2_int64**40 + 2) / 3]), 'large extent')
    end subroutine test_grid_shape

    !> Valid and invalid selections.
    subroutine test_selection_checks()
        integer :: stat
        character(len=:), allocatable :: msg
        call zarr_check_selection([5_int64, 7_int64], [0_int64, 0_int64], [5_int64, 7_int64], stat)
        call assert_equal(stat, ZARR_OK, 'whole array')
        call zarr_check_selection([5_int64, 7_int64], [5_int64, 7_int64], [0_int64, 0_int64], stat)
        call assert_equal(stat, ZARR_OK, 'empty selection at the end')
        call zarr_check_selection([5_int64, 7_int64], [0_int64], [5_int64], stat, msg)
        call assert_equal(stat, ZARR_ERR_SELECTION, 'wrong rank')
        call assert_equal(msg, 'selection rank differs from the array rank', 'wrong rank message')
        call zarr_check_selection([5_int64, 7_int64], [-1_int64, 0_int64], [1_int64, 1_int64], stat)
        call assert_equal(stat, ZARR_ERR_SELECTION, 'negative start')
        call zarr_check_selection([5_int64, 7_int64], [0_int64, 0_int64], [1_int64, -1_int64], stat)
        call assert_equal(stat, ZARR_ERR_SELECTION, 'negative count')
        call zarr_check_selection([5_int64, 7_int64], [4_int64, 0_int64], [2_int64, 1_int64], stat)
        call assert_equal(stat, ZARR_ERR_SELECTION, 'past the end')
        call zarr_check_selection([huge(1_int64)], [huge(1_int64)], [huge(1_int64)], stat)
        call assert_equal(stat, ZARR_ERR_SELECTION, 'past the end without overflow')
    end subroutine test_selection_checks

    !> The iterator on small hand-checked cases.
    subroutine test_iterator_examples()
        type(zarr_chunk_iterator) :: it
        type(zarr_chunk_overlap) :: ov
        integer(int64), allocatable :: none(:)
        integer :: n

        ! Selection rows 1..3, columns 2..5 of a 5x7 array in 2x3 chunks.
        call it%init([5_int64, 7_int64], [2_int64, 3_int64], [1_int64, 2_int64], [3_int64, 4_int64])
        call check(it%next(ov), 'first chunk')
        call check(all(ov%coords == [0, 0]), 'first chunk coords')
        call check(all(ov%chunk_start == [1, 2]), 'first chunk start')
        call check(all(ov%sel_start == [0, 0]), 'first selection start')
        call check(all(ov%count == [1, 1]), 'first count')
        call check(.not. ov%covers_chunk, 'first chunk partly covered')
        call check(it%next(ov), 'second chunk')
        call check(all(ov%coords == [0, 1]), 'C order: last dimension moves first')
        call check(all(ov%chunk_start == [1, 0]) .and. all(ov%count == [1, 3]) .and. &
            all(ov%sel_start == [0, 1]), 'second chunk overlap')
        n = 2
        do while (it%next(ov))
            n = n + 1
        end do
        call assert_equal(n, 4, 'touches 2x2 chunks')

        ! Whole array: the edge chunk's in-array part is covered.
        call it%init([5_int64, 7_int64], [2_int64, 3_int64], [0_int64, 0_int64], [5_int64, 7_int64])
        do while (it%next(ov))
            call check(ov%covers_chunk, 'whole array covers every chunk')
            if (all(ov%coords == [2, 2])) call check(all(ov%count == [1, 1]), 'corner chunk has one element')
        end do

        ! Empty selection: no chunks. 0-d array: one chunk.
        call it%init([5_int64, 7_int64], [2_int64, 3_int64], [3_int64, 3_int64], [0_int64, 2_int64])
        call check(.not. it%next(ov), 'empty selection touches no chunks')
        allocate(none(0))
        call it%init(none, none, none, none)
        call check(it%next(ov), '0-d array has a chunk')
        call check(size(ov%coords) == 0 .and. ov%covers_chunk, '0-d chunk')
        call check(.not. it%next(ov), '0-d array has one chunk')
        call check(.not. it%next(ov), 'iterator stays finished')
    end subroutine test_iterator_examples

    !> For many selections, every selected element is covered exactly once,
    !> and chunk position + offset in chunk = selection start + offset in
    !> selection = the element's position in the array.
    subroutine test_iterator_brute_force()
        call brute([5_int64, 7_int64], [2_int64, 3_int64])
        call brute([6_int64, 6_int64], [3_int64, 2_int64])
        call brute([1_int64, 9_int64], [1_int64, 1_int64])
        call brute([4_int64, 3_int64, 5_int64], [3_int64, 2_int64, 2_int64])
        call brute([10_int64], [4_int64])
        call brute([3_int64, 4_int64], [10_int64, 10_int64])
    end subroutine test_iterator_brute_force

    !> Every selection of a small array against a brute-force answer.
    subroutine brute(shape, chunks)
        integer(int64), intent(in) :: shape(:)  !! array shape (Zarr order)
        integer(int64), intent(in) :: chunks(:)  !! chunk shape (Zarr order)
        integer(int64), allocatable :: start(:), count(:)
        integer :: errors, n_sel
        character(len=40) :: name
        errors = 0
        n_sel = 0
        allocate(start(size(shape)), count(size(shape)))
        start = 0
        ! every start, and every count that fits
        do
            count = 0
            do
                call one(shape, chunks, start, count, errors)
                n_sel = n_sel + 1
                if (.not. odometer(count, shape - start + 1)) exit
            end do
            if (.not. odometer(start, shape + 1)) exit
        end do
        write(name, '(a,i0,a)') 'iterator, ', n_sel, ' selections, rank '
        call assert_equal(errors, 0, trim(name) // ' ' // char(48 + size(shape)))
    end subroutine brute

    !> Advance a multi-index in C order with exclusive limits; false after the last.
    logical function odometer(idx, limit)
        integer(int64), intent(inout) :: idx(:)  !! multi-index, advanced in C order
        integer(int64), intent(in) :: limit(:)  !! extent of each index
        integer :: d
        odometer = .false.
        do d = size(idx), 1, -1
            idx(d) = idx(d) + 1
            if (idx(d) < limit(d)) then
                odometer = .true.
                return
            end if
            idx(d) = 0
        end do
    end function odometer

    !> One selection: the iterator against element-by-element bookkeeping.
    subroutine one(shape, chunks, start, count, errors)
        integer(int64), intent(in) :: shape(:)  !! array shape (Zarr order)
        integer(int64), intent(in) :: chunks(:)  !! chunk shape (Zarr order)
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based
        integer(int64), intent(in) :: count(:)  !! extent of the selection
        integer, intent(inout) :: errors  !! incremented for every difference from the brute-force answer
        type(zarr_chunk_iterator) :: it
        type(zarr_chunk_overlap) :: ov
        integer, allocatable :: hits(:)
        integer(int64), allocatable :: off(:), sel(:), pos(:), chunk_lo(:), chunk_hi(:)
        integer(int64) :: lin
        integer :: d

        allocate(hits(product(count)))
        hits = 0
        call it%init(shape, chunks, start, count)
        do while (it%next(ov))
            if (any(ov%count <= 0)) errors = errors + 1
            ! covers_chunk, computed independently
            chunk_lo = ov%coords * chunks
            chunk_hi = min(chunk_lo + chunks, shape)
            if (ov%covers_chunk .neqv. (all(ov%chunk_start == 0) .and. all(chunk_lo + ov%count == chunk_hi))) &
                errors = errors + 1
            allocate(off(size(shape)))
            off = 0
            do
                sel = ov%sel_start + off
                pos = start + sel
                if (any(pos /= chunk_lo + ov%chunk_start + off)) errors = errors + 1
                if (any(ov%chunk_start + off >= chunks)) errors = errors + 1
                lin = 0
                do d = 1, size(shape)
                    lin = lin * count(d) + sel(d)
                end do
                hits(lin + 1) = hits(lin + 1) + 1
                if (.not. odometer(off, ov%count)) exit
            end do
            deallocate(off)
        end do
        if (any(hits /= 1)) errors = errors + 1
    end subroutine one

end program test_chunk_grid
