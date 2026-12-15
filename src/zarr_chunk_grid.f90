!> Regular chunk grids: which chunks a selection touches, which part of each,
!> and the store key of each chunk.
!>
!> Everything here uses Zarr's dimension order (slowest-varying first) and
!> 0-based indices, as the specification does. A selection is a box given by
!> `start` and `count`. Chunks are stored full size even at the array's edges;
!> the elements past the edge are padding.
module zarr_chunk_grid
    use zarr_kinds
    use zarr_meta, only: ZARR_KEY_DEFAULT, ZARR_KEY_V2
    implicit none
    private

    public :: zarr_grid_shape, zarr_chunk_key, zarr_check_selection

    !> The part of one chunk that a selection covers.
    type, public :: zarr_chunk_overlap
        integer(int64), allocatable :: coords(:)       !! chunk position in the grid
        integer(int64), allocatable :: chunk_start(:)  !! where the overlap starts in the chunk
        integer(int64), allocatable :: sel_start(:)    !! where it starts in the selection
        integer(int64), allocatable :: count(:)        !! its extent
        !> The overlap is every element of the chunk inside the array, so a
        !> write needs no read of the chunk first.
        logical :: covers_chunk = .false.
    end type zarr_chunk_overlap

    !> Iterates over the chunks a selection touches, in C order of their
    !> grid positions (last dimension fastest).
    type, public :: zarr_chunk_iterator
        private
        integer(int64), allocatable :: shape(:), chunks(:), start(:), count(:)
        integer(int64), allocatable :: first(:), last(:), current(:)
        logical :: done = .true.
    contains
        procedure :: init => iterator_init
        procedure :: next => iterator_next
        procedure :: all => iterator_all
    end type zarr_chunk_iterator

contains

    !> Number of chunks along each dimension.
    pure function zarr_grid_shape(shape, chunks) result(n)
        integer(int64), intent(in) :: shape(:)  !! array shape (Zarr order)
        integer(int64), intent(in) :: chunks(:)  !! chunk shape (Zarr order)
        integer(int64) :: n(size(shape))
        n = (shape + chunks - 1) / chunks
    end function zarr_grid_shape

    !> Store key of the chunk at grid position `coords`, relative to the array:
    !> `c/1/2` (v3 default encoding, `c` for 0-d arrays) or `1.2` (v2
    !> encoding, `0` for 0-d arrays), with the given separator.
    pure function zarr_chunk_key(coords, key_encoding, separator) result(key)
        integer(int64), intent(in) :: coords(:)  !! chunk position in the grid (Zarr order)
        integer, intent(in) :: key_encoding  !! `ZARR_KEY_DEFAULT` or `ZARR_KEY_V2`
        character(len=1), intent(in) :: separator  !! separator between the parts of the key
        character(len=:), allocatable :: key
        integer :: i
        if (key_encoding == ZARR_KEY_V2) then
            if (size(coords) == 0) then
                key = '0'
                return
            end if
            key = zarr_itoa(coords(1))
            do i = 2, size(coords)
                key = key // separator // zarr_itoa(coords(i))
            end do
        else
            key = 'c'
            do i = 1, size(coords)
                key = key // separator // zarr_itoa(coords(i))
            end do
        end if
    end function zarr_chunk_key

    !> A selection fits the array: same rank, non-negative start and count,
    !> and `start + count <= shape`.
    pure subroutine zarr_check_selection(shape, start, count, stat, errmsg)
        integer(int64), intent(in) :: shape(:)  !! array shape (Zarr order)
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        stat = ZARR_OK
        if (size(start) /= size(shape) .or. size(count) /= size(shape)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'selection rank differs from the array rank')
        else if (any(start < 0) .or. any(count < 0)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'selection start and count must not be negative')
        else if (any(start > shape - count)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_SELECTION, 'selection extends past the end of the array')
        end if
    end subroutine zarr_check_selection

    !> Start iterating over the chunks that the selection (`start`, `count`)
    !> of an array with this shape and chunk shape touches. The selection must
    !> be valid (see `zarr_check_selection`). An empty selection touches none;
    !> a 0-d array has one chunk.
    pure subroutine iterator_init(self, shape, chunks, start, count)
        class(zarr_chunk_iterator), intent(inout) :: self  !! the iterator
        integer(int64), intent(in) :: shape(:)  !! array shape (Zarr order)
        integer(int64), intent(in) :: chunks(:)  !! chunk shape (Zarr order)
        integer(int64), intent(in) :: start(:)  !! first element of the selection, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent of the selection (Zarr order)
        self%shape = shape
        self%chunks = chunks
        self%start = start
        self%count = count
        self%done = any(count == 0)
        if (self%done) return
        self%first = start / chunks
        self%last = (start + count - 1) / chunks
        self%current = self%first
    end subroutine iterator_init

    !> The next chunk the selection touches, and the part of it covered.
    !> Returns false when there are no more.
    function iterator_next(self, overlap) result(found)
        class(zarr_chunk_iterator), intent(inout) :: self  !! the iterator
        type(zarr_chunk_overlap), intent(inout) :: overlap  !! the next chunk and the part of it the selection covers
        logical :: found
        integer(int64), allocatable :: lo(:), hi(:), chunk_lo(:), chunk_hi(:)
        integer :: d

        found = .not. self%done
        if (self%done) return

        chunk_lo = self%current * self%chunks
        chunk_hi = min(chunk_lo + self%chunks, self%shape)       ! end of the chunk's in-array part
        lo = max(self%start, chunk_lo)
        hi = min(self%start + self%count, chunk_lo + self%chunks)

        overlap%coords = self%current
        overlap%chunk_start = lo - chunk_lo
        overlap%sel_start = lo - self%start
        overlap%count = hi - lo
        overlap%covers_chunk = all(lo == chunk_lo .and. hi == chunk_hi)

        ! advance in C order
        self%done = .true.
        do d = size(self%current), 1, -1
            if (self%current(d) < self%last(d)) then
                self%current(d) = self%current(d) + 1
                self%done = .false.
                exit
            end if
            self%current(d) = self%first(d)
        end do
    end function iterator_next

    !> Every chunk the selection touches, in the order `next` gives them:
    !> the work list for reading or writing the chunks in parallel. Call it
    !> instead of `next`, just after `init`.
    subroutine iterator_all(self, overlaps)
        class(zarr_chunk_iterator), intent(inout) :: self  !! the iterator, just after `init`
        type(zarr_chunk_overlap), allocatable, intent(out) :: overlaps(:)  !! the chunks and the part of each covered
        integer(int64) :: k, n
        logical :: found

        n = 0
        if (.not. self%done) n = product(self%last - self%first + 1)
        allocate(overlaps(n))
        do k = 1, n
            found = self%next(overlaps(k))
        end do
    end subroutine iterator_all

end module zarr_chunk_grid
