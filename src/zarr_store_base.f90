!> The abstract store: a map from keys to byte strings.
!>
!> Keys are `/`-separated relative paths without a leading `/`, such as
!> `zarr.json` or `temperature/c/0/1`, as the Zarr specification defines
!> them. A store is a handle: copying it (for example into every node opened
!> from it) gives a second handle to the same data.
module zarr_store_base
    use zarr_kinds
    implicit none
    private

    public :: zarr_key_join, zarr_key_parent, zarr_byte_range
    public :: zarr_text_to_bytes, zarr_bytes_to_text

    type, abstract, public :: zarr_store
    contains
        !> Value of a key; `ZARR_ERR_NOT_FOUND` if there is none.
        procedure(store_get), deferred :: get
        !> Part of a value: `length` bytes from byte `offset` (0-based). A
        !> negative `length` reads to the end; a negative `offset` reads the
        !> last `-offset` bytes (and ignores `length`). Ranges past the end
        !> are cut short.
        procedure(store_get_range), deferred :: get_range
        !> Set a key's value, replacing any previous one.
        procedure(store_set), deferred :: set
        !> Delete a key. Deleting a missing key is not an error.
        procedure(store_delete), deferred :: delete
        !> True if the key has a value.
        procedure(store_exists), deferred :: exists
        !> The children of `prefix` (`''` for the top): `keys`, the names that
        !> have values, and `prefixes`, the names that have keys below them.
        !> Names are the next path component only, sorted.
        procedure(store_list_dir), deferred :: list_dir
        !> Delete every key under `prefix` (`''` for all of them).
        procedure(store_delete_prefix), deferred :: delete_prefix
        !> Text identifying the store and `key` in error messages.
        procedure(store_describe), deferred :: describe
        !> True if several threads may call `get` and `get_range` at once
        !> (and, for `writing`, also `set` and `delete`, of different keys).
        !> Arrays then read and write their chunks in parallel (OpenMP).
        !> False unless a store says otherwise.
        procedure :: concurrent => store_concurrent
    end type zarr_store

    abstract interface
        !> Interface of `zarr_store%get`.
        subroutine store_get(self, key, value, stat, errmsg)
            import :: zarr_store, int8
            class(zarr_store), intent(in) :: self  !! the store
            character(len=*), intent(in) :: key  !! key, relative to the top of the store
            integer(int8), allocatable, intent(out) :: value(:)  !! the value
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine store_get

        !> Interface of `zarr_store%get_range`.
        subroutine store_get_range(self, key, offset, length, value, stat, errmsg)
            import :: zarr_store, int8, int64
            class(zarr_store), intent(in) :: self  !! the store
            character(len=*), intent(in) :: key  !! key, relative to the top of the store
            integer(int64), intent(in) :: offset  !! first byte, 0-based; if negative, start that many bytes from the end
            integer(int64), intent(in) :: length  !! number of bytes; if negative, up to the end
            integer(int8), allocatable, intent(out) :: value(:)  !! the bytes read
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine store_get_range

        !> Interface of `zarr_store%set`.
        subroutine store_set(self, key, value, stat, errmsg)
            import :: zarr_store, int8
            class(zarr_store), intent(in) :: self  !! the store
            character(len=*), intent(in) :: key  !! key, relative to the top of the store
            integer(int8), intent(in) :: value(:)  !! value to store
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine store_set

        !> Interface of `zarr_store%delete`.
        subroutine store_delete(self, key, stat, errmsg)
            import :: zarr_store
            class(zarr_store), intent(in) :: self  !! the store
            character(len=*), intent(in) :: key  !! key, relative to the top of the store
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine store_delete

        !> Interface of `zarr_store%exists`.
        function store_exists(self, key) result(exists)
            import :: zarr_store
            class(zarr_store), intent(in) :: self  !! the store
            character(len=*), intent(in) :: key  !! key, relative to the top of the store
            logical :: exists
        end function store_exists

        !> Interface of `zarr_store%list_dir`.
        subroutine store_list_dir(self, prefix, keys, prefixes, stat, errmsg)
            import :: zarr_store, zarr_string
            class(zarr_store), intent(in) :: self  !! the store
            character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
            type(zarr_string), allocatable, intent(out) :: keys(:)  !! names under `prefix` that have values
            type(zarr_string), allocatable, intent(out) :: prefixes(:)  !! names under `prefix` that have keys below them
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine store_list_dir

        !> Interface of `zarr_store%delete_prefix`.
        subroutine store_delete_prefix(self, prefix, stat, errmsg)
            import :: zarr_store
            class(zarr_store), intent(in) :: self  !! the store
            character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
            integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
            character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        end subroutine store_delete_prefix

        !> Interface of `zarr_store%describe`.
        function store_describe(self, key) result(s)
            import :: zarr_store
            class(zarr_store), intent(in) :: self  !! the store
            character(len=*), intent(in) :: key  !! key, relative to the top of the store
            character(len=:), allocatable :: s
        end function store_describe
    end interface

contains

    !> Not safe for several threads: the default for a store.
    pure logical function store_concurrent(self, writing)
        class(zarr_store), intent(in) :: self  !! the store
        logical, intent(in) :: writing  !! the calls include `set` and `delete`
        store_concurrent = .false.
        if (same_type_as(self, self) .or. writing) continue
    end function store_concurrent

    !> `a/b` from `a` and `b`; either may be empty.
    pure function zarr_key_join(a, b) result(key)
        character(len=*), intent(in) :: a  !! first part (may be empty)
        character(len=*), intent(in) :: b  !! second part (may be empty)
        character(len=:), allocatable :: key
        if (len(a) == 0) then
            key = b
        else if (len(b) == 0) then
            key = a
        else
            key = a // '/' // b
        end if
    end function zarr_key_join

    !> Everything before the last `/` of `key` (empty if there is none).
    pure function zarr_key_parent(key) result(parent)
        character(len=*), intent(in) :: key  !! a key
        character(len=:), allocatable :: parent
        integer :: i
        i = index(key, '/', back=.true.)
        parent = key(1:max(i - 1, 0))
    end function zarr_key_parent

    !> The 0-based range [first, last) of a value of `n` bytes that
    !> (`offset`, `length`) selects (see `zarr_store%get_range`).
    pure subroutine zarr_byte_range(n, offset, length, first, last)
        integer(int64), intent(in) :: n  !! size of the value
        integer(int64), intent(in) :: offset  !! first byte, 0-based; if negative, start that many bytes from the end
        integer(int64), intent(in) :: length  !! number of bytes; if negative, up to the end
        integer(int64), intent(out) :: first  !! first byte of the range, 0-based
        integer(int64), intent(out) :: last  !! one past the last byte of the range
        if (offset < 0) then
            first = max(n + offset, 0_int64)
            last = n
        else
            first = min(offset, n)
            if (length < 0) then
                last = n
            else
                last = min(first + length, n)
            end if
        end if
    end subroutine zarr_byte_range

    !> The bytes of a string, for storing text such as metadata.
    pure function zarr_text_to_bytes(text) result(b)
        character(len=*), intent(in) :: text  !! text to convert
        integer(int8), allocatable :: b(:)
        integer :: i
        allocate(b(len(text)))
        do i = 1, len(text)
            b(i) = int(ichar(text(i:i)) - merge(256, 0, ichar(text(i:i)) > 127), int8)
        end do
    end function zarr_text_to_bytes

    !> A string holding the given bytes, for reading stored text.
    pure function zarr_bytes_to_text(b) result(text)
        integer(int8), intent(in) :: b(:)  !! bytes to convert
        character(len=:), allocatable :: text
        integer :: i
        allocate(character(len=size(b)) :: text)
        do i = 1, size(b)
            text(i:i) = achar(iand(int(b(i)), 255))
        end do
    end function zarr_bytes_to_text

end module zarr_store_base
