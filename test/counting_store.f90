!> A store for tests that passes everything to another store and counts the
!> reads: whole values, ranges, and the bytes they return. It can also fail
!> on purpose: reads and writes of keys that contain `fail_on` give
!> `ZARR_ERR_IO`. The counts and `fail_on` are module variables, shared by
!> every copy of the store.
module counting_store
    use zarr
    implicit none
    private

    integer, public :: n_gets = 0            !! calls of `get`
    integer, public :: n_ranges = 0          !! calls of `get_range`
    integer(int64), public :: bytes_read = 0 !! bytes returned by both
    integer, public :: n_sets = 0            !! calls of `set`
    character(len=:), allocatable, public :: fail_on  !! `get`, `get_range` and `set` of keys containing this fail (unset: none)

    public :: reset_counts

    !> The store: give it the store to wrap in `inner`.
    type, extends(zarr_store), public :: zarr_counting_store
        class(zarr_store), allocatable :: inner  !! the store that holds the data
    contains
        procedure :: get => c_get
        procedure :: get_range => c_get_range
        procedure :: set => c_set
        procedure :: delete => c_delete
        procedure :: exists => c_exists
        procedure :: list_dir => c_list_dir
        procedure :: delete_prefix => c_delete_prefix
        procedure :: describe => c_describe
    end type zarr_counting_store

contains

    !> Set every count to zero.
    subroutine reset_counts()
        n_gets = 0
        n_ranges = 0
        bytes_read = 0
        n_sets = 0
    end subroutine reset_counts

    !> True (and `stat` set to `ZARR_ERR_IO`) if `key` is to fail.
    logical function failing(key, stat, errmsg)
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer, intent(out) :: stat  !! `ZARR_ERR_IO` if failing, else `ZARR_OK`
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! set to a message if failing
        stat = ZARR_OK
        failing = .false.
        if (.not. allocated(fail_on)) return
        failing = index(key, fail_on) > 0
        if (.not. failing) return
        stat = ZARR_ERR_IO
        if (present(errmsg)) errmsg = 'failure on purpose: "' // key // '"'
    end function failing

    !> Value of a key, counted.
    subroutine c_get(self, key, value, stat, errmsg)
        class(zarr_counting_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int8), allocatable, intent(out) :: value(:)  !! the value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        n_gets = n_gets + 1
        if (failing(key, stat, errmsg)) return
        call self%inner%get(key, value, stat, errmsg)
        if (stat == ZARR_OK) bytes_read = bytes_read + size(value, kind=int64)
    end subroutine c_get

    !> Part of a value, counted.
    subroutine c_get_range(self, key, offset, length, value, stat, errmsg)
        class(zarr_counting_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int64), intent(in) :: offset  !! first byte, 0-based; if negative, start that many bytes from the end
        integer(int64), intent(in) :: length  !! number of bytes; if negative, up to the end
        integer(int8), allocatable, intent(out) :: value(:)  !! the bytes read
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        n_ranges = n_ranges + 1
        if (failing(key, stat, errmsg)) return
        call self%inner%get_range(key, offset, length, value, stat, errmsg)
        if (stat == ZARR_OK) bytes_read = bytes_read + size(value, kind=int64)
    end subroutine c_get_range

    !> Set a value, counted.
    subroutine c_set(self, key, value, stat, errmsg)
        class(zarr_counting_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int8), intent(in) :: value(:)  !! value to store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        n_sets = n_sets + 1
        if (failing(key, stat, errmsg)) return
        call self%inner%set(key, value, stat, errmsg)
    end subroutine c_set

    !> Delete a key.
    subroutine c_delete(self, key, stat, errmsg)
        class(zarr_counting_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call self%inner%delete(key, stat, errmsg)
    end subroutine c_delete

    !> True if the key has a value.
    function c_exists(self, key) result(exists)
        class(zarr_counting_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        logical :: exists
        exists = self%inner%exists(key)
    end function c_exists

    !> The children of `prefix`.
    subroutine c_list_dir(self, prefix, keys, prefixes, stat, errmsg)
        class(zarr_counting_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
        type(zarr_string), allocatable, intent(out) :: keys(:)  !! names under `prefix` that have values
        type(zarr_string), allocatable, intent(out) :: prefixes(:)  !! names under `prefix` that have keys below them
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call self%inner%list_dir(prefix, keys, prefixes, stat, errmsg)
    end subroutine c_list_dir

    !> Delete every key under `prefix`.
    subroutine c_delete_prefix(self, prefix, stat, errmsg)
        class(zarr_counting_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call self%inner%delete_prefix(prefix, stat, errmsg)
    end subroutine c_delete_prefix

    !> The inner store's description.
    function c_describe(self, key) result(s)
        class(zarr_counting_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        character(len=:), allocatable :: s
        s = self%inner%describe(key)
    end function c_describe

end module counting_store
