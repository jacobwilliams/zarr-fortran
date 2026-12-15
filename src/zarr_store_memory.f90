!> A store in memory, for tests and temporary data.
!>
!> Create one with `zarr_memory_store()`. Copies of it (such as the ones
!> kept by the groups and arrays opened from it) share the same data, which
!> lives until `destroy` is called on any one of them; after that, none of
!> them may be used.
module zarr_store_memory
    use zarr_kinds
    use zarr_store_base
    implicit none
    private

    type :: mem_entry
        character(len=:), allocatable :: key
        integer(int8), allocatable :: value(:)
    end type mem_entry

    type :: mem_bucket
        type(mem_entry), allocatable :: e(:)
        integer :: n = 0
    end type mem_bucket

    type :: mem_table
        type(mem_bucket), allocatable :: b(:)
        integer :: count = 0
    end type mem_table

    type, extends(zarr_store), public :: zarr_memory_store
        private
        type(mem_table), pointer :: table => null()
    contains
        procedure :: get => mem_get
        procedure :: get_range => mem_get_range
        procedure :: set => mem_set
        procedure :: delete => mem_delete
        procedure :: exists => mem_exists
        procedure :: list_dir => mem_list_dir
        procedure :: delete_prefix => mem_delete_prefix
        procedure :: describe => mem_describe
        procedure :: concurrent => mem_concurrent
        !> Number of keys.
        procedure :: size => mem_size
        !> Free the data. Every copy of this store becomes unusable.
        procedure :: destroy => mem_destroy
    end type zarr_memory_store

    !> `zarr_memory_store()`: a new, empty store.
    interface zarr_memory_store
        module procedure new_memory_store
    end interface zarr_memory_store

    integer, parameter :: INITIAL_BUCKETS = 64

contains

    !> A new, empty memory store.
    function new_memory_store() result(store)
        type(zarr_memory_store) :: store
        allocate(store%table)
        allocate(store%table%b(INITIAL_BUCKETS))
    end function new_memory_store

    !> Free the data (see the module documentation).
    subroutine mem_destroy(self)
        class(zarr_memory_store), intent(inout) :: self  !! the store
        if (associated(self%table)) deallocate(self%table)
        nullify(self%table)
    end subroutine mem_destroy

    !> Number of keys.
    function mem_size(self) result(n)
        class(zarr_memory_store), intent(in) :: self  !! the store
        integer :: n
        n = 0
        if (associated(self%table)) n = self%table%count
    end function mem_size

    !> The key, quoted, for messages.
    function mem_describe(self, key) result(s)
        class(zarr_memory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        character(len=:), allocatable :: s
        if (associated(self%table)) then
            s = '"' // key // '" (memory store)'
        else
            s = '"' // key // '" (memory store never created)'
        end if
    end function mem_describe

    !> True if the store was created; otherwise an error.
    logical function created(self, stat, errmsg)
        class(zarr_memory_store), intent(in) :: self  !! the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        created = associated(self%table)
        if (created) then
            stat = ZARR_OK
        else
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, &
                'memory store not created: assign it from zarr_memory_store() first')
        end if
    end function created

    !> FNV-1a, 32 bits.
    pure function hash(key) result(h)
        character(len=*), intent(in) :: key  !! string to hash
        integer(int64) :: h
        integer :: i
        h = 2166136261_int64
        do i = 1, len(key)
            h = ieor(h, int(ichar(key(i:i)), int64))
            h = iand(h * 16777619_int64, 4294967295_int64)
        end do
    end function hash

    !> Bucket of `key`, and its position there (0 if absent).
    subroutine find(table, key, ib, ie)
        type(mem_table), intent(in) :: table  !! the hash table
        character(len=*), intent(in) :: key  !! key to look for
        integer, intent(out) :: ib  !! bucket of the key
        integer, intent(out) :: ie  !! position in the bucket, 0 if absent
        ib = int(mod(hash(key), size(table%b, kind=int64))) + 1
        do ie = 1, table%b(ib)%n
            if (table%b(ib)%e(ie)%key == key .and. len(table%b(ib)%e(ie)%key) == len(key)) return
        end do
        ie = 0
    end subroutine find

    !> Value of a key.
    subroutine mem_get(self, key, value, stat, errmsg)
        class(zarr_memory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int8), allocatable, intent(out) :: value(:)  !! the value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call mem_get_range(self, key, 0_int64, -1_int64, value, stat, errmsg)
    end subroutine mem_get

    !> Reads only look the table up, so threads may read at once; `set` and
    !> `delete` change it, so writes are not. (Reads call no function with
    !> a `character(len=:), allocatable` result: see `zarr_itoa`.)
    pure logical function mem_concurrent(self, writing)
        class(zarr_memory_store), intent(in) :: self  !! the store
        logical, intent(in) :: writing  !! the calls include `set` and `delete`
        mem_concurrent = .not. writing
        if (same_type_as(self, self)) continue
    end function mem_concurrent

    !> Part of a key's value (see `zarr_store%get_range`).
    subroutine mem_get_range(self, key, offset, length, value, stat, errmsg)
        class(zarr_memory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int64), intent(in) :: offset  !! first byte, 0-based; if negative, start that many bytes from the end
        integer(int64), intent(in) :: length  !! number of bytes; if negative, up to the end
        integer(int8), allocatable, intent(out) :: value(:)  !! the bytes read
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: ib, ie
        integer(int64) :: first, last
        if (.not. created(self, stat, errmsg)) return
        call find(self%table, key, ib, ie)
        if (ie == 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no key "' // key // '" (memory store)')  ! not `describe`: see `mem_concurrent`
            return
        end if
        associate (v => self%table%b(ib)%e(ie)%value)
            call zarr_byte_range(size(v, kind=int64), offset, length, first, last)
            value = v(first + 1:last)
        end associate
        stat = ZARR_OK
    end subroutine mem_get_range

    !> Set a key's value.
    subroutine mem_set(self, key, value, stat, errmsg)
        class(zarr_memory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int8), intent(in) :: value(:)  !! value to store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: ib, ie
        if (.not. created(self, stat, errmsg)) return
        call find(self%table, key, ib, ie)
        if (ie == 0) then
            if (self%table%count >= 2 * size(self%table%b)) then
                call rehash(self%table, 4 * size(self%table%b))
                call find(self%table, key, ib, ie)
            end if
            call append(self%table%b(ib), key)
            ie = self%table%b(ib)%n
            self%table%count = self%table%count + 1
        end if
        self%table%b(ib)%e(ie)%value = value
        stat = ZARR_OK
    end subroutine mem_set

    !> Add an entry with key `key` (and no value yet) to a bucket.
    subroutine append(bucket, key)
        type(mem_bucket), intent(inout) :: bucket  !! bucket to add to
        character(len=*), intent(in) :: key  !! key of the new entry
        type(mem_entry), allocatable :: bigger(:)
        integer :: i
        if (.not. allocated(bucket%e)) allocate(bucket%e(2))
        if (bucket%n == size(bucket%e)) then
            allocate(bigger(2 * size(bucket%e)))
            do i = 1, bucket%n
                call move_alloc(bucket%e(i)%key, bigger(i)%key)
                call move_alloc(bucket%e(i)%value, bigger(i)%value)
            end do
            call move_alloc(bigger, bucket%e)
        end if
        bucket%n = bucket%n + 1
        bucket%e(bucket%n)%key = key
    end subroutine append

    !> Spread the entries over `nb` buckets.
    subroutine rehash(table, nb)
        type(mem_table), intent(inout) :: table  !! the hash table
        integer, intent(in) :: nb  !! new number of buckets
        type(mem_bucket), allocatable :: old(:)
        integer :: i, j, ib
        call move_alloc(table%b, old)
        allocate(table%b(nb))
        do i = 1, size(old)
            do j = 1, old(i)%n
                ib = int(mod(hash(old(i)%e(j)%key), int(nb, int64))) + 1
                call append(table%b(ib), old(i)%e(j)%key)
                call move_alloc(old(i)%e(j)%value, table%b(ib)%e(table%b(ib)%n)%value)
            end do
        end do
    end subroutine rehash

    !> Remove entry `ie` of `bucket` (the last entry takes its place).
    subroutine remove(table, ib, ie)
        type(mem_table), intent(inout) :: table  !! the hash table
        integer, intent(in) :: ib  !! bucket of the entry
        integer, intent(in) :: ie  !! position of the entry in the bucket
        integer :: n
        n = table%b(ib)%n
        if (ie /= n) then
            call move_alloc(table%b(ib)%e(n)%key, table%b(ib)%e(ie)%key)
            call move_alloc(table%b(ib)%e(n)%value, table%b(ib)%e(ie)%value)
        else
            deallocate(table%b(ib)%e(n)%key, table%b(ib)%e(n)%value)
        end if
        table%b(ib)%n = n - 1
        table%count = table%count - 1
    end subroutine remove

    !> Delete a key, if it exists.
    subroutine mem_delete(self, key, stat, errmsg)
        class(zarr_memory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: ib, ie
        if (.not. created(self, stat, errmsg)) return
        call find(self%table, key, ib, ie)
        if (ie /= 0) call remove(self%table, ib, ie)
    end subroutine mem_delete

    !> True if the key has a value.
    function mem_exists(self, key) result(exists)
        class(zarr_memory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        logical :: exists
        integer :: ib, ie
        exists = .false.
        if (.not. associated(self%table)) return
        call find(self%table, key, ib, ie)
        exists = ie /= 0
    end function mem_exists

    !> Names of the keys and prefixes just below `prefix`.
    subroutine mem_list_dir(self, prefix, keys, prefixes, stat, errmsg)
        class(zarr_memory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
        type(zarr_string), allocatable, intent(out) :: keys(:)  !! names under `prefix` that have values
        type(zarr_string), allocatable, intent(out) :: prefixes(:)  !! names under `prefix` that have keys below them
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_string), allocatable :: k(:), p(:)
        character(len=:), allocatable :: pre
        integer :: nk, np, ib, ie, slash, i, n

        allocate(k(0), p(0))
        nk = 0
        np = 0
        if (created(self, stat, errmsg)) then
            pre = ''
            if (len(prefix) > 0) pre = prefix // '/'
            do ib = 1, size(self%table%b)
                do ie = 1, self%table%b(ib)%n
                    associate (key => self%table%b(ib)%e(ie)%key)
                        if (len(key) <= len(pre)) cycle
                        if (key(1:len(pre)) /= pre) cycle
                        slash = index(key(len(pre) + 1:), '/')
                        if (slash == 0) then
                            call push(k, nk, key(len(pre) + 1:))
                        else
                            call push(p, np, key(len(pre) + 1:len(pre) + slash - 1))
                        end if
                    end associate
                end do
            end do
        end if
        keys = k(1:nk)
        call zarr_sort_strings(keys)
        allocate(prefixes(np))
        p = p(1:np)
        call zarr_sort_strings(p)
        n = 0
        do i = 1, np
            if (n > 0) then
                if (prefixes(n)%s == p(i)%s) cycle
            end if
            n = n + 1
            prefixes(n)%s = p(i)%s
        end do
        prefixes = prefixes(1:n)
    end subroutine mem_list_dir

    !> Add a string to a list in use up to `n`.
    subroutine push(list, n, s)
        type(zarr_string), allocatable, intent(inout) :: list(:)  !! the list, grown as needed
        integer, intent(inout) :: n  !! number of strings in use, incremented
        character(len=*), intent(in) :: s  !! string to add
        type(zarr_string), allocatable :: bigger(:)
        integer :: i
        if (n == size(list)) then
            allocate(bigger(max(8, 2 * n)))
            do i = 1, n
                call move_alloc(list(i)%s, bigger(i)%s)
            end do
            call move_alloc(bigger, list)
        end if
        n = n + 1
        list(n)%s = s
    end subroutine push

    !> Delete `prefix` and every key below it.
    subroutine mem_delete_prefix(self, prefix, stat, errmsg)
        class(zarr_memory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: pre
        integer :: ib, ie
        logical :: match

        if (.not. created(self, stat, errmsg)) return
        pre = ''
        if (len(prefix) > 0) pre = prefix // '/'
        do ib = 1, size(self%table%b)
            ie = 1
            do while (ie <= self%table%b(ib)%n)
                associate (key => self%table%b(ib)%e(ie)%key)
                    match = key == prefix .and. len(key) == len(prefix)
                    if (len(key) > len(pre)) match = match .or. key(1:len(pre)) == pre
                end associate
                if (match) then
                    call remove(self%table, ib, ie)    ! the last entry moves into slot ie
                else
                    ie = ie + 1
                end if
            end do
        end do
    end subroutine mem_delete_prefix

end module zarr_store_memory
