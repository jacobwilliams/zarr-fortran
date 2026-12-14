!> A store in a ZIP archive, through zip-fortran: one entry per key, stored
!> without compression, as zarr-python's `ZipStore` writes it. Reading also
!> takes deflated and Zstandard entries.
!>
!> Open one with `open(path, mode, stat)`: mode `r` reads, `w` starts a new
!> archive (an existing file is replaced), `a` reads and changes an existing
!> one (or starts a new one). Changes are written to the file only by
!> `close`, which every store opened for writing needs. Copies of the store
!> (such as the ones kept by the groups and arrays opened from it) share the
!> archive; after `close` none of them may be used.
!>
!> A key written again replaces its entry. Ranged reads read the whole
!> entry.
module zarr_store_zip
    use zarr_kinds
    use zarr_store_base
    use zip_fortran, only: zip_archive, zip_entry, ZIP_OK, ZIP_ERR_CRC, ZIP_ERR_NOT_FOUND, ZIP_ERR_IO
    implicit none
    private

    !> What every copy of a store shares.
    type :: zip_state
        type(zip_archive) :: zip                 !! the archive
        character(len=:), allocatable :: path    !! its file
        character(len=1) :: mode = 'r'           !! `r`, `w` or `a`
    end type zip_state

    type, extends(zarr_store), public :: zarr_zip_store
        private
        type(zip_state), pointer :: state => null()
    contains
        !> Open the archive at a path: mode `r` (default), `w` or `a`.
        procedure :: open => zip_store_open
        !> Write the changes (modes `w` and `a`) and close the archive.
        procedure :: close => zip_store_close
        !> True if the archive is open.
        procedure :: is_open => zip_store_is_open
        procedure :: get => zip_get
        procedure :: get_range => zip_get_range
        procedure :: set => zip_set
        procedure :: delete => zip_delete
        procedure :: exists => zip_exists
        procedure :: list_dir => zip_list_dir
        procedure :: delete_prefix => zip_delete_prefix
        procedure :: describe => zip_describe
    end type zarr_zip_store

contains

    !> Open the archive at `path`. Mode `r` reads it; `w` starts a new
    !> archive there at once (replacing any file); `a` changes an existing
    !> archive, or starts a new one if there is no file.
    subroutine zip_store_open(self, path, stat, errmsg, mode)
        class(zarr_zip_store), intent(inout) :: self  !! the store (not open)
        character(len=*), intent(in) :: path  !! file of the archive
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=*), intent(in), optional :: mode  !! `r` (default), `w` or `a`
        character(len=1) :: m
        character(len=:), allocatable :: msg
        logical :: exists, fresh
        integer :: zs
        character(len=*), parameter :: placeholder = 'zarr-fortran-placeholder'

        if (associated(self%state)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'the ZIP store is already open')
            return
        end if
        m = 'r'
        if (present(mode)) m = mode
        if (m /= 'r' .and. m /= 'w' .and. m /= 'a') then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'ZIP store mode must be "r", "w" or "a"')
            return
        end if
        allocate(self%state)
        self%state%path = path
        self%state%mode = m
        inquire(file=path, exist=exists)
        zs = ZIP_OK
        fresh = m == 'w' .or. (m == 'a' .and. .not. exists)
        if (m == 'a' .and. exists) then
            call self%state%zip%open(path, 'a', stat=zs, errmsg=msg)
            ! An archive with no entries is started again (see below).
            if (zs == ZIP_OK .and. self%state%zip%count() == 0) then
                call self%state%zip%close(stat=zs, errmsg=msg)
                fresh = .true.
            end if
        end if
        ! zip-fortran reads archives open in mode 'a' only if they exist, so a
        ! new archive is first written and then opened again. zip-fortran
        ! 0.4.0 also cannot add to an archive opened with no entries at all,
        ! so the new archive holds one placeholder, removed at once.
        if (zs == ZIP_OK .and. fresh) then
            call self%state%zip%open(path, 'w', stat=zs, errmsg=msg)
            if (zs == ZIP_OK) call self%state%zip%add_bytes(placeholder, [integer(int8) ::], level=0, &
                stat=zs, errmsg=msg)
            if (zs == ZIP_OK) call self%state%zip%close(stat=zs, errmsg=msg)
            if (zs == ZIP_OK) call self%state%zip%open(path, 'a', stat=zs, errmsg=msg)
            if (zs == ZIP_OK) call self%state%zip%remove(placeholder, stat=zs, errmsg=msg)
        else if (zs == ZIP_OK .and. m == 'r') then
            call self%state%zip%open(path, 'r', stat=zs, errmsg=msg)
        end if
        if (zs /= ZIP_OK) then
            deallocate(self%state)
            call zarr_fail(stat, errmsg, merge(ZARR_ERR_NOT_FOUND, ZARR_ERR_IO, m == 'r' .and. .not. exists), &
                'cannot open the ZIP archive "' // path // '": ' // msg)
            return
        end if
        stat = ZARR_OK
    end subroutine zip_store_open

    !> Close the archive; in modes `w` and `a` the changes are written first.
    subroutine zip_store_close(self, stat, errmsg)
        class(zarr_zip_store), intent(inout) :: self  !! the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: msg
        integer :: zs
        stat = ZARR_OK
        if (.not. associated(self%state)) return
        call self%state%zip%close(stat=zs, errmsg=msg)
        if (zs /= ZIP_OK) call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'writing the ZIP archive "' // &
            self%state%path // '": ' // msg)
        deallocate(self%state)
        nullify(self%state)
    end subroutine zip_store_close

    !> True if the archive is open.
    logical function zip_store_is_open(self)
        class(zarr_zip_store), intent(in) :: self  !! the store
        zip_store_is_open = associated(self%state)
    end function zip_store_is_open

    !> True if the store is open; otherwise an error. With `writing`, it must
    !> also be open for writing.
    logical function usable(self, writing, stat, errmsg)
        class(zarr_zip_store), intent(in) :: self  !! the store
        logical, intent(in) :: writing  !! the operation changes the archive
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        usable = .false.
        if (.not. associated(self%state)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'the ZIP store is not open')
        else if (writing .and. self%state%mode == 'r') then
            call zarr_fail(stat, errmsg, ZARR_ERR_ARGUMENT, 'the ZIP archive "' // self%state%path // &
                '" is open for reading only')
        else
            stat = ZARR_OK
            usable = .true.
        end if
    end function usable

    !> The entry of `key`.
    subroutine zip_get(self, key, value, stat, errmsg)
        class(zarr_zip_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int8), allocatable, intent(out) :: value(:)  !! the value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: msg
        integer :: zs
        if (.not. usable(self, .false., stat, errmsg)) return
        if (.not. self%state%zip%has_entry(key)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no value for ' // self%describe(key))
            return
        end if
        call self%state%zip%extract(key, to_bytes=value, stat=zs, errmsg=msg)
        if (zs == ZIP_OK) then
            if (.not. allocated(value)) allocate(value(0))
        else
            call zarr_fail(stat, errmsg, merge(ZARR_ERR_CHECKSUM, ZARR_ERR_IO, zs == ZIP_ERR_CRC), &
                'reading ' // self%describe(key) // ': ' // msg)
        end if
    end subroutine zip_get

    !> Part of an entry (the whole entry is read).
    subroutine zip_get_range(self, key, offset, length, value, stat, errmsg)
        class(zarr_zip_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int64), intent(in) :: offset  !! first byte, 0-based; if negative, start that many bytes from the end
        integer(int64), intent(in) :: length  !! number of bytes; if negative, up to the end
        integer(int8), allocatable, intent(out) :: value(:)  !! the bytes read
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int8), allocatable :: all(:)
        integer(int64) :: first, last
        call self%get(key, all, stat, errmsg)
        if (stat /= ZARR_OK) return
        call zarr_byte_range(size(all, kind=int64), offset, length, first, last)
        value = all(first + 1:last)
    end subroutine zip_get_range

    !> Write the entry of `key`, replacing any previous one.
    subroutine zip_set(self, key, value, stat, errmsg)
        class(zarr_zip_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int8), intent(in) :: value(:)  !! value to store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: msg
        integer :: zs
        if (.not. usable(self, .true., stat, errmsg)) return
        zs = ZIP_OK
        if (self%state%zip%has_entry(key)) call self%state%zip%remove(key, stat=zs, errmsg=msg)
        if (zs == ZIP_OK) call self%state%zip%add_bytes(key, value, level=0, stat=zs, errmsg=msg)
        if (zs /= ZIP_OK) call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'writing ' // self%describe(key) // ': ' // msg)
    end subroutine zip_set

    !> Remove the entry of `key`, if there is one.
    subroutine zip_delete(self, key, stat, errmsg)
        class(zarr_zip_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: msg
        integer :: zs
        if (.not. usable(self, .true., stat, errmsg)) return
        if (.not. self%state%zip%has_entry(key)) return
        call self%state%zip%remove(key, stat=zs, errmsg=msg)
        if (zs /= ZIP_OK .and. zs /= ZIP_ERR_NOT_FOUND) &
            call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'deleting ' // self%describe(key) // ': ' // msg)
    end subroutine zip_delete

    !> True if there is an entry for `key`.
    function zip_exists(self, key) result(exists)
        class(zarr_zip_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        logical :: exists
        exists = .false.
        if (associated(self%state)) exists = self%state%zip%has_entry(key)
    end function zip_exists

    !> Names of the entries in the archive, in its order.
    subroutine entry_names(self, names, stat, errmsg)
        class(zarr_zip_store), intent(in) :: self  !! the store (open)
        type(zarr_string), allocatable, intent(out) :: names(:)  !! the names
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zip_entry) :: e
        character(len=:), allocatable :: msg
        integer :: i, zs
        allocate(names(self%state%zip%count()))
        stat = ZARR_OK
        do i = 1, size(names)
            call self%state%zip%get_entry(i, e, stat=zs, errmsg=msg)
            if (zs /= ZIP_OK) then
                call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'listing the ZIP archive "' // self%state%path // &
                    '": ' // msg)
                return
            end if
            names(i)%s = e%name
        end do
    end subroutine entry_names

    !> The children of `prefix`, from the entry names (directory entries,
    !> ending in `/`, count as prefixes).
    subroutine zip_list_dir(self, prefix, keys, prefixes, stat, errmsg)
        class(zarr_zip_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
        type(zarr_string), allocatable, intent(out) :: keys(:)  !! names under `prefix` that have values
        type(zarr_string), allocatable, intent(out) :: prefixes(:)  !! names under `prefix` that have keys below them
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_string), allocatable :: names(:)
        character(len=:), allocatable :: pre, rest
        integer :: i, j

        allocate(keys(0), prefixes(0))
        if (.not. usable(self, .false., stat, errmsg)) return
        call entry_names(self, names, stat, errmsg)
        if (stat /= ZARR_OK) return
        pre = ''
        if (len(prefix) > 0) pre = prefix // '/'
        do i = 1, size(names)
            if (len(names(i)%s) <= len(pre)) cycle
            if (names(i)%s(1:len(pre)) /= pre) cycle
            rest = names(i)%s(len(pre) + 1:)
            j = index(rest, '/')
            if (j == 0) then
                if (.not. has(keys, rest)) keys = [keys, zarr_string(rest)]
            else if (j > 1) then
                if (.not. has(prefixes, rest(1:j - 1))) prefixes = [prefixes, zarr_string(rest(1:j - 1))]
            end if
        end do
        call zarr_sort_strings(keys)
        call zarr_sort_strings(prefixes)

    contains

        !> True if `list` holds `s`.
        pure logical function has(list, s)
            type(zarr_string), intent(in) :: list(:)  !! the list
            character(len=*), intent(in) :: s  !! the string
            integer :: k
            has = .false.
            do k = 1, size(list)
                if (list(k)%s == s .and. len(list(k)%s) == len(s)) then
                    has = .true.
                    return
                end if
            end do
        end function has

    end subroutine zip_list_dir

    !> Remove every entry under `prefix` (and `prefix` itself).
    subroutine zip_delete_prefix(self, prefix, stat, errmsg)
        class(zarr_zip_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_string), allocatable :: names(:)
        character(len=:), allocatable :: pre
        integer :: i
        logical :: match

        if (.not. usable(self, .true., stat, errmsg)) return
        call entry_names(self, names, stat, errmsg)
        if (stat /= ZARR_OK) return
        pre = ''
        if (len(prefix) > 0) pre = prefix // '/'
        do i = 1, size(names)
            associate (name => names(i)%s)
                match = name == prefix .and. len(name) == len(prefix)
                if (len(name) > len(pre)) match = match .or. name(1:len(pre)) == pre
                if (match) call self%delete(name, stat, errmsg)
            end associate
            if (stat /= ZARR_OK) return
        end do
    end subroutine zip_delete_prefix

    !> `"archive.zip" entry "key"`, for messages.
    function zip_describe(self, key) result(s)
        class(zarr_zip_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        character(len=:), allocatable :: s
        if (associated(self%state)) then
            s = '"' // key // '" in "' // self%state%path // '"'
        else
            s = '"' // key // '" (ZIP store, not open)'
        end if
    end function zip_describe

end module zarr_store_zip
