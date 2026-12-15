!> A store in a directory of the local file system: key `a/b/c` is the file
!> `<root>/a/b/c`. This is the layout of zarr-python's `LocalStore`.
!>
!> A value is written to `<file>.partial` first and then renamed over the
!> file, so readers never see half-written chunks.
module zarr_store_directory
    use zarr_kinds
    use zarr_store_base
    use zarr_os
    use zip_os, only: zip_replace_file, zip_delete_file
    implicit none
    private

    type, extends(zarr_store), public :: zarr_directory_store
        private
        character(len=:), allocatable :: root
        character(len=:), allocatable :: sep  !! `/` between the root and a key; empty for no root or `/`
    contains
        procedure :: get => dir_get
        procedure :: get_range => dir_get_range
        procedure :: set => dir_set
        procedure :: delete => dir_delete
        procedure :: exists => dir_exists
        procedure :: list_dir => dir_list_dir
        procedure :: delete_prefix => dir_delete_prefix
        procedure :: describe => dir_describe
        procedure :: file_path => dir_file_path
        procedure :: concurrent => dir_concurrent
    end type zarr_directory_store

    !> `zarr_directory_store(root)`: a store in directory `root`, which is
    !> created when the first value is written.
    interface zarr_directory_store
        module procedure new_directory_store
    end interface zarr_directory_store

    character(len=*), parameter :: PARTIAL_SUFFIX = '.partial'

contains

    !> A store in directory `root` (trailing separators dropped).
    function new_directory_store(root) result(store)
        character(len=*), intent(in) :: root  !! directory holding the store
        type(zarr_directory_store) :: store
        integer :: n
        n = len(root)
        ! drop trailing separators, but keep a lone '/'
        do while (n > 1)
            if (root(n:n) /= '/' .and. root(n:n) /= '\') exit
            n = n - 1
        end do
        store%root = root(1:n)
        store%sep = '/'
        if (n == 0 .or. store%root == '/') store%sep = ''
    end function new_directory_store

    !> 1 if `n` is positive, else 0.
    pure integer function one_if_positive(n)
        integer, intent(in) :: n  !! a length
        one_if_positive = 0
        if (n > 0) one_if_positive = 1
    end function one_if_positive

    !> File name of `key`.
    pure function dir_file_path(self, key) result(path)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        ! A length known before the call, as chunks are read in parallel (see
        ! `zarr_itoa`). No commas in it: FORD cannot parse them there.
        character(len=len(self%root) + len(key) + len(self%sep) * one_if_positive(len(key))) :: path
        if (len(key) == 0) then
            path = self%root
        else
            path = self%root // self%sep // key
        end if
    end function dir_file_path

    !> The file name of `key`, quoted, for messages.
    function dir_describe(self, key) result(s)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        character(len=:), allocatable :: s
        s = '"' // self%file_path(key) // '"'
    end function dir_describe

    !> Open `key` for reading; `n` is its size.
    subroutine open_value(self, key, unit, n, stat, errmsg)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer, intent(out) :: unit  !! unit open on the file
        integer(int64), intent(out) :: n  !! size of the file in bytes
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: ios
        character(len=:), allocatable :: path
        path = self%file_path(key)
        n = 0
        open(newunit=unit, file=path, access='stream', form='unformatted', action='read', &
             status='old', iostat=ios)
        if (ios /= 0) then
            if (self%exists(key)) then
                call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot open "' // path // '"')
            else
                call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no file "' // path // '"')
            end if
            return
        end if
        ! Some compilers' run-times (gfortran's) open directories too.
        if (zarr_is_directory(path)) then
            close(unit)
            call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, '"' // path // '" is a directory')
            return
        end if
        inquire(unit=unit, size=n)
        if (n < 0) then
            close(unit)
            call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot find the size of "' // path // '"')
            return
        end if
        stat = ZARR_OK
    end subroutine open_value

    !> Value of a key: the contents of its file.
    subroutine dir_get(self, key, value, stat, errmsg)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int8), allocatable, intent(out) :: value(:)  !! the value
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call dir_get_range(self, key, 0_int64, -1_int64, value, stat, errmsg)
    end subroutine dir_get

    !> Part of a key's value (see `zarr_store%get_range`).
    subroutine dir_get_range(self, key, offset, length, value, stat, errmsg)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int64), intent(in) :: offset  !! first byte, 0-based; if negative, start that many bytes from the end
        integer(int64), intent(in) :: length  !! number of bytes; if negative, up to the end
        integer(int8), allocatable, intent(out) :: value(:)  !! the bytes read
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: unit, ios
        integer(int64) :: n, first, last
        call open_value(self, key, unit, n, stat, errmsg)
        if (stat /= ZARR_OK) return
        call zarr_byte_range(n, offset, length, first, last)
        allocate(value(last - first))
        ios = 0
        if (last > first) read(unit, pos=first + 1, iostat=ios) value
        close(unit)
        if (ios /= 0) call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot read "' // self%file_path(key) // '"')
    end subroutine dir_get_range

    !> Every key is its own file, and partial files are named after their
    !> key, so any number of threads may read and write different keys.
    pure logical function dir_concurrent(self, writing)
        class(zarr_directory_store), intent(in) :: self  !! the store
        logical, intent(in) :: writing  !! the calls include `set` and `delete`
        dir_concurrent = .true.
        if (allocated(self%root) .or. writing) continue
    end function dir_concurrent

    !> Write a key's file, creating directories as needed. A directory of
    !> the same name is left alone: that is an error.
    subroutine dir_set(self, key, value, stat, errmsg)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer(int8), intent(in) :: value(:)  !! value to store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        character(len=:), allocatable :: path, tmp
        integer :: unit, ios, slash

        path = self%file_path(key)
        if (zarr_is_directory(path)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot write "' // path // '": it is a directory')
            return
        end if
        tmp = path // PARTIAL_SUFFIX
        open(newunit=unit, file=tmp, access='stream', form='unformatted', action='write', &
             status='replace', iostat=ios)
        if (ios /= 0) then
            ! Most likely the directory is missing: make it, then try again. One
            ! thread at a time: if two make the same directory, the loser's
            ! check that it exists (zip-fortran's) writes a probe file in it,
            ! which two threads cannot both open.
            slash = max(index(path, '/', back=.true.), index(path, '\', back=.true.))
            !$omp critical (zarr_make_dirs)
            if (slash > 1) call zarr_make_dirs(path(1:slash - 1), ios)
            !$omp end critical (zarr_make_dirs)
            open(newunit=unit, file=tmp, access='stream', form='unformatted', action='write', &
                 status='replace', iostat=ios)
            if (ios /= 0) then
                call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot create "' // tmp // '"')
                return
            end if
        end if
        write(unit, iostat=ios) value
        if (ios /= 0) then
            close(unit, status='delete')
            call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot write "' // tmp // '"')
            return
        end if
        close(unit, iostat=ios)
        if (ios == 0) call zip_replace_file(tmp, path, ios)
        if (ios /= 0) then
            call zip_delete_file(tmp, ios)
            call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot write "' // path // '"')
            return
        end if
        stat = ZARR_OK
    end subroutine dir_set

    !> Delete a key's file, if there is one.
    subroutine dir_delete(self, key, stat, errmsg)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: ios
        stat = ZARR_OK
        if (.not. self%exists(key)) return
        call zip_delete_file(self%file_path(key), ios)
        if (ios /= 0) call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot delete "' // self%file_path(key) // '"')
    end subroutine dir_delete

    !> True if the key's file exists (and is not a directory).
    function dir_exists(self, key) result(exists)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: key  !! key, relative to the top of the store
        logical :: exists
        character(len=:), allocatable :: path
        path = self%file_path(key)
        inquire(file=path, exist=exists)
        if (exists) exists = .not. zarr_is_directory(path)
    end function dir_exists

    !> Files (`keys`) and directories (`prefixes`) in the directory of `prefix`.
    subroutine dir_list_dir(self, prefix, keys, prefixes, stat, errmsg)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
        type(zarr_string), allocatable, intent(out) :: keys(:)  !! names under `prefix` that have values
        type(zarr_string), allocatable, intent(out) :: prefixes(:)  !! names under `prefix` that have keys below them
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        type(zarr_string), allocatable :: names(:)
        character(len=:), allocatable :: dir
        logical, allocatable :: is_dir(:)
        integer :: i, n

        allocate(keys(0), prefixes(0))
        stat = ZARR_OK
        dir = self%file_path(prefix)
        if (.not. zarr_is_directory(dir)) return
        call zarr_list_directory(dir, names, stat, errmsg)
        if (stat /= ZARR_OK) return
        allocate(is_dir(size(names)))
        do i = 1, size(names)
            is_dir(i) = zarr_is_directory(dir // '/' // names(i)%s)
            n = len(names(i)%s)
            ! a value being written is not a key yet
            if (.not. is_dir(i) .and. n > len(PARTIAL_SUFFIX)) then
                if (names(i)%s(n - len(PARTIAL_SUFFIX) + 1:) == PARTIAL_SUFFIX) names(i)%s = ''
            end if
        end do
        keys = pack(names, .not. is_dir .and. [(len(names(i)%s) > 0, i = 1, size(names))])
        prefixes = pack(names, is_dir)
        call zarr_sort_strings(keys)
        call zarr_sort_strings(prefixes)
    end subroutine dir_list_dir

    !> Delete the directory of `prefix` and everything in it.
    subroutine dir_delete_prefix(self, prefix, stat, errmsg)
        class(zarr_directory_store), intent(in) :: self  !! the store
        character(len=*), intent(in) :: prefix  !! key prefix, `''` for the top of the store
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_remove_tree(self%file_path(prefix), stat, errmsg)
    end subroutine dir_delete_prefix

end module zarr_store_directory
