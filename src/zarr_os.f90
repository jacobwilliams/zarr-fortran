!> Operating-system layer: directory listing, creation and recursive deletion.
!>
!> Standard Fortran can read, write and delete files, but cannot list or
!> remove a directory. This module binds the few C library functions that
!> can: `opendir`, `readdir`, `closedir`, `rmdir` and `unlink`. They exist
!> under these names on Linux, macOS and Windows (MinGW), so, as in
!> zip-fortran, no preprocessor is needed. (gfortran defines no operating
!> system macros anyway, `__APPLE__` included.)
!>
!> `readdir` returns a `struct dirent`, whose layout differs between C
!> libraries: the name starts at byte 19 on Linux, 21 on macOS (64-bit
!> inodes), and 8 on MinGW and in macOS's older x86-64 layout. Rather than
!> trust one guess per platform, the first listing finds the offset at which
!> the entries `.` and `..`, which every directory lists, appear by name.
module zarr_os
    use, intrinsic :: iso_c_binding, only: c_int, c_char, c_ptr, c_null_char, &
        c_associated, c_f_pointer
    use zarr_kinds
    use zip_os, only: zip_make_dir
    implicit none
    private

    public :: zarr_list_directory, zarr_is_directory, zarr_make_dirs, zarr_remove_tree

    interface
        !> C `opendir`: open a directory for listing (null on failure).
        function c_opendir(path) bind(C, name='opendir') result(dir)
            import :: c_char, c_ptr
            character(kind=c_char), dimension(*), intent(in) :: path  !! directory, null-terminated
            type(c_ptr) :: dir
        end function c_opendir

        !> C `readdir`: the next entry (null at the end).
        function c_readdir(dir) bind(C, name='readdir') result(entry)
            import :: c_ptr
            type(c_ptr), value :: dir  !! directory stream from `opendir`
            type(c_ptr) :: entry
        end function c_readdir

        !> C `closedir`: close a directory stream.
        function c_closedir(dir) bind(C, name='closedir') result(r)
            import :: c_ptr, c_int
            type(c_ptr), value :: dir  !! directory stream from `opendir`
            integer(c_int) :: r
        end function c_closedir

        !> C `rmdir`: remove an empty directory (0 on success).
        function c_rmdir(path) bind(C, name='rmdir') result(r)
            import :: c_char, c_int
            character(kind=c_char), dimension(*), intent(in) :: path  !! empty directory to remove, null-terminated
            integer(c_int) :: r
        end function c_rmdir

        !> C `unlink`: remove a file or link, never a directory (0 on success).
        function c_unlink(path) bind(C, name='unlink') result(r)
            import :: c_char, c_int
            character(kind=c_char), dimension(*), intent(in) :: path  !! file or link to remove, null-terminated
            integer(c_int) :: r
        end function c_unlink
    end interface

    !> Where `d_name` may start in a `struct dirent`, smallest first.
    integer, parameter :: CANDIDATE_OFFSETS(3) = [8, 19, 21]
    !> Longest name read from an entry.
    integer, parameter :: MAX_NAME = 1024

    !> Offset of `d_name` once known; negative until the first listing.
    integer, save :: name_offset = -1

contains

    !> True if `path` is a directory that can be listed.
    function zarr_is_directory(path) result(is_dir)
        character(len=*), intent(in) :: path  !! a path
        logical :: is_dir
        type(c_ptr) :: dir
        integer(c_int) :: r
        dir = c_opendir(path // c_null_char)
        is_dir = c_associated(dir)
        if (is_dir) r = c_closedir(dir)
    end function zarr_is_directory

    !> Create directory `path` and any missing parents (like `mkdir -p`).
    !> Only the missing ones are made, so the others need not be writable
    !> (zip-fortran's `zip_make_dirs` writes a probe file in each, so it fails
    !> below an existing read-only directory such as `/home`).
    subroutine zarr_make_dirs(path, stat)
        character(len=*), intent(in) :: path  !! directory to create
        integer, intent(out) :: stat  !! 0 if the directory exists afterwards, nonzero otherwise
        integer :: i
        stat = 0
        do i = 2, len(path) + 1
            if (i <= len(path)) then
                if (path(i:i) /= '/' .and. path(i:i) /= '\') cycle
            end if
            if (zarr_is_directory(path(1:i - 1))) cycle
            call zip_make_dir(path(1:i - 1), stat)
            if (stat /= 0) return
        end do
    end subroutine zarr_make_dirs

    !> Names of the entries of directory `path`, without `.` and `..`, in no
    !> particular order. A missing directory is an error (`ZARR_ERR_NOT_FOUND`).
    subroutine zarr_list_directory(path, names, stat, errmsg)
        character(len=*), intent(in) :: path  !! the directory
        type(zarr_string), allocatable, intent(out) :: names(:)  !! names of its entries
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(c_ptr) :: dir, entry
        type(zarr_string), allocatable :: tmp(:)
        character(len=:), allocatable :: name
        integer(c_int) :: r
        integer :: n

        allocate(names(0))
        if (name_offset < 0) then
            call calibrate(path)
            if (name_offset < 0) call calibrate('.')
            if (name_offset < 0) then
                if (zarr_is_directory(path)) then
                    call zarr_fail(stat, errmsg, ZARR_ERR_IO, &
                        'cannot read directory entries on this platform (listing "' // path // '")')
                else
                    call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no directory "' // path // '"')
                end if
                return
            end if
        end if

        dir = c_opendir(path // c_null_char)
        if (.not. c_associated(dir)) then
            call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no directory "' // path // '"')
            return
        end if
        stat = ZARR_OK
        allocate(tmp(16))
        n = 0
        do
            entry = c_readdir(dir)
            if (.not. c_associated(entry)) exit
            name = entry_name(entry, name_offset)
            if (name == '.' .or. name == '..' .or. len(name) == 0) cycle
            if (n == size(tmp)) call grow(tmp)
            n = n + 1
            call move_alloc(name, tmp(n)%s)
        end do
        r = c_closedir(dir)
        names = tmp(1:n)
    end subroutine zarr_list_directory

    !> Delete `path` and, if it is a directory, everything in it. Symbolic
    !> links are removed, never followed. A missing path is not an error.
    recursive subroutine zarr_remove_tree(path, stat, errmsg)
        character(len=*), intent(in) :: path  !! file or directory to delete
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure

        type(zarr_string), allocatable :: names(:)
        logical :: exists
        integer :: i

        stat = ZARR_OK
        ! A file or a link (to a file or a directory) is removed as it is.
        if (c_unlink(path // c_null_char) == 0) return
        if (.not. zarr_is_directory(path)) then
            inquire(file=path, exist=exists)
            if (exists) call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot delete "' // path // '"')
            return
        end if
        call zarr_list_directory(path, names, stat, errmsg)
        if (stat /= ZARR_OK) return
        do i = 1, size(names)
            call zarr_remove_tree(path // '/' // names(i)%s, stat, errmsg)
            if (stat /= ZARR_OK) return
        end do
        if (c_rmdir(path // c_null_char) /= 0) then
            call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot delete directory "' // path // '"')
        end if
    end subroutine zarr_remove_tree

    !> Find where `d_name` starts by listing `path`: the smallest candidate
    !> offset at which both `.` and `..` appear. Leaves `name_offset` alone if
    !> the directory cannot be opened or lacks them (a Windows drive root).
    subroutine calibrate(path)
        character(len=*), intent(in) :: path  !! a directory to list
        type(c_ptr) :: dir, entry
        character(kind=c_char), pointer :: raw(:)
        integer :: seen(size(CANDIDATE_OFFSETS)), k, off
        integer(c_int) :: r

        dir = c_opendir(path // c_null_char)
        if (.not. c_associated(dir)) return
        seen = 0
        do
            entry = c_readdir(dir)
            if (.not. c_associated(entry)) exit
            ! Every layout's entry is at least 24 bytes long.
            call c_f_pointer(entry, raw, [24])
            do k = 1, size(CANDIDATE_OFFSETS)
                off = CANDIDATE_OFFSETS(k)
                if (raw(off + 1) /= '.') cycle
                if (raw(off + 2) == c_null_char) then
                    seen(k) = ior(seen(k), 1)
                else if (raw(off + 2) == '.' .and. raw(off + 3) == c_null_char) then
                    seen(k) = ior(seen(k), 2)
                end if
            end do
        end do
        r = c_closedir(dir)
        do k = 1, size(CANDIDATE_OFFSETS)
            if (seen(k) == 3) then
                name_offset = CANDIDATE_OFFSETS(k)
                return
            end if
        end do
    end subroutine calibrate

    !> The NUL-terminated name at byte `offset` of a directory entry.
    function entry_name(entry, offset) result(name)
        type(c_ptr), intent(in) :: entry  !! entry returned by `readdir`
        integer, intent(in) :: offset  !! where the name starts in it
        character(len=:), allocatable :: name
        character(kind=c_char), pointer :: raw(:)
        integer :: n, i
        call c_f_pointer(entry, raw, [offset + MAX_NAME])
        n = 0
        do while (n < MAX_NAME)
            if (raw(offset + n + 1) == c_null_char) exit
            n = n + 1
        end do
        allocate(character(len=n) :: name)
        do i = 1, n
            name(i:i) = raw(offset + i)
        end do
    end function entry_name

    !> Double the size of a list, keeping its strings.
    pure subroutine grow(list)
        type(zarr_string), allocatable, intent(inout) :: list(:)  !! the list, doubled in size
        type(zarr_string), allocatable :: bigger(:)
        integer :: i
        allocate(bigger(2 * size(list)))
        do i = 1, size(list)
            call move_alloc(list(i)%s, bigger(i)%s)
        end do
        call move_alloc(bigger, list)
    end subroutine grow

end module zarr_os
