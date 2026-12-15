!> Operating-system layer: directory listing, creation and recursive deletion.
!>
!> Standard Fortran can read, write and delete files, but cannot list or
!> remove a directory. This module binds the few C library functions that
!> can, which differ between systems:
!>
!> - Linux, macOS and other POSIX systems: `opendir`, `readdir`, `closedir`,
!>   `rmdir` and `unlink`.
!> - Windows: `_findfirst64`, `_findnext64`, `_findclose`, `_rmdir` and
!>   `_unlink`. Microsoft's C runtime, which ifx links, has no `dirent`
!>   functions, and these are in it and in MinGW's alike.
!>
!> The choice is made when this file is preprocessed: `ZARR_WINDOWS` is
!> defined by fpm on Windows (the `platform` feature in `fpm.toml`, on by
!> default, also when zarr-fortran is a dependency). Other build systems
!> can define it, or rely on `_WIN32` where the compiler defines it.
!>
!> On POSIX systems `readdir` returns a `struct dirent`, whose layout differs
!> between C libraries: the name starts at byte 19 on Linux, 21 on macOS
!> (64-bit inodes), and 8 in macOS's older x86-64 layout. Rather than trust
!> one guess per platform, the first listing finds the offset at which the
!> entries `.` and `..`, which every directory lists, appear by name. On
!> Windows the entry (`struct __finddata64_t`) has one fixed layout.
module zarr_os
    use, intrinsic :: iso_c_binding, only: c_int, c_char, c_ptr, c_null_char, &
        c_associated, c_f_pointer, c_intptr_t, c_int64_t
    use zarr_kinds
    use zip_os, only: zip_make_dir
    implicit none
    private

#if defined(ZARR_WINDOWS) || defined(_WIN32)
#define ZARR_OS_WINDOWS
#endif

    public :: zarr_list_directory, zarr_is_directory, zarr_make_dirs, zarr_remove_tree

#ifdef ZARR_OS_WINDOWS
    !> A directory entry, `struct __finddata64_t` of the Windows C runtime.
    type, bind(C) :: find_data
        integer(c_int) :: attrib = 0                !! attributes (`_A_SUBDIR` and others)
        integer(c_int64_t) :: time_create = 0       !! creation time
        integer(c_int64_t) :: time_access = 0       !! last access time
        integer(c_int64_t) :: time_write = 0        !! last write time
        integer(c_int64_t) :: size = 0              !! size in bytes
        character(kind=c_char) :: name(260) = c_null_char  !! the name, NUL-terminated
    end type find_data

    interface
        !> C `_findfirst64`: the first entry matching a pattern (-1 if none).
        function c_findfirst64(pattern, data) bind(C, name='_findfirst64') result(handle)
            import :: c_char, c_intptr_t, find_data
            character(kind=c_char), dimension(*), intent(in) :: pattern  !! pattern, null-terminated
            type(find_data), intent(out) :: data  !! the entry
            integer(c_intptr_t) :: handle
        end function c_findfirst64

        !> C `_findnext64`: the next entry (0 on success, -1 at the end).
        function c_findnext64(handle, data) bind(C, name='_findnext64') result(r)
            import :: c_int, c_intptr_t, find_data
            integer(c_intptr_t), value :: handle  !! search handle from `_findfirst64`
            type(find_data), intent(out) :: data  !! the entry
            integer(c_int) :: r
        end function c_findnext64

        !> C `_findclose`: end a search.
        function c_findclose(handle) bind(C, name='_findclose') result(r)
            import :: c_int, c_intptr_t
            integer(c_intptr_t), value :: handle  !! search handle from `_findfirst64`
            integer(c_int) :: r
        end function c_findclose

        !> C `_rmdir`: remove an empty directory, or a link to one (0 on success).
        function c_rmdir(path) bind(C, name='_rmdir') result(r)
            import :: c_char, c_int
            character(kind=c_char), dimension(*), intent(in) :: path  !! directory to remove, null-terminated
            integer(c_int) :: r
        end function c_rmdir

        !> C `_unlink`: remove a file, never a directory (0 on success).
        function c_unlink(path) bind(C, name='_unlink') result(r)
            import :: c_char, c_int
            character(kind=c_char), dimension(*), intent(in) :: path  !! file to remove, null-terminated
            integer(c_int) :: r
        end function c_unlink
    end interface

    !> What `_findfirst64` returns when nothing matches.
    integer(c_intptr_t), parameter :: NO_HANDLE = -1
#else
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
#endif

contains

    !> True if `path` is a directory that can be listed.
    function zarr_is_directory(path) result(is_dir)
        character(len=*), intent(in) :: path  !! a path
        logical :: is_dir
        integer(c_int) :: r
#ifdef ZARR_OS_WINDOWS
        type(find_data) :: data
        integer(c_intptr_t) :: handle
        is_dir = .false.
        if (len(path) == 0) return
        handle = find_first(path, data)
        is_dir = handle /= NO_HANDLE
        if (is_dir) r = c_findclose(handle)
#else
        type(c_ptr) :: dir
        dir = c_opendir(path // c_null_char)
        is_dir = c_associated(dir)
        if (is_dir) r = c_closedir(dir)
#endif
    end function zarr_is_directory

    !> Create directory `path` and any missing parents (like `mkdir -p`).
    !> Only the missing ones are made, so the others need not be writable
    !> (such as `/home`, or `C:\Users`).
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

        type(zarr_string), allocatable :: tmp(:)
        character(len=:), allocatable :: name
        integer(c_int) :: r
        integer :: n
#ifdef ZARR_OS_WINDOWS
        type(find_data) :: data
        integer(c_intptr_t) :: handle

        allocate(names(0))
        handle = NO_HANDLE
        if (len(path) > 0) handle = find_first(path, data)
        if (handle == NO_HANDLE) then
            call zarr_fail(stat, errmsg, ZARR_ERR_NOT_FOUND, 'no directory "' // path // '"')
            return
        end if
        stat = ZARR_OK
        allocate(tmp(16))
        n = 0
        do
            name = data_name(data)
            call add(name)
            if (c_findnext64(handle, data) /= 0) exit
        end do
        r = c_findclose(handle)
#else
        type(c_ptr) :: dir, entry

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
            call add(name)
        end do
        r = c_closedir(dir)
#endif
        names = tmp(1:n)

    contains

        !> Keep `name` (moved into the list) unless it is `.`, `..` or empty.
        subroutine add(name)
            character(len=:), allocatable, intent(inout) :: name  !! name of an entry
            if (name == '.' .or. name == '..' .or. len(name) == 0) return
            if (n == size(tmp)) call grow(tmp)
            n = n + 1
            call move_alloc(name, tmp(n)%s)
        end subroutine add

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
        ! A file, or on POSIX systems a link (to a file or a directory), is
        ! removed as it is.
        if (c_unlink(path // c_null_char) == 0) return
        if (.not. zarr_is_directory(path)) then
            inquire(file=path, exist=exists)
            if (exists) call zarr_fail(stat, errmsg, ZARR_ERR_IO, 'cannot delete "' // path // '"')
            return
        end if
        ! An empty directory goes at once, and so does a link to a directory
        ! on Windows (which `_unlink` leaves): removing it does not touch
        ! what it points to.
        if (c_rmdir(path // c_null_char) == 0) return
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

#ifdef ZARR_OS_WINDOWS
    !> Start a search for the entries of directory `path` (the pattern `*`
    !> in it): a handle, or `NO_HANDLE` if `path` is not a directory.
    !> (Slash-star is not written as such in this file: the C preprocessor
    !> would take it for the start of a comment.)
    function find_first(path, data) result(handle)
        character(len=*), intent(in) :: path  !! the directory, not empty
        type(find_data), intent(out) :: data  !! its first entry
        integer(c_intptr_t) :: handle
        ! concatenations only (no function returning text): this runs on
        ! several threads at once
        if (path(len(path):len(path)) == '/' .or. path(len(path):len(path)) == '\') then
            handle = c_findfirst64(path // '*' // c_null_char, data)
        else
            handle = c_findfirst64(path // '/' // '*' // c_null_char, data)
        end if
    end function find_first

    !> The name in a directory entry.
    function data_name(data) result(name)
        type(find_data), intent(in) :: data  !! the entry
        character(len=:), allocatable :: name
        integer :: n, i
        n = 0
        do while (n < size(data%name))
            if (data%name(n + 1) == c_null_char) exit
            n = n + 1
        end do
        allocate(character(len=n) :: name)
        do i = 1, n
            name(i:i) = data%name(i)
        end do
    end function data_name
#else
    !> Find where `d_name` starts by listing `path`: the smallest candidate
    !> offset at which both `.` and `..` appear. Leaves `name_offset` alone if
    !> the directory cannot be opened or lacks them.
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
#endif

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
