!> Minimal assertion helpers for `fpm test`. Failures are counted and reported;
!> `assert_summary` stops with a non-zero exit code if any check failed.
module zarr_assert
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64
    implicit none
    private

    integer, save :: n_checks = 0
    integer, save :: n_failed = 0

    public :: check, assert_summary, assert_equal, read_file_bytes, read_file_text, file_exists, hex

    interface assert_equal
        module procedure eq_int32, eq_int64, eq_int64_1, eq_bytes, eq_string, eq_logical
    end interface assert_equal

contains

    !> Record a check: passes if `cond` holds.
    subroutine check(cond, name)
        logical, intent(in) :: cond  !! condition that must hold
        character(len=*), intent(in) :: name  !! check name
        n_checks = n_checks + 1
        if (.not. cond) then
            n_failed = n_failed + 1
            write(*, '(a)') 'FAIL: ' // name
        end if
    end subroutine check

    !> Check that two int32 values are equal.
    subroutine eq_int32(got, want, name)
        integer(int32), intent(in) :: got  !! value obtained
        integer(int32), intent(in) :: want  !! value expected
        character(len=*), intent(in) :: name  !! check name
        call check(got == want, name)
        if (got /= want) write(*, '(4x,a,i0,a,i0)') 'got ', got, ', want ', want
    end subroutine eq_int32

    !> Check that two int64 values are equal.
    subroutine eq_int64(got, want, name)
        integer(int64), intent(in) :: got  !! value obtained
        integer(int64), intent(in) :: want  !! value expected
        character(len=*), intent(in) :: name  !! check name
        call check(got == want, name)
        if (got /= want) write(*, '(4x,a,i0,a,i0)') 'got ', got, ', want ', want
    end subroutine eq_int64

    !> Check that two int64 vectors are equal.
    subroutine eq_int64_1(got, want, name)
        integer(int64), intent(in) :: got(:)  !! values obtained
        integer(int64), intent(in) :: want(:)  !! values expected
        character(len=*), intent(in) :: name  !! check name
        logical :: same
        same = size(got) == size(want)
        if (same) same = all(got == want)
        call check(same, name)
        if (.not. same) write(*, '(4x,a,*(i0,:,","))') 'got ', got
        if (.not. same) write(*, '(4x,a,*(i0,:,","))') 'want ', want
    end subroutine eq_int64_1

    !> Check that two logicals are equal.
    subroutine eq_logical(got, want, name)
        logical, intent(in) :: got  !! value obtained
        logical, intent(in) :: want  !! value expected
        character(len=*), intent(in) :: name  !! check name
        call check(got .eqv. want, name)
    end subroutine eq_logical

    !> Check that two strings are equal.
    subroutine eq_string(got, want, name)
        character(len=*), intent(in) :: got  !! value obtained
        character(len=*), intent(in) :: want  !! value expected
        character(len=*), intent(in) :: name  !! check name
        call check(got == want .and. len(got) == len(want), name)
        if (got /= want .or. len(got) /= len(want)) &
            write(*, '(4x,a)') 'got "' // got // '", want "' // want // '"'
    end subroutine eq_string

    !> Check that two byte arrays are equal.
    subroutine eq_bytes(got, want, name)
        integer(int8), intent(in) :: got(:)  !! value obtained
        integer(int8), intent(in) :: want(:)  !! value expected
        character(len=*), intent(in) :: name  !! check name
        logical :: same
        same = size(got) == size(want)
        if (same) same = all(got == want)
        call check(same, name)
        if (.not. same) then
            write(*, '(4x,a)') 'got  ' // hex(got)
            write(*, '(4x,a)') 'want ' // hex(want)
        end if
    end subroutine eq_bytes

    !> Bytes as space-separated hex, e.g. "08 96 01".
    function hex(b) result(s)
        integer(int8), intent(in) :: b(:)  !! bytes
        character(len=:), allocatable :: s
        character(len=*), parameter :: digits = '0123456789abcdef'
        integer :: i, u
        s = ''
        do i = 1, size(b)
            u = iand(int(b(i)), 255)
            s = s // digits(u/16+1:u/16+1) // digits(mod(u,16)+1:mod(u,16)+1)
            if (i < size(b)) s = s // ' '
        end do
    end function hex

    !> Whole file as bytes. Stops the test program if the file cannot be opened.
    subroutine read_file_bytes(path, b)
        character(len=*), intent(in) :: path  !! file to read
        integer(int8), allocatable, intent(out) :: b(:)  !! its contents
        integer :: u, n, ios
        open(newunit=u, file=path, access='stream', form='unformatted', status='old', &
             action='read', iostat=ios)
        if (ios /= 0) then
            write(*, '(a)') 'cannot open ' // path
            error stop 1
        end if
        inquire(unit=u, size=n)
        allocate(b(n))
        if (n > 0) read(u) b
        close(u)
    end subroutine read_file_bytes

    !> Whole file as a string. Stops the test program if it cannot be opened.
    function read_file_text(path) result(s)
        character(len=*), intent(in) :: path  !! file to read
        character(len=:), allocatable :: s
        integer(int8), allocatable :: b(:)
        call read_file_bytes(path, b)
        allocate(character(len=size(b)) :: s)
        if (size(b) > 0) s = transfer(b, s)
    end function read_file_text

    !> True if a file exists.
    logical function file_exists(path)
        character(len=*), intent(in) :: path  !! file name
        inquire(file=path, exist=file_exists)
    end function file_exists

    !> Print the number of checks passed; stop with an error if any failed.
    subroutine assert_summary()
        write(*, '(i0,a,i0,a)') n_checks - n_failed, ' of ', n_checks, ' checks passed'
        if (n_failed > 0) error stop 1
    end subroutine assert_summary

end module zarr_assert
