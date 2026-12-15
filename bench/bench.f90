!> Benchmark program for `scripts/bench.py`: times writing or reading a
!> 3-D `float32` array that zarr-python created, so both libraries work
!> with the same metadata and codecs.
!>
!> Usage:
!>
!>     bench write PATH REPEATS
!>     bench read  PATH REPEATS
!>     bench part  PATH REPEATS S1 S2 S3 C1 C2 C3
!>
!> `write` fills the whole array from the formula in `value`, `read` reads
!> it all, and `part` reads the box that starts at element (S1, S2, S3)
!> (1-based) with extents (C1, C2, C3), all in Fortran order. Only the
!> `write` or `read` calls are timed. Prints one line: the fastest time
!> in seconds, the median, and the sum of the values read (or written),
!> for the driver to check.
program bench
    use zarr
    implicit none

    type(zarr_array) :: a
    character(len=:), allocatable :: mode, path, msg
    integer(int64), allocatable :: shp(:)
    integer(int64) :: start(3), count(3)
    real(real32), allocatable :: x(:, :, :)
    real(real64), allocatable :: t(:)
    real(real64) :: total
    integer :: repeats, stat, r, k

    mode = argument(1)
    path = argument(2)
    repeats = int(int_argument(3))
    call zarr_open_array(path, a, stat, msg)
    call stop_on_error('open ' // path)
    shp = a%shape()
    if (size(shp) /= 3) error stop 'bench: the array must have rank 3'
    if (a%data_type() /= 'float32') error stop 'bench: the array must hold float32'

    allocate(t(repeats))
    select case (mode)
    case ('write')
        allocate(x(shp(1), shp(2), shp(3)))
        call fill(x)
        do r = 1, repeats
            t(r) = wall()
            call a%write(x, stat, msg)
            t(r) = wall() - t(r)
            call stop_on_error('write')
        end do
    case ('read')
        allocate(x(shp(1), shp(2), shp(3)))
        do r = 1, repeats
            t(r) = wall()
            call a%read(x, stat, msg)
            t(r) = wall() - t(r)
            call stop_on_error('read')
        end do
    case ('part')
        do k = 1, 3
            start(k) = int_argument(3 + k)
            count(k) = int_argument(6 + k)
        end do
        allocate(x(count(1), count(2), count(3)))
        do r = 1, repeats
            t(r) = wall()
            call a%read(x, stat, msg, start=start, count=count)
            t(r) = wall() - t(r)
            call stop_on_error('read part')
        end do
    case default
        error stop 'bench: the mode must be write, read or part'
    end select
    total = sum(real(x, real64))
    print '(es14.6, 1x, es14.6, 1x, es24.16)', minval(t), median(t), total

contains

    !> Command-line argument `i`.
    function argument(i) result(s)
        integer, intent(in) :: i  !! its position, from 1
        character(len=:), allocatable :: s
        integer :: n
        call get_command_argument(i, length=n)
        if (n == 0) error stop 'bench: usage: bench write|read|part PATH REPEATS [S1 S2 S3 C1 C2 C3]'
        allocate(character(len=n) :: s)
        call get_command_argument(i, s)
    end function argument

    !> Command-line argument `i`, an integer.
    function int_argument(i) result(v)
        integer, intent(in) :: i  !! its position, from 1
        integer(int64) :: v
        character(len=:), allocatable :: s
        integer :: ios
        s = argument(i)
        read(s, *, iostat=ios) v
        if (ios /= 0) error stop 'bench: an argument that should be an integer is not'
    end function int_argument

    !> Wall-clock time in seconds.
    function wall() result(seconds)
        real(real64) :: seconds
        integer(int64) :: ticks, rate
        call system_clock(ticks, rate)
        seconds = real(ticks, real64) / real(rate, real64)
    end function wall

    !> The median of `v`.
    function median(v) result(m)
        real(real64), intent(in) :: v(:)  !! the values
        real(real64) :: m
        real(real64) :: s(size(v)), tmp
        integer :: i, j
        s = v
        do i = 2, size(s)
            tmp = s(i)
            j = i - 1
            do while (j >= 1)
                if (s(j) <= tmp) exit
                s(j + 1) = s(j)
                j = j - 1
            end do
            s(j + 1) = tmp
        end do
        m = 0.5_real64 * (s((size(s) + 1) / 2) + s(size(s) / 2 + 1))
    end function median

    !> The test data: a smooth field plus low-order noise, from the 0-based
    !> index (x fastest), as `scripts/bench.py` computes it.
    subroutine fill(x)
        real(real32), intent(out) :: x(:, :, :)  !! the array, Fortran order (x, y, z)
        integer(int64) :: i, j, k
        do k = 0, size(x, 3, int64) - 1
            do j = 0, size(x, 2, int64) - 1
                do i = 0, size(x, 1, int64) - 1
                    x(i + 1, j + 1, k + 1) = value(i, j, k)
                end do
            end do
        end do
    end subroutine fill

    !> The element at 0-based index (`i`, `j`, `k`) = (x, y, z).
    pure function value(i, j, k) result(v)
        integer(int64), intent(in) :: i  !! x index (fastest)
        integer(int64), intent(in) :: j  !! y index
        integer(int64), intent(in) :: k  !! z index (slowest)
        real(real32) :: v
        v = real(sin(0.01_real64 * i) * cos(0.02_real64 * j) + 0.001_real64 * k + &
                 0.00001_real64 * modulo(i * 7919 + j * 104729 + k * 1299709, 1000_int64), real32)
    end function value

    !> Stop with the error message if the last call failed.
    subroutine stop_on_error(what)
        character(len=*), intent(in) :: what  !! what was being done
        if (stat == ZARR_OK) return
        if (allocated(msg)) then
            print '(a)', 'bench: ' // what // ': ' // msg
        else
            print '(a)', 'bench: ' // what // ' failed'
        end if
        error stop 1
    end subroutine stop_on_error

end program bench
