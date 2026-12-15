!> Glue to zip-fortran's streaming coders, for data in memory: a source
!> that reads the caller's array where it is, a sink with room for the
!> whole output from the start, and the output taken from the sink without
!> a copy when it ends exactly full. (zip-fortran's `memory_source` holds a
!> copy of its data, and its `memory_sink` grows as the output comes and
!> gives a copy of it.)
module zarr_zip_io
    use zarr_kinds
    use zip_errors, only: zip_error, ZIP_ERR_CRC, ZIP_ERR_ARGUMENT
    use zip_stream, only: byte_source, memory_sink
    implicit none
    private

    public :: zarr_zip_status, zarr_make_room, zarr_take_output

    !> The bytes of an array that the caller keeps, read in order.
    type, extends(byte_source), public :: zarr_array_source
        integer(int8), pointer :: data(:) => null()  !! the bytes (an argument with `target`)
        integer(int64) :: pos = 0                    !! number of bytes already read
    contains
        procedure :: read => array_source_read
    end type zarr_array_source

contains

    !> The status for a zip-fortran error: a checksum, an argument, or corrupt data.
    integer function zarr_zip_status(err)
        type(zip_error), intent(in) :: err  !! the error
        select case (err%code)
        case (ZIP_ERR_CRC);      zarr_zip_status = ZARR_ERR_CHECKSUM
        case (ZIP_ERR_ARGUMENT); zarr_zip_status = ZARR_ERR_ARGUMENT
        case default;            zarr_zip_status = ZARR_ERR_CORRUPT
        end select
    end function zarr_zip_status

    !> Read the next bytes.
    subroutine array_source_read(self, buf, n, err)
        class(zarr_array_source), intent(inout) :: self  !! the source
        integer(int8), intent(out) :: buf(:)  !! receives the bytes
        integer, intent(out) :: n  !! number of bytes read into buf(1:n)
        type(zip_error), intent(inout) :: err  !! unused: reading memory cannot fail
        if (.not. err%ok()) continue
        n = int(max(min(int(size(buf), int64), size(self%data, kind=int64) - self%pos), 0_int64))
        buf(1:n) = self%data(self%pos + 1:self%pos + n)
        self%pos = self%pos + n
    end subroutine array_source_read

    !> Give an empty sink room for `capacity` bytes. If the output will be
    !> exactly that long (`exact`), the sink grows no further unless more
    !> comes, so that it ends exactly full. Without memory for it, the sink
    !> is left to grow as the output comes.
    subroutine zarr_make_room(sink, capacity, exact)
        type(memory_sink), intent(inout) :: sink  !! an empty sink
        integer(int64), intent(in) :: capacity  !! bytes to make room for
        logical, intent(in) :: exact  !! the output is `capacity` bytes long
        integer :: ios
        allocate(sink%data(max(capacity, 1_int64)), stat=ios)
        if (ios == 0 .and. exact) sink%expected = capacity
    end subroutine zarr_make_room

    !> The bytes written to `sink`, moved out of it: without a copy if it is
    !> exactly full.
    subroutine zarr_take_output(sink, output)
        type(memory_sink), intent(inout) :: sink  !! the sink, left empty
        integer(int8), allocatable, intent(out) :: output(:)  !! its bytes
        if (.not. allocated(sink%data)) then
            allocate(output(0))
        else if (sink%n == size(sink%data, kind=int64)) then
            call move_alloc(sink%data, output)
        else
            output = sink%data(1:sink%n)
        end if
        sink%n = 0
    end subroutine zarr_take_output

end module zarr_zip_io
