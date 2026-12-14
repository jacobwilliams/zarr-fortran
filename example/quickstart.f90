!> The example of the README: write an array with attributes, read it back.
!>
!> Writes `build/quickstart.zarr`, which zarr-python can open:
!> `zarr.open_group("build/quickstart.zarr")["temperature"]` has shape
!> (180, 360), the reverse of the Fortran array's.
program quickstart
    use zarr
    implicit none

    type(zarr_group) :: root
    type(zarr_array) :: t
    real(real64) :: x(360, 180), y(360, 180), box(10, 5)
    character(len=:), allocatable :: units
    integer :: stat, i, j
    character(len=:), allocatable :: errmsg

    do j = 1, 180
        do i = 1, 360
            x(i, j) = 273.15_real64 + 0.1_real64 * i - 0.2_real64 * j
        end do
    end do

    call zarr_create_group('build/quickstart.zarr', root, stat, errmsg, overwrite=.true.)
    call stop_on_error('create group')
    call root%create_array('temperature', t, 'float64', shape(x), [90, 45], stat, errmsg, &
                           dimension_names=['lon', 'lat'], &
                           compressors=[zarr_blosc(cname='lz4', shuffle='shuffle')])   ! default: zstd
    call stop_on_error('create array')
    call t%write(x, stat, errmsg)
    call stop_on_error('write')
    call t%set_attribute('units', 'K', stat, errmsg)
    call stop_on_error('set attribute')

    call zarr_open_group('build/quickstart.zarr', root, stat, errmsg)
    call stop_on_error('open group')
    call root%open_array('temperature', t, stat, errmsg)
    call stop_on_error('open array')
    call t%read(y, stat, errmsg)                                    ! the whole array
    call stop_on_error('read')
    call t%read(box, stat, errmsg, start=[100_int64, 20_int64])     ! a 10 x 5 box
    call stop_on_error('read a box')
    call t%get_attribute('units', units, stat, errmsg)
    call stop_on_error('get attribute')

    write(*, '(a, *(i0, :, " x "))') 'temperature: ', t%shape()
    write(*, '(a, l1)') 'read back equal: ', all(y == x)
    write(*, '(a, l1)') 'box equal: ', all(box == x(100:109, 20:24))
    write(*, '(a)') 'units: ' // units

contains

    !> Stop with the error message if the last call failed.
    subroutine stop_on_error(what)
        character(len=*), intent(in) :: what  !! what was being done
        if (stat == ZARR_OK) return
        write(*, '(a)') what // ': ' // errmsg
        error stop 1
    end subroutine stop_on_error

end program quickstart
