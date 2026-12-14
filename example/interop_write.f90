!> Writes Zarr stores for zarr-python to check (`pixi run -e py interop`).
!>
!> Usage: interop_write <directory>
!>
!> Writes `<directory>/v2.zarr` and `<directory>/v3.zarr`: a group with
!> attributes holding one array per core data type (float16 aside), arrays of
!> rank 0 to 3, an empty array, a partly written one, and nested groups.
!> Values follow the fixture formula of scripts/make_test_data.py: element
!> k (1-based, in Fortran order, which is Zarr's C order) is k, except bool
!> (true when k is odd) and complex (k - k i). scripts/interop.py knows
!> what to expect.
program interop_write
    use zarr
    implicit none

    character(len=:), allocatable :: dir
    integer :: n

    call get_command_argument(1, length=n)
    if (n == 0) then
        dir = 'build/interop'
    else
        allocate(character(len=n) :: dir)
        call get_command_argument(1, dir)
    end if
    call write_store(dir // '/v2.zarr', 2)
    call write_store(dir // '/v3.zarr', 3)
    write(*, '(a)') 'wrote ' // dir // '/v2.zarr and ' // dir // '/v3.zarr'

contains

    !> Stop with a message if `stat` is an error.
    subroutine ok(stat, errmsg, what)
        integer, intent(in) :: stat  !! status of the last call
        character(len=:), allocatable, intent(in) :: errmsg  !! its message
        character(len=*), intent(in) :: what  !! what was being done
        if (stat == ZARR_OK) return
        if (allocated(errmsg)) then
            write(*, '(a)') 'interop_write: ' // what // ': ' // errmsg
        else
            write(*, '(a)') 'interop_write: ' // what // ': ' // zarr_error_message(stat)
        end if
        error stop 1
    end subroutine ok

    !> Write one store in Zarr format `fmt`.
    subroutine write_store(path, fmt)
        character(len=*), intent(in) :: path  !! directory of the store
        integer, intent(in) :: fmt  !! Zarr format, 2 or 3
        type(zarr_group) :: root, sub
        type(zarr_array) :: a
        character(len=:), allocatable :: msg
        integer :: stat, i
        integer(int8) :: i8(5, 4)
        integer(int16) :: i16(5, 4)
        integer(int32) :: i32(5, 4)
        integer(int64) :: i64(5, 4)
        real(real32) :: r32(5, 4)
        real(real64) :: r64(5, 4), cube(4, 3, 2)
        complex(real32) :: c64(5, 4)
        complex(real64) :: c128(5, 4)
        logical :: l(5, 4)
        integer(int32) :: box(3, 2)
        integer(int16) :: none(0, 3)

        i32 = reshape([(i, i = 1, 20)], [5, 4])
        i8 = int(i32, int8)
        i16 = int(i32, int16)
        i64 = int(i32, int64)
        r32 = real(i32, real32)
        r64 = real(i32, real64)
        c64 = cmplx(r32, -r32, real32)
        c128 = cmplx(r64, -r64, real64)
        l = mod(i32, 2) == 1
        cube = reshape([(real(i, real64), i = 1, 24)], [4, 3, 2])

        call zarr_create_group(path, root, stat, msg, zarr_format=fmt, overwrite=.true.)
        call ok(stat, msg, 'create ' // path)
        call root%set_attribute('title', 'interop', stat, msg)
        call root%set_attribute('version', 3, stat, msg)
        call root%set_attribute('scale', 0.5_real64, stat, msg)
        call root%set_attribute('flags', [1, 2, 3], stat, msg)
        call root%set_attribute('ok', .true., stat, msg)
        call root%set_attribute_json('nested', '{"a": [1, null], "b": "x"}', stat, msg)
        call ok(stat, msg, 'attributes')

        ! one array per core type: Fortran shape (5, 4) is Zarr shape (4, 5)
        call typed(root, a, 'int8');       call a%write(i8, stat, msg);   call ok(stat, msg, 'int8')
        call typed(root, a, 'uint8');      call a%write(i8, stat, msg);   call ok(stat, msg, 'uint8')
        call typed(root, a, 'int16');      call a%write(i16, stat, msg);  call ok(stat, msg, 'int16')
        call typed(root, a, 'uint16');     call a%write(i16, stat, msg);  call ok(stat, msg, 'uint16')
        call typed(root, a, 'int32');      call a%write(i32, stat, msg);  call ok(stat, msg, 'int32')
        call typed(root, a, 'uint32');     call a%write(i32, stat, msg);  call ok(stat, msg, 'uint32')
        call typed(root, a, 'int64');      call a%write(i64, stat, msg);  call ok(stat, msg, 'int64')
        call typed(root, a, 'uint64');     call a%write(i64, stat, msg);  call ok(stat, msg, 'uint64')
        call typed(root, a, 'float32');    call a%write(r32, stat, msg);  call ok(stat, msg, 'float32')
        call typed(root, a, 'float64');    call a%write(r64, stat, msg);  call ok(stat, msg, 'float64')
        call typed(root, a, 'complex64');  call a%write(c64, stat, msg);  call ok(stat, msg, 'complex64')
        call typed(root, a, 'complex128'); call a%write(c128, stat, msg); call ok(stat, msg, 'complex128')
        call typed(root, a, 'bool');       call a%write(l, stat, msg);    call ok(stat, msg, 'bool')
        call a%set_attribute('units', 'K', stat, msg)
        call ok(stat, msg, 'array attribute')

        call root%create_array('rank3', a, 'float64', [4, 3, 2], [3, 2, 1], stat, msg, &
                               dimension_names=['x', 'y', 'z'])
        call a%write(cube, stat, msg)
        call ok(stat, msg, 'rank3')
        call root%create_array('scalar', a, 'float64', [integer ::], [integer ::], stat, msg)
        call a%write(1.0_real64, stat, msg)
        call ok(stat, msg, 'scalar')
        call root%create_array('empty', a, 'int16', [0, 3], [2, 2], stat, msg)
        call a%write(none, stat, msg)
        call ok(stat, msg, 'empty')

        ! only Fortran elements (3:5, 2:3) are written; the rest reads as 42
        call root%create_array('partial', a, 'int32', [7, 5], [3, 2], stat, msg, fill_value=42)
        box = reshape([10, 11, 12, 17, 18, 19], [3, 2])    ! the formula there: 7*(j-1) + i
        call a%write(box, stat, msg, start=[3_int64, 2_int64])
        call ok(stat, msg, 'partial')

        call root%create_group('nested/deep', sub, stat, msg)
        call ok(stat, msg, 'nested group')
        call sub%set_attribute('level', 2, stat, msg)
        call sub%create_array('array', a, 'int8', [3], [2], stat, msg, fill_value=-1)
        call a%write([1_int8, 2_int8, 3_int8], stat, msg)
        call ok(stat, msg, 'nested array')
    end subroutine write_store

    !> Create in `root` the (5, 4) array named after its data type, chunks (2, 3).
    subroutine typed(root, a, data_type)
        type(zarr_group), intent(in) :: root  !! the group
        type(zarr_array), intent(out) :: a  !! the new array
        character(len=*), intent(in) :: data_type  !! v3 data type name
        character(len=:), allocatable :: msg
        integer :: stat
        call root%create_array(data_type, a, data_type, [5, 4], [2, 3], stat, msg, &
                               dimension_names=['x', 'y'])
        call ok(stat, msg, 'create ' // data_type)
    end subroutine typed

end program interop_write
