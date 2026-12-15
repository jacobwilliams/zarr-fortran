!> Reading arrays, driven by test/data/index.json: every array fixture that
!> zarr-python wrote reads with the values of the fixture formula (see
!> scripts/make_test_data.py), as bytes and through the typed interface,
!> whole and in parts, whatever their codecs. Sharded fixtures are refused
!> until Phase 4. Then the Fortran view: reversed dimensions, 1-based start,
!> and type checks.
program test_array
    use zarr
    use zarr_layout
    use zarr_json, only: zarr_json_type, json_null
    use zarr_assert
    use json_module, only: json_file, json_core, json_value, json_IK, json_LK
    implicit none

    character(len=*), parameter :: data_dir = 'test/data/'
    integer :: n_read = 0

    call test_fixtures()
    call test_fortran_view()
    call test_scalar()
    call test_errors()
    call assert_summary()

contains

    !> Visit every array node of the index.
    subroutine test_fixtures()
        type(json_file) :: index
        type(json_core) :: json
        type(json_value), pointer :: nodes, node
        integer(json_IK) :: i, n
        logical(json_LK) :: found
        character(len=:), allocatable :: node_type

        call index%load(data_dir // 'index.json')
        call index%get('nodes', nodes, found)
        call check(found, 'index.json has nodes')
        if (.not. found) return
        call index%get_core(json)
        call json%info(nodes, n_children=n)
        do i = 1, n
            call json%get_child(nodes, i, node)
            call json%get(node, 'node_type', node_type)
            if (node_type == 'array') call fixture(json, node)
        end do
        call check(n_read >= 45, 'uncompressed fixtures read')
        call index%destroy()
    end subroutine test_fixtures

    !> Bytes of element `i` (0-based, C order) of the fixture formula.
    function formula(data_type, i) result(b)
        character(len=*), intent(in) :: data_type  !! v3 data type name
        integer(int64), intent(in) :: i  !! linear index, 0-based
        integer(int8), allocatable :: b(:)
        integer(int64) :: k
        k = i + 1
        select case (data_type)
        case ('bool');               b = [merge(1_int8, 0_int8, mod(k, 2_int64) == 1)]
        case ('int8', 'uint8');      b = [int(k, int8)]
        case ('int16', 'uint16');    b = transfer(int(k, int16), [0_int8])
        case ('int32', 'uint32');    b = transfer(int(k, int32), [0_int8])
        case ('int64', 'uint64');    b = transfer(k, [0_int8])
        case ('float16');            b = transfer(zarr_real32_to_half(real(k, real32)), [0_int8])
        case ('float32');            b = transfer(real(k, real32), [0_int8])
        case ('float64');            b = transfer(real(k, real64), [0_int8])
        case ('complex64');          b = transfer(cmplx(k, -k, real32), [0_int8])
        case ('complex128');         b = transfer(cmplx(k, -k, real64), [0_int8])
        case default;                allocate(b(0))
        end select
    end function formula

    !> The "hash" formula: fmix32(i + 1) & 0xFFFFFF, cast to an unsigned type.
    function hash_formula(data_type, i) result(b)
        character(len=*), intent(in) :: data_type  !! v3 data type name (unsigned)
        integer(int64), intent(in) :: i  !! linear index, 0-based
        integer(int8), allocatable :: b(:)
        integer(int64), parameter :: m32 = int(z'FFFFFFFF', int64)
        integer(int64) :: h
        h = iand(i + 1, m32)
        h = ieor(h, shiftr(h, 16))
        h = mul32(h, int(z'85EBCA6B', int64))
        h = ieor(h, shiftr(h, 13))
        h = mul32(h, int(z'C2B2AE35', int64))
        h = ieor(h, shiftr(h, 16))
        h = iand(h, int(z'FFFFFF', int64))
        b = transfer(h, [0_int8])
        select case (data_type)
        case ('uint8');  b = b(1:1)
        case ('uint16'); b = b(1:2)
        case ('uint32'); b = b(1:4)
        end select
    end function hash_formula

    !> a * b modulo 2**32, for a and b below 2**32 (without 64-bit overflow).
    pure integer(int64) function mul32(a, b)
        integer(int64), intent(in) :: a  !! first factor
        integer(int64), intent(in) :: b  !! second factor
        integer(int64), parameter :: m32 = int(z'FFFFFFFF', int64)
        integer(int64) :: lo, hi
        lo = iand(a, 65535_int64) * b
        hi = iand(shiftr(a, 16) * b, 65535_int64)
        mul32 = iand(lo + shiftl(hi, 16), m32)
    end function mul32

    !> Bytes from hexadecimal digits (little-endian order, as in the index).
    function from_hex(s) result(b)
        character(len=*), intent(in) :: s  !! two digits per byte
        integer(int8), allocatable :: b(:)
        integer :: i, v
        allocate(b(len(s) / 2))
        do i = 1, size(b)
            read(s(2 * i - 1:2 * i), '(z2)') v
            b(i) = int(v - merge(256, 0, v > 127), int8)
        end do
    end function from_hex

    !> An integer vector member of the index entry.
    function int_vector(json, node, name) result(v)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: node  !! index entry
        character(len=*), intent(in) :: name  !! member name
        integer(int64), allocatable :: v(:)
        integer(json_IK), allocatable :: iv(:)
        call json%get(node, name, iv)
        if (.not. allocated(iv)) allocate(iv(0))
        v = int(iv, int64)
    end function int_vector

    !> Read one array fixture and compare with the formula.
    subroutine fixture(json, node)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: node  !! index entry
        type(zarr_array) :: a
        type(json_value), pointer :: w, range
        character(len=:), allocatable :: rel, data_type, expect, fill_hex, msg, fname
        integer(int64), allocatable :: shape(:), lo(:), hi(:), idx(:), start(:), count(:)
        integer(int8), allocatable :: want(:), got(:), fill(:)
        integer(int64) :: n, i
        integer(json_IK) :: d
        integer :: stat, isz, r
        logical(json_LK) :: found, is_null
        logical :: inside

        call json%get(node, 'path', rel)
        call json%get(node, 'expect_error', expect, found)
        if (found) return                    ! refused at open (test_metadata covers them)
        call zarr_open_array(data_dir // rel, a, stat, msg)
        call assert_equal(stat, ZARR_OK, rel // ': opens')
        if (stat /= ZARR_OK) then
            write(*, '(4x,a)') msg
            return
        end if

        call json%get(node, 'data_type', data_type)
        shape = int_vector(json, node, 'shape')
        call assert_equal(a%data_type(), data_type, rel // ': data type')
        call check(all(a%shape() == shape(size(shape):1:-1)), rel // ': shape, reversed')
        call assert_equal(a%rank(), size(shape), rel // ': rank')
        r = size(shape)
        n = product(shape)
        isz = size(formula(data_type, 0_int64))

        n_read = n_read + 1

        ! ---- values given in the index (strings, lossy filters, ...)
        call json%get(node, 'items_hex', w, found)
        if (found) then
            call given_items(json, w, a, rel, n)
            return
        end if
        call json%get(node, 'values_hex', fname, found)
        if (found) then
            want = from_hex(fname)
            if (n > 0) isz = int(size(want, kind=int64) / n)
            allocate(got(size(want)))
            call a%read_bytes(spread(0_int64, 1, r), shape, got, stat, msg)
            call assert_equal(stat, ZARR_OK, rel // ': reads')
            if (stat == ZARR_OK) call assert_equal(got, want, rel // ': every element (given values)')
            if (n > 0 .and. r > 0 .and. stat == ZARR_OK) then
                start = shape / 3
                count = (shape - start + 1) / 2
                call read_part(a, rel, want, shape, isz, start, count)
            end if
            call typed_read(a, rel, data_type, n, isz, want)
            return
        end if

        ! ---- what to expect: the formula inside the written box, else the fill value
        call json%get(node, 'fill_value_hex', w, found)
        is_null = .true.
        if (found) is_null = zarr_json_type(json, w) == json_null
        if (.not. is_null) then
            call json%get(w, fill_hex)
            fill = from_hex(fill_hex)
        else
            allocate(fill(isz), source=0_int8)
        end if
        call json%get(node, 'written', w, found)
        allocate(lo(r), hi(r))
        lo = 0
        hi = shape
        if (found) then
            do d = 1, r
                call json%get_child(w, d, range)
                call json%get(range, '[1]', i)
                lo(d) = i
                call json%get(range, '[2]', i)
                hi(d) = i
            end do
        end if
        call json%get(node, 'formula', fname, found)
        if (.not. found) fname = ''
        allocate(want(n * isz), idx(r))
        do i = 0, n - 1
            idx = unlinear(i, shape)
            inside = all(idx >= lo .and. idx < hi)
            if (inside .and. fname == 'hash') then
                want(i * isz + 1:(i + 1) * isz) = hash_formula(data_type, i)
            else if (inside) then
                want(i * isz + 1:(i + 1) * isz) = formula(data_type, i)
            else
                want(i * isz + 1:(i + 1) * isz) = fill
            end if
        end do

        ! ---- whole array as bytes
        allocate(got(n * isz))
        call a%read_bytes(spread(0_int64, 1, r), shape, got, stat, msg)
        call assert_equal(stat, ZARR_OK, rel // ': reads')
        if (stat /= ZARR_OK) then
            write(*, '(4x,a)') msg
            return
        end if
        call assert_equal(got, want, rel // ': every element')

        ! ---- parts: a box in the middle, and the last element
        if (n > 0 .and. r > 0) then
            start = shape / 3
            count = (shape - start + 1) / 2
            call read_part(a, rel, want, shape, isz, start, count)
            call read_part(a, rel, want, shape, isz, shape - 1, spread(1_int64, 1, r))
        end if

        call typed_read(a, rel, data_type, n, isz, want)
    end subroutine fixture

    !> Compare the elements of a strings or bytes array of any length with
    !> those given in the index (hex, C order): all of them, then a part.
    subroutine given_items(json, list, a, rel, n)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: list  !! the `items_hex` array
        type(zarr_array), intent(in) :: a  !! the array
        character(len=*), intent(in) :: rel  !! fixture path, for messages
        integer(int64), intent(in) :: n  !! number of elements
        type(zarr_string), allocatable :: items(:), want(:), fortran(:)
        type(json_value), pointer :: e
        character(len=:), allocatable :: h
        integer(int64), allocatable :: shape(:)
        integer(int64) :: k
        integer :: stat
        logical :: same

        allocate(want(n))
        do k = 1, n
            call json%get_child(list, int(k, json_IK), e)
            call json%get(e, h)
            want(k)%s = transfer(from_hex(h), repeat(' ', len(h) / 2))
        end do
        shape = a%shape()
        shape = shape(size(shape):1:-1)
        call a%read_items(spread(0_int64, 1, size(shape)), shape, items, stat)
        call assert_equal(stat, ZARR_OK, rel // ': reads the strings')
        if (stat /= ZARR_OK) return
        same = size(items) == n
        if (same) same = all([(items(k)%s == want(k)%s .and. len(items(k)%s) == len(want(k)%s), k = 1, n)])
        call check(same, rel // ': every string')
        ! Fortran order with reversed dimensions is the same sequence
        call a%read_strings(fortran, stat)
        same = stat == ZARR_OK .and. size(fortran) == n
        if (same) same = all([(fortran(k)%s == want(k)%s, k = 1, n)])
        call check(same, rel // ': read_strings')
    end subroutine given_items

    !> Read the box (`start`, `count`) and compare with that part of `want`.
    subroutine read_part(a, rel, want, shape, isz, start, count)
        type(zarr_array), intent(in) :: a  !! the array
        character(len=*), intent(in) :: rel  !! fixture path, for messages
        integer(int8), intent(in) :: want(:)  !! the whole array's expected bytes
        integer(int64), intent(in) :: shape(:)  !! array shape (Zarr order)
        integer, intent(in) :: isz  !! element size
        integer(int64), intent(in) :: start(:)  !! first element, 0-based (Zarr order)
        integer(int64), intent(in) :: count(:)  !! extent (Zarr order)
        integer(int8), allocatable :: part(:), sub(:)
        integer :: stat
        allocate(part(product(count) * isz), sub(product(count) * isz))
        call zarr_copy_box(want, shape, start, sub, count, spread(0_int64, 1, size(shape)), count, isz)
        call a%read_bytes(start, count, part, stat)
        call check(stat == ZARR_OK .and. all(part == sub), rel // ': part of the array')
    end subroutine read_part

    !> Read through the typed interface into a 1-D array of the right type.
    subroutine typed_read(a, rel, data_type, n, isz, want)
        type(zarr_array), intent(in) :: a  !! the array
        character(len=*), intent(in) :: rel  !! fixture path, for messages
        character(len=*), intent(in) :: data_type  !! its data type
        integer(int64), intent(in) :: n  !! number of elements
        integer, intent(in) :: isz  !! element size
        integer(int8), intent(in) :: want(:)  !! expected bytes
        integer(int8), allocatable :: i8(:)
        integer(int16), allocatable :: i16(:)
        integer(int32), allocatable :: i32(:)
        integer(int64), allocatable :: i64(:)
        real(real32), allocatable :: r32(:)
        real(real64), allocatable :: r64(:)
        complex(real32), allocatable :: c64(:)
        complex(real64), allocatable :: c128(:)
        logical, allocatable :: l(:)
        integer(int8), allocatable :: typed(:)
        character(len=:), allocatable :: msg
        integer :: stat

        select case (data_type)
        case ('int8', 'uint8')
            allocate(i8(n))
            call a%read(i8, stat, msg)
            typed = transfer(i8, [0_int8], n * isz)
        case ('int16', 'uint16')
            allocate(i16(n))
            call a%read(i16, stat, msg)
            typed = transfer(i16, [0_int8], n * isz)
        case ('int32', 'uint32')
            allocate(i32(n))
            call a%read(i32, stat, msg)
            typed = transfer(i32, [0_int8], n * isz)
        case ('int64', 'uint64')
            allocate(i64(n))
            call a%read(i64, stat, msg)
            typed = transfer(i64, [0_int8], n * isz)
        case ('float32')
            allocate(r32(n))
            call a%read(r32, stat, msg)
            typed = transfer(r32, [0_int8], n * isz)
        case ('float64')
            allocate(r64(n))
            call a%read(r64, stat, msg)
            typed = transfer(r64, [0_int8], n * isz)
        case ('complex64')
            allocate(c64(n))
            call a%read(c64, stat, msg)
            typed = transfer(c64, [0_int8], n * isz)
        case ('complex128')
            allocate(c128(n))
            call a%read(c128, stat, msg)
            typed = transfer(c128, [0_int8], n * isz)
        case ('bool')
            allocate(l(n))
            call a%read(l, stat, msg)
            typed = merge(1_int8, 0_int8, l)
        case ('float16')
            allocate(r32(n))
            call a%read(r32, stat, msg)
            typed = transfer(zarr_real32_to_half(r32), [0_int8], n * isz)
        case default
            if (index(data_type, 'time') == 0) return   ! text and bytes: test_types
            allocate(i64(n))
            call a%read(i64, stat, msg)
            typed = transfer(i64, [0_int8], n * isz)
        end select
        call assert_equal(stat, ZARR_OK, rel // ': typed read')
        if (stat == ZARR_OK) call assert_equal(typed, want, rel // ': typed read values')
    end subroutine typed_read

    !> Multi-index (0-based) of C-order linear index `k` in shape `shape`.
    pure function unlinear(k, shape) result(idx)
        integer(int64), intent(in) :: k  !! linear index, 0-based
        integer(int64), intent(in) :: shape(:)  !! array shape
        integer(int64) :: idx(size(shape))
        integer(int64) :: rest
        integer :: d
        rest = k
        do d = size(shape), 1, -1
            idx(d) = mod(rest, shape(d))
            rest = rest / shape(d)
        end do
    end function unlinear

    !> Zarr shape [5, 7] reads into x(7, 5): x(j, i) is element [i-1, j-1].
    subroutine test_fortran_view()
        type(zarr_array) :: a
        integer(int32) :: x(7, 5), part(3, 2)
        character(len=:), allocatable :: names(:)
        integer :: i, j, stat
        logical :: ok

        call zarr_open_array(data_dir // 'v3/int32_uncompressed.zarr', a, stat)
        call assert_equal(stat, ZARR_OK, 'view: open')
        call check(all(a%shape() == [7_int64, 5_int64]), 'view: shape in Fortran order')
        call check(all(a%chunks() == [3_int64, 2_int64]), 'view: chunks in Fortran order')
        call assert_equal(a%size(), 35_int64, 'view: size')
        call a%read(x, stat)
        call assert_equal(stat, ZARR_OK, 'view: whole array')
        ok = .true.
        do i = 1, 5
            do j = 1, 7
                ok = ok .and. x(j, i) == 7 * (i - 1) + j
            end do
        end do
        call check(ok, 'view: x(j, i) = 7*(i-1) + j')

        ! Fortran start (2, 3), count (3, 2): Zarr rows 2:3, columns 1:3 (0-based)
        call a%read(part, stat, start=[2_int64, 3_int64])
        call assert_equal(stat, ZARR_OK, 'view: box with start')
        call check(all(part == x(2:4, 3:4)), 'view: box values')
        part = 0
        call a%read(part, stat, start=[2_int64, 3_int64], count=[3_int64, 2_int64])
        call check(stat == ZARR_OK .and. all(part == x(2:4, 3:4)), 'view: box with start and count')

        ! A count that differs from the shape of x, with the same number of elements
        block
            integer(int32) :: flat(6)
            call a%read(flat, stat, start=[2_int64, 3_int64], count=[3_int64, 2_int64])
            call check(stat == ZARR_OK .and. all(flat == reshape(x(2:4, 3:4), [6])), 'view: into a 1-D buffer')
        end block

        ! The rest of the array from start, into a buffer of another rank
        block
            integer(int32) :: tail(7)
            call a%read(tail, stat, start=[1_int64, 5_int64])
            call check(stat == ZARR_OK .and. all(tail == x(:, 5)), 'view: rest of the array')
        end block

        ! Non-contiguous actual argument: the compiler passes a copy
        block
            integer(int32) :: big(14, 5)
            big = -1
            call a%read(big(1:14:2, :), stat)
            call check(stat == ZARR_OK .and. all(big(1:14:2, :) == x) .and. all(big(2:14:2, :) == -1), &
                       'view: strided target')
        end block

        ! dimension names, reversed
        call zarr_open_array(data_dir // 'v3/dimension_names.zarr', a, stat)
        names = a%dimension_names()
        call check(size(names) == 2, 'names: one per dimension')
        call assert_equal(names(1), ' ', 'names: null is blank (Zarr dimension 2)')
        call assert_equal(names(2), 'y', 'names: Zarr dimension 1 comes last')
        call zarr_open_array(data_dir // 'v3/int32_uncompressed.zarr', a, stat)
        call assert_equal(len(a%dimension_names()), 0, 'names: none given')
        call zarr_open_array(data_dir // 'v2/attributes.zarr', a, stat)
        call check(all(a%dimension_names() == ['x', 'y']), 'names: v2 _ARRAY_DIMENSIONS, reversed')
    end subroutine test_fortran_view

    !> 0-d arrays read into scalars.
    subroutine test_scalar()
        type(zarr_array) :: a
        real(real64) :: s
        integer(int16) :: k
        integer :: stat
        call zarr_open_array(data_dir // 'v3/zero_d.zarr', a, stat)
        call a%read(s, stat)
        call check(stat == ZARR_OK .and. s == 1.0_real64, '0-d: v3 scalar')
        call assert_equal(a%rank(), 0, '0-d: rank')
        call zarr_open_array(data_dir // 'v2/zero_d.zarr', a, stat)
        call a%read(s, stat)
        call check(stat == ZARR_OK .and. s == 1.0_real64, '0-d: v2 scalar')
        call zarr_open_array(data_dir // 'v3/key_v2_zero_d.zarr', a, stat)
        call a%read(k, stat)
        call check(stat == ZARR_OK .and. k == 1, '0-d: v2 key encoding')
    end subroutine test_scalar

    !> Type and selection errors.
    subroutine test_errors()
        type(zarr_array) :: a
        integer(int32) :: x(7, 5), y(3, 6), corner(3, 3)
        logical :: r(7, 5)
        integer(int8), allocatable :: buf(:)
        character(len=:), allocatable :: msg
        integer :: stat

        call zarr_open_array(data_dir // 'v3/int32_uncompressed.zarr', a, stat)
        call a%read(r, stat, msg)
        call assert_equal(stat, ZARR_ERR_TYPE, 'error: logical for int32')
        call check(index(msg, 'int32') > 0 .and. index(msg, 'logical') > 0, 'error: message names both')
        call a%read(y, stat)
        call assert_equal(stat, ZARR_ERR_SELECTION, 'error: x larger than the array in one dimension')
        call a%read(corner, stat)
        call check(stat == ZARR_OK .and. corner(3, 3) == 7 * 2 + 3, 'a smaller x reads the corner (count = shape(x))')
        call a%read(x, stat, msg, start=[2_int64, 1_int64])
        call assert_equal(stat, ZARR_ERR_SELECTION, 'error: box past the end')
        call a%read(x, stat, start=[0_int64, 1_int64])
        call assert_equal(stat, ZARR_ERR_SELECTION, 'error: start below 1')
        call a%read(x, stat, start=[1_int64])
        call assert_equal(stat, ZARR_ERR_SELECTION, 'error: start of the wrong rank')
        call a%read(x, stat, count=[7_int64])
        call assert_equal(stat, ZARR_ERR_SELECTION, 'error: count of the wrong rank')
        call a%read(x, stat, count=[7_int64, 4_int64])
        call assert_equal(stat, ZARR_ERR_SELECTION, 'error: count with fewer elements than x')
        allocate(buf(3))
        call a%read_bytes([0_int64, 0_int64], [1_int64, 1_int64], buf, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'error: byte buffer of the wrong size')

        call zarr_open_array(data_dir // 'v3/group.zarr', a, stat, msg)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'error: a group is not an array')
        call check(index(msg, 'a group, not an array') > 0, 'error: and the message says so')
        call zarr_open_array(data_dir // 'v3/nothing.zarr', a, stat, msg)
        call assert_equal(stat, ZARR_ERR_NOT_FOUND, 'error: no node')
        call zarr_open_array(data_dir // 'v3/ext_unknown.zarr', a, stat, msg)
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'error: unsupported metadata')
        call check(index(msg, 'zarr.json') > 0, 'error: message names the file')
    end subroutine test_errors

end program test_array
