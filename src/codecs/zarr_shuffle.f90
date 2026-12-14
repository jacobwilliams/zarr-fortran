!> Byte shuffle and bit shuffle of a block, as c-blosc 1.x does them.
!>
!> Byte shuffle groups the first bytes of every element, then the second
!> bytes, and so on; bytes after the last whole element are copied as they
!> are. Bit shuffle does the same with bits: in its output, bit `b` of byte
!> `j` of every element comes together, eight elements to a byte (lowest bit
!> first). c-blosc bit-shuffles only blocks whose number of elements is a
!> multiple of 8, and copies other blocks unchanged.
module zarr_shuffle
    use zarr_kinds, only: int8, int64
    implicit none
    private

    public :: zarr_shuffle_bytes, zarr_unshuffle_bytes, zarr_bitshuffle, zarr_bitunshuffle

    ! Masks of the 8x8 bit-matrix transpose (bitshuffle's TRANS_BIT_8X8).
    integer(int64), parameter :: M1 = int(z'00AA00AA00AA00AA', int64)
    integer(int64), parameter :: M2 = int(z'0000CCCC0000CCCC', int64)
    integer(int64), parameter :: M3 = int(z'00000000F0F0F0F0', int64)

contains

    !> Byte shuffle of `src` with elements of `typesize` bytes.
    pure subroutine zarr_shuffle_bytes(typesize, src, dst)
        integer, intent(in) :: typesize  !! bytes per element
        integer(int8), intent(in) :: src(:)  !! the block
        integer(int8), intent(out) :: dst(:)  !! the shuffled block (same size)
        integer :: n, ne, j
        n = size(src)
        ne = n / typesize
        do j = 0, typesize - 1
            dst(j * ne + 1 : j * ne + ne) = src(j + 1 : ne * typesize : typesize)
        end do
        dst(ne * typesize + 1 : n) = src(ne * typesize + 1 : n)
    end subroutine zarr_shuffle_bytes

    !> Undo `zarr_shuffle_bytes`.
    pure subroutine zarr_unshuffle_bytes(typesize, src, dst)
        integer, intent(in) :: typesize  !! bytes per element
        integer(int8), intent(in) :: src(:)  !! the shuffled block
        integer(int8), intent(out) :: dst(:)  !! the block (same size)
        integer :: n, ne, j
        n = size(src)
        ne = n / typesize
        do j = 0, typesize - 1
            dst(j + 1 : ne * typesize : typesize) = src(j * ne + 1 : j * ne + ne)
        end do
        dst(ne * typesize + 1 : n) = src(ne * typesize + 1 : n)
    end subroutine zarr_unshuffle_bytes

    !> Transpose the 8x8 bit matrix held in `x` (row `k` is byte `k`).
    pure function transpose8(x0) result(x)
        integer(int64), intent(in) :: x0  !! the matrix
        integer(int64) :: x, t
        x = x0
        t = iand(ieor(x, shiftr(x, 7)), M1)
        x = ieor(ieor(x, t), shiftl(t, 7))
        t = iand(ieor(x, shiftr(x, 14)), M2)
        x = ieor(ieor(x, t), shiftl(t, 14))
        t = iand(ieor(x, shiftr(x, 28)), M3)
        x = ieor(ieor(x, t), shiftl(t, 28))
    end function transpose8

    !> Bit shuffle of `src` with elements of `typesize` bytes (c-blosc's
    !> rules: only when the number of elements is a multiple of 8).
    pure subroutine zarr_bitshuffle(typesize, src, dst)
        integer, intent(in) :: typesize  !! bytes per element
        integer(int8), intent(in) :: src(:)  !! the block
        integer(int8), intent(out) :: dst(:)  !! the shuffled block (same size)
        integer :: ne, nrow, j, g, m, b, base
        integer(int64) :: x
        ne = size(src) / typesize
        if (mod(ne, 8) /= 0) then
            dst = src
            return
        end if
        nrow = ne / 8      ! bytes per bit row
        do j = 0, typesize - 1
            do g = 0, nrow - 1
                ! Byte j of elements 8g .. 8g+7, element m in byte m of x.
                x = 0
                base = 8 * g * typesize + j + 1
                do m = 7, 0, -1
                    x = ior(shiftl(x, 8), int(iand(int(src(base + m * typesize)), 255), int64))
                end do
                x = transpose8(x)
                do b = 0, 7
                    dst((j * 8 + b) * nrow + g + 1) = to_byte(iand(shiftr(x, 8 * b), 255_int64))
                end do
            end do
        end do
        dst(ne * typesize + 1 :) = src(ne * typesize + 1 :)
    end subroutine zarr_bitshuffle

    !> Undo `zarr_bitshuffle`.
    pure subroutine zarr_bitunshuffle(typesize, src, dst)
        integer, intent(in) :: typesize  !! bytes per element
        integer(int8), intent(in) :: src(:)  !! the shuffled block
        integer(int8), intent(out) :: dst(:)  !! the block (same size)
        integer :: ne, nrow, j, g, m, b, base
        integer(int64) :: x
        ne = size(src) / typesize
        if (mod(ne, 8) /= 0) then
            dst = src
            return
        end if
        nrow = ne / 8
        do j = 0, typesize - 1
            do g = 0, nrow - 1
                x = 0
                do b = 7, 0, -1
                    x = ior(shiftl(x, 8), int(iand(int(src((j * 8 + b) * nrow + g + 1)), 255), int64))
                end do
                x = transpose8(x)
                base = 8 * g * typesize + j + 1
                do m = 0, 7
                    dst(base + m * typesize) = to_byte(iand(shiftr(x, 8 * m), 255_int64))
                end do
            end do
        end do
        dst(ne * typesize + 1 :) = src(ne * typesize + 1 :)
    end subroutine zarr_bitunshuffle

    !> A value 0..255 as a byte.
    elemental integer(int8) function to_byte(u)
        integer(int64), intent(in) :: u  !! the value
        to_byte = int(merge(u - 256, u, u > 127), int8)
    end function to_byte

end module zarr_shuffle
