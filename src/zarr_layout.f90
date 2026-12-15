!> Moving elements between N-dimensional byte buffers.
!>
!> Every buffer here holds elements of `isz` bytes in C order (last
!> dimension fastest) over a shape given in Zarr's order. Indices are
!> 0-based. Nothing here knows about data types: elements are opaque bytes.
module zarr_layout
    use zarr_kinds
    implicit none
    private

    public :: zarr_copy_box, zarr_permute, zarr_repeat

contains

    !> Copy the box of extent `count` that starts at `src_start` in `src`
    !> (shape `src_shape`) to `dst_start` in `dst` (shape `dst_shape`). The box
    !> must fit in both.
    pure subroutine zarr_copy_box(src, src_shape, src_start, dst, dst_shape, dst_start, count, isz)
        integer(int8), intent(in) :: src(0:)  !! source buffer
        integer(int64), intent(in) :: src_shape(:)  !! shape of the source buffer
        integer(int64), intent(in) :: src_start(:)  !! where the box starts in the source, 0-based
        integer(int8), intent(inout) :: dst(0:)  !! destination buffer
        integer(int64), intent(in) :: dst_shape(:)  !! shape of the destination buffer
        integer(int64), intent(in) :: dst_start(:)  !! where the box starts in the destination, 0-based
        integer(int64), intent(in) :: count(:)  !! extent of the box
        integer, intent(in) :: isz  !! element size in bytes

        integer(int64), allocatable :: sshape(:), dshape(:), sstart(:), dstart(:), cnt(:)
        integer(int64), allocatable :: sstride(:), dstride(:), idx(:)
        integer(int64) :: soff, doff, row
        integer :: r, d

        r = size(count)
        if (r == 0) then
            dst(0:isz - 1) = src(0:isz - 1)
            return
        end if
        if (any(count == 0)) return
        sshape = src_shape
        dshape = dst_shape
        sstart = src_start
        dstart = dst_start
        cnt = count
        ! Fold the last dimension into the one before while the box spans it
        ! entirely in both buffers: rows get longer, loops shorter.
        do while (r > 1)
            if (cnt(r) /= sshape(r) .or. cnt(r) /= dshape(r)) exit
            sstart(r - 1) = sstart(r - 1) * sshape(r) + sstart(r)
            dstart(r - 1) = dstart(r - 1) * dshape(r) + dstart(r)
            sshape(r - 1) = sshape(r - 1) * sshape(r)
            dshape(r - 1) = dshape(r - 1) * dshape(r)
            cnt(r - 1) = cnt(r - 1) * cnt(r)
            r = r - 1
        end do

        ! Element strides.
        allocate(sstride(r), dstride(r))
        sstride(r) = 1
        dstride(r) = 1
        do d = r - 1, 1, -1
            sstride(d) = sstride(d + 1) * sshape(d + 1)
            dstride(d) = dstride(d + 1) * dshape(d + 1)
        end do

        row = cnt(r) * isz
        allocate(idx(r), source=0_int64)
        do
            soff = sum((sstart(1:r) + idx) * sstride) * isz
            doff = sum((dstart(1:r) + idx) * dstride) * isz
            dst(doff:doff + row - 1) = src(soff:soff + row - 1)
            ! next row: advance dimensions 1..r-1 in C order
            d = r - 1
            do while (d >= 1)
                idx(d) = idx(d) + 1
                if (idx(d) < cnt(d)) exit
                idx(d) = 0
                d = d - 1
            end do
            if (d < 1) exit
        end do
    end subroutine zarr_copy_box

    !> Permute the axes of `src` (shape `src_shape`): axis `k` of the result
    !> is axis `perm(k)` of `src` (1-based axis numbers), so the result has
    !> shape `src_shape(perm)`. `perm` must be a permutation of 1..rank.
    pure subroutine zarr_permute(src, src_shape, perm, isz, dst)
        integer(int8), intent(in) :: src(0:)  !! source buffer
        integer(int64), intent(in) :: src_shape(:)  !! shape of the source buffer
        integer, intent(in) :: perm(:)  !! axis `k` of the result is axis `perm(k)` of the source
        integer, intent(in) :: isz  !! element size in bytes
        integer(int8), intent(out) :: dst(0:)  !! the permuted elements

        integer(int64), allocatable :: sstride(:), step(:), dshape(:), idx(:)
        integer(int64) :: soff, doff, n
        integer :: r, d

        r = size(src_shape)
        n = product(src_shape)
        if (n == 0) return
        if (r == 0) then
            dst(0:isz - 1) = src(0:isz - 1)
            return
        end if
        allocate(sstride(r))
        sstride(r) = 1
        do d = r - 1, 1, -1
            sstride(d) = sstride(d + 1) * src_shape(d + 1)
        end do
        dshape = src_shape(perm)
        step = sstride(perm)             ! source stride of each result axis

        allocate(idx(r), source=0_int64)
        soff = 0
        do doff = 0, (n - 1) * isz, isz
            dst(doff:doff + isz - 1) = src(soff * isz:soff * isz + isz - 1)
            d = r
            do while (d >= 1)
                idx(d) = idx(d) + 1
                soff = soff + step(d)
                if (idx(d) < dshape(d)) exit
                soff = soff - idx(d) * step(d)
                idx(d) = 0
                d = d - 1
            end do
        end do
    end subroutine zarr_permute

    !> `n` copies of the element `value`.
    pure function zarr_repeat(value, n) result(b)
        integer(int8), intent(in) :: value(:)  !! bytes of one element
        integer(int64), intent(in) :: n  !! number of copies
        integer(int8), allocatable :: b(:)
        integer(int64) :: i, isz
        isz = size(value, kind=int64)
        allocate(b(n * isz))
        if (isz == 0 .or. n == 0) return
        if (all(value == 0)) then
            b = 0
            return
        end if
        b(1:isz) = value
        ! doubling copies
        i = isz
        do while (i < n * isz)
            b(i + 1:min(2 * i, n * isz)) = b(1:min(i, n * isz - i))
            i = 2 * i
        end do
    end function zarr_repeat

end module zarr_layout
