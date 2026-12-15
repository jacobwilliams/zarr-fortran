!> BloscLZ, the default inner compressor of c-blosc 1.x (a relative of
!> FastLZ): a compressor and a bounds-checked decompressor.
!>
!> The data is a series of instructions, each starting with a control byte:
!>
!> * below 32: `ctrl + 1` literal bytes follow;
!> * otherwise a match of `(ctrl >> 5) + 2` bytes (7 in the top bits means
!>   more length bytes follow, each added until one is not 255), at a
!>   distance of `((ctrl & 31) << 8) + next byte + 1`. Distance bytes 31 and
!>   255 instead mean a far match: 2 more bytes (big-endian) give the
!>   distance minus 8192.
!>
!> The first instruction is literals, and its control byte has bit 5 set as
!> a marker. c-blosc's decompressor stops after reading the control byte of
!> a match at the very end, so the compressor always ends with literals.
module zarr_blosclz
    use zarr_kinds, only: int8, int32, int64
    use zarr_lz4_block, only: zarr_copy_match
    implicit none
    private

    public :: zarr_blosclz_compress, zarr_blosclz_decompress

    integer, parameter :: MAX_COPY = 32
    integer, parameter :: MAX_DISTANCE = 8191
    integer, parameter :: MAX_FAR = 65535 + MAX_DISTANCE   !! largest biased distance of a far match
    integer, parameter :: HASH_BITS = 14

contains

    !> Compress `src`. The result may be larger than `src` (c-blosc then
    !> stores the data as it is); inputs under 16 bytes are only literals.
    !> With `nout`, `dst` keeps the size of the worst case and the compressed
    !> data is `dst(1:nout)`, which saves a copy.
    subroutine zarr_blosclz_compress(src, dst, nout)
        ! contiguous: else each 4 bytes read with `transfer` is packed into a new temporary
        integer(int8), intent(in), contiguous :: src(0:)  !! the data
        integer(int8), allocatable, intent(out) :: dst(:)  !! the compressed data
        integer, intent(out), optional :: nout  !! length of the compressed data in `dst`
        integer(int8), allocatable :: out(:)
        integer :: table(0:2**HASH_BITS - 1)
        integer :: n, ip, anchor, ref, len, op, h, dist, limit, bound
        integer(int32) :: seq

        n = size(src)
        allocate(out(n + n / MAX_COPY + 16))
        op = 0
        anchor = 0
        if (n >= 16) then
            table = -1
            limit = n - 12    ! matches start before this ...
            bound = n - 4     ! ... and end at or before this, so literals come last
            ip = 1            ! the first instruction must be literals
            do while (ip < limit)
                seq = transfer(src(ip:ip + 3), seq)
                h = hash(seq)
                ref = table(h)
                table(h) = ip
                if (ref >= 0) then
                    dist = ip - ref - 1
                    if (dist <= MAX_FAR - 1) then
                        if (transfer(src(ref:ref + 3), seq) == seq) then
                            len = 4
                            do while (ip + len < bound)
                                if (src(ref + len) /= src(ip + len)) exit
                                len = len + 1
                            end do
                            ! Far matches cost 2 more bytes: not worth it when short.
                            if (dist < MAX_DISTANCE .or. len > 5) then
                                call literals(anchor, ip - anchor)
                                call match(len, dist)
                                ip = ip + len
                                anchor = ip
                                cycle
                            end if
                        end if
                    end if
                end if
                ip = ip + 1
            end do
        end if
        call literals(anchor, n - anchor)
        out(1) = ior(out(1), 32_int8)   ! the marker
        if (present(nout)) then
            nout = op
            call move_alloc(out, dst)
        else
            dst = out(1:op)
        end if

    contains

        !> Hash of 4 bytes.
        pure integer function hash(v)
            integer(int32), intent(in) :: v  !! the bytes
            integer(int64) :: p
            p = iand(int(v, int64) * 2654435761_int64, int(z'FFFFFFFF', int64))
            hash = int(shiftr(p, 32 - HASH_BITS))
        end function hash

        !> `k` literals from `src(first)`, in runs of at most 32.
        subroutine literals(first, k)
            integer, intent(in) :: first  !! first literal
            integer, intent(in) :: k  !! number of literals
            integer :: i, m
            i = first
            do while (i < first + k)
                m = min(MAX_COPY, first + k - i)
                call put(m - 1)
                out(op + 1 : op + m) = src(i : i + m - 1)
                op = op + m
                i = i + m
            end do
        end subroutine literals

        !> A match of `mlen` bytes (3 or more) at biased distance `d` (distance - 1).
        subroutine match(mlen, d)
            integer, intent(in) :: mlen  !! match length
            integer, intent(in) :: d  !! distance minus 1
            integer :: code, dd
            code = mlen - 2
            if (d < MAX_DISTANCE) then
                call put(shiftl(min(code, 7), 5) + shiftr(d, 8))
                if (code >= 7) call put_length(code - 7)
                call put(iand(d, 255))
            else
                dd = d - MAX_DISTANCE
                call put(shiftl(min(code, 7), 5) + 31)
                if (code >= 7) call put_length(code - 7)
                call put(255)
                call put(shiftr(dd, 8))
                call put(iand(dd, 255))
            end if
        end subroutine match

        !> A length beyond 7: 255s, then the rest.
        subroutine put_length(v)
            integer, intent(in) :: v  !! the remaining length
            integer :: r
            r = v
            do while (r >= 255)
                call put(255)
                r = r - 255
            end do
            call put(r)
        end subroutine put_length

        !> Append a byte (0..255).
        subroutine put(b)
            integer, intent(in) :: b  !! the byte value
            op = op + 1
            out(op) = int(b - shiftl(shiftr(b, 7), 8), int8)
        end subroutine put

    end subroutine zarr_blosclz_compress

    !> Decompress BloscLZ data that must give exactly `n` bytes. `ok` is
    !> false if it is malformed, reaches outside its data or the output, or
    !> gives another size.
    pure subroutine zarr_blosclz_decompress(src, n, dst, ok)
        integer(int8), intent(in) :: src(:)  !! the compressed data
        integer(int64), intent(in) :: n  !! size of the decompressed data
        integer(int8), allocatable, intent(out) :: dst(:)  !! the data
        logical, intent(out) :: ok  !! true on success
        integer(int64) :: ip, op, nin, len, ofs, dist
        integer :: ctrl, code

        allocate(dst(n))
        ok = .false.
        nin = size(src, kind=int64)
        if (nin == 0) return
        ctrl = iand(int(src(1)), 31)
        ip = 2
        op = 0
        do
            if (ctrl >= 32) then
                len = shiftr(ctrl, 5) - 1
                ofs = shiftl(int(iand(ctrl, 31), int64), 8)
                if (len == 6) then
                    do
                        if (ip + 1 > nin) return
                        code = iand(int(src(ip)), 255)
                        ip = ip + 1
                        len = len + code
                        if (code /= 255) exit
                    end do
                else
                    if (ip + 1 > nin) return
                end if
                code = iand(int(src(ip)), 255)
                ip = ip + 1
                len = len + 3
                dist = ofs + code + 1
                if (code == 255 .and. ofs == shiftl(31_int64, 8)) then
                    if (ip + 1 > nin) return
                    dist = shiftl(iand(int(src(ip), int64), 255_int64), 8) + iand(int(src(ip + 1), int64), 255_int64) &
                        + MAX_DISTANCE + 1
                    ip = ip + 2
                end if
                if (len > n - op .or. dist > op) return
                call zarr_copy_match(dst, op, dist, len)
                op = op + len
            else
                len = ctrl + 1
                if (len > n - op .or. len > nin - ip + 1) return
                dst(op + 1 : op + len) = src(ip : ip + len - 1)
                op = op + len
                ip = ip + len
            end if
            if (ip > nin) exit
            ctrl = iand(int(src(ip)), 255)
            ip = ip + 1
        end do
        ok = op == n
    end subroutine zarr_blosclz_decompress

end module zarr_blosclz
