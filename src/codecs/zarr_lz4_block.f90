!> The LZ4 block format: a compressor and a bounds-checked decompressor.
!>
!> A block is a series of sequences. Each starts with a token byte whose
!> high nibble is the number of literals and low nibble the match length
!> minus 4 (15 means more length bytes follow, each added until one is not
!> 255), then the literals, then the match offset (2 bytes little-endian,
!> 1..65535). The last sequence has literals only. The compressor keeps
!> LZ4's end rules: the last 5 bytes are literals, and the last match starts
!> at least 12 bytes before the end.
module zarr_lz4_block
    use zarr_kinds, only: int8, int32, int64
    implicit none
    private

    public :: zarr_lz4_compress, zarr_lz4_decompress, zarr_lz4_bound, zarr_copy_match

    integer, parameter :: HASH_BITS = 14
    integer, parameter :: MIN_MATCH = 4
    integer, parameter :: LAST_LITERALS = 5
    integer, parameter :: MF_LIMIT = 12
    integer, parameter :: MAX_OFFSET = 65535

contains

    !> Largest compressed size of `n` bytes.
    pure integer(int64) function zarr_lz4_bound(n)
        integer(int64), intent(in) :: n  !! uncompressed size
        zarr_lz4_bound = n + n / 255 + 16
    end function zarr_lz4_bound

    !> Compress `src` into one LZ4 block. `acceleration` (1 or more) trades
    !> compression for speed by skipping ahead faster after failed matches.
    !> With `nout`, `dst` keeps the size of the worst case (`zarr_lz4_bound`)
    !> and the block is `dst(1:nout)`, which saves a copy.
    subroutine zarr_lz4_compress(src, dst, acceleration, nout)
        ! contiguous: else each 4 bytes read with `transfer` is packed into a new temporary
        integer(int8), intent(in), contiguous :: src(0:)  !! the data
        integer(int8), allocatable, intent(out) :: dst(:)  !! the compressed block
        integer, intent(in), optional :: acceleration  !! 1 (default) for the best compression
        integer, intent(out), optional :: nout  !! length of the block in `dst`
        integer(int8), allocatable :: out(:)
        integer :: table(0:2**HASH_BITS - 1)
        integer :: n, ip, anchor, ref, ml, op, h, step, misses, accel, limit, match_end
        integer(int32) :: seq

        n = size(src)
        accel = 1
        if (present(acceleration)) accel = max(1, acceleration)
        allocate(out(zarr_lz4_bound(int(n, int64))))
        op = 0
        anchor = 0
        if (n >= MF_LIMIT + 1) then
            table = -1
            limit = n - MF_LIMIT          ! a match must start before this
            match_end = n - LAST_LITERALS ! and end at or before this
            ip = 0
            misses = 0
            do while (ip < limit)
                seq = transfer(src(ip:ip + 3), seq)
                h = hash(seq)
                ref = table(h)
                table(h) = ip
                if (ref >= 0) then
                    if (ip - ref <= MAX_OFFSET) then
                        if (transfer(src(ref:ref + 3), seq) == seq) then
                            ml = MIN_MATCH
                            do while (ip + ml < match_end)
                                if (src(ref + ml) /= src(ip + ml)) exit
                                ml = ml + 1
                            end do
                            call sequence(anchor, ip - anchor, ip - ref, ml)
                            ip = ip + ml
                            anchor = ip
                            misses = 0
                            ! Hash a position inside the match, for the next ones.
                            if (ip - 2 < limit) table(hash(transfer(src(ip - 2:ip + 1), seq))) = ip - 2
                            cycle
                        end if
                    end if
                end if
                misses = misses + 1
                step = 1 + shiftr(misses, 6) * accel
                if (accel > 1) step = step + accel - 1
                ip = ip + step
            end do
        end if
        ! The last literals.
        call literals_token(n - anchor, 0)
        call put_literals(anchor, n - anchor)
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

        !> One sequence: `nlit` literals from `src(first)`, then a match.
        subroutine sequence(first, nlit, offset, mlen)
            integer, intent(in) :: first  !! first literal
            integer, intent(in) :: nlit  !! number of literals
            integer, intent(in) :: offset  !! match distance
            integer, intent(in) :: mlen  !! match length (4 or more)
            call literals_token(nlit, mlen - MIN_MATCH)
            call put_literals(first, nlit)
            call put(iand(offset, 255))
            call put(shiftr(offset, 8))
            if (mlen - MIN_MATCH >= 15) call put_length(mlen - MIN_MATCH - 15)
        end subroutine sequence

        !> The token and the extra literal-length bytes.
        subroutine literals_token(nlit, mcode)
            integer, intent(in) :: nlit  !! number of literals
            integer, intent(in) :: mcode  !! match length minus 4 (0 in the last sequence)
            call put(shiftl(min(nlit, 15), 4) + min(mcode, 15))
            if (nlit >= 15) call put_length(nlit - 15)
        end subroutine literals_token

        !> A length beyond the token's 15: 255s, then the rest.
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

        !> Copy `k` literals from `src(first)`.
        subroutine put_literals(first, k)
            integer, intent(in) :: first  !! first literal
            integer, intent(in) :: k  !! number of literals
            out(op + 1 : op + k) = src(first : first + k - 1)
            op = op + k
        end subroutine put_literals

        !> Append a byte (0..255).
        subroutine put(b)
            integer, intent(in) :: b  !! the byte value
            op = op + 1
            out(op) = int(b - shiftl(shiftr(b, 7), 8), int8)
        end subroutine put

    end subroutine zarr_lz4_compress

    !> Decompress one LZ4 block that must give exactly `n` bytes. `ok` is
    !> false if the block is malformed, reaches outside its data or the
    !> output, or gives another size.
    pure subroutine zarr_lz4_decompress(src, n, dst, ok)
        integer(int8), intent(in) :: src(:)  !! the compressed block
        integer(int64), intent(in) :: n  !! size of the decompressed data
        integer(int8), allocatable, intent(out) :: dst(:)  !! the data
        logical, intent(out) :: ok  !! true on success
        integer(int64) :: ip, op, nlit, mlen, offset, nin
        integer :: token, b

        allocate(dst(n))
        ok = .false.
        nin = size(src, kind=int64)
        ip = 1
        op = 0
        if (nin == 0) return
        do
            if (ip > nin) return
            token = iand(int(src(ip)), 255)
            ip = ip + 1
            nlit = shiftr(token, 4)
            if (nlit == 15) then
                do
                    if (ip > nin) return
                    b = iand(int(src(ip)), 255)
                    ip = ip + 1
                    nlit = nlit + b
                    if (b /= 255) exit
                end do
            end if
            if (nlit > nin - ip + 1 .or. nlit > n - op) return
            dst(op + 1 : op + nlit) = src(ip : ip + nlit - 1)
            op = op + nlit
            ip = ip + nlit
            if (ip > nin) exit            ! the last sequence: literals only
            if (ip + 1 > nin) return
            offset = iand(int(src(ip), int64), 255_int64) + 256 * iand(int(src(ip + 1), int64), 255_int64)
            ip = ip + 2
            if (offset == 0 .or. offset > op) return
            mlen = iand(token, 15)
            if (mlen == 15) then
                do
                    if (ip > nin) return
                    b = iand(int(src(ip)), 255)
                    ip = ip + 1
                    mlen = mlen + b
                    if (b /= 255) exit
                end do
            end if
            mlen = mlen + MIN_MATCH
            if (mlen > n - op) return
            call zarr_copy_match(dst, op, offset, mlen)
            op = op + mlen
        end do
        ok = op == n
    end subroutine zarr_lz4_decompress

    !> Copy a match: `n` bytes from `dist` back, to `dst(op + 1:)`. A match
    !> that overlaps itself (`dist < n`) repeats its bytes, so they are copied
    !> one at a time; otherwise in one go, without the temporary that an
    !> assignment between two parts of `dst` would make.
    pure subroutine zarr_copy_match(dst, op, dist, n)
        integer(int8), intent(inout) :: dst(:)  !! the output so far
        integer(int64), intent(in) :: op  !! bytes of output so far
        integer(int64), intent(in) :: dist  !! how far back the match starts (1 to `op`)
        integer(int64), intent(in) :: n  !! length of the match
        integer(int64) :: k
        if (dist >= n) then
            call copy(dst(op + 1 - dist:op + n - dist), dst(op + 1:op + n))
        else
            do k = 1, n
                dst(op + k) = dst(op + k - dist)
            end do
        end if

    contains

        !> `to = from`, for parts of `dst` that do not overlap.
        pure subroutine copy(from, to)
            integer(int8), intent(in) :: from(:)  !! the match
            integer(int8), intent(out) :: to(:)  !! where it goes
            to = from
        end subroutine copy

    end subroutine zarr_copy_match

end module zarr_lz4_block
