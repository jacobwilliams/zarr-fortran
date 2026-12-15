!> The `sharding_indexed` codec (v3), declared in `zarr_codec_pipeline` as
!> `zarr_sharding_codec`.
!>
!> A shard is the encoded inner chunks one after the other, then the index
!> (or the index first, with `index_location` `start`). The index holds, for
!> each inner chunk in C order, its offset in the shard and its size, as
!> `uint64`; an inner chunk that is not stored has 2⁶⁴−1 for both.
!>
!> `encode` and `decode` work on whole shards. The byte engine in
!> `zarr_nodes` uses `decode_index`, `split` and `assemble` directly, so
!> that it reads only the inner chunks a selection needs and re-encodes
!> only those a write changes.
submodule (zarr_codec_pipeline) zarr_codec_sharding
    use zarr_data_types, only: zarr_dtype_from_name
    use zarr_meta, only: zarr_codec_list, zarr_codec_list_text
    use zarr_json, only: json_value
    use zarr_layout, only: zarr_copy_box, zarr_repeat
    implicit none

contains

    !> Read the configuration and build the inner and index pipelines.
    module procedure sharding_configure
        type(zarr_chunk_repr) :: inner_repr, index_repr
        type(zarr_codec_spec), allocatable :: specs(:)
        integer(int64), allocatable :: v(:)
        integer(int8), allocatable :: probe(:), encoded(:)
        character(len=:), allocatable :: location
        integer :: k

        if (zarr_format /= 3) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only exists in Zarr v3')
            return
        end if
        if (repr%dtype%variable()) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, &
                'strings and bytes of any length cannot be sharded here')
            return
        end if
        self%kind = ZARR_CODEC_ARRAY_BYTES
        self%shard_shape = repr%shape
        self%item_size = repr%dtype%item_size
        if (allocated(repr%fill)) then
            self%fill = repr%fill
        else
            allocate(self%fill(self%item_size), source=0_int8)
        end if

        ! ---- inner chunk shape
        call cfg%get_int_list('chunk_shape', v, stat, errmsg)
        if (stat /= ZARR_OK) return
        if (size(v) /= size(self%shard_shape)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'chunk_shape has ' // &
                zarr_itoa(size(v, kind=int64)) // ' dimensions, the array ' // &
                zarr_itoa(size(self%shard_shape, kind=int64)))
            return
        end if
        if (any(v < 1)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'chunk_shape must be at least 1')
            return
        end if
        if (any(mod(self%shard_shape, v) /= 0)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, &
                'chunk_shape ' // shape_text(v) // ' does not divide the shard shape ' // shape_text(self%shard_shape))
            return
        end if
        self%inner_chunks = v
        self%per_shard = self%shard_shape / v
        self%n_inner = product(self%per_shard)
        self%inner_fill = zarr_repeat(self%fill, product(v))

        ! ---- codecs of the inner chunks
        call codec_specs('codecs', specs)
        if (stat /= ZARR_OK) return
        inner_repr%shape = v
        inner_repr%dtype = repr%dtype
        inner_repr%fill = self%fill
        call zarr_pipeline_build(specs, inner_repr, self%inner, stat, errmsg)
        if (stat /= ZARR_OK) return

        ! ---- codecs of the index: fixed-size ones only
        if (cfg%has('index_codecs')) then
            call codec_specs('index_codecs', specs)
            if (stat /= ZARR_OK) return
        else
            deallocate(specs)
            allocate(specs(2))
            specs(1)%name = 'bytes'
            specs(1)%configuration = '{"endian": "little"}'
            specs(2)%name = 'crc32c'
        end if
        do k = 1, size(specs)
            select case (specs(k)%name)
            case ('bytes', 'crc32c', 'transpose')
            case default
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'index codec "' // &
                    specs(k)%name // '" does not have a fixed size')
                return
            end select
        end do
        index_repr%shape = [self%per_shard, 2_int64]
        call zarr_dtype_from_name('uint64', index_repr%dtype, stat)
        call zarr_pipeline_build(specs, index_repr, self%index, stat, errmsg)
        if (stat /= ZARR_OK) return

        ! ---- where the index is
        call cfg%get_string('index_location', location, stat, errmsg, default='end')
        if (stat /= ZARR_OK) return
        select case (location)
        case ('start'); self%index_at_start = .true.
        case ('end');   self%index_at_start = .false.
        case default
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, &
                'index_location must be "start" or "end", not "' // location // '"')
            return
        end select

        ! The index has a fixed size: that of any index, such as an empty one.
        probe = transfer(spread(-1_int64, 1, int(2 * self%n_inner)), [0_int8])
        call self%index%encode(probe, encoded, stat, errmsg)
        if (stat /= ZARR_OK) return
        self%index_size = size(encoded, kind=int64)
        self%order = zarr_morton_order(self%per_shard)

    contains

        !> The codec list in member `name`.
        subroutine codec_specs(name, list)
            character(len=*), intent(in) :: name  !! member name
            type(zarr_codec_spec), allocatable, intent(out) :: list(:)  !! the codecs
            type(json_value), pointer :: p
            logical :: found
            call cfg%json%get(cfg%root, name, p, found)
            if (.not. found) then
                allocate(list(0))
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'needs "' // name // '"')
                return
            end if
            call zarr_codec_list(cfg%json, p, .false., list, stat, errmsg)
        end subroutine codec_specs

    end procedure sharding_configure

    !> Encode a whole shard: every inner chunk that is not all fill values.
    module procedure sharding_encode
        type(zarr_bytes), allocatable :: parts(:)
        integer(int8), allocatable :: chunk(:)
        integer(int64) :: k
        logical :: empty

        if (size(input, kind=int64) /= product(self%shard_shape) * self%item_size) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'shard has ' // &
                zarr_itoa(size(input, kind=int64)) // ' bytes instead of ' // &
                zarr_itoa(product(self%shard_shape) * self%item_size))
            return
        end if
        allocate(parts(self%n_inner))
        allocate(chunk(size(self%inner_fill)))
        stat = ZARR_OK
        do k = 1, self%n_inner
            call zarr_copy_box(input, self%shard_shape, inner_origin(self, k), chunk, self%inner_chunks, &
                               spread(0_int64, 1, size(self%inner_chunks)), self%inner_chunks, self%item_size)
            if (all(chunk == self%inner_fill)) cycle
            call self%inner%encode(chunk, parts(k)%b, stat, errmsg)
            if (stat /= ZARR_OK) return
        end do
        call self%assemble(parts, output, empty, stat, errmsg)
    end procedure sharding_encode

    !> Decode a whole shard; inner chunks not stored are fill values.
    module procedure sharding_decode
        type(zarr_bytes), allocatable :: parts(:)
        integer(int8), allocatable :: chunk(:)
        character(len=:), allocatable :: msg
        integer(int64) :: k

        call self%split(input, parts, stat, errmsg)
        if (stat /= ZARR_OK) return
        output = zarr_repeat(self%fill, product(self%shard_shape))
        do k = 1, self%n_inner
            if (.not. allocated(parts(k)%b)) cycle
            call self%inner%decode(parts(k)%b, chunk, stat, msg)
            if (stat /= ZARR_OK) then
                if (present(errmsg)) errmsg = 'inner chunk ' // shape_text(inner_coords(self, k)) // ': ' // msg
                return
            end if
            call zarr_copy_box(chunk, self%inner_chunks, spread(0_int64, 1, size(self%inner_chunks)), &
                               output, self%shard_shape, inner_origin(self, k), self%inner_chunks, self%item_size)
        end do
    end procedure sharding_decode

    !> `{"name": "sharding_indexed", "configuration": {chunk_shape, codecs,
    !> index_codecs, index_location}}`, as zarr-python writes it.
    module procedure sharding_to_spec
        character(len=:), allocatable :: codecs, index_codecs
        integer :: k

        if (zarr_format /= 3) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only exists in Zarr v3')
            return
        end if
        call list_text(self%inner, self%item_size == 1, codecs)
        if (stat /= ZARR_OK) return
        call list_text(self%index, .false., index_codecs)
        if (stat /= ZARR_OK) return
        spec%name = 'sharding_indexed'
        spec%configuration = '{"chunk_shape": ['
        do k = 1, size(self%inner_chunks)
            if (k > 1) spec%configuration = spec%configuration // ', '
            spec%configuration = spec%configuration // zarr_itoa(self%inner_chunks(k))
        end do
        spec%configuration = spec%configuration // '], "codecs": ' // codecs // ', "index_codecs": ' // &
            index_codecs // ', "index_location": "' // trim(merge('start', 'end  ', self%index_at_start)) // '"}'

    contains

        !> The codecs of a pipeline as a JSON array.
        subroutine list_text(pipeline, one_byte, text)
            type(zarr_pipeline), intent(in) :: pipeline  !! the pipeline
            logical, intent(in) :: one_byte  !! its elements are single bytes
            character(len=:), allocatable, intent(out) :: text  !! its codecs as JSON
            type(zarr_codec_spec), allocatable :: specs(:)
            integer :: j
            allocate(specs(size(pipeline%codecs)))
            do j = 1, size(pipeline%codecs)
                call pipeline%codecs(j)%c%to_spec(3, specs(j), stat, errmsg)
                if (stat /= ZARR_OK) return
                ! zarr-python leaves out the byte order of 1-byte types.
                if (specs(j)%name == 'bytes' .and. one_byte) then
                    if (allocated(specs(j)%configuration)) deallocate(specs(j)%configuration)
                end if
            end do
            call zarr_codec_list_text(specs, text, stat, errmsg)
        end subroutine list_text

    end procedure sharding_to_spec

    !> Decode the index and check its entries.
    module procedure sharding_decode_index
        integer(int8), allocatable :: raw(:)
        integer(int64), allocatable :: v(:)
        character(len=:), allocatable :: msg
        integer(int64) :: k

        if (size(encoded, kind=int64) /= self%index_size) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'shard index has ' // &
                zarr_itoa(size(encoded, kind=int64)) // ' bytes instead of ' // zarr_itoa(self%index_size))
            return
        end if
        call self%index%decode(encoded, raw, stat, msg)
        if (stat /= ZARR_OK) then
            if (present(errmsg)) errmsg = 'shard index: ' // msg
            return
        end if
        allocate(v(2 * self%n_inner))
        v = transfer(raw, v)
        offsets = v(1::2)
        lengths = v(2::2)
        do k = 1, self%n_inner
            if (offsets(k) == -1 .and. lengths(k) == -1) cycle
            if (offsets(k) < 0 .or. lengths(k) < 0) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'shard index entry ' // &
                    zarr_itoa(k - 1) // ' is out of range')
                return
            end if
        end do
    end procedure sharding_decode_index

    !> Cut a whole shard into its encoded inner chunks.
    module procedure sharding_split
        integer(int64), allocatable :: offsets(:), lengths(:)
        integer(int64) :: n, first, k

        n = size(shard, kind=int64)
        if (n < self%index_size) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'shard has ' // zarr_itoa(n) // &
                ' bytes, less than its index (' // zarr_itoa(self%index_size) // ')')
            return
        end if
        first = merge(1_int64, n - self%index_size + 1, self%index_at_start)
        call self%decode_index(shard(first:first + self%index_size - 1), offsets, lengths, stat, errmsg)
        if (stat /= ZARR_OK) return
        allocate(parts(self%n_inner))
        do k = 1, self%n_inner
            if (offsets(k) == -1) cycle
            if (offsets(k) > n - lengths(k)) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'inner chunk ' // &
                    shape_text(inner_coords(self, k)) // ' extends past the end of the shard')
                return
            end if
            parts(k)%b = shard(offsets(k) + 1:offsets(k) + lengths(k))
        end do
    end procedure sharding_split

    !> Lay the stored inner chunks out in Morton order and add the index.
    module procedure sharding_assemble
        integer(int64), allocatable :: v(:)
        integer(int8), allocatable :: encoded_index(:), raw(:)
        integer(int64) :: pos, total, k, j

        allocate(v(2 * self%n_inner), source=-1_int64)
        pos = merge(self%index_size, 0_int64, self%index_at_start)
        total = 0
        do j = 1, self%n_inner
            k = self%order(j) + 1
            if (.not. allocated(parts(k)%b)) cycle
            if (size(parts(k)%b) == 0) cycle
            v(2 * k - 1) = pos + total
            v(2 * k) = size(parts(k)%b, kind=int64)
            total = total + size(parts(k)%b, kind=int64)
        end do
        empty = total == 0
        raw = transfer(v, [0_int8])
        call self%index%encode(raw, encoded_index, stat, errmsg)
        if (stat /= ZARR_OK) return
        allocate(shard(total + self%index_size))
        pos = merge(self%index_size, 0_int64, self%index_at_start)
        do j = 1, self%n_inner
            k = self%order(j) + 1
            if (.not. allocated(parts(k)%b)) cycle
            shard(pos + 1:pos + size(parts(k)%b)) = parts(k)%b
            pos = pos + size(parts(k)%b)
        end do
        if (self%index_at_start) then
            shard(1:self%index_size) = encoded_index
        else
            shard(total + 1:) = encoded_index
        end if
    end procedure sharding_assemble

    !> 1 + the C-order position of `coords` in the grid of inner chunks.
    module procedure sharding_inner_position
        integer :: d
        k = 0
        do d = 1, size(coords)
            k = k * self%per_shard(d) + coords(d)
        end do
        k = k + 1
    end procedure sharding_inner_position

    !> Morton order: sort the positions by their interleaved bits.
    module procedure zarr_morton_order
        integer(int64), allocatable :: code(:), idx(:), tmp(:)
        integer, allocatable :: bits(:)
        integer(int64) :: n, i, rest, c
        integer :: d, b, out_bit, r

        r = size(shape)
        n = product(shape)
        allocate(bits(r))
        do d = 1, r
            bits(d) = 64 - leadz(max(shape(d) - 1, 0_int64))
        end do
        allocate(code(n), order(n), tmp(n), idx(r))
        do i = 0, n - 1
            ! coordinates of position i (C order), then their interleaved bits
            rest = i
            do d = r, 1, -1
                idx(d) = mod(rest, shape(d))
                rest = rest / shape(d)
            end do
            c = 0
            out_bit = 0
            do b = 0, maxval([bits, 0]) - 1
                do d = 1, r
                    if (b < bits(d)) then
                        if (btest(idx(d), b)) c = ibset(c, out_bit)
                        out_bit = out_bit + 1
                    end if
                end do
            end do
            code(i + 1) = c
            order(i + 1) = i
        end do
        call merge_sort(1_int64, n)

    contains

        !> Sort `order(lo:hi)` by `code` (stable, so equal codes keep C order).
        recursive subroutine merge_sort(lo, hi)
            integer(int64), intent(in) :: lo  !! first position
            integer(int64), intent(in) :: hi  !! last position
            integer(int64) :: mid, a, z, m
            if (hi <= lo) return
            mid = (lo + hi) / 2
            call merge_sort(lo, mid)
            call merge_sort(mid + 1, hi)
            a = lo
            z = mid + 1
            m = lo
            do while (a <= mid .and. z <= hi)
                if (code(order(z) + 1) < code(order(a) + 1)) then
                    tmp(m) = order(z)
                    z = z + 1
                else
                    tmp(m) = order(a)
                    a = a + 1
                end if
                m = m + 1
            end do
            do while (a <= mid)
                tmp(m) = order(a)
                a = a + 1
                m = m + 1
            end do
            do while (z <= hi)
                tmp(m) = order(z)
                z = z + 1
                m = m + 1
            end do
            order(lo:hi) = tmp(lo:hi)
        end subroutine merge_sort

    end procedure zarr_morton_order

    ! -------------------------------------------------------------------------

    !> Coordinates (in the grid of inner chunks) of the inner chunk at
    !> position `k` (1-based, C order).
    pure function inner_coords(self, k) result(coords)
        type(zarr_sharding_codec), intent(in) :: self  !! the codec
        integer(int64), intent(in) :: k  !! the position
        integer(int64), allocatable :: coords(:)
        integer(int64) :: rest
        integer :: d
        allocate(coords(size(self%per_shard)))
        rest = k - 1
        do d = size(coords), 1, -1
            coords(d) = mod(rest, self%per_shard(d))
            rest = rest / self%per_shard(d)
        end do
    end function inner_coords

    !> First element (in the shard) of the inner chunk at position `k`.
    pure function inner_origin(self, k) result(origin)
        type(zarr_sharding_codec), intent(in) :: self  !! the codec
        integer(int64), intent(in) :: k  !! the position (1-based, C order)
        integer(int64), allocatable :: origin(:)
        origin = inner_coords(self, k) * self%inner_chunks
    end function inner_origin

    !> `[a, b, c]`.
    pure function shape_text(v) result(s)
        integer(int64), intent(in) :: v(:)  !! the values
        character(len=:), allocatable :: s
        integer :: k
        s = '['
        do k = 1, size(v)
            if (k > 1) s = s // ', '
            s = s // zarr_itoa(v(k))
        end do
        s = s // ']'
    end function shape_text

end submodule zarr_codec_sharding
