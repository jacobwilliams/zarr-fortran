!> The array→bytes codecs of variable-length data: `vlen-utf8` (strings)
!> and `vlen-bytes` (byte strings), in v3 and as the object codec (first
!> filter) of a v2 `|O` array.
!>
!> The encoded chunk is the number of items (4 bytes, little-endian), then
!> for each item, in C order, its length in bytes (4 bytes, little-endian)
!> and its bytes, as numcodecs writes it. Decoded, a chunk is not a byte
!> buffer but one string per element (`zarr_string`), so these codecs have
!> their own `encode_strings` and `decode_strings`; the byte-buffer
!> `encode` and `decode` report an error.
module zarr_codec_vlen
    use zarr_kinds
    use zarr_data_types
    use zarr_meta, only: zarr_codec_spec
    use zarr_codec_base
    implicit none
    private

    !> `vlen-utf8` or `vlen-bytes`.
    type, extends(zarr_codec), public :: zarr_vlen_codec
        logical :: utf8 = .true.         !! the items are UTF-8 text (else bytes)
        integer(int64) :: n_items = 0    !! elements per chunk
    contains
        procedure :: configure => vlen_configure
        procedure :: encode => vlen_encode
        procedure :: decode => vlen_decode
        procedure :: to_spec => vlen_to_spec
        !> Encode the elements of a chunk.
        procedure :: encode_strings => vlen_encode_strings
        !> Decode a chunk into its elements.
        procedure :: decode_strings => vlen_decode_strings
    end type zarr_vlen_codec

contains

    !> Check that the data type is the one the codec is for; no settings.
    subroutine vlen_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_vlen_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(cfg, zarr_format)
        self%kind = ZARR_CODEC_ARRAY_BYTES
        self%utf8 = self%name == 'vlen-utf8'
        if (.not. repr%dtype%variable()) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, &
                'is for strings and bytes of any length, not ' // repr%dtype%name())
            return
        end if
        if (self%utf8 .neqv. repr%dtype%kind == ZARR_KIND_STRING) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_METADATA, 'does not fit ' // repr%dtype%name() // &
                merge(' (use vlen-bytes)', ' (use vlen-utf8) ', repr%dtype%kind == ZARR_KIND_VLEN_BYTES))
            return
        end if
        self%n_items = product(repr%shape)
        stat = ZARR_OK
    end subroutine vlen_configure

    !> Not for byte buffers.
    subroutine vlen_encode(self, input, output, stat, errmsg)
        class(zarr_vlen_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        allocate(output(0))
        call zarr_ignore(size(input))
        call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'encodes strings, not bytes')
    end subroutine vlen_encode

    !> Not for byte buffers.
    subroutine vlen_decode(self, input, output, stat, errmsg)
        class(zarr_vlen_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        allocate(output(0))
        call zarr_ignore(size(input))
        call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'decodes into strings, not bytes')
    end subroutine vlen_decode

    !> `{"name": "vlen-utf8", "configuration": {}}` (v3), `{"id": "vlen-utf8"}` (v2).
    subroutine vlen_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_vlen_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 or 3
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(present(errmsg))
        spec%name = self%name
        if (zarr_format == 3) spec%configuration = '{}'
        stat = ZARR_OK
    end subroutine vlen_to_spec

    !> Count, then length and bytes of each item.
    pure subroutine vlen_encode_strings(self, items, output, stat, errmsg)
        class(zarr_vlen_codec), intent(in) :: self  !! the codec
        type(zarr_string), intent(in) :: items(:)  !! the elements, C order
        integer(int8), allocatable, intent(out) :: output(:)  !! the encoded chunk
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: total, pos, k, n
        if (size(items, kind=int64) /= self%n_items) then
            allocate(output(0))
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_ARGUMENT, 'chunk of the wrong size')
            return
        end if
        total = 4 + 4 * size(items, kind=int64)
        do k = 1, size(items, kind=int64)
            total = total + len(items(k)%s, kind=int64)
        end do
        allocate(output(total))
        output(1:4) = zarr_put_le(size(items, kind=int64), 4)
        pos = 4
        do k = 1, size(items, kind=int64)
            n = len(items(k)%s, kind=int64)
            output(pos + 1:pos + 4) = zarr_put_le(n, 4)
            if (n > 0) output(pos + 5:pos + 4 + n) = transfer(items(k)%s, [0_int8], n)
            pos = pos + 4 + n
        end do
        stat = ZARR_OK
    end subroutine vlen_encode_strings

    !> The items of an encoded chunk, checking the count, every length, and
    !> (for `vlen-utf8`) that the text is UTF-8.
    pure subroutine vlen_decode_strings(self, input, items, stat, errmsg)
        class(zarr_vlen_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the encoded chunk
        type(zarr_string), allocatable, intent(out) :: items(:)  !! the elements, C order
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer(int64) :: total, pos, k, n, count
        integer(int32), allocatable :: cp(:)
        total = size(input, kind=int64)
        allocate(items(0))
        if (total < 4) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'chunk shorter than its header')
            return
        end if
        count = zarr_get_le(input, 1, 4)
        if (count /= self%n_items) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'chunk has ' // zarr_itoa(count) // &
                ' items instead of ' // zarr_itoa(self%n_items))
            return
        end if
        deallocate(items)
        allocate(items(count))
        pos = 4
        do k = 1, count
            if (pos + 4 > total) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'chunk ends inside item ' // &
                    zarr_itoa(k))
                return
            end if
            n = zarr_get_le(input(pos + 1:pos + 4), 1, 4)
            if (n > total - pos - 4) then
                call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'item ' // zarr_itoa(k) // &
                    ' extends past the end of the chunk')
                return
            end if
            allocate(character(len=n) :: items(k)%s)
            if (n > 0) items(k)%s = transfer(input(pos + 5:pos + 4 + n), items(k)%s)
            if (self%utf8) then
                call zarr_utf8_to_utf32(items(k)%s, cp, stat)
                if (stat /= ZARR_OK) then
                    call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'item ' // zarr_itoa(k) // &
                        ' is not UTF-8')
                    return
                end if
            end if
            pos = pos + 4 + n
        end do
        if (pos /= total) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, zarr_itoa(total - pos) // &
                ' bytes after the last item')
            return
        end if
        stat = ZARR_OK
    end subroutine vlen_decode_strings

end module zarr_codec_vlen
