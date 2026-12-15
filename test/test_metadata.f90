!> Metadata, driven by test/data/index.json: every fixture written by
!> zarr-python parses to what zarr-python itself understood, its chunk keys
!> match the files in the store, and writing it back gives equal JSON.
!> Then hand-written invalid documents.
program test_metadata
    use zarr
    use zarr_assert
    use json_compare
    use json_module, only: json_file, json_core, json_value, json_IK, json_LK, json_CK
    implicit none

    character(len=*), parameter :: data_dir = 'test/data/'
    integer :: n_nodes = 0

    call test_fixtures()
    call test_invalid_v3()
    call test_invalid_v2()
    call test_v2_dimension_names()
    call test_conversion()
    call test_error_messages()
    call assert_summary()

contains

    ! ---- fixtures ------------------------------------------------------------

    !> Visit every node of the index.
    subroutine test_fixtures()
        type(json_file) :: index
        type(json_core) :: json
        type(json_value), pointer :: nodes, node
        integer(json_IK) :: i, n
        logical(json_LK) :: found

        call index%load(data_dir // 'index.json')
        call check(.not. index%failed(), 'index.json loads')
        call index%get('nodes', nodes, found)
        call check(found, 'index.json has nodes')
        if (.not. found) return
        call index%get_core(json)
        call json%info(nodes, n_children=n)
        do i = 1, n
            call json%get_child(nodes, i, node)
            call fixture(json, node)
        end do
        call check(n_nodes > 80, 'all fixtures visited')
        call index%destroy()
    end subroutine test_fixtures

    !> Check one fixture against its index entry.
    subroutine fixture(json, node)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: node  !! index entry of the fixture

        type(zarr_metadata) :: md
        character(len=:), allocatable :: path, rel, node_type, expect, msg, want, got, why
        character(len=:), allocatable :: text, attrs, text2, attrs2, out1, out2
        integer :: fmt, stat
        integer(json_IK) :: ival
        type(json_value), pointer :: p
        logical(json_LK) :: found

        n_nodes = n_nodes + 1
        call json%get(node, 'path', rel)
        path = data_dir // rel
        call json%get(node, 'zarr_format', ival)
        fmt = int(ival)
        call json%get(node, 'node_type', node_type)
        call json%get(node, 'expect_error', expect, found)
        if (.not. found) expect = ''

        ! ---- parse
        if (fmt == 3) then
            text = read_file_text(path // '/zarr.json')
            call zarr_parse_v3(text, md, stat, msg)
        else
            if (node_type == 'array') then
                text = read_file_text(path // '/.zarray')
            else
                text = read_file_text(path // '/.zgroup')
            end if
            if (file_exists(path // '/.zattrs')) then
                attrs = read_file_text(path // '/.zattrs')
                call zarr_parse_v2(node_kind(node_type), text, attrs, md, stat, msg)
            else
                call zarr_parse_v2(node_kind(node_type), text, md=md, stat=stat, errmsg=msg)
            end if
        end if

        if (expect == 'unsupported') then
            call assert_equal(stat, ZARR_ERR_UNSUPPORTED, rel // ': rejected as unsupported')
            return
        end if
        call assert_equal(stat, ZARR_OK, rel // ': parses')
        if (stat /= ZARR_OK) then
            write(*, '(4x,a)') msg
            return
        end if
        call assert_equal(md%zarr_format, fmt, rel // ': zarr_format')
        call assert_equal(md%node_type, node_kind(node_type), rel // ': node_type')

        ! ---- attributes, as zarr-python understood them
        call json%get(node, 'attributes', p)
        call json%serialize(p, want)
        got = '{}'
        if (allocated(md%attributes)) got = md%attributes
        call check(json_text_equal(got, want, why), rel // ': attributes')
        if (len(why) > 0) write(*, '(4x,a)') why

        if (node_type == 'array') call array_fields(json, node, rel, md)
        if (node_type == 'array') call chunk_keys(json, node, rel, md)

        ! ---- write back: equal JSON to the file, and stable on a second round
        if (fmt == 3) then
            call zarr_write_v3(md, out1, stat, msg)
            call assert_equal(stat, ZARR_OK, rel // ': writes')
            if (stat /= ZARR_OK) return
            call check(json_text_equal(out1, text, why), rel // ': written zarr.json equals the fixture')
            if (len(why) > 0) write(*, '(4x,a)') why
            call zarr_parse_v3(out1, md, stat, msg)
            call assert_equal(stat, ZARR_OK, rel // ': written zarr.json parses')
            if (stat /= ZARR_OK) return
            call zarr_write_v3(md, out2, stat, msg)
            call assert_equal(out2, out1, rel // ': second round trip identical')
        else
            call zarr_write_v2(md, text2, attrs2, stat, msg)
            call assert_equal(stat, ZARR_OK, rel // ': writes')
            if (stat /= ZARR_OK) return
            call check(json_text_equal(text2, text, why), rel // ': written v2 document equals the fixture')
            if (len(why) > 0) write(*, '(4x,a)') why
            if (allocated(attrs)) then
                call check(json_text_equal(attrs2, attrs, why), rel // ': written .zattrs equals the fixture')
                if (len(why) > 0) write(*, '(4x,a)') why
            end if
            call zarr_parse_v2(node_kind(node_type), text2, attrs2, md, stat, msg)
            call assert_equal(stat, ZARR_OK, rel // ': written v2 metadata parses')
            if (stat /= ZARR_OK) return
            call zarr_write_v2(md, out1, out2, stat, msg)
            call assert_equal(out1 // out2, text2 // attrs2, rel // ': second round trip identical')
        end if
    end subroutine fixture

    !> `ZARR_NODE_ARRAY` or `ZARR_NODE_GROUP` from its name.
    integer function node_kind(node_type)
        character(len=*), intent(in) :: node_type  !! `array` or `group`
        node_kind = merge(ZARR_NODE_ARRAY, ZARR_NODE_GROUP, node_type == 'array')
    end function node_kind

    !> Array fields of the metadata against the index entry.
    subroutine array_fields(json, node, rel, md)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: node  !! index entry of the fixture
        character(len=*), intent(in) :: rel  !! fixture path, for messages
        type(zarr_metadata), intent(in) :: md  !! its parsed metadata

        integer(json_IK), allocatable :: ivec(:)
        character(len=:), allocatable :: s
        type(json_value), pointer :: p, c
        integer(json_IK) :: n, i
        integer(json_IK) :: var_type
        logical(json_LK) :: found
        integer(int8), allocatable :: le(:)

        call json%get(node, 'shape', ivec)
        call check(size(md%shape) == size(ivec), rel // ': rank')
        if (size(md%shape) == size(ivec)) call check(all(md%shape == ivec), rel // ': shape')
        call json%get(node, 'chunks', ivec)
        if (size(md%chunks) == size(ivec)) call check(all(md%chunks == ivec), rel // ': chunks')
        call json%get(node, 'data_type', s)
        call assert_equal(md%dtype%name(), s, rel // ': data_type')

        call json%get(node, 'fill_value_hex', p)
        call json%info(p, var_type=var_type)
        if (var_type == 1) then   ! null: v2 without a fill value
            call check(.not. allocated(md%fill_value), rel // ': no fill value')
        else
            call json%get(p, s)
            call check(allocated(md%fill_value), rel // ': has a fill value')
            if (allocated(md%fill_value)) then
                le = md%fill_value
                if (.not. ZARR_LITTLE_ENDIAN_HOST) call to_little_endian(le, md%dtype)
                call assert_equal(replace_spaces(hex(le)), s, rel // ': fill value bytes')
            end if
        end if

        if (md%zarr_format == 2) then
            call json%get(node, 'typestr', s)
            call assert_equal(md%dtype%typestr(), s, rel // ': typestr')
            call json%get(node, 'order', s)
            call assert_equal(md%order, s, rel // ': order')
        end if

        call json%get(node, 'dimension_names', p, found)
        call json%info(p, var_type=var_type, n_children=n)
        if (var_type == 1) then
            call check(.not. allocated(md%dimension_names), rel // ': no dimension names')
        else
            call check(allocated(md%dimension_names), rel // ': has dimension names')
            if (.not. allocated(md%dimension_names)) return
            call assert_equal(size(md%dimension_names), int(n), rel // ': number of dimension names')
            do i = 1, min(n, size(md%dimension_names, kind=json_IK))
                call json%get_child(p, i, c)
                call json%info(c, var_type=var_type)
                if (var_type == 1) then
                    call check(.not. allocated(md%dimension_names(i)%name), rel // ': null dimension name')
                else
                    call json%get(c, s)
                    call check(allocated(md%dimension_names(i)%name), rel // ': dimension name set')
                    if (allocated(md%dimension_names(i)%name)) &
                        call assert_equal(md%dimension_names(i)%name, s, rel // ': dimension name')
                end if
            end do
        end if
    end subroutine array_fields

    !> Every chunk file in the store is the key of a chunk in the grid, and
    !> each is found once. (A grid chunk can be missing from the store: chunks
    !> that equal the fill value are not written, which happens for bool.)
    subroutine chunk_keys(json, node, rel, md)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: node  !! index entry of the fixture
        character(len=*), intent(in) :: rel  !! fixture path, for messages
        type(zarr_metadata), intent(in) :: md  !! its parsed metadata

        character(kind=json_CK, len=:), allocatable :: stored(:)
        integer(json_IK), allocatable :: ilen(:)
        type(zarr_chunk_iterator) :: it
        type(zarr_chunk_overlap) :: ov
        integer(int64), allocatable :: zero(:)
        character(len=:), allocatable :: key
        integer :: n, i, hits

        call json%get(node, 'chunk_keys', stored, ilen)
        allocate(zero(size(md%shape)))
        zero = 0
        call it%init(md%shape, md%chunks, zero, md%shape)
        n = 0
        hits = 0
        do while (it%next(ov))
            n = n + 1
            key = zarr_chunk_key(ov%coords, md%key_encoding, md%separator)
            if (any([(stored(i)(1:ilen(i)) == key .and. ilen(i) == len(key), i = 1, size(stored))])) hits = hits + 1
        end do
        call check(n >= size(stored), rel // ': no more stored chunks than grid chunks')
        call assert_equal(hits, size(stored), rel // ': every stored chunk is a grid chunk')
    end subroutine chunk_keys

    !> Make one element little-endian, as the index gives fill values.
    subroutine to_little_endian(b, dt)
        integer(int8), intent(inout) :: b(:)  !! one element in native byte order, made little-endian
        type(zarr_dtype), intent(in) :: dt  !! its data type
        call zarr_byteswap(b, dt%component_size())
    end subroutine to_little_endian

    !> The text with spaces replaced, for names in messages.
    pure function replace_spaces(s) result(r)
        character(len=*), intent(in) :: s  !! text
        character(len=:), allocatable :: r
        integer :: i
        r = ''
        do i = 1, len(s)
            if (s(i:i) /= ' ') r = r // s(i:i)
        end do
    end function replace_spaces

    ! ---- invalid documents ---------------------------------------------------

    !> A valid v3 array document with `member` replaced (or added) by `value`;
    !> an empty `value` removes the member.
    function v3_doc(member, value) result(doc)
        character(len=*), intent(in) :: member  !! member to replace or add
        character(len=*), intent(in) :: value  !! its JSON value
        character(len=:), allocatable :: doc
        character(len=*), parameter :: names(9) = [character(len=20) :: 'zarr_format', 'node_type', &
            'shape', 'data_type', 'chunk_grid', 'chunk_key_encoding', 'fill_value', 'codecs', 'attributes']
        character(len=*), parameter :: values(9) = [character(len=100) :: '3', '"array"', '[4, 5]', &
            '"int32"', '{"name": "regular", "configuration": {"chunk_shape": [2, 2]}}', &
            '{"name": "default", "configuration": {"separator": "/"}}', '0', &
            '[{"name": "bytes", "configuration": {"endian": "little"}}]', '{}']
        integer :: i
        logical :: done
        doc = '{'
        done = .false.
        do i = 1, size(names)
            if (trim(names(i)) == member) then
                done = .true.
                if (len(value) == 0) cycle
                doc = doc // '"' // member // '": ' // value // ', '
            else
                doc = doc // '"' // trim(names(i)) // '": ' // trim(values(i)) // ', '
            end if
        end do
        if (.not. done) doc = doc // '"' // member // '": ' // value // ', '
        doc = doc(1:len(doc)-2) // '}'
    end function v3_doc

    !> A changed zarr.json that must be refused with `code`.
    subroutine v3_case(member, value, code, name)
        character(len=*), intent(in) :: member  !! member to replace or add
        character(len=*), intent(in) :: value  !! its JSON value
        integer, intent(in) :: code  !! expected status code
        character(len=*), intent(in) :: name  !! check name
        type(zarr_metadata) :: md
        integer :: stat
        character(len=:), allocatable :: msg
        call zarr_parse_v3(v3_doc(member, value), md, stat, msg)
        call assert_equal(stat, code, 'v3: ' // name)
        if (stat /= code .and. allocated(msg)) write(*, '(4x,a)') msg
    end subroutine v3_case

    !> Invalid v3 documents.
    subroutine test_invalid_v3()
        type(zarr_metadata) :: md
        integer :: stat
        character(len=:), allocatable :: msg

        call v3_case('attributes', '{}', ZARR_OK, 'the base document is valid')
        call zarr_parse_v3('{"zarr_format": 3, "node_type": "array", ', md, stat, msg)
        call assert_equal(stat, ZARR_ERR_METADATA, 'v3: truncated JSON')
        call check(index(msg, 'zarr.json:') == 1, 'v3: JSON errors name the document')
        call zarr_parse_v3('[1, 2]', md, stat)
        call assert_equal(stat, ZARR_ERR_METADATA, 'v3: not an object')

        call v3_case('zarr_format', '2', ZARR_ERR_METADATA, 'zarr_format 2')
        call v3_case('zarr_format', '"3"', ZARR_ERR_METADATA, 'zarr_format as a string')
        call v3_case('node_type', '"dataset"', ZARR_ERR_METADATA, 'unknown node type')
        call v3_case('shape', '', ZARR_ERR_METADATA, 'missing shape')
        call v3_case('shape', '[4, -1]', ZARR_ERR_METADATA, 'negative extent')
        call v3_case('shape', '[4, 5.0]', ZARR_ERR_METADATA, 'real extent')
        call v3_case('shape', '[4]', ZARR_ERR_METADATA, 'rank differs from the chunk shape')
        call v3_case('shape', '[0, 0]', ZARR_OK, 'zero-length dimensions')
        call v3_case('data_type', '"string"', ZARR_ERR_METADATA, 'string data type with a number as fill value')
        call v3_case('data_type', '{"name": "numpy.datetime64"}', ZARR_ERR_METADATA, 'datetime64 without a unit')
        call v3_case('data_type', '{"name": "struct", "configuration": {"fields": []}}', ZARR_ERR_UNSUPPORTED, &
                     'extension data type')
        call v3_case('data_type', '"float128"', ZARR_ERR_UNSUPPORTED, 'unknown data type')
        call v3_case('data_type', '"int128"', ZARR_ERR_UNSUPPORTED, 'unknown data type')
        call v3_case('chunk_grid', '{"name": "regular", "configuration": {"chunk_shape": [2, 0]}}', &
            ZARR_ERR_METADATA, 'zero chunk extent')
        call v3_case('chunk_grid', '{"name": "regular"}', ZARR_ERR_METADATA, 'chunk grid without configuration')
        call v3_case('chunk_grid', '"regular"', ZARR_ERR_METADATA, 'chunk grid as a string')
        call v3_case('chunk_key_encoding', '{"name": "default"}', ZARR_OK, 'separator defaults')
        call v3_case('chunk_key_encoding', '{"name": "default", "configuration": {"separator": "-"}}', &
            ZARR_ERR_METADATA, 'invalid separator')
        call v3_case('chunk_key_encoding', '{"name": "custom"}', ZARR_ERR_UNSUPPORTED, 'unknown key encoding')
        call v3_case('fill_value', 'null', ZARR_ERR_METADATA, 'null fill value')
        call v3_case('fill_value', '', ZARR_ERR_METADATA, 'missing fill value')
        call v3_case('codecs', '[]', ZARR_ERR_METADATA, 'no codecs')
        call v3_case('codecs', '["bytes"]', ZARR_OK, 'codec given by name only')
        call v3_case('codecs', '[{"configuration": {}}]', ZARR_ERR_METADATA, 'codec without a name')
        call v3_case('codecs', '[{"name": "bytes", "configuration": 1}]', ZARR_ERR_METADATA, 'codec configuration not an object')
        call v3_case('storage_transformers', '[]', ZARR_OK, 'empty storage transformers')
        call v3_case('storage_transformers', '[{"name": "x"}]', ZARR_ERR_UNSUPPORTED, 'storage transformers')
        call v3_case('storage_transformers', '"none"', ZARR_ERR_METADATA, 'storage transformers not an array')
        call v3_case('shape', '5', ZARR_ERR_METADATA, 'shape not an array')
        call v3_case('codecs', '{"name": "bytes"}', ZARR_ERR_METADATA, 'codecs not an array')
        call v3_case('node_type', '1', ZARR_ERR_METADATA, 'node_type not a string')
        call v3_case('dimension_names', '["y"]', ZARR_ERR_METADATA, 'too few dimension names')
        call v3_case('dimension_names', '["y", 1]', ZARR_ERR_METADATA, 'dimension name not a string')
        call v3_case('dimension_names', 'null', ZARR_OK, 'null dimension names')
        call v3_case('attributes', '[]', ZARR_ERR_METADATA, 'attributes not an object')
        call v3_case('attributes', '', ZARR_OK, 'attributes are optional')
        call v3_case('extra', '{"must_understand": false}', ZARR_OK, 'ignorable extension')
        call v3_case('extra', '{"must_understand": "false"}', ZARR_ERR_UNSUPPORTED, 'must_understand must be a boolean')
        call v3_case('extra', '1', ZARR_ERR_UNSUPPORTED, 'unknown member')

        call zarr_parse_v3('{"zarr_format": 3, "node_type": "group"}', md, stat)
        call assert_equal(stat, ZARR_OK, 'v3: minimal group')
        call zarr_parse_v3('{"zarr_format": 3, "node_type": "group", "shape": [1]}', md, stat)
        call assert_equal(stat, ZARR_ERR_UNSUPPORTED, 'v3: group with array members')
    end subroutine test_invalid_v3

    !> A .zarray that must be refused with `code`.
    subroutine v2_case(zarray, code, name, attrs)
        character(len=*), intent(in) :: zarray  !! text of .zarray
        integer, intent(in) :: code  !! expected status code
        character(len=*), intent(in) :: name  !! check name
        character(len=*), intent(in), optional :: attrs  !! text of .zattrs, if any
        type(zarr_metadata) :: md
        integer :: stat
        character(len=:), allocatable :: msg
        call zarr_parse_v2(ZARR_NODE_ARRAY, zarray, attrs, md, stat, msg)
        call assert_equal(stat, code, 'v2: ' // name)
        if (stat /= code .and. allocated(msg)) write(*, '(4x,a)') msg
    end subroutine v2_case

    !> A .zarray document with the given dtype and order.
    function v2_doc(dtype, order, extra) result(doc)
        character(len=*), intent(in) :: dtype  !! v2 type string
        character(len=*), intent(in) :: order  !! C or F
        character(len=*), intent(in), optional :: extra  !! more members, as JSON text starting with a comma
        character(len=:), allocatable :: doc
        doc = '{"zarr_format": 2, "shape": [4, 5], "chunks": [2, 2], "dtype": ' // dtype // &
            ', "fill_value": 0, "order": ' // order // ', "compressor": null, "filters": null'
        if (present(extra)) doc = doc // ', ' // extra
        doc = doc // '}'
    end function v2_doc

    !> Invalid v2 documents.
    subroutine test_invalid_v2()
        type(zarr_metadata) :: md
        integer :: stat
        call v2_case(v2_doc('"<i4"', '"C"'), ZARR_OK, 'the base document is valid')
        call v2_case(v2_doc('[["a", "<i4"]]', '"C"'), ZARR_ERR_UNSUPPORTED, 'structured dtype')
        call v2_case(v2_doc('"<U5"', '"C"'), ZARR_ERR_METADATA, 'unicode dtype with a number as fill value')
        call v2_case(v2_doc('"|O"', '"C"'), ZARR_ERR_METADATA, 'object dtype without an object codec')
        call v2_case(v2_doc('"<M8[fortnight]"', '"C"'), ZARR_ERR_UNSUPPORTED, 'unknown time unit')
        call v2_case(v2_doc('"<i4"', '"X"'), ZARR_ERR_METADATA, 'invalid order')
        call v2_case(v2_doc('"<i4"', '"C"', '"dimension_separator": "/"'), ZARR_OK, 'slash separator')
        call v2_case(v2_doc('"<i4"', '"C"', '"dimension_separator": ":"'), ZARR_ERR_METADATA, 'invalid separator')
        call v2_case(v2_doc('"<i4"', '"C"', '"zarr_format": 3'), ZARR_OK, &
            'duplicate keys: json-fortran keeps the first')
        call v2_case(v2_doc('"<i4"', '"C"'), ZARR_ERR_METADATA, '.zattrs not an object', attrs='[]')
        call v2_case('{"zarr_format": 2, "shape": [4], "chunks": [2], "dtype": "<i4", "fill_value": 0, ' // &
            '"order": "C", "filters": null}', ZARR_ERR_METADATA, 'missing compressor')
        call v2_case('{"zarr_format": 2, "shape": [4], "chunks": [2], "dtype": "<i4", "fill_value": 0, ' // &
            '"order": "C", "compressor": {"cname": "lz4"}, "filters": null}', ZARR_ERR_METADATA, 'compressor without id')
        call v2_case('{"zarr_format": 2, "shape": [4], "chunks": [2], "dtype": "<i4", "fill_value": 0, ' // &
            '"order": "C", "compressor": null, "filters": [{"id": "delta", "dtype": "<i4"}]}', ZARR_OK, 'filters')
        call v2_case('[]', ZARR_ERR_METADATA, '.zarray not an object')
        call v2_case('{"zarr_format": 2, "shape": [4], "chunks": [2, 2], "dtype": "<i4", "fill_value": 0, ' // &
            '"order": "C", "compressor": null, "filters": null}', ZARR_ERR_METADATA, 'chunks rank differs')
        call v2_case(v2_doc('"<i4"', '1'), ZARR_ERR_METADATA, 'order not a string')
        call v2_case('{"zarr_format": 2, "shape": [4], "chunks": [2], "dtype": "<i4", "fill_value": 0, ' // &
            '"order": "C", "compressor": "zlib", "filters": null}', ZARR_ERR_METADATA, 'compressor not an object')
        call v2_case('{"zarr_format": 2, "shape": [4], "chunks": [2], "dtype": "<i4", "fill_value": 0, ' // &
            '"order": "C", "compressor": null, "filters": {"id": "delta"}}', ZARR_ERR_METADATA, 'filters not an array')
        call zarr_parse_v2(ZARR_NODE_GROUP, '{"zarr_format": 3}', md=md, stat=stat)
        call assert_equal(stat, ZARR_ERR_METADATA, 'v2: .zgroup with zarr_format 3')
    end subroutine test_invalid_v2

    !> `_ARRAY_DIMENSIONS` becomes the dimension names only if it fits the
    !> array; otherwise it stays an ordinary attribute.
    subroutine test_v2_dimension_names()
        type(zarr_metadata) :: md
        integer :: stat
        character(len=:), allocatable :: why
        call zarr_parse_v2(ZARR_NODE_ARRAY, v2_doc('"<i4"', '"C"'), '{"_ARRAY_DIMENSIONS": ["y", "x"], "a": 1}', &
            md, stat)
        call assert_equal(stat, ZARR_OK, 'v2 dims: parses')
        call check(allocated(md%dimension_names), 'v2 dims: taken as dimension names')
        call check(json_text_equal(md%attributes, '{"a": 1}', why), 'v2 dims: removed from the attributes')
        call zarr_parse_v2(ZARR_NODE_ARRAY, v2_doc('"<i4"', '"C"'), '{"_ARRAY_DIMENSIONS": ["y"]}', md, stat)
        call check(.not. allocated(md%dimension_names), 'v2 dims: wrong length is not taken')
        call check(json_text_equal(md%attributes, '{"_ARRAY_DIMENSIONS": ["y"]}', why), &
            'v2 dims: wrong length stays an attribute')
    end subroutine test_v2_dimension_names

    !> Metadata read in one format can be written in the other.
    subroutine test_conversion()
        type(zarr_metadata) :: md
        integer :: stat
        character(len=:), allocatable :: text, attrs, why
        md%zarr_format = 2
        md%node_type = ZARR_NODE_ARRAY
        md%shape = [10_int64, 20_int64]
        md%chunks = [5_int64, 5_int64]
        call zarr_dtype_from_name('float32', md%dtype, stat)
        md%dtype%endian = ZARR_ENDIAN_BIG
        md%fill_value = transfer(-1.5_real32, [0_int8])
        md%key_encoding = ZARR_KEY_V2
        md%separator = '.'
        allocate(md%dimension_names(2))
        md%dimension_names(1)%name = 'y'
        md%dimension_names(2)%name = 'x'
        call zarr_write_v2(md, text, attrs, stat)
        call assert_equal(stat, ZARR_OK, 'built v2 metadata writes')
        call check(json_text_equal(text, '{"shape": [10, 20], "chunks": [5, 5], "dtype": ">f4", ' // &
            '"fill_value": -1.5, "order": "C", "filters": null, "dimension_separator": ".", ' // &
            '"compressor": null, "zarr_format": 2}', why), 'built .zarray')
        if (len(why) > 0) write(*, '(4x,a)') why
        call check(json_text_equal(attrs, '{"_ARRAY_DIMENSIONS": ["y", "x"]}', why), 'built .zattrs')

        md%zarr_format = 3
        md%dimension_names(2)%name = 'x'
        deallocate(md%dimension_names(1)%name)
        md%codecs = [zarr_codec_spec('bytes', '{"endian": "big"}')]
        call zarr_write_v3(md, text, stat)
        call assert_equal(stat, ZARR_OK, 'built v3 metadata writes')
        call check(json_text_equal(text, '{"shape": [10, 20], "data_type": "float32", ' // &
            '"chunk_grid": {"name": "regular", "configuration": {"chunk_shape": [5, 5]}}, ' // &
            '"chunk_key_encoding": {"name": "v2", "configuration": {"separator": "."}}, ' // &
            '"fill_value": -1.5, "codecs": [{"name": "bytes", "configuration": {"endian": "big"}}], ' // &
            '"attributes": {}, "dimension_names": [null, "x"], "zarr_format": 3, "node_type": "array", ' // &
            '"storage_transformers": []}', why), 'built zarr.json')
        if (len(why) > 0) write(*, '(4x,a)') why

        deallocate(md%fill_value)
        call zarr_write_v3(md, text, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'v3 needs a fill value')
        md%chunks = [5_int64]
        call zarr_write_v2(md, text, attrs, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'rank mismatch is refused')
        md%chunks = [5_int64, 0_int64]
        call zarr_write_v2(md, text, attrs, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'zero chunk extent is refused')
        md%chunks = [5_int64, 5_int64]
        md%dtype = zarr_dtype()
        call zarr_write_v2(md, text, attrs, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'missing data type is refused')
        deallocate(md%shape)
        call zarr_write_v3(md, text, stat)
        call assert_equal(stat, ZARR_ERR_ARGUMENT, 'missing shape is refused')

        ! (no structure constructor: ifx wants every component that has no
        ! initializer of its own given, `dtype` included)
        block
            type(zarr_metadata) :: group
            group%node_type = ZARR_NODE_GROUP
            group%attributes = '{"a": '
            call zarr_write_v3(group, text, stat)
            call assert_equal(stat, ZARR_ERR_METADATA, 'invalid attribute JSON is reported')
        end block
    end subroutine test_conversion

    !> Error messages name what is wrong.
    subroutine test_error_messages()
        integer :: code, other
        logical :: distinct
        distinct = .true.
        do code = ZARR_OK, ZARR_ERR_ARGUMENT
            call check(len(zarr_error_message(code)) > 0, 'message for every code')
            do other = code + 1, ZARR_ERR_ARGUMENT
                if (zarr_error_message(code) == zarr_error_message(other)) distinct = .false.
            end do
        end do
        call check(distinct, 'messages are distinct')
        call assert_equal(zarr_error_message(ZARR_OK), 'success', 'success message')
        call assert_equal(zarr_error_message(-3), 'unknown error', 'unknown code')
    end subroutine test_error_messages

end program test_metadata
