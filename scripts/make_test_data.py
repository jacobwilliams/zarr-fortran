"""Write the Zarr fixtures in test/data with zarr-python, and test/data/index.json.

Usage: python -I scripts/make_test_data.py test/data

Arrays are written as v3 stores under test/data/v3/ and v2 stores under
test/data/v2/. Their values follow a formula of the element's position, so the
Fortran tests compute what to expect instead of storing it. For element i
(0-based, C order over the Zarr shape):

    bool                  (i + 1) is odd, i.e. True, False, True, ...
    complex               (i + 1) - (i + 1)j
    every other type      i + 1, cast to the array's data type

Arrays with "formula": "hash" in the index (unsigned integers only) hold
instead fmix32(i + 1) & 0xFFFFFF (MurmurHash3's finalizer), cast to the
data type: bytes that do not compress, except the high byte of uint32
elements, so that compressors meet both kinds of data.

index.json records, for every node, what zarr-python itself understood from
the metadata (shape, chunks, data type, fill value, attributes, ...) and which
chunk keys exist in the store, so the Fortran tests are driven by it. Values
never equal the fill value except in bool arrays, so every chunk is stored
except all-False bool chunks (zarr-python does not write chunks that equal
the fill value). Arrays with "written" in the index had only that box written
(Zarr order, [start, stop) per dimension); the rest reads as the fill value,
and chunks outside it are not stored. Fixtures
that zarr-fortran must reject carry "expect_error".

Fixtures whose values do not follow the formula (lossy filters, text,
bytes and datetimes) give the values zarr-python reads back instead:
"values_hex" (the whole array, C order, little-endian), or for strings and
bytes of any length "items_hex" (one hex string per element, C order).

The output directories and index.json are deleted and written again, so the
fixtures always match this script exactly (CI checks with `git diff`).
"""

import json
import shutil
import sys
import zipfile
from pathlib import Path

import google_crc32c
import numcodecs
import numpy as np
import zarr
from zarr.codecs import (
    BloscCodec,
    BytesCodec,
    Crc32cCodec,
    GzipCodec,
    ShardingCodec,
    TransposeCodec,
    ZstdCodec,
)
from zarr.codecs import numcodecs as nc3
from zarr.codecs.numcodecs import LZ4 as NumcodecsLZ4
from zarr.codecs.numcodecs import Zlib as NumcodecsZlib
from zarr.dtype import VariableLengthBytes
from zarr.storage import LocalStore, ZipStore

ROOT: Path
INDEX = []

CORE_TYPES = [
    "bool", "int8", "int16", "int32", "int64", "uint8", "uint16", "uint32", "uint64",
    "float16", "float32", "float64", "complex64", "complex128",
]

V2_TYPESTR = {
    "bool": "|b1", "int8": "|i1", "int16": "<i2", "int32": "<i4", "int64": "<i8",
    "uint8": "|u1", "uint16": "<u2", "uint32": "<u4", "uint64": "<u8",
    "float16": "<f2", "float32": "<f4", "float64": "<f8",
    "complex64": "<c8", "complex128": "<c16",
}

METADATA_FILES = {"zarr.json", ".zarray", ".zgroup", ".zattrs", ".zmetadata"}


def fmix32(k):
    """MurmurHash3's 32-bit finalizer, elementwise."""
    h = k.astype(np.uint32)
    h ^= h >> np.uint32(16)
    h *= np.uint32(0x85EBCA6B)
    h ^= h >> np.uint32(13)
    h *= np.uint32(0xC2B2AE35)
    h ^= h >> np.uint32(16)
    return h


def values(shape, dtype, formula=None):
    """The fixture formula (see the module docstring)."""
    dtype = np.dtype(dtype)
    n = int(np.prod(shape, dtype=np.int64))
    k = np.arange(n, dtype=np.int64) + 1
    if formula == "hash":
        assert dtype.kind == "u"
        v = fmix32(k) & np.uint32(0xFFFFFF)
    elif dtype.kind == "b":
        v = (k % 2) == 1
    elif dtype.kind == "c":
        v = k - 1j * k
    else:
        v = k
    return v.astype(dtype).reshape(shape)


def fill_hex(fill, dtype):
    """Fill value as hex of its little-endian bytes, or None for v2's null.
    Strings and bytes of any length: their UTF-8 or raw bytes."""
    if fill is None:
        return None
    if np.dtype(dtype).kind == "T":
        return str(fill).encode("utf-8").hex()
    if np.dtype(dtype).kind == "O":
        return bytes(fill).hex()
    dtype = np.dtype(dtype).newbyteorder("<") if np.dtype(dtype).itemsize > 1 else np.dtype(dtype)
    return np.array([fill], dtype=dtype).tobytes().hex()


def chunk_keys(path):
    keys = [p.relative_to(path).as_posix() for p in path.rglob("*")
            if p.is_file() and p.name not in METADATA_FILES]
    return sorted(keys)


def rel(path):
    return path.relative_to(ROOT).as_posix()


def array(fmt, name, shape, chunks, dtype, *, fill=0, index_extra=None, formula=None, **kwargs):
    """Write one array fixture filled with the formula, and index it."""
    path = ROOT / f"v{fmt}" / f"{name}.zarr"
    a = zarr.create_array(store=LocalStore(path), shape=shape, chunks=chunks, dtype=dtype,
                          fill_value=fill, zarr_format=fmt, **kwargs)
    if a.size > 0:
        a[...] = values(shape, a.dtype, formula)
    if formula:
        index_extra = dict(index_extra or {}, formula=formula)
    add_array_entry(path, a, index_extra)
    return path


def coded(name, shape, chunks, dtype, codecs, *, fill=0, formula=None):
    """A v3 array with the codec list given as it is (zarr.create), for
    codec combinations create_array does not make."""
    path = ROOT / "v3" / f"{name}.zarr"
    a = zarr.create(store=LocalStore(path), shape=shape, chunks=chunks, dtype=dtype, fill_value=fill,
                    zarr_format=3, codecs=codecs)
    a[...] = values(shape, a.dtype, formula)
    add_array_entry(path, a, {"formula": formula} if formula else None)


def partial(fmt, name, shape, chunks, dtype, box, *, fill, **kwargs):
    """An array of which only `box` ((start, stop) per dimension) is written."""
    path = ROOT / f"v{fmt}" / f"{name}.zarr"
    a = zarr.create_array(store=LocalStore(path), shape=shape, chunks=chunks, dtype=dtype,
                          fill_value=fill, zarr_format=fmt, **kwargs)
    sel = tuple(slice(lo, hi) for lo, hi in box)
    a[sel] = values(shape, a.dtype)[sel]
    add_array_entry(path, a, {"written": [list(b) for b in box]})


def add_array_entry(path, a, extra=None):
    meta = a.metadata
    entry = {
        "path": rel(path),
        "zarr_format": meta.zarr_format,
        "node_type": "array",
        "shape": list(a.shape),
        # The chunk grid as the metadata gives it: for a sharded array these are
        # the shards (the inner chunks are in the sharding codec).
        "chunks": list(meta.chunk_grid.chunk_shape if meta.zarr_format == 3 else meta.chunks),
        "data_type": canonical_type(a.dtype),
        "fill_value_hex": fill_hex(meta.fill_value, a.dtype),
        "attributes": dict(a.attrs),
        "chunk_keys": chunk_keys(path),
    }
    if meta.zarr_format == 3:
        entry["dimension_names"] = list(meta.dimension_names) if meta.dimension_names else None
    else:
        entry["typestr"] = json.loads((path / ".zarray").read_text())["dtype"]
        entry["order"] = meta.order
        dims = entry["attributes"].pop("_ARRAY_DIMENSIONS", None)
        entry["dimension_names"] = dims
    if extra:
        entry.update(extra)
    INDEX.append(entry)


def canonical_type(dtype):
    """The data type's name as zarr-fortran gives it (NumPy-style)."""
    dtype = np.dtype(dtype)
    if dtype.kind == "T":
        return "string"
    if dtype.kind == "O":
        return "variable_length_bytes"
    if dtype.kind == "U":
        return f"U{dtype.itemsize // 4}"
    if dtype.kind in "SV":
        return f"{dtype.kind}{dtype.itemsize}"
    if dtype.kind in "Mm":
        unit, count = np.datetime_data(dtype)
        base = "datetime64" if dtype.kind == "M" else "timedelta64"
        return f"{base}[{count if count != 1 else ''}{unit}]"
    return {"b": "bool"}.get(dtype.kind, dtype.newbyteorder("=").name)


def readback(a):
    """What zarr-python reads from the array, for the index."""
    r = np.ascontiguousarray(a[...])
    if r.dtype.kind in "TO":
        return {"items_hex": [(x.encode("utf-8") if isinstance(x, str) else bytes(x)).hex() for x in r.ravel()]}
    if r.dtype.itemsize > 1 and r.dtype.kind not in "SV":
        r = r.astype(r.dtype.newbyteorder("<"))
    return {"values_hex": r.tobytes().hex()}


def given(fmt, name, shape, chunks, dtype, data, *, fill=None, box=None, **kwargs):
    """An array holding `data` (only the box `box` written, if given),
    indexed with the values zarr-python reads back."""
    path = ROOT / f"v{fmt}" / f"{name}.zarr"
    a = zarr.create_array(store=LocalStore(path), shape=shape, chunks=chunks, dtype=dtype,
                          fill_value=fill, zarr_format=fmt, **kwargs)
    data = np.asarray(data, dtype=object if a.dtype.kind in "TO" else a.dtype).reshape(shape)
    sel = tuple(slice(lo, hi) for lo, hi in box) if box else ...
    a[sel] = data[sel]
    add_array_entry(path, a, readback(a))


TEXT = ["", "a", "caf\u00e9", "\U0001f600 x", "tab\there", "ab cd", "zz", "\u00fc\u00df", "7", "end", "q", "longer text"]


def phase5_fixtures(fmt):
    """Phase 5: text, bytes and datetime types; numcodecs filters and checksums."""
    # strings and bytes of any length
    given(fmt, "dtype_string", (3, 4), (2, 3), str, TEXT, fill="", compressors=None)
    given(fmt, "dtype_string_fill", (5,), (2,), str, ["", "x", "y", "", ""], fill="fill", box=((1, 3),),
          compressors=None)
    given(fmt, "dtype_string_zstd", (40,), (16,), str, [f"item {i} " * (i % 4) for i in range(40)], fill="")
    vlen = VariableLengthBytes() if fmt == 2 else "variable_length_bytes"
    given(fmt, "dtype_vlen_bytes", (4,), (3,), vlen, [b"", b"\x00\xff", b"abc", b"\x80"], fill=b"",
          compressors=None)
    # fixed-length text and bytes
    given(fmt, "dtype_U5", (2, 3), (2, 2), "<U5", ["a", "caf\u00e9", "", "\U0001f600", "abcde", "x y"],
          fill="", compressors=None)
    given(fmt, "dtype_U3_fill", (5,), (2,), "<U3", ["", "ab", "c", "", ""], fill="zz", box=((1, 3),),
          compressors=None)
    given(fmt, "dtype_S4", (5,), (2,), "|S4", [b"ab", b"abcd", b"", b"a\x00b", b"x"], fill=b"", compressors=None)
    given(fmt, "dtype_V3", (4,), (3,), "|V3", [b"abc", b"\x00\x01\x02", b"\xff\x00\x00", b"zzz"],
          fill=b"\x00\x00\x00", compressors=None)
    # datetimes
    given(fmt, "dtype_datetime64_10ms", (5,), (2,), "<M8[10ms]",
          np.array([0, 1, -5, 2**40, -2**63], dtype="<i8").view("<M8[10ms]"), fill=None, compressors=None)
    given(fmt, "dtype_timedelta64_D", (4,), (3,), "<m8[D]", np.array([1, -2, 3, 400], dtype="<m8[D]"),
          fill=None, compressors=None)
    if fmt == 2:
        given(2, "dtype_datetime64_s_big_endian", (4,), (3,), ">M8[s]",
              np.array([0, 1, 1700000000, -1], dtype=">M8[s]"), fill=None, compressors=None)
        given(2, "dtype_U4_big_endian", (3,), (2,), ">U4", ["ab", "\u00e9t\u00e9", "xyzw"], fill="",
              compressors=None)
    # numcodecs filters, on data that they change
    x = (np.arange(100, dtype=np.float64) / 7 - 3).reshape(10, 10)
    if fmt == 2:
        f = dict(fixedscaleoffset=numcodecs.FixedScaleOffset(offset=1, scale=0.5, dtype="<f8", astype="|u1"),
                 quantize=numcodecs.Quantize(digits=2, dtype="<f8"),
                 bitround=numcodecs.BitRound(keepbits=5),
                 astype=numcodecs.AsType(encode_dtype="<f4", decode_dtype="<f8"),
                 fso_int=numcodecs.FixedScaleOffset(offset=-3, scale=100, dtype="<f8", astype="<i2"),
                 fso_delta=[numcodecs.FixedScaleOffset(offset=0, scale=10, dtype="<f8", astype="<i2"),
                            numcodecs.Delta(dtype="<i2")])
    else:
        f = dict(fixedscaleoffset=nc3.FixedScaleOffset(offset=1, scale=0.5, dtype="<f8", astype="|u1"),
                 quantize=nc3.Quantize(digits=2, dtype="<f8"),
                 bitround=nc3.BitRound(keepbits=5),
                 astype=nc3.AsType(encode_dtype="<f4", decode_dtype="<f8"),
                 fso_int=nc3.FixedScaleOffset(offset=-3, scale=100, dtype="<f8", astype="<i2"),
                 fso_delta=[nc3.FixedScaleOffset(offset=0, scale=10, dtype="<f8", astype="<i2"),
                            nc3.Delta(dtype="<i2")])
    for name, codec in f.items():
        data = np.abs(x) if name == "fixedscaleoffset" else x
        dtype = "<f4" if name == "bitround" else "<f8"
        given(fmt, f"codec_{name}", (10, 10), (4, 4), dtype, data, fill=0,
              filters=codec if isinstance(codec, list) else [codec], compressors=None)
    given(fmt, "codec_quantize_blosc", (10, 10), (4, 4), "<f4", x,
          fill=0, filters=[(numcodecs.Quantize if fmt == 2 else nc3.Quantize)(digits=1, dtype="<f4")],
          compressors=numcodecs.Blosc(cname="lz4", clevel=5, shuffle=1) if fmt == 2
          else BloscCodec(cname="lz4", clevel=5, shuffle="shuffle"))
    packbits = numcodecs.PackBits() if fmt == 2 else nc3.PackBits()
    array(fmt, "codec_packbits", (13, 3), (10, 2), "bool", filters=[packbits], compressors=None)
    if fmt == 3:
        array(3, "codec_numcodecs_delta", (10, 10), (4, 4), "int32", filters=[nc3.Delta(dtype="<i4")],
              compressors=None)
    # bytes→bytes: shuffle and checksums
    m = numcodecs if fmt == 2 else nc3
    for name, codec in [("shuffle", m.Shuffle(elementsize=4)), ("crc32", m.CRC32()), ("adler32", m.Adler32()),
                        ("fletcher32", m.Fletcher32()), ("crc32_end", m.CRC32(location="end"))]:
        array(fmt, f"codec_{name}", (10, 10), (4, 4), "<i4" if fmt == 2 else "int32", compressors=codec)
    array(fmt, "codec_shuffle_zlib", (10, 10), (4, 4), "<u2" if fmt == 2 else "uint16",
          filters=[numcodecs.Shuffle(elementsize=2)] if fmt == 2 else None,
          compressors=numcodecs.Zlib(level=1) if fmt == 2 else [nc3.Shuffle(elementsize=2), NumcodecsZlib(level=1)])


def group(fmt, name, attributes=None):
    path = ROOT / f"v{fmt}" / f"{name}.zarr"
    g = zarr.open_group(LocalStore(path), mode="w", zarr_format=fmt, attributes=attributes or {})
    return g, path


def add_group_entry(path, g, members):
    INDEX.append({
        "path": rel(path),
        "zarr_format": g.metadata.zarr_format,
        "node_type": "group",
        "attributes": dict(g.attrs),
        "members": sorted(members),
    })


def edit_json(path, change):
    data = json.loads(path.read_text())
    change(data)
    path.write_text(json.dumps(data, indent=2))


def metadata_only(fmt, name, shape, chunks, dtype, change, expect=None):
    """An uncompressed array whose zarr.json is then edited by `change`."""
    path = array(fmt, name, shape, chunks, dtype, compressors=None)
    edit_json(path / "zarr.json", change)
    if expect is not None:
        INDEX[-1].update(expect)


def v3_fixtures():
    # The Phase 0 fixture: edge chunks in both dimensions.
    array(3, "int32_uncompressed", (5, 7), (2, 3), "int32", compressors=None)

    for t in CORE_TYPES:
        if t != "int32":
            array(3, f"dtype_{t}", (4, 5), (3, 2), t, compressors=None)

    array(3, "big_endian", (6,), (4,), "int32", compressors=None, serializer=BytesCodec(endian="big"))

    # Fill values in their different JSON forms.
    array(3, "fill_nan", (3, 4), (2, 2), "float32", fill=float("nan"), compressors=None)
    array(3, "fill_inf", (3, 4), (2, 2), "float64", fill=float("inf"), compressors=None)
    array(3, "fill_neg_inf", (3, 4), (2, 2), "float16", fill=float("-inf"), compressors=None)
    array(3, "fill_neg_zero", (3, 4), (2, 2), "float64", fill=-0.0, compressors=None)
    array(3, "fill_tenth", (3, 4), (2, 2), "float64", fill=0.1, compressors=None)
    array(3, "fill_complex", (3, 4), (2, 2), "complex64", fill=1.5 - 2j, compressors=None)
    array(3, "fill_bool_true", (3, 4), (2, 2), "bool", fill=True, compressors=None)
    array(3, "fill_int64_min", (3, 4), (2, 2), "int64", fill=-2**63, compressors=None)
    array(3, "fill_int8_min", (3, 4), (2, 2), "int8", fill=-128, compressors=None)
    array(3, "fill_uint64_large", (3, 4), (2, 2), "uint64", fill=2**63 - 1, compressors=None)
    array(3, "fill_uint64_max", (3, 4), (2, 2), "uint64", fill=2**64 - 1, compressors=None,
          index_extra={"expect_error": "unsupported"})
    metadata_only(3, "fill_hex_nan", (3, 4), (2, 2), "float32",
                  lambda m: m.update(fill_value="0x7fc00001"),
                  {"fill_value_hex": "0100c07f"})

    # Geometry.
    array(3, "zero_d", (), (), "float64", compressors=None)
    array(3, "zero_length", (0, 3), (2, 2), "int16", compressors=None)
    array(3, "single_element_chunks", (2, 3), (1, 1), "uint8", compressors=None)
    array(3, "rank3", (3, 4, 5), (2, 3, 2), "float32", compressors=None)
    partial(3, "partial_write", (5, 7), (2, 3), "int32", ((1, 3), (2, 5)), fill=42, compressors=None)

    # Names and attributes.
    array(3, "dimension_names", (2, 3), (2, 2), "int16", compressors=None, dimension_names=["y", None])
    array(3, "attributes", (2, 3), (2, 2), "int16", compressors=None, dimension_names=["y", "x"],
          attributes={"title": "fixture", "n": 3, "list": [1, 2.5, "x"],
                      "nested": {"a": None, "b": True}, "big": 2**62})

    # Chunk key encodings.
    array(3, "key_default_dot", (3, 4), (2, 2), "int16", compressors=None,
          chunk_key_encoding={"name": "default", "separator": "."})
    array(3, "key_v2_dot", (3, 4), (2, 2), "int16", compressors=None,
          chunk_key_encoding={"name": "v2", "separator": "."})
    array(3, "key_v2_slash", (3, 4), (2, 2), "int16", compressors=None,
          chunk_key_encoding={"name": "v2", "separator": "/"})
    array(3, "key_v2_zero_d", (), (), "int16", compressors=None,
          chunk_key_encoding={"name": "v2", "separator": "."})

    # Codecs.
    array(3, "codec_zstd", (10, 10), (4, 4), "float64")  # zarr-python's default
    array(3, "codec_gzip", (10, 10), (4, 4), "int32", compressors=GzipCodec(level=5))
    array(3, "codec_blosc_lz4", (10, 10), (4, 4), "float32",
          compressors=BloscCodec(cname="lz4", clevel=5, shuffle="shuffle"))
    array(3, "codec_blosc_zstd_bitshuffle", (10, 10), (4, 4), "int16",
          compressors=BloscCodec(cname="zstd", clevel=3, shuffle="bitshuffle"))
    array(3, "codec_crc32c", (10, 10), (4, 4), "int32", compressors=[ZstdCodec(level=1), Crc32cCodec()])
    array(3, "codec_transpose", (6, 5), (4, 3), "int32", filters=[TransposeCodec(order=(1, 0))],
          compressors=None)
    array(3, "sharding", (8, 8), (2, 2), "int32", shards=(4, 4))
    codec_matrix_v3()
    sharding_matrix()

    # Extension fields: ignored when must_understand is false, rejected otherwise.
    metadata_only(3, "ext_must_understand_false", (2, 2), (2, 2), "int16",
                  lambda m: m.update(my_extension={"must_understand": False, "value": [1, 2]}))
    metadata_only(3, "ext_unknown", (2, 2), (2, 2), "int16",
                  lambda m: m.update(my_extension={"value": 1}),
                  {"expect_error": "unsupported"})
    metadata_only(3, "ext_must_understand_true", (2, 2), (2, 2), "int16",
                  lambda m: m.update(my_extension={"must_understand": True}),
                  {"expect_error": "unsupported"})
    metadata_only(3, "ext_irregular_grid", (2, 2), (2, 2), "int16",
                  lambda m: m.update(chunk_grid={"name": "rectilinear", "configuration": {}}),
                  {"expect_error": "unsupported"})

    # A hierarchy.
    g, path = group(3, "group", {"title": "root", "version": 1})
    a = g.create_array("a", shape=(4,), chunks=(2,), dtype="int32", fill_value=0, compressors=None)
    a[...] = values(a.shape, a.dtype)
    sub = g.create_group("sub", attributes={"level": 2})
    b = sub.create_array("b", shape=(2, 2), chunks=(2, 2), dtype="float32", fill_value=0,
                         compressors=None, dimension_names=["y", "x"])
    b[...] = values(b.shape, b.dtype)
    add_group_entry(path, g, ["a", "sub"])
    add_array_entry(path / "a", a)
    add_group_entry(path / "sub", sub, ["b"])
    add_array_entry(path / "sub" / "b", b)
    consolidated(3)
    phase5_fixtures(3)


def consolidated(fmt):
    """A hierarchy with consolidated metadata, as zarr.consolidate_metadata
    writes it (v2 `.zmetadata`, v3 `consolidated_metadata` in the root
    `zarr.json`)."""
    t = "int32" if fmt == 3 else "<i4"
    g, path = group(fmt, "consolidated", {"title": "consolidated"})
    a = g.create_array("a", shape=(5,), chunks=(2,), dtype=t, fill_value=0, compressors=None)
    a[...] = values(a.shape, a.dtype)
    sub = g.create_group("sub", attributes={"level": 2})
    b = sub.create_array("b", shape=(3, 2), chunks=(2, 2), dtype="float32" if fmt == 3 else "<f4",
                         fill_value=0, compressors=None)
    b[...] = values(b.shape, b.dtype)
    empty = sub.create_group("empty")
    zarr.consolidate_metadata(LocalStore(path))
    g = zarr.open_group(LocalStore(path), mode="r")
    add_group_entry(path, g, ["a", "sub"])
    INDEX[-1]["consolidated"] = sorted(dict(g.members(max_depth=None)))
    add_array_entry(path / "a", a)
    add_group_entry(path / "sub", sub, ["b", "empty"])
    add_array_entry(path / "sub" / "b", b)
    add_group_entry(path / "sub" / "empty", empty, [])


def v2_fixtures():
    for t in CORE_TYPES:
        array(2, f"dtype_{t}", (4, 5), (3, 2), V2_TYPESTR[t], compressors=None)

    array(2, "big_endian", (6,), (4,), ">f8", compressors=None)
    array(2, "order_f", (3, 4), (2, 3), "<i4", order="F", compressors=None)
    array(2, "order_f_big_endian", (3, 4), (2, 2), ">i2", fill=-1, order="F", compressors=None)

    array(2, "fill_nan", (3, 4), (2, 2), "<f4", fill=float("nan"), compressors=None)
    array(2, "fill_neg_inf", (3, 4), (2, 2), "<f8", fill=float("-inf"), compressors=None)
    array(2, "fill_null", (3, 4), (2, 2), "<i4", fill=None, compressors=None)
    array(2, "fill_complex", (3, 4), (2, 2), "<c16", fill=1.5 - 2j, compressors=None)
    array(2, "fill_tenth", (3, 4), (2, 2), "<f8", fill=0.1, compressors=None)

    array(2, "zero_d", (), (), "<f8", compressors=None)
    array(2, "rank4_order_f", (2, 3, 4, 5), (1, 2, 3, 2), "<i2", order="F", compressors=None)
    partial(2, "partial_write", (5, 7), (2, 3), "<i4", ((1, 3), (2, 5)), fill=42, compressors=None)
    array(2, "zero_length", (0, 3), (2, 2), "<i2", compressors=None)
    array(2, "dimension_separator_slash", (3, 4), (2, 2), "<i2", compressors=None,
          chunk_key_encoding={"name": "v2", "separator": "/"})
    array(2, "attributes", (2, 3), (2, 2), "<i2", compressors=None,
          attributes={"_ARRAY_DIMENSIONS": ["y", "x"], "title": "fixture", "list": [1, 2.5, "x"]})

    array(2, "codec_default", (10, 10), (4, 4), "<f4")  # zarr-python 3's default for v2: zstd
    # zarr-python 2's default.
    array(2, "codec_blosc_lz4", (10, 10), (4, 4), "<f4",
          compressors=numcodecs.Blosc(cname="lz4", clevel=5, shuffle=numcodecs.Blosc.SHUFFLE))
    array(2, "codec_zlib", (10, 10), (4, 4), "<i4", compressors=numcodecs.Zlib(level=5))
    array(2, "codec_gzip", (10, 10), (4, 4), "<i4", compressors=numcodecs.GZip(level=5))
    array(2, "codec_zstd", (10, 10), (4, 4), "<f8", compressors=numcodecs.Zstd(level=3))
    array(2, "codec_delta_filter", (10, 10), (4, 4), "<i4",
          filters=[numcodecs.Delta(dtype="<i4")], compressors=numcodecs.Zlib(level=1))
    codec_matrix_v2()

    g, path = group(2, "group", {"title": "root"})
    a = g.create_array("a", shape=(4,), chunks=(2,), dtype="<i4", fill_value=0, compressors=None)
    a[...] = values(a.shape, a.dtype)
    sub = g.create_group("sub", attributes={"level": 2})
    b = sub.create_array("b", shape=(2, 2), chunks=(2, 2), dtype="<f4", fill_value=0,
                         compressors=None, attributes={"_ARRAY_DIMENSIONS": ["y", "x"]})
    b[...] = values(b.shape, b.dtype)
    add_group_entry(path, g, ["a", "sub"])
    add_array_entry(path / "a", a)
    add_group_entry(path / "sub", sub, ["b"])
    add_array_entry(path / "sub" / "b", b)
    consolidated(2)
    phase5_fixtures(2)


# Blosc's inner compressors and shuffles, with the data types they run over.
BLOSC_CNAMES = ["blosclz", "lz4", "lz4hc", "zlib", "zstd"]
BLOSC_SHUFFLES = ["noshuffle", "shuffle", "bitshuffle"]
MATRIX_TYPES = ["uint16", "int32", "float64", "uint8", "complex64"]


def codec_matrix_v3():
    """Every Blosc compressor and shuffle, and the corners of the frame format
    and of the other codecs."""
    for i, cname in enumerate(BLOSC_CNAMES):
        for j, shuffle in enumerate(BLOSC_SHUFFLES):
            t = MATRIX_TYPES[(i + j) % len(MATRIX_TYPES)]
            array(3, f"codec_blosc_{shuffle}_{cname}", (40, 30), (16, 16), t,
                  compressors=BloscCodec(cname=cname, clevel=5, shuffle=shuffle))
    # Small forced blocks: several blocks, split and not, a leftover block,
    # and bit shuffle of a block whose element count is not a multiple of 8.
    for cname in ("lz4", "blosclz", "zstd"):
        array(3, f"codec_blosc_{cname}_blocks", (31, 33), (15, 17), "int16",
              compressors=BloscCodec(cname=cname, clevel=9, shuffle="bitshuffle", blocksize=256))
    array(3, "codec_blosc_shuffle_blocks", (31, 33), (15, 17), "int32",
          compressors=BloscCodec(cname="lz4", clevel=3, shuffle="shuffle", blocksize=512))
    # Stored as it is: clevel 0, and chunks under 128 bytes.
    array(3, "codec_blosc_clevel0", (20, 20), (8, 8), "float32",
          compressors=BloscCodec(cname="lz4", clevel=0, shuffle="shuffle"))
    array(3, "codec_blosc_tiny", (7, 5), (3, 2), "int64",
          compressors=BloscCodec(cname="zstd", clevel=5, shuffle="shuffle"))
    # Data that partly does not compress: splits stored as they are.
    array(3, "codec_blosc_hash", (64, 64), (32, 32), "uint32", formula="hash",
          compressors=BloscCodec(cname="lz4", clevel=5, shuffle="shuffle"))
    array(3, "codec_blosc_hash_noshuffle", (64, 64), (32, 32), "uint32", formula="hash",
          compressors=BloscCodec(cname="blosclz", clevel=5, shuffle="noshuffle"))
    # Zstandard: checksums, several blocks per frame, data that does not compress.
    array(3, "codec_zstd_checksum", (10, 10), (4, 4), "int32", compressors=ZstdCodec(level=5, checksum=True))
    array(3, "codec_zstd_large", (128, 160), (128, 160), "float64", compressors=ZstdCodec(level=3))
    array(3, "codec_zstd_hash", (256, 256), (256, 256), "uint32", formula="hash",
          compressors=ZstdCodec(level=1))
    # gzip: stored blocks (level 0) and the highest level.
    array(3, "codec_gzip_level0", (10, 10), (4, 4), "uint16", compressors=GzipCodec(level=0))
    array(3, "codec_gzip_level9", (30, 30), (16, 16), "float32", compressors=GzipCodec(level=9))
    array(3, "codec_crc32c_gzip", (10, 10), (4, 4), "uint8", compressors=[GzipCodec(level=1), Crc32cCodec()])
    array(3, "codec_transpose_rank3", (5, 6, 7), (2, 3, 4), "int16", filters=[TransposeCodec(order=(2, 0, 1))],
          compressors=BloscCodec(cname="lz4", clevel=5, shuffle="shuffle"))
    # numcodecs codecs under their v3 names.
    array(3, "codec_numcodecs_zlib", (10, 10), (4, 4), "int32", compressors=NumcodecsZlib(level=5))
    array(3, "codec_numcodecs_lz4", (10, 10), (4, 4), "float64", compressors=NumcodecsLZ4())


def sharding_matrix():
    """Shards: the index at either end, with and without its checksum,
    shards and inner chunks cut by the edge of the array, inner chunks and
    shards that are not stored, codecs inside and around the sharding codec,
    and sharding inside sharding. Fixtures whose name has no compressor in it
    are uncompressed, so copies written by the library must match them byte
    for byte (inner chunks in Morton order)."""
    array(3, "shard_uncompressed", (8, 12), (2, 3), "int32", shards=(4, 6), compressors=None)
    array(3, "shard_start", (8, 12), (2, 3), "uint16", compressors=None,
          shards={"shape": (4, 6), "index_location": "start"})
    # Shards at the edge, inner chunks partly and wholly outside the array.
    array(3, "shard_edges", (11, 9), (2, 3), "float32", shards=(4, 6), compressors=None)
    array(3, "shard_rank3", (5, 6, 7), (2, 3, 2), "int16", shards=(4, 3, 4), compressors=None)
    array(3, "shard_one_inner", (6, 6), (3, 3), "float64", shards=(3, 3), compressors=None)
    array(3, "shard_many_inner", (16, 16), (1, 2), "uint8", shards=(16, 16), compressors=None)
    array(3, "shard_bool", (12, 10), (2, 2), "bool", shards=(4, 10), compressors=None)
    partial(3, "shard_partial", (12, 12), (2, 2), "int32", ((1, 6), (3, 9)), fill=7,
            shards=(4, 4), compressors=None)
    # Compressed inner chunks.
    array(3, "shard_zstd", (20, 20), (4, 4), "float64", shards=(8, 8))
    array(3, "shard_gzip_transpose", (9, 10, 11), (3, 2, 4), "uint16", shards=(6, 4, 8),
          filters=[TransposeCodec(order=(2, 0, 1))], compressors=GzipCodec(level=5))
    array(3, "shard_blosc_hash", (64, 64), (16, 16), "uint32", formula="hash", shards=(32, 64),
          compressors=BloscCodec(cname="lz4", clevel=5, shuffle="shuffle"))
    # Index codecs: without checksum, big-endian.
    coded("shard_index_plain", (8, 8), (4, 4), "int32",
          [ShardingCodec(chunk_shape=(2, 2), codecs=[BytesCodec()], index_codecs=[BytesCodec()])])
    coded("shard_index_big_endian_start", (8, 8), (4, 8), "int64",
          [ShardingCodec(chunk_shape=(2, 4), codecs=[BytesCodec(endian="big")],
                         index_codecs=[BytesCodec(endian="big"), Crc32cCodec()], index_location="start")])
    # Codecs around the sharding codec, and sharding inside sharding: whole
    # shards at a time.
    coded("shard_transpose_outside", (8, 6), (4, 6), "int32",
          [TransposeCodec(order=(1, 0)), ShardingCodec(chunk_shape=(2, 2), codecs=[BytesCodec()])])
    coded("shard_crc32c_outside", (8, 8), (4, 4), "int32",
          [ShardingCodec(chunk_shape=(2, 2), codecs=[BytesCodec()]), Crc32cCodec()])
    coded("shard_nested", (16, 16), (8, 8), "uint16",
          [ShardingCodec(chunk_shape=(4, 4),
                         codecs=[ShardingCodec(chunk_shape=(2, 2), codecs=[BytesCodec()])])])


def codec_matrix_v2():
    """Blosc as numcodecs writes it (shuffle as a number, -1 automatic), the
    other numcodecs compressors and filters, and order F with compression."""
    for i, cname in enumerate(BLOSC_CNAMES):
        for shuffle in (0, 1, 2):
            t = MATRIX_TYPES[(i + shuffle) % len(MATRIX_TYPES)]
            array(2, f"codec_blosc_{shuffle}_{cname}", (40, 30), (16, 16), t,
                  compressors=numcodecs.Blosc(cname=cname, clevel=5, shuffle=shuffle))
    array(2, "codec_blosc_autoshuffle", (40, 30), (16, 16), "|u1",
          compressors=numcodecs.Blosc(cname="lz4", clevel=5, shuffle=numcodecs.Blosc.AUTOSHUFFLE))
    array(2, "codec_blosc_blocks", (31, 33), (15, 17), "<i2",
          compressors=numcodecs.Blosc(cname="lz4", clevel=9, shuffle=2, blocksize=256))
    array(2, "codec_blosc_hash", (64, 64), (32, 32), "<u4", formula="hash",
          compressors=numcodecs.Blosc(cname="zstd", clevel=1, shuffle=1))
    array(2, "codec_lz4", (10, 10), (4, 4), "<i4", compressors=numcodecs.LZ4())
    array(2, "codec_lz4_hash", (64, 64), (64, 64), "<u2", formula="hash", compressors=numcodecs.LZ4(acceleration=4))
    array(2, "codec_zstd_checksum", (10, 10), (4, 4), "<i8", compressors=numcodecs.Zstd(level=2, checksum=True))
    array(2, "codec_delta_float", (10, 10), (4, 4), "<f8",
          filters=[numcodecs.Delta(dtype="<f8")], compressors=numcodecs.Zstd(level=1))
    array(2, "codec_delta_big_endian", (10, 10), (4, 4), ">i2",
          filters=[numcodecs.Delta(dtype=">i2")], compressors=numcodecs.GZip(level=1))
    array(2, "codec_delta_uncompressed", (10, 10), (4, 4), "|u1", filters=[numcodecs.Delta(dtype="|u1")],
          compressors=None)
    array(2, "codec_order_f_blosc", (6, 7, 8), (4, 3, 5), "<f4", order="F",
          compressors=numcodecs.Blosc(cname="lz4", clevel=5, shuffle=1))


def zip_fixtures():
    """Stores in ZIP archives, as zarr-python's ZipStore writes them
    (test/data/zip/v2.zip and v3.zip, not in the index): a group with
    attributes, an array `a` (int32, Zarr shape (7, 5), chunks (3, 2), the
    formula, zstd) and an array `sub/b` (float64, (4, 6), chunks (2, 2);
    sharded in v3 with shards (2, 6)). Entry times are set to 1980-01-01 so
    the archives are reproducible."""
    (ROOT / "zip").mkdir()
    for fmt in (2, 3):
        path = ROOT / "zip" / f"v{fmt}.zip"
        store = ZipStore(path, mode="w")
        g = zarr.open_group(store, mode="w", zarr_format=fmt, attributes={"title": "zip"})
        a = g.create_array("a", shape=(7, 5), chunks=(3, 2), dtype="int32", fill_value=0,
                           compressors=ZstdCodec(level=1) if fmt == 3 else numcodecs.Zstd(level=1))
        a[...] = values(a.shape, a.dtype)
        extra = {"shards": (2, 6)} if fmt == 3 else {}
        b = g.create_array("sub/b", shape=(4, 6), chunks=(2, 2), dtype="float64", fill_value=0,
                           compressors=None, **extra)
        b[...] = values(b.shape, b.dtype)
        store.close()
        with zipfile.ZipFile(path) as z:
            entries = [(i, z.read(i)) for i in z.infolist()]
        with zipfile.ZipFile(path, "w") as z:
            for info, data in sorted(entries, key=lambda e: e[0].filename):
                fixed = zipfile.ZipInfo(info.filename, date_time=(1980, 1, 1, 0, 0, 0))
                fixed.compress_type = info.compress_type
                fixed.external_attr = info.external_attr
                z.writestr(fixed, data)


def zero_gzip_mtime():
    """gzip headers carry the time of writing (MTIME, bytes 4-7); set it to 0
    ("not available", still valid gzip) so the fixtures are reproducible.
    Chunks with a crc32c after the gzip member get their checksum again."""
    for path in ROOT.rglob("*"):
        if path.is_file() and path.name not in METADATA_FILES:
            data = bytearray(path.read_bytes())
            if data[:3] == b"\x1f\x8b\x08":
                data[4:8] = bytes(4)
                if "crc32c" in path.as_posix():
                    data[-4:] = google_crc32c.value(bytes(data[:-4])).to_bytes(4, "little")
                path.write_bytes(bytes(data))
    zero_gzip_mtime_in_shards()


def zero_gzip_mtime_in_shards():
    """The same for gzip inner chunks inside shards, found through the shard
    index. The index (and its checksum) does not change."""
    for meta in (ROOT / "v3").rglob("zarr.json"):
        md = json.loads(meta.read_text())
        codecs = md.get("codecs") or []
        if not codecs or codecs[0]["name"] != "sharding_indexed":
            continue
        config = codecs[0]["configuration"]
        if not any(c["name"] == "gzip" for c in config["codecs"]):
            continue
        index_codecs = [c["name"] for c in config["index_codecs"]]
        assert index_codecs[0] == "bytes" and set(index_codecs) <= {"bytes", "crc32c"}
        assert config["index_codecs"][0].get("configuration", {}).get("endian", "little") == "little"
        shard = md["chunk_grid"]["configuration"]["chunk_shape"]
        n = int(np.prod([s // c for s, c in zip(shard, config["chunk_shape"])]))
        size = 16 * n + (4 if "crc32c" in index_codecs else 0)
        for path in (meta.parent / "c").rglob("*"):
            if not path.is_file():
                continue
            data = bytearray(path.read_bytes())
            raw = data[:size] if config.get("index_location", "end") == "start" else data[-size:]
            index = np.frombuffer(bytes(raw[:16 * n]), dtype="<u8").reshape(n, 2)
            for offset, nbytes in index:
                if offset == np.iinfo(np.uint64).max:
                    continue
                if data[offset:offset + 3] == b"\x1f\x8b\x08":
                    data[offset + 4:offset + 8] = bytes(4)
            path.write_bytes(bytes(data))


def main():
    global ROOT
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    ROOT = Path(sys.argv[1])
    for version in ("v2", "v3", "zip"):
        shutil.rmtree(ROOT / version, ignore_errors=True)
    v3_fixtures()
    v2_fixtures()
    zero_gzip_mtime()
    zip_fixtures()
    INDEX.sort(key=lambda e: e["path"])
    (ROOT / "index.json").write_text(json.dumps({
        "generator": f"zarr-python {zarr.__version__}, numcodecs {numcodecs.__version__}",
        "nodes": INDEX,
    }, indent=2) + "\n")
    print(f"wrote {len(INDEX)} nodes with zarr-python {zarr.__version__} into {ROOT}")


if __name__ == "__main__":
    main()
