"""Check with zarr-python the stores that example/interop_write.f90 wrote.

Usage: python -I scripts/interop.py build/interop

Checks v2.zarr and v3.zarr (with the sharded arrays of v3 and the
consolidated metadata of both), and the ZIP stores v2.zip and v3.zip.

Exits with status 1 if anything differs from what the Fortran program
meant to write (values, data types, shapes, chunks, fill values,
attributes, dimension names, hierarchy).
"""
import sys
import zipfile
from pathlib import Path

import numpy as np
import zarr

FAILURES = []
CHECKS = 0

TYPES = ["int8", "uint8", "int16", "uint16", "int32", "uint32", "int64", "uint64",
         "float32", "float64", "complex64", "complex128", "bool"]


def check(cond, what):
    global CHECKS
    CHECKS += 1
    if not cond:
        FAILURES.append(what)
        print("FAIL:", what)


def values(shape, dtype):
    """The fixture formula of scripts/make_test_data.py."""
    dtype = np.dtype(dtype)
    n = int(np.prod(shape, dtype=np.int64))
    k = np.arange(n, dtype=np.int64) + 1
    if dtype.kind == "b":
        v = (k % 2) == 1
    elif dtype.kind == "c":
        v = k - 1j * k
    else:
        v = k
    return v.astype(dtype).reshape(shape)


def dim_names(a):
    if a.metadata.zarr_format == 3:
        return list(a.metadata.dimension_names) if a.metadata.dimension_names else None
    return a.attrs.get("_ARRAY_DIMENSIONS")


def check_store(path, fmt):
    tag = f"v{fmt}"
    root = zarr.open_group(str(path), mode="r", use_consolidated=False)
    check(root.metadata.zarr_format == fmt, f"{tag}: format")
    attrs = dict(root.attrs)
    check(attrs == {"title": "interop", "version": 3, "scale": 0.5, "flags": [1, 2, 3], "ok": True,
                    "nested": {"a": [1, None], "b": "x"}}, f"{tag}: group attributes {attrs}")
    members = sorted(k for k, _ in root.members())
    check(members == sorted(TYPES + ["rank3", "scalar", "empty", "partial", "nested", "codecs", "types", "filters"]
                            + (["sharded"] if fmt == 3 else [])),
          f"{tag}: members {members}")

    for t in TYPES:
        a = root[t]
        check(a.dtype == np.dtype(t), f"{tag}/{t}: dtype {a.dtype}")
        check(a.shape == (4, 5), f"{tag}/{t}: shape {a.shape}")
        check(a.chunks == (3, 2), f"{tag}/{t}: chunks {a.chunks}")
        check(dim_names(a) == ["y", "x"], f"{tag}/{t}: dimension names {dim_names(a)}")
        want_fill = False if t == "bool" else 0
        check(a.fill_value == want_fill, f"{tag}/{t}: fill value {a.fill_value}")
        check(np.array_equal(a[...], values((4, 5), t)), f"{tag}/{t}: values")
    check(dict(root["bool"].attrs).get("units") == "K", f"{tag}/bool: array attribute")

    a = root["rank3"]
    check(a.shape == (2, 3, 4) and a.chunks == (1, 2, 3), f"{tag}/rank3: shape and chunks")
    check(dim_names(a) == ["z", "y", "x"], f"{tag}/rank3: dimension names")
    check(np.array_equal(a[...], values((2, 3, 4), "float64")), f"{tag}/rank3: values")

    a = root["scalar"]
    check(a.shape == () and a[()] == 1.0, f"{tag}/scalar: 0-d value")

    a = root["empty"]
    check(a.shape == (3, 0) and a[...].size == 0, f"{tag}/empty: shape {a.shape}")

    a = root["partial"]
    want = np.full((5, 7), 42, dtype="int32")
    full = values((5, 7), "int32")
    want[1:3, 2:5] = full[1:3, 2:5]
    check(a.fill_value == 42, f"{tag}/partial: fill value")
    check(np.array_equal(a[...], want), f"{tag}/partial: values")
    chunk_files = [f for f in (path / "partial").rglob("*")
                   if f.is_file() and f.name not in ("zarr.json", ".zarray", ".zattrs")]
    check(len(chunk_files) == 4, f"{tag}/partial: only the 4 chunks written are stored")

    sub = root["nested/deep"]
    check(dict(sub.attrs) == {"level": 2}, f"{tag}/nested/deep: attributes")
    a = sub["array"]
    check(a.fill_value == -1 and list(a[...]) == [1, 2, 3], f"{tag}/nested/deep/array: values")
    check(isinstance(root["nested"], zarr.Group), f"{tag}/nested: an intermediate group")

    # Default codecs: zstd, as zarr-python's.
    check(compressor_names(root["int32"]) == ["zstd"], f"{tag}/int32: default compressor")
    check_codecs(root["codecs"], tag, fmt)
    check_types(root["types"], tag)
    check_filters(root["filters"], path / "filters", tag, fmt)
    if fmt == 3:
        check_sharded(root["sharded"], path / "sharded", tag)
    check_consolidated(str(path), root, tag, fmt)


def check_sharded(g, path, tag):
    """The `sharded` group: shards, inner chunks, index location, values."""
    names = sorted(k for k, _ in g.members())
    check(names == ["blosc", "crc32c", "plain", "sparse", "start", "transpose", "zstd"],
          f"{tag}/sharded: members {names}")
    for name in names:
        a = g[name]
        what = f"{tag}/sharded/{name}"
        check(a.shape == (5, 11, 13) and a.shards == (3, 8, 12) and a.chunks == (3, 4, 6),
              f"{what}: shape {a.shape}, shards {a.shards}, inner chunks {a.chunks}")
        location = a.metadata.codecs[0].index_location
        location = getattr(location, "value", location)    # an enum, or a str
        check(location == ("start" if name == "start" else "end"), f"{what}: index at the {location}")
        if name == "sparse":
            continue
        want = a.attrs["codec"]
        got = compressor_names(a)
        check(want in got if want != "none" else got == [], f"{what}: compressor {got}, expected {want}")
        check(np.array_equal(a[...], values((5, 11, 13), a.dtype)), f"{what}: values")

    a = g["sparse"]
    want = np.full((5, 11, 13), 7, dtype="int32")
    want[3:5, 2:5, 8:12] = np.arange(1, 25, dtype="int32").reshape(2, 3, 4)
    check(a.fill_value == 7 and np.array_equal(a[...], want), f"{tag}/sharded/sparse: values")
    shards = sorted(str(p.relative_to(path / "sparse")) for p in (path / "sparse" / "c").rglob("*") if p.is_file())
    check(shards == ["c/1/0/0"], f"{tag}/sharded/sparse: only the shard written is stored: {shards}")
    if shards == ["c/1/0/0"]:
        data = (path / "sparse" / "c" / "1" / "0" / "0").read_bytes()
        index = np.frombuffer(data[-4 - 4 * 16:-4], dtype="<u8").reshape(4, 2)
        empty = int((index == np.iinfo(np.uint64).max).all(axis=1).sum())
        check(empty == 2, f"{tag}/sharded/sparse: {empty} of 4 inner chunks empty, expected 2")


def check_consolidated(store, root, tag, fmt):
    """The consolidated metadata of `store` lists every node below `root`,
    with the metadata the node has in the store."""
    try:
        c = zarr.open_consolidated(store, mode="r", zarr_format=fmt)
    except Exception as e:  # noqa: BLE001 - any failure to open is the finding
        check(False, f"{tag}: zarr-python cannot open the consolidated metadata: {e!r}")
        return
    def plain(md):
        # the entry of a subgroup has an empty consolidated metadata block of
        # its own (as zarr-python writes it), which its stored metadata lacks
        d = md.to_dict()
        d.pop("consolidated_metadata", None)
        return d

    listed = {k: plain(v) for k, v in c.metadata.consolidated_metadata.flattened_metadata.items()}
    stored = {k: plain(v.metadata) for k, v in root.members(max_depth=None)}
    check(sorted(listed) == sorted(stored), f"{tag}: consolidated nodes {sorted(set(listed) ^ set(stored))} differ")
    differ = sorted(k for k in stored if k in listed and listed[k] != stored[k])
    check(not differ, f"{tag}: consolidated metadata differs for {differ}")
    check(sorted(k for k, _ in c.members(max_depth=None)) == sorted(stored), f"{tag}: members when consolidated")


def check_zip(path, fmt):
    """A ZIP store: stored entries, values, sharding (v3), consolidated metadata."""
    tag = f"v{fmt}.zip"
    with zipfile.ZipFile(path) as z:
        methods = {i.compress_type for i in z.infolist()}
    check(methods == {zipfile.ZIP_STORED}, f"{tag}: entries stored, not compressed: {methods}")
    store = zarr.storage.ZipStore(path, mode="r")
    try:
        root = zarr.open_group(store, mode="r", use_consolidated=False)
        check(root.metadata.zarr_format == fmt and dict(root.attrs) == {"title": "zip"}, f"{tag}: group")
        a = root["a"]
        check(a.chunks == (3, 2) and np.array_equal(a[...], values((7, 5), "int32")), f"{tag}/a: values")
        check(compressor_names(a) == ["zstd"], f"{tag}/a: compressor")
        b = root["sub/b"]
        check(np.array_equal(b[...], values((4, 6), "float64")), f"{tag}/sub/b: values")
        if fmt == 3:
            check(b.shards == (2, 6) and b.chunks == (2, 2), f"{tag}/sub/b: shards {b.shards}")
        check_consolidated(store, root, tag, fmt)
    finally:
        store.close()


TEXT = ["", "a", "caf\u00e9", "x y", "\U0001f600", "tab\tz", "end", "\u00fc", "7", "q", "longer text here", "zz "]


def check_types(g, tag):
    """The `types` group: text, bytes, datetimes, float16, conversions."""
    def same(name, want, dtype=None, fill=None):
        a = g[name]
        what = f"{tag}/types/{name}"
        got = a[...]
        if dtype is not None:
            check(a.dtype == np.dtype(dtype), f"{what}: dtype {a.dtype}")
        if fill is not None:
            check(a.fill_value == fill, f"{what}: fill value {a.fill_value!r}")
        got = got.tolist()
        check(got == want, f"{what}: values {got!r}")

    names = sorted(k for k, _ in g.members())
    check(len(names) == 12, f"{tag}/types: members {names}")
    same("string", [TEXT[0:4], TEXT[4:8], TEXT[8:12]])
    check(g["string"].dtype.kind == "T", f"{tag}/types/string: a string array")
    same("string_fill", ["fill", "x", "y", "fill", "fill"], fill="fill")
    same("vlen_bytes", [b"", b"\x00\xff", b"abc", b"\x80"])
    same("U5", ["a", "caf\u00e9", "abcde"], "<U5", "-")
    same("S4", [b"ab", b"abcd", b""], "S4")
    same("V2", [b"\x00\x01", b"zz"], "V2")
    a = g["datetime"]
    check(a.dtype == np.dtype("M8[10ms]"), f"{tag}/types/datetime: dtype {a.dtype}")
    check(a[...].view("i8").tolist() == [0, 1, -5, -2**63], f"{tag}/types/datetime: values")
    a = g["timedelta"]
    check(a.dtype == np.dtype("m8[D]"), f"{tag}/types/timedelta: dtype {a.dtype}")
    check(a[...].view("i8").tolist() == [1, -2, 400], f"{tag}/types/timedelta: values")
    same("float16", np.array([1.5, -2, 65504, 0.1], dtype="f2").tolist(), "f2")
    same("int16_from_int64", [1, -32768, 32767], "i2")
    same("uint8_from_int32", [0, 200, 255], "u1")
    same("float32_from_int16", [1.0, -2.0, 3.0], "f4")


def check_filters(g, path, tag, fmt):
    """The `filters` group: each array reads back as zarr-python's own
    array with the same codecs and data, and its chunks are the same bytes."""
    from zarr.storage import MemoryStore
    x = (np.arange(100, dtype=np.float64) / 7 - 3).reshape(10, 10)
    data = {"x": x, "abs": np.abs(x), "x32": x.astype("f4"),
            "formula": values((10, 10), "int32"), "bool": values((10, 10), "bool")}
    names = sorted(k for k, _ in g.members())
    check(len(names) == 14, f"{tag}/filters: members {names}")
    for name in names:
        a = g[name]
        what = f"{tag}/filters/{name}"
        src = data[a.attrs["data"]]
        store = MemoryStore()
        ref = zarr.create_array(store, shape=a.shape, chunks=a.chunks, dtype=a.dtype, fill_value=a.fill_value,
                                filters=a.filters, compressors=a.compressors, zarr_format=fmt)
        ref[...] = src
        try:
            got = a[...]
        except Exception as e:  # noqa: BLE001 - any failure to decode is the finding
            check(False, f"{what}: zarr-python cannot read it: {e!r}")
            continue
        check(np.array_equal(got, ref[...]), f"{what}: values as zarr-python's")
        files = {f.relative_to(path / name).as_posix(): f.read_bytes() for f in (path / name).rglob("*")
                 if f.is_file() and f.name not in ("zarr.json", ".zarray", ".zattrs")}
        theirs = {k: bytes(v.to_bytes()) for k, v in store._store_dict.items()
                  if not k.endswith(("zarr.json", ".zarray", ".zattrs"))}
        check(files == theirs, f"{what}: chunks as zarr-python writes them")


def compressor_names(a):
    """Names of the bytes-to-bytes codecs (v3) or the compressor (v2)."""
    if a.metadata.zarr_format == 3:
        names = [c.to_dict()["name"] for c in a.compressors]
    else:
        names = [a.metadata.compressor.codec_id] if a.metadata.compressor is not None else []
    return [n.removeprefix("numcodecs.") for n in names]


def check_codecs(g, tag, fmt):
    """Every array of the `codecs` group: values, and the codec it names."""
    names = sorted(k for k, _ in g.members())
    check(len(names) >= 30, f"{tag}/codecs: {len(names)} arrays")
    for name in names:
        a = g[name]
        what = f"{tag}/codecs/{name}"
        want = a.attrs["codec"]
        got = compressor_names(a)
        check(want in got if want != "none" else got == [], f"{what}: compressor {got}, expected {want}")
        check(a.shape == (5, 11, 13) and a.chunks == (3, 4, 6), f"{what}: shape and chunks")
        try:
            data = a[...]
        except Exception as e:  # noqa: BLE001 - any failure to decode is the finding
            check(False, f"{what}: zarr-python cannot read it: {e!r}")
            continue
        check(np.array_equal(data, values((5, 11, 13), a.dtype)), f"{what}: values")


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = Path(sys.argv[1])
    for fmt in (2, 3):
        check_store(out / f"v{fmt}.zarr", fmt)
        check_zip(out / f"v{fmt}.zip", fmt)
    print(f"{CHECKS - len(FAILURES)} of {CHECKS} interop checks passed (zarr-python {zarr.__version__})")
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
