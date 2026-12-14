"""Check with zarr-python the stores that example/interop_write.f90 wrote.

Usage: python -I scripts/interop.py build/interop

Exits with status 1 if anything differs from what the Fortran program
meant to write (values, data types, shapes, chunks, fill values,
attributes, dimension names, hierarchy).
"""
import sys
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
    root = zarr.open_group(str(path), mode="r")
    check(root.metadata.zarr_format == fmt, f"{tag}: format")
    attrs = dict(root.attrs)
    check(attrs == {"title": "interop", "version": 3, "scale": 0.5, "flags": [1, 2, 3], "ok": True,
                    "nested": {"a": [1, None], "b": "x"}}, f"{tag}: group attributes {attrs}")
    members = sorted(k for k, _ in root.members())
    check(members == sorted(TYPES + ["rank3", "scalar", "empty", "partial", "nested", "codecs"]),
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
    print(f"{CHECKS - len(FAILURES)} of {CHECKS} interop checks passed (zarr-python {zarr.__version__})")
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
