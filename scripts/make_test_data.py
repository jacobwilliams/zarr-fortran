"""Write the Zarr fixtures in test/data with zarr-python.

Usage: python -I scripts/make_test_data.py test/data

Every fixture is listed in FIXTURES. Values follow a formula of the element's
position, so the Fortran tests compute what to expect instead of storing it:
element i (0-based, C order over the Zarr shape) holds i + 1, cast to the
array's data type. Nothing is ever equal to the fill value (0), so every chunk
is written.

The output directories v2/ and v3/ are deleted and written again, so the
fixtures always match this script exactly (CI checks with `git diff`).
"""

import shutil
import sys
from pathlib import Path

import numpy as np
import zarr
from zarr.storage import LocalStore

# name, format, shape (Zarr order), chunks, dtype, compressors
FIXTURES = [
    ("int32_uncompressed", 3, (5, 7), (2, 3), "<i4", None),
]


def values(shape, dtype):
    n = int(np.prod(shape))
    return (np.arange(n, dtype=np.int64) + 1).astype(dtype).reshape(shape)


def write(root: Path, name, zarr_format, shape, chunks, dtype, compressors):
    path = root / f"v{zarr_format}" / f"{name}.zarr"
    array = zarr.create_array(
        store=LocalStore(path),
        shape=shape,
        chunks=chunks,
        dtype=dtype,
        compressors=compressors,
        fill_value=0,
        zarr_format=zarr_format,
    )
    array[...] = values(shape, dtype)


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    for version in ("v2", "v3"):
        shutil.rmtree(root / version, ignore_errors=True)
    for fixture in FIXTURES:
        write(root, *fixture)
    print(f"wrote {len(FIXTURES)} fixtures with zarr-python {zarr.__version__} into {root}")


if __name__ == "__main__":
    main()
