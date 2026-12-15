<p align="center">
  <img src="media/zarr-fortran-icon.svg" alt="zarr-fortran logo" width="200">
</p>

# zarr-fortran

[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
[![Docs](https://img.shields.io/badge/docs-API%20reference-blue.svg)](https://jacobwilliams.github.io/zarr-fortran/)
[![CI](https://github.com/jacobwilliams/zarr-fortran/actions/workflows/ci.yml/badge.svg)](https://github.com/jacobwilliams/zarr-fortran/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/jacobwilliams/zarr-fortran/branch/master/graph/badge.svg)](https://codecov.io/gh/jacobwilliams/zarr-fortran)

A pure modern Fortran implementation of [Zarr](https://zarr.dev), the format for chunked, compressed N-dimensional arrays. Read and write Zarr v2 and v3 arrays and groups from Fortran, with every codec written in Fortran and no C library.

## Features

- **Formats:** Zarr v2 and v3 arrays and groups, with attributes, dimension names, sharding and consolidated metadata.
- **Stores:** a directory, a ZIP archive or memory, or a store of your own.
- **Data types:**
  - every core type, plus `float16`;
  - text and bytes (`string`, `U<n>`, `S<n>`, `V<n>`, bytes of any length);
  - `datetime64` and `timedelta64`;
  - both byte orders.
- **Reading and writing:** whole arrays or any box. Reads and writes convert between number kinds, with range checks.
- **Codecs:** all of zarr-python's common ones (see the table below).
- **Compatible with zarr-python:** zarr-fortran reads what zarr-python writes, and zarr-python reads what zarr-fortran writes. Both directions are tested in CI.
- **Parallel:** chunks are read and written in parallel with OpenMP.
- **Fast:** faster than zarr-python for most codecs ([doc/performance.md](doc/performance.md)).

The library is in early development; the API may still change. See [PLAN.md](PLAN.md).

## Using it with fpm

Add zarr-fortran to your project's `fpm.toml`:

```toml
[dependencies]
zarr-fortran = { git = "https://github.com/jacobwilliams/zarr-fortran.git" }
```

To pin a release, add `tag = "..."`. Then `use zarr` in your code. fpm fetches the two dependencies, [json-fortran](https://github.com/jacobwilliams/json-fortran) and [zip-fortran](https://github.com/jacobwilliams/zip-fortran), and turns on OpenMP.

**If your project also depends on json-fortran,** add `features = ["int64"]` to its entry. zarr-fortran builds json-fortran with 64-bit integers and does not compile without them:

```toml
json-fortran = { git = "https://github.com/jacobwilliams/json-fortran.git", tag = "10.2.0", features = ["int64"] }
```

**Requirements:** fpm 0.14, and gfortran or Intel ifx. CI tests gfortran on Linux, macOS and Windows, and ifx on Linux and Windows.

## Example

```fortran
use zarr
type(zarr_group) :: root
type(zarr_array) :: t
real(real64) :: x(360, 180), box(10, 5)    ! Fortran order: Zarr shape [180, 360]
integer :: stat
character(len=:), allocatable :: errmsg

call zarr_create_group('weather.zarr', root, stat, errmsg)
call root%create_array('temperature', t, 'float64', shape(x), [90, 45], stat, errmsg, &
                       dimension_names=['lon', 'lat'], &
                       compressors=[zarr_blosc(cname='lz4', shuffle='shuffle')])   ! default: zstd
call t%write(x, stat, errmsg)
call t%set_attribute('units', 'K', stat, errmsg)

call zarr_open_group('weather.zarr', root, stat, errmsg)
call root%open_array('temperature', t, stat, errmsg)
call t%read(x, stat, errmsg)                                   ! the whole array
call t%read(box, stat, errmsg, start=[100_int64, 20_int64])   ! x(100:109, 20:24)
```

[example/quickstart.f90](example/quickstart.f90) is this example as a complete program.

Sharding, consolidated metadata and ZIP stores:

```fortran
type(zarr_zip_store) :: zip

! inner chunks (90, 45) in shards (360, 90): one stored object per shard
call root%create_array('sharded', t, 'float64', shape(x), [90, 45], stat, errmsg, shards=[360, 90])
call zarr_consolidate_metadata('weather.zarr', stat, errmsg)   ! the hierarchy opens with one read

call zip%open('weather.zip', stat, errmsg, mode='w')           ! 'r', 'w' or 'a'
call zarr_create_group(zip, root, stat, errmsg)
call root%create_array('temperature', t, 'float64', shape(x), [90, 45], stat, errmsg)
call t%write(x, stat, errmsg)
call zip%close(stat, errmsg)                                   ! writes the archive
```

`root%delete('name', stat)` deletes an array or group. Consolidated metadata is a snapshot, so call `zarr_consolidate_metadata` again after you change the hierarchy.

### Conventions

- **Dimension order:** dimensions are given in Fortran order, the reverse of Zarr's, as in netCDF-Fortran. An array that zarr-python sees as `[lat, lon]` is `x(lon, lat)` here, with no copying.
- **Indices** are 1-based.
- **Errors:** every procedure returns a status (`ZARR_OK` or a `ZARR_ERR_*` code) and an optional message. The library never stops the program.

The full API is in the [API reference](https://jacobwilliams.github.io/zarr-fortran/).

## Codecs

All are written in Fortran, and each one both reads and writes.

| Codec | Zarr v3 | Zarr v2 |
|---|---|---|
| Zstandard | `zstd` (the default for new arrays, as in zarr-python) | `zstd` |
| Blosc (c-blosc 1.x frames) | `blosc` | `blosc` |
| ↳ inner compressors | `blosclz`, `lz4`, `lz4hc`, `zlib`, `zstd` (not `snappy`) | the same |
| ↳ shuffles | `noshuffle`, `shuffle`, `bitshuffle` | 0, 1, 2, -1 (automatic) |
| gzip | `gzip` | `gzip` |
| zlib | `numcodecs.zlib` | `zlib` |
| LZ4 (numcodecs framing) | `numcodecs.lz4` | `lz4` |
| CRC-32C checksum | `crc32c` | — |
| transpose | `transpose` | `order: "F"` |
| numcodecs filters | `numcodecs.delta`, `.fixedscaleoffset`, `.quantize`, `.bitround`, `.astype`, `.packbits` | `delta`, `fixedscaleoffset`, `quantize`, `bitround`, `astype`, `packbits` |
| numcodecs byte shuffle and checksums | `numcodecs.shuffle`, `.crc32`, `.adler32`, `.fletcher32` | `shuffle`, `crc32`, `adler32`, `fletcher32` |
| strings and bytes of any length | `vlen-utf8`, `vlen-bytes` | `vlen-utf8`, `vlen-bytes` (object filters) |
| sharding | `sharding_indexed` (index at the start or end, nested codecs; a selection reads only the inner chunks it needs) | — |

## Threads

A read or write that touches several chunks, or several inner chunks of a shard, encodes and decodes them in parallel, one chunk per thread. `OMP_NUM_THREADS` sets the number of threads, and `OMP_NUM_THREADS=1` turns parallelism off. Results are the same as on one thread, including the error reported when something fails: the first chunk to fail, in order.

Whether a store is used from several threads depends on its type:

- Directory stores: yes.
- Memory stores: for reading only.
- ZIP stores: no.
- Your own store: only if it overrides `concurrent` to say it is safe.

## Development

The whole toolchain (compilers, fpm, and Python with zarr-python for the test data) comes from [pixi](https://pixi.sh). Nothing else needs to be installed.

```sh
pixi run test                  # gfortran 16 (default environment)
pixi run -e ifx test           # Intel ifx (linux-64, win-64)
pixi run test-checked          # gfortran runtime checks, warnings as errors
pixi run -e py test-data       # regenerate test/data with zarr-python
pixi run -e py gen-typed       # regenerate src/zarr_array_typed.f90
pixi run -e py interop         # Fortran writes stores, zarr-python checks them
pixi run -e py check-docs      # every procedure and argument has a FORD comment
pixi run -e docs docs          # API reference (FORD) into build/doc
pixi run -e coverage coverage  # line coverage of src/ (build/coverage.xml)
pixi run -e py bench           # benchmark against zarr-python (doc/performance.md)
```

Each compiler environment sets `FPM_FC`. fpm keeps builds for different compilers and flags apart by itself (`build/<compiler>_<hash>`).

With ifx's default flags, a few results can differ slightly from zarr-python's:

- `-fp-model fast` can change values decoded by `fixedscaleoffset` in the last bit.
- Without `-assume minus0`, a `-0.0` fill value is written as `0.0`.

The tests compare these exactly, so the `ifx` environment sets `FPM_FFLAGS="-fp-model=precise -assume minus0"` (`/fp:precise /assume:minus0` on Windows).

## License

BSD-3-Clause.
