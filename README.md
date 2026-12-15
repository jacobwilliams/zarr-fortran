<p align="center">
  <img src="media/zarr-fortran-icon.svg" alt="zarr-fortran logo" width="200">
</p>

# zarr-fortran

[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
[![Docs](https://img.shields.io/badge/docs-API%20reference-blue.svg)](https://jacobwilliams.github.io/zarr-fortran/)
[![CI](https://github.com/jacobwilliams/zarr-fortran/actions/workflows/ci.yml/badge.svg)](https://github.com/jacobwilliams/zarr-fortran/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/jacobwilliams/zarr-fortran/branch/master/graph/badge.svg)](https://codecov.io/gh/jacobwilliams/zarr-fortran)

A pure modern Fortran implementation of [Zarr](https://zarr.dev), the format for chunked, compressed N-dimensional arrays: read and write Zarr v2 and v3 arrays and groups from Fortran, with every codec written in Fortran and no C library.

**Status:** early development. v2 and v3 arrays and groups can be read and written: every core data type, text and bytes (`string`, `U<n>`, `S<n>`, `V<n>`, bytes of any length), `datetime64`/`timedelta64`, both byte orders, reads and writes that convert between number kinds, v2 `order: "F"`, partial reads and writes, attributes, dimension names, with the codecs zarr-python uses (below), sharding, and consolidated metadata, in a directory, a ZIP archive or in memory. Groups list and delete their members. Data written by zarr-python reads correctly, and zarr-python reads what zarr-fortran writes. Chunks are read and written in parallel with OpenMP. Remaining data types and documentation are next. See [PLAN.md](PLAN.md), and [doc/performance.md](doc/performance.md) for speed against zarr-python: faster for most codecs, slower with zstd.

**Codecs**, all in Fortran, for reading and writing:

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
| sharding | `sharding_indexed` (index at start or end, nested codecs; a selection reads only the inner chunks it needs) | — |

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

(`example/quickstart.f90` is this example as a program.)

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

`root%delete('name', stat)` deletes an array or group. Consolidated metadata is a snapshot, so call `zarr_consolidate_metadata` again after changing the hierarchy.

Dimensions are given in Fortran order, the reverse of Zarr's (as in netCDF-Fortran), so an array that zarr-python sees as `[lat, lon]` is `x(lon, lat)` here, with no copying. Indices are 1-based. Every procedure returns a status (`ZARR_OK` or a `ZARR_ERR_*` code) and an optional message; the library never stops the program.

## Threads

A read or write that touches several chunks (or several inner chunks of a shard) decodes and encodes them in parallel with OpenMP, one chunk per thread. `OMP_NUM_THREADS` sets how many threads; `OMP_NUM_THREADS=1` turns it off. Results, and the error reported when something fails, are the same as on one thread: the first chunk to fail, in order, is the one reported. Directory stores are used from several threads at once, memory stores only for reading, and ZIP stores from one thread. A store of your own runs on one thread unless it overrides `concurrent`, which says whether several threads may call it at once.

## Dependencies

All are fpm packages, fetched by fpm. OpenMP (fpm's `openmp` metapackage) is the compiler's own; json-fortran and zip-fortran are pure Fortran:

- [json-fortran](https://github.com/jacobwilliams/json-fortran): metadata and attributes, built with 64-bit integers (its `int64` fpm feature). If your project also lists json-fortran in its own `fpm.toml`, add `features = ["int64"]` there too; zarr-fortran will not compile otherwise.
- [zip-fortran](https://github.com/jacobwilliams/zip-fortran): DEFLATE and Zstandard, CRC-32, file operations, ZIP archives (the ZIP store). gzip and zlib framing, LZ4, BloscLZ, the Blosc frame format, shuffles and CRC-32C are in zarr-fortran.

## Development

The whole toolchain (compilers, fpm, Python with zarr-python for the fixtures) comes from [pixi](https://pixi.sh); nothing else needs to be installed.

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

## Layout

| Path | Contents |
|---|---|
| `src/zarr_kinds.f90` | kinds, status codes, `zarr_error_message` |
| `src/zarr_data_types.f90` | data types (v3 names, v2 typestrs), byte swapping, float16 conversion, UTF-8/UTF-32 |
| `src/zarr_convert.f90` | converting reads and writes between number types, with range checks |
| `src/zarr_json.f90` | json-fortran settings and fill values in JSON |
| `src/zarr_meta.f90` | array and group metadata: one model for v2 and v3, parse and write |
| `src/zarr_chunk_grid.f90` | chunk keys, selection checks, chunks a selection touches |
| `src/zarr_layout.f90` | copying boxes between buffers, permuting axes |
| `src/zarr_os.F90` | directory listing, creation and recursive deletion (C library: POSIX `opendir` and others, or on Windows `_findfirst64` and others, chosen by the `ZARR_WINDOWS` macro that `fpm.toml` sets) |
| `src/stores/` | the abstract store; directory, memory and ZIP stores |
| `src/codecs/` | the codec framework (`zarr_codec_base`), the pipeline and registry (`zarr_codec_pipeline`), each codec (sharding in the submodule `zarr_codec_sharding`; the numcodecs filters in `zarr_codec_numcodecs` and `zarr_codec_scale`; `vlen-utf8`/`vlen-bytes` in `zarr_codec_vlen`; zip-fortran's streams in `zarr_zip_io`), LZ4, BloscLZ and shuffles |
| `src/zarr_nodes.f90` | groups and arrays: open, create, delete, attributes, consolidated metadata, the chunk-by-chunk byte engine (with ranged reads of shards) |
| `src/zarr_array_typed.f90` | `zarr_array` with typed `read` and `write` (generated by `scripts/gen_typed.py`) |
| `src/zarr.f90` | umbrella module: `use zarr` |
| `test/` | unit tests (`fpm test`) |
| `example/` | `quickstart`, and `interop_write`, used by the interop check |
| `test/data/` | fixtures written by zarr-python (`scripts/make_test_data.py`; committed, CI checks they are current); `index.json` records what zarr-python understood about each |
| `scripts/` | development scripts (Python, run through pixi) |

## License

BSD-3-Clause.
