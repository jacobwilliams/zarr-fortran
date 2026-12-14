# zarr-fortran

[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
[![Docs](https://img.shields.io/badge/docs-API%20reference-blue.svg)](https://jacobwilliams.github.io/zarr-fortran/)
[![CI](https://github.com/jacobwilliams/zarr-fortran/actions/workflows/ci.yml/badge.svg)](https://github.com/jacobwilliams/zarr-fortran/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/jacobwilliams/zarr-fortran/branch/master/graph/badge.svg)](https://codecov.io/gh/jacobwilliams/zarr-fortran)

A pure modern Fortran implementation of [Zarr](https://zarr.dev), the format for chunked, compressed N-dimensional arrays: read and write Zarr v2 and v3 arrays and groups from Fortran, with every codec written in Fortran and no C library.

**Status:** early development. Metadata (v2 and v3 arrays and groups, every core data type and fill-value form) and chunk-grid geometry are done and tested against fixtures written by zarr-python; reading and writing array data comes next. See [PLAN.md](PLAN.md).

## Dependencies

Both are pure Fortran fpm packages, fetched by fpm:

- [json-fortran](https://github.com/jacobwilliams/json-fortran): metadata and attributes, built with 64-bit integers (its `int64` fpm feature). If your project also lists json-fortran in its own `fpm.toml`, add `features = ["int64"]` there too; zarr-fortran will not compile otherwise.
- [zip-fortran](https://github.com/jacobwilliams/zip-fortran): DEFLATE and Zstandard codecs, ZIP stores.

## Development

The whole toolchain (compilers, fpm, Python with zarr-python for the fixtures) comes from [pixi](https://pixi.sh); nothing else needs to be installed.

```sh
pixi run test                  # gfortran 16 (default environment)
pixi run -e ifx test           # Intel ifx (linux-64 only)
pixi run test-checked          # gfortran runtime checks, warnings as errors
pixi run -e py test-data       # regenerate test/data with zarr-python
pixi run -e docs docs          # API reference (FORD) into build/doc
pixi run -e coverage coverage  # line coverage of src/ (build/coverage.xml)
```

Each compiler environment sets `FPM_FC`. fpm keeps builds for different compilers and flags apart by itself (`build/<compiler>_<hash>`).

## Layout

| Path | Contents |
|---|---|
| `src/zarr_kinds.f90` | kinds, status codes, `zarr_error_message` |
| `src/zarr_data_types.f90` | data types (v3 names, v2 typestrs), byte swapping, float16 conversion |
| `src/zarr_json.f90` | json-fortran settings and fill values in JSON |
| `src/zarr_meta.f90` | array and group metadata: one model for v2 and v3, parse and write |
| `src/zarr_chunk_grid.f90` | chunk keys, selection checks, chunks a selection touches |
| `src/zarr.f90` | umbrella module: `use zarr` |
| `test/` | unit tests (`fpm test`) |
| `test/data/` | fixtures written by zarr-python (`scripts/make_test_data.py`; committed, CI checks they are current); `index.json` records what zarr-python understood about each |
| `scripts/` | development scripts (Python, run through pixi) |

## License

BSD-3-Clause.
