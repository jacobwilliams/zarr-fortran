# zarr-fortran

[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
[![Docs](https://img.shields.io/badge/docs-API%20reference-blue.svg)](https://jacobwilliams.github.io/zarr-fortran/)
[![CI](https://github.com/jacobwilliams/zarr-fortran/actions/workflows/ci.yml/badge.svg)](https://github.com/jacobwilliams/zarr-fortran/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/jacobwilliams/zarr-fortran/branch/master/graph/badge.svg)](https://codecov.io/gh/jacobwilliams/zarr-fortran)

A pure modern Fortran implementation of [Zarr](https://zarr.dev), the format for chunked, compressed N-dimensional arrays: read and write Zarr v2 and v3 arrays and groups from Fortran, with every codec written in Fortran and no C library.

**Status:** early development. The toolchain, CI and test fixtures are in place; the library itself is not written yet. See [PLAN.md](PLAN.md).

## Dependencies

Both are pure Fortran fpm packages, fetched by fpm:

- [json-fortran](https://github.com/jacobwilliams/json-fortran): metadata and attributes.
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
| `src/` | the library (`use zarr`) |
| `test/` | unit tests (`fpm test`) |
| `test/data/` | fixtures written by zarr-python (`scripts/make_test_data.py`; committed, CI checks they are current) |
| `scripts/` | development scripts (Python, run through pixi) |

## License

BSD-3-Clause.
