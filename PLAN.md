# zarr-fortran: Implementation Plan

A pure modern Fortran (2018) implementation of [Zarr](https://zarr.dev), the chunked, compressed N-dimensional array format: read and write Zarr v2 and v3 stores (arrays, groups, attributes) from Fortran with no C library.

## Status (2026-12-14)

- **Phase 0: done locally.** `pixi.toml` and `pixi.lock` (gfortran 16.2, fpm 0.14, zarr-python 3.4.2, ifx, flang, docs, coverage), `fpm.toml` with json-fortran (64-bit integers through its `int64` fpm feature; see [Risks](#risks-and-mitigations)) and zip-fortran 0.4.0, README, LICENSE, FORD config, CI workflow, assert module, and the first fixture (`test/data/v3/int32_uncompressed.zarr`, from `scripts/make_test_data.py`; deterministic). `test_skeleton` (21 checks) passes in debug, release and checked builds on macOS with gfortran 16. It covers json-fortran on `zarr.json`, the fixture's chunk bytes, and zstd through zip-fortran. CI has not run yet (no remote), so Linux, Windows and ifx are untested.
- **Phase 1: done locally (2026-12-14).** `zarr_kinds` (status codes), `zarr_data_types` (the 14 core types, v2 typestrs, byte swapping, float16 conversion matching NumPy), `zarr_json` (fill values in every form: numbers, `NaN`/`Infinity`, v3 hex bit patterns, complex pairs; NaNs handled as bits), `zarr_meta` (one model for v2 and v3 arrays and groups; parse and write; `must_understand` extensions; `_ARRAY_DIMENSIONS`), `zarr_chunk_grid` (chunk keys for every encoding, selection checks, an iterator over the chunks a selection touches). The fixtures grew to 86 nodes (v2 and v3: every core type, fill-value forms, 0-d and empty arrays, key encodings, codecs, sharding, extensions, groups), and `test/data/index.json` records what zarr-python understood about each. Every fixture parses to that, its stored chunk keys come from the grid, and writing it back gives equal JSON. 1931 checks pass in debug, checked and release builds; line coverage of `src/` is 99.8%. Found along the way: zarr-python writes Blosc/LZ4 by default for v2 arrays and zstd for v3; gzip chunks carry a timestamp (the fixture script zeroes it so fixtures are reproducible).

## Goals

- Read and write Zarr **v3** ([core spec](https://zarr-specs.readthedocs.io/en/latest/v3/core/index.html)) and **v2** ([spec](https://zarr-specs.readthedocs.io/en/latest/v2/v2.0.html)) arrays and groups, with the same API for both.
- Read anything zarr-python writes with its defaults, and write stores that zarr-python, xarray and other implementations open without extra options.
- Pure Fortran: every codec (gzip, zstd, blosc, crc32c, sharding, ...) is written in Fortran. The only C calls go through `bind(C)` to the C library, and only for what standard Fortran cannot do (creating and listing directories, renaming files). No C source files.
- Never `stop` on bad input: every routine reports errors through `stat`/`errmsg`, and decoders are fuzz-tested against malformed data.
- Build with `fpm`. All development tools (compilers, fpm, Python for fixtures and interop checks, FORD, gcovr) come from [pixi](https://pixi.sh), locally and in CI.
- Measure correctness against zarr-python: committed fixtures it wrote, and round trips in both directions in CI.

## Non-goals (for now)

- Remote stores (HTTP, S3, GCS). The store interface is abstract, so another package can add one (for example with libcurl), but the core library stays pure Fortran and local.
- Asynchronous I/O, and concurrent writers to the same array (same as zarr-python's default guarantees: one writer per chunk).
- Non-regular chunk grids, storage transformers, and virtual references (Kerchunk, Icechunk).
- Interpreting conventions on top of Zarr (CF, OME-Zarr, GeoZarr). Their attributes are readable and writable as plain JSON.

## Sibling libraries used

Two of the author's own pure-Fortran libraries cover large parts of the work. Both are fpm packages, BSD-licensed, and become ordinary `[dependencies]` (pinned to tags):

| Library | Provides | Still needed here |
|---|---|---|
| [json-fortran](https://github.com/jacobwilliams/json-fortran) | JSON parse/serialize for `zarr.json`, `.zarray`, `.zgroup`, `.zattrs`, `.zmetadata`, and attributes | 64-bit integers (see [Risks](#risks-and-mitigations)), exact `float64` round trip of fill values |
| [zip-fortran](https://github.com/jacobwilliams/zip-fortran) | raw DEFLATE (`deflate`/`inflate`), Zstandard frames (`zstd_compress`/`zstd_decompress`), CRC-32, XXH64, in-memory `byte_source`/`byte_sink`, `mkdir`/`rename` via `bind(C)`, ZIP archives | gzip (RFC 1952) and zlib (RFC 1950) framing and Adler-32 around its DEFLATE; a byte-array convenience API |

Zarr-specific codecs that neither library has (blosc with LZ4/BloscLZ and shuffles, CRC-32C, sharding) live in this package. If one turns out to be generally useful (gzip/zlib framing, LZ4), it can move into zip-fortran later.

---

## Architecture

```
          user code:  zarr_group / zarr_array  (typed read/write, attributes)
                                  │
                 ┌────────────────┴────────────────┐
                 ▼                                 ▼
        metadata (v2 / v3)                selection → chunks
        json-fortran                      (regular chunk grid, key encoding)
                                                   │
                                                   ▼
                                        codec pipeline per chunk
                         array→array (transpose)  →  array→bytes (bytes, sharding)
                                                   →  bytes→bytes (gzip, zstd, blosc, crc32c)
                                                   │
                                                   ▼
                          abstract store: get / get_range / set / delete / list
                          directory store · memory store · zip store (zip-fortran)
```

The engine works on raw bytes plus a data-type descriptor. A thin typed layer on top turns Fortran arrays (any supported kind, any rank, assumed-rank `dimension(..)`) into contiguous byte views and back, so the codec and chunking code is written once, not once per type and rank.

### Proposed layout

```
zarr-fortran/
├── fpm.toml                    ! depends on json-fortran and zip-fortran (pinned tags)
├── pixi.toml / pixi.lock       ! toolchain; lock committed
├── src/
│   ├── zarr_kinds.f90          ! kinds, status codes, zarr_error_message
│   ├── zarr_dtype.f90          ! data types: v3 names <-> v2 typestr, item size, byte order, byte swapping
│   ├── zarr_json.f90           ! helpers over json-fortran: int64-safe numbers, fill values (NaN, Infinity, hex, base64)
│   ├── zarr_metadata.f90       ! one internal model for array/group metadata; v2 and v3 parse/serialize
│   ├── zarr_chunk_grid.f90     ! regular grid, selection -> chunk ranges, edge chunks, chunk key encodings
│   ├── zarr_os.F90             ! directory listing, delete, rename (bind(C) to libc; only file that needs the preprocessor)
│   ├── stores/
│   │   ├── zarr_store.f90      ! abstract zarr_store
│   │   ├── zarr_store_dir.f90  ! local directory
│   │   ├── zarr_store_memory.f90
│   │   └── zarr_store_zip.f90  ! ZIP archive (zip-fortran)
│   ├── codecs/
│   │   ├── zarr_codec.f90      ! abstract codec types, pipeline, registry by name
│   │   ├── zarr_codec_bytes.f90, zarr_codec_transpose.f90
│   │   ├── zarr_codec_gzip.f90 ! gzip and zlib framing over zip-fortran DEFLATE; Adler-32
│   │   ├── zarr_codec_zstd.f90 ! over zip-fortran
│   │   ├── zarr_codec_crc32c.f90
│   │   ├── zarr_codec_blosc.f90, zarr_lz4.f90, zarr_blosclz.f90, zarr_shuffle.f90
│   │   └── zarr_codec_sharding.f90
│   ├── zarr_array.f90          ! zarr_array: open/create, byte-level read/write engine
│   ├── zarr_array_typed.f90    ! typed generic wrappers (generated by scripts/gen_typed.py, checked in)
│   ├── zarr_group.f90          ! zarr_group: open/create, children, attributes
│   └── zarr.f90                ! umbrella module: `use zarr`
├── test/
│   ├── zarr_assert.f90         ! minimal assert module (as in protobuf-fortran)
│   ├── test_*.f90
│   └── data/                   ! fixtures written by zarr-python (v2/, v3/), committed
├── scripts/
│   ├── make_test_data.py       ! writes test/data with zarr-python
│   ├── interop.py              ! Fortran <-> zarr-python round trips
│   ├── gen_typed.py            ! writes src/zarr_array_typed.f90
│   └── bench.py
├── example/
├── bench/
└── doc/                        ! user guide, performance; ford.md configures the API reference
```

---

## Development environment (pixi)

Same pattern as protobuf-fortran: shared dependencies, one Fortran compiler per environment (each sets `FPM_FC`), and extra environments for tooling. Python is for development only (fixtures, interop, code generation of the typed layer, benchmarks); users of the library need only fpm and a Fortran compiler.

| Environment | Adds | Used for |
|---|---|---|
| `default` | gfortran 16 | Everyday build and test |
| `ifx` | `ifx_linux-64` (linux-64 only) | Intel compiler in CI |
| `flang` | `flang` (linux-64, win-64) | Defined, deferred (not in CI) |
| `py` | gfortran + Python, `zarr` (zarr-python 3), `numcodecs`, `numpy` | Fixtures, interop checks, `gen_typed.py` |
| `docs` | `ford` | API reference |
| `coverage` | gfortran + `py` + `gcovr` | Instrumented tests and interop, Codecov |
| `bench` | gfortran + `py` (+ `tensorstore` if it resolves on conda-forge) | Benchmarks |

```toml
[dependencies]
fpm = ">=0.14.0,<0.15"

[tasks]
build = { cmd = "fpm build", description = "Build the library" }
test = { cmd = "fpm test", description = "Build and run the test suite" }

[feature.gfortran.dependencies]
gfortran = ">=16.2.0,<16.3"
[feature.gfortran.activation.env]
FPM_FC = "gfortran"
[feature.gfortran.tasks]
test-checked = { cmd = "fpm test --flag '-g -O0 -fcheck=all -finit-real=snan -finit-integer=-77777 -ffpe-trap=invalid,zero,overflow -Wall -Wextra -Wno-compare-reals -Werror'" }

[feature.ifx]
platforms = ["linux-64"]
[feature.ifx.dependencies]
ifx_linux-64 = "*"
[feature.ifx.activation.env]
FPM_FC = "ifx"
FPM_LDFLAGS = "-Wl,-rpath,$CONDA_PREFIX/lib"

[feature.py.dependencies]
python = "3.13.*"
zarr = ">=3,<4"
numcodecs = "*"
numpy = "*"
[feature.py.tasks]
test-data = { cmd = "python -I scripts/make_test_data.py", description = "Regenerate test/data with zarr-python" }
gen-typed = { cmd = "python -I scripts/gen_typed.py", description = "Regenerate src/zarr_array_typed.f90" }
interop = { cmd = "python -I scripts/interop.py", description = "Fortran writes, zarr-python reads, and the reverse" }

[environments]
default = ["gfortran"]
ifx = ["ifx"]
flang = ["flang"]
py = ["gfortran", "py"]
docs = ["docs"]
coverage = ["gfortran", "py", "coverage"]
bench = ["gfortran", "py", "bench"]
```

`.gitattributes` marks `test/data/** binary` (as well as `pixi.lock`): chunk files have no extension, and a Windows checkout with `autocrlf` must not rewrite them or the JSON next to them.

---

## Fortran API

### Shape and index order

Zarr's shape lists the slowest-varying dimension first (C order); Fortran arrays vary fastest in the first dimension. **Proposed:** the Fortran API reverses the dimension order, as the netCDF-Fortran and HDF5 Fortran APIs do. A Zarr array of shape `[time, lat, lon]` is read into a Fortran array `x(lon, lat, time)` with no transposition: each C-order chunk is already a valid Fortran-order block. `shape`, `chunks`, `start`, `count` and `dimension_names` are all given in Fortran order, and indices are 1-based. v2 arrays with `order: "F"` and v3 arrays with a `transpose` codec are handled by the codec pipeline, so the user sees the same thing.

### Sketch

```fortran
use zarr
type(zarr_group) :: root
type(zarr_array) :: t
real(real64), allocatable :: x(:,:,:)
integer :: stat
character(len=:), allocatable :: errmsg

! Reading (format v2 or v3 detected from the store)
call zarr_open_group('weather.zarr', root, stat, errmsg)
call root%open_array('temperature', t, stat, errmsg)
call t%read(x, stat, errmsg)                                         ! whole array; allocates x
call t%read(x, stat, errmsg, start=[1_int64,1_int64,10_int64], count=[360_int64,180_int64,1_int64])  ! hyperslab
call t%get_attribute('units', units, stat)

! Writing (v3 by default; bytes + zstd, the same as zarr-python's default)
call zarr_create_group('out.zarr', root, stat, errmsg)
call root%create_array('temperature', t, ZARR_FLOAT64, shape=shape(x, kind=int64), &
                       chunks=[360, 180, 1], stat=stat, errmsg=errmsg, &
                       dimension_names=['lon ', 'lat ', 'time'])
call t%write(x, stat, errmsg)                                        ! or a hyperslab with start=
call t%set_attribute('units', 'K', stat)
```

- `read`/`write` are generics over every supported kind, with assumed-rank arguments (`dimension(..)`, ranks 0 to 15). The specific procedures are generated by `scripts/gen_typed.py` and checked in; CI fails if they are stale.
- Errors are reported through `stat` (`ZARR_OK = 0`, `ZARR_ERR_*` otherwise) and optional `errmsg`, as in protobuf-fortran. The library never stops the program.
- Codecs can be given explicitly as a list of codec objects (`zarr_zstd(level=3)`, `zarr_blosc(cname='lz4', shuffle=...)`, `zarr_sharding(...)`), or left to the default.
- Attributes are available as json-fortran values for arbitrary JSON, with typed getters and setters for the common cases.
- Groups list their members (`root%members()`), from consolidated metadata if present, otherwise from the store listing.

### Data types

| Zarr (v3 / v2) | Fortran |
|---|---|
| `bool` / `\|b1` | `logical` (converted from/to one byte) |
| `int8`…`int64` / `\|i1`…`<i8` | `integer(int8)`…`integer(int64)` |
| `uint8`…`uint64` / `\|u1`…`<u8` | same-size signed kind, bit pattern (as protobuf-fortran does); converting reads into a wider kind |
| `float32`, `float64` / `<f4`, `<f8` | `real(real32)`, `real(real64)` |
| `float16` / `<f2` | `real(real32)`, converted bit by bit (Phase 5) |
| `complex64`, `complex128` / `<c8`, `<c16` | `complex(real32)`, `complex(real64)` |
| `r8`…`r<N>` (raw bits) | `integer(int8)` bytes |
| `string` (extension, `vlen-utf8`), v2 `<U`, `\|S`, `\|O`+VLenUTF8 | `character(:)`, allocatable (Phase 5) |

Big-endian data (`>` in v2, `bytes` codec `endian: big` in v3) is byte-swapped on the way in and out. Shape, chunk counts and offsets are `int64` everywhere.

---

## Phases

### Phase 0: Toolchain and scaffolding

- `pixi.toml` as above; `pixi lock`; commit `pixi.lock`.
- `fpm.toml` (BSD-3-Clause, implicit typing off) with json-fortran and zip-fortran as dependencies pinned to tags; README with badges, LICENSE, `.gitignore`, `.gitattributes`, `ford.md`.
- `test/zarr_assert.f90` (copied from protobuf-fortran's `pb_assert`) and one trivial test.
- CI workflow (see [CI](#ci)).
- Settle the json-fortran 64-bit integer question (see [Risks](#risks-and-mitigations)) before any metadata code is written.
- First version of `scripts/make_test_data.py` with one uncompressed v3 array, to settle the fixture layout.

**Done when:** `pixi run test` passes locally, and the CI matrix (gfortran on Linux, macOS, Windows; ifx on Linux) passes on the skeleton.

### Phase 1: Metadata and chunk geometry

- `zarr_kinds`: kinds, `ZARR_ERR_*` codes (I/O, not found, already exists, bad metadata, unsupported feature, corrupt data, checksum, shape/selection, type mismatch), `zarr_error_message`.
- `zarr_dtype`: the core v3 data types and their v2 typestr equivalents; item size; byte order.
- `zarr_json`: fill values in every form the specs allow (numbers, `"NaN"`, `"Infinity"`, `"-Infinity"`, hex bit patterns such as `"0x7fc00000"` in v3, base64 in v2, `null` in v2); exact `float64` round trip; 64-bit integers.
- `zarr_metadata`: one internal model for arrays and groups, parsed from and written to v3 `zarr.json` and v2 `.zarray`/`.zgroup`/`.zattrs`. v3 extension points: unknown fields with `"must_understand": false` are ignored and kept, anything else is rejected with `ZARR_ERR_UNSUPPORTED`. `dimension_names` (v3) and `_ARRAY_DIMENSIONS` (v2, xarray's convention) map to the same field.
- `zarr_chunk_grid`: regular grid; for a selection, the chunks it touches and, for each, the source and destination ranges; edge chunks (stored full size, padded); 0-d arrays and zero-length dimensions; chunk keys for v3 `default` (`c/1/2`, `c.1.2`, `c` for 0-d) and `v2` encodings, and v2 `dimension_separator`.

**Done when:** every fixture's metadata parses, re-serializes to JSON that compares equal (as JSON, not byte for byte), and the chunk-geometry tests cover edge chunks, single-element chunks, 0-d arrays, and both key encodings.

### Phase 2: Stores and uncompressed arrays

- Abstract `zarr_store`: `get`, `get_range(key, offset, length)` (needed for sharding, so it is in the interface from the start), `set`, `delete`, `exists`, `list_dir`. Keys are `/`-separated strings.
- Directory store (stream I/O; chunk written to a temporary file and renamed into place) and memory store.
- `zarr_os.F90`: directory listing through `opendir`/`readdir`/`closedir` (`FindFirstFile`/`FindNextFile` on Windows), recursive delete. `mkdir` and `rename` come from zip-fortran's `zip_os`.
- `zarr_array` with the `bytes` codec (v3) or no compressor (v2): read and write of whole arrays and hyperslabs; missing chunks read as the fill value; partial-chunk writes as read-modify-write; v2 `order: "F"`; endianness; all core numeric types and `bool`.
- `write_empty_chunks` behaviour as in zarr-python (default off: a chunk equal to the fill value is not written, and is deleted if it exists).
- `zarr_group`: create, open, nested paths, attributes; implicit groups (v2 stores without `.zgroup`) are readable.
- Typed layer: `scripts/gen_typed.py` and `src/zarr_array_typed.f90`. Confirm early that assumed-rank type-bound generics compile on gfortran 16 and ifx.
- Freeze the API style (shape order, 1-based `start`/`count`, `stat`/`errmsg`, constructors) as the target for the rest of the work.

**Done when:** every uncompressed fixture (v2 and v3, each numeric type, ranks 0 to 4, edge chunks, missing chunks, both endiannesses, C and F order) reads with the expected values, and `pixi run -e py interop` shows zarr-python reading Fortran-written stores with the right values, shapes, fill values, attributes and dimension names.

### Phase 3: Codecs

- Codec framework: the three v3 codec kinds (array→array, array→bytes, bytes→bytes), a pipeline per array, and a registry by name. v2's `compressor` and `filters` are mapped onto the same pipeline. Codecs hold no global mutable state, so chunks can later be decoded in parallel.
- `transpose` (v3).
- `gzip` (v3 and v2) and `zlib` (v2): gzip/zlib framing, CRC-32 and Adler-32 checks around zip-fortran's DEFLATE.
- `zstd` (v3 extension and v2): zip-fortran's encoder and decoder, including frames without a content size and with checksums.
- `crc32c` (v3): table-driven CRC-32C (Castagnoli).
- `blosc` (v3 and v2; c-blosc 1.x frame format): decode with `lz4`, `lz4hc`, `blosclz`, `zlib` and `zstd` inner codecs, byte shuffle and bit shuffle, split blocks and memcpy'd frames; encode with at least `lz4` and `zstd` plus both shuffles. LZ4 block format and BloscLZ written here.
- Fuzz tests: random corruptions and truncations of valid chunks for every decoder must return an error, never crash or read out of bounds (run under `-fcheck=all`).

**Done when:** a fixture matrix (codec × data type × format, including zarr-python 3's defaults and the Blosc/LZ4 default that zarr-python 2 used) reads correctly; zarr-python reads Fortran-compressed output for every codec and setting; fuzz tests pass in the checked build.

Compressed bytes are compared through decompression only: zip-fortran's DEFLATE and zstd output are valid but not byte-identical to zlib's or libzstd's.

### Phase 4: Sharding, consolidated metadata, more stores

- `sharding_indexed` (v3): read the shard index with one ranged read (index at `start` or `end`, its own codecs, normally `bytes` + `crc32c`), then only the inner chunks a selection needs; empty inner chunks (index entries of all ones); nested codec pipelines. Writing: whole shards, and read-modify-write for partial shards.
- Consolidated metadata: v2 `.zmetadata`, and zarr-python's `consolidated_metadata` in a v3 root `zarr.json`. Read both; write both (optional on create, and a `zarr_consolidate` routine).
- Group membership and deletion: list children; delete an array or group; `overwrite` on create.
- ZIP store over zip-fortran: read, and write (stored entries, as zarr-python's `ZipStore` does).

**Done when:** sharded fixtures (index at start and end, with and without crc32c, partial shards, empty inner chunks) read correctly and selections read only the bytes they need (checked with a counting test store); Fortran-written sharded and consolidated stores and ZIP stores open in zarr-python.

### Phase 5: Breadth

- Data types: `float16`, raw bits `r<N>`, strings (v3 `string` with `vlen-utf8`, v2 `<U`/`|S` fixed-length and `|O` with VLenUTF8), and `numpy.datetime64`/`timedelta64` as `int64` with their units.
- Converting reads and writes between numeric kinds (for example `uint16` data into `integer(int32)`, `int16` into `real(real64)`), with an error on out-of-range values.
- The numcodecs filters that real datasets use (`delta`, `fixedscaleoffset`, `shuffle`, `packbits`; as v2 filters and as `numcodecs.*` codecs in v3), chosen by what turns up in the fixture survey.
- Cross-implementation check with [zarr_implementations](https://github.com/zarr-developers/zarr_implementations): add zarr-fortran as a reader and writer.

**Done when:** each addition has fixtures from zarr-python and passes interop both ways.

### Phase 6: Performance and release

- Decode straight into the user's array when a chunk lies entirely inside the selection and needs no transposition; reuse chunk buffers instead of allocating per chunk; an optional cache of decoded chunks for repeated hyperslab reads.
- Optional OpenMP parallelism over chunks for reading and writing (fpm `openmp` metapackage), off by default.
- Benchmarks against zarr-python (and tensorstore if available) for read and write with each common codec: `pixi run -e bench bench`, results in `doc/performance.md`.
- Documentation: user guide, FORD API reference (published to GitHub Pages), runnable examples (run in CI), logo.
- Coverage on Codecov; publish to the fpm registry.

---

## Testing

| Layer | How |
|---|---|
| Unit | `fpm test` programs per module: dtype, JSON fill values, metadata, chunk geometry, each codec, stores. No Python or network needed. |
| Fixtures | `test/data/{v2,v3}/*.zarr`, written by `scripts/make_test_data.py` with zarr-python and committed. Every fixture's values come from a formula of the index (for example `value = linear_index` cast to the type, with chosen chunks left unwritten), so tests compute the expected values instead of storing them. |
| Interop | `pixi run -e py interop`: Fortran example programs write stores that zarr-python checks; zarr-python writes randomly generated configurations (shape, chunks, type, codecs, format; fixed seed) that Fortran reads and writes back for Python to compare. |
| Robustness | Fuzzed chunk data and metadata for every decoder and parser, run in the `-fcheck=all` build. |
| Checked build | `pixi run test-checked`: runtime checks, FPE traps, `-Werror`. |
| Coverage | gcovr over `src/` from the tests plus the interop run, uploaded to Codecov. |

## CI

GitHub Actions with `prefix-dev/setup-pixi` (`locked: true`), as in protobuf-fortran:

- **test** (matrix: `default` on ubuntu, macos, windows; `ifx` on ubuntu): `pixi run -e <env> test`, release profile tests, `test-checked` (gfortran), examples. The ubuntu `default` job also runs coverage and uploads to Codecov.
- **interop** (ubuntu, `py`): round trips with zarr-python in both directions.
- **generated** (ubuntu, `py`): `pixi run -e py test-data` and `pixi run -e py gen-typed`, then `git diff --exit-code`, so fixtures and the typed layer are never stale.
- **docs** (ubuntu): FORD build; deploy to `gh-pages` from the default branch.

---

## Risks and mitigations

| Risk | Impact | Mitigation |
|---|---|---|
| json-fortran's default integer kind is `int32` | Shapes, chunk offsets and `int64` fill values outside the `int32` range would not be exact | **Solved:** json-fortran is pinned to commit `7f59989`, which adds fpm features for its kind options, and used with `features = ["int64"]`; switch the pin to its tag once released. Earlier, the dependency entry's `preprocess.cpp.macros = ["INT64"]` worked too, but fpm 0.14.0 then fetched json-fortran from git on every build (its `build/cache.toml` does not store `preprocess`, while its change check compares it), so builds needed the network; features are stored in the cache and fetched once. Every `int64` value, including -2⁶³, parses and prints back exactly; reals print with 17 significant digits, so `float64` round-trips. A compile-time check in `zarr_json` stops the build if json-fortran has smaller integers (for example when a project lists json-fortran itself without the feature: fpm builds one copy and the project's own entry wins), and `test_skeleton` checks the size too. Left over: a `uint64` fill value above 2⁶³−1 does not fit in `int64` (in practice only the 2⁶⁴−1 "no data" sentinel) and is reported as `ZARR_ERR_UNSUPPORTED`. |
| fpm applies `--flag` (and manifest feature flags) to dependencies too | `-Werror` in the checked build fails on warnings in json-fortran and zip-fortran | `test-checked` turns off the three warnings they trigger (`do-subscript`, `intrinsic-shadow`, `maybe-uninitialized`); re-enable once fixed upstream. |
| No unsigned integers in standard Fortran | `uint` data above the signed range appears negative | Bit-pattern semantics in the same-size kind (documented, as in protobuf-fortran), plus converting reads into a wider kind (Phase 5). |
| Directory listing has no standard Fortran API, and `struct dirent` differs between Linux, macOS and Windows | Group membership and deletion without consolidated metadata | Confine it to `zarr_os.F90` with per-platform bindings, tested on all three CI platforms. Reading and writing arrays at known paths does not need listing. |
| C-order Zarr vs column-major Fortran | Confusing API, or slow transposes | Reverse dimension order (netCDF-Fortran convention), documented prominently with examples that show zarr-python and Fortran side by side. |
| Blosc and LZ4 formats are specified mostly by their C implementations | Decoders that miss rare cases (split blocks, memcpy'd frames, bit shuffle with odd sizes) | Fixtures for each case from numcodecs, and fuzz tests. |
| Specs and zarr-python defaults move (v3 extensions, consolidated metadata not in the spec yet, string types) | Stores written by newer zarr-python fail to open | zarr-python is pinned in `pixi.lock`; upgrades go through a dedicated PR that regenerates fixtures; unknown `must_understand` extensions fail with a clear `ZARR_ERR_UNSUPPORTED`. |
| Compiler support for assumed-rank type-bound generics across gfortran and ifx | Typed API does not compile on one compiler | Check in Phase 2 before the rest of the API depends on it; fall back to generated rank-specific procedures. |
| Many small fixture files in git; Windows line-ending conversion | Large repo, corrupted fixtures on Windows | Keep fixtures tiny (a few KB each); `test/data/** binary` in `.gitattributes`. |

## Milestones

| Milestone | Contents |
|---|---|
| **v0.1** | Phases 0–2: uncompressed v2 and v3 arrays and groups, read and write |
| **v0.2** | Phase 3: reads what zarr-python writes with its default codecs (zstd, blosc, gzip) |
| **v0.5** | Phase 4: sharding, consolidated metadata, ZIP stores |
| **v1.0** | Phases 5–6: remaining data types, documentation, performance, fpm registry |

## Open questions

- Dimension order: reverse it as netCDF-Fortran does (proposed), or keep Zarr's order and transpose on every read and write?
- Default format and codecs for new arrays: v3 with `bytes` + `zstd` (proposed, matching zarr-python 3), and which zstd level?
- `uint64` fill values above 2⁶³−1: report as unsupported (proposed)?
- Should gzip/zlib framing and LZ4 go into zip-fortran instead of here?
- Package name for fpm and the umbrella module: `zarr-fortran` with `use zarr` (proposed)?
