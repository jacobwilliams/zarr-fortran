# Performance

zarr-fortran against zarr-python, measured with `pixi run -e py bench` on 2026-12-14.

- **Machine:** Apple M5, 10 cores, Darwin 27.0.0.
- **zarr-fortran:** GNU Fortran (conda-forge gcc 16.2.0-8) 16.2.0, fpm 0.14.0's release profile, with OpenMP.
- **zarr-python:** 3.4.2 with numcodecs 0.17.1, NumPy 2.5.5, Python 3.13.18.

## Method

- **Array:** float32, shape 64 × 512 × 512 (64 MiB), chunks 16 × 128 × 128 (1 MiB), Zarr v3, in a directory on the local disk.
- **Data:** a smooth field plus noise in the low-order bits, so the low bytes of each value do not compress well.
- **Same bytes for both:** zarr-python creates each array. Both libraries write into copies of it, and both read the store zarr-python wrote.
- **Checked:** zarr-python reads back what zarr-fortran wrote, and every read must give the right values.
- **Timing:** the fastest of 5 runs (50 for the box), timing only the write or read call. Each measurement runs in a fresh process. Reads come from the operating system's file cache, so they measure decoding, not the disk.
- **Threads:** each library is measured on one thread and at its defaults. zarr-fortran's default is an OpenMP thread for each of the 10 cores (`OMP_NUM_THREADS=1` for one thread). zarr-python's defaults run chunks concurrently; for one thread, `async.concurrency`, `threading.max_workers` and `codec_pipeline.max_workers` are set to 1, and Blosc runs without threads.
- **×** is zarr-fortran's speed divided by zarr-python's: above 1, zarr-fortran is faster.

## Writing the whole array

MiB per second of uncompressed data (higher is faster). "Stored" is the size of the chunks each library wrote, as a share of the data.

| Codecs | Stored: Fortran | Python | 1 thread: Fortran | Python | × | Defaults: Fortran | Python | × |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no compression | 100.0% | 100.0% | 3,857 | 1,840 | 2.10 | 8,002 | 3,864 | 2.07 |
| zstd level 0 (the default) | 89.0% | 90.7% | 433 | 614 | 0.71 | 2,226 | 2,095 | 1.06 |
| gzip level 5 | 89.0% | 89.2% | 71 | 44 | 1.60 | 413 | 260 | 1.59 |
| blosc lz4, level 5, shuffle | 74.3% | 73.9% | 767 | 797 | 0.96 | 3,606 | 2,368 | 1.52 |
| blosc zstd, level 5, bitshuffle | 67.4% | 67.5% | 172 | 239 | 0.72 | 856 | 1,038 | 0.82 |
| zstd level 0 inside 8 MiB shards | 89.0% | 90.7% | 430 | 625 | 0.69 | 2,065 | 2,079 | 0.99 |

## Reading the whole array

MiB per second (higher is faster).

| Codecs | 1 thread: Fortran | Python | × | Defaults: Fortran | Python | × |
|---|--:|--:|--:|--:|--:|--:|
| no compression | 6,619 | 2,915 | 2.27 | 14,223 | 4,975 | 2.86 |
| zstd level 0 (the default) | 994 | 958 | 1.04 | 4,733 | 3,239 | 1.46 |
| gzip level 5 | 273 | 271 | 1.01 | 1,632 | 1,108 | 1.47 |
| blosc lz4, level 5, shuffle | 1,545 | 1,200 | 1.29 | 7,361 | 3,309 | 2.22 |
| blosc zstd, level 5, bitshuffle | 1,198 | 976 | 1.23 | 5,805 | 3,215 | 1.81 |
| zstd level 0 inside 8 MiB shards | 921 | 905 | 1.02 | 4,202 | 2,625 | 1.60 |

## Reading a box across chunks

An 8 × 100 × 100 box that touches 8 chunks, in milliseconds (lower is faster).

| Codecs | 1 thread: Fortran | Python | × | Defaults: Fortran | Python | × |
|---|--:|--:|--:|--:|--:|--:|
| no compression | 0.41 | 1.64 | 4.00 | 0.30 | 0.88 | 2.91 |
| zstd level 0 (the default) | 6.95 | 7.25 | 1.04 | 1.69 | 2.00 | 1.18 |
| gzip level 5 | 27.81 | 27.98 | 1.01 | 6.08 | 6.37 | 1.05 |
| blosc lz4, level 5, shuffle | 4.08 | 5.63 | 1.38 | 1.07 | 1.90 | 1.77 |
| blosc zstd, level 5, bitshuffle | 5.62 | 7.07 | 1.26 | 1.55 | 2.19 | 1.42 |
| zstd level 0 inside 8 MiB shards | 7.10 | 7.76 | 1.09 | 1.66 | 2.31 | 1.39 |
