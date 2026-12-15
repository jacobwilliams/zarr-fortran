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
| no compression | 100.0% | 100.0% | 3,170 | 1,681 | 1.89 | 7,012 | 3,584 | 1.96 |
| zstd level 0 (the default) | 89.0% | 90.7% | 330 | 595 | 0.55 | 1,646 | 1,893 | 0.87 |
| gzip level 5 | 89.0% | 89.2% | 68 | 43 | 1.58 | 384 | 246 | 1.56 |
| blosc lz4, level 5, shuffle | 74.3% | 73.9% | 738 | 760 | 0.97 | 3,436 | 2,186 | 1.57 |
| blosc zstd, level 5, bitshuffle | 67.4% | 67.5% | 157 | 220 | 0.71 | 741 | 896 | 0.83 |
| zstd level 0 inside 8 MiB shards | 89.0% | 90.7% | 336 | 585 | 0.57 | 1,360 | 1,890 | 0.72 |

## Reading the whole array

MiB per second (higher is faster).

| Codecs | 1 thread: Fortran | Python | × | Defaults: Fortran | Python | × |
|---|--:|--:|--:|--:|--:|--:|
| no compression | 5,839 | 2,727 | 2.14 | 12,935 | 4,433 | 2.92 |
| zstd level 0 (the default) | 775 | 911 | 0.85 | 3,647 | 2,952 | 1.24 |
| gzip level 5 | 270 | 262 | 1.03 | 1,571 | 1,029 | 1.53 |
| blosc lz4, level 5, shuffle | 1,492 | 1,095 | 1.36 | 6,883 | 3,224 | 2.14 |
| blosc zstd, level 5, bitshuffle | 1,065 | 922 | 1.16 | 4,859 | 2,603 | 1.87 |
| zstd level 0 inside 8 MiB shards | 740 | 837 | 0.88 | 3,194 | 2,492 | 1.28 |

## Reading a box across chunks

An 8 × 100 × 100 box that touches 8 chunks, in milliseconds (lower is faster).

| Codecs | 1 thread: Fortran | Python | × | Defaults: Fortran | Python | × |
|---|--:|--:|--:|--:|--:|--:|
| no compression | 0.41 | 1.69 | 4.09 | 0.33 | 0.88 | 2.70 |
| zstd level 0 (the default) | 8.98 | 7.50 | 0.83 | 2.41 | 2.03 | 0.84 |
| gzip level 5 | 28.80 | 28.78 | 1.00 | 5.78 | 6.68 | 1.16 |
| blosc lz4, level 5, shuffle | 4.17 | 5.80 | 1.39 | 1.10 | 1.93 | 1.75 |
| blosc zstd, level 5, bitshuffle | 6.60 | 7.46 | 1.13 | 1.81 | 2.27 | 1.25 |
| zstd level 0 inside 8 MiB shards | 9.14 | 8.08 | 0.88 | 2.45 | 2.42 | 0.99 |
