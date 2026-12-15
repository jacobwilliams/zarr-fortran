# Performance

zarr-fortran against zarr-python, measured with `pixi run -e py bench` on 2026-12-14.

- **Machine:** Apple M5, 10 cores, Darwin 27.0.0.
- **zarr-fortran:** GNU Fortran (conda-forge gcc 16.2.0-8) 16.2.0, fpm 0.14.0's release profile.
- **zarr-python:** 3.4.2 with numcodecs 0.17.1, NumPy 2.5.5, Python 3.13.18.

## Method

- **Array:** float32, shape 64 × 512 × 512 (64 MiB), chunks 16 × 128 × 128 (1 MiB), Zarr v3, in a directory on the local disk.
- **Data:** a smooth field plus noise in the low-order bits, so the low bytes of each value do not compress well.
- **Same bytes for both:** zarr-python creates each array. Both libraries write into copies of it, and both read the store zarr-python wrote.
- **Checked:** zarr-python reads back what zarr-fortran wrote, and every read must give the right values.
- **Timing:** the fastest of 5 runs (50 for the box), timing only the write or read call. Each measurement runs in a fresh process. Reads come from the operating system's file cache, so they measure decoding, not the disk.
- **Threads:** zarr-fortran uses one thread. zarr-python is measured both at its defaults, which run chunks concurrently, and limited to one thread (`async.concurrency`, `threading.max_workers` and `codec_pipeline.max_workers` set to 1; Blosc without threads).

## Whole array

MiB per second of uncompressed data (higher is faster). "× 1 thread" is zarr-fortran's speed divided by zarr-python's on one thread. "Stored" is the size of the chunks each library wrote, as a share of the data.

| Codecs | Stored: Fortran | Python | Write: Fortran | Python, 1 thread | Python | × 1 thread | Read: Fortran | Python, 1 thread | Python | × 1 thread |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| no compression | 100.0% | 100.0% | 2,808 | 1,767 | 3,379 | 1.59 | 4,186 | 2,792 | 4,762 | 1.50 |
| zstd level 0 (the default) | 89.0% | 90.7% | 314 | 580 | 1,697 | 0.54 | 640 | 922 | 3,006 | 0.69 |
| gzip level 5 | 89.0% | 89.2% | 68 | 43 | 241 | 1.57 | 245 | 264 | 1,044 | 0.93 |
| blosc lz4, level 5, shuffle | 74.3% | 73.9% | 331 | 772 | 2,131 | 0.43 | 997 | 1,139 | 3,107 | 0.88 |
| blosc zstd, level 5, bitshuffle | 67.4% | 67.5% | 153 | 221 | 875 | 0.70 | 919 | 928 | 2,834 | 0.99 |
| zstd level 0 inside 8 MiB shards | 89.0% | 90.7% | 320 | 589 | 1,968 | 0.54 | 618 | 843 | 2,485 | 0.73 |

## A box across chunks

Reading an 8 × 100 × 100 box that touches 8 chunks, in milliseconds (lower is faster).

| Codecs | Fortran | Python, 1 thread | Python | × 1 thread |
|---|--:|--:|--:|--:|
| no compression | 0.87 | 1.69 | 0.89 | 1.94 |
| zstd level 0 (the default) | 11.02 | 7.51 | 2.09 | 0.68 |
| gzip level 5 | 31.45 | 28.78 | 6.35 | 0.91 |
| blosc lz4, level 5, shuffle | 6.72 | 5.95 | 1.94 | 0.89 |
| blosc zstd, level 5, bitshuffle | 7.29 | 7.28 | 2.27 | 1.00 |
| zstd level 0 inside 8 MiB shards | 10.32 | 8.12 | 2.45 | 0.79 |
