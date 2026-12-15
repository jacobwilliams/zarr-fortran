"""Benchmark zarr-fortran against zarr-python and write doc/performance.md.

    python -I scripts/bench.py OUTPUT_DIR [--repeats N] [--doc doc/performance.md]

For every case, zarr-python creates an empty 3-D float32 array; both
libraries then write the same data into copies of it, and both read the
store zarr-python wrote. So the metadata, the codecs and the bytes read are
the same for both. Every measurement runs in a fresh process:
`bench/bench.f90` (fpm's release profile) for Fortran, and this script with
`--worker` for zarr-python. Each library is measured twice: limited to one
thread, and at its defaults (which use threads). Each time is the fastest of
the repeats; only the write or read call is timed.
"""

import argparse
import datetime
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

SHAPE = (64, 512, 512)        # zarr order (z, y, x); 64 MiB of float32
CHUNKS = (16, 128, 128)       # 1 MiB chunks
SHARDS = (32, 256, 256)       # 8 chunks a shard
BOX = (slice(10, 18), slice(37, 137), slice(211, 311))  # 8 x 100 x 100: 2 x 2 x 2 chunks
PART_REPEATS = 50


def cases():
    """Name, description and zarr-python create_array arguments of each case."""
    from zarr.codecs import BloscCodec, GzipCodec, ZstdCodec
    return [
        ('none', 'no compression', dict(compressors=None)),
        ('zstd', 'zstd level 0 (the default)', dict(compressors=ZstdCodec(level=0))),
        ('gzip', 'gzip level 5', dict(compressors=GzipCodec(level=5))),
        ('blosc-lz4', 'blosc lz4, level 5, shuffle', dict(compressors=BloscCodec(cname='lz4', clevel=5, shuffle='shuffle'))),
        ('blosc-zstd', 'blosc zstd, level 5, bitshuffle', dict(compressors=BloscCodec(cname='zstd', clevel=5, shuffle='bitshuffle'))),
        ('sharded-zstd', 'zstd level 0 inside 8 MiB shards', dict(compressors=ZstdCodec(level=0), shards=SHARDS)),
    ]


def data():
    """The test data: a smooth field plus low-order noise, as bench.f90 computes it."""
    import numpy as np
    k = np.arange(SHAPE[0], dtype=np.int64)[:, None, None]
    j = np.arange(SHAPE[1], dtype=np.int64)[None, :, None]
    i = np.arange(SHAPE[2], dtype=np.int64)[None, None, :]
    v = np.sin(0.01 * i) * np.cos(0.02 * j) + 0.001 * k + 0.00001 * ((i * 7919 + j * 104729 + k * 1299709) % 1000)
    return v.astype(np.float32)


# ---- the zarr-python side (runs in its own process) --------------------------

def worker(threads, mode, path, repeats):
    """Time one operation with zarr-python; print fastest, median, checksum."""
    import numpy as np
    import zarr
    from numcodecs import blosc
    if threads == 1:
        zarr.config.set({'async.concurrency': 1, 'threading.max_workers': 1, 'codec_pipeline.max_workers': 1})
        blosc.use_threads = False
    arr = zarr.open_array(path, mode='r+')
    times = []
    if mode == 'write':
        x = data()
        for _ in range(repeats):
            t = time.perf_counter()
            arr[...] = x
            times.append(time.perf_counter() - t)
    else:
        sel = Ellipsis if mode == 'read' else BOX
        for _ in range(repeats):
            t = time.perf_counter()
            x = arr[sel]
            times.append(time.perf_counter() - t)
    print(f'{min(times):.6e} {statistics.median(times):.6e} {np.sum(x, dtype=np.float64):.16e}')


# ---- the driver ----------------------------------------------------------------

def run(cmd, threads=0):
    """Run a measurement (on one thread, or 0 for the default); return (fastest, median, checksum)."""
    env = dict(os.environ)
    env.pop('OMP_NUM_THREADS', None)
    if threads:
        env['OMP_NUM_THREADS'] = str(threads)
    done = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if done.returncode != 0:
        raise SystemExit(f'failed: {" ".join(cmd)}\n{done.stdout}{done.stderr}')
    out = done.stdout.split()
    return float(out[0]), float(out[1]), float(out[2])


def fortran_binary():
    """Build the benchmark (release profile) and return its path."""
    out = subprocess.run(['fpm', 'run', '--example', 'bench', '--profile', 'release', '--runner', 'echo'],
                         check=True, capture_output=True, text=True).stdout
    return out.strip().splitlines()[-1]


def store_bytes(path):
    """Bytes in the chunk files of a store (not its metadata)."""
    return sum(f.stat().st_size for f in Path(path).rglob('*') if f.is_file() and f.name != 'zarr.json')


def machine():
    """A one-line description of the CPU."""
    try:
        if sys.platform == 'darwin':
            cpu = subprocess.run(['sysctl', '-n', 'machdep.cpu.brand_string'], capture_output=True, text=True).stdout.strip()
        else:
            cpu = next(l.split(':', 1)[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name'))
    except Exception:
        cpu = platform.processor() or 'unknown CPU'
    return f'{cpu}, {os.cpu_count()} cores, {platform.system()} {platform.release()}'


def first_line(cmd):
    """First line of a command's output."""
    return subprocess.run(cmd, capture_output=True, text=True).stdout.splitlines()[0]


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('out', nargs='?', help='directory for the stores (replaced)')
    p.add_argument('--repeats', type=int, default=5, help='repeats of each whole-array write and read')
    p.add_argument('--doc', default='doc/performance.md', help='the report to write')
    p.add_argument('--worker', nargs=4, metavar=('THREADS', 'MODE', 'PATH', 'REPEATS'), help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.worker:
        threads, mode, path, repeats = args.worker
        worker(int(threads), mode, path, int(repeats))
        return
    if not args.out:
        p.error('the output directory is required')

    import numpy as np
    import numcodecs
    import zarr

    out = Path(args.out)
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    fortran = fortran_binary()
    me = [sys.executable, '-I', __file__]
    x = data()
    want = float(np.sum(x, dtype=np.float64))
    want_box = float(np.sum(x[BOX], dtype=np.float64))
    # the box in Fortran order, 1-based
    start = [BOX[2].start + 1, BOX[1].start + 1, BOX[0].start + 1]
    count = [BOX[2].stop - BOX[2].start, BOX[1].stop - BOX[1].start, BOX[0].stop - BOX[0].start]
    nbytes = x.nbytes
    results = []

    for name, description, kwargs in cases():
        print(f'{name}: ', end='', flush=True)
        base = out / name
        zarr.create_array(store=str(base / 'python.zarr'), shape=SHAPE, chunks=CHUNKS, dtype='float32',
                          fill_value=0, zarr_format=3, **kwargs)
        for copy in ('fortran.zarr', 'fortran1.zarr', 'python1.zarr'):
            shutil.copytree(base / 'python.zarr', base / copy)
        r = dict(name=name, description=description)

        # writes: each into its own copy of the empty array
        r['write_fortran1'] = run([fortran, 'write', str(base / 'fortran1.zarr'), str(args.repeats)], threads=1)
        r['write_fortran'] = run([fortran, 'write', str(base / 'fortran.zarr'), str(args.repeats)])
        r['write_python1'] = run(me + ['--worker', '1', 'write', str(base / 'python1.zarr'), str(args.repeats)])
        r['write_python'] = run(me + ['--worker', '0', 'write', str(base / 'python.zarr'), str(args.repeats)])
        for copy in ('fortran.zarr', 'fortran1.zarr'):
            got = zarr.open_array(str(base / copy), mode='r')[...]
            if not np.allclose(got, x, rtol=1e-6, atol=0):
                raise SystemExit(f'{name}: zarr-python reads different values from the array Fortran wrote ({copy})')

        # reads: of the store zarr-python wrote
        src = str(base / 'python.zarr')
        r['read_fortran1'] = run([fortran, 'read', src, str(args.repeats)], threads=1)
        r['read_fortran'] = run([fortran, 'read', src, str(args.repeats)])
        r['read_python1'] = run(me + ['--worker', '1', 'read', src, str(args.repeats)])
        r['read_python'] = run(me + ['--worker', '0', 'read', src, str(args.repeats)])
        box = [str(v) for v in start + count]
        r['part_fortran1'] = run([fortran, 'part', src, str(PART_REPEATS)] + box, threads=1)
        r['part_fortran'] = run([fortran, 'part', src, str(PART_REPEATS)] + box)
        r['part_python1'] = run(me + ['--worker', '1', 'part', src, str(PART_REPEATS)])
        r['part_python'] = run(me + ['--worker', '0', 'part', src, str(PART_REPEATS)])
        for key in ('read_fortran1', 'read_fortran', 'read_python1', 'read_python'):
            if not np.isclose(r[key][2], want, rtol=1e-9):
                raise SystemExit(f'{name}: {key} read the wrong values (sum {r[key][2]}, want {want})')
        for key in ('part_fortran1', 'part_fortran', 'part_python1', 'part_python'):
            if not np.isclose(r[key][2], want_box, rtol=1e-9):
                raise SystemExit(f'{name}: {key} read the wrong box (sum {r[key][2]}, want {want_box})')
        r['stored'] = store_bytes(base / 'python.zarr')
        r['stored_fortran'] = store_bytes(base / 'fortran.zarr')
        results.append(r)
        print('done', flush=True)

    info = dict(
        date=datetime.date.today().isoformat(),
        machine=machine(),
        gfortran=first_line(['gfortran', '--version']),
        fpm=first_line(['fpm', '--version']).split(':')[-1].split(',')[0].strip(),
        python=platform.python_version(),
        zarr=zarr.__version__, numcodecs=numcodecs.__version__, numpy=np.__version__,
        repeats=args.repeats, part_repeats=PART_REPEATS, nbytes=nbytes, cores=os.cpu_count())
    (out / 'results.json').write_text(json.dumps(dict(info=info, results=results), indent=1))
    Path(args.doc).parent.mkdir(parents=True, exist_ok=True)
    Path(args.doc).write_text(report(info, results))
    print(f'wrote {args.doc} and {out / "results.json"}')


def report(info, results):
    """The Markdown report."""
    mib = info['nbytes'] / 2**20

    def rate(t):
        return f'{mib / t[0]:,.0f}'

    def ms(t):
        return f'{1000 * t[0]:.2f}'

    def ratio(a, b):
        return f'{b[0] / a[0]:.2f}'

    def row(r, op, show):
        """The cells of one operation: one thread, then the defaults."""
        f1, p1, f, p = (r[f'{op}_{who}'] for who in ('fortran1', 'python1', 'fortran', 'python'))
        return f'| {show(f1)} | {show(p1)} | {ratio(f1, p1)} | {show(f)} | {show(p)} | {ratio(f, p)} |'

    head = '| 1 thread: Fortran | Python | × | Defaults: Fortran | Python | × |'
    rule = '--:|--:|--:|--:|--:|--:|'
    lines = [
        '# Performance',
        '',
        f'zarr-fortran against zarr-python, measured with `pixi run -e py bench` on {info["date"]}.',
        '',
        f'- **Machine:** {info["machine"]}.',
        f'- **zarr-fortran:** {info["gfortran"]}, fpm {info["fpm"]}\'s release profile, with OpenMP.',
        f'- **zarr-python:** {info["zarr"]} with numcodecs {info["numcodecs"]}, NumPy {info["numpy"]}, Python {info["python"]}.',
        '',
        '## Method',
        '',
        f'- **Array:** float32, shape {SHAPE[0]} × {SHAPE[1]} × {SHAPE[2]} ({mib:.0f} MiB), '
        f'chunks {CHUNKS[0]} × {CHUNKS[1]} × {CHUNKS[2]} (1 MiB), Zarr v3, in a directory on the local disk.',
        '- **Data:** a smooth field plus noise in the low-order bits, so the low bytes of each value do not compress well.',
        '- **Same bytes for both:** zarr-python creates each array. Both libraries write into copies of it, and both read the store zarr-python wrote.',
        '- **Checked:** zarr-python reads back what zarr-fortran wrote, and every read must give the right values.',
        f'- **Timing:** the fastest of {info["repeats"]} runs ({info["part_repeats"]} for the box), timing only the write or read call. '
        'Each measurement runs in a fresh process. Reads come from the operating system\'s file cache, so they measure decoding, not the disk.',
        '- **Threads:** each library is measured on one thread and at its defaults. '
        f'zarr-fortran\'s default is an OpenMP thread for each of the {info["cores"]} cores (`OMP_NUM_THREADS=1` for one thread). '
        'zarr-python\'s defaults run chunks concurrently; for one thread, `async.concurrency`, `threading.max_workers` and '
        '`codec_pipeline.max_workers` are set to 1, and Blosc runs without threads.',
        '- **×** is zarr-fortran\'s speed divided by zarr-python\'s: above 1, zarr-fortran is faster.',
        '',
        '## Writing the whole array',
        '',
        'MiB per second of uncompressed data (higher is faster). "Stored" is the size of the chunks each library wrote, as a share of the data.',
        '',
        '| Codecs | Stored: Fortran | Python ' + head,
        '|---|--:|--:|' + rule,
    ]
    for r in results:
        lines.append(f'| {r["description"]} | {100 * r["stored_fortran"] / info["nbytes"]:.1f}% '
                     f'| {100 * r["stored"] / info["nbytes"]:.1f}% ' + row(r, 'write', rate))
    lines += [
        '',
        '## Reading the whole array',
        '',
        'MiB per second (higher is faster).',
        '',
        '| Codecs ' + head,
        '|---|' + rule,
    ]
    for r in results:
        lines.append(f'| {r["description"]} ' + row(r, 'read', rate))
    lines += [
        '',
        '## Reading a box across chunks',
        '',
        'An 8 × 100 × 100 box that touches 8 chunks, in milliseconds (lower is faster).',
        '',
        '| Codecs ' + head,
        '|---|' + rule,
    ]
    for r in results:
        lines.append(f'| {r["description"]} ' + row(r, 'part', ms))
    lines.append('')
    return '\n'.join(lines)


if __name__ == '__main__':
    main()
