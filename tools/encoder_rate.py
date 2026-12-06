"""Measure complete independent, unpaced encodes of one framed capture."""
import argparse
import hashlib
import json
import struct
import subprocess
import time
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryFile


def inventory(path, stride):
    scans = observations = 0
    size = path.stat().st_size
    with path.open('rb') as capture:
        while header := capture.read(4):
            if len(header) != 4:
                raise ValueError('incomplete scan count')
            count, = struct.unpack('<I', header)
            if count * stride > size - capture.tell():
                raise ValueError('incomplete records in framed capture')
            capture.seek(count * stride, 1)
            observations += count
            scans += 1
    if not observations:
        raise ValueError('empty capture')
    return scans, observations


def measure(encoder, capture, options, workers, repeats):
    if not options or options[0] not in ('13', '19'):
        raise ValueError('pass the encoder stride (13 or 19) and its options after the capture')
    scans, points = inventory(capture, int(options[0]))
    trials = []
    digest = None
    for _ in range(repeats):
        with ExitStack() as stack:
            sources = [stack.enter_context(capture.open('rb')) for _ in range(workers)]
            outputs = [stack.enter_context(TemporaryFile()) for _ in range(workers)]
            start = time.monotonic()
            processes = [stack.enter_context(subprocess.Popen(
                [encoder, *options], stdin=src, stdout=dst)) for src, dst in zip(sources, outputs)]
            codes = [p.wait() for p in processes]
            elapsed = time.monotonic() - start
            if any(codes):
                raise ValueError(f'encoder exited with codes {codes}')
            for dst in outputs:
                if not dst.tell():
                    raise ValueError('encoder produced no map')
                dst.seek(0)
                h = hashlib.sha256()
                while block := dst.read(1 << 20):
                    h.update(block)
                if digest is not None and digest != h.hexdigest():
                    raise ValueError('different compressed streams across workers or trials')
                digest = h.hexdigest()
            trials.append(dict(elapsed_s=elapsed, complete_replays_per_s=workers / elapsed,
                               scans_per_s=workers * scans / elapsed,
                               observations_per_s=workers * points / elapsed))
    return dict(workers=workers, scans_per_recording=scans, observations_per_recording=points,
                encoder_arguments=options, wire_sha256=digest, trials=trials)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('encoder', type=Path)
    parser.add_argument('framed_capture', type=Path)
    parser.add_argument('encoder_args', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.workers < 1 or args.repeats < 1:
        parser.error('workers and repeats must be positive')
    try:
        report = measure(args.encoder.resolve(), args.framed_capture, args.encoder_args,
                         args.workers, args.repeats)
    except (OSError, ValueError) as exc:
        parser.exit(2, f'{exc}\n')
    print(json.dumps(report, indent=2))
