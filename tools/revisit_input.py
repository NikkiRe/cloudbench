"""Prefix packed registered scans with their little-endian record counts."""

import argparse
import json
import struct
import sys
from bisect import bisect_right
from itertools import accumulate
from pathlib import Path


COUNT = struct.Struct('<I')
MAX_MAP_POINTS = 64 * 1024**2 // 13


def scan_counts(path):
    return counts_from_metadata(json.loads(path.read_text()), path)


def counts_from_metadata(metadata, path):
    if isinstance(metadata, dict):
        frames = metadata.get('frames')
        if not isinstance(frames, list) or not all(isinstance(frame, dict) for frame in frames):
            raise ValueError(f'{path}: expected a frames array')
        metadata = [frame.get('count') for frame in frames]
    if not isinstance(metadata, list) or not metadata:
        raise ValueError(f'{path}: expected scan counts')
    if any(type(count) is not int or count < 0 for count in metadata):
        raise ValueError(f'{path}: scan counts must be nonnegative integers')
    return metadata


def validate_capture_size(size, counts, stride):
    if any(count * stride > 64 * 1024**2 for count in counts):
        raise ValueError('a source scan exceeds 64 MiB')
    if not size or sum(counts) * stride != size:
        raise ValueError('scan counts do not match the nonempty input capture')


def capture_timing(counts, rate, timestamp_field, metadata):
    ends = list(accumulate(counts))
    if rate is not None:
        return ends, [end / rate for end in ends], lambda first: first / rate

    if not isinstance(metadata, dict):
        raise ValueError('recorded timing requires a frames array with nanosecond timestamps')
    timestamps = [frame.get(timestamp_field) for frame in metadata['frames']]
    if (any(type(stamp) is not int or not 0 <= stamp < 2**64 for stamp in timestamps) or
            any(left > right for left, right in zip(timestamps, timestamps[1:])) or
            timestamps[0] == timestamps[-1]):
        raise ValueError(f'{timestamp_field} must contain ordered nanosecond timestamps '
                         'with a positive duration')
    offset = timestamps[0]
    ready = [(stamp - offset) / 1e9 for stamp in timestamps]
    return ends, ready, lambda first: ready[bisect_right(ends, first)]


def read_frame_event(stream, previous_end, observations, with_scan=False):
    event = stream.readline().split()
    if len(event) != (4 if with_scan else 3) or event[0] != b'frame':
        raise ValueError(f'expected encoder frame event, received {b" ".join(event)!r}')
    first, end, *scan = map(int, event[1:])
    if not previous_end <= first < end <= observations:
        raise ValueError(f'invalid encoder observation range {first}..{end}')
    return first, end, scan[0] if with_scan else None


def read_scan_event(stream, previous_end, previous_scan, ends):
    first, end, scan = read_frame_event(stream, previous_end, ends[-1], with_scan=True)
    if not previous_scan < scan <= len(ends) or ends[scan - 1] != end:
        raise ValueError(f'frame event disagrees with scan boundary {scan}')
    return first, end, scan


def frame_scan_times(ends, ready, first, scan):
    """The ready times of nonempty input scans covered by this update."""
    start = bisect_right(ends, first)
    previous = ends[start - 1] if start else 0
    for index in range(start, scan):
        if ends[index] > previous:
            yield ready[index]
        previous = ends[index]


def write_scans(capture, counts, stride, output, retag_scans=None):
    total = len(counts) if retag_scans is None else retag_scans
    if not 1 <= total <= 256 * len(counts):
        raise ValueError('retag scan count must fit within 256 passes')
    tag_offset = 17 if stride == 19 else 12
    chunk = max(1, 1024**2 // stride) * stride
    with capture.open('rb') as source:
        validate_capture_size(source.seek(0, 2), counts, stride)
        for copy in range((total + len(counts) - 1) // len(counts)):
            source.seek(0)
            table = bytes((tag + copy) % 256 for tag in range(256)) if copy else None
            for count in counts[:total - copy * len(counts)]:
                output.write(COUNT.pack(count))
                remaining = count * stride
                while remaining:
                    size = min(remaining, chunk)
                    data = source.read(size)
                    if len(data) != size:
                        raise ValueError('capture ended inside a scan')
                    if table is not None:
                        data = bytearray(data)
                        data[tag_offset::stride] = data[tag_offset::stride].translate(table)
                    output.write(data)
                    remaining -= size


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('capture', type=Path)
    parser.add_argument('scan_metadata', type=Path, help='JSON counts or frames with count fields')
    parser.add_argument('--stride', type=int, choices=(13, 19), default=19)
    parser.add_argument('--retag-scans', type=int, help='synthetic stress input: emit this many scans '
                        'by replaying the capture and incrementing each tag modulo 256 per pass')
    args = parser.parse_args()
    try:
        write_scans(args.capture, scan_counts(args.scan_metadata), args.stride, sys.stdout.buffer, args.retag_scans)
    except (OSError, ValueError) as error:
        parser.exit(1, f'{error}\n')


if __name__ == '__main__':
    main()
