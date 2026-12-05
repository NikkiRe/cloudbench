"""Replay a registered capture at its original scan boundaries."""

import argparse
import csv
import json
import math
import os
import statistics
import struct
import sys
from pathlib import Path

from map_quality import XYZ_TAG, compare, load_points
from map_replay import FUSED_FIELDS, HEADER, run_codec


COUNT = struct.Struct('<I')


def scan_counts(metadata, path):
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


def pack_scans(data, counts, stride):
    if any(count * stride > 64 * 1024**2 for count in counts):
        raise ValueError('a source scan exceeds 64 MiB')
    if not data or sum(counts) * stride != len(data):
        raise ValueError('scan counts do not match the nonempty input capture')
    offset = 0
    with memoryview(data) as rows:
        framed = bytearray(len(data) + COUNT.size * len(counts))
        target = 0
        for count in counts:
            size = stride * count
            COUNT.pack_into(framed, target, count)
            target += COUNT.size
            framed[target:target + size] = rows[offset:offset + size]
            offset += size
            target += size
    return framed


def wire_metrics(wire):
    offset = points = network = frames = 0
    while offset < len(wire):
        magic, _, _, _, _, width, original, kept, payload = HEADER.unpack_from(wire, offset)
        if magic != b'CLD\x01' or width != XYZ_TAG.size or kept != original:
            raise ValueError(f'invalid map update header at {offset}')
        size = HEADER.size + payload
        points += kept
        # IPv4/TCP data headers plus one modeled reverse ACK per segment.
        network += size + 80 * ((size + 1459) // 1460)
        frames += 1
        offset += size
    if offset != len(wire):
        raise ValueError('incomplete map update payload')
    return points, network, frames


def replay(args, framed, radius):
    encode = [args.cloudrevisit.resolve(), str(args.stride), str(radius), str(args.grid_mm),
              str(args.scans_per_frame)]
    if args.align and radius:
        encode.append('--align')
    decode = [args.cloudstream.resolve(), 'decode', 'map']
    timings = []
    peaks = []
    for _ in range(args.repeats):
        wire, seconds, rss = run_codec(encode, framed, args.measure_rss)
        timings.append(seconds)
        if rss is not None:
            peaks.append(rss)
    restored, decoded_seconds, decoded_rss = run_codec(decode, wire, args.measure_rss)
    return wire, restored, statistics.median(timings), decoded_seconds, max(peaks, default=None), decoded_rss


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cloudrevisit', type=Path)
    parser.add_argument('cloudstream', type=Path)
    parser.add_argument('capture', type=Path, help='packed registered observations')
    parser.add_argument('scan_metadata', type=Path, help='JSON counts or frames with count fields')
    parser.add_argument('--stride', type=int, choices=(13, 19), default=19)
    parser.add_argument('--radius-mm', type=int, nargs='+', default=[0])
    parser.add_argument('--grid-mm', type=int, default=0)
    parser.add_argument('--scans-per-frame', type=int, default=1)
    parser.add_argument('--align', action='store_true', help='fit a translation when radius is positive')
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--measure-rss', action='store_true')
    parser.add_argument('--fused-reference', type=Path)
    parser.add_argument('--reference-stride', type=int, choices=(13, 19), default=13)
    parser.add_argument('--tolerance-m', type=float, default=0.0)
    args = parser.parse_args()
    if args.repeats <= 0 or not 0 <= args.grid_mm <= 2**28:
        parser.error('repeats must be positive and grid-mm between 0 and 2^28')
    if not 1 <= args.scans_per_frame < 2**32:
        parser.error('scans-per-frame must be a positive unsigned 32-bit integer')
    if any(not 0 <= radius < 2**32 for radius in args.radius_mm):
        parser.error('radius-mm must be an unsigned 32-bit integer')
    if not math.isfinite(args.tolerance_m) or args.tolerance_m < 0:
        parser.error('tolerance-m must be finite and nonnegative')
    if not args.fused_reference and (args.tolerance_m or args.reference_stride != 13):
        parser.error('reference options require --fused-reference')
    if args.measure_rss and (not hasattr(os, 'wait4') or
                             not (sys.platform.startswith('linux') or sys.platform == 'darwin')):
        parser.error('measure-rss requires Linux or macOS with wait4')
    try:
        counts = scan_counts(json.loads(args.scan_metadata.read_text()), args.scan_metadata)
        framed = pack_scans(args.capture.read_bytes(), counts, args.stride)
        reference = (load_points(args.fused_reference, args.reference_stride)
                     if args.fused_reference else None)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if reference == []:
        parser.error('fused-reference must be nonempty')
    if reference is not None and args.tolerance_m:
        reference.sort()

    writer = csv.writer(sys.stdout)
    header = ['scans', 'scans_per_frame', 'observed', 'radius_mm', 'grid_mm', 'align', 'map_points',
              'wire_frames', 'app_bytes', 'network_bytes', 'network_bits_per_observation',
              'network_mbps_at_60k', 'network_mbps_at_1m',
              'encode_cli_mpps', 'decode_cli_mpps']
    if args.measure_rss:
        header += ['encode_peak_rss_mib', 'decode_peak_rss_mib']
    if reference is not None:
        header += ['tolerance_m', *FUSED_FIELDS, 'collision_fraction']
    writer.writerow(header)
    observed = sum(counts)
    for radius in args.radius_mm:
        wire, restored, encoded, decoded, send_rss, recv_rss = replay(args, framed, radius)
        points, network, frames = wire_metrics(wire)
        if len(restored) != XYZ_TAG.size * points:
            raise ValueError('decoded map count disagrees with transmitted updates')
        bits = 8 * network / observed
        row = [len(counts), args.scans_per_frame, observed, radius, args.grid_mm,
               int(args.align and radius != 0), points, frames,
               len(wire), network, bits, bits * 0.06, bits, observed / encoded / 1e6,
               points / decoded / 1e6]
        if args.measure_rss:
            row += [send_rss, recv_rss]
        if reference is not None:
            actual = list(XYZ_TAG.iter_unpack(restored))
            if len(set(actual)) != points:
                raise ValueError('decoded map contains duplicate XYZ+tag')
            quality = compare(reference, sorted(actual) if args.tolerance_m else actual,
                              args.tolerance_m)
            collisions = (quality['missing'] + quality['extra']) / len(reference)
            row += [args.tolerance_m, *(quality[field] for field in FUSED_FIELDS),
                    collisions]
        writer.writerow(row)
        sys.stdout.flush()


if __name__ == '__main__':
    main()
