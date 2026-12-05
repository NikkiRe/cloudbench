"""Replay a registered capture at its original scan boundaries."""

import argparse
import csv
import math
import os
import statistics
import subprocess
import sys
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from map_quality import XYZ_TAG, compare, load_points
from map_replay import (FUSED_FIELDS, HEADER, PACKET_OVERHEAD, TCP_MSS, add_network_options,
                        run_file_codec, tcp_wire_bytes, validate_network_options)
from revisit_input import scan_counts, write_scans


def wire_metrics(path, mss=TCP_MSS, packet_overhead=PACKET_OVERHEAD):
    offset = points = network = frames = 0
    with path.open('rb') as wire:
        total = os.fstat(wire.fileno()).st_size
        while offset < total:
            header = wire.read(HEADER.size)
            if len(header) != HEADER.size:
                raise ValueError(f'truncated map update header at {offset}')
            magic, _, _, _, _, width, original, kept, payload = HEADER.unpack(header)
            if magic != b'CLD\x01' or width != XYZ_TAG.size or kept != original:
                raise ValueError(f'invalid map update header at {offset}')
            size = HEADER.size + payload
            if size > total - offset:
                raise ValueError(f'incomplete map update payload at {offset}')
            points += kept
            # IPv4/TCP data headers plus one modeled reverse ACK per segment.
            network += tcp_wire_bytes(size, mss, packet_overhead)
            frames += 1
            offset += size
            wire.seek(offset)
    return points, network, frames, total


def replay(args, framed, wire, restored, radius, grid, group):
    encode = [args.cloudrevisit.resolve(), str(args.stride), str(radius), str(grid), str(group)]
    if args.align and radius:
        encode.append('--align')
    if args.align_range_mm and radius:
        encode.append(f'--align-range-mm={args.align_range_mm}')
    if args.bcc:
        encode.append('--bcc-compact' if args.bcc_compact else '--bcc')
    decode = [args.cloudstream.resolve(), 'decode', 'map']
    timings = []
    peaks = []
    for _ in range(args.repeats):
        with framed.open('rb') as source, wire.open('wb') as target:
            seconds, rss = run_file_codec(encode, source, target, args.measure_rss)
        timings.append(seconds)
        if rss is not None:
            peaks.append(rss)
    with wire.open('rb') as source, restored.open('wb') as target:
        decoded_seconds, decoded_rss = run_file_codec(decode, source, target, args.measure_rss)
    return statistics.median(timings), decoded_seconds, max(peaks, default=None), decoded_rss


def score_map(args, restored, points, scorer, reference):
    if scorer:
        output = subprocess.check_output(
            [scorer, 'tagged', args.fused_reference, restored, str(args.tolerance_m),
             str(args.reference_stride)], text=True)
        quality = next(csv.DictReader(output.splitlines()))
        if not int(quality['reference']):
            raise ValueError('fused-reference must contain at least one point')
        if int(quality['received']) != points or int(quality['received_duplicates']):
            raise ValueError('decoded map count or uniqueness check failed')
        return quality
    actual = load_points(restored, 13)
    if len(set(actual)) != points:
        raise ValueError('decoded map contains duplicate XYZ+tag')
    return compare(reference, sorted(actual) if args.tolerance_m else actual, args.tolerance_m)


def measure(args, counts, work, scorer, reference):
    framed, wire, restored = (work / name for name in ('scans', 'wire', 'map.xyz13'))
    with framed.open('wb') as output:
        write_scans(args.capture, counts, args.stride, output)

    writer = csv.writer(sys.stdout)
    header = ['scans', 'scans_per_frame', 'observed', 'radius_mm', 'grid_mm', 'align',
              'align_range_mm', 'map_points',
              'wire_frames', 'app_bytes', 'network_bytes', 'network_bits_per_observation',
              'network_mbps_at_60k', 'network_mbps_at_1m',
              'encode_cli_mpps', 'decode_cli_mpps']
    if args.measure_rss:
        header += ['encode_peak_rss_mib', 'decode_peak_rss_mib']
    if args.fused_reference:
        header += ['tolerance_m', *FUSED_FIELDS, 'collision_fraction']
    if args.input_rate:
        header += ['input_rate', 'modeled_network_mbps']
    header += ['bcc', 'mss', 'packet_overhead_bytes', 'bcc_compact']
    writer.writerow(header)
    observed = sum(counts)
    failed = []
    for radius, grid, group in product(args.radius_mm, args.grid_mm, args.scans_per_frame):
        encoded, decoded, send_rss, recv_rss = replay(args, framed, wire, restored,
                                                      radius, grid, group)
        points, network, frames, app = wire_metrics(wire, args.mss, args.packet_overhead_bytes)
        if restored.stat().st_size != XYZ_TAG.size * points:
            raise ValueError('decoded map count disagrees with transmitted updates')
        bits = 8 * network / observed
        alignment = bool(radius and (args.align or args.align_range_mm))
        alignment_range = (args.align_range_mm or radius) if alignment else 0
        row = [len(counts), group, observed, radius, grid,
               int(alignment), alignment_range, points, frames,
               app, network, bits, bits * 0.06, bits, observed / encoded / 1e6,
               points / decoded / 1e6]
        setting = f'(grid {grid} mm, {group} scans/frame)'
        if args.measure_rss:
            row += [send_rss, recv_rss]
        if args.max_rss_mib is not None:
            for role, peak in [('encoder', send_rss), ('decoder', recv_rss)]:
                if peak > args.max_rss_mib:
                    failed.append(f'radius {radius} mm: {role} RSS {peak:.3f} MiB exceeds '
                                  f'{args.max_rss_mib:g} MiB {setting}')
        if args.fused_reference:
            quality = score_map(args, restored, points, scorer, reference)
            collisions = (int(quality['missing']) + int(quality['extra'])) / int(quality['reference'])
            if args.max_collision_fraction is not None and collisions > args.max_collision_fraction:
                failed.append(f'radius {radius} mm: collision fraction {collisions:.6g} exceeds '
                              f'{args.max_collision_fraction:g} {setting}')
            row += [args.tolerance_m, *(quality[field] for field in FUSED_FIELDS), collisions]
        if args.input_rate:
            rate = bits * args.input_rate / 1e6
            if args.max_network_mbps is not None and rate > args.max_network_mbps:
                failed.append(f'radius {radius} mm: modeled bitrate {rate:.6g} Mbit/s exceeds '
                              f'{args.max_network_mbps:g} Mbit/s {setting}')
            row += [args.input_rate, rate]
        row += [int(args.bcc), args.mss, args.packet_overhead_bytes, int(args.bcc_compact)]
        writer.writerow(row)
        sys.stdout.flush()
    return failed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cloudrevisit', type=Path)
    parser.add_argument('cloudstream', type=Path)
    parser.add_argument('capture', type=Path, help='packed registered observations')
    parser.add_argument('scan_metadata', type=Path, help='JSON counts or frames with count fields')
    parser.add_argument('--stride', type=int, choices=(13, 19), default=19)
    parser.add_argument('--radius-mm', type=int, nargs='+', default=[0])
    parser.add_argument('--grid-mm', type=int, nargs='+', default=[0],
                        help='one or more grid steps in mm')
    parser.add_argument('--bcc', action='store_true', help='use a body-centered grid')
    parser.add_argument('--bcc-compact', action='store_true',
                        help='use BCC and try a compact exact lane for collision exceptions')
    parser.add_argument('--scans-per-frame', type=int, nargs='+', default=[1],
                        help='one or more counts of scans to group in a wire frame')
    parser.add_argument('--align', action='store_true', help='fit a translation when radius is positive')
    parser.add_argument('--align-range-mm', type=int,
                        help='allow wider matches only after fitting a coherent translation')
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--measure-rss', action='store_true')
    parser.add_argument('--fused-reference', type=Path)
    parser.add_argument('--cloudquality', type=Path, help='native scorer, defaults to sibling of cloudstream')
    parser.add_argument('--reference-stride', type=int, choices=(13, 19), default=13)
    parser.add_argument('--tolerance-m', type=float, default=0.0)
    parser.add_argument('--max-collision-fraction', type=float,
                        help='fail above (missing + extra) / reference; requires a reference')
    parser.add_argument('--input-rate', type=int, help='input observations per second for the bitrate model')
    parser.add_argument('--max-network-mbps', type=float,
                        help='fail above this modeled average bitrate; requires --input-rate')
    parser.add_argument('--max-rss-mib', type=float,
                        help='fail if either codec process exceeds this peak RSS in MiB')
    add_network_options(parser)
    args = parser.parse_args()
    args.bcc = args.bcc or args.bcc_compact
    validate_network_options(parser, args)
    if args.repeats <= 0 or any(not 0 <= grid <= 2**28 for grid in args.grid_mm):
        parser.error('repeats must be positive and grid-mm between 0 and 2^28')
    if args.bcc and any(not grid or grid % 2 for grid in args.grid_mm):
        parser.error('a body-centered grid requires a positive even grid edge')
    if any(not 1 <= group < 2**32 for group in args.scans_per_frame):
        parser.error('scans-per-frame must be a positive unsigned 32-bit integer')
    if any(not 0 <= radius < 2**32 for radius in args.radius_mm):
        parser.error('radius-mm must be an unsigned 32-bit integer')
    if args.align_range_mm is not None and not (
            1 <= args.align_range_mm < 2**32 and
            1 <= max(args.radius_mm) <= args.align_range_mm):
        parser.error('align-range-mm must cover all positive radii and fit in an unsigned 32-bit integer')
    if not math.isfinite(args.tolerance_m) or args.tolerance_m < 0:
        parser.error('tolerance-m must be finite and nonnegative')
    if args.max_collision_fraction is not None and not 0 <= args.max_collision_fraction <= 1:
        parser.error('max-collision-fraction must be between 0 and 1')
    if not args.fused_reference and (args.tolerance_m or args.reference_stride != 13 or
                                     args.max_collision_fraction is not None or args.cloudquality):
        parser.error('reference options require --fused-reference')
    if args.input_rate is not None and args.input_rate <= 0:
        parser.error('input-rate must be positive')
    if args.max_network_mbps is not None and not (
            args.input_rate and math.isfinite(args.max_network_mbps) and args.max_network_mbps > 0):
        parser.error('max-network-mbps must be finite and positive and requires --input-rate')
    if args.max_rss_mib is not None:
        if not math.isfinite(args.max_rss_mib) or args.max_rss_mib <= 0:
            parser.error('max-rss-mib must be finite and positive')
        args.measure_rss = True
    if args.measure_rss and (not hasattr(os, 'wait4') or
                             not (sys.platform.startswith('linux') or sys.platform == 'darwin')):
        parser.error('measure-rss requires Linux or macOS with wait4')
    try:
        counts = scan_counts(args.scan_metadata)
        scorer = reference = None
        if args.fused_reference:
            size = args.fused_reference.stat().st_size
            if not size or size % args.reference_stride:
                raise ValueError('fused-reference must contain complete tagged records')
            sibling = args.cloudstream.resolve().with_name('cloudquality' + args.cloudstream.suffix)
            if args.cloudquality:
                scorer = args.cloudquality.resolve()
            elif sibling.is_file() and os.access(sibling, os.X_OK):
                scorer = sibling
            else:
                reference = load_points(args.fused_reference, args.reference_stride)
                if args.tolerance_m:
                    reference.sort()
        with TemporaryDirectory(prefix='cloudbench-replay-') as work:
            failed = measure(args, counts, Path(work), scorer, reference)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(2, f'{error}\n')
    if failed:
        parser.exit(1, '\n'.join(failed) + '\n')


if __name__ == '__main__':
    main()
