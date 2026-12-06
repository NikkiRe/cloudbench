"""Pace a registered capture through the encoder and a shaped loopback TCP link."""

import argparse
import csv
import json
import math
import queue
import socket
import subprocess
import time
from bisect import bisect_left
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Event

from map_replay import add_network_options, validate_network_options, wait_with_peak_rss
from map_soak import TcpPacer, read_map_frame
from revisit_input import (COUNT, MAX_MAP_POINTS, capture_timing, counts_from_metadata,
                           frame_scan_times, read_frame_event, validate_capture_size)


def feed_capture(args, counts, ready, output, start, stop):
    max_lateness = 0.0
    with args.capture.open('rb') as raw, output:
        for count, ready_at in zip(counts, ready, strict=True):
            data = raw.read(args.stride * count)
            if len(data) != args.stride * count:
                raise ValueError('capture ended inside a scan')
            due = start + ready_at
            if stop.wait(max(0.0, due - time.monotonic())):
                return max_lateness
            output.write(COUNT.pack(count))
            output.write(data)
            output.flush()
            max_lateness = max(max_lateness, time.monotonic() - due)
        if raw.read(1):
            raise ValueError('extra records after the last scan')
    return max_lateness


def receive_map(source, output, expected, start, timing):
    ends, ready, first_at = timing
    samples = []
    scan_samples = []
    first_delivery = last_delivery = start
    received = 0
    with output.open('wb') as target:
        while (item := expected.get()) is not None:
            first, scan, count = item
            remaining = 13 * count
            while remaining:
                data = source.read(min(remaining, 1 << 20))
                if not data:
                    raise ValueError('decoder returned a short map frame')
                remaining -= len(data)
                target.write(data)
            last_delivery = time.monotonic()
            if not samples:
                first_delivery = last_delivery
            elapsed = last_delivery - start
            samples.append(elapsed - first_at(first))
            scan_samples.extend(elapsed - at for at in frame_scan_times(ends, ready, first, scan))
            received += count
        if source.read(1):
            raise ValueError('decoder returned extra map records')
    return received, samples, scan_samples, first_delivery, last_delivery


def replay(args, counts, timing, restored, frame_counts=None):
    ends, ready, _ = timing
    encode = [args.cloudrevisit, str(args.stride), str(args.radius_mm), str(args.grid_mm),
              str(args.scans_per_frame), str(args.flush_ms), '--frame-events']
    if args.first_frame_scans is not None:
        encode.append(f'--first-frame-scans={args.first_frame_scans}')
    if args.flush_points:
        encode.append(f'--flush-points={args.flush_points}')
    if args.align or args.align_yaw:
        encode.append('--align-yaw' if args.align_yaw else '--align')
    if args.align_range_mm:
        encode.append(f'--align-range-mm={args.align_range_mm}')
    if args.site_radius_mm is not None:
        encode.append(f'--site-radius-mm={args.site_radius_mm}')
    if args.morton_entropy:
        encode.append('--morton-entropy')
    if args.pipeline:
        encode.append('--pipeline')
    if args.site_cache_mib is not None:
        encode.append(f'--site-cache-mib={args.site_cache_mib}')
    if args.bcc_neighbors:
        encode.append('--bcc-neighbors')
    elif args.bcc_blocks:
        encode.append('--bcc-blocks')
    elif args.bcc:
        encode.append('--bcc-compact' if args.bcc_compact else '--bcc')
    decode = [args.cloudstream, 'decode', 'map']
    total = ends[-1]
    source_duration = ready[-1]
    basis = 'first_point' if args.rate is not None else 'first_scan'
    expected = queue.SimpleQueue()
    stop = Event()
    app_bytes = network_bytes = frames = last_end = sent_points = 0
    with socket.socket() as listener:
        listener.bind(('127.0.0.1', 0))
        listener.listen()
        with socket.create_connection(listener.getsockname(), timeout=15) as outbound:
            outbound.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
            inbound, _ = listener.accept()
            with inbound, subprocess.Popen(encode, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                           stderr=subprocess.PIPE) as sender, \
                    subprocess.Popen(decode, stdin=inbound, stdout=subprocess.PIPE) as receiver, \
                    ThreadPoolExecutor(2) as pool:
                start = time.monotonic()
                pacer = TcpPacer(args.channel_mbps * 1e6, args.mss, args.packet_overhead_bytes)
                feeding = pool.submit(feed_capture, args, counts, ready, sender.stdin, start, stop)
                receiving = pool.submit(receive_map, receiver.stdout, restored, expected, start, timing)
                try:
                    while (update := read_map_frame(sender.stdout)) is not None:
                        frame, count = update
                        first, last_end, _ = read_frame_event(sender.stderr, last_end, total)
                        last_scan = bisect_left(ends, last_end)
                        if ends[last_scan] != last_end:
                            raise ValueError(f'frame event ends inside scan {last_scan + 1}')
                        expected.put((first, last_scan + 1, count))
                        network_bytes += pacer.send(outbound, frame, include_ack=True)
                        app_bytes += len(frame)
                        frames += 1
                        sent_points += count
                        if frame_counts is not None:
                            frame_counts.append(count)
                        if receiving.done():
                            receiving.result()
                    outbound.shutdown(socket.SHUT_WR)
                    expected.put(None)
                    diagnostic = sender.stderr.read().decode(errors='replace').strip()
                    sender_rss = wait_with_peak_rss(sender, timeout=15)
                    if sender.returncode:
                        raise ValueError(diagnostic or 'encoder failed')
                    lateness = feeding.result(timeout=15)
                    received, lags, scan_lags, first_delivery, last_delivery = receiving.result(timeout=15)
                    receiver_rss = wait_with_peak_rss(receiver, timeout=15)
                    if receiver.returncode:
                        raise ValueError('decoder failed')
                finally:
                    stop.set()
                    expected.put(None)
                    for process in (sender, receiver):
                        if process.returncode is None and process.poll() is None:
                            process.kill()
    if not lags or sent_points != received:
        raise ValueError('output does not match transmitted map frames')
    elapsed = last_delivery - start
    alignment = bool(args.align or args.align_yaw or args.align_range_mm)
    return {
        'scans': len(counts), 'observations': total, 'map_points': received,
        'radius_mm': args.radius_mm, 'grid_mm': args.grid_mm, 'bcc': args.bcc,
        'bcc_compact': args.bcc_compact, 'bcc_blocks': args.bcc_blocks,
        'pipeline': args.pipeline, 'morton_entropy': args.morton_entropy, 'bcc_neighbors': args.bcc_neighbors, 'site_cache_mib': args.site_cache_mib, 'site_radius_mm': args.site_radius_mm,
        'align': alignment, 'align_yaw': args.align_yaw,
        'align_range_mm': (args.align_range_mm or args.radius_mm) if alignment else 0,
        'scans_per_frame': args.scans_per_frame, 'flush_ms': args.flush_ms, 'flush_points': args.flush_points,
        'first_frame_scans': args.first_frame_scans, 'first_frame_ms': 1000 * (first_delivery - start),
        'input_rate': args.rate, 'timestamp_field': args.timestamp_field,
        'input_duration_s': source_duration, 'channel_mbps': args.channel_mbps, 'frames': frames,
        'mss': args.mss, 'packet_overhead_bytes': args.packet_overhead_bytes,
        'app_bytes': app_bytes, 'network_bytes': network_bytes,
        'offered_network_mbps': 8 * network_bytes / source_duration / 1e6,
        f'p95_from_{basis}_ms': 1000 * sorted(lags)[math.ceil(0.95 * len(lags)) - 1],
        f'max_from_{basis}_ms': 1000 * max(lags),
        'p95_from_scan_ready_ms': 1000 * sorted(scan_lags)[math.ceil(0.95 * len(scan_lags)) - 1],
        'drain_ms': 1000 * max(0, elapsed - source_duration),
        'max_input_lateness_ms': 1000 * lateness,
        'peak_sender_rss_kib': sender_rss, 'peak_receiver_rss_kib': receiver_rss,
    }


def score_pair(binary, reference, restored, tolerance, stride):
    scored = subprocess.check_output(
        [binary, 'tagged', reference, restored, str(tolerance), str(stride)], text=True)
    result = next(csv.DictReader(scored.splitlines()))
    for key in ('reference', 'received', 'matched', 'missing', 'extra', 'shifted',
                'reference_duplicates', 'received_duplicates'):
        result[key] = int(result[key])
    for key in ('matched_rmse_m', 'max_shift_m'):
        result[key] = float(result[key])
    return result


def score_in_frames(binary, args, restored, frame_counts, scratch=None):
    # Disjoint, complete frame matchings prove a complete global matching.
    # A separate exact scan counts duplicates across frame boundaries.
    reference = args.fused_reference
    if reference.stat().st_size != sum(frame_counts) * args.reference_stride:
        return None
    totals = score_pair(binary, reference, restored, 0, args.reference_stride)
    if totals['reference_duplicates'] or totals['received_duplicates']:
        return None
    if not totals['missing'] or not args.tolerance_m:
        return totals
    scratch = restored.parent if scratch is None else scratch
    expected_part = scratch / 'reference-part'
    actual_part = scratch / 'received-part'
    shifted = 0
    squared_sum = maximum = 0.0
    with reference.open('rb') as expected, restored.open('rb') as actual:
        for count in frame_counts:
            expected_part.write_bytes(expected.read(count * args.reference_stride))
            actual_part.write_bytes(actual.read(count * 13))
            part = score_pair(binary, expected_part, actual_part, args.tolerance_m, args.reference_stride)
            if part['matched'] != count:
                return None
            shifted += part['shifted']
            maximum = max(maximum, part['max_shift_m'])
            squared_sum += count * part['matched_rmse_m'] ** 2
    return totals | {'matched': totals['reference'], 'missing': 0, 'extra': 0, 'shifted': shifted,
                     'max_shift_m': maximum, 'matched_rmse_m': math.sqrt(squared_sum / totals['reference'])}


def score(args, restored, received, frame_counts):
    binary = args.cloudquality or args.cloudstream.with_name('cloudquality' + args.cloudstream.suffix)
    result = score_in_frames(binary, args, restored, frame_counts) if frame_counts is not None else None
    if result is None:
        result = score_pair(binary, args.fused_reference, restored, args.tolerance_m, args.reference_stride)
        result['matching'] = 'global'
    else:
        result['matching'] = 'ordered_frames'
    if result['received'] != received or not result['reference']:
        raise ValueError('scored map counts disagree with the capture or reference')
    result['collision_fraction'] = (result['missing'] + result['extra']) / result['reference']
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cloudrevisit', type=Path)
    parser.add_argument('cloudstream', type=Path)
    parser.add_argument('capture', type=Path)
    parser.add_argument('scan_metadata', type=Path)
    timing = parser.add_mutually_exclusive_group(required=True)
    timing.add_argument('--rate', type=int, help='input observations per second')
    timing.add_argument('--timestamp-field', choices=('timebase', 'log_ns'),
                        help='pace scans by a recorded nanosecond timestamp field')
    parser.add_argument('--channel-mbps', type=float, default=2.0)
    parser.add_argument('--stride', type=int, choices=(13, 19), default=19)
    parser.add_argument('--radius-mm', type=int, default=3)
    parser.add_argument('--grid-mm', type=int, default=5)
    parser.add_argument('--bcc', action='store_true', help='use a body-centered grid')
    parser.add_argument('--bcc-compact', action='store_true',
                        help='use BCC and try a compact exact lane for collision exceptions')
    parser.add_argument('--site-radius-mm', type=int, help='maximum displacement for alternate BCC sites (default: grid step)')
    parser.add_argument('--morton-entropy', action='store_true', help='try adaptive range coding for BCC Morton gaps')
    parser.add_argument('--pipeline', action='store_true', help='overlap scan matching with ordered frame packing')
    parser.add_argument('--site-cache-mib', type=int,
                        help='maximum BCC neighbor coordinate cache in MiB (default 128, zero disables)')
    parser.add_argument('--bcc-neighbors', action='store_true',
                        help='try adjacent free BCC sites within the alternate site radius')
    parser.add_argument('--bcc-blocks', action='store_true',
                        help='also try packing exact millimeter exceptions in 4 mm blocks')
    parser.add_argument('--scans-per-frame', type=int, default=8)
    parser.add_argument('--first-frame-scans', type=int,
                        help='send the first update after this many scans, then finish the usual group')
    parser.add_argument('--flush-ms', type=int, default=22)
    parser.add_argument('--flush-points', type=int, default=0,
                        help='send after accumulating this many pending points; zero disables')
    parser.add_argument('--align', action='store_true')
    parser.add_argument('--align-yaw', action='store_true',
                        help='also fit a small rotation around Z')
    parser.add_argument('--align-range-mm', type=int)
    parser.add_argument('--fused-reference', type=Path)
    parser.add_argument('--ordered-reference', action='store_true',
                        help='try disjoint frame matches against a reference in first-observation order')
    parser.add_argument('--cloudquality', type=Path)
    parser.add_argument('--reference-stride', type=int, choices=(13, 19), default=13)
    parser.add_argument('--tolerance-m', type=float, default=0.0)
    parser.add_argument('--max-collision-fraction', type=float)
    parser.add_argument('--max-p95-ms', type=float)
    parser.add_argument('--max-scan-ready-p95-ms', type=float,
                        help='fail above this P95 from scan readiness to delivery')
    parser.add_argument('--max-drain-ms', type=float)
    parser.add_argument('--max-rss-mib', type=float, help='maximum peak RSS for either live codec')
    parser.add_argument('--max-network-mbps', type=float, help='maximum average offered network traffic, including modeled headers and ACKs')
    parser.add_argument('--require-channel-fit', action='store_true',
                        help='fail if average offered traffic exceeds the shaped channel')
    add_network_options(parser)
    args = parser.parse_args()
    if args.site_radius_mm is not None and (not args.bcc_neighbors or not 0 <= args.site_radius_mm < 2**32):
        parser.error('--site-radius-mm needs BCC neighbors and an unsigned millimeter value')
    if args.site_cache_mib is not None and (not 0 <= args.site_cache_mib < 2**32 or
                                            not args.bcc_neighbors):
        parser.error('--site-cache-mib needs BCC neighbors and an unsigned 32-bit MiB value')
    args.bcc_blocks = args.bcc_blocks or args.bcc_neighbors
    args.bcc_compact = args.bcc_compact or args.bcc_blocks
    args.bcc = args.bcc or args.bcc_compact
    if args.morton_entropy and not args.bcc:
        parser.error("--morton-entropy requires BCC")
    validate_network_options(parser, args)
    channel_bps = args.channel_mbps * 1e6
    if (args.rate is not None and args.rate <= 0) or not math.isfinite(channel_bps) or channel_bps <= 0:
        parser.error('rate and channel-mbps must be finite and positive')
    if not 0 <= args.radius_mm < 2**32 or not 0 <= args.grid_mm <= 2**28:
        parser.error('invalid revisit radius or grid step')
    if args.bcc and (not args.grid_mm or args.grid_mm % 2):
        parser.error('a body-centered grid requires a positive even grid edge')
    if not 1 <= args.scans_per_frame < 2**32 or not 0 <= args.flush_ms < 2**32:
        parser.error('invalid scan group size or flush interval')
    if not 0 <= args.flush_points <= MAX_MAP_POINTS:
        parser.error('flush-points must fit in a map update')
    if args.first_frame_scans is not None and not 1 <= args.first_frame_scans < args.scans_per_frame:
        parser.error('first-frame-scans must be positive and smaller than scans-per-frame')
    if args.align_range_mm is not None and not 1 <= args.radius_mm <= args.align_range_mm < 2**32:
        parser.error('alignment range must cover a positive revisit radius')
    if (args.align or args.align_yaw) and not args.radius_mm:
        parser.error('alignment requires a positive revisit radius')
    if not math.isfinite(args.tolerance_m) or args.tolerance_m < 0:
        parser.error('tolerance must be finite and nonnegative')
    if args.max_collision_fraction is not None and not 0 <= args.max_collision_fraction <= 1:
        parser.error('collision fraction must be in [0, 1]')
    if not args.fused_reference and (args.max_collision_fraction is not None or args.tolerance_m or
                                     args.cloudquality or args.ordered_reference or args.reference_stride != 13):
        parser.error('reference options require --fused-reference')
    bitrate_limit = args.max_network_mbps
    if bitrate_limit is not None and (not math.isfinite(bitrate_limit) or bitrate_limit <= 0):
        parser.error('max-network-mbps must be finite and positive')
    if args.require_channel_fit:
        bitrate_limit = min(args.channel_mbps, bitrate_limit) if bitrate_limit is not None else args.channel_mbps
    basis = 'first_point' if args.rate is not None else 'first_scan'
    limits = {f'p95_from_{basis}_ms': args.max_p95_ms, 'drain_ms': args.max_drain_ms,
              'p95_from_scan_ready_ms': args.max_scan_ready_p95_ms,
              'offered_network_mbps': bitrate_limit}
    if any(limit is not None and (not math.isfinite(limit) or limit < 0) for limit in limits.values()):
        parser.error('time limits must be finite and nonnegative')
    if args.max_rss_mib is not None and (not math.isfinite(args.max_rss_mib) or args.max_rss_mib <= 0):
        parser.error('RSS limit must be finite and positive')
    args.cloudrevisit, args.cloudstream = args.cloudrevisit.resolve(), args.cloudstream.resolve()

    try:
        metadata = json.loads(args.scan_metadata.read_text())
        counts = counts_from_metadata(metadata, args.scan_metadata)
        validate_capture_size(args.capture.stat().st_size, counts, args.stride)
        timing = capture_timing(counts, args.rate, args.timestamp_field, metadata)
        if args.fused_reference:
            size = args.fused_reference.stat().st_size
            if not size or size % args.reference_stride:
                raise ValueError('fused-reference must contain complete tagged records')
        with TemporaryDirectory(prefix='cloudbench-tcp-') as work:
            restored = Path(work) / 'map.xyz13'
            frame_counts = [] if args.ordered_reference else None
            result = replay(args, counts, timing, restored, frame_counts)
            if args.max_rss_mib is not None:
                for role in ('sender', 'receiver'):
                    peak = result[f'peak_{role}_rss_kib']
                    if peak is None:
                        raise ValueError('RSS limits require OS process RSS accounting')
                    field = f'peak_{role}_rss_mib'
                    result[field] = peak / 1024
                    limits[field] = args.max_rss_mib
            if args.fused_reference:
                result['quality'] = score(args, restored, result['map_points'], frame_counts)
                limits['collision_fraction'] = args.max_collision_fraction
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        parser.exit(2, f'{error}\n')
    print(json.dumps(result, indent=2), flush=True)
    values = result | result.get('quality', {})
    failures = [f'{key} {values[key]:.6g} exceeds {limit:g}' for key, limit in limits.items()
                if limit is not None and values[key] > limit]
    if failures:
        parser.exit(1, '\n'.join(failures) + '\n')


if __name__ == '__main__':
    main()
