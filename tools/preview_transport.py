"""Measure a sampled scan preview and a live encoded map sharing one paced TCP connection."""

import argparse
import hashlib
import json
import math
import queue
import socket
import struct
import subprocess
import time
import zlib
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Condition, Event, Lock

from spatial_start import SpatialStart, MAX_BYTES, BANDS
from map_replay import HEADER as MAP_HEADER
from map_replay import add_network_options, validate_network_options
from map_soak import TcpPacer, read_map_frame
from revisit_tcp import score_pair
from revisit_input import COUNT, capture_timing, counts_from_metadata, read_scan_event, validate_capture_size

# kind (preview, map fragment, final map fragment), scan number, payload bytes
HEADER = struct.Struct('<BII')
PREVIEW, DETAIL, END_FRAME, PREVIEW_MM = range(4)
XYZ_TAG = struct.Struct('<fffB')
MM_TAG = struct.Struct('<iiiB')


def pack_preview(raw):
    """Use millimeter coordinates only if every float and tag round-trips exactly."""
    if not raw:
        return PREVIEW, raw
    mm = bytearray(len(raw))
    for pos, (x, y, z, tag) in enumerate(XYZ_TAG.iter_unpack(raw)):
        xyz = (x, y, z)
        if not all(math.isfinite(v) and abs(v) <= 268435.456 for v in xyz):
            return PREVIEW, raw
        a, b, c = (round(v * 1000) for v in xyz)
        offset = pos * XYZ_TAG.size
        if XYZ_TAG.pack(a / 1000, b / 1000, c / 1000, tag) != raw[offset:offset + XYZ_TAG.size]:
            return PREVIEW, raw
        MM_TAG.pack_into(mm, offset, a, b, c, tag)
    packed = zlib.compress(b''.join(mm[col::13] for col in range(13)), 1)
    return (PREVIEW_MM, packed) if len(packed) < len(raw) else (PREVIEW, raw)


def unpack_preview(data, limit):
    codec = zlib.decompressobj()
    try:
        lanes = codec.decompress(data, limit * 13 + 1)
    except zlib.error as exc:
        raise ValueError('invalid compressed preview') from exc
    if not codec.eof or codec.unused_data or not lanes or len(lanes) > limit * 13 or len(lanes) % 13:
        raise ValueError('invalid compressed preview dimensions')
    n = len(lanes) // 13
    mm = bytearray(len(lanes))
    for col in range(13):
        mm[col::13] = lanes[col * n:(col + 1) * n]
    return b''.join(XYZ_TAG.pack(a / 1000, b / 1000, c / 1000, tag) for a, b, c, tag in MM_TAG.iter_unpack(mm))



def samples(scan, count, stride, limit):
    kept = min(count, limit)
    tag = 17 if stride == 19 else 12
    data = bytearray()
    for i in range(kept):
        offset = ((2 * i + 1) * count // (2 * kept)) * stride
        data.extend(scan[offset:offset + 12])
        data.append(scan[offset + tag])
    return bytes(data)


def read_exact(source, size):
    data = source.read(size)
    if len(data) != size:
        raise ValueError('incomplete multiplexed record')
    return data


def receive(sock, ready, start, max_payload, args):
    preview_lags, completions = [], []
    preview_hash, detail_hash = hashlib.sha256(), hashlib.sha256()
    decoded_points = 0
    prefix = bytearray()
    with (sock.makefile('rb') as source, subprocess.Popen([args.decoder.resolve(), 'decode', 'map'],
          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as decoder,
          (args.decoded_map.open('wb') if args.decoded_map else nullcontext()) as output):
        while header := source.read(HEADER.size):
            kind, scan, size = HEADER.unpack(header)
            if kind > PREVIEW_MM or not 1 <= scan <= len(ready) or size > max_payload:
                raise ValueError('invalid multiplexed record')
            data = read_exact(source, size)
            elapsed = time.monotonic() - start
            if kind in (PREVIEW, PREVIEW_MM):
                if kind == PREVIEW_MM:
                    data = unpack_preview(data, args.samples)
                if scan != len(preview_lags) + 1 or len(data) % 13 or len(data) > 13 * args.samples:
                    raise ValueError('invalid preview sequence')
                preview_lags.append(time.monotonic() - start - ready[scan - 1])
                preview_hash.update(data)
            else:
                if len(prefix) < MAP_HEADER.size:
                    prefix.extend(data[:MAP_HEADER.size - len(prefix)])
                decoder.stdin.write(data)
                detail_hash.update(data)
                if kind == END_FRAME:
                    decoder.stdin.flush()
                    n = MAP_HEADER.unpack(prefix)[-2]
                    prefix.clear()
                    remaining = n * 13
                    while remaining:
                        block = read_exact(decoder.stdout, min(remaining, 1 << 20))
                        remaining -= len(block)
                        if output is not None:
                            output.write(block)
                    decoded_points += n
                    completions.append((scan, time.monotonic() - start))
        decoder.stdin.close()
        if prefix or decoder.stdout.read(1) or decoder.wait():
            raise ValueError('incomplete map at receiver')
    return preview_lags, completions, preview_hash.digest(), detail_hash.digest(), decoded_points


class DetailQueue:
    """Bound queued compressed bytes, allowing one larger update when empty."""
    def __init__(self, budget):
        self.items = deque()
        self.condition = Condition()
        self.budget = budget
        self.bytes = self.peak = 0

    def put(self, item, timeout):
        size = len(item[0])
        with self.condition:
            if not self.condition.wait_for(lambda: not self.items or self.bytes + size <= self.budget,
                                           timeout=timeout):
                raise queue.Full
            self.items.append(item)
            self.bytes += size
            self.peak = max(self.bytes, self.peak)

    def get_nowait(self):
        with self.condition:
            if not self.items:
                raise queue.Empty
            item = self.items.popleft()
            self.bytes -= len(item[0])
            self.condition.notify()
            return item

    def empty(self):
        with self.condition:
            return not self.items


def run(args):
    metadata = json.loads(args.metadata.read_text())
    counts = counts_from_metadata(metadata, args.metadata)
    validate_capture_size(args.capture.stat().st_size, counts, args.stride)
    ends, ready, first_at = capture_timing(counts, args.input_rate, args.timestamp_field, metadata)
    spatial = SpatialStart(args.stride) if args.spatial_start else None
    if spatial and (not 2 <= len(counts) <= BANDS or args.capture.stat().st_size > MAX_BYTES or
                    args.radius_mm or args.scans_per_frame != 1 or args.ramp_scans or args.startup_group_scans):
        raise ValueError('spatial-start requires 2–8 scans, at most 64 MiB, radius 0 and scans-per-frame 1')
    # Written before submitting a logical encoder scan. Its real capture
    # timestamp remains available even if it includes rows held from scan 1.
    logical_ends, oldest = [], []
    chunk = args.chunk_segments * args.mss - HEADER.size
    encode = [args.encoder.resolve(), str(args.stride), str(args.radius_mm), str(args.grid_mm),
              str(args.scans_per_frame), '--frame-events=scan', '--bcc-neighbors',
              f'--site-cache-mib={args.site_cache_mib}']
    if args.site_radius_mm is not None:
        encode.append(f'--site-radius-mm={args.site_radius_mm}')
    if args.radius_mm:
        encode.append('--align')
    if args.morton_entropy:
        encode.append('--morton-entropy')
    if args.pipeline:
        encode.append('--pipeline')
    if args.flush_on_idle_link_ms or args.startup_group_scans:
        encode.append('--flush-markers')
    if args.idle_flush_ms:
        encode.append(f'--idle-flush-ms={args.idle_flush_ms}')
    if args.ramp_scans:
        encode.append('--ramp-scans')
    elif args.scans_per_frame > 1:
        encode.append('--first-frame-scans=1')
    previews, details = queue.Queue(4), DetailQueue(args.detail_buffer_mib << 20)
    wake, stop = Event(), Event()

    # Use the sender's clock and only actual detail writes. A remote receiver
    # requires no feedback channel. Preview traffic never resets this clock.
    activity_lock = Lock()
    last_detail_write = None

    def publish(q, item):
        while not stop.is_set():
            try:
                q.put(item, timeout=.1)
                wake.set()
                return
            except queue.Full:
                pass
        raise RuntimeError('transmission stopped')

    def feed(codec, start):
        h = hashlib.sha256()
        points = 0
        requests = 0
        last_request = start
        with codec.stdin, args.capture.open('rb') as raw:
            for i, count in enumerate(counts):
                scan = read_exact(raw, count * args.stride)
                if stop.wait(max(0, start + ready[i] - time.monotonic())):
                    raise RuntimeError('capture stopped')
                preview = samples(scan, count, args.stride, args.samples)
                points += len(preview) // 13
                h.update(preview)
                kind, data = pack_preview(preview) if args.compact_preview else (PREVIEW, preview)
                publish(previews, (i + 1, kind, data))
                if spatial:
                    scan, first_scan = spatial.append(scan, i, i+1 == len(counts))
                    count = len(scan) // args.stride
                    logical_ends.append((logical_ends[-1] if logical_ends else 0) + count)
                    oldest.append(first_scan)
                codec.stdin.write(COUNT.pack(count))
                codec.stdin.write(scan)
                if args.startup_group_scans and i + 1 == args.startup_group_scans:
                    # Close the first full group on the same scan for files and live inputs.
                    codec.stdin.write(COUNT.pack(0xffffffff))
                    last_request = time.monotonic()
                elif args.flush_on_idle_link_ms and i + 1 > args.startup_group_scans:
                    now = time.monotonic()
                    with activity_lock:
                        last_write = last_detail_write
                    if now - max(last_write or start, last_request) >= args.flush_on_idle_link_ms / 1000:
                        codec.stdin.write(COUNT.pack(0xffffffff))
                        last_request = now
                        requests += 1
                codec.stdin.flush()
        if spatial and logical_ends[-1] != ends[-1]:
            raise ValueError('incomplete spatial startup')
        return points, h.digest(), requests

    def collect(codec):
        if not args.split_grid_points:
            return collect_frames(codec, None)
        with subprocess.Popen([args.decoder.resolve(), 'split', 'map', str(args.split_grid_points)],
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE) as splitter:
            try:
                digest = collect_frames(codec, splitter)
                splitter.stdin.close()
                if splitter.stdout.read(1) or splitter.wait():
                    raise ValueError('incomplete map split')
                return digest
            finally:
                if splitter.poll() is None:
                    splitter.kill()

    group_counts = []

    def collect_frames(codec, splitter):
        h = hashlib.sha256()
        last_end = last_scan = 0
        while (item := read_map_frame(codec.stdout)) is not None:
            frame, n = item
            if args.include_group_counts:
                group_counts.append(n)
            first, last_end, last_scan = read_scan_event(codec.stderr, last_end, last_scan, logical_ends if spatial else ends)
            first_ready = ready[oldest[last_scan-1]] if spatial else first_at(first)
            if splitter is not None:
                # The splitter reads a whole source frame before writing parts.
                # Consume all of its points before writing the next source frame.
                splitter.stdin.write(frame)
                splitter.stdin.flush()
                total = 0
                while total < n:
                    piece = read_map_frame(splitter.stdout)
                    if piece is None:
                        raise ValueError('missing split map update')
                    payload, size = piece
                    total += size
                    h.update(payload)
                    publish(details, (memoryview(payload), last_scan, first_ready, size))
                if total != n:
                    raise ValueError('split frames changed the decoded point count')
            else:
                h.update(frame)
                publish(details, (memoryview(frame), last_scan, first_ready, n))
        diagnostic = codec.stderr.read()
        if codec.wait() or diagnostic:
            raise ValueError(f'encoder failed: {diagnostic[:256]!r}')
        return h.digest()

    with (socket.socket() as listener, ThreadPoolExecutor(3) as pool,
          subprocess.Popen(encode, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE) as codec):
        listener.bind(('127.0.0.1', 0))
        listener.listen()
        with socket.create_connection(listener.getsockname(), timeout=15) as sender:
            sock, _ = listener.accept()
            with sock:
                sender.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
                start = time.monotonic()
                rx = pool.submit(receive, sock, ready, start, max(chunk, 13 * args.samples), args)
                source = pool.submit(feed, codec, start)
                frames = pool.submit(collect, codec)
                for job in (source, frames, rx):
                    job.add_done_callback(lambda _: wake.set())
                pacer = TcpPacer(2_000_000, args.mss, args.packet_overhead_bytes)
                network = map_points = compressed_previews = 0
                detail_payload = preview_payload = record_headers = 0
                first_times = []
                frame_sizes = []
                current = None
                try:
                    while True:
                        wake.clear()
                        for job in (source, frames, rx):
                            if job.done():
                                job.result()
                        try:
                            stamp, kind, data = previews.get_nowait()
                            compressed_previews += kind == PREVIEW_MM
                        except queue.Empty:
                            if current is None:
                                try:
                                    current, last_scan, first, n = details.get_nowait()
                                    first_times.append((last_scan, first))
                                    frame_sizes.append(n)
                                    map_points += n
                                except queue.Empty:
                                    if source.done() and frames.done() and previews.empty() and details.empty():
                                        break
                                    wake.wait(.1)
                                    continue
                            data, current = bytes(current[:chunk]), current[chunk:]
                            stamp = last_scan
                            kind = DETAIL if current else END_FRAME
                            if not current:
                                current = None
                        if kind in (DETAIL, END_FRAME):
                            detail_payload += len(data)
                        else:
                            preview_payload += len(data)
                        record_headers += HEADER.size
                        network += pacer.send(sender, HEADER.pack(kind, stamp, len(data)) + data, include_ack=True)
                        if kind in (DETAIL, END_FRAME) and args.flush_on_idle_link_ms:
                            with activity_lock:
                                last_detail_write = time.monotonic()
                    sender.shutdown(socket.SHUT_WR)
                    lags, times, phash, dhash, decoded_points = rx.result(timeout=30)
                    preview_points, expected, requests = source.result()
                    if (len(lags) != len(counts) or not times or decoded_points != map_points or
                            [s for s, _ in times] != [s for s, _ in first_times] or
                            phash != expected or dhash != frames.result()):
                        raise ValueError('receiver sequence or payload verification failed')
                finally:
                    stop.set()
                    if codec.poll() is None:
                        codec.kill()
                    # Unblock the receiver if production or transmission failed.
                    try:
                        sender.shutdown(socket.SHUT_WR)
                    except OSError:
                        pass
    visible_lags = [lag for lag, count in zip(lags, counts) if count]
    # All parts retain the parent group's timestamp. Measure full-group
    # latency at its last part, irrespective of how many updates it produced.
    groups = {}
    for (scan, done), (_, first) in zip(times, first_times, strict=True):
        groups[scan] = done - first
    detail_lags = list(groups.values())
    detail_intervals = [b[1] - a[1] for a, b in zip(times, times[1:])]
    # Count startup too; a delayed first update must not hide a stall.
    stalls = [(times[0][1], 0, times[0][0], 0.0)]
    stalls.extend((b[1] - a[1], a[0], b[0], a[1]) for a, b in zip(times, times[1:]))
    worst, previous_scan, next_scan, stall_start = max(stalls, key=lambda gap: gap[0])
    full_seconds = int(times[-1][1])
    per_second = [0] * full_seconds
    for _, done in times:
        if int(done) < full_seconds:
            per_second[int(done)] += 1
    def p95(values):
        return 1000 * sorted(values)[math.ceil(.95 * len(values)) - 1]
    arrivals = [due + lag for due, lag, n in zip(ready, lags, counts, strict=True) if n]
    intervals = [b - a for a, b in zip(arrivals, arrivals[1:])]
    source = [due for due, n in zip(ready, counts, strict=True) if n]
    return dict(visible_previews=len(arrivals), preview_hz=len(arrivals) / arrivals[-1],
                preview_interval_p95_ms=p95(intervals) if intervals else None,
                preview_max_interval_ms=1000 * max(intervals) if intervals else None,
                source_max_interval_ms=1000 * max(b - a for a, b in zip(source, source[1:])) if intervals else None,
                detail_updates_hz=len(times) / times[-1][1], compressed_previews=compressed_previews,
                detail_interval_p95_ms=p95(detail_intervals) if detail_intervals else None,
                detail_max_interval_ms=1000 * max(detail_intervals) if detail_intervals else None,
                detail_full_seconds=full_seconds, detail_seconds_with_four=sum(n >= 4 for n in per_second),
                detail_first_ms=1000 * times[0][1],
                detail_worst_gap_ms=1000 * worst, detail_worst_gap_start_s=stall_start,
                detail_worst_gap_from_scan=previous_scan, detail_worst_gap_to_scan=next_scan, ramp_scans=args.ramp_scans, idle_flush_ms=args.idle_flush_ms,
                flush_on_idle_link_ms=args.flush_on_idle_link_ms, sender_flush_requests=requests,
                detail_buffer_mib=args.detail_buffer_mib, detail_buffer_peak_bytes=details.peak,
                spatial_start=bool(spatial), startup_group_scans=args.startup_group_scans, detail_groups=len(groups), split_grid_points=args.split_grid_points,
                compact_preview=args.compact_preview, morton_entropy=args.morton_entropy,
                preview_points=preview_points, preview_scans=len(lags), detail_frames=len(times),
                decoded_map_points=decoded_points,
                detail_points_at_source_end=sum(n for n, (_, done) in zip(frame_sizes, times, strict=True)
                                                if done <= ready[-1]),
                first_detail_points=frame_sizes[0], preview_p95_ms=p95(visible_lags),
                preview_max_ms=1000 * max(visible_lags), detail_decode_p95_ms=p95(detail_lags),
                source_duration_s=ready[-1], byte_budget=math.floor(ready[-1] * 250000),
                detail_payload_bytes=detail_payload, preview_payload_bytes=preview_payload,
                mux_header_bytes=record_headers, modeled_transport_bytes=network-detail_payload-preview_payload-record_headers,
                detail_drain_ms=1000 * max(0., times[-1][1] - ready[-1]), network_bytes=network, offered_mbps=8 * network / ready[-1] / 1e6,
                received_map_sha256=dhash.hex(), **({'group_counts': group_counts} if args.include_group_counts else {}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('encoder', 'decoder', 'capture', 'metadata'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--include-group-counts', action='store_true', help='record parent frame sizes for offline matching')
    parser.add_argument('--input-rate', type=int, help='simulate this many observations/s instead of using recorded timing')
    parser.add_argument('--timestamp-field', choices=('timebase', 'log_ns'), default='timebase')
    parser.add_argument('--stride', choices=(13, 19), type=int, default=19)
    parser.add_argument('--split-grid-points', type=int, help='split each BCC grid lane into independently decodable updates')
    parser.add_argument('--min-detail-hz', type=float, help='minimum average decoded detailed updates per second')
    parser.add_argument('--compact-preview', action='store_true', help='try reversible millimeter coding on preview samples')
    parser.add_argument('--min-preview-hz', type=float, help='minimum average nonempty preview updates per second at the receiver')
    parser.add_argument('--samples', type=int, default=128)
    parser.add_argument('--chunk-segments', type=int, default=4)
    parser.add_argument('--morton-entropy', action='store_true', help='try adaptive range coding for BCC Morton gaps')
    parser.add_argument('--detail-buffer-mib', type=int, default=0, help='compressed detail queue budget (zero keeps a single update)')
    parser.add_argument('--flush-on-idle-link-ms', type=int, help='request an early group after this long without sending detailed data')
    parser.add_argument('--idle-flush-ms', type=int, help='flush buffered map points when complete scans stop arriving (POSIX)')
    parser.add_argument('--max-detail-gap-ms', type=float, help='maximum pause including startup at the detail decoder')
    parser.add_argument('--spatial-start', action='store_true', help='progressively release X bands on a short timed capture')
    parser.add_argument('--startup-group-scans', type=int, default=0, help='send the first scan immediately, then keep the other startup scans together before using link-idle hints')
    parser.add_argument('--ramp-scans', action='store_true', help='double the initial group size from one scan to the configured cap')
    parser.add_argument('--pipeline', action='store_true')
    parser.add_argument('--radius-mm', type=int, default=2)
    parser.add_argument('--grid-mm', type=int, default=8)
    parser.add_argument('--scans-per-frame', type=int, default=12)
    parser.add_argument('--site-radius-mm', type=int, help='maximum displacement for alternate BCC sites (default: grid step)')
    parser.add_argument('--site-cache-mib', type=int, default=128)
    parser.add_argument('--decoded-map', type=Path, help='save detailed XYZ+tag for independent scoring')
    parser.add_argument('--verify-map', type=Path, help='accepted XYZ+tag reference for an exact, order-independent check after replay')
    parser.add_argument('--require-channel-fit', action='store_true')
    parser.add_argument('--max-preview-p95-ms', type=float)
    add_network_options(parser)
    args = parser.parse_args()
    if args.startup_group_scans and (args.ramp_scans or not 2 <= args.startup_group_scans <= args.scans_per_frame):
        parser.error('startup-group-scans must be between 2 and scans-per-frame, without ramp-scans')
    if args.input_rate is not None and args.input_rate <= 0:
        parser.error('input-rate must be positive')
    validate_network_options(parser, args)
    if not 1 <= args.samples <= 4096 or not 1 <= args.chunk_segments <= 64 or args.mss <= HEADER.size:
        parser.error('invalid sample count, MSS or fragment size')
    if not (0 <= args.radius_mm < 2**32 and 0 < args.grid_mm <= 2**28 and not args.grid_mm % 2 and
            0 < args.scans_per_frame < 2**32 and 0 <= args.site_cache_mib < 2**32):
        parser.error('invalid encoder options')
    if args.site_radius_mm is not None and not 0 <= args.site_radius_mm < 2**32:
        parser.error('invalid alternate BCC site radius')
    if args.split_grid_points is not None and not 1 <= args.split_grid_points < 2**32:
        parser.error('split-grid-points must be a positive uint32')
    if not 0 <= args.detail_buffer_mib <= 1024:
        parser.error('detail buffer must be between 0 and 1024 MiB')
    if args.flush_on_idle_link_ms is not None and not 0 < args.flush_on_idle_link_ms < 2**32:
        parser.error('expected a positive uint32 sender idle timeout')
    if args.idle_flush_ms is not None and not 0 < args.idle_flush_ms < 2**32:
        parser.error('expected a positive uint32 idle timeout')
    if args.max_detail_gap_ms is not None and not 0 < args.max_detail_gap_ms < math.inf:
        parser.error('expected a finite positive detail gap limit')
    if args.min_detail_hz is not None and not 0 < args.min_detail_hz < math.inf:
        parser.error('expected a finite positive detail rate')
    if args.min_preview_hz is not None and not 0 < args.min_preview_hz < math.inf:
        parser.error('expected a finite positive preview rate')
    if args.max_preview_p95_ms is not None and not 0 < args.max_preview_p95_ms < math.inf:
        parser.error('expected a finite positive preview latency limit')
    if args.decoded_map and any(args.decoded_map.resolve() == path.resolve() or
                                (args.decoded_map.exists() and args.decoded_map.samefile(path))
                                for path in (args.capture, args.metadata, args.encoder, args.decoder, args.verify_map)
                                if path is not None):
        parser.error('decoded output would overwrite an input')
    if args.verify_map and not args.verify_map.is_file():
        parser.error('verification map does not exist')
    with TemporaryDirectory() if args.verify_map and not args.decoded_map else nullcontext() as temp:
        if temp is not None:
            args.decoded_map = Path(temp) / 'received.xyz13'
        report = run(args)
        if args.verify_map:
            binary = args.decoder.with_name('cloudquality' + args.decoder.suffix).resolve()
            report['exact_map_check'] = score_pair(binary, args.verify_map, args.decoded_map, 0, 13)
    print(json.dumps(report, indent=2))
    if args.verify_map:
        check = report['exact_map_check']
        if (check['missing'] or check['extra'] or check['reference_duplicates'] or
                check['received_duplicates'] or check['matched'] != report['decoded_map_points']):
            parser.exit(1, 'decoded geometry differs from the accepted map or includes duplicates\n')
    if args.require_channel_fit and report['offered_mbps'] > 2:
        parser.exit(1, 'combined traffic exceeds the 2 Mbit/s channel\n')
    if args.max_preview_p95_ms is not None and report['preview_p95_ms'] > args.max_preview_p95_ms:
        parser.exit(1, 'preview latency exceeds the configured P95 limit\n')
    if args.min_preview_hz is not None and report['preview_hz'] < args.min_preview_hz:
        parser.exit(1, 'visible preview rate is below its configured minimum\n')
    if args.min_detail_hz is not None and report['detail_updates_hz'] < args.min_detail_hz:
        parser.exit(1, 'decoded detail rate is below its configured minimum\n')
    if args.max_detail_gap_ms is not None and report['detail_worst_gap_ms'] > args.max_detail_gap_ms:
        parser.exit(1, 'detail update gap exceeds the configured maximum\n')
