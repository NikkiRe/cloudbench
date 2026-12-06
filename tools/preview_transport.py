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
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from pathlib import Path
from threading import Event

from map_replay import HEADER as MAP_HEADER
from map_replay import add_network_options, validate_network_options
from map_soak import TcpPacer, read_map_frame
from revisit_input import COUNT, capture_timing, counts_from_metadata, read_scan_event, validate_capture_size

# kind (preview, map fragment, final map fragment), scan number, payload bytes
HEADER = struct.Struct('<BII')
PREVIEW, DETAIL, END_FRAME = range(3)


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
            if kind > END_FRAME or not 1 <= scan <= len(ready) or size > max_payload:
                raise ValueError('invalid multiplexed record')
            data = read_exact(source, size)
            elapsed = time.monotonic() - start
            if kind == PREVIEW:
                if scan != len(preview_lags) + 1 or size % 13:
                    raise ValueError('invalid preview sequence')
                preview_lags.append(elapsed - ready[scan - 1])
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


def run(args):
    metadata = json.loads(args.metadata.read_text())
    counts = counts_from_metadata(metadata, args.metadata)
    validate_capture_size(args.capture.stat().st_size, counts, args.stride)
    ends, ready, first_at = capture_timing(counts, None, args.timestamp_field, metadata)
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
    if args.scans_per_frame > 1:
        encode.append('--first-frame-scans=1')
    previews, details = queue.Queue(4), queue.Queue(1)
    wake, stop = Event(), Event()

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
        with codec.stdin, args.capture.open('rb') as raw:
            for i, count in enumerate(counts):
                scan = read_exact(raw, count * args.stride)
                if stop.wait(max(0, start + ready[i] - time.monotonic())):
                    raise RuntimeError('capture stopped')
                preview = samples(scan, count, args.stride, args.samples)
                points += len(preview) // 13
                h.update(preview)
                publish(previews, (i + 1, preview))
                codec.stdin.write(COUNT.pack(count))
                codec.stdin.write(scan)
                codec.stdin.flush()
        return points, h.digest()

    def collect(codec):
        h = hashlib.sha256()
        last_end = last_scan = 0
        while (item := read_map_frame(codec.stdout)) is not None:
            frame, n = item
            first, last_end, last_scan = read_scan_event(codec.stderr, last_end, last_scan, ends)
            h.update(frame)
            publish(details, (memoryview(frame), last_scan, first_at(first), n))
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
                network = map_points = 0
                first_times = []
                current = None
                try:
                    while True:
                        wake.clear()
                        for job in (source, frames, rx):
                            if job.done():
                                job.result()
                        try:
                            stamp, data = previews.get_nowait()
                            kind = PREVIEW
                        except queue.Empty:
                            if current is None:
                                try:
                                    current, last_scan, first, n = details.get_nowait()
                                    first_times.append((last_scan, first))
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
                        network += pacer.send(sender, HEADER.pack(kind, stamp, len(data)) + data, include_ack=True)
                    sender.shutdown(socket.SHUT_WR)
                    lags, times, phash, dhash, decoded_points = rx.result(timeout=30)
                    preview_points, expected = source.result()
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
    detail_lags = [done - first for (_, done), (_, first) in zip(times, first_times)]
    def p95(values):
        return 1000 * sorted(values)[math.ceil(.95 * len(values)) - 1]
    return dict(morton_entropy=args.morton_entropy, preview_points=preview_points, preview_scans=len(lags), detail_frames=len(times),
                decoded_map_points=decoded_points, preview_p95_ms=p95(visible_lags),
                preview_max_ms=1000 * max(visible_lags), detail_decode_p95_ms=p95(detail_lags),
                network_bytes=network, offered_mbps=8 * network / ready[-1] / 1e6,
                received_map_sha256=dhash.hex())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('encoder', 'decoder', 'capture', 'metadata'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--timestamp-field', choices=('timebase', 'log_ns'), default='timebase')
    parser.add_argument('--stride', choices=(13, 19), type=int, default=19)
    parser.add_argument('--samples', type=int, default=128)
    parser.add_argument('--chunk-segments', type=int, default=4)
    parser.add_argument('--morton-entropy', action='store_true', help='try adaptive range coding for BCC Morton gaps')
    parser.add_argument('--pipeline', action='store_true')
    parser.add_argument('--radius-mm', type=int, default=2)
    parser.add_argument('--grid-mm', type=int, default=8)
    parser.add_argument('--scans-per-frame', type=int, default=12)
    parser.add_argument('--site-radius-mm', type=int, help='maximum displacement for alternate BCC sites (default: grid step)')
    parser.add_argument('--site-cache-mib', type=int, default=128)
    parser.add_argument('--decoded-map', type=Path, help='save detailed XYZ+tag for independent scoring')
    parser.add_argument('--require-channel-fit', action='store_true')
    parser.add_argument('--max-preview-p95-ms', type=float)
    add_network_options(parser)
    args = parser.parse_args()
    validate_network_options(parser, args)
    if not 1 <= args.samples <= 4096 or not 1 <= args.chunk_segments <= 64 or args.mss <= HEADER.size:
        parser.error('invalid sample count, MSS or fragment size')
    if not (0 <= args.radius_mm < 2**32 and 0 < args.grid_mm <= 2**28 and not args.grid_mm % 2 and
            0 < args.scans_per_frame < 2**32 and 0 <= args.site_cache_mib < 2**32):
        parser.error('invalid encoder options')
    if args.site_radius_mm is not None and not 0 <= args.site_radius_mm < 2**32:
        parser.error('invalid alternate BCC site radius')
    if args.max_preview_p95_ms is not None and not 0 < args.max_preview_p95_ms < math.inf:
        parser.error('expected a finite positive preview latency limit')
    if args.decoded_map and any(args.decoded_map.resolve() == path.resolve() or
                                (args.decoded_map.exists() and args.decoded_map.samefile(path))
                                for path in (args.capture, args.metadata, args.encoder, args.decoder)):
        parser.error('decoded output would overwrite an input')
    report = run(args)
    print(json.dumps(report, indent=2))
    if args.require_channel_fit and report['offered_mbps'] > 2:
        parser.exit(1, 'combined traffic exceeds the 2 Mbit/s channel\n')
    if args.max_preview_p95_ms is not None and report['preview_p95_ms'] > args.max_preview_p95_ms:
        parser.exit(1, 'preview latency exceeds the configured P95 limit\n')
