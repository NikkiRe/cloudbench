"""Check capture framing, compression, TCP transport and map scoring."""

import csv
import hashlib
import json
import socket
import struct
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


LIVOX = struct.Struct('<fff5xBx')
XYZ_TAG = struct.Struct('<fffB')


def send_over_tcp(wire, decoder):
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as listener:
        listener.bind(('127.0.0.1', 0))
        listener.listen()
        listener.settimeout(5)
        with socket.create_connection(listener.getsockname(), timeout=5) as sender:
            receiver, _ = listener.accept()
            with receiver:
                # This small fixture fits in the socket buffer before decoding.
                for start in range(0, len(wire), 17):
                    sender.sendall(wire[start:start + 17])
                sender.shutdown(socket.SHUT_WR)
                return subprocess.check_output(
                    [decoder, 'decode', 'map'], stdin=receiver, timeout=5)


def run(converter, paced_replay, encoder, decoder, scorer):
    sys.path.insert(0, str(Path(converter).resolve().parent))
    from queue import Empty, Full
    from preview_transport import DetailQueue, PREVIEW, PREVIEW_MM, pack_preview, unpack_preview

    bounded = DetailQueue(8)
    bounded.put((b'12',), 0)
    bounded.put((b'123456',), 0)
    try:
        bounded.put((b'X',), 0)
    except Full:
        pass
    else:
        raise AssertionError('queue exceeded byte budget')
    assert bounded.peak == 8 and bounded.get_nowait() == (b'12',)
    assert bounded.get_nowait() == (b'123456',) and bounded.empty()
    bounded.put((b'x' * 12,), 0)
    assert bounded.peak == 12 and len(bounded.get_nowait()[0]) == 12
    try:
        bounded.get_nowait()
    except Empty:
        pass
    else:
        raise AssertionError('empty queue yielded a record')
    regular = b''.join(XYZ_TAG.pack(i/1000, -i/1000, 0.125, i % 4) for i in range(256))
    kind, packed = pack_preview(regular)
    assert kind == PREVIEW_MM and len(packed) < len(regular)
    assert unpack_preview(packed, 256) == regular
    for raw in (b'', XYZ_TAG.pack(-0., 0., 0., 1), XYZ_TAG.pack(.0004, 0., 0., 2),
                XYZ_TAG.pack(1e20, 0., 0., 4)):
        assert pack_preview(raw) == (PREVIEW, raw)
    for invalid, limit in ((packed, 255), (packed[:-1], 256), (packed + b'!', 256)):
        try:
            unpack_preview(invalid, limit)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid preview was accepted')
    anchors = [((i % 8) * 0.04 + 0.001, (i // 8) * 0.05, 0.0, i % 2)
               for i in range(64)]
    new = [(1.0, 0.0, 0.0, 1), (*anchors[0][:3], 2)]
    shifted = [(x + 0.006, y, z, tag) for x, y, z, tag in anchors]
    scans = [anchors, shifted + new, [], anchors + new]
    expected = anchors + new

    with TemporaryDirectory() as work:
        work = Path(work)
        capture = work / 'capture.livox'
        metadata = work / 'scans.json'
        reference = work / 'reference.xyz13'
        received = work / 'received.xyz13'
        capture.write_bytes(b''.join(LIVOX.pack(*point) for scan in scans for point in scan))
        log_dates = (1_000_000_000, 1_008_000_000, 1_009_000_000, 1_026_000_000)
        metadata.write_text(json.dumps({'frames': [
            {'count': len(scan), 'log_ns': stamp} for scan, stamp in zip(scans, log_dates)]}))
        reference.write_bytes(b''.join(XYZ_TAG.pack(*point) for point in expected))

        framed = subprocess.check_output(
            [sys.executable, converter, capture, metadata, '--stride', '19'], timeout=5)
        wire = subprocess.check_output(
            [encoder, '19', '3', '5', '2', '25', '--align-range-mm=8'],
            input=framed, timeout=5)
        # Reassemble the full map on the same connection as sampled overlays.
        trace = subprocess.run([encoder, '19', '2', '8', '2', '--first-frame-scans=1', '--align',
                                '--bcc-neighbors'], input=framed, capture_output=True, check=True, timeout=5)
        preview = json.loads(subprocess.check_output(
            [sys.executable, Path(converter).with_name('preview_transport.py'), encoder, decoder,
             capture, metadata, '--samples', '2', '--scans-per-frame', '2', '--pipeline',
             '--timestamp-field', 'log_ns', '--site-radius-mm', '8', '--morton-entropy'], timeout=5))
        assert preview['morton_entropy'] and preview['preview_scans'] == len(scans) and preview['preview_points'] == 6
        assert preview['received_map_sha256'] == hashlib.sha256(trace.stdout).hexdigest()
        fast_preview = json.loads(subprocess.check_output(
            [sys.executable, Path(converter).with_name('preview_transport.py'), encoder, decoder,
             capture, metadata, '--samples', '48', '--scans-per-frame', '2', '--pipeline',
             '--timestamp-field', 'log_ns', '--compact-preview', '--min-preview-hz', '4'], timeout=5))
        assert fast_preview['compressed_previews'] > 0 and fast_preview['visible_previews'] == 3
        assert fast_preview['preview_hz'] >= 4 and fast_preview['preview_interval_p95_ms'] > 0
        assert fast_preview['received_map_sha256'] == preview['received_map_sha256']
        split_file = work / 'split.xyz13'
        progressive = json.loads(subprocess.check_output(
            [sys.executable, Path(converter).with_name('preview_transport.py'), encoder, decoder,
             capture, metadata, '--samples', '48', '--scans-per-frame', '2', '--pipeline',
             '--timestamp-field', 'log_ns', '--split-grid-points', '5', '--compact-preview',
             '--min-detail-hz', '4', '--decoded-map', split_file], timeout=5))
        assert progressive['detail_frames'] > progressive['detail_groups'] == preview['detail_frames']
        assert progressive['detail_updates_hz'] >= 4
        assert split_file.read_bytes() == subprocess.check_output([decoder, 'decode', 'map'], input=trace.stdout)
        gap_command = [sys.executable, Path(converter).with_name('preview_transport.py'), encoder, decoder,
                       capture, metadata, '--samples', '48', '--scans-per-frame', '3', '--pipeline',
                       '--timestamp-field', 'log_ns', '--ramp-scans', '--split-grid-points', '5',
                       '--flush-on-idle-link-ms', '1', '--detail-buffer-mib', '1']
        if sys.platform != 'win32':
            gap_command += ['--idle-flush-ms', '250']
        gap = json.loads(subprocess.check_output([*gap_command, '--max-detail-gap-ms', '5000',
                                                  '--verify-map', split_file], timeout=10))
        assert gap['exact_map_check']['matched'] == gap['decoded_map_points']
        wrong = work / 'wrong.xyz13'
        wrong.write_bytes(split_file.read_bytes()[:-13])
        invalid = subprocess.run([*gap_command, '--verify-map', wrong], capture_output=True, timeout=10)
        assert invalid.returncode and b'decoded geometry differs' in invalid.stderr
        before = split_file.read_bytes()
        invalid = subprocess.run([*gap_command, '--verify-map', split_file, '--decoded-map', split_file],
                                 capture_output=True, timeout=10)
        assert invalid.returncode and split_file.read_bytes() == before
        assert 0 < gap['detail_buffer_peak_bytes'] <= 1024**2 and gap['flush_on_idle_link_ms'] == 1
        assert gap['ramp_scans'] and gap['detail_worst_gap_ms'] >= gap['detail_first_ms'] > 0
        assert gap['detail_worst_gap_to_scan'] >= gap['detail_worst_gap_from_scan']
        rejected = subprocess.run([*gap_command, '--max-detail-gap-ms', '0.00001'], capture_output=True, timeout=10)
        assert rejected.returncode and b'gap exceeds' in rejected.stderr
        received.write_bytes(send_over_tcp(wire, decoder))
        output = subprocess.check_output(
            [scorer, 'tagged', reference, received, '0.00434'], timeout=5, text=True)
        result = next(csv.DictReader(output.splitlines()))

        replay = [sys.executable, paced_replay, encoder, decoder, capture, metadata,
                  '--align-range-mm', '8', '--scans-per-frame', '2',
                  '--fused-reference', reference, '--cloudquality', scorer,
                  '--max-collision-fraction', '0']
        paced = [*replay, '--rate', '10000']
        report = json.loads(subprocess.check_output([*paced, '--tolerance-m', '0.00434'], timeout=5))
        assert report['observations'] == sum(map(len, scans))
        assert report['map_points'] == len(expected)
        assert report['quality']['matched'] == len(expected)
        assert report['quality']['collision_fraction'] == 0
        assert report['p95_from_first_point_ms'] > 0 and report['network_bytes'] > report['app_bytes']
        bcc = json.loads(subprocess.check_output(
            [*paced, '--grid-mm', '14', '--bcc', '--tolerance-m', '0.008',
             '--mss', '1200', '--packet-overhead-bytes', '64'], timeout=5))
        assert bcc['bcc'] and bcc['quality']['matched'] == len(expected)
        assert bcc['quality']['received_duplicates'] == 0
        assert bcc['network_bytes'] - bcc['app_bytes'] == 2 * 64 * bcc['frames']
        compact = json.loads(subprocess.check_output(
            [*paced, '--grid-mm', '14', '--bcc-compact', '--first-frame-scans', '1',
             '--flush-points', '8', '--tolerance-m', '0.008'], timeout=5))
        assert compact['bcc_compact'] and compact['quality']['matched'] == len(expected)
        assert compact['first_frame_scans'] == 1 and compact['first_frame_ms'] > 0
        assert compact['flush_points'] == 8 and compact['p95_from_scan_ready_ms'] > 0
        blocks = json.loads(subprocess.check_output(
            [*paced, '--grid-mm', '14', '--bcc-blocks', '--tolerance-m', '0.008'], timeout=5))
        assert blocks['bcc_blocks'] and blocks['quality']['matched'] == len(expected)
        ordered = [*paced, '--grid-mm', '8', '--bcc-neighbors', '--tolerance-m', '0.008',
                   '--scans-per-frame', '1', '--ordered-reference', '--site-cache-mib', '1']
        neighbors = json.loads(subprocess.check_output(ordered, timeout=5))
        assert neighbors['bcc_neighbors'] and neighbors['quality']['matched'] == len(expected)
        assert neighbors['site_cache_mib'] == 1
        wider = json.loads(subprocess.check_output([*ordered, '--site-radius-mm', '10', '--morton-entropy'], timeout=5))
        assert wider['morton_entropy'] and wider['site_radius_mm'] == 10 and wider['quality']['matched'] == len(expected)
        concurrent = json.loads(subprocess.check_output([*ordered, '--pipeline'], timeout=5))
        assert concurrent['pipeline'] and not neighbors['pipeline']
        for field in ('quality', 'frames', 'map_points', 'app_bytes', 'network_bytes'):
            assert concurrent[field] == neighbors[field]
        assert neighbors['quality']['matching'] == 'ordered_frames'
        reverse = work / 'reverse.xyz13'
        reverse.write_bytes(b''.join(XYZ_TAG.pack(*point) for point in reversed(expected)))
        fallback = json.loads(subprocess.check_output([*ordered, '--fused-reference', reverse], timeout=5))
        assert fallback['quality']['matching'] == 'global' and fallback['quality']['matched'] == len(expected)
        rejected = subprocess.run(paced, capture_output=True, timeout=5, text=True)
        assert rejected.returncode == 1 and 'collision_fraction' in rejected.stderr
        assert json.loads(rejected.stdout)['quality']['missing'] > 0
        threshold = [*ordered, '--require-channel-fit', '--max-network-mbps']
        subprocess.run([*threshold, '2'], stdout=subprocess.PIPE, check=True, timeout=5)
        for limit, status, message in [('0.0001', 1, 'offered_network_mbps'), ('nan', 2, 'finite')]:
            check = subprocess.run([*threshold, limit], capture_output=True, timeout=5, text=True)
            assert check.returncode == status and message in check.stderr
        overloaded = subprocess.run(
            [*replay, '--rate', '1000000000', '--tolerance-m', '0.00434', '--require-channel-fit'],
            capture_output=True, timeout=5, text=True)
        assert overloaded.returncode == 1 and 'offered_network_mbps' in overloaded.stderr
        timing = json.loads(subprocess.check_output(
            [*replay, '--timestamp-field', 'log_ns', '--tolerance-m', '0.00434'], timeout=5))
        assert timing['input_duration_s'] == 0.026 and timing['input_rate'] is None
        assert timing['p95_from_first_scan_ms'] > 0 and timing['quality']['matched'] == len(expected)
        broken_time = subprocess.run([*replay, '--timestamp-field', 'timebase'],
                                     capture_output=True, timeout=5, text=True)
        assert broken_time.returncode == 2 and 'ordered nanosecond timestamps' in broken_time.stderr
        if report['peak_sender_rss_kib'] and report['peak_receiver_rss_kib']:
            memory = subprocess.run([*paced, '--tolerance-m', '0.00434', '--max-rss-mib', '0.001'],
                                    capture_output=True, timeout=5, text=True)
            assert memory.returncode == 1 and 'peak_sender_rss_mib' in memory.stderr
        missing = work / 'missing-executable'
        for commands in ((missing, decoder), (encoder, missing)):
            failed = subprocess.run(
                [sys.executable, paced_replay, *commands, capture, metadata, '--rate', '10000'],
                capture_output=True, timeout=5, text=True)
            assert failed.returncode == 2 and 'missing-executable' in failed.stderr

    if any(int(result[key]) != len(expected) for key in ('reference', 'received', 'matched')):
        raise ValueError(f'TCP round-trip count mismatch: {result}')
    if any(int(result[key]) for key in ('missing', 'extra', 'received_duplicates')):
        raise ValueError(f'TCP round-trip map mismatch: {result}')
    print(f'TCP round trip delivered {len(expected)} tagged points, {len(wire)} frame bytes')


if __name__ == '__main__':
    run(*sys.argv[1:])
