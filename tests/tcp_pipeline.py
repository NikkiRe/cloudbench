"""Check capture framing, compression, TCP transport and map scoring."""

import csv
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


def run(converter, encoder, decoder, scorer):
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
        metadata.write_text(json.dumps({'frames': [{'count': len(scan)} for scan in scans]}))
        reference.write_bytes(b''.join(XYZ_TAG.pack(*point) for point in expected))

        framed = subprocess.check_output(
            [sys.executable, converter, capture, metadata, '--stride', '19'], timeout=5)
        wire = subprocess.check_output(
            [encoder, '19', '3', '5', '2', '25', '--align-range-mm=8'],
            input=framed, timeout=5)
        received.write_bytes(send_over_tcp(wire, decoder))
        output = subprocess.check_output(
            [scorer, 'tagged', reference, received, '0.00434'], timeout=5, text=True)
        result = next(csv.DictReader(output.splitlines()))

    if any(int(result[key]) != len(expected) for key in ('reference', 'received', 'matched')):
        raise ValueError(f'TCP round-trip count mismatch: {result}')
    if any(int(result[key]) for key in ('missing', 'extra', 'received_duplicates')):
        raise ValueError(f'TCP round-trip map mismatch: {result}')
    print(f'TCP round trip delivered {len(expected)} tagged points, {len(wire)} frame bytes')


if __name__ == '__main__':
    run(*sys.argv[1:])
