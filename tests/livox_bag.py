"""Verify complete and limited replays across ROS 2 bag segment boundaries."""

import json
import struct
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path


def field(value):
    return struct.pack('<I', len(value)) + value


def record(opcode, payload):
    return struct.pack('<BQ', opcode, len(payload)) + payload


def segment(scans):
    magic = b'\x89MCAP0\r\n'
    schema = record(3, struct.pack('<H', 1) + field(b'livox_ros_driver2/msg/CustomMsg'))
    channel = record(4, struct.pack('<HH', 1, 1) + field(b'/livox/lidar'))
    messages = bytearray()
    for tick in scans:
        header = struct.pack('<II', 0, tick) + field(b'lidar\0')
        header += bytes(-len(header) % 8) + struct.pack('<QIB3xI', tick, 1, 0, 1)
        point = struct.pack('<IfffBBB', 7, float(tick), 0.0, -0.0, 1, 2, 3)
        messages.extend(record(5, struct.pack('<HIQQ', 1, 0, tick, tick) +
                               b'\0\1\0\0' + header + point))
    return magic + schema + channel + messages + magic


with tempfile.TemporaryDirectory() as work:
    directory = Path(work)
    archive, dest = directory / 'route.zip', directory / 'packed'
    meta = directory / 'packed.json'
    command = [sys.executable, sys.argv[1], archive, dest]
    with zipfile.ZipFile(archive, 'w') as bag:
        for index in reversed(range(12)):
            scans = [] if index == 0 else [index * 2, index * 2 + 1]
            bag.writestr(f'route/route_{index}.mcap', segment(scans))
    expected = b''.join(struct.pack('<fffIBBB', tick, 0.0, -0.0, 7, 1, 2, 3)
                        for tick in range(2, 24))
    reference = directory / 'union'
    subprocess.run([*command, '--input-union', reference], check=True)
    report = json.loads(meta.read_text())
    assert dest.read_bytes() == expected
    assert [frame['timebase'] for frame in report['frames']] == list(range(2, 24))
    assert report['segments'][0]['scans'] == 0 and len(report['segments']) == 12
    assert report['input_union_points'] == 22
    assert reference.read_bytes() == b''.join(struct.pack('<fffB', tick, 0.0, -0.0, 2)
                                              for tick in range(2, 24))
    subprocess.run([*command, '--frames', '3'], check=True)
    assert dest.read_bytes() == expected[:3 * 19]
    assert [frame['timebase'] for frame in json.loads(meta.read_text())['frames']] == [2, 3, 4]
    saved = meta.read_bytes()
    with zipfile.ZipFile(archive, 'w') as bag:
        bag.writestr('route_0.mcap', segment([1]))
        bag.writestr('route_2.mcap', segment([2]))
    assert subprocess.run(command, capture_output=True).returncode
    assert dest.read_bytes() == expected[:3 * 19] and meta.read_bytes() == saved
