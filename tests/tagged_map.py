"""Exercise the tagged map sender, byte-stream receiver, and offline scorer."""

import csv
import io
import math
import random
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


STREAM, QUALITY, REPLAY = sys.argv[1:]
XYZ_TAG = struct.Struct('<fffB')
LIVOX = struct.Struct('<fffIBBB')


def tagged(points):
    return b''.join(XYZ_TAG.pack(*point) for point in points)


def score(reference, received, *options):
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        original, decoded = root / 'reference.bin', root / 'decoded.bin'
        original.write_bytes(reference)
        decoded.write_bytes(received)
        output = subprocess.check_output(
            [sys.executable, QUALITY, original, decoded, *options], text=True)
        return next(csv.DictReader(io.StringIO(output)))


def check_stream():
    first = (1.010, 2.0, 3.0, 7)
    second = (1.020, 2.0, 3.0, 7)  # Same 5 cm cell, different point.
    retagged = (*first[:3], 8)
    arbitrary = (-1.234567, 10.1, 0.1, 0)
    origin = (0.0, 0.0, 0.0, 9)
    signed_zero = (-0.0, 0.0, -0.0, 9)
    scans = [first, second, origin, first, arbitrary, retagged, first, signed_zero,
             second, arbitrary, retagged, signed_zero]
    expected = tagged([first, second, origin, arbitrary, retagged])

    for stride in (13, 19):
        data = (tagged(scans) if stride == 13 else
                b''.join(LIVOX.pack(*point[:3], i * 100, i, point[3], 2)
                         for i, point in enumerate(scans)))
        command = [STREAM, 'encode', 'map', str(stride), '4']
        encoded = subprocess.check_output(command, input=data)
        assert encoded == subprocess.check_output(command, input=data[:8 * stride])

        decode = [STREAM, 'decode', 'map']
        with subprocess.Popen(decode, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                              bufsize=0) as receiver:
            for offset in range(0, len(encoded), 7):
                receiver.stdin.write(encoded[offset:offset + 7])
            restored, _ = receiver.communicate(timeout=10)
            assert receiver.returncode == 0
        assert restored == expected
        wrong_size = subprocess.check_output(
            [STREAM, 'encode', 'millimeter', '19'],
            input=LIVOX.pack(1.0, 2.0, 3.0, 0, 0, 7, 0))
        for bad in (encoded[:-1], wrong_size):
            assert subprocess.run(decode, input=bad, capture_output=True).returncode

    quality = score(tagged([retagged, second, arbitrary, first, origin]), restored)
    assert quality['matched'] == '5'
    assert quality['missing'] == quality['extra'] == quality['shifted'] == '0'

    damaged = tagged([first, first, origin, arbitrary, retagged])
    quality = score(expected, damaged)
    assert quality['missing'] == quality['extra'] == '1'


def check_tolerance():
    # A greedy matcher would consume the only candidate for the second point.
    reference = LIVOX.pack(0, 0, 0, 0, 0, 7, 0) + LIVOX.pack(0.1, 0, 0, 0, 0, 7, 0)
    received = tagged([(0, 0, 0, 7), (-0.1, 0, 0, 7), (0.1, 0, 0, 8), (1, 0, 0, 7)])
    quality = score(reference, received, '--reference-stride', '19', '--tolerance-m', '0.11')
    assert quality['matched'] == quality['shifted'] == quality['extra'] == '2'
    assert quality['missing'] == '0'
    assert math.isclose(float(quality['max_shift_m']), 0.1, rel_tol=1e-6)
    assert math.isclose(float(quality['matched_rmse_m']), 0.1, rel_tol=1e-6)


def check_morton():
    rng = random.Random(42)
    largest = ((2**21 - 1) / 1000,) * 3 + (17,)
    points = [(0.0, 0.0, 0.0, 0), largest, (*largest[:3], 18)]
    points += [tuple(rng.randrange(2**21) / 1000 for _ in range(3))
               + (rng.randrange(256),) for _ in range(1000)]
    data = tagged(points)
    command = [STREAM, 'encode', 'map-morton', '13', str(len(points))]
    encoded = subprocess.check_output(command, input=data + data)
    assert encoded[4] == 5
    assert encoded == subprocess.check_output(command, input=data)
    restored = subprocess.check_output([STREAM, 'decode', 'map'], input=encoded)
    assert len(restored) == len(data)
    assert set(XYZ_TAG.iter_unpack(restored)) == set(XYZ_TAG.iter_unpack(data))

    # Off-grid floats and axis spans larger than 21 bits use the old frame.
    for extra in [(-0.3, 0.123456, 0.0, 7), (2**21 / 1000, 0.0, 0.0, 9)]:
        fallback = data + tagged([extra])
        command[-1] = str(len(points) + 1)
        packed = subprocess.check_output(command, input=fallback)
        assert packed[4] == 4
        assert subprocess.check_output([STREAM, 'decode', 'map'], input=packed) == fallback
        # A receiver accepts consecutive frames from both encodings.
        mixed = subprocess.check_output([STREAM, 'decode', 'map'], input=encoded + packed)
        assert mixed == restored + fallback

    assert subprocess.run([STREAM, 'decode', 'map'], input=encoded[:-1],
                          capture_output=True).returncode

    signed_zero = tagged([(-0.0, 0.0, 0.0, 10)])
    positive_zero = tagged([(0.0, 0.0, 0.0, 10)])
    packed = subprocess.check_output(
        [STREAM, 'encode', 'map-morton', '13', '1'], input=signed_zero + positive_zero)
    assert packed[4] == 4
    assert subprocess.check_output([STREAM, 'decode', 'map'], input=packed) == signed_zero


def check_fused_replay():
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        capture, fused = root / 'registered.bin', root / 'fused.bin'
        capture.write_bytes(tagged([(0, 0, 0, 7), (1.02, 0, 0, 7),
                                   (8, 0, 0, 8), (0, 0, 0, 7)]))
        fused.write_bytes(b''.join(LIVOX.pack(x, 0, 0, 0, 0, tag, 0)
                                    for x, tag in [(0, 7), (1, 7), (3, 7)]))
        command = [sys.executable, '-B', REPLAY, STREAM, capture, '--stride', '13',
                   '--batch', '1', '--repeats', '1']
        plain = subprocess.check_output(command, text=True)
        assert 'fused_reference' not in next(csv.DictReader(io.StringIO(plain)))
        command += ['--fused-reference', fused, '--reference-stride', '19',
                    '--tolerance-m', '0.03']
        result = subprocess.run(command + ['--max-collision-fraction', '0.6'],
                                text=True, capture_output=True)
        assert result.returncode == 1 and 'exceeds' in result.stderr
        rows = list(csv.DictReader(io.StringIO(result.stdout)))
        assert len(rows) == 6
        assert {row['mode'] for row in rows} == {'map', 'map-morton'}
        for row in rows:
            assert row['map_points'] == row['fused_reference'] == row['fused_received'] == '3'
            assert row['fused_matched'] == '2'
            assert row['fused_missing'] == row['fused_extra'] == row['fused_shifted'] == '1'
            assert math.isclose(float(row['fused_collision_fraction']), 2/3)
            assert math.isclose(float(row['fused_max_shift_m']), 0.02, abs_tol=1e-6)
        subprocess.run(command + ['--max-collision-fraction', '0.7'], check=True,
                       stdout=subprocess.DEVNULL)


if __name__ == '__main__':
    check_stream()
    check_tolerance()
    check_morton()
    check_fused_replay()
