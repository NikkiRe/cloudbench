"""Compress a new cloud or replay a capture. All coordinates must be in metres."""
import argparse
import csv
from contextlib import closing
import json
import math
import shutil
import sqlite3
import struct
import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

from revisit_input import capture_timing, counts_from_metadata, validate_capture_size, write_scans
from revisit_tcp import score_in_frames, score_pair
from map_soak import read_map_frame
from spatial_start import MAX_BYTES

HERE = Path(__file__).resolve().parent
XYZ = struct.Struct('<fffB')
PLY_TYPES = dict(char='b', int8='b', uchar='B', uint8='B', short='h', int16='h',
                 ushort='H', uint16='H', int='i', int32='i', uint='I', uint32='I',
                 float='f', float32='f', double='d', float64='d')
# grid mm, scans per group, grid points per part, preview samples, TCP segments per part
PROFILES = {'balanced': (6, 20, 12000, 128, 1), 'hangar': (14, 64, 24000, 16, 4),
            'compact-start': (12, 20, 24000, 128, 4), 'spatial-start': (12, 1, 24000, 128, 4)}
STARTUP_SCANS = 8


def select_profile(requested, scans, duration, observations, source_bytes):
    if requested != 'auto':
        return requested
    if (duration is not None and 2 <= scans <= STARTUP_SCANS and duration <= 1.0
            and observations * XYZ.size > duration * 250000):
        return 'spatial-start' if scans == STARTUP_SCANS and source_bytes <= MAX_BYTES else 'compact-start'
    return 'balanced'


def point(values):
    xyz = [float(v) for v in values[:3]]
    if not all(math.isfinite(v) for v in xyz):
        raise ValueError('coordinates must be finite')
    tag = int(values[3]) if len(values) == 4 else 0
    if not 0 <= tag <= 255 or (len(values) == 4 and isinstance(values[3], float) and tag != values[3]):
        raise ValueError('tag must be an integer between 0 and 255')
    return XYZ.pack(*xyz, tag)


def text_points(path):
    with path.open(encoding='utf-8-sig') as source:
        is_csv = path.suffix.lower() == '.csv'
        header_seen = False
        for line_num, line in enumerate(source, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            fields = next(csv.reader([line], skipinitialspace=True)) if is_csv else line.split()
            if not header_seen and [v.strip().lower() for v in fields] in (['x','y','z'], ['x','y','z','tag']):
                header_seen = True
                continue
            header_seen = True
            try:
                if len(fields) not in (3, 4):
                    raise ValueError('expected X Y Z [tag]')
                yield point(fields)
            except (ValueError, OverflowError, struct.error) as exc:
                raise ValueError(f'{path}:{line_num}: {exc}') from exc


def ply_points(path):
    """Vertex-only PLY with scalar properties, ASCII or little-endian binary."""
    with path.open('rb') as f:
        if f.readline(16).strip() != b'ply':
            raise ValueError('invalid PLY signature')
        fmt = count = None
        names, types = [], []
        while True:
            line = f.readline(16384)
            if not line or not line.endswith(b'\n'):
                raise ValueError('incomplete PLY header')
            row = line.decode('ascii').split()
            if not row or row[0] in ('comment', 'obj_info'):
                continue
            if row == ['end_header']:
                break
            if len(row) == 3 and row[0] == 'format' and row[2] == '1.0' and fmt is None:
                fmt = row[1]
            elif len(row) == 3 and row[:2] == ['element', 'vertex'] and count is None:
                count = int(row[2])
            elif len(row) == 3 and row[0] == 'property' and row[1] in PLY_TYPES and count is not None:
                types.append(PLY_TYPES[row[1]])
                names.append(row[2])
            else:
                raise ValueError('expected point-only PLY with scalar vertex properties; export XYZ instead')
        if (fmt not in ('ascii', 'binary_little_endian') or count is None or count <= 0 or
                len(set(names)) != len(names) or not {'x', 'y', 'z'}.issubset(names)):
            raise ValueError('expected nonempty ASCII or little-endian PLY with x/y/z properties')
        cols = [names.index(k) for k in ('x', 'y', 'z')]
        if 'tag' in names:
            cols.append(names.index('tag'))
        layout = struct.Struct('<' + ''.join(types))
        for i in range(count):
            if fmt == 'ascii':
                values = f.readline().decode('ascii').split()
                if len(values) != len(names):
                    raise ValueError(f'incomplete PLY vertex {i+1}')
            else:
                record = f.read(layout.size)
                if len(record) != layout.size:
                    raise ValueError(f'incomplete PLY vertex {i+1}')
                values = layout.unpack(record)
            yield point([values[c] for c in cols])
        if (fmt == 'binary_little_endian' and f.read(1)) or (fmt == 'ascii' and any(line.strip() for line in f)):
            raise ValueError('unexpected data after declared PLY vertices')


def write_union(binary, stride, target, scratch):
    """Deduplicate original XYZ+tag independently, outside the timed replay."""
    record = XYZ if stride == 13 else struct.Struct('<fff5xBx')
    with closing(sqlite3.connect(scratch)) as db, db:
        db.execute('CREATE TABLE points(k BLOB UNIQUE NOT NULL)')
        with binary.open('rb') as src:
            while block := src.read(stride * 65536):
                db.executemany('INSERT OR IGNORE INTO points VALUES (?)',
                               ((XYZ.pack(x or 0., y or 0., z or 0., t),)
                                for x, y, z, t in record.iter_unpack(block)))
        with target.open('wb') as dst:
            dst.writelines(k for k, in db.execute('SELECT k FROM points ORDER BY rowid'))


def export_ply(binary, dest):
    count = binary.stat().st_size // XYZ.size
    with binary.open('rb') as src, dest.open('wb') as out:
        out.write((f'ply\nformat binary_little_endian 1.0\nelement vertex {count}\n'
                   'property float x\nproperty float y\nproperty float z\nproperty uchar tag\n'
                   'end_header\n').encode('ascii'))
        shutil.copyfileobj(src, out, length=1 << 20)


def run(a):
    src = a.source.resolve(strict=True)
    suffix = src.suffix.lower()
    if suffix not in ('.mcap', '.zip', '.xyz13', '.bin', '.xyz', '.txt', '.csv', '.ply'):
        raise ValueError('unsupported file. Export XYZ in metres or supply supported Livox MCAP')
    build = a.build_dir.resolve()
    encoder, decoder, scorer = [build / name for name in ('cloudrevisit', 'cloudstream', 'cloudquality')]
    if not all(p.is_file() for p in (encoder, decoder, scorer)):
        raise ValueError('build executables first with: python3 tools/check.py')
    if a.reference_map and not a.reference_map.is_file():
        raise ValueError('reference map must be an existing XYZ+tag 13-byte file')
    if a.out:
        out = a.out.resolve()
        out.mkdir(parents=True, exist_ok=True)
        if any(out.iterdir()):
            raise ValueError(f'use a new or empty output directory: {out}')
    else:
        out = Path(tempfile.mkdtemp(prefix='cloudbench-run-', dir=Path.cwd()))
    print(f'Output: {out}', file=sys.stderr, flush=True)
    binary, metadata, stride = src, None, None
    if suffix in ('.zip', '.mcap'):
        print('Extracting Livox scans…', file=sys.stderr, flush=True)
        binary = out / 'capture.bin'
        subprocess.run([sys.executable, HERE / 'livox.py', src, binary], check=True)
        metadata, stride = Path(str(binary) + '.json'), 19
    elif suffix in ('.xyz', '.txt', '.csv', '.ply'):
        binary, stride = out / 'input.xyz13', 13
        with binary.open('wb') as f:
            f.writelines(ply_points(src) if suffix == '.ply' else text_points(src))
    else:
        sidecar = Path(str(src) + '.json')
        metadata = a.metadata or (sidecar if sidecar.exists() else None)
        stride = 13 if suffix == '.xyz13' else None
    info = json.loads(metadata.read_text()) if metadata else None
    declared = info.get('stride') if isinstance(info, dict) else None
    if declared is not None and (type(declared) is not int or declared not in (13, 19)):
        raise ValueError('unsupported stride in manifest')
    widths = {x for x in (stride, declared, a.stride) if x is not None}
    if len(widths) != 1 or next(iter(widths)) not in (13, 19):
        raise ValueError('unknown or conflicting layout: specify --stride 13 or 19 for a raw .bin')
    stride = widths.pop()
    size = binary.stat().st_size
    if not size or size % stride:
        raise ValueError('empty cloud or truncated point record')
    n = size // stride
    if info is None:
        batch = max(1, min(100000, a.rate // 10)) if a.rate else 20000
        counts = [min(batch, n - i) for i in range(0, n, batch)]
        metadata = out / 'counts.json'
        metadata.write_text(json.dumps(counts))
    else:
        counts = counts_from_metadata(info, metadata)
    validate_capture_size(size, counts, stride)
    frames = info.get('frames', []) if isinstance(info, dict) else []
    stamp = a.timestamp_field
    if stamp is None:
        stamp = next((name for name in ('timebase', 'log_ns') if frames and
                      all(type(frame.get(name)) is int for frame in frames) and
                      frames[0][name] < frames[-1][name]), None)
    if a.timestamp_field and (not frames or not all(stamp in f for f in frames)):
        raise ValueError(f'no {stamp} timestamps in the input')
    recorded = bool(stamp and len(counts) > 1)
    if not a.rate and not recorded and len(frames) > 1 and any(
            'timebase' in f or 'log_ns' in f for f in frames):
        raise ValueError('capture time is incomplete or has zero duration; use --rate for a simulation')
    duration = capture_timing(counts, a.rate, stamp, info)[1][-1] if a.rate or recorded else None
    profile = select_profile(a.profile, len(counts), duration, n, size)
    if profile == 'spatial-start' and duration is None:
        raise ValueError('spatial-start requires timed input')
    grid, group, parts, samples, chunks = PROFILES[profile]
    restored = out / 'restored.xyz13'
    report = dict(source=src.name, observations=n, requested_profile=a.profile, profile=profile, grid_mm=grid,
                  geometry_reference=('unique input XYZ+tag' if a.check_input else
                                      str(a.reference_map) if a.reference_map else 'not supplied'),
                  channel_fit=None)
    verify = a.check_input or a.reference_map is not None
    group_counts = []
    if a.rate or recorded:
        cmd = [sys.executable, HERE / 'preview_transport.py', encoder, decoder, binary, metadata,
               '--stride', str(stride), '--radius-mm', '0', '--grid-mm', str(grid), '--site-radius-mm', '8',
               '--scans-per-frame', str(group), '--split-grid-points', str(parts), '--samples', str(samples),
               '--chunk-segments', str(chunks), '--pipeline', '--morton-entropy',
               '--idle-flush-ms', '250', '--flush-on-idle-link-ms', '350', '--detail-buffer-mib', '8',
               '--compact-preview', '--mss', '1448', '--packet-overhead-bytes', '64', '--decoded-map', restored]
        if profile == 'spatial-start':
            cmd.append('--spatial-start')
        elif profile == 'compact-start':
            cmd += ['--startup-group-scans', str(STARTUP_SCANS)]
        else:
            cmd.append('--ramp-scans')
        cmd += ['--input-rate', str(a.rate)] if a.rate else ['--timestamp-field', stamp]
        print(f'Replaying {n:,} observations over loopback TCP…', file=sys.stderr, flush=True)
        if verify:
            cmd.append('--include-group-counts')
        timed = json.loads(subprocess.check_output(cmd))
        group_counts = timed.pop('group_counts', [])
        print(f"TCP {timed['offered_mbps']:.3f} Mbit/s, {timed['decoded_map_points']:,} map points.",
              file=sys.stderr, flush=True)
        report.update(mode='simulated_tcp' if a.rate else 'recorded_tcp', input_rate=a.rate, timestamp_field=None if a.rate else stamp,
                      channel_fit=timed['offered_mbps'] <= 2, **timed)
        report['input_map_bytes_per_network_byte'] = n * 13 / timed['network_bytes']
    else:
        packed = out / 'map.cld'
        with packed.open('wb') as dst, subprocess.Popen(
                [encoder, str(stride), '0', str(grid), str(group), '--bcc-neighbors', '--site-radius-mm=8',
                 '--pipeline', '--morton-entropy'], stdin=subprocess.PIPE, stdout=dst) as proc:
            try:
                write_scans(binary, counts, stride, proc.stdin)
            finally:
                proc.stdin.close()
            if proc.wait():
                raise RuntimeError('map encoder failed')
        with packed.open('rb') as wire, restored.open('wb') as dst:
            subprocess.run([decoder, 'decode', 'map'], stdin=wire, stdout=dst, check=True)
        if verify:
            with packed.open('rb') as wire:
                while (frame := read_map_frame(wire)) is not None:
                    group_counts.append(frame[1])
        report.update(mode='offline', encoded_bytes=packed.stat().st_size,
                      decoded_map_points=restored.stat().st_size // 13,
                      input_map_bytes_per_encoded_byte=n * 13 / packed.stat().st_size)
    if a.export_ply:
        export_ply(restored, out / 'restored.ply')
    if a.reference_map or a.check_input:
        # Keep the timing available while the optional large-map comparison runs.
        (out / 'report.json').write_text(json.dumps(report | {'verification_status': 'pending'},
                                                    indent=2, ensure_ascii=False) + '\n')
        print('Checking geometry after replay (large maps can take several minutes)…',
              file=sys.stderr, flush=True)
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            scratch = Path(tmp)
            ref = a.reference_map
            if a.check_input:
                ref = scratch / 'reference.xyz13'
                write_union(binary, stride, ref, scratch / 'points.db')
            opts = SimpleNamespace(fused_reference=ref, reference_stride=13, tolerance_m=0.008)
            q = score_in_frames(scorer, opts, restored, group_counts, scratch)
            if q is None:
                q = score_pair(scorer, ref, restored, 0.008, 13)
                q['matching'] = 'global'
            else:
                q['matching'] = 'ordered_groups_or_exact'
        report.update(verification_status='completed', geometry=q,
                      geometry_fit=(q['missing'] == q['extra'] == q['reference_duplicates'] ==
                                    q['received_duplicates'] == 0))
    data = json.dumps(report, indent=2, ensure_ascii=False)
    (out / 'report.json').write_text(data + '\n')
    print(data)
    return int(report['channel_fit'] is False or report.get('geometry_fit') is False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('--out', type=Path, help='new or empty output directory (default: create one)')
    p.add_argument('--build-dir', type=Path, default=HERE.parent / 'build')
    p.add_argument('--profile', choices=('auto', *PROFILES), default='auto',
                   help='auto selects a startup profile for short bandwidth-constrained captures, balanced otherwise')
    p.add_argument('--rate', type=int, help='explicitly simulate input at this many observations/s')
    p.add_argument('--metadata', type=Path, help='scan manifest for packed binary input')
    p.add_argument('--stride', type=int, choices=(13, 19), help='packed binary record size')
    p.add_argument('--timestamp-field', choices=('timebase', 'log_ns'), help='recorded clock (default: timebase, else log_ns)')
    p.add_argument('--export-ply', action='store_true', help='also save restored.ply for a 3D viewer')
    quality = p.add_mutually_exclusive_group()
    quality.add_argument('--check-input', action='store_true', help='score the decoded map against the distinct original XYZ+tag; uses scratch disk after replay')
    quality.add_argument('--reference-map', type=Path, help='unique registered XYZ+tag, 13 bytes per point, tolerance 8 mm')
    a = p.parse_args()
    if a.timestamp_field and a.rate:
        p.error('choose recorded timestamps or simulated rate')
    if a.rate is not None and a.rate <= 0:
        p.error('rate must be positive')
    if (a.metadata or a.stride) and a.source.suffix.lower() not in ('.bin', '.xyz13'):
        p.error('metadata and stride apply only to packed binary input')
    try:
        return run(a)
    except (OSError, ValueError, RuntimeError, OverflowError, sqlite3.Error, subprocess.CalledProcessError) as exc:
        p.exit(2, f'{exc}\n')


if __name__ == '__main__':
    sys.exit(main())
