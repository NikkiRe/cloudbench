import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

cli, build = sys.argv[1:]
def run(src, name, *options, status=0):
    out = root / name
    cmd = [sys.executable, cli, src, '--build-dir', build, '--out', out, *options]
    proc = subprocess.run(cmd, capture_output=True, timeout=15)
    assert proc.returncode == status, (cmd, proc.stdout, proc.stderr)
    return json.loads((out / 'report.json').read_text()) if status <= 1 else None

with tempfile.TemporaryDirectory() as work:
    root = Path(work)
    pts = [(0.0, 0.0, 0.0, 1), (.006, 0.0, 0.0, 2), (.006, 0.0, 0.0, 1)]
    ref = root / 'ref.xyz13'
    ref.write_bytes(b''.join(struct.pack('<fffB', *p) for p in pts))
    rows = pts + pts[:1]
    src = root / 'test.csv'
    src.write_text('x,y,z,tag\n' + ''.join(','.join(map(str, r)) + '\n' for r in rows))
    first = run(src, 'csv', '--check-input', '--export-ply')
    assert first['mode'] == 'offline' and first['channel_fit'] is None and first['geometry_fit']
    assert first['geometry']['matched'] == first['decoded_map_points'] == 3 and first['observations'] == 4
    assert (root/'csv/map.cld').stat().st_size == first['encoded_bytes']
    assert run(root/'csv/restored.ply', 'reimport', '--reference-map', ref)['geometry_fit']
    for fmt in ('ascii', 'binary_little_endian'):
        src = root / (fmt + '.ply')
        with src.open('wb') as f:
            f.write((f'ply\nformat {fmt} 1.0\ncomment sample\nelement vertex 4\n'
                     'property uchar tag\nproperty float z\nproperty float x\nproperty float y\nend_header\n').encode())
            for x,y,z,t in rows:
                f.write((f'{t} {z} {x} {y}\n').encode() if fmt=='ascii' else struct.pack('<Bfff',t,z,x,y))
        r = run(src, fmt, '--reference-map', ref)
        assert r['geometry_fit'] and r['geometry']['matched'] == 3
    # Without a tag the synthetic input has a constant tag of zero.
    src = root / 'plain.xyz'
    src.write_text('1 2 3\n')
    assert run(src,'plain')['geometry_reference'] == 'not supplied'
    assert (root/'plain/restored.xyz13').read_bytes()[-1] == 0
    run(src, 'plain', status=2)
    src.write_text('0 0 nan\n')
    run(src, 'invalid', status=2)
    raw = root / 'cloud.bin'
    raw.write_bytes(ref.read_bytes())
    run(raw,'ambiguous',status=2)
    (root/'cloud.bin.json').write_text(json.dumps({'stride':13, 'frames':[
        {'timebase': 1000000000, 'count': 1}, {'timebase': 1090000000, 'count': 2}]}))
    t = run(raw, 'recorded', '--reference-map', ref)
    assert t['mode'] == 'recorded_tcp' and t['channel_fit'] and t['geometry_fit']
    (root/'cloud.bin.json').write_text(json.dumps({'stride':13, 'frames':[
        {'timebase': 0, 'log_ns': 1000000000, 'count': 1},
        {'timebase': 0, 'log_ns': 1090000000, 'count': 2}]}))
    t = run(raw, 'log-clock', '--check-input')
    assert t['timestamp_field'] == 'log_ns' and t['geometry_fit']
    t = run(ref, 'synthetic', '--rate','30','--reference-map',ref)
    assert t['mode']=='simulated_tcp' and t['channel_fit'] and t['geometry_fit']
    # At high offered rate even one small scan cannot pay its packet headers.
    t = run(ref,'over','--rate','1000000',status=1)
    assert not t['channel_fit']
    r = run(root/'csv/input.xyz13','mismatch','--reference-map',root/'plain/restored.xyz13',status=1)
    assert not r['geometry_fit']
