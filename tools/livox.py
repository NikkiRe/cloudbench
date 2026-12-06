"""Extract complete Livox messages from the unchunked ROS2 MCAPs in this dataset."""
import argparse
import collections
from contextlib import ExitStack, nullcontext
import json
import math
import re
import struct
import tempfile
import zipfile
from pathlib import Path, PurePosixPath


def field_string(buf, offset):
    n = struct.unpack_from('<I', buf, offset)[0]
    return buf[offset + 4:offset + 4 + n].decode(), offset + 4 + n


def extract(source, output, frame_limit, *, allow_empty=False):
    schemas, channels, messages = {}, {}, collections.Counter()
    frames = []
    with (open(source, 'rb') if isinstance(source, (str, Path)) else nullcontext(source)) as src, (
        nullcontext(output) if hasattr(output, 'write') else open(output, 'wb')
    ) as dst:
        if src.read(8) != b'\x89MCAP0\r\n':
            raise ValueError('expected MCAP')
        while True:
            header = src.read(9)
            if header.startswith(b'\x89MCAP0\r\n'):
                break
            if len(header) != 9:
                raise ValueError('truncated MCAP')
            op, size = struct.unpack('<BQ', header)
            if op == 3:
                data = src.read(size)
                sid = struct.unpack_from('<H', data)[0]
                schemas[sid] = field_string(data, 2)[0]
            elif op == 4:
                data = src.read(size)
                cid, sid = struct.unpack_from('<HH', data)
                channels[cid] = (field_string(data, 4)[0], schemas[sid])
            elif op == 5:
                cid, _, log_ns, _ = struct.unpack('<HIQQ', src.read(22))
                topic, schema = channels[cid]
                messages[topic] += 1
                if schema != 'livox_ros_driver2/msg/CustomMsg':
                    src.seek(size - 22, 1)
                    continue
                data = src.read(size - 22)
                if data[:4] != b'\x00\x01\x00\x00':
                    raise ValueError('expected little-endian CDR')
                cdr = data[4:]
                sec, ns = struct.unpack_from('<iI', cdr)
                frame_id, pos = field_string(cdr, 8)
                base, count, device, _, length = struct.unpack_from('<QIB3sI', cdr, (pos + 7) & ~7)
                pos = ((pos + 7) & ~7) + 20
                if count != length or len(cdr) - pos not in (20*count, 20*count-1):
                    raise ValueError('unexpected Livox record layout')
                # Keep the canonical field bytes, including -0.0 or a NaN payload.
                packed = bytearray(count * 19)
                for col in range(19):
                    src_col = col + 4 if col < 12 else col - 12 if col < 16 else col
                    packed[col::19] = cdr[pos+src_col:pos+count*20:20]
                dst.write(packed)
                frames.append(dict(timebase=base, count=count, lidar_id=device,
                                   log_ns=log_ns, stamp=[sec, ns], frame=frame_id.rstrip('\0')))
                if frame_limit and len(frames) >= frame_limit:
                    break
            elif op == 6:
                raise ValueError('chunked MCAP requires the MCAP SDK')
            else:
                src.seek(size, 1)
    if not frames and not allow_empty:
        raise ValueError('no Livox frames')
    return dict(source=Path(source if isinstance(source, (str, Path)) else source.name).name, stride=19,
                fields=['x:f32','y:f32','z:f32','offset_time:u32','reflectivity:u8','tag:u8','line:u8'],
                channels=list(channels.values()), messages_seen=dict(messages), frames=frames)


def extract_bag(archive_path, output, frame_limit=0):
    """Concatenate all numbered segments of one ROS 2 recording in acquisition order."""
    with zipfile.ZipFile(archive_path) as archive:
        members = [info for info in archive.infolist() if info.filename.endswith('.mcap')]
        if not members:
            raise ValueError('archive contains no MCAP segments')
        if len(members) > 1:
            numbered = []
            prefixes = set()
            for entry in members:
                match = re.fullmatch(r'(.+)_(\d+)\.mcap', entry.filename)
                if not match:
                    raise ValueError('expected numbered segments of a single ROS 2 bag')
                prefixes.add(match[1])
                numbered.append((int(match[2]), entry))
            numbered.sort(key=lambda pair: pair[0])
            if len(prefixes) != 1 or [n for n, _ in numbered] != list(range(len(members))):
                raise ValueError('expected one bag with consecutive segment numbers starting at zero')
            members = [entry for _, entry in numbered]
        frames, segments = [], []
        for entry in members:
            remaining = frame_limit - len(frames) if frame_limit else 0
            with archive.open(entry) as src:
                info = extract(src, output, remaining, allow_empty=True)
            frames.extend(info['frames'])
            segments.append({'name': PurePosixPath(entry.filename).name, 'scans': len(info['frames'])})
            if frame_limit and len(frames) == frame_limit:
                break
    if not frames:
        raise ValueError('no Livox frames in archive')
    return {'source': Path(archive_path).name, 'stride': info['stride'], 'fields': info['fields'],
            'segments': segments, 'frames': frames}


def write_input_union(records, output):
    """Build a diagnostic reference directly from observations, independent of the codec."""
    record = struct.Struct('<fff5xBx')
    tagged = struct.Struct('<fffB')
    seen = set()
    with records.open('rb') as src, output.open('wb') as dst:
        while chunk := src.read(record.size * 65536):
            for x, y, z, tag in record.iter_unpack(chunk):
                if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                    raise ValueError('nonfinite XYZ in reference input')
                # Normalize signed zeros for identity and preserve the first observation on disk.
                key = tagged.pack(x or 0.0, y or 0.0, z or 0.0, tag)
                if key not in seen:
                    seen.add(key)
                    dst.write(tagged.pack(x, y, z, tag))
    return len(seen)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path, help='unchunked MCAP or a ZIP containing one segmented ROS 2 bag')
    p.add_argument('output')
    p.add_argument('--frames',type=int,default=0)
    p.add_argument('--input-union', type=Path, help='also write distinct input XYZ+tag for diagnostic scoring')
    a = p.parse_args()
    if a.frames < 0:
        p.error('--frames must be nonnegative')
    dest = Path(a.output)
    paths = [a.source, dest, Path(a.output + '.json')]
    if a.input_union:
        paths.append(a.input_union)
    if len({path.resolve() for path in paths}) != len(paths):
        p.error('source, output, metadata and input union need different paths')
    with ExitStack() as stack:
        temp = stack.enter_context(tempfile.TemporaryDirectory(dir=dest.parent))
        records, manifest = Path(temp) / 'records', Path(temp) / 'manifest'
        if a.source.suffix.lower() == '.zip':
            with records.open('wb') as out:
                meta = extract_bag(a.source, out, a.frames)
        else:
            meta = extract(a.source, records, a.frames)
        if a.input_union:
            ref_dir = stack.enter_context(tempfile.TemporaryDirectory(dir=a.input_union.parent))
            reference = Path(ref_dir) / 'reference'
            meta['input_union_points'] = write_input_union(records, reference)
        manifest.write_text(json.dumps(meta, ensure_ascii=False, indent=2))
        records.replace(dest)
        manifest.replace(a.output + '.json')
        if a.input_union:
            reference.replace(a.input_union)
