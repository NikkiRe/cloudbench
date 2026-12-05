"""Extract complete Livox messages from the unchunked ROS2 MCAPs in this dataset."""
import argparse
import collections
from contextlib import nullcontext
import json
import struct
from pathlib import Path


def field_string(buf, offset):
    n = struct.unpack_from('<I', buf, offset)[0]
    return buf[offset + 4:offset + 4 + n].decode(), offset + 4 + n


def extract(source, output, frame_limit):
    schemas, channels, messages = {}, {}, collections.Counter()
    frames = []
    with (open(source, 'rb') if isinstance(source, (str, Path)) else nullcontext(source)) as src, open(output, 'wb') as dst:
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
    if not frames:
        raise ValueError('no Livox frames')
    return dict(source=Path(source if isinstance(source, (str, Path)) else source.name).name, stride=19,
                fields=['x:f32','y:f32','z:f32','offset_time:u32','reflectivity:u8','tag:u8','line:u8'],
                channels=list(channels.values()), messages_seen=dict(messages), frames=frames)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mcap')
    p.add_argument('output')
    p.add_argument('--frames',type=int,default=0)
    a = p.parse_args()
    meta = extract(a.mcap, a.output, a.frames)
    Path(a.output + '.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2))
