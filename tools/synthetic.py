"""Generate deterministic packed XYZ float32 test streams in acquisition order."""
import argparse
import random
import struct
from pathlib import Path


def generate(directory, count, seed):
    directory.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    point = struct.Struct('<fff')
    for kind in ('grid', 'revisits', 'noise'):
        with (directory / (kind + '.bin')).open('wb') as out:
            for i in range(count):
                # Eight visits to each patch, with neighboring scanlines.
                idx = (i // 2048) * 256 + i % 256 if kind == 'revisits' else i
                x, y = idx % 512, idx // 512
                z = ((x // 32) + (y // 16)) % 16
                xyz = (x / 8, y / 8, z / 8)
                if kind == 'noise':
                    xyz = tuple(rng.uniform(-50, 50) for _ in range(3))
                out.write(point.pack(*xyz))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--points',type=int,default=524288)
    p.add_argument('--seed',type=int,default=42)
    a = p.parse_args()
    generate(a.directory,a.points,a.seed)
