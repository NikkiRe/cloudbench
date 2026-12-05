"""Measure geometry lost at voxelization, independently of any entropy coder."""
import argparse
import csv
import math
import struct
import sys
from pathlib import Path


def points(data,stride):
    if stride < 12 or len(data)%stride:
        raise ValueError('incomplete XYZ records')
    return [struct.unpack_from('<fff',data,i) for i in range(0,len(data),stride)]


def report(rows, depth):
    unique = set(rows)
    low = tuple(map(min, zip(*rows)))
    extent = max(max(p[a] for p in rows) - low[a] for a in range(3))
    step = extent / (2**depth - 1) if extent else 1.0
    cells = set()
    error = []
    for p in rows:
        cell = tuple(round((v-origin)/step) for v,origin in zip(p,low))
        cells.add(cell)
        error.append(math.dist(p,tuple(origin+i*step for i,origin in zip(cell,low))))
    # One occupancy symbol for every non-leaf node including the root.
    level = cells
    nodes = 0
    for _ in range(depth):
        level = {(x//2,y//2,z//2) for x,y,z in level}
        nodes += len(level)
    return (len(rows), len(unique), len(cells), len(unique)-len(cells), nodes, step,
            math.sqrt(sum(x*x for x in error)/len(error)),sorted(error)[math.ceil(.95*len(error))-1])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('file',type=Path)
    p.add_argument('stride',type=int)
    p.add_argument('--batch',type=int,default=8192)
    a = p.parse_args()
    writer=csv.writer(sys.stdout)
    writer.writerow(['block','depth','points','unique_xyz','occupied','merged_unique','internal_nodes',
                     'step_m','coordinate_rmse_m','coordinate_p95_m'])
    with a.file.open('rb') as src:
        for index,data in enumerate(iter(lambda:src.read(a.batch*a.stride),b'')):
            rows=points(data,a.stride)
            for depth in (8,10,12,16):
                writer.writerow((index, depth, *report(rows,depth)))
