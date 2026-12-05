"""Measure incremental occupancy transmission for points already in one map frame."""
import argparse
import csv
import math
import struct
import sys
import zlib


class OccupancyMap:
    def __init__(self, step):
        self.step = step
        self.cells = set()

    def update(self, points):
        observed = {tuple(math.floor(v / self.step) for v in p) for p in points}
        new = observed.difference(self.cells)
        self.cells.update(new)
        if not new:
            return b''
        body = b''.join(struct.pack('<iii', *cell) for cell in sorted(new))
        payload = zlib.compress(body, 3)
        return struct.pack('<II', len(payload), len(new)) + payload

    def apply(self, frame):
        if not frame:
            return
        size, count = struct.unpack_from('<II', frame)
        if size != len(frame)-8:
            raise ValueError('frame size')
        body = zlib.decompress(frame[8:])
        if len(body) != count*12:
            raise ValueError('cell count')
        self.cells.update(struct.iter_unpack('<iii', body))


def run(step, shift):
    sender, receiver = OccupancyMap(step), OccupancyMap(step)
    size = 0
    peak = 0
    for scan in range(32):
        points = ((0.025 + 0.05*(x+scan*shift), 0.025+0.05*y, 1.025)
                  for x in range(128) for y in range(64))
        frame = sender.update(points)
        receiver.apply(frame)
        if sender.cells != receiver.cells:
            raise ValueError('map roundtrip')
        network = len(frame)+40*math.ceil(len(frame)/1460)
        size += network
        peak = max(peak, network)
    observations = 32*128*64
    return (shift,observations,len(sender.cells),8*size/observations,peak*8/2e6*1000)


if __name__ == '__main__':
    writer=csv.writer(sys.stdout)
    writer.writerow(['shift_cells','observations','final_cells','network_bits_per_observation','max_frame_transmission_ms'])
    for shift in (0,8,64,128):
        writer.writerow(run(.05,shift))
