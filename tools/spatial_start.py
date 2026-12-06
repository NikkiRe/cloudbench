"""Release spatial bands from a short replay while keeping the original scan clock."""
from bisect import bisect_right
from math import isfinite
from struct import Struct

X = Struct('<f')
MAX_BYTES = 64 << 20
BANDS = 8


class SpatialStart:
    """Hold at most one short capture. Each tagged input row leaves exactly once."""
    def __init__(self, stride):
        self.stride = stride
        self.cuts = None
        self.rows = [bytearray() for _ in range(BANDS)]
        self.first = [None] * BANDS

    def append(self, scan, index, final):
        stride = self.stride
        if self.cuts is None and scan:
            # At most 1024 samples of the first nonempty scan. Ignore zero X
            # while choosing boundaries, but always store and send its rows.
            step = max(1, (len(scan) // stride + 1023) // 1024)
            xs = sorted(v for off in range(0, len(scan), step * stride)
                        if (v := X.unpack_from(scan, off)[0]) and isfinite(v))
            self.cuts = [xs[len(xs)*i//BANDS] for i in range(1, BANDS)] if xs else []
        for off in range(0, len(scan), stride):
            band = bisect_right(self.cuts, X.unpack_from(scan, off)[0])
            self.rows[band].extend(scan[off:off+stride])
            if self.first[band] is None:
                self.first[band] = index
        selected = range(BANDS) if final else (index,) if index % 2 == 0 else ()
        first = min((self.first[b] for b in selected if self.rows[b]), default=index)
        data = b''.join(self.rows[b] for b in selected)
        for b in selected:
            self.rows[b].clear()
            self.first[b] = None
        return data, first
