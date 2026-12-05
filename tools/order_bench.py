"""Isolate ordering and representation effects with zlib level 6 on Livox frames."""
import csv
import json
import math
import struct
import sys
import zlib
from collections import defaultdict
from pathlib import Path
from combinations import spread,varint

def morton(xyz):
    x,y,z=(v+2**20 for v in xyz)
    return spread(x)|(spread(y)<<1)|(spread(z)<<2)

def run(path):
    totals=defaultdict(int)
    points=changed=time_order=frames=0
    data=path.read_bytes()
    for window in json.loads(Path(str(path)+'.json').read_text())['samples']:
        seen=set()
        for frame in window['frames']:
            n=frame['count']
            rows=[data[19*i:19*i+19] for i in range(points,points+n)]
            xyz=[struct.unpack_from('<fff',r) for r in rows]
            cells=[tuple(math.floor(v/.05) for v in p) for p in xyz]
            keys=[morton(c) for c in cells]
            unique=list(dict.fromkeys(k for k in keys if k not in seen))
            seen.update(unique)
            changed+=len(unique)
            coords=dict(zip(keys,cells))
            def measure(name,buf):
                packed=zlib.compress(buf,6)
                assert zlib.decompress(packed)==buf
                totals[name]+=len(packed)
            for name,ordered in [('arrival',unique),('xyz',sorted(unique,key=coords.get)),('morton',sorted(unique))]:
                measure('map_fixed_'+name,struct.pack('<%dQ'%len(ordered),*ordered))
                if name=='morton':
                    prev=0
                    buf=bytearray()
                    for k in ordered:
                        buf.extend(varint(k-prev));prev=k
                    measure('map_gap_morton',buf)
            times=[struct.unpack_from('<I',r,12)[0] for r in rows]
            time_order+=all(x<y for x,y in zip(times,times[1:]))
            for name,order in [('arrival',list(range(n))),('xyz',sorted(range(n),key=xyz.__getitem__)),('morton',sorted(range(n),key=keys.__getitem__))]:
                buf=b''.join(rows[i] for i in order)
                measure('records_'+name,buf)
                measure('lanes_'+name,b''.join(buf[j::19] for j in range(19)))
                if name!='arrival':
                    idx=struct.pack('<%dH'%n,*order)
                    measure('indices_'+name,idx)
                    restored=[None]*n
                    for j,i in enumerate(struct.unpack('<%dH'%n,idx)):restored[i]=buf[19*j:19*j+19]
                    assert restored==rows
                    if all(x<y for x,y in zip(times,times[1:])):
                        assert sorted((rows[i] for i in order),key=lambda r:struct.unpack_from('<I',r,12)[0])==rows
            points+=n;frames+=1
    for name,size in totals.items():yield path.stem,name,points,changed,frames,time_order,size,8*size/points

if __name__=='__main__':
    w=csv.writer(sys.stdout)
    w.writerow(['dataset','layout','points','new_cells','frames','strict_offset_frames','zlib_bytes','payload_bpp'])
    for p in sys.argv[1:]:w.writerows(run(Path(p)))
