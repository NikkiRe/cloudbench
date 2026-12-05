"""Replay Livox windows, compare encodings of the identical occupancy grid."""
import argparse
import csv
import json
import math
import statistics
import struct
import sys
import time
import zlib
from pathlib import Path

def varint(x):
    out=bytearray()
    while x>=128:
        out.append((x&127)|128)
        x>>=7
    out.append(x)
    return out

def integer(it):
    value=0
    for shift in range(0,70,7):
        byte=next(it)
        value|=(byte&127)<<shift
        if byte<128:return value
    raise ValueError('invalid integer')

def spread(x):
    if not 0<=x<2**21:raise ValueError('coordinate overflow')
    x=(x|(x<<32))&0x1f00000000ffff
    x=(x|(x<<16))&0x1f0000ff0000ff
    x=(x|(x<<8))&0x100f00f00f00f00f
    x=(x|(x<<4))&0x10c30c30c30c30c3
    return (x|(x<<2))&0x1249249249249249

class Morton:
    def pack(self,keys):
        out=bytearray()
        prev=0
        for key in sorted(keys):
            out.extend(varint(key-prev))
            prev=key
        return out
    def unpack(self,data):
        key=0
        it=iter(data)
        while True:
            try: diff=integer(it)
            except StopIteration:return
            key+=diff
            yield key

class SiblingMasks:
    def pack(self,keys):
        masks={}
        for key in keys:
            parent=key>>3
            masks[parent]=masks.get(parent,0)|(1<<(key&7))
        out=bytearray()
        prev=0
        for parent,mask in sorted(masks.items()):
            out.extend(varint(parent-prev))
            out.append(mask)
            prev=parent
        return out
    def unpack(self,data):
        parent=0
        it=iter(data)
        while True:
            try: diff=integer(it)
            except StopIteration:return
            parent+=diff
            mask=next(it)
            for i in range(8):
                if mask&(1<<i):yield (parent<<3)|i

# 8x8x8 tiles. A flat tile stores its axis, offset, and occupied pixels.
# All other tiles store an exact sparse list of local Morton indices.
_COORD=[tuple(sum(((k>>(3*b+a))&1)<<b for b in range(3)) for a in range(3)) for k in range(512)]
_LOCAL={p:k for k,p in enumerate(_COORD)}
class PlaneTiles:
    def pack(self,keys):
        tiles={}
        for k in keys:tiles.setdefault(k>>9,[]).append(k&511)
        out=bytearray();prev=0
        for tile,local in sorted(tiles.items()):
            out.extend(varint(tile-prev));prev=tile
            coords=[_COORD[k] for k in local]
            axis=next((a for a in range(3) if len(local)>=6 and all(p[a]==coords[0][a] for p in coords)),None)
            if axis is None:
                out.append(24); out.extend(varint(len(local)))
                last=0
                for k in sorted(local):out.extend(varint(k-last));last=k
            else:
                out.append(8*axis+coords[0][axis])
                mask=sum(1<<(p[(axis+1)%3]+8*p[(axis+2)%3]) for p in coords)
                out.extend(mask.to_bytes(8,'little'))
        return out
    def unpack(self,data):
        tile=0;it=iter(data)
        while True:
            try:diff=integer(it)
            except StopIteration:return
            tile+=diff
            tag=next(it)
            if tag==24:
                k=0
                for _ in range(integer(it)):
                    k+=integer(it);yield (tile<<9)|k
            else:
                axis,off=divmod(tag,8)
                mask=int.from_bytes(bytes(next(it) for _ in range(8)),'little')
                for i in range(64):
                    if mask&(1<<i):
                        p=[0]*3
                        p[axis]=off;p[(axis+1)%3]=i%8;p[(axis+2)%3]=i//8
                        yield (tile<<9)|_LOCAL[tuple(p)]

def replay(frames,method,incremental,level,rate):
    bits=points=0
    enc=[];dec=[];lags=[]
    for window in frames:
        reference=set();sender=set();receiver=set()
        arrival=encoder=link=decoder=0
        for keys,n,prep in window:
            reference.update(keys)
            t=time.perf_counter()
            batch=keys-sender if incremental else keys
            sender.update(keys)
            payload=zlib.compress(method.pack(batch),level)
            frame=struct.pack('<I',len(payload))+payload
            e=prep+time.perf_counter()-t
            t=time.perf_counter()
            size,=struct.unpack_from('<I',frame)
            assert size==len(frame)-4
            receiver.update(method.unpack(zlib.decompress(frame[4:])))
            d=time.perf_counter()-t
            if receiver!=reference:raise ValueError('occupancy mismatch')
            wire=8*(len(frame)+40*math.ceil(len(frame)/1460))
            bits+=wire;points+=n
            start=arrival;arrival+=n/rate
            encoder=max(arrival,encoder)+e
            link=max(encoder,link)+wire/2e6
            decoder=max(link,decoder)+d
            enc.append(e*1000);dec.append(d*1000);lags.append((decoder-start)*1000)
    def p95(values):return sorted(values)[math.ceil(.95*len(values))-1]
    return [points,bits/points,bits/points*rate/1e6,p95(enc),p95(dec),p95(lags)]

def prepare(path,step):
    data=path.read_bytes()
    meta=json.loads(Path(str(path)+'.json').read_text())
    windows=[];offset=0
    for sample in meta['samples']:
        frames=[]
        for f in sample['frames']:
            n=f['count'];t=time.perf_counter()
            cells=set()
            for p in range(offset,offset+19*n,19):
                xyz=struct.unpack_from('<fff',data,p)
                cells.add(tuple(math.floor(v/step) for v in xyz))
            keys={spread(x+2**20)|(spread(y+2**20)<<1)|(spread(z+2**20)<<2) for x,y,z in cells}
            frames.append((keys,n,time.perf_counter()-t));offset+=19*n
        windows.append(frames)
    if offset!=len(data):raise ValueError('metadata count mismatch')
    return windows

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('files',type=Path,nargs='+')
    p.add_argument('--family',choices=['all','planes'],default='all')
    a=p.parse_args()
    w=csv.writer(sys.stdout)
    w.writerow(['dataset','step_cm','method','incremental','zlib_level','rate','points','net_bpp','net_mbps','encode_p95_ms','decode_p95_ms','end_to_end_p95_ms'])
    for path in a.files:
        for cm in [5,10]:
            frames=prepare(path,cm/100)
            for method in ((PlaneTiles(),) if a.family=='planes' else (Morton(),SiblingMasks(),PlaneTiles())):
                for incremental in (False,True):
                    for level in (1,6):
                        for rate in (60000,1000000):
                            w.writerow([path.stem,cm,type(method).__name__,int(incremental),level,rate,*replay(frames,method,incremental,level,rate)])
