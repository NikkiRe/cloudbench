"""Profile packed point records and optional Livox frame metadata."""
import argparse
import collections
import hashlib
import json
import math
import struct
from pathlib import Path


def profile(path, stride, frame_meta=None):
    if stride<12: raise ValueError('record too short')
    lo, hi = [math.inf]*3, [-math.inf]*3
    total=finite=zero=mm=0
    distinct=set()
    ranges={}
    flags=collections.Counter()
    lines=collections.Counter()
    sha=hashlib.sha256()
    with Path(path).open('rb') as src:
        for buf in iter(lambda:src.read(stride*16384),b''):
            if len(buf)%stride:raise ValueError('invalid record')
            sha.update(buf)
            for i in range(0,len(buf),stride):
                total+=1
                xyz=struct.unpack_from('<fff',buf,i)
                if not all(map(math.isfinite,xyz)):continue
                finite+=1
                distinct.add(xyz)
                zero+=xyz==(0.,0.,0.)
                for axis,v in enumerate(xyz):
                    lo[axis]=min(lo[axis],v)
                    hi[axis]=max(hi[axis],v)
                    if abs(v*1000)<=2**28:
                        mm+=struct.pack('<f',round(v*1000)/1000.)==buf[i+axis*4:i+axis*4+4]
                if stride==19 and frame_meta:
                    vals=struct.unpack_from('<IBBB',buf,i+12)
                    for name,v in zip(('offset_time','reflectivity','tag','line'),vals):
                        low,high=ranges.get(name,(v,v))
                        ranges[name]=(min(low,v),max(high,v))
                    flags[vals[2]]+=1
                    lines[vals[3]]+=1
    result=dict(records=total,stride=stride,sha256=sha.hexdigest(),finite=finite,
                unique_xyz=len(distinct),origin=zero,bbox_m=[lo,hi] if finite else None,
                exact_mm_components=mm,component_count=3*finite)
    if frame_meta:
        reports=frame_meta.get('samples',[frame_meta])
        frames=[f for r in reports for f in r['frames']]
        rates=[1e9*a['count']/(b['timebase']-a['timebase']) for r in reports
               for a,b in zip(r['frames'],r['frames'][1:]) if b['timebase']>a['timebase']]
        result.update(fields=reports[0]['fields'],frame_points=[min(f['count'] for f in frames),
                    max(f['count'] for f in frames)],sample_rate_pps=[min(rates),max(rates)] if rates else None,
                    frames=[f['frame'] for f in frames[:1]],attribute_ranges=ranges,tag_counts=flags,line_counts=lines)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('file',type=Path)
    p.add_argument('stride',type=int)
    p.add_argument('--metadata',type=Path)
    a=p.parse_args()
    print(json.dumps(profile(a.file,a.stride,json.loads(a.metadata.read_text()) if a.metadata else None),
                     ensure_ascii=False,indent=2))
