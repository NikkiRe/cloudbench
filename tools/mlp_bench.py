"""Use deterministic quantized MLP predictions as the shared rANS model."""
import csv
import itertools
from pathlib import Path
import struct
import subprocess
import sys
import time
import zlib
from occupancy_models import Model,frames,learn

def model(blob):
    obj=Model(zlib.compress(b''),False)
    tables=struct.iter_unpack('<255H',zlib.decompress(blob))
    obj.tables={c:[0,*itertools.accumulate(freq)] for c,freq in zip(
        itertools.product(range(21),range(5),range(4)),tables,strict=True)}
    return obj

if __name__=='__main__':
    trainer,root=sys.argv[1:];root=Path(root)
    counts=learn(sorted(root.glob('extra_bag_[2345].bin')))
    data=''.join(f'{d} {p} {s} {m} {n}\n' for (d,p,s),dist in counts.items() for m,n in dist.items())
    blob=zlib.compress(subprocess.check_output([trainer],input=data.encode()),9)
    w=csv.writer(sys.stdout);w.writerow(['scene','method','points','net_bpp','model_bytes','bpp_plus_model','enc_ms_per_frame','dec_ms_per_frame'])
    for scene in ['hangar_bag1','hangar_bag2','cave']:
        enc,dec=model(blob),model(blob)
        bits=points=num=0;e=d=0
        for _,keys,n in frames(root/(scene+'.bin')):
            t=time.perf_counter();buf=enc.encode(keys);t1=time.perf_counter()
            restored=dec.decode(buf);t2=time.perf_counter()
            if keys!=restored:raise ValueError('geometry mismatch')
            size=len(buf)+4;bits+=8*(size+40*((size+1459)//1460));points+=n;num+=1
            e+=t1-t;d+=t2-t1
        w.writerow([scene,'MLP16',points,bits/points,len(blob),(bits+8*len(blob))/points,1000*e/num,1000*d/num])
