"""Lossless entropy models for incremental Morton occupancy (5 cm)."""
import argparse
from bisect import bisect_right
from collections import Counter,defaultdict
import csv
from functools import lru_cache
import struct
import sys
import time
import zlib
from pathlib import Path
from combinations import Morton,prepare

TOTAL=4096
LOW=1<<23

def levels(keys):
    tree=[]
    nodes={k:0 for k in keys}
    for _ in range(21):
        parents={}
        for k in nodes:
            p=k>>3
            parents[p]=parents.get(p,0)|(1<<(k%8))
        tree.append(parents)
        nodes=parents
    return tree[::-1]

def context(depth,parent,previous):
    return min(depth,20),min(parent.bit_count(),4),min(previous.bit_count(),3)

def events(tree):
    current=[(0,0)]
    for depth,layer in enumerate(tree):
        following=[]
        prev=0
        for key,parent in current:
            mask=layer[key]
            yield context(depth,parent,prev),mask
            following.extend(((key<<3)|i,mask) for i in range(8) if mask&(1<<i))
            prev=mask
        current=following

def frames(path):
    for window in prepare(path,.05):
        seen=set()
        for i,(keys,n,_) in enumerate(window):
            yield i,keys-seen,n
            seen.update(keys)

def learn(paths):
    counts=defaultdict(Counter)
    for path in paths:
        for _,keys,_ in frames(path):
            if keys:
                for c,m in events(levels(keys)):counts[c][m]+=1
    return counts

def serialize(counts):
    return zlib.compress(b''.join(bytes(c)+bytes([m])+struct.pack('<I',n)
                        for c,dist in sorted(counts.items()) for m,n in sorted(dist.items())),9)

def load(blob):
    counts=defaultdict(Counter)
    for d,p,s,m,n in struct.iter_unpack('<4BI',zlib.decompress(blob)):counts[d,p,s][m]=n
    return counts

def table(dist):
    weights=[dist.get(i,0)+1 for i in range(1,256)]
    total=sum(weights)
    freq=[1+(TOTAL-255)*w//total for w in weights]
    for i in sorted(range(255),key=lambda j:(TOTAL-255)*weights[j]%total,reverse=True)[:TOTAL-sum(freq)]:
        freq[i]+=1
    cum=[0]
    for f in freq:cum.append(cum[-1]+f)
    return cum

class Model:
    def __init__(self,blob,online):
        self.counts=load(blob)
        self.tables={}
        self.online=online

    def cdf(self,c):
        if c not in self.tables:self.tables[c]=table(self.counts[c])
        return self.tables[c]

    def update(self,seq):
        if self.online:
            for c,m in seq:self.counts[c][m]+=1
            self.tables.clear()

    def encode(self,keys):
        if not keys:return b''
        seq=list(events(levels(keys)))
        state=LOW;out=bytearray()
        for c,m in reversed(seq):
            cum=self.cdf(c);start=cum[m-1];f=cum[m]-start
            while state>=((LOW//TOTAL)<<8)*f:
                out.append(state&255);state>>=8
            state=(state//f)*TOTAL+state%f+start
        self.update(seq)
        return struct.pack('<I',state)+out[::-1]

    def decode(self,buf):
        if not buf:return set()
        state,=struct.unpack_from('<I',buf);pos=4
        current=[(0,0)];seq=[]
        for depth in range(21):
            following=[];prev=0
            for key,parent in current:
                c=context(depth,parent,prev);cum=self.cdf(c)
                slot=state%TOTAL;m=bisect_right(cum,slot)
                state=(cum[m]-cum[m-1])*(state//TOTAL)+slot-cum[m-1]
                while state<LOW:
                    state=(state<<8)|buf[pos];pos+=1
                following.extend(((key<<3)|i,m) for i in range(8) if m&(1<<i))
                prev=m;seq.append((c,m))
            current=following
        if pos!=len(buf) or state!=LOW:raise ValueError('rANS termination')
        self.update(seq)
        return {k for k,_ in current}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--train',type=Path,nargs='+',required=True)
    p.add_argument('--test',type=Path,nargs='+',required=True)
    a=p.parse_args()
    if set(a.train)&set(a.test):raise ValueError('train/test overlap')
    trained=serialize(learn(a.train));empty=serialize({})
    w=csv.writer(sys.stdout);w.writerow(['scene','method','points','net_bpp','model_bytes','bpp_plus_model','enc_ms_per_frame','dec_ms_per_frame'])
    for path in a.test:
        data=list(frames(path))
        for name,blob,online in [('Morton',empty,False),('offline',trained,False),('online',empty,True),('hybrid',trained,True)]:
            bits=n=0;e=d=0
            for i,keys,count in data:
                if i==0:encoder,decoder=Model(blob,online),Model(blob,online)
                t=time.perf_counter()
                payload=zlib.compress(Morton().pack(keys),6) if name=='Morton' else encoder.encode(keys)
                t1=time.perf_counter()
                rec=set(Morton().unpack(zlib.decompress(payload))) if name=='Morton' else decoder.decode(payload)
                t2=time.perf_counter()
                if rec!=keys:raise ValueError('map roundtrip')
                size=4+len(payload);bits+=8*(size+40*((size+1459)//1460));n+=count;e+=t1-t;d+=t2-t1
            cost=len(blob) if name in ('offline','hybrid') else 0
            w.writerow([path.stem,name,n,bits/n,cost,(bits+8*cost)/n,e*1000/len(data),d*1000/len(data)]);sys.stdout.flush()
