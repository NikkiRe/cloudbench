"""Geometry-only Golla–Klein-style PCA patches and Morton on identical snapshots."""
import argparse
import csv
import json
import math
import struct
import subprocess
import sys
import tempfile
import time
import zlib
from pathlib import Path
from combinations import Morton, spread

XYZ=struct.Struct('<3f')
META=struct.Struct('<3f3f6f')
SIDE=16

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def unit(a):
    s=math.sqrt(dot(a,a))
    return tuple(x/s for x in a)

def axes(n):
    n=unit(n)
    u=unit(cross(n,(1,0,0) if abs(n[0])<.9 else (0,1,0)))
    return u,cross(n,u),n

def patch(points):
    center=tuple(sum(v)/len(points) for v in zip(*points))
    rel=[tuple(a-b for a,b in zip(p,center)) for p in points]
    cov=[[sum(p[i]*p[j] for p in rel) for j in range(3)] for i in range(3)]
    vectors=[[float(i==j) for j in range(3)] for i in range(3)]
    for _ in range(15):
        i,j=max(((0,1),(0,2),(1,2)),key=lambda ij:abs(cov[ij[0]][ij[1]]))
        if abs(cov[i][j])<1e-14:break
        angle=.5*math.atan2(2*cov[i][j],cov[j][j]-cov[i][i])
        c,s=math.cos(angle),math.sin(angle)
        for row in cov:
            x,y=row[i],row[j];row[i],row[j]=c*x-s*y,s*x+c*y
        for k in range(3):
            x,y=cov[i][k],cov[j][k];cov[i][k],cov[j][k]=c*x-s*y,s*x+c*y
        for row in vectors:
            x,y=row[i],row[j];row[i],row[j]=c*x-s*y,s*x+c*y
    k=min(range(3),key=lambda i:cov[i][i])
    n=XYZ.unpack(XYZ.pack(*(r[k] for r in vectors)))
    basis=axes(n)
    uvh=[tuple(dot(p,a) for a in basis) for p in rel]
    lo=tuple(map(min,zip(*uvh)));span=tuple(b-a for a,b in zip(lo,map(max,zip(*uvh))))
    sums={};counts={}
    for u,v,h in uvh:
        ij=[max(0,min(15,round(15*(x-l)/d))) if d else 0 for x,l,d in zip((u,v),lo,span)]
        idx=ij[0]+16*ij[1];sums[idx]=sums.get(idx,0)+h;counts[idx]=counts.get(idx,0)+1
    height=bytearray([128])*256
    for i,total in sums.items():
        height[i]=max(0,min(255,round(255*(total/counts[i]-lo[2])/span[2]))) if span[2] else 0
    return META.pack(*center,*n,*lo,*span),sum(1<<i for i in sums).to_bytes(32,'little'),height

def jpeg(data,w,h,decode=False):
    opts=['jpeg:-','-depth','8','gray:-'] if decode else ['-size',f'{w}x{h}','-depth','8','gray:-','-quality','90','jpeg:-']
    return subprocess.run(['convert',*opts],input=data,capture_output=True,check=True).stdout

class Patches:
    def encode(self,points,step):
        tiles={}
        for p in points:tiles.setdefault(tuple(math.floor(v/step) for v in p),[]).append(p)
        cols=math.ceil(math.sqrt(len(tiles)));w=cols*16
        h=math.ceil(len(tiles)/cols)*16;atlas=bytearray([128])*(w*h)
        meta=bytearray();masks=bytearray()
        for idx,key in enumerate(sorted(tiles)):
            m,mask,height=patch(tiles[key]);meta.extend(m);masks.extend(mask)
            base=idx//cols*16*w+idx%cols*16
            for y in range(16):atlas[base+y*w:base+y*w+16]=height[y*16:y*16+16]
        m=zlib.compress(meta,6);b=zlib.compress(masks,6)
        return struct.pack('<4I',len(tiles),cols,len(m),len(b))+m+b+jpeg(atlas,w,h)
    def decode(self,frame):
        count,cols,lm,lb=struct.unpack_from('<4I',frame)
        meta=zlib.decompress(frame[16:16+lm]);masks=zlib.decompress(frame[16+lm:16+lm+lb])
        w=16*cols;atlas=jpeg(frame[16+lm+lb:],w,0,True);out=bytearray()
        for idx in range(count):
            values=META.unpack_from(meta,idx*META.size);basis=axes(values[3:6])
            lo=values[6:9];span=values[9:12]
            mask=int.from_bytes(masks[idx*32:idx*32+32],'little')
            base=idx//cols*16*w+idx%cols*16
            while mask:
                i=(mask&-mask).bit_length()-1;mask&=mask-1
                a=(i%16/15,i//16/15,atlas[base+i//16*w+i%16]/255)
                local=[l+x*d for l,x,d in zip(lo,a,span)]
                out.extend(XYZ.pack(*(values[j]+sum(local[k]*basis[k][j] for k in range(3)) for j in range(3))))
        return out

class Voxel:
    def encode(self,points,step):
        cells={tuple(math.floor(v/step) for v in p) for p in points}
        keys=[spread(x+2**20)|(spread(y+2**20)<<1)|(spread(z+2**20)<<2) for x,y,z in cells]
        return struct.pack('<d',step)+zlib.compress(Morton().pack(keys),6)
    def decode(self,frame):
        step,=struct.unpack_from('<d',frame);out=bytearray()
        for key in Morton().unpack(zlib.decompress(frame[8:])):
            cell=[sum(((key>>(3*b+a))&1)<<b for b in range(21))-2**20 for a in range(3)]
            out.extend(XYZ.pack(*((v+.5)*step for v in cell)))
        return out

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('quality');p.add_argument('inputs',type=Path,nargs='+');a=p.parse_args()
    writer=csv.writer(sys.stdout);writer.writerow(['dataset','window','codec','side_m','input','output','net_bpp','rmse_m','hausdorff_m','enc_ms','dec_ms'])
    with tempfile.TemporaryDirectory() as tmp:
        src=Path(tmp)/'src';rec=Path(tmp)/'rec'
        for path in a.inputs:
            data=path.read_bytes();off=0
            for win,part in enumerate(json.loads(Path(str(path)+'.json').read_text())['samples']):
                n=sum(f['count'] for f in part['frames'])
                pts=[XYZ.unpack_from(data,off+i*19) for i in range(n)];off+=n*19
                src.write_bytes(b''.join(XYZ.pack(*p) for p in pts))
                for model,sizes in [(Voxel(),(.05,.10,.20)),(Patches(),(.8,1.6,3.2))]:
                    for step in sizes:
                        t=time.perf_counter();frame=model.encode(pts,step);t1=time.perf_counter()
                        decoded=model.decode(frame);t2=time.perf_counter();rec.write_bytes(decoded)
                        q=next(csv.DictReader(subprocess.check_output([a.quality,src,rec],text=True).splitlines()))
                        size=len(frame)+4;bits=8*(size+40*math.ceil(size/1460))
                        writer.writerow([path.stem,win,type(model).__name__,step,n,q['output'],bits/n,q['d1_rmse'],q['hausdorff'],(t1-t)*1000,(t2-t1)*1000]);sys.stdout.flush()
