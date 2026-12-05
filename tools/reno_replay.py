"""Export the held-out 5 cm map deltas, or round-trip them through official RENO."""
import argparse
import csv
import json
import math
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from occupancy_models import frames

def unpack_axis(k):
    return sum(((k>>(3*i))&1)<<i for i in range(21))-(1<<20)+4096

def export(directory,paths):
    directory.mkdir(parents=True,exist_ok=False)
    manifest=[]
    for path in paths:
        for index,(_,keys,n) in enumerate(frames(path)):
            filename=f'{path.stem}_{index:03d}.ply'
            pts=[tuple(unpack_axis(k>>a) for a in range(3)) for k in sorted(keys)]
            if not pts or min(min(p) for p in pts)<0:raise ValueError('unsupported empty or out-of-range block')
            with (directory/filename).open('wb') as out:
                out.write(('ply\nformat binary_little_endian 1.0\nelement vertex %d\nproperty float x\nproperty float y\nproperty float z\nend_header\n'%len(pts)).encode())
                out.write(b''.join(struct.pack('<fff',*pt) for pt in pts))
            manifest.append(dict(scene=path.stem,file=filename,input_count=n))
    (directory/'manifest.json').write_text(json.dumps(manifest,indent=2))

def replay(repo,directory,python,ckpt):
    manifest=json.loads((directory/'manifest.json').read_text())
    with tempfile.TemporaryDirectory() as work:
        w=Path(work);enc=w/'enc';dec=w/'dec'
        for script,pattern,dest,extra in [('compress.py',directory/'*.ply',enc,['--posQ=1']),('decompress.py',enc/'*.bin',dec,[])]:
            start=time.perf_counter()
            subprocess.run([python,script,f'--input_glob={pattern}',f'--output_folder={dest}',
                            f'--ckpt={ckpt}','--is_data_pre_quantized=True',*extra],cwd=repo,check=True,stdout=sys.stderr)
            print(script,'wall seconds',time.perf_counter()-start,file=sys.stderr)
        writer=csv.writer(sys.stdout);writer.writerow(['scene','file','input_count','net_bits'])
        for row in manifest:
            name=row['file'];raw=(directory/name).read_bytes().split(b'end_header\n',1)[1]
            ref=set(struct.iter_unpack('<fff',raw))
            body=(dec/(name+'.bin.ply')).read_text().split('end_header\n',1)[1]
            restored={tuple(map(float,line.split())) for line in body.splitlines() if line.strip()}
            if restored!=ref:raise ValueError('map roundtrip failed: '+name)
            size=(enc/(name+'.bin')).stat().st_size+4
            writer.writerow([row['scene'],name,row['input_count'],8*(size+40*math.ceil(size/1460))])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);mode=p.add_subparsers(dest='mode',required=True)
    e=mode.add_parser('export');e.add_argument('directory',type=Path);e.add_argument('paths',type=Path,nargs='+')
    r=mode.add_parser('run');r.add_argument('repo',type=Path);r.add_argument('directory',type=Path)
    r.add_argument('--python',default=sys.executable);r.add_argument('--checkpoint',default='./model/KITTIDetection/ckpt.pt')
    a=p.parse_args()
    if a.mode=='export':export(a.directory,a.paths)
    else:replay(a.repo.resolve(),a.directory.resolve(),a.python,a.checkpoint)
