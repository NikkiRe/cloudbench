"""Train a map-payload dictionary on separate drives and score held-out files."""
import argparse
import csv
import subprocess
import sys
import tempfile
from pathlib import Path
from combinations import Morton, prepare


def payloads(path):
    for window in prepare(path, .05):
        seen=set()
        for keys,n,_ in window:
            data=Morton().pack(keys-seen)
            seen.update(keys)
            yield bytes(data),n


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--train',nargs='+',type=Path,required=True)
    p.add_argument('--test',nargs='+',type=Path,required=True)
    args=p.parse_args()
    if {p.resolve() for p in args.train} & {p.resolve() for p in args.test}:
        raise ValueError('overlapping train/test files')
    with tempfile.TemporaryDirectory() as work:
        root=Path(work)
        samples=[]
        for path in args.train:
            for data,_ in payloads(path):
                sample=root/f's{len(samples)}'
                sample.write_bytes(data);samples.append(sample)
        dictionary=root/'map.dict'
        subprocess.run(['zstd','-q','--train','--maxdict=8192',*samples,'-o',dictionary],check=True)
        writer=csv.writer(sys.stdout)
        writer.writerow(['scene','points','dict_bytes','plain_bytes','trained_bytes','plain_bpp','trained_bpp','oneoff_bpp'])
        for path in args.test:
            counts=[0,0];points=0
            for data,n in payloads(path):
                points+=n
                for idx,opts in enumerate([[],['-D',dictionary]]):
                    frame=subprocess.check_output(['zstd','-q','-3','-c',*opts],input=data)
                    restored=subprocess.check_output(['zstd','-q','-d','-c',*opts],input=frame)
                    if data!=restored:raise ValueError('round trip failed')
                    counts[idx]+=len(frame)
            cost=dictionary.stat().st_size
            writer.writerow([path.stem,points,cost,*counts,*[8*s/points for s in (*counts,counts[1]+cost)]])
if __name__=='__main__':main()
