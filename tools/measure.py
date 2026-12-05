"""Run native codecs on a list of packed record files and produce a tidy CSV."""
import argparse
import csv
import hashlib
import io
import subprocess
from pathlib import Path


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('binary')
    p.add_argument('output',type=Path)
    p.add_argument('datasets',nargs='+',help='name=record_bytes=path')
    p.add_argument('--batch',default='8192')
    p.add_argument('--repeats',default='3')
    a=p.parse_args()
    with a.output.open('w') as dst:
        writer=None
        for item in a.datasets:
            name,width,path=item.split('=',2)
            with open(path,'rb') as src:
                digest=hashlib.file_digest(src,'sha256').hexdigest()
            run=subprocess.run([a.binary,path,width,a.batch,a.repeats],check=True,capture_output=True,text=True)
            for row in csv.DictReader(io.StringIO(run.stdout)):
                row=dict(dataset=name,stride=width,batch=a.batch,repeats=a.repeats,sha256=digest,**row)
                if writer is None:
                    writer=csv.DictWriter(dst,row.keys())
                    writer.writeheader()
                writer.writerow(row)


if __name__ == '__main__':
    main()
