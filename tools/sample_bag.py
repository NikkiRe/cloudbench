"""Sample the start, middle and end segments of a zipped rosbag."""
import argparse
import json
import shutil
import tempfile
import zipfile
from pathlib import Path
import yaml
from livox import extract


def sample(bag, packed, frames=8):
    reports = []
    with zipfile.ZipFile(bag) as archive, open(packed,'wb') as out:
        meta_name, = (n for n in archive.namelist() if n.endswith('metadata.yaml'))
        meta = yaml.safe_load(archive.read(meta_name))['rosbag2_bagfile_information']
        paths = meta['relative_file_paths']
        topics = {t['topic_metadata']['name']: dict(type=t['topic_metadata']['type'], messages=t['message_count'])
                  for t in meta['topics_with_message_count']}
        for idx in sorted({0,len(paths)//2,len(paths)-1}):
            entry = str(Path(meta_name).parent / paths[idx])
            with archive.open(entry) as src, tempfile.NamedTemporaryFile() as tmp:
                report = extract(src,tmp.name,frames)
                shutil.copyfileobj(tmp,out)
                reports.append(report)
    return dict(bag=Path(bag).name,segments=len(paths), duration_s=meta['duration']['nanoseconds']*1e-9,
                messages=meta['message_count'], topics=topics, samples=reports)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('bag')
    p.add_argument('output')
    p.add_argument('--frames',type=int,default=8)
    a = p.parse_args()
    Path(a.output+'.json').write_text(json.dumps(sample(a.bag,a.output,a.frames),ensure_ascii=False,indent=2))
