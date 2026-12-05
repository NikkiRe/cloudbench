"""Inventory the organizer ZIP and sample the LiDAR topic in every ROS bag."""
import argparse
import hashlib
import json
import shutil
import tempfile
import zipfile
from pathlib import Path, PurePosixPath
import yaml
from livox import extract
from sample_bag import sample


def describe(archive, meta_file, data_dir, key, frames):
    meta=yaml.safe_load(archive.read(meta_file))['rosbag2_bagfile_information']
    paths=meta['relative_file_paths']
    report=dict(bag=meta_file, segments=len(paths), duration_s=meta['duration']['nanoseconds']*1e-9,
                messages=meta['message_count'],topics={t['topic_metadata']['name']:dict(
                    type=t['topic_metadata']['type'],messages=t['message_count']) for t in meta['topics_with_message_count']},
                samples=[])
    if not any(t['type']=='livox_ros_driver2/msg/CustomMsg' and t['messages'] for t in report['topics'].values()):
        return report
    with (data_dir/(key+'.bin')).open('wb') as dst:
        for index in sorted({0,len(paths)//2,len(paths)-1}):
            entry=str(PurePosixPath(meta_file).parent/paths[index])
            with archive.open(entry) as src,tempfile.NamedTemporaryFile() as temp:
                report['samples'].append(extract(src,temp.name,frames))
                shutil.copyfileobj(temp,dst)
    return report


def survey(source, data_dir, frames):
    data_dir.mkdir(parents=True,exist_ok=True)
    survey=dict(archive=source.name, files=[], bags={})
    with zipfile.ZipFile(source) as archive:
        for info in archive.infolist():
            if info.is_dir():continue
            survey['files'].append(dict(path=info.filename,bytes=info.file_size,crc32=f'{info.CRC:08x}'))
            path=PurePosixPath(info.filename)
            key='_'.join(path.with_suffix('').parts[1:]).removesuffix('_metadata')
            if path.name=='metadata.yaml':
                survey['bags'][key]=describe(archive,info.filename,data_dir,key,frames)
            elif path.suffix.lower()=='.zip':
                with tempfile.NamedTemporaryFile(suffix='.zip') as inner,archive.open(info) as src:
                    shutil.copyfileobj(src,inner,length=2**20)
                    inner.flush()
                    with zipfile.ZipFile(inner.name) as z:
                        members=z.namelist()
                        rec=dict(path=info.filename,members=members)
                        survey.setdefault('nested',[]).append(rec)
                    if sum(n.endswith('metadata.yaml') for n in members)==1:
                        survey['bags'][key]=sample(inner.name,data_dir/(key+'.bin'),frames)
                        survey['bags'][key]['bag']=info.filename
    for key,bag in survey['bags'].items():
        if bag['samples']:
            with (data_dir/(key+'.bin')).open('rb') as f:
                bag['sample_sha256']=hashlib.file_digest(f,'sha256').hexdigest()
    return survey


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('samples',type=Path)
    p.add_argument('json',type=Path)
    p.add_argument('--frames',type=int,default=8)
    a=p.parse_args()
    a.json.write_text(json.dumps(survey(a.archive,a.samples,a.frames),indent=2,ensure_ascii=False))
