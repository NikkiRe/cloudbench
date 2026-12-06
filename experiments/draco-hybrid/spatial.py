from pathlib import Path
import subprocess as sp,sys,json,struct
sys.path.insert(0,'cloudbench/tools')
from spatial_start import SpatialStart
w=Path('work/draco-hybrid');src=Path('work/start-rate'); bins=Path('cloudbench/build')
for scene in ['a-start','b-start','h-start','h-middle','h-end']:
 raw=(src/(scene+'.bin')).read_bytes(); fs=json.loads((src/(scene+'.bin.json')).read_bytes())['frames']
 slab=SpatialStart(19);off=0;data=bytearray()
 for i,f in enumerate(fs):
  end=off+f['count']*19
  send,_=slab.append(raw[off:end],i,i==len(fs)-1);off=end
  data.extend(struct.pack('<I',len(send)//19));data.extend(send)
 pay=sp.check_output([bins/'cloudrevisit','19','0','12','1','--bcc-neighbors','--site-radius-mm=8','--pipeline','--morton-entropy'],input=data)
 split=sp.check_output([bins/'cloudstream','split','map','24000'],input=pay)
 base=Path('work/hangar-geom')/('verified-'+scene);d=json.loads((base/'report.json').read_bytes())
 assert len(split)==d['detail_payload_bytes'] and sp.check_output([bins/'cloudstream','decode','map'],input=split)==(base/'restored.xyz13').read_bytes()
 (w/('spatial-'+scene+'.cld')).write_bytes(split)
