from pathlib import Path
import subprocess as sp,sys,json
w=Path('work/draco-hybrid');src=Path('work/start-rate'); binaries=Path('cloudbench/build')
for scene in ['a-start','b-start','h-start','h-middle','h-end']:
 raw=src/(scene+'.bin')
 data=sp.check_output([sys.executable,'cloudbench/tools/revisit_input.py',raw,str(raw)+'.json'])
 payload=sp.check_output([binaries/'cloudrevisit','19','0','12','20','--first-frame-scans=1','--bcc-neighbors','--site-radius-mm=8','--pipeline','--morton-entropy'],input=data)
 split=sp.check_output([binaries/'cloudstream','split','map','24000'],input=payload)
 report=json.loads((src/(scene+'.json')).read_bytes()); assert len(split)==report['detail_payload_bytes']
 dec=sp.check_output([binaries/'cloudstream','decode','map'],input=split);assert dec==(src/(scene+'.map')).read_bytes()
 (w/(scene+'.cld')).write_bytes(split)
