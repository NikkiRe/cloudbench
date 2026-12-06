"""From workspace root, compare alternate lossless payloads for existing CLD parts."""
import collections,json,struct,subprocess as sp,sys,tempfile
from pathlib import Path
sys.path.insert(0,'cloudbench/tools')
from map_replay import tcp_wire_bytes
xyz=struct.Struct('<fffB')
rec=struct.Struct('<BBiiiI') # lane type, optional tag, local axes origin, Draco size
def wire(n):
    limit=1448*4-9
    return sum(tcp_wire_bytes(min(limit,n-i)+9,1448,64,True) for i in range(0,n,limit))
def experiment(rows,w,separate):
    lanes=collections.defaultdict(list)
    for x,y,z,t in rows:
        a,b,c=(round(k*1000) for k in (x,y,z))
        phase=a%12
        if phase in (0,6) and phase==b%12==c%12:
            key=(2*(a//12)+phase//6,b//12,c//12); kind=1
        else:key=(a,b,c);kind=0
        # The zero tag is dominant; tiny rare-tag streams can share one generic lane.
        split=separate and t==0
        lanes[kind+2*split].append((*key,t))
    payload=bytearray(struct.pack('B',len(lanes)))
    for kind,lane in lanes.items():
        origins=[min(x[j] for x in lane) for j in range(3)]
        data=b''.join(xyz.pack(*((r[j]-origins[j])/1000 for j in range(3)),r[3]) for r in lane)
        (w/'src').write_bytes(data)
        sp.check_output(['work/draco-hybrid/bench','pos' if kind&2 else 'mm','0','0',w/'src',w/'enc','-'])
        blob=(w/'enc').read_bytes()
        payload.extend(rec.pack(kind,0,*origins,len(blob)));payload.extend(blob)
    restored=[];off=1
    for _ in range(payload[0]):
        kind,tag,ox,oy,oz,n=rec.unpack_from(payload,off);off+=rec.size
        (w/'enc').write_bytes(payload[off:off+n]);off+=n
        sp.check_output(['work/draco-hybrid/bench','decode','mm',w/'enc',w/'dec'])
        for a,b,c,t in xyz.iter_unpack((w/'dec').read_bytes()):
            a,b,c=round(a*1000)+ox,round(b*1000)+oy,round(c*1000)+oz
            if kind&1:
                phase=(a%2)*6;a,b,c=12*(a//2)+phase,12*b+phase,12*c+phase
            restored.append(xyz.pack(a/1000,b/1000,c/1000,tag if kind&2 else t))
    assert off==len(payload) and sorted(restored)==sorted(xyz.pack(*r) for r in rows)
    return bytes(payload)
results={}
with tempfile.TemporaryDirectory() as tmp:
    w=Path(tmp)
    for cap in sorted(Path('work/draco-hybrid').glob('*.cld')):
        lab=cap.stem; path=(Path('work/hangar-geom')/('verified-'+lab[8:])/'report.json') if lab.startswith('spatial-') else Path('work/start-rate',lab+'.json'); baseline=json.loads(path.read_bytes()); raw=cap.read_bytes();off=0; report=[]
        while off<len(raw):
            n=int.from_bytes(raw[off+20:off+24],'little')+24; part=raw[off:off+n];off+=n
            data=sp.check_output(['cloudbench/build/cloudstream','decode','map'],input=part)
            rows=list(xyz.iter_unpack(data))
            variants=[experiment(rows,w,False),experiment(rows,w,True)]
            report.append([n,*map(len,variants)])
        old=sum(wire(r[0]) for r in report);over=baseline['network_bytes']-old
        modes={'current':0,'draco':1,'draco_split_tags':2,'smallest':None}
        rates={k:(over+sum(wire(r[i] if i==0 else r[i]+1 if i else min(r)+1) for r in report))*8/baseline['source_duration_s']/1e6 for k,i in modes.items()}
        results[lab]=dict(parts_original_draco_split=report,modeled_mbps=rates,exact=True)
        print(lab,rates,flush=True)
Path('outputs/draco-hybrid/results.json').write_text(json.dumps(results,indent=2)+'\n')
