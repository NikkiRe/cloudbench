"""Offline Draco baseline for eight-scan short replays. stdlib + native bench, cloudquality."""
import argparse, csv, hashlib, json, math, struct, subprocess as sp, sys, tempfile
from pathlib import Path
p=argparse.ArgumentParser()
for name in ('cloudbench','bench','input_dir','output'):
    p.add_argument(name,type=Path)
p.add_argument('scenes',nargs='*',default=['a-start','h-start','h-middle','h-end'])
a=p.parse_args()
sys.path.insert(0,str(a.cloudbench/'tools'))
from preview_transport import HEADER, samples, pack_preview
from map_replay import tcp_wire_bytes
from revisit_tcp import score_pair
from run_cloud import XYZ
LIVOX=struct.Struct('<fff5xBx')
def getwire(n): return tcp_wire_bytes(n,1448,64,True)
def fragment(n):
    limit=4*1448-HEADER.size
    return sum(getwire(HEADER.size+min(limit,n-i)) for i in range(0,n,limit))
a.output.mkdir(exist_ok=True,parents=True)
for label in a.scenes:
    cap=a.input_dir/(label+'.bin'); frames=json.loads(Path(str(cap)+'.json').read_text())['frames']
    assert len(frames)==8
    raw=cap.read_bytes(); groups=[]; union=set(); prevbytes=0; pos=0
    for f in frames:
        n=f['count']; scan=raw[pos:pos+n*19];pos+=len(scan)
        payload=pack_preview(samples(scan,n,19,128))[1]
        prevbytes+=getwire(HEADER.size+len(payload))
        group=bytearray()
        for x,y,z,t in LIVOX.iter_unpack(scan):
            row=XYZ.pack(x or 0.,y or 0.,z or 0.,t)
            if row not in union:
                union.add(row);group.extend(row)
        groups.append(bytes(group))
    assert pos==len(raw)
    duration=(frames[-1]['timebase']-frames[0]['timebase'])*1e-9
    runs=[];report={'source':label,'input_sha256':hashlib.sha256(raw).hexdigest(),
          'duration_s':duration,'preview_wire_bytes':prevbytes,'unique':len(union),'runs':runs}
    with tempfile.TemporaryDirectory() as td:
        w=Path(td);ref=w/'reference';ref.write_bytes(b''.join(groups))
        def trial(batches, mode, bits, speed):
            total=encoded=build=decode=compress=0;restored=bytearray(); frame_bytes=[]; times=[]
            for g in batches:
                if not g:continue
                (w/'src').write_bytes(g)
                t=[float(x) for x in sp.check_output([a.bench,mode,str(bits),str(speed),w/'src',w/'compressed',w/'dst'],text=True).split()]
                b=(w/'compressed').stat().st_size;encoded+=b; total+=fragment(b)
                build+=t[0];compress+=t[1];decode+=t[2];restored.extend((w/'dst').read_bytes());frame_bytes.append(b);times.append(t)
            (w/'restored').write_bytes(restored)
            q=score_pair(a.cloudbench/'build/cloudquality',ref,w/'restored',0.008,13)
            lossless=set(XYZ.iter_unpack(restored))==set(XYZ.iter_unpack(ref.read_bytes())) and len(restored)==ref.stat().st_size
            rate=8*(total+prevbytes)/duration/1e6
            return dict(mode=mode,bits=bits,speed=speed,frames=len(frame_bytes),frame_bytes=frame_bytes,draco_bytes=encoded,
                        modeled_network_bytes=total+prevbytes,offered_mbps=rate,builder_ms=build,encode_ms=compress,decode_ms=decode,
                        quality=q,geometry_fit=not(q['missing'] or q['extra'] or q['received_duplicates'] or q['reference_duplicates']),
                        exact_map=lossless,channel_fit=rate<=2)
        for schedule,groupset in [('1+7',[groups[0],b''.join(groups[1:])]),('8',[b''.join(groups)]),('per-scan',groups)]:
            safe=math.ceil(math.log2(max(max(max(v)-min(v) for v in zip(*(row[:3] for row in XYZ.iter_unpack(g)))) for g in groupset)*math.sqrt(3)/.016+1))
            configs=[('mm',0,0)]
            if schedule=='1+7':
                configs += [('float',q,0) for q in range(max(1,safe-2),min(23,safe+5)+1)]+[('float',0,5),('float',safe,5),('mm',0,5)]
            else:configs += [('float',safe,0)]
            for mode,q,speed in configs:
                r=trial(groupset,mode,q,speed);r['schedule']=schedule;r['safe_bits']=safe;runs.append(r)
            (a.output/(label+'.json')).write_text(json.dumps(report,indent=2)+'\n')
            print(label,schedule,[(r['mode'],r['bits'],round(r['offered_mbps'],2),r['quality']['missing'],r['quality']['received_duplicates']) for r in runs if r['schedule']==schedule],flush=True)
