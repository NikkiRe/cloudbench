"""Loopback confirmation on 1+7 at recorded timebase; decoder runs on received bytes."""
import argparse, hashlib, json, queue, socket, struct, subprocess as sp, sys, tempfile,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
p=argparse.ArgumentParser()
for key in ['cloudbench','bench','input','report']: p.add_argument(key,type=Path)
p.add_argument('mode',choices=['mm','float']);p.add_argument('bits',type=int)
a=p.parse_args();sys.path.insert(0,str(a.cloudbench/'tools'))
from preview_transport import samples,pack_preview,unpack_preview,HEADER,DETAIL,END_FRAME,PREVIEW_MM
from map_soak import TcpPacer
from revisit_tcp import score_pair
from run_cloud import XYZ
frames=json.loads(Path(str(a.input)+'.json').read_bytes())['frames']
assert len(frames)==8
ready=[(f['timebase']-frames[0]['timebase'])*1e-9 for f in frames]
with tempfile.TemporaryDirectory() as td, socket.socket() as server, ThreadPoolExecutor(2) as pool:
    w=Path(td); preview=queue.Queue(); details=queue.Queue()
    server.bind(('127.0.0.1',0));server.listen()
    with socket.create_connection(server.getsockname(),timeout=20) as tx:
        rx,_=server.accept();tx.setsockopt(socket.IPPROTO_TCP,socket.TCP_NODELAY,1); t0=time.monotonic()
        def produce():
            seen=set(); batch=bytearray(); digest=hashlib.sha256(); times=[]
            with a.input.open('rb') as raw:
                for i,(f,due) in enumerate(zip(frames,ready),1):
                    scan=raw.read(19*f['count']);time.sleep(max(0,t0+due-time.monotonic()))
                    sample=samples(scan,f['count'],19,128);digest.update(sample)
                    k,v=pack_preview(sample);preview.put((k,i,v))
                    for x,y,z,t in struct.iter_unpack('<fff5xBx',scan):
                        row=XYZ.pack(x or 0.,y or 0.,z or 0.,t)
                        if row not in seen:seen.add(row);batch.extend(row)
                    if i in (1,8):
                        src=w/f'i{i}';src.write_bytes(batch);batch.clear();enc=w/f'e{i}'
                        times.append([float(x) for x in sp.check_output([a.bench,a.mode,str(a.bits),'0',src,enc,'-']).split()][:2])
                        data=enc.read_bytes();chunk=1448*4-HEADER.size
                        for j in range(0,len(data),chunk):
                            details.put((END_FRAME if j+chunk>=len(data) else DETAIL,i,data[j:j+chunk]))
            return seen,digest.digest(),times
        def receive():
            digest=hashlib.sha256();acc=bytearray();rest=bytearray();ends=[]; previews=[]
            with rx,rx.makefile('rb') as f:
                while header:=f.read(HEADER.size):
                    k,i,n=HEADER.unpack(header);body=f.read(n);assert len(body)==n
                    if k in (DETAIL,END_FRAME):
                        acc+=body
                        if k==END_FRAME:
                            path=w/f'r{i}';dst=w/f'd{i}';path.write_bytes(acc);acc.clear()
                            sp.check_output([a.bench,'decode',a.mode,path,dst])
                            rest+=dst.read_bytes();ends.append(time.monotonic()-t0)
                    else:
                        digest.update(unpack_preview(body,128) if k==PREVIEW_MM else body);previews.append(i)
            assert not acc and previews==list(range(1,9)) and len(ends)==2
            return rest,digest.digest(),ends
        receiver=pool.submit(receive);source=pool.submit(produce); pacer=TcpPacer(2_000_000,1448,64);network=0
        while not source.done() or not (preview.empty() and details.empty()):
            try: k,i,v=preview.get_nowait()
            except queue.Empty:
                try:k,i,v=details.get_nowait()
                except queue.Empty:time.sleep(.0005);continue
            network+=pacer.send(tx,HEADER.pack(k,i,len(v))+v,True)
        tx.shutdown(socket.SHUT_WR)
        seen,h,times=source.result();rest,h2,ends=receiver.result();assert h==h2
        ref=w/'ref';ref.write_bytes(b''.join(sorted(seen))); received=w/'output';received.write_bytes(rest)
        q=score_pair(a.cloudbench/'build/cloudquality',ref,received,.008,13)
        result=dict(source=a.input.name,mode=a.mode,bits=a.bits,network_bytes=network,offered_mbps=8*network/ready[-1]/1e6,
                    duration_s=ready[-1],first_detail_ms=1000*ends[0],last_detail_ms=1000*ends[-1],drain_ms=1000*(ends[-1]-ready[-1]),
                    encode_ms=sum(x[1] for x in times),quality=q)
        a.report.write_text(json.dumps(result,indent=2)+'\n');print(result)
