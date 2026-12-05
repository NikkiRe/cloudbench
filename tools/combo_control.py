"""Generate a scan with known translation, transform it back into map coordinates."""
from pathlib import Path
import struct
import json
import sys
dest=Path(sys.argv[1])
frames=[]
with dest.open('wb') as out:
    for scan in range(24):
        pose=scan*0.25
        for i in range(128*64):
            # Two parallel surfaces with a step at the doorway.
            x=(i%128)*.05+.025
            y=(i//128)*.05+.025
            world_x=x+pose
            z=1.025 if world_x<5 else 1.525
            out.write(struct.pack('<fffIBBB',world_x,y,z,i,0,0,i%4))
        frames.append(dict(count=128*64))
Path(str(dest)+'.json').write_text(json.dumps(dict(samples=[dict(frames=frames)])))
