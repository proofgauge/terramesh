"""Decode all frames and test both sides of each one-frame transition, including the seam."""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


def check(path,seconds=4):
    assert seconds in (4,5)
    count=24*seconds
    info=json.loads(subprocess.check_output(['ffprobe','-v','error','-select_streams','v:0',
                                             '-of','json','-show_streams',path]))['streams'][0]
    w,h=info['width'],info['height']
    assert info['r_frame_rate']=='24/1' and float(info['duration'])==seconds
    raw=subprocess.check_output(['ffmpeg','-v','error','-i',path,'-f','rawvideo','-pix_fmt','gray','-'])
    frames=np.frombuffer(raw,np.uint8).reshape(-1,h,w)
    assert len(frames)==count
    # A transient has strong changes on BOTH sides but similar outer frames.
    # Detect a global isolated cut or a flash in any 24x24 block. Also test freezes.
    diffs=[]
    for f in range(count):
        a=frames[f].astype('f')
        diffs.append(np.mean(np.abs(a-frames[f-1])))
    padded=np.pad(frames,((0,0),(0,-h%24),(0,-w%24)),mode="edge")
    blocks=padded.reshape(count,(h+23)//24,24,(w+23)//24,24).mean(axis=(2,4))
    flashes=0
    jumps=0
    for f in range(count):
        after=(f+1)%count
        outer=np.mean(np.abs(frames[after].astype('f')-frames[f-1]))
        inner=min(diffs[f],diffs[after])
        jumps+=int(inner>1.9*np.median(diffs) and inner>1.5*outer)
        lo,hi=blocks[f]-blocks[f-1],blocks[f]-blocks[after]
        flashes+=int(np.any((lo*hi>0)&(np.minimum(abs(lo),abs(hi))>52)))
    print(f'{path.name}  {w}x{h}  {count} frames  24 fps  {seconds}.000s  '
          f'MAD [{min(diffs):.3f}, {max(diffs):.3f}]  jumps {jumps}  flashes {flashes}',flush=True)
    assert min(diffs)>0 and not jumps and not flashes



    # Test local reversals on smaller 8 by 8 patches of moving foliage as well.
    fine=np.pad(frames,((0,0),(0,-h%8),(0,-w%8)),mode='edge').reshape(count,(h+7)//8,8,(w+7)//8,8).mean((2,4))
    before=fine-np.roll(fine,1,axis=0)
    after=fine-np.roll(fine,-1,axis=0)
    impulse=np.where(before*after>0,np.minimum(np.abs(before),np.abs(after)),0.)
    glints=int(np.count_nonzero(impulse>=36))
    print('fine',glints,round(impulse.max(),3))
    assert glints==0
    return [path.stem,count,round(min(diffs),5),round(max(diffs),5),jumps,flashes,glints,round(impulse.max(),4)]

if __name__=='__main__':
    import csv
    paths=[Path(p) for p in sys.argv[1:]] or [Path('work')/(k+'.mp4') for k in ['first','fruit','cool','field']]
    rows=[check(p,5) for p in paths]
    if len(rows)==4:
        with open('video.csv','w') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow('view frames min_mad max_mad jumps flashes24 glints8 peak8'.split())
            w.writerows(rows)
