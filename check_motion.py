"""Check cadence and temporal outliers both before and after H.264 encoding."""
from pathlib import Path
import csv
import json
import subprocess
import numpy as np


def inspect(folder,kind):
    path=Path(folder)/(kind+'.mp4')
    n=192 if kind=='midday' else 96
    probe=json.loads(subprocess.check_output(['ffprobe','-v','error','-select_streams','v:0',
        '-show_entries','stream=width,height,avg_frame_rate,duration:frame=pts_time',
        '-of','json',str(path)]))
    video=probe['streams'][0]
    assert video['avg_frame_rate']=='24/1' and abs(float(video['duration'])-n/24)<1.e-5
    pts=np.array([float(e['pts_time']) for e in probe['frames']])
    assert len(pts)==n and np.max(np.abs(pts-np.arange(n)/24))<1.e-5
    with path.with_suffix('.csv').open() as table:
        src=list(csv.DictReader(table))
    assert [int(r['frame']) for r in src]==list(range(n))
    mean=np.array([float(r['mean']) for r in src])
    if kind=='midday':
        assert abs(float(src[-1]['mean_hour'])-float(src[0]['mean_hour'])-3)<1.e-8
        assert min(mean)<.32*mean[0] and min(mean[0],mean[-1])>150
        assert np.all(np.diff(mean[:95])<0) and np.all(np.diff(mean[97:])>0)
    h,w=video['height'],video['width']
    cmd=['ffmpeg','-v','error','-threads','2','-i',str(path),'-pix_fmt','gray',
         '-threads','1','-f','rawvideo','-']
    pp=subprocess.Popen(cmd,stdout=subprocess.PIPE)
    before=prev=None
    rows=[]
    first=None
    for i in range(n):
        curr=np.frombuffer(pp.stdout.read(w*h),np.uint8).reshape(h,w).astype(np.int16)
        if first is None:
            first=curr
        diff=np.abs(curr-prev) if i else np.zeros_like(curr)
        r=dict(frame=i,pts=pts[i],luma=float(curr.mean()),delta=float(diff.mean()),
               share_gt_32=float(np.mean(diff>32)),return_gt_16=0.)
        if before is not None:
            # Abrupt local excursion with matching neighbours on both sides.
            spike=(np.abs(prev-before)>16)&(diff>16)&(np.abs(curr-before)<5)
            rows[-1]['return_gt_16']=float(np.mean(spike))
        rows.append(r)
        before,prev=prev,curr
    assert pp.stdout.read()==b'' and pp.wait()==0
    if kind=='clouds':
        assert np.abs(curr-first).mean()>3
    jumps=[]
    for i,row in enumerate(rows):
        if (max(row['delta'],float(src[i]['delta']))>4 or
            max(row['share_gt_32'],float(src[i]['fraction_over_32']))>.001 or
            row['return_gt_16']>.0001):
            jumps.append(i)
    def peak(k):
        return max(r[k] for r in rows)
    result=dict(frames=n,fps=24,seconds=n/24,peak_delta=peak('delta'),
                peak_share_gt_32=peak('share_gt_32'),peak_return_gt_16=peak('return_gt_16'),
                mean_luma_start=rows[0]['luma'],mean_luma_min=min(r['luma'] for r in rows),
                mean_luma_end=rows[-1]['luma'],jumps=jumps)
    print(kind,result,flush=True)
    if jumps:
        raise ValueError(f'Temporal outliers at {jumps}')
    with open('qa/'+kind+'-decoded.csv','w') as table:
        writer=csv.DictWriter(table,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    return result


if __name__=='__main__':
    stats={k:inspect('build/preview/motion',k) for k in ('clouds','midday')}
    Path('qa/video.json').write_text(json.dumps(stats,indent=2)+'\n')
