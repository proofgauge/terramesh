"""Two 24 fps examples, both rendered directly from evolving sky parameters."""
from pathlib import Path
import csv
import subprocess
import numpy as np
from orbit import midnight
from radiance import Sky, event_factor, Y

FPS = 24
BASE = midnight('0030-04-07')-35.2/360


def encode(out,w,h):
    return subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-pix_fmt','rgb24',
        '-s',f'{w}x{h}','-r',str(FPS),'-i','-','-an','-vf','scale=out_color_matrix=bt709',
        '-c:v','libx264','-threads','3','-preset','medium','-crf','15','-pix_fmt','yuv420p',
        '-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709',
        '-movflags','+faststart',str(out)],stdin=subprocess.PIPE)


def shot(kind,i,n,w,h):
    sec = i/FPS
    dim = kind=='midday'
    hr = 10.5+3*i/(n-1) if dim else 11+sec/3600
    att = event_factor(hr,10.5) if dim else 1
    with Sky(BASE+hr/24,31.8,35.2,'cirrus' if dim else 'cumulus',
             .54 if dim else .475,.19,5,sec,16 if dim else 27,att) as s:
        view = (179,49,97) if dim else (226,31,82)
        gain = .000133*att**(-.30)*(1+.086*(2*i/(n-1)-1)**2) if dim else s.gain
        im = s.photo(w,h,view,samples=22,gain=gain)
        return im,dict(frame=i,seconds=sec,mean_hour=hr,attenuation=att,
                       sun_lux=s.info['sun']['beam_normal_lux'],gain=float(gain))


def render(kind,target):
    target = Path(target)
    target.mkdir(exist_ok=True,parents=True)
    w = 1152 if kind=='midday' else 960
    h = w*9//16
    n = (8 if kind=='midday' else 4)*FPS
    rows = []
    prev = None
    proc = encode(target/(kind+'.mp4'),w,h)
    try:
        for i in range(n):
            im,r = shot(kind,i,n,w,h)
            lum = np.asarray(im)@Y
            dl = np.abs(lum-prev) if i else np.zeros_like(lum)
            r.update(mean=float(lum.mean()),delta=float(dl.mean()),
                     fraction_over_32=float(np.mean(dl>32)))
            prev = lum
            rows.append(r)
            proc.stdin.write(im.tobytes())
            if not i%24:
                print(kind,i,round(r['mean'],2),flush=True)
    finally:
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError('Video encoder failed')
    with (target/(kind+'.csv')).open('w') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    import sys
    for kind in ('midday','clouds'):
        render(kind,sys.argv[1])
