#!/usr/bin/env python3
"""Offline sky, light rig, one-window room and optional preview movie."""
import argparse
import json
import math
from pathlib import Path
import shutil
import time
import numpy as np
from orbit import midnight
from radiance import Sky, WEATHER, event_factor, write_hdr
from room import render_room


def save_json(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+'\n')


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    for name in ('lat','lon','hour'):
        p.add_argument('--'+name,type=float,required=True)
    p.add_argument('--date',required=True,help='YYYY-MM-DD')
    p.add_argument('--calendar',choices=('auto','julian','gregorian'),default='auto')
    p.add_argument('--utc-offset',type=float,help='hours east of UT, default longitude / 15')
    p.add_argument('--weather',choices=WEATHER,default='mixed')
    p.add_argument('--cloud',type=float,default=.2)
    p.add_argument('--dust',type=float,default=.3)
    p.add_argument('--wind',type=float,default=11,help='cloud drift speed, metres/second')
    p.add_argument('--seed',type=int,default=5)
    p.add_argument('--elapsed',type=float,default=0,help='initial cloud time in seconds')
    p.add_argument('--seconds',type=float,default=0,help='also write this many seconds at 24 fps')
    p.add_argument('--time-scale',type=float,default=1,help='ephemeris seconds per screen second')
    p.add_argument('--event-start',type=float,help='start hour of 3-hour neutral attenuation')
    p.add_argument('--view',type=float,nargs=3,metavar=('AZ','EL','HFOV'))
    p.add_argument('--window',type=float,default=146,help='outward bearing of room, degrees')
    p.add_argument('--width',type=int,default=1920)
    p.add_argument('--dome',type=int,default=2048,help='2:1 HDR width')
    p.add_argument('--movie-width',type=int,default=960)
    p.add_argument('--samples',type=int,default=28)
    p.add_argument('--no-hills',action='store_true',help='disable foreground in sky view')
    a = p.parse_args()
    for val in vars(a).values():
        if isinstance(val,float) and not math.isfinite(val):
            p.error('Finite numbers required')
    if not (-90<=a.lat<=90 and -180<=a.lon<=180 and 0<=a.hour<24 and 0<=a.window<=360):
        p.error('Invalid coordinates or local hour')
    if not (0<=a.dust<=1 and 0<=a.cloud<=1 and 0<=a.seed<2**32 and 0<=a.wind<=250):
        p.error('Invalid weather parameters')
    if a.view and not (0<=a.view[0]<=360 and -90<=a.view[1]<=90 and 5<=a.view[2]<=155):
        p.error('Invalid view angles')
    if not (64<=a.dome<=16384 and a.dome%4==0 and 128<=a.width<=16384 and
            128<=a.movie_width<=8192 and a.movie_width%32==0 and 1<=a.samples<=256):
        p.error('Bad dimensions or sample count')
    if a.seconds<0 or a.seconds>0 and not (round(a.seconds*24)>0 and shutil.which('ffmpeg')):
        p.error('Movie requires ffmpeg and at least one frame')
    if a.utc_offset is None:
        a.utc_offset = a.lon/15
    return a


def main(a):
    jd = midnight(a.date,a.calendar)+(a.hour-a.utc_offset)/24
    out = a.out
    out.mkdir(parents=True,exist_ok=True)

    def at_second(sec):
        hours = sec*a.time_scale/3600
        return Sky(jd+hours/24,a.lat,a.lon,a.weather,a.cloud,a.dust,a.seed,
                   a.elapsed+sec,a.wind,event_factor(a.hour+hours,a.event_start))

    start = time.perf_counter()
    with at_second(0) as s:
        subject = s.info['sun' if s.info['sun']['alt_deg']>=-9 else 'moon']
        view = a.view or [subject['az_deg'],max(24,min(76,subject['alt_deg'])),88.]
        w = a.width
        photo = s.photo(w,round(w*9/16),view,a.samples,terrain=not a.no_hills)
        seconds = time.perf_counter()-start
        photo.save(out/'sky.png')
        dome = s.draw(a.dome,a.dome//2,None,a.samples,False)
        write_hdr(out/'sky.hdr',dome)
        s.integrate(dome)
        image,_ = render_room(s,dome,w,round(w*.65),a.window)
        image.save(out/'room.png')
        s.info.update(date=a.date,calendar=a.calendar,hour=a.hour,offset_hours=a.utc_offset,
                      event_start=a.event_start,view_deg=view,sky_width=w,sky_render_s=seconds,
                      axes=['east','up','north'],dome='sky.hdr',dome_width=a.dome,
                      dome_disks=False,dome_primaries='linear sRGB, Y in cd/m^2')
        save_json(out/'light.json',s.info)
        np.savetxt(out/'stars.csv',s.stars,delimiter=',',fmt=['%.9f']*3+['%.3f','%.4f','%d'],
                   comments='',header='east,up,north,mag,bv,hyg_id')
        shutil.copyfile(Path(__file__).with_name('SOURCES.ja.md'),out/'SOURCES.ja.md')
        print(f'{w}px sky {seconds:.3f}s, horizontal {s.info["total_horizontal_lux"]:.6g} lx')
    if a.seconds:
        from motion import FPS, encode
        w = a.movie_width
        h = w*9//16
        enc = encode(out/'sky.mp4',w,h)
        with (out/'frames.jsonl').open('w') as table:
            try:
                for i in range(round(a.seconds*FPS)):
                    with at_second(i/FPS) as s:
                        frame = s.photo(w,h,view,min(24,a.samples),terrain=not a.no_hills)
                        enc.stdin.write(frame.tobytes())
                        table.write(json.dumps(dict(s.info,frame=i),allow_nan=False)+'\n')
            finally:
                enc.stdin.close()
                if enc.wait():
                    raise RuntimeError('ffmpeg failed')


if __name__=='__main__':
    main(arguments())
