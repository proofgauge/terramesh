#!/usr/bin/env python3
"""Render practical light, smoke and airborne particles. World coordinates in m."""
import argparse,ctypes as C,json,time,subprocess,tempfile,os,math,csv
from pathlib import Path
from functools import lru_cache
from threading import RLock
import numpy as np
from PIL import Image
HERE=Path(__file__).resolve().parent
KINDS=['oil-lamp','stand-lamp','candle','torch','coals','campfire','incense','dust']
SIZES=[.025,.032,.031,.374,0,.427,.282,0]
VIEWS=['close','room','detail']
FPS=24
def ptr(a):return C.c_void_p(a.ctypes.data)
@lru_cache(1)
def load():
    build=HERE/'work';build.mkdir(exist_ok=True)
    src=HERE/'src';lib=build/'native.so'
    if not lib.exists() or any(p.stat().st_mtime>lib.stat().st_mtime for p in src.iterdir()):
        with tempfile.TemporaryDirectory(dir=build) as tmp:
            p=Path(tmp)/'stage.so'
            subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O3','-ffast-math','-fopenmp','-shared','-fPIC',
                            str(src/'fire.cpp'),'-l:libembree4.so.4','-o',str(p)],check=True)
            p.replace(lib)
    f=C.CDLL(str(lib));f.setup.restype=f.draw.restype=None
    return f

def power(kind,t,seed):
    phase=seed*1.726
    if kind=='torch':
        return 1+.017*math.sin(5.214*t+phase)+.002*math.sin(math.tau*.31*t+phase*.523)
    if kind=='campfire':
        return 1+.017*math.sin(math.tau*.753*t+phase)+.002*math.sin(math.tau*.31*t+phase*.523)
    base=.203 if kind=='coals' else .473
    return 1+.016*math.sin(math.tau*t*base+phase)+.004*math.sin(math.tau*t*base*1.734+phase*.431)

class Fire:
    active=None
    lock=RLock()
    def __init__(self,kind='oil-lamp',height=None,wind=.2,seed=3,view='close',width=960,aa=1,threads=4):
        self.kind=kind;self.seed=seed;self.view=view
        k=KINDS.index(kind)
        height=SIZES[k] if height is None else height
        self.height=height;self.wind=wind
        self.w=width;self.h=width*9//16
        ints=(C.c_int*7)(k,seed,VIEWS.index(view),self.w,self.h,aa,threads)
        values=(C.c_float*2)(height,wind)
        self.key=bytes(ints)+bytes(values)
        self.lib=load()
        self.info=np.empty(20,'f')
        with Fire.lock:self.prepare()
    def prepare(self):
        if Fire.active is not self:
            self.lib.setup(C.create_string_buffer(self.key),ptr(self.info))
            Fire.active=self
    def image(self,t,layers=False):
        out=np.empty((self.h,self.w,3),'B')
        stats=np.empty(10,'f')
        data=np.empty((self.h,self.w,17),'f') if layers else None
        with Fire.lock:
            self.prepare()
            self.lib.draw(C.c_float(t),C.c_float(power(self.kind,t,self.seed)),ptr(stats),ptr(out),ptr(data) if layers else None)
        return out,stats,data

    def metadata(self):
        d=self.info.tolist()
        return dict(kind=self.kind,height_m=self.height,view=self.view,wind_m_s=self.wind,seed=self.seed,
                    root_m=d[:3],source_m=d[3:6],rgb_linear_relative=d[6:9],candela_nominal=d[15],
                    soft_radius_m=d[16],camera=dict(eye=d[9:12],target=d[12:15],width_m=d[17]),
                    width=self.w,height=self.h,fps=FPS,order='XYZ, +Z up',
                    layers=dict(room=[0,3],coal=[3,6],flame=[6,9],smoke=[9,12],particle=[12,15],
                                opacity=15,depth_m=16))

LIGHT_FIELDS='kind view frame seconds x_m y_m z_m cd R G B radius_m gain wall_Y base_Y scene_Y code_Y percent_vs_start cycle_per_s jump_pixels_pct shift_percent'.split()
def luminance(frame):
    f=frame.astype('f')
    return .2126*f[...,0]+.7152*f[...,1]+.0722*f[...,2]

def measure(values):
    a=np.asarray(values,dtype='d')
    d=np.diff(a)
    c=np.sign(d)
    for i in range(1,len(c)):
        if c[i]==0:c[i]=c[i-1]
    turn=np.r_[0.,(c[1:]*c[:-1]<0).astype(float)]
    cycles=np.r_[0.,np.convolve(turn,np.ones(FPS))[:len(c)]]*.5 if len(c) else np.zeros(1)
    return dict(range_pct=float(np.ptp(a)*100/a.min()),fastest_hz=float(cycles.max()),
                largest_step_pct=float(abs(d).max(initial=0)*100/a.min())),cycles

def analyze(table):
    def metric(k):return measure([r[k] for r in table])
    report={}
    for k in ['cd','wall_Y','base_Y','scene_Y','code_Y']:
        m,c=metric(k)
        report[k]=m
        if k=='scene_Y':
            for i,r in enumerate(table):r['cycle_per_s']=c[i]
    report['max_return_pixels_pct']=max(r['jump_pixels_pct'] for r in table)
    report['max_shift_pct']=max(r['shift_percent'] for r in table)
    report['frames']=len(table)
    return report

def record(f,i,img,values,rows,last):
    t=i/FPS
    q=power(f.kind,t,f.seed)
    v=luminance(img)
    flash=0.
    if len(last)==2:
        a,b=last
        flash=100*float(((abs(b-a)>88)&(abs(v-a)<24)&(abs(b-v)>88)).mean())
        rows[-1]['jump_pixels_pct']=flash
        last.pop(0)
    last.append(v)
    wall=f.info[18]+q*f.info[19]
    drift=100*(float(values[1])/rows[0]['scene_Y']-1) if rows else 0
    shift=100*float(np.linalg.norm(values[4:6]-f.prev))/f.w if rows else 0
    f.prev=values[4:6].copy()
    rows.append(dict(zip(LIGHT_FIELDS,[f.kind,f.view,i,t,*values[7:10].tolist(),float(f.info[15])*q,*f.info[6:9].tolist(),
                          float(f.info[16]),float(values[6]),float(wall),float(values[0]),float(values[1]),
                          float(v.mean(dtype='d'))/255,drift,0.,0.,shift])))

def write_table(dest,rows):
    with dest.open('w',newline='') as fd:
        a=csv.DictWriter(fd,fieldnames=LIGHT_FIELDS,lineterminator='\n')
        a.writeheader();a.writerows(rows)

def guard(report):
    for name in ('cd','wall_Y','base_Y','scene_Y','code_Y'):
        v=report[name]
        if v['range_pct']>6 or v['fastest_hz']>3:raise ValueError(f'Lighting outside limits: {name} {v}')
    if report['max_return_pixels_pct']>.5 or report['max_shift_pct']>3:raise ValueError('Frame discontinuity')

def stream(f,n,dest,movie=True,layer_stride=0,still=None):
    last=[];rows=[]
    start=time.perf_counter()
    p=None
    if movie:
        p=subprocess.Popen(['ffmpeg','-loglevel','error','-y','-f','rawvideo','-pix_fmt','rgb24','-s',f'{f.w}x{f.h}',
              '-r','24','-i','-','-an','-c:v','libx264','-preset','medium','-qp','0','-pix_fmt','yuv420p',
              '-threads','2','-movflags','+faststart',str(dest/(f.kind+'.mp4'))],stdin=subprocess.PIPE)
    try:
        for i in range(n):
            img,v,layers=f.image(i/FPS,layer_stride>0 and i%layer_stride==0)
            record(f,i,img,v,rows,last)
            if p:p.stdin.write(img)
            if layers is not None:
                if not np.isfinite(layers).all():raise FloatingPointError('Layer is not finite')
                np.savez_compressed(dest/('frame_%05d.npz'%i),data=layers.astype('f2'))
            if i==min(42,n-1) and still is not None:Image.fromarray(img).save(still,quality=96,subsampling=0)
    finally:
        if p:
            p.stdin.close()
            if p.wait():raise RuntimeError('H.264 encode failed')
    report=analyze(rows)
    report['compute_sec']=round(time.perf_counter()-start,4)
    return rows,report

def verify(path):
    stream=json.loads(subprocess.check_output(['ffprobe','-loglevel','error','-of','json','-show_streams',str(path)]))['streams']
    if len(stream)!=1:raise ValueError('Expected one video stream')
    src=stream[0]
    w,h=src['width'],src['height']
    peak=0.;values=[];prev=[]
    cmd=['ffmpeg','-loglevel','error','-i',str(path),'-pix_fmt','gray','-f','rawvideo','-']
    with subprocess.Popen(cmd,stdout=subprocess.PIPE) as p:
        while True:
            packet=p.stdout.read(w*h)
            if not packet:break
            c=np.frombuffer(packet,'B').astype('i2')
            values.append(c.mean())
            if len(prev)==2:
                a,b=prev
                peak=max(peak,100*float(((abs(b-a)>88)&(abs(b-c)>88)&(abs(c-a)<24)).mean()))
                prev.pop(0)
            prev.append(c)
        if p.wait():raise ValueError('Decode failed')
    result,counts=measure(values)
    if int(src['nb_frames'])!=len(values) or src['avg_frame_rate']!='24/1':raise ValueError('Unexpected timing')
    if peak>.5 or result['range_pct']>6 or result['fastest_hz']>3:raise ValueError(f'Decoded variation {peak}, {result}')
    result.update(return_pixels_pct=peak,frames=len(values),duration=float(src['duration']))
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kind',choices=KINDS)
    p.add_argument('--height',type=float)
    p.add_argument('--seconds',type=float,default=4)
    p.add_argument('--wind',type=float,default=.2)
    p.add_argument('--seed',type=int,default=3)
    p.add_argument('--view',choices=VIEWS,default='close')
    p.add_argument('--width',type=int,default=960)
    p.add_argument('--aa',type=int,choices=[1,2,3],default=2)
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--layer-stride',type=int,default=0,help='Write 17-channel layers every N frames')
    p.add_argument('out',type=Path)
    a=p.parse_intermixed_args()
    if not 160<=a.width<=2560 or a.width%32:p.error('Width must be divisible by 32 between 160 and 2560')
    if not (1/24<=a.seconds<=600 and 1<=a.threads<=64 and -1<=a.wind<=1 and a.layer_stride>=0):p.error('Invalid time, threads, wind or layer stride')
    if a.height is not None:
        lo,hi=[(.01,.03),(.01,.051),(.01,.051),(.18,.52),(0,0),(.18,.61),(.13,.52),(0,0)][KINDS.index(a.kind)]
        if not lo<=a.height<=hi:p.error(f'For {a.kind} use {lo} to {hi} m')
    if a.kind in ('coals','dust') and a.view=='detail':p.error('Use close or room for this source')
    f=Fire(a.kind,a.height,a.wind,a.seed,a.view,a.width,a.aa,a.threads)
    a.out.mkdir(exist_ok=True,parents=True)
    n=round(a.seconds*FPS)
    rows,r=stream(f,n,a.out,True,a.layer_stride,a.out/'still.jpg')
    write_table(a.out/'light.csv',rows)
    r['decoded']=verify(a.out/(a.kind+'.mp4'))
    (a.out/'source.json').write_text(json.dumps(f.metadata(),indent=2)+'\n')
    (a.out/'check.json').write_text(json.dumps(r,indent=2)+'\n')
    guard(r)
    print(f"{n} frames in {r['compute_sec']:.2f} s")
if __name__=='__main__':main()
