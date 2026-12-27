#!/usr/bin/env python3
"""Moving surface sampler and renderer. Run python water.py --help for CLI usage."""
import argparse, ctypes as c, json, math, os, subprocess, tempfile, time
from functools import lru_cache
from threading import RLock
from pathlib import Path
import numpy as np
from PIL import Image

HERE=Path(__file__).resolve().parent
KINDS=['river','sea','lake','vessel','rain','wade']
STYLES=['bowl','jar','cup']
def ptr(a):return c.c_void_p(a.ctypes.data)
def plant(lib,i,data):
    parts=[];tri=[];base=0
    for node,(idx,x,y,z,angle,scale) in enumerate(data['p'+str(i)]):
        if i==0 and node%3==2:continue
        if i==1 and node%2==1:continue
        key=str(i)+'_'+str(int(idx))
        v=data['v'+key].copy();f=data['f'+key].copy()
        if not len(f):continue
        a,b=math.cos(angle),math.sin(angle)
        R=np.array([[a,b,0],[-b,a,0],[0,0,1]],'f')
        v[:,:3]=v[:,:3]@R*scale+[x,y,z]
        v[:,3:6]=v[:,3:6]@R
        f[:,:3]+=base
        parts.append(v);tri.append(f);base+=len(v)
    v=np.ascontiguousarray(np.vstack(parts),'f');f=np.ascontiguousarray(np.vstack(tri),'i')
    lib.plantmesh(i,len(v),len(f),ptr(v),ptr(f))

@lru_cache(1)
def load():
    work=HERE/'work';work.mkdir(exist_ok=True)
    so=work/'water.so';src=HERE/'src'
    if not so.exists() or any(p.stat().st_mtime>so.stat().st_mtime for p in [src/'water.cpp',*src.glob('*.hpp')]):
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            path=Path(tmp)/so.name
            subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O3','-ffast-math','-fopenmp','-fPIC','-shared',
                str(src/'water.cpp'),'-l:libembree4.so.4','-o',str(path)],check=True)
            path.replace(so)
    lib=c.CDLL(str(so))
    for k in ['setup','plantmesh','field','render']:getattr(lib,k).restype=None
    with np.load(src/'bank.npz') as z:
        data={k:z[k] for k in z}
        for i in range(3):plant(lib,i,data)
    return lib
class Water:
    """Calls are serialised because the native renderer caches the current set."""
    _lock=RLock()
    _active=None
    def __init__(self,kind='river',style='bowl',seed=4,dusk=False,close=False,width=30.,
                 speed=.6,silt=.7,wind=2.,sky=1.,shake=1.,threads=4):
        self.lib=load()
        self.kind=kind
        info=(c.c_int*5)(KINDS.index(kind),STYLES.index(style),seed,int(dusk),int(close))
        values=(c.c_float*6)(width,speed,silt,wind,sky,shake)
        self.key=(bytes(info)+bytes(values),threads)
        with self._lock:self._activate()
        R=[.186,.083,.049][STYLES.index(style)]
        self.box=dict(river=[-width,-width*.60,width*2,width*1.20],sea=[-9,-7,18,18],
            lake=[-10,-5,20,20],vessel=[-R,-R,2*R,2*R],rain=[-2.25,-1.54,4.5,4.5],
            wade=[-1.56,-1.56,3.12,3.12])[kind]
    def _activate(self):
        if self.key!=Water._active:
            self.lib.setup(c.create_string_buffer(self.key[0]),self.key[1])
            Water._active=self.key
    def frame(self,t,width,aa=1):
        a=np.empty((width*9//16,width,4),np.uint8)
        with self._lock:
            self._activate()
            self.lib.render(a.shape[1],a.shape[0],aa,c.c_float(t),ptr(a))
        return a
    def field(self,t,n=256):
        if n<2:raise ValueError('field grid requires two or more points per axis')
        a=np.empty((n,n,8),'f')
        with self._lock:
            self._activate()
            self.lib.field(n,(c.c_float*4)(*self.box),c.c_float(t),ptr(a))
        return a
    def export(self,t,n,index,folder):
        a=self.field(t,n)
        if not np.isfinite(a).all() or abs(a[:,:,0]).max()>=.8 or abs(a[:,:,1:3]).max()>=16:raise ValueError('field range')
        for j,(name,gain) in enumerate([('height',40000),('u',2048),('v',2048)]):
            v=np.uint16(np.rint(32768+a[:,:,j]*gain))
            Image.fromarray(v).save(folder/f'{name}-{index:04}.png')
        c=np.dstack([np.sqrt(np.clip(a[:,:,4:7],0,1)),a[:,:,3]])
        Image.fromarray(np.uint8(c*255+.5)).save(folder/f'color-{index:04}.png')
        Image.fromarray(np.uint8(a[:,:,7]*255+.5)).save(folder/f'foam-{index:04}.png')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kind',choices=KINDS);p.add_argument('out',type=Path)
    for k,v in [('width',30.),('speed',.6),('silt',.7),('wind',2.),('sky',1.),('shake',1.),('seconds',4.),('start',0.)]:
        p.add_argument('--'+k,default=v,type=float)
    for k,v in [('pixels',960),('map-size',256),('seed',4),('aa',1),('threads',4)]:
        p.add_argument('--'+k,default=v,type=int)
    p.add_argument('--style',choices=STYLES,default='bowl')
    p.add_argument('--light',choices=['day','dusk'],default='day')
    p.add_argument('--close',action='store_true');p.add_argument('--still',action='store_true')
    p.add_argument('--mode',choices=['all','maps','movie'],default='all')
    a=p.parse_intermixed_args()
    for name,lo,hi in [('pixels',64,7680),('map_size',4,4096),('width',6,80),('seconds',.001,600),
        ('wind',0,15),('speed',0,4),('silt',0,1),('shake',0,2),('threads',1,64),('aa',1,16),('seed',0,999999),('sky',0,12),('start',0,10000)]:
        if not lo<=getattr(a,name)<=hi:p.error(f'{name} range {lo}..{hi}')
    if a.pixels%32:p.error('use a multiple of 32 for --pixels')
    n=1 if a.still else max(1,round(a.seconds*24))
    a.out.mkdir(exist_ok=True,parents=True)
    w=Water(a.kind,a.style,a.seed,a.light=='dusk',a.close,a.width,a.speed,a.silt,a.wind,a.sky,a.shake,a.threads)
    movie=a.mode!='maps';maps=a.mode!='movie'
    if maps:(a.out/'maps').mkdir(exist_ok=True)
    if movie and not a.still:
        ff=subprocess.Popen(['ffmpeg','-loglevel','error','-y','-f','rawvideo','-s',f'{a.pixels}x{a.pixels*9//16}',
            '-pix_fmt','rgb24','-r','24','-i','-','-an','-vcodec','libx264','-threads','3','-preset','fast',
            '-crf','18','-movflags','+faststart','-pix_fmt','yuv420p',str(a.out/(a.kind+'.mp4'))],stdin=subprocess.PIPE)
    times=[]
    for i in range(n):
        t=a.start+i/24
        if movie:
            start=time.perf_counter()
            v=w.frame(t,a.pixels,a.aa)
            times.append(time.perf_counter()-start)
            if i==0:Image.fromarray(v[:,:,:3]).save(a.out/(a.kind+'.png'))
            if not a.still:ff.stdin.write(v[:,:,:3].tobytes())
        if maps:w.export(t,a.map_size,i,a.out/'maps')
    if movie and not a.still:
        ff.stdin.close()
        if ff.wait():raise RuntimeError('encoding failed')
    info=dict(args={k:v for k,v in vars(a).items() if k!='out'},frames=n,fps=24,xy_origin_extent_m=w.box,heightScale=40000,flowScale=2048,
        bias=32768,coordinates='right-handed z-up, row index grows along +y',color='gamma 2, alpha wet mask',
        mean_render_seconds=float(np.mean(times)) if times else None)
    (a.out/'water.json').write_text(json.dumps(info,default=str,indent=2)+'\n')
    print(n,'frames',info['mean_render_seconds'],'seconds/frame')
if __name__=='__main__':main()
