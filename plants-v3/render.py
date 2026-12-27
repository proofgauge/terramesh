#!/usr/bin/env python3
"""CPU reference rendering for the plant models."""
import argparse
import math
from pathlib import Path
import subprocess
import time
from PIL import Image
from plant import HEIGHT, SEASONS, LEVELS, binary


def draw(species, output, mode='solo', width=1280, height=960, ss=2, atlas=3072,
         lod='near', season='spring', age=300, size=None, seed=7, wind=3,
         light='day', time0=0, frames=1, camera=(0,0,1,.5,1,0,.1),
         origin=(0,0), direction=0, crf=17, step=1/24):
    h=size or HEIGHT[species]
    args=[species,age,h,season,seed,LEVELS.index(lod) if lod!='auto' else -1,
          wind,*origin,math.radians(direction),mode,light,width,height,ss,atlas,
          frames,time0,*camera,step]
    if lod=='auto' and mode!='grove':
        raise ValueError('auto is for grove only')
    cmd=[binary('render'),*map(str,args)]
    start=time.perf_counter()
    output=Path(output)
    output.parent.mkdir(exist_ok=True,parents=True)
    if frames==1:
        data=subprocess.check_output(cmd)
        img=Image.frombytes('RGB',(width,height),data)
        img.save(output,quality=95,subsampling=0)
    else:
        with subprocess.Popen(cmd,stdout=subprocess.PIPE) as proc:
            subprocess.run(['ffmpeg','-loglevel','error','-y','-f','rawvideo','-vcodec','rawvideo',
                            '-pix_fmt','rgb24','-s',f'{width}x{height}','-r','24','-i','-',
                            '-an','-c:v','libx264','-crf',str(crf),'-preset','medium',
                            '-pix_fmt','yuv420p','-movflags','+faststart',str(output)],
                           stdin=proc.stdout,check=True)
            if proc.wait():
                raise RuntimeError('render failed')
    print(f'{output}  {time.perf_counter()-start:.3f} s',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('species',choices=HEIGHT)
    p.add_argument('output')
    p.add_argument('--mode',choices=['solo','bank','plate','cutting','landscape','silhouette','detail','branch','grove','wave'],default='solo')
    p.add_argument('--light',choices=['day','dusk','moon'],default='day')
    p.add_argument('--lod',choices=[*LEVELS,'auto'],default='near')
    p.add_argument('--season',choices=SEASONS,default='spring')
    p.add_argument('--origin',nargs=2,type=float,default=[0,0])
    p.add_argument('--camera',nargs=7,type=float,default=[0,0,1,.5,1,0,.1],
                   metavar=('X','Y','Z','SPAN','DIST','YAW','PITCH'))
    for key,default in dict(seed=7,width=1280,height=960,ss=2,atlas=3072,frames=1,crf=17).items():
        p.add_argument('--'+key,type=int,default=default)
    for key,default in dict(size=None,age=300,wind=3,time0=0,direction=0,step=1/24).items():
        p.add_argument('--'+key,type=float,default=default)
    draw(**vars(p.parse_intermixed_args()))
