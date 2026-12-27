"""Distance-dependent, continuous LOD rendering. Works with a moving camera."""
import argparse
import math
from pathlib import Path
import tempfile

import numpy as np
from PIL import Image
from plant import HEIGHT, LEVELS, SEASONS
from render import draw


def weights(height_px):
    """Convex weights in near, medium, far order from projected plant height."""
    def ramp(low,high):
        u=max(0,min(1,(height_px-low)/(high-low)))
        return u*u*(3-2*u)
    near=ramp(310,610)
    far=1-ramp(68,170)
    return near,1-near-far,far


def compose(species, output, distance, width=1280, height=720, size=None,
            yaw=.15, pitch=.08, fov=32, **kwargs):
    """Same camera and clock for both passes, mixed in linear light."""
    h=size or HEIGHT[species]
    span=2*distance*math.tan(math.radians(fov)/2)
    camera=(0,0,.49*h,span,distance,yaw,pitch)
    if not 0<fov<179 or distance<=0:
        raise ValueError("positive distance and field of view (0,179) required")
    cover=weights(h*height/span)
    total=np.zeros((height,width,3),'f')
    with tempfile.TemporaryDirectory() as tmp:
        for lod,mix in zip(LEVELS,cover):
            if mix<=0:
                continue
            path=Path(tmp)/(lod+'.png')
            draw(species,path,'detail',width,height,size=h,camera=camera,lod=lod,**kwargs)
            with Image.open(path) as im:
                total+=mix*np.asarray(im,dtype='f')**2
    Image.fromarray(np.sqrt(total).round().astype('uint8')).save(output,quality=95)
    return cover


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('species',choices=HEIGHT)
    p.add_argument('output')
    p.add_argument('--distance',type=float,required=True)
    p.add_argument('--size',type=float)
    p.add_argument('--seed',type=int,default=7)
    p.add_argument('--season',choices=SEASONS,default='spring')
    p.add_argument('--age',type=float,default=300)
    p.add_argument('--wind',type=float,default=3)
    p.add_argument('--time0',type=float,default=0)
    print(compose(**vars(p.parse_intermixed_args())))
