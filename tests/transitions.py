"""Exercise both ends of both LOD overlaps at a locked pose and clock."""
from pathlib import Path
import math
import sys
from tempfile import TemporaryDirectory
import numpy as np
from PIL import Image
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from distance import compose

with TemporaryDirectory() as root:
    for px in (68,170,310,610):
        imgs=[]
        for side in (-1,1):
            distance=5*720/(2*(px+side*.01)*math.tan(math.radians(16)))
            dest=Path(root)/'sample.png'
            compose('olive',dest,distance,width=1120,height=720,time0=.375,ss=2,atlas=2048)
            with Image.open(dest) as im:
                imgs.append(np.asarray(im,dtype='f'))
        delta=np.mean(np.abs(imgs[1]-imgs[0]))
        print(f'{px} px boundary: average channel change {delta:.5f}/255',flush=True)
        assert delta<1
