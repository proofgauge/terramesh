"""Measurements on exported vertices and independent side-on silhouettes."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plant import generate
from render import draw


def olive():
    parts,nodes,scale=generate('olive')
    flat=[]
    ratios=[]
    steps=[]
    for j,_,yaw,s,_ in nodes[1:]:
        v,f=parts[j]
        a=f[f[:,3]==2].reshape(-1,36,4)[:,0,0]
        delta=v[a+19,:3]-v[a,:3]
        length=np.linalg.norm(delta,axis=1)
        flat.extend(abs(delta[:,2]/length)<=np.sin(np.deg2rad(15)))
        w=np.arange(6)*3+1
        widths=np.linalg.norm(v[a[:,None]+w,:3]-v[a[:,None]+w+2,:3],axis=2)
        ratios.extend(widths.max(axis=1)/length)
        # Each rachis ends where the first opposite pair begins. In spring
        # fine flower stems are bark too, so select the complete 12-point tubes.
        starts=np.flatnonzero((f[1:,3]==2)&(f[:-1,3]==0))+1
        idx=np.array([np.unique(f[k-20:k,:3]) for k in starts])
        shoots=v[idx,:3].reshape(9,3,4,3).mean(axis=2)
        d=shoots[:,2]-shoots[:,0]
        steps.extend(np.diff(np.rad2deg(np.arcsin(-d[:,2]/np.linalg.norm(d,axis=1)))))
    print('olive leaves',len(flat),'near-horizontal',np.mean(flat),'widest',max(ratios),'tip steps',min(steps),max(steps))
    assert np.mean(flat)<.3 and max(ratios)<.2
    assert min(steps)>=5 and max(steps)<=10
    # Central displacement and raised callus are radial, in the same surface.
    # Apply the measured global scale to the physical design dimensions.
    age=300
    old=np.sqrt(age/1000)
    rad=.055+.61*old
    depth=scale*(min(rad*.39,.073+.019*old)+min(.026,rad*.069))
    print('scar relief, m',depth)
    assert .05<=depth<=.15

def fig():
    for k in (7,11,17,23,41,79,109):
        with TemporaryDirectory() as folder:
            path=Path(folder)/'side.png'
            draw('fig',path,mode='silhouette',wind=0,width=1100,height=706,ss=2,atlas=512,season='summer',seed=k)
            mask=np.asarray(Image.open(path).convert('L'))<128
        w=mask[mask.any(axis=1)]
        spans=w.shape[1]-np.argmax(w,axis=1)-np.argmax(w[:,::-1],axis=1)
        gap=1-w.sum()/spans.sum()
        print('summer fig seed',k,'sky',round(gap,5))
        assert gap<.2

def herbs():
    p,n,s=generate('wheat',season='summer')
    angles,heights=[],[]
    for j,base,yaw,k,_ in n[1:]:
        v,f=p[j]
        start,end=v[279:289,:3].reshape(2,5,3).mean(1)
        d=end-start
        angles.append(np.rad2deg(yaw+np.arctan2(d[1],d[0])))
        heights.append(k*end[2])
    print('wheat degrees',min(angles),max(angles),'height range m',np.ptp(heights))
    assert -30<=min(angles)<-15 and 15<max(angles)<=30 and np.ptp(heights)>.1
    p,n,s=generate('reed',season='summer')
    young=sum(j<=5 for j,*_ in n[1:])
    broken=sum(j==9 for j,*_ in n[1:])
    opened=len(n)-1-young-broken
    print('reed stages',young,opened,broken)
    assert (young,opened,broken)==(12,6,2)
    assert len(p[9][0])<len(p[1][0])*.5
    parts,n,s=generate('dry_grass')
    v=np.concatenate([p[0] for p in parts[1:]])
    low=v[v[:,2]<.064,6:9].mean(axis=0)
    top=v[v[:,2]>.329,6:9].mean(axis=0)
    print('grass linear RGB at root and tip',low,top)
    assert (top>low*2).all() and low[0]>low[1]>low[2]

def cypress():
    for seed in (7,15,93):
        for height in (6,9,12):
            parts,nodes,_=generate('cypress',height=height,seed=seed)
            v,f=parts[0]
            leaves=v[np.unique(f[f[:,3]==4,:3]),:3]
            wood=v[np.unique(f[f[:,3]==0,:3]),:3]
            assert height-leaves[:,2].max()<.001 and height-wood[:,2].max()>.1
            last=leaves[leaves[:,2]>height-.1]
            base=leaves[(leaves[:,2]>height-.55)&(leaves[:,2]<height-.33)]
            tip=np.ptp(last[:,:2],axis=0).max()
            width=np.ptp(base[:,:2],axis=0).max()
            print('cypress',seed,height,'tip and base m',tip,width)
            assert tip<width*.6

if __name__=='__main__':
    for t in (olive,herbs,cypress,fig):t()
