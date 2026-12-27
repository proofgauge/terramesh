"""Independent dimensional checks using the vertex, face and placement buffers."""
from pathlib import Path
import sys
import numpy as np
from PIL import Image
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plant import generate
from render import draw

def report(name,values,low,high):
    lo,hi=min(values),max(values)
    print(name,len(values),round(float(lo),5),round(float(hi),5),flush=True)
    assert low<=lo and hi<=high,(name,lo,hi)

def wood(parts,nodes):
    v,f=parts[0]
    def diameter(z):
        # Intersect each of the longitudinal fibres of the main trunk with the plane.
        a=v[:152*65,:3].reshape(65,152,3)
        pts=[]
        for strand in a.transpose(1,0,2):
            i=np.nonzero((strand[:-1,2]<=z)&(strand[1:,2]>=z))[0][0]
            s,t=strand[i],strand[i+1]
            pts.append(s+(t-s)*((z-s[2])/(t[2]-s[2])))
        x,y,_=np.array(pts).T
        return 2*np.sqrt(abs(x@np.roll(y,1)-y@np.roll(x,1))/(2*np.pi))
    base,chest=diameter(0),diameter(1.3)
    print('stem diameter m',base,chest,'ratio',base/chest)
    assert 1.3<=base/chest<=1.6
    # After the main bole, twisted ribs, and scars, roots start at a 16 x 19 grid.
    # Identify cylinder end caps by the terminal fan and ring adjacency.
    roots=[]
    for j in np.flatnonzero((f[:,1]-f[:,0]==1)&(f[:,2]-f[:,0]==2)):
        k=f[j,0]
        if j+26>=len(f) or f[j+26,0]!=k or f[j+26,2]!=k+15:continue
        if not np.all(f[j:j+27:2,0]==k):continue
        if j+28<len(f) and f[j+28,0]==k:continue  # tubes with more than 16 sides
        roots.append(v[k:k+16,2].max())
    assert 9<=len(roots)<=12
    report('root end z',roots,-.6,-.001)

def olive():
    parts,nodes,_=generate('olive')
    values=[]
    for j,p,y,s,_ in nodes[1:]:
        v,f=parts[j]
        leaves=f[f[:,3]==2].reshape(-1,36,4)
        start=leaves[:,0,0]
        values.extend(s*np.linalg.norm(v[start+19,:3]-v[start,:3],axis=1))
    report('olive length m',values,.05,.07)
    wood(parts,nodes)

def fig():
    parts,nodes,_=generate('fig')
    sizes=[]
    fruit=0
    for idx,_,_,s,_ in nodes[1:]:
        v,f=parts[idx]
        fruit+=(f[:,3]==3).sum()
        # The middle of the five rings fans out from the common petiole.
        for j in np.flatnonzero((f[:,3]==1)&(f[:,1]-f[:,0]==104)&(f[:,2]-f[:,0]==9)):
            k=f[j,0]
            ring=v[k+9+4*96:k+9+5*96,:3]
            e=v[k,:3]-v[k+1:k+5,:3].mean(axis=0)
            n=v[k,3:6]
            b=np.cross(n,e)
            sizes.append(s*np.ptp(ring@(b/np.linalg.norm(b))))
    assert len(sizes)==14*(len(nodes)-1) and fruit>0
    report('fig widths m',sizes,.12,.2)

def herbs(name):
    m,n,s=generate(name)
    angle,heads,heights,tilts=[],[],[],[]
    for idx,p,yaw,scale,wave in n[1:]:
        v,f=m[idx]
        neck=v[98:105,:3].mean(0)
        tilts.append(np.rad2deg(np.arctan2(abs(neck[0]),neck[2])))
        heights.append(v[:,2].max()*scale+p[2])
        if name=='reed':
            # 7-sided culm, twelve 9-fold blades, ten 5-sided rachis rings.
            profile=v[105+12*29:105+12*29+50,:3].reshape(10,5,3).mean(axis=1)
            heads.append(np.linalg.norm(np.diff(profile,axis=0),axis=1).sum()*scale)
            d=profile[-1]-profile[0]
            assert p[2]<0
        elif name=='wheat':
            spike=v[105+6*29:105+6*29+10,:3].reshape(2,5,3).mean(axis=1)
            d=spike[1]-spike[0]
        else:continue
        assert np.cos(yaw)>.98 and d[0]>0
        angle.append(np.rad2deg(np.arctan2(d[0],d[2])))
    if name=='reed':
        report('reed panicle m',heads,.2,.4)
        report('reed lean deg',angle,30,60)
    elif name=='wheat':
        report('wheat lean deg',angle,20,50)
        report('culm deg',tilts,0,5)
        density=(len(n)-1)/(.4*s)**2
        print('wheat density',density)
        assert density>150
    else:
        print('grass height m',min(heights),max(heights),'stubble verts',len(m[0][0]))
        assert min(heights)<.06 and .397<=max(heights)<=.401 and len(m[0][0])>1000

def cypress():
    with TemporaryDirectory() as root:
        p=Path(root)/'cypress.png'
        draw('cypress',p,mode='silhouette',wind=0,width=520,height=1400,ss=2,atlas=512)
        mask=np.asarray(Image.open(p).convert('L'))<128
    a,b=np.where(mask)[0][[0,-1]]
    w=mask[a:b+1]
    rows=np.flatnonzero(w.any(axis=1))
    span=w.shape[1]-np.argmax(w[rows],axis=1)-np.argmax(w[rows,::-1],axis=1)
    gaps=1-w.sum()/span.sum()
    print('cypress sky rate',gaps,'width top 2%, 10% and mid',np.percentile(span[:len(span)//50],80),span[len(span)//10],span[len(span)//2])
    assert gaps<.1 and np.median(span[:len(span)//50])<span[len(span)//10]*.6

if __name__=='__main__':
    for test in (olive,fig,lambda:herbs('reed'),lambda:herbs('wheat'),lambda:herbs('dry_grass'),cypress):
        test()
