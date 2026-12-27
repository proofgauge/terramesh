"""Check geometry, colour and velocity reconstruction on every exported sample."""
import io,json,subprocess,tempfile
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from PIL import Image
import numpy as np
from water import KINDS,Water,HERE

def decode(read,i):
    def plane(k):
        return np.array(Image.open(io.BytesIO(read(f'{k}-{i:04}.png'))),dtype='f')
    h,u,v=[plane(k)-32768 for k in ['height','u','v']]
    col=plane('color')/255.
    return np.dstack((h/40000,u/2048,v/2048,col[:,:,3],col[:,:,:3]**2,plane('foam')/255))
def export(folder):
    folder.mkdir(exist_ok=True)
    for name in KINDS:
        kw={'wind':7.} if name=='sea' else {}
        w=Water(name,threads=2,**kw)
        with tempfile.TemporaryDirectory() as d,ZipFile(folder/(name+'.zip'),'w',ZIP_DEFLATED) as z:
            d=Path(d)
            meta=dict(kind=name,parameters=kw,extent=w.box,fps=24,count=24,n=128,
                      units='m, m/s',bias=32768,heightScale=40000,flowScale=2048,colorGamma=2)
            z.writestr('grid.json',json.dumps(meta,indent=2))
            for i in range(24):
                w.export(i/24,128,i,d)
            for path in sorted(d.iterdir()):z.write(path,path.name)
        with ZipFile(folder/(name+'.zip')) as z:
            assert z.testzip() is None and len(z.namelist())==121
            samples=[]
            for i in range(24):
                a=decode(z.read,i);target=w.field(i/24,128)
                err=np.abs(a-target).max((0,1))
                assert np.all(err<=[.000013,.000246,.000246,0,.004,.004,.004,.002]),err
                assert np.all(np.isfinite(target))
                samples.append(a[:,:,0])
            assert min(np.abs(np.diff(samples,axis=0)).max((1,2)))>0,name
            print(name,'round trip OK',flush=True)
def parameters():
    s=Water('vessel',shake=0,threads=2)
    assert np.array_equal(s.field(.1),s.field(.39))
    w=Water('vessel',threads=2)
    assert np.max(np.abs(w.field(.1)-w.field(.39)))>.001
    assert np.array_equal(s.field(.1),s.field(.39))
    a=Water('river',silt=.17,threads=2).field(.73)
    b=Water('river',silt=.83,threads=2).field(.73)
    assert np.array_equal(a[:,:,:4],b[:,:,:4])
    assert b[:,:,4].mean()>a[:,:,4].mean() and b[:,:,6].mean()<a[:,:,6].mean()
    d=Water('river',seed=5,threads=2).field(.73)
    assert not np.array_equal(d[:,:,0],b[:,:,0])
    e=Water('river',speed=.16,threads=2).field(.73)
    assert e[:,:,1].mean()<d[:,:,1].mean()
    t=Water('sea',wind=.22,threads=2).field(1.32)
    u=Water('sea',wind=8.,threads=2).field(1.32)
    assert t[:,:,0].std()<u[:,:,0].std()
    p=Water('lake',sky=.22,threads=2).frame(.1,256)
    q=Water('lake',sky=1.12,threads=2).frame(.1,256)
    assert np.array_equal(p[:,:,3],q[:,:,3]) and p[:,:,:3].mean()<q[:,:,:3].mean()
    print('parameter checks OK')
if __name__=='__main__':
    parameters()
    export(HERE/'examples')
