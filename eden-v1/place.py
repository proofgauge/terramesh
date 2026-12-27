"""Metric Z-up coordinates. Both surfaces are sampled directly from the GLB grid."""
from functools import lru_cache
import numpy as np
import math,json,struct
from build import MODELS,ROOT
from views import SHOTS

def decode(path):
    b=path.read_bytes()
    n=struct.unpack_from('<I',b,12)[0]
    d=json.loads(b[20:20+n])
    def view(i):
        a=d['accessors'][i]
        buf=d['bufferViews'][a['bufferView']]
        code={5126:'<f4',5123:'<u2',5125:'<u4',5121:'u1'}[a['componentType']]
        size={'VEC3':3,'VEC4':4,'SCALAR':1}[a['type']]
        return np.frombuffer(b,code,count=a['count']*size,offset=28+n+buf['byteOffset']).reshape(-1,size)
    for mesh in d['meshes']:
        q=mesh['primitives']
        p=view(q[0]['attributes']['POSITION'])[:,[0,2,1]]
        p[:,1]*=-1
        yield mesh['name'],p,{d['materials'][a['material']]['name']:view(a['indices']).reshape(-1,3) for a in q}

def paths(site):return [ROOT/'assets'/(name+'.glb') for name in MODELS[site]]
@lru_cache(None)
def mesh(site):
    name,p,f=next(decode(paths(site)[0]))
    assert name=='Surface'
    width=np.count_nonzero(p[:,1]==p[0,1])
    return p.reshape(-1,width,3),f['Soil']

def ground(site,x,y):
    grid,_=mesh(site)
    i=int(np.searchsorted(grid[0,:,0],x,side='right'))-1
    j=int(np.searchsorted(grid[:,0,1],y,side='right'))-1
    if i<0 or i>=grid.shape[1]-1 or j<0 or j>=grid.shape[0]-1:raise ValueError('Outside grid')
    p=grid[j,i].astype(float)
    q=grid[j+1,i+1].astype(float)
    a=(x-p[0])/(q[0]-p[0]);b=(y-p[1])/(q[1]-p[1])
    return float((1-max(a,b))*p[2]+min(a,b)*q[2]+abs(a-b)*grid[j+(b>a),i+(a>b),2])

def inside(x,y):return ground('inner',x,y)
def outside(x,y):return ground('outer',x,y)

@lru_cache(None)
def sizes(site):
    lo=[];hi=[]
    for path in paths(site):
        for _,v,f in decode(path):
            lo.append(v.min(0));hi.append(v.max(0))
    return [float(x) for x in np.max(hi,axis=0)-np.min(lo,axis=0)]

def place(site='inner'):
    dry=site=='outer'
    stand=([[.05,4.5,90],[.55,2.6,180],[-.65,-2.2,0]] if dry else
           [[-4.9,-2.8,270],[-16.3,-4.6,180],[7.6,12.8,0]])
    views=[]
    for key,(mode,eye,look,mm,caption) in SHOTS.items():
        if (mode==3)!=dry:continue
        look={'branch':[-2.994,1.27,2.117],'cool':[.41,.811,0.],'four':[0,0,0],'first':[.8,1.3,0.]}.get(key,look)
        hour=['day','day','dusk','day'][mode]
        views.append(dict(eye=eye,look=look,lens=mm,hour=hour,says=caption))
    sun=[.946,.491,.21] if dry else [-.623,-.37,.871]
    return dict(files=paths(site),size_m=sizes(site),stand=stand,views=views,
          ground=outside if dry else inside,light=dict(sun=[v/math.hypot(*sun) for v in sun]))

def card(site):
    a=place(site)
    dry=site=='outer'
    b=dict(name=site,kind='place',ja='畝と茨の土' if dry else '四筋の水と二本の木',
        words=['畝','茨','あざみ','足跡','furrow','thistle'] if dry else ['園','川','いちじく','枝','蛇','garden','river','fig','serpent'],
        module='place.py',call=f"place('{site}')",world='bible',hours=['day'] if dry else ['day','dusk'],
        ground=('outside' if dry else 'inside')+'(x,y) -> z',
        never=['実在地の特定','中央の木の種の断定','水面を歩行面にすること'],
        **{'from':'Procedural geometry, MIT. See SOURCES.md.'})
    for k in ['size_m','stand','views','light']:b[k]=a[k]
    (ROOT/(site+'.part.json')).write_text(json.dumps(b,ensure_ascii=False,indent=2)+'\n')

if __name__=='__main__':
    for key in MODELS:card(key)
