"""Static GLB and standing locations on the clear center lane, in metres."""
from pathlib import Path
import json,struct,math
import numpy as np
from shots import VIEWS
from build import OUT
CARD=Path(__file__).with_name('grove.part.json')
def ground(x,y):
    if not (-18<=x<=18 and -12<=y<=24):raise ValueError('outside the floor')
    return 0.

def decode():
    blob=OUT.read_bytes()
    n=struct.unpack_from('<I',blob,12)[0]
    scene=json.loads(blob[20:20+n])
    def data(i):
        a=scene['accessors'][i]
        v=scene['bufferViews'][a['bufferView']]
        w={'SCALAR':1,'VEC3':3,'VEC4':4}[a['type']]
        return np.frombuffer(blob,{5126:'<f4',5123:'<u2',5125:'<u4',5121:'u1'}[a['componentType']],
                count=a['count']*w,offset=28+n+v['byteOffset']).reshape(-1,w)
    return scene,data

def world(x):
    return x[..., [0,2,1]]*np.array([1,-1,1],'f')

def transform(p,node):
    c,s=node.get('rotation',[0,0,0,1])[3::-2]
    m=np.array([[1-2*s*s,2*s*c,0],[-2*s*c,1-2*s*s,0],[0,0,1]],dtype='f')
    return (p*node.get('scale',[1])[0])@m+world(np.array(node['translation'],'f'))

def garden():
    d,arr=decode()
    xyz=[world(arr(m['primitives'][0]['attributes']['POSITION'])) for m in d['meshes']]
    limits=[]
    for i in d['scenes'][0]['nodes']:
        t=d['nodes'][i]
        if 'mesh' in t:
            limits.append(xyz[t['mesh']])
        for j in t.get('children',[]):
            n=d['nodes'][j]
            q=transform(transform(xyz[n['mesh']],n),t)
            limits.extend([q.min(0,keepdims=True),q.max(0,keepdims=True)])
    dims=np.ptp(np.vstack(limits),axis=0)
    views=[]
    for label,hour,says in [('hollow','day','幹の空洞と根元'),('near','night','月明かりの枝分かれと葉裏')]:
        a,b,height=VIEWS[label]
        views.append(dict(eye=a,look=b,lens=round(20.25*math.dist(a,b)/height,5),hour=hour,says=says))
    sun=np.array([-.72,-.41,.86])
    return dict(file=OUT,size_m=list(map(float,dims)),stand=[[0,y,90] for y in range(-6,13,2)],ground=ground,
                light={'sun':(sun/np.linalg.norm(sun)).tolist()},views=views)

def make_card():
    g=garden()
    body=dict(name='grove',kind='place',ja='オリーブの園',words=['オリーブ園','オリーブ','石垣','搾り場','olive grove','oil press'],
              module='garden.py',call='garden()',world='bible',hours=['day','dusk','night'],
              ground='ground(x,y) -> z',never=['実在の園の特定','個体の樹齢鑑定','遠景用の葉を接写すること'],
              **{'from':'Procedural geometry, MIT. See SOURCES.md.'})
    for k in ['size_m','stand','views','light']:body[k]=g[k]
    CARD.write_text(json.dumps(body,indent=2,ensure_ascii=False)+'\n')
if __name__=='__main__':make_card()
