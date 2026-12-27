"""Export independently loadable glTF pieces with a common origin and scale."""
from pathlib import Path
import numpy as np
import struct,json,csv
ROOT=Path(__file__).resolve().parent
MODELS={'inner':{'valley':[0,1,2,4],'crowns':[3],'distance':[5]},'outer':{'furrows':[0,2,4]}}
LAYERS=['Surface','Current','Wood','Canopy','Herbs','Distance']
MATS='Bark Leaf Olive Fruit Scale Grass Bloom Fibre Stone Soil Water Serpent Impression Thorn'.split()

def get(layer):
    with open(ROOT/'work'/(layer+'.raw'),'rb') as f:
        def field(d,n):
            rows=int(np.fromfile(f,'<i4',1)[0])
            return np.fromfile(f,d,n*rows).reshape(-1,n)
        layers=[(field('<f4',10),field('<i4',4)) for j in range(6)]
        assert not f.read()
    return layers

def xyz(positions):
    return positions[:,[0,2,1]]*np.array([1,1,-1],dtype='f')

def model(key,site,group,layers):
    target=ROOT/'assets'/(key+'.glb')
    js=dict(asset=dict(version='2.0',generator='Valley studies'),scenes=[dict(nodes=[])],
        scene=0,nodes=[],meshes=[],materials=[],accessors=[],bufferViews=[])
    stream=bytearray()
    def add(section,item):
        js[section].append(item)
        return len(js[section])-1
    def block(a,index=False,normalized=False,bounds=False):
        stream.extend(b'\0'*(-len(stream)%4))
        code={'f':5126,'B':5121,'I':5125,'H':5123}[a.dtype.char]
        view=add('bufferViews',dict(buffer=0,byteOffset=len(stream),byteLength=a.nbytes,target=34963 if index else 34962))
        typ='SCALAR' if index else 'VEC'+str(a.shape[1])
        stream.extend(a.tobytes())
        d=dict(bufferView=view,count=len(a),componentType=code,type=typ)
        if normalized:d['normalized']=True
        if bounds:d.update(min=a.min(0).tolist(),max=a.max(0).tolist())
        return add('accessors',d)
    verts=faces=0
    materials={}
    for j in group:
        v,tri=layers[j];prims=[]
        assert len(v) and np.isfinite(v).all() and np.isclose(np.linalg.norm(v[:,3:6],axis=1),1,atol=1e-5).all()
        colors=np.full((len(v),4),255,'u1')
        colors[:,:3]=np.rint(np.clip(v[:,6:9],0,1)*255)
        attrs=dict(POSITION=block(xyz(v[:,:3]),bounds=True),NORMAL=block(xyz(v[:,3:6])),COLOR_0=block(colors,normalized=True))
        verts+=len(v);faces+=len(tri)
        for k in np.unique(tri[:,3]):
            if k not in materials:
                materials[k]=add('materials',dict(name=MATS[k],doubleSided=True,
                  pbrMetallicRoughness=dict(metallicFactor=0.,roughnessFactor=.148 if k==10 else .843)))
            f=tri[tri[:,3]==k,:3]
            assert f.min()>=0 and f.max()<len(v)
            ix=block(f.astype('<u4' if len(v)>65534 else '<u2').ravel(),index=True)
            prims.append(dict(attributes=attrs,material=materials[k],indices=ix))
        mesh=add('meshes',dict(name=LAYERS[j],primitives=prims))
        js['scenes'][0]['nodes'].append(add('nodes',dict(mesh=mesh,name=LAYERS[j])))
    stream.extend(b'\0'*(-len(stream)%4))
    js['buffers']=[dict(byteLength=len(stream))]
    payload=json.dumps(js,separators=(',',':'),allow_nan=False).encode()
    payload+=b' '*(-len(payload)%4)
    size=28+len(payload)+len(stream)
    assert size<30000000,(key,size)
    raw=struct.pack('<4sIII4s',b'glTF',2,size,len(payload),b'JSON')+payload+struct.pack('<I4s',len(stream),b'BIN\0')+stream
    target.write_bytes(raw)
    print(key,verts,faces,size)
    return [site,key,verts,faces,size]

if __name__=='__main__':
    import shutil
    (ROOT/'assets').mkdir(exist_ok=True)
    rows=[]
    for k,d in MODELS.items():
        layers=get(k)
        for key,index in d.items():rows.append(model(key,k,index,layers))
        for suffix in ['-leaves']:
            name=k+suffix+'.csv'
            shutil.copyfile(ROOT/'work'/name,ROOT/name)
    shutil.copyfile(ROOT/'work/trees.csv',ROOT/'trees.csv')
    with open(ROOT/'models.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('site file vertices triangles bytes'.split());w.writerows(rows)
