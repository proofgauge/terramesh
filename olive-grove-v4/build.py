"""Little-endian mesh exchange and static glTF 2.0 export, Z-up to Y-up."""
import struct,subprocess,json,math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'assets'/'grove.glb'
def unpack():
    stream=memoryview(subprocess.check_output([ROOT/'work/grove']))
    at=0
    def read(fmt):
        nonlocal at
        r=struct.unpack_from('<'+fmt,stream,at)
        at+=struct.calcsize('<'+fmt)
        return r
    def array(n,typ):
        nonlocal at
        size=read('i')[0]
        out=np.frombuffer(stream,typ,size*n,at).reshape(-1,n)
        at+=out.nbytes
        return out
    models=[]
    for _ in range(read('i')[0]):
        age,height,lod,k=read('ffii')
        pieces=[(array(10,'<f4'),array(4,'<i4'),array(2,'<i4')) for _ in range(k)]
        nodes=[read('i5f') for i in range(read('i')[0])]
        models.append((age,height,lod,pieces,nodes))
    placed=[read('i4f') for i in range(read('i')[0])]
    assert at==len(stream)
    return models,placed

def y_up(x):
    return x[:,[0,2,1]]*np.array([1,1,-1],dtype='f')

def create():
    models,placed=unpack()
    data=bytearray()
    scene=dict(asset=dict(version='2.0',generator='Olive grove'),scene=0,
          scenes=[dict(nodes=[])],nodes=[],meshes=[],bufferViews=[],materials=[],accessors=[])
    def add(key,v):
        t=scene[key]
        t.append(v)
        return len(t)-1
    def block(arr,kind,index=False,norm=False,bounds=False):
        data.extend(b'\0'*(-len(data)%4))
        view=add('bufferViews',dict(buffer=0,byteOffset=len(data),byteLength=arr.nbytes,
                                    target=34963 if index else 34962))
        data.extend(arr.tobytes())
        code={'f':5126,'B':5121,'H':5123,'I':5125}[arr.dtype.char]
        a=dict(bufferView=view,componentType=code,count=len(arr),type=kind)
        if norm:a['normalized']=True
        if bounds:a.update(min=arr.min(axis=0).tolist(),max=arr.max(axis=0).tolist())
        return add('accessors',a)
    mats={}
    def material(k):
        if k not in mats:
            m=['Wood','Grass','Upper','Fruit','Scale','Litter','Bloom','Soil','Limestone','Silver'][k]
            mats[k]=add('materials',dict(name=m,doubleSided=k not in [2,9],
                pbrMetallicRoughness=dict(metallicFactor=0,roughnessFactor=.51 if k in [2,3] else .91)))
        return mats[k]
    def vertex(c):
        t=np.ones((len(c),4),'u1')*255
        t[:,:3]=np.rint(np.clip(c,0,1)*255)
        return block(t,'VEC4',norm=True)
    def mesh(v,f):
        pos=block(y_up(v[:,:3]),'VEC3',bounds=True)
        normal=block(y_up(v[:,3:6]),'VEC3')
        color=vertex(v[:,6:9])
        record=[]
        for k in np.unique(f[:,3]):
            indices=f[f[:,3]==k,:3].astype('<u2' if len(v)<65535 else '<u4')
            def surface(which,idx,n,c):
                record.append(dict(attributes=dict(POSITION=pos,NORMAL=n,COLOR_0=c),
                      indices=block(idx.ravel(),'SCALAR',True),material=material(which)))
            surface(k,indices,normal,color)
            if k==2:
                reverse=vertex(v[:,6:9]*[1.08,1.13,1.22]+[.223,.245,.229])
                surface(9,indices[:,::-1],block(-y_up(v[:,3:6]),'VEC3'),reverse)
        return add('meshes',dict(primitives=record))
    store={}
    for j,(age,h,lod,parts,nodes) in enumerate(models):
        for i,(v,f,links) in enumerate(parts):
            store[j,i]=mesh(v,f)
    def node(name,x,y,z,a,size=1,**fields):
        d=dict(name=name,translation=[x,z,-y],rotation=[0,math.sin(a*.5),0,math.cos(a*.5)],**fields)
        if size!=1:d['scale']=[size]*3
        return add('nodes',d)
    for id,(j,x,y,z,yaw) in enumerate(placed):
        children=[]
        for h,(i,dx,dy,dz,turn,s) in enumerate(models[j][4]):
            children.append(node('Branch %d'%h if i else 'Structure',dx,dy,dz,turn,s,mesh=store[j,i]))
        name='Olive %02d'%(id+1) if id<12 else 'Yard'
        scene['scenes'][0]['nodes'].append(node(name,x,y,z,yaw,children=children))
    # Finite receiver under the analytic plane used by the still renderer.
    plate=np.array([[x,y,0,0,0,1,.414,.278,.136] for x,y in [(-18,-12),(18,-12),(18,24),(-18,24)]],'f')
    floor=mesh(plate,np.array([[0,1,2,7],[2,3,0,7]]))
    scene['scenes'][0]['nodes'].append(add('nodes',dict(name='Floor',mesh=floor)))
    data.extend(b'\0'*(-len(data)%4))
    scene['buffers']=[dict(byteLength=len(data))]
    j=json.dumps(scene,separators=(',',':'),allow_nan=False).encode()
    j+=b' '*(-len(j)%4)
    b=struct.pack('<4sIII4s',b'glTF',2,28+len(data)+len(j),len(j),b'JSON')+j+struct.pack('<I4s',len(data),b'BIN\0')+data
    assert len(b)<=30000000,len(b)
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_bytes(b)
    print(len(scene['meshes']),len(scene['nodes']),len(b))
if __name__=='__main__':
    create()
