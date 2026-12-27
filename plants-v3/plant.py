#!/usr/bin/env python3
"""Deterministic, metric, animated glTF 2.0 plants. Run with --help."""
from pathlib import Path
import argparse
import io
import json
import math
import os
import struct
import subprocess
import tempfile

import mmap

HERE = Path(__file__).resolve().parent
HEIGHT = dict(olive=5, fig=4.6, cypress=12, palm=11.5, acacia=5.7, poplar=14,
              tamarisk=3.7, grape=1.6, reed=2.3, thorn=1.2, dry_grass=.4,
              spring_grass=.42, wheat=.96)
LEVELS = ['near', 'medium', 'far']
SEASONS = ['spring', 'summer', 'autumn', 'winter']
SURFACES = ['Bark', 'Leaf', 'Olive obverse', 'Fruit', 'Spray', 'Straw',
            'Petal', 'Clay', 'Stone', 'Olive silver reverse']


def binary(name):
    src = HERE / 'src'
    dest = HERE / '.build' / name
    dest.parent.mkdir(exist_ok=True)
    cpp = src / (name+'.cpp')
    if not dest.exists() or any(f.stat().st_mtime > dest.stat().st_mtime
                                for f in [cpp, *src.glob('*.hpp')]):
        with tempfile.TemporaryDirectory(dir=dest.parent) as d:
            temp = Path(d) / name
            subprocess.run([os.getenv('CXX', 'c++'), '-std=c++17', '-O3',
                            '-ffp-contract=off', '-pthread', str(cpp), '-o', str(temp)], check=True)
            temp.replace(dest)
    return dest


def generate(species, age=300, height=None, season='spring', seed=7, lod='near',
             wind=3, origin=(0, 0), direction=0):
    import numpy as np
    height = height or HEIGHT[species]
    params = [species, age, height, season, seed, LEVELS.index(lod), wind, *origin,
              math.radians(direction)]
    stream = io.BytesIO(subprocess.check_output([binary('export'), *map(str,params)]))
    count, nodes, scale = struct.unpack('<iif',stream.read(12))
    meshes = []
    for _ in range(count):
        nv, nf = struct.unpack('<ii', stream.read(8))
        v = np.frombuffer(stream.read(nv*112),'<f4').reshape(-1,28)
        f = np.frombuffer(stream.read(nf*16),'<i4').reshape(-1,4)
        meshes.append((v,f))
    placements = []
    for _ in range(nodes):
        mesh,x,y,z,yaw,s = struct.unpack('<i5f',stream.read(24))
        w = np.frombuffer(stream.read(72),'<f4').reshape(6,3)
        placements.append((mesh,np.array([x,y,z]),yaw,s,w))
    assert not stream.read()
    return meshes,placements,scale


class GLB:
    def __init__(self, metadata):
        self.bin = bytearray()
        self.doc = dict(asset=dict(version='2.0',generator='Terramesh Plants 3'),
                        scenes=[dict(nodes=[0])],scene=0,accessors=[],bufferViews=[],
                        materials=[],meshes=[],nodes=[dict(name=metadata['species'],
                        rotation=[-math.sqrt(.5),0,0,math.sqrt(.5)],children=[],extras=metadata)])
        self.ext = 'KHR_materials_diffuse_transmission'
        self.materials = {}

    def read(self, fmt):
        n=struct.calcsize('<'+fmt)
        return struct.unpack('<'+fmt,self.stream.read(n))

    def block(self, count, kind='VEC3', component=5126, target=None, bounds=False, data=None):
        width={'VEC3':3, 'VEC4':4, 'SCALAR':1}[kind]
        size=count*width*{5121:1,5123:2,5125:4,5126:4}[component]
        view=dict(buffer=0, byteOffset=len(self.bin), byteLength=size)
        if target:view['target']=target
        obj=dict(bufferView=len(self.doc['bufferViews']),count=count,type=kind,componentType=component)
        if bounds:
            obj['min'],obj['max']=self.read('3f'),self.read('3f')
        if component==5121:obj['normalized']=True
        if data is None:
            offset=self.stream.tell()
            self.bin.extend(memoryview(self.stream)[offset:offset+size])
            self.stream.seek(size,1)
        else:
            assert len(data)==size
            self.bin.extend(data)
        self.bin.extend(bytes(-len(self.bin)%4))
        self.doc['bufferViews'].append(view)
        self.doc['accessors'].append(obj)
        return len(self.doc['accessors'])-1

    def material(self, kind):
        if kind in self.materials:
            return self.materials[kind]
        mat = dict(name=SURFACES[kind],doubleSided=kind not in (2,9),
                   pbrMetallicRoughness=dict(metallicFactor=0,
                       roughnessFactor=.48 if kind==3 else .84 if kind==0 else .67))
        if kind in [1,2,4,5,6,9]:
            self.doc['extensionsUsed']=[self.ext]
            mat['extensions']={self.ext:dict(diffuseTransmissionFactor=.29 if kind!=5 else .15)}
        index = len(self.doc['materials'])
        self.doc['materials'].append(mat)
        self.materials[kind]=index
        return index

    def mesh(self,animate):
        nv,=self.read('i')
        if not nv:return None
        def vec(bounds=False):
            return self.block(nv,target=34962,bounds=bounds)
        pos,n,col=vec(True),vec(),self.block(nv,'VEC4',5121,34962)
        targets=[dict(POSITION=vec(True)) for i in range(6)] if animate else []
        primitives=[]
        for k in range(10):
            count,=self.read('I')
            if not count:continue
            if k==9:n,col=vec(),self.block(nv,'VEC4',5121,34962)
            attrs=dict(POSITION=pos,NORMAL=n,COLOR_0=col)
            idx=self.block(count,'SCALAR',5123 if nv<65535 else 5125,34963)
            prim=dict(attributes=attrs,indices=idx,material=self.material(k))
            if animate:prim['targets']=targets
            primitives.append(prim)
        self.doc['meshes'].append(dict(primitives=primitives))
        return len(self.doc['meshes'])-1

    def assemble(self,stream,animated):
        self.stream=stream
        n,nn,scale=self.read('iif')
        self.doc['nodes'][0]['extras']['designScale']=scale
        indices=[self.mesh(animated) for i in range(n)]
        if animated:
            clock=self.block(97,'SCALAR',data=struct.pack('<97f',*(i/24 for i in range(97))))
            self.doc['accessors'][clock].update(min=[0.],max=[4.])
            anim=dict(name='Wind 4s',samplers=[],channels=[])
            self.doc['animations']=[anim]
            def sampler(index):
                anim['samplers'].append(dict(input=clock,output=index,interpolation='LINEAR'))
                return len(anim['samplers'])-1
            common=sampler(self.block(97*6,'SCALAR'))
            def channel(i,name,index):
                anim['channels'].append(dict(sampler=index,target=dict(node=i,path=name)))
        for _ in range(nn):
            part,x,y,z,yaw,s=self.read('i5f')
            changed=self.read('ii') if animated else (0,0)
            if indices[part] is None:
                stream.seek(97*(12*changed[0]+16*changed[1]),1)
                continue
            i=len(self.doc['nodes'])
            node=dict(mesh=indices[part],translation=[x,y,z],scale=[s]*3,
                      rotation=[0,0,math.sin(yaw/2),math.cos(yaw/2)])
            if animated:
                channel(i,'weights',common)
                if changed[0]:channel(i,'translation',sampler(self.block(97)))
                if changed[1]:channel(i,'rotation',sampler(self.block(97,'VEC4')))
            self.doc['nodes'].append(node)
            self.doc['nodes'][0]['children'].append(i)
        assert self.stream.tell()==len(stream)

    def data(self):
        self.doc['buffers']=[dict(byteLength=len(self.bin))]
        header=json.dumps(self.doc,separators=(',',':'),allow_nan=False).encode()
        header+=b' '*(-len(header)%4)
        return b''.join((struct.pack('<4sII',b'glTF',2,28+len(header)+len(self.bin)),
                         struct.pack('<I4s',len(header),b'JSON'),header,
                         struct.pack('<I4s',len(self.bin),b'BIN\x00'),self.bin))


def export(target,**kwargs):
    arg=[kwargs[k] for k in ('species','age','height','season','seed')]
    arg.extend([LEVELS.index(kwargs['lod']),kwargs['wind'],*kwargs['origin'],math.radians(kwargs['direction'])])
    glb=GLB(dict(**kwargs,metersPerUnit=1))
    with tempfile.TemporaryFile() as buf:
        subprocess.run([binary('pack'),*map(str,arg)],stdout=buf,check=True)
        with mmap.mmap(buf.fileno(),0,access=mmap.ACCESS_READ) as stream:
            glb.assemble(stream,kwargs['wind']>0)
    data=glb.data()
    if len(data)>40_000_000:
        raise ValueError(f'{len(data):,} bytes exceeds 40 MB. Select a lower LOD.')
    Path(target).write_bytes(data)
    print(f"{target}  {len(data)/1e6:.3f} MB  {len(glb.doc['nodes'])-1} nodes")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('species',choices=HEIGHT)
    p.add_argument('--age',type=float,default=300,help='olive phenotype, years (1–1500)')
    p.add_argument('--height',type=float,help='top in metres, ground at zero')
    p.add_argument('--season',choices=SEASONS,default='spring')
    p.add_argument('--seed',type=int,default=7)
    p.add_argument('--lod',choices=LEVELS,default='near')
    p.add_argument('--wind',type=float,default=3,help='m/s, 0 omits animation')
    p.add_argument('--origin',nargs=2,type=float,default=[0,0],metavar=('EAST','NORTH'))
    p.add_argument('--direction',type=float,default=0,help='degrees from east towards north')
    p.add_argument('target',type=Path)
    args=p.parse_intermixed_args()
    if args.height is None:
        args.height=HEIGHT[args.species]
    if not (1<=args.age<=1500 and 0<args.height<=60 and 0<=args.wind<=12
            and 0<=args.seed<2**32 and all(map(math.isfinite, [args.direction,*args.origin]))):
        p.error('Check age [1,1500], height (0,60], wind [0,12], seed uint32 and finite wind coordinates')
    target=args.target
    del args.target
    export(target,**vars(args))

if __name__=='__main__':
    main()
