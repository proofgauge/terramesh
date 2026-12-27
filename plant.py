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

import numpy as np

HERE = Path(__file__).resolve().parent
HEIGHT = dict(olive=5, fig=4.6, cypress=12, palm=11.5, acacia=5.7, poplar=14,
              tamarisk=3.7, grape=1.6, reed=2.3, thorn=1.2, dry_grass=.43,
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
        self.doc = dict(asset=dict(version='2.0',generator='Terramesh Plants 1'),
                        scenes=[dict(nodes=[0])],scene=0,accessors=[],bufferViews=[],
                        materials=[],meshes=[],nodes=[dict(name=metadata['species'],
                        rotation=[-math.sqrt(.5),0,0,math.sqrt(.5)],children=[],extras=metadata)])
        self.ext = 'KHR_materials_diffuse_transmission'
        self.materials = {}

    def accessor(self, a, kind='VEC3', normalized=False, bounds=False, target=None):
        a = np.ascontiguousarray(a)
        view = dict(buffer=0, byteOffset=len(self.bin), byteLength=a.nbytes)
        if target:
            view['target'] = target
        item = dict(bufferView=len(self.doc['bufferViews']),count=len(a),type=kind,
                    componentType={'f':5126,'I':5125,'H':5123,'B':5121}[a.dtype.char])
        if bounds:
            item.update(min=a.min(axis=0).reshape(-1).tolist(),max=a.max(axis=0).reshape(-1).tolist())
        if normalized:
            item.update(normalized=True)
        self.bin.extend(a.tobytes())
        self.bin.extend(bytes(-len(self.bin)%4))
        self.doc['bufferViews'].append(view)
        self.doc['accessors'].append(item)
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

    def mesh(self, v, faces, animate):
        if not len(faces):
            return None
        pos=self.accessor(v[:,:3],bounds=True,target=34962)
        norm=self.accessor(v[:,3:6],target=34962)
        def color(c):
            rgba=np.column_stack((c,np.ones(len(c))))
            return self.accessor(np.rint(np.clip(rgba,0,1)*255).astype('u1'),'VEC4',True,target=34962)
        tint=color(v[:,6:9])
        targets=[]
        if animate:
            for i in range(10,28,3):
                targets.append(dict(POSITION=self.accessor(v[:,i:i+3],bounds=True,target=34962)))
        primitives=[]
        for kind in np.unique(faces[:,3]):
            inds=faces[faces[:,3]==kind,:3]
            for back in ([False,True] if kind==2 else [False]):
                idx=(inds[:,::-1] if back else inds).astype('<u2' if len(v)<65535 else '<u4')
                n=self.accessor(-v[:,3:6],target=34962) if back else norm
                col=color(v[:,6:9]*[1.47,1.25,1.54]+[.155,.18,.192]) if back else tint
                prim=dict(attributes=dict(POSITION=pos,NORMAL=n,COLOR_0=col),
                          indices=self.accessor(idx.ravel(),'SCALAR',target=34963),
                          material=self.material(9 if back else int(kind)))
                if animate:
                    prim.update(targets=targets)
                primitives.append(prim)
        self.doc['meshes'].append(dict(primitives=primitives))
        return len(self.doc['meshes'])-1

    def assemble(self, meshes, placements, wind):
        used={part for part,*_ in placements}
        indices=[self.mesh(v,f,wind>0) if j in used else None for j,(v,f) in enumerate(meshes)]
        meta=self.doc["nodes"][0]["extras"]
        if wind>0:
            t=np.arange(97,dtype='f')/24
            phases=t[:,None]*np.array([1,3,9])*np.pi/2
            weights=np.stack((np.sin(phases),np.cos(phases)),axis=2).reshape(-1,6).astype('f')
            weights[-1]=weights[0]
            clock=self.accessor(t,'SCALAR',bounds=True)
            anim=dict(name='Wind 4s',samplers=[],channels=[])
            self.doc['animations']=[anim]
            def sampler(output):
                anim['samplers'].append(dict(input=clock,output=output,interpolation='LINEAR'))
                return len(anim['samplers'])-1
            common=sampler(self.accessor(weights.ravel(),'SCALAR'))
            def channel(i,name,s):
                anim['channels'].append(dict(sampler=s,target=dict(node=i,path=name)))
        for part,p,yaw,s,w in placements:
            if indices[part] is None:
                continue
            i=len(self.doc['nodes'])
            node=dict(mesh=indices[part],translation=p.tolist(),scale=[s]*3,
                      rotation=[0,0,math.sin(yaw/2),math.cos(yaw/2)])
            if wind>0:
                channel(i,'weights',common)
                if part and np.any(w):
                    tr=(weights@w+p).astype('<f4')
                    channel(i,'translation',sampler(self.accessor(tr)))
                if part and meta['species'] in ('wheat','dry_grass','spring_grass','reed'):
                    angle=math.radians(meta.get('direction',0))
                    axis=np.array([math.cos(angle),math.sin(angle)])
                    ph=-.91*np.dot(p[:2]+meta.get('origin',[0,0]),axis)
                    tilt=wind/3*(.143*np.sin(phases[:,0]+ph)+.046*np.sin(phases[:,1]+2*ph+.7))
                    st,ct=np.sin(tilt/2),np.cos(tilt/2)
                    # Axis perpendicular to wind, followed by the rest azimuth.
                    q=np.column_stack((st*math.sin(yaw/2-angle),st*math.cos(yaw/2-angle),
                                       ct*math.sin(yaw/2),ct*math.cos(yaw/2))).astype('f')
                    q[-1]=q[0]
                    channel(i,'rotation',sampler(self.accessor(q,'VEC4')))
            self.doc['nodes'].append(node)
            self.doc['nodes'][0]['children'].append(i)

    def data(self):
        self.doc['buffers']=[dict(byteLength=len(self.bin))]
        header=json.dumps(self.doc,separators=(',',':'),allow_nan=False).encode()
        header+=b' '*(-len(header)%4)
        return b''.join((struct.pack('<4sII',b'glTF',2,28+len(header)+len(self.bin)),
                         struct.pack('<I4s',len(header),b'JSON'),header,
                         struct.pack('<I4s',len(self.bin),b'BIN\x00'),self.bin))


def export(target,**kwargs):
    meshes,placements,scale=generate(**kwargs)
    glb=GLB(dict(**kwargs,metersPerUnit=1,designScale=scale))
    glb.assemble(meshes,placements,kwargs['wind'])
    data=glb.data()
    if len(data)>40_000_000:
        raise ValueError(f'{len(data):,} bytes exceeds 40 MB. Select a lower LOD.')
    Path(target).write_bytes(data)
    print(f"{target}  {len(data)/1e6:.3f} MB  {len(placements)} nodes  "
          f"{sum(len(meshes[i][1]) for i,*_ in placements):,} triangles before reverse faces")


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
