"""Structural and motion checks independent of the exporter. No network access."""
import json
from pathlib import Path
import struct
import sys

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plant import HEIGHT, HERE, LEVELS, generate
from distance import weights


def read(path):
    raw=path.read_bytes()
    magic,ver,size,n,typ=struct.unpack_from('<4sIII4s',raw)
    assert (magic,ver,size,typ)==(b'glTF',2,len(raw),b'JSON')
    assert size<=40_000_000
    doc=json.loads(raw[20:20+n])
    assert struct.unpack_from('<I4s',raw,20+n)==(size-n-28,b'BIN\0')
    def access(index):
        a=doc['accessors'][index]
        view=doc['bufferViews'][a['bufferView']]
        dim=dict(SCALAR=1,VEC3=3,VEC4=4)[a['type']]
        dtype={5121:'u1',5123:'<u2',5125:'<u4',5126:'<f4'}[a['componentType']]
        return np.frombuffer(raw,dtype,count=dim*a['count'],offset=28+n+view['byteOffset']).reshape(-1,dim)
    return doc,access


def verify(species):
    path=HERE/'models'/(species+'.glb')
    d,get=read(path)
    assert d['nodes'][0]['extras']['species']==species
    assert np.allclose(d['nodes'][0]['rotation'],[-2**-.5,0,0,2**-.5])
    if species=='olive':
        assert {'Olive obverse','Olive silver reverse'} <= {m['name'] for m in d['materials']}
    assert 'KHR_materials_diffuse_transmission' in d['extensionsUsed']
    heights=[]
    for m in d['meshes']:
        peak=-np.inf
        for p in m['primitives']:
            attrs=p['attributes']
            coords=get(attrs['POSITION'])
            assert np.isfinite(coords).all() and len(coords)==len(get(attrs['COLOR_0']))
            assert get(p['indices']).max()<len(coords)
            assert np.max(np.abs(np.linalg.norm(get(attrs['NORMAL']),axis=1)-1))<.0001
            peak=max(peak,coords[:,2].max())
            assert len(p['targets'])==6
            for target in p['targets']:
                delta=get(target['POSITION'])
                assert delta.shape==coords.shape and np.isfinite(delta).all()
        heights.append(peak)
    top=max(n['translation'][2]+heights[n['mesh']]*n['scale'][2] for n in d['nodes'][1:])
    assert abs(top-HEIGHT[species])<1e-5
    anim=d['animations'][0]
    samples=np.arange(97)/24
    # Analyse every key, including first/last agreement and expected frequencies.
    expected=np.empty((97,6))
    phase=samples[:,None]*np.array([1,3,9])*np.pi/2
    expected[:,::2]=np.sin(phase)
    expected[:,1::2]=np.cos(phase)
    for channel in anim['channels']:
        sc=anim['samplers'][channel['sampler']]
        assert sc['interpolation']=='LINEAR'
        assert np.allclose(get(sc['input']).ravel(),samples)
        out=get(sc['output']).reshape(97,-1)
        assert np.isfinite(out).all() and np.array_equal(out[0],out[-1])
        kind=channel['target']['path']
        if kind=='weights':
            assert np.max(abs(out-expected))<3e-6
        elif kind=='translation':
            spectrum=np.fft.rfft(out[:-1],axis=0)/96
            assert np.abs(np.delete(spectrum,[0,1,3,9],axis=0)).max()<2e-6
        elif kind=='rotation':
            assert np.max(abs(np.linalg.norm(out,axis=1)-1))<1e-5
            assert np.min(np.sum(out[1:]*out[:-1],axis=1))>.998
        else:
            raise AssertionError(kind)
    counts=[]
    for lod in LEVELS:
        meshes,nodes,k=generate(species,lod=lod)
        counts.append(sum(len(meshes[j][1]) for j,*_ in nodes))
        assert abs(max(meshes[j][0][:,2].max()*scale+origin[2] for j,origin,_,scale,_ in nodes
                       if len(meshes[j][0]))-HEIGHT[species])<1e-5
    assert counts[0]>counts[1]>counts[2]
    print(species,round(float(top),3),path.stat().st_size,*counts,flush=True)


def variation():
    def data(seed,**kwargs):
        return generate('olive',seed=seed,lod='medium',**kwargs)[0][0][0]
    a=data(7)
    assert np.array_equal(a,data(7))
    assert not np.array_equal(a,data(19))
    assert not np.array_equal(a,data(7,age=18))
    assert not np.array_equal(a,data(7,age=1000))
    assert np.array_equal(a[:,:10],data(7,origin=(1,0))[:,:10])
    assert not np.array_equal(a[:,10:],data(7,origin=(1,0))[:,10:])
    assert not np.any(data(7,wind=0)[:,10:])
    assert np.array_equal(generate('fig',season='winter')[0][1][1][:,3],
                          np.zeros(len(generate('fig',season='winter')[0][1][1])))
    x=np.array([weights(px/10) for px in range(8001)])
    assert np.allclose(x.sum(axis=1),1) and x.min()>=0
    assert np.max(abs(np.diff(x,axis=0)))<.0015
    for px in [68,170,310,610]:
        assert max(abs(np.subtract(weights(px+.01),weights(px-.01))))<1e-6


if __name__=='__main__':
    assert {p.stem for p in (HERE/'models').glob('*.glb')}==set(HEIGHT)
    print('species height_m bytes near medium far')
    for name in HEIGHT:
        verify(name)
    variation()
    print('All model and transition checks passed.')
