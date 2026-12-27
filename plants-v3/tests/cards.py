"""Instantiate every prop from its descriptor, check extents against GLB and project the scene."""
import ast
import importlib
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cards import HEIGHT,HERE,bounds,describe,vertices
from models import read


def check(name):
    c=json.loads((HERE/(name+'.part.json')).read_text())
    assert c==describe(name)
    f=ast.parse(c["call"],mode="eval").body
    module=importlib.import_module(Path(c["module"]).stem)
    raw=getattr(module,f.func.id)(*map(ast.literal_eval,f.args),**{k.arg:ast.literal_eval(k.value) for k in f.keywords})
    assert c["kind"]=="prop" and not c.get("stand") and not c.get("seat")
    lo,hi,_=bounds(raw)
    assert abs(hi[2]-HEIGHT[name])<1e-5
    assert np.allclose(hi-lo,c["size_m"],atol=1e-6)
    doc,access=read(HERE/'models'/(name+'.glb'))
    parts,nodes,_=raw
    placed=[node for node in nodes if len(parts[node[0]][1])]
    assert len(placed)==len(doc['nodes'])-1
    seen=set()
    for (mesh,p,angle,size,w),node in zip(placed,doc['nodes'][1:]):
        assert np.allclose(p,node['translation'])
        assert np.allclose([0,0,np.sin(angle/2),np.cos(angle/2)],node['rotation'])
        assert np.allclose(size,node['scale'])
        if mesh in seen:continue
        prim=doc['meshes'][node['mesh']]['primitives'][0]
        v=parts[mesh][0]
        assert np.array_equal(access(prim['attributes']['POSITION']),v[:,:3])
        assert np.array_equal(access(prim['attributes']['NORMAL']),v[:,3:6])
        for i,channel in enumerate(prim['targets']):
            assert np.allclose(access(channel['POSITION']),v[:,10+3*i:13+3*i],atol=1e-7)
        seen.add(mesh)
    # The display contains the plant only. Test every vertex for near-plane
    # obstruction and check that the crown and roots fit in the film gate.
    for view in c["views"]:
        eye=np.array(view['eye'])
        d=np.array(view['look'])-eye
        dist=np.linalg.norm(d)
        d/=dist
        right=np.cross(d,[0,0,1])
        right/=np.linalg.norm(right)
        up=np.cross(right,d)
        edge=0.
        for pts in vertices(raw):
            rel=pts-eye
            z=rel@d
            assert z.min()>.5*dist
            sx=np.abs(rel@right/z)*view["lens"]/18
            sy=np.abs(rel@up/z)*view["lens"]*16/(18*9)
            edge=max(edge,float(sx.max()),float(sy.max()))
        assert edge<1,(name,edge)
        print(name,c['size_m'],'edge',round(edge,4),flush=True)


if __name__=="__main__":
    for name in HEIGHT:check(name)
