"""Measure the one-sided area of individual olive laminas, excluding their veins."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plant import generate

parts,nodes,_=generate('olive')
area=0.0
count=0
for idx,_,_,scale,_ in nodes:
    v,f=parts[idx]
    # Six folded segments have 24 lamina triangles followed by 12 vein triangles.
    leaves=f[f[:,3]==2,:3].reshape(-1,36,3)
    count+=len(leaves)
    a,b,c=v[leaves[:,:24].reshape(-1,3),:3].transpose(1,0,2)
    area+=float(np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()*.5)*scale**2
lai=area/(6.4*6.48)
print(f'{count} leaves, {area:.3f} m², LAI = {lai:.3f}')
assert 1.25<=lai<=2.5
