"""Read actual W0 frozen arrays only. Minimax debt bound follows monotone
ground lowering, not a physical event capacity or an art acceptance."""
import sys,json,hashlib,heapq
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent
h0=np.load(sys.argv[1],allow_pickle=False).astype(float)
assert h0.ndim==2 and h0.shape[0]==h0.shape[1] and np.isfinite(h0).all()
N=len(h0);dx=8000/255.
nb=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1))
edge=np.zeros((N,N),bool);edge[[0,-1],:]=True;edge[:,[0,-1]]=True
def flood(z):
 # independently compute minmax spill levels by Dijkstra minimax
 h=z.ravel();e=edge.ravel();D=np.full(N*N,np.inf);D[e]=h[e];q=[(float(h[i]),int(i))for i in np.where(e)[0]];heapq.heapify(q)
 while q:
  level,i=heapq.heappop(q)
  if level!=D[i]:continue
  y,x=divmod(i,N)
  for dy,dd in nb:
   X=x+dd;Y=y+dy
   if 0<=X<N and 0<=Y<N:
    j=Y*N+X;v=max(level,h[j])
    if v<D[j]:D[j]=v;heapq.heappush(q,(float(v),j))
 assert np.all(D>=h)
 return D.reshape(z.shape)
f0=flood(h0);w=np.ones(N);w[[0,-1]]=.5;area=w[:,None]*w[None,:]*dx*dx
out={'base_sha256':hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest(),'shape':list(h0.shape),'base_fill_max_m':float((f0-h0).max()),'base_fill_mean_m':float((f0-h0).mean()),'base_fill_cells':int(np.count_nonzero(f0>h0))}
if len(sys.argv)>2:
 h=np.load(sys.argv[2],allow_pickle=False).astype(float);assert h.shape==h0.shape and np.isfinite(h).all()
 d=h0-h;assert d.min()>=-1e-12
 f=flood(h);out.update(candidate_sha256=hashlib.sha256(Path(sys.argv[2]).read_bytes()).hexdigest(),max_lowering_m=float(d.max()),lowering_mean_m=float(np.sum(d*area)/area.sum()),support_fraction=float(np.mean(d>0)),candidate_fill_max_m=float((f-h).max()),candidate_fill_mean_m=float((f-h).mean()),candidate_fill_cells=int(np.count_nonzero(f>h)),monotone_spill_max_delta_m=float((f-f0).max()),max_bound_violation_m=float(((f-h)-(f0-h0+d)).max()),unchanged_surface_fill_increase_max_m=float(((f-h)-(f0-h0))[d==0].max()) if np.any(d==0) else None)
 assert out['monotone_spill_max_delta_m']<=1e-12 and out['max_bound_violation_m']<=1e-12
(p/'evidence.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
