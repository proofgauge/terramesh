import ast,math,heapq,json,hashlib,pathlib
from fractions import Fraction as Q
import numpy as np
from collections import Counter
p=pathlib.Path("terramesh-w4-nonperiodic-ribbons-private-20261225");e=json.loads((p/"evidence.json").read_text());s=json.loads((p/"spec.json").read_text())
sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
for f,k in [("PLAN.md","plan_sha256"),("spec.json","spec_sha256"),("probe.py","probe_sha256")]:assert sha(p/f)==e[k]
refs=ast.literal_eval(next(node.value for node in ast.parse((p/"probe.py").read_text()).body if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name) and node.targets[0].id=="refs"))
for k,(path,hsh) in refs.items():assert sha(p.parent/path)==hsh==e["reference_hashes"][k]
source=json.loads((p.parent/refs["local"][0]).read_text());sp=json.loads((p/"source-spectral-65.json").read_text());relhi=Q.from_float(source["summary"]["relief_m"]["source_min_p10_median_p90_max"][3]);rmshi=Q.from_float(sp["rms_p0_p10_p50_p90_p100"][3])
N=s["N"];d=s["dx"];M=N*N;assert N==65 and M==4225
F=np.load(p/"faces.npy",allow_pickle=False);assert F.shape==(8192,3)
expected=[]
for a in range(M):
 if a//N<N-1 and a%N<N-1:expected.extend([(a,a+1,a+N+1),(a,a+N+1,a+N)])
assert np.array_equal(F,expected)
counts=Counter();dirsum=Counter()
for a,b,c in F:
 for i,j in [(a,b),(b,c),(c,a)]:
  k=tuple(sorted((i,j)));counts[k]+=1;dirsum[k]+=1 if i<j else -1
assert len(counts)==12416 and Counter(counts.values())=={1:256,2:12160}
assert all(dirsum[k]==0 for k,v in counts.items() if v==2) and M-len(counts)+len(F)==1
bd={i for i in range(M) if i//N in (0,N-1) or i%N in (0,N-1)}
adjpl=[[] for _ in range(M)]
for a,b in counts:adjpl[a].append(b);adjpl[b].append(a)
adjd8=[]
for i in range(M):
 y,x=divmod(i,N);adjd8.append([j for yy in range(max(0,y-1),min(N,y+2)) for xx in range(max(0,x-1),min(N,x+2)) if (j:=yy*N+xx)!=i])
def minimax(h,adj):
 dist=np.full(M,np.inf);pq=[]
 for i in bd:dist[i]=h[i];heapq.heappush(pq,(h[i],i))
 while pq:
  v,i=heapq.heappop(pq)
  if v>dist[i]:continue
  for j in adj[i]:
   w=max(v,h[j])
   if w<dist[j]:dist[j]=w;heapq.heappush(pq,(w,j))
 return dist
Qf=lambda x:Q.from_float(float(x))
# Source exact binary nominal centered coordinate design: axes orthogonal on product grid.
u=list(map(Qf,(np.arange(N)-(N-1)/2)*d));assert sum(u)==0
den=N*sum(x*x for x in u)
for precision,dtype in [("f64",np.float64),("f32",np.float32)]:
 h=np.load(p/f"raw-height-{precision}.npy",allow_pickle=False);V=np.load(p/f"raw-vertices-{precision}.npy",allow_pickle=False);xy=np.load(p/f"xy-{precision}.npy",allow_pickle=False);assert V.shape==(M,3) and h.shape==(N,N) and h.dtype==V.dtype==xy.dtype==dtype and np.isfinite(V).all()
 assert h.ravel().tobytes()==V[:,2].tobytes() and xy.tobytes()==V[:,:2].tobytes()
 A=V.reshape(N,N,3);x=A[0,:,0];y=A[:,0,1]
 assert all(np.array_equal(A[j,:,0],x) for j in range(N)) and all(np.array_equal(A[:,j,1],y) for j in range(N))
 assert all(Qf(b)>Qf(a) for a,b in zip(x,x[1:])) and all(Qf(b)>Qf(a) for a,b in zip(y,y[1:]))
 Xq=list(map(Qf,x));Yq=list(map(Qf,y));areas=[(Xq[j+1]-Xq[j])*(Yq[i+1]-Yq[i])/2 for i in range(N-1) for j in range(N-1)]
 assert min(areas)>0 and 2*sum(areas)==(Xq[-1]-Xq[0])*(Yq[-1]-Yq[0])
 print(precision,"positive partition min_area",float(min(areas)),"area",float(2*sum(areas)),"bad broadcast count",int(np.count_nonzero(A[:,:,1]==A[:,0,1])))
 z=h.ravel().astype(float);hq=list(map(Qf,z));lo=min(hq);hi=max(hq);rel=hi-lo
 B=Q(29,10)+2*Qf(np.spacing(dtype(max(abs(z)))))
 assert rel-B>relhi
 # exact residual squared (no matrix numerical solve): P_ortho=(ones, row, col). Norm² = sum h² - dot² / each norm².
 m=sum(hq);dotx=sum(v*u[i%N] for i,v in enumerate(hq));doty=sum(v*u[i//N] for i,v in enumerate(hq))
 rms2=(sum(v*v for v in hq)-m*m/M-(dotx*dotx+doty*doty)/den)/M
 assert rms2>(rmshi+B)**2
 rms=math.sqrt(float(rms2))
 # Use lower bound exact rational sqrt with 80 bits. No Hfinal generated.
 S=1<<80;n=math.isqrt(rms2.numerator*S*S//rms2.denominator);rmlo=Q(n,S);assert rmlo*rmlo<=rms2<Q(n+1,S)**2
 print(precision,"relief",float(rel),"lowering cap",float(B),"relief_min",float(rel-B),"rms",rms,"rms_min",float(rmlo-B),"thresholds",float(relhi),float(rmshi))
 # Independently exact stored minimax and receiver admissibility/path endpoints.
 for k,adj in [("D8",adjd8),("PL_source",adjpl),("PL_world",adjpl)]:
  fill=np.load(p/f"raw-{precision}-{k}-fill.npy",allow_pickle=False);raw=np.load(p/f"raw-{precision}-{k}-raw.npy",allow_pickle=False);cond=np.load(p/f"raw-{precision}-{k}-cond.npy",allow_pickle=False)
  new=minimax(z,adj);assert np.array_equal(new,fill);deltas=fill-z
  for arr,h1,strict in [(raw,z,True),(cond,fill,False)]:
   for i,j in enumerate(arr):
    if i in bd:assert j<0
    if j<0:continue
    assert int(j) in adj[i] and (h1[i]>h1[j] if strict else h1[i]>=h1[j])
   if not strict:
    # Reverse reachability proves no cycle/internal stop without assuming saved flood order.
    children=[[] for _ in range(M)]
    for i,j in enumerate(arr):
     if j>=0:children[j].append(i)
    seen=set(bd);stack=list(bd)
    while stack:
     i=stack.pop()
     for j in children[i]:
      assert j not in seen;seen.add(j);stack.append(j)
    assert len(seen)==M
  q=np.flatnonzero(deltas>0);print(precision,k,"actual fill",[(divmod(int(i),N),float(deltas[i])) for i in q],"raw internal stops",sum(i not in bd and j<0 for i,j in enumerate(raw)))
assert e["Hraw_generated"] and not e["Hfinal_generated"] and not e["repo_changed"] and not e["rendered"]
assert not list(p.glob("*final*.npy")) and not list(p.glob("*lowering*.npy"))
