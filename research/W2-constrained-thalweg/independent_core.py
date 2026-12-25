import json,hashlib,math,time
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict,deque
import numpy as np
start=time.monotonic();p=Path('terramesh-w2-constrained-thalweg-private-20261225')
sha=lambda a:hashlib.sha256(a).hexdigest()
D=json.loads((p/'evidence.json').read_text());C=json.loads((p/'corridor-evidence.json').read_text());W1path=p.parent/'terramesh-w1-thalweg-fixture-private-20261225'/'preflight-evidence.json';W=json.loads(W1path.read_text())
assert sha(W1path.read_bytes())==D['source_w1_sha256'] and sha((p/'corridor-evidence.json').read_bytes())==D['source_corridor_sha256'] and sha((p/'full_w2.py').read_bytes())==D['source_sha256'] and sha((p/'PLAN.md').read_bytes())==D['plan_sha256']
A={}
for k,m in D['files'].items():
 q=p/m['file'];assert sha(q.read_bytes())==m['sha256'];a=np.load(q,allow_pickle=False);assert list(a.shape)==m['shape'] and str(a.dtype)==m['dtype'];A[k]=a
N=65;pitch=F(D['dx_m']);tri=A['faces'];dg=A['diag'];h64=A['height64'];h32=A['height32'];v64=A['vertices64'];v32=A['vertices32']
assert v32.tobytes()==v64.astype(np.float32).tobytes() and h32.tobytes()==h64.astype(np.float32).tobytes()
for V,H in [(v64,h64),(v32,h32)]:
 assert np.array_equal(V[:,2],H.ravel()) and np.isfinite(V).all();x=V[:,0].reshape(N,N);y=V[:,1].reshape(N,N)
 assert np.all(x==x[:1,:]) and np.all(y==y[:,:1]) and np.all(np.diff(x[0])>0) and np.all(np.diff(y[:,0])>0)
for row in W['corridor_field_table']:
 i,j=row['row_col'];assert h64[i,j]==row['height_f64_m'] and h32[i,j]==row['height_f32_m']
parent={tuple(z['donor']):tuple(z['intended']) for z in W['all_receiver_tables']['f64']}
enc=lambda q:q[0]*N+q[1]
pr={enc(a):enc(b) for a,b in parent.items()};assert len(pr)==90
# Each actual face must cover exactly one cell and follow one of the two declared CCW pairs.
cells=defaultdict(list);edges=Counter();bal=Counter();incident=defaultdict(list)
for q,t in enumerate(tri.tolist()):
 assert len(set(t))==3 and all(0<=i<N*N for i in t)
 rr=[divmod(i,N) for i in t];r=min(x[0] for x in rr);c=min(x[1] for x in rr)
 assert all(x[0] in (r,r+1) and x[1] in (c,c+1) for x in rr)
 a,b,c0=rr;assert (b[1]-a[1])*(c0[0]-a[0])-(b[0]-a[0])*(c0[1]-a[1])==1
 cells[r,c].append(frozenset(t))
 for i,j in zip(t,t[1:]+t[:1]):
  e=tuple(sorted((i,j)));edges[e]+=1;bal[e]+=1 if i<j else -1;incident[e].append(q)
assert len(cells)==64**2
fl=[]
pedge={frozenset([i,j]) for i,j in pr.items()}
for (r,c),ts in cells.items():
 a=r*N+c;b=a+1;d=a+N;c0=d+1
 ac=frozenset((a,c0)) in pedge;bd=frozenset((b,d)) in pedge;assert not (ac and bd)
 assert bool(dg[r,c])==(not bd)
 expected=[frozenset((a,b,c0)),frozenset((a,c0,d))] if dg[r,c] else [frozenset((a,b,d)),frozenset((b,c0,d))]
 assert len(ts)==2 and set(ts)==set(expected)
 if not dg[r,c]:fl.append((r,c))
assert sorted(fl)==sorted(map(tuple,D['flipped_cells']))==sorted(map(tuple,C['flipped_cells'])) and len(fl)==24
boundary={i for i in range(N*N) if 0 in divmod(i,N) or N-1 in divmod(i,N)}
B={tuple(sorted((i,j))) for i in boundary for j in boundary if abs(i//N-j//N)+abs(i%N-j%N)==1}
assert len(B)==256 and {e for e,n in edges.items() if n==1}==B and len(edges)==12416 and all(n in (1,2) and (n==1 or bal[e]==0) for e,n in edges.items()) and N*N-len(edges)+len(tri)==1
adj=[set() for _ in range(N*N)]
for i,j in edges:adj[i].add(j);adj[j].add(i)
seen={0};todo=[0]
for i in todo:
 for j in adj[i]-seen:seen.add(j);todo.append(j)
assert len(seen)==N*N
d8=[set() for _ in adj]
for i in range(N*N):
 r,c=divmod(i,N)
 d8[i]={y*N+x for y in range(max(0,r-1),min(N,r+2)) for x in range(max(0,c-1),min(N,c+2)) if y*N+x!=i}
def Q(x):return F(float(x))
def check(V,H,key):
 vv=[tuple(map(Q,row)) for row in V];hh=[v[2] for v in vv]
 # actual rect grid XY strict, sum triangle area exactly rectangle.
 total=F(0);pa=[]
 for t in tri:
  x,y,z=[vv[int(q)] for q in t];a=((y[0]-x[0])*(z[1]-x[1])-(y[1]-x[1])*(z[0]-x[0]))/2;assert a>0;total+=a;pa.append(a)
 assert total==(vv[N-1][0]-vv[0][0])*(vv[-1][1]-vv[0][1])
 # Exact actual XY transverse vector/projection, stronger than nominal grid t in original if f32 uneven.
 gaps=[];deltas=[];t_errors=[]
 for i,j in pr.items():
  assert j in adj[i] and hh[i]>hh[j];e=tuple(sorted((i,j)));faces=incident[e];assert len(faces)==2
  p0,p1=vv[i],vv[j];dx=p1[0]-p0[0];dy=p1[1]-p0[1];den=dx*dx+dy*dy;sign=[]
  for q in faces:
   k=next(int(u) for u in tri[q] if u not in e);v=vv[k];rx=v[0]-p0[0];ry=v[1]-p0[1];t=(rx*dx+ry*dy)/den;assert 0<=t<=1
   cross=dx*ry-dy*rx;sign.append(cross>0);assert cross!=0;delta=v[2]-(p0[2]+t*(p1[2]-p0[2]));assert delta>0;deltas.append(delta)
   rr,cc=divmod(i,N);rj,cj=divmod(j,N);rk,ck=divmod(k,N);tn=F((rk-rr)*(rj-rr)+(ck-cc)*(cj-cc),(rj-rr)**2+(cj-cc)**2);t_errors.append(abs(t-tn))
  assert sign[0]!=sign[1];gaps.append(hh[i]-hh[j])
 # Exact projected overlay volume delta on flipped cells, no elevation alteration.
 change=[];vol=F(0)
 for r,c in fl:
  a=r*N+c;b=a+1;d=a+N;c0=d+1;gap=(hh[b]+hh[d]-hh[a]-hh[c0])/2
  dx=vv[b][0]-vv[a][0];dy=vv[d][1]-vv[a][1];vol+=gap*dx*dy/3;change.append(gap)
 # Reverse nonascending reachability is independent certificate minimax==raw H all vertices.
 for graph,label in [(adj,'PL'),(d8,'D8')]:
  frontier=list(boundary);vis=set(frontier)
  for i in frontier:
   for j in graph[i]-vis:
    if hh[j]>=hh[i]:vis.add(j);frontier.append(j)
  assert len(vis)==N*N,(key,label,len(vis))
 # Exact protected true graph raw receiver (actual XY distance on PL, nominal square on D8).
 pmin=[]
 for i,j in pr.items():
  delta=hh[i]-hh[j];len2=sum((vv[j][k]-vv[i][k])**2 for k in (0,1))
  for k in adj[i]-{j}:
   q=hh[i]-hh[k]
   if q>0:
    oth=sum((vv[k][m]-vv[i][m])**2 for m in (0,1));assert delta*delta*oth>q*q*len2
  for k in d8[i]-{j}:
   q=hh[i]-hh[k]
   if q>0:
    ri,ci=divmod(i,N);rj,cj=divmod(j,N);rk,ck=divmod(k,N);a=(ri-rj)**2+(ci-cj)**2;b=(ri-rk)**2+(ci-ck)**2
    assert delta*delta*b>q*q*a
 print(key,'exact area',str(total),'edges90 sides180 min drop/delta',[float(min(gaps)),float(min(deltas))],'max actual vs nominal t delta',float(max(t_errors)),'PL/D8 reverse all',N*N,'overlay min/max m',[float(min(change)),float(max(change))],'exact overlay volume delta',float(vol),flush=True)
 return pa
pa=check(v64,h64,'f64');pb=check(v32,h32,'f32')
assert np.array_equal(A['PL_fill_diag32'],h32.astype(float)) and np.array_equal(A['D8_fill_diag32'],h32.astype(float))
for k in ['PL','D8']:
 f=A[k+'_raw_receiver32'];cf=A[k+'_cond_receiver32'];assert np.array_equal(f,cf) and all(int(f[i])==j for i,j in pr.items())
 def trace(i):
  out=[i]
  while f[i]>=0:
   i=int(f[i]);assert i not in out;out.append(i)
  return out
 l=trace(enc((60,8)));r=trace(enc((60,56)));s=next(i for i in l if i in r);assert s==enc((30,32)) and l[-1]==r[-1]==enc((0,32))
 u=v32[l[l.index(s)-5],:2].astype(float)-v32[s,:2];w=v32[r[r.index(s)-5],:2].astype(float)-v32[s,:2];ang=math.degrees(math.acos(np.dot(u,w)/np.linalg.norm(u)/np.linalg.norm(w)))
 print(k,'actual saved paths first merge/term/count',divmod(s,N),divmod(l[-1],N),len(l),len(r),'angle',ang,flush=True)
print('all hash/geometry/paths done wall',time.monotonic()-start,flush=True)
