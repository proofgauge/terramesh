import pathlib,json,hashlib,math,heapq,ast
import numpy as np
from fractions import Fraction as Q
from collections import Counter
p=pathlib.Path("terramesh-w5-positive-poisson-private-20261225"); root=p.parent;e=json.loads((p/"evidence.json").read_text());s=json.loads((p/"spec.json").read_text());tr=json.loads((p/"training-source.json").read_text());draw=json.loads((p/"frozen-draw-table.json").read_text())
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
for f,k in [("PLAN.md","plan_sha256"),("spec.json","spec_sha256"),("probe.py","probe_sha256"),("poisson_operator.py","operator_sha256"),("selftest-evidence.json","synthetic_setup_sha256"),("training-source.json","training_source_sha256"),("frozen-draw-table.json","draw_table_sha256"),("../terramesh-w4-nonperiodic-ribbons-private-20261225/probe.py","w4_gate_source_sha256")]:assert sha(p/f)==e[k]
refs=ast.literal_eval(next(n.value for n in ast.parse((p/"probe.py").read_text()).body if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id=="refs"))
for k,(f,h) in refs.items():assert sha(root/f)==e["reference_hashes"][k]==h
source=json.loads((root/refs["spectrum"][0]).read_text());rms=[x["rms"] for x in source["window_statistics"] if x["region"]=="central"];plane=[x["plane_span_m"] for x in tr["window_only_scalar_stats"] if x["region"]=="central"];assert len(rms)==len(plane)==9 and float(np.median(rms))==s["training_rms_m"] and float(np.median(plane))==s["training_plane_span_m"]
N=s["N"];dx=s["dx"];L=(N-1)*dx;M=N*N;assert N==65
# Scalar exact draw-table verification, no forcing field generation.
mask=(1<<64)-1
def rand(i):
 k=(s["seed"]+i*0x9e3779b97f4a7c15)&mask;k=((k^(k>>30))*0xbf58476d1ce4e5b9)&mask;k=((k^(k>>27))*0x94d049bb133111eb)&mask;k^=k>>31
 return (k>>11)/2**53
i=0;idx=0
for name,nr,nc,maj,minor,amp in s["groups"]:
 for rr in range(nr):
  for cc in range(nc):
   u=[rand(j) for j in range(i+1,i+7)];i+=6;rec=draw["clusters"][idx];idx+=1;f=lambda v,q:q[0]+v*(q[1]-q[0])
   assert rec==dict(group=name,row=rr,col=cc,center_xy_m=[L*(cc+.2+.6*u[0])/nc,L*(rr+.2+.6*u[1])/nr],major_m=L*f(u[2],maj),minor_m=L*f(u[3],minor),theta_rad=math.pi*u[4],amplitude=f(u[5],amp),sign=(-1)**(rr*nc+cc) if name=="D" else 1)
expected=[]
for a,b in s["micro_rows"]:
 for c,d in s["micro_cols"]:
  expected.append([a+math.floor(rand(i+1)*(b-a+1)),c+math.floor(rand(i+2)*(d-c+1)),s["micro_amp_m"][len(expected)]]);i+=2
assert i==draw["draw_count"]==126 and expected==draw["micro"]
load=lambda n:np.load(p/n,allow_pickle=False)
F=load("faces.npy");xy=load("xy-f64.npy");assert xy.shape==(M,2) and F.shape==(8192,3)
expected=[]
for a in range(M):
 if a//N<N-1 and a%N<N-1:expected.extend([(a,a+1,a+N+1),(a,a+N+1,a+N)])
assert np.array_equal(F,expected);E=Counter(tuple(sorted((int(a),int(b)))) for f in F for a,b in zip(f,np.roll(f,-1)));assert len(E)==12416 and Counter(E.values())=={1:256,2:12160}
bd={i for i in range(M) if i//N in (0,N-1) or i%N in (0,N-1)};inside=np.array(sorted(set(range(M))-bd))
q=load("q_per_m.npy");D=load("D_face_dimensionless.npy");assert q.shape==(M,) and D.shape==(len(F),) and min(q)>0 and .4<=min(D)<=max(D)<=2.5
HB=load("unit-HB.npy");U=load("unit-U.npy");B=load("boundary-B.npy");ib=np.array(sorted(bd))
assert np.array_equal(HB[ib],B[ib]) and np.all(U[ib]==0) and np.min(HB)>=min(B[ib])-1e-9 and max(HB)<=max(B[ib])+1e-9 and min(U)>=0
ang=math.radians(s["theta_deg"]);gg=s["training_plane_span_m"]/(L*(math.cos(ang)+math.sin(ang)));assert np.array_equal(B,gg*(xy[:,0]*math.cos(ang)+xy[:,1]*math.sin(ang)))
# Apply independent projected triangle cotangent operator to saved states, no solves.
S=xy[F];triA=np.cross(np.pad(S[:,1]-S[:,0],((0,0),(0,1))),np.pad(S[:,2]-S[:,0],((0,0),(0,1))))[:,2]/2
weight=np.bincount(F.ravel(),weights=np.repeat(triA/3,3),minlength=M);assert (weight>0).all()
W={k:0. for k in E}
for j in range(3):
 a=(j+1)%3;b=(j+2)%3
 c=np.sum((S[:,a]-S[:,j])*(S[:,b]-S[:,j]),axis=1)/(4*triA)*D
 for i,k,w in zip(F[:,a],F[:,b],c):W[tuple(sorted((i,k)))]+=float(w)
assert sum(v>0 for v in W.values())==8320 and sum(v==0 for v in W.values())==4096
P=np.array([k for k,v in W.items() if v>0]);w=np.array([v for v in W.values() if v>0]);assert np.all(np.abs(P[:,0]//N-P[:,1]//N)+np.abs(P[:,0]%N-P[:,1]%N)==1)
def lap(h):
 z=w*(h[P[:,0]]-h[P[:,1]]);return (np.bincount(P[:,0],z,minlength=M)-np.bincount(P[:,1],z,minlength=M))[inside]
rB=lap(HB);rU=lap(U)-q[inside]*weight[inside];assert max(abs(rB))<=1e-9 and max(abs(rU)/np.maximum(1,q[inside]*weight[inside]))<=1e-9 and max(abs(rU)/(q[inside]*weight[inside]))<=1e-7
print("source median",np.median(rms),np.median(plane),"draw count",i,"unit max residual",max(abs(rB)),max(abs(rU)),"U rel",max(abs(rU)/(q[inside]*weight[inside])))
R=np.column_stack([np.ones(M),xy-xy.mean(0)]);# Independent QR-free orthogonal basis centered x/y; sums nearly zero.
u0=xy[:,0]-xy[:,0].mean();v0=xy[:,1]-xy[:,1].mean();assert abs(u0@v0)<1e-5
def project(a):return a-a.mean()-u0*(u0@a)/(u0@u0)-v0*(v0@a)/(v0@v0)
hb=project(HB);uu=project(U);a=uu@uu/M;b=2*hb@uu/M;c=hb@hb/M-s["training_rms_m"]**2;disc=b*b-4*a*c
roots=sorted([(-b-math.sqrt(disc))/(2*a),(-b+math.sqrt(disc))/(2*a)]);sc=e["scale_roots"];s0=min(x for x in roots if x>0);assert abs(s0-sc["selected_positive_root"])<1e-12 and np.allclose(roots,sc["roots"],rtol=1e-12,atol=1e-12)
for k,v in [("a",a),("b",b),("c",c),("discriminant",disc)]:assert math.isclose(v,sc[k],abs_tol=1e-10,rel_tol=1e-12)
assert abs(np.linalg.norm(hb+s0*uu)/math.sqrt(M)-s["training_rms_m"])<1e-8
sv=sc["selected_positive_root"];bound=float(max(B[ib])-min(B[ib])+sv*max(U));ulp=2*float(np.spacing(np.float32(max(abs(min(B[ib])),abs(max(B[ib])+sv*max(U))))));assert math.isclose(bound+ulp,e["relief_feasibility"]["total_upper_m"],rel_tol=1e-12) and bound+ulp<s["source_relief_cap_m"]
raw=load("raw-height-f64.npy").ravel();fin=load("final-height-f64.npy").ravel();dd=load("micro_lowering-f64.npy").ravel();assert np.array_equal(raw,HB+sv*U) and np.array_equal(fin,raw-dd) and np.count_nonzero(dd)>0 and dd.max()<=.9+1e-15
print("roots",roots,"raw residual",max(abs(lap(raw)-sv*q[inside]*weight[inside])),"relief bound",bound+ulp, "actual relief",np.ptp(raw),"micro",np.count_nonzero(dd),dd.max())
# Actual graph readback; independent multi-source minimax relaxation and area accounting.
adjpl=[[] for _ in range(M)]
for i,j in E:adjpl[i].append(j);adjpl[j].append(i)
adjd8=[]
for i in range(M):
 r,c=divmod(i,N);adjd8.append([j for rr in range(max(0,r-1),min(N,r+2)) for cc in range(max(0,c-1),min(N,c+2)) if (j:=rr*N+cc)!=i])
def minimax(h,adj):
 dist=np.full(M,np.inf);pq=[]
 for i in bd:dist[i]=h[i];heapq.heappush(pq,(h[i],i))
 while pq:
  z,i=heapq.heappop(pq)
  if z>dist[i]:continue
  for j in adj[i]:
   q=max(z,h[j])
   if q<dist[j]:dist[j]=q;heapq.heappush(pq,(q,j))
 return dist
w0=np.ones(N);w0[[0,-1]]=.5;wd8=(w0[:,None]*w0[None,:]).ravel()*dx*dx
for precision,dtype in [("f64",np.float64),("f32",np.float32)]:
 xy1=load(f"xy-{precision}.npy");grid=xy1.reshape(N,N,2)
 assert np.array_equal(grid[:,:,0],np.broadcast_to(grid[0,:,0],(N,N))) and np.array_equal(grid[:,:,1],np.broadcast_to(grid[:,0,1][:,None],(N,N))) and np.all(np.diff(grid[0,:,0])>0) and np.all(np.diff(grid[:,0,1])>0)
 tr=xy1.astype(float)[F];ta=.5*np.cross(np.pad(tr[:,1]-tr[:,0],((0,0),(0,1))),np.pad(tr[:,2]-tr[:,0],((0,0),(0,1))))[:,2];assert min(ta)>0
 wpl=np.bincount(F.ravel(),weights=np.repeat(ta/3,3),minlength=M)
 hs={}
 for stage in ["raw","final"]:
  h=load(f"{stage}-height-{precision}.npy");V=load(f"{stage}-vertices-{precision}.npy");assert V[:,:2].tobytes()==xy1.tobytes() and V[:,2].tobytes()==h.ravel().tobytes()
  h=h.astype(float);hs[stage]=h.ravel();hf=h.ravel()
  if stage=="raw":assert (lap(hf)>0).all()
  for k,adj,w_ in [("D8",adjd8,wd8),("PL_source",adjpl,weight),("PL_world",adjpl,wpl)]:
   fill=load(f"{stage}-{precision}-{k}-fill.npy");rawr=load(f"{stage}-{precision}-{k}-raw.npy");cond=load(f"{stage}-{precision}-{k}-cond.npy")
   assert np.array_equal(minimax(hf,adj),fill)
   assert np.count_nonzero(fill-hf)==0
   for arr,hh,strict in [(rawr,hf,True),(cond,fill,False)]:
    children=[[] for _ in range(M)]
    for i,j in enumerate(arr):
     assert (i in bd and j<0) or (i not in bd and j>=0)
     if j>=0:
      assert int(j) in adj[i] and (hh[i]>hh[j] if strict else hh[i]>=hh[j]);children[j].append(i)
    seen=set(bd);queue=list(bd)
    for i in queue:
     for j in children[i]:assert j not in seen;seen.add(j);queue.append(j)
    assert len(seen)==M
    ac=w_.copy()
    for i in reversed(queue):
     j=arr[i]
     if j>=0:ac[j]+=ac[i]
    assert abs(ac[list(bd)].sum()-w_.sum())<=1e-7
   active=(cond>=0)&(ac>=250000);assert np.count_nonzero(active)==0
   print(precision,stage,k,"max routed source area",float(np.max(ac[cond>=0])),"density/branches 0")
  if stage=="final":
   g=np.gradient(h,dx,edge_order=2);sl=np.degrees(np.arctan(np.hypot(*g)));lap0=np.gradient(g[0],dx,axis=0,edge_order=2)+np.gradient(g[1],dx,axis=1,edge_order=2)
   surf=e["metrics"]["final"][precision]["surface"];assert np.allclose(np.quantile(sl,[.1,.5,.9,.99,1]),surf["slope_deg_p10_p50_p90_p99_max"],rtol=0,atol=1e-12)
   assert np.allclose(np.quantile(lap0,[.1,.5,.9]),surf["laplacian_per_m_p10_p50_p90"],rtol=0,atol=1e-12)
   print(precision,"final slope med/p90",np.quantile(sl,[.5,.9]),"lap p10/p90",np.quantile(lap0,[.1,.9]),"negative lap fraction",float(np.mean(lap0<0)))
 assert np.array_equal(hs["raw"]-hs["final"],load(f"actual-lowering-{precision}.npy"))
print("raw positive all/final material HOLD",e["raw_geometry_storage_operator_pass"],e["final_all_source_gates_pass"],[(k,len(v),sum(not x["pass_gate"] for x in v)) for k,v in e["gate_tables"]["final"].items()])
assert e["Hraw_generated"] and e["Hfinal_generated"] and not e["rendered"] and not e["repo_changed"] and not e["final_all_source_gates_pass"]
