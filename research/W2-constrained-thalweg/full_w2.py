"""Approved single W2 65² height evaluation + constrained PL diagnostics, no render."""
from pathlib import Path
from fractions import Fraction
import importlib.util, json, hashlib, math, time, heapq, resource
from collections import deque
import numpy as np
START=time.monotonic();OUT=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
C=json.loads((OUT/'corridor-evidence.json').read_text());assert C['pass'] and C['full_generated'] is False and C['boundary_trunk_edge_two_faces']
SRC=OUT.parent/'terramesh-w1-thalweg-fixture-private-20261225'/'preflight-evidence.json';assert sha(SRC.read_bytes())==C['source_w1_sha256'];W1=json.loads(SRC.read_text())
MET=OUT.parent/'terramesh-judea-dem-reference-private-20261225'/'metrics.py';assert sha(MET.read_bytes())=='07e816c52b593082272401b9332788ea0c7bfdc3c321871cf182a07e4543fb55'
spec=importlib.util.spec_from_file_location('metrics_readonly',MET);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
N=65;D=W1['dx_m'];J=(30,32);R=30;assert W1['grade']==.042
parent={tuple(z['donor']):tuple(z['intended']) for z in W1['all_receiver_tables']['f64']};bed={tuple(z['row_col']):z['intended_bed_m'] for z in W1['corridor_field_table'] if z['protected']};segments=[(p,q) for q,p in parent.items()];assert len(bed)==91 and len(segments)==90
# Exactly W1 formula, vectorization, segment order and heights. No trial variants.
points=[(i,j) for i in range(N) for j in range(N)];Q=np.asarray(points,dtype=np.float64)*D
AA=np.asarray([p for p,q in segments],dtype=np.float64)*D;BB=np.asarray([q for p,q in segments],dtype=np.float64)*D;E=BB-AA
hA=np.array([bed[p] for p,q in segments]);hB=np.array([bed[q] for p,q in segments]);L2=np.einsum('ij,ij->i',E,E)
V=Q[:,None,:]-AA[None,:,:];t=np.clip(np.einsum('nki,ki->nk',V,E)/L2[None,:],0.,1.)
dist=np.linalg.norm(V-t[:,:,None]*E[None,:,:],axis=2)
P=1.4*(-np.expm1(-((dist/25.)**2)))+.14*(np.sqrt(dist*dist+35.**2)-35.)
Z=hA[None,:]+(hB-hA)[None,:]*t+P
winner=np.argmin(Z,axis=1);h64=Z[np.arange(len(points)),winner].reshape(N,N);h32=h64.astype(np.float32);assert np.isfinite(h64).all() and np.isfinite(h32).all()
del V,t,dist,P,Z
mismatches=[]
for row in W1['corridor_field_table']:
 q=tuple(row['row_col']);z0=float(h64[q]);z1=float(h32[q]);
 if z0!=row['height_f64_m'] or z1!=row['height_f32_m']:mismatches.append({'row_col':q,'actual':[z0,z1],'expected':[row['height_f64_m'],row['height_f32_m']]})
base={'source_w1_sha256':sha(SRC.read_bytes()),'source_corridor_sha256':sha((OUT/'corridor-evidence.json').read_bytes()),'source_sha256':sha(Path(__file__).read_bytes()),'plan_sha256':sha((OUT/'PLAN.md').read_bytes()),'grid':[N,N],'dx_m':D,'field_evaluations':1,'full_generated':True,'corridor_bit_exact':not mismatches,'mismatches':mismatches,'rendered':False,'branch_changed':False,'source_terrain_loaded':False}

def save(name,a):
 p=OUT/(name+'.npy');assert not p.exists();np.save(p,a,allow_pickle=False);return {'file':p.name,'sha256':sha(p.read_bytes()),'shape':list(a.shape),'dtype':str(a.dtype)}
files={'height64':save('height-f64',h64),'height32':save('height-f32',h32)}
if mismatches:
 base.update({'status':'HOLD_FULL_CORRIDOR_MISMATCH_NO_REPAIR','files':files,'wall_s':time.monotonic()-START});(OUT/'evidence.json').write_text(json.dumps(base,indent=2));print(base);raise SystemExit(0)
# One fixed cell diagonal rule; W1 counterfactual only topology at same samples.
idx=np.arange(N*N).reshape(N,N);a=idx[:-1,:-1];b=idx[:-1,1:];c=idx[1:,1:];d=idx[1:,:-1];oldF=np.stack((np.stack((a,b,c),axis=-1),np.stack((a,c,d),axis=-1)),axis=2).astype(np.int64)
F=oldF.copy();diag=np.ones((N-1,N-1),bool);prot={frozenset((p,q)) for q,p in parent.items()}
for i in range(N-1):
 for j in range(N-1):
  ac=frozenset(((i,j),(i+1,j+1))) in prot;bd=frozenset(((i,j+1),(i+1,j))) in prot;assert not(ac and bd)
  if bd:diag[i,j]=False;F[i,j]=[(a[i,j],b[i,j],d[i,j]),(b[i,j],c[i,j],d[i,j])]
assert set(map(tuple,np.argwhere(~diag)))==set(map(tuple,C['flipped_cells'])) and np.count_nonzero(~diag)==24 and np.array_equal(F[diag],oldF[diag]);F=F.reshape(-1,3);oldF=oldF.reshape(-1,3)
# Coordinates x,y as actual stored arrays. No quantized shape re-edit.
x,y=np.meshgrid(np.arange(N)*D,np.arange(N)*D);v64=np.column_stack((x.ravel(),y.ravel(),h64.ravel()));v32=v64.astype(np.float32);assert np.array_equal(v32[:,2].reshape(N,N),h32)
files.update({'diag':save('diag-ac-flag',diag),'faces':save('faces',F),'vertices64':save('vertices-f64',v64),'vertices32':save('vertices-f32',v32)})

edges=np.concatenate([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]);un,inv,ct=np.unique(np.sort(edges,axis=1),axis=0,return_inverse=True,return_counts=True);bal=np.bincount(inv,weights=np.where(edges[:,0]<edges[:,1],1.,-1.));boundary=m.boundary(N).ravel();assert len(F)==8192 and len(un)==12416 and len(v64)-len(un)+len(F)==1 and set(ct.tolist())=={1,2} and np.count_nonzero(ct==1)==256 and not np.any(bal[ct==2]);assert np.all(boundary[un[ct==1]])
expected_boundary={tuple(sorted((i,i+1))) for i in list(range(N-1))+list(range(N*(N-1),N*N-1))}|{tuple(sorted((i,i+N))) for i in list(range(0,N*(N-1),N))+list(range(N-1,N*(N-1),N))};assert set(map(tuple,un[ct==1]))==expected_boundary
adj=[[] for _ in range(N*N)]
for i,j in un.tolist():adj[i].append(j);adj[j].append(i)
for z in adj:z.sort()
seen={0};q=deque([0]);
while q:
 u=q.popleft()
 for k in adj[u]:
  if k not in seen:seen.add(k);q.append(k)
assert len(seen)==N*N
lin=lambda q:q[0]*N+q[1]
assert all(lin(p) in adj[lin(q)] for q,p in parent.items())

# Actual face statistics; compare both diagonals at identical XY vertices.
def facegeom(v,f):
 tri=v[f].astype(np.float64);cross=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]);len0=np.linalg.norm(cross,axis=1);assert np.all(cross[:,2]>0) and np.all(len0>0)
 return .5*cross[:,2],.5*len0,cross/len0[:,None],np.degrees(np.arctan2(np.linalg.norm(cross[:,:2],axis=1),cross[:,2])),cross

def normals(v,f,cr):
 z=np.zeros((len(v),3),np.float64)
 for j in range(3):np.add.at(z,f[:,j],cr)
 z/=np.linalg.norm(z,axis=1)[:,None];return z

def surf_compare(v):
 pa,A,no,sl,cr=facegeom(v,oldF);p1,B,nn,sn,cr1=facegeom(v,F);xy=v[:,:2].astype(np.float64).reshape(N,N,2);bx=xy[0,:,0];by=xy[:,0,1];assert np.all(np.diff(bx)>0) and np.all(np.diff(by)>0)
 rect=(bx[-1]-bx[0])*(by[-1]-by[0]);assert abs(pa.sum()-rect)<1e-7*rect and abs(p1.sum()-rect)<1e-7*rect
 # Cell overlap overlay: zero diff on square boundary, max at shared midpoint.
 oo=normals(v,oldF,cr);on=normals(v,F,cr1);ad=np.clip(np.einsum('ij,ij->i',oo,on),-1,1)
 diff=[];angles=[];areas=[];vol=0.;sq=0.;z=v[:,2].astype(np.float64).reshape(N,N)
 for i,j in np.argwhere(~diag):
  de=(z[i,j+1]+z[i+1,j]-z[i,j]-z[i+1,j+1])/2.;cellarea=(bx[j+1]-bx[j])*(by[i+1]-by[i]);k=2*(i*(N-1)+j)
  diff.append(float(de));areas.append(cellarea);vol+=cellarea*de/3.;sq+=cellarea*de*de/6.
  angles.extend(float(np.degrees(np.arccos(np.clip(np.dot(no[k+u],nn[k+w]),-1,1)))) for u,w in [(0,0),(0,1),(1,1),(1,0)])
 return {'positive_projected_areas':True,'min_projected_triangle_area_m2':float(p1.min()),'total_plan_area_m2':float(p1.sum()),'total_3d_area_m2_old_new':[float(A.sum()),float(B.sum())],'min_3d_triangle_area_m2_old_new':[float(A.min()),float(B.min())],'face_slope_deg_old_p50_p90_max':np.quantile(sl,[.5,.9,1.]).tolist(),'face_slope_deg_new_p50_p90_max':np.quantile(sn,[.5,.9,1.]).tolist(),'flipped_cell_center_difference_range_m':[min(diff),max(diff)],'pointwise_lowered_only_in_flipped_cells':bool(max(diff)<=0),'max_PL_vertical_change_m':max(abs(z) for z in diff),'flipped_plan_area_m2':float(sum(areas)),'flipped_area_fraction':float(sum(areas)/rect),'signed_interpolation_volume_difference_m3':float(vol),'PL_height_difference_area_rms_m':float(math.sqrt(sq/rect)),'max_overlay_face_normal_angle_deg':max(angles),'smooth_vertex_normal_max_angle_deg':float(np.max(np.degrees(np.arccos(ad)))),'smooth_vertex_normal_changed_count_gt1e-8':int(np.count_nonzero(np.linalg.norm(oo-on,axis=1)>1e-8)),'all_other_cell_faces_exact':True,'height_vertices_same':True,'ridge_in_flipped_cells_not_claimed_unchanged':True},p1

def edgeflood(h):
 a=h.copy();filled=a.copy();vis=boundary.copy();parents=np.full(len(h),-1,np.int64);heap=[(float(a[i]),int(i)) for i in np.flatnonzero(vis)];heapq.heapify(heap);order=[]
 while heap:
  z,i=heapq.heappop(heap);order.append(i)
  for j in adj[i]:
   if not vis[j]:vis[j]=True;parents[j]=i;filled[j]=max(z,float(a[j]));heapq.heappush(heap,(float(filled[j]),j))
 assert vis.all() and len(order)==len(a) and np.all(filled>=a)
 return filled,parents,np.asarray(order,np.int64)

def edgeroute(h,v):
 f=np.full(len(h),-1,np.int64);xy=v[:,:2].astype(np.float64)
 for i in range(len(h)):
  if boundary[i]:continue
  best=0.
  for j in adj[i]:
   s=(float(h[i])-float(h[j]))/float(np.linalg.norm(xy[i]-xy[j]))
   if s>best:best=s;f[i]=j
 return f

def lump(pa):
 w=np.zeros(N*N,np.float64)
 for k in range(3):np.add.at(w,F[:,k],pa/3.)
 assert abs(w.sum()-pa.sum())/pa.sum()<1e-12;return w

def accum_metrics(f,order,w,xy):
 q=np.where(f>=0)[0];pos=np.empty(len(f),np.int64);pos[order]=np.arange(len(f));assert np.all(pos[f[q]]<pos[q]);a=w.copy();term=np.full(len(f),-1,np.int64)
 for i in order:term[i]=i if f[i]<0 else term[f[i]]
 for i in order[::-1]:
  if f[i]>=0:a[f[i]]+=a[i]
 assert abs(a[f<0].sum()-w.sum())/w.sum()<1e-11
 deg=np.bincount(f[q],minlength=len(f));out={'outlet_area_fraction':float(w[boundary[term]].sum()/w.sum()),'interior_stops':int(np.count_nonzero((f<0)&~boundary)),'area_m2':float(w.sum()),'branch_cells':int(np.count_nonzero(deg>=2)),'max_accumulation_m2':float(a.max()),'thresholds':{}}
 length=np.linalg.norm(xy[q]-xy[f[q]],axis=1)
 for t in (250000.,1000000.,4000000.):
  z=q[a[q]>=t];g=np.bincount(f[z], minlength=len(f));length_km=float(np.sum(length[a[q]>=t])/1000);out['thresholds'][str(int(t))]={'length_km':length_km,'density_km_per_km2':length_km/(w.sum()/1e6),'confluence_cells':int(np.count_nonzero(g>=2)),'source_nodes':int(np.count_nonzero((a>=t)&(g==0)))}
 return out,a,term

def graph_and_profiles(f,a,v):
 xy=v[:,:2].astype(np.float64);h=v[:,2].astype(np.float64);bx=xy[:N,0];by=xy[::N,1]
 ids=np.where((a>=250000)&(f>=0))[0];g=np.bincount(f[ids],minlength=N*N);pre={}
 for i in ids:pre.setdefault(int(f[i]),[]).append(int(i))
 seg=[];angs=[];junc=[];profile_heights=[];width=[];orient=[]
 for i in ids:
  if g[i]==1:continue
  path=[int(i)];j=int(f[i])
  while True:
   path.append(j)
   if g[j]!=1 or f[j]<0:break
   j=int(f[j]);assert len(path)<=N*N
  if len(path)>=6:
   xx=xy[path];length=np.linalg.norm(np.diff(xx,axis=0),axis=1).sum();vv=xx[-1]-xx[0];chord=np.linalg.norm(vv)
   if chord>0:seg.append([length,chord,length/chord]);orient.append(math.degrees(math.atan2(vv[1],vv[0]))%180)
 for j in np.flatnonzero(g>=2):
  incoming=[]
  for i in pre[int(j)]:
   steps=1;k=i
   while steps<5 and g[k]==1:k=pre[k][0];steps+=1
   if steps==5:incoming.append(xy[k]-xy[j])
  if len(incoming)<2:continue
  k=int(j);steps=0
  while steps<5 and f[k]>=0:
   k=int(f[k]);steps+=1
   if g[k]>1 and steps<5:break
  if steps<5 or np.linalg.norm(xy[k]-xy[j])==0:continue
  for i in range(len(incoming)):
   for k in range(i+1,len(incoming)):
    u,w=incoming[i],incoming[k];ang=float(np.degrees(np.arccos(np.clip(np.dot(u,w)/(np.linalg.norm(u)*np.linalg.norm(w)),-1,1))));angs.append(ang);junc.append({'row':int(j//N),'col':int(j%N),'angle_deg':ang})
 def sample(p):
  x0=p[:,0];y0=p[:,1];j=np.clip(np.searchsorted(bx,x0,side='right')-1,0,N-2);i=np.clip(np.searchsorted(by,y0,side='right')-1,0,N-2);u=(x0-bx[j])/(bx[j+1]-bx[j]);w=(y0-by[i])/(by[i+1]-by[i]);z0=h[i*N+j];z1=h[i*N+j+1];z2=h[(i+1)*N+j+1];z3=h[(i+1)*N+j]
  old=np.where(w<=u,z0+(z1-z0)*u+(z2-z1)*w,z0+(z2-z3)*u+(z3-z0)*w)
  flip=np.where(u+w<=1,z0+(z1-z0)*u+(z3-z0)*w,z2+(z3-z2)*(1-u)+(z1-z2)*(1-w))
  return np.where(diag[i,j],old,flip)
 for i in ids:
  if g[i]!=1:continue
  up=dn=int(i);ok=True
  for k in range(5):
   if g[up]!=1 or f[dn]<0 or g[dn]!=1:ok=False;break
   up=pre[up][0];dn=int(f[dn])
  if not ok:continue
  tangent=xy[dn]-xy[up];L=np.linalg.norm(tangent)
  if L==0:continue
  per=np.array([-tangent[1],tangent[0]])/L;p=xy[i][None,:]+(np.arange(-8,9)*D)[:,None]*per[None,:]
  if np.any(p[:,0]<=bx[0]+1e-9)|np.any(p[:,0]>=bx[-1]-1e-9)|np.any(p[:,1]<=by[0]+1e-9)|np.any(p[:,1]>=by[-1]-1e-9):continue
  z=sample(p)-h[i];lz=z[7::-1];rz=z[9:];profile_heights.append(np.stack((lz,rz)))
  def first5(a):
   ii=np.where(a>=5.)[0]
   if not len(ii):return None
   k=int(ii[0]);lo=a[k-1] if k else 0.;hi=a[k];return (k+(5.-lo)/(hi-lo))*D
  ll=first5(lz);rr=first5(rz)
  if ll is not None and rr is not None:width.append(ll+rr)
 seg=np.array(seg);ang=np.array(angs);q=[.1,.5,.9]
 gref={'segment_count':len(seg),'sinuosity_p10_p50_p90':np.quantile(seg[:,2],q).tolist() if len(seg) else None,'length_m_p10_p50_p90':np.quantile(seg[:,0],q).tolist() if len(seg) else None,'junction_angle_count':len(ang),'incoming_angle_deg_p10_p50_p90':np.quantile(ang,q).tolist() if len(ang) else None,'junctions':junc}
 n=len(profile_heights);pro={'eligible_profiles':n,'both_sides_5m_count':len(width),'both_sides_5m_fraction':float(len(width)/n) if n else None,'five_m_width_p10_p50_p90':np.quantile(width,q).tolist() if len(width) else None,'rise_by_distance_m':{}}
 if n:
  z=np.array(profile_heights)
  for j in (1,4,7):pro['rise_by_distance_m'][str((j+1)*D)]=np.quantile(z[:,:,j].ravel(),q).tolist()
 return gref,pro

def path_checks(f,v):
 xy=v[:,:2].astype(np.float64);bad=[{'i':q,'expected':p,'actual':[int(f[lin(q)]//N),int(f[lin(q)]%N)] if f[lin(q)]>=0 else None} for q,p in parent.items() if f[lin(q)]!=lin(p)]
 def path(i):
  p=[i];seen={i}
  while f[p[-1]]>=0:
   k=int(f[p[-1]]);assert k not in seen;seen.add(k);p.append(k)
  return p
 left=path(lin((60,8)));right=path(lin((60,56)));sr=set(right);meet=next((z for z in left if z in sr),None);ang=None
 if meet is not None:
  a=left.index(meet);b=right.index(meet)
  if a>=5 and b>=5:
   u=xy[left[a-5]]-xy[meet];w=xy[right[b-5]]-xy[meet];ang=float(np.degrees(np.arccos(np.clip(np.dot(u,w)/(np.linalg.norm(u)*np.linalg.norm(w)),-1.,1.))))
 return {'protected_receivers_match':len(parent)-len(bad),'protected_receiver_wrong':bad,'first_merge':None if meet is None else [int(meet//N),int(meet%N)],'first_merge_is_authored':meet==lin(J),'five_edge_angle_deg':ang,'left_terminal':[left[-1]//N,left[-1]%N],'right_terminal':[right[-1]//N,right[-1]%N],'left_path_row_col':[[i//N,i%N] for i in left],'right_path_row_col':[[i//N,i%N] for i in right]}

results={};gate_parts=[]
for prec,v,h in [('f64',v64,h64),('f32',v32,h32)]:
 xy=v[:,:2].astype(np.float64);hs=v[:,2].astype(np.float64);geom,pa=surf_compare(v);weight=lump(pa)
 # Actual PL minimax graph, stored dyadic height comparisons. Proof of
 # continuous PL spill connectivity relies on exact actual cell partition.
 pf,par,po=edgeflood(hs);pr=edgeroute(hs,v);pc=edgeroute(pf,v);missing=(pc<0)&~boundary;pc[missing]=par[missing];assert np.all(pc[missing]>=0)
 pro=np.argsort(hs,kind='stable');prm,pra,_=accum_metrics(pr,pro,weight,xy);pcm,pca,_=accum_metrics(pc,po,weight,xy)
 # Comparable source D8 uses nominal regular grid pitch and dual cells.
 dh=h.astype(np.float64);dr=m.route(dh);do=np.argsort(dh.ravel(),kind='stable');drm=m.flow_metrics(dr,dh,do);df,dc,dco=m.flood(dh);dcm=m.flow_metrics(dc,df,dco)
 ww=np.ones(N);ww[[0,-1]]=.5;dw=(ww[:,None]*ww[None,:]).ravel()*D*D
 _,dca,_=accum_metrics(dc,dco,dw,xy)
 pg,pp=graph_and_profiles(pc,pca,v);dg,dp=graph_and_profiles(dc,dca,v)
 pd=path_checks(pr,v);pcd=path_checks(pc,v);dd=path_checks(dr,v);dcd=path_checks(dc,v)
 diff=pf-hs;fdiff=df-dh;assert np.all(diff>=0) and np.all(fdiff>=0)
 paths_ok=all(z['protected_receivers_match']==90 and z['first_merge_is_authored'] and z['left_terminal']==[0,32] and z['right_terminal']==[0,32] and z['five_edge_angle_deg'] is not None and 45<=z['five_edge_angle_deg']<=114 for z in (pd,pcd,dd,dcd))
 # W1 nonedge midpoint had HOLD; all protected paths now on actual mesh
 # edges. Additional D8 nonedge path count is a scope distinction.
 nq=np.where(dr>=0)[0];nonedge_raw_count=sum(int(dr[i]) not in adj[i] for i in nq)
 nq2=np.where(dc>=0)[0];nonedge_cond_count=sum(int(dc[i]) not in adj[i] for i in nq2)
 width=dp['five_m_width_p10_p50_p90'];rise=dp['rise_by_distance_m'].get(str(2*D));profile_gate=bool(width is not None and rise is not None and 85<=width[1]<=113 and 5.96<=rise[1]<=9.30)
 gates={'actual_PL_minimax_zero':bool(np.array_equal(pf,hs)),'protected_raw_and_conditioned_paths':bool(paths_ok),'source_comparable_D8_width_rise_screen':profile_gate,'actual_D8_conditioned_source_profiles_nonempty':dp['eligible_profiles']>0}
 gate_parts.append(all(gates.values()));results[prec]={'geometry':geom,'PL':{'minimax_changed_vertices':int(np.count_nonzero(diff>0)),'minimax_max_fill_m':float(diff.max()),'minimax_area_weighted_fill_m':float(np.sum(diff*weight)/weight.sum()),'minimax_topographic_capacity_m3_node_lumped':float(np.dot(diff,weight)),'raw':prm,'conditioned':pcm,'conditioned_0p25_graph':pg,'conditioned_cross_sections':pp,'raw_protected_paths':pd,'conditioned_protected_paths':pcd},'D8':{'raw':drm,'conditioned':dcm,'minimax_changed_cells':int(np.count_nonzero(fdiff>0)),'minimax_max_fill_m':float(fdiff.max()),'conditioned_0p25_graph':dg,'conditioned_cross_sections_on_actual_F':dp,'raw_protected_paths':dd,'conditioned_protected_paths':dcd,'raw_nonedge_receiver_count':int(nonedge_raw_count),'conditioned_nonedge_receiver_count':int(nonedge_cond_count)},'gates':gates}
 if prec=='f32':files.update({'PL_raw_receiver32':save('pl-raw-receiver-f32',pr),'PL_cond_receiver32':save('pl-conditioned-receiver-f32',pc),'PL_fill_diag32':save('pl-flood-diagnostic-f32',pf.reshape(N,N)),'D8_raw_receiver32':save('d8-raw-receiver-f32',dr),'D8_cond_receiver32':save('d8-conditioned-receiver-f32',dc),'D8_fill_diag32':save('d8-flood-diagnostic-f32',df)})
base.update({'status':'W2_NUMERIC_LOCAL_VISUAL_SCREEN_ELIGIBLE_NOT_RENDERED' if all(gate_parts) else 'HOLD_W2_FULL_NUMERIC_NO_REPAIR','vertices':len(v64),'triangles':len(F),'unique_edges':len(un),'boundary_edges':int(np.count_nonzero(ct==1)),'manifold_oriented_connected_disk':True,'euler':1,'height_graph_nonintersection_proof':'positive XY grid quadrilateral partition, exactly 2 CCW triangles per cell with one declared diagonal, common edge/vertex continuity; height graph excludes overlapping interiors. Actual PL edge minimax sublevel theorem tested separately.','preflight_transverse_face_gate_preserved_exact_corridor':True,'flipped_cells':np.argwhere(~diag).tolist(),'results':results,'visual_screen_numeric_pass':bool(all(gate_parts)),'files':files,'limitations':['small local method, not actual historical terrain, erosion, physical water trajectories or full landscape','same sampled vertex heights but actual old/new interior interpolation differs; ridge normals and cross sections in changed cells not invariant','open rectangular boundary all mesh-perimeter nodes may drain; not watershed-scale exterior model','D8 source-comparable routing independent from actual triangle adjacency; PL edge route is not continuum steepest-face transport model','source cross sections use fixed diagonal on source grid; W2 actual constrained F sampled with same chord/spacing/first-rise convention, different interpolation representation','no camera visibility, external collision, image or solid thickness claim'],'wall_s':time.monotonic()-START,'rss_peak_mib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024})
(OUT/'evidence.json').write_text(json.dumps(base,indent=2,allow_nan=False)+'\n')
for prec,r in results.items():print(prec,'gates',r['gates'],'PL fill',r['PL']['minimax_changed_vertices'],r['PL']['minimax_max_fill_m'],'D8',r['D8']['minimax_changed_cells'],r['D8']['minimax_max_fill_m'],'PL graph',r['PL']['conditioned_0p25_graph'],'D8 graph',r['D8']['conditioned_0p25_graph'],'D8 profiles',r['D8']['conditioned_cross_sections_on_actual_F'],'PL profiles',r['PL']['conditioned_cross_sections'],'geometry',r['geometry'],flush=True)
print(base['status'],'wall',base['wall_s'],'RSS',base['rss_peak_mib'],flush=True)
