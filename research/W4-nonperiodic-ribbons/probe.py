"""One frozen W4 65² analytical terrain shape prior. No render/repair.
Actual shape, D8 and PL diagnostics remain separate; source aggregate only.
"""
from pathlib import Path
import json,math,time,hashlib,heapq,resource,importlib.util,ast
from fractions import Fraction
import numpy as np
T=time.monotonic();OUT=Path(__file__).resolve().parent; BASE=OUT.parent
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(OUT/'PLAN.md')=='0c7472d47323ae9d07148c69a5aad8eee6003f321c670012cf75356ecd723249'
assert sha(OUT/'spec.json')=='fa72837fe0d8b780af84a18d0e94f9a2ec3b1d90356637702cb9d8f668d900fa'
S=json.loads((OUT/'spec.json').read_text());N=S['N'];D=S['dx'];M=N*N;L=(N-1)*D;assert N==65 and D==8000/255.
refs={
'local':('terramesh-local-scale-diagnostic-private-20261225/evidence.json','577563e4d3e6d9a44681cadf865128feb79f528b321f38e64bf585da0a1ed0dc'),
'pl':('terramesh-source-pl-local-scale-private-20261225/evidence.json','d06ef71ca259f124d08495cdf65a5931cdfeba3d839d481282926e166f639a2f'),
'dir':('terramesh-w3-ocn-graph-private-20261225/direction-diagnostic.json','a4008a222f2ce6a13b502722692743c8c8934c5d65f2d98f46d5a561672d3ee7'),
'cross':('terramesh-cross-section-statistics-private-20261225/evidence.json','3edc7d8c68ef494d9b8e86a51e259df71dc7b673901a1e89ecd170272d42dcc7'),
'spectrum':('terramesh-w4-nonperiodic-ribbons-private-20261225/source-spectral-65.json','19e894b9f9cfb80a09d13afa1c077934f8b311b1dc74bb7d7a67a6b1497b152a'),
'metrics_code':('terramesh-judea-dem-reference-private-20261225/metrics.py','07e816c52b593082272401b9332788ea0c7bfdc3c321871cf182a07e4543fb55'),
'pl_code':('terramesh-source-pl-local-scale-private-20261225/pl_source.py','edb1270dd510c8490bc1d6604ddf4b4d130e3ab173204ee73757cdebc8581cb5'),
'branches_code':('terramesh-drainage-shape-private-20261225/diagnostics.py','ee899d0f38fedc3f3407d05b70ac8d81ddbd9ae4dd0343c44229c8c225310f41'),
'cross_code':('terramesh-cross-section-statistics-private-20261225/cross_sections.py','9f260c6e8df05e865323a6e2a044bb19815b94d561208640a0521d2df26e56cb')}
for f,h in refs.values():assert sha(BASE/f)==h
source={k:json.loads((BASE/f).read_text()) for k,(f,h) in refs.items() if not k.endswith('_code')}
# Load existing user-owned source diagnostics functions only, never source-window loops.
def modload(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
m=modload(BASE/refs['metrics_code'][0],'metrics_fixed');assert m.D==D
pfile=BASE/refs['pl_code'][0];pns={'__file__':str(pfile)};prefix=pfile.read_text().split('\nstart=time.monotonic();windows=[]')[0];exec(compile(prefix,str(pfile),'exec'),pns)
assert pns['N']==N and pns['D']==D
# AST function definitions only for the comparable source routines; no file reads or module main.
def source_fn(key,names,env):
 path=BASE/refs[key][0];tree=ast.parse(path.read_text(),filename=str(path));sub=ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]);exec(compile(sub,str(path),'exec'),env);return env
cs=source_fn('cross_code',{'height','stat'},{'np':np,'m':m});bs=source_fn('branches_code',{'graph'},{'np':np,'math':math,'m':m,'D':D})
# Fixed actual regular mesh; no route-specific triangulation.
Y,X=np.meshgrid(np.arange(N,dtype=float)*D,np.arange(N,dtype=float)*D,indexing='ij');Qxy=np.stack((X,Y),axis=-1);ids=np.arange(M).reshape(N,N);a=ids[:-1,:-1];b=ids[:-1,1:];c=ids[1:,1:];d=ids[1:,:-1]
F=np.stack((np.stack((a,b,c),axis=-1),np.stack((a,c,d),axis=-1)),axis=2).reshape(-1,3).astype(np.int32)
assert F.shape==(8192,3);E=np.sort(np.concatenate((F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]),axis=0),axis=1);ue,ct=np.unique(E,axis=0,return_counts=True);boundary=m.boundary(N).ravel();assert len(ue)==12416 and np.count_nonzero(ct==1)==256 and np.count_nonzero(ct==2)==12160 and len(F)+M-len(ue)==1
edge_set={tuple(map(int,e)) for e in ue};assert edge_set=={tuple(sorted((i,int(z[0])))) for i,ls in enumerate(pns['adj']) for z in ls}
# Incident graph disk partition: all cardinal edges included, all cells exactly two fixed CCW triangles.
xy64=Qxy.reshape(-1,2);geom={};worldadj={};worldweights={};verts={};gpass=True
for k,dtype in [('f64',np.float64),('f32',np.float32)]:
 xy=xy64.astype(dtype).astype(float);fxy=xy[F];u=fxy[:,1]-fxy[:,0];v=fxy[:,2]-fxy[:,0];area=(u[:,0]*v[:,1]-u[:,1]*v[:,0])/2
 rows=xy.reshape(N,N,2);axisgood=bool(np.all(np.diff(rows[0,:,0])>0) and np.all(np.diff(rows[:,0,1])>0) and np.all(rows[:,:,0]==rows[0,:,0]) and np.all(rows[:,:,1]==rows[:,0,1]));positive=bool(np.all(area>0));w=np.zeros(M);np.add.at(w,F.ravel(),np.repeat(area/3,3));worldweights[k]=w
 adj=[[(j,float(np.linalg.norm(xy[i]-xy[j])),dy,dx) for j,l,dy,dx in pns['adj'][i]] for i in range(M)];worldadj[k]=adj
 geom[k]=dict(vertices=M,triangles=len(F),unique_edges=len(ue),boundary_edges=int(np.count_nonzero(ct==1)),interior_edges=int(np.count_nonzero(ct==2)),Euler=M-len(ue)+len(F),connected_cardinal_grid=True,exact_projected_nonoverlap_by_grid_partition=axisgood,positive_projected_area=positive,min_face_projected_area_m2=float(area.min()),max_face_projected_area_m2=float(area.max()),total_projected_area_m2=float(area.sum()),actual_lumped_area_m2=float(w.sum()),pass_geometry=bool(axisgood and positive and np.all(w>0)))
 gpass=gpass and geom[k]['pass_geometry']
 np.save(OUT/('xy-'+k+'.npy'),xy.astype(dtype),allow_pickle=False)
np.save(OUT/'faces.npy',F,allow_pickle=False)
# Fit no coefficients; all parameters/spec frozen. Segment potential uses continuous angular side blend.
sm=lambda t:np.clip(t,0.,1.)**2*(3.-2.*np.clip(t,0.,1.))
ribbon_heights=[];ribbon_table=[]
for R in S['ribbons']:
 P=np.array(R['controls_xy'],dtype=float)*L;t=np.arange(S['bezier_segments']+1,dtype=float)/S['bezier_segments'];vv=1.-t
 C=(vv[:,None]**3*P[0]+3*vv[:,None]**2*t[:,None]*P[1]+3*vv[:,None]*t[:,None]**2*P[2]+t[:,None]**3*P[3]);lens=np.linalg.norm(np.diff(C,axis=0),axis=1);arc=np.r_[0.,np.cumsum(lens)];bed=R['outlet_m']+R['grade']*arc
 owner=[];segheights=[];left=np.array(R['left']);right=np.array(R['right'])
 for j,(a,b) in enumerate(zip(C,C[1:])):
  e=b-a;V=Qxy-a;ll=float(e@e);tp=np.clip(np.einsum('...i,i->...',V,e)/ll,0.,1.);diff=V-tp[:,:,None]*e;dist=np.linalg.norm(diff,axis=-1);signed=(e[0]*V[:,:,1]-e[1]*V[:,:,0])/math.sqrt(ll);ratio=np.zeros_like(dist);np.divide(signed,dist,out=ratio,where=dist>0);ratio=np.clip(ratio,-1.,1.);w,A1,L1,A2,L2=np.moveaxis((left+right)/2+(left-right)/2*ratio[:,:,None],-1,0)
  u=dist/w;prof=1.4*(-np.expm1(-(u/25.)**2))+.14*(np.sqrt(u*u+35.**2)-35.)+A1*sm((u-2*D)/L1)+A2*sm((u-2*D-L1)/L2)
  z=bed[j]+(bed[j+1]-bed[j])*tp+prof;assert np.isfinite(z).all();segheights.append(z)
 z=np.min(np.stack(segheights),axis=0);ribbon_heights.append(z);ribbon_table.append(dict(id=R['id'],normalized_controls=R['controls_xy'],actual_nodes_xy_m=C.tolist(),arc_m=arc.tolist(),bed_m=bed.tolist(),total_arc_m=float(arc[-1])))
RZ=np.stack(ribbon_heights);Hraw=np.min(RZ,axis=0);assert Hraw.shape==(N,N) and np.isfinite(Hraw).all()
# Read-only source aggregate thresholds full precision (all frozen before candidate).
loc=source['local']['summary']; ps=source['pl']['summary']; dirs=source['dir']['source_27_windows']; specsource=source['spectrum'];caps=S['storage_D8_upper'];pcaps=S['storage_PL_upper'];assert caps==[loc[x]['source_min_p10_median_p90_max'][3] for x in ('fill_fraction','mean_fill_m','max_fill_m')]
assert pcaps==[ps['fill_fraction'][3],float(np.quantile([r['dual_mean_depth_not_true_PL_volume'] for r in source['pl']['windows']],.9)),float(np.quantile([r['max_depth'] for r in source['pl']['windows']],.9))]
# Actual nominal PL source metrics reproduce exact source routine with same tie order.
def minimax(h,adj):
 f=h.ravel().astype(float).copy();z=f.copy();seen=boundary.copy();parent=np.full(M,-1,np.int64);heap=[(float(z[i]),int(i)) for i in np.flatnonzero(seen)];heapq.heapify(heap);order=[]
 while heap:
  v,i=heapq.heappop(heap);order.append(i)
  for j,l,dy,dx in adj[i]:
   if not seen[j]:seen[j]=True;parent[j]=i;z[j]=max(v,float(f[j]));heapq.heappush(heap,(float(z[j]),int(j)))
 assert len(order)==M and np.all(z>=f);return z,np.array(order,np.int64),parent

def d8_eval(h):
 raw=m.route(h);ro=np.argsort(h.ravel(),kind='stable');r=m.flow_metrics(raw,h,ro);fill,cond,order=m.flood(h);res=m.flow_metrics(cond,fill,order);assert res['interior_stops']==0 and res['raw_or_conditioned_outlet_area_fraction']>.999999
 # actual parent-order conservation already asserted in source metrics; comparable direction length.
 w=np.ones(N);w[[0,-1]]=.5;area=(w[:,None]*w[None,:]).ravel()*D**2;acc=area.copy()
 for i in order[::-1]:
  if cond[i]>=0:acc[cond[i]]+=acc[i]
 ds={}
 for th in (250000,1000000):
  ii=np.flatnonzero((cond>=0)&(acc>=th));dr=cond[ii]//N-ii//N;dc=cond[ii]%N-ii%N;l=D*np.hypot(dr,dc);total=float(l.sum());ds[str(th)]={k:float(l[mask].sum()/total) if total else None for k,mask in [('axis_ns',dc==0),('axis_ew',dr==0),('diagonal_same_sign',dr*dc>0),('diagonal_opposite_sign',dr*dc<0)]}
 z=fill-h;return dict(raw=r,conditioned=res,directions=ds,storage=[float(np.mean(z>0)),float(z.mean()),float(z.max())]),dict(fill=fill.ravel(),raw=raw,cond=cond)
def pl_eval(h,k,world=False):
 h=h.ravel().astype(float);adj=worldadj[k] if world else pns['adj'];z,order,parent=minimax(h,adj)
 if not world:
  raw=pns['route'](h);cond=pns['route'](z);missing=(cond<0)&~boundary;cond[missing]=parent[missing];r=pns['flow'](h,raw,np.argsort(h,kind='stable'));c=pns['flow'](z,cond,order);w=pns['weights'];assert c['stops']==0 and c['outlet_fraction']==1
 else:
  w=worldweights[k]
  def route(h):
   r=np.full(M,-1,np.int64)
   for i in np.flatnonzero(~boundary):
    best=0.
    for j,l,dy,dx in adj[i]:
     s=(h[i]-h[j])/l
     if s>best:best=s;r[i]=j
   return r
  def flow(h,r,order):
   aa=w.copy();exits=boundary.copy();pos=np.empty(M,np.int64);pos[order]=np.arange(M);ii=np.flatnonzero(r>=0);assert np.all(pos[r[ii]]<pos[ii])
   for i in order:
    if r[i]>=0:exits[i]=exits[r[i]]
   for i in order[::-1]:
    if r[i]>=0:aa[r[i]]+=aa[i]
   assert abs(aa[r<0].sum()-w.sum())/w.sum()<1e-11
   st={}
   for th in (250000,1000000):
    ii=np.flatnonzero((r>=0)&(aa>=th));dr=r[ii]//N-ii//N;dc=r[ii]%N-ii%N;ls=np.array([next(l for j,l,dy,dx in adj[i] if j==r[i]) for i in ii]);total=float(ls.sum());deg=np.bincount(r[ii],minlength=M);st[str(th)]=dict(density_km_km2=total*1000/w.sum(),branches=int(np.count_nonzero(deg>=2)),length_fractions={k:float(ls[mask].sum()/total) if total else None for k,mask in [('NS',dc==0),('EW',dr==0),('same_sign_diag',dr*dc>0),('opposite_sign_diag',dr*dc<0)]})
   return dict(outlet_fraction=float(w[exits].sum()/w.sum()),stops=int(np.count_nonzero((r<0)&~boundary)),streams=st)
  raw=route(h);cond=route(z);missing=(cond<0)&~boundary;cond[missing]=parent[missing];r=flow(h,raw,np.argsort(h,kind='stable'));c=flow(z,cond,order);assert c['stops']==0 and abs(c['outlet_fraction']-1.)<1e-12
 delta=z-h;return dict(raw=r,conditioned=c,storage=[float(np.mean(delta>0)),float(np.dot(w,delta)/w.sum()),float(delta.max())]),dict(fill=z,raw=raw,cond=cond)
# Same source Hann windows and plane detrend, with identical bins/normalization.
A=np.stack((np.ones(M),(X-X.mean()).ravel(),(Y-Y.mean()).ravel()),1);win=np.hanning(N);W=win[:,None]*win[None,:];xx,yy=np.meshgrid(np.fft.fftfreq(N,D),np.fft.fftfreq(N,D));freq=np.hypot(xx,yy);edges=specsource['band_edges_per_m'];masks=[(freq>=a)&(freq<b)&(freq>0) for a,b in zip(edges[:-1],edges[1:])];assert [int(z.sum()) for z in masks]==specsource['valid_modes']
def spectral(h):
 # Match source coordinate construction exactly, not inferred from actual jitter.
 y,x=np.meshgrid((np.arange(N)-(N-1)/2)*D,(np.arange(N)-(N-1)/2)*D,indexing='ij');mat=np.stack((np.ones(M),x.ravel(),y.ravel()),1);coef=np.linalg.lstsq(mat,h.ravel(),rcond=None)[0];r=h-(mat@coef).reshape(N,N);f=np.fft.fft2(r*W);power=abs(f)**2/(M*np.sum(W*W));return dict(detrended_rms_m=float(r.std()),bandpower_m2=[float(power[z].sum()) for z in masks])
arrays={}; report={};gate_tables={}
def eval_field(H,stage):
 result={}; tables={}; passall=True
 for k,dtype in [('f64',np.float64),('f32',np.float32)]:
  hs=H.astype(dtype);h=hs.astype(float);assert np.isfinite(h).all();np.save(OUT/(stage+'-height-'+k+'.npy'),hs,allow_pickle=False);V=np.c_[xy64,h.ravel()].astype(dtype);np.save(OUT/(stage+'-vertices-'+k+'.npy'),V,allow_pickle=False)
  suv,_=m.surface(h); dd,da=d8_eval(h); pp,pa=pl_eval(h,k); pw,wa=pl_eval(h,k,True);assert np.array_equal(pa['fill'],wa['fill']);g=bs['graph'](h); c=cs['stat'](h);sp=spectral(h)
  # Actual face geometry slopes not confused with source raster finite gradients.
  vf=V.astype(float)[F];normal=np.cross(vf[:,1]-vf[:,0],vf[:,2]-vf[:,0]);nlen=np.linalg.norm(normal,axis=1);valid=bool(np.all(normal[:,2]>0)&np.all(np.isfinite(nlen))&np.all(nlen>0));fs=np.degrees(np.arctan2(np.hypot(normal[:,0],normal[:,1]),normal[:,2]));actual_geom=dict(pass_finite_world_faces=valid,tri_area_3d_m2=float(nlen.sum()/2),face_slope_deg_p10_p50_p90=np.quantile(fs,[.1,.5,.9]).tolist())
  result[k]=dict(surface=suv,d8=dd,PL_source_convention=pp,PL_actual_world=pw,PL_world_raw_receiver_diff_vs_source=int(np.count_nonzero(pa['raw']!=wa['raw'])),PL_world_conditioned_receiver_diff_vs_source=int(np.count_nonzero(pa['cond']!=wa['cond'])),flow_shape=g,crosssection=c,spectral=sp,geometry=actual_geom)
  arrays[(stage,k)]={'H':h.ravel(),'D8':da,'PL':pa,'world':wa}
  for label,z in [('D8',da),('PL_source',pa),('PL_world',wa)]:
   for nam,ar in z.items():np.save(OUT/f'{stage}-{k}-{label}-{nam}.npy',ar,allow_pickle=False)
  trows=[]
  def rg(name,val,lo,hi,kind='shape'):
   ok=val is not None and math.isfinite(val) and lo<=val<=hi;trows.append(dict(name=name,value=val,lower=lo if math.isfinite(lo) else None,upper=hi if math.isfinite(hi) else None,pass_gate=bool(ok),kind=kind));return ok
  def geo(name,b):trows.append(dict(name=name,value=bool(b),pass_gate=bool(b),kind='geometry'))
  geo('actual_finite_mesh',geom[k]['pass_geometry'] and valid)
  for label,r,caps0 in [('D8',dd,caps),('PL_source',pp,pcaps),('PL_world',pw,pcaps)]:
   for nam,val,cap in zip(('changed_fraction','nodal_mean_depth','max_depth'),r['storage'],caps0):rg(label+'_'+nam,val,0.,cap,'storage')
  vv={'relief_m':suv['relief_m'],'slope_med_deg':suv['slope_deg_p10_p50_p90_p99_max'][1],'slope_p90_deg':suv['slope_deg_p10_p50_p90_p99_max'][2],'lap_p10_per_m':suv['laplacian_per_m_p10_p50_p90'][0],'lap_p90_per_m':suv['laplacian_per_m_p10_p50_p90'][2],'r5_m':suv['local_relief_m_p10_p50_p90']['5'][1],'r16_m':suv['local_relief_m_p10_p50_p90']['16'][1]}
  for name,val in vv.items():q=loc[name]['source_min_p10_median_p90_max'];rg(name,val,q[1],q[3]);
  q=specsource['rms_p0_p10_p50_p90_p100'];rg('detrended_RMS_m',sp['detrended_rms_m'],q[1],q[3]);q=specsource['bandpower_p10_p50_p90_m2']
  for j in S['macro_spectral_bin_indexes']:rg('spectral_band_'+str(j),sp['bandpower_m2'][j],q[0][j],q[2][j])
  for name,th in [('density025','250000'),('density1','1000000')]:
   q=loc[name]['source_min_p10_median_p90_max'];rg('D8_'+name,dd['conditioned']['stream_thresholds'][th]['drainage_density_km_per_km2'],q[1],q[3]);q=ps[th+'_density_km_km2'];rg('PL_source_'+name,pp['conditioned']['streams'][th]['density_km_km2'],q[1],q[3]);rg('PL_world_'+name,pw['conditioned']['streams'][th]['density_km_km2'],q[1],q[3])
  # Independently derived actual confluence, not authored branch count.
  q=S['branch_count_minmax'];rg('D8_branches025',dd['conditioned']['stream_thresholds']['250000']['confluence_cells'],*q);rg('PL_source_branches025',pp['conditioned']['streams']['250000']['branches'],*q);rg('PL_world_branches025',pw['conditioned']['streams']['250000']['branches'],*q)
  for key,q in dirs.items():rg('D8_direction_'+key,dd['directions']['250000'][key],q[1],q[3]);
  for key in ('NS','EW','same_sign_diag','opposite_sign_diag'):
   q=ps['250000_'+key]['q'];rg('PL_source_direction_'+key,pp['conditioned']['streams']['250000']['length_fractions'][key],q[1],q[3]);rg('PL_world_direction_'+key,pw['conditioned']['streams']['250000']['length_fractions'][key],q[1],q[3])
  q=S['angle_deg_minmax'];rg('D8_qualified_angle_count',g['junction_angle_count'],S['angle_count_min'],math.inf)
  # Existing diagnostic gives p10/p50/p90 only; independently reconstruct ALL angles from actual conditioned graph below to prove range.
  f=da['cond'];fill,origf,order=m.flood(h);assert np.array_equal(f,origf);w=np.ones(N);w[[0,-1]]=0.5;acc=(w[:,None]*w[None,:]).ravel()*D**2
  for i in order[::-1]:
   if f[i]>=0:acc[f[i]]+=acc[i]
  ii=np.where((acc>=250000)&(f>=0))[0];deg=np.bincount(f[ii],minlength=M);pre={}
  for i in ii:pre.setdefault(int(f[i]),[]).append(int(i))
  xy=lambda i:np.array([i%N,i//N],float)*D;ang=[]
  for j in np.flatnonzero(deg>=2):
   incoming=[]
   for i in pre[int(j)]:
    st=1;kk=i
    while st<5 and deg[kk]==1:kk=pre[kk][0];st+=1
    if st==5:incoming.append(xy(kk)-xy(j))
   if len(incoming)<2:continue
   kk=int(j);st=0
   while st<5 and f[kk]>=0:
    kk=int(f[kk]);st+=1
    if deg[kk]>1 and st<5:break
   if st<5 or np.linalg.norm(xy(kk)-xy(j))==0:continue
   for i in range(len(incoming)):
    for z0 in range(i+1,len(incoming)):
     a,b=incoming[i],incoming[z0];ang.append(float(math.degrees(math.acos(np.clip(np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b)),-1,1)))))
  assert len(ang)==g['junction_angle_count'];g['all_actual_angles_deg']=ang
  rg('D8_min_qualified_angle',min(ang) if ang else None,*q);rg('D8_max_qualified_angle',max(ang) if ang else None,*q)
  rg('crosssection_n',c.get('n'),S['crosssection_n_min'],math.inf);rg('crosssection_two_sided',c.get('two_sided_fraction'),S['crosssection_two_sided_min'],1.);wq=c.get('five_m_width_p10_p50_p90');rg('crosssection_width_median_m',wq[1] if wq else None,*S['crosssection_width_minmax_m']);fl=c.get('rise_by_distance_m',{}).get(str(2*D));rg('crosssection_flank_median_m',fl[1] if fl else None,*S['crosssection_flank_minmax_m'])
  tables[k]=trows;passall=passall and all(r['pass_gate'] for r in trows if stage=='final' or r['kind'] in ('geometry','storage'))
 report[stage]=result;gate_tables[stage]=tables;return bool(passall)

evidence=dict(status='pending',protocol='single frozen shape prior; no solver, erosion, rendering or source geometry',plan_sha256=sha(OUT/'PLAN.md'),spec_sha256=sha(OUT/'spec.json'),probe_sha256=sha(__file__),reference_hashes={k:h for k,(f,h) in refs.items()},spec=S,actual_ribbon_table=ribbon_table,geometry=geom,source_comparison_conventions='D8 nominal raster separate from PL nominal exact same F; actual PL world lengths+triangle-lumped projected areas separately. Nodal fill not pond capacity.',Hraw_generated=True,Hfinal_generated=False,rendered=False,repo_changed=False)
rawpass=eval_field(Hraw,'raw') and gpass;evidence['raw_geometry_storage_pass']=rawpass
if not rawpass:
 evidence.update(status='HOLD_HRAW_GEOMETRY_OR_SHALLOW_STORAGE_NO_FINAL_NO_REPAIR',gate_tables=gate_tables,metrics=report,wall_s=time.monotonic()-T,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
 (OUT/'evidence.json').write_text(json.dumps(evidence,indent=2,allow_nan=False)+'\n');print(json.dumps(dict(status=evidence['status'],raw_storage={k:{a:r[a]['storage'] for a in ('d8','PL_source_convention','PL_actual_world')} for k,r in report['raw'].items()},failures={k:[r for r in rows if not r['pass_gate'] and r['kind'] in ('geometry','storage')] for k,rows in gate_tables['raw'].items()},wall_s=evidence['wall_s'],peak_rss_mib=evidence['peak_rss_mib']),indent=2));raise SystemExit(0)
# Only the one predeclared final lowering; no patch/retry.
rz=np.sort(RZ,axis=0);a,b=rz[0],rz[1];assert np.array_equal(a,Hraw);kk=S['smoothmin_k_m'];ds=np.maximum(0.,kk-(b-a))**2/(4*kk);Hsmooth=Hraw-ds
micro=np.zeros_like(Hraw);support=np.zeros_like(Hraw,dtype=np.int32);rad=S['negative_pit_radius_grid']*D
for r,c,amp in S['negative_pits_row_col_amp_m']:
 rr=(X-c*D)**2+(Y-r*D)**2;z=amp*np.maximum(0.,1.-rr/rad**2)**2;support+=(z>0);micro=np.maximum(micro,z)
assert support.max()==1 and int(np.count_nonzero(support))<=54 and float(micro.max())<=.9+1e-15
Hfinal=Hsmooth-micro;assert np.all(Hfinal<=Hraw);np.save(OUT/'smooth_lowering-f64.npy',ds,allow_pickle=False);np.save(OUT/'micro_lowering-f64.npy',micro,allow_pickle=False)
finalpass=eval_field(Hfinal,'final');ledger={};good=True
# For represented heights and PF fill values, exact dyadic order verifies mathematical bound;
# graph adjacency identical for each pair. Compute max actual lowering with dtype cast allowance.
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 raw=arrays[('raw',k)];fin=arrays[('final',k)];delta=raw['H']-fin['H'];tol=float(2*np.max(np.spacing(np.abs(raw['H']).astype(dt)).astype(float)));ld_ok=bool(np.all(raw['H']>=fin['H']) and np.max(delta)<=2.9+tol);rows={}
 for typ in ('D8','PL','world'):
  fr=raw[typ]['fill'];ff=fin[typ]['fill'];# exact PF monotonic and exact rearranged depth inequality equivalent
  exact_bad=0
  for x,y,z,v in zip(fr,ff,raw['H'],fin['H']):
   Xf,Yf,Zf,Vf=map(lambda x:Fraction.from_float(float(x)),(x,y,z,v))
   if Yf-Vf > Xf-Zf+(Zf-Vf):exact_bad+=1
  ok=bool(np.all(ff<=fr) and exact_bad==0);rows[typ]=dict(pf_monotonic_pass=bool(np.all(ff<=fr)),depth_inequality_exact_bad=exact_bad,pass_gate=ok);good=good and ok
 ledger[k]=dict(max_delta_m=float(delta.max()),min_delta_m=float(delta.min()),lowered_points=int(np.count_nonzero(delta>0)),mean_delta_m=float(delta.mean()),dual_area_mean_delta_m=float(np.dot(worldweights[k],delta)/worldweights[k].sum()),cast_allowance_m=tol,pass_max_bound=ld_ok,graph_rows=rows);good=good and ld_ok;np.save(OUT/f'actual-lowering-{k}.npy',delta,allow_pickle=False)
evidence.update(Hfinal_generated=True,status='PASS_NUMERICAL_VISUAL_PERMISSION_REQUIRED' if finalpass and good else 'HOLD_FINAL_SHAPE_OR_STORAGE_NO_REPAIR',final_all_source_gates_pass=finalpass,lowering_ledger_pass=bool(good),lowering_ledger=ledger,smooth_max_m=float(ds.max()),smooth_mean_m=float(ds.mean()),micro_support=int(np.count_nonzero(support)),micro_max_m=float(micro.max()),micro_mean_m=float(micro.mean()),gate_tables=gate_tables,metrics=report,wall_s=time.monotonic()-T,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
(OUT/'evidence.json').write_text(json.dumps(evidence,indent=2,allow_nan=False)+'\n');print(json.dumps(dict(status=evidence['status'],raw_storage={k:{a:r[a]['storage'] for a in ('d8','PL_source_convention','PL_actual_world')} for k,r in report['raw'].items()},failures={k:[r for r in rows if not r['pass_gate']] for k,rows in gate_tables['final'].items()},ledger=ledger,wall_s=evidence['wall_s'],peak_rss_mib=evidence['peak_rss_mib']),indent=2))
