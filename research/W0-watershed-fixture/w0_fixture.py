"""One predeclared original W0 geometry fixture; metrics only, no real data or renderer."""
from pathlib import Path
import importlib.util, json, hashlib, time, math
from collections import deque
import numpy as np
START=time.monotonic();OUT=Path(__file__).resolve().parent
MET=OUT.parent/'terramesh-judea-dem-reference-private-20261225'/'metrics.py'
sha=lambda b:hashlib.sha256(b).hexdigest()
MET_SHA='07e816c52b593082272401b9332788ea0c7bfdc3c321871cf182a07e4543fb55';assert sha(MET.read_bytes())==MET_SHA
spec=importlib.util.spec_from_file_location('metrics_readonly',MET);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
# Source metrics module's main is not run, and no source terrain array is read.
N=97;D=8000./255.;L=(N-1)*D;G=.042;RMAX=220.;K=.35;b=.65*D
YC=np.array([30*D,38*D]);P=np.random.default_rng(20261225).uniform(0,2*np.pi,6)
PARAM=np.array([[[440.,650.],[460.,620.]],[[420.,540.],[390.,600.]]]);Y=np.arange(N)*D;X=Y.copy()

def trunk(y,k):return (k*.5+.25)*L+35*np.sin(2*np.pi*y/L+P[k])
def divide(y):return .5*L+45*np.sin(2*np.pi*y/L+P[2])
def valley_groups(y):
 ans=[]
 for k in (0,1):
  c=float(trunk(y,k));s=max(0.,y-YC[k]);a=PARAM[k,:,0]*(1-np.exp(-s/PARAM[k,:,1]))
  ans.append([c] if y<=YC[k] else [c-float(a[0]),c+float(a[1])])
 return ans

def ridge_height(*w):return RMAX*np.tanh(K*max(0.,min(w)-b)/RMAX)

def row_knots(y):
 gr=valley_groups(y);v=gr[0]+gr[1];r=[0.];rnames=['outer-left'];
 # Exactly one shared separator between independent groups. Internal splitter
 # lives within the new pair's separation, even at a junction limit.
 for k in (0,1):
  if len(gr[k])==2:
   a0,a1=gr[k];frac=.5+.08*np.sin(2*np.pi*y/L+P[3+k]);r.append(float(a0+frac*(a1-a0)));rnames.append('inside-'+str(k))
  if k==0:r.append(float(divide(y)));rnames.append('shared-divide')
 r.append(float(L));rnames.append('outer-right')
 r=np.array(r);v=np.array(v);assert len(r)==len(v)+1 and np.all(r[:-1]<v) and np.all(v<r[1:])
 wleft=v-r[:-1];wright=r[1:]-v
 R=np.r_[ridge_height(wleft[0]),[ridge_height(wright[i-1],wleft[i]) for i in range(1,len(v))],ridge_height(wright[-1])]
 knots=np.empty(2*len(v)+1);height=np.empty_like(knots);knots[::2]=r;knots[1::2]=v;height[::2]=R;height[1::2]=0.
 assert np.all(np.diff(knots)>0) and np.all(R>=0) and np.all(R<=RMAX)
 return knots,height,gr,rnames

def eval_half(dx,w,rel):
 if w<=b:
  assert rel==0.;return np.zeros_like(dx,dtype=float)
 t=np.clip((dx-b)/(w-b),0.,1.);return rel*t*t*(3.-2.*t)

def evaluate_row(y,x):
 knots,hs,_,_=row_knots(y);x=np.asarray(x);i=np.clip(np.searchsorted(knots,x,side='right')-1,0,len(knots)-2)
 out=np.empty_like(x,dtype=np.float64)
 for j in range(len(knots)-1):
  mask=i==j;vi=j+1 if j%2==0 else j;ri=j if j%2==0 else j+1
  out[mask]=G*y+eval_half(np.abs(x[mask]-knots[vi]),abs(knots[ri]-knots[vi]),hs[ri])
 return out

def save(name,a):
 p=OUT/(name+'.npy');assert not p.exists();np.save(p,a,allow_pickle=False);return {'file':p.name,'sha256':sha(p.read_bytes()),'shape':list(a.shape),'dtype':str(a.dtype)}

def nonascending_reachable(h):
 vis=m.boundary(N).copy();q=deque(zip(*np.where(vis)))
 while q:
  i,j=q.popleft()
  for di,dj in m.NB:
   ii,jj=i+di,j+dj
   if 0<=ii<N and 0<=jj<N and not vis[ii,jj] and h[ii,jj]>=h[i,j]:vis[ii,jj]=True;q.append((ii,jj))
 return vis

def terminals(f,order):
 terminal=np.full(N*N,-1,np.int64)
 for i in order:
  j=f[i];terminal[i]=i if j<0 else terminal[j]
 assert np.all(terminal>=0)
 return terminal

def terminal_report(f,order):
 ti=terminals(f,order);ii,jj=np.indices((N,N));basin=(X[jj]>divide(Y[ii])).ravel();tb=basin[ti];far=(np.abs(X[jj]-divide(Y[ii]))>2*D).ravel();interior=~m.boundary(N).ravel()
 mismatch=tb!=basin
 far_bad=int(np.count_nonzero(mismatch&far&interior));return {'terminal_cross_divide_interior':int(np.count_nonzero(mismatch&interior)), 'terminal_cross_divide_outside_2grid_band':far_bad,'terminal_cross_max_source_divide_distance_m':float(np.max(np.abs(X[jj]-divide(Y[ii])).ravel()[mismatch&interior])) if np.any(mismatch&interior) else 0.,'unique_boundary_destinations':int(len(np.unique(ti[m.boundary(N).ravel()[ti]])))}

def graph_stats(h,f,order):
 # Same conditioned accumulated area threshold and five-edge chord method as
 # the source diagnostics; small 3km fixture, sample sizes descriptive only.
 w=np.ones(N);w[[0,-1]]=.5;area=(w[:,None]*w[None,:]).ravel()*D**2
 for i in order[::-1]:
  if f[i]>=0:area[f[i]]+=area[i]
 ids=np.where((area>=250000)&(f>=0))[0];g=np.bincount(f[ids],minlength=N*N);pre={}
 for i in ids:pre.setdefault(int(f[i]),[]).append(int(i))
 def xy(i):return np.array([i%N,i//N],float)*D
 seg=[];angles=[];orient=[];junctions=[]
 for i in ids:
  if g[i]==1:continue
  path=[int(i)];j=int(f[i])
  while True:
   path.append(j)
   if g[j]!=1 or f[j]<0:break
   j=int(f[j]);assert len(path)<=N*N
  if len(path)>=6:
   p=np.array([xy(k) for k in path]);length=np.linalg.norm(np.diff(p,axis=0),axis=1).sum();vec=p[-1]-p[0];chord=np.linalg.norm(vec)
   if chord>0:seg.append((length,chord,length/chord));orient.append(math.degrees(math.atan2(vec[1],vec[0]))%180)
 for j in np.flatnonzero(g>=2):
  incoming=[]
  for i in pre[int(j)]:
   steps=1;k=i
   while steps<5 and g[k]==1:k=pre[k][0];steps+=1
   if steps==5:incoming.append(xy(k)-xy(j))
  if len(incoming)<2:continue
  k=int(j);steps=0
  while steps<5 and f[k]>=0:
   k=int(f[k]);steps+=1
   if g[k]>1 and steps<5:break
  if steps<5 or np.linalg.norm(xy(k)-xy(j))==0:continue
  for i in range(len(incoming)):
   for q in range(i+1,len(incoming)):
    a1,a2=incoming[i],incoming[q];c=np.dot(a1,a2)/(np.linalg.norm(a1)*np.linalg.norm(a2));a=math.degrees(math.acos(np.clip(c,-1.,1.)))
    angles.append(a);junctions.append({'row':int(j//N),'col':int(j%N),'incoming_chord_deg':a})
 z=np.array(seg);ang=np.array(angles);ori=np.array(orient);Q=[.1,.5,.9]
 return dict(segment_count=len(seg),sinuosity_p10_p50_p90=np.quantile(z[:,2],Q).tolist() if len(z) else None,length_m_p10_p50_p90=np.quantile(z[:,0],Q).tolist() if len(z) else None,junction_angle_count=len(angles),incoming_angle_deg_p10_p50_p90=np.quantile(ang,Q).tolist() if len(angles) else None,junctions=junctions,chord_orientation_hist_22p5deg=(np.histogram(ori,bins=np.linspace(0,180,9))[0]/len(ori)).tolist() if len(ori) else None)

w=np.ones(N);w[[0,-1]]=.5;W=(w[:,None]*w[None,:]);A=W*D*D

def fill_stats(fill,h):
 diff=fill-h;assert np.all(diff>=0)
 return {'changed_cell_count':int(np.count_nonzero(diff>0)),'changed_cell_fraction':float(np.mean(diff>0)), 'changed_dual_area_fraction':float(np.sum(W[diff>0])/W.sum()),'mean_fill_m_unweighted':float(diff.mean()),'mean_fill_m_dual_weighted':float(np.sum(diff*W)/W.sum()),'max_fill_m':float(diff.max()),'topographic_capacity_m3':float(np.sum(diff*A))}

def diagnostic(h):
 assert h.shape==(N,N) and np.isfinite(h).all();surface,sl=m.surface(h)
 raw=m.route(h);ro=np.argsort(h.ravel(),kind='stable');rm=m.flow_metrics(raw,h,ro)
 fill,fd,fo=m.flood(h);cm=m.flow_metrics(fd,fill,fo)
 assert cm['interior_stops']==0 and abs(cm['raw_or_conditioned_outlet_area_fraction']-1)<1e-12
 return {'surface':surface,'raw_d8':rm,'conditioned_d8':cm,'raw_terminal':terminal_report(raw,ro),'conditioned_terminal':terminal_report(fd,fo),'fill':fill_stats(fill,h),'conditioned_graph_0p25km2':graph_stats(h,fd,fo)},sl,fill,raw,fd

# Analytic inequalities independent from the sampled checks. Bounds use
# maxima of the offsets, not empirical sampling assumptions.
analytic_margin=min(L/4-35-460-45,L/4-35-420-45,L/4-35-460,L/4-35-420)
derivative_bound=35*2*np.pi/L+float(np.max(PARAM[:,:,0]/PARAM[:,:,1]));assert analytic_margin>0 and derivative_bound<1
# Fixed dense rows plus explicit junction limits, transverse endpoint identities.
dense=np.unique(np.r_[np.linspace(0,L,4097),YC,YC-.001,YC+.001]);min_knot=float('inf');shared_error=0.;floor_error=0.;slope_bound=0.;max_residual=0.
for y in dense:
 k,h,_,_=row_knots(float(y));min_knot=min(min_knot,float(np.min(np.diff(k))));max_residual=max(max_residual,float(h.max()))
 for i in range(len(k)-1):
  vi=i+1 if i%2==0 else i;ri=i if i%2==0 else i+1;ww=abs(k[ri]-k[vi]);rel=h[ri]
  a=float(eval_half(np.array(0.),ww,rel));z=float(eval_half(np.array(ww),ww,rel))
  floor_error=max(floor_error,abs(a));shared_error=max(shared_error,abs(z-rel))
  if ww>b:slope_bound=max(slope_bound,1.5*rel/(ww-b))
limits=[];xx=np.linspace(0,L,2049)
for y in YC:
 v0=evaluate_row(float(y),xx);vm=evaluate_row(float(y-.001),xx);vp=evaluate_row(float(y+.001),xx)
 limits.append({'junction_y_m':float(y),'left_limit_max_delta_m':float(np.max(np.abs(v0-vm))),'right_limit_max_delta_m':float(np.max(np.abs(v0-vp)))})
# Construct exactly one raw base; verify discrete floor paths independently
# before optionally adding any micro relief.
H=np.array([evaluate_row(float(y),X) for y in Y],dtype=np.float64);assert np.isfinite(H).all()
floor_exact=0;floor_total=0;max_step=0;floor_path_faults=[]
for i,y in enumerate(Y):
 gr=valley_groups(float(y));pg=valley_groups(float(Y[i-1])) if i else None
 for nbasin in (0,1):
  for j,c in enumerate(gr[nbasin]):
   col=int(np.rint(c/D));floor_total+=1
   exact=(H[i,col]==G*y);floor_exact+=int(exact)
   if not exact:floor_path_faults.append(('not floor',i,nbasin,j,col))
   if i:
    pc=pg[nbasin][j if len(pg[nbasin])==len(gr[nbasin]) else 0];pcol=int(np.rint(pc/D));step=abs(col-pcol);max_step=max(max_step,step)
    if step>1 or not H[i-1,pcol]<H[i,col]:floor_path_faults.append(('not D8 descending',i,nbasin,j,col,pcol))
reach=nonascending_reachable(H);base,sl,fill,raw,cond=diagnostic(H)
geo_ok=(analytic_margin>0 and derivative_bound<1 and min_knot>0 and shared_error<=1e-10 and floor_error<=1e-12 and slope_bound<=.525+1e-12 and max_residual<=RMAX and all(max(a['left_limit_max_delta_m'],a['right_limit_max_delta_m'])<.005 for a in limits) and floor_exact==floor_total and not floor_path_faults)
base_ok=bool(geo_ok and reach.all() and np.array_equal(fill,H) and base['raw_terminal']['terminal_cross_divide_outside_2grid_band']==0 and base['conditioned_terminal']['terminal_cross_divide_outside_2grid_band']==0)
# Mathematical directions at Y only; derived D8/chord measurements are
# in the actual graph diagnostic, never substituted by these angles.
authored_angles=[]
for k,y in enumerate(YC):
 dc=35*(2*np.pi/L)*np.cos(2*np.pi*y/L+P[k]);du=dc-PARAM[k,0,0]/PARAM[k,0,1];dv=dc+PARAM[k,1,0]/PARAM[k,1,1]
 authored_angles.append(float(np.degrees(np.arctan(dv)-np.arctan(du))))
files={'base_raw':save('base-raw',H),'base_flood_diagnostic':save('base-flood-diagnostic',fill),'base_raw_receiver':save('base-raw-receiver',raw),'base_conditioned_receiver':save('base-conditioned-receiver',cond)}
ev={'status':'BASE_PASS_OPTIONAL_PENDING' if base_ok else 'HOLD_BASE_STOP_NO_REPAIR','plan_sha256':sha((OUT/'PLAN.md').read_bytes()),'source_sha256':sha(Path(__file__).read_bytes()),'metrics_source_sha256':MET_SHA,'grid':[N,N],'dx_m':D,'side_m':L,'seed':20261225,'independent_phase_values':P.tolist(),'source_terrain_loaded':False,'geometry':{'analytic_min_separation_margin_m':analytic_margin,'center_derivative_upper_bound_abs_dx_dy':derivative_bound,'dense_y_samples':len(dense),'min_positive_knot_gap_m':min_knot,'shared_ridge_endpoint_max_error_m':shared_error,'valley_floor_endpoint_max_error_m':floor_error,'transverse_slope_bound':slope_bound,'ridge_height_max_m':max_residual,'junction_limit_checks':limits,'authored_tangent_branch_angles_deg':authored_angles,'floor_path_samples':floor_total,'floor_height_exact_samples':floor_exact,'floor_max_d8_column_step':max_step,'floor_path_faults':floor_path_faults[:20],'all_nonascending_reachable_count':int(reach.sum()),'all_nonascending_reachable_fraction':float(reach.mean()),'geometry_pass':bool(geo_ok)},'base':base,'base_pass':base_ok,'files':files,'world':{'no_production_change':True,'rendered':False,'no_source_field':True}}
if base_ok:
 # Exactly one predeclared optional negative-only diagnostic, chosen before
 # knowing any fill result; select from slopes, never from desired pit count.
 rng=np.random.default_rng(20261225^0x57415445);centers=[];Yg,Xg=np.indices(H.shape);inside=(Yg>=2)&(Yg<N-2)&(Xg>=2)&(Xg<N-2);bg=(X[Xg]>divide(Y[Yg])).astype(int)
 for k in (0,1):
  elig=np.argwhere(inside&(bg==k)&(sl<=6.));count=0
  for i,j in elig[rng.permutation(len(elig))]:
   i=int(i);j=int(j)
   if any(max(abs(i-a),abs(j-bb))<3 for a,bb,amp,bas in centers):continue
   amp=float(rng.uniform(2.5,5.5));centers.append((i,j,amp,k));count+=1
   if count==9:break
  if count!=9:break
 if len(centers)!=18:
  ev['status']='HOLD_OPTIONAL_PREDECLARED_SUPPORT_NOT_FOUND_NO_REPAIR';ev['optional_center_count']=len(centers)
 else:
  a=np.zeros_like(H)
  for i,j,amp,k in centers:
   ds=((Yg-i)**2+(Xg-j)**2)/(1.1**2);mask=ds<1.;n=amp*(1.-ds[mask])**2
   assert np.all(a[mask]==0);a[mask]=n
  budget={'centers':centers,'radius_m':1.1*D,'max_lowering_m':float(a.max()),'support_cells':int(np.count_nonzero(a>0)),'support_fraction':float(np.mean(a>0)),'support_dual_fraction':float(W[a>0].sum()/W.sum()),'mean_lowering_dual_m':float(np.sum(W*a)/W.sum())}
  budget_ok=bool(budget['support_fraction']<=.012 and budget['support_dual_fraction']<=.012 and budget['mean_lowering_dual_m']<=.025 and budget['max_lowering_m']<=8.)
  ev['optional_budget']=budget;ev['optional_budget_pass']=budget_ok
  if not budget_ok:ev['status']='HOLD_OPTIONAL_BUDGET_NO_GEOMETRY_APPLIED'
  else:
   H1=H-a;assert np.all(H1<=H);assert np.array_equal(H1[a==0],H[a==0])
   opt,sl1,fill1,raw1,cond1=diagnostic(H1);a_actual=H-H1;d0=fill-H;d1=fill1-H1;tol=1e-12
   inequalities={'spill_monotonic_max_excess_m':float(np.max(fill1-fill)),'per_cell_bound_max_excess_m':float(np.max(d1-d0-a_actual)),'unchanged_cell_fill_max_increase_m':float(np.max((d1-d0)[a==0])),'weighted_mean_fill_le_lowering':bool(np.sum(W*d1)<=np.sum(W*a_actual)+tol),'no_filled_cells_outside_perturbation_support':bool(not np.any((d1>0)&(a==0))),'rounding_in_lowering_max_m':float(np.max(np.abs(a_actual-a)))}
   pass_bound=(inequalities['spill_monotonic_max_excess_m']<=tol and inequalities['per_cell_bound_max_excess_m']<=tol and inequalities['unchanged_cell_fill_max_increase_m']<=tol and inequalities['weighted_mean_fill_le_lowering'] and inequalities['no_filled_cells_outside_perturbation_support'])
   ev['status']='W0_BASE_AND_SHALLOW_STORAGE_METHOD_NUMERIC_PASS' if pass_bound else 'HOLD_OPTIONAL_MINIMAX_BOUND_NO_REPAIR'
   ev['optional']=opt;ev['optional_minimax_checks']=inequalities;ev['optional_minimax_pass']=bool(pass_bound)
   files.update({'optional_raw':save('optional-raw',H1),'optional_lowering':save('optional-lowering',a_actual),'optional_flood_diagnostic':save('optional-flood-diagnostic',fill1),'optional_raw_receiver':save('optional-raw-receiver',raw1),'optional_conditioned_receiver':save('optional-conditioned-receiver',cond1)})
ev['wall_s']=time.monotonic()-START;ev['within_30s']=ev['wall_s']<30
(OUT/'evidence.json').write_text(json.dumps(ev,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':ev['status'],'geometry':ev['geometry'],'base':ev['base'],'optional_budget':ev.get('optional_budget'),'optional':ev.get('optional'),'optional_minimax_checks':ev.get('optional_minimax_checks'),'wall_s':ev['wall_s']},indent=2,allow_nan=False),flush=True)
