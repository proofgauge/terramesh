"""Diagnostic only: source-derived aggregate terrain stats, never output geometry.
Strict raw D8 and independent priority-flood conditioned flow are distinct.
"""
from pathlib import Path
import json,hashlib,heapq,time,math
import numpy as np
from scipy.ndimage import label, maximum_filter, minimum_filter
from scipy.stats import wasserstein_distance
P=Path(__file__).resolve().parent;D=8000./255.
NB=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1))
def boundary(n):
 e=np.zeros((n,n),bool);e[[0,-1],:]=True;e[:,[0,-1]]=True;return e
def route(H):
 n=H.shape[0];ids=np.arange(n*n).reshape(n,n)
 best=np.zeros(H.shape);dest=np.full(H.shape,-1,np.int64)
 for di,dj in NB:
  i=slice(max(0,-di),min(n,n-di));j=slice(max(0,-dj),min(n,n-dj))
  ii=slice(max(0,di),min(n,n+di));jj=slice(max(0,dj),min(n,n+dj))
  s=(H[i,j]-H[ii,jj])/(D*math.hypot(di,dj));better=s>best[i,j]
  best[i,j][better]=s[better];dest[i,j][better]=ids[ii,jj][better]
 dest[boundary(n)]=-1
 return dest.ravel()
def flow_metrics(f,H,order):
 n=H.shape[0];h=H.ravel();e=boundary(n).ravel()
 # order receiver before donor, both raw strict and conditioned.
 idx=np.empty(n*n,np.int64);idx[order]=np.arange(n*n)
 q=np.where(f>=0)[0];assert np.all(idx[f[q]]<idx[q])
 w=np.ones(n);w[[0,-1]]=.5;area=(w[:,None]*w[None,:]).ravel()*D*D
 flags=e.copy();a=area.copy()
 for i in order:
  if f[i]>=0:flags[i]=flags[f[i]]
 for i in order[::-1]:
  if f[i]>=0:a[f[i]]+=a[i]
 assert abs(a[f<0].sum()-area.sum())/area.sum()<1e-11
 deg=np.bincount(f[q],minlength=n*n)
 ret=dict(raw_or_conditioned_outlet_area_fraction=float(area[flags].sum()/area.sum()),outlet_cell_fraction=float(flags.mean()),interior_stops=int(np.count_nonzero((f<0)&~e)),branch_cells=int(np.count_nonzero(deg>=2)),pit_area_m2=float(a[(f<0)&~e].sum()),area_m2=float(area.sum()),max_accum_m2=float(a.max()),stream_thresholds={})
 # stream graph metrics at fixed accumulated dual-cell area.
 length=np.hypot(q//n-f[q]//n,q%n-f[q]%n)*D
 for thresh in (250000.,1000000.,4000000.):
  active=a>=thresh
  streams=q[active[q]];g=np.bincount(f[streams],minlength=n*n)
  mx=np.zeros(n*n,int);ct=np.zeros(n*n,int);strahler=np.zeros(n*n,int)
  for i in order[::-1]:
   if not active[i]:continue
   val=1 if mx[i]==0 else mx[i]+(ct[i]>=2)
   strahler[i]=val
   j=f[i]
   if j>=0:
    assert active[j]
    if val>mx[j]:mx[j]=val;ct[j]=1
    elif val==mx[j]:ct[j]+=1
  length_km=float(length[active[q]].sum()/1000)
  ret['stream_thresholds'][str(int(thresh))]=dict(length_km=length_km,drainage_density_km_per_km2=length_km/(area.sum()/1e6),confluence_cells=int(np.count_nonzero(g>=2)),source_nodes=int(np.count_nonzero(active & (g==0))),max_strahler=int(strahler.max()))
 return ret
def flood(h):
 n=h.shape[0];a=h.ravel();fill=a.copy();vis=boundary(n).ravel().copy();parents=np.full(n*n,-1,np.int64)
 heap=[(float(a[i]),int(i)) for i in np.flatnonzero(vis)];heapq.heapify(heap);order=[]
 while heap:
  z,i=heapq.heappop(heap);order.append(i);r,c=divmod(i,n)
  for di,dj in NB:
   y,x=r+di,c+dj
   if 0<=y<n and 0<=x<n:
    j=y*n+x
    if not vis[j]:
     vis[j]=True;parents[j]=i;fill[j]=max(z,float(a[j]));heapq.heappush(heap,(float(fill[j]),j))
 assert len(order)==n*n and np.all(fill>=a)
 order=np.asarray(order,np.int64)
 dest=route(fill.reshape(n,n));missing=(dest<0)&~boundary(n).ravel()
 dest[missing]=parents[missing];assert np.all(dest[missing]>=0)
 # Positive descending neighbor has earlier heap order; equal-valued
 # fallback uses visited parent. No epsilon forced slopes.
 return fill.reshape(n,n),dest,order
def surface(h):
 assert h.ndim==2 and h.shape[0]==h.shape[1] and np.isfinite(h).all()
 lo=float(h.min());hi=float(h.max());grad=np.gradient(h,D,edge_order=2)
 sl=np.degrees(np.arctan(np.hypot(*grad)))
 dxx=np.gradient(grad[0],D,axis=0,edge_order=2);dyy=np.gradient(grad[1],D,axis=1,edge_order=2)
 lap=dxx+dyy
 # source diagnostic: near-flat contiguous cells, not water detection.
 nearflat=sl<.5;L,k=label(nearflat);counts=np.bincount(L.ravel());counts[0]=0
 mx=int(counts.max()) if len(counts) else 0
 locrel={}
 for rad in (5,16,32):
  sz=rad*2+1;z=maximum_filter(h,sz,mode='nearest')-minimum_filter(h,sz,mode='nearest')
  locrel[str(rad)]=np.quantile(z,[.1,.5,.9]).tolist()
 return dict(relief_m=hi-lo,height_m_p0_p10_p50_p90_p100=np.quantile(h,[0,.1,.5,.9,1]).tolist(),hyps_integral=float((h.mean()-lo)/(hi-lo)) if hi>lo else None,
             slope_deg_p10_p50_p90_p99_max=np.quantile(sl,[.1,.5,.9,.99,1]).tolist(),slope_hist_fraction=(np.histogram(sl,bins=[0,5,10,20,30,40,60,90])[0]/sl.size).tolist(),
             laplacian_per_m_p10_p50_p90=np.quantile(lap,[.1,.5,.9]).tolist(),local_relief_m_p10_p50_p90=locrel,
             nearflat_lt0p5deg_fraction=float(nearflat.mean()),largest_4connected_nearflat_component_cells=mx),sl
def main():
 srcs={}
 for name in ('central','south-holdout','north-holdout'):
  srcs[name+'-256']=(P/(name+'-256.npy'));srcs[name+'-384']=(P/(name+'-384.npy'))
 p0=P.parent/'terramesh-judea-controlled-20261225'
 srcs['synthetic-H0']=p0/'H0.npy';srcs['synthetic-T3']=p0/'T3/recovered-input/H3.npy'
 out={};slopes={};begin=time.monotonic()
 for name,path in srcs.items():
  h=np.load(path,allow_pickle=False).astype(np.float64)
  assert np.all(h!=-32768)
  s,sl=surface(h);slopes[name]=sl
  raw=route(h);order=np.argsort(h.ravel(),kind='stable');r=flow_metrics(raw,h,order)
  fill,dest,ord2=flood(h);c=flow_metrics(dest,fill,ord2)
  diff=fill-h
  assert c['interior_stops']==0 and c['raw_or_conditioned_outlet_area_fraction']>.999999
  out[name]=dict(source_npy_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),grid=list(h.shape),dx_m=D,surface=s,raw_d8=r,conditioned_d8=c,
                 priority_flood_fill=dict(changed_cell_fraction=float(np.mean(diff>0)),max_fill_m=float(diff.max()),mean_fill_m=float(diff.mean()),p99_fill_m=float(np.quantile(diff,.99))))
  print(name, 'relief',round(s['relief_m'],1),'slope med/p90',s['slope_deg_p10_p50_p90_p99_max'][1:3],'raw outlet/pit',r['raw_or_conditioned_outlet_area_fraction'],r['interior_stops'],'fill',out[name]['priority_flood_fill'],flush=True)
 for name in ("synthetic-H0","synthetic-T3"):
  out[name]['slope_wasserstein_deg_vs_refs']={k:float(wasserstein_distance(slopes[name].ravel(),slopes[k].ravel())) for k in ('central-256','south-holdout-256','north-holdout-256')}
 (P/'metrics.json').write_text(json.dumps(dict(method='raw strict D8 versus separately priority-flood closed-boundary parent routing; no source terrain copied',wall_s=time.monotonic()-begin,results=out),indent=2,allow_nan=False))
if __name__=='__main__': main()
