from pathlib import Path
import numpy as np,heapq,math,time,json,hashlib
N=65;M=N*N;D=8000/255;OFF=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(1,1));P=Path(__file__).resolve().parent;S=P.parent/'terramesh-judea-dem-reference-private-20261225'
weights=np.zeros(M,dtype=np.int64);adj=[[] for _ in range(M)]
for y in range(N-1):
 for x in range(N-1):
  a=y*N+x;b=a+1;d=a+N;c=d+1
  for i in (a,b,c,a,c,d):weights[i]+=1
for i in range(M):
 y,x=divmod(i,N)
 for dy,dx in OFF:
  if 0<=y+dy<N and 0<=x+dx<N:adj[i].append(((y+dy)*N+x+dx,math.hypot(dy,dx)*D,dy,dx))
boundary=np.array([min(divmod(i,N))==0 or max(divmod(i,N))==N-1 for i in range(M)])
assert weights.sum()==24576
def route(h):
 r=np.full(M,-1,dtype=np.int64)
 for i in np.flatnonzero(~boundary):
  best=0.
  for j,l,_,_ in adj[i]:
   s=(h[i]-h[j])/l
   if s>best:best=s;r[i]=j
 return r
def flow(h,r,order):
 a=weights.copy();exits=boundary.copy()
 pos=np.empty(M,dtype=np.int64);pos[order]=np.arange(M);ids=np.flatnonzero(r>=0);assert np.all(pos[r[ids]]<pos[ids])
 for i in order:
  if r[i]>=0:exits[i]=exits[r[i]]
 for i in order[::-1]:
  if r[i]>=0:a[r[i]]+=a[i]
 assert a[r<0].sum()==weights.sum()
 out={}
 for th in (250000,1000000):
  ids=np.flatnonzero((r>=0)&(a*8000.0**2>=th*6*255**2));dr=r[ids]//N-ids//N;dc=r[ids]%N-ids%N;l=D*np.hypot(dr,dc);total=float(l.sum());indeg=np.bincount(r[ids],minlength=M)
  out[str(th)]={'density_km_km2':total*1000/(D*(N-1))**2,'branches':int(np.count_nonzero(indeg>=2)),'length_fractions':{'NS':float(l[dc==0].sum()/total) if total else None,'EW':float(l[dr==0].sum()/total) if total else None,'same_sign_diag':float(l[dr*dc>0].sum()/total) if total else None,'opposite_sign_diag':float(l[dr*dc<0].sum()/total) if total else None}}
 return {'outlet_fraction':float(weights[exits].sum()/weights.sum()),'stops':int(np.count_nonzero((r<0)&~boundary)),'streams':out}
def calc(H):
 h=H.ravel().astype(float);raw=flow(h,route(h),np.argsort(h,kind='stable'));fill=h.copy();vis=boundary.copy();parent=np.full(M,-1,dtype=np.int64);heap=[(float(h[i]),int(i)) for i in np.flatnonzero(vis)];heapq.heapify(heap);order=[]
 while heap:
  z,i=heapq.heappop(heap);order.append(i)
  for j,_,_,_ in adj[i]:
   if not vis[j]:vis[j]=True;parent[j]=i;fill[j]=max(z,float(h[j]));heapq.heappush(heap,(float(fill[j]),j))
 assert len(order)==M
 r=route(fill);missing=(r<0)&~boundary;r[missing]=parent[missing]
 cond=flow(fill,r,np.asarray(order));assert cond['stops']==0 and cond['outlet_fraction']==1.
 z=fill-h;return {'raw':raw,'conditioned':cond,'fill_fraction':float(np.mean(z>0)),'dual_mean_depth_not_true_PL_volume':float(np.dot(weights,z)/weights.sum()),'max_depth':float(z.max())}
start=time.monotonic();windows=[]
for reg in ('central','south-holdout','north-holdout'):
 f=S/(reg+'-256.npy');h=np.load(f,allow_pickle=False)
 for u in (0,95,191):
  for v in (0,95,191):
   r=calc(h[u:u+N,v:v+N]);r.update(region=reg,row=u,col=v,source_sha256=hashlib.sha256(f.read_bytes()).hexdigest());windows.append(r)
summary={}
for th in ('250000','1000000'):
 for k in ('density_km_km2','branches'):
  summary[f'{th}_{k}']=np.quantile([r['conditioned']['streams'][th][k] for r in windows],[0,.1,.5,.9,1]).tolist()
 for k in ('NS','EW','same_sign_diag','opposite_sign_diag'):
  a=[r['conditioned']['streams'][th]['length_fractions'][k] for r in windows if r['conditioned']['streams'][th]['length_fractions'][k] is not None]
  summary[f'{th}_{k}']={'n':len(a),'q':np.quantile(a,[0,.1,.5,.9,1]).tolist()}
summary['raw_outlet']=np.quantile([r['raw']['outlet_fraction'] for r in windows],[0,.1,.5,.9,1]).tolist()
summary['fill_fraction']=np.quantile([r['fill_fraction'] for r in windows],[0,.1,.5,.9,1]).tolist()
result={'scope':'source-only fixed PL six-edge graph proxy with triangle area weights; no raw paths, no volumetric PL fill claim','summary':summary,'windows':windows,'elapsed_s':time.monotonic()-start}
(P/'evidence.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
print(json.dumps(summary,indent=2),result['elapsed_s'])
