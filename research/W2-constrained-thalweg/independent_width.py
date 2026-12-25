import numpy as np, math,json,time
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
p=Path('terramesh-w2-constrained-thalweg-private-20261225');s=time.monotonic()
E=json.loads((p/'evidence.json').read_text());D=E['dx_m'];N=65
v=np.load(p/'vertices-f32.npy',allow_pickle=False).astype(float);faces=np.load(p/'faces.npy',allow_pickle=False)
xy=v[:,:2];Z=v[:,2];xs=xy[:N,0];ys=xy[::N,1];by=defaultdict(list)
for a in faces:
 ii=[divmod(int(q),N) for q in a];by[min(z[0] for z in ii),min(z[1] for z in ii)].append(a)
def evalpl(q):
 i=np.searchsorted(ys,q[1],side='right')-1;j=np.searchsorted(xs,q[0],side='right')-1;assert 0<=i<N-1 and 0<=j<N-1
 hits=[]
 for face in by[i,j]:
  a,b,c=v[face];r=np.linalg.solve(np.stack((b[:2]-a[:2],c[:2]-a[:2]),axis=1),q-a[:2]);w=np.r_[1-r.sum(),r]
  if np.min(w)>=-1e-10:hits.append(float(w@v[face,2]))
 assert hits and max(hits)-min(hits)<1e-8
 return hits[0]
# Independent exact area-mass accumulator; threshold eligibility verified from stored receiver graph.
P=F(float(D));Horder=np.argsort(-Z,kind='stable').tolist()
for k in ['D8','PL']:
 f=np.load(p/(k.lower()+'-conditioned-receiver-f32.npy'),allow_pickle=False)
 if k=='D8':area=[P*P*F(1 if r in (0,N-1) and c in (0,N-1) else 2 if r in (0,N-1) or c in (0,N-1) else 4,4) for r in range(N) for c in range(N)]
 else:
  area=[F(0)]*len(v)
  for t in faces:
   a,b,c=[tuple(map(F,v[q,:2])) for q in t];a0=((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))/6
   for q in t:area[q]+=a0
 acc=area.copy()
 for i in Horder:
  j=int(f[i])
  if j>=0:
   assert Z[i]>Z[j];acc[j]+=acc[i]
 assert sum(acc[i] for i in range(len(f)) if f[i]<0)==sum(area)
 elig=[i for i,j in enumerate(f) if j>=0 and acc[i]>=250000]
 pred=defaultdict(list)
 for i in elig:pred[int(f[i])].append(i)
 widths=[];rises=[];num=0
 for i in elig:
  u=d=i
  for step in range(5):
   if len(pred[u])!=1 or f[d]<0 or len(pred[d])!=1:break
   u=pred[u][0];d=int(f[d])
  else:
   tang=xy[d]-xy[u];nn=np.linalg.norm(tang)
   if nn==0:continue
   normal=np.array([-tang[1],tang[0]])/nn;points=xy[i]+np.arange(-8,9)[:,None]*D*normal
   if (points[:,0]<=xs[0]+1e-9).any() or (points[:,0]>=xs[-1]-1e-9).any() or (points[:,1]<=ys[0]+1e-9).any() or (points[:,1]>=ys[-1]-1e-9).any():continue
   z=np.array([evalpl(q)-Z[i] for q in points]);assert abs(z[8])<1e-8
   sides=[z[7::-1],z[9:]];rises.extend([[a[1],a[4],a[7]] for a in sides]);num+=1;w=[]
   for a in sides:
    for j,h in enumerate(a):
     if h>=5:
      lo=a[j-1] if j else 0;w.append(D*(j+(5-lo)/(h-lo)));break
   if len(w)==2:widths.append(sum(w))
 res=E['results']['f32'][k]['conditioned_cross_sections' if k=='PL' else 'conditioned_cross_sections_on_actual_F']
 assert num==res['eligible_profiles'] and len(widths)==res['both_sides_5m_count']
 med=float(np.median(widths));rise=np.median(rises,axis=0);assert abs(med-res['five_m_width_p10_p50_p90'][1])<1e-8
 print(k,'profiles',num,'both5',len(widths),'width50',med,'rises50',rise.tolist(),'mass-area exact sum',str(sum(area)),'width gate',85<=med<=113 and 5.96<=rise[0]<=9.30,flush=True)
print('readback width wall',time.monotonic()-s)
