from pathlib import Path
import json,numpy as np,importlib.util
p=Path(__file__).resolve().parent;s=p.parent/'terramesh-judea-dem-reference-private-20261225'
spec=importlib.util.spec_from_file_location('m',s/'metrics.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
def height(h,x,y):
 i=np.floor(x).astype(int);j=np.floor(y).astype(int);u=x-i;v=y-j
 assert np.all(i>=0)&np.all(j>=0)&np.all(i<len(h)-1)&np.all(j<len(h)-1)
 z0=h[j,i];z1=h[j,i+1];z2=h[j+1,i+1];z3=h[j+1,i]
 return np.where(v<=u,z0+(z1-z0)*u+(z2-z1)*v,z0+(z2-z3)*u+(z3-z0)*v)
def stat(h):
 n=len(h);D=m.D;fill,f,order=m.flood(h)
 w=np.ones(n);w[[0,-1]]=.5;area=(w[:,None]*w[None,:]).ravel()*D*D
 a=area.copy()
 for i in order[::-1]:
  if f[i]>=0:a[f[i]]+=a[i]
 active=(a>=250000)
 q=np.where(active&(f>=0))[0];in_deg=np.bincount(f[q],minlength=n*n)
 pre={}
 for i in q:pre.setdefault(int(f[i]),[]).append(int(i))
 ds=[];height5=[];width=[];asym=[];first5=[]
 xy=lambda j:np.array([j%n,j//n],float)
 for i in q:
  if in_deg[i]!=1 or f[i]<0:continue
  up=dn=int(i);ok=True
  for k in range(5):
   if in_deg[up]!=1 or f[dn]<0 or in_deg[dn]!=1:ok=False;break
   up=pre[up][0];dn=int(f[dn])
  if not ok:continue
  tangent=xy(dn)-xy(up);L=np.linalg.norm(tangent)
  if L==0:continue
  per=np.array([-tangent[1],tangent[0]])/L;c=xy(i)
  pts=c[None,:]+np.arange(-8,9)[:,None]*per[None,:]
  if (pts<1e-9).any() or (pts>=n-1-1e-9).any():continue
  z=height(h,pts[:,0],pts[:,1])-h[i//n,i%n]
  Lz=z[7::-1];Rz=z[9:]
  ds.append(np.stack((Lz,Rz)))
  def dist(q):
   hit=np.where(q>=5.)[0]
   if not len(hit):return None
   j=hit[0];low=q[j-1] if j else 0.;high=q[j]
   return (j+(5.-low)/(high-low))*D
  l=dist(Lz);r=dist(Rz)
  if l is not None and r is not None:
   width.append(l+r);asym.append(abs(l-r)/(l+r))
   first5.append([l,r])
 if not ds:return {'n':0}
 z=np.stack(ds)
 out=dict(n=len(z),two_sided_5m_count=len(width),two_sided_fraction=len(width)/len(z),rise_by_distance_m={},five_m_width_p10_p50_p90=np.quantile(width,[.1,.5,.9]).tolist() if width else None,asymmetry_p50=float(np.median(asym)) if asym else None)
 for j in (1,4,7):
  s=z[:,:,j].ravel();out['rise_by_distance_m'][str((j+1)*D)]=np.quantile(s,[.1,.5,.9]).tolist()
 return out
p0=p.parent/'terramesh-judea-controlled-20261225';src={k:s/(k+'-256.npy') for k in ('central','south-holdout','north-holdout')};src.update({'H0':p0/'H0.npy','T3':p0/'T3/recovered-input/H3.npy','T5-rejected':p.parent/'terramesh-domain-spl-private-20261225/actual/final.npy'})
out={}
for k,path in src.items():
 h=np.load(path,allow_pickle=False).astype(float)
 if h.shape==(640,640):h=h[192:448,192:448]
 out[k]=stat(h);print(k,out[k],flush=True)
(p/'evidence.json').write_text(json.dumps(out,indent=2))
