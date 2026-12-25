from pathlib import Path
import numpy as np,json,math,time,hashlib,importlib.util,sys
p=Path(__file__).resolve().parent;s=p.parent/'terramesh-judea-dem-reference-private-20261225'
spec=importlib.util.spec_from_file_location('metrics',s/'metrics.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
D=m.D
def graph(h):
 n=h.shape[0];fill,f,order=m.flood(h);w=np.ones(n);w[[0,-1]]=.5;a=(w[:,None]*w[None,:]).ravel()*D**2
 for i in order[::-1]:
  if f[i]>=0:a[f[i]]+=a[i]
 ids=np.where((a>=250000)&(f>=0))[0];g=np.bincount(f[ids],minlength=n*n);active=a>=250000
 pre={}
 for i in ids:pre.setdefault(int(f[i]),[]).append(int(i))
 def xy(i):return np.array([i%n,i//n],float)*D
 seg=[];angles=[];orient=[]
 for i in ids:
  if g[i]==1:continue
  path=[int(i)];j=int(f[i])
  while True:
   path.append(j)
   if g[j]!=1 or f[j]<0:break
   j=int(f[j])
  if len(path)>=6:
   X=np.array([xy(k) for k in path]);length=np.linalg.norm(np.diff(X,axis=0),axis=1).sum();vec=X[-1]-X[0];chord=np.linalg.norm(vec)
   if chord>0:
    seg.append((length,chord,length/chord));orient.append(math.degrees(math.atan2(vec[1],vec[0]))%180)
 for j in np.flatnonzero(g>=2):
  incoming=[]
  for i in pre[int(j)]:
   # five edges upstream, not across previous junction
   steps=1;k=i
   while steps<5 and g[k]==1:
    k=pre[k][0];steps+=1
   if steps==5:incoming.append(xy(k)-xy(j))
  if len(incoming)<2:continue
  k=int(j);steps=0
  while steps<5 and f[k]>=0:
   k=int(f[k]);steps+=1
   if g[k]>1 and steps<5:break
  if steps<5:continue
  out=xy(k)-xy(j)
  if np.linalg.norm(out)==0:continue
  for i in range(len(incoming)):
   for q in range(i+1,len(incoming)):
    a1=incoming[i];a2=incoming[q];cos=np.dot(a1,a2)/(np.linalg.norm(a1)*np.linalg.norm(a2))
    angles.append(math.degrees(math.acos(np.clip(cos,-1,1))))
 z=np.array(seg);ang=np.array(angles);ori=np.array(orient);Q=[.1,.5,.9]
 return dict(segment_count=int(len(z)),sinuosity_p10_p50_p90=np.quantile(z[:,2],Q).tolist() if len(z) else None,length_m_p10_p50_p90=np.quantile(z[:,0],Q).tolist() if len(z) else None,junction_angle_count=int(len(ang)),incoming_angle_deg_p10_p50_p90=np.quantile(ang,Q).tolist() if len(ang) else None,chord_orientation_hist_22p5deg=(np.histogram(ori,bins=np.linspace(0,180,9))[0]/len(ori)).tolist() if len(ori) else None)
p0=p.parent/'terramesh-judea-controlled-20261225'
paths={k:s/(k+'-256.npy') for k in ('central','south-holdout','north-holdout')}
paths.update({'H0':p0/'H0.npy','T3':p0/'T3/recovered-input/H3.npy'})
if len(sys.argv)>1:paths['T5']=Path(sys.argv[1])
out={}
for k,v in paths.items():
 h=np.load(v,allow_pickle=False).astype(float)
 if h.shape==(640,640):h=h[192:448,192:448]
 assert h.shape==(256,256)
 out[k]=graph(h);print(k,out[k],flush=True)
(p/'evidence.json').write_text(json.dumps(out,indent=2))
