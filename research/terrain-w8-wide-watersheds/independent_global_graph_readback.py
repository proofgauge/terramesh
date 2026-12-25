import pathlib,json,hashlib,math,time
from fractions import Fraction as Q
from collections import Counter
import numpy as np
p=pathlib.Path("terramesh-w8-wide-watersheds-private-20261225");sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
summary=json.loads((p/"run-summary.json").read_text());G=[d for d in json.loads((p/"global-graphs.json").read_text()) if d is not None]
N=257;M=N*N;dx=31.25;I=np.arange(M);row=I//N;col=I%N;boundary=(row==0)|(row==N-1)|(col==0)|(col==N-1);inside=I[~boundary]
manifest={}
def read(name,dtype):
 f=p/name;manifest[name]=sha(f);d=np.fromfile(f,dtype=dtype);assert len(d)==M;return d
for f in ["PLAN.md","spec.json","probe.cpp","run-summary.json","global-graphs.json","global-faces.npy","global-coarse-V-f64.npy","diagnostics.py","diagnostics-readback-key-failed.py"]:
 manifest[f]=sha(p/f)
h0=read("initial.bin","<f8");co=read("coarse-final.bin","<f8");fi=read("fine-final.bin","<f8")
for h in (h0,co,fi):assert np.isfinite(h).all() and min(h)>=0 and max(h)<=100.5 and np.array_equal(h[boundary].view("u8"),np.zeros(boundary.sum(),dtype="u8"))
dr=co-fi;RMS=float(np.sqrt(np.mean(dr*dr)));mx=float(np.max(abs(dr)));assert abs(RMS-summary["same_time_rms_difference_m"])<1e-12 and mx==summary["same_time_max_difference_m"] and RMS<=2 and mx>10 and summary["time_sensitivity_pass"]==False
imax=int(np.argmax(abs(dr)));print("hard HOLD",RMS,mx,"witness rc",divmod(imax,N),"coarse/fine",co[imax],fi[imax])
# Stored coarse V/F only. Fixed nominal graph coordinates exact multiples of dyadic dx.
F=np.load(p/"global-faces.npy",allow_pickle=False);V=np.load(p/"global-coarse-V-f64.npy",allow_pickle=False)
assert V.shape==(M,3) and F.shape==(131072,3) and np.array_equal(V[:,2].view("u8"),co.view("u8"))
assert np.array_equal(V[:,0],col*dx) and np.array_equal(V[:,1],row*dx) and np.isfinite(V).all()
a=I.reshape(N,N)[:-1,:-1].ravel();expected=np.stack([np.column_stack([a,a+1,a+N+1]),np.column_stack([a,a+N+1,a+N])],axis=1).reshape(-1,3)
assert np.array_equal(F,expected)
xy=V[:,:2];ed=np.sort(np.concatenate([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]),axis=1);ud,ct=np.unique(ed,axis=0,return_counts=True)
assert Counter(ct)=={1:4*(N-1),2:len(ct)-4*(N-1)} and M-len(ud)+len(F)==1
print("stored coarse geometry",M,len(F),len(ud),"boundary",sum(ct==1),"exact face area",Q(15625,32),"domain",Q(64000000))
# Independent exact integer base area weights two conventions, from saved F for actual PL.
wd8=(np.where((row==0)|(row==N-1),1,2)*np.where((col==0)|(col==N-1),1,2)).astype(np.int64)
wpl=np.bincount(F.ravel(),minlength=M).astype(np.int64)
assert Q(int(wd8.sum())*15625,64)==Q(int(wpl.sum())*15625,96)==64000000
q0=Q(15625,64);q1=Q(15625,96)
assert Q.from_float(float(dx))==Q(125,4)
def near(h,pl):
 # C++ direction order, compare all stored downhill receiver grades with represented h.
 dirs=[(-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1)]
 best=np.zeros(len(inside));dest=np.full(len(inside),-1,dtype=np.int64)
 for rr,cc in dirs:
  if pl and rr*cc<0:continue
  j=inside+rr*N+cc;sl=(h[inside]-h[j])/(dx*(math.sqrt(2) if rr*cc else 1.))
  k=sl>best;best[k]=sl[k];dest[k]=j[k]
 return dest,best
# Area and Strahler independent loop on saved verified rank order, no terrain/route generation.
def sum_mass(w,dest,rev):
 a=w.copy()
 for j in rev:
  k=dest[j]
  if k>=0:a[k]+=a[j]
 return a
def strahler(a,dest,rev,den,th):
 active=a*15625>=th*den;out=np.zeros(M,np.int32);vmax=np.zeros(M,np.int32);count=np.zeros(M,np.int32)
 for j in rev:
  if active[j]:
   v=1 if vmax[j]==0 else vmax[j]+int(count[j]>=2);out[j]=v;k=dest[j]
   if k>=0:
    assert active[k]
    if v>vmax[k]:vmax[k]=v;count[k]=1
    elif v==vmax[k]:count[k]+=1
 return out,active
# Central crop inside-weight graph aggregation only, no crop routing or eligibility conclusion.
clip=(row>=96)&(row<=160)&(col>=96)&(col<=160);strict=(row>96)&(row<160)&(col>96)&(col<160)
cw8=np.zeros(M,np.int64);cw8[clip]=np.where((row[clip]==96)|(row[clip]==160),1,2)*np.where((col[clip]==96)|(col[clip]==160),1,2)
keep=(clip[F]).all(1);cwpl=np.bincount(F[keep].ravel(),minlength=M).astype(np.int64)
assert Q(int(cw8.sum())*15625,64)==Q(int(cwpl.sum())*15625,96)==4000000
for rec in G:
 name=rec["name"];typ,prec,con,mode=name.split("-");h=co if typ=="coarse" else fi
 if prec=="f32":h=h.astype(np.float32).astype(float)
 pl=con=="PL";virtual=mode=="virtual";w=wpl if pl else wd8;den=96 if pl else 64
 dest=read(name+"-receiver.i32","<i4").astype(np.int64);order=read(name+"-order.i32","<i4").astype(np.int64);saved=read(name+"-accum_units.i32","<i4");s0=read(name+"-strahler025.i32","<i4");s1=read(name+"-strahler1.i32","<i4")
 Fh=read(name+"-fill.bin","<f8") if virtual else h
 assert np.all((dest>=-1)&(dest<M)) and np.all(dest[boundary]==-1) and np.array_equal(np.sort(order),I)
 rank=np.empty(M,np.int64);rank[order]=I;has=dest>=0;ii=I[has];j=dest[has]
 assert np.all(rank[j]<rank[ii]) and np.all(Fh[ii]>=Fh[j]) and np.all(Fh>=h)
 ddy=row[j]-row[ii];ddx=col[j]-col[ii];assert np.all(np.maximum(abs(ddy),abs(ddx))==1)
 if pl:assert np.all(ddy*ddx>=0)
 else:co_non=int(np.count_nonzero(ddy*ddx<0))
 best,sl=near(Fh,pl)
 if virtual:
  good=best>=0;assert np.array_equal(dest[inside[good]],best[good]) and np.all(dest[inside]>=0) and np.all(Fh[inside[~good]]==Fh[dest[inside[~good]]])
  # Local exact minmax Bellman lower bound, plus observed outlet paths gives global minimal spill level.
  for rr,cc in [(-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1)]:
   if pl and rr*cc<0:continue
   neighbor=inside+rr*N+cc;assert np.all(Fh[inside]<=np.maximum(h[inside],Fh[neighbor]))
  assert np.array_equal(Fh[boundary],h[boundary]) and np.all(np.diff(Fh[order])>=0)
 else:
  assert np.all(h[ii]>h[j]) and np.array_equal(dest[inside],best) and np.array_equal(order,np.lexsort((I,h)))
 a=sum_mass(w,dest,order[::-1]);assert np.array_equal(a,saved)
 assert a[dest<0].sum()==w.sum()
 # Actual outlet contribution is sum of terminal accumulations on boundary, no redistribution.
 out=int(a[boundary].sum());assert abs(out/int(w.sum())-rec["outlet_fraction"])<1e-15
 pit=int(np.sum((dest<0)&~boundary));assert pit==rec["interior_stops"] and (not virtual or pit==0)
 depth=Fh-h;mean=float(np.dot(depth,w)/w.sum()) if pl else float(depth.mean())
 assert abs(np.mean(depth>0)-rec["storage_changed_fraction"])<1e-15 and abs(mean-rec["storage_mean_m"])<1e-12 and float(depth.max())==rec["storage_max_m"]
 info=[]
 for th,ss in [(250000,s0),(1000000,s1)]:
  s,active=strahler(a,dest,order[::-1],den,th);assert np.array_equal(s,ss)
  routed=active&has;d=dest[routed];I2=I[routed];diag=(row[I2]!=row[d])&(col[I2]!=col[d]);length=dx*(np.count_nonzero(~diag)+math.sqrt(2)*np.count_nonzero(diag))
  indeg=np.bincount(d,minlength=M);branch=int(np.count_nonzero(indeg>=2));rec0=rec["streams"][str(th)]
  assert branch==rec0["branches"] and int(s.max())==rec0["strahler"] and abs(length-rec0["length_m"])<=1e-7 and abs(length*1000/64000000-rec0["density_km_km2"])<1e-10
  info.append((th,branch,int(s.max())))
 print(name,"pit",pit,"outlet",out/int(w.sum()),"area total",Q(int(w.sum())*15625,den),"streams",info,"nonPL_edges",0 if pl else co_non)
 if typ=="fine" and prec=="f32":
  cw=cwpl if pl else cw8;ca=sum_mass(cw,dest,order[::-1]);ext=a-ca;assert np.all(ext>=0) and ca[dest<0].sum()==cw.sum()
  for th in (250000,1000000):
   rawsel=(a*15625>=th*den)&strict&has;insel=ca*15625>=th*den
   n=int(rawsel.sum());trans=int((rawsel&~insel).sum());qa=float(np.max(ext[strict]))*15625/den
   print("central parent-only diagnostic",name,th,"active global strict inside",n,"lost without exterior area",trans,"max exterior m2",qa)
# Hash all readback files deterministically without transferring raw data.
digest=hashlib.sha256("".join(k+" "+manifest[k]+"\n" for k in sorted(manifest)).encode()).hexdigest()
print("manifest aggregate",len(manifest),digest,"global graph records",len(G),"HOLD unchanged")
assert len(G)==16
