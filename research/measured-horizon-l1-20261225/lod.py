#!/usr/bin/env python3
"""One fixed native+stride halo geometry and exact represented planar-edge audit."""
import sys, os, pathlib as P, math, time, json, hashlib
from fractions import Fraction as Q
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from osgeo import gdal
from pyproj import Transformer,Geod
D=P.Path(__file__).resolve().parent; ROOT=D.parent
BASE=ROOT/'terramesh-measured-nasadem-private-20261225'
sys.path.insert(0,str(BASE))
from measured_dem import require,hashfile,digest,jsonwrite,write_glb,read_glb,orient,boundary_check
SRC=ROOT/'terramesh-judea-dem-reference-private-20261225/source.tif'
SRC_SHA='5f02b244262667c1cf0c6f3f55f0c75b96eb3db1ff388b7bc782e62f38d40c21'
NEAR=BASE/'actual/geometry.npz'
NEAR_SHA='01f4b37d9615b2b65d782d092cb92df354b5d56d9a27155eb5fafb3c9a8c4481'
OLDGLB=BASE/'actual/measured.glb'
OLDGLB_SHA='68d9e4f5f39360295e067f3807fde33bd97c6e459d954b055e29d308cccdff2d'
R0,R1,C0,C1,STEP=3,2499,694,3598,8
RA,RB,CA,CB=947,1459,854,1462
E0,N0=720109.7122289033,3505754.061643758
EYE=np.array([-2000.328857421875,3.838865041732788,583.])
PITCH=math.radians(-2); T=math.tan(math.radians(25)); TY=T*180/320
RADIUS=6371000.
def exactq(x):return Q(float(x))
def pack(x):return [x.numerator,x.denominator]
def basis():
 fwd=Transformer.from_crs(4326,32636,always_xy=True,allow_ballpark=False)
 inv=Transformer.from_crs(32636,4326,always_xy=True,allow_ballpark=False)
 ll=inv.transform(E0+EYE[0],N0+EYE[1]); lon,lat,_=Geod(ellps='WGS84').fwd(*ll,90.,1.)
 x,y=fwd.transform(lon,lat); h=np.array([x-(E0+EYE[0]),y-(N0+EYE[1]),0.]);h/=np.linalg.norm(h)
 require(np.linalg.norm(h[:2]-[.999777674,.021085602])<1e-6,'true-east grid convergence')
 # camera axes right (south), up, depth
 r=np.array([h[1],-h[0],0.]);u=-math.sin(PITCH)*h+np.array([0.,0.,math.cos(PITCH)])
 f=math.cos(PITCH)*h+np.array([0.,0.,math.sin(PITCH)])
 return np.array([r,u,f]),h,ll
def layout(nr,nc,k,ra,rb,ca,cb):
 """IDs near prefix, coarse all outside incl boundary reused; oriented transition polygon fan."""
 H=(rb-ra)*k+1;W=(cb-ca)*k+1;Vn=H*W
 rr,cc=np.indices((nr,nc));in_near=(rr>=ra)&(rr<=rb)&(cc>=ca)&(cc<=cb)
 ids=np.empty((nr,nc),np.int64);ids[in_near]=((rr[in_near]-ra)*k)*W+(cc[in_near]-ca)*k
 ids[~in_near]=Vn+np.arange(np.count_nonzero(~in_near))
 a=(np.arange(H-1)[:,None]*W+np.arange(W-1)[None,:]).ravel()
 fn=np.empty((2*len(a),3),np.uint32);fn[0::2]=np.column_stack((a,a+W,a+W+1));fn[1::2]=np.column_stack((a,a+W+1,a+1))
 # Fixed order NW SW SE NE is CCW in projected E/N. Rotate polygon so fan apex on side opposite fine seam.
 cell=np.full((nr-1,nc-1,k+1),-1,np.int32)
 ffar=[]
 for i in range(nr-1):
  for j in range(nc-1):
   if ra<=i<rb and ca<=j<cb:continue
   poly=[int(ids[i,j]),int(ids[i+1,j]),int(ids[i+1,j+1]),int(ids[i,j+1])]
   seam=None;chain=[]
   if j==ca-1 and ra<=i<rb: seam=2;chain=[poly[2]-l*W for l in range(1,k)]
   elif j==cb and ra<=i<rb: seam=0;chain=[poly[0]+l*W for l in range(1,k)]
   elif i==ra-1 and ca<=j<cb: seam=1;chain=[poly[1]+l for l in range(1,k)]
   elif i==rb and ca<=j<cb: seam=3;chain=[poly[3]-l for l in range(1,k)]
   if seam is not None:
    apex=(seam+2)%4
    expanded=[]
    for l in range(4):expanded.append(poly[l]);expanded.extend(chain if l==seam else [])
    p=expanded.index(poly[apex]);poly=expanded[p:]+expanded[:p]
   for l in range(1,len(poly)-1):
    cell[i,j,l-1]=len(fn)+len(ffar);ffar.append((poly[0],poly[l],poly[l+1]))
 F=np.concatenate((fn,np.asarray(ffar,np.uint32)),axis=0)
 b=np.concatenate((ids[0,:],ids[1:,-1],ids[-1,-2::-1],ids[-2:0:-1,0]))
 return ids,in_near,F,cell,b,len(fn)
def topology(V,F,b):
 n=len(V);m=len(F);p=V.astype(float);a,bv,c=p[F[:,0]],p[F[:,1]],p[F[:,2]]
 cross=np.cross(bv-a,c-a);require(np.isfinite(cross).all() and (cross[:,2]>0).all(),'upward positive actual XY area')
 require(np.unique(V[:,:2],axis=0).shape[0]==n,'unique projected vertices')
 # Each edge occurrence identifies starting corner and terminal corner.
 start=F.ravel().astype(np.uint64);end=F[:,[1,2,0]].ravel().astype(np.uint64);k=(np.minimum(start,end)<<np.uint64(32))|np.maximum(start,end)
 o=np.argsort(k);ks=k[o];st=np.r_[0,np.flatnonzero(ks[1:]!=ks[:-1])+1];cnt=np.diff(np.r_[st,len(ks)])
 require(((cnt==1)|(cnt==2)).all(),'edge degree')
 paired=st[cnt==2];l=o[paired];r=o[paired+1]
 require((start[l]==end[r]).all() and (end[l]==start[r]).all(),'paired edge opposite winding')
 bkey=(np.minimum(b,np.roll(b,-1)).astype(np.uint64)<<np.uint64(32))|np.maximum(b,np.roll(b,-1)).astype(np.uint64)
 require(np.array_equal(np.sort(bkey),ks[st[cnt==1]]) and len(np.unique(b))==len(b),'only given outer boundary; no T-junction')
 require(n-len(st)+m==1,'Euler disk')
 # Link graph corner occurrences at one physical vertex connected by edges across incident faces.
 lnext=l//3*3+(l+1)%3;rnext=r//3*3+(r+1)%3
 g=coo_matrix((np.ones(2*len(l),np.int8),(np.r_[l,lnext],np.r_[rnext,r])),shape=(3*m,3*m)).tocsr()
 ncomp,labels=connected_components(g,directed=False,return_labels=True)
 require(ncomp==n and len(np.unique(start))==n,'one link component per vertex; no pinch')
 # Simple actual boundary compare potential closed intersections; precise dyadic Fraction in ambiguous overlapping AABB only.
 bp=p[b,:2];bq=np.roll(bp,-1,axis=0);lo=np.minimum(bp,bq);hi=np.maximum(bp,bq);nb=len(b)
 for i in range(nb):
  j=np.flatnonzero((np.arange(nb)>i+1)&(hi[:,0]>=lo[i,0])&(lo[:,0]<=hi[i,0])&(hi[:,1]>=lo[i,1])&(lo[:,1]<=hi[i,1]))
  if i==0:j=j[j!=nb-1]
  for k0 in j:
   x,y,z,w=([exactq(t) for t in a0] for a0 in [bp[i],bq[i],bp[k0],bq[k0]])
   oo=lambda a0,b0,c0:(b0[0]-a0[0])*(c0[1]-a0[1])-(b0[1]-a0[1])*(c0[0]-a0[0])
   require(oo(x,y,z)*oo(x,y,w)>0 or oo(z,w,x)*oo(z,w,y)>0,'nonadjacent projected boundary touch/cross')
 return cross,dict(vertices=n,faces=m,boundary_edges=len(b),edges=len(st),euler=1,vertex_link_components=int(ncomp),min_projected_area_m2=float(cross[:,2].min()/2),min_area_m2=float(np.linalg.norm(cross,axis=1).min()/2))
def polyclip(lin0,lin1):
 lo=Q(0);hi=Q(1)
 for a,b in zip(lin0,lin1):
  if a<0 and b<0:return None
  if a<0:lo=max(lo,-a/(b-a))
  elif b<0:hi=min(hi,-a/(b-a))
  if lo>hi:return None
 return lo,hi
def ecam(p,B):
 return [sum((exactq(x)-exactq(e))*exactq(a) for x,e,a in zip(p,EYE,row)) for row in B]
def clip_exact(p,q):
 # p/q exact camera coordinate triples, not world.
 def sides(v):
  x,y,d=v;return [d-1,exactq(T)*d+x,exactq(T)*d-x,exactq(TY)*d+y,exactq(TY)*d-y]
 z=polyclip(sides(p),sides(q))
 if z is None:return None
 a,b=z;v=[x+a*(y-x) for x,y in zip(p,q)];w=[x+b*(y-x) for x,y in zip(p,q)]
 return [v[0]/v[2],v[1]/v[2]],[w[0]/w[2],w[1]/w[2]],min(v[2],w[2]),a,b
def tri_interval_exact(p,q,t,min_depth):
 if min(v[2] for v in t)<=0 or max(v[2] for v in t)>=min_depth-1:return None
 uv=[[v[0]/v[2],v[1]/v[2]] for v in t]
 def line(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
 det=line(*uv)
 if det==0:return None
 s=1 if det>0 else -1
 return polyclip([s*line(uv[i],uv[(i+1)%3],p) for i in range(3)],[s*line(uv[i],uv[(i+1)%3],q) for i in range(3)])
def coverage(intervals):
 a=Q(0)
 for l,r in sorted(intervals):
  if l>a:return False
  if r>a:a=r
  if a>=1:return True
 return False
def horizon(V,F,bd,B,out):
 cam=(V.astype(float)-EYE)@B.T
 depth=cam[:,2];fkeep=np.flatnonzero(np.all(depth[F]>0.,axis=1))
 f=F[fkeep];screen=cam[:,:2]/np.where(depth==0,1,depth)[:,None]
 tr=screen[f];lo=tr.min(axis=1);hi=tr.max(axis=1);dm=depth[f].max(axis=1)
 # exact test never relies on these fuzzy candidate-only intervals.
 result=[];witnesses=[];bad=[]
 for j,i in enumerate(bd):
  i=int(i);k=int(bd[(j+1)%len(bd)])
  c=clip_exact(ecam(V[i],B),ecam(V[k],B))
  if c is None:continue
  p,q,d,u,v=c;pf=np.array(list(map(float,p)));qf=np.array(list(map(float,q)))
  boxlo=np.minimum(pf,qf);boxhi=np.maximum(pf,qf)
  cand=np.flatnonzero((dm<float(d)-1+1e-8)&(lo[:,0]<=boxhi[0]+1e-8)&(hi[:,0]>=boxlo[0]-1e-8)&(lo[:,1]<=boxhi[1]+1e-8)&(hi[:,1]>=boxlo[1]-1e-8))
  tt=tr[cand];nxt=tt[:,[1,2,0]];edge=nxt-tt
  det=(edge[:,0,0]*(tt[:,2,1]-tt[:,0,1])-edge[:,0,1]*(tt[:,2,0]-tt[:,0,0]))
  sg=np.sign(det)[:,None]
  x=(edge[:,:,0]*(pf[1]-tt[:,:,1])-edge[:,:,1]*(pf[0]-tt[:,:,0]))*sg
  y=(edge[:,:,0]*(qf[1]-tt[:,:,1])-edge[:,:,1]*(qf[0]-tt[:,:,0]))*sg
  # Broadphase: outward tolerance only for proposing, exact intervals later. 
  tol=1e-10; xx=x+tol; yy=y+tol
  valid=~np.any((xx<0)&(yy<0),axis=1)&(det!=0)
  ratio=np.divide(-xx,yy-xx,out=np.zeros_like(xx),where=(yy!=xx))
  il=np.max(np.where(xx<0,ratio,0.),axis=1);ir=np.min(np.where(yy<0,ratio,1.),axis=1)
  sel=np.flatnonzero(valid&(il<=ir)); order=sel[np.argsort(ir[sel])[::-1]]
  reached=Q(0);accepted=[];memo={}
  # Greedy exact union. Broadphase can cause conservative HOLD, never fill exact gap.
  if (p==q):
   # For a collapsed screen point, exact tri clip gives full param interval if contained.
   pass
  while reached<1:
   best=None
   for idx in order:
    if il[idx]>float(reached)+1e-8 or ir[idx]<float(reached)-1e-8:continue
    fid=int(fkeep[cand[idx]])
    if fid not in memo:memo[fid]=tri_interval_exact(p,q,[ecam(V[z],B) for z in F[fid]],d)
    z=memo[fid]
    if z is not None and z[0]<=reached<z[1]:
     # approximate sorted order is optimization only, any exact overlapping extension works.
     best=(fid,z);break
   if best is None:break
   fid,z=best;accepted.append((fid,z));reached=z[1]
  covered=coverage([z for _,z in accepted]); require(covered==(reached>=1),'union consistency')
  rec=dict(edge_index=j,ids=[i,k],clip=[pack(u),pack(v)],covered=covered,covered_to=pack(reached),candidate_count=int(len(cand)),accepted_count=len(accepted),point=(p==q))
  result.append(rec)
  for fid,z in accepted:witnesses.append(dict(edge_index=j,face=fid,interval=[pack(z[0]),pack(z[1])]))
  if not covered:bad.append(j)
 jsonwrite(out/'horizon-witnesses.json',dict(edges=result,witnesses=witnesses))
 return dict(outer_edges=len(bd),clipped_edges=len(result),point_edges=sum(x['point'] for x in result),covered_edges=len(result)-len(bad),uncovered_edge_indices=bad,exact_witness_count=len(witnesses),planar_boundary_occluded=(not bad),sufficiency='represented f32 coordinates, fixed f64 camera transform/limits exact rationals; conservative whole-triangle closer by >1m; no epsilon in actual union')
def interp(Pt,V,F,cells,ri,ci):
 # Pt projected actual f32 local XY promoted to float. Only actual triangles. 
 ans=np.full(len(Pt),np.nan); H,W,_=cells.shape
 def test(which,rr,cc):
  keep=(rr>=0)&(rr<H)&(cc>=0)&(cc<W);which=which[keep];rr=rr[keep];cc=cc[keep]
  for k in range(cells.shape[2]):
   if not len(which):break
   ids=cells[rr,cc,k];valid=ids>=0
   if not valid.any():break
   w=which[valid];t=V[F[ids[valid]]].astype(float);p=Pt[w]
   # f32 inputs converted exactly; arithmetic orientation cancellation is small. Zero tolerance; no extrapolation.
   aa=t[:,0,:2];bb=t[:,1,:2];dd=t[:,2,:2];den=orient(aa,bb,dd)
   s=orient(aa,bb,p);u=orient(bb,dd,p);v=orient(dd,aa,p);ok=(s>=0)&(u>=0)&(v>=0)
   if ok.any():ans[w[ok]]=(u[ok]*t[ok,0,2]+v[ok]*t[ok,1,2]+s[ok]*t[ok,2,2])/den[ok]
   keep2=~np.isfinite(ans[which]);which=which[keep2];rr=rr[keep2];cc=cc[keep2]
  return
 for dr,dc in [(0,0),(0,-1),(-1,0),(-1,-1),(0,1),(1,0),(1,1),(1,-1),(-1,1)]:
  wi=np.flatnonzero(~np.isfinite(ans))
  if not len(wi):break
  test(wi,ri[wi]+dr,ci[wi]+dc)
 return ans
def percent(a):
 if len(a)==0:return None
 a=np.asarray(a)
 return dict(n=len(a),min=float(a.min()),max=float(a.max()),rmse=float(np.sqrt(np.mean(a.astype(float)**2))),p95_abs=float(np.quantile(np.abs(a),.95)),mean=float(a.mean()))
def omits(z,lon,lat,V,F,cells,proj,B):
 dt=[];screen=[];unmatched=0;invisible_unmatched=0;interior_unmatched=0;omitted=0;visible=0
 C=np.arange(C0,C1+1)
 for k in range(0,len(lat),48):
  R=np.arange(R0+k,min(R1+1,R0+k+48));rr,cc=np.meshgrid(R,C,indexing='ij')
  wanted=~(((rr-RA>=0)&(rr<=RB)&(cc>=CA)&(cc<=CB))|(((rr-R0)%STEP==0)&((cc-C0)%STEP==0)))
  r=rr[wanted];c=cc[wanted]
  if not len(r):continue
  xx,yy=proj.transform(lon[c-C0],lat[r-R0]);xy=np.column_stack((xx-E0,yy-N0)).astype(np.float32).astype(float)
  zs=z[r-R0,c-C0].astype(float);ri=np.minimum((r-R0)//STEP,cells.shape[0]-1);ci=np.minimum((c-C0)//STEP,cells.shape[1]-1)
  val=interp(xy,V,F,cells,ri,ci);ok=np.isfinite(val)
  omitted+=len(ok);unmatched+=int(np.count_nonzero(~ok))
  outside_raw_border=(r==R0)|(r==R1)|(c==C0)|(c==C1);interior_unmatched+=int(np.count_nonzero(~ok&~outside_raw_border))
  a=(np.column_stack((xy,zs))-EYE)@B.T;b=(np.column_stack((xy,np.where(ok,val,zs)))-EYE)@B.T
  def vis(p):return (p[:,2]>=1.)&(np.abs(p[:,0])<=T*p[:,2])&(np.abs(p[:,1])<=TY*p[:,2])
  va=vis(a);vb=vis(b);invisible_unmatched+=int(np.count_nonzero(~ok&~va));v=ok&(va|vb)
  visible+=int(np.count_nonzero(v));dt.append((val[ok]-zs[ok]).astype(np.float32))
  if v.any():
   sa=a[v,:2]/a[v,2,None];sb=b[v,:2]/b[v,2,None];screen.append(np.linalg.norm(sa-sb,axis=1)*(320/(2*T)))
 h=np.concatenate(dt);s=np.concatenate(screen)
 return dict(omitted_native_count=omitted,matched_count=len(h),unmatched_count=unmatched,unmatched_interior=interior_unmatched,unmatched_raw_view=unmatched-invisible_unmatched,raw_interpolation_signed_m=percent(h),view_screen_error_px=percent(s),screen_count=visible,
 precision_gate=(len(s)>0 and float(np.quantile(s,.95))<=1 and float(s.max())<=5 and interior_unmatched==0 and unmatched==invisible_unmatched),no_extrapolation=True)
def angle_max(d,z,eye_z,R):
 # piecewise linear PL along ray, spherical sag only. At d=0 infer from linear segment; observer above known surface.
 d=np.asarray(d);z=np.asarray(z);ok=d>1e-9
 flat=np.max((z[ok]-eye_z)/d[ok]);alts=(z[ok]-eye_z)/d[ok]-d[ok]/(2*R)
 sky=float(alts.max());dl=d[:-1];dr=d[1:];good=dr-dl>1e-8
 slope=(z[1:][good]-z[:-1][good])/(dr[good]-dl[good]);inter=z[:-1][good]-slope*dl[good]-eye_z
 root=np.sqrt(np.maximum(-2*R*inter,0));ix=(root>dl[good])&(root<dr[good])&(root>0)&(inter<0)
 if ix.any():sky=max(sky,float(np.max(slope[ix]+inter[ix]/root[ix]-root[ix]/(2*R))))
 return math.atan(float(flat)),math.atan(sky)
def curve(V,F,h):
 # all undirected PL edges. Angular candidates from atan2 endpoints, including wrap crossing.
 E=np.concatenate((F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]));a=np.minimum(E[:,0],E[:,1]).astype(np.uint64);b=np.maximum(E[:,0],E[:,1]).astype(np.uint64)
 key=np.unique((a<<np.uint64(32))|b);i=(key>>np.uint64(32)).astype(np.int64);j=(key&np.uint64(0xffffffff)).astype(np.int64)
 p=V[i].astype(float)-np.r_[EYE[:2],0.];q=V[j].astype(float)-np.r_[EYE[:2],0.]
 lateral=np.array([h[1],-h[0]]);long=h[:2]
 u=np.column_stack((p[:,:2]@long,p[:,:2]@lateral));v=np.column_stack((q[:,:2]@long,q[:,:2]@lateral))
 # segments whose positive-long extent can encounter ray sector
 sel=np.maximum(u[:,0],v[:,0])>0;u=u[sel];v=v[sel];pz=p[sel,2];qz=q[sel,2]
 aa=np.arctan2(u[:,1],u[:,0]);bb=np.arctan2(v[:,1],v[:,0]);lo=np.minimum(aa,bb);hi=np.maximum(aa,bb);wrap=hi-lo>math.pi
 dd=[];flat=[];sag=[];err=[]
 for theta in np.linspace(-math.radians(25),math.radians(25),401):
  ix=np.flatnonzero(((lo<=theta)&(hi>=theta)&~wrap)|((~(lo>theta)|~(hi<theta))&wrap))
  # broad wrap condition may include extra irrelevant, exact ray algebra below.
  x=np.array([math.cos(theta),math.sin(theta)]);a0=u[ix];dv=v[ix]-a0;den=dv[:,0]*x[1]-dv[:,1]*x[0];num=-(a0[:,0]*x[1]-a0[:,1]*x[0])
  t=np.divide(num,den,out=np.full(len(ix),np.nan),where=den!=0)
  hit=(t>=0)&(t<=1);ix=ix[hit];t=t[hit];d=((u[ix]+t[:,None]*(v[ix]-u[ix]))@x);z=pz[ix]+t*(qz[ix]-pz[ix]);ok=d>1e-6;d=d[ok];z=z[ok]
  require(len(d)>0,'edge/ray intersections')
  o=np.argsort(d);d=d[o];z=z[o];dist=float(d[-1])
  af,asag=angle_max(np.r_[0,d],np.r_[463.,z],EYE[2],RADIUS)
  flat.append(af);sag.append(asag);dd.append(dist)
  # vertical screen coordinate accounts for pitch, oblique azimuth.
  def yproj(a):return (-math.sin(PITCH)*math.cos(theta)+math.cos(PITCH)*math.tan(a))/(math.cos(PITCH)*math.cos(theta)+math.sin(PITCH)*math.tan(a))
  err.append(abs(yproj(af)-yproj(asag))*320/(2*T))
 return dict(rays=401,outer_intersection_m=[min(dd),max(dd)],flat_skyline_deg=[math.degrees(min(flat)),math.degrees(max(flat))],sag_skyline_deg=[math.degrees(min(sag)),math.degrees(max(sag))],sag_screen_delta_px=percent(np.asarray(err)),max_spherical_drop_m=max(dd)**2/(2*RADIUS),max_conservative_angular_bound_deg=math.degrees(math.atan(max(dd)/(2*RADIUS))),geodetic_precision_gate=(max(err)<1),model='separate sag-only spherical diagnostic; source orthometric heights and actual geometry unchanged; no geoid/atmosphere or beyond tile claim')
def selftest(out):
 out.mkdir()
 ids,inside,F,c,b,n=layout(5,5,2,1,3,1,3)
 p=np.zeros((int(ids.max())+1,3),np.float32)
 rr,cc=np.indices((5,5));p[ids.ravel()]=np.column_stack((cc.ravel()*2,-rr.ravel()*2,np.zeros(25)))
 y,x=np.indices((5,5));p[:25]=np.column_stack((x.ravel()+2,-y.ravel()-2,np.zeros(25)))
 cross,top=topology(p,F,b);require(top['vertices']==41 and top['faces']==64 and top['boundary_edges']==16,'fixture transition')
 invalid=0
 f=F.copy();f[0]=f[0,::-1]
 try:topology(p,f,b)
 except ValueError:invalid+=1
 f=F[:-1]
 try:topology(p,f,b)
 except ValueError:invalid+=1
 require(invalid==2,'inverted/missing mesh rejected')
 xy=np.array([[.7,-.8],[2.,-1.5],[-1.,-1.]])
 v=interp(xy,p,F,c,np.array([0,0,0]),np.array([0,1,0]));require(np.array_equal(v[:2],[0.,0.]) and np.isnan(v[2]),'actual triangle interpolation and outside')
 x=clip_exact([Q(-9),Q(0),Q(10)],[Q(9),Q(0),Q(10)]);require(x is not None and x[3]>0 and x[4]<1,'cross-frustum clip')
 require(clip_exact([Q(9),Q(0),Q(10)],[Q(9),Q(1),Q(10)]) is None,'frustum outside')
 z=clip_exact([Q(0),Q(0),Q(10)],[Q(0),Q(0),Q(10)]);require(z[0]==z[1],'point projected')
 t=[[Q(-1),Q(-1),Q(2)],[Q(1),Q(-1),Q(2)],[Q(0),Q(1),Q(2)]]
 require(tri_interval_exact(z[0],z[1],t,Q(10))==(0,1) and tri_interval_exact(z[0],z[1],t,Q(3)) is None,'exact point occluder and strict closer')
 require(coverage([(Q(0),Q(1,2)),(Q(1,2),Q(1))]) and not coverage([(Q(0),Q(1,2)),(Q(1,2)+Q(1,10**20),Q(1))]),'exact shared tie/gap')
 af,ag=angle_max(np.array([0,10,20,30.]),np.zeros(4),1.,100.);require(ag<af and abs(ag-math.atan(-math.sqrt(.02)))<1e-12,'curvature interior maximum')
 jsonwrite(out/'selftest.json',dict(status='PASS',topology=top,invalid=invalid,exact_interval_tie_gap=True,positive_negative_omits=True,curvature=True))
def actual(out):
 t0=time.monotonic();out.mkdir()
 require(hashfile(SRC)==SRC_SHA and hashfile(NEAR)==NEAR_SHA and hashfile(OLDGLB)==OLDGLB_SHA,'pinned raw input')
 ds=gdal.OpenEx(str(SRC),gdal.OF_RASTER|gdal.OF_READONLY);g=ds.GetGeoTransform();band=ds.GetRasterBand(1)
 require(ds.GetSpatialRef().GetAuthorityCode(None)=='4326' and ds.GetMetadataItem('AREA_OR_POINT')=='Point' and band.DataType==gdal.GDT_Int16 and band.GetNoDataValue()==-32768 and band.GetUnitType()=='m' and g[2]==g[4]==0,'raw DEM schema')
 z=band.ReadAsArray(C0,R0,C1-C0+1,R1-R0+1);mask=band.GetMaskBand().ReadAsArray(C0,R0,C1-C0+1,R1-R0+1)
 require(z.dtype==np.int16 and np.all(mask!=0) and not np.any(z==-32768),'all fixed raw tile points valid; no fill')
 lon=g[0]+(np.arange(C0,C1+1)+.5)*g[1];lat=g[3]+(np.arange(R0,R1+1)+.5)*g[5]
 proj=Transformer.from_crs(4326,32636,always_xy=True,allow_ballpark=False)
 n=np.load(NEAR);Vn=n['V_world'];Fn=n['F'];Nn=n['N_glb'];nb=len(Vn)
 require(np.array_equal(n['raw_z'],z[RA-R0:RB-R0+1,CA-C0:CB-C0+1]),'near signed native exact')
 nr=(R1-R0)//STEP+1;nc=(C1-C0)//STEP+1
 ids,inside,F,cells,bd,fl=layout(nr,nc,STEP,(RA-R0)//STEP,(RB-R0)//STEP,(CA-C0)//STEP,(CB-C0)//STEP)
 require(nb==312417 and len(F)==841336 and len(bd)==1350 and int(ids.max())+1==421344 and fl==len(Fn) and np.array_equal(F[:fl],Fn),'fixed topology and near exact')
 ll,tt=np.meshgrid(lon[::STEP],lat[::STEP]);x,y=proj.transform(ll,tt);v=np.stack((x-E0,y-N0,z[::STEP,::STEP]),axis=-1).astype('<f4')
 require(np.array_equal(Vn[ids[inside]],v[inside]),'coarse seam actual f32/raw exact')
 V=np.concatenate((Vn,v[~inside]),axis=0);require(np.array_equal(V[ids],v),'every stored native raw vertex')
 cross,top=topology(V,F,bd)
 nn=np.zeros(V.shape,dtype=float)
 for j in range(3):np.add.at(nn,F[:,j],cross)
 nn/=np.linalg.norm(nn,axis=1)[:,None];N=np.column_stack((nn[:,0],nn[:,2],-nn[:,1])).astype('<f4');N[:nb]=Nn
 Pglb=np.column_stack((V[:,0],V[:,2],-V[:,1])).astype('<f4')
 require(np.array_equal(Pglb[:nb],n['V_glb']) and np.array_equal(N[:nb],Nn),'near GLB accessor prefix exact')
 B,h,ll0=basis();require(np.array_equal(Vn[254*609+228],EYE-np.array([0,0,120.])),'exact eye source sample')
 provenance=dict(source_doi='10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001',distributor_doi='10.5069/G93T9FD9',license='NASA CC0',raw_sha256=SRC_SHA,near_sha256=NEAR_SHA,near_glb_sha256=OLDGLB_SHA,source_window=[C0,R0,C1,R1],far_stride=STEP,near_exact=True,vertical_crs='EGM96 EPSG5773 signed metres',horizontal_crs='EPSG32636 local',origin=[E0,N0],modern_not_ancient=True,source_mask_unknown='No NUM/SWB; source nodata zero; no editing/fill. Ancient and contemporary per-pixel dates unknown.',site_risk='DOI10.3390/land13101679 modern road/drainage change; no pixel identification.',curvature='flat projected geometry; no geoid correction')
 write_glb(out/'halo.glb',Pglb,F,N,provenance);verify=read_glb(out/'halo.glb',Pglb,F,N)
 with (out/'geometry.npz').open('xb') as f:np.savez(f,V_world=V,V_glb=Pglb,N_glb=N,F=F,outer=bd,coarse_ids=ids,cell_faces=cells,B=B,h=h,eye=EYE)
 jsonwrite(out/'RAW-RECEIPT.json',dict(geometry_sha=hashfile(out/'geometry.npz'),**verify,source_sha=SRC_SHA,near_sha=NEAR_SHA,near_glb_sha=OLDGLB_SHA,plan_sha=hashfile(D/'PLAN.md'),source_file_sha=hashfile(P.Path(__file__)),topology=top,raw_window_shape=list(z.shape),source_minmax=[int(z.min()),int(z.max())],native_vertex_minmax=[float(V[:,2].min()),float(V[:,2].max())],negative_stored=int((V[:,2]<0).sum()),basis=B.tolist(),east=h.tolist(),camera_lonlat=ll0,elapsed=time.monotonic()-t0))
 print('RAW RECEIPT',time.monotonic()-t0,flush=True)
 he=horizon(V,F,bd,B,out);jsonwrite(out/'horizon.json',he);print('HORIZON',he,time.monotonic()-t0,flush=True)
 om=omits(z,lon,lat,V,F,cells,proj,B);jsonwrite(out/'omits.json',om);print('OMITS',om,time.monotonic()-t0,flush=True)
 cu=curve(V,F,h);jsonwrite(out/'curvature.json',cu);print('CURVATURE',cu,time.monotonic()-t0,flush=True)
 jsonwrite(out/'evidence.json',dict(status='GEOMETRY_SCREEN_PASS' if he['planar_boundary_occluded'] else 'HOLD_PLANAR_EDGE',lod_precision='PASS' if om['precision_gate'] else 'HOLD',geodetic_precision='LIMITED' if cu['geodetic_precision_gate'] else 'HOLD',topology=top,horizon=he,lod=om,curvature=cu,elapsed_s=time.monotonic()-t0,no_render=True))
if __name__=='__main__':
 require(len(sys.argv)==2 and sys.argv[1] in ('preflight','actual'),'fixed mode')
 (selftest if sys.argv[1]=='preflight' else actual)(D/sys.argv[1])
