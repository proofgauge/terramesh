"""Independent exact continuous perimeter row-occlusion certificate.
No terrain synthesis/renderer/file writes. Research proof for stored f32 PL graph and fixed camera.
Float row ranking only orders exact witnesses; any uncovered interval -> HOLD (not proven visible).
"""
import numpy as np, math, time, json, sys, hashlib, bisect, resource
from fractions import Fraction as F
from pathlib import Path
from itertools import product
# Actual isolated Blender4.3.2 readback using unchanged camera from render_frozen.py:
CAMERAS=[
 dict(name='low',C=[4000.,600.,95.23241424560547],s=.0697563961148262,c=.9975640773773193,
      inv=[[1.,-0.,0.,-3999.999755859375],[-0.,.0697563886642456,.9975639581680298,-136.85426330566406],[-0.,-.9975639581680298,.0697563886642456,591.8953247070312]]),
 dict(name='overlook',C=[4000.,600.,145.23240661621094],s=.13917310535907745,c=.9902680516242981,
      inv=[[1.,-0.,0.,-4000.],[-0.,.13917312026023865,.9902681112289429,-227.32289123535156],[-0.,-.9902681112289429,.13917312026023865,573.9484252929688]])]
RSS_LIMIT_KIB=256*1024
MARGIN=F(1,1000)   # meters, additional exact physical vertical margin and separate numeric frustum envelope
TSTAR=F(1091,250000) # 0.004364 > tan(.25 degrees)
HF=F(1,2);VF=F(9,32) # 36/36 horizontal, 360/640 vertical; no shift, pixel aspect 1
NEAR=F(1);FAR=F(20000);MAX_ROWS=64;RING=4
def ff(x):return F(float(x))
def affine(a,b):return (a,b-a)
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def mul(a,k):return (a[0]*k,a[1]*k)
def val(a,t):return a[0]+a[1]*t
def clip(I,a):
 if I is None:return None
 l,h=I;c,d=a
 if d==0:return I if c>=0 else None
 t=-c/d
 l=max(l,t) if d>0 else l;h=min(h,t) if d<0 else h
 return (l,h) if l<=h else None
def clips(I,*a):
 for x in a:
  I=clip(I,x)
  if I is None:return None
 return I
def merge(ivals):
 if not ivals:return []
 o=[]
 for l,h in sorted(ivals):
  if not o or l>o[-1][1]:o.append([l,h])
  else:o[-1][1]=max(o[-1][1],h)
 return o
def covers(I,ivals):
 m=merge(ivals)
 return any(l<=I[0] and h>=I[1] for l,h in m)
def gaps(I,ivals):
 l,h=I;o=[];cur=l
 for a,b in merge(ivals):
  if b<l or a>h:continue
  a=max(a,l);b=min(b,h)
  if a>cur:o.append((cur,a))
  cur=max(cur,b)
 if cur<h:o.append((cur,h))
 if l==h and not covers(I,ivals):return [I]
 return o
def camcoord(cam,p):
 C,s,c=cam['C'],cam['s'],cam['c'];d=(p[0]-C[0],p[1]-C[1],p[2]-C[2]);den=s*s+c*c
 return d[0],(s*d[1]+c*d[2])/den,(c*d[1]-s*d[2])/den
def prepare_camera(raw,X,Y,H):
 cam=dict(C=tuple(ff(x) for x in raw['C']),s=ff(raw['s']),c=ff(raw['c']),name=raw['name'])
 if raw.get('inv') is not None:
  inv=[[ff(x) for x in row] for row in raw['inv']]
  E=[F(0),F(0),F(0)]
  for p in product((X[0],X[-1]),(Y[0],Y[-1]),(min(ff(H.min()),cam['C'][2]),max(ff(H.max()),cam['C'][2]))):
   e=camcoord(cam,p);a=[sum(r[k]*p[k] for k in range(3))+r[3] for r in inv];a[2]=-a[2]
   E=[max(E[k],abs(a[k]-e[k])) for k in range(3)]
 else:E=[F(0)]*3
 # Rigorous bounding of exact rational world inverse vs independently stored rounded Blender inverse on terrain AABB.
 # +1mm explicit conservative screen envelope is NOT a claim to model all renderer FP errors.
 E=[e+MARGIN for e in E];cam['err']=tuple(E)
 cam['xextra']=E[0]+HF*E[2];cam['yextra']=E[1]+VF*E[2]
 cam['dnear']=NEAR+E[2]+MARGIN;cam['dwitness']=cam['dnear']+MARGIN
 cam['dlo']=NEAR-E[2];cam['dhi']=FAR+E[2]
 return cam
def near_test(cam,X,Y,H):
 C,s,c=cam['C'],cam['s'],cam['c'];d=cam['dnear'];a=HF*d+cam['xextra'];b=VF*d+cam['yextra']
 corners=[(C[0]+r,C[1]+s*u+c*d,C[2]+c*u-s*d) for r,u in product((-a,a),(-b,b))]
 x0=min(p[0] for p in corners);x1=max(p[0] for p in corners);y0=min(p[1] for p in corners);y1=max(p[1] for p in corners);z0=min(p[2] for p in corners)
 if not (X[0]<=x0<=x1<=X[-1] and Y[0]<=y0<=y1<=Y[-1]):return False,None
 i0=max(0,bisect.bisect_right(X,x0)-1);i1=min(len(X)-1,bisect.bisect_left(X,x1))
 j0=max(0,bisect.bisect_right(Y,y0)-1);j1=min(len(Y)-1,bisect.bisect_left(Y,y1))
 zmax=ff(H[j0:j1+1,i0:i1+1].max());gap=z0-zmax
 return gap>=MARGIN,float(gap)
def fclip(cam,B0,B1):
 a=camcoord(cam,B0);b=camcoord(cam,B1)
 r,u,d=[affine(x,y) for x,y in zip(a,b)]
 Const=lambda x:(x,F(0))
 return clips((F(0),F(1)),sub(d,Const(cam['dlo'])),sub(Const(cam['dhi']),d),
              add(sub(mul(d,HF),r),Const(cam['xextra'])),add(add(mul(d,HF),r),Const(cam['xextra'])),
              add(sub(mul(d,VF),u),Const(cam['yextra'])),add(add(mul(d,VF),u),Const(cam['yextra'])))
def length_upper(x,y):
 q=x*x+y*y;k=math.isqrt(q.numerator//q.denominator)
 if k*k*q.denominator<q.numerator:k+=1
 return F(k)
def edge_params(cam,B0,B1):
 C=cam['C'];d0=tuple(B0[k]-C[k] for k in range(3));d1=tuple(B1[k]-C[k] for k in range(3))
 assert d0[0]*d1[1]-d0[1]*d1[0]!=0
 dist=abs(d0[0]) if B0[0]==B1[0] else abs(d0[1])
 assert dist>0 and (B0[0]==B1[0] or B0[1]==B1[1])
 B=max(abs(d0[2]),abs(d1[2]))/dist
 if 1-B*TSTAR<=0:raise ValueError('angular denominator unsupported')
 K=TSTAR*(1+B*B)/(1-B*TSTAR)
 L=affine(length_upper(*d0[:2]),length_upper(*d1[:2]))
 D=affine(camcoord(cam,B0)[2],camcoord(cam,B1)[2])
 return tuple(affine(a,b) for a,b in zip(d0,d1)),K,L,D
def row_exact(cam,X,Y,H,I,ep,j):
 (xd,yd,zd),K,L,D=ep;C=cam['C'];dr=Y[j]-C[1]
 if dr<=0:return []
 xn=add(mul(yd,C[0]),mul(xd,dr))
 # r<=1, LOS forward depth past near, and x inside inner ring.
 J=clips(I,sub(yd,(dr,F(0))),sub(mul(D,dr),mul(yd,cam['dwitness'])),
         sub(xn,mul(yd,X[RING])),sub(mul(yd,X[-RING-1]),xn))
 if J is None:return []
 xx=[val(xn,t)/val(yd,t) for t in J]
 assert all(val(yd,t)>0 for t in J)
 lo,hi=min(xx),max(xx)
 a=min(len(X)-RING-2,max(RING,bisect.bisect_right(X,lo)-1));b=min(len(X)-RING-2,bisect.bisect_left(X,hi))
 # Include both adjacent closed intervals if equality to grid line; either is adequate since stored graph continuous.
 out=[]
 for i in range(a,b+1):
  U=clips(J,sub(xn,mul(yd,X[i])),sub(mul(yd,X[i+1]),xn))
  if U is None:continue
  h0=ff(H[j,i]);m=(ff(H[j,i+1])-h0)/(X[i+1]-X[i])
  hn=add(mul(yd,h0-m*X[i]),mul(xn,m))
  los=add(mul(yd,C[2]),mul(zd,dr))
  margin=add(mul(L,K*dr),mul(yd,MARGIN))
  Q=clip(U,sub(sub(hn,los),margin))
  if Q is not None:out.append(Q)
 return out
def ranking(cam,Xf,Yf,H,I,ep):
 # Approximate ordering only; no false PASS is possible. Candidate rows fixed interior family.
 (xd,yd,zd),K,L,D=ep;C=[float(z) for z in cam['C']]
 jj=np.arange(RING,len(Yf)-RING);rr=Yf[jj]-C[1];ts=[I[0],sum(I)/2,I[1]]
 score=[]
 for t in ts:
  xx,yy,zz=(float(val(a,t)) for a in (xd,yd,zd));ll,dep=(float(val(a,t)) for a in (L,D));r=rr/yy;x=C[0]+r*xx
  i=np.clip(np.searchsorted(Xf,x,side='right')-1,0,len(Xf)-2)
  h=H[jj,i].astype(float)+(H[jj,i+1].astype(float)-H[jj,i].astype(float))*(x-Xf[i])/(Xf[i+1]-Xf[i])
  good=(rr>0)&(r<=1)&(x>=Xf[RING])&(x<=Xf[-RING-1])&(dep*r>=float(cam['dwitness']))
  z=h-(C[2]+r*zz)-float(K)*r*ll-float(MARGIN)
  score.append(np.where(good,z,-np.inf))
 # prioritize strongest minimum coverage, then strongest partial witness if some endpoints not in range
 ss=np.stack(score);mn=ss.min(0);mx=ss.max(0)
 order=np.lexsort((jj,-mx,-mn));return jj[order[:MAX_ROWS]],float(np.max(mn)),float(np.max(mx))
def edge_iter(X,Y,H):
 n=len(X)
 def Q(i,j):return (X[i],Y[j],ff(H[j,i]))
 for j in range(n-1):
  yield ('west',j),Q(0,j),Q(0,j+1)
  yield ('east',j),Q(n-1,j),Q(n-1,j+1)
 for i in range(n-1):
  yield ('south',i),Q(i,0),Q(i+1,0)
  yield ('north',i),Q(i,n-1),Q(i+1,n-1)
def audit(H,xx,yy,raw,endtime):
 if any(np.ma.isMaskedArray(z) for z in (H,xx,yy)):raise ValueError('masked input')
 if np.ndim(H)!=2 or np.ndim(xx)!=1 or np.ndim(yy)!=1 or not (2*RING+3<=len(xx)==len(yy)<=640 and np.shape(H)==(len(yy),len(xx))):raise ValueError('unbounded or incompatible grid')
 for z in (H,xx,yy):
  a=np.asarray(z)
  if a.dtype.kind not in 'f' or not np.isfinite(a).all() or np.max(np.abs(a),initial=0)>100000.:raise ValueError('invalid or unbounded finite mesh data')
 H=np.asarray(H,dtype=np.float32);xf=np.asarray(xx,dtype=np.float32).astype(float);yf=np.asarray(yy,dtype=np.float32).astype(float)
 assert xf.ndim==yf.ndim==1 and 2*RING+3<=len(xf)==len(yf)<=640
 assert H.shape==(len(yf),len(xf)) and H.ndim==2 and len(H)>=2*RING+3 and np.isfinite(H).all() and np.isfinite(xf).all() and np.isfinite(yf).all() and np.all(np.diff(xf)>0) and np.all(np.diff(yf)>0)
 X=[ff(x) for x in xf];Y=[ff(y) for y in yf];cam=prepare_camera(raw,X,Y,H);C=cam['C']
 assert X[0]<C[0]<X[-1] and Y[0]<C[1]<Y[-1]
 near,ng=near_test(cam,X,Y,H)
 counts=dict(camera=cam['name'],tested_edges=0,in_conservative_frustum=0,covered_edges=0,exact_rows=0,exact_intervals=0,max_rows_per_edge=0,near_clearance_m=ng,frustum_error_box_m=[float(x) for x in cam['err']],witness_nominal_depth_m=float(cam['dwitness']),angular_deg=.25,extra_vertical_m=.001,excluded_outer_cells=RING,row_budget=MAX_ROWS)
 if not near:return dict(counts,status='HOLD_NEAR_UNCERTIFIED')
 worst_approx=None
 for key,B0,B1 in edge_iter(X,Y,H):
  if time.monotonic()>endtime:return dict(counts,status='HOLD_TIME')
  if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>RSS_LIMIT_KIB:return dict(counts,status='HOLD_RSS')
  counts['tested_edges']+=1
  I=fclip(cam,B0,B1)
  if I is None:continue
  counts['in_conservative_frustum']+=1
  ep=edge_params(cam,B0,B1)
  if min(val(ep[0][1],t) for t in I)<=0:return dict(counts,status='HOLD_NON_NORTHWARD_RAY',edge=key)
  order,appmin,appmax=ranking(cam,xf,yf,H,I,ep)
  iv=[];nr=0
  for j in order.tolist():
   if time.monotonic()>endtime:return dict(counts,status='HOLD_TIME',edge=key)
   if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>RSS_LIMIT_KIB:return dict(counts,status='HOLD_RSS',edge=key)
   zz=row_exact(cam,X,Y,H,I,ep,j);nr+=1;counts['exact_rows']+=1;counts['exact_intervals']+=len(zz);iv.extend(zz)
   if covers(I,iv):break
  counts['max_rows_per_edge']=max(nr,counts['max_rows_per_edge'])
  if not covers(I,iv):
   g=gaps(I,iv)
   return dict(counts,status='HOLD_ROW_CERTIFICATE_UNCOVERED',edge=key,required_interval=[str(z) for z in I],gap_closures=[[str(z) for z in q] for q in g[:12]],exact_rows_edge=nr,approx_min_margin_m=appmin if math.isfinite(appmin) else None,approx_max_margin_m=appmax if math.isfinite(appmax) else None,
               note='row witnesses insufficient; not proof of true visible edge')
  counts['covered_edges']+=1
 if counts['in_conservative_frustum']==0:return dict(counts,status='HOLD_NO_PERIMETER_IN_FRUSTUM',note='trivially invisible, but result indicates unsuitable scene for this intended forward boundary screen')
 return dict(counts,status='PASS_EXACT_CONTINUOUS_ROW_OCCLUSION')
def units():
 # small exact geometry positive/negative, fixed camera facing +Y. Before row proof ensure near plane clear.
 x=np.arange(-80.,81.,10.);y=np.arange(-40.,121.,10.);cam=dict(name='synthetic',C=[0.,0.,2.],s=0.,c=1.)
 X,Y=np.meshgrid(x,y);flat=np.zeros_like(X);sloped=.01*Y
 ridge=np.zeros_like(X);ridge[9,:]=8. # y=50m, entire width, no perimeter alterations
 # For north boundary y=120 and camera z2, line at y50 is ~1.167m; ridge8 > angular margin.
 slit=ridge.copy();slit[9,7:10]=0. # visible gap, no whole-edge certificate
 near=ridge.copy();near[4,8]=3. # camera above? no; explicit bad near proof.
 tiny=ridge.copy();tiny[9,:]=1.18 # barely occludes central boundary ray, insufficient .25 deg.
 results=[]
 for name,h,want in [('flat',flat,'HOLD_ROW_CERTIFICATE_UNCOVERED'),('sloped',sloped,'HOLD_ROW_CERTIFICATE_UNCOVERED'),('ridge',ridge,'PASS_EXACT_CONTINUOUS_ROW_OCCLUSION'),('gap',slit,'HOLD_ROW_CERTIFICATE_UNCOVERED'),('near',near,'HOLD_NEAR_UNCERTIFIED'),('weak_margin',tiny,'HOLD_ROW_CERTIFICATE_UNCOVERED')]:
  q=audit(h,x,y,cam,time.monotonic()+10);assert q['status']==want,(name,q,want)
  results.append(dict(test=name,status=q['status'],edges=q['in_conservative_frustum'],covered=q['covered_edges'],near_gap=q['near_clearance_m']))
 # Pure rational union controls exact endpoints, singleton, one tiny gap, negative/positive clipping.
 assert covers((F(0),F(1)),[(F(0),F(1,2)),(F(1,2),F(1))]);assert not covers((F(0),F(1)),[(F(0),F(1,2)),(F(5001,10000),F(1))])
 assert covers((F(1,3),F(1,3)),[(F(0),F(1,3))]);assert not covers((F(1,3),F(1,3)),[])
 assert clip((F(0),F(1)),(F(-1,3),F(1)))==(F(1,3),F(1));assert clip((F(0),F(1)),(F(1,3),F(-1)))==(F(0),F(1,3))
 print(json.dumps(dict(units=results,exact_interval_controls=6),allow_nan=False),flush=True)

def camera_units():
 for raw in CAMERAS:
  C=raw['C'];x=C[0]+np.arange(-80.,81.,10.);y=C[1]+np.arange(-40.,121.,10.)
  h=np.full((17,17),C[2]-2.);q=audit(h,x,y,raw,time.monotonic()+10);assert q['status']=='HOLD_ROW_CERTIFICATE_UNCOVERED',(raw,q)
  h[9,:]+=8.;q=audit(h,x,y,raw,time.monotonic()+10);assert q['status']=='PASS_EXACT_CONTINUOUS_ROW_OCCLUSION',(raw,q)
  print('fixed actual camera transform synthetic translated ridge',json.dumps(q,allow_nan=False),flush=True)
 for H in [np.full((17,17),np.nan),np.zeros((17,17),bool),np.ma.array(np.zeros((17,17)),mask=False)]:
  try:audit(H,np.arange(17.).astype(float),np.arange(17.).astype(float),dict(name='synthetic',C=[8.,8.,2.],s=0.,c=1.),time.monotonic()+5)
  except ValueError:pass
  else:raise AssertionError('invalid input accepted')
 print('3 malformed fail closed',flush=True)
