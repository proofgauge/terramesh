"""Exact parent graph/crop interpretation; no rerouting or geometry change."""
import numpy as np,math

def mask_crop(n,r0,c0,size,strict=False):
 y,x=np.ogrid[:n,:n];return ((y>r0)&(y<r0+size-1)&(x>c0)&(x<c0+size-1)).ravel() if strict else ((y>=r0)&(y<=r0+size-1)&(x>=c0)&(x<=c0+size-1)).ravel()

def accumulate(receiver,order,base):
 a=np.asarray(base,dtype=np.int64).copy();assert len(a)==len(receiver)==len(order)
 for i in order[::-1]:
  j=receiver[i]
  if j>=0:a[j]+=a[i]
 assert int(a[receiver<0].sum())==int(np.sum(base));return a

def area_weights(size,pl):
 if not pl:
  w=np.ones(size,dtype=np.int64)*2;w[[0,-1]]=1;return (w[:,None]*w[None,:]).ravel()
 w=np.zeros(size*size,np.int64)
 for r in range(size-1):
  for c in range(size-1):
   a=r*size+c;b=a+1;d=a+size;z=d+1
   for i in (a,b,z,a,z,d):w[i]+=1
 return w

def parent_inside_weights(n,r0,c0,size,pl):
 w=np.zeros((n,n),dtype=np.int64);w[r0:r0+size,c0:c0+size]=area_weights(size,pl).reshape(size,size);return w.ravel()

def active_mass(a,pl,th):return a.astype(np.int64)*15625>=int64(th)*(96 if pl else 64)
int64=np.int64

def confluences(receiver,acc,strahler,inside,active,n,need=5):
 # Parent global directed graph only. A source arm is qualified only when all five
 # directed links from j upstream and outgoing remain strictly inside the crop,
 # without crossing another junction before the fifth step.
 ii=np.flatnonzero((receiver>=0)&active);pre={}
 for i in ii:pre.setdefault(int(receiver[i]),[]).append(int(i))
 rows=[];internal_count=0
 for j,donors in pre.items():
  if not inside[j] or strahler[j]<2:continue
  ds=[i for i in donors if inside[i]]
  if len(ds)<2:continue
  internal_count+=1;arms=[]
  for d in ds:
   path=[j,d];k=d
   while len(path)<need+1:
    ins=pre.get(k,[])
    if len(ins)!=1 or not inside[ins[0]]:break
    k=ins[0];path.append(k)
   if len(path)==need+1:arms.append(path)
  if len(arms)<2:continue
  out=[j];k=j
  while len(out)<need+1:
   q=int(receiver[k]);
   if q<0 or not inside[q]:break
   out.append(q);k=q
   if len(out)<need+1 and len(pre.get(k,[]))>1:break
  if len(out)!=need+1:continue
  # Raw actual XY coordinates, actual chord angle independent of vertex spacing.
  xy=lambda i:np.array([i%n,i//n],float);angles=[]
  for a in range(len(arms)):
   for b in range(a+1,len(arms)):
    x=xy(arms[a][-1])-xy(j);y=xy(arms[b][-1])-xy(j);den=np.linalg.norm(x)*np.linalg.norm(y)
    if den>0:angles.append(math.degrees(math.acos(max(-1.,min(1.,float(x@y/den))))))
  rows.append(dict(node=j,arms=arms,outgoing=out,angles_deg=angles,upstream_accum_units=int(acc[j]),strahler=int(strahler[j])))
 return internal_count,rows

def inherited_graph(n,r0,c0,size,pl,th,recv,acc,strahler):
 inc=mask_crop(n,r0,c0,size);strict=mask_crop(n,r0,c0,size,True);act=active_mass(acc,pl,th);ii=np.flatnonzero((recv>=0)&act);jj=recv[ii];length=31.25*np.hypot(ii//n-jj//n,ii%n-jj%n);internal_strict=strict[ii]&strict[jj];inclusive=inc[ii]&inc[jj];enter=(~inc[ii])&inc[jj];leave=inc[ii]&(~inc[jj]);unit=15625/(96 if pl else 64);ic,cv=confluences(recv,acc,strahler,strict,act,n)
 def crossing(mask):
  ds=ii[mask];return dict(count=len(ds),sum_inherited_area_m2=float(sum(int(acc[x]) for x in ds)*unit),max_inherited_area_m2=float(max([int(acc[x]) for x in ds],default=0)*unit),max_strahler=int(max([int(strahler[x]) for x in ds],default=0)))
 return dict(threshold_m2=th,strict_internal_length_m=float(length[internal_strict].sum()),inclusive_internal_length_m=float(length[inclusive].sum()),boundary_link_length_m=float(length[inclusive&~internal_strict].sum()),incoming=crossing(enter),outgoing=crossing(leave),strict_internal_confluence_count=ic,qualified_in_view_count=len(cv),qualified_in_view=cv)
