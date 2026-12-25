"""W5 static positive projected-mesh scalar operator and preflight helpers."""
import numpy as np,math
from scipy.sparse import coo_matrix,csc_matrix
from scipy.sparse.linalg import splu
from fractions import Fraction

def grid(n,d):
 Y,X=np.meshgrid(np.arange(n,dtype=float)*d,np.arange(n,dtype=float)*d,indexing='ij');xy=np.c_[X.ravel(),Y.ravel()];ii=np.arange(n*n).reshape(n,n);a=ii[:-1,:-1];b=ii[:-1,1:];c=ii[1:,1:];z=ii[1:,:-1];F=np.stack((np.stack((a,b,c),axis=-1),np.stack((a,c,z),axis=-1)),axis=2).reshape(-1,3).astype(np.int32);bd=np.zeros((n,n),bool);bd[[0,-1],:]=True;bd[:,[0,-1]]=True;return xy,F,bd.ravel()

def geometry(xy,F,n):
 xy=np.asarray(xy,float);F=np.asarray(F);M=n*n;_,expected,bd=grid(n,1.)
 if xy.shape!=(M,2) or F.shape!=expected.shape or not np.array_equal(F,expected) or not np.isfinite(xy).all():return dict(pass_geometry=False,reason='shape/nonfinite/noncanonical faces')
 r=xy.reshape(n,n,2);xok=bool(np.all(r[:,:,0]==r[0,:,0][None,:]));yok=bool(np.all(r[:,:,1]==r[:,0,1][:,None]));strict=bool(np.all(np.diff(r[0,:,0])>0) and np.all(np.diff(r[:,0,1])>0));v=xy[F];a=v[:,1]-v[:,0];b=v[:,2]-v[:,0];area=(a[:,0]*b[:,1]-a[:,1]*b[:,0])/2;positive=bool(np.all(area>0));E=np.sort(np.concatenate((F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]),axis=0),axis=1);ed,ct=np.unique(E,axis=0,return_counts=True);one=int(np.count_nonzero(ct==1));two=int(np.count_nonzero(ct==2));euler=M-len(ed)+len(F);man=bool(one==4*(n-1) and one+two==len(ed) and euler==1);w=np.zeros(M);np.add.at(w,F.ravel(),np.repeat(area/3,3));good=xok and yok and strict and positive and man and bool(np.all(w>0))
 return dict(vertices=M,triangles=len(F),unique_edges=len(ed),boundary_edges=one,interior_edges=two,Euler=euler,connected_cardinal_grid=bool(xok and yok and strict),exact_projected_nonoverlap_by_grid_partition=bool(xok and yok and strict),positive_projected_area=positive,correct_x_axis=xok,correct_y_axis=yok,strict_axis_order=strict,min_face_projected_area_m2=float(area.min()),max_face_projected_area_m2=float(area.max()),total_projected_area_m2=float(area.sum()),actual_lumped_area_m2=float(w.sum()),pass_geometry=good)

def areas(xy,F):
 v=xy[F];a=v[:,1]-v[:,0];b=v[:,2]-v[:,0];A=(a[:,0]*b[:,1]-a[:,1]*b[:,0])/2; assert np.all(A>0);w=np.zeros(len(xy));np.add.at(w,F.ravel(),np.repeat(A/3,3));return A,w

def assemble(xy,F,bd,Dt,q):
 n=int(math.isqrt(len(xy)));M=n*n;assert geometry(xy,F,n)['pass_geometry'];Dt=np.asarray(Dt,float);q=np.asarray(q,float);assert Dt.shape==(len(F),) and q.shape==(M,) and np.isfinite(Dt).all() and np.isfinite(q).all() and np.all(Dt>0) and np.all(q>0)
 area,w=areas(xy,F);edges={};v=xy[F]
 for p in range(3):
  a=(p+1)%3;b=(p+2)%3;u=v[:,a]-v[:,p];z=v[:,b]-v[:,p];cot=np.sum(u*z,axis=1)/(2*area);assert np.all(cot>=0) and np.isfinite(cot).all();ww=.5*Dt*cot
  for i,j,z0 in zip(F[:,a],F[:,b],ww):
   k=tuple(sorted((int(i),int(j))));edges[k]=edges.get(k,0.)+float(z0)
 ls=[[] for _ in range(M)];diagonal_zero=0;pos_card=0
 for (i,j),val in sorted(edges.items()):
  dr=i//n-j//n;dc=i%n-j%n
  if dr and dc:assert val==0.;diagonal_zero+=1;continue
  assert abs(dr)+abs(dc)==1 and val>0 and np.isfinite(val);ls[i].append((j,val));ls[j].append((i,val));pos_card+=1
 assert pos_card==2*n*(n-1) and diagonal_zero==(n-1)**2
 ii=np.flatnonzero(~bd);index=np.full(M,-1,np.int64);index[ii]=np.arange(len(ii));rows=[];cols=[];vals=[]
 for i in ii:
  ix=int(index[i]);rows.append(ix);cols.append(ix);vals.append(sum(val for j,val in ls[i]))
  for j,val in ls[i]:
   if not bd[j]:rows.append(ix);cols.append(int(index[j]));vals.append(-val)
 A=coo_matrix((vals,(rows,cols)),shape=(len(ii),len(ii))).tocsc();validate_mmatrix(A)
 # Full positive graph is connected cardinal grid; full face area coverage exact to rounding.
 assert len(ii)==(n-2)**2 and np.all(w>0)
 return dict(A=A,ii=ii,bd=bd,adj=ls,area=w,b=q*w,positive_cardinal_edges=pos_card,zero_diag_edges=diagonal_zero,nnz=A.nnz)

def validate_mmatrix(A):
 A=A.tocsc();assert A.shape[0]==A.shape[1] and A.shape[0]>0 and np.isfinite(A.data).all();assert np.all(A.diagonal()>0);C=A.tocoo();assert np.all(C.data[C.row!=C.col]<=0);Z=A-A.T;assert Z.nnz==0 or np.max(abs(Z.data))<1e-12
 # Weak diagonal dominance with positive component anchor to Dirichlet. 
 row=np.asarray(A.sum(axis=1)).ravel();assert np.min(row)>-1e-12 and np.any(row>0)
 return True

def full_laplacian(h,op):
 return np.array([sum(w*(h[i]-h[j]) for j,w in op['adj'][i]) for i in op['ii']],dtype=float)

def solve_basis(op,B):
 ii=op['ii'];bd=op['bd'];adj=op['adj'];assert len(B)==len(bd);rb=np.array([sum(w*B[j] for j,w in adj[i] if bd[j]) for i in ii]);ru=op['b'][ii];assert np.all(ru>0);lu=splu(op['A']);z=lu.solve(np.c_[rb,ru]);HB=np.zeros_like(B);U=np.zeros_like(B);HB[bd]=B[bd];HB[ii]=z[:,0];U[ii]=z[:,1];return HB,U

def residual(h,op,target):
 z=full_laplacian(h,op);r=z-target;absrat=np.max(abs(r)/np.maximum(1.,abs(target)));pos=target>0;relrat=np.max(abs(r[pos])/target[pos]) if np.any(pos) else 0.
 return dict(max_abs_residual_m=float(np.max(abs(r))),max_scaled_abs=float(absrat),max_positive_relative=float(relrat),min_operator_value_m=float(np.min(z)),pass_abs=bool(absrat<=1e-9),pass_relative_positive=bool(relrat<=1e-7))

def rms_basis(HB,U,xy,target):
 n=len(HB);A=np.c_[np.ones(n),xy-xy.mean(axis=0)];Q,_=np.linalg.qr(A,mode='reduced');P=lambda a:a-Q@(Q.T@a);r=P(HB);u=P(U);aa=float(u@u/n);bb=float(2*(r@u)/n);cc=float(r@r/n-target**2);disc=bb*bb-4*aa*cc if aa>0 else float('nan');out=dict(a=aa,b=bb,c=cc,discriminant=disc if math.isfinite(disc) else None,roots=[],selected_positive_root=None,predicted_rms_m=None,pass_root=False)
 if aa<=0 or not math.isfinite(disc) or disc<0:return out
 sqrt=math.sqrt(disc);z=-.5*(bb+math.copysign(sqrt,bb));roots=[z/aa,cc/z] if z!=0. else [(-bb-sqrt)/(2*aa),(-bb+sqrt)/(2*aa)];roots=sorted(x for x in roots if math.isfinite(x));out['roots']=roots;pos=[x for x in roots if x>0]
 if not pos:return out
 s=pos[0];pred=float(np.linalg.norm(r+s*u)/math.sqrt(n));out.update(selected_positive_root=s,predicted_rms_m=pred,pass_root=bool(abs(pred-target)<=1e-8*max(1.,target)));return out

def relief_bound(B,bd,U,s,cap):
 bmin=float(np.min(B[bd]));bmax=float(np.max(B[bd]));maxu=float(np.max(U));r=bmax-bmin+s*maxu;maxabs=max(abs(bmin),abs(bmax+s*maxu));ulp=2*float(np.spacing(np.float32(maxabs))) if math.isfinite(maxabs) else math.inf;return dict(boundary_min_m=bmin,boundary_max_m=bmax,span_m=bmax-bmin,Umax_m=maxu,s=s,raw_relief_upper_m=r,cast2ULP_m=ulp,total_upper_m=r+ulp,cap_m=cap,pass_bound=bool(np.isfinite(r+ulp) and r+ulp<=cap))
