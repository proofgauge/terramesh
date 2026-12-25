"""W6 deterministic signed lobe profile and analytic prior budget."""
import numpy as np,math
C_PHI=96/(25*math.sqrt(5))

def ramp(V,start,duration):
 c=np.clip((V-start)/duration,0.,1.);z=c*c*(3.-2*c);dz=np.where((c>0)&(c<1),6*c*(1.-c)/duration,0.)
 return z,dz

def shape(t):
 v=np.maximum(0.,1.-t*t);return v**3,np.where(abs(t)<1.,-6*t*v*v,0.)

def position(V,f):
 z=V-.5;return f['center']+f['drift']*z+f['curve']*z*z,f['drift']+2*f['curve']*z

def eval_lobe(U,V,f):
 p,dp=position(V,f);delta=U-p;w=np.where(delta>=0,f['right_width'],f['left_width']);t=delta/w;ph,dph=shape(t);r,dr=ramp(V,f['start'],f['duration']);b=f['group']=='broad';lower=.25 if b else 0.;span=1.-lower
 if f['sign']>0:S=lower+span*r;dS=span*dr
 else:S=lower+span*(1.-r);dS=-span*dr
 A=f['sign']*f['amplitude'];return A*S*ph,A*(dS*ph-S*dph*dp/w)

def lobe_support(f,W):
 v=[0.,1.];c=f['curve'];d=f['drift']
 if c!=0:
  q=.5-d/(2*c)
  if 0<q<1:v.append(q)
 p,_=position(np.array(v),f);lo=max(0.,float(p.min())-f['left_width']);hi=min(1.,float(p.max())+f['right_width']);dp=max(abs(d-c),abs(d+c));ki=f['amplitude']*dp*C_PHI/(W*min(f['left_width'],f['right_width']));return dict(lo=lo,hi=hi,K=ki,p_min=float(p.min()),p_max=float(p.max()),max_dcenter=dp)

def overlap_bound(lobes,W):
 intervals=[lobe_support(f,W) for f in lobes];boundaries=sorted(set([0.,1.]+[z for x in intervals for z in (x['lo'],x['hi']) if x['lo']<=x['hi']]));points=boundaries+[(a+b)/2 for a,b in zip(boundaries,boundaries[1:])];vals=[]
 for p in points:vals.append(sum(f['K'] for f in intervals if f['lo']<=p<=f['hi']))
 i=int(np.argmax(vals));return max(vals),intervals,points[i]

def scale_budget(R,xy,span,W,K,target,cap,margin,micro):
 n=len(R);A=np.c_[np.ones(n),xy-xy.mean(axis=0)];Q,_=np.linalg.qr(A,mode='reduced');res=R-Q@(Q.T@R);rms=float(np.linalg.norm(res)/math.sqrt(n));ran=float(np.ptp(R));g=span/W;ulp=2*float(np.spacing(np.float32(cap)))
 sr=target/rms if rms>0 else math.inf;sl=(cap-span-micro-ulp)/ran if ran>0 else math.inf;sg=(g-margin)/K if K>0 else (math.inf if g>=margin else -math.inf);s=min(sr,sl,sg);valid=math.isfinite(s) and s>0 and math.isfinite(rms) and math.isfinite(ran);pred_rms=s*rms if valid else None;bound=span+s*ran+micro+ulp if valid else None;lower=g-s*K if valid else None
 return dict(unit_rms_m=rms,unit_range_m=ran,g_m_per_m=g,K_m_per_m=K,scale_R=sr if math.isfinite(sr) else None,scale_relief=sl if math.isfinite(sl) else None,scale_gradient=sg if math.isfinite(sg) else None,selected_s=s if valid else None,limiting_scale=('RMS' if s==sr else 'relief' if s==sl else 'gradient') if valid else None,predicted_rms_m=pred_rms,relief_upper_m=bound,cast2ULP_m=ulp,directional_lower_bound=lower,pass_budget=bool(valid and bound<=cap+1e-10 and lower>=margin-1e-12))
