"""Synthetic algebra and geometry comparator, no candidate field."""
from pathlib import Path
import sys,hashlib,json,numpy as np,math
p=Path(__file__).resolve().parent;sys.path.insert(0,str(p.parent/'terramesh-w5-positive-poisson-private-20261225'))
from poisson_operator import geometry,grid
from field import shape,ramp,eval_lobe,lobe_support,overlap_bound,scale_budget,C_PHI
sha=lambda x:hashlib.sha256(Path(x).read_bytes()).hexdigest()
xy,F,bd=grid(4,1.);gg=geometry(xy,F,4);assert gg['pass_geometry'];bad=xy.copy();bad[6,1]+=.1;assert not geometry(bad,F,4)['pass_geometry'];badF=F.copy();badF[0,[0,1]]=badF[0,[1,0]];assert not geometry(xy,badF,4)['pass_geometry']
t=np.linspace(-1.5,1.5,5001);a,b=shape(t);assert np.all(a>=0) and np.max(abs(b))<=C_PHI and abs(float(shape(np.array([1/math.sqrt(5)]))[1][0]))==C_PHI or abs(abs(float(shape(np.array([1/math.sqrt(5)]))[1][0]))-C_PHI)<1e-12
h=1e-6;fd=(shape(t+h)[0]-shape(t-h)[0])/(2*h);assert np.max(abs(fd-b))<1e-8
u,v=np.meshgrid(np.linspace(0,1,61),np.linspace(0,1,61));fs=[]
for i,sign in enumerate([1,-1,1,-1]):fs.append(dict(group='broad' if i%2==0 else 'secondary',sign=sign,center=.27+.14*i,left_width=.16,right_width=.09,amplitude=3.+i,drift=.035*(-1)**i,curve=.018,start=.2,duration=.5))
W=100.;K,ivs,p0=overlap_bound(fs,W);values=[];der=[]
for f in fs:
 z,dz=eval_lobe(u,v,f);values.append(z);der.append(dz/W);start=f['start'];duration=f['duration'];rr,dr=ramp(np.linspace(0,1,101),start,duration);assert np.all(np.diff(rr)>=0) and np.min(dr)>=0
 finite=(eval_lobe(u,v+h,f)[0]-eval_lobe(u,v-h,f)[0])/(2*h)/W;assert np.max(abs(finite-dz/W))<1e-7
actual=np.sum(der,axis=0);assert float(actual.min())>=-K-1e-12
X=np.c_[u.ravel()*W,v.ravel()*W];R=np.sum(values,axis=0).ravel();r1=scale_budget(R,X,20.,W,K,2.,50.,.005,.9);assert r1['pass_budget'] and r1['selected_s']>0;r2=scale_budget(R,X,20.,W,K,2.,10.,.005,.9);assert not r2['pass_budget']
# Known compact profiles on synthetic boundary; invalid scale and zero derivative support.
out=dict(status='PASS_SYNTHETIC_COMPARATOR_PROFILE_BOUNDS_NO_CANDIDATE',plan_sha256=sha(p/'PLAN.md'),spec_sha256=sha(p/'spec.json'),field_sha256=sha(p/'field.py'),selftest_sha256=sha(Path(__file__)),geometry=gg,invalid_XY_rejected=True,invalid_face_rejected=True,analytic_profile_derivative_max=C_PHI,finite_difference_max_error=float(np.max(abs(fd-b))),synthetic_overlapping_lobe_K=K,synthetic_min_actual_derivative=float(actual.min()),bound_pass=True,feasible_budget=r1,invalid_budget_rejected=True,prior_W5_synthetic_ledger_sha256=sha(p.parent/'terramesh-w5-positive-poisson-private-20261225'/'selftest-evidence.json'),real_terrain_generated=False)
(p/'selftest-evidence.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
