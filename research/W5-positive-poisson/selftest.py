"""Tiny synthetic comparator setup checks only, NO candidate terrain."""
from pathlib import Path
import numpy as np,json,hashlib,math
from scipy.sparse import csc_matrix
from operator import add as builtin_add
# Local module named poisson_operator in actual filesystem, avoids stdlib shadowing.
from poisson_operator import grid,geometry,assemble,validate_mmatrix,solve_basis,residual,rms_basis,relief_bound
p=Path(__file__).resolve().parent;sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest();n=4;xy,F,bd=grid(n,1.);g=geometry(xy,F,n);assert g['pass_geometry']
# Test prior row-broadcast bug, invalid moved node and reversed face.
assert g['correct_x_axis'] and g['correct_y_axis'];bad=xy.copy();bad[5,1]+=.1;assert not geometry(bad,F,n)['pass_geometry'];badF=F.copy();badF[0,[0,1]]=badF[0,[1,0]];assert not geometry(xy,badF,n)['pass_geometry']
# Flat B and slope B, positive small RHS, exact isotropic cardinal operator.
q=np.full(n*n,.25);D=np.ones(len(F));op=assemble(xy,F,bd,D,q);assert op['positive_cardinal_edges']==24 and op['zero_diag_edges']==9 and len(op['ii'])==4
flat=np.zeros(n*n);HB0,U0=solve_basis(op,flat);assert np.allclose(HB0,0) and np.all(U0[op['ii']]>0)
B=.25*xy[:,0]+.5*xy[:,1];HB,U=solve_basis(op,B);assert np.allclose(HB,B,atol=1e-12,rtol=0);rB=residual(HB,op,np.zeros(len(op['ii'])));rU=residual(U,op,op['b'][op['ii']]);assert rB['pass_abs'] and rU['pass_abs'] and rU['pass_relative_positive'];assert np.allclose(U,U0)
# Quadratic exact expected positive scale when H_B plane; no root if U constant.
X=np.c_[np.ones(n*n),xy-xy.mean(axis=0)];Q,_=np.linalg.qr(X,mode='reduced');pu=U-Q@(Q.T@U);rt=2*np.linalg.norm(pu)/n;rr=rms_basis(HB,U,xy,rt);assert rr['pass_root'] and abs(rr['selected_positive_root']-2)<1e-10;assert not rms_basis(HB,np.zeros_like(U),xy,rt)['pass_root'];assert relief_bound(B,bd,U,2,10.)['pass_bound'] and not relief_bound(B,bd,U,2,1.)['pass_bound']
# Invalid matrix and invalid conductance rejection.
invalid_rejected=False;negativeD_rejected=False
try:validate_mmatrix(csc_matrix([[2.,1.],[1.,2.]]))
except AssertionError:invalid_rejected=True
try:assemble(xy,F,bd,-D,q)
except AssertionError:negativeD_rejected=True
assert invalid_rejected and negativeD_rejected
# Tiny actual nodal lowering bound case: plane and one positive interior dip, graph connectivity proof.
H=HB+2*U;delta=np.zeros(n*n);delta[5]=.4;Hf=H-delta;assert np.all(Hf<=H) and np.max(H-Hf)<=.4+1e-12
for i in op['ii']:assert any(H[j]<H[i] for j,w in op['adj'][i])
# Independent finite minimax via simple relaxation only for this 16-node synthetic graph.
def minimax(h):
 z=np.where(bd,h,np.inf)
 while True:
  old=z.copy()
  for i in np.flatnonzero(~bd):z[i]=min(z[i],min(max(h[i],z[j]) for j,w in op['adj'][i]))
  if np.array_equal(old,z):return z
z0=minimax(H);z1=minimax(Hf);assert np.array_equal(z0,H) and np.all(z1<=z0) and np.all(z1-Hf<=z0-H+(H-Hf)+1e-14)
out=dict(status='PASS_SYNTHETIC_NO_TERRAIN_CANDIDATE',operator_sha256=sha(p/'poisson_operator.py'),selftest_sha256=sha(Path(__file__)),plan_sha256=sha(p/'PLAN.md'),spec_sha256=sha(p/'spec.json'),geometry=g,flat_zero_pass=True,plane_harmonic_pass=True,unit_positive_pass=True,coverage_positive_cardinal=24,coverage_zero_diag=9,residual_HB=rB,residual_U=rU,root_scale=rr,relief_pass_and_negative_test=True,invalid_matrix_rejected=invalid_rejected,negative_D_rejected=negativeD_rejected,synthetic_minimax_bound_pass=True,real_terrain_generated=False)
(p/'selftest-evidence.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
