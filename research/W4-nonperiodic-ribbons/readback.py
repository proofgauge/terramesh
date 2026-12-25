"""Independent readback of the one saved Hraw; no generation or repair."""
from pathlib import Path
from fractions import Fraction
import numpy as np,json,hashlib,math
p=Path(__file__).resolve().parent;sha=lambda q:hashlib.sha256(Path(q).read_bytes()).hexdigest(); N=65;M=N*N;D=8000/255.
old=p/'evidence.json';assert sha(old)=='0208c98ee3bd3a66f532dc77b70a8f800cba7fcdb8f1cec75682a0aae5d0b158';e=json.loads(old.read_text());assert not e['Hfinal_generated'];assert sha(p/'probe.py')=='1ffad7fe33d0f5207d0319b7eb2c030d1f7dcb0dd60ca6f6be97ffc858aa2d3c'
source=json.loads((p.parent/'terramesh-local-scale-diagnostic-private-20261225'/'evidence.json').read_text());spec=json.loads((p/'source-spectral-65.json').read_text());Rhi=source['summary']['relief_m']['source_min_p10_median_p90_max'][3];Shi=spec['rms_p0_p10_p50_p90_p100'][3]
F=np.load(p/'faces.npy',allow_pickle=False);expected=[]
for r in range(N-1):
 for c in range(N-1):
  a=r*N+c;b=a+1;d=a+N;z=d+1;expected.extend([(a,b,z),(a,z,d)])
assert np.array_equal(F,np.asarray(expected));E=np.sort(np.concatenate([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]),axis=1);edges,counts=np.unique(E,axis=0,return_counts=True);assert len(edges)==12416 and np.count_nonzero(counts==1)==256 and np.count_nonzero(counts==2)==12160 and M-len(edges)+len(F)==1
eSet={tuple(map(int,x)) for x in edges};out={}
for k,dtype in [('f64',np.float64),('f32',np.float32)]:
 h=np.load(p/f'raw-height-{k}.npy',allow_pickle=False);V=np.load(p/f'raw-vertices-{k}.npy',allow_pickle=False);assert h.dtype==V.dtype==dtype and np.array_equal(h.ravel(),V[:,2])
 xy=V[:,:2].astype(float).reshape(N,N,2);correctX=bool(np.all(xy[:,:,0]==xy[0,:,0][None,:]));correctY=bool(np.all(xy[:,:,1]==xy[:,0,1][:,None]));strict=bool(np.all(np.diff(xy[0,:,0])>0) and np.all(np.diff(xy[:,0,1])>0));bad_broadcast=int(np.count_nonzero(xy[:,:,1]==xy[:,0,1]));xyz=V[F].astype(float);n=np.cross(xyz[:,1]-xyz[:,0],xyz[:,2]-xyz[:,0]);assert correctX and correctY and strict and np.all(n[:,2]>0) and np.isfinite(V).all()
 # Saved actual heights only; independent mathematical pointwise-lowering impossibility.
 hf=h.astype(float);relief=float(hf.max()-hf.min());maxabs=float(np.max(np.abs(hf)));ulps=2*float(np.spacing(dtype(maxabs)));B=2.9+ulps
 exact_relief=Fraction.from_float(float(hf.max()))-Fraction.from_float(float(hf.min()));bound=exact_relief-Fraction.from_float(B);assert bound>Fraction.from_float(Rhi)
 y,x=np.meshgrid((np.arange(N)-(N-1)/2)*D,(np.arange(N)-(N-1)/2)*D,indexing='ij');A=np.stack((np.ones(M),x.ravel(),y.ravel()),1);q,_=np.linalg.qr(A,mode='reduced');res=hf.ravel()-q@(q.T@hf.ravel());rms=float(np.linalg.norm(res)/np.sqrt(M));rms_lower=rms-B;assert rms_lower>Shi
 h1=hf.ravel();graph={}
 for lab in ('D8','PL_source','PL_world'):
  pf=np.load(p/f'raw-{k}-{lab}-fill.npy',allow_pickle=False);raw=np.load(p/f'raw-{k}-{lab}-raw.npy',allow_pickle=False);cond=np.load(p/f'raw-{k}-{lab}-cond.npy',allow_pickle=False)
  assert pf.shape==raw.shape==cond.shape==(M,) and np.all(pf>=h1)
  for rr,hh,strict_h in [(raw,h1,True),(cond,pf,False)]:
   for i,j in enumerate(rr):
    r,c=divmod(i,N);b=r in (0,N-1) or c in (0,N-1)
    if b:assert j<0
    if j<0:continue
    if lab=='D8':assert max(abs(i//N-j//N),abs(i%N-j%N))==1
    else:assert tuple(sorted((i,int(j)))) in eSet
    assert (hh[i]>hh[j]) if strict_h else (hh[i]>=hh[j])
   if not strict_h:
    for i in range(M):
     seen=set();j=i
     while rr[j]>=0:assert j not in seen;seen.add(j);j=int(rr[j])
     a,b=divmod(j,N);assert a in (0,N-1) or b in (0,N-1)
  delta=pf-h1;gi=np.flatnonzero(delta>0);graph[lab]=dict(fill_nodes=int(len(gi)),max_depth_m=float(delta.max()),filled_points=[dict(row_col=list(divmod(int(i),N)),depth_m=float(delta[i])) for i in gi],all_raw_edges_strict=True,all_conditioned_paths_acyclic_to_open_boundary=True)
 out[k]=dict(raw_Hsha=sha(p/f'raw-height-{k}.npy'),raw_Vsha=sha(p/f'raw-vertices-{k}.npy'),correct_x_axis=correctX,correct_y_axis=correctY,strict_axis_order=strict,erroneous_broadcast_equal_nodes=bad_broadcast,all_faces_finite_and_positive_xy=True,min_face_projected_area_m2=float(n[:,2].min()/2),actual_partition_nonintersecting=True,actual_geometry_pass=True,relief_m=relief,source_upper_relief_m=Rhi,max_planned_lowering_with_cast_allowance_m=B,final_relief_exact_lower_bound_m=float(bound),detrended_rms_qr_m=rms,source_upper_RMS_m=Shi,final_rms_lower_bound_m=rms_lower,graph=graph)
report=dict(status='HOLD_FINAL_NUMERICAL_GATES_IMPOSSIBLE_FROM_SAVED_RAW_WITH_FIXED_LOWERING',old_evidence_sha256=sha(old),F_sha256=sha(p/'faces.npy'),validator_bug='rows[:,:,1]==rows[:,0,1] incorrect column broadcast; correct [:,None] proves all fixed rows; original gate unchanged and initial stop preserved',mathematical_proof='For pointwise Hfinal∈[Hraw-B,Hraw], final range >= raw range-B; detrending is orthogonal projection and contracts L2, so RMS_final>=RMS_raw-B. Both violate frozen upper limits. No final field need be generated.',actual=out,generated_any_height=False,changed_old_evidence=False,rendered=False)
(p/'readback-evidence.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2))
