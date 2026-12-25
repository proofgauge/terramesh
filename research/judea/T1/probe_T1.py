"""Private T1 standalone nonperiodic conservative erosion analogue, once.
Frozen H0 256², 8 km x 8 km, 400m synthetic relief, seed20261225. Own invented
process parameters, no real elapsed rainfall time, geologic calibration,
raster/photo copying or third party code. References observed 2026-12-25:
Mei/Decaudin/Hu (2007), https://www-evasion.imag.fr/Publications/2007/MDH07/FastErosion_PG07.pdf
Musgrave/Kolb/Mace (1989), https://dl.acm.org/doi/10.1145/74333.74337
This is NOT the papers' shallow-water solver; it's an original local graph finite
volume analogue storing water and movable sediment as m^3 equivalent volumes.
"""
from pathlib import Path
import hashlib,json,math,time,resource
import numpy as np
out=Path(__file__).resolve().parent
F=out.parent/'H0.npy';meta=json.loads((out.parent/'H0.json').read_text())
sha=lambda s:hashlib.sha256(s).hexdigest()
digest=lambda x:sha(np.ascontiguousarray(x).tobytes())
H0=np.load(F,allow_pickle=False)
assert sha(F.read_bytes())=='10db77ba6c0984b5837512416946a5681e09de9df88e08291b0544f8f4202792'
assert digest(H0)=='b9b776969813535a6b62e145582db09a010e14227265e41cc2c97cd6dc173045'
assert H0.dtype==np.float64 and H0.shape==(256,256) and np.isfinite(H0).all()
DX=float(meta['cell_step_m']);W=float(meta['width_m']);assert DX==8000./255 and meta['seed']==20261225
P=dict(water_steps=48,talus_steps=12,active_layer_m=50.,rain_m_per_pseudo_step=1.,
 water_evap_fraction=.1,water_candidate=.2,water_donor_limit=.5,
 capacity_slope_coeff=.7,capacity_max_water_fraction=.15,
 erosion_rate=.25,deposition_rate=.35,erosion_m_cap_per_step=.5,
 talus_angle_deg=30.,talus_candidate=.08,talus_donor_limit=.25)
def dual_area(shape):
 yy=np.ones(shape[0]);xx=np.ones(shape[1]);yy[[0,-1]]=.5;xx[[0,-1]]=.5
 return DX*DX*(yy[:,None]*xx[None,:])
def outgoing(qx,qy,shape):
 # qx positive left->right; qy positive top->bottom; each interface has
 # a single signed transport value. No array rolling or periodic boundaries.
 o=np.zeros(shape,np.float64)
 o[:,:-1]+=np.maximum(qx,0.);o[:,1:]+=np.maximum(-qx,0.)
 o[:-1,:]+=np.maximum(qy,0.);o[1:,:]+=np.maximum(-qy,0.)
 return o
def add_delta(qx,qy,shape):
 d=np.zeros(shape,np.float64)
 d[:,:-1]-=qx;d[:,1:]+=qx;d[:-1,:]-=qy;d[1:,:]+=qy
 return d
def cap_flux(qx,qy,budget,shape):
 req=outgoing(qx,qy,shape)
 ratio=np.ones(shape,np.float64)
 np.divide(budget,req,out=ratio,where=req>budget)
 qx=qx*np.where(qx>=0,ratio[:,:-1],ratio[:,1:])
 qy=qy*np.where(qy>=0,ratio[:-1,:],ratio[1:,:])
 return qx,qy
def water_flux(z,w,A,Ax,Ay):
 eta=z+w/A
 fx=P['water_candidate']*Ax*(eta[:,:-1]-eta[:,1:])
 fy=P['water_candidate']*Ay*(eta[:-1,:]-eta[1:,:])
 return cap_flux(fx,fy,P['water_donor_limit']*w,z.shape)
def capacity(z,w,fx,fy):
 sx=(z[:,:-1]-z[:,1:])/DX;sy=(z[:-1,:]-z[1:,:])/DX
 # Positive downslope sine of bed angle, not a calibrated sediment law.
 gx=sx/np.sqrt(1.+sx*sx);gy=sy/np.sqrt(1.+sy*sy)
 C=np.zeros(z.shape,np.float64)
 C[:,:-1]+=np.maximum(fx,0.)*np.maximum(gx,0.)
 C[:,1:]+=np.maximum(-fx,0.)*np.maximum(-gx,0.)
 C[:-1,:]+=np.maximum(fy,0.)*np.maximum(gy,0.)
 C[1:,:]+=np.maximum(-fy,0.)*np.maximum(-gy,0.)
 return np.minimum(P['capacity_max_water_fraction']*w,P['capacity_slope_coeff']*C)
def sediment_flux(s,w,fx,fy):
 c=np.divide(s,w,out=np.zeros_like(w),where=w>0.)
 return fx*np.where(fx>=0,c[:,:-1],c[:,1:]),fy*np.where(fy>=0,c[:-1,:],c[1:,:])
def talus_flux(z,v,A,Ax,Ay):
 # Pairwise gravity redistribution above tan(30 deg) * physical spacing.
 t=math.tan(math.radians(P['talus_angle_deg']))*DX
 hx=z[:,:-1]-z[:,1:];hy=z[:-1,:]-z[1:,:]
 fx=P['talus_candidate']*Ax*np.sign(hx)*np.maximum(abs(hx)-t,0.)
 fy=P['talus_candidate']*Ay*np.sign(hy)*np.maximum(abs(hy)-t,0.)
 return cap_flux(fx,fy,P['talus_donor_limit']*v,z.shape)
def model(H,small_tests=False):
 ts=time.perf_counter();cpu=time.process_time()
 A=dual_area(H.shape);Ax=np.minimum(A[:,:-1],A[:,1:]);Ay=np.minimum(A[:-1,:],A[1:,:])
 V0=A*P['active_layer_m'];V=V0.copy();s=np.zeros_like(H);w=np.zeros_like(H)
 exc=np.zeros_like(H);dep=np.zeros_like(H);gross_flow=np.zeros_like(H)
 rain_total=0.;evap_total=0.;eroded_total=0.;deposited_total=0.;s_trans_total=0.;talus_total=0.;m0=float(V0.sum())
 ledger=[];minima=[float('inf')]*3
 def check(phase,k):
  nonlocal minima
  vm=float(V.sum()+s.sum()-m0);wm=float(w.sum()-(rain_total-evap_total))
  # Denominator is processed (gross) solid volume and rain, separately.
  # Initial movable material volume is also recorded, not used to hide loss.
  sr=abs(vm)/max(1.,eroded_total+deposited_total+s_trans_total+talus_total)
  wr=abs(wm)/max(1.,rain_total)
  mi=[float(V.min()),float(s.min()),float(w.min())];minima=[min(a,b) for a,b in zip(minima,mi)]
  assert all(np.isfinite(a).all() for a in (V,s,w))
  assert min(mi)>=0 and sr<=1e-6 and wr<=1e-6
  ledger.append(dict(phase=phase,k=k,solid_residual_m3=vm,water_residual_m3=wm,
                     solid_rel_processed=sr,water_rel_rain=wr,
                     bed_m3=float(V.sum()),suspended_m3=float(s.sum()),water_m3=float(w.sum())))
 for k in range(P['water_steps']):
  r=A*P['rain_m_per_pseudo_step'];w+=r;rain_total+=float(r.sum())
  z=H+(V-V0)/A
  fx,fy=water_flux(z,w,A,Ax,Ay)
  C=capacity(z,w,fx,fy)
  E=np.minimum(np.minimum(P['erosion_rate']*np.maximum(C-s,0.),.5*A),V)
  D=P['deposition_rate']*np.maximum(s-C,0.)
  V+=D-E;s+=E-D;exc+=E/A;dep+=D/A
  eroded_total+=float(E.sum());deposited_total+=float(D.sum())
  sx,sy=sediment_flux(s,w,fx,fy)
  s+=add_delta(sx,sy,H.shape);w+=add_delta(fx,fy,H.shape)
  s_trans_total+=float(np.abs(sx).sum()+np.abs(sy).sum())
  gross_flow+=outgoing(fx,fy,H.shape)/A
  ev=w*P['water_evap_fraction'];w-=ev;evap_total+=float(ev.sum())
  check('rain',k+1)
 # Explicit terminal deposition and declared water disappearance by evaporation,
 # so no hidden discarded mass or conventional per-step renormalization.
 dep+=s/A;deposited_total+=float(s.sum());V+=s;s.fill(0.)
 evap_total+=float(w.sum());w.fill(0.)
 H_hydraulic=H+(V-V0)/A
 check('terminal_evaporation',P['water_steps'])
 for k in range(P['talus_steps']):
  z=H+(V-V0)/A
  fx,fy=talus_flux(z,V,A,Ax,Ay)
  V+=add_delta(fx,fy,H.shape);talus_total+=float(np.abs(fx).sum()+np.abs(fy).sum())
  check('talus',k+1)
 z=H+(V-V0)/A
 # Finite physical heights, bound relative to immutable cell substrate.
 assert np.isfinite(z).all() and np.all(z>=H-P['active_layer_m']) and np.all(s==0) and np.all(w==0)
 result=dict(elapsed_s=time.perf_counter()-ts,cpu_s=time.process_time()-cpu,
   movable_initial_m3=m0,domain_area_m2=float(A.sum()),rain_total_m3=rain_total,
   evaporation_total_m3=evap_total,declared_water_outflow_m3=0.,declared_solid_outflow_m3=0.,
   eroded_gross_m3=eroded_total,deposited_gross_m3=deposited_total,
   sediment_passed_gross_m3=s_trans_total,talus_gross_m3=talus_total,minimum_component_volume_m3=minima,
   max_abs_solid_residual_m3=max(abs(q['solid_residual_m3']) for q in ledger),
   max_abs_water_residual_m3=max(abs(q['water_residual_m3']) for q in ledger),
   max_rel_solid_processed=max(q['solid_rel_processed'] for q in ledger),
   max_rel_water_rain=max(q['water_rel_rain'] for q in ledger),
   ledger=ledger)
 return z,H_hydraulic,exc,dep,gross_flow,V,result
# Tiny deterministic witnesses, independent from H0; no exploratory changes.
testH=np.zeros((9,9),np.float64);testA=dual_area(testH.shape);Ax=np.minimum(testA[:,:-1],testA[:,1:]);Ay=np.minimum(testA[:-1,:],testA[1:,:])
tw=np.zeros_like(testH);tw[4,0]=testA[4,0]*1.
fx,fy=water_flux(testH,tw,testA,Ax,Ay);td=add_delta(fx,fy,testH.shape)
assert np.sum(abs(td[:,-1]))==0 and np.count_nonzero(td)==4 and td[4,1]>0 and abs(td.sum())<=1e-12
flat=model(np.full((9,9),120.,np.float64))
assert np.array_equal(flat[0],np.full((9,9),120.,np.float64)) and np.all(flat[2]==0)
# Talus alone, simple positive height impulse. High center loses while neighbors
# gain, no opposite-edge response; exact nonperiodic edge conservation.
t=np.zeros((9,9));t[4,0]=100.;v=testA*50.
fx,fy=talus_flux(t,v,testA,Ax,Ay);d=add_delta(fx,fy,t.shape)
assert d[4,0]<0 and d[4,1]>0 and np.all(d[:,-1]==0.) and abs(d.sum())<=1e-9
A=dual_area(H0.shape);assert abs(A.sum()-W*W)<=1e-6
z,hyd,exc,dep,flow,V,ledger=model(H0)
r2=model(H0);repeat=all(np.array_equal(a,b) for a,b in zip((z,hyd,exc,dep,flow,V),r2[:6]))
assert repeat
# Observational measurements only; no depression fill, editable geometry or re-fit.
def d8_drain(h):
 n,m=h.shape;ids=np.arange(n*m).reshape((n,m));nextid=np.full(h.shape,-1,int);slope=np.zeros(h.shape)
 for dy,dx in ((-1,0),(1,0),(0,-1),(0,1),(-1,-1),(-1,1),(1,-1),(1,1)):
  sy=slice(max(0,-dy),min(n,n-dy));sx=slice(max(0,-dx),min(m,m-dx))
  ty=slice(max(0,dy),min(n,n+dy));tx=slice(max(0,dx),min(m,m+dx))
  delta=(h[sy,sx]-h[ty,tx])/(DX*math.hypot(dy,dx))
  old=slope[sy,sx];idx=delta>old
  old[idx]=delta[idx];nextid[sy,sx][idx]=ids[ty,tx][idx]
 boundary=np.zeros(h.shape,bool);boundary[[0,-1],:]=True;boundary[:,[0,-1]]=True
 # Domain boundary is classified as outlet, not a simulated exported flux.
 nextid[boundary]=-1
 dst=nextid.ravel();b=boundary.ravel();reach=b.copy()
 order=np.argsort(h.ravel(),kind='stable');acc=dual_area(h.shape).ravel().copy()
 for i in order:
  if dst[i]>=0:reach[i]=reach[dst[i]]
 for i in order[::-1]:
  if dst[i]>=0:acc[dst[i]]+=acc[i]
 return dict(interior_pits=int(np.count_nonzero((nextid<0)&~boundary)),
  drain_outlet_cells=int(reach.sum()),drain_outlet_area_fraction=float(np.sum(A.ravel()[reach])/A.sum()),
  max_drainage_area_m2=float(acc.max()),cells_accum_area_ge_1km2=int(np.count_nonzero(acc>=1e6)),
  nonperiodic=True,filled_depression=False)
def metrics(h):
 dz=h-H0;gy,gx=np.gradient(h,DX,DX);s=np.degrees(np.arctan(np.hypot(gx,gy)))
 # slope-independent high-pass adjacent 2nd difference; no periodic wrap
 lap=(h[1:-1,2:]+h[1:-1,:-2]+h[2:,1:-1]+h[:-2,1:-1]-4*h[1:-1,1:-1])/(DX*DX)
 return dict(height_min_m=float(h.min()),height_max_m=float(h.max()),height_mean_m=float(np.sum(h*A)/A.sum()),
  delta_min_m=float(dz.min()),delta_max_m=float(dz.max()),delta_rms_m=float(np.sqrt(np.sum(dz*dz*A)/A.sum())),
  delta_area_mean_m=float(np.sum(dz*A)/A.sum()),erosion_net_negative_m3=float(np.sum(np.maximum(-dz,0.)*A)),
  deposition_net_positive_m3=float(np.sum(np.maximum(dz,0.)*A)),net_volume_delta_m3=float(np.sum(dz*A)),
  slope_deg_percentiles=np.percentile(s,[0,25,50,75,90,95,99,100]).tolist(),
  slope_gt_30_count=int(np.count_nonzero(s>30.)),laplacian_rms_per_m=float(np.sqrt(np.mean(lap*lap))),
  d8_drainage=d8_drain(h))
# T0 comparison if root's fixed output is present; never silently substitute.
report=dict(status='T1 numerical-only; visual undecided',source_H0_file_sha256=sha(F.read_bytes()),source_H0_data_sha256=digest(H0),
   seed_H0=meta['seed'],spacing_m=DX,source_parameters_ours=P,method='closed nonperiodic D4 signed finite volume with dual cell areas, no rescaling',
   tiny_edge_impulse_nonwrap=True,flat_exact=True,talus_edge_impulse_nonwrap=True,repeat_exact=repeat,
   repeat_s=r2[-1]['elapsed_s'],H1_data_sha256=digest(z),hydraulic_only_data_sha256=digest(hyd),
   main_run=ledger,metrics_H0=metrics(H0),metrics_H1=metrics(z),
   hydraulic_only_metrics=metrics(hyd),data_morphology={
   'gross_excavation_m_percentiles':np.percentile(exc,[0,25,50,75,95,99,100]).tolist(),
   'gross_deposition_m_percentiles':np.percentile(dep,[0,25,50,75,95,99,100]).tolist(),
   'flow_equiv_m_percentiles':np.percentile(flow,[0,25,50,75,95,99,100]).tolist(),
   'thalus_only_change_max_abs_m':float(np.max(abs(z-hyd)))},
   primary_refs=['https://www-evasion.imag.fr/Publications/2007/MDH07/FastErosion_PG07.pdf','https://dl.acm.org/doi/10.1145/74333.74337'])
np.save(out/'H1.npy',z,allow_pickle=False)
np.savez(out/'fields.npz',hydraulic_m=hyd,excavated_m=exc,deposited_m=dep,flow_equiv_m=flow,movable_volume_m3=V,dual_area_m2=A)
report['H1_file_sha256']=sha((out/'H1.npy').read_bytes())
report['fields_file_sha256']=sha((out/'fields.npz').read_bytes())
report['max_RSS_KiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
report['target_2s_generation_both']=bool(max(ledger['elapsed_s'],r2[-1]['elapsed_s'])<=2.)
report['target_256MiB_peak_RSS']=report['max_RSS_KiB']<=256*1024
assert digest(np.load(out/'H1.npy',allow_pickle=False))==digest(z)
(out/'evidence.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
print('DONE',json.dumps({k:v for k,v in report.items() if k not in ('main_run',)}));print('TIMING_LEDGER',json.dumps({k:v for k,v in ledger.items() if k!='ledger'}))

