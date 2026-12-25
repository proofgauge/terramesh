"""One W5 positive nonuniform projected Poisson initial field: frozen two-response scale."""
from pathlib import Path
import hashlib,json,math,time,resource,ast,heapq,importlib.util
from fractions import Fraction
import numpy as np
from poisson_operator import grid,geometry,areas,assemble,solve_basis,residual,rms_basis,relief_bound,full_laplacian
T=time.monotonic();OUT=Path(__file__).resolve().parent;BASE=OUT.parent;W4=BASE/'terramesh-w4-nonperiodic-ribbons-private-20261225';sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
checks={OUT/'PLAN.md':'78d5a1ddbbbb19499862ba22318a14dcbf54610eda69455b1dcdab91d30949a3',OUT/'spec.json':'8f3059773eff57510c3bf626fff958a9187c664de60c89427e9e24ed9b37ec60',OUT/'poisson_operator.py':'689646225efb774319af577f1349072c412b03eea01e84c1c8a992fab7e724cb',OUT/'selftest.py':'068ac55cf6b14dda8a3dfdee136a5d4b9b4fa003e24cb4b0182cb0e05243b961',OUT/'selftest-evidence.json':'b1dc290bca10307a5742c5e1cfcdf166ee58cddb34876138601e41eca58bf0df',OUT/'training-source.json':'52e24cba6f768094f6faf15d1762390dc0a86d6d61b0ea8171e7e76657e1a7b6',W4/'PLAN.md':'0c7472d47323ae9d07148c69a5aad8eee6003f321c670012cf75356ecd723249',W4/'spec.json':'fa72837fe0d8b780af84a18d0e94f9a2ec3b1d90356637702cb9d8f668d900fa',W4/'probe.py':'1ffad7fe33d0f5207d0319b7eb2c030d1f7dcb0dd60ca6f6be97ffc858aa2d3c'}
for p,h in checks.items():assert sha(p)==h
assert json.loads((OUT/'selftest-evidence.json').read_text())['status']=='PASS_SYNTHETIC_NO_TERRAIN_CANDIDATE'
P=json.loads((OUT/'spec.json').read_text());S=json.loads((W4/'spec.json').read_text());K=json.loads((OUT/'training-source.json').read_text());assert P['training_rms_m']==K['training_RMS_median_m'] and P['training_plane_span_m']==K['training_plane_span_median_m'];N=P['N'];D=P['dx'];M=N*N;L=(N-1)*D;assert N==65 and D==8000/255.
# W4 source diagnostic exact references, no source terrain fields loaded.
refs={'local':('terramesh-local-scale-diagnostic-private-20261225/evidence.json','577563e4d3e6d9a44681cadf865128feb79f528b321f38e64bf585da0a1ed0dc'),'pl':('terramesh-source-pl-local-scale-private-20261225/evidence.json','d06ef71ca259f124d08495cdf65a5931cdfeba3d839d481282926e166f639a2f'),'dir':('terramesh-w3-ocn-graph-private-20261225/direction-diagnostic.json','a4008a222f2ce6a13b502722692743c8c8934c5d65f2d98f46d5a561672d3ee7'),'cross':('terramesh-cross-section-statistics-private-20261225/evidence.json','3edc7d8c68ef494d9b8e86a51e259df71dc7b673901a1e89ecd170272d42dcc7'),'spectrum':('terramesh-w4-nonperiodic-ribbons-private-20261225/source-spectral-65.json','19e894b9f9cfb80a09d13afa1c077934f8b311b1dc74bb7d7a67a6b1497b152a'),'metrics_code':('terramesh-judea-dem-reference-private-20261225/metrics.py','07e816c52b593082272401b9332788ea0c7bfdc3c321871cf182a07e4543fb55'),'pl_code':('terramesh-source-pl-local-scale-private-20261225/pl_source.py','edb1270dd510c8490bc1d6604ddf4b4d130e3ab173204ee73757cdebc8581cb5'),'branches_code':('terramesh-drainage-shape-private-20261225/diagnostics.py','ee899d0f38fedc3f3407d05b70ac8d81ddbd9ae4dd0343c44229c8c225310f41'),'cross_code':('terramesh-cross-section-statistics-private-20261225/cross_sections.py','9f260c6e8df05e865323a6e2a044bb19815b94d561208640a0521d2df26e56cb')}
for f,h in refs.values():assert sha(BASE/f)==h
source={k:json.loads((BASE/f).read_text()) for k,(f,h) in refs.items() if not k.endswith('_code')}
xy64,F,boundary=grid(N,D);X=xy64[:,0].reshape(N,N);Y=xy64[:,1].reshape(N,N);area64,weight64=areas(xy64,F);geom={};worldadj={};worldweights={};
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 xy=xy64.astype(dt).astype(float);g=geometry(xy,F,N);assert g['pass_geometry'];geom[k]=g;A,w=areas(xy,F);worldweights[k]=w;np.save(OUT/f'xy-{k}.npy',xy.astype(dt),allow_pickle=False)
np.save(OUT/'faces.npy',F,allow_pickle=False)
# SplitMix64 exact integer draw order. Save all independent generated parameter table before matrix solve.
state=P['seed'];mask=(1<<64)-1;draws=0
def rand():
 global state,draws
 state=(state+0x9E3779B97F4A7C15)&mask;z=state;z=((z^(z>>30))*0xBF58476D1CE4E5B9)&mask;z=((z^(z>>27))*0x94D049BB133111EB)&mask;z^=z>>31;draws+=1;return (z>>11)/2**53
ran=lambda v,lohi:lohi[0]+v*(lohi[1]-lohi[0]);clusters=[]
for name,nr,nc,maj,minor,amp in P['groups']:
 for r in range(nr):
  for c in range(nc):
   u=[rand() for _ in range(6)];clusters.append(dict(group=name,row=r,col=c,center_xy_m=[L*(c+.2+.6*u[0])/nc,L*(r+.2+.6*u[1])/nr],major_m=L*ran(u[2],maj),minor_m=L*ran(u[3],minor),theta_rad=math.pi*u[4],amplitude=ran(u[5],amp),sign=(-1)**(r*nc+c) if name=='D' else 1))
micro=[];i=0
for rlo,rhi in P['micro_rows']:
 for clo,chi in P['micro_cols']:
  r=rlo+math.floor(rand()*(rhi-rlo+1));c=clo+math.floor(rand()*(chi-clo+1));micro.append([r,c,P['micro_amp_m'][i]]);i+=1
assert draws==19*6+12 and len(micro)==6
(OUT/'frozen-draw-table.json').write_text(json.dumps(dict(seed=P['seed'],draw_count=draws,clusters=clusters,micro=micro),indent=2,allow_nan=False)+'\n')
def phi(xy,c):
 v=xy-np.array(c['center_xy_m']);ct=math.cos(c['theta_rad']);st=math.sin(c['theta_rad']);a=(ct*v[:,0]+st*v[:,1])/c['major_m'];b=(-st*v[:,0]+ct*v[:,1])/c['minor_m'];return np.maximum(0.,1.-a*a-b*b)**3
q=np.ones(M);cent=xy64[F].mean(axis=1);dfield=np.zeros(len(F));
for c in clusters:
 if c['group']=='D':dfield+=c['sign']*c['amplitude']*phi(cent,c)
 else:q+=c['amplitude']*phi(xy64,c)
q*=P['q_base_per_m'];Dt=np.exp(math.log(P['D_log_max'])*np.tanh(dfield));assert np.all(q>0) and np.all(Dt>=.4) and np.all(Dt<=2.5)
np.save(OUT/'q_per_m.npy',q,allow_pickle=False);np.save(OUT/'D_face_dimensionless.npy',Dt,allow_pickle=False)
theta=math.radians(P['theta_deg']);g=P['training_plane_span_m']/(L*(math.cos(theta)+math.sin(theta)));B=g*(xy64[:,0]*math.cos(theta)+xy64[:,1]*math.sin(theta));op=assemble(xy64,F,boundary,Dt,q);HB,U=solve_basis(op,B);target=op['b'][op['ii']];rB=residual(HB,op,np.zeros_like(target));rU=residual(U,op,target)
np.save(OUT/'unit-HB.npy',HB,allow_pickle=False);np.save(OUT/'unit-U.npy',U,allow_pickle=False);np.save(OUT/'boundary-B.npy',B,allow_pickle=False)
unitgood=bool(np.isfinite(HB).all() and np.isfinite(U).all() and HB.min()>=B[boundary].min()-1e-9 and HB.max()<=B[boundary].max()+1e-9 and U.min()>=0. and rB['pass_abs'] and rU['pass_abs'] and rU['pass_relative_positive'])
roots=rms_basis(HB,U,xy64,P['training_rms_m']) if unitgood else dict(pass_root=False,selected_positive_root=None)
s=roots['selected_positive_root'];rb=relief_bound(B,boundary,U,s,P['source_relief_cap_m']) if roots['pass_root'] else None
base=dict(status='pending',protocol='one frozen calibrated static shape prior; no source shape copied, no erosion or historical reconstruction',plan_sha256=sha(OUT/'PLAN.md'),spec_sha256=sha(OUT/'spec.json'),probe_sha256=sha(__file__),operator_sha256=sha(OUT/'poisson_operator.py'),synthetic_setup_sha256=sha(OUT/'selftest-evidence.json'),training_source_sha256=sha(OUT/'training-source.json'),w4_gate_source_sha256=sha(W4/'probe.py'),reference_hashes={k:h for k,(f,h) in refs.items()},spec=P,training=dict(rms=P['training_rms_m'],span=P['training_plane_span_m'],by_design_not_independent_validation=True,holdout_seen_aggregate=True,holdout_rms=K['holdout_rms_q'],holdout_span=K['holdout_plane_span_q']),draw_table_sha256=sha(OUT/'frozen-draw-table.json'),matrix=dict(positive_cardinal_edges=op['positive_cardinal_edges'],zero_true_diagonal_edges=op['zero_diag_edges'],interior_free_vertices=len(op['ii']),rhs_count=2,factorizations=1,nnz=op['nnz']),q_stats_per_m=[float(q.min()),float(q.mean()),float(q.max())],D_face_stats=[float(Dt.min()),float(Dt.mean()),float(Dt.max())],unit=dict(HBmin_m=float(HB.min()),HBmax_m=float(HB.max()),Umin_m=float(U.min()),Umax_m=float(U.max()),residual_HB=rB,residual_U=rU,pass_unit=unitgood),scale_roots=roots,relief_feasibility=rb,geometry=geom,Hraw_generated=False,Hfinal_generated=False,rendered=False,repo_changed=False)
def finish(status,**kw):
 base.update(status=status,**kw,wall_s=time.monotonic()-T,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024);(OUT/'evidence.json').write_text(json.dumps(base,indent=2,allow_nan=False)+'\n')
 print(json.dumps({k:base[k] for k in ('status','unit','scale_roots','relief_feasibility','Hraw_generated','Hfinal_generated','wall_s','peak_rss_mib')},indent=2))
if not(unitgood and roots['pass_root'] and rb and rb['pass_bound']):
 finish('HOLD_ANALYTIC_OR_UNIT_PREFLIGHT_NO_HRAW_NO_REPAIR');raise SystemExit(0)
# Only now synthesize the single actual calibrated base terrain, not multiple root options.
Hraw=(HB+s*U).reshape(N,N);base['Hraw_generated']=True;rr=residual(Hraw.ravel(),op,s*target);raw_operator_checks={}
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 h=Hraw.astype(dt).ravel().astype(float);z=full_laplacian(h,op);strict=sum(any(h[j]<h[i] for j,w in op['adj'][i]) for i in op['ii']);raw_operator_checks[k]=dict(interior_count=len(op['ii']),positive_actual_weighted_rows=int(np.count_nonzero(z>0)),actual_lower_cardinal_neighbor_count=int(strict),min_actual_weighted_row=float(np.min(z)),pass_positive=bool(np.all(z>0) and strict==len(op['ii'])))
opgood=rr['pass_abs'] and rr['pass_relative_positive'] and all(v['pass_positive'] for v in raw_operator_checks.values());base['raw_operator']=dict(residual_f64=rr,actual_cast=raw_operator_checks,pass_operator=bool(opgood))
# Reuse only W4's exact metric functions, source and gate settings; never import its candidate top-level code.
def modload(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
m=modload(BASE/refs['metrics_code'][0],'metrics_fixed');pfile=BASE/refs['pl_code'][0];pns={'__file__':str(pfile)};exec(compile(pfile.read_text().split('\nstart=time.monotonic();windows=[]')[0],str(pfile),'exec'),pns)
def source_fn(path,names,env):
 tree=ast.parse(path.read_text(),filename=str(path));sub=ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]);exec(compile(sub,str(path),'exec'),env);return env
cs=source_fn(BASE/refs['cross_code'][0],{'height','stat'},{'np':np,'m':m});bs=source_fn(BASE/refs['branches_code'][0],{'graph'},{'np':np,'math':math,'m':m,'D':D})
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 xy=xy64.astype(dt).astype(float);worldadj[k]=[[(j,float(np.linalg.norm(xy[i]-xy[j])),dy,dx) for j,l,dy,dx in pns['adj'][i]] for i in range(M)]
assert {tuple(sorted((i,int(z[0])))) for i,ls in enumerate(pns['adj']) for z in ls}=={tuple(sorted((int(a),int(b)))) for f in F for a,b in zip(f,np.roll(f,1))}
loc=source['local']['summary'];ps=source['pl']['summary'];dirs=source['dir']['source_27_windows'];specsource=source['spectrum'];caps=S['storage_D8_upper'];pcaps=S['storage_PL_upper'];assert caps==[loc[x]['source_min_p10_median_p90_max'][3] for x in ('fill_fraction','mean_fill_m','max_fill_m')];assert pcaps==[ps['fill_fraction'][3],float(np.quantile([r['dual_mean_depth_not_true_PL_volume'] for r in source['pl']['windows']],.9)),float(np.quantile([r['max_depth'] for r in source['pl']['windows']],.9))]
win=np.hanning(N);W=win[:,None]*win[None,:];xx,yy=np.meshgrid(np.fft.fftfreq(N,D),np.fft.fftfreq(N,D));freq=np.hypot(xx,yy);edges=specsource['band_edges_per_m'];masks=[(freq>=a)&(freq<b)&(freq>0) for a,b in zip(edges[:-1],edges[1:])];assert [int(z.sum()) for z in masks]==specsource['valid_modes'];arrays={};report={};gate_tables={}
source_fn(W4/'probe.py',{'minimax','d8_eval','pl_eval','spectral','eval_field'},globals())
rawpass=eval_field(Hraw,'raw') and opgood;base['raw_geometry_storage_operator_pass']=bool(rawpass)
if not rawpass:
 finish('HOLD_HRAW_GEOMETRY_STORAGE_OR_OPERATOR_NO_FINAL_NO_REPAIR',gate_tables=gate_tables,metrics=report);raise SystemExit(0)
# Single predeclared micro lowering. Support membership independent of actual height or pit count.
microfield=np.zeros((N,N));cnt=np.zeros((N,N),np.int32);radius=P['micro_radius_grid']*D
for r,c,amp in micro:
 rr0=(X-c*D)**2+(Y-r*D)**2;z=amp*np.maximum(0.,1.-rr0/radius**2)**2;cnt+=(z>0);microfield=np.maximum(microfield,z)
assert int(cnt.max())==1 and np.count_nonzero(cnt)<=54 and float(microfield.max())<=.9+1e-15
Hfinal=Hraw-microfield;assert np.all(Hfinal<=Hraw);base['Hfinal_generated']=True;np.save(OUT/'micro_lowering-f64.npy',microfield,allow_pickle=False)
finalpass=eval_field(Hfinal,'final');ledger={};good=True
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 raw=arrays[('raw',k)];fin=arrays[('final',k)];delta=raw['H']-fin['H'];tol=2*float(np.max(np.spacing(np.abs(raw['H']).astype(dt)).astype(float)));pass_delta=bool(np.all(delta>=0) and np.max(delta)<=.9+tol);rows={}
 for typ in ('D8','PL','world'):
  fr=raw[typ]['fill'];ff=fin[typ]['fill'];bad=0
  for a,b,c,d in zip(fr,ff,raw['H'],fin['H']):
   ra,rf,ha,hf=map(lambda x:Fraction.from_float(float(x)),(a,b,c,d));bad+=(rf-hf>ra-ha+(ha-hf))
  ok=bool(np.all(ff<=fr) and bad==0);rows[typ]=dict(pf_monotonic=bool(np.all(ff<=fr)),depth_inequality_exact_bad=int(bad),pass_gate=ok);good=good and ok
 ledger[k]=dict(min_delta_m=float(delta.min()),max_delta_m=float(delta.max()),mean_delta_m=float(delta.mean()),dual_area_mean_delta_m=float(np.dot(worldweights[k],delta)/worldweights[k].sum()),lowered_nodes=int(np.count_nonzero(delta>0)),cast_allowance_m=tol,pass_delta=pass_delta,graph_rows=rows);good=good and pass_delta;np.save(OUT/f'actual-lowering-{k}.npy',delta,allow_pickle=False)
# Held-out aggregate comparison (prior-seen, no tuning; all27 gates are still authoritative).
held=[d for reg,a in source['local']['source'].items() if reg!='central' for d in a['aggregate_windows'].values()];hpl=[w for w in source['pl']['windows'] if w['region']!='central'];hsp=[w for w in specsource['window_statistics'] if w['region']!='central'];q=lambda x:np.quantile(x,[.1,.5,.9]).tolist();heldref={nam:q([w[nam] for w in held]) for nam in loc};heldref['detrended_RMS_m']=q([w['rms'] for w in hsp]);
for j in S['macro_spectral_bin_indexes']:heldref['spectral_band_'+str(j)]=q([w['bands_m2'][j] for w in hsp])
for n,th in [('density025','250000'),('density1','1000000')]:
 heldref['D8_'+n]=heldref[n];v=q([w['conditioned']['streams'][th]['density_km_km2'] for w in hpl]);heldref['PL_source_'+n]=v;heldref['PL_world_'+n]=v
heldref['D8_branches025']=heldref['branches025'];v=q([w['conditioned']['streams']['250000']['branches'] for w in hpl]);heldref['PL_source_branches025']=v;heldref['PL_world_branches025']=v
holdout={k:[dict(name=r['name'],value=r['value'],source_holdout_p10_p50_p90=heldref[r['name']],within_holdout_p10_p90=bool(heldref[r['name']][0]<=r['value']<=heldref[r['name']][2]),calibrated_by_design=r['name']=='detrended_RMS_m') for r in rows if r['name'] in heldref and r['value'] is not None] for k,rows in gate_tables['final'].items()}
finish('PASS_NUMERICAL_VISUAL_PERMISSION_REQUIRED' if finalpass and good else 'HOLD_FINAL_SHAPE_OR_STORAGE_NO_REPAIR',final_all_source_gates_pass=finalpass,lowering_ledger_pass=bool(good),micro_support=int(np.count_nonzero(cnt)),micro_mean_m=float(microfield.mean()),lowering_ledger=ledger,gate_tables=gate_tables,metrics=report,holdout_previously_seen_diagnostic=holdout)
print('FINAL FAILURE TABLE',json.dumps({k:[r for r in rows if not r['pass_gate']] for k,rows in gate_tables['final'].items()},indent=2))
